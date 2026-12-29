// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Protein Data Bank files: atoms, models and the unit cell.

use std::collections::{HashMap, HashSet};
use std::fmt::Write;

use super::{
    atom, converted, fit_multiplicity, has_symmetry, note, number, pbc_flags, special_state,
    standard_cell, state_text, state_words, title, Res,
};
use crate::cell;
use crate::element;
use crate::geom::Vec3;
use crate::mol::{Atom, Frame};

/// The columns `a..b` of a line, shorter lines and non-ASCII text allowed for.
fn columns(line: &str, a: usize, b: usize) -> &str {
    line.get(a..b.min(line.len())).unwrap_or("").trim()
}

/// Residues whose atoms are all light ones, so that "CA" is an alpha carbon
/// however it is placed in its columns.
const STANDARD_RESIDUES: &[&str] = &[
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET",
    "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "HID", "HIE", "HIP", "CYX", "ASH", "GLH",
    "LYN", "ACE", "NME", "A", "C", "G", "U", "I", "DA", "DC", "DG", "DT", "DI", "HOH", "WAT",
    "TIP", "TIP3", "SOL",
];

/// The element of an atom: columns 77-78, else from the atom name.
fn label(line: &str) -> String {
    let given = columns(line, 76, 78);
    // Old files have the entry name and line numbers here.
    if !given.is_empty() && given.chars().all(|c| c.is_ascii_alphabetic()) {
        return given.to_string();
    }
    let raw = line.get(12..16.min(line.len())).unwrap_or("");
    // Ions as CHARMM and NAMD name them, atom and residue alike.
    if raw.trim() == columns(line, 17, 21) {
        let ion = match raw.trim() {
            "SOD" => "Na",
            "POT" => "K",
            "CAL" => "Ca",
            "CES" => "Cs",
            "CLA" => "Cl",
            "LIT" => "Li",
            "RUB" => "Rb",
            "BAR" => "Ba",
            _ => "",
        };
        if !ion.is_empty() {
            return ion.to_string();
        }
    }
    let name = raw.trim().trim_start_matches(|c: char| c.is_ascii_digit());
    let letters: String = name.chars().take_while(char::is_ascii_alphabetic).collect();
    let one: String = letters.chars().take(1).collect();
    // HG11, HD21, HE1: hydrogens of side chains, not mercury or helium.
    if one == "H" && name.contains(|c: char| c.is_ascii_digit()) {
        return one;
    }
    let residue = columns(line, 17, 21);
    // They are made of these alone, so "CA" there is a carbon.
    if columns(line, 0, 6) == "ATOM"
        && STANDARD_RESIDUES.contains(&residue)
        && matches!(one.as_str(), "H" | "C" | "N" | "O" | "S" | "P")
    {
        return one;
    }
    // A two-letter element starts in the first column of the name.
    let two: String = letters.chars().take(2).collect();
    if !raw.starts_with([' ', '0', '1', '2', '3', '4', '5', '6', '7', '8', '9'])
        && two.len() == 2
        && element::parse(&two).is_some()
    {
        return two;
    }
    one
}

/// `2+` or `1-` in columns 79-80.
fn formal_charge(line: &str) -> i64 {
    let mut chars = columns(line, 78, 80).chars();
    let (digit, sign) = (chars.next(), chars.next());
    let digit = digit.and_then(|c| c.to_digit(10)).map_or(0, i64::from);
    match sign {
        Some('+') => digit,
        Some('-') => -digit,
        _ => 0,
    }
}

/// The cell of a CRYST1 line, and whether its space group repeats the atoms.
fn unit_cell(line: &str) -> Res<Option<([Vec3; 3], bool)>> {
    let spans = [(6, 15), (15, 24), (24, 33), (33, 40), (40, 47), (47, 54)];
    let mut p = [0.0; 6];
    for (value, (a, b)) in p.iter_mut().zip(spans) {
        *value = number(columns(line, a, b))?;
    }
    // Structures that are no crystals carry this placeholder.
    if p[..3] == [1.0; 3] || p[..3] == [0.0; 3] {
        return Ok(None);
    }
    let group = columns(line, 55, 66);
    cell::from_parameters(p)
        .map(|c| Some((c, has_symmetry(Some(group), None))))
        .ok_or_else(|| "CRYST1 does not describe a cell".into())
}

#[derive(Default)]
struct Model {
    atoms: Vec<Atom>,
    charge: i64,
    /// Sites already taken, so that alternate locations count once.
    sites: HashSet<String>,
    /// The residue name of the first alternative at each place of a chain.
    residues: HashMap<String, String>,
    /// The state this model says it has.
    remark: Option<(Option<i64>, Option<i64>)>,
}

pub(super) fn read(lines: &[&str]) -> Res<Vec<Frame>> {
    let mut models: Vec<Model> = Vec::new();
    let mut model = Model::default();
    let mut cell = None;
    let mut name = String::new();
    let mut remark = None;
    // Which directions are periodic, in files written here.
    let mut pbc = None;
    let mut inside = false;
    for (k, &line) in lines.iter().enumerate() {
        let record = columns(line, 0, 6);
        match record {
            "ATOM" | "HETATM" => {
                let at = |e: String| format!("line {}: {e}", k + 1);
                let alt = line.get(16..17).unwrap_or(" ");
                if alt != " " {
                    // Chain, number and insertion code: the residue itself may
                    // differ between the alternatives.
                    let place = line.get(21..27).unwrap_or("");
                    let residue = columns(line, 17, 21);
                    let site = format!("{}|{place}", columns(line, 12, 16));
                    let kept = model.residues.entry(place.to_string());
                    let other = *kept.or_insert_with(|| residue.to_string()) != residue;
                    if other || !model.sites.insert(site) {
                        continue;
                    }
                }
                let xyz = [
                    columns(line, 30, 38),
                    columns(line, 38, 46),
                    columns(line, 46, 54),
                ];
                model.atoms.push(atom(&label(line), &xyz).map_err(at)?);
                model.charge = model.charge.saturating_add(formal_charge(line));
            }
            "ENDMDL" | "END" => {
                if !model.atoms.is_empty() {
                    models.push(std::mem::take(&mut model));
                } else {
                    model = Model::default();
                }
                inside = false;
            }
            "MODEL" => inside = true,
            "CRYST1" => cell = unit_cell(line)?,
            "TITLE" if name.is_empty() => name = columns(line, 10, 80).to_string(),
            "REMARK" => {
                let own = if inside {
                    &mut model.remark
                } else {
                    &mut remark
                };
                *own = own.or_else(|| state_words(line));
                pbc = pbc.or_else(|| pbc_flags(line));
            }
            _ => {}
        }
    }
    if !model.atoms.is_empty() {
        models.push(model);
    }
    Ok(models
        .into_iter()
        .map(|m| {
            let (q, mult) = m.remark.or(remark).unwrap_or_default();
            let q = q.unwrap_or(m.charge).clamp(-1000, 1000) as i32;
            let wanted = mult.and_then(|x| u32::try_from(x).ok()).unwrap_or(1);
            let mult = fit_multiplicity(&m.atoms, q, wanted);
            let mut f = converted(m.atoms, &name, (q, mult));
            if let Some((vectors, crystal)) = cell {
                f.cell = Some(vectors);
                f.pbc = pbc.unwrap_or([!crystal; 3]);
            }
            f
        })
        .collect())
}

/// The length of a CRYST1 line whose numbers are within their columns.
const CRYST1_WIDTH: usize = 70;

/// A coordinate in its eight columns.
fn coordinate(x: f64) -> Res<String> {
    let s = format!("{x:8.3}");
    if s.len() > 8 {
        return Err(format!("{x:.1} does not fit the columns of a PDB file"));
    }
    Ok(s)
}

pub(super) fn write(frames: &[Frame], notes: &mut Vec<&'static str>) -> Res<String> {
    if frames.iter().any(|f| f.atoms.len() > 99_999) {
        return Err("a PDB file holds at most 99999 atoms".into());
    }
    let mut s = String::new();
    let many = frames.len() > 1;
    // Each model says its own state only if they differ.
    let shared = frames
        .windows(2)
        .all(|w| special_state(&w[0]) == special_state(&w[1]));
    if let Some(first) = frames.first() {
        let name: String = title(first).chars().take(70).collect();
        if !name.is_empty() {
            let _ = writeln!(s, "TITLE     {name}");
        }
        if let Some(state) = special_state(first).filter(|_| shared) {
            let _ = writeln!(s, "REMARK   1 {}", state_text(state));
        }
        if frames.iter().any(|f| title(f) != title(first)) {
            note(notes, "one title for all models");
        }
    }
    // One cell for the whole file.
    if frames.iter().any(|f| f.cell != frames[0].cell) {
        note(notes, "one cell for all models");
    }
    let first_cell = frames.first().and_then(standard_cell);
    if first_cell.is_none() && frames.first().is_some_and(|f| f.cell.is_some()) {
        note(notes, "the flat cell is not kept");
    }
    if let (Some(standard), Some(first_frame)) = (&first_cell, frames.first()) {
        let p = standard.parameters;
        let line = format!(
            "CRYST1{:9.3}{:9.3}{:9.3}{:7.2}{:7.2}{:7.2} P 1           1",
            p[0], p[1], p[2], p[3], p[4], p[5]
        );
        // Three and two decimals in fixed columns: it has to read back.
        match unit_cell(&line) {
            Ok(Some(_)) if line.len() == CRYST1_WIDTH => {
                let _ = writeln!(s, "{line}");
                if first_frame.pbc != [true; 3] {
                    let flags = first_frame.pbc.map(|p| if p { "T" } else { "F" });
                    let _ = writeln!(s, "REMARK   1 pbc=\"{}\"", flags.join(" "));
                    note(
                        notes,
                        "other programs read the cell as periodic in all directions",
                    );
                }
            }
            Ok(None) => note(notes, "a PDB file takes this cell for none"),
            _ => return Err("the cell does not fit the columns of a PDB file".into()),
        }
    }
    note(notes, "3 decimals; residue names are not kept");
    for (m, f) in frames.iter().enumerate() {
        if many {
            let _ = writeln!(s, "MODEL     {:4}", (m + 1) % 10_000);
        }
        if let Some(state) = special_state(f).filter(|_| !shared) {
            let _ = writeln!(s, "REMARK   1 {}", state_text(state));
        }
        // Positions are written in the standard orientation of the cell.
        let standard = standard_cell(f);
        for (i, a) in f.atoms.iter().enumerate() {
            let pos = standard.as_ref().map_or(a.pos, |s| {
                let ([x, y, z], c) = (s.fractional[i], s.vectors);
                c[0] * x + c[1] * y + c[2] * z
            });
            let symbol = if a.z == 0 {
                "X".to_string()
            } else {
                element::symbol(a.z).to_ascii_uppercase()
            };
            let numbered = format!("{symbol}{}", i + 1);
            let atom_name = if numbered.len() > 3 {
                symbol.clone()
            } else {
                numbered
            };
            // One-letter elements start in the second column of the name.
            let atom_name = if symbol.len() == 1 {
                format!(" {atom_name:<3}")
            } else {
                format!("{atom_name:<4}")
            };
            let _ = writeln!(
                s,
                "HETATM{:5} {atom_name} MOL A   1    {}{}{}  1.00  0.00          {symbol:>2}",
                i + 1,
                coordinate(pos.x)?,
                coordinate(pos.y)?,
                coordinate(pos.z)?,
            );
        }
        if many {
            s.push_str("ENDMDL\n");
        }
    }
    s.push_str("END\n");
    Ok(s)
}

// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! MDL mol and SDF files: V2000 and V3000.

use std::collections::HashMap;
use std::fmt::Write;

use super::{
    atom, converted, element_of, fit_multiplicity, note, number, special_state, state_text,
    state_words, table_bonds, title, Res, Template,
};
use crate::element;
use crate::mol::{Atom, Frame};

/// A property line of a V2000 record and how it sets a mark.
type SetMark = (&'static str, fn(&mut Marks, i64));
/// A property line of a V2000 record and the mark it says.
type GetMark = (&'static str, fn(&Marks) -> i64);

/// What a record says about an atom beyond element and position.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct Marks {
    /// Formal charge.
    pub charge: i64,
    /// Mass number of a given isotope, 0 for none.
    pub isotope: i64,
    /// Radical code: 1 singlet, 2 doublet, 3 triplet, 0 none.
    pub radical: i64,
}

/// What a record holds that a frame does not, to be written back.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(super) struct Record {
    /// Of each atom its element and marks; `None` for an atom not from the file.
    pub atoms: Vec<Option<(u8, Marks)>>,
    /// The data fields of an SDF record.
    pub data: String,
    /// The bonds of the file, with the atoms they belong to.
    pub table: Option<Table>,
    pub had_bonds: bool,
}

/// The bond table of a record. It holds while the atoms are as they were.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(super) struct Table {
    pub atoms: Vec<(u8, [i64; 3])>,
    pub bonds: Vec<(usize, usize, u8)>,
}

/// Elements and positions, to the four decimals of a V2000 file.
fn fingerprint(atoms: &[Atom]) -> Vec<(u8, [i64; 3])> {
    let round = |x: f64| (x * 1e4).round() as i64;
    atoms
        .iter()
        .map(|a| (a.z, [round(a.pos.x), round(a.pos.y), round(a.pos.z)]))
        .collect()
}

/// The bonds a record lists; `None` if one is not a plain bond (types 1 to 4).
fn bonds_of(record: &[&str], n: usize) -> Option<Vec<(usize, usize, u8)>> {
    let bond = |a: Option<usize>, b: Option<usize>, order: Option<u8>| {
        let (a, b) = (a?.checked_sub(1)?, b?.checked_sub(1)?);
        let order = order.filter(|o| (1..=4).contains(o))?;
        (a < n && b < n && a != b).then_some((a.min(b), a.max(b), order))
    };
    if record[3].contains("V3000") {
        let lines = v3000_lines(record);
        // Bonds name atoms by their number, which need not be their place.
        let mut place = HashMap::new();
        for (k, l) in lines
            .iter()
            .skip_while(|l| l.split_whitespace().ne(["BEGIN", "ATOM"]))
            .skip(1)
            .take(n)
            .enumerate()
        {
            let id: usize = l.split_whitespace().next()?.parse().ok()?;
            if place.insert(id, k + 1).is_some() {
                return None;
            }
        }
        return lines
            .iter()
            .skip_while(|l| l.split_whitespace().ne(["BEGIN", "BOND"]))
            .skip(1)
            .take_while(|l| l.split_whitespace().ne(["END", "BOND"]))
            .map(|l| {
                let f: Vec<&str> = l.split_whitespace().collect();
                let at = |k: usize| place.get(&f.get(k)?.parse().ok()?).copied();
                bond(at(2), at(3), f.get(1).and_then(|x| x.parse().ok()))
            })
            .collect();
    }
    let field = |l: &str, k: usize| l.get(k..(k + 3).min(l.len()))?.trim().parse().ok();
    let m: usize = field(record[3], 3)?;
    record
        .get(4 + n..4 + n + m)?
        .iter()
        .map(|l| {
            bond(
                field(l, 0),
                field(l, 3),
                field(l, 6).map(|o| o.min(255) as u8),
            )
        })
        .collect()
}

/// (atom index from 0, value) of each pair of a property line.
fn pairs(rest: &str) -> impl Iterator<Item = (usize, i64)> + '_ {
    let mut words = rest.split_whitespace().skip(1);
    std::iter::from_fn(move || {
        let atom: usize = words.next()?.parse().ok()?;
        let value = words.next()?.parse().ok()?;
        Some((atom.checked_sub(1)?, value))
    })
}

/// The marks and data fields of every record, in the order the frames are read.
pub(super) fn records(lines: &[&str]) -> Res<Vec<Record>> {
    let mut out = Vec::new();
    for record in split(lines) {
        let frame = read_record(record)?;
        let mut marks = vec![Marks::default(); frame.atoms.len()];
        let end = record.iter().position(|l| l.starts_with("M  END"));
        let v3000 = record[3].contains("V3000");
        if v3000 {
            let lines = v3000_lines(record);
            let atoms = lines
                .iter()
                .skip_while(|l| l.split_whitespace().ne(["BEGIN", "ATOM"]))
                .skip(1)
                .take(marks.len());
            for (m, line) in marks.iter_mut().zip(atoms) {
                for p in line.split_whitespace().skip(6) {
                    let value = |key| p.strip_prefix(key).and_then(|v: &str| v.parse().ok());
                    if let Some(q) = value("CHG=") {
                        m.charge = q;
                    } else if let Some(mass) = value("MASS=") {
                        m.isotope = mass;
                    } else if let Some(code) = value("RAD=") {
                        m.radical = code;
                    }
                }
                if let Some(mass) = named_isotope(line.split_whitespace().nth(1)) {
                    m.isotope = mass;
                }
            }
        } else {
            let listed = record.iter().any(|l| l.starts_with("M  CHG"));
            let isotopes = record.iter().any(|l| l.starts_with("M  ISO"));
            for (i, m) in marks.iter_mut().enumerate() {
                let (_, q) = v2000_atom(record[4 + i])?;
                m.charge = if listed { 0 } else { q };
                if !isotopes {
                    m.isotope = mass_difference(record[4 + i], frame.atoms[i].z);
                }
                if let Some(mass) = named_isotope(record[4 + i].split_whitespace().nth(3)) {
                    m.isotope = mass;
                }
            }
            for line in record.iter().skip(4 + marks.len()) {
                let kinds: [SetMark; 3] = [
                    ("M  CHG", |m, v| m.charge = v),
                    ("M  ISO", |m, v| m.isotope = v),
                    ("M  RAD", |m, v| m.radical = v),
                ];
                let set = kinds
                    .iter()
                    .find_map(|&(name, set)| Some((line.strip_prefix(name)?, set)));
                if let Some((rest, set)) = set {
                    for (i, value) in pairs(rest) {
                        if let Some(m) = marks.get_mut(i) {
                            set(m, value);
                        }
                    }
                }
            }
        }
        let data = end.map_or_else(String::new, |k| {
            record[k + 1..].iter().map(|l| format!("{l}\n")).collect()
        });
        let table = bonds_of(record, frame.atoms.len())
            .filter(|b| !b.is_empty())
            .map(|bonds| Table {
                atoms: fingerprint(&frame.atoms),
                bonds,
            });
        out.push(Record {
            atoms: frame
                .atoms
                .iter()
                .zip(marks)
                .map(|(a, m)| Some((a.z, m)))
                .collect(),
            data: if data.trim().is_empty() {
                String::new()
            } else {
                data
            },
            had_bonds: table.is_some(),
            table,
        });
    }
    Ok(out)
}

/// The mass number an atom line gives as a difference to the usual one, 0 for
/// none. Such a line without `M  ISO` is found in older files.
fn mass_difference(line: &str, z: u8) -> i64 {
    let usual = match z {
        1 => 1,
        5 => 11,
        6 => 12,
        7 => 14,
        8 => 16,
        9 => 19,
        14 => 28,
        15 => 31,
        16 => 32,
        17 => 35,
        35 => 80,
        53 => 127,
        _ => return 0,
    };
    let difference = line.get(34..36).and_then(|d| d.trim().parse::<i64>().ok());
    match difference {
        Some(d @ (-3..=-1 | 1..=4)) => usual + d,
        _ => 0,
    }
}

/// `D` and `T` are hydrogen with a mass of its own.
fn named_isotope(symbol: Option<&str>) -> Option<i64> {
    match symbol? {
        "D" => Some(2),
        "T" => Some(3),
        _ => None,
    }
}

/// Numbers of a `M  CHG` / `M  RAD` line: the values of the (atom, value) pairs.
fn property_values(rest: &str) -> impl Iterator<Item = i64> + '_ {
    rest.split_whitespace()
        .skip(1)
        .skip(1)
        .step_by(2)
        .filter_map(|x| x.parse().ok())
}

/// Unpaired electrons of the radical codes (singlet, doublet, triplet).
fn unpaired(code: i64) -> i64 {
    match code {
        2 => 1,
        3 => 2,
        _ => 0,
    }
}

struct State {
    charge: i64,
    unpaired: i64,
}

impl State {
    fn frame(&self, atoms: Vec<Atom>, name: &str, comment: &str) -> Frame {
        let clamp = |x: i64| x.clamp(-1000, 1000) as i32;
        let (mut charge, mut mult) = (clamp(self.charge), None);
        // Our own files state the total charge in the comment line.
        if let Some((q, m)) = state_words(comment) {
            charge = q.map_or(charge, clamp);
            mult = m.and_then(|m| u32::try_from(m).ok());
        }
        let wanted = mult.unwrap_or(self.unpaired.clamp(0, 999) as u32 + 1);
        let mult = fit_multiplicity(&atoms, charge, wanted);
        converted(atoms, name, (charge, mult))
    }
}

/// An atom line of V2000: by blanks, or by the fixed columns when large
/// coordinates fill them completely.
fn v2000_atom(line: &str) -> Res<(Atom, i64)> {
    // Old charge codes of the atom block: 1 is +3, ... 7 is -3, 4 a radical.
    let code = |s: Option<&str>| match s.and_then(|s| s.trim().parse::<i64>().ok()) {
        Some(c @ 1..=3) => 4 - c,
        Some(c @ 5..=7) => 4 - c,
        _ => 0,
    };
    let f: Vec<&str> = line.split_whitespace().collect();
    if f.len() >= 4
        && number(f[0]).and(number(f[1])).and(number(f[2])).is_ok()
        && element_of(f[3]).is_ok()
    {
        return Ok((atom(f[3], &f[0..3])?, code(f.get(5).copied())));
    }
    let bad = || format!("bad mol atom line: {line:?}");
    let field = |a: usize, b: usize| line.get(a..b).map(str::trim).ok_or_else(bad);
    let a = atom(
        field(31, 34)?,
        &[field(0, 10)?, field(10, 20)?, field(20, 30)?],
    )?;
    Ok((a, code(line.get(36..39))))
}

fn read_v2000(record: &[&str]) -> Res<Frame> {
    // Three columns each; some writers separate by blanks instead.
    let n: usize = record[3]
        .get(0..3)
        .and_then(|s| s.trim().parse().ok())
        .or_else(|| record[3].split_whitespace().next()?.parse().ok())
        .ok_or("bad mol counts line")?;
    if record.len() < 4 + n {
        return Err("truncated mol atom block".into());
    }
    let mut atoms = Vec::with_capacity(n);
    let mut old_charge = 0i64;
    for line in &record[4..4 + n] {
        let (a, q) = v2000_atom(line)?;
        atoms.push(a);
        old_charge += q;
    }
    let mut state = State {
        charge: 0,
        unpaired: 0,
    };
    let mut listed = false;
    for line in &record[4 + n..] {
        if let Some(rest) = line.strip_prefix("M  CHG") {
            listed = true;
            for q in property_values(rest) {
                state.charge = state.charge.saturating_add(q);
            }
        } else if let Some(rest) = line.strip_prefix("M  RAD") {
            for code in property_values(rest) {
                state.unpaired = state.unpaired.saturating_add(unpaired(code));
            }
        }
    }
    // `M  CHG` lines replace the codes of the atom block.
    if !listed {
        state.charge = old_charge;
    }
    Ok(state.frame(atoms, record[0], record[2]))
}

/// Lines of a V3000 table, with continued lines (ending in "-") joined.
fn v3000_lines(record: &[&str]) -> Vec<String> {
    let mut lines: Vec<String> = Vec::new();
    let mut continued = false;
    for line in record {
        let Some(body) = line.strip_prefix("M  V30 ") else {
            continue;
        };
        let (body, more) = match body.strip_suffix('-') {
            Some(b) => (b, true),
            None => (body, false),
        };
        match lines.last_mut() {
            Some(last) if continued => last.push_str(body),
            _ => lines.push(body.to_string()),
        }
        continued = more;
    }
    lines
}

fn read_v3000(record: &[&str]) -> Res<Frame> {
    let lines = v3000_lines(record);
    let mut atoms = Vec::new();
    let mut state = State {
        charge: 0,
        unpaired: 0,
    };
    let mut inside = false;
    let mut announced = None;
    for line in &lines {
        let f: Vec<&str> = line.split_whitespace().collect();
        match f.as_slice() {
            ["COUNTS", n, ..] => announced = n.parse::<usize>().ok(),
            ["BEGIN", "ATOM"] => inside = true,
            ["END", "ATOM"] => break,
            [_, kind, x, y, z, _, rest @ ..] if inside => {
                atoms.push(atom(kind, &[x, y, z])?);
                for p in rest {
                    let value = |key| p.strip_prefix(key).and_then(|v: &str| v.parse().ok());
                    if let Some(q) = value("CHG=") {
                        state.charge = state.charge.saturating_add(q);
                    } else if let Some(code) = value("RAD=") {
                        state.unpaired = state.unpaired.saturating_add(unpaired(code));
                    }
                }
            }
            _ if inside => return Err(format!("bad V3000 atom line: {line:?}")),
            _ => {}
        }
    }
    if announced != Some(atoms.len()) {
        return Err("truncated V3000 atom block".into());
    }
    Ok(state.frame(atoms, record[0], record.get(2).copied().unwrap_or("")))
}

/// The records of a file, the blank ones left out.
fn split<'a, 'b>(lines: &'b [&'a str]) -> impl Iterator<Item = &'b [&'a str]> {
    lines
        .split(|l| l.trim() == "$$$$")
        .filter(|r| !r.iter().all(|l| l.trim().is_empty()))
}

fn read_record(record: &[&str]) -> Res<Frame> {
    if record.len() < 4 {
        return Err("truncated mol file".into());
    }
    if record[3].contains("V3000") {
        read_v3000(record)
    } else {
        read_v2000(record)
    }
}

pub(super) fn read(lines: &[&str]) -> Res<Vec<Frame>> {
    split(lines).map(read_record).collect()
}

fn record(
    s: &mut String,
    f: &Frame,
    kept: Option<&Record>,
    marks: &[Marks],
    notes: &mut Vec<&'static str>,
) {
    let mut bonds = table_bonds(f, notes);
    let table = kept
        .and_then(|r| r.table.as_ref())
        .filter(|t| t.atoms == fingerprint(&f.atoms));
    if let Some(table) = table {
        bonds.clone_from(&table.bonds);
    } else if kept.is_some_and(|r| r.had_bonds) {
        note(notes, "bonds and their orders from the new geometry");
    }
    let state = special_state(f);
    let comment = state.map(state_text).unwrap_or_default();
    // Charges of atoms are written while they add up to the charge of the whole.
    let total = f.state.map_or(0, |(q, _)| i64::from(q));
    let listed: i64 = marks.iter().map(|m| m.charge).sum();
    let charges = listed == total && marks.iter().any(|m| m.charge != 0);
    if !charges {
        if marks.iter().any(|m| m.charge != 0) {
            note(
                notes,
                "charges of atoms do not add up to the total: not kept",
            );
        }
        if total != 0 {
            note(notes, "total charge kept in the comment line only");
        }
    }
    let _ = writeln!(s, "{}\n  tuimoledit        3D\n{comment}", title(f));
    let n = f.atoms.len();
    let wide = f.atoms.iter().any(|a| {
        [a.pos.x, a.pos.y, a.pos.z]
            .iter()
            .any(|x| x.abs() >= 9999.0)
    });
    if n > 999 || bonds.len() > 999 || wide {
        let _ = writeln!(s, "  0  0  0     0  0            999 V3000");
        let _ = writeln!(s, "M  V30 BEGIN CTAB");
        let _ = writeln!(s, "M  V30 COUNTS {n} {} 0 0 0", bonds.len());
        let _ = writeln!(s, "M  V30 BEGIN ATOM");
        for (i, a) in f.atoms.iter().enumerate() {
            let _ = write!(
                s,
                "M  V30 {} {} {:.6} {:.6} {:.6} 0",
                i + 1,
                symbol(a.z),
                a.pos.x,
                a.pos.y,
                a.pos.z
            );
            let m = marks.get(i).copied().unwrap_or_default();
            let charge = if charges { m.charge } else { 0 };
            for (key, value) in [("CHG", charge), ("MASS", m.isotope), ("RAD", m.radical)] {
                if value != 0 {
                    let _ = write!(s, " {key}={value}");
                }
            }
            s.push('\n');
        }
        let _ = writeln!(s, "M  V30 END ATOM");
        if !bonds.is_empty() {
            let _ = writeln!(s, "M  V30 BEGIN BOND");
            for (k, &(i, j, order)) in bonds.iter().enumerate() {
                let _ = writeln!(s, "M  V30 {} {} {} {}", k + 1, order, i + 1, j + 1);
            }
            let _ = writeln!(s, "M  V30 END BOND");
        }
        let _ = writeln!(s, "M  V30 END CTAB");
    } else {
        let _ = writeln!(
            s,
            "{n:>3}{:>3}  0  0  0  0  0  0  0  0999 V2000",
            bonds.len()
        );
        for a in &f.atoms {
            let p = a.pos;
            let _ = writeln!(
                s,
                "{:>10.4}{:>10.4}{:>10.4} {:<3} 0  0  0  0  0  0  0  0  0  0  0  0",
                p.x,
                p.y,
                p.z,
                symbol(a.z)
            );
        }
        for (i, j, order) in bonds {
            let _ = writeln!(s, "{:>3}{:>3}{:>3}  0", i + 1, j + 1, order);
        }
        let kinds: [GetMark; 3] = [
            ("CHG", |m| m.charge),
            ("ISO", |m| m.isotope),
            ("RAD", |m| m.radical),
        ];
        for (name, of) in kinds {
            if name == "CHG" && !charges {
                continue;
            }
            let pairs: Vec<(usize, i64)> = (marks.iter().enumerate())
                .map(|(i, m)| (i + 1, of(m)))
                .filter(|p| p.1 != 0)
                .collect();
            // Eight pairs to a line.
            for line in pairs.chunks(8) {
                let _ = write!(s, "M  {name}{:>3}", line.len());
                for (atom, value) in line {
                    let _ = write!(s, "{atom:>4}{value:>4}");
                }
                s.push('\n');
            }
        }
    }
    let _ = writeln!(s, "M  END");
}

fn symbol(z: u8) -> &'static str {
    if z == 0 {
        "*"
    } else {
        element::symbol(z)
    }
}

pub(super) fn write(
    frames: &[Frame],
    sdf: bool,
    template: Option<&Template>,
    notes: &mut Vec<&'static str>,
) -> String {
    let mut s = String::new();
    for (k, f) in frames.iter().enumerate() {
        let kept = Template::record(template, k, f, notes);
        let marks = kept.map_or_else(Vec::new, |r| marks_of(r, f, notes));
        record(&mut s, f, kept, &marks, notes);
        let data = kept.map_or("", |r| &r.data);
        if sdf {
            s.push_str(data);
            s.push_str("$$$$\n");
        } else if !data.is_empty() {
            note(notes, "data fields are not kept (save as .sdf)");
        }
    }
    s
}

/// The marks of each atom of `f`, as far as the element is still the same.
fn marks_of(r: &Record, f: &Frame, notes: &mut Vec<&'static str>) -> Vec<Marks> {
    f.atoms
        .iter()
        .enumerate()
        .map(|(i, a)| match r.atoms.get(i).copied().flatten() {
            Some((z, m)) if z == a.z => m,
            Some((_, m)) if m != Marks::default() => {
                note(
                    notes,
                    "charges and isotopes of changed elements are not kept",
                );
                Marks::default()
            }
            _ => Marks::default(),
        })
        .collect()
}

// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Crystallographic Information Files: cell, sites and symmetry operations.

use std::collections::{HashMap, HashSet};
use std::fmt::Write;

use super::{
    converted, element_of, fit_multiplicity, has_symmetry, note, number, special_state,
    standard_cell, state_text, state_words, title, Res, MAX_ATOMS,
};
use crate::cell;
use crate::element;
use crate::geom::{v3, Vec3};
use crate::mol::{Atom, Frame};

/// A word of the file; quoted words are never names or keywords.
struct Token<'a> {
    text: &'a str,
    quoted: bool,
}

fn tokens(text: &str) -> Vec<Token<'_>> {
    let mut out = Vec::new();
    let mut offset = 0;
    let mut block: Option<usize> = None;
    for raw in text.split_inclusive('\n') {
        let start = offset;
        offset += raw.len();
        let line = raw.trim_end_matches(['\n', '\r']);
        // A text field runs between lines that start with a semicolon.
        if let Some(from) = block {
            if line.starts_with(';') {
                out.push(Token {
                    text: &text[from..start],
                    quoted: true,
                });
                block = None;
            }
            continue;
        }
        if line.starts_with(';') {
            block = Some(start + 1);
            continue;
        }
        let mut chars = line.char_indices().peekable();
        while let Some(&(i, c)) = chars.peek() {
            if c.is_whitespace() {
                chars.next();
            } else if c == '#' {
                break;
            } else if c == '\'' || c == '"' {
                chars.next();
                let mut end = line.len();
                // A quote closes only before a blank or at the end.
                while let Some((j, d)) = chars.next() {
                    if d == c && chars.peek().is_none_or(|&(_, e)| e.is_whitespace()) {
                        end = j;
                        break;
                    }
                }
                out.push(Token {
                    text: &line[i + 1..end],
                    quoted: true,
                });
            } else {
                let mut end = line.len();
                for (j, d) in chars.by_ref() {
                    if d.is_whitespace() {
                        end = j;
                        break;
                    }
                }
                out.push(Token {
                    text: &line[i..end],
                    quoted: false,
                });
            }
        }
    }
    out
}

#[derive(Default)]
struct Block<'a> {
    name: &'a str,
    items: Vec<(String, &'a str)>,
    loops: Vec<(Vec<String>, Vec<&'a str>)>,
}

impl<'a> Block<'a> {
    fn item(&self, names: &[&str]) -> Option<&'a str> {
        names.iter().find_map(|n| {
            self.items
                .iter()
                .find(|(k, _)| k == n)
                .map(|&(_, v)| v)
                .filter(|v| !matches!(*v, "?" | "."))
        })
    }

    /// The values of the loop column with one of these names.
    fn column(&self, names: &[&str]) -> Option<Vec<&'a str>> {
        for name in names {
            for (tags, values) in &self.loops {
                if let Some(k) = tags.iter().position(|t| t == name) {
                    return Some(values.iter().skip(k).step_by(tags.len()).copied().collect());
                }
            }
            if let Some(v) = self.item(&[name]) {
                return Some(vec![v]);
            }
        }
        None
    }
}

fn blocks<'a>(tokens: &[Token<'a>]) -> Res<Vec<Block<'a>>> {
    let tag = |t: &Token| !t.quoted && t.text.starts_with('_');
    let keyword = |t: &Token| {
        let lower = |p: &str| {
            t.text
                .get(..p.len())
                .is_some_and(|s| s.eq_ignore_ascii_case(p))
        };
        !t.quoted && (lower("data_") || lower("loop_") || lower("save_"))
    };
    // Names compare without case; old files use "." for "_" after the category.
    let name = |s: &str| s.to_ascii_lowercase().replace('.', "_");
    let mut out: Vec<Block> = Vec::new();
    let mut i = 0;
    while i < tokens.len() {
        let t = &tokens[i];
        i += 1;
        if out.is_empty() {
            out.push(Block::default());
        }
        let Some(block) = out.last_mut() else {
            continue;
        };
        if tag(t) {
            if let Some(v) = tokens.get(i).filter(|v| !tag(v) && !keyword(v)) {
                block.items.push((name(t.text), v.text));
                i += 1;
            }
        } else if keyword(t) && t.text.len() >= 5 && t.text[..5].eq_ignore_ascii_case("data_") {
            out.push(Block {
                name: &t.text[5..],
                ..Block::default()
            });
        } else if keyword(t) && t.text.eq_ignore_ascii_case("loop_") {
            let mut tags = Vec::new();
            while let Some(h) = tokens.get(i).filter(|h| tag(h)) {
                tags.push(name(h.text));
                i += 1;
            }
            let mut values = Vec::new();
            while let Some(v) = tokens.get(i).filter(|v| !tag(v) && !keyword(v)) {
                values.push(v.text);
                i += 1;
            }
            if tags.is_empty() || values.len() % tags.len() != 0 {
                return Err("a loop of the CIF has an incomplete row".into());
            }
            block.loops.push((tags, values));
        }
    }
    Ok(out)
}

/// A CIF number, whose standard uncertainty in parentheses is dropped.
fn value(s: &str) -> Res<f64> {
    number(s.split('(').next().unwrap_or(""))
}

/// One symmetry operation: rows of a matrix and a translation.
type Operation = [([f64; 3], f64); 3];

/// "-x+1/2, y, z-x" and the like.
fn operation(s: &str) -> Option<Operation> {
    let mut out: Operation = Default::default();
    let mut parts = s.split(',');
    for row in &mut out {
        let part: String = parts
            .next()?
            .chars()
            .filter(|c| !c.is_whitespace())
            .collect();
        let mut chars = part.chars().peekable();
        let mut any = false;
        while chars.peek().is_some() {
            let mut sign = 1.0;
            while let Some(&c @ ('+' | '-')) = chars.peek() {
                if c == '-' {
                    sign = -sign;
                }
                chars.next();
            }
            let mut digits = String::new();
            while let Some(&c) = chars.peek() {
                if !(c.is_ascii_digit() || c == '.' || c == '/') {
                    break;
                }
                digits.push(c);
                chars.next();
            }
            let factor = match digits.split_once('/') {
                _ if digits.is_empty() => None,
                Some((a, b)) => Some(a.parse::<f64>().ok()? / b.parse::<f64>().ok()?),
                None => Some(digits.parse::<f64>().ok()?),
            };
            if chars.peek() == Some(&'*') {
                chars.next();
            }
            let axis = match chars.peek().map(char::to_ascii_lowercase) {
                Some('x') => Some(0),
                Some('y') => Some(1),
                Some('z') => Some(2),
                Some('+' | '-') | None => None,
                Some(_) => return None,
            };
            match axis {
                Some(k) => {
                    chars.next();
                    row.0[k] += sign * factor.unwrap_or(1.0);
                }
                None => row.1 += sign * factor?,
            }
            any = true;
        }
        if !any || !row.1.is_finite() || row.0.iter().any(|x| !x.is_finite()) {
            return None;
        }
    }
    parts.next().is_none().then_some(out)
}

/// The element of a site: its type symbol ("Fe2+"), else its label ("Fe1A").
fn site_element(kind: &str) -> Res<u8> {
    let letters: String = kind.chars().take_while(char::is_ascii_alphabetic).collect();
    let two: String = letters.chars().take(2).collect();
    element_of(&two).or_else(|e| {
        let one: String = letters.chars().take(1).collect();
        element_of(&one).map_err(|_| e)
    })
}

/// The atoms of one model and the sum of their formal charges.
#[derive(Default)]
struct Model<'a> {
    number: &'a str,
    atoms: Vec<Atom>,
    charge: i64,
}

/// One frame for each model of a block (mmCIF files of NMR structures hold
/// many), with the charge its atoms state.
fn structure(b: &Block) -> Res<Vec<(Frame, i64)>> {
    let labels = b.column(&["_atom_site_type_symbol", "_atom_site_label"]);
    let three = |names: [&str; 3]| -> Option<[Vec<&str>; 3]> {
        Some([
            b.column(&[names[0]])?,
            b.column(&[names[1]])?,
            b.column(&[names[2]])?,
        ])
    };
    let fractional = three([
        "_atom_site_fract_x",
        "_atom_site_fract_y",
        "_atom_site_fract_z",
    ]);
    let cartesian = three([
        "_atom_site_cartn_x",
        "_atom_site_cartn_y",
        "_atom_site_cartn_z",
    ]);
    let is_fractional = fractional.is_some();
    let Some(coords) = fractional.or(cartesian) else {
        return Ok(Vec::new());
    };
    let labels = labels.ok_or("CIF sites without element names")?;
    if coords.iter().any(|c| c.len() != labels.len()) {
        return Err("CIF site columns differ in length".into());
    }

    let lengths = ["_cell_length_a", "_cell_length_b", "_cell_length_c"];
    let angles = ["_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma"];
    let vectors = if lengths.iter().all(|n| b.item(&[n]).is_some()) {
        let mut p = [90.0; 6];
        for (k, name) in lengths.iter().chain(&angles).enumerate() {
            if let Some(v) = b.item(&[name]) {
                p[k] = value(v)?;
            }
        }
        // Structures that are no crystals carry a cell of 1 1 1.
        if p[..3] == [1.0; 3] && !is_fractional {
            None
        } else {
            Some(cell::from_parameters(p).ok_or("the CIF cell is impossible")?)
        }
    } else {
        None
    };
    if is_fractional && vectors.is_none() {
        return Err("CIF with fractional coordinates but no cell".into());
    }

    let mut operations = Vec::new();
    for text in b
        .column(&[
            "_space_group_symop_operation_xyz",
            "_symmetry_equiv_pos_as_xyz",
        ])
        .unwrap_or_default()
    {
        operations.push(operation(text).ok_or_else(|| format!("bad symmetry operation {text:?}"))?);
    }
    let symmetric = has_symmetry(
        b.item(&[
            "_symmetry_space_group_name_h-m",
            "_space_group_name_h-m_alt",
        ]),
        b.item(&["_symmetry_int_tables_number", "_space_group_it_number"]),
    );
    // Cartesian positions need no operations; fractional ones are incomplete.
    if operations.is_empty() && symmetric && is_fractional {
        return Err("the CIF names a space group but lists no symmetry operations".into());
    }
    let identity: Operation = [
        ([1.0, 0.0, 0.0], 0.0),
        ([0.0, 1.0, 0.0], 0.0),
        ([0.0, 0.0, 1.0], 0.0),
    ];
    let expand = is_fractional && operations.iter().any(|o| *o != identity);
    if operations.len() > 1024 || labels.len().saturating_mul(operations.len().max(1)) > MAX_ATOMS {
        return Err("too many symmetry copies in the CIF".into());
    }

    // The columns mmCIF adds: models, alternative positions, formal charges.
    let optional = |name: &str| b.column(&[name]).filter(|c| c.len() == labels.len());
    let numbers = optional("_atom_site_pdbx_pdb_model_num");
    let alternates = optional("_atom_site_label_alt_id");
    let charges = optional("_atom_site_pdbx_formal_charge");
    let site: Vec<Vec<&str>> = [
        "_atom_site_label_asym_id",
        "_atom_site_auth_seq_id",
        "_atom_site_label_seq_id",
        "_atom_site_pdbx_pdb_ins_code",
        "_atom_site_label_atom_id",
    ]
    .iter()
    .filter_map(|n| optional(n))
    .collect();
    let mut taken: HashSet<Vec<&str>> = HashSet::new();
    // Disorder: of groups that exclude each other the first one is kept.
    let groups = optional("_atom_site_disorder_group");
    let assemblies = optional("_atom_site_disorder_assembly");
    let part = |i: usize| -> Option<(&str, &str)> {
        let g = groups.as_ref()?[i];
        let a = assemblies.as_ref().map_or("", |a| a[i]);
        let a = if matches!(a, "." | "?") { "" } else { a };
        (!matches!(g, "." | "?" | "0")).then_some((a, g))
    };
    let mut parts: Vec<((&str, &str), Vec<Vec3>)> = Vec::new();
    for i in (0..labels.len()).filter(|_| groups.is_some()) {
        let Some(key) = part(i) else { continue };
        let f = [
            value(coords[0][i])?,
            value(coords[1][i])?,
            value(coords[2][i])?,
        ];
        let p = match vectors {
            Some(c) if is_fractional => c[0] * f[0] + c[1] * f[1] + c[2] * f[2],
            _ => v3(f[0], f[1], f[2]),
        };
        match parts.iter_mut().find(|(k, _)| *k == key) {
            Some((_, at)) => at.push(p),
            None => parts.push((key, vec![p])),
        }
    }
    let two = parts.len() == 2;
    let mut chosen: Vec<((&str, &str), Vec<Vec3>)> = Vec::new();
    for (key, at) in parts {
        // Without assemblies, a second pair of groups may be disorder at
        // another place: only groups on top of each other are alternatives.
        let excluded = chosen.iter().any(|(k, other)| {
            k.0 == key.0
                && (!key.0.is_empty()
                    || two
                    || at
                        .iter()
                        .any(|&p| other.iter().any(|&q| (p - q).norm() < 1.2)))
        });
        if !excluded {
            chosen.push((key, at));
        }
    }
    let mut models: Vec<Model> = Vec::new();
    let mut of_number: HashMap<&str, usize> = HashMap::new();
    let mut total = 0usize;

    for (i, label) in labels.iter().enumerate() {
        let number = numbers.as_ref().map_or("", |n| n[i]);
        if part(i).is_some_and(|key| !chosen.iter().any(|(k, _)| *k == key)) {
            continue;
        }
        // An atom listed at several places counts once.
        if alternates
            .as_ref()
            .is_some_and(|a| !matches!(a[i], "." | "?"))
        {
            let key = std::iter::once(number)
                .chain(site.iter().map(|c| c[i]))
                .collect();
            if !taken.insert(key) {
                continue;
            }
        }
        let z = site_element(label)?;
        let p = [
            value(coords[0][i])?,
            value(coords[1][i])?,
            value(coords[2][i])?,
        ];
        let to_pos = |f: [f64; 3]| -> Vec3 {
            match vectors {
                Some(c) if is_fractional => c[0] * f[0] + c[1] * f[1] + c[2] * f[2],
                _ => v3(f[0], f[1], f[2]),
            }
        };
        let k = *of_number.entry(number).or_insert_with(|| {
            models.push(Model {
                number,
                ..Model::default()
            });
            models.len() - 1
        });
        let model = &mut models[k];
        let charge = charges.as_ref().and_then(|c| c[i].parse::<i64>().ok());
        model.charge = model.charge.saturating_add(charge.unwrap_or(0));
        if !expand {
            model.atoms.push(Atom { z, pos: to_pos(p) });
            total += 1;
            continue;
        }
        // Images of one site; those on a symmetry element coincide.
        let mut images: Vec<[f64; 3]> = Vec::new();
        for op in &operations {
            let q: [f64; 3] = std::array::from_fn(|k| {
                let (row, t) = op[k];
                let x = row[0] * p[0] + row[1] * p[1] + row[2] * p[2] + t;
                let x = x - x.floor();
                if x > 1.0 - 1e-6 {
                    0.0
                } else {
                    x
                }
            });
            let same = images.iter().any(|r| {
                let d: [f64; 3] = std::array::from_fn(|k| (q[k] - r[k]) - (q[k] - r[k]).round());
                to_pos(d).norm() < 0.2
            });
            if !same {
                images.push(q);
                model.atoms.push(Atom { z, pos: to_pos(q) });
                total += 1;
            }
        }
        if total > MAX_ATOMS {
            return Err("too many symmetry copies in the CIF".into());
        }
    }
    let pbc = b.item(&["_tuimoledit_pbc"]).map(|v| {
        let flags: Vec<bool> = v.split_whitespace().map(|x| x == "T").collect();
        <[bool; 3]>::try_from(flags).unwrap_or([true; 3])
    });
    // Positions from a crystal entry are its asymmetric unit only.
    let pbc = pbc.unwrap_or([!(symmetric && !is_fractional); 3]);
    // The names our writer invents are not titles.
    let name = if b.name.starts_with("structure_") {
        ""
    } else {
        b.name
    };
    Ok(models
        .into_iter()
        .filter(|m| !m.atoms.is_empty())
        .map(|m| {
            let title = if m.number.is_empty() || m.number == "1" {
                name.to_string()
            } else {
                format!("{name} model {}", m.number)
            };
            let mut f = converted(m.atoms, &title, (0, 1));
            f.cell = vectors;
            if vectors.is_some() {
                f.pbc = pbc;
            }
            (f, m.charge)
        })
        .collect())
}

pub(super) fn read(text: &str) -> Res<Vec<Frame>> {
    // Charge and multiplicity of our own files are kept in a comment.
    let states: Vec<_> = text
        .split("\ndata_")
        .map(|part| {
            part.lines()
                .filter(|l| l.starts_with('#'))
                .find_map(state_words)
        })
        .collect();
    let tokens = tokens(text);
    let mut frames = Vec::new();
    let mut k = 0;
    for b in blocks(&tokens)? {
        let found = structure(&b)?;
        if !found.is_empty() {
            let said = states
                .get(k + usize::from(!text.starts_with("data_")))
                .copied()
                .flatten();
            let (q, m) = said.unwrap_or_default();
            let wanted = m.and_then(|x| u32::try_from(x).ok()).unwrap_or(1);
            for (mut f, charge) in found {
                let q = q.unwrap_or(charge).clamp(-1000, 1000) as i32;
                f.state = Some((q, fit_multiplicity(&f.atoms, q, wanted)));
                frames.push(f);
            }
        }
        k += usize::from(!b.name.is_empty());
    }
    Ok(frames)
}

pub(super) fn write(frames: &[Frame], notes: &mut Vec<&'static str>) -> Res<String> {
    let mut s = String::new();
    for (n, f) in frames.iter().enumerate() {
        // Block names hold no blanks.
        let name: String = title(f)
            .chars()
            .map(|c| if c.is_whitespace() { '_' } else { c })
            .take(60)
            .collect();
        let name = if name.is_empty() {
            format!("structure_{}", n + 1)
        } else {
            name
        };
        let _ = writeln!(s, "data_{name}");
        if let Some(state) = special_state(f) {
            let _ = writeln!(s, "# {}", state_text(state));
        }
        let standard = standard_cell(f);
        if let Some(standard) = &standard {
            let names = [
                "length_a",
                "length_b",
                "length_c",
                "angle_alpha",
                "angle_beta",
                "angle_gamma",
            ];
            for (name, value) in names.iter().zip(standard.parameters) {
                let _ = writeln!(s, "_cell_{name} {value:.10}");
            }
            s.push_str("_symmetry_space_group_name_H-M 'P 1'\n_symmetry_Int_Tables_number 1\n");
            if f.pbc != [true; 3] {
                let flags = f.pbc.map(|p| if p { "T" } else { "F" });
                let _ = writeln!(s, "_tuimoledit_pbc '{}'", flags.join(" "));
                note(
                    notes,
                    "other programs read the cell as periodic in all directions",
                );
            }
            s.push_str("loop_\n_symmetry_equiv_pos_as_xyz\n'x, y, z'\n");
        } else if f.cell.is_some() {
            return Err("this cell is flat and cannot be written".into());
        }
        if f.atoms.is_empty() {
            continue;
        }
        let kind = if standard.is_some() { "fract" } else { "Cartn" };
        let _ = writeln!(
            s,
            "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_{kind}_x\n_atom_site_{kind}_y\n_atom_site_{kind}_z"
        );
        for (i, a) in f.atoms.iter().enumerate() {
            let symbol = if a.z == 0 { "Du" } else { element::symbol(a.z) };
            let [x, y, z] = standard
                .as_ref()
                .map_or([a.pos.x, a.pos.y, a.pos.z], |s| s.fractional[i]);
            let _ = writeln!(s, "{symbol}{} {symbol} {x:.12} {y:.12} {z:.12}", i + 1);
        }
    }
    Ok(s)
}

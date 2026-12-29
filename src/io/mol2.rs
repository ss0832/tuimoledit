// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Tripos mol2.

use std::fmt::Write;

use super::{
    atom, converted, fit_multiplicity, note, number, special_state, state_text, state_words,
    table_bonds, title, Res,
};
use crate::element;
use crate::mol::{Atom, Frame};

#[derive(Default)]
struct Molecule<'a> {
    atoms: Vec<Atom>,
    /// The lines of the MOLECULE section: name, counts, types, charges,
    /// status, comment.
    header: Vec<&'a str>,
    /// The sum of the atom charges, `None` if one has none.
    charge: Option<f64>,
}

impl Molecule<'_> {
    fn finish(self, frames: &mut Vec<Frame>) {
        if self.atoms.is_empty() {
            return;
        }
        // "MOL" is what stands there when there is no name.
        let name = self.header.first().copied().filter(|&n| n != "MOL");
        let name = name.unwrap_or("");
        let said = self.header.iter().skip(4).find_map(|l| state_words(l));
        let (q, m) = said.unwrap_or_default();
        // Atom charges are rounded, so their sum is not quite whole.
        let summed = self
            .charge
            .filter(|_| !matches!(self.header.get(3), None | Some(&"NO_CHARGES")))
            .filter(|x| (x - x.round()).abs() < 0.05)
            .map(|x| x.round().clamp(-1000.0, 1000.0) as i64);
        let q = q.or(summed).unwrap_or(0).clamp(-1000, 1000) as i32;
        let wanted = m.and_then(|m| u32::try_from(m).ok()).unwrap_or(1);
        let mult = fit_multiplicity(&self.atoms, q, wanted);
        frames.push(converted(self.atoms, name, (q, mult)));
    }
}

/// The element an atom line means. The type column holds Sybyl types ("C.ar",
/// "Cl") or, from programs such as antechamber, force field types ("ca" is an
/// aromatic carbon, not calcium; "os" an ether oxygen, not osmium).
fn element_label<'a>(kind: &'a str, name: &'a str) -> &'a str {
    let base = kind.split('.').next().unwrap_or("");
    // Sybyl: an element, with or without a hybridisation after a dot.
    let dotted = base.len() < kind.len() && element::parse(base).is_some();
    if dotted || element::from_symbol_exact(base).is_some() || matches!(base, "Du" | "LP" | "*") {
        return base;
    }
    match kind {
        "SOD" => return "Na",
        "POT" => return "K",
        "CAL" | "C0" => return "Ca",
        "du" => return "Du",
        _ => {}
    }
    let letters = |s: &str| -> String {
        s.chars()
            .skip_while(char::is_ascii_digit)
            .take_while(char::is_ascii_alphabetic)
            .collect::<String>()
            .to_ascii_lowercase()
    };
    let (t, n) = (letters(kind), letters(name));
    for halogen in ["cl", "br"] {
        if t.starts_with(halogen) && n.starts_with(halogen) {
            return if halogen == "cl" { "Cl" } else { "Br" };
        }
    }
    // An ion such as "Na+", or a metal whose type is its name.
    const METALS: [&str; 14] = [
        "li", "mg", "al", "si", "cr", "mn", "fe", "co", "ni", "cu", "zn", "se", "mo", "pt",
    ];
    let ion = kind.ends_with(['+', '-']);
    if ion || (t == n && METALS.contains(&t.as_str())) {
        return kind.trim_end_matches(['+', '-']);
    }
    match t.chars().next() {
        Some('c') => "C",
        Some('h') => "H",
        Some('n') => "N",
        Some('o') => "O",
        Some('s') => "S",
        Some('p') => "P",
        Some('f') => "F",
        Some('i') => "I",
        Some('b') => "B",
        _ => kind,
    }
}

pub(super) fn read(lines: &[&str]) -> Res<Vec<Frame>> {
    let mut frames: Vec<Frame> = Vec::new();
    let mut section = "";
    let mut mol = Molecule::default();
    for line in lines {
        let t = line.trim();
        if let Some(s) = t.strip_prefix("@<TRIPOS>") {
            if s == "MOLECULE" {
                std::mem::take(&mut mol).finish(&mut frames);
                mol.charge = Some(0.0);
            }
            section = s;
        } else if section == "MOLECULE" {
            mol.header.push(t);
        } else if section == "ATOM" && !t.is_empty() && !t.starts_with('#') {
            let f: Vec<&str> = t.split_whitespace().collect();
            if f.len() < 6 {
                return Err(format!("bad mol2 atom line: {t:?}"));
            }
            let q = f.get(8).and_then(|q| number(q).ok());
            mol.charge = mol.charge.zip(q).map(|(sum, q)| sum + q);
            mol.atoms.push(atom(element_label(f[5], f[1]), &f[2..5])?);
        }
    }
    mol.finish(&mut frames);
    Ok(frames)
}

pub(super) fn write(frames: &[Frame], notes: &mut Vec<&'static str>) -> String {
    let mut s = String::new();
    for f in frames {
        let bonds = table_bonds(f, notes);
        let state = special_state(f);
        if f.state.is_some_and(|(q, _)| q != 0) {
            note(notes, "total charge kept in the comment line only");
        }
        let name = Some(title(f)).filter(|t| !t.is_empty());
        let _ = writeln!(s, "@<TRIPOS>MOLECULE\n{}", name.as_deref().unwrap_or("MOL"));
        let _ = writeln!(
            s,
            "{} {} 0 0 0\nSMALL\nNO_CHARGES",
            f.atoms.len(),
            bonds.len()
        );
        if let Some(state) = state {
            let _ = writeln!(s, "****\n{}", state_text(state));
        }
        s.push_str("@<TRIPOS>ATOM\n");
        for (i, a) in f.atoms.iter().enumerate() {
            let symbol = if a.z == 0 { "Du" } else { element::symbol(a.z) };
            let _ = writeln!(
                s,
                "{:>7} {:<8} {:>14.8} {:>14.8} {:>14.8} {symbol}",
                i + 1,
                format!("{symbol}{}", i + 1),
                a.pos.x,
                a.pos.y,
                a.pos.z
            );
        }
        s.push_str("@<TRIPOS>BOND\n");
        for (k, (i, j, order)) in bonds.into_iter().enumerate() {
            let _ = writeln!(s, "{:>6} {:>6} {:>6} {order}", k + 1, i + 1, j + 1);
        }
    }
    s
}

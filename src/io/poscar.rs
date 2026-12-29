// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! VASP POSCAR / CONTCAR.

use std::fmt::Write;

use super::{converted, fit_multiplicity, note, number, state_words, title, Res, Template};
use crate::cell::Lattice;
use crate::element;
use crate::geom::{v3, Vec3};
use crate::mol::{Atom, Frame};

fn numbers(line: &str, n: usize) -> Option<Vec<f64>> {
    let out: Vec<f64> = line
        .split_whitespace()
        .take(n)
        .map_while(|x| number(x).ok())
        .collect();
    (out.len() == n).then_some(out)
}

/// A scale line followed by three lattice vectors.
pub(super) fn looks_like(lines: &[&str]) -> bool {
    let scale = lines
        .get(1)
        .map(|l| l.split_whitespace().collect::<Vec<_>>());
    lines.len() >= 8
        && scale
            .is_some_and(|s| matches!(s.len(), 1 | 3) && s.iter().all(|x| x.parse::<f64>().is_ok()))
        && lines[2..5]
            .iter()
            .all(|l| numbers(l, 3).is_some() && l.split_whitespace().count() == 3)
}

/// "Fe_pv" and "Fe/abc" name the potential too.
fn species(word: &str) -> Option<u8> {
    let name = word.split(['_', '/', '.']).next().unwrap_or("");
    element::from_symbol_exact(name).or_else(|| {
        element::SYMBOLS
            .iter()
            .position(|s| s.eq_ignore_ascii_case(name))
            .map(|i| i as u8)
    })
}

/// A POSCAR as read: besides the structure, what saving has to bring back.
pub(super) struct Parsed {
    pub atoms: Vec<Atom>,
    cell: [Vec3; 3],
    /// The flags of selective dynamics of each atom, empty without it.
    pub flags: Vec<String>,
    /// Something follows the positions (velocities).
    pub more: bool,
}

pub(super) fn read(lines: &[&str]) -> Res<Vec<Frame>> {
    let Parsed { atoms, cell, .. } = parse(lines)?;
    let comment = lines.first().copied().unwrap_or("").trim();
    let (q, m) = state_words(comment).unwrap_or_default();
    let q = q.unwrap_or(0).clamp(-1000, 1000) as i32;
    let wanted = m.and_then(|x| u32::try_from(x).ok()).unwrap_or(1);
    let mult = fit_multiplicity(&atoms, q, wanted);
    let mut f = converted(atoms, comment, (q, mult));
    f.cell = Some(cell);
    f.pbc = [true; 3];
    Ok(vec![f])
}

pub(super) fn parse(lines: &[&str]) -> Res<Parsed> {
    let get = |i: usize| lines.get(i).copied().ok_or("truncated POSCAR");
    let scale: Vec<f64> = get(1)?
        .split_whitespace()
        .map_while(|x| number(x).ok())
        .collect();
    let mut vectors = [Vec3::default(); 3];
    for (k, v) in vectors.iter_mut().enumerate() {
        let x = numbers(get(2 + k)?, 3).ok_or("bad lattice vector in POSCAR")?;
        *v = v3(x[0], x[1], x[2]);
    }
    let volume = vectors[0].dot(vectors[1].cross(vectors[2])).abs();
    if volume < 1e-9 {
        return Err("the lattice of the POSCAR is flat".into());
    }
    // One factor, a volume (negative), or one factor per axis.
    let factor = match scale[..] {
        [s] if s > 0.0 => [s; 3],
        [s] if s < 0.0 => [(-s / volume).cbrt(); 3],
        [x, y, z] if x > 0.0 && y > 0.0 && z > 0.0 => [x, y, z],
        _ => return Err("bad scaling factor in POSCAR".into()),
    };
    let scaled = |v: Vec3| v3(v.x * factor[0], v.y * factor[1], v.z * factor[2]);
    let cell = vectors.map(scaled);

    let mut i = 5;
    let words: Vec<&str> = get(i)?.split_whitespace().collect();
    let names: Vec<&str> = if words.first().is_some_and(|w| w.parse::<usize>().is_ok()) {
        // VASP 4: the elements may be named on the comment line.
        get(0)?.split_whitespace().collect()
    } else {
        i += 1;
        words
    };
    let counts: Vec<usize> = get(i)?
        .split_whitespace()
        .map_while(|x| x.parse().ok())
        .collect();
    let kinds: Vec<u8> = names.iter().map_while(|n| species(n)).collect();
    if counts.is_empty() || kinds.len() < counts.len() {
        return Err("POSCAR without element names (add the VASP 5 species line)".into());
    }
    let total = counts
        .iter()
        .try_fold(0usize, |a, &b| a.checked_add(b))
        .filter(|&n| n <= super::MAX_ATOMS)
        .ok_or("too many atoms in POSCAR")?;
    i += 1;
    let selective = get(i)?.trim_start().starts_with(['s', 'S']);
    if selective {
        i += 1;
    }
    let cartesian = get(i)?.trim_start().starts_with(['c', 'C', 'k', 'K']);
    i += 1;
    if lines.len().saturating_sub(i) < total {
        return Err("POSCAR ends before the last atom".into());
    }
    let mut atoms = Vec::with_capacity(total);
    let mut flags = Vec::with_capacity(total);
    for (&z, &n) in kinds.iter().zip(&counts) {
        for _ in 0..n {
            let x = numbers(get(i)?, 3).ok_or_else(|| format!("line {}: bad position", i + 1))?;
            let pos = if cartesian {
                scaled(v3(x[0], x[1], x[2]))
            } else {
                cell[0] * x[0] + cell[1] * x[1] + cell[2] * x[2]
            };
            atoms.push(Atom { z, pos });
            let after: Vec<&str> = lines[i].split_whitespace().skip(3).take(3).collect();
            let is_flag = |w: &&str| matches!(*w, "T" | "F" | "t" | "f" | ".TRUE." | ".FALSE.");
            flags.push(
                if selective && after.len() == 3 && after.iter().all(is_flag) {
                    after.join(" ")
                } else {
                    String::new()
                },
            );
            i += 1;
        }
    }
    let more = lines[i..].iter().any(|l| !l.trim().is_empty());
    Ok(Parsed {
        atoms,
        cell,
        flags,
        more,
    })
}

pub(super) fn write(
    f: &Frame,
    template: Option<&Template>,
    notes: &mut Vec<&'static str>,
) -> Res<String> {
    let mut cell = f.cell.ok_or("POSCAR needs a cell (:cell a b c)")?;
    // VASP stops at a left-handed cell; the negated vectors span the same one.
    if cell[0].dot(cell[1].cross(cell[2])) < 0.0 {
        cell = cell.map(|v| -v);
        note(notes, "cell vectors reversed to be right-handed");
    }
    // The reader refuses such a lattice, so it must not be written.
    if cell[0].dot(cell[1].cross(cell[2])).abs() < 1e-6 {
        return Err("this cell is flat and cannot be written".into());
    }
    if f.pbc != [true; 3] {
        note(notes, "POSCAR is periodic in all directions");
    }
    if f.atoms.iter().any(|a| a.z == 0) {
        return Err("POSCAR cannot hold dummy atoms (X)".into());
    }
    // Atoms of one element go together, elements in order of appearance.
    let mut kinds: Vec<u8> = Vec::new();
    for a in &f.atoms {
        if !kinds.contains(&a.z) {
            kinds.push(a.z);
        }
    }
    let rank = |z: u8| kinds.iter().position(|&k| k == z).unwrap_or(0);
    let mut order: Vec<usize> = (0..f.atoms.len()).collect();
    order.sort_by_key(|&i| rank(f.atoms[i].z));
    if order.windows(2).any(|w| w[0] > w[1]) {
        note(notes, "atoms grouped by element");
    }
    let mut name = title(f);
    if let Some(state) = super::special_state(f) {
        name = format!("{name} {}", super::state_text(state));
    }
    if name.trim().is_empty() {
        name = crate::mol::formula(&f.atoms);
    }
    let mut s = format!("{}\n1.0\n", name.trim());
    for v in cell {
        let _ = writeln!(s, "  {:20.12} {:20.12} {:20.12}", v.x, v.y, v.z);
    }
    let names: Vec<&str> = kinds.iter().map(|&z| element::symbol(z)).collect();
    let counts: Vec<String> = kinds
        .iter()
        .map(|&z| f.atoms.iter().filter(|a| a.z == z).count().to_string())
        .collect();
    let _ = writeln!(s, "  {}\n  {}", names.join(" "), counts.join(" "));
    let selective = Template::selective(template, f, notes);
    if selective.is_some() {
        s.push_str("Selective dynamics\n");
    }
    // Fractional coordinates when the cell allows, so that they stay exact.
    let lattice = Lattice::new(cell, [true; 3]);
    s.push_str(if lattice.is_some() {
        "Direct\n"
    } else {
        "Cartesian\n"
    });
    for i in order {
        let p = f.atoms[i].pos;
        let [x, y, z] = lattice.map_or([p.x, p.y, p.z], |l| l.fractional(p));
        let _ = write!(s, "  {x:18.12} {y:18.12} {z:18.12}");
        if let Some(flags) = &selective {
            let _ = write!(s, "  {}", flags[i]);
        }
        s.push('\n');
    }
    Ok(s)
}

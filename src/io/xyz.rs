// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! XYZ and extended XYZ, single structures and trajectories.

use std::fmt::Write;

use super::{
    atom, fit_multiplicity, number, pbc_flags, state_line, state_of, state_words, value_of, words,
    Res,
};
use crate::element;
use crate::geom::{v3, Vec3};
use crate::mol::{Atom, Frame};

const MARK: &str = "(edited with tuimoledit)";

/// Where the element and the position are on an atom line.
#[derive(Clone, Copy)]
struct Columns {
    species: usize,
    pos: usize,
}

fn xyz_line(line: &str, c: Columns) -> Res<Atom> {
    let need = (c.species + 1).max(c.pos + 3);
    let f: Vec<&str> = line.split_whitespace().take(need).collect();
    if f.len() < need {
        return Err(format!("expected \"element x y z\", got {line:?}"));
    }
    atom(f[c.species], &f[c.pos..c.pos + 3])
}

/// The columns named by `Properties=species:S:1:pos:R:3:...`.
fn columns(comment: &str) -> Res<Columns> {
    let plain = Columns { species: 0, pos: 1 };
    let Some(value) = words(comment)
        .iter()
        .find_map(|w| value_of(w, "Properties").map(str::to_string))
    else {
        return Ok(plain);
    };
    let bad = || format!("unsupported extended XYZ columns: {value}");
    let parts: Vec<&str> = value.split(':').collect();
    let (mut at, mut species, mut numbers, mut pos) = (0usize, None, None, None);
    for p in parts.chunks(3) {
        let [name, _, count] = p else {
            return Err(bad());
        };
        let count: usize = count
            .parse()
            .ok()
            .filter(|&n| (1..=10_000).contains(&n))
            .ok_or_else(bad)?;
        match name.to_ascii_lowercase().as_str() {
            "species" => species = Some(at),
            "z" | "atomic_numbers" => numbers = Some(at),
            "pos" if count == 3 => pos = Some(at),
            _ => {}
        }
        at = at.checked_add(count).ok_or_else(bad)?;
    }
    Ok(Columns {
        species: species.or(numbers).ok_or_else(bad)?,
        pos: pos.ok_or_else(bad)?,
    })
}

fn lattice(comment: &str) -> Res<Option<[Vec3; 3]>> {
    for w in words(comment) {
        if let Some(v) = value_of(&w, "Lattice") {
            let n: Vec<f64> = v.split_whitespace().map(number).collect::<Res<_>>()?;
            if n.len() != 9 {
                return Err("Lattice= needs nine numbers".into());
            }
            return Ok(Some([
                v3(n[0], n[1], n[2]),
                v3(n[3], n[4], n[5]),
                v3(n[6], n[7], n[8]),
            ]));
        }
    }
    Ok(None)
}

/// A lattice without `pbc=` is periodic in all directions.
fn periodicity(comment: &str) -> [bool; 3] {
    pbc_flags(comment).unwrap_or([true; 3])
}

pub(super) fn read(lines: &[&str]) -> Res<Vec<Frame>> {
    let mut frames = Vec::new();
    let mut i = 0;
    while i < lines.len() {
        let line = lines[i].trim();
        if line.is_empty() {
            i += 1;
            continue;
        }
        let Ok(n) = line.parse::<usize>() else {
            if !frames.is_empty() {
                return Err(format!("line {}: expected an atom count", i + 1));
            }
            // Lines of atoms without the count and the comment.
            let plain = Columns { species: 0, pos: 1 };
            let atoms = lines
                .iter()
                .filter(|l| !l.trim().is_empty())
                .map(|l| xyz_line(l, plain))
                .collect::<Res<Vec<_>>>()?;
            return Ok(vec![Frame {
                atoms,
                ..Frame::default()
            }]);
        };
        let comment = lines.get(i + 1).copied().unwrap_or("").trim().to_string();
        let body = (i + 2).min(lines.len());
        if n > lines.len() - body {
            return Err(format!(
                "frame {}: {n} atoms announced, file ends early",
                frames.len() + 1
            ));
        }
        let cols = columns(&comment)?;
        let atoms = lines[body..body + n]
            .iter()
            .enumerate()
            .map(|(k, l)| xyz_line(l, cols).map_err(|e| format!("line {}: {e}", body + k + 1)))
            .collect::<Res<Vec<_>>>()?;
        let cell = lattice(&comment)?;
        let state = state_of(&comment, &atoms);
        frames.push(Frame {
            atoms,
            cell,
            pbc: cell.map_or([false; 3], |_| periodicity(&comment)),
            state,
            comment,
            edited: false,
        });
        i = body + n;
    }
    Ok(frames)
}

fn is_numeric(s: &str) -> bool {
    let s = s.trim_matches(|c: char| "()[]{},;:\"'".contains(c));
    !s.is_empty()
        && s.split([' ', ',', ';'])
            .filter(|x| !x.is_empty())
            .all(|x| x.parse::<f64>().is_ok())
}

fn lattice_word(c: &[Vec3; 3]) -> String {
    let numbers: Vec<String> = c
        .iter()
        .flat_map(|v| [v.x, v.y, v.z])
        .map(|x| {
            let s = format!("{x:.8}");
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        })
        .collect();
    format!("Lattice=\"{}\"", numbers.join(" "))
}

fn pbc_word(pbc: [bool; 3]) -> String {
    let flags = pbc.map(|p| if p { "T" } else { "F" });
    format!("pbc=\"{}\"", flags.join(" "))
}

/// Make `Lattice=` and `pbc=` say what the structure has now, keeping words
/// that already do.
fn update_cell(words: &mut Vec<String>, f: &Frame) {
    let Some(cell) = f.cell else {
        words.retain(|w| value_of(w, "Lattice").is_none() && value_of(w, "pbc").is_none());
        return;
    };
    let close = |a: &[Vec3; 3]| a.iter().zip(&cell).all(|(&a, &b)| (a - b).norm() < 1e-6);
    let mut found = (false, false);
    for w in words.iter_mut() {
        if value_of(w, "Lattice").is_some() {
            found.0 = true;
            if !lattice(w).ok().flatten().is_some_and(|c| close(&c)) {
                *w = lattice_word(&cell);
            }
        } else if value_of(w, "pbc").is_some() {
            found.1 = true;
            if periodicity(w) != f.pbc {
                *w = pbc_word(f.pbc);
            }
        }
    }
    if !found.0 {
        words.push(lattice_word(&cell));
    }
    // A lattice alone means periodic in all directions.
    if !found.1 && f.pbc != [true; 3] {
        words.push(pbc_word(f.pbc));
    }
}

/// The comment line that goes into a saved file.
pub fn comment_for(f: &Frame) -> String {
    let mut kept: Vec<String> = words(&f.comment)
        .into_iter()
        .filter(|w| value_of(w, "Properties").is_none())
        .collect();
    // A singlet goes without saying only where it is what would be assumed.
    let charged = f
        .state
        .filter(|&s| s != (0, 1) || fit_multiplicity(&f.atoms, 0, 1) != 1);
    let was_state = state_line(&f.comment).is_some();

    // Files of other formats carry their state: keep it when it matters.
    if f.cell.is_none() {
        if let Some((q, m)) = charged {
            return format!("{q} {m}");
        }
        if was_state {
            let (q, m) = f.state.unwrap_or((0, 1));
            return format!("{q} {m}");
        }
    } else if was_state {
        // A bare "0 1" would be noise next to the lattice.
        kept.clear();
    }
    if f.edited {
        // The structure changed: values that described the old one are dropped.
        kept.retain(|w| {
            if value_of(w, "Lattice").is_some() || value_of(w, "pbc").is_some() {
                return true;
            }
            match w.split_once('=') {
                Some((_, v)) => !is_numeric(v),
                None => !is_numeric(w),
            }
        });
        let joined = kept.join(" ").replace(MARK, "");
        kept = words(&joined);
    }
    update_cell(&mut kept, f);
    let said = state_words(&kept.join(" "));
    if let (Some((q, m)), Some(state)) = (said, f.state) {
        let wrong = q.is_some_and(|q| q != i64::from(state.0))
            || m.is_some_and(|m| m != i64::from(state.1));
        if wrong {
            kept.retain(|w| {
                ["charge", "multiplicity", "mult"]
                    .iter()
                    .all(|k| value_of(w, k).is_none())
            });
        }
    }
    if let Some((q, m)) = charged {
        if !kept.iter().any(|w| value_of(w, "charge").is_some()) {
            kept.push(format!("charge={q} multiplicity={m}"));
        }
    }
    if f.edited {
        kept.retain(|w| w != MARK);
        kept.push(MARK.to_string());
    }
    kept.join(" ")
}

pub fn write_xyz(frames: &[Frame]) -> String {
    let mut s = String::with_capacity(frames.iter().map(|f| f.atoms.len() * 56 + 64).sum());
    for f in frames {
        s.push_str(&format!("{}\n{}\n", f.atoms.len(), comment_for(f)));
        for a in &f.atoms {
            // Writing into a String cannot fail.
            let _ = writeln!(
                s,
                "{:<2} {:>16.10} {:>16.10} {:>16.10}",
                element::symbol(a.z),
                a.pos.x,
                a.pos.y,
                a.pos.z
            );
        }
    }
    s
}

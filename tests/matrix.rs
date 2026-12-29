#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Every format and every command against the same demands: what is written
//! reads back as the same structure, a refused command changes nothing, and
//! every change can be undone. The files are taken apart here by the columns
//! and words their formats define, not by the readers of the program.

mod common;

use common::{app, sane, ETHANE, WATER};
use tuimoledit::io::{self, Format};
use tuimoledit::mol::Frame;

const CO_CATION: &str = "2\n1 2\nC 0 0 0\nO 1.115 0 0\n";
const SALT: &str = "2\nLattice=\"4 0 0 1 5 0 0.5 0.7 6\"\nNa 0.1 0.2 0.3\nCl 2.9 2.8 3.1\n";
const SLAB: &str =
    "3\nLattice=\"5 0 0 0 6 0 0 0 20\" pbc=\"T T F\"\nC -1 0 0\nO 0.2 0 0\nH 4 5 19\n";
const FAR: &str = "2\n\nXe -999.123 9999.5 0\nXe 0 0 -0.0004\n";
const DUMMY: &str = "3\n\nX 0 0 0\nO 3 0 0\nU 6 0 0\n";

fn one(text: &str) -> Frame {
    io::read(text, "a.xyz").unwrap().remove(0)
}

/// The pairs of distances: they do not depend on the orientation.
fn distances(f: &Frame) -> Vec<f64> {
    let p: Vec<_> = f.atoms.iter().map(|a| a.pos).collect();
    (0..p.len())
        .flat_map(|i| (0..i).map(move |j| (i, j)))
        .map(|(i, j)| (p[i] - p[j]).norm())
        .collect()
}

fn decimals(format: Format) -> f64 {
    match format {
        Format::Pdb => 2e-3,
        Format::Mol | Format::Sdf => 2e-4,
        _ => 1e-5,
    }
}

#[test]
fn every_format_gives_the_structure_back() {
    for text in [WATER, ETHANE, CO_CATION, SALT, SLAB, FAR, DUMMY] {
        let f = one(text);
        for format in Format::ALL {
            let out = match io::write(format, std::slice::from_ref(&f), None) {
                Ok(out) => out,
                Err(e) => {
                    // Refusals: no cell, a dummy, or no room in the columns.
                    let allowed = match format {
                        Format::Poscar => f.cell.is_none(),
                        Format::Pdb => text == FAR,
                        Format::Cif => true,
                        _ => false,
                    };
                    assert!(allowed, "{format:?}: {e}\n{text}");
                    continue;
                }
            };
            let back = io::read_as(&out.text, format).unwrap();
            assert_eq!(back.len(), 1, "{format:?}");
            let (a, b) = (&f, &back[0]);
            assert_eq!(a.atoms.len(), b.atoms.len(), "{format:?}");
            let mut kinds = (Vec::new(), Vec::new());
            kinds.0.extend(a.atoms.iter().map(|x| x.z));
            kinds.1.extend(b.atoms.iter().map(|x| x.z));
            assert_eq!(kinds.0, kinds.1, "{format:?}\n{}", out.text);
            for (x, y) in distances(a).iter().zip(distances(b)) {
                assert!((x - y).abs() < decimals(format), "{format:?} {x} {y}");
            }
            // A state that is not the ordinary one arrives.
            if text == CO_CATION {
                assert_eq!(b.state, Some((1, 2)), "{format:?}");
            }
            if let (Some(p), Some(q)) = (a.cell, b.cell) {
                let volume = |c: [tuimoledit::geom::Vec3; 3]| c[0].dot(c[1].cross(c[2])).abs();
                // Gaussian has no vector for a direction that is not periodic.
                if a.pbc == [true; 3] || format != Format::Gjf {
                    assert!((volume(p) - volume(q)).abs() < 0.2, "{format:?}");
                }
                if format != Format::Poscar {
                    assert_eq!(a.pbc, b.pbc, "{format:?}");
                }
            }
        }
    }
}

#[test]
fn columns_of_a_pdb_file() {
    let out = io::write(Format::Pdb, &[one(SALT)], None).unwrap().text;
    let cell = out.lines().find(|l| l.starts_with("CRYST1")).unwrap();
    // Lengths of (4 0 0), (1 5 0) and (0.5 0.7 6), worked out by hand.
    let number = |a: usize, b: usize| cell[a..b].trim().parse::<f64>().unwrap();
    assert_eq!(number(6, 15), 4.0);
    assert_eq!(number(15, 24), 5.099);
    assert_eq!(number(24, 33), 6.061);
    assert_eq!(number(47, 54), 78.69); // atan(5)
    for (line, element) in out
        .lines()
        .filter(|l| l.starts_with("HETATM"))
        .zip(["NA", "CL"])
    {
        assert_eq!(&line[76..78], element);
        assert_eq!(line.as_bytes()[34], b'.');
        assert_eq!(line.as_bytes()[42], b'.');
        assert_eq!(line.as_bytes()[50], b'.');
        assert_eq!(&line[54..60], "  1.00");
    }
}

#[test]
fn columns_of_a_v2000_file() {
    let out = io::write(Format::Mol, &[one(ETHANE)], None).unwrap().text;
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(&lines[3][0..6], "  8  7");
    assert_eq!(&lines[3][33..39], " V2000");
    for l in &lines[4..12] {
        for dot in [5, 15, 25] {
            assert_eq!(l.as_bytes()[dot], b'.', "{l}");
        }
        assert!(matches!(&l[31..34], "C  " | "H  "));
    }
    for l in &lines[12..19] {
        assert_eq!(&l[6..9], "  1");
    }
    assert_eq!(lines[19], "M  END");
}

#[test]
fn fractions_of_a_poscar() {
    let out = io::write(Format::Poscar, &[one(SALT)], None).unwrap().text;
    let lines: Vec<&str> = out.lines().collect();
    let row = |l: &str| -> Vec<f64> { l.split_whitespace().map(|x| x.parse().unwrap()).collect() };
    let c: Vec<Vec<f64>> = lines[2..5].iter().map(|l| row(l)).collect();
    assert_eq!(
        lines[5].split_whitespace().collect::<Vec<_>>(),
        ["Na", "Cl"]
    );
    assert_eq!(lines[7], "Direct");
    for (line, want) in lines[8..10].iter().zip([[0.1, 0.2, 0.3], [2.9, 2.8, 3.1]]) {
        let f = row(line);
        for k in 0..3 {
            let x = f[0] * c[0][k] + f[1] * c[1][k] + f[2] * c[2][k];
            assert!((x - want[k]).abs() < 1e-9);
        }
    }
}

/// A file cut after any of its characters is read as something sound or
/// refused, and never as more atoms than it lists.
#[test]
fn a_file_cut_anywhere() {
    for text in [ETHANE, SALT, CO_CATION] {
        let f = one(text);
        for format in Format::ALL {
            let Ok(out) = io::write(format, std::slice::from_ref(&f), None) else {
                continue;
            };
            for end in (0..out.text.len()).filter(|&k| out.text.is_char_boundary(k)) {
                if let Ok(back) = io::read_as(&out.text[..end], format) {
                    let atoms: usize = back.iter().map(|f| f.atoms.len()).sum();
                    assert!((1..=f.atoms.len()).contains(&atoms), "{format:?} {end}");
                    assert!(back
                        .iter()
                        .all(|f| f.atoms.iter().all(|a| a.pos.norm() < 1e8)));
                }
            }
        }
    }
}

const COMMANDS: &[&str] = &[
    "w",
    "wframe",
    "x",
    "wq",
    "open",
    "goto",
    "sel",
    "yank",
    "paste",
    "undo",
    "redo",
    "element",
    "add",
    "atom",
    "addh",
    "fillh",
    "delete",
    "replace",
    "pal",
    "draw",
    "choose",
    "fill",
    "charge",
    "mult",
    "dist",
    "angle",
    "dihedral",
    "value",
    "mode",
    "insert",
    "contract",
    "excise",
    "ligand",
    "cell",
    "pbc",
    "wrap",
    "unwrap",
    "supercell",
    "set",
    "rotate",
    "zoom",
    "fit",
    "reset",
    "frame",
    "play",
    "stop",
    "fps",
    "groups",
    "linkers",
    "ligands",
    "help",
    "nosuch",
];

const VALUES: &[&str] = &[
    "",
    "0",
    "-1",
    "1",
    "2",
    "9",
    "1 2",
    "1 2 3",
    "1 2 1.6",
    "1 1",
    "2 1 0",
    "1-9",
    "3-1",
    "1,2",
    "nan",
    "inf",
    "1e999",
    "-0",
    "0.5",
    "99999999999999999999",
    "x",
    "é",
    "=",
    "cl",
    "me",
    "ph",
    "on",
    "off",
    "ab",
    "1 2 3 4 5 6 7 8 9 10",
    "0 0 0",
    "1 1 1",
    "2 1 1",
    "5 5 5 0 90 90",
    "10 10 10 90 90 170",
    "geom=",
    "geom=octahedral vacant=9",
    "metal=99",
    "style=",
    "fps=",
    "1 2 double",
];

/// Every command with every value on four structures.
#[test]
fn a_refused_command_changes_nothing_and_every_change_is_undone() {
    let same = |a: &Frame, b: &Frame| {
        a.atoms.len() == b.atoms.len()
            && a.atoms
                .iter()
                .zip(&b.atoms)
                .all(|(x, y)| x.z == y.z && x.pos == y.pos)
            && (a.cell, a.pbc, a.state) == (b.cell, b.pbc, b.state)
    };
    for text in [ETHANE, SALT, "0\n\n", "1\n\nFe 0 0 0\n"] {
        for command in COMMANDS {
            // Those that write or read files have tests of their own.
            if matches!(*command, "w" | "x" | "wq" | "open") {
                continue;
            }
            for value in VALUES {
                if *command == "wframe" && !value.is_empty() {
                    continue;
                }
                let line = format!("{command} {value}");
                let mut a = app(text);
                let before = a.frame().clone();
                a.command(&line);
                sane(&a);
                let after = a.frame().clone();
                let changed = !same(&before, &after);
                if a.error {
                    assert!(!changed && !a.dirty, "{line}: {}", a.message);
                    assert!(!a.message.is_empty(), "{line}");
                    continue;
                }
                assert!(!changed || a.dirty, "{line}: a change without the mark");
                if changed {
                    a.command("undo");
                    assert!(same(&before, a.frame()), "{line}: undo");
                    a.command("redo");
                    assert!(same(&after, a.frame()), "{line}: redo");
                }
            }
        }
    }
}

/// The hydrogens after filling, each condition of the rules for bound oxygen
/// and nitrogen changed on its own.
#[test]
fn conditions_for_atoms_bound_to_a_metal() {
    let count = |text: &str| {
        let mut a = app(text);
        a.command("fillh all");
        let h = a.frame().atoms.iter().filter(|x| x.z == 1).count();
        assert_eq!(h, a.frame().atoms.len() - one(text).atoms.len(), "{text}");
        h
    };
    // Formate on zinc: O-C-O 120 degrees, C-O `d`; one H belongs to the C.
    let formate = |metal: &str, d: f64| {
        let (x, y) = (d * 0.5, d * 0.866_025);
        format!(
            "4\n\n{metal} 0 0 0\nO 1.80 {y} 0\nC {} 0 0\nO 1.80 -{y} 0\n",
            1.80 + x
        )
    };
    assert_eq!(count(&formate("Zn", 1.26)), 1);
    // With the C-O bonds of an alkoxide it is CH2(O)2.
    assert_eq!(count(&formate("Zn", 1.41)), 2);
    // Acetonitrile on copper, near and far, and bent at the nitrogen.
    let nitrile = |m: f64, n: f64| {
        format!(
            "4\n\nCu 0 0 0\nN {m} 0 0\nC {} 0 0\nC {} 0 0\n",
            m + n,
            m + n + 1.46
        )
    };
    assert_eq!(count(&nitrile(1.90, 1.14)), 3);
    assert_eq!(count(&nitrile(2.00, 1.14)), 3);
    // An amine-like C-N bond is no nitrile: CH2 and NH have room.
    assert!(count(&nitrile(1.90, 1.46)) > 3);
}

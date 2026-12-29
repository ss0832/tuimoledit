#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Every kind of structure written in every format and read back.

mod common;

use tuimoledit::cell;
use tuimoledit::io::{self, Format};
use tuimoledit::mol::Frame;

fn keeps_cell(f: Format) -> bool {
    matches!(
        f,
        Format::Xyz | Format::Pdb | Format::Cif | Format::Poscar | Format::Gjf
    )
}

fn one_only(f: Format) -> bool {
    matches!(f, Format::Mol | Format::Poscar | Format::Gjf | Format::Orca)
}

fn file_name(f: Format) -> &'static str {
    match f {
        Format::Xyz => "a.xyz",
        Format::Mol => "a.mol",
        Format::Sdf => "a.sdf",
        Format::Mol2 => "a.mol2",
        Format::Pdb => "a.pdb",
        Format::Cif => "a.cif",
        Format::Poscar => "POSCAR",
        Format::Gjf => "a.gjf",
        Format::Orca => "a.inp",
    }
}

/// Sorted (element, element, distance) of all pairs, so that neither the order
/// of the atoms nor the orientation matters.
fn shape(f: &Frame, periodic: bool) -> Vec<(u8, u8, f64)> {
    let lattice = f.lattice().filter(|_| periodic);
    let n = f.atoms.len().min(60);
    let mut out = Vec::new();
    for i in 0..n {
        for j in 0..i {
            let (a, b) = (f.atoms[i], f.atoms[j]);
            let d = a.pos - b.pos;
            let d = lattice.map_or(d, |l| l.minimum_image(d));
            out.push((a.z.min(b.z), a.z.max(b.z), d.norm()));
        }
    }
    out.sort_by(|a, b| (a.0, a.1).cmp(&(b.0, b.1)).then(a.2.total_cmp(&b.2)));
    out
}

fn round_trip(text: &str, format: Format) {
    let frames = common::frames(text);
    let written = io::write(format, &frames, None);
    let dummy = frames.iter().any(|f| f.atoms.iter().any(|a| a.z == 0));
    let too_wide = frames
        .iter()
        .flat_map(|f| &f.atoms)
        .any(|a| a.pos.x >= 99_999.0 || a.pos.x <= -9999.0);
    let expected_error = if frames.len() > 1 && one_only(format) {
        Some("one structure")
    } else if format == Format::Poscar && frames[0].cell.is_none() {
        Some("needs a cell")
    } else if format == Format::Poscar && dummy {
        Some("dummy")
    } else if format == Format::Pdb && too_wide {
        Some("columns")
    } else {
        None
    };
    if let Some(words) = expected_error {
        let error = written.map(|w| w.text).unwrap_err();
        assert!(error.contains(words), "{error}");
        return;
    }
    let written = written.unwrap();
    let back = io::read(&written.text, file_name(format)).unwrap();
    assert_eq!(back.len(), frames.len(), "{}", written.text);
    // The content alone tells the format too.
    let guessed = io::read(&written.text, "unnamed").unwrap();
    assert_eq!(guessed.len(), back.len(), "{}", written.text);

    let tolerance = match format {
        Format::Pdb => 2e-3,
        Format::Mol | Format::Sdf => 2e-4,
        _ => 1e-6,
    };
    for (a, b) in frames.iter().zip(&back) {
        assert_eq!(a.atoms.len(), b.atoms.len());
        let elements = |f: &Frame| {
            let mut z: Vec<u8> = f.atoms.iter().map(|a| a.z).collect();
            if format == Format::Poscar {
                z.sort_unstable();
            }
            z
        };
        assert_eq!(elements(a), elements(b), "{}", written.text);
        let periodic = keeps_cell(format) && a.cell.is_some();
        let (was, is) = (shape(a, periodic), shape(b, periodic));
        for (x, y) in was.iter().zip(&is) {
            assert_eq!((x.0, x.1), (y.0, y.1));
            assert!(
                (x.2 - y.2).abs() < tolerance,
                "{x:?} {y:?}\n{}",
                written.text
            );
        }
        let default = io::fit_multiplicity(&a.atoms, 0, 1);
        let state = |f: &Frame| f.state.unwrap_or((0, default));
        assert_eq!(state(a), state(b), "{}", written.text);
        match (a.cell, b.cell) {
            (Some(x), Some(y)) if format != Format::Gjf => {
                let (x, y) = (cell::parameters(&x), cell::parameters(&y));
                for (x, y) in x.iter().zip(y) {
                    assert!((x - y).abs() < 2e-2, "{x} {y}");
                }
            }
            (Some(x), Some(y)) => {
                for k in (0..3).filter(|&k| a.pbc[k]) {
                    assert!(y.iter().any(|v| (v.norm() - x[k].norm()).abs() < 1e-6));
                }
            }
            (Some(_), None) => assert!(!keeps_cell(format), "cell lost\n{}", written.text),
            (None, y) => assert!(y.is_none(), "cell invented"),
        }
        if matches!(format, Format::Xyz | Format::Cif) {
            assert_eq!(a.pbc, b.pbc);
        }
    }
    // Saving what was read changes nothing further.
    let again = io::write(format, &back, None).unwrap().text;
    let third = io::read(&again, file_name(format)).unwrap();
    assert_eq!(io::write(format, &third, None).unwrap().text, again);
}

macro_rules! structures {
    ($($name:ident: $text:expr;)*) => {$(
        mod $name {
            use super::*;
            #[test] fn xyz() { round_trip(&$text, Format::Xyz) }
            #[test] fn mol() { round_trip(&$text, Format::Mol) }
            #[test] fn sdf() { round_trip(&$text, Format::Sdf) }
            #[test] fn mol2() { round_trip(&$text, Format::Mol2) }
            #[test] fn pdb() { round_trip(&$text, Format::Pdb) }
            #[test] fn cif() { round_trip(&$text, Format::Cif) }
            #[test] fn poscar() { round_trip(&$text, Format::Poscar) }
            #[test] fn gjf() { round_trip(&$text, Format::Gjf) }
            #[test] fn orca() { round_trip(&$text, Format::Orca) }
        }
    )*};
}

fn lattice(vectors: &str, extra: &str, atoms: &str) -> String {
    let n = atoms.lines().count();
    format!("{n}\nLattice=\"{vectors}\" {extra}\n{atoms}")
}

const PAIR: &str = "Na 0.3 0.2 0.1\nCl 2.8 2.7 2.6\nH 4.9 0.1 0.2\n";

fn thousand() -> String {
    let mut s = String::from("1001\nbig\n");
    for i in 0..1001 {
        let (x, y, z) = (i % 10, i / 10 % 10, i / 100);
        s += &format!(
            "C {} {} {}\n",
            x as f64 * 1.5,
            y as f64 * 1.5,
            z as f64 * 1.5
        );
    }
    s
}

structures! {
    water: common::WATER;
    ethane: common::ETHANE;
    single_atom: "1\n\nHe 0 0 0\n";
    cation: "5\n1 1\nN 0 0 0\nH 0.6 0.6 0.6\nH -0.6 -0.6 0.6\nH -0.6 0.6 -0.6\nH 0.6 -0.6 -0.6\n";
    anion: "2\n-1 1\nO 0 0 0\nH 0.97 0 0\n";
    radical: "2\n0 2\nO 0 0 0\nH 0.97 0 0\n";
    triplet: "2\n0 3\nO 0 0 0\nO 1.21 0 0\n";
    dummy_atom: "3\n\nX 0 0 0\nH 1 0 0\nH -1 0 0\n";
    heavy_elements: "3\n\nAu 0 0 0\nOg 3 0 0\nU 0 3 0\n";
    negative_coordinates: "2\n\nC -100.5 -200.25 -300.125\nO -101.7 -200.25 -300.125\n";
    wide_coordinates: "2\n\nH -20000 0 0\nH -20001 0 0\n";
    multiple_bonds: "4\n\nC 0 0 0\nC 1.2 0 0\nH -1.06 0 0\nH 2.26 0 0\n";
    aromatic: "6\n\nC 1.39 0 0\nC 0.695 1.2038 0\nC -0.695 1.2038 0\nC -1.39 0 0\nC -0.695 -1.2038 0\nC 0.695 -1.2038 0\n";
    unicode_title: "1\nベンゼン å ✓\nH 0 0 0\n";
    awkward_title: "1\n@<TRIPOS> # data_ $$$$ \"quoted\nH 0 0 0\n";
    very_long_title: format!("1\n{}\nH 0 0 0\n", "long ".repeat(100));
    cubic_cell: lattice("5 0 0 0 5 0 0 0 5", "", PAIR);
    orthorhombic_cell: lattice("5 0 0 0 6 0 0 0 7", "", PAIR);
    triclinic_cell: lattice("6 0 0 1.5 5.5 0 0.5 1.0 6.5", "", PAIR);
    rotated_cell: lattice("3 4 0 -4 3 0 0 0 5", "", PAIR);
    left_handed_cell: lattice("0 5 0 6 0 0 0 0 7", "", PAIR);
    slab: lattice("5 0 0 0 5 0 0 0 15", "pbc=\"T T F\"", PAIR);
    wire: lattice("15 0 0 0 15 0 0 0 3", "pbc=\"F F T\"", PAIR);
    charged_crystal: lattice("5 0 0 0 5 0 0 0 5", "charge=1 multiplicity=1", "Na 0 0 0\n");
    atoms_outside_the_cell: lattice("5 0 0 0 5 0 0 0 5", "", "C -3 12 0\nO 1 2 -17\n");
    trajectory: format!("{0}{0}{0}", common::WATER);
    growing_trajectory: format!("1\n\nH 0 0 0\n{}", common::WATER);
    periodic_trajectory: format!("{0}{0}", common::PERIODIC);
    more_than_999_atoms: thousand();
}

#[test]
fn a_flat_cell_is_never_written_where_it_cannot_be_read() {
    let mut frames = tuimoledit::io::read(
        "# hf/3-21g\n\nt\n\n0 1\nH 0 0 0\nTv 0 1 8\nTv 1 7 0\nTv 0 1 8\n\n",
        "a.gjf",
    )
    .unwrap();
    for format in [tuimoledit::io::Format::Poscar, tuimoledit::io::Format::Cif] {
        let err = tuimoledit::io::write(format, &frames, None).unwrap_err();
        assert!(err.contains("flat"), "{err}");
    }
    let pdb = tuimoledit::io::write(tuimoledit::io::Format::Pdb, &frames, None).unwrap();
    assert!(pdb.notes.iter().any(|n| n.contains("flat")));
    frames[0].cell = None;
}

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Lines that no other test reached: refusals, limits and rarer words of the
//! file formats.

mod common;

use common::{app, press, sane, scratch, WATER};
use ratatui::backend::TestBackend;
use ratatui::Terminal;
use tuimoledit::io::{self, Format, Template};
use tuimoledit::mol::{formula, Frame};
use tuimoledit::ui;

fn read(text: &str, name: &str) -> Vec<Frame> {
    io::read(text, name).unwrap()
}

fn refuses(text: &str, command: &str, why: &str) {
    let mut a = app(text);
    a.command(command);
    assert!(
        a.error && a.message.contains(why),
        "{command}: {}",
        a.message
    );
    sane(&a);
}

#[test]
fn refusals_say_why() {
    refuses("2\n\nC 0 0 0\nO 5 0 0\n", "insert", "bonded");
    refuses(WATER, "ligand cl", "metal");
    // Cyclopropane: no bond of the ring has a side.
    let ring = "3\n\nC 0 0 0\nC 1.5 0 0\nC 0.75 1.3 0\n";
    let mut a = app(ring);
    a.command("sel 1 2");
    a.command("replace cl");
    assert!(a.error && a.message.contains("ring"), "{}", a.message);
    press(&mut a, "dis");
    assert!(a.error, "{}", a.message);
    assert_eq!(a.frame().atoms.len(), 3);
}

#[test]
fn a_chain_of_carbons_through_the_cell_is_not_turned() {
    // Carbyne along a: every atom is bonded to its own images.
    let text = "2\nLattice=\"2.6 0 0 0 9 0 0 0 9\"\nC 0 0 0\nC 1.3 0 0\n";
    for command in ["insert", "replace cl"] {
        let mut a = app(text);
        a.command("sel 1 2");
        let before = a.frame().clone();
        a.command(command);
        assert!(a.error, "{command}: {}", a.message);
        assert_eq!(a.frame().atoms.len(), before.atoms.len());
    }
}

#[test]
fn labels_show_what_is_set() {
    for (word, seen, hidden) in [
        ("number", "3", "H3"),
        ("element", "O", "O1"),
        ("full", "O1", "?"),
    ] {
        let mut a = app(WATER);
        a.command(&format!("set labels={word} noaxes"));
        a.command("set");
        assert!(
            a.message.contains(&format!("labels={word}")),
            "{}",
            a.message
        );
        a.message.clear();
        let mut t = Terminal::new(TestBackend::new(60, 20)).unwrap();
        t.draw(|s| ui::draw(s, &mut a)).unwrap();
        let shown = t.backend().to_string();
        // Below the title, above the status line.
        let view: String = shown.lines().skip(1).take(15).collect();
        assert!(
            view.contains(seen) && !view.contains(hidden),
            "{word}\n{shown}"
        );
    }
}

#[cfg(unix)]
#[test]
fn a_read_only_file_needs_force() {
    use std::os::unix::fs::PermissionsExt;
    let path = scratch("read-only").join("a.xyz");
    let mut a = app(WATER);
    a.command(&format!("w {}", path.display()));
    assert!(!a.error);
    std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o444)).unwrap();
    a.command(&format!("w {}", path.display()));
    assert!(a.error && a.message.contains("read-only"), "{}", a.message);
    a.command(&format!("w! {}", path.display()));
    assert!(!a.error, "{}", a.message);
    let mode = std::fs::metadata(&path).unwrap().permissions().mode();
    assert_eq!(mode & 0o777, 0o444);
}

#[test]
fn force_field_types_of_mol2() {
    for (kind, name, want) in [
        ("POT", "POT", 19),
        ("SOD", "SOD", 11),
        ("CAL", "CAL", 20),
        ("C0", "CA", 20),
        ("du", "DU", 0),
        ("Zn2+", "ZN", 30),
        ("K+", "K", 19),
        ("Cl-", "CL", 17),
        ("f", "F1", 9),
        ("ca", "C1", 6),
        ("os", "O1", 8),
        ("hc", "H1", 1),
    ] {
        let text = format!(
            "@<TRIPOS>MOLECULE\nx\n1 0\nSMALL\nNO_CHARGES\n\n@<TRIPOS>ATOM\n1 {name} 0 0 0 {kind}\n"
        );
        let f = io::read(&text, "a.mol2").unwrap_or_else(|e| panic!("{kind}: {e}"));
        assert_eq!(f[0].atoms[0].z, want, "{kind}");
    }
}

#[test]
fn isotopes_of_the_atom_block_by_element() {
    // One neutron more than the most abundant isotope.
    for (symbol, mass) in [
        ("H", 2),
        ("B", 12),
        ("C", 13),
        ("N", 15),
        ("O", 17),
        ("F", 20),
        ("Si", 29),
        ("P", 32),
        ("S", 33),
        ("Cl", 36),
        ("I", 128),
    ] {
        let text = format!(
            "x\n\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 {symbol:<3} 1  0\nM  END\n"
        );
        let t = Template::of(Format::Mol, &text).unwrap();
        let out = io::write(Format::Mol, &read(&text, "a.mol"), Some(&t)).unwrap();
        let want = format!("M  ISO  1   1 {mass:>3}");
        assert!(out.text.contains(&want), "{symbol}\n{}", out.text);
    }
}

#[test]
fn marks_in_a_v3000_file() {
    // Too far out for the columns of V2000, so it is written as V3000 again.
    let text = "x\n  t\n\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 0 0 0 0
M  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0 CHG=1 MASS=13\nM  V30 2 D 20000 0 0 0\nM  V30 END ATOM\nM  V30 END CTAB\nM  END\n";
    let t = Template::of(Format::Mol, text).unwrap();
    let out = io::write(Format::Mol, &read(text, "a.mol"), Some(&t)).unwrap();
    assert!(out.text.contains("CHG=1 MASS=13"), "{}", out.text);
    assert!(
        out.text
            .contains("H 20000.000000 0.000000 0.000000 0 MASS=2"),
        "{}",
        out.text
    );
}

#[test]
fn models_of_a_pdb_file() {
    let text = "1\nLattice=\"9 0 0 0 9 0 0 0 9\" charge=1 multiplicity=1\nNa 0 0 0\n1\nLattice=\"8 0 0 0 8 0 0 0 8\"\nNa 1 0 0\n";
    let f = read(text, "a.xyz");
    let out = io::write(Format::Pdb, &f, None).unwrap();
    assert!(
        out.notes.contains(&"one cell for all models"),
        "{:?}",
        out.notes
    );
    let back = read(&out.text, "a.pdb");
    assert_eq!(back.len(), 2);
    assert_eq!((back[0].state, back[1].state), (Some((1, 1)), Some((0, 2))));
    // The serial number has five columns.
    let many = Frame {
        atoms: vec![f[0].atoms[0]; 100_000],
        ..Frame::default()
    };
    assert!(io::write(Format::Pdb, &[many], None).is_err());
}

#[test]
fn cartesian_cif_with_disorder() {
    let text = "data_x\nloop_\n_atom_site_type_symbol\n_atom_site_Cartn_x\n_atom_site_Cartn_y\n_atom_site_Cartn_z\n_atom_site_disorder_group\nC 0 0 0 .\nO 1.2 0 0 1\nH 2.1 0 0 1\nN 0 1.2 0 2\n";
    assert_eq!(formula(&read(text, "a.cif")[0].atoms), "CHO");
}

#[test]
fn an_input_without_atoms_is_refused() {
    let gjf = "%chk=a.chk\n# hf/3-21g geom=check\n\nt\n\n0 1\n\n";
    assert_eq!(io::read(gjf, "a.gjf").unwrap_err(), "no atoms found");
    assert_eq!(
        io::read("! HF\n* xyz 0 1\n*\n", "a.inp").unwrap_err(),
        "no atoms found"
    );
}

#[test]
fn periodic_directions_follow_the_command() {
    let mut a = app("1\nLattice=\"9 0 0 0 9 0 0 0 9\" pbc=\"T T T\"\nNa 0 0 0\n");
    a.command("pbc ab");
    let text = io::write_xyz(std::slice::from_ref(a.frame()));
    assert!(text.contains("pbc=\"T T F\""), "{text}");
    assert_eq!(read(&text, "a.xyz")[0].pbc, [true, true, false]);
    // A bare state line gives way to the lattice.
    let mut a = app("1\n1 1\nNa 0 0 0\n");
    a.command("cell 9");
    let text = io::write_xyz(std::slice::from_ref(a.frame()));
    assert!(
        text.contains("charge=1 multiplicity=1") && !text.contains("\n1 1 "),
        "{text}"
    );
    assert_eq!(read(&text, "a.xyz")[0].state, Some((1, 1)));
}

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832

use tuimoledit::app::App;
use tuimoledit::geom::{angle_deg, v3};
use tuimoledit::groups::LINKERS;
use tuimoledit::ligand::{self, LIGANDS};
use tuimoledit::mol::{formula, Atom, Frame, Graph};

fn single(z: u8) -> App {
    let frame = Frame {
        atoms: vec![Atom {
            z,
            pos: v3(0.0, 0.0, 0.0),
        }],
        ..Frame::default()
    };
    App::new(vec![frame], None, "t")
}

fn ok(app: &mut App, command: &str) {
    app.command(command);
    assert!(!app.error, "{command}: {}", app.message);
}

/// A carbon chain with all hydrogens.
fn alkane(n: usize) -> App {
    let mut app = single(6);
    ok(&mut app, "fillh all");
    for _ in 1..n {
        let end = (0..app.natoms())
            .rfind(|&i| app.frame().atoms[i].z == 6)
            .unwrap();
        ok(&mut app, &format!("goto {}", end + 1));
        ok(&mut app, "add c");
    }
    app
}

fn carbons(app: &App) -> Vec<usize> {
    (0..app.natoms())
        .filter(|&i| app.frame().atoms[i].z == 6)
        .collect()
}

/// The bonds are those of `rings` independent rings and nothing overlaps.
fn sound(app: &App, rings: usize, what: &str) {
    let atoms = &app.frame().atoms;
    let g = Graph::perceive(atoms);
    assert_eq!(
        g.bonds.len() + 1,
        atoms.len() + rings,
        "{what}: {}",
        formula(atoms)
    );
    for i in 0..atoms.len() {
        for j in i + 1..atoms.len() {
            let d = (atoms[i].pos - atoms[j].pos).norm();
            assert!(d > 0.9, "{what}: atoms {i} and {j} at {d:.2}");
        }
    }
}

#[test]
fn every_linker_goes_into_a_bond_and_comes_out() {
    for linker in LINKERS {
        let mut app = alkane(4);
        let c = carbons(&app);
        ok(&mut app, &format!("sel {} {}", c[1] + 1, c[2] + 1));
        let before = app.natoms();
        ok(&mut app, &format!("insert {}", linker.name));
        let ring = usize::from(linker.name.ends_with("phenylene"));
        sound(&app, ring, linker.name);

        // Its heavy chain between the two halves can be taken out again.
        let new: Vec<String> = (before..app.natoms())
            .filter(|&i| app.frame().atoms[i].z != 1)
            .map(|i| (i + 1).to_string())
            .collect();
        ok(&mut app, &format!("contract {}", new.join(",")));
        assert_eq!(formula(&app.frame().atoms), "C4H10", "{}", linker.name);
        sound(&app, 0, linker.name);
    }
}

#[test]
fn insert_keeps_bond_lengths_and_angles() {
    let mut app = alkane(2);
    let c = carbons(&app);
    ok(&mut app, &format!("sel {} {}", c[0] + 1, c[1] + 1));
    ok(&mut app, "insert");
    assert_eq!(formula(&app.frame().atoms), "C3H8");
    let at = |i: usize| app.frame().atoms[i].pos;
    let middle = app.cursor;
    for end in [c[0], c[1]] {
        assert!(((at(end) - at(middle)).norm() - 1.52).abs() < 1e-6);
    }
    let angle = angle_deg(at(c[0]), at(middle), at(c[1]));
    assert!((angle - 111.0).abs() < 1.0, "{angle}");
}

#[test]
fn contract_resize_and_excise() {
    // Dimethyl ether to dimethyl sulfide to ethane.
    let mut app = alkane(2);
    let c = carbons(&app);
    ok(&mut app, &format!("sel {} {}", c[0] + 1, c[1] + 1));
    ok(&mut app, "insert o");
    assert_eq!(formula(&app.frame().atoms), "C2H6O");
    let o = app.cursor + 1;
    ok(&mut app, &format!("sel {o}"));
    ok(&mut app, "contract s");
    assert_eq!(formula(&app.frame().atoms), "C2H6S");
    let s = (0..app.natoms())
        .find(|&i| app.frame().atoms[i].z == 16)
        .unwrap();
    ok(&mut app, &format!("contract {}", s + 1));
    assert_eq!(formula(&app.frame().atoms), "C2H6");
    sound(&app, 0, "ethane");

    // Cutting the middle of butane leaves its ends, joined by each order.
    for (word, want) in [("", "C2H6"), ("double", "C2H4"), ("triple", "C2H2")] {
        let mut app = alkane(4);
        let c = carbons(&app);
        ok(
            &mut app,
            &format!("excise {},{} {word}", c[1] + 1, c[2] + 1),
        );
        assert_eq!(formula(&app.frame().atoms), want);
        sound(&app, 0, want);
    }
}

#[test]
fn bridge_edits_refuse_what_they_cannot_do() {
    let mut app = alkane(3);
    let c = carbons(&app);
    let before = app.frame().clone();
    for command in [
        "insert".to_string(),
        format!("sel {} {}", c[0] + 1, c[2] + 1),
        "insert".to_string(),
        "insert nothing".to_string(),
        "contract 1-11".to_string(),
        "excise 1 quadruple".to_string(),
        "ligand nh3".to_string(),
        "contract 99".to_string(),
    ] {
        app.command(&command);
        assert!(app.error || command.starts_with("sel"), "{command}");
        assert_eq!(app.frame(), &before, "{command}");
    }
}

#[test]
fn every_ligand_binds_through_its_donors_only() {
    for name in LIGANDS.iter().map(|l| l.0).chain(["ox"]) {
        let mut app = single(28);
        ok(&mut app, &format!("ligand {name}"));
        let rings = match name {
            // bipyridine: two pyridines and the chelate ring
            "bpy" | "pph3" => 3,
            "en" | "acac" | "ox" | "ph" | "py" => 1,
            _ => 0,
        };
        sound(&app, rings, name);
        let donors = ligand::parse(name).unwrap().denticity();
        assert_eq!(app.graph.degree(0), donors, "{name}: metal neighbours");
    }
}

#[test]
fn ligands_are_exchanged_on_a_polyhedron() {
    let mut app = single(26);
    ok(&mut app, "ligand co co co co co co");
    assert_eq!(formula(&app.frame().atoms), "C6FeO6");
    let donors: Vec<usize> = app.graph.neighbors(0).collect();
    assert_eq!(donors.len(), 6);
    let at = |i: usize| app.frame().atoms[i].pos;
    for (k, &i) in donors.iter().enumerate() {
        for &j in &donors[k + 1..] {
            let angle = angle_deg(at(i), at(0), at(j));
            assert!((angle - 90.0).abs() < 1e-3 || (angle - 180.0).abs() < 1e-3);
        }
    }

    // Two cis carbonyls for one bipyridine.
    let cis = donors[1..]
        .iter()
        .find(|&&j| angle_deg(at(donors[0]), at(0), at(j)) < 100.0)
        .copied()
        .unwrap();
    ok(
        &mut app,
        &format!("ligand metal=1 remove={},{} bpy", donors[0] + 1, cis + 1),
    );
    assert_eq!(
        formula(&app.frame().atoms),
        "C14H8FeN2O4",
        "{}",
        app.message
    );
    assert_eq!(app.graph.degree(app.cursor), 6);
    sound(&app, 3, "Fe(CO)4(bpy)");

    // Removing bipyridine takes the whole ligand, by either nitrogen.
    let n = (0..app.natoms())
        .find(|&i| app.frame().atoms[i].z == 7)
        .unwrap();
    ok(&mut app, &format!("ligand remove={}", n + 1));
    assert_eq!(formula(&app.frame().atoms), "C4FeO4");
    ok(&mut app, "ligand nh3 vacant=1");
    assert_eq!(app.graph.degree(app.cursor), 5);
    app.command("ligand nh3 nh3");
    assert!(app.error, "only one site is left");
}

#[test]
fn square_planar_platinum() {
    let mut app = single(78);
    ok(&mut app, "ligand cl cl nh3 nh3");
    let donors: Vec<usize> = app.graph.neighbors(0).collect();
    let at = |i: usize| app.frame().atoms[i].pos;
    for &i in &donors {
        assert!(at(i).z.abs() < 1e-6, "planar");
    }
    let cl: Vec<usize> = donors
        .into_iter()
        .filter(|&i| app.frame().atoms[i].z == 17)
        .collect();
    ok(
        &mut app,
        &format!("ligand remove={},{} en", cl[0] + 1, cl[1] + 1),
    );
    assert_eq!(app.graph.degree(app.cursor), 4);
    sound(&app, 1, "Pt(en)(NH3)2");
}

#[test]
fn the_order_of_ligands_chooses_cis_or_trans() {
    for (order, expected) in [("cl co co cl co co", 180.0), ("cl cl co co co co", 90.0)] {
        let mut app = single(26);
        ok(&mut app, &format!("ligand {order}"));
        let at = |i: usize| app.frame().atoms[i].pos;
        let cl: Vec<usize> = (0..app.natoms())
            .filter(|&i| app.frame().atoms[i].z == 17)
            .collect();
        let angle = angle_deg(at(cl[0]), at(0), at(cl[1]));
        assert!((angle - expected).abs() < 1e-3, "{order}: {angle}");
    }
}

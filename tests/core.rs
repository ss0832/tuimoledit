#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832

use tuimoledit::app::{parse_atoms, parse_piece, App};
use tuimoledit::edit::{self, Piece};
use tuimoledit::geom::{angle_deg, v3, Vec3};
use tuimoledit::groups::GROUPS;
use tuimoledit::mol::{formula, Atom, Frame, Graph};
use tuimoledit::{io, view};

fn atom(z: u8, x: f64, y: f64, zz: f64) -> Atom {
    Atom {
        z,
        pos: v3(x, y, zz),
    }
}

fn frame(atoms: Vec<Atom>) -> Frame {
    Frame {
        atoms,
        ..Frame::default()
    }
}

/// An element with hydrogens filled.
fn hydride(z: u8) -> Frame {
    let mut f = frame(vec![atom(z, 0.0, 0.0, 0.0)]);
    let g = Graph::perceive(&f.atoms);
    edit::fill_hydrogens(&mut f, &g, &[0]);
    f
}

fn butane() -> Frame {
    // methane -> propane-like chain: one H replaced by ethyl, then one by methyl
    let mut f = hydride(6);
    let g = Graph::perceive(&f.atoms);
    edit::replace_side(&mut f, &g, 0, 1, parse_piece("et").unwrap().0, true).unwrap();
    let g = Graph::perceive(&f.atoms);
    let h = g.neighbors(0).find(|&j| f.atoms[j].z == 1).unwrap();
    edit::replace_side(&mut f, &g, 0, h, parse_piece("me").unwrap().0, true).unwrap();
    f
}

/// Carbons of butane in chain order.
fn carbons(f: &Frame) -> Vec<usize> {
    let g = Graph::perceive(&f.atoms);
    let cc = |i: usize| {
        g.neighbors(i)
            .filter(|&j| f.atoms[j].z == 6)
            .collect::<Vec<_>>()
    };
    let end = (0..f.atoms.len())
        .find(|&i| f.atoms[i].z == 6 && cc(i).len() == 1)
        .unwrap();
    let mut chain = vec![end];
    while let Some(&next) = cc(*chain.last().unwrap())
        .iter()
        .find(|j| !chain.contains(j))
    {
        chain.push(next);
    }
    chain
}

#[test]
fn distances_angles_and_dihedrals_are_set_in_every_mode() {
    let base = butane();
    assert_eq!(formula(&base.atoms), "C4H10");
    let g = Graph::perceive(&base.atoms);
    assert_eq!(g.bonds.len(), 13);
    let c = carbons(&base);
    let cases: [(&[usize], f64); 5] = [
        (&c[1..3], 1.70),
        (&c[0..3], 130.0),
        (&c[0..4], 62.5),
        (&c[0..4], -118.0),
        (&c[0..4], 180.0),
    ];
    for (sel, target) in cases {
        for mode in 0..edit::modes(sel.len()).len() {
            let mut f = base.clone();
            let plan = edit::plan(&g, sel, mode).unwrap();
            edit::set_value(&mut f, sel, &plan, target).unwrap();
            let got = edit::measure(&f, sel).unwrap();
            let diff = (got - target + 180.0).rem_euclid(360.0) - 180.0;
            assert!(diff.abs() < 1e-6, "{sel:?} mode {mode}: {got} != {target}");
            // Moving whole fragments keeps the number of bonds.
            if mode == 0 {
                assert_eq!(
                    Graph::perceive(&f.atoms).bonds.len(),
                    13,
                    "{sel:?} {target}"
                );
            }
        }
    }
}

#[test]
fn atoms_out_of_chain_order_still_reach_the_value() {
    let base = butane();
    let g = Graph::perceive(&base.atoms);
    let c = carbons(&base);
    for sel in [
        [c[1], c[0], c[2], c[3]],
        [c[0], c[2], c[1], c[3]],
        [c[3], c[0], c[1], c[2]],
    ] {
        for mode in 0..4 {
            let mut f = base.clone();
            let plan = edit::plan(&g, &sel, mode).unwrap();
            let before = edit::measure(&f, &sel).unwrap();
            edit::set_value(&mut f, &sel, &plan, before + 25.0).unwrap();
            let diff = edit::measure(&f, &sel).unwrap() - before - 25.0;
            let diff = (diff + 180.0).rem_euclid(360.0) - 180.0;
            // "both sides" of an out-of-order choice may share atoms.
            if plan.note.is_none() || mode < 3 {
                assert!(diff.abs() < 1e-6, "{sel:?} mode {mode}: off by {diff}");
            }
        }
    }
}

#[test]
fn a_ring_moves_the_atom_alone() {
    let ring = benzene();
    let g = Graph::perceive(&ring.atoms);
    let plan = edit::plan(&g, &[0, 1], 0).unwrap();
    assert_eq!(plan.moves, vec![(vec![1], 1.0)]);
    assert!(plan.note.is_some());
    let mut f = ring.clone();
    assert!(edit::replace_side(&mut f, &g, 0, 1, Piece::Element(1), true).is_err());
}

fn benzene() -> Frame {
    frame(
        (0..6)
            .map(|k| {
                let a = (k as f64 * 60.0).to_radians();
                atom(6, 1.395 * a.cos(), 1.395 * a.sin(), 0.0)
            })
            .collect(),
    )
}

#[test]
fn hydrogens_follow_valence_and_geometry() {
    for (z, text) in [(6, "CH4"), (7, "H3N"), (8, "H2O"), (9, "FH"), (26, "Fe")] {
        assert_eq!(formula(&hydride(z).atoms), text);
    }
    let m = hydride(6);
    for i in 1..5 {
        for j in i + 1..5 {
            let a = angle_deg(m.atoms[i].pos, m.atoms[0].pos, m.atoms[j].pos);
            assert!((a - 109.47).abs() < 0.1, "{a}");
        }
    }

    let mut ring = benzene();
    let g = Graph::perceive(&ring.atoms);
    edit::fill_hydrogens(&mut ring, &g, &[0, 1, 2, 3, 4, 5]);
    assert_eq!(formula(&ring.atoms), "C6H6");
    assert!(ring.atoms.iter().all(|a| a.pos.z.abs() < 1e-6));

    for (bond, text) in [(1.33, "C2H4"), (1.20, "C2H2"), (1.53, "C2H6")] {
        let mut f = frame(vec![atom(6, 0.0, 0.0, 0.0), atom(6, bond, 0.0, 0.0)]);
        let g = Graph::perceive(&f.atoms);
        edit::fill_hydrogens(&mut f, &g, &[0, 1]);
        assert_eq!(formula(&f.atoms), text);
        let from = |a: &Atom| a.pos - f.atoms[0].pos;
        let axis = from(&f.atoms[1]).unit().unwrap();
        if bond < 1.25 {
            let line = |a: &Atom| from(a).cross(axis).norm() < 1e-6;
            assert!(f.atoms.iter().all(line), "{text} is linear");
        } else if bond < 1.4 {
            let n = axis.cross(from(&f.atoms[2])).unit().unwrap();
            let flat = |a: &Atom| from(a).dot(n).abs() < 1e-6;
            assert!(f.atoms.iter().all(flat), "{text} is planar");
        }
    }
}

#[test]
fn every_group_has_the_intended_bonds() {
    for group in GROUPS {
        // Replace one hydrogen of methane.
        let mut f = hydride(6);
        let g = Graph::perceive(&f.atoms);
        edit::replace_side(&mut f, &g, 0, 1, Piece::Group(group), true).unwrap();
        let n = f.atoms.len();
        let rings = usize::from(group.name == "ph");
        let bonds = Graph::perceive(&f.atoms).bonds.len();
        assert_eq!(
            bonds,
            n - 1 + rings,
            "{}: {}",
            group.name,
            formula(&f.atoms)
        );
        for i in 0..n {
            for j in i + 1..n {
                let d = (f.atoms[i].pos - f.atoms[j].pos).norm();
                assert!(d > 0.9, "{}: atoms {i} {j} at {d}", group.name);
            }
        }
    }
}

#[test]
fn symbols_and_group_names() {
    let name = |s: &str| parse_piece(s).map(|p| p.1);
    assert_eq!(name("Ac").unwrap(), "Ac"); // actinium
    assert_eq!(name("ac").unwrap(), "COMe");
    assert_eq!(name("c").unwrap(), "C");
    assert_eq!(name("Cl").unwrap(), "Cl");
    assert!(name("zz").is_err());
    assert_eq!(parse_atoms(&["3,1-2", "3"], 5).unwrap(), vec![2, 0, 1]);
    assert!(parse_atoms(&["0"], 5).is_err());
    assert!(parse_atoms(&["2-9999999999"], 5).is_err());
}

#[test]
fn xyz_round_trip_and_comment_rules() {
    let text = "2\nstep 3 energy=-1955.79 E -76.4\nH 0 0 0\nH 0 0 0.74\n2\nb\n1 0 0 0\nh1 1 0 0\n";
    let frames = io::read(text, "a.xyz").unwrap();
    assert_eq!(frames.len(), 2);
    assert_eq!(
        io::comment_for(&frames[0]),
        "step 3 energy=-1955.79 E -76.4"
    );
    let mut f = frames[0].clone();
    f.edited = true;
    assert_eq!(io::comment_for(&f), "step E (edited with tuimoledit)");
    let again = io::read(&io::write_xyz(&frames), "a.xyz").unwrap();
    assert_eq!(again[1].atoms, frames[1].atoms);

    let ext = "1\nLattice=\"5 0 0 0 5 0 0 0 5\" Properties=species:S:1:pos:R:3 energy=-1.0 pbc=\"T T T\"\nNa 0 0 0\n";
    let mut f = io::read(ext, "a.xyz").unwrap().remove(0);
    assert!(f.cell.is_some());
    f.edited = true;
    assert_eq!(
        io::comment_for(&f),
        "Lattice=\"5 0 0 0 5 0 0 0 5\" pbc=\"T T T\" (edited with tuimoledit)"
    );
    let moved = "1\nProperties=species:S:1:forces:R:3:pos:R:3\nH 0 0 0 1 2 3\n";
    let moved = io::read(moved, "a.xyz").unwrap();
    assert_eq!(moved[0].atoms[0].pos.z, 3.0);
    let bad = "1\nProperties=species:S:1:forces:R:3\nH 0 0 0\n";
    assert!(io::read(bad, "a.xyz").is_err());

    // A state line survives edits, with a multiplicity that fits.
    let ion = io::read("1\n1 1\nH 0 0 0\n", "a.xyz").unwrap().remove(0);
    assert_eq!(ion.state, Some((1, 1)));
    assert_eq!(io::fit_multiplicity(&ion.atoms, 0, 1), 2);

    // Atom lines alone, a BOM and UTF-16.
    assert_eq!(
        io::read("O 0 0 0\nH 0 0 1\n", "").unwrap()[0].atoms.len(),
        2
    );
    let utf16: Vec<u8> = [0xff, 0xfe]
        .into_iter()
        .chain(
            "1\r\n\r\nH 0 0 0\r\n"
                .encode_utf16()
                .flat_map(u16::to_le_bytes),
        )
        .collect();
    assert_eq!(
        io::read(&io::decode(&utf16).unwrap(), "-").unwrap()[0]
            .atoms
            .len(),
        1
    );
}

#[test]
fn broken_input_is_refused_without_panic() {
    for (text, name) in [
        ("", "a.xyz"),
        ("999999999999\n\nH 0 0 0\n", "a.xyz"),
        ("18446744073709551615\n\n", "a.xyz"),
        ("2\n\nH 0 0 0\n", "a.xyz"),
        ("1\n\nQq 0 0 0\n", "a.xyz"),
        ("1\n\nH nan 0 0\n", "a.xyz"),
        ("1\n\nH 0 0\n", "a.xyz"),
        ("x", "a.mol"),
        (
            "a\nb\nc\n  9  0  0  0  0  0  0  0  0  0999 V2000\n",
            "a.mol",
        ),
        ("#p hf\n\nt\n\n0 1\nC\nH 1 1.0\n\n", "a.gjf"),
        ("! HF\n", "a.inp"),
        ("@<TRIPOS>ATOM\n1 C1\n", "a.mol2"),
    ] {
        assert!(io::read(text, name).is_err(), "{text:?}");
    }
    assert!(io::decode(b"\0\x01\x02").is_err());
}

#[test]
fn other_formats() {
    let gjf = "%chk=a\n#p opt b3lyp\n\ncation\n\n1 1\nO 0 0 0\nH 1 1.0\nH 1 1.0 2 104.5\n\n";
    let f = &io::read(gjf, "a.gjf").unwrap_err();
    assert!(f.contains("Cartesian"), "{f}");
    let gjf = "#p opt\n\ncation\n\n1 1\nO 0 0 0 0\nH-HW 0 0 0 1.0\nH(Iso=2) 0 1.0 0 0\n\n";
    let f = io::read(gjf, "a.com").unwrap().remove(0);
    assert_eq!((f.atoms.len(), f.state), (3, Some((1, 1))));
    assert_eq!(io::comment_for(&f), "1 1");

    let mol = "w\n\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 O   0  0\n    0.9600    0.0000    0.0000 H   0  0\n  1  2  1  0\nM  CHG  1   1  -1\nM  END\n$$$$\n";
    assert_eq!(io::read(mol, "a.sdf").unwrap()[0].state, Some((-1, 1)));

    let mol2 =
        "@<TRIPOS>MOLECULE\nm\n 1 0\n@<TRIPOS>ATOM\n 1 C1 0.0 0.0 0.0 C.ar 1 X 0\n@<TRIPOS>BOND\n";
    assert_eq!(io::read(mol2, "a.mol2").unwrap()[0].atoms[0].z, 6);

    let inp = "! HF\n* xyz 0 2\n H 0 0 0\n*\n";
    assert_eq!(io::read(inp, "a.inp").unwrap()[0].state, Some((0, 2)));
}

#[test]
fn editing_commands_undo_and_saving() {
    let dir = std::env::temp_dir().join(format!("tuimoledit-test-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let input = dir.join("m.xyz");
    let text = io::write_xyz(&[hydride(6)]).replacen("\n\n", "\ne=-1.5 start\n", 1);
    std::fs::write(&input, &text).unwrap();
    let mut app = App::new(io::read(&text, "m.xyz").unwrap(), Some(&input), "x");

    app.command("sel 1 2");
    app.command("replace ph");
    assert!(!app.error, "{}", app.message);
    assert_eq!(formula(&app.frame().atoms), "C7H8");
    assert_eq!(app.selection.len(), 2);
    app.command("dist 1.6");
    assert!(app.dirty && !app.error, "{}", app.message);
    app.command("q");
    assert!(!app.quit, "the first q only warns");

    app.command("w");
    let out = dir.join("m_edited.xyz");
    let saved = std::fs::read_to_string(&out).unwrap();
    assert!(saved.contains("start (edited with tuimoledit)"), "{saved}");
    assert!(!app.dirty);
    app.command("w m.xyz.nope/x.xyz");
    assert!(app.error);
    app.command(&format!("w {}", input.display()));
    assert!(app.error, "an existing file needs w!");
    assert_eq!(std::fs::read_to_string(&input).unwrap(), text);

    app.command("delete all");
    assert!(app.error);
    app.command("delete 1-999");
    assert!(app.error);
    app.command(&format!("delete 1-{}", app.natoms()));
    assert_eq!(app.natoms(), 0);
    app.command("fillh all");
    app.command("add c");
    assert_eq!(formula(&app.frame().atoms), "CH4");

    // Undo everything: the original structure and comment come back.
    for _ in 0..10 {
        app.key(ratatui::crossterm::event::KeyCode::Char('u').into());
    }
    assert_eq!(formula(&app.frame().atoms), "CH4");
    assert_eq!(io::comment_for(app.frame()), "e=-1.5 start");
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn rendering_copes_with_extremes() {
    let cases = [
        Frame::default(),
        frame(vec![atom(6, 0.0, 0.0, 0.0)]),
        frame(vec![
            atom(6, -9e6, 0.0, 0.0),
            atom(6, 9e6, 0.0, 0.0),
            atom(0, 0.0, 0.0, 0.0),
        ]),
        benzene(),
    ];
    for f in cases {
        let mut app = App::new(vec![f], None, "t");
        for look in [
            view::Look::BallStick,
            view::Look::Spacefill,
            view::Look::Ascii,
        ] {
            app.look = look;
            for (w, h) in [(0, 0), (1, 1), (80, 24)] {
                app.camera.fit(&app.frames[0], look, w, h);
                app.camera.zoom *= 50.0;
                view::render(&tuimoledit::ui::scene(&app), w, h);
            }
        }
    }
    let cam = view::Camera::default();
    let p = v3(0.3, -0.7, 0.2);
    let (x, y, d) = cam.project(p, 80, 24);
    let q: Vec3 = cam.unproject((x / 2.0) as u16, (y / 4.0) as u16, d, 80, 24);
    assert!((p - q).norm() < 0.3);
}

#[test]
fn building_on_a_saturated_atom_takes_a_hydrogen() {
    // methane -> ethane -> ethanol
    let mut app = App::new(vec![hydride(6)], None, "t");
    app.command("add c");
    assert_eq!(formula(&app.frame().atoms), "C2H6");
    assert_eq!(app.graph.bonds.len(), 7);
    app.command("add oh");
    assert_eq!(formula(&app.frame().atoms), "C2H6O", "{}", app.message);
    assert_eq!(app.graph.bonds.len(), 8);
}

#[test]
fn view_settings_and_vi_style_commands() {
    use tuimoledit::view::{Labels, Look};
    let mut app = App::new(vec![hydride(6)], None, "t");
    for c in [
        "set style=space labels=none nocolor fps=20 bounce",
        "set",
        "rotate y 30",
        "zoom 1.5",
        "fit",
        "reset",
        "3",
        "undo",
        "redo",
    ] {
        app.command(c);
        assert!(
            !app.error || c == "undo" || c == "redo",
            "{c}: {}",
            app.message
        );
    }
    assert_eq!(
        (app.look, app.labels, app.color),
        (Look::Spacefill, Labels::None, false)
    );
    assert_eq!(app.fps, 20.0);
    assert!(app.bounce);
    assert_eq!(app.cursor, 2, ":3 goes to atom 3");
    for bad in [
        "set style=cube",
        "set fps=x",
        "rotate q 1",
        "zoom 0",
        "99",
        "play",
    ] {
        app.command(bad);
        assert!(app.error, "{bad}");
    }
    // :x writes only when something changed.
    let mut clean = App::new(vec![hydride(6)], None, "t");
    clean.command("x");
    assert!(clean.quit && !clean.error);
}

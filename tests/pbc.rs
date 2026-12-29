#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Periodic boundary conditions.

use ratatui::backend::TestBackend;
use ratatui::Terminal;
use tuimoledit::app::App;
use tuimoledit::cell::{self, Lattice};
use tuimoledit::geom::{v3, Vec3};
use tuimoledit::mol::{Frame, Graph};
use tuimoledit::{edit, io, ui, view};

const BOX: &str = "Lattice=\"10 0 0 0 10 0 0 0 10\"";

fn app(text: &str, name: &str) -> App {
    App::new(io::read(text, name).unwrap(), None, "p")
}

fn ok(app: &mut App, line: &str) {
    app.command(line);
    assert!(!app.error, "{line}: {}", app.message);
}

fn value(app: &App) -> f64 {
    edit::measure(app.frame(), &app.selection).unwrap()
}

/// A water molecule split over the corner of the box.
fn water() -> App {
    app(
        &format!("3\n{BOX}\nO 0.1 0.1 0.1\nH 9.36 0.686 0.1\nH 0.857 0.686 0.1\n"),
        "w.xyz",
    )
}

/// Ethane lying across the x boundary.
fn ethane() -> App {
    let mut a = app("2\n\nC 9.6 5 5\nC 1.13 5 5\n", "e.xyz");
    ok(&mut a, "cell 10 10 10");
    ok(&mut a, "%fillh");
    assert_eq!(a.natoms(), 8);
    a
}

fn lengths(f: &Frame, g: &Graph) -> Vec<f64> {
    (0..f.atoms.len())
        .flat_map(|i| g.vectors(f, i).map(|(_, v)| v.norm()).collect::<Vec<_>>())
        .collect()
}

fn assert_bonds_are_short(app: &App) {
    for l in lengths(app.frame(), &app.graph) {
        assert!(l > 0.8 && l < 2.0, "bond of {l}");
    }
}

#[test]
fn bonds_and_measurements_use_nearest_images() {
    let mut a = water();
    assert_eq!(a.graph.bonds.len(), 2);
    assert_bonds_are_short(&a);
    ok(&mut a, "sel 2 1 3");
    assert!((value(&a) - 104.5).abs() < 1.0, "{}", value(&a));
    ok(&mut a, "sel 1 2");
    assert!((value(&a) - 0.9).abs() < 0.1);
    // Without periodicity the atoms are far apart.
    ok(&mut a, "pbc off");
    assert!(a.graph.bonds.len() < 2 && value(&a) > 9.0);
    ok(&mut a, "undo");
    assert_eq!(a.graph.bonds.len(), 2);
}

#[test]
fn skewed_cells_find_the_shortest_image() {
    let l = Lattice::new(
        [v3(3.0, 0.0, 0.0), v3(7.0, 3.0, 0.0), v3(0.0, 0.0, 4.0)],
        [true; 3],
    )
    .unwrap();
    for k in 0..200 {
        let t = k as f64;
        let d = v3(
            (t * 1.7).sin() * 20.0,
            (t * 0.9).cos() * 20.0,
            (t * 0.31).sin() * 9.0,
        );
        let best = l.minimum_image(d).norm();
        let mut brute = f64::MAX;
        for i in -40..=40 {
            for j in -12..=12 {
                for m in -4..=4 {
                    brute = brute.min((d + l.translation([i, j, m])).norm());
                }
            }
        }
        assert!((best - brute).abs() < 1e-9, "{d:?}: {best} {brute}");
    }
    assert!(
        Lattice::new([v3(1.0, 0.0, 0.0); 3], [true; 3]).is_none(),
        "flat"
    );
}

#[test]
fn a_small_cell_counts_every_image() {
    // Diamond, primitive cell: two atoms, four bonds through different images.
    let a = 3.567 / 2.0;
    let text = format!(
        "2\nLattice=\"0 {a} {a} {a} 0 {a} {a} {a} 0\"\nC 0 0 0\nC {q} {q} {q}\n",
        q = 3.567 / 4.0
    );
    let mut d = app(&text, "d.xyz");
    assert_eq!(d.graph.bonds.len(), 4);
    assert_eq!((d.graph.degree(0), d.graph.degree(1)), (4, 4));
    ok(&mut d, "%fillh");
    assert_eq!(d.natoms(), 2, "saturated");
    assert!(d.graph.side(0, 1).is_none());
    ok(&mut d, "supercell 2 2 2");
    assert_eq!((d.natoms(), d.graph.bonds.len()), (16, 32));
    assert!((0..16).all(|i| d.graph.degree(i) == 4));
    // One atom per cell is bonded to its own images.
    let chain = app("1\nLattice=\"1.5 0 0 0 9 0 0 0 9\"\nC 0 0 0\n", "c.xyz");
    assert_eq!((chain.graph.bonds.len(), chain.graph.degree(0)), (1, 2));
    assert!(chain.graph.is_infinite(&[0]));
}

#[test]
fn edits_work_across_the_boundary() {
    let mut a = ethane();
    assert_bonds_are_short(&a);
    ok(&mut a, "sel 1 2");
    ok(&mut a, "dist 1.7");
    assert!((value(&a) - 1.7).abs() < 1e-9);
    assert_eq!(a.graph.bonds.len(), 7);
    // The methyl groups moved as wholes although their atoms are wrapped.
    for i in 0..8 {
        for (_, v) in a.graph.vectors(a.frame(), i) {
            assert!(v.norm() < 1.75, "{}", v.norm());
        }
    }
    ok(&mut a, "dist 1.53");
    let h1 = a.graph.neighbors(0).find(|&j| j != 1).unwrap();
    let h2 = a.graph.neighbors(1).find(|&j| j != 0).unwrap();
    ok(&mut a, &format!("angle {} 1 2 100", h1 + 1));
    assert!((value(&a) - 100.0).abs() < 1e-6);
    ok(&mut a, "undo");
    ok(&mut a, &format!("dihedral {} 1 2 {} 30", h1 + 1, h2 + 1));
    assert!((value(&a) - 30.0).abs() < 1e-6);
    assert_bonds_are_short(&a);
    assert_eq!(a.graph.bonds.len(), 7);
}

#[test]
fn bridges_ligands_and_groups_work_across_the_boundary() {
    let mut a = ethane();
    ok(&mut a, "sel 1 2");
    ok(&mut a, "insert o");
    assert_eq!(a.natoms(), 9);
    assert_eq!(a.graph.bonds.len(), 8);
    assert_bonds_are_short(&a);
    ok(&mut a, "sel 9");
    ok(&mut a, "excise");
    assert_eq!((a.natoms(), a.graph.bonds.len()), (8, 7));
    assert_bonds_are_short(&a);
    ok(&mut a, "sel 1 2");
    ok(&mut a, "replace ph");
    assert_bonds_are_short(&a);

    let mut m = app(&format!("1\n{BOX}\nFe 0 0 0\n"), "m.xyz");
    ok(&mut m, "ligand co co co co co co");
    assert_eq!((m.natoms(), m.graph.degree(0)), (13, 6));
    ok(&mut m, "wrap");
    assert_eq!(m.graph.degree(0), 6);
    let donor = m.graph.neighbors(0).next().unwrap();
    ok(&mut m, &format!("sel 1 {}", donor + 1));
    ok(&mut m, "ligand cl");
    assert_eq!((m.natoms(), m.graph.degree(0)), (12, 6));
}

#[test]
fn a_periodic_network_is_not_turned_or_torn() {
    // A polyethylene-like chain closed through the boundary.
    let text = "2\nLattice=\"2.54 0 0 0 12 0 0 0 12\"\nC 0 0 0\nC 1.27 0.87 0\n";
    let mut a = app(text, "pe.xyz");
    ok(&mut a, "%fillh");
    assert_eq!((a.natoms(), a.graph.bonds.len()), (6, 6));
    assert!(a.graph.side(0, 1).is_none());
    a.command("sel 1 2");
    a.command("insert");
    assert!(a.error);
}

#[test]
fn atoms_outside_the_cell_are_bonded_to_the_right_images() {
    // Every atom of ethane is moved by its own lattice vectors.
    let reference = ethane();
    let mut moved = reference.frame().clone();
    let c = moved.cell.unwrap();
    for (i, a) in moved.atoms.iter_mut().enumerate() {
        let k = i as i32;
        a.pos = a.pos
            + c[0] * f64::from(k % 5 - 2)
            + c[1] * f64::from(k % 3 - 1)
            + c[2] * f64::from(3 - k);
    }
    let g = Graph::of(&moved);
    assert_eq!(g.bonds.len(), 7);
    let mut expected = lengths(reference.frame(), &reference.graph);
    let mut got = lengths(&moved, &g);
    expected.sort_by(f64::total_cmp);
    got.sort_by(f64::total_cmp);
    assert!(expected.iter().zip(&got).all(|(a, b)| (a - b).abs() < 1e-9));
}

#[test]
fn wrap_unwrap_and_supercell() {
    let mut a = water();
    ok(&mut a, "unwrap");
    let p: Vec<Vec3> = a.frame().atoms.iter().map(|x| x.pos).collect();
    assert!((p[1] - p[0]).norm() < 1.0 && (p[2] - p[0]).norm() < 1.0);
    ok(&mut a, "wrap");
    let l = a.frame().lattice().unwrap();
    for x in &a.frame().atoms {
        assert!(l
            .fractional(x.pos)
            .iter()
            .all(|&f| (-1e-6..1.0).contains(&f)));
    }
    assert_eq!(a.graph.bonds.len(), 2);
    ok(&mut a, "supercell 2 1 3");
    assert_eq!((a.natoms(), a.graph.bonds.len()), (18, 12));
    assert!((a.frame().cell.unwrap()[0].x - 20.0).abs() < 1e-9);
    assert_bonds_are_short(&a);
}

#[test]
fn cell_commands_reject_nonsense() {
    let mut a = water();
    for line in [
        "cell 0 0 0",
        "cell 1 2",
        "cell 5 5 5 1 1 170",
        "cell 0.1 9 9",
        "cell nan 1 1",
        "cell 1e99 1 1",
        "pbc q",
        "supercell 0 1 1",
        "supercell 50 50 50",
        "supercell 2",
    ] {
        a.command(line);
        assert!(a.error, "{line}: {}", a.message);
    }
    ok(&mut a, "cell off");
    for line in ["pbc on", "wrap", "unwrap", "supercell 2 2 2"] {
        a.command(line);
        assert!(a.error, "{line}");
    }
    let c = cell::from_parameters([3.0, 4.0, 5.0, 80.0, 95.0, 120.0]).unwrap();
    for (got, want) in cell::parameters(&c)
        .iter()
        .zip([3.0, 4.0, 5.0, 80.0, 95.0, 120.0])
    {
        assert!((got - want).abs() < 1e-9);
    }
}

#[test]
fn the_cell_survives_saving() {
    let same = |f: &Frame| {
        let back = io::read(&io::write_xyz(std::slice::from_ref(f)), "a.xyz").unwrap();
        let (a, b) = (f.cell, back[0].cell);
        match (a, b) {
            (Some(a), Some(b)) => {
                assert!(a.iter().zip(&b).all(|(&x, &y)| (x - y).norm() < 1e-6));
            }
            _ => assert_eq!(a, b),
        }
        assert_eq!(f.pbc, back[0].pbc);
        assert_eq!(Graph::of(f).bonds.len(), Graph::of(&back[0]).bonds.len());
        back[0].comment.clone()
    };
    let mut a = water();
    same(a.frame());
    ok(&mut a, "pbc ab");
    same(a.frame());
    ok(&mut a, "cell 11 12 13 90 90 120");
    let comment = same(a.frame());
    assert_eq!(comment.matches("Lattice=").count(), 1, "{comment}");
    assert_eq!(comment.matches("pbc=").count(), 1, "{comment}");
    ok(&mut a, "cell off");
    assert!(!same(a.frame()).contains("Lattice"));
    // Gaussian translation vectors.
    let gjf = "# hf\n\nchain\n\n0 1\nC 0 0 0\nC 1.27 0.87 0\nTv 2.54 0.0 0.0\n\n";
    let mut g = app(gjf, "a.gjf");
    assert_eq!(g.frame().pbc, [true, false, false]);
    assert_eq!(g.graph.bonds.len(), 2);
    same(g.frame());
    ok(&mut g, "%fillh");
    same(g.frame());
}

fn screen(a: &mut App, w: u16, h: u16) -> String {
    let mut t = Terminal::new(TestBackend::new(w, h)).unwrap();
    t.draw(|s| ui::draw(s, a)).unwrap();
    let cells = &t.backend().buffer().content;
    cells
        .chunks(w as usize)
        .map(|r| r.iter().map(|c| c.symbol()).collect::<String>() + "\n")
        .collect()
}

#[test]
fn axes_sit_in_the_lower_left_corner() {
    let mut a = water();
    for style in ["ball", "ascii", "space"] {
        ok(&mut a, &format!("set style={style}"));
        let text = screen(&mut a, 100, 30);
        let low: String = text
            .lines()
            .skip(20)
            .take(8)
            .map(|l| l.chars().take(18).collect::<String>() + "\n")
            .collect();
        for name in ['x', 'y', 'z'] {
            assert!(low.contains(name), "{style} {name}:\n{low}");
        }
    }
    ok(&mut a, "set noaxes style=ball");
    let (canvas, _) = view::render(&ui::scene(&a), 98, 26);
    assert!(!canvas.to_text().contains('x'));
    // They turn with the view: after a quarter turn about y, x points away.
    ok(&mut a, "set axes");
    let row = |a: &App, ch: char| {
        let (canvas, _) = view::render(&ui::scene(a), 98, 26);
        canvas
            .to_text()
            .lines()
            .enumerate()
            .find_map(|(r, l)| l.chars().take(18).position(|c| c == ch).map(|col| (col, r)))
    };
    let before = row(&a, 'x').unwrap();
    ok(&mut a, "rotate z 90");
    let after = row(&a, 'x').unwrap();
    assert!(
        after.1 < before.1 && after.0 < before.0,
        "{before:?} {after:?}"
    );
    // The panel describes the cell instead of repeating the Lattice text.
    let text = screen(&mut a, 100, 30);
    assert!(
        text.contains("periodic along abc") && !text.contains("Lattice"),
        "{text}"
    );
    // Tiny screens have no room for it.
    screen(&mut a, 12, 6);
}

#[test]
fn a_periodic_crystal_of_a_thousand_atoms_is_quick() {
    let mut xyz = String::from("1000\nLattice=\"15 0 0 0 15 0 0 0 15\"\n");
    for i in 0..1000 {
        let (x, y, z) = (i % 10, i / 10 % 10, i / 100);
        xyz += &format!(
            "C {} {} {}\n",
            x as f64 * 1.5,
            y as f64 * 1.5,
            z as f64 * 1.5
        );
    }
    let start = std::time::Instant::now();
    let mut a = app(&xyz, "a.xyz");
    assert_eq!(a.graph.bonds.len(), 3000);
    ok(&mut a, "sel 1 2");
    ok(&mut a, "dist 1.6");
    screen(&mut a, 200, 55);
    ok(&mut a, "wrap");
    ok(&mut a, "unwrap");
    assert!(start.elapsed().as_secs() < 10, "{:?}", start.elapsed());
}

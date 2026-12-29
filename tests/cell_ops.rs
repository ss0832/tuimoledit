#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Properties that wrapping, unwrapping, repeating and changing a periodic
//! cell must keep, over cells of several shapes.

mod common;

use common::{app, press, sane};
use tuimoledit::app::App;
use tuimoledit::cell::{self, Lattice};
use tuimoledit::geom::{v3, Vec3};
use tuimoledit::mol::Frame;

/// Three waters spread across and beyond the faces of a cell.
fn waters(cell: &str) -> String {
    format!("9\nLattice=\"{cell}\"\nO -0.3 0.2 0.1\nH 0.66 0.2 0.1\nH -0.54 1.13 0.1\nO 3.1 7.6 2.0\nH 4.06 7.6 2.0\nH 2.86 8.53 2.0\nO 8.2 3.3 -4.1\nH 9.16 3.3 -4.1\nH 7.96 4.23 -4.1\n")
}

const CUBIC: &str = "7 0 0 0 7 0 0 0 7";
const TRICLINIC: &str = "7 0 0 2.5 6.5 0 1.0 1.5 6.8";
const LEFT_HANDED: &str = "0 7 0 7 0 0 0 0 7";

fn run(app: &mut App, command: &str) {
    app.command(command);
    assert!(!app.error, ":{command}: {}", app.message);
    sane(app);
}

fn lattice(f: &Frame) -> Lattice {
    f.lattice().unwrap()
}

/// All nearest-image distances, pair by pair.
fn distances(f: &Frame) -> Vec<f64> {
    let l = lattice(f);
    let mut out = Vec::new();
    for i in 0..f.atoms.len() {
        for j in 0..i {
            out.push(l.minimum_image(f.atoms[i].pos - f.atoms[j].pos).norm());
        }
    }
    out
}

fn same(a: &[f64], b: &[f64]) {
    assert_eq!(a.len(), b.len());
    for (x, y) in a.iter().zip(b) {
        assert!((x - y).abs() < 1e-8, "{x} {y}");
    }
}

fn pairs(app: &App) -> Vec<(usize, usize)> {
    let mut out: Vec<(usize, usize)> = app
        .graph
        .bonds
        .iter()
        .map(|b| (b.i.min(b.j), b.i.max(b.j)))
        .collect();
    out.sort_unstable();
    out
}

fn inside(f: &Frame, p: Vec3, along: [bool; 3]) -> bool {
    let x = lattice(f).fractional(p);
    (0..3).all(|k| !along[k] || (-1e-9..1.0 + 1e-9).contains(&x[k]))
}

macro_rules! in_cells {
    ($($module:ident: $cell:expr;)*) => {$(
        mod $module {
            use super::*;

            #[test]
            fn wrapping_puts_every_atom_inside() {
                let mut a = app(&waters($cell));
                run(&mut a, "wrap");
                for atom in &a.frame().atoms {
                    assert!(inside(a.frame(), atom.pos, [true; 3]), "{:?}", atom.pos);
                }
            }

            #[test]
            fn wrapping_keeps_every_distance_and_bond() {
                let mut a = app(&waters($cell));
                let (before, bonds) = (distances(a.frame()), pairs(&a));
                assert_eq!(bonds.len(), 6);
                run(&mut a, "wrap");
                same(&before, &distances(a.frame()));
                assert_eq!(pairs(&a), bonds);
            }

            #[test]
            fn unwrapping_makes_each_molecule_whole_and_central() {
                let mut a = app(&waters($cell));
                run(&mut a, "wrap");
                run(&mut a, "unwrap");
                let f = a.frame();
                for water in f.atoms.chunks(3) {
                    for h in &water[1..] {
                        assert!((h.pos - water[0].pos).norm() < 1.0, "{water:?}");
                    }
                    let centre = (water[0].pos + water[1].pos + water[2].pos) * (1.0 / 3.0);
                    assert!(inside(f, centre, [true; 3]), "{centre:?}");
                }
            }

            #[test]
            fn unwrapping_keeps_every_distance() {
                let mut a = app(&waters($cell));
                let before = distances(a.frame());
                run(&mut a, "unwrap");
                same(&before, &distances(a.frame()));
            }

            #[test]
            fn repeating_multiplies_atoms_bonds_and_volume() {
                let mut a = app(&waters($cell));
                let volume = |f: &Frame| {
                    let c = f.cell.unwrap();
                    c[0].dot(c[1].cross(c[2])).abs()
                };
                let before = volume(a.frame());
                run(&mut a, "supercell 2 3 1");
                assert_eq!(a.natoms(), 54);
                assert_eq!(a.graph.bonds.len(), 36);
                assert!((volume(a.frame()) - 6.0 * before).abs() < 1e-6);
            }

            #[test]
            fn every_copy_is_a_lattice_translation_of_the_original() {
                let mut a = app(&waters($cell));
                let small = a.frame().cell.unwrap();
                let original = a.frame().atoms.clone();
                run(&mut a, "supercell 2 1 2");
                let l = Lattice::new(small, [true; 3]).unwrap();
                for (i, atom) in a.frame().atoms.iter().enumerate() {
                    let from = original[i % original.len()];
                    assert_eq!(atom.z, from.z);
                    let steps = l.fractional(atom.pos - from.pos);
                    for s in steps {
                        assert!((s - s.round()).abs() < 1e-9, "{steps:?}");
                    }
                }
            }

            #[test]
            fn filling_hydrogens_does_not_depend_on_where_the_origin_is() {
                // Heavy atoms of acetamide, shifted through the faces.
                let base = [(6, v3(0.0, 0.0, 0.0)), (6, v3(1.51, 0.0, 0.0)), (8, v3(2.13, 1.07, 0.0)), (7, v3(2.18, -1.16, 0.0))];
                let mut counts = Vec::new();
                for shift in [v3(2.0, 2.0, 2.0), v3(-0.8, -0.1, 0.2), v3(6.3, 6.4, 0.0), v3(13.0, -9.0, 4.4)] {
                    let mut a = app(&waters($cell));
                    run(&mut a, "%delete");
                    for (z, p) in base {
                        let p = p + shift;
                        let symbol = tuimoledit::element::symbol(z);
                        run(&mut a, &format!("atom {symbol} {} {} {}", p.x, p.y, p.z));
                    }
                    run(&mut a, "fillh all");
                    counts.push(a.natoms());
                }
                assert_eq!(counts, [9, 9, 9, 9]);
            }
        }
    )*};
}

in_cells! {
    cubic: CUBIC;
    triclinic: TRICLINIC;
    left_handed: LEFT_HANDED;
}

#[test]
fn wrapping_a_slab_leaves_the_open_direction_alone() {
    let mut a = app(&waters(CUBIC));
    run(&mut a, "pbc ab");
    let heights: Vec<f64> = a.frame().atoms.iter().map(|x| x.pos.z).collect();
    run(&mut a, "wrap");
    let now: Vec<f64> = a.frame().atoms.iter().map(|x| x.pos.z).collect();
    assert_eq!(now, heights);
    for atom in &a.frame().atoms {
        assert!(inside(a.frame(), atom.pos, [true, true, false]));
    }
}

#[test]
fn wrapping_twice_changes_nothing_more() {
    let mut a = app(&waters(TRICLINIC));
    run(&mut a, "wrap");
    let once = a.frames.clone();
    run(&mut a, "wrap");
    assert!(a.frames == once);
    press(&mut a, "u");
    press(&mut a, "u");
    assert_eq!(a.message, "nothing to undo");
}

#[test]
fn unwrapping_twice_changes_nothing_more() {
    let mut a = app(&waters(TRICLINIC));
    run(&mut a, "unwrap");
    let once = a.frames.clone();
    run(&mut a, "unwrap");
    assert!(a.frames == once);
}

#[test]
fn wrapping_is_refused_without_periodicity() {
    let mut a = app(&waters(CUBIC));
    run(&mut a, "pbc off");
    for command in ["wrap", "unwrap"] {
        a.command(command);
        assert!(
            a.error && a.message.contains("periodicity is off"),
            "{}",
            a.message
        );
    }
}

#[test]
fn a_yanked_molecule_cut_by_a_face_is_pasted_whole() {
    let mut a = app(&waters(CUBIC));
    run(&mut a, "wrap");
    run(&mut a, "yank 1-3");
    run(&mut a, "cell off");
    run(&mut a, "paste");
    let new = &a.frame().atoms[9..];
    for h in &new[1..] {
        assert!((h.pos - new[0].pos).norm() < 1.0, "{new:?}");
    }
}

#[test]
fn pasting_into_a_periodic_cell_says_to_look() {
    let mut a = app(&waters(CUBIC));
    run(&mut a, "yank 1-3");
    run(&mut a, "paste");
    assert!(a.message.contains("periodic cell"), "{}", a.message);
}

#[test]
fn deleting_keeps_the_cell() {
    let mut a = app(&waters(TRICLINIC));
    let cell = a.frame().cell;
    run(&mut a, "delete 1-3");
    assert_eq!(a.frame().cell, cell);
    assert_eq!(a.frame().pbc, [true; 3]);
}

#[test]
fn a_repeated_charge_and_spin_follow_the_electrons() {
    let mut a = app("1\nLattice=\"8 0 0 0 8 0 0 0 8\"\nNa 1 1 1\n");
    run(&mut a, "charge 1");
    run(&mut a, "supercell 2 1 1");
    assert_eq!(a.frame().state, Some((2, 1)));
}

#[test]
fn repeating_along_each_direction_extends_that_vector() {
    for (k, reps) in ["3 1 1", "1 3 1", "1 1 3"].iter().enumerate() {
        let mut a = app(&waters(TRICLINIC));
        let cell = a.frame().cell.unwrap();
        run(&mut a, &format!("supercell {reps}"));
        let now = a.frame().cell.unwrap();
        for d in 0..3 {
            let times = if d == k { 3.0 } else { 1.0 };
            assert!((now[d] - cell[d] * times).norm() < 1e-9, "{reps}");
        }
    }
}

#[test]
fn repeating_a_slab_in_its_plane_works_and_across_it_does_not() {
    let mut a = app(&waters(CUBIC));
    run(&mut a, "pbc ab");
    a.command("supercell 1 1 2");
    assert!(
        a.error && a.message.contains("periodic directions"),
        "{}",
        a.message
    );
    run(&mut a, "supercell 2 2 1");
    assert_eq!(a.natoms(), 36);
}

#[test]
fn a_large_repeat_hides_the_labels() {
    let mut a = app(&waters(CUBIC));
    run(&mut a, "supercell 3 3 3");
    assert_eq!(a.message, "27 cells, 243 atoms");
    assert_eq!(a.labels, tuimoledit::view::Labels::None);
}

#[test]
fn the_original_atoms_keep_their_numbers_when_repeated() {
    let mut a = app(&waters(CUBIC));
    let original = a.frame().atoms.clone();
    run(&mut a, "sel 4 5");
    run(&mut a, "supercell 2 2 2");
    assert_eq!(&a.frame().atoms[..9], &original[..]);
    assert_eq!(a.selection, [3, 4]);
}

#[test]
fn six_cell_numbers_come_back_as_given() {
    let mut a = app(&waters(CUBIC));
    run(&mut a, "cell 5 6 7 70 80 95");
    let p = cell::parameters(&a.frame().cell.unwrap());
    for (got, want) in p.iter().zip([5.0, 6.0, 7.0, 70.0, 80.0, 95.0]) {
        assert!((got - want).abs() < 1e-9, "{p:?}");
    }
    assert_eq!(
        a.message,
        "a=5.000 b=6.000 c=7.000 alpha=70.0 beta=80.0 gamma=95.0 periodic along abc"
    );
}

#[test]
fn nine_cell_numbers_are_the_vectors() {
    let mut a = app(&waters(CUBIC));
    run(&mut a, "cell 5 0.5 0 -1 6 0 0.25 0 7");
    let c = a.frame().cell.unwrap();
    assert_eq!(
        c,
        [v3(5.0, 0.5, 0.0), v3(-1.0, 6.0, 0.0), v3(0.25, 0.0, 7.0)]
    );
}

#[test]
fn one_cell_number_makes_a_cube() {
    let mut a = app("1\n\nH 0 0 0\n");
    run(&mut a, "cell 9");
    let p = cell::parameters(&a.frame().cell.unwrap());
    assert_eq!(p, [9.0, 9.0, 9.0, 90.0, 90.0, 90.0]);
    assert_eq!(a.frame().pbc, [true; 3]);
}

#[test]
fn a_new_cell_keeps_the_chosen_periodicity() {
    let mut a = app(&waters(CUBIC));
    run(&mut a, "pbc c");
    run(&mut a, "cell 8");
    assert_eq!(a.frame().pbc, [false, false, true]);
    assert!(a.message.ends_with("periodic along c"), "{}", a.message);
}

#[test]
fn a_new_cell_does_not_move_the_atoms() {
    let mut a = app(&waters(CUBIC));
    let atoms = a.frame().atoms.clone();
    run(&mut a, "cell 12 13 14 80 90 100");
    assert_eq!(a.frame().atoms, atoms);
}

macro_rules! directions {
    ($($name:ident: $word:expr => $pbc:expr, $said:expr;)*) => {$(
        #[test]
        fn $name() {
            let mut a = app(&waters(CUBIC));
            run(&mut a, "pbc off");
            run(&mut a, &format!("pbc {}", $word));
            assert_eq!(a.frame().pbc, $pbc);
            assert_eq!(a.message, $said);
        }
    )*};
}

directions! {
    periodic_along_a: "a" => [true, false, false], "periodic along a";
    periodic_along_b: "b" => [false, true, false], "periodic along b";
    periodic_along_bc: "bc" => [false, true, true], "periodic along bc";
    periodic_along_ac_in_any_order: "ca" => [true, false, true], "periodic along ac";
}

#[test]
fn the_value_of_a_distance_across_a_face_is_the_short_one() {
    let mut a = app(&waters(CUBIC));
    run(&mut a, "wrap");
    run(&mut a, "sel 1 3");
    let d = tuimoledit::edit::measure(a.frame(), &a.selection).unwrap();
    assert!((d - 0.9604686).abs() < 1e-5, "{d}");
}

#[test]
fn setting_a_distance_keeps_each_atom_in_its_image() {
    let mut a = app(&waters(CUBIC));
    run(&mut a, "wrap");
    let before: Vec<Vec3> = a.frame().atoms.iter().map(|x| x.pos).collect();
    run(&mut a, "dist 1 2 1.0");
    for (i, atom) in a.frame().atoms.iter().enumerate() {
        assert!((atom.pos - before[i]).norm() < 0.1, "atom {i} jumped");
    }
}

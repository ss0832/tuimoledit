#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Which atoms move when a distance, angle or dihedral is set: every movement
//! mode, and the shapes of molecule that decide what a "fragment" is.

mod common;

use common::{app, press, sane};
use tuimoledit::app::App;
use tuimoledit::edit;

/// A zig-zag chain of six carbons, out of one plane at both ends.
const CHAIN: &str = "6\n\nC -0.60 -0.10 1.20\nC 0 0 0\nC 1.53 0 0\nC 2.04 1.443 0\nC 3.57 1.443 0\nC 4.10 2.20 1.20\n";
/// A flat six-ring of carbons.
const RING: &str = "6\n\nC 1.40 0 0\nC 0.70 1.212 0\nC -0.70 1.212 0\nC -1.40 0 0\nC -0.70 -1.212 0\nC 0.70 -1.212 0\n";
/// Two waters, four Angstrom apart.
const PAIR: &str = "6\n\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\nO 4 0 0\nH 4.96 0 0\nH 3.76 0.93 0\n";
/// A methyl group on a six-ring.
const METHYL_RING: &str = "10\n\nC 1.40 0 0\nC 0.70 1.212 0\nC -0.70 1.212 0\nC -1.40 0 0\nC -0.70 -1.212 0\nC 0.70 -1.212 0\nC 2.90 0 0\nH 3.26 1.03 0\nH 3.26 -0.51 0.89\nH 3.26 -0.51 -0.89\n";

/// Choose the atoms, take the mode, set the value; returns the atoms that
/// moved, numbered from 1, and the editor.
fn moved(text: &str, atoms: &str, mode: usize, target: f64) -> (Vec<usize>, App) {
    let mut a = app(text);
    a.command(&format!("sel {atoms}"));
    for _ in 0..mode {
        a.command("mode");
    }
    assert_eq!(a.mode().unwrap().0, mode);
    let before = a.frame().clone();
    a.command(&format!("value {target}"));
    assert!(!a.error, "{}", a.message);
    sane(&a);
    let got = edit::measure(a.frame(), &a.selection).unwrap();
    assert!((got - target).abs() < 1e-6, "{got} instead of {target}");
    let changed = before
        .atoms
        .iter()
        .zip(&a.frame().atoms)
        .enumerate()
        .filter(|(_, (x, y))| (x.pos - y.pos).norm() > 1e-7)
        .map(|(i, _)| i + 1)
        .collect();
    (changed, a)
}

macro_rules! moves {
    ($($name:ident: $text:expr, $atoms:expr, $mode:expr, $target:expr => $expect:expr;)*) => {$(
        #[test]
        fn $name() {
            let (changed, _) = moved($text, $atoms, $mode, $target);
            assert_eq!(changed, $expect);
        }
    )*};
}

moves! {
    distance_fragment_of_b: CHAIN, "3 4", 0, 1.9 => [4, 5, 6];
    distance_atom_b: CHAIN, "3 4", 1, 1.9 => [4];
    distance_both_fragments: CHAIN, "3 4", 2, 1.9 => [1, 2, 3, 4, 5, 6];
    distance_both_atoms: CHAIN, "3 4", 3, 1.9 => [3, 4];
    angle_fragment_of_c: CHAIN, "2 3 4", 0, 130.0 => [4, 5, 6];
    angle_atom_c: CHAIN, "2 3 4", 1, 130.0 => [4];
    angle_fragment_of_a: CHAIN, "2 3 4", 2, 130.0 => [1, 2];
    angle_atom_a: CHAIN, "2 3 4", 3, 130.0 => [2];
    angle_both_fragments: CHAIN, "2 3 4", 4, 130.0 => [1, 2, 4, 5, 6];
    dihedral_side_of_c: CHAIN, "2 3 4 5", 0, 75.0 => [5, 6];
    dihedral_atom_d: CHAIN, "2 3 4 5", 1, 75.0 => [5];
    dihedral_side_of_b: CHAIN, "2 3 4 5", 2, 75.0 => [1, 2];
    dihedral_both_sides: CHAIN, "2 3 4 5", 3, 75.0 => [1, 2, 5, 6];
    chosen_backwards_moves_the_other_end: CHAIN, "4 3", 0, 1.9 => [1, 2, 3];
    angle_chosen_backwards: CHAIN, "4 3 2", 0, 130.0 => [1, 2];
    dihedral_chosen_backwards: CHAIN, "5 4 3 2", 0, 75.0 => [1, 2];
    a_bond_in_a_ring_moves_the_atom: RING, "1 2", 0, 1.6 => [2];
    an_angle_in_a_ring_moves_the_atom: RING, "1 2 3", 0, 110.0 => [3];
    a_dihedral_in_a_ring_moves_the_atom: RING, "1 2 3 4", 0, 10.0 => [4];
    both_fragments_of_a_ring_bond_are_the_atoms: RING, "1 2", 2, 1.6 => [1, 2];
    another_molecule_comes_as_a_whole: PAIR, "1 4", 0, 3.0 => [4, 5, 6];
    both_molecules_part_evenly: PAIR, "1 4", 2, 5.0 => [1, 2, 3, 4, 5, 6];
    atoms_of_another_molecule_stay_apart_from_it: PAIR, "2 5", 1, 4.5 => [5];
    a_substituent_leaves_the_ring_with_its_hydrogens: METHYL_RING, "1 7", 0, 1.9 => [7, 8, 9, 10];
    seen_from_the_substituent_the_ring_moves: METHYL_RING, "7 1", 0, 1.9 => [1, 2, 3, 4, 5, 6];
    a_substituent_swings_about_its_ring_atom: METHYL_RING, "2 1 7", 0, 100.0 => [7, 8, 9, 10];
    a_methyl_turns_without_its_carbon: METHYL_RING, "2 1 7 8", 0, 60.0 => [8, 9, 10];
    atoms_that_are_not_bonded_move_alone: CHAIN, "1 4", 0, 4.5 => [4];
    a_value_already_held_moves_nothing: PAIR, "1 4", 0, 4.0 => [];
}

#[test]
fn the_fragment_keeps_its_shape_and_the_midpoint_stays_for_both_atoms() {
    let before = app(CHAIN);
    let mid = |a: &App| (a.frame().atoms[2].pos + a.frame().atoms[3].pos) * 0.5;
    let (_, after) = moved(CHAIN, "3 4", 3, 2.1);
    assert!((mid(&before) - mid(&after)).norm() < 1e-9);
}

#[test]
fn both_fragments_share_a_distance_change_equally() {
    let before = app(CHAIN);
    let (_, after) = moved(CHAIN, "3 4", 2, 2.1);
    let shift = |i: usize| (after.frame().atoms[i].pos - before.frame().atoms[i].pos).norm();
    let was = (before.frame().atoms[3].pos - before.frame().atoms[2].pos).norm();
    assert!((shift(0) - shift(5)).abs() < 1e-9);
    assert!((shift(0) - (2.1 - was) / 2.0).abs() < 1e-9);
}

#[test]
fn atom_order_in_the_file_does_not_matter_for_the_side() {
    // The same chain listed from the middle outward.
    let mixed = "6\n\nC 1.53 0 0\nC 2.04 1.443 0\nC 0 0 0\nC 3.57 1.443 0\nC -0.60 -0.10 1.20\nC 4.10 2.20 1.20\n";
    let (changed, _) = moved(mixed, "1 2", 0, 1.9);
    assert_eq!(changed, [2, 4, 6]);
}

#[test]
fn moving_alone_is_said() {
    let (_, a) = moved(RING, "1 2", 0, 1.6);
    assert!(a.message.contains("the atom alone moves"), "{}", a.message);
}

#[test]
fn a_clean_cut_says_nothing_about_single_atoms() {
    let (_, a) = moved(CHAIN, "3 4", 0, 1.6);
    assert_eq!(a.message, "distance 1.600");
}

#[test]
fn each_number_of_atoms_keeps_its_own_mode() {
    let mut a = app(CHAIN);
    a.command("sel 3 4");
    a.command("mode");
    a.command("sel 2 3 4");
    assert_eq!(a.mode().unwrap().0, 0);
    a.command("mode");
    a.command("mode");
    a.command("sel 3 4");
    assert_eq!(a.mode().unwrap().0, 1);
    a.command("sel 2 3 4");
    assert_eq!(a.mode().unwrap().0, 2);
}

#[test]
fn the_modes_come_round_again() {
    let mut a = app(CHAIN);
    for (atoms, count) in [("1 2", 4), ("1 2 3", 5), ("1 2 3 4", 4)] {
        a.command(&format!("sel {atoms}"));
        for _ in 0..count {
            a.command("mode");
        }
        assert_eq!(a.mode().unwrap().0, 0, "{atoms}");
    }
}

/// The value after one key on chosen atoms of the chain.
fn after_key(atoms: &str, key: &str, start: Option<f64>) -> f64 {
    let mut a = app(CHAIN);
    a.command(&format!("sel {atoms}"));
    if let Some(v) = start {
        a.command(&format!("value {v}"));
    }
    press(&mut a, key);
    assert!(!a.error, "{}", a.message);
    edit::measure(a.frame(), &a.selection).unwrap()
}

macro_rules! nudges {
    ($($name:ident: $atoms:expr, $start:expr, $key:expr => $expect:expr;)*) => {$(
        #[test]
        fn $name() {
            let got = after_key($atoms, $key, Some($start));
            assert!((got - $expect).abs() < 1e-6, "{got}");
        }
    )*};
}

nudges! {
    a_coarse_step_of_a_distance: "3 4", 1.5, "}" => 1.75;
    a_coarse_step_down_of_a_distance: "3 4", 1.5, "{" => 1.25;
    a_fine_step_of_an_angle: "2 3 4", 100.0, "]" => 102.0;
    a_coarse_step_of_an_angle: "2 3 4", 100.0, "}" => 110.0;
    a_fine_step_of_a_dihedral: "2 3 4 5", 60.0, "]" => 65.0;
    a_coarse_step_of_a_dihedral: "2 3 4 5", 60.0, "{" => 30.0;
    a_dihedral_steps_over_180: "2 3 4 5", 170.0, "}" => -160.0;
    a_dihedral_steps_under_minus_180: "2 3 4 5", -170.0, "{" => 160.0;
    a_counted_coarse_step: "3 4", 1.5, "3}" => 2.25;
    an_angle_stops_at_zero: "2 3 4", 5.0, "{" => 0.0;
}

#[test]
fn repeated_steps_keep_moving_the_same_atoms() {
    // Shrinking a bond until new bonds appear must not change the fragment.
    let mut a = app(PAIR);
    a.command("sel 1 4");
    a.command("value 2.0");
    let first = a.frame().atoms[1].pos;
    for _ in 0..20 {
        press(&mut a, "[");
    }
    assert!((a.frame().atoms[1].pos - first).norm() < 1e-9);
    assert!((edit::measure(a.frame(), &a.selection).unwrap() - 1.0).abs() < 1e-6);
}

#[test]
fn the_dot_key_takes_the_step_again() {
    let mut a = app(CHAIN);
    a.command("sel 3 4");
    let start = edit::measure(a.frame(), &a.selection).unwrap();
    press(&mut a, "]..");
    let now = edit::measure(a.frame(), &a.selection).unwrap();
    assert!((now - start - 0.15).abs() < 1e-6, "{now} from {start}");
}

#[test]
fn a_step_without_chosen_atoms_is_refused() {
    for key in ["]", "[", "}", "{", "v", "m"] {
        let mut a = app(CHAIN);
        press(&mut a, key);
        assert!(a.error, "{key}");
        assert!(!a.dirty);
    }
}

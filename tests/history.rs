#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Undo, redo and the "modified" mark: every editing operation takes itself
//! back exactly, and what changes nothing leaves no step behind.

mod common;

use common::{app, press, sane, scratch, COMPLEX, ETHANE, PERIODIC, WATER};
use tuimoledit::app::App;

const PROPANE: &str = "11\npropane\nC 0 0 0\nC 1.53 0 0\nC 2.04 1.443 0\nH -0.36 -1.03 0\nH -0.36 0.51 0.89\nH -0.36 0.51 -0.89\nH 1.89 -0.51 0.89\nH 1.89 -0.51 -0.89\nH 3.13 1.443 0\nH 1.68 1.96 0.89\nH 1.68 1.96 -0.89\n";
const TWO_WATERS: &str =
    "3\none\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n3\ntwo\nO 0 0 0\nH 0.99 0 0\nH -0.25 0.96 0\n";
const OUTSIDE: &str = "2\nLattice=\"6 0 0 0 6 0 0 0 6\"\nH 7 1 1\nH 7.74 1 1\n";
const CARBONS: &str = "2\n\nC 0 0 0\nC 1.33 0 0\n";

/// `:command`, or keys typed in normal mode.
fn run(app: &mut App, step: &str) {
    match step.strip_prefix(':') {
        Some(command) => app.command(command),
        None => press(app, step),
    }
    assert!(!app.error, "{step}: {}", app.message);
    sane(app);
}

/// The edit changes the structure; `u` brings back exactly what was there and
/// Ctrl-r exactly what it made.
macro_rules! undoable {
    ($($name:ident: $start:expr, [$($setup:expr),*] => $edit:expr;)*) => {$(
        #[test]
        fn $name() {
            let mut app = app($start);
            let setup: &[&str] = &[$($setup),*];
            for step in setup {
                run(&mut app, step);
            }
            let (before, dirty) = (app.frames.clone(), app.dirty);
            let chosen = (app.selection.clone(), app.cursor);
            run(&mut app, $edit);
            assert!(app.frames != before, "nothing changed: {}", app.message);
            assert!(app.dirty);
            let after = app.frames.clone();
            press(&mut app, "u");
            assert_eq!(app.message, "undone");
            assert!(app.frames == before, "undo");
            assert_eq!(app.dirty, dirty);
            assert_eq!((app.selection.clone(), app.cursor), chosen);
            sane(&app);
            press(&mut app, "<C-r>");
            assert_eq!(app.message, "redone");
            assert!(app.frames == after, "redo");
            assert!(app.dirty);
            sane(&app);
        }
    )*};
}

undoable! {
    element_of_cursor: ETHANE, [] => ":el N";
    element_of_a_range: ETHANE, [] => ":3,5el F";
    add_element: WATER, [] => ":add C";
    add_group: ETHANE, [] => ":add ph";
    atom_by_position: WATER, [] => ":atom He 5 5 5";
    one_hydrogen: WATER, [] => ":h";
    fill_everything: CARBONS, [] => ":fillh all";
    delete_command: ETHANE, [] => ":delete 3,5";
    distance_command: ETHANE, [":sel 1 2"] => ":dist 2.0";
    angle_command: WATER, [":sel 2 1 3"] => ":angle 150";
    dihedral_command: ETHANE, [":sel 3 1 2 6"] => ":dihedral 15";
    paste_command: WATER, [":yank 1-3"] => ":paste";
    replace_with_element: ETHANE, [":goto 3"] => ":replace Cl";
    replace_with_group: ETHANE, [":goto 4"] => ":replace me";
    cell_added: WATER, [] => ":cell 12";
    cell_changed: PERIODIC, [] => ":cell 7 8 9";
    cell_removed: PERIODIC, [] => ":cell off";
    periodicity_off: PERIODIC, [] => ":pbc off";
    periodicity_of_two_directions: PERIODIC, [] => ":pbc ab";
    atoms_wrapped: OUTSIDE, [] => ":wrap";
    molecules_made_whole: PERIODIC, [] => ":unwrap";
    supercell_made: PERIODIC, [] => ":supercell 2 1 1";
    linker_inserted: ETHANE, [":sel 1 2"] => ":insert o";
    chain_contracted: ETHANE, [":sel 1 2", ":insert"] => ":contract 9";
    atom_excised: PROPANE, [] => ":excise 2";
    ligand_exchanged: COMPLEX, [":sel 1 2"] => ":ligand nh3";
    ligand_removed: COMPLEX, [] => ":ligand remove=3";
    charge_set: WATER, [] => ":charge 2";
    multiplicity_set: WATER, [] => ":mult 3";
    placed_by_the_draw_tool: WATER, [":sel 1", "i"] => "<CR>";
    distance_nudged: ETHANE, [":sel 1 2"] => "]";
    angle_nudged: WATER, [":sel 2 1 3"] => "}";
    dihedral_nudged: ETHANE, [":sel 3 1 2 6"] => "[";
    cursor_atom_deleted: ETHANE, [":goto 5"] => "x";
    deleted_to_the_end: ETHANE, [":goto 3"] => "D";
    deleted_over_a_motion: ETHANE, [":goto 2"] => "d3w";
    changed_over_a_motion: ETHANE, [":goto 3"] => "c2wCl<CR>";
    repeated_by_dot: ETHANE, ["x"] => ".";
    hydrogen_key: WATER, [] => "a";
    fill_key: CARBONS, [] => "A";
    pasted_by_key: WATER, ["yy"] => "3p";
}

/// What changes nothing: the structure stays, it does not count as modified,
/// and there is nothing to undo.
macro_rules! harmless {
    ($($name:ident: $start:expr, [$($setup:expr),*] => $step:expr;)*) => {$(
        #[test]
        fn $name() {
            let mut app = app($start);
            let setup: &[&str] = &[$($setup),*];
            for step in setup {
                run(&mut app, step);
            }
            assert!(!app.dirty, "the setup must not edit");
            let before = app.frames.clone();
            run(&mut app, $step);
            assert!(app.frames == before);
            assert!(!app.dirty);
            press(&mut app, "<Esc>u");
            assert_eq!(app.message, "nothing to undo");
        }
    )*};
}

harmless! {
    going_to_an_atom: ETHANE, [] => ":goto 5";
    choosing_atoms: ETHANE, [] => ":sel 1 2 3";
    yanking_leaves_no_step: ETHANE, [] => ":%yank";
    turning_the_view: ETHANE, [] => ":rotate x 45";
    zooming_the_view: ETHANE, [] => ":zoom 2";
    fitting_the_view: ETHANE, [] => ":fit";
    resetting_the_view: ETHANE, [":rotate y 30"] => ":reset";
    changing_the_look: ETHANE, [] => ":set style=space labels=none";
    showing_the_groups: ETHANE, [] => ":groups";
    showing_the_linkers: ETHANE, [] => ":linkers";
    showing_the_ligands: ETHANE, [] => ":ligands";
    picking_a_palette_piece: ETHANE, [] => ":pal ph";
    taking_the_draw_tool: ETHANE, [] => ":draw";
    taking_the_choose_tool: ETHANE, [":draw"] => ":choose";
    toggling_the_fill: ETHANE, [] => ":fill";
    playing: TWO_WATERS, [] => ":play";
    stopping: TWO_WATERS, [":play"] => ":stop";
    changing_the_frame: TWO_WATERS, [] => ":frame 2";
    changing_the_speed: TWO_WATERS, [] => ":fps 20";
    opening_the_help: ETHANE, [] => ":help";
    changing_the_move_mode: ETHANE, [":sel 1 2"] => ":mode";
    showing_the_cell: PERIODIC, [] => ":cell";
    showing_the_periodicity: PERIODIC, [] => ":pbc";
    setting_the_same_element: WATER, [] => ":el O";
    setting_the_same_charge: WATER, [] => ":charge 0";
    setting_the_multiplicity_of_a_radical: "4\n\nC 0 0 0\nH 1.08 0 0\nH -0.54 0.94 0\nH -0.54 -0.94 0\n", [] => ":mult 2";
    wrapping_what_is_inside: PERIODIC, [] => ":wrap";
    a_supercell_of_one: PERIODIC, [] => ":supercell 1 1 1";
    filling_what_is_full: ETHANE, [] => ":fillh all";
    setting_the_same_cell: PERIODIC, [] => ":cell 6";
    setting_the_same_periodicity: PERIODIC, [] => ":pbc on";
    setting_the_present_angle: "3\n\nO 0 0 0\nH 1 0 0\nH 0 1 0\n", [] => ":angle 2 1 3 90";
    setting_the_present_distance: "2\n\nH 0 0 0\nH 0.75 0 0\n", [] => ":dist 1 2 0.75";
    searching: ETHANE, [] => "/H<CR>";
    rotating_by_keys: ETHANE, [] => "hjklzZ";
}

fn step(app: &mut App, command: &str) {
    run(app, command);
}

#[test]
fn a_new_edit_forgets_what_could_be_redone() {
    let mut app = app(ETHANE);
    step(&mut app, ":delete 8");
    step(&mut app, "u");
    step(&mut app, ":el N");
    press(&mut app, "<C-r>");
    assert_eq!(app.message, "nothing to redo");
    assert_eq!(app.natoms(), 8);
}

#[test]
fn a_refused_edit_keeps_what_could_be_redone() {
    let mut app = app(ETHANE);
    step(&mut app, ":delete 8");
    step(&mut app, "u");
    app.command("el Qq");
    assert!(app.error);
    step(&mut app, ":redo");
    assert_eq!(app.natoms(), 7);
}

#[test]
fn an_edit_that_changes_nothing_keeps_what_could_be_redone() {
    let mut app = app(ETHANE);
    step(&mut app, ":delete 8");
    step(&mut app, "u");
    step(&mut app, ":el C");
    step(&mut app, ":redo");
    assert_eq!(app.natoms(), 7);
}

#[test]
fn several_steps_come_back_in_order() {
    let mut app = app(ETHANE);
    let mut states = vec![app.frames.clone()];
    for command in [
        ":delete 8",
        ":el N",
        ":dist 1 2 1.4",
        ":charge 1",
        ":cell 15",
    ] {
        step(&mut app, command);
        states.push(app.frames.clone());
    }
    for before in states.iter().rev().skip(1) {
        step(&mut app, ":undo");
        assert!(app.frames == *before);
    }
    for after in &states[1..] {
        step(&mut app, ":redo");
        assert!(app.frames == *after);
    }
}

#[test]
fn undo_goes_back_to_the_frame_that_was_edited() {
    let mut app = app(TWO_WATERS);
    step(&mut app, ":delete 3");
    step(&mut app, ":frame 2");
    step(&mut app, "u");
    assert_eq!(app.current, 0);
    assert_eq!(app.natoms(), 3);
}

#[test]
fn redo_goes_to_the_frame_that_was_edited() {
    let mut app = app(TWO_WATERS);
    step(&mut app, ":frame 2");
    step(&mut app, ":delete 3");
    step(&mut app, "u");
    step(&mut app, ":frame 1");
    press(&mut app, "<C-r>");
    assert_eq!(app.current, 1);
    assert_eq!(app.natoms(), 2);
    assert_eq!(app.frames[0].atoms.len(), 3);
}

#[test]
fn an_edit_touches_the_shown_frame_only() {
    let mut app = app(TWO_WATERS);
    let other = app.frames[0].clone();
    step(&mut app, ":frame 2");
    step(&mut app, ":el N");
    assert!(app.frames[0] == other);
    assert!(app.frames[1].edited);
}

#[test]
fn two_hundred_steps_are_kept() {
    let mut app = app(WATER);
    for k in 0..205 {
        step(&mut app, &format!(":atom He {} 9 9", 3 * k));
    }
    for _ in 0..200 {
        step(&mut app, "u");
        assert_eq!(app.message, "undone");
    }
    step(&mut app, "u");
    assert_eq!(app.message, "nothing to undo");
    assert_eq!(app.natoms(), 8);
}

#[test]
fn a_count_redoes_several_steps() {
    let mut app = app(ETHANE);
    press(&mut app, "xxx");
    press(&mut app, "3u");
    assert_eq!(app.natoms(), 8);
    press(&mut app, "2<C-r>");
    assert_eq!(app.natoms(), 6);
}

#[test]
fn a_count_beyond_the_history_takes_all_of_it() {
    let mut app = app(ETHANE);
    press(&mut app, "xx99u");
    assert_eq!(app.natoms(), 8);
    assert_eq!(app.message, "nothing to undo");
    assert!(!app.dirty);
}

#[test]
fn undo_of_a_cell_brings_the_periodicity_back() {
    let mut app = app(PERIODIC);
    step(&mut app, ":pbc c");
    step(&mut app, ":cell off");
    step(&mut app, "u");
    assert_eq!(app.frame().pbc, [false, false, true]);
    assert!(app.frame().cell.is_some());
}

#[test]
fn saving_ends_the_modified_state() {
    let dir = scratch("history-save");
    let mut app = app(ETHANE);
    step(&mut app, ":delete 8");
    step(&mut app, &format!(":w {}", dir.join("a.xyz").display()));
    assert!(!app.dirty);
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn undo_after_saving_counts_as_modified() {
    let dir = scratch("history-undo-saved");
    let mut app = app(ETHANE);
    step(&mut app, ":delete 8");
    step(&mut app, &format!(":w {}", dir.join("a.xyz").display()));
    step(&mut app, "u");
    assert!(app.dirty);
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn redo_back_to_the_saved_state_counts_as_saved() {
    let dir = scratch("history-redo-saved");
    let mut app = app(ETHANE);
    step(&mut app, ":delete 8");
    step(&mut app, &format!(":w {}", dir.join("a.xyz").display()));
    step(&mut app, "u");
    press(&mut app, "<C-r>");
    assert!(!app.dirty);
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn saving_one_frame_of_two_leaves_the_rest_modified() {
    let dir = scratch("history-wframe");
    let mut app = app(TWO_WATERS);
    step(&mut app, ":delete 3");
    step(
        &mut app,
        &format!(":wframe {}", dir.join("a.xyz").display()),
    );
    assert!(app.dirty);
    step(&mut app, &format!(":w {}", dir.join("b.xyz").display()));
    assert!(!app.dirty);
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn edits_in_two_frames_are_both_needed_to_be_clean() {
    let mut app = app(TWO_WATERS);
    step(&mut app, ":delete 3");
    step(&mut app, ":frame 2");
    step(&mut app, ":delete 3");
    step(&mut app, "u");
    assert!(app.dirty, "the first frame is still edited");
    step(&mut app, "u");
    assert!(!app.dirty);
}

#[test]
fn opening_a_file_starts_a_new_history() {
    let dir = scratch("history-open");
    let file = dir.join("w.xyz");
    std::fs::write(&file, WATER).unwrap();
    let mut app = app(ETHANE);
    step(&mut app, ":delete 8");
    step(&mut app, &format!(":open! {}", file.display()));
    step(&mut app, "u");
    assert_eq!(app.message, "nothing to undo");
    assert_eq!(app.natoms(), 3);
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn what_was_yanked_outlives_the_undo_of_its_atoms() {
    let mut app = app(WATER);
    step(&mut app, ":atom Ne 5 5 5");
    step(&mut app, ":yank 4");
    step(&mut app, "u");
    step(&mut app, ":paste");
    assert_eq!(app.natoms(), 4);
    assert_eq!(app.frame().atoms[3].z, 10);
}

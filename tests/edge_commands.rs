#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Every `:` command, with good, bad and boundary arguments.

mod common;

use common::{app, sane, COMPLEX, ETHANE, PERIODIC, WATER};
use tuimoledit::app::App;
use tuimoledit::element;

/// A command that works; then the number of atoms and a further check.
macro_rules! ok {
    ($($name:ident: $start:expr, $commands:expr => $atoms:expr $(, $a:ident => $check:expr)?;)*) => {$(
        #[test]
        fn $name() {
            let mut app = app($start);
            for command in $commands {
                app.command(command);
                assert!(!app.error, ":{command}: {}", app.message);
                sane(&app);
            }
            assert_eq!(app.natoms(), $atoms);
            $(let $a: &App = &app; $check;)?
        }
    )*};
}

/// A command that is refused with a message and changes nothing.
macro_rules! no {
    ($($name:ident: $start:expr, $command:expr => $words:expr;)*) => {$(
        #[test]
        fn $name() {
            let mut app = app($start);
            let before = app.frames.clone();
            app.command($command);
            assert!(app.error, "accepted: {}", app.message);
            assert!(app.message.contains($words), "{}", app.message);
            assert!(app.frames == before, "the structure changed");
            assert!(!app.dirty);
            sane(&app);
        }
    )*};
}

fn value(app: &App) -> f64 {
    tuimoledit::edit::measure(app.frame(), &app.selection).unwrap()
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-6, "{a} instead of {b}");
}

fn symbols(app: &App) -> String {
    app.frame()
        .atoms
        .iter()
        .map(|a| element::symbol(a.z))
        .collect::<Vec<_>>()
        .join(" ")
}

ok! {
    empty_line: WATER, [""] => 3;
    colon_prefix: WATER, [":goto 3"] => 3, a => assert_eq!(a.cursor, 2);
    select_three: WATER, ["sel 2 1 3"] => 3, a => assert_eq!(a.selection, [1, 0, 2]);
    select_range: ETHANE, ["sel 1-3"] => 8, a => assert_eq!(a.selection, [0, 1, 2]);
    select_nothing: WATER, ["sel 1", "sel"] => 3, a => assert!(a.selection.is_empty());
    select_duplicates: WATER, ["sel 1 1 1"] => 3, a => assert_eq!(a.selection, [0]);
    goto_last: WATER, ["goto 3"] => 3, a => assert_eq!(a.cursor, 2);
    range_alone_moves: ETHANE, ["5"] => 8, a => assert_eq!(a.cursor, 4);
    range_dollar: ETHANE, ["$"] => 8, a => assert_eq!(a.cursor, 7);
    range_dollar_minus: ETHANE, ["$-2"] => 8, a => assert_eq!(a.cursor, 5);
    range_dot_plus: ETHANE, ["goto 2", ".+3"] => 8, a => assert_eq!(a.cursor, 4);
    delete_one: WATER, ["delete 3"] => 2;
    delete_list: ETHANE, ["delete 3-5,7"] => 4;
    delete_cursor: WATER, ["delete"] => 2, a => assert_eq!(symbols(a), "H H");
    delete_selection: WATER, ["sel 2 3", "d"] => 1;
    delete_all: WATER, ["%delete"] => 0;
    delete_range: ETHANE, ["3,8d"] => 2;
    delete_then_undo: WATER, ["%d", "undo"] => 3, a => assert!(!a.dirty);
    undo_then_redo: WATER, ["%d", "undo", "redo"] => 0, a => assert!(a.dirty);
    undo_nothing: WATER, ["undo"] => 3;
    redo_nothing: WATER, ["redo"] => 3;
    element_cursor: WATER, ["element S"] => 3, a => assert_eq!(symbols(a), "S H H");
    element_list: WATER, ["el F 2,3"] => 3, a => assert_eq!(symbols(a), "O F F");
    element_range: WATER, ["2,3element D"] => 3, a => assert_eq!(symbols(a), "O H H");
    element_same_is_no_change: WATER, ["element O"] => 3, a => assert!(!a.dirty);
    add_to_empty: "", ["add C"] => 5, a => assert_eq!(symbols(a), "C H H H H");
    add_group_to_empty: "", ["add ph"] => 12;
    add_without_fill: "", ["fill off", "add C"] => 1;
    add_methyl_replaces_h: WATER, ["goto 1", "add me"] => 6;
    add_dummy: "", ["add X"] => 1;
    add_metal_gets_no_h: "", ["add Fe"] => 1;
    atom_at: "", ["atom Na 1 -2 3.5"] => 1, a => close(a.frame().atoms[0].pos.z, 3.5);
    atom_keeps_others: WATER, ["atom C 9 9 9"] => 4, a => assert_eq!(a.cursor, 3);
    add_h: WATER, ["addh"] => 4;
    fill_all_of_bare_carbons: "2\n\nC 0 0 0\nC 1.53 0 0\n", ["fillh all"] => 8;
    fill_list: "2\n\nC 0 0 0\nC 3 0 0\n", ["fillh 2"] => 6;
    fill_cursor: "2\n\nC 0 0 0\nC 3 0 0\n", ["fillh"] => 6;
    fill_full_adds_none: WATER, ["fillh all"] => 3, a => assert!(!a.dirty);
    fill_range: "2\n\nC 0 0 0\nC 3 0 0\n", ["%fillh"] => 10;
    fill_on_empty_list_of_empty: "1\n\nX 0 0 0\n", ["fillh all"] => 1;
    distance_set: ETHANE, ["dist 1 2 1.7"] => 8, a => close(value(a), 1.7);
    distance_minimum: ETHANE, ["dist 1 2 0.1"] => 8, a => close(value(a), 0.1);
    distance_maximum: ETHANE, ["dist 1 2 1000"] => 8, a => close(value(a), 1000.0);
    distance_of_selection: ETHANE, ["sel 2 1", "dist 1.4"] => 8, a => close(value(a), 1.4);
    value_command: ETHANE, ["sel 1 2", "value 1.45"] => 8, a => close(value(a), 1.45);
    angle_set: WATER, ["angle 2 1 3 120"] => 3, a => close(value(a), 120.0);
    angle_straight: WATER, ["angle 2 1 3 180"] => 3, a => close(value(a), 180.0);
    angle_zero: WATER, ["angle 2 1 3 0"] => 3;
    angle_from_straight: WATER, ["angle 2 1 3 180", "angle 90"] => 3, a => close(value(a), 90.0);
    dihedral_set: ETHANE, ["dihedral 3 1 2 6 60"] => 8, a => close(value(a), 60.0);
    dihedral_negative: ETHANE, ["dihedral 3 1 2 6 -90"] => 8, a => close(value(a), -90.0);
    dihedral_wraps: ETHANE, ["dihedral 3 1 2 6 450"] => 8, a => close(value(a), 90.0);
    dihedral_cis: ETHANE, ["dihedral 3 1 2 6 360"] => 8, a => close(value(a), 0.0);
    mode_cycles: ETHANE, ["sel 1 2", "mode", "mode", "mode", "mode"] => 8, a => assert_eq!(a.mode().unwrap().0, 0);
    charge_positive: WATER, ["charge 1"] => 3, a => assert_eq!(a.frame().state, Some((1, 2)));
    charge_negative: WATER, ["charge -2"] => 3, a => assert_eq!(a.frame().state, Some((-2, 1)));
    multiplicity: WATER, ["mult 3"] => 3, a => assert_eq!(a.frame().state, Some((0, 3)));
    piece_palette: WATER, ["pal ph"] => 3, a => assert!(a.draw && a.piece_name == "Ph");
    draw_and_choose: WATER, ["draw", "choose"] => 3, a => assert!(!a.draw);
    fill_toggle: WATER, ["fill", "fill", "fill off"] => 3, a => assert!(!a.fill);
    replace_h_by_methyl: WATER, ["goto 2", "replace me"] => 6;
    replace_by_element: WATER, ["sel 1 2", "r F"] => 3, a => assert_eq!(symbols(a), "O H F");
    insert_default: ETHANE, ["sel 1 2", "insert"] => 11;
    insert_oxygen: ETHANE, ["sel 1 2", "insert o"] => 9;
    insert_then_contract: ETHANE, ["sel 1 2", "insert ch2", "contract 9-11"] => 8;
    excise_double: "3\n\nC 0 0 0\nC 1.52 0 0\nC 2.3 1.3 0\n", ["fillh all", "excise 2 double"] => 6;
    ligand_swap: COMPLEX, ["sel 1 2", "ligand nh3"] => 10;
    ligand_remove: COMPLEX, ["sel 1 2", "ligand"] => 6;
    ligand_chelate: "1\n\nPt 0 0 0\n", ["ligand en cl cl"] => 15;
    listing_groups: WATER, ["groups"] => 3, a => assert!(a.message.contains("tbu"));
    listing_linkers: WATER, ["linkers"] => 3, a => assert!(a.message.contains("azo"));
    listing_ligands: WATER, ["ligands"] => 3, a => assert!(a.message.contains("pph3"));
    help: WATER, ["help"] => 3, a => assert!(a.help.is_some());
    set_shows: WATER, ["set"] => 3, a => assert!(a.message.contains("style=ball"));
    set_many: WATER, ["set style=ascii labels=none nocolor noaxes fps=7 bounce"] => 3, a => assert!(!a.color && !a.axes && a.bounce && a.fps == 7.0);
    fps_clamped_low: WATER, ["fps 0"] => 3, a => close(a.fps, 0.5);
    fps_clamped_high: WATER, ["set fps=1e9"] => 3, a => close(a.fps, 60.0);
    zoom_limits: WATER, ["zoom 100", "zoom 100", "zoom 100"] => 3, a => close(a.camera.zoom, 200.0);
    rotate_and_reset: WATER, ["rotate x 90", "rot y -45", "reset"] => 3, a => assert!(a.needs_fit);
    fit: WATER, ["fit"] => 3;
    frame_jump: "1\n\nH 0 0 0\n2\n\nH 0 0 0\nH 1 0 0\n", ["frame 2"] => 2;
    frame_clears_impossible_selection: "1\n\nH 0 0 0\n2\n\nH 0 0 0\nH 1 0 0\n", ["frame 2", "sel 2", "frame 1"] => 1, a => assert!(a.selection.is_empty());
    play_stop: "1\n\nH 0 0 0\n1\n\nH 0 0 0\n", ["play", "stop"] => 1, a => assert!(!a.playing);
    yank_paste: WATER, ["%y", "paste"] => 6;
    yank_one_paste_twice: WATER, ["yank 1", "pu", "put"] => 5;
    cell_cubic: WATER, ["cell 8"] => 3, a => assert_eq!(a.frame().pbc, [true; 3]);
    cell_orthorhombic: WATER, ["cell 8 9 10"] => 3;
    cell_triclinic: WATER, ["cell 8 9 10 80 90 100"] => 3;
    cell_vectors: WATER, ["cell 8 0 0 1 9 0 0 1 10"] => 3;
    cell_off: WATER, ["cell 8", "cell off"] => 3, a => assert!(a.frame().cell.is_none());
    cell_off_without_cell: WATER, ["cell off"] => 3, a => assert!(!a.dirty);
    cell_shows: PERIODIC, ["cell"] => 4, a => assert!(a.message.contains("a=6.000"));
    cell_shows_none: WATER, ["cell"] => 3, a => assert!(a.message.contains("no cell"));
    pbc_off: PERIODIC, ["pbc off"] => 4, a => assert_eq!(a.graph.bonds.len(), 1);
    pbc_on_again: PERIODIC, ["pbc off", "pbc on"] => 4, a => assert_eq!(a.graph.bonds.len(), 2);
    pbc_letters: PERIODIC, ["pbc bc"] => 4, a => assert_eq!(a.frame().pbc, [false, true, true]);
    wrap: PERIODIC, ["atom H 13 1 1", "wrap"] => 5, a => close(a.frame().atoms[4].pos.x, 1.0);
    unwrap: PERIODIC, ["unwrap"] => 4, a => assert!((a.frame().atoms[0].pos.x - a.frame().atoms[1].pos.x).abs() < 1.0);
    supercell: PERIODIC, ["supercell 2 2 2"] => 32, a => assert_eq!(a.graph.bonds.len(), 16);
    supercell_one: PERIODIC, ["supercell 1 1 1"] => 4, a => assert!(!a.dirty);
    supercell_charge: PERIODIC, ["charge 1", "supercell 3 1 1"] => 12, a => assert_eq!(a.frame().state.unwrap().0, 3);
    periodic_distance: PERIODIC, ["dist 1 2 0.9"] => 4, a => close(value(a), 0.9);
    quit_clean: WATER, ["q"] => 3, a => assert!(a.quit);
    quit_forced: WATER, ["%d", "q!"] => 0, a => assert!(a.quit);
    quit_dirty_asks_first: WATER, ["delete 1"] => 2;
    exit_clean_does_not_write: WATER, ["x"] => 3, a => assert!(a.quit);
}

no! {
    unknown_command: WATER, "frobnicate" => "unknown command";
    select_zero: WATER, "sel 0" => "no atom";
    select_beyond: WATER, "sel 4" => "no atom";
    select_word: WATER, "sel abc" => "no atom";
    select_five: ETHANE, "sel 1-5" => "four";
    select_backwards: ETHANE, "sel 5-2" => "bad range";
    select_huge: WATER, "sel 99999999999999999999" => "no atom";
    goto_nothing: WATER, "goto" => "needs";
    goto_on_empty: "", "goto 1" => "no atom";
    range_zero: WATER, "0" => "bad address";
    range_beyond: WATER, "4" => "bad address";
    range_backwards: WATER, "3,1d" => "backwards";
    range_on_empty: "", "1d" => "empty";
    range_on_command_without: WATER, "1,2 fit" => "no range";
    range_offset_underflow: WATER, "1-5d" => "bad address";
    range_huge_offset: WATER, "1+99999999999999999999d" => "bad address";
    delete_on_empty: "", "delete" => "empty";
    element_on_empty: "", "element C" => "empty";
    element_missing: WATER, "element" => "needs";
    element_unknown: WATER, "element Qq" => "unknown element";
    add_missing: WATER, "add" => "needs";
    add_unknown: WATER, "add zzz" => "unknown";
    atom_arguments: WATER, "atom C 1 2" => "needs";
    atom_bad_number: WATER, "atom C 1 2 x" => "not a number";
    atom_nan: WATER, "atom C 1 2 nan" => "not a number";
    atom_too_far: WATER, "atom C 1 2 1e8" => "out of range";
    atom_unknown: WATER, "atom Qq 1 2 3" => "unknown";
    addh_on_empty: "", "addh" => "empty";
    fill_on_empty: "", "fillh" => "empty";
    distance_too_short: ETHANE, "dist 1 2 0.01" => "between";
    distance_too_long: ETHANE, "dist 1 2 1001" => "between";
    distance_negative: ETHANE, "dist 1 2 -1" => "between";
    distance_no_atoms: ETHANE, "dist 1.5" => "needs 2 chosen";
    distance_one_atom: ETHANE, "dist 1 1 1.5" => "chosen";
    distance_nothing: ETHANE, "dist" => "value";
    distance_nan: ETHANE, "dist 1 2 nan" => "not a number";
    angle_over: WATER, "angle 2 1 3 181" => "between";
    angle_under: WATER, "angle 2 1 3 -1" => "between";
    angle_two_atoms: WATER, "angle 1 2 90" => "needs 3";
    dihedral_three_atoms: ETHANE, "dihedral 1 2 3 90" => "needs 4";
    dihedral_collinear: "4\n\nC 0 0 0\nC 1.2 0 0\nC 2.4 0 0\nH 3 1 0\n", "dihedral 1 2 3 4 60" => "collinear";
    value_five_atoms: ETHANE, "value 1-5 2" => "four";
    charge_word: WATER, "charge x" => "integer";
    charge_fraction: WATER, "charge 0.5" => "integer";
    charge_missing: WATER, "charge" => "needs";
    mult_even_electrons: WATER, "mult 2" => "does not fit";
    mult_negative: WATER, "mult -1" => "positive";
    mult_too_high: WATER, "mult 99" => "does not fit";
    palette_unknown: WATER, "pal qq" => "unknown";
    replace_ring: "3\n\nC 0 0 0\nC 1.5 0 0\nC 0.75 1.3 0\n", "replace me" => "choose A then B";
    replace_on_empty: "", "replace me" => "empty";
    insert_unchosen: ETHANE, "insert" => "choose";
    insert_unbonded: ETHANE, "insert qq" => "unknown linker";
    insert_on_empty: "", "insert" => "empty";
    contract_end: ETHANE, "contract 3" => "not a bridge";
    contract_unknown: ETHANE, "contract 1 qq" => "unknown linker";
    contract_two_words: ETHANE, "contract o s" => "too many";
    contract_on_empty: "", "contract" => "empty";
    excise_bad_order: ETHANE, "excise 1 quadruple" => "bond order";
    excise_on_empty: "", "excise" => "empty";
    ligand_no_metal: WATER, "ligand nh3" => "metal";
    ligand_unknown: COMPLEX, "ligand zz" => "unknown ligand";
    ligand_nothing: COMPLEX, "ligand" => "nothing";
    ligand_too_many: COMPLEX, "ligand f f f f f f f" => "six";
    ligand_no_room: COMPLEX, "ligand f" => "site";
    ligand_bad_geometry: COMPLEX, "ligand remove=2 geom=cube f" => "geometry";
    ligand_bad_vacant: COMPLEX, "ligand vacant=9" => "vacant";
    ligand_not_bonded: "2\n\nFe 0 0 0\nCl 9 0 0\n", "ligand remove=2" => "not bonded";
    frame_zero: WATER, "frame 0" => "frames run";
    frame_beyond: WATER, "frame 2" => "frames run";
    frame_word: WATER, "frame x" => "bad frame";
    play_one_frame: WATER, "play" => "one frame";
    zoom_zero: WATER, "zoom 0" => "zoom";
    zoom_nan: WATER, "zoom nan" => "not a number";
    rotate_axis: WATER, "rotate w 10" => "axis";
    rotate_arguments: WATER, "rotate x" => "needs";
    rotate_inf: WATER, "rotate x inf" => "not a number";
    set_unknown: WATER, "set foo" => "unknown setting";
    set_style: WATER, "set style=cube" => "unknown setting";
    fps_word: WATER, "fps x" => "not a number";
    set_fps_nan: WATER, "set fps=nan" => "fps";
    set_fps_inf: WATER, "set fps=inf" => "fps";
    paste_nothing: WATER, "paste" => "nothing yanked";
    cell_word: WATER, "cell a" => "not a number";
    cell_two_numbers: WATER, "cell 1 2" => "takes";
    cell_zero: WATER, "cell 0" => "not a cell";
    cell_negative: WATER, "cell -5" => "not a cell";
    cell_too_thin: WATER, "cell 0.5" => "not a cell";
    cell_impossible_angles: WATER, "cell 5 5 5 10 10 170" => "not a cell";
    cell_flat_vectors: WATER, "cell 1 0 0 2 0 0 0 0 1" => "not a cell";
    cell_huge: WATER, "cell 1e6" => "out of range";
    pbc_without_cell: WATER, "pbc on" => "no cell";
    pbc_bad: PERIODIC, "pbc xy" => "pbc on";
    wrap_without_cell: WATER, "wrap" => "no cell";
    unwrap_without_cell: WATER, "unwrap" => "no cell";
    supercell_without_cell: WATER, "supercell 2 2 2" => "no cell";
    supercell_two_numbers: PERIODIC, "supercell 2 2" => "three";
    supercell_zero: PERIODIC, "supercell 0 1 1" => "1 to 50";
    supercell_big_count: PERIODIC, "supercell 51 1 1" => "1 to 50";
    supercell_too_many_atoms: PERIODIC, "supercell 50 50 50" => "20000";
    open_nothing: WATER, "open" => "needs a file";
    open_missing: WATER, "open /nonexistent/x.xyz" => "cannot read";
    write_empty: "", "w /tmp/never-written.xyz" => "nothing to save";
}

#[test]
fn dirty_quit_needs_a_second_time() {
    let mut app = app(WATER);
    app.command("delete 1");
    app.command("q");
    assert!(!app.quit && app.error);
    app.command("q");
    assert!(app.quit);
}

#[test]
fn every_command_survives_an_empty_structure() {
    for command in tuimoledit::vi::COMMANDS {
        for argument in ["", " 1", " x 1", " me", " all", " 1 2 3", " on", " off"] {
            let mut app = app("");
            let line = format!("{command}{argument}");
            if !line.starts_with('w') && !line.starts_with("open") {
                app.command(&line);
                sane(&app);
            }
        }
    }
}

#[test]
fn every_command_survives_odd_arguments() {
    let odd = [
        "-1", "0", "99999999", "nan", "inf", "-", ",", "..", "é", "1-", "-3", "%", "$$", "=",
    ];
    for command in tuimoledit::vi::COMMANDS {
        if matches!(*command, "w" | "wq" | "write" | "wframe" | "x" | "open") {
            continue;
        }
        for start in [WATER, PERIODIC, COMPLEX] {
            for argument in odd {
                let mut app = app(start);
                app.command(&format!("{command} {argument}"));
                app.command(&format!("{command} {argument} {argument} {argument}"));
                sane(&app);
            }
        }
    }
}

#[test]
fn every_group_linker_and_ligand_can_be_used() {
    for group in tuimoledit::groups::GROUPS {
        let mut app = app(ETHANE);
        app.command("goto 3");
        app.command(&format!("replace {}", group.name));
        assert!(!app.error, "{}: {}", group.name, app.message);
        sane(&app);
    }
    for linker in tuimoledit::groups::LINKERS {
        let mut app = app(ETHANE);
        app.command("sel 1 2");
        app.command(&format!("insert {}", linker.name));
        assert!(!app.error, "{}: {}", linker.name, app.message);
        sane(&app);
    }
    for (name, _) in tuimoledit::ligand::LIGANDS
        .iter()
        .chain(&[("ox", tuimoledit::ligand::Ligand::Oxalate)])
    {
        let mut app = app("1\n\nRu 0 0 0\n");
        app.command(&format!("ligand {name}"));
        assert!(!app.error, "{name}: {}", app.message);
        assert!(app.natoms() > 1);
        sane(&app);
    }
}

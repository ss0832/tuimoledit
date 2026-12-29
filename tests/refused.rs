#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! A command that is refused leaves everything as it was: a word too many, a
//! list with one bad atom in it, a value that cannot be reached.

mod common;

use common::{app, sane, COMPLEX, ETHANE, PERIODIC, WATER};

/// `keys` set the scene, then `line` is refused with `words`.
macro_rules! refused {
    ($($name:ident: $text:expr, $keys:expr, $line:expr => $words:expr;)*) => {$(
        #[test]
        fn $name() {
            let mut a = app($text);
            common::press(&mut a, $keys);
            assert!(!a.error, "{}", a.message);
            let frames = a.frames.clone();
            let before = (a.cursor, a.selection.clone(), a.current);
            let view = (a.look, a.labels, a.fill, a.color, a.draw, a.fps);
            let camera = format!("{:?}", a.camera);
            let dirty = a.dirty;
            a.command($line);
            assert!(a.error, "accepted: {}", a.message);
            assert!(a.message.contains($words), "{}", a.message);
            assert!(a.frames == frames, "the structure changed");
            assert_eq!((a.cursor, a.selection.clone(), a.current), before);
            assert_eq!((a.look, a.labels, a.fill, a.color, a.draw, a.fps), view);
            assert_eq!(format!("{:?}", a.camera), camera);
            assert_eq!(a.dirty, dirty);
            assert!(!a.quit && !a.playing && a.help.is_none());
            sane(&a);
        }
    )*};
}

const TWO_FRAMES: &str = "1\n\nH 0 0 0\n1\n\nH 1 0 0\n";

// A command that takes nothing.
refused! {
    quit_with_a_word: WATER, "", "q now" => "no argument";
    forced_quit_with_a_word: WATER, ":delete 3<CR>", "q! now" => "no argument";
    mode_with_a_word: ETHANE, ":sel 1 2<CR>", "mode bend" => "no argument";
    paste_with_a_count: WATER, ":yank 2<CR>", "paste 3" => "no argument";
    undo_with_a_count: WATER, ":delete 3<CR>", "undo 3" => "no argument";
    redo_with_a_count: WATER, ":delete 3<CR>u", "redo 3" => "no argument";
    fit_with_a_word: WATER, "+", "fit all" => "no argument";
    reset_with_a_word: WATER, "<Left>", "reset zoom" => "no argument";
    play_with_a_word: TWO_FRAMES, "", "play 2" => "no argument";
    stop_with_a_word: TWO_FRAMES, "", "stop now" => "no argument";
    wrap_with_atoms: PERIODIC, "", "wrap 1" => "no argument";
    unwrap_with_atoms: PERIODIC, "", "unwrap 1-2" => "no argument";
    addh_with_a_count: "1\n\nC 0 0 0\n", "", "addh 3" => "no argument";
    h_with_an_atom: "1\n\nC 0 0 0\n", "", "h 1" => "no argument";
    draw_with_a_piece: WATER, "", "draw me" => "no argument";
    choose_with_a_word: WATER, ":draw<CR>", "choose 1" => "no argument";
    groups_with_a_word: WATER, "", "groups me" => "no argument";
    linkers_with_a_word: WATER, "", "linkers ch2" => "no argument";
    ligands_with_a_word: WATER, "", "ligands nh3" => "no argument";
}

// A command that takes one value.
refused! {
    goto_two_atoms: WATER, "", "goto 1 2" => "one value";
    goto_a_span: WATER, "", "goto 2-3" => "one atom";
    add_two_pieces: WATER, "", "add C N" => "one value";
    replace_two_pieces: ETHANE, ":sel 1 2<CR>", "replace me et" => "one value";
    replace_short_form_two_pieces: ETHANE, ":sel 1 2<CR>", "r me et" => "one value";
    fill_two_words: WATER, "", "fill on off" => "one value";
    fill_misspelt: WATER, "", "fill of" => "on or off";
    charge_and_multiplicity_together: WATER, "", "charge 1 2" => "one value";
    multiplicity_two_values: WATER, "", "mult 1 3" => "one value";
    frame_two_numbers: TWO_FRAMES, "", "frame 2 1" => "one value";
    fps_two_numbers: WATER, "", "fps 10 20" => "one value";
    zoom_two_factors: WATER, "", "zoom 2 2" => "one value";
    palette_two_pieces: WATER, "", "pal me et" => "one value";
    insert_two_linkers: ETHANE, ":sel 1 2<CR>", "insert ch2 o" => "one value";
}

// A list with one bad atom: nothing is done with the good ones.
refused! {
    delete_good_and_missing: WATER, "", "delete 1 9" => "no atom";
    delete_good_and_word: WATER, "", "delete 1,x" => "no atom";
    element_good_and_missing: WATER, "", "element C 1 9" => "no atom";
    select_good_and_missing: ETHANE, ":sel 3<CR>", "sel 1 99" => "no atom";
    fill_good_and_missing: "2\n\nC 0 0 0\nC 3 0 0\n", "", "fillh 1 9" => "no atom";
    fill_word: WATER, "", "fillh everything" => "no atom";
    distance_with_a_missing_atom: ETHANE, ":sel 3 4<CR>", "dist 1 99 1.5" => "no atom";
    contract_good_and_missing: ETHANE, "", "contract 1 99" => "no atom";
    ligand_good_and_unknown: COMPLEX, "", "ligand remove=2 cl zz" => "unknown ligand";
    ligand_donor_missing: COMPLEX, "", "ligand remove=2,99" => "no atom";
}

#[test]
fn a_refused_yank_keeps_what_was_yanked() {
    let mut a = app(WATER);
    a.command("yank 2");
    a.command("yank 1 9");
    assert!(a.error);
    a.command("paste");
    assert_eq!(a.natoms(), 4);
    assert_eq!(a.frame().atoms[3].z, 1);
}

// A value that cannot be set does not move the choice to the atoms named.
refused! {
    distance_too_large_for_new_atoms: ETHANE, ":sel 3 4<CR>", "dist 1 2 5000" => "between";
    angle_too_large_for_new_atoms: ETHANE, ":sel 1 2<CR>", "angle 3 1 2 200" => "between";
    dihedral_on_a_line: "5\n\nC 0 0 0\nC 1.2 0 0\nC 2.4 0 0\nH 3 1 0\nH 9 9 9\n", ":sel 5<CR>", "dihedral 1 2 3 4 60" => "collinear";
    distance_with_one_new_atom: ETHANE, ":sel 3 4<CR>", "dist 1 1.5" => "needs 2";
    angle_with_two_new_atoms: ETHANE, ":sel 3<CR>", "angle 1 2 90" => "needs 3";
    dihedral_with_five_new_atoms: ETHANE, ":sel 3<CR>", "dihedral 1 2 3 4 5 60" => "at most four";
}

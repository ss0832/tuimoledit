#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Addresses, patterns and completion; the camera, the drawing and what the
//! side panel says.

mod common;

use common::{app, press, sane, ETHANE, PERIODIC, WATER};
use ratatui::backend::TestBackend;
use ratatui::Terminal;
use tuimoledit::app::{parse_atoms, parse_piece, App};
use tuimoledit::edit::{modes, plan};
use tuimoledit::element;
use tuimoledit::geom::{v3, Vec3};
use tuimoledit::mol::{Atom, Frame, Graph};
use tuimoledit::ui;
use tuimoledit::vi::{common_prefix, complete, search, split_range};
use tuimoledit::view::{self, element_color, pick, Camera, Labels, Look, Scene, Spot};

// ----- addresses (cursor on atom 4 of 10) -----

/// Zero-based bounds and what is left of the line.
macro_rules! range {
    ($($name:ident: $line:expr => $bounds:expr, $rest:expr;)*) => {$(
        #[test]
        fn $name() {
            assert_eq!(split_range($line, 3, 10).unwrap(), ($bounds, $rest));
        }
    )*};
}

range! {
    range_none: "d" => None, "d";
    range_only_blank: "  d" => None, "d";
    range_number: "1d" => Some((0, 0)), "d";
    range_last_number: "10d" => Some((9, 9)), "d";
    range_leading_zeros: "007d" => Some((6, 6)), "d";
    range_dot: ".d" => Some((3, 3)), "d";
    range_dollar_sign: "$d" => Some((9, 9)), "d";
    range_percent: "%d" => Some((0, 9)), "d";
    range_pair: "2,5d" => Some((1, 4)), "d";
    range_pair_same: "5,5d" => Some((4, 4)), "d";
    range_dot_to_end: ".,$d" => Some((3, 9)), "d";
    range_plus_alone: "+d" => Some((4, 4)), "d";
    range_minus_alone: "-d" => Some((2, 2)), "d";
    range_double_plus: "++d" => Some((5, 5)), "d";
    range_plus_number: "+3d" => Some((6, 6)), "d";
    range_minus_number: "-3d" => Some((0, 0)), "d";
    range_chain: "$-5+2d" => Some((6, 6)), "d";
    range_open_start: ",5d" => Some((3, 4)), "d";
    range_open_end: "2,d" => Some((1, 3)), "d";
    range_spaces: " 2 , 5 d" => Some((1, 4)), "d";
    range_bare: "7" => Some((6, 6)), "";
    range_keeps_arguments: "1,2el O" => Some((0, 1)), "el O";
}

macro_rules! bad_range {
    ($($name:ident: $line:expr;)*) => {$(
        #[test]
        fn $name() {
            assert!(split_range($line, 3, 10).is_err(), "{:?}", split_range($line, 3, 10));
        }
    )*};
}

bad_range! {
    bad_range_zero: "0d";
    bad_range_eleven: "11d";
    bad_range_below_start: "-4d";
    bad_range_above_end: "$+1d";
    bad_range_backwards: "5,2d";
    bad_range_three_parts: "1,2,3d";
    bad_range_double_dot: "..d";
    bad_range_double_dollar: "$$d";
    bad_range_percent_and_number: "%5d";
    bad_range_number_then_dot: "3.d";
    bad_range_overflow: "99999999999999999999d";
    bad_range_offset_overflow: "1+9223372036854775807+9223372036854775807d";
}

#[test]
fn a_range_needs_atoms() {
    assert!(split_range("1d", 0, 0).is_err());
    assert!(split_range("%d", 0, 0).is_err());
    assert_eq!(split_range("d", 0, 0).unwrap(), (None, "d"));
}

// ----- search patterns -----

/// Atoms 1.. are O H H C Cl C.
fn atoms() -> Vec<Atom> {
    [8, 1, 1, 6, 17, 6]
        .iter()
        .enumerate()
        .map(|(i, &z)| Atom {
            z,
            pos: v3(i as f64 * 5.0, 0.0, 0.0),
        })
        .collect()
}

macro_rules! found {
    ($($name:ident: $pattern:expr => $hits:expr;)*) => {$(
        #[test]
        fn $name() {
            let want: &[usize] = &$hits;
            assert_eq!(search(&atoms(), $pattern).unwrap(), want);
        }
    )*};
}

found! {
    find_element: "H" => [1, 2];
    find_element_lower: "h" => [1, 2];
    find_two_letters: "cl" => [4];
    find_carbon_not_chlorine: "C" => [3, 5];
    find_label: "C6" => [5];
    find_label_of_other_element: "C5" => [];
    find_number: "3" => [2];
    find_number_beyond: "7" => [];
    find_number_zero: "0" => [];
    find_absent_element: "U" => [];
    find_with_blanks: "  O  " => [0];
}

macro_rules! bad_pattern {
    ($($name:ident: $pattern:expr;)*) => {$(
        #[test]
        fn $name() {
            assert!(search(&atoms(), $pattern).is_err());
        }
    )*};
}

bad_pattern! {
    pattern_empty: "";
    pattern_blank: "   ";
    pattern_unknown: "Qq";
    pattern_word: "carbon";
    pattern_trailing_letter: "C1x";
    pattern_negative: "-1";
    pattern_huge: "99999999999999999999999";
    pattern_wildcard: "*";
}

// ----- atom lists (10 atoms) -----

macro_rules! list {
    ($($name:ident: $args:expr => $want:expr;)*) => {$(
        #[test]
        fn $name() {
            let want: &[usize] = &$want;
            assert_eq!(parse_atoms(&$args, 10).unwrap(), want);
        }
    )*};
}

list! {
    list_nothing: [] => [];
    list_one: ["3"] => [2];
    list_words: ["3", "1"] => [2, 0];
    list_commas: ["3,1,2"] => [2, 0, 1];
    list_span: ["2-4"] => [1, 2, 3];
    list_span_of_one: ["4-4"] => [3];
    list_mixed: ["1,3-5", "9"] => [0, 2, 3, 4, 8];
    list_overlap: ["2-4", "3-5"] => [1, 2, 3, 4];
    list_stray_commas: [",,1,,2,"] => [0, 1];
    list_all: ["1-10"] => [0, 1, 2, 3, 4, 5, 6, 7, 8, 9];
}

macro_rules! bad_list {
    ($($name:ident: $arg:expr;)*) => {$(
        #[test]
        fn $name() {
            assert!(parse_atoms(&[$arg], 10).is_err());
        }
    )*};
}

bad_list! {
    list_zero: "0";
    list_beyond: "11";
    list_open_end: "3-";
    list_open_start: "-3";
    list_double_dash: "1--3";
    list_three_numbers: "1-2-3";
    list_reversed: "4-2";
    list_fraction: "1.5";
    list_letters: "a";
    list_span_beyond: "9-11";
}

macro_rules! piece {
    ($($name:ident: $text:expr => $label:expr, $z:expr;)*) => {$(
        #[test]
        fn $name() {
            let (piece, label) = parse_piece($text).unwrap();
            assert_eq!((label.as_str(), piece.element()), ($label, $z));
        }
    )*};
}

piece! {
    piece_element: "C" => "C", 6;
    piece_element_lower: "fe" => "Fe", 26;
    piece_number: "7" => "N", 7;
    // Exact symbols win over group names; lower case names a group.
    piece_capital_co_is_cobalt: "Co" => "Co", 27;
    piece_capital_cn_is_copernicium: "Cn" => "Cn", 112;
    piece_small_cn_is_cyano: "cn" => "CN", 6;
    piece_capital_cl: "Cl" => "Cl", 17;
    piece_group_me: "me" => "CH3", 6;
    piece_group_any_case: "PH" => "Ph", 6;
    piece_capital_ac_is_actinium: "Ac" => "Ac", 89;
    piece_small_ac_is_acetyl: "ac" => "COMe", 6;
    piece_capital_no_is_nobelium: "No" => "No", 102;
}

#[test]
fn unknown_pieces() {
    for s in ["", "zz", "methyl", "C C", "119"] {
        assert!(parse_piece(s).is_err(), "{s:?}");
    }
}

// ----- completion -----

/// The candidates and where the completed word starts.
macro_rules! tab {
    ($($name:ident: $line:expr => $start:expr, $words:expr;)*) => {$(
        #[test]
        fn $name() {
            let want: &[&str] = &$words;
            let (start, words) = complete($line);
            assert_eq!((start, words), (
                $start,
                want.iter().map(|w| w.to_string()).collect::<Vec<_>>()
            ));
        }
    )*};
}

tab! {
    tab_supercell: "sup" => 0, ["supercell"];
    tab_un: "un" => 0, ["undo", "unwrap"];
    tab_re: "re" => 0, ["redo", "replace", "reset"];
    tab_wr: "wr" => 0, ["wrap", "write"];
    tab_li: "li" => 0, ["ligand", "ligands", "linkers"];
    tab_no_command: "zz" => 0, [];
    tab_ranged_command: "1,3del" => 3, ["delete"];
    tab_percent_command: "%fillh" => 1, ["fillh"];
    tab_axis: "rotate " => 7, ["x", "y", "z"];
    tab_axis_z: "rot z" => 4, ["z"];
    tab_switch: "fill o" => 5, ["off", "on"];
    tab_bond_order: "excise d" => 7, ["double"];
    tab_bond_orders: "excise " => 7, ["double", "single", "triple"];
    tab_all: "fillh a" => 6, ["all"];
    tab_element: "element Z" => 8, ["Zn", "Zr"];
    tab_element_short: "el U" => 3, ["U"];
    tab_linker: "insert az" => 7, ["azo"];
    tab_linker_contract: "contract 1 eth" => 11, ["ethynylene"];
    tab_group: "replace so" => 8, ["so3h"];
    tab_palette_element: "pal Si" => 4, ["Si"];
    tab_setting_labels: "set labels=n" => 4, ["labels=none", "labels=number"];
    tab_setting_second_word: "set nocolor sty" => 12, ["style=ascii", "style=ball", "style=space"];
    tab_ligand_name: "ligand pp" => 7, ["pph3"];
    tab_ligand_keyword: "ligand rem" => 7, ["remove="];
    tab_geometry_all: "ligand geom=t" => 7, ["geom=trigonal", "geom=tetrahedral", "geom=tbp"];
    tab_geometry_none: "ligand geom=x" => 7, [];
    tab_no_arguments: "undo " => 5, [];
    tab_unknown_command_argument: "nothing x" => 8, [];
    tab_bang: "replace! tb" => 9, ["tbu"];
}

#[test]
fn file_names_complete_from_the_directory() {
    let dir = common::scratch("complete");
    for f in [
        "alpha.xyz",
        "alps.mol",
        "beta.xyz",
        ".hidden",
        "with space.xyz",
    ] {
        std::fs::write(dir.join(f), "").unwrap();
    }
    std::fs::create_dir(dir.join("alcove")).unwrap();
    let base = format!("{}/", dir.display());
    let names = |line: &str| -> Vec<String> {
        let (start, words) = complete(&format!("open {base}{line}"));
        assert_eq!(start, 5);
        words
            .iter()
            .map(|w| w.strip_prefix(&base).unwrap().to_string())
            .collect()
    };
    assert_eq!(names("al"), ["alcove/", "alpha.xyz", "alps.mol"]);
    assert_eq!(names("b"), ["beta.xyz"]);
    assert_eq!(
        names(""),
        [
            "alcove/",
            "alpha.xyz",
            "alps.mol",
            "beta.xyz",
            "with space.xyz"
        ]
    );
    assert_eq!(names("."), [".hidden"]);
    assert_eq!(names("with s"), ["with space.xyz"]);
    assert_eq!(names("none"), [""; 0]);
    std::fs::remove_dir_all(dir).unwrap();
}

macro_rules! prefix {
    ($($name:ident: $words:expr => $want:expr;)*) => {$(
        #[test]
        fn $name() {
            let words: &[&str] = &$words;
            let words: Vec<String> = words.iter().map(|w| w.to_string()).collect();
            assert_eq!(common_prefix(&words), $want);
        }
    )*};
}

prefix! {
    prefix_of_nothing: [] => "";
    prefix_of_one: ["abc"] => "abc";
    prefix_shared: ["redo", "reset"] => "re";
    prefix_none: ["a", "b"] => "";
    prefix_one_inside_the_other: ["ligands", "ligand"] => "ligand";
    prefix_with_empty: ["abc", ""] => "";
    prefix_wide_characters: ["水素a", "水素b"] => "水素";
    prefix_wide_differ: ["水", "氷"] => "";
}

// ----- geometry edit modes -----

#[test]
fn modes_exist_for_two_to_four_atoms() {
    for n in [0, 1, 5] {
        assert!(modes(n).is_empty(), "{n}");
    }
    assert_eq!((modes(2).len(), modes(3).len(), modes(4).len()), (4, 5, 4));
}

#[test]
fn every_mode_of_every_choice_has_a_plan() {
    let f = app(ETHANE).frames.remove(0);
    let g = Graph::of(&f);
    for sel in [&[0, 1][..], &[2, 0, 1], &[2, 0, 1, 5]] {
        for mode in 0..modes(sel.len()).len() {
            let p = plan(&g, sel, mode).unwrap();
            assert!(
                p.moves.iter().all(|(set, _)| !set.is_empty()),
                "{sel:?} {mode}"
            );
        }
    }
    assert!(plan(&g, &[0], 0).is_err());
    assert!(plan(&g, &[], 0).is_err());
}

// ----- camera -----

macro_rules! fitted {
    ($($name:ident: $atoms:expr, $cols:expr, $rows:expr;)*) => {$(
        #[test]
        fn $name() {
            let points: &[(f64, f64, f64)] = &$atoms;
            let f = Frame {
                atoms: points.iter().map(|&(x, y, z)| Atom { z: 6, pos: v3(x, y, z) }).collect(),
                ..Frame::default()
            };
            for look in [Look::BallStick, Look::Spacefill, Look::Ascii] {
                let mut cam = Camera::default();
                cam.fit(&f, look, $cols, $rows);
                assert!((0.05..=24.0).contains(&cam.zoom), "{}", cam.zoom);
                for a in &f.atoms {
                    let (x, y, _) = cam.project(a.pos, $cols, $rows);
                    assert!((0.0..=f64::from($cols) * 2.0).contains(&x), "x {x}");
                    assert!((0.0..=f64::from($rows) * 4.0).contains(&y), "y {y}");
                }
            }
        }
    )*};
}

fitted! {
    fit_one_atom: [(3.0, 4.0, 5.0)], 80, 24;
    fit_far_from_origin: [(1000.0, -1000.0, 0.0), (1001.0, -1000.0, 0.0)], 80, 24;
    fit_wide: [(-30.0, 0.0, 0.0), (30.0, 0.0, 0.0)], 80, 24;
    fit_tall: [(0.0, -30.0, 0.0), (0.0, 30.0, 0.0)], 80, 24;
    fit_deep: [(0.0, 0.0, -30.0), (0.0, 0.0, 30.0)], 80, 24;
    fit_small_screen: [(-3.0, -3.0, 0.0), (3.0, 3.0, 0.0)], 12, 6;
    fit_large_screen: [(-3.0, -3.0, 0.0), (3.0, 3.0, 0.0)], 400, 120;
}

#[test]
fn an_empty_structure_resets_the_camera() {
    let mut cam = Camera {
        center: v3(9.0, 9.0, 9.0),
        zoom: 3.0,
        pan: (5.0, 5.0),
        ..Camera::default()
    };
    cam.fit(&Frame::default(), Look::BallStick, 80, 24);
    assert_eq!(
        (cam.center, cam.zoom, cam.pan),
        (Vec3::default(), 12.0, (0.0, 0.0))
    );
}

#[test]
fn a_cell_is_fitted_with_its_corners() {
    let f = app(PERIODIC).frames.remove(0);
    let mut cam = Camera::default();
    cam.fit(&f, Look::BallStick, 80, 24);
    for corner in [Vec3::default(), v3(6.0, 6.0, 6.0)] {
        let (x, y, _) = cam.project(corner, 80, 24);
        assert!(
            (0.0..=160.0).contains(&x) && (0.0..=96.0).contains(&y),
            "{x} {y}"
        );
    }
}

#[test]
fn a_clicked_cell_projects_back_to_itself() {
    let mut cam = Camera {
        center: v3(1.0, 2.0, 3.0),
        zoom: 7.5,
        pan: (3.0, -2.0),
        ..Camera::default()
    };
    for k in 0..40 {
        cam.rot = cam
            .rot
            .rotated(v3(0.0, 1.0, 0.0), 0.3)
            .rotated(v3(1.0, 0.0, 0.0), 0.11 * f64::from(k % 3));
        for (col, row) in [(0, 0), (79, 23), (40, 12), (1, 22)] {
            let p = cam.unproject(col, row, 1.25, 80, 24);
            let (x, y, depth) = cam.project(p, 80, 24);
            assert!((x - (f64::from(col) * 2.0 + 1.0)).abs() < 1e-6);
            assert!((y - (f64::from(row) * 4.0 + 2.0)).abs() < 1e-6);
            assert!((depth - 1.25).abs() < 1e-6);
        }
    }
}

// ----- drawing -----

fn render(
    text: &str,
    look: Look,
    labels: Labels,
    selection: &[usize],
    axes: bool,
) -> (String, Vec<Spot>) {
    let f = app(text).frames.remove(0);
    let g = Graph::of(&f);
    let mut camera = Camera::default();
    camera.fit(&f, look, 60, 20);
    let scene = Scene {
        frame: &f,
        graph: &g,
        camera: &camera,
        look,
        labels,
        color: true,
        axes,
        selection,
        cursor: None,
    };
    let (canvas, spots) = view::render(&scene, 60, 20);
    (canvas.to_text(), spots)
}

macro_rules! labels {
    ($($name:ident: $look:ident, $labels:ident => $has:expr, $lacks:expr;)*) => {$(
        #[test]
        fn $name() {
            let (text, spots) = render(WATER, Look::$look, Labels::$labels, &[], false);
            assert_eq!(spots.len(), 3);
            let has: &[&str] = &$has;
            let lacks: &[&str] = &$lacks;
            for s in has {
                assert!(text.contains(s), "no {s} in\n{text}");
            }
            for s in lacks {
                assert!(!text.contains(s), "{s} in\n{text}");
            }
        }
    )*};
}

labels! {
    ball_with_element_and_number: BallStick, ElementNumber => ["O1", "H2", "H3"], [];
    ball_with_elements: BallStick, Element => ["O", "H"], ["1", "2", "3"];
    ball_with_numbers: BallStick, Number => ["1", "2", "3"], ["O", "H"];
    ball_without_labels: BallStick, None => [], ["O", "H", "1"];
    ascii_with_element_and_number: Ascii, ElementNumber => ["O1", "H2", "H3"], [];
    ascii_with_numbers: Ascii, Number => ["1", "2", "3"], ["O", "H"];
    spacefill_with_elements: Spacefill, Element => ["O"], ["1"];
    spacefill_without_labels: Spacefill, None => [], ["O", "H"];
}

#[test]
fn chosen_atoms_carry_their_letters() {
    let (text, _) = render(
        WATER,
        Look::BallStick,
        Labels::ElementNumber,
        &[2, 0, 1],
        false,
    );
    for s in ["A:H3", "B:O1", "C:H2"] {
        assert!(text.contains(s), "no {s} in\n{text}");
    }
}

#[test]
fn the_axes_can_be_switched_off() {
    let (with, _) = render(WATER, Look::BallStick, Labels::None, &[], true);
    let (without, _) = render(WATER, Look::BallStick, Labels::None, &[], false);
    for axis in ['x', 'y'] {
        assert!(
            with.contains(axis) && !without.contains(axis),
            "{axis}\n{with}"
        );
    }
}

#[test]
fn the_picture_has_the_size_of_the_canvas() {
    let (text, _) = render(ETHANE, Look::BallStick, Labels::ElementNumber, &[], true);
    assert_eq!(text.lines().count(), 20);
    assert!(text.lines().all(|l| l.chars().count() <= 60));
}

#[test]
fn a_click_on_a_label_picks_its_atom() {
    let (_, spots) = render(WATER, Look::BallStick, Labels::ElementNumber, &[], false);
    for (i, s) in spots.iter().enumerate() {
        let (col, row) = (u16::try_from(s.col).unwrap(), u16::try_from(s.row).unwrap());
        assert_eq!(pick(&spots, col, row), Some(i));
    }
    assert_eq!(pick(&spots, 0, 0), None);
    assert_eq!(pick(&[], 5, 5), None);
}

#[test]
fn every_element_has_a_colour_or_none_at_all() {
    for z in 0..=118u8 {
        assert_eq!(element_color(z, false), ratatui::style::Color::Reset);
        element_color(z, true);
    }
    assert_ne!(element_color(8, true), element_color(7, true));
    assert_ne!(
        element_color(6, true),
        element_color(element::parse("Fe").unwrap(), true)
    );
}

// ----- the side panel and the status lines -----

fn screen(a: &mut App) -> String {
    let mut terminal = Terminal::new(TestBackend::new(120, 40)).unwrap();
    terminal.draw(|s| ui::draw(s, a)).unwrap();
    let buffer = terminal.backend().buffer();
    let width = usize::from(buffer.area.width);
    buffer
        .content()
        .chunks(width)
        .map(|row| row.iter().map(|c| c.symbol()).collect::<String>() + "\n")
        .collect()
}

/// What is on the screen after some keys.
macro_rules! shows {
    ($($name:ident: $start:expr, $keys:expr => $has:expr;)*) => {$(
        #[test]
        fn $name() {
            let mut a = app($start);
            press(&mut a, $keys);
            sane(&a);
            let text = screen(&mut a);
            let has: &[&str] = &$has;
            for s in has {
                assert!(text.contains(s), "no {s:?} in\n{text}");
            }
        }
    )*};
}

const TWO_FRAMES: &str = "1\nfirst\nH 0 0 0\n1\nsecond\nH 0 0 1\n";

shows! {
    panel_formula_and_counts: WATER, "" => ["H2O", "3 atoms, 2 bonds"];
    panel_empty: "", "" => ["0 atoms, 0 bonds", "tool: choose"];
    panel_comment: WATER, "" => ["water"];
    panel_cursor: WATER, "w" => ["cursor H2"];
    panel_coordinates: WATER, "w" => ["0.9600"];
    panel_neighbours: WATER, "" => ["bonded: H2 H3"];
    panel_distance: WATER, " w " => ["A=O1 B=H2", "distance 0.9", "moves: fragment of B (m)"];
    panel_mode_cycles: WATER, " w m" => ["moves: atom B (m)"];
    panel_angle: WATER, "2G 1G 3G " => ["angle 104.47"];
    panel_dihedral: ETHANE, "3G 1G 2G 6G " => ["dihedral", "A=H3 B=C1 C=C2 D=H6"];
    panel_frames: TWO_FRAMES, "" => ["frame 1/2", "first"];
    panel_second_frame: TWO_FRAMES, ">" => ["frame 2/2", "second"];
    panel_charge: "1\ncharge=1 multiplicity=1\nH 0 0 0\n", "" => ["charge 1, multiplicity 1"];
    panel_periodic: PERIODIC, "" => ["periodic along abc", "6.000 x 6.000 x 6.000 A"];
    panel_slab: PERIODIC, ":pbc ab<CR>" => ["periodic along ab"];
    panel_cell_not_periodic: PERIODIC, ":pbc off<CR>" => ["cell (not periodic)"];
    panel_draw_tool: WATER, "i" => ["tool: draw C (+H)"];
    panel_draw_without_h: WATER, "i:fill off<CR>" => ["tool: draw C"];
    panel_draw_group: WATER, ":pal ph<CR>" => ["tool: draw Ph"];
    title_clean: WATER, "" => ["tuimoledit - test"];
    title_modified: WATER, "x" => ["[modified]"];
    status_showcmd: WATER, "2d" => ["2d"];
    status_prompt: WATER, ":cell 5" => [":cell 5"];
    status_search_prompt: WATER, "/H1" => ["/H1"];
    status_backward_prompt: WATER, "?O" => ["?O"];
    status_error: WATER, ":frobnicate<CR>" => ["unknown command"];
    status_message: WATER, ":groups<CR>" => ["sime3"];
    help_title: WATER, "<F1>" => ["help", "undo / redo"];
    help_end_is_reachable: WATER, "<F1>G" => [":rotate x 30"];
}

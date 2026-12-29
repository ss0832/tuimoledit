#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! One test for each fault found by using version 0.5.1. Those that need a
//! terminal are in `terminal.rs`.

mod common;

use common::{app, frames, press, sane, scratch, ETHANE, WATER};
use ratatui::backend::TestBackend;
use ratatui::crossterm::event::{KeyCode, KeyEvent, KeyModifiers};
use ratatui::Terminal;
use std::process::Command;
use tuimoledit::app::App;
use tuimoledit::io::{self, Format};
use tuimoledit::{edit, ui};

fn z(f: &tuimoledit::mol::Frame) -> Vec<u8> {
    f.atoms.iter().map(|a| a.z).collect()
}

fn read(text: &str, name: &str) -> Vec<tuimoledit::mol::Frame> {
    io::read(text, name).unwrap()
}

fn atoms_of(app: &App, z: u8) -> usize {
    app.frame().atoms.iter().filter(|a| a.z == z).count()
}

fn draw(app: &mut App, width: u16, height: u16) -> String {
    let mut terminal = Terminal::new(TestBackend::new(width, height)).unwrap();
    terminal.draw(|f| ui::draw(f, app)).unwrap();
    let buffer = terminal.backend().buffer();
    buffer.content().iter().map(|c| c.symbol()).collect()
}

// ----- typing -----

#[test]
fn a_paste_in_normal_mode_does_nothing() {
    let mut a = app(ETHANE);
    a.paste_text("xxxx:q!\r");
    assert_eq!(a.natoms(), 8);
    assert!(!a.quit && a.error && a.message.contains("pasted text ignored"));
}

#[test]
fn a_paste_into_the_prompt_is_one_line() {
    let mut a = app(ETHANE);
    press(&mut a, ":");
    a.paste_text("el\tN 1\n\n");
    assert_eq!(a.prompt.as_deref(), Some("el N 1"));
    press(&mut a, "<CR>");
    assert_eq!(atoms_of(&a, 7), 1);
}

#[test]
fn a_huge_paste_into_the_prompt_is_bounded() {
    let mut a = app(ETHANE);
    press(&mut a, ":");
    a.paste_text(&"y".repeat(1_000_000));
    press(&mut a, "zzz");
    assert!(a.prompt.as_ref().unwrap().len() <= 4096);
}

#[test]
fn alt_gr_characters_are_typed() {
    // Windows reports AltGr as Ctrl+Alt: "[" on a German keyboard.
    let mut a = app(ETHANE);
    press(&mut a, ":");
    let altgr = KeyModifiers::CONTROL | KeyModifiers::ALT;
    a.key(KeyEvent::new(KeyCode::Char('@'), altgr));
    assert_eq!(a.prompt.as_deref(), Some("@"));
}

#[test]
fn alt_with_a_key_is_escape_then_the_key() {
    // What a terminal sends when Esc is followed quickly by a key.
    let mut a = app(ETHANE);
    press(&mut a, "d");
    a.key(KeyEvent::new(KeyCode::Char('x'), KeyModifiers::ALT));
    assert_eq!(a.natoms(), 7);
}

#[test]
fn up_in_an_empty_history_keeps_what_was_typed() {
    let mut a = app(ETHANE);
    press(&mut a, ":el N<Up>");
    assert_eq!(a.prompt.as_deref(), Some("el N"));
}

#[test]
fn down_returns_to_what_was_typed() {
    let mut a = app(ETHANE);
    press(&mut a, ":goto 2<CR>:el<Up>");
    assert_eq!(a.prompt.as_deref(), Some("goto 2"));
    press(&mut a, "<Down>");
    assert_eq!(a.prompt.as_deref(), Some("el"));
}

// ----- editing -----

#[test]
fn an_edit_stops_playback() {
    let mut a = app(&format!("{WATER}{WATER}"));
    press(&mut a, ":play<CR>");
    assert!(a.playing);
    press(&mut a, "x");
    assert!(!a.playing);
}

#[test]
fn the_view_grows_with_the_window() {
    let mut a = app(ETHANE);
    draw(&mut a, 60, 20);
    let small = a.camera.zoom;
    draw(&mut a, 180, 60);
    assert!(a.camera.zoom > 2.0 * small, "{small} -> {}", a.camera.zoom);
    draw(&mut a, 60, 20);
    assert!((a.camera.zoom - small).abs() < 0.05 * small);
}

#[test]
fn dot_replaces_at_the_cursor_after_it_moved() {
    let mut a = app(ETHANE);
    press(&mut a, ":goto 3<CR>rme<CR>");
    // Ethane to propane; then another hydrogen, to butane.
    press(&mut a, ":goto 7<CR>.");
    sane(&a);
    assert_eq!((atoms_of(&a, 6), atoms_of(&a, 1)), (4, 10), "{}", a.message);
}

#[test]
fn replace_at_the_cursor_after_it_moved() {
    let mut a = app(ETHANE);
    press(
        &mut a,
        ":goto 3<CR>:replace me<CR>:goto 7<CR>:replace f<CR>",
    );
    assert_eq!((atoms_of(&a, 6), atoms_of(&a, 9)), (3, 1), "{}", a.message);
}

#[test]
fn replace_again_without_moving_swaps_the_new_group() {
    let mut a = app(ETHANE);
    press(&mut a, ":goto 3<CR>:replace me<CR>:replace f<CR>");
    assert_eq!((atoms_of(&a, 6), atoms_of(&a, 9)), (2, 1), "{}", a.message);
}

#[test]
fn replace_takes_chosen_atoms_over_the_cursor() {
    let mut a = app(ETHANE);
    // Choose C-C by hand, then stand on a hydrogen: the side of B goes.
    press(&mut a, ":sel 1 2<CR>:goto 3<CR>:replace f<CR>");
    assert_eq!((atoms_of(&a, 6), atoms_of(&a, 9)), (1, 1), "{}", a.message);
}

#[test]
fn a_distance_past_half_the_cell_is_said() {
    let mut a = app("2\nLattice=\"6 0 0 0 6 0 0 0 6\"\nNa 0.5 0.5 0.5\nCl 3.3 0.5 0.5\n");
    press(&mut a, ":dist 1 2 3.5<CR>");
    assert!(a.message.contains("2.500"), "{}", a.message);
    assert!(
        a.message.contains("another periodic image"),
        "{}",
        a.message
    );
}

#[test]
fn a_charge_no_file_could_give_back_is_refused() {
    for line in [
        ":charge 1001<CR>",
        ":charge -2000000000<CR>",
        ":mult 1003<CR>",
    ] {
        let mut a = app(WATER);
        press(&mut a, line);
        assert!(a.error && !a.dirty, "{line}: {}", a.message);
    }
    let mut a = app(WATER);
    press(&mut a, ":charge 1000<CR>");
    assert!(!a.error, "{}", a.message);
}

#[test]
fn a_supercell_does_not_charge_the_cell_past_the_limit() {
    let mut a = app("1\nLattice=\"6 0 0 0 6 0 0 0 6\" charge=600\nFe 0 0 0\n");
    press(&mut a, ":supercell 2 1 1<CR>");
    assert!(a.error && a.natoms() == 1, "{}", a.message);
}

// ----- reading -----

fn pdb_atom(record: &str, name: &str, res: &str, x: f64, element: &str) -> String {
    format!(
        "{record:<6}    1 {name:<4} {res:>3} A   1    {x:>8.3}{:>8.3}{:>8.3}  1.00  0.00          {element:>2}\n",
        0.0, 0.0
    )
}

fn cryst1(a: f64, group: &str) -> String {
    format!("CRYST1{a:>9.3}{a:>9.3}{a:>9.3}  90.00  90.00  90.00 {group:<11}   4\n")
}

fn two_carbons(head: &str) -> tuimoledit::mol::Frame {
    let text = head.to_string()
        + &pdb_atom("ATOM", " C1", "LIG", 1.0, "C")
        + &pdb_atom("ATOM", " C2", "LIG", 35.0, "C");
    read(&text, "a.pdb").remove(0)
}

#[test]
fn an_x_ray_pdb_entry_is_not_periodic() {
    // Its atoms are the asymmetric unit: the images across the faces that a
    // periodic reading would find are not there.
    let f = two_carbons(&cryst1(36.0, "P 21 21 21"));
    assert!(f.cell.is_some() && f.pbc == [false; 3]);
    assert!((edit::measure(&f, &[0, 1]).unwrap() - 34.0).abs() < 1e-6);
}

#[test]
fn a_p1_pdb_entry_is_periodic() {
    let f = two_carbons(&cryst1(36.0, "P 1"));
    assert_eq!(f.pbc, [true; 3]);
    assert!((edit::measure(&f, &[0, 1]).unwrap() - 2.0).abs() < 1e-6);
}

#[test]
fn pdb_keeps_the_periodic_directions() {
    for flags in ["T T F", "F F F", "F F T"] {
        let text = format!("1\nLattice=\"6 0 0 0 6 0 0 0 6\" pbc=\"{flags}\"\nC 1 1 1\n");
        let f = frames(&text);
        let written = io::write(Format::Pdb, &f, None).unwrap();
        assert_eq!(read(&written.text, "a.pdb")[0].pbc, f[0].pbc, "{flags}");
    }
}

#[test]
fn pdb_without_element_columns_has_hydrogens_not_metals() {
    for name in ["HG11", "HE21", "HD12"] {
        let f = read(&pdb_atom("ATOM", name, "VAL", 0.0, ""), "a.pdb");
        assert_eq!(z(&f[0]), [1], "{name}");
    }
}

#[test]
fn pdb_left_justified_carbon_alpha_is_no_calcium() {
    let f = read(&pdb_atom("ATOM", "CA", "ALA", 0.0, ""), "a.pdb");
    assert_eq!(z(&f[0]), [6]);
    // A calcium ion is a HETATM of its own residue.
    let f = read(&pdb_atom("HETATM", "CA", "CA", 0.0, ""), "a.pdb");
    assert_eq!(z(&f[0]), [20]);
}

#[test]
fn pdb_line_numbers_are_no_element() {
    // Files from before the element columns had line numbers there.
    let line = pdb_atom("ATOM", " CB", "ALA", 0.0, "");
    let old = format!("{}1ABC 12\n", &line[..72]);
    assert_eq!(z(&read(&old, "a.pdb")[0]), [6]);
}

const MMCIF_HEAD: &str = "data_X\n_cell.length_a 50\n_cell.length_b 60\n_cell.length_c 70\n_cell.angle_alpha 90\n_cell.angle_beta 90\n_cell.angle_gamma 90\n";

fn mmcif(head: &str, columns: &[&str], rows: &[&str]) -> String {
    let mut s = head.to_string() + "loop_\n";
    for c in columns {
        s += &format!("_atom_site.{c}\n");
    }
    for r in rows {
        s += r;
        s.push('\n');
    }
    s
}

const PLAIN: [&str; 4] = ["type_symbol", "Cartn_x", "Cartn_y", "Cartn_z"];

#[test]
fn an_x_ray_mmcif_entry_opens_and_is_not_periodic() {
    let head = MMCIF_HEAD.to_string() + "_symmetry.space_group_name_H-M 'P 21 21 21'\n";
    let f = read(&mmcif(&head, &PLAIN, &["C 1 1 1", "C 49 1 1"]), "a.cif");
    assert!(f[0].cell.is_some() && f[0].pbc == [false; 3]);
    assert_eq!(f[0].atoms.len(), 2);
}

#[test]
fn mmcif_models_are_frames() {
    let mut columns = PLAIN.to_vec();
    columns.push("pdbx_PDB_model_num");
    let rows = ["C 0 0 0 1", "O 1.2 0 0 1", "C 0 0 0 2", "O 1.3 0 0 2"];
    let f = read(&mmcif("data_nmr\n", &columns, &rows), "a.cif");
    assert_eq!(f.len(), 2);
    assert_eq!(f[1].atoms.len(), 2);
    assert!(f[1].comment.contains("model 2"), "{}", f[1].comment);
}

#[test]
fn mmcif_alternate_locations_count_once() {
    let columns = [
        "type_symbol",
        "label_atom_id",
        "label_alt_id",
        "label_seq_id",
        "Cartn_x",
        "Cartn_y",
        "Cartn_z",
    ];
    let rows = ["C CA A 1 0 0 0", "C CA B 1 0.3 0 0", "N N . 1 1.4 0 0"];
    let f = read(&mmcif("data_alt\n", &columns, &rows), "a.cif");
    assert_eq!(z(&f[0]), [6, 7]);
}

#[test]
fn mmcif_formal_charges_are_the_charge() {
    let mut columns = PLAIN.to_vec();
    columns.push("pdbx_formal_charge");
    let f = read(
        &mmcif("data_i\n", &columns, &["Na 0 0 0 1", "Mg 5 0 0 2"]),
        "a.cif",
    );
    assert_eq!(f[0].state.map(|s| s.0), Some(3));
}

#[test]
fn mmcif_placeholder_cell_is_no_cell() {
    let head = "data_em\n_cell.length_a 1\n_cell.length_b 1\n_cell.length_c 1\n_cell.angle_alpha 90\n_cell.angle_beta 90\n_cell.angle_gamma 90\n";
    let f = read(&mmcif(head, &PLAIN, &["C 0 0 0", "C 1.5 0 0"]), "a.cif");
    assert!(f[0].cell.is_none());
}

fn mol2(rows: &[(&str, &str)]) -> Vec<u8> {
    let mut s = format!(
        "@<TRIPOS>MOLECULE\nm\n{} 0\nSMALL\nUSER_CHARGES\n@<TRIPOS>ATOM\n",
        rows.len()
    );
    for (i, (name, kind)) in rows.iter().enumerate() {
        s += &format!("{} {name} {}.0 0.0 0.0 {kind} 1 LIG 0.0\n", i + 1, 3 * i);
    }
    z(&read(&s, "a.mol2")[0])
}

#[test]
fn mol2_force_field_types_are_their_elements() {
    let got = mol2(&[
        ("C1", "ca"),
        ("O1", "os"),
        ("O2", "oh"),
        ("H1", "hc"),
        ("H2", "ha"),
        ("N1", "na"),
        ("S1", "ss"),
        ("P1", "p5"),
        ("CL1", "cl"),
        ("BR1", "br"),
    ]);
    assert_eq!(got, [6, 8, 8, 1, 1, 7, 16, 15, 17, 35]);
}

#[test]
fn mol2_sybyl_types_and_ions_stay() {
    let got = mol2(&[
        ("CA1", "Ca"),
        ("NA1", "Na"),
        ("C1", "C.ar"),
        ("ZN1", "Zn"),
        ("SOD", "SOD"),
        ("CL1", "Cl-"),
    ]);
    assert_eq!(got, [20, 11, 6, 30, 11, 17]);
}

#[test]
fn mol_counts_separated_by_blanks() {
    let atom = "    0.0000    0.0000    0.0000 C   0  0\n";
    let text = format!("m\n\n\n2 1 0 0 0 0 0 0 0 0 1 V2000\n{atom}{atom}  1  2  1  0\nM  END\n");
    assert_eq!(read(&text, "a.mol")[0].atoms.len(), 2);
}

#[test]
fn gaussian_oniom_layers() {
    let text = "# oniom(hf/3-21g:uff)\n\nt\n\n0 1 0 1 0 1\nC 0.0 0.0 0.0 H\nH 1.09 0.0 0.0 L\n\n";
    assert_eq!(z(&read(text, "a.gjf")[0]), [6, 1]);
}

#[test]
fn orca_atoms_in_another_file_are_named() {
    let err = io::read("! B3LYP\n* xyzfile 0 1 mol.xyz\n", "a.inp").unwrap_err();
    assert!(err.contains("another file"), "{err}");
}

// ----- the program -----

fn program(dir: &std::path::Path, args: &[&str]) -> (bool, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_tuimoledit"))
        .args(args)
        .current_dir(dir)
        .output()
        .unwrap();
    let text = if out.status.success() {
        out.stdout
    } else {
        out.stderr
    };
    (out.status.success(), String::from_utf8_lossy(&text).into())
}

#[test]
fn a_snapshot_of_a_missing_file_is_an_error() {
    let dir = scratch("regress-missing");
    let (ok, text) = program(&dir, &["no-such.xyz", "--snapshot"]);
    assert!(!ok && text.contains("no-such.xyz"), "{text}");
}

#[test]
fn a_snapshot_size_out_of_range_says_so() {
    let dir = scratch("regress-size");
    std::fs::write(dir.join("w.xyz"), WATER).unwrap();
    let (ok, text) = program(&dir, &["--snapshot", "0x10", "w.xyz"]);
    assert!(!ok && text.contains("1000x1000"), "{text}");
}

#[test]
fn an_empty_file_is_a_new_structure_saved_in_place() {
    let dir = scratch("regress-empty");
    std::fs::write(dir.join("new.xyz"), "\n").unwrap();
    // Without a terminal it gets as far as asking for one: the file is fine.
    let (_, text) = program(&dir, &["new.xyz"]);
    assert!(text.contains("no terminal"), "{text}");
}

#[test]
fn opening_an_empty_file_starts_over() {
    let dir = scratch("regress-open-empty");
    let path = dir.join("new.xyz");
    std::fs::write(&path, "").unwrap();
    let mut a = app(WATER);
    press(&mut a, &format!(":open {}<CR>", path.display()));
    assert!(!a.error && a.natoms() == 0, "{}", a.message);
    press(&mut a, ":add C<CR>:w<CR>");
    assert!(std::fs::read_to_string(&path).unwrap().contains('C'));
}

#[test]
fn building_on_a_hydrogen_replaces_it() {
    let mut a = app(ETHANE);
    a.command("goto 6");
    a.command("add me");
    // Propane, not a hydrogen with two bonds.
    assert_eq!(a.natoms(), 11);
    assert!((0..11).all(|i| a.frame().atoms[i].z != 1 || a.graph.degree(i) == 1));
    assert_eq!(a.frame().atoms.iter().filter(|x| x.z == 6).count(), 3);
    sane(&a);
    a.command("undo");
    assert_eq!(a.natoms(), 8);
}

#[test]
fn an_element_drawn_on_a_hydrogen_takes_its_place() {
    let mut a = app(ETHANE);
    a.command("goto 3");
    a.command("add o");
    assert_eq!(a.natoms(), 9);
    let o = a.cursor;
    assert_eq!(a.frame().atoms[o].z, 8);
    // Ethanol: the O has the carbon and one H.
    assert_eq!(a.graph.degree(o), 2);
    sane(&a);
}

#[test]
fn a_bare_or_unfilled_hydrogen_is_still_built_on() {
    let mut a = app("1\n\nH 0 0 0\n");
    a.command("add f");
    assert_eq!(a.natoms(), 2);
    let mut a = app(ETHANE);
    a.command("set nofill");
    a.command("goto 6");
    a.command("add f");
    assert_eq!(a.natoms(), 9);
}

/// Atoms piled up in a cell far too small for them.
fn squashed(n: usize, side: f64) -> String {
    let mut s = format!("{n}\nLattice=\"{side} 0 0 0 {side} 0 0 0 {side}\"\n");
    let kinds = ["C", "C", "Pt", "N", "O", "H", "S", "P", "Cl"];
    for i in 0..n {
        let at = |k: f64| (i as f64 * k).fract() * side;
        let _ = std::fmt::Write::write_fmt(
            &mut s,
            format_args!(
                "{} {} {} {}\n",
                kinds[i % kinds.len()],
                at(0.754_877),
                at(0.569_840),
                at(0.352_209)
            ),
        );
    }
    s
}

#[test]
fn a_squashed_cell_does_not_stall_the_bond_search() {
    let start = std::time::Instant::now();
    for (n, side) in [(120, 4.0), (600, 3.0), (1200, 8.0)] {
        let a = app(&squashed(n, side));
        assert!(
            (0..n).all(|i| a.graph.degree(i) <= 202),
            "{n} atoms in {side}"
        );
        sane(&a);
    }
    assert!(start.elapsed().as_secs() < 30, "{:?}", start.elapsed());
}

#[test]
fn atoms_piled_up_without_a_cell_stay_bounded() {
    let text = squashed(3000, 3.0).replace("Lattice=", "was=");
    let start = std::time::Instant::now();
    let a = app(&text);
    assert!((0..3000).all(|i| a.graph.degree(i) <= 200));
    assert!(start.elapsed().as_secs() < 30, "{:?}", start.elapsed());
}

#[test]
fn a_cell_denser_than_matter_does_not_stall() {
    let mut a = app(&squashed(3000, 30.0));
    let start = std::time::Instant::now();
    a.command("cell 2");
    a.command("undo");
    a.command("redo");
    assert!(start.elapsed().as_secs() < 20, "{:?}", start.elapsed());
    sane(&a);
}

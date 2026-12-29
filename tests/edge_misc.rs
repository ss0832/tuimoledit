#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Geometry at its limits, drawing at odd sizes, the mouse, and saving and
//! opening through the editor.

mod common;

use common::{app, sane, scratch, COMPLEX, ETHANE, PERIODIC, WATER};
use ratatui::backend::TestBackend;
use ratatui::crossterm::event::{KeyModifiers, MouseButton, MouseEvent, MouseEventKind};
use ratatui::Terminal;
use tuimoledit::app::App;
use tuimoledit::{edit, ui};

fn run(app: &mut App, command: &str) {
    app.command(command);
    assert!(!app.error, ":{command}: {}", app.message);
    sane(app);
}

fn measured(app: &App) -> f64 {
    edit::measure(app.frame(), &app.selection).unwrap()
}

fn length(app: &App, a: usize, b: usize) -> f64 {
    (app.frame().atoms[a].pos - app.frame().atoms[b].pos).norm()
}

/// Every bond that was there is as long as before, apart from those named.
fn rigid(before: &App, after: &App, except: &[(usize, usize)]) {
    for b in &before.graph.bonds {
        if except.contains(&(b.i, b.j)) {
            continue;
        }
        let (old, new) = (length(before, b.i, b.j), length(after, b.i, b.j));
        assert!(
            (old - new).abs() < 1e-6,
            "bond {} {}: {old} -> {new}",
            b.i,
            b.j
        );
    }
}

#[test]
fn distance_sweep_moves_one_side_rigidly() {
    let before = app(ETHANE);
    for step in 1..=100 {
        let target = f64::from(step) * 0.1;
        let mut after = app(ETHANE);
        run(&mut after, &format!("dist 1 2 {target}"));
        assert!((measured(&after) - target).abs() < 1e-6, "{target}");
        rigid(&before, &after, &[(0, 1)]);
    }
}

#[test]
fn angle_sweep() {
    let before = app(WATER);
    let mut after = app(WATER);
    run(&mut after, "sel 2 1 3");
    for degrees in (0..=180).chain((0..=180).rev()) {
        run(&mut after, &format!("angle {degrees}"));
        assert!(
            (measured(&after) - f64::from(degrees)).abs() < 1e-5,
            "{degrees}"
        );
        rigid(&before, &after, &[]);
    }
}

#[test]
fn dihedral_sweep() {
    let before = app(ETHANE);
    let mut after = app(ETHANE);
    run(&mut after, "sel 3 1 2 6");
    for degrees in (-180..=180).step_by(3) {
        run(&mut after, &format!("dihedral {degrees}"));
        let got = measured(&after);
        let off = (got - f64::from(degrees) + 540.0).rem_euclid(360.0) - 180.0;
        assert!(off.abs() < 1e-5, "{degrees}: {got}");
        rigid(&before, &after, &[]);
    }
}

#[test]
fn linear_molecules_can_be_bent_whatever_their_direction() {
    for axis in ["1 0 0", "0 1 0", "0 0 1", "1 1 1", "-1 0 0", "0 0 -1"] {
        let v: Vec<f64> = axis.split(' ').map(|x| x.parse().unwrap()).collect();
        let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        let at = |s: f64| format!("C {} {} {}", v[0] / n * s, v[1] / n * s, v[2] / n * s);
        let mut a = app(&format!("3\n\n{}\n{}\n{}\n", at(0.0), at(-1.2), at(1.2)));
        run(&mut a, "angle 2 1 3 100");
        assert!((measured(&a) - 100.0).abs() < 1e-5, "{axis}");
    }
}

#[test]
fn coincident_atoms_never_give_nan() {
    let same = "4\n\nC 0 0 0\nC 0 0 0\nC 0 0 0\nH 1 0 0\n";
    for command in [
        "dist 1 2 1.5",
        "angle 1 2 3 90",
        "dihedral 1 2 3 4 60",
        "addh",
        "fillh all",
        "add me",
        "replace me",
        "insert",
        "excise",
        "contract",
        "ligand nh3",
    ] {
        let mut a = app(same);
        a.command(command);
        sane(&a);
    }
}

#[test]
fn distance_across_the_periodic_boundary() {
    let mut a = app(PERIODIC);
    for target in ["0.5", "0.97", "1.3", "2.0", "2.9"] {
        run(&mut a, &format!("dist 1 2 {target}"));
        assert!((measured(&a) - target.parse::<f64>().unwrap()).abs() < 1e-6);
    }
}

fn draw(app: &mut App, w: u16, h: u16) -> String {
    let mut terminal = Terminal::new(TestBackend::new(w, h)).unwrap();
    terminal.draw(|s| ui::draw(s, app)).unwrap();
    let buffer = terminal.backend().buffer();
    buffer.content().iter().map(|c| c.symbol()).collect()
}

const SIZES: &[(u16, u16)] = &[
    (1, 1),
    (2, 2),
    (3, 40),
    (40, 3),
    (5, 5),
    (12, 6),
    (69, 12),
    (70, 12),
    (80, 24),
    (400, 120),
];

#[test]
fn every_size_draws_in_every_state() {
    let many = tuimoledit::io::write_xyz(&{
        let mut a = app(PERIODIC);
        run(&mut a, "supercell 8 8 8");
        a.frames
    });
    let wide = "水素".repeat(100);
    let starts = [
        "",
        WATER,
        PERIODIC,
        COMPLEX,
        many.as_str(),
        "2\n\nC 0 0 0\nC 9e6 9e6 9e6\n",
        "3\n\nC 1 1 1\nC 1 1 1\nC 1 1 1\n",
    ];
    for start in starts {
        let mut a = app(start);
        for &(w, h) in SIZES {
            draw(&mut a, w, h);
            for command in [
                "set style=ascii labels=none",
                "set style=ball labels=element",
                "set style=stick nocolor noaxes",
            ] {
                a.command(command);
                draw(&mut a, w, h);
            }
            a.command("set color axes");
            a.prompt = Some(wide.clone());
            draw(&mut a, w, h);
            a.prompt = None;
            a.help = Some(u16::MAX);
            draw(&mut a, w, h);
            a.help = None;
        }
        sane(&a);
    }
}

#[test]
fn title_and_messages_are_cleaned_of_control_characters() {
    let mut a = app("1\ncomment\u{1b}[31m\u{7}\nH 0 0 0\n");
    let text = draw(&mut a, 100, 24);
    assert!(!text.contains('\u{1b}') && !text.contains('\u{7}'));
    a.command("open \u{1b}[2J");
    let text = draw(&mut a, 100, 24);
    assert!(!text.contains('\u{1b}'));
}

fn mouse(app: &mut App, kind: MouseEventKind, column: u16, row: u16, modifiers: KeyModifiers) {
    app.mouse(MouseEvent {
        kind,
        column,
        row,
        modifiers,
    });
    sane(app);
}

#[test]
fn the_mouse_anywhere_in_every_state() {
    use MouseButton::{Left, Middle, Right};
    use MouseEventKind::{Down, Drag, Moved, ScrollDown, ScrollUp, Up};
    for start in ["", WATER, ETHANE] {
        for tool in ["choose", "draw"] {
            let mut a = app(start);
            draw(&mut a, 80, 24);
            a.command(tool);
            for (x, y) in [
                (0, 0),
                (1, 1),
                (25, 10),
                (26, 11),
                (52, 20),
                (79, 23),
                (u16::MAX, u16::MAX),
            ] {
                for button in [Left, Right, Middle] {
                    for modifiers in [
                        KeyModifiers::NONE,
                        KeyModifiers::SHIFT,
                        KeyModifiers::CONTROL,
                    ] {
                        mouse(&mut a, Down(button), x, y, modifiers);
                        mouse(&mut a, Up(button), x, y, modifiers);
                        mouse(&mut a, Down(button), x, y, modifiers);
                        mouse(
                            &mut a,
                            Drag(button),
                            x.saturating_add(9),
                            y.saturating_add(3),
                            modifiers,
                        );
                        mouse(&mut a, Drag(button), 0, 0, modifiers);
                        mouse(&mut a, Up(button), 0, 0, modifiers);
                        draw(&mut a, 80, 24);
                    }
                }
                mouse(&mut a, ScrollUp, x, y, KeyModifiers::NONE);
                mouse(&mut a, ScrollDown, x, y, KeyModifiers::NONE);
                mouse(&mut a, Moved, x, y, KeyModifiers::NONE);
            }
        }
    }
}

fn path(dir: &std::path::Path, name: &str) -> String {
    dir.join(name).to_string_lossy().into_owned()
}

#[test]
fn save_and_open_in_every_format() {
    let dir = scratch("formats");
    let names = [
        "a.xyz",
        "a.extxyz",
        "a.mol",
        "a.sdf",
        "a.mol2",
        "a.pdb",
        "a.cif",
        "a.vasp",
        "POSCAR",
        "CONTCAR",
        "a.gjf",
        "a.com",
        "a.inp",
        "A.XYZ",
        "a.MOL",
        "no_extension",
    ];
    for name in names {
        let mut a = app(PERIODIC);
        let file = path(&dir, name);
        run(&mut a, "goto 1");
        run(&mut a, "element F");
        assert!(a.dirty);
        run(&mut a, &format!("w {file}"));
        assert!(!a.dirty, "{name}");
        run(&mut a, &format!("open {file}"));
        assert_eq!(a.natoms(), 4, "{name}");
        assert!(a.frame().atoms.iter().any(|x| x.z == 9), "{name}");
    }
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn input_settings_survive_open_and_save() {
    let dir = scratch("template");
    let file = path(&dir, "in.gjf");
    let out = path(&dir, "out.gjf");
    std::fs::write(&file, "%nprocshared=4\n# pbe1pbe/def2tzvp opt\n\ntitle\n\n0 1\nO 0 0 0\nH 0.76 0.59 0\nH -0.76 0.59 0\n\nO 0\n6-31g\n****\n\n").unwrap();
    let mut a = app(ETHANE);
    run(&mut a, &format!("open {file}"));
    run(&mut a, "goto 1");
    run(&mut a, "element S");
    run(&mut a, &format!("w {out}"));
    let text = std::fs::read_to_string(&out).unwrap();
    for keep in ["%nprocshared=4", "# pbe1pbe/def2tzvp opt", "6-31g", "****"] {
        assert!(text.contains(keep), "{keep}: {text}");
    }
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn overwriting_and_quitting() {
    let dir = scratch("overwrite");
    let file = path(&dir, "x.xyz");
    std::fs::write(&file, "keep me").unwrap();

    let mut a = app(WATER);
    a.command(&format!("w {file}"));
    assert!(a.error, "{}", a.message);
    assert_eq!(std::fs::read_to_string(&file).unwrap(), "keep me");
    run(&mut a, &format!("w! {file}"));
    // Our own file may be written again. As in vi, `:w FILE` does not change
    // where a bare `:w` goes; -o does.
    a.set_output(file.clone().into());
    run(&mut a, "delete 1");
    run(&mut a, &format!("w {file}"));
    run(&mut a, "delete 1");
    run(&mut a, "wq");
    assert!(a.quit && !a.dirty);
    let saved = std::fs::read_to_string(&file).unwrap();
    assert!(saved.starts_with("1\n"), "{saved:?}");

    let other = path(&dir, "y.xyz");
    let mut a = app(WATER);
    run(&mut a, &format!("x {other}"));
    assert!(a.quit && std::path::Path::new(&other).exists());
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn a_failed_save_loses_nothing() {
    let dir = scratch("failed");
    let mut a = app(WATER);
    run(&mut a, "delete 1");
    for target in [
        dir.to_string_lossy().into_owned(),
        path(&dir, "no/such/dir.xyz"),
    ] {
        a.command(&format!("wq! {target}"));
        assert!(a.error, "{target}: {}", a.message);
        assert!(a.dirty && !a.quit);
    }
    let left: Vec<_> = std::fs::read_dir(&dir).unwrap().collect();
    assert!(left.is_empty(), "temporary files left: {left:?}");
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn trajectories_save_whole_or_one_frame() {
    let dir = scratch("trajectory");
    let all = path(&dir, "all.xyz");
    let one = path(&dir, "one.mol");
    let mut a = app("1\n\nH 0 0 0\n1\n\nH 0 0 1\n1\n\nH 0 0 2\n");
    a.command(&format!("w {}", path(&dir, "all.mol")));
    assert!(a.error && a.message.contains("wframe"), "{}", a.message);
    // A later success is not reported as the earlier failure.
    run(&mut a, "frame 2");
    run(&mut a, "element C");
    run(&mut a, &format!("wframe {one}"));
    assert!(a.dirty, "one frame of three is not everything");
    run(&mut a, &format!("w {all}"));
    assert!(!a.dirty);
    assert_eq!(
        tuimoledit::io::read(&std::fs::read_to_string(&all).unwrap(), &all)
            .unwrap()
            .len(),
        3
    );
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn open_refuses_to_drop_changes_and_bad_files() {
    let dir = scratch("refuse");
    let file = path(&dir, "ok.xyz");
    std::fs::write(&file, ETHANE).unwrap();
    let mut a = app(WATER);
    run(&mut a, "delete 1");
    a.command(&format!("open {file}"));
    assert!(a.error && a.natoms() == 2);
    run(&mut a, &format!("open! {file}"));
    assert_eq!(a.natoms(), 8);

    for (name, bytes) in [
        ("bad.xyz", &b"nonsense"[..]),
        ("nul.xyz", &b"1\n\nH 0 0 \0\n"[..]),
        ("odd.xyz", &[0xff, 0xfe, 0x31][..]),
    ] {
        let bad = path(&dir, name);
        std::fs::write(&bad, bytes).unwrap();
        a.command(&format!("open {bad}"));
        assert!(a.error, "{name}: {}", a.message);
        assert_eq!(a.natoms(), 8, "{name}");
    }
    a.command(&format!("open {}", dir.display()));
    assert!(a.error);
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn file_names_with_spaces_and_wide_characters() {
    let dir = scratch("names");
    for name in ["my molecule.xyz", "水 分子.xyz", "a  b.mol"] {
        let file = path(&dir, name);
        let mut a = app(WATER);
        run(&mut a, &format!("w {file}"));
        assert!(std::path::Path::new(&file).exists(), "{name}");
        run(&mut a, &format!("open {file}"));
        assert_eq!(a.natoms(), 3);
    }
    std::fs::remove_dir_all(dir).unwrap();
}

/// An edit by the mouse between a count and `.` used to make `.` record
/// itself and then recurse until the stack ran out.
#[test]
fn dot_after_a_mouse_edit_in_the_middle_of_a_count() {
    let mut a = app("");
    draw(&mut a, 80, 24);
    a.command("draw");
    common::press(&mut a, "3");
    mouse(
        &mut a,
        MouseEventKind::Down(MouseButton::Left),
        20,
        8,
        KeyModifiers::NONE,
    );
    mouse(
        &mut a,
        MouseEventKind::Up(MouseButton::Left),
        20,
        8,
        KeyModifiers::NONE,
    );
    assert!(a.natoms() > 0);
    common::press(&mut a, "...");
    sane(&a);
}

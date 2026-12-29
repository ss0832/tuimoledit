#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! What the mouse does on the drawn screen, and playing a trajectory.

mod common;

use std::thread::sleep;
use std::time::Duration;

use common::{app, press, sane, WATER};
use ratatui::backend::TestBackend;
use ratatui::crossterm::event::{KeyModifiers, MouseButton, MouseEvent, MouseEventKind};
use ratatui::Terminal;
use tuimoledit::app::App;
use tuimoledit::geom::Mat3;
use tuimoledit::ui;

use MouseButton::{Left, Middle, Right};
use MouseEventKind::{Down, Drag, ScrollDown, ScrollUp, Up};

/// Three atoms far apart in the screen plane.
const SPREAD: &str = "3\n\nC 0 0 0\nN 4 0 0\nO 0 3 0\n";

fn draw_at(app: &mut App, w: u16, h: u16) {
    let mut terminal = Terminal::new(TestBackend::new(w, h)).unwrap();
    terminal.draw(|s| ui::draw(s, app)).unwrap();
}

/// The structure on a screen of 100 x 30, drawn once.
fn screen(text: &str) -> App {
    let mut a = app(text);
    draw_at(&mut a, 100, 30);
    a
}

fn mouse(app: &mut App, kind: MouseEventKind, at: (u16, u16), modifiers: KeyModifiers) {
    app.mouse(MouseEvent {
        kind,
        column: at.0,
        row: at.1,
        modifiers,
    });
    sane(app);
}

fn click(app: &mut App, button: MouseButton, at: (u16, u16)) {
    mouse(app, Down(button), at, KeyModifiers::NONE);
    mouse(app, Up(button), at, KeyModifiers::NONE);
}

fn drag(app: &mut App, button: MouseButton, from: (u16, u16), to: (u16, u16), m: KeyModifiers) {
    mouse(app, Down(button), from, m);
    mouse(app, Drag(button), to, m);
    mouse(app, Up(button), to, m);
}

/// Where the label of atom `i` is on the screen.
fn on(app: &App, i: usize) -> (u16, u16) {
    let s = &app.spots[i];
    (app.area.x + s.col as u16, app.area.y + s.row as u16)
}

/// A place of the canvas with no atom near it.
fn empty(app: &App) -> (u16, u16) {
    (app.area.x + 1, app.area.y + 1)
}

#[test]
fn a_click_chooses_the_atom_under_the_pointer() {
    let mut a = screen(SPREAD);
    let at = on(&a, 2);
    click(&mut a, Left, at);
    assert_eq!(a.selection, [2]);
    assert_eq!(a.cursor, 2);
}

#[test]
fn a_second_click_lets_the_atom_go() {
    let mut a = screen(SPREAD);
    let at = on(&a, 1);
    click(&mut a, Left, at);
    click(&mut a, Left, at);
    assert!(a.selection.is_empty());
    assert_eq!(a.cursor, 1);
}

#[test]
fn clicks_choose_in_the_order_made() {
    let mut a = screen(SPREAD);
    for i in [2, 0, 1] {
        let at = on(&a, i);
        click(&mut a, Left, at);
    }
    assert_eq!(a.selection, [2, 0, 1]);
}

#[test]
fn a_click_on_nothing_keeps_the_choice() {
    let mut a = screen(SPREAD);
    let at = on(&a, 1);
    click(&mut a, Left, at);
    let nothing = empty(&a);
    click(&mut a, Left, nothing);
    assert_eq!((a.selection.clone(), a.cursor), (vec![1], 1));
    assert!(!a.dirty);
}

#[test]
fn a_right_click_chooses_nothing() {
    let mut a = screen(SPREAD);
    let at = on(&a, 1);
    click(&mut a, Right, at);
    assert!(a.selection.is_empty());
}

#[test]
fn a_release_without_a_press_does_nothing() {
    let mut a = screen(SPREAD);
    let at = on(&a, 1);
    mouse(&mut a, Up(Left), at, KeyModifiers::NONE);
    assert!(a.selection.is_empty());
}

#[test]
fn a_press_beside_the_canvas_is_no_click_on_an_atom() {
    let mut a = screen(SPREAD);
    click(&mut a, Left, (99, 29));
    click(&mut a, Left, (0, 0));
    assert!(a.selection.is_empty() && a.camera.rot.0 == Mat3::IDENTITY.0);
}

#[test]
fn dragging_with_the_left_button_turns_the_view() {
    let mut a = screen(SPREAD);
    let zoom = a.camera.zoom;
    let from = empty(&a);
    drag(
        &mut a,
        Left,
        from,
        (from.0 + 10, from.1),
        KeyModifiers::NONE,
    );
    assert!(a.camera.rot.0 != Mat3::IDENTITY.0);
    assert_eq!(a.camera.pan, (0.0, 0.0));
    assert_eq!(a.camera.zoom, zoom);
}

#[test]
fn a_horizontal_drag_turns_about_the_upright_axis() {
    let mut a = screen(SPREAD);
    let from = empty(&a);
    drag(
        &mut a,
        Left,
        from,
        (from.0 + 10, from.1),
        KeyModifiers::NONE,
    );
    let y = a.camera.rot.apply(tuimoledit::geom::v3(0.0, 1.0, 0.0));
    assert!((y.y - 1.0).abs() < 1e-9, "{y:?}");
}

#[test]
fn a_vertical_drag_turns_about_the_level_axis() {
    let mut a = screen(SPREAD);
    let from = empty(&a);
    drag(&mut a, Left, from, (from.0, from.1 + 5), KeyModifiers::NONE);
    let x = a.camera.rot.apply(tuimoledit::geom::v3(1.0, 0.0, 0.0));
    assert!((x.x - 1.0).abs() < 1e-9, "{x:?}");
    assert!(a.camera.rot.0 != Mat3::IDENTITY.0);
}

#[test]
fn dragging_with_the_right_button_moves_the_picture() {
    let mut a = screen(SPREAD);
    let from = (30, 10);
    drag(&mut a, Right, from, (35, 12), KeyModifiers::NONE);
    assert_eq!(a.camera.pan, (10.0, 8.0));
    assert!(a.camera.rot.0 == Mat3::IDENTITY.0);
}

#[test]
fn dragging_with_the_middle_button_moves_the_picture() {
    let mut a = screen(SPREAD);
    drag(&mut a, Middle, (30, 10), (28, 10), KeyModifiers::NONE);
    assert_eq!(a.camera.pan, (-4.0, 0.0));
}

#[test]
fn dragging_with_shift_moves_the_picture() {
    let mut a = screen(SPREAD);
    drag(&mut a, Left, (30, 10), (30, 9), KeyModifiers::SHIFT);
    assert_eq!(a.camera.pan, (0.0, -4.0));
    assert!(a.camera.rot.0 == Mat3::IDENTITY.0);
}

#[test]
fn a_drag_that_ends_on_an_atom_does_not_choose_it() {
    let mut a = screen(SPREAD);
    let to = on(&a, 1);
    let from = empty(&a);
    drag(&mut a, Right, from, to, KeyModifiers::NONE);
    let to = on(&a, 1);
    drag(&mut a, Left, from, to, KeyModifiers::NONE);
    assert!(a.selection.is_empty());
}

#[test]
fn a_drag_without_a_press_does_nothing() {
    let mut a = screen(SPREAD);
    mouse(&mut a, Drag(Left), (30, 10), KeyModifiers::NONE);
    assert!(a.camera.rot.0 == Mat3::IDENTITY.0 && a.camera.pan == (0.0, 0.0));
}

#[test]
fn the_wheel_zooms_in_and_out() {
    let mut a = screen(SPREAD);
    let zoom = a.camera.zoom;
    mouse(&mut a, ScrollUp, (30, 10), KeyModifiers::NONE);
    assert!((a.camera.zoom / zoom - 1.1).abs() < 1e-9);
    mouse(&mut a, ScrollDown, (30, 10), KeyModifiers::NONE);
    assert!((a.camera.zoom / zoom - 1.0).abs() < 1e-9);
}

#[test]
fn the_wheel_stops_at_the_zoom_limits() {
    let mut a = screen(SPREAD);
    for _ in 0..200 {
        mouse(&mut a, ScrollUp, (30, 10), KeyModifiers::NONE);
    }
    assert_eq!(a.camera.zoom, 200.0);
    for _ in 0..200 {
        mouse(&mut a, ScrollDown, (30, 10), KeyModifiers::NONE);
    }
    assert_eq!(a.camera.zoom, 0.05);
}

#[test]
fn zooming_survives_the_next_drawing() {
    let mut a = screen(SPREAD);
    mouse(&mut a, ScrollUp, (30, 10), KeyModifiers::NONE);
    let zoom = a.camera.zoom;
    draw_at(&mut a, 100, 30);
    assert_eq!(a.camera.zoom, zoom);
}

#[test]
fn fit_takes_the_zoom_back() {
    let mut a = screen(SPREAD);
    let zoom = a.camera.zoom;
    mouse(&mut a, ScrollUp, (30, 10), KeyModifiers::NONE);
    press(&mut a, "f");
    draw_at(&mut a, 100, 30);
    assert!((a.camera.zoom - zoom).abs() < 1e-9);
}

#[test]
fn a_larger_window_shows_the_same_part_larger() {
    let mut a = screen(SPREAD);
    let before: Vec<(f64, f64)> = (0..3)
        .map(|i| {
            let (x, y) = on(&a, i);
            (
                f64::from(x - a.area.x) / f64::from(a.area.width),
                f64::from(y - a.area.y) / f64::from(a.area.height),
            )
        })
        .collect();
    draw_at(&mut a, 170, 56);
    for (i, (x, y)) in before.into_iter().enumerate() {
        let at = on(&a, i);
        let now = (
            f64::from(at.0 - a.area.x) / f64::from(a.area.width),
            f64::from(at.1 - a.area.y) / f64::from(a.area.height),
        );
        assert!(
            (now.0 - x).abs() < 0.2 && (now.1 - y).abs() < 0.2,
            "atom {i}: {now:?} was {x} {y}"
        );
    }
}

#[test]
fn the_mouse_is_ignored_while_the_help_is_open() {
    let mut a = screen(SPREAD);
    let at = on(&a, 1);
    a.command("help");
    let zoom = a.camera.zoom;
    click(&mut a, Left, at);
    mouse(&mut a, ScrollUp, at, KeyModifiers::NONE);
    assert!(a.selection.is_empty() && a.camera.zoom == zoom);
}

#[test]
fn the_mouse_is_ignored_while_a_command_is_typed() {
    let mut a = screen(SPREAD);
    let at = on(&a, 1);
    press(&mut a, ":sel");
    let zoom = a.camera.zoom;
    click(&mut a, Left, at);
    mouse(&mut a, ScrollDown, at, KeyModifiers::NONE);
    assert!(a.selection.is_empty() && a.camera.zoom == zoom);
    assert_eq!(a.prompt.as_deref(), Some("sel"));
}

#[test]
fn a_click_disarms_the_quit_warning() {
    let mut a = screen(SPREAD);
    a.command("el F");
    press(&mut a, "q");
    let at = on(&a, 1);
    click(&mut a, Left, at);
    press(&mut a, "q");
    assert!(!a.quit);
}

#[test]
fn with_the_draw_tool_a_click_on_an_atom_chooses_it_alone() {
    let mut a = screen(SPREAD);
    a.command("sel 1 2");
    a.command("draw");
    let at = on(&a, 2);
    click(&mut a, Left, at);
    assert_eq!(a.selection, [2]);
    click(&mut a, Left, at);
    assert_eq!(a.selection, [2], "a second click does not let it go");
    assert_eq!(a.natoms(), 3);
}

#[test]
fn a_bond_is_drawn_toward_the_click() {
    let mut a = screen("1\n\nC 0 0 0\n");
    a.command("set nofill");
    a.command("sel 1");
    a.command("draw");
    // Right of the atom, then above it on a new drawing.
    let (x, y) = on(&a, 0);
    click(&mut a, Left, (x + 12, y));
    let new = a.frame().atoms[1].pos;
    assert!(new.x > 1.0 && new.y.abs() < 0.4, "{new:?}");
    assert!((new.norm() - 1.52).abs() < 0.1, "{new:?}");
}

#[test]
fn a_click_above_the_atom_puts_the_new_one_above() {
    let mut a = screen("1\n\nC 0 0 0\n");
    a.command("set nofill");
    a.command("sel 1");
    a.command("draw");
    let (x, y) = on(&a, 0);
    click(&mut a, Left, (x, y - 8));
    let new = a.frame().atoms[1].pos;
    assert!(new.y > 1.0 && new.x.abs() < 0.4, "{new:?}");
}

#[test]
fn with_nothing_chosen_a_click_places_a_free_atom_there() {
    let mut a = screen(SPREAD);
    a.command("set nofill");
    a.command("pal ne");
    let at = (a.area.x + 5, a.area.y + 20);
    click(&mut a, Left, at);
    assert_eq!(a.natoms(), 4);
    assert_eq!(a.selection, [3]);
    draw_at(&mut a, 100, 30);
    let (x, y) = on(&a, 3);
    assert!(
        x.abs_diff(at.0) <= 2 && y.abs_diff(at.1) <= 1,
        "{x} {y} for {at:?}"
    );
}

#[test]
fn a_right_click_places_nothing() {
    let mut a = screen(SPREAD);
    a.command("draw");
    let at = empty(&a);
    click(&mut a, Right, at);
    assert_eq!(a.natoms(), 3);
}

#[test]
fn a_click_on_an_empty_screen_starts_a_structure() {
    let mut a = screen("");
    a.command("draw");
    let at = (a.area.x + 20, a.area.y + 10);
    click(&mut a, Left, at);
    assert_eq!(a.frame().atoms.iter().filter(|x| x.z == 6).count(), 1);
    assert_eq!(a.natoms(), 5, "methane");
}

// ----- playing a trajectory -----

const THREE: &str = "1\na\nH 0 0 0\n1\nb\nH 1 0 0\n1\nc\nH 2 0 0\n";

/// Wait for the next frame to be due and take it.
fn next(a: &mut App) -> usize {
    sleep(Duration::from_millis(25));
    assert!(a.tick());
    a.current
}

fn playing(commands: &[&str]) -> App {
    let mut a = app(THREE);
    for c in ["fps 60", "play"].iter().chain(commands) {
        a.command(c);
    }
    assert!(a.playing);
    a
}

#[test]
fn playing_goes_round_the_frames() {
    let mut a = playing(&[]);
    let seen: Vec<usize> = (0..4).map(|_| next(&mut a)).collect();
    assert_eq!(seen, [1, 2, 0, 1]);
}

#[test]
fn playing_back_and_forth_turns_at_both_ends() {
    let mut a = playing(&["set bounce"]);
    let seen: Vec<usize> = (0..6).map(|_| next(&mut a)).collect();
    assert_eq!(seen, [1, 2, 1, 0, 1, 2]);
}

#[test]
fn no_frame_is_due_before_its_time() {
    let mut a = app(THREE);
    a.command("fps 0.5");
    a.command("play");
    assert!(!a.tick());
    assert_eq!(a.current, 0);
}

#[test]
fn nothing_moves_when_not_playing() {
    let mut a = app(THREE);
    a.command("fps 60");
    sleep(Duration::from_millis(25));
    assert!(!a.tick());
    assert_eq!(a.current, 0);
}

#[test]
fn stop_ends_the_playing() {
    let mut a = app(THREE);
    a.command("play");
    a.command("stop");
    assert!(!a.playing);
}

#[test]
fn escape_ends_the_playing() {
    let mut a = app(THREE);
    a.command("play");
    press(&mut a, "<Esc>");
    assert!(!a.playing);
}

#[test]
fn the_frame_time_follows_the_speed() {
    let mut a = app(THREE);
    a.command("set fps=4");
    assert_eq!(a.frame_time(), Duration::from_millis(250));
}

#[test]
fn choosing_a_frame_shows_its_atoms() {
    let mut a = app(THREE);
    a.command("frame 3");
    assert_eq!(a.frame().comment, "c");
    assert_eq!(a.frame().atoms[0].pos.x, 2.0);
}

#[test]
fn a_shorter_frame_drops_a_choice_that_does_not_fit() {
    let mut a = app(&format!("{WATER}1\n\nH 0 0 0\n"));
    a.command("sel 1 3");
    a.command("frame 2");
    assert!(a.selection.is_empty());
    assert_eq!(a.cursor, 0);
}

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Bounded exhaustive verification: every input up to a length, or every
//! member of a finite set, not a sample. Within the stated bound a property
//! checked here holds without exception; beyond it nothing is claimed.
//! `cargo test --release` uses the full bounds.

mod common;

use common::sane;
use ratatui::crossterm::event::{
    KeyCode, KeyEvent, KeyModifiers, MouseButton, MouseEvent, MouseEventKind,
};
use ratatui::{backend::TestBackend, Terminal};
use tuimoledit::app::{parse_atoms, App};
use tuimoledit::geom::v3;
use tuimoledit::mol::{Atom, Frame, Graph};
use tuimoledit::vi::{common_prefix, complete, search, split_range};
use tuimoledit::{element, ligand, ui};

const fn bound(release: usize, debug: usize) -> usize {
    if cfg!(debug_assertions) {
        debug
    } else {
        release
    }
}

/// Call `f` with every string of up to `len` of the characters.
fn every_string(alphabet: &[char], len: usize, f: &mut dyn FnMut(&str)) {
    fn go(alphabet: &[char], left: usize, s: &mut String, f: &mut dyn FnMut(&str)) {
        f(s);
        if left == 0 {
            return;
        }
        for &c in alphabet {
            s.push(c);
            go(alphabet, left - 1, s, f);
            s.pop();
        }
    }
    go(alphabet, len, &mut String::new(), f);
}

fn chars(s: &str) -> Vec<char> {
    s.chars().collect()
}

/// No panic, and an accepted range lies inside the structure.
#[test]
fn every_short_range() {
    let alphabet = chars("0139.$%+-, d");
    every_string(&alphabet, bound(6, 4), &mut |line| {
        for (cursor, n) in [(0, 0), (0, 1), (2, 3), (9, 10)] {
            if let Ok((Some((lo, hi)), rest)) = split_range(line, cursor, n) {
                assert!(lo <= hi && hi < n, "{line:?} {cursor} {n}: {lo} {hi}");
                assert!(line.ends_with(rest), "{line:?}");
            }
        }
    });
}

/// No panic; accepted atoms exist and none is listed twice.
#[test]
fn every_short_atom_list() {
    let alphabet = chars("0123459,- ax");
    every_string(&alphabet, bound(6, 4), &mut |text| {
        for n in [0, 1, 5, 12] {
            if let Ok(atoms) = parse_atoms(&[text], n) {
                let mut seen = vec![false; n];
                for i in atoms {
                    assert!(
                        i < n && !std::mem::replace(&mut seen[i], true),
                        "{text:?} {n}"
                    );
                }
            }
        }
    });
}

#[test]
fn every_short_search_pattern_and_completion() {
    let atoms: Vec<Atom> = [6, 17, 1, 8]
        .iter()
        .map(|&z| Atom {
            z,
            pos: v3(0.0, 0.0, 0.0),
        })
        .collect();
    let alphabet = chars("Cclh1204 %!é水.=");
    every_string(&alphabet, bound(5, 3), &mut |text| {
        if let Ok(hits) = search(&atoms, text) {
            assert!(hits.iter().all(|&i| i < atoms.len()), "{text:?}");
        }
        // Completion may only be asked to start at a character boundary.
        for line in [
            text.to_string(),
            format!("set {text}"),
            format!("el {text}"),
        ] {
            let (start, words) = complete(&line);
            assert!(line.is_char_boundary(start), "{line:?}");
            let shared = common_prefix(&words);
            assert!(words.iter().all(|w| w.starts_with(shared)));
        }
    });
}

/// Every pair of elements, at distances on both sides of the limit: bonds are
/// symmetric, the order is one of four, and dummies never bond.
#[test]
fn every_pair_of_elements() {
    for a in 0..=118u8 {
        for b in 0..=118u8 {
            let sum = element::covalent_radius(a) + element::covalent_radius(b);
            for k in [0.5, 0.8, 0.9, 0.93, 1.0, 1.19, 1.21, 2.0] {
                let d = (sum * k).max(0.2);
                let atoms = [
                    Atom {
                        z: a,
                        pos: v3(0.0, 0.0, 0.0),
                    },
                    Atom {
                        z: b,
                        pos: v3(d, 0.0, 0.0),
                    },
                ];
                let g = Graph::perceive(&atoms);
                let limit = match (a.min(b), a.max(b)) {
                    // O2F2 and F2 have longer bonds than their radii say.
                    (8, 9) => 1.65,
                    (9, 9) => 1.55,
                    _ => 1.2 * sum,
                };
                let bonded = a != 0 && b != 0 && d < limit;
                assert_eq!(g.bonds.len(), usize::from(bonded), "{a} {b} {d}");
                let back = Graph::perceive(&[atoms[1], atoms[0]]);
                for (x, y) in g.bonds.iter().zip(&back.bonds) {
                    assert_eq!(x.order, y.order, "{a} {b} {d}");
                    assert!([1.0, 1.5, 2.0, 3.0].contains(&x.order));
                }
            }
        }
    }
}

/// Every combination of chelates and single donors that fits an octahedron or
/// a square can be built.
#[test]
fn every_combination_of_chelates_and_donors() {
    let chelates = ["en", "bpy", "acac", "ox"];
    let singles = ["cl", "nh3"];
    let mut tried = 0;
    for (shape, sites) in [("octahedral", 6), ("square", 4)] {
        for two in 0..=sites / 2 {
            for one in 0..=sites - 2 * two {
                if two + one == 0 {
                    continue;
                }
                for chelate in chelates {
                    for single in singles {
                        let mut names = vec![single; one];
                        names.extend(vec![chelate; two]);
                        let frame = Frame {
                            atoms: vec![Atom {
                                z: 27,
                                pos: v3(0.0, 0.0, 0.0),
                            }],
                            ..Frame::default()
                        };
                        let mut app = App::new(vec![frame], None, "t");
                        let line = format!("ligand geom={shape} {}", names.join(" "));
                        app.command(&line);
                        assert!(!app.error, "{line}: {}", app.message);
                        assert_eq!(app.graph.degree(0), one + 2 * two, "{line}");
                        tried += 1;
                    }
                }
            }
        }
    }
    assert_eq!(tried, 8 * (15 + 8));
    for name in ligand::GEOMETRIES {
        assert!(ligand::sites(name).is_some());
    }
}

#[derive(Clone, Copy)]
enum Input {
    Key(KeyCode),
    Click(u16, u16),
}

/// Every sequence of up to four keys and clicks from the whole alphabet, and
/// of up to six from the keys that edit, repeat and count: no panic, no
/// endless recursion, and the editor stays consistent.
#[test]
fn every_short_sequence_of_keys_and_clicks() {
    let mut alphabet: Vec<Input> = "0123gdcyuxpXD.wbG$)(ivmaAers[]{}: /n*<>PB?q"
        .chars()
        .map(|c| Input::Key(KeyCode::Char(c)))
        .collect();
    alphabet.extend(
        [
            KeyCode::Enter,
            KeyCode::Esc,
            KeyCode::Tab,
            KeyCode::Backspace,
            KeyCode::Delete,
        ]
        .map(Input::Key),
    );
    alphabet.extend([Input::Click(20, 8), Input::Click(1, 1)]);

    let mut editing: Vec<Input> = "i3.xupd"
        .chars()
        .map(|c| Input::Key(KeyCode::Char(c)))
        .collect();
    editing.extend([KeyCode::Enter, KeyCode::Esc].map(Input::Key));
    editing.push(Input::Click(20, 8));

    // Keys may spell `:w`: keep whatever gets written out of the source tree.
    let dir = common::scratch("exhaustive");
    std::env::set_current_dir(&dir).unwrap();

    let mut frames = common::frames(common::WATER);
    frames.push(frames[0].clone());
    let graph = Graph::of(&frames[0]);
    let mut terminal = Terminal::new(TestBackend::new(60, 16)).unwrap();
    let mut blank = App::new(frames.clone(), None, "t");
    terminal.draw(|s| ui::draw(s, &mut blank)).unwrap();
    let area = blank.area;

    for (alphabet, len) in [(&alphabet, bound(4, 2)), (&editing, bound(6, 3))] {
        let n = alphabet.len();
        for length in 1..=len {
            for mut code in 0..n.pow(length as u32) {
                let mut app = App::new(frames.clone(), None, "t");
                app.area = area;
                app.graph = graph.clone();
                for _ in 0..length {
                    match alphabet[code % n] {
                        Input::Key(k) => app.key(KeyEvent::new(k, KeyModifiers::NONE)),
                        Input::Click(column, row) => {
                            for kind in [
                                MouseEventKind::Down(MouseButton::Left),
                                MouseEventKind::Up(MouseButton::Left),
                            ] {
                                app.mouse(MouseEvent {
                                    kind,
                                    column,
                                    row,
                                    modifiers: KeyModifiers::NONE,
                                });
                            }
                        }
                    }
                    code /= n;
                }
                sane(&app);
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

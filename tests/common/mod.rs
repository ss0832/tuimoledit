// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Shared helpers of the edge-case tests.
#![allow(dead_code, clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use ratatui::crossterm::event::{KeyCode, KeyEvent, KeyModifiers};
use tuimoledit::app::App;
use tuimoledit::geom::v3;
use tuimoledit::mol::{Atom, Frame};

pub const WATER: &str = "3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n";
pub const ETHANE: &str = "8\nethane\nC 0 0 0\nC 1.53 0 0\nH -0.36 1.03 0\nH -0.36 -0.51 0.89\nH -0.36 -0.51 -0.89\nH 1.89 -1.03 0\nH 1.89 0.51 0.89\nH 1.89 0.51 -0.89\n";
/// Two hydrogen molecules in a periodic box, the first one across the boundary.
pub const PERIODIC: &str =
    "4\nLattice=\"6 0 0 0 6 0 0 0 6\"\nH 5.7 1 1\nH 0.4 1 1\nH 3 3 3\nH 3.74 3 3\n";
/// Ferrocyanide-like octahedron: Fe and six chlorides.
pub const COMPLEX: &str = "7\ncomplex\nFe 0 0 0\nCl 2.3 0 0\nCl -2.3 0 0\nCl 0 2.3 0\nCl 0 -2.3 0\nCl 0 0 2.3\nCl 0 0 -2.3\n";

pub fn frames(text: &str) -> Vec<Frame> {
    tuimoledit::io::read(text, "a.xyz").unwrap()
}

pub fn app(text: &str) -> App {
    let frames = if text.is_empty() {
        Vec::new()
    } else {
        frames(text)
    };
    App::new(frames, None, "test")
}

pub fn atom(z: u8, x: f64, y: f64, zz: f64) -> Atom {
    Atom {
        z,
        pos: v3(x, y, zz),
    }
}

/// Keys written as in vim: `<Esc>`, `<CR>`, `<Tab>`, `<BS>`, `<C-r>`, ...
pub fn press(app: &mut App, keys: &str) {
    let mut chars = keys.chars().peekable();
    while let Some(c) = chars.next() {
        let mut modifiers = KeyModifiers::NONE;
        let mut code = KeyCode::Char(c);
        if c == '<' && chars.peek().is_some_and(char::is_ascii_alphabetic) {
            let name: String = chars.by_ref().take_while(|&c| c != '>').collect();
            code = match name.as_str() {
                "Esc" => KeyCode::Esc,
                "CR" => KeyCode::Enter,
                "Tab" => KeyCode::Tab,
                "STab" => KeyCode::BackTab,
                "BS" => KeyCode::Backspace,
                "Del" => KeyCode::Delete,
                "Up" => KeyCode::Up,
                "Down" => KeyCode::Down,
                "Left" => KeyCode::Left,
                "Right" => KeyCode::Right,
                "F1" => KeyCode::F(1),
                "PageUp" => KeyCode::PageUp,
                "PageDown" => KeyCode::PageDown,
                "lt" => KeyCode::Char('<'),
                "Space" => KeyCode::Char(' '),
                ctrl => {
                    modifiers = KeyModifiers::CONTROL;
                    KeyCode::Char(ctrl.chars().last().unwrap())
                }
            };
        }
        app.key(KeyEvent::new(code, modifiers));
    }
}

/// What must hold whatever was done.
pub fn sane(app: &App) {
    let n = app.natoms();
    assert!(app.cursor < n.max(1), "cursor {} of {n}", app.cursor);
    assert!(app.selection.len() <= 4);
    assert!(app.selection.iter().all(|&i| i < n), "{:?}", app.selection);
    assert_eq!(app.graph.len(), n, "stale bonds");
    assert!(app.current < app.frames.len());
    for f in &app.frames {
        for a in &f.atoms {
            assert!(a.pos.x.is_finite() && a.pos.y.is_finite() && a.pos.z.is_finite());
        }
    }
}

/// A directory of its own for a test that writes files.
pub fn scratch(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("tuimoledit-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// The check behind `tests/hydrogens.rs`.
pub mod hydrogens {
    use tuimoledit::edit::fill_hydrogens;
    use tuimoledit::geom::angle_deg;
    use tuimoledit::mol::{Frame, Graph};

    /// `atoms` is "El x y z;El x y z;...", with a comment line and `|` in
    /// front of it for a periodic structure.
    fn structure(atoms: &str) -> Frame {
        let (comment, atoms) = atoms.split_once('|').unwrap_or(("", atoms));
        let lines: Vec<&str> = atoms.split(';').collect();
        let text = format!("{}\n{comment}\n{}\n", lines.len(), lines.join("\n"));
        tuimoledit::io::read(&text, "a.xyz").unwrap().remove(0)
    }

    fn open(f: &Frame) -> Vec<usize> {
        let g = Graph::of(f);
        (0..f.atoms.len()).map(|i| g.open_valence(i)).collect()
    }

    /// Fill all atoms and compare: the hydrogens of each atom, their places,
    /// and that nothing is left to add. `shapes` gives for each atom its
    /// hybridisation (`1` linear, `2` trigonal, `3` tetrahedral), if known.
    pub fn check(atoms: &str, want: &str, shapes: &str) {
        let f = structure(atoms);
        let want: Vec<usize> = want
            .split_whitespace()
            .map(|n| n.parse().unwrap())
            .collect();
        assert_eq!(want.len(), f.atoms.len());
        assert_eq!(open(&f), want, "hydrogens for each atom");

        let mut filled = f.clone();
        let all: Vec<usize> = (0..f.atoms.len()).collect();
        let added = fill_hydrogens(&mut filled, &Graph::of(&f), &all);
        assert_eq!(added, want.iter().sum::<usize>());
        assert!(
            open(&filled).iter().all(|&n| n == 0),
            "filling again would add {:?}",
            open(&filled)
        );

        // The new atoms follow in the order of their parents.
        let g = Graph::of(&filled);
        let lattice = filled.lattice();
        let mut next = f.atoms.len();
        for (i, &n) in want.iter().enumerate() {
            for h in next..next + n {
                assert_eq!(filled.atoms[h].z, 1);
                assert!(g.neighbors(h).any(|j| j == i), "H {h} is not on atom {i}");
                for (other, a) in filled.atoms.iter().enumerate().take(h) {
                    let mut d = filled.atoms[h].pos - a.pos;
                    if let Some(l) = &lattice {
                        d = l.minimum_image(d);
                    }
                    assert!(d.norm() > 0.5, "H {h} lies on atom {other}");
                }
            }
            next += n;
            let shape = shapes.chars().nth(i).unwrap_or('-');
            if n == 0 || lattice.is_some() {
                continue;
            }
            let at = filled.atoms[i].pos;
            let around: Vec<_> = g.neighbors(i).map(|j| filled.atoms[j].pos).collect();
            let angle = |a: usize, b: usize| angle_deg(around[a], at, around[b]);
            match (shape, around.len()) {
                ('1', 2) => assert!(angle(0, 1) > 160.0, "atom {i} is not linear"),
                ('2', 2) => assert!((100.0..140.0).contains(&angle(0, 1)), "atom {i}"),
                ('3', 2) => assert!((95.0..135.0).contains(&angle(0, 1)), "atom {i}"),
                ('2', 3) => assert!(
                    angle(0, 1) + angle(1, 2) + angle(2, 0) > 345.0,
                    "atom {i} is not flat"
                ),
                ('3', 3) => assert!(
                    angle(0, 1) + angle(1, 2) + angle(2, 0) < 345.0,
                    "atom {i} is flat"
                ),
                _ => {}
            }
        }
    }
}

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Random input must never panic or leave the editor in a broken state.

use ratatui::backend::TestBackend;
use ratatui::crossterm::event::{
    KeyCode, KeyEvent, KeyModifiers, MouseButton, MouseEvent, MouseEventKind,
};
use ratatui::Terminal;
use tuimoledit::app::App;
use tuimoledit::element;
use tuimoledit::geom::v3;
use tuimoledit::groups::{GROUPS, LINKERS};
use tuimoledit::ligand::LIGANDS;
use tuimoledit::mol::{Atom, Frame, Graph};
use tuimoledit::{io, ui};

struct Rng(u64);
impl Rng {
    fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 % n.max(1) as u64) as usize
    }
    fn pick<'a>(&mut self, list: &[&'a str]) -> &'a str {
        list[self.below(list.len())]
    }
}

fn scale() -> usize {
    std::env::var("TUIMOLEDIT_FUZZ")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1)
}

fn check(app: &App, what: &str) {
    let n = app.natoms();
    assert!(
        app.cursor < n.max(1),
        "{what}: cursor {} of {n}",
        app.cursor
    );
    assert!(app.selection.len() <= 4, "{what}");
    for (k, &i) in app.selection.iter().enumerate() {
        assert!(i < n, "{what}: selection {i} of {n}");
        assert!(!app.selection[..k].contains(&i), "{what}: chosen twice");
    }
    assert_eq!(app.graph.len(), n, "{what}: stale bonds");
    assert!(app.current < app.frames.len(), "{what}");
    // Every bond is really that short, across the boundary too.
    for i in 0..n {
        let zi = app.frame().atoms[i].z;
        for (j, v) in app.graph.vectors(app.frame(), i) {
            let zj = app.frame().atoms[j].z;
            let limit = match (zi.min(zj), zi.max(zj)) {
                (8, 9) => 1.65,
                (9, 9) => 1.55,
                _ => 1.2 * (element::covalent_radius(zi) + element::covalent_radius(zj)),
            };
            assert!(
                v.norm() < limit + 1e-6,
                "{what}: bond {i}-{j} of {}",
                v.norm()
            );
        }
    }
    for a in &app.frame().atoms {
        let p = a.pos;
        assert!(
            p.x.is_finite() && p.y.is_finite() && p.z.is_finite(),
            "{what}: {p:?}"
        );
    }
}

fn argument(rng: &mut Rng, n: usize) -> String {
    match rng.below(12) {
        0 => format!("{}", rng.below(n + 3)),
        1 => format!("{}-{}", rng.below(n + 2), rng.below(n + 2)),
        2 => GROUPS[rng.below(GROUPS.len())].name.into(),
        3 => LINKERS[rng.below(LINKERS.len())].name.into(),
        4 => LIGANDS[rng.below(LIGANDS.len())].0.into(),
        5 => rng
            .pick(&["C", "O", "Fe", "Pt", "X", "Zz", "H", "N"])
            .into(),
        6 => rng
            .pick(&["0", "-1", "1e9", "nan", "inf", "180", "90.5", "0.1", "1000"])
            .into(),
        7 => rng
            .pick(&["all", "none", "double", "triple", "geom=square", "vacant=2"])
            .into(),
        8 => format!("remove={}", rng.below(n + 2)),
        11 => rng
            .pick(&[
                "1", "2", "3", "7.5", "60", "120", "ab", "c", "on", "off", "4", "12",
            ])
            .into(),
        9 => format!("metal={}", rng.below(n + 2)),
        _ => format!("{}.{}", rng.below(4), rng.below(100)),
    }
}

fn command(rng: &mut Rng, n: usize) -> String {
    let name = rng.pick(&[
        "sel",
        "goto",
        "element",
        "add",
        "atom",
        "h",
        "fillh",
        "delete",
        "dist",
        "angle",
        "dihedral",
        "value",
        "mode",
        "replace",
        "pal",
        "draw",
        "choose",
        "fill",
        "charge",
        "mult",
        "frame",
        "insert",
        "contract",
        "excise",
        "ligand",
        "undo",
        "redo",
        "set",
        "rotate",
        "zoom",
        "yank",
        "paste",
        "fit",
        "reset",
        "cell",
        "pbc",
        "wrap",
        "unwrap",
        "supercell",
    ]);
    let range = if rng.below(6) == 0 {
        format!("{},{}", rng.below(n + 2), rng.pick(&["$", ".", ".+3", "5"]))
    } else {
        String::new()
    };
    let mut s = format!("{range}{name}");
    for _ in 0..rng.below(5) {
        s.push(' ');
        s.push_str(&argument(rng, n));
    }
    s
}

#[test]
fn random_keys_commands_and_clicks() {
    let keys: Vec<char> =
        "hjklHJKLzZ+-f0wbgG^$()/?nN*. []{}mveraAiuspxDCYdcyqPB<>123456789:\r\t\x1b\x08"
            .chars()
            .collect();
    // Keys may spell `:w`: keep whatever gets written out of the source tree.
    let dir = std::env::temp_dir().join(format!("tuimoledit-fuzz-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::env::set_current_dir(&dir).unwrap();
    // TUIMOLEDIT_FUZZ=N runs N times as many cases.
    let seeds = 60 * scale() as u64;
    for seed in 1..=seeds {
        let mut rng = Rng(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15));
        // Every other run is periodic, in cells from tiny to skewed.
        let cell = (seed % 2 == 0).then(|| {
            let a = [2.5, 4.0, 12.0][rng.below(3)];
            let tilt = [0.0, 1.0, a / 2.0][rng.below(3)];
            [v3(a, 0.0, 0.0), v3(tilt, a, 0.0), v3(0.0, tilt, a)]
        });
        let frames = vec![
            Frame {
                atoms: vec![Atom {
                    z: 26,
                    pos: v3(0.3, -0.2, 7.0)
                }],
                cell,
                pbc: [cell.is_some(); 3],
                ..Frame::default()
            };
            1 + rng.below(2)
        ];
        let mut app = App::new(frames, None, "fuzz");
        let mut terminal = Terminal::new(TestBackend::new(90, 30)).unwrap();
        let mut trace = Vec::new();
        for step in 0..700 {
            if app.natoms() > 250 {
                app.command("%d");
                app.command("atom C 0 0 0");
            }
            match rng.below(10) {
                0..=3 => {
                    let line = command(&mut rng, app.natoms());
                    trace.push(format!(":{line}"));
                    app.command(&line);
                }
                4 => {
                    let kind = [
                        MouseEventKind::Down(MouseButton::Left),
                        MouseEventKind::Up(MouseButton::Left),
                        MouseEventKind::Drag(MouseButton::Right),
                        MouseEventKind::ScrollUp,
                    ][rng.below(4)];
                    let event = MouseEvent {
                        kind,
                        column: rng.below(95) as u16,
                        row: rng.below(34) as u16,
                        modifiers: KeyModifiers::NONE,
                    };
                    app.mouse(event);
                }
                _ => {
                    let c = keys[rng.below(keys.len())];
                    let code = match c {
                        '\r' => KeyCode::Enter,
                        '\t' => KeyCode::Tab,
                        '\x1b' => KeyCode::Esc,
                        '\x08' => KeyCode::Backspace,
                        c => KeyCode::Char(c),
                    };
                    trace.push(format!("{c:?}"));
                    let ctrl = rng.below(25) == 0 && c != 's';
                    let mods = if ctrl {
                        KeyModifiers::CONTROL
                    } else {
                        KeyModifiers::NONE
                    };
                    app.key(KeyEvent::new(code, mods));
                }
            }
            app.quit = false;
            let tail = &trace[trace.len().saturating_sub(12)..];
            check(&app, &format!("seed {seed} step {step} {tail:?}"));
            if step % 7 == 0 {
                terminal.draw(|s| ui::draw(s, &mut app)).unwrap();
            }
        }
        // The bonds shown are the bonds of the atoms shown.
        let fresh = Graph::of(app.frame());
        assert_eq!(app.graph.bonds.len(), fresh.bonds.len(), "seed {seed}");
        // What is saved can be read again.
        let written = io::write_xyz(&app.frames);
        if app.frames.iter().all(|f| !f.atoms.is_empty()) {
            assert_eq!(
                io::read(&written, "a.xyz").unwrap().len(),
                app.frames.len(),
                "seed {seed}"
            );
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn garbage_files_are_errors_not_panics() {
    let pieces = [
        "1",
        "2",
        "99999999999",
        "-1",
        "C",
        "H 0 0 0",
        "nan",
        "1e400",
        "",
        " ",
        "\t",
        "#p",
        "%chk",
        "* xyz 0 1",
        "*",
        "V2000",
        "  3  2",
        "M  CHG",
        "$$$$",
        "@<TRIPOS>ATOM",
        "@<TRIPOS>MOLECULE",
        "Lattice=\"1 0 0\"",
        "Properties=",
        "0 1",
        "é",
        "\u{1b}[2J",
        "\"",
        "=",
        ".",
        "-",
        "ATOM",
        "HETATM",
        "CRYST1",
        "MODEL",
        "data_x",
        "loop_",
        "_atom_site_label",
        "_atom_site_fract_x",
        "_cell_length_a",
        "_symmetry_equiv_pos_as_xyz",
        "x,y,z",
        ";",
        "'",
        "Direct",
        "Cartesian",
        "Selective",
        "V3000",
        "M  V30",
        "BEGIN ATOM",
        "COUNTS",
        "1e308",
        "-0",
        "5.0",
    ];
    let names = [
        "a.xyz", "a.mol", "a.sdf", "a.mol2", "a.pdb", "a.cif", "POSCAR", "a.gjf", "a.inp", "-", "",
    ];
    let mut rng = Rng(12345);
    for _ in 0..40_000 * scale() {
        let mut text = String::new();
        for _ in 0..rng.below(14) {
            for _ in 0..1 + rng.below(4) {
                text.push_str(rng.pick(&pieces));
                text.push(' ');
            }
            text.push('\n');
        }
        let name = names[rng.below(names.len())];
        if let Ok(frames) = io::read(&text, name) {
            io::write_xyz(&frames);
        }
        let mut bytes = text.into_bytes();
        if !bytes.is_empty() {
            let at = rng.below(bytes.len());
            bytes[at] = rng.below(256) as u8;
        }
        if let Ok(s) = io::decode(&bytes) {
            drop(io::read(&s, name));
        }
    }
}

/// Valid files of every format with lines and bytes damaged: whatever is still
/// accepted can be saved in every format and read again.
#[test]
fn damaged_files_of_every_format() {
    let start = "4\nLattice=\"6 0 0 1 7 0 0 1 8\" charge=0 multiplicity=1\n\
                 O 0 0 0\nH 0.96 0 0\nC 2 2 2\nFe 3.5 3 4\n";
    let mut periodic = io::read(start, "a.xyz").unwrap();
    let mut molecule = periodic.clone();
    molecule[0].cell = None;
    molecule[0].pbc = [false; 3];
    periodic.push(periodic[0].clone());
    molecule.push(molecule[0].clone());

    let mut files = Vec::new();
    for format in io::Format::ALL {
        for frames in [&periodic, &molecule] {
            let written =
                io::write(format, frames, None).or_else(|_| io::write(format, &frames[..1], None));
            // POSCAR cannot hold a molecule without a cell.
            if let Ok(written) = written {
                files.push((format, written.text));
            }
        }
    }
    let odd = [
        "",
        "0",
        "-1",
        "999999999",
        "nan",
        "inf",
        "1e308",
        "-1e308",
        "x",
        "é",
        "\"",
        ";",
        "*",
        "$$$$",
        "END",
        "loop_",
        "?",
        ".",
        "0.0000",
        "Direct",
        "1 1 1 1 1 1 1 1 1",
    ];
    let mut rng = Rng(777);
    for round in 0..4_000 * scale() {
        for (format, text) in &files {
            let mut lines: Vec<String> = text.lines().map(String::from).collect();
            for _ in 0..1 + rng.below(3) {
                if lines.is_empty() {
                    break;
                }
                let at = rng.below(lines.len());
                match rng.below(5) {
                    0 => {
                        lines.remove(at);
                    }
                    1 => lines.insert(at, lines[rng.below(lines.len())].clone()),
                    2 => {
                        let mut words: Vec<&str> = lines[at].split(' ').collect();
                        let w = rng.below(words.len());
                        words[w] = rng.pick(&odd);
                        lines[at] = words.join(" ");
                    }
                    3 => {
                        let keep = rng.below(lines[at].chars().count() + 1);
                        lines[at] = lines[at].chars().take(keep).collect();
                    }
                    _ => lines.truncate(at),
                }
            }
            let damaged = lines.join("\n");
            let what = || format!("round {round} {}: {damaged:?}", format.name());
            let Ok(frames) = io::read_as(&damaged, *format) else {
                continue;
            };
            assert!(!frames.is_empty(), "{}", what());
            for f in &frames {
                assert!(
                    f.atoms.iter().all(|a| a.pos.norm().is_finite()),
                    "{}",
                    what()
                );
            }
            // The editor takes it.
            let mut app = App::new(frames.clone(), None, "fuzz");
            app.command("fillh all");
            check(&app, &what());
            for out in io::Format::ALL {
                if let Ok(written) = io::write(out, &frames[..1], None) {
                    let again = io::read_as(&written.text, out);
                    if !frames[0].atoms.is_empty() {
                        let again = again.unwrap_or_else(|e| {
                            panic!("{} -> {}: {e}\n{}", what(), out.name(), written.text)
                        });
                        assert_eq!(
                            again[0].atoms.len(),
                            frames[0].atoms.len(),
                            "{} -> {}\n{}",
                            what(),
                            out.name(),
                            written.text
                        );
                    }
                }
            }
        }
    }
}

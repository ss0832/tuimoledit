#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! The documentation in `docs/` is run: the typed examples are replayed and
//! what their comments promise is checked, and the screen pictures, snapshots
//! and files shown must be what the program produces. `DOCS_UPDATE=1` rewrites
//! the latter.

mod common;

use std::path::{Path, PathBuf};
use std::process::Command;

use ratatui::backend::TestBackend;
use ratatui::Terminal;
use tuimoledit::app::App;
use tuimoledit::mol::formula;
use tuimoledit::{edit, element, groups, io, ligand, ui, vi};

fn docs() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("docs")
}

fn pages() -> Vec<(PathBuf, String)> {
    let mut out: Vec<_> = std::fs::read_dir(docs())
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|x| x == "md"))
        .map(|p| {
            let text = std::fs::read_to_string(&p).unwrap().replace("\r\n", "\n");
            (p, text)
        })
        .collect();
    out.sort();
    out
}

/// A scratch directory holding the sample files.
fn sandbox(n: usize) -> PathBuf {
    let dir = common::scratch(&format!("docs-{n}"));
    for e in std::fs::read_dir(docs().join("examples")).unwrap() {
        let from = e.unwrap().path();
        std::fs::copy(&from, dir.join(from.file_name().unwrap())).unwrap();
    }
    dir
}

/// Open a file as the program does; `empty` starts with nothing.
fn open(dir: &Path, name: &str) -> App {
    if name == "empty" {
        return App::new(Vec::new(), None, "untitled");
    }
    let path = dir.join(name);
    let text = std::fs::read_to_string(&path).unwrap();
    let format = io::Format::from_path(&path).unwrap();
    let frames = io::read(&text, name).unwrap();
    let mut app = App::new(frames, Some(Path::new(name)), "untitled");
    app.set_template(io::Template::of(format, &text));
    app
}

fn screen(app: &mut App, width: u16, height: u16) -> String {
    let mut t = Terminal::new(TestBackend::new(width, height)).unwrap();
    t.draw(|s| ui::draw(s, app)).unwrap();
    let buffer = t.backend().buffer();
    (0..height)
        .map(|y| {
            let row: String = (0..width).map(|x| buffer[(x, y)].symbol()).collect();
            format!("{}\n", row.trim_end())
        })
        .collect()
}

fn snapshot(dir: &Path, name: &str, size: &str, ascii: bool) -> String {
    let mut c = Command::new(env!("CARGO_BIN_EXE_tuimoledit"));
    c.current_dir(dir).args([name, "--snapshot", size]);
    if ascii {
        c.arg("--ascii");
    }
    let out = c.output().unwrap();
    assert!(out.status.success(), "snapshot of {name}");
    let text = String::from_utf8(out.stdout).unwrap();
    text.lines()
        .map(|l| format!("{}\n", l.trim_end()))
        .collect()
}

fn is_formula(word: &str) -> bool {
    let mut rest = word;
    let mut parts = 0;
    while !rest.is_empty() {
        let mut end = 1;
        if !rest.starts_with(|c: char| c.is_ascii_uppercase()) {
            return false;
        }
        if rest[1..].starts_with(|c: char| c.is_ascii_lowercase()) {
            end = 2;
        }
        if element::from_symbol_exact(&rest[..end]).is_none() {
            return false;
        }
        rest = rest[end..].trim_start_matches(|c: char| c.is_ascii_digit());
        parts += 1;
    }
    parts >= 2 && word.contains(|c: char| c.is_ascii_digit())
}

/// Type one line of an example and check what its comment says.
fn step(app: &mut App, line: &str, place: &str) {
    let (keys, comment) = line.split_once("  #").unwrap_or((line, ""));
    let keys = keys.trim_end();
    let prompt = keys.starts_with([':', '/', '?']) && !keys.ends_with('>');
    common::press(app, keys);
    if prompt {
        common::press(app, "<CR>");
    }
    common::sane(app);
    let place = format!("{place}: {line:?}\nstatus line: {:?}", app.message);

    // Quoted words are the status line; the rest is looked through for facts.
    let mut facts = String::new();
    for (i, part) in comment.split('"').enumerate() {
        if i % 2 == 1 {
            assert!(app.message.contains(part), "{place}\nexpected {part:?}");
        } else {
            facts.push_str(part);
            facts.push(' ');
        }
    }
    let words: Vec<&str> = facts
        .split_whitespace()
        .map(|w| w.trim_end_matches([',', ';', ':', '.', ')']))
        .collect();
    let failure = words.contains(&"error");
    // A search and a key that only says something leave no error behind.
    assert_eq!(app.error, failure, "{place}");
    for (i, w) in words.iter().enumerate() {
        if *w == "atoms" && i > 0 {
            if let Ok(n) = words[i - 1].parse::<usize>() {
                assert_eq!(app.natoms(), n, "{place}");
            }
        }
        if *w == "measure" {
            let want: f64 = words[i + 1].parse().unwrap();
            let got = edit::measure(app.frame(), &app.selection).expect(&place);
            // A dihedral of 180 may come out as -180.
            let off = (got - want).abs().min((got.abs() - want.abs()).abs());
            assert!(off < 0.006, "{place}\nmeasured {got}");
        }
        if is_formula(w) {
            assert_eq!(formula(&app.frame().atoms), *w, "{place}");
        }
    }
}

/// The value of `key=` among the words after the language of a block.
fn attribute<'a>(info: &'a str, key: &str) -> Option<&'a str> {
    info.split_whitespace()
        .find_map(|w| w.strip_prefix(key)?.strip_prefix('='))
}

#[test]
fn the_documentation_does_what_it_says() {
    let update = std::env::var_os("DOCS_UPDATE").is_some();
    let back = std::env::current_dir().unwrap();
    let (mut sessions, mut lines, mut shown) = (0, 0, 0);
    let mut boxes = 0;
    for (path, text) in pages() {
        let name = path.file_name().unwrap().to_string_lossy().into_owned();
        let mut out = String::new();
        let mut dir = sandbox(boxes);
        let mut app = open(&dir, "empty");
        let mut all = text.lines().enumerate();
        while let Some((at, line)) = all.next() {
            out.push_str(line);
            out.push('\n');
            let Some(info) = line.strip_prefix("```") else {
                continue;
            };
            let mut body = String::new();
            for (_, l) in all.by_ref() {
                if l == "```" {
                    break;
                }
                body.push_str(l);
                body.push('\n');
            }
            let place = format!("{name}:{}", at + 1);
            let fresh = |boxes: &mut usize| {
                *boxes += 1;
                sandbox(*boxes)
            };
            let made = if let Some(from) = attribute(info, "session") {
                if from != "continue" {
                    dir = fresh(&mut boxes);
                    std::env::set_current_dir(&dir).unwrap();
                    app = open(&dir, from);
                    sessions += 1;
                }
                for l in body.lines().filter(|l| !l.trim().is_empty()) {
                    step(&mut app, l, &place);
                    lines += 1;
                }
                None
            } else if let Some(from) = attribute(info, "screen") {
                let (w, h) = attribute(info, "size").unwrap().split_once('x').unwrap();
                if from != "continue" {
                    dir = fresh(&mut boxes);
                    app = open(&dir, from);
                }
                Some(screen(&mut app, w.parse().unwrap(), h.parse().unwrap()))
            } else if let Some(from) = attribute(info, "snapshot") {
                let size = attribute(info, "size").unwrap();
                let ascii = info.split_whitespace().any(|w| w == "ascii");
                dir = fresh(&mut boxes);
                Some(snapshot(&dir, from, size, ascii))
            } else if let Some(file) = attribute(info, "file") {
                Some(std::fs::read_to_string(dir.join(file)).expect(&place))
            } else {
                attribute(info, "example").map(|file| {
                    std::fs::read_to_string(docs().join("examples/").join(file)).unwrap()
                })
            };
            if let Some(made) = made {
                let made = made.replace("\r\n", "\n");
                shown += 1;
                if update {
                    body = made;
                } else {
                    assert_eq!(body, made, "{place}: the block is out of date");
                }
            }
            out.push_str(&body);
            out.push_str("```\n");
        }
        if update && out != text {
            std::fs::write(&path, out).unwrap();
        }
    }
    std::env::set_current_dir(back).unwrap();
    // The blocks were found at all.
    assert!(
        sessions >= 30 && lines >= 150 && shown >= 6,
        "{sessions} {lines} {shown}"
    );
}

fn page(name: &str) -> String {
    std::fs::read_to_string(docs().join(name)).unwrap()
}

#[test]
fn the_reference_names_every_command() {
    let reference = page("reference.md");
    for command in vi::COMMANDS {
        let listed = reference
            .match_indices(&format!(":{command}"))
            .any(|(at, s)| {
                !reference[at + s.len()..].starts_with(|c: char| c.is_ascii_alphanumeric())
            });
        assert!(listed, ":{command} is not in reference.md");
    }
}

#[test]
fn the_reference_names_every_group_linker_and_ligand() {
    let reference = page("reference.md");
    let names = (groups::GROUPS.iter().map(|g| g.name))
        .chain(groups::LINKERS.iter().map(|l| l.name))
        .chain(ligand::LIGANDS.iter().map(|l| l.0))
        .chain(["ox"])
        .chain(ligand::GEOMETRIES);
    for name in names {
        assert!(
            reference.contains(&format!("`{name}`"))
                || page("bridges-and-ligands.md").contains(&format!("`{name}`")),
            "{name} is not documented"
        );
    }
}

#[test]
fn the_reference_names_every_option() {
    let help = Command::new(env!("CARGO_BIN_EXE_tuimoledit"))
        .arg("--help")
        .output()
        .unwrap();
    let help = String::from_utf8(help.stdout).unwrap();
    let reference = page("reference.md");
    let options: Vec<&str> = help
        .split(|c: char| c.is_whitespace() || c == ',' || c == ')')
        .filter(|w| {
            w.starts_with('-') && w[1..].starts_with(|c: char| c == '-' || c.is_alphabetic())
        })
        .collect();
    assert!(options.len() >= 10, "{options:?}");
    for option in options {
        assert!(
            reference.contains(&format!("`{option}")),
            "{option} is not in reference.md"
        );
    }
}

/// The anchor a heading gets on GitHub.
fn slug(heading: &str) -> String {
    heading
        .to_lowercase()
        .chars()
        .filter(|c| c.is_alphanumeric() || " -_".contains(*c))
        .map(|c| if c == ' ' { '-' } else { c })
        .collect()
}

#[test]
fn the_links_lead_somewhere() {
    let mut links = 0;
    for (path, text) in pages() {
        for part in text.split("](").skip(1) {
            let target = part.split(')').next().unwrap();
            if target.starts_with("http") {
                continue;
            }
            links += 1;
            let (file, anchor) = target.split_once('#').unwrap_or((target, ""));
            let file = if file.is_empty() {
                path.clone()
            } else {
                docs().join(file)
            };
            assert!(file.exists(), "{}: {target}", path.display());
            if !anchor.is_empty() {
                let found = std::fs::read_to_string(&file)
                    .unwrap()
                    .lines()
                    .filter_map(|l| l.strip_prefix('#'))
                    .any(|l| slug(l.trim_start_matches('#').trim()) == anchor);
                assert!(found, "{}: no heading for {target}", path.display());
            }
        }
    }
    assert!(links >= 15, "{links}");
}

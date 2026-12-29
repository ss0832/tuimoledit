#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832

use ratatui::crossterm::event::{KeyCode, KeyEvent, KeyModifiers};
use tuimoledit::app::App;
use tuimoledit::mol::{formula, Frame};
use tuimoledit::{io, vi};

/// Type `keys`; `<CR>`, `<Tab>`, `<Esc>`, `<BS>`, `<Up>` and `<C-r>` are named.
fn keys(app: &mut App, keys: &str) {
    let mut rest = keys;
    while let Some(c) = rest.chars().next() {
        let named = rest.starts_with('<').then(|| rest.find('>')).flatten();
        let (code, mods, used) = match named.map(|end| (&rest[1..end], end + 1)) {
            Some(("CR", n)) => (KeyCode::Enter, KeyModifiers::NONE, n),
            Some(("Tab", n)) => (KeyCode::Tab, KeyModifiers::NONE, n),
            Some(("Esc", n)) => (KeyCode::Esc, KeyModifiers::NONE, n),
            Some(("BS", n)) => (KeyCode::Backspace, KeyModifiers::NONE, n),
            Some(("Up", n)) => (KeyCode::Up, KeyModifiers::NONE, n),
            Some(("C-r", n)) => (KeyCode::Char('r'), KeyModifiers::CONTROL, n),
            _ => (KeyCode::Char(c), KeyModifiers::NONE, c.len_utf8()),
        };
        app.key(KeyEvent::new(code, mods));
        rest = &rest[used..];
    }
}

/// Ethanol-like chain plus a separate water: atoms in file order.
fn sample() -> App {
    let text = "12\n\n\
        C -0.888 0.167 0.000\nC 0.468 -0.511 0.000\nO 1.479 0.481 0.000\n\
        H -1.681 -0.585 0.000\nH -0.994 0.794 0.888\nH -0.994 0.794 -0.888\n\
        H 0.571 -1.150 0.886\nH 0.571 -1.150 -0.886\nH 2.340 0.040 0.000\n\
        O 6.000 0.000 0.000\nH 6.960 0.000 0.000\nH 5.760 0.930 0.000\n";
    App::new(io::read(text, "a.xyz").unwrap(), None, "t")
}

fn text(app: &App) -> String {
    formula(&app.frame().atoms)
}

#[test]
fn counts_and_motions() {
    let mut app = sample();
    for (typed, cursor) in [
        ("3w", 3),
        ("b", 2),
        ("G", 11),
        ("gg", 0),
        ("5G", 4),
        ("2gg", 1),
        ("$", 11),
        ("^", 0),
        (")", 9),
        ("(", 0),
        ("999999999999w", vi::MAX_COUNT % 12),
    ] {
        keys(&mut app, typed);
        assert_eq!(app.cursor, cursor, "{typed}");
        assert!(!app.error, "{typed}: {}", app.message);
    }
    keys(&mut app, "gg");
    let turned = |app: &App| app.camera.rot.0[0].x;
    keys(&mut app, "9j9k3l");
    assert!((turned(&app) - 30f64.to_radians().cos()).abs() < 1e-9);
    keys(&mut app, "3a");
    assert_eq!(app.natoms(), 15);
    keys(&mut app, "u");
    assert_eq!(app.natoms(), 12);
}

#[test]
fn operators_with_motions_and_repeat() {
    let mut app = sample();
    keys(&mut app, "4Gdd");
    assert_eq!(app.natoms(), 11);
    keys(&mut app, ".");
    assert_eq!(app.natoms(), 10, "`.` deletes the atom now at the cursor");
    keys(&mut app, "uu");
    assert_eq!(app.natoms(), 12);

    for (typed, left) in [
        ("gg3dd", 9),
        ("ggd3w", 9),
        ("gg2d2w", 8),
        ("4Gdb", 11),
        ("4Gd$", 3),
        ("4Gd^", 9),
        ("4GD", 3),
        ("4GdG", 3),
        ("4Gdgg", 8),
        ("4Gd6G", 9),
        ("ggdim", 3),
        ("10Gdam", 9),
        ("2x", 10),
    ] {
        let mut app = sample();
        keys(&mut app, typed);
        assert_eq!(app.natoms(), left, "{typed}: {}", app.message);
        keys(&mut app, "u");
        assert_eq!(app.natoms(), 12, "{typed} is one undo step");
    }

    // The group at the oxygen, seen from its carbon: O-H goes.
    let mut app = sample();
    keys(&mut app, "2G 3Gdis");
    assert_eq!(app.natoms(), 10, "{}", app.message);
    // A motion that does not exist does nothing.
    let mut app = sample();
    keys(&mut app, "dqdzd<Esc>");
    assert_eq!(app.natoms(), 12);
    assert!(app.vi.showcmd().is_empty());
    keys(&mut app, "2d3");
    assert_eq!(app.vi.showcmd(), "2d3");
}

#[test]
fn change_yank_paste_and_repeat_of_prompts() {
    let mut app = sample();
    keys(&mut app, "4GccF<CR>");
    assert_eq!(text(&app), "C2H7FO2", "{}", app.message);
    keys(&mut app, "5G.");
    assert_eq!(text(&app), "C2H6F2O2", "`.` changes the next one too");

    let mut app = sample();
    keys(&mut app, "ggyimp");
    assert_eq!(app.natoms(), 21, "{}", app.message);
    assert_eq!(
        app.graph.bonds.len(),
        8 + 2 + 8,
        "the copy bonds to nothing else"
    );
    keys(&mut app, ".");
    assert_eq!(app.natoms(), 30);
    keys(&mut app, "u3p");
    assert_eq!(app.natoms(), 48);

    // Nudging is repeatable: three steps, then three more.
    let mut app = sample();
    keys(&mut app, ":sel 1 2<CR>");
    let d = |app: &App| (app.frame().atoms[0].pos - app.frame().atoms[1].pos).norm();
    let start = d(&app);
    keys(&mut app, "3].");
    assert!((d(&app) - start - 0.30).abs() < 1e-9, "{}", d(&app));
}

#[test]
fn ex_ranges() {
    for (line, left) in [
        ("1,3delete", 9),
        ("%d", 0),
        ("10,$delete", 9),
        (".,+2d", 9),
        ("$-2,$d", 9),
        ("5d", 11),
    ] {
        let mut app = sample();
        app.command(line);
        assert!(!app.error, "{line}: {}", app.message);
        assert_eq!(app.natoms(), left, "{line}");
    }
    let mut app = sample();
    app.command("4,6element F");
    assert_eq!(text(&app), "C2H5F3O2", "{}", app.message);
    app.command("7");
    assert_eq!(app.cursor, 6);
    app.command("1,4");
    assert_eq!(app.cursor, 3);
    for bad in [
        "0d",
        "13d",
        "3,1d",
        "1,3w x",
        "1,2,3d",
        "1;3d",
        "99999999999999999999d",
    ] {
        app.command(bad);
        assert!(app.error, "{bad}: {}", app.message);
    }
    // A count before `:` becomes a range.
    let mut app = sample();
    keys(&mut app, "3:d<CR>");
    assert_eq!(app.natoms(), 9, "{}", app.message);
}

#[test]
fn search() {
    let mut app = sample();
    keys(&mut app, "/o<CR>");
    assert_eq!(app.cursor, 2);
    keys(&mut app, "n");
    assert_eq!(app.cursor, 9);
    keys(&mut app, "n");
    assert_eq!(app.cursor, 2, "wraps");
    keys(&mut app, "N");
    assert_eq!(app.cursor, 9);
    keys(&mut app, "?C2<CR>");
    assert_eq!(app.cursor, 1);
    keys(&mut app, "gg*");
    assert_eq!(app.cursor, 1);
    keys(&mut app, "/H9<CR>");
    assert_eq!(app.cursor, 8);
    for bad in ["/Xx<CR>", "/<Esc>", "/Na<CR>", "/C99999999999999999999<CR>"] {
        keys(&mut app, bad);
        assert_eq!(app.cursor, 8, "{bad}");
        assert!(app.prompt.is_none());
    }
}

#[test]
fn tab_completion_and_history() {
    let mut app = sample();
    keys(&mut app, ":del<Tab>");
    assert_eq!(app.prompt.as_deref(), Some("delete "));
    keys(&mut app, "<Esc>:set st<Tab>");
    assert_eq!(app.prompt.as_deref(), Some("set style="));
    assert!(app.message.contains("style=ascii"));
    keys(&mut app, "<Tab>");
    assert_eq!(app.prompt.as_deref(), Some("set style=ascii"));
    keys(&mut app, "<Tab>");
    assert_eq!(app.prompt.as_deref(), Some("set style=ball"));
    keys(&mut app, "<Esc>:1,3fil<Tab>");
    assert_eq!(app.prompt.as_deref(), Some("1,3fill"));
    keys(&mut app, "<Tab><Tab>");
    assert_eq!(app.prompt.as_deref(), Some("1,3fillh"));
    keys(&mut app, "<Esc>:insert phen<Tab>");
    assert_eq!(app.prompt.as_deref(), Some("insert phenylene "));
    keys(&mut app, "<Esc>:ligand geom=oct<Tab>");
    assert_eq!(app.prompt.as_deref(), Some("ligand geom=octahedral "));
    keys(&mut app, "<Esc>:zzz<Tab>");
    assert_eq!(app.prompt.as_deref(), Some("zzz"));
    keys(&mut app, "<Esc>:goto 3<CR>:<Up>");
    assert_eq!(app.prompt.as_deref(), Some("goto 3"));
    keys(&mut app, "<Esc>:<BS>");
    assert!(app.prompt.is_none(), "backspace on an empty line leaves");

    let dir = std::env::temp_dir().join(format!("tuimoledit-tab-{}", std::process::id()));
    std::fs::create_dir_all(dir.join("sub")).unwrap();
    std::fs::write(dir.join("mol one.xyz"), "1\n\nH 0 0 0\n").unwrap();
    let base = dir.display();
    keys(&mut app, &format!(":open {base}/mo<Tab><CR>"));
    assert_eq!(app.natoms(), 1, "{}", app.message);
    let (_, found) = vi::complete(&format!("w {base}/s"));
    assert_eq!(found, vec![format!("{base}/sub/")]);
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn empty_structure_survives_every_key() {
    let mut app = App::new(vec![Frame::default()], None, "t");
    for c in "wbGgg^$()dd dim dis cc yy p x D a A n N * . m v e<Esc>r<Esc>[]{}<CR>".split(' ') {
        keys(&mut app, c);
        app.quit = false;
    }
    keys(&mut app, "3w*5G");
    assert_eq!(app.natoms(), 0);
}

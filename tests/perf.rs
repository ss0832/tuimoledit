#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! About 1000 atoms must stay responsive (generous limits, debug build).

use std::time::{Duration, Instant};

use ratatui::backend::TestBackend;
use ratatui::Terminal;
use tuimoledit::app::App;
use tuimoledit::{io, ui};

#[test]
fn a_thousand_atoms_stay_responsive() {
    let mut xyz = String::from("1000\n\n");
    for i in 0..1000 {
        let (x, y, z) = (i % 10, i / 10 % 10, i / 100);
        xyz += &format!(
            "C {} {} {}\n",
            x as f64 * 1.5,
            y as f64 * 1.5,
            z as f64 * 1.5
        );
    }
    let mut app = App::new(io::read(&xyz, "a.xyz").unwrap(), None, "p");
    let mut terminal = Terminal::new(TestBackend::new(200, 55)).unwrap();
    for command in [
        "set style=space",
        "set style=ball",
        "sel 1 2",
        "dist 1.6",
        "1,100d",
        "undo",
        "%y",
        "paste",
        "undo",
        "fillh all",
    ] {
        let start = Instant::now();
        app.command(command);
        terminal.draw(|s| ui::draw(s, &mut app)).unwrap();
        let took = start.elapsed();
        assert!(!app.error, "{command}: {}", app.message);
        assert!(took < Duration::from_secs(5), "{command}: {took:?}");
    }
}

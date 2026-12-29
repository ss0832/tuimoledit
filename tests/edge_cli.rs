#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! The program itself, without a terminal.

mod common;

use common::{scratch, ETHANE, PERIODIC, WATER};
use std::io::Write;
use std::process::{Command, Output, Stdio};

fn program(args: &[&str]) -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_tuimoledit"));
    c.args(args)
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    c
}

fn run(args: &[&str]) -> Output {
    program(args).output().unwrap()
}

fn pipe(args: &[&str], input: &[u8]) -> Output {
    let mut child = program(args).stdin(Stdio::piped()).spawn().unwrap();
    child.stdin.take().unwrap().write_all(input).unwrap();
    child.wait_with_output().unwrap()
}

fn good(out: &Output) -> String {
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout.clone()).unwrap()
}

fn bad(out: &Output, words: &str) {
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "succeeded");
    assert!(!err.contains("panicked"), "{err}");
    assert!(err.contains(words), "{err}");
}

#[test]
fn help_and_version() {
    for flag in ["-h", "--help"] {
        assert!(good(&run(&[flag])).contains("USAGE"));
    }
    for flag in ["-V", "--version"] {
        assert_eq!(
            good(&run(&[flag])).trim(),
            format!("tuimoledit {}", env!("CARGO_PKG_VERSION"))
        );
    }
}

#[test]
fn wrong_arguments() {
    bad(&run(&["--nope"]), "unknown option");
    bad(&run(&["-o"]), "-o needs a file");
    bad(&run(&["a.xyz", "b.xyz"]), "only one input file");
    bad(&run(&["/nonexistent/file.unknown"]), "cannot read");
    bad(&run(&["/"]), "cannot read");
}

#[test]
fn without_a_terminal() {
    bad(&run(&[]), "no terminal");
    bad(&run(&["--print_xyz"]), "no terminal");
}

#[test]
fn snapshots() {
    let dir = scratch("cli");
    let file = dir.join("w.xyz");
    std::fs::write(&file, WATER).unwrap();
    let file = file.to_str().unwrap();
    for args in [
        vec!["--snapshot", file],
        vec![file, "--snapshot"],
        vec!["--snapshot", "1x1", file],
        vec!["--snapshot", "1000x1000", file],
        vec!["--snapshot", "20x10", "--ascii", "--no-color", file],
        vec!["--snapshot"],
        vec!["--snapshot", "--", file],
    ] {
        good(&run(&args));
    }
    assert_eq!(good(&run(&["--snapshot", "30x7", file])).lines().count(), 7);
    // A size, but no usable one.
    bad(&run(&["--snapshot", "0x0", file]), "sizes go from 1x1");
    bad(&run(&["--snapshot", "1001x5", file]), "sizes go from 1x1");
    // There is nothing to show of a file that is not there: not an empty one.
    for name in ["new.pdb", "POSCAR"] {
        let missing = dir.join(name);
        bad(&run(&["--snapshot", missing.to_str().unwrap()]), name);
        assert!(!missing.exists());
    }
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn standard_input() {
    for text in [WATER, ETHANE, PERIODIC] {
        good(&pipe(&["--snapshot", "-"], text.as_bytes()));
    }
    bad(&pipe(&["--snapshot", "-"], b"garbage"), "tuimoledit:");
    bad(&pipe(&["--snapshot", "-"], b"\0\0\0"), "tuimoledit:");
    bad(&pipe(&["--snapshot", "-"], b""), "no atoms");
}

#[test]
fn a_closed_pipe_is_not_a_crash() {
    for args in [
        vec!["--help"],
        vec!["--version"],
        vec!["--snapshot", "300x300"],
    ] {
        let mut child = program(&args).spawn().unwrap();
        drop(child.stdout.take());
        let out = child.wait_with_output().unwrap();
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(!err.contains("panicked"), "{args:?}: {err}");
    }
}

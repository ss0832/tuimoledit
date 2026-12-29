#![cfg(target_os = "linux")]
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! The program in a pseudo terminal: what a test without one cannot see.

mod common;

use common::{scratch, WATER};
use rustix::fd::{AsFd, OwnedFd};
use rustix::process::{kill_process, Pid, Signal};
use rustix::pty::{grantpt, openpt, ptsname, unlockpt, OpenptFlags};
use std::fs::File;
use std::os::unix::fs::OpenOptionsExt;
use std::path::{Path, PathBuf};
use std::process::{Child, Command};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

const LIMIT: Duration = Duration::from_secs(10);

struct Term {
    child: Child,
    master: Arc<OwnedFd>,
    slave: File,
    output: Arc<Mutex<Vec<u8>>>,
    closed: Arc<AtomicBool>,
    reader: Option<JoinHandle<()>>,
    before: rustix::termios::Termios,
}

fn readable(fd: &OwnedFd, millis: i64) -> bool {
    use rustix::event::{poll, PollFd, PollFlags, Timespec};
    let mut fds = [PollFd::new(fd, PollFlags::IN)];
    let wait = Timespec {
        tv_sec: 0,
        tv_nsec: millis * 1_000_000,
    };
    poll(&mut fds, Some(&wait)).is_ok_and(|n| n > 0)
}

impl Term {
    /// Start the program on a terminal of 110x32 in `dir`, with `dir` as home.
    /// `None` when there is no `setsid` to give it a controlling terminal.
    fn start(dir: &Path, args: &[&str]) -> Option<Term> {
        Term::start_after(dir, args, "")
    }

    /// `start`, from a shell that first does `before_exec`.
    fn start_after(dir: &Path, args: &[&str], before_exec: &str) -> Option<Term> {
        Command::new("setsid").arg("--version").output().ok()?;
        // The program must not inherit the master, or closing ours changes nothing.
        let flags = OpenptFlags::RDWR | OpenptFlags::NOCTTY | OpenptFlags::CLOEXEC;
        let master = openpt(flags).unwrap();
        grantpt(&master).unwrap();
        unlockpt(&master).unwrap();
        let name = ptsname(&master, Vec::new()).unwrap();
        let slave = std::fs::OpenOptions::new()
            .read(true)
            .write(true)
            .custom_flags(rustix::fs::OFlags::NOCTTY.bits() as i32)
            .open(name.to_str().unwrap())
            .unwrap();
        let size = rustix::termios::Winsize {
            ws_row: 32,
            ws_col: 110,
            ws_xpixel: 0,
            ws_ypixel: 0,
        };
        rustix::termios::tcsetwinsize(slave.as_fd(), size).unwrap();
        let before = rustix::termios::tcgetattr(slave.as_fd()).unwrap();
        let child = Command::new("setsid")
            .arg("-c")
            .args(["sh", "-c", &format!("{before_exec}\nexec \"$0\" \"$@\"")])
            .arg(env!("CARGO_BIN_EXE_tuimoledit"))
            .args(args)
            .current_dir(dir)
            .env("HOME", dir)
            .env("TERM", "xterm-256color")
            .stdin(slave.try_clone().unwrap())
            .stdout(slave.try_clone().unwrap())
            .stderr(slave.try_clone().unwrap())
            .spawn()
            .unwrap();
        rustix::fs::fcntl_setfl(&master, rustix::fs::OFlags::NONBLOCK).unwrap();
        let master = Arc::new(master);
        let output = Arc::new(Mutex::new(Vec::new()));
        let closed = Arc::new(AtomicBool::new(false));
        let reader = std::thread::spawn({
            let (master, output, closed) = (master.clone(), output.clone(), closed.clone());
            move || {
                let mut buf = [0u8; 8192];
                while !closed.load(Ordering::Relaxed) {
                    if !readable(&master, 20) {
                        continue;
                    }
                    match rustix::io::read(&*master, &mut buf) {
                        Ok(n) if n > 0 => output.lock().unwrap().extend_from_slice(&buf[..n]),
                        _ => std::thread::sleep(Duration::from_millis(5)),
                    }
                }
            }
        });
        let t = Term {
            child,
            master,
            slave,
            output,
            closed,
            reader: Some(reader),
            before,
        };
        t.wait_until("the first screen", || {
            t.shown("\x1b[?1049h") && t.len() > 500
        });
        t.settle();
        Some(t)
    }

    fn len(&self) -> usize {
        self.output.lock().unwrap().len()
    }

    fn shown(&self, bytes: &str) -> bool {
        let output = self.output.lock().unwrap();
        output.windows(bytes.len()).any(|w| w == bytes.as_bytes())
    }

    /// Wait until nothing more is drawn (or a little while, when playing).
    fn settle(&self) {
        let start = Instant::now();
        let mut last = self.len();
        while start.elapsed() < Duration::from_secs(1) {
            std::thread::sleep(Duration::from_millis(100));
            if self.len() == last {
                return;
            }
            last = self.len();
        }
    }

    fn wait_until(&self, what: &str, mut done: impl FnMut() -> bool) {
        let start = Instant::now();
        while !done() {
            assert!(start.elapsed() < LIMIT, "no {what}");
            std::thread::sleep(Duration::from_millis(10));
        }
    }

    /// Type as a terminal does; a program that stops reading fails the test.
    fn send(&self, mut data: &[u8]) {
        let start = Instant::now();
        while !data.is_empty() {
            match rustix::io::write(&*self.master, &data[..data.len().min(256)]) {
                Ok(n) => data = &data[n..],
                Err(_) => std::thread::sleep(Duration::from_millis(2)),
            }
            assert!(start.elapsed() < LIMIT, "input not taken");
        }
    }

    fn signal(&self, signal: Signal) {
        kill_process(Pid::from_child(&self.child), signal).unwrap();
    }

    fn exit_code(&mut self) -> Option<i32> {
        let start = Instant::now();
        loop {
            if let Some(status) = self.child.try_wait().unwrap() {
                std::thread::sleep(Duration::from_millis(50));
                return status.code();
            }
            assert!(start.elapsed() < LIMIT, "the program did not end");
            std::thread::sleep(Duration::from_millis(10));
        }
    }

    fn assert_restored(&self) {
        let now = rustix::termios::tcgetattr(self.slave.as_fd()).unwrap();
        assert_eq!(now.local_modes, self.before.local_modes);
        assert_eq!(now.input_modes, self.before.input_modes);
        assert_eq!(now.output_modes, self.before.output_modes);
        for left in ["\x1b[?1049l", "\x1b[?25h", "\x1b[?2004l", "\x1b[?1000l"] {
            assert!(self.shown(left), "not left: {left:?}");
        }
    }
}

impl Drop for Term {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
        self.closed.store(true, Ordering::Relaxed);
        if let Some(reader) = self.reader.take() {
            let _ = reader.join();
        }
    }
}

const TWO_FRAMES: &str =
    "3\none\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n3\ntwo\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n";

fn file(name: &str, text: &str) -> PathBuf {
    let dir = scratch(&format!("pty-{name}"));
    std::fs::write(dir.join("m.xyz"), text).unwrap();
    dir
}

fn saved(t: &Term, path: &Path) -> String {
    let mut text = String::new();
    t.wait_until("saved file", || {
        text = std::fs::read_to_string(path).unwrap_or_default();
        !text.is_empty()
    });
    text
}

#[test]
fn quit_leaves_the_terminal_as_it_was() {
    let dir = file("quit", WATER);
    let Some(mut t) = Term::start(&dir, &["m.xyz"]) else {
        return;
    };
    t.send(b":q\r");
    assert_eq!(t.exit_code(), Some(0));
    t.assert_restored();
}

#[test]
fn much_input_at_once_is_all_read() {
    let dir = file("much", WATER);
    let Some(mut t) = Term::start(&dir, &["m.xyz"]) else {
        return;
    };
    let mut keys = b"j".repeat(6000);
    keys.extend_from_slice(b"x:w out.xyz\r");
    t.send(&keys);
    assert!(saved(&t, &dir.join("out.xyz")).starts_with("2\n"));
    t.send(b":q\r");
    assert_eq!(t.exit_code(), Some(0));
}

#[test]
fn input_that_means_nothing_does_not_stop_playback_or_signals() {
    let dir = file("junk", TWO_FRAMES);
    let Some(mut t) = Term::start(&dir, &["m.xyz"]) else {
        return;
    };
    t.send(b":set fps=30\r:play\r");
    std::thread::sleep(Duration::from_millis(200));
    // Replies and reports no key stands for; the last one is never finished.
    for junk in [&b"\x1b[999;999;999t"[..], b"\x1b[?1;2c", b"\x1b[200"] {
        t.send(junk);
        std::thread::sleep(Duration::from_millis(100));
    }
    let drawn = t.len();
    t.wait_until("further frames", || t.len() > drawn + 200);
    t.signal(Signal::TERM);
    assert_eq!(t.exit_code(), Some(128 + 15));
    t.assert_restored();
}

#[test]
fn signals_that_stop_restore_the_terminal() {
    for (signal, number) in [
        (Signal::HUP, 1),
        (Signal::INT, 2),
        (Signal::QUIT, 3),
        (Signal::TERM, 15),
    ] {
        let dir = file(&format!("signal{number}"), WATER);
        let Some(mut t) = Term::start(&dir, &["m.xyz"]) else {
            return;
        };
        t.signal(signal);
        assert_eq!(t.exit_code(), Some(128 + number));
        t.assert_restored();
    }
}

#[test]
fn pasted_text_is_not_typed() {
    let dir = file("paste", WATER);
    let Some(mut t) = Term::start(&dir, &["m.xyz"]) else {
        return;
    };
    t.send(b"\x1b[200~xxxx:q!\r\x1b[201~");
    t.settle();
    t.send(b":w out.xyz\r");
    assert!(saved(&t, &dir.join("out.xyz")).starts_with("3\n"));
    // Pasted into the command line it is text.
    t.send(b":\x1b[200~w pasted.xyz\x1b[201~\r");
    assert!(saved(&t, &dir.join("pasted.xyz")).starts_with("3\n"));
    t.send(b":q\r");
    assert_eq!(t.exit_code(), Some(0));
}

#[test]
fn a_key_right_after_escape_is_both() {
    let dir = file("escape", WATER);
    let Some(t) = Term::start(&dir, &["m.xyz"]) else {
        return;
    };
    // `d` waits for a motion; Esc gives it up, then `x` deletes one atom.
    t.send(b"d\x1bx:w out.xyz\r");
    assert!(saved(&t, &dir.join("out.xyz")).starts_with("2\n"));
}

#[test]
fn home_directory_completion() {
    let dir = file("home", WATER);
    std::fs::write(dir.join("zzz.xyz"), "1\nhelium\nHe 0 0 0\n").unwrap();
    let Some(t) = Term::start(&dir, &["m.xyz"]) else {
        return;
    };
    t.send(b":open ~/zz\t\r:w got.xyz\r");
    assert!(saved(&t, &dir.join("got.xyz")).contains("He"));
}

#[test]
fn a_terminal_that_goes_away_ends_the_program() {
    // With the signal of a hangup ignored too, as under nohup.
    for (name, before) in [("gone", ""), ("gone-nohup", "trap '' HUP")] {
        goes_away(name, before);
    }
}

fn goes_away(name: &str, before_exec: &str) {
    let dir = file(name, TWO_FRAMES);
    let Some(mut t) = Term::start_after(&dir, &["m.xyz"], before_exec) else {
        return;
    };
    t.closed.store(true, Ordering::Relaxed);
    t.reader.take().unwrap().join().unwrap();
    // The last owner of the master: closing it hangs the terminal up.
    let gone = std::mem::replace(
        &mut t.master,
        Arc::new(File::open("/dev/null").unwrap().into()),
    );
    drop(gone);
    let code = t.exit_code();
    assert_ne!(code, Some(101), "panicked");
}

// ----- options and whole sessions -----

/// Run `keys` on a session over `m.xyz` with more arguments, then quit.
fn session(name: &str, text: &str, args: &[&str], keys: &[u8]) -> Option<(PathBuf, Term)> {
    let dir = file(name, text);
    let t = Term::start(&dir, args)?;
    t.send(keys);
    Some((dir, t))
}

#[test]
fn the_output_option_is_where_a_bare_save_goes() {
    let Some((dir, mut t)) = session(
        "output",
        WATER,
        &["-o", "here.xyz", "m.xyz"],
        b":el N\r:wq\r",
    ) else {
        return;
    };
    assert_eq!(t.exit_code(), Some(0));
    assert!(saved(&t, &dir.join("here.xyz")).contains("\nN "));
    assert_eq!(std::fs::read_to_string(dir.join("m.xyz")).unwrap(), WATER);
    assert!(!dir.join("m_edited.xyz").exists());
}

#[test]
fn a_file_that_is_not_there_yet_is_made_by_saving() {
    let Some((dir, mut t)) = session("new", WATER, &["new.pdb"], b":add O\r:wq\r") else {
        return;
    };
    assert_eq!(t.exit_code(), Some(0));
    assert!(saved(&t, &dir.join("new.pdb")).contains("HETATM"));
}

#[test]
fn an_empty_file_is_filled_where_it_is() {
    let dir = file("blank", WATER);
    std::fs::write(dir.join("e.mol"), "").unwrap();
    let Some(mut t) = Term::start(&dir, &["e.mol"]) else {
        return;
    };
    t.send(b":add N\r:wq\r");
    assert_eq!(t.exit_code(), Some(0));
    assert!(saved(&t, &dir.join("e.mol")).contains("M  END"));
}

#[test]
fn print_xyz_writes_the_result_on_leaving() {
    let Some((_dir, mut t)) = session("print", WATER, &["--print_xyz", "m.xyz"], b":el F\r:q\r")
    else {
        return;
    };
    assert_eq!(t.exit_code(), Some(0));
    t.wait_until("the printed structure", || {
        t.shown("water (edited with tuimoledit)")
    });
}

#[test]
fn print_xyz_leaves_without_asking_about_unsaved_changes() {
    let Some((dir, mut t)) = session("print-q", WATER, &["--print_xyz", "m.xyz"], b"xq") else {
        return;
    };
    assert_eq!(t.exit_code(), Some(0));
    assert_eq!(std::fs::read_to_string(dir.join("m.xyz")).unwrap(), WATER);
}

#[test]
fn quitting_twice_drops_the_changes() {
    let Some((dir, mut t)) = session("twice", WATER, &["m.xyz"], b"xqq") else {
        return;
    };
    assert_eq!(t.exit_code(), Some(0));
    assert!(!dir.join("m_edited.xyz").exists());
    t.assert_restored();
}

#[test]
fn a_file_name_that_starts_with_a_dash_follows_two_dashes() {
    let dir = file("dash", WATER);
    std::fs::write(dir.join("-w.xyz"), WATER).unwrap();
    let Some(mut t) = Term::start(&dir, &["--", "-w.xyz"]) else {
        return;
    };
    t.send(b":el N\r:wq\r");
    assert_eq!(t.exit_code(), Some(0));
    assert!(saved(&t, &dir.join("-w_edited.xyz")).contains("\nN "));
}

#[test]
fn the_ascii_option_starts_in_that_style() {
    let Some((_dir, mut t)) = session("ascii", WATER, &["--ascii", "m.xyz"], b":set\r") else {
        return;
    };
    t.wait_until("the settings", || t.shown("style=ascii"));
    t.send(b":q\r");
    assert_eq!(t.exit_code(), Some(0));
}

#[test]
fn the_no_color_option_turns_colour_off() {
    let Some((_dir, mut t)) = session("plain", WATER, &["--no-color", "m.xyz"], b":set\r") else {
        return;
    };
    t.wait_until("the settings", || t.shown("nocolor"));
    t.send(b":q\r");
    assert_eq!(t.exit_code(), Some(0));
}

/// A lattice of bonded carbons, big enough that an edit takes a while.
fn big(side: usize) -> String {
    let mut s = format!("{}\n\n", side * side * side);
    for i in 0..side * side * side {
        let at = |k: usize| (k % side) as f64 * 1.5;
        s.push_str(&format!(
            "C {} {} {}\n",
            at(i),
            at(i / side),
            at(i / side / side)
        ));
    }
    s
}

#[test]
fn ctrl_c_stops_a_program_that_is_busy() {
    let dir = file("busy", &big(27));
    let Some(mut t) = Term::start(&dir, &["m.xyz"]) else {
        return;
    };
    // A thousand edits of 20 000 atoms keep it busy for a long time.
    t.send(b"x1000.1000.");
    std::thread::sleep(Duration::from_millis(3500));
    t.send(b"\x03");
    assert_eq!(t.exit_code(), Some(128 + 2));
    t.assert_restored();
}

#[test]
fn ctrl_c_stays_a_key_while_the_program_waits() {
    let dir = file("idle-ctrl-c", WATER);
    let Some(mut t) = Term::start(&dir, &["m.xyz"]) else {
        return;
    };
    t.send(b"x");
    std::thread::sleep(Duration::from_millis(2500));
    // With unsaved changes the first one only warns.
    t.send(b"\x03");
    t.settle();
    assert!(t.child.try_wait().unwrap().is_none(), "ended at once");
    t.send(b"\x03");
    assert_eq!(t.exit_code(), Some(0));
    t.assert_restored();
}

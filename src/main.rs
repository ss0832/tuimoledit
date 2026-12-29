#![forbid(unsafe_code)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832

use std::io::{IsTerminal, Read, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, PoisonError};
use std::time::{Duration, Instant};

use ratatui::backend::CrosstermBackend;
use ratatui::crossterm::cursor::Show;
use ratatui::crossterm::event::{
    self, DisableBracketedPaste, DisableMouseCapture, EnableBracketedPaste, EnableMouseCapture,
    Event, KeyEventKind,
};
use ratatui::crossterm::execute;
use ratatui::crossterm::terminal::{
    disable_raw_mode, enable_raw_mode, EnterAlternateScreen, LeaveAlternateScreen,
};
use ratatui::Terminal;

use tuimoledit::app::App;
use tuimoledit::{io, ui, view};

const USAGE: &str = "\
tuimoledit: view and edit molecular structures in the terminal

USAGE:
    tuimoledit [OPTIONS] [FILE | -]

FILE is xyz / extxyz (trajectories too), mol, sdf, mol2, pdb, cif,
POSCAR / CONTCAR / vasp, Gaussian gjf / com or ORCA inp; saving picks the
format from the name in the same way. '-' reads standard input; without
FILE the structure starts empty.

OPTIONS:
    -o, --output FILE     where 'w' saves (default: <stem>_edited.xyz)
        --print_xyz       write the result to standard output on exit
        --ascii           start in the ascii style
        --snapshot [WxH]  print one view and exit (default 80x24)
        --no-color        no colours (also: NO_COLOR)
    -h, --help            this text (F1 inside for the keys)
    -V, --version         version
";

#[derive(Default)]
struct Args {
    file: Option<String>,
    output: Option<PathBuf>,
    print_xyz: bool,
    ascii: bool,
    snapshot: Option<(u16, u16)>,
    no_color: bool,
}

fn parse_size(s: &str) -> Option<(u16, u16)> {
    let (w, h) = s.split_once('x')?;
    let (w, h) = (w.parse().ok()?, h.parse().ok()?);
    ((1..=1000).contains(&w) && (1..=1000).contains(&h)).then_some((w, h))
}

/// `123x45`, whether or not the numbers are usable.
fn looks_like_size(s: &str) -> bool {
    let digits = |x: &str| !x.is_empty() && x.bytes().all(|b| b.is_ascii_digit());
    s.split_once('x')
        .is_some_and(|(w, h)| digits(w) && digits(h))
}

/// Write to standard output; unlike `print!`, a closed pipe (`| head`) is not
/// a panic.
fn print(text: &str) {
    let _ = std::io::stdout().write_all(text.as_bytes());
}

/// `Ok(None)`: help or version was printed.
fn parse_args() -> Result<Option<Args>, String> {
    let mut a = Args::default();
    let words: Vec<String> = std::env::args_os()
        .skip(1)
        .map(|a| {
            a.into_string()
                .map_err(|a| format!("not valid UTF-8: {}", a.to_string_lossy()))
        })
        .collect::<Result<_, _>>()?;
    let mut it = words.into_iter().peekable();
    let mut only_files = false;
    while let Some(arg) = it.next() {
        match arg.as_str() {
            _ if only_files || arg == "-" || !arg.starts_with('-') => {
                if a.file.replace(arg).is_some() {
                    return Err("only one input file".into());
                }
            }
            "--" => only_files = true,
            "-h" | "--help" => {
                print(USAGE);
                return Ok(None);
            }
            "-V" | "--version" => {
                print(concat!("tuimoledit ", env!("CARGO_PKG_VERSION"), "\n"));
                return Ok(None);
            }
            "-o" | "--output" => a.output = Some(it.next().ok_or("-o needs a file")?.into()),
            "--print_xyz" => a.print_xyz = true,
            "--ascii" => a.ascii = true,
            "--no-color" => a.no_color = true,
            "--snapshot" => {
                a.snapshot = Some((80, 24));
                if let Some(next) = it.peek() {
                    if let Some(size) = parse_size(next) {
                        a.snapshot = Some(size);
                        it.next();
                    } else if looks_like_size(next) && !Path::new(next).exists() {
                        return Err(format!("--snapshot {next}: sizes go from 1x1 to 1000x1000"));
                    }
                }
            }
            _ => return Err(format!("unknown option {arg} (--help)")),
        }
    }
    Ok(Some(a))
}

fn load(args: &Args) -> Result<App, String> {
    let (bytes, name) = match args.file.as_deref() {
        None => (None, String::new()),
        Some("-") => {
            let mut stdin = std::io::stdin();
            if stdin.is_terminal() {
                return Err("'-' needs a pipe".into());
            }
            let mut b = Vec::new();
            stdin
                .read_to_end(&mut b)
                .map_err(|e| format!("stdin: {e}"))?;
            (Some(b), String::new())
        }
        Some(f) => match std::fs::read(f) {
            Ok(b) => (Some(b), f.to_string()),
            // A new file: start empty and save there. There is nothing to
            // show of it in a snapshot, so a mistyped name must not pass.
            Err(e)
                if e.kind() == std::io::ErrorKind::NotFound
                    && args.snapshot.is_none()
                    && io::Format::from_path(Path::new(f)).is_some() =>
            {
                (None, f.to_string())
            }
            Err(e) => return Err(format!("cannot read {f}: {e}")),
        },
    };
    let mut text = bytes.as_deref().map(io::decode).transpose()?;
    // An empty file of a known kind is edited like a new one.
    let blank = text.as_deref().is_some_and(|t| t.trim().is_empty())
        && args.snapshot.is_none()
        && io::Format::from_path(Path::new(&name)).is_some();
    if blank {
        text = None;
    }
    let mut template = None;
    let frames = match &text {
        Some(text) => {
            let format =
                io::Format::from_path(Path::new(&name)).unwrap_or_else(|| io::Format::detect(text));
            template = io::Template::of(format, text);
            io::read(text, &name)?
        }
        None => Vec::new(),
    };
    let stem = match args.file.as_deref() {
        Some("-") => "tuimoledit_stdin",
        _ => "untitled",
    };
    let input = (!name.is_empty()).then(|| Path::new(&name));
    let mut app = App::new(frames, input, stem);
    app.set_template(template);
    if let Some(path) = input {
        if blank {
            app.set_output(path.to_path_buf());
        } else if bytes.is_none() {
            app.output = path.to_path_buf();
        }
    }
    if let Some(o) = &args.output {
        app.set_output(o.clone());
    }
    app.print_on_exit = args.print_xyz;
    app.color = !args.no_color && std::env::var_os("NO_COLOR").is_none_or(|v| v.is_empty());
    if args.ascii {
        app.look = view::Look::Ascii;
    }
    Ok(app)
}

/// What the watchdog knows about the program.
struct Watch {
    start: Instant,
    /// When the present piece of work began, in milliseconds since `start`;
    /// 0 while the program waits for input.
    since: AtomicU64,
    /// Set when the terminal is given back: the watchdog keeps off it then.
    closed: Mutex<bool>,
}

/// Work that lasts longer than this can be interrupted with Ctrl+C.
const STUCK: u64 = 2000;

impl Watch {
    fn new() -> Watch {
        Watch {
            start: Instant::now(),
            since: AtomicU64::new(0),
            closed: Mutex::new(false),
        }
    }

    fn now(&self) -> u64 {
        u64::try_from(self.start.elapsed().as_millis()).unwrap_or(u64::MAX)
    }

    fn busy(&self) {
        let now = self.now().max(1);
        let _ = self
            .since
            .compare_exchange(0, now, Ordering::Relaxed, Ordering::Relaxed);
    }

    fn idle(&self) {
        self.since.store(0, Ordering::Relaxed);
    }

    #[cfg_attr(not(unix), allow(dead_code))]
    fn stuck(&self) -> bool {
        let since = self.since.load(Ordering::Relaxed);
        since != 0 && self.now().saturating_sub(since) > STUCK
    }
}

/// Ctrl+C reaches a program in raw mode as a key, which is not read while it
/// works. When the work takes long, this makes Ctrl+C a signal and ends the
/// program on it (or on any other signal to stop), giving the terminal back.
#[cfg(unix)]
fn watchdog(watch: Arc<Watch>, stop: Arc<AtomicUsize>, stderr: bool) {
    std::thread::spawn(move || {
        let mut interrupts = false;
        loop {
            std::thread::sleep(Duration::from_millis(100));
            let closed = watch.closed.lock().unwrap_or_else(PoisonError::into_inner);
            if *closed {
                return;
            }
            let stuck = watch.stuck();
            if stuck != interrupts && ctrl_c_interrupts(stuck).is_ok() {
                interrupts = stuck;
            }
            let signal = stop.load(Ordering::Relaxed);
            if stuck && signal != 0 {
                restore(stderr);
                let _ = writeln!(
                    std::io::stderr(),
                    "tuimoledit: stopped by signal {signal} while busy"
                );
                std::process::exit(128 + i32::try_from(signal).unwrap_or(0));
            }
        }
    });
}

#[cfg(not(unix))]
fn watchdog(_: Arc<Watch>, _: Arc<AtomicUsize>, _: bool) {}

/// Raw mode and alternate screen, undone on drop and on panic.
struct Session {
    stderr: bool,
    watch: Arc<Watch>,
}

fn restore(stderr: bool) {
    fn leave<W: Write>(mut out: W) {
        // One by one: what a console cannot do must not stop the rest.
        let _ = execute!(out, DisableBracketedPaste);
        let _ = execute!(out, DisableMouseCapture);
        let _ = execute!(out, LeaveAlternateScreen);
        let _ = execute!(out, Show);
    }
    let _ = disable_raw_mode();
    if stderr {
        leave(std::io::stderr());
    } else {
        leave(std::io::stdout());
    }
}

impl Drop for Session {
    fn drop(&mut self) {
        let mut closed = self
            .watch
            .closed
            .lock()
            .unwrap_or_else(PoisonError::into_inner);
        *closed = true;
        restore(self.stderr);
    }
}

/// The signal that asked the program to stop, 0 while there is none. Without
/// this a `kill` or a lost connection would leave the terminal in raw mode.
#[cfg(unix)]
fn stop_signals() -> std::io::Result<Arc<AtomicUsize>> {
    use signal_hook::consts::{SIGHUP, SIGINT, SIGQUIT, SIGTERM};
    let stop = Arc::new(AtomicUsize::new(0));
    let again = Arc::new(std::sync::atomic::AtomicBool::new(false));
    for signal in [SIGHUP, SIGINT, SIGQUIT, SIGTERM] {
        // A second signal ends a program that did not react to the first.
        signal_hook::flag::register_conditional_default(signal, Arc::clone(&again))?;
        signal_hook::flag::register(signal, Arc::clone(&again))?;
        signal_hook::flag::register_usize(signal, Arc::clone(&stop), signal as usize)?;
    }
    Ok(stop)
}

#[cfg(unix)]
fn change_modes(change: impl FnOnce(&mut rustix::termios::Termios)) -> std::io::Result<()> {
    use rustix::termios::{tcgetattr, tcsetattr, OptionalActions};
    use std::os::fd::AsFd;

    // The terminal that is read: standard input, else the controlling one.
    let stdin = std::io::stdin();
    let other;
    let tty = if stdin.is_terminal() {
        stdin.as_fd()
    } else {
        other = std::fs::File::options()
            .read(true)
            .write(true)
            .open("/dev/tty")?;
        other.as_fd()
    };
    let mut modes = tcgetattr(tty)?;
    change(&mut modes);
    tcsetattr(tty, OptionalActions::Now, &modes)?;
    Ok(())
}

/// The reader of the terminal reads again after a piece of input that means
/// nothing to it, and would wait there: playback would freeze and signals go
/// unheard. With these modes such a read returns at once. Leaving raw mode
/// restores what was there before.
#[cfg(unix)]
fn reads_never_wait() -> std::io::Result<()> {
    use rustix::termios::SpecialCodeIndex;
    change_modes(|modes| {
        modes.special_codes[SpecialCodeIndex::VMIN] = 0;
        modes.special_codes[SpecialCodeIndex::VTIME] = 0;
    })
}

/// Let Ctrl+C send SIGINT, or make it a key again. The other keys that send
/// signals stay keys: Ctrl+Z is undo.
#[cfg(unix)]
fn ctrl_c_interrupts(on: bool) -> std::io::Result<()> {
    use rustix::termios::{LocalModes, SpecialCodeIndex};
    // The value that means "no key".
    const NONE: u8 = if cfg!(target_os = "linux") { 0 } else { 0xff };
    change_modes(|modes| {
        if on {
            modes.special_codes[SpecialCodeIndex::VINTR] = 3;
            modes.special_codes[SpecialCodeIndex::VQUIT] = NONE;
            modes.special_codes[SpecialCodeIndex::VSUSP] = NONE;
        }
        modes.local_modes.set(LocalModes::ISIG, on);
    })
}

#[cfg(not(unix))]
fn reads_never_wait() -> std::io::Result<()> {
    Ok(())
}

#[cfg(not(unix))]
fn stop_signals() -> std::io::Result<Arc<AtomicUsize>> {
    Ok(Arc::new(AtomicUsize::new(0)))
}

fn run<W: Write>(
    mut out: W,
    app: &mut App,
    stderr: bool,
    stop: &Arc<AtomicUsize>,
) -> std::io::Result<()> {
    let hook = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        restore(stderr);
        hook(info);
    }));
    enable_raw_mode()?;
    let watch = Arc::new(Watch::new());
    let _session = Session {
        stderr,
        watch: Arc::clone(&watch),
    };
    reads_never_wait()?;
    execute!(out, EnterAlternateScreen, EnableMouseCapture)?;
    // Pasted text then arrives as one piece instead of as typed commands.
    // The old Windows console cannot do this.
    let _ = execute!(out, EnableBracketedPaste);
    // The alternate screen starts blank, so no explicit clear (which would
    // query the cursor position through standard output).
    let mut terminal = Terminal::new(CrosstermBackend::new(out))?;
    watchdog(Arc::clone(&watch), Arc::clone(stop), stderr);
    let result = events(&mut terminal, app, stop, &watch);
    // Dropping it would show the cursor and report a failure with eprintln!,
    // which panics when the terminal is gone. The session shows the cursor.
    std::mem::forget(terminal);
    result
}

/// Draw and take input until the program or a signal says stop.
fn events<W: Write>(
    terminal: &mut Terminal<CrosstermBackend<W>>,
    app: &mut App,
    stop: &AtomicUsize,
    watch: &Watch,
) -> std::io::Result<()> {
    let mut redraw = true;
    let stopped = || stop.load(Ordering::Relaxed) != 0;
    while !app.quit && !stopped() {
        if redraw {
            watch.busy();
            terminal.draw(|s| ui::draw(s, app))?;
            redraw = false;
        }
        let wait = if app.playing {
            app.frame_time()
        } else {
            Duration::from_millis(500)
        };
        watch.idle();
        if event::poll(wait)? {
            watch.busy();
            // Take the pending events before drawing, so dragging stays
            // smooth, but not so long that nothing is seen.
            let since = Instant::now();
            loop {
                match event::read()? {
                    Event::Key(k) if k.kind != KeyEventKind::Release => app.key(k),
                    Event::Mouse(m) => app.mouse(m),
                    Event::Paste(text) => app.paste_text(&text),
                    _ => {}
                }
                redraw = true;
                // Not zero: the reader looks at no input at all then.
                if app.quit
                    || stopped()
                    || since.elapsed() > Duration::from_millis(100)
                    || !event::poll(Duration::from_millis(1))?
                {
                    break;
                }
            }
        }
        redraw |= app.tick();
    }
    Ok(())
}

/// The result of a run; a reader that stopped early got what it wanted.
fn to_stdout(text: &str) -> Result<(), String> {
    match std::io::stdout().write_all(text.as_bytes()) {
        Err(e) if e.kind() != std::io::ErrorKind::BrokenPipe => Err(e.to_string()),
        _ => Ok(()),
    }
}

/// `Ok(signal)`: 0 for a normal end.
fn real_main() -> Result<usize, String> {
    let Some(args) = parse_args()? else {
        return Ok(0);
    };
    let mut app = load(&args)?;
    if let Some((w, h)) = args.snapshot {
        let f = &app.frames[app.current];
        app.camera.fit(f, app.look, w, h);
        let (canvas, _) = view::render(&ui::scene(&app), w, h);
        return to_stdout(&canvas.to_text()).map(|()| 0);
    }
    // With --print_xyz the screen is drawn on standard error.
    let screen_is_terminal = if args.print_xyz {
        std::io::stderr().is_terminal()
    } else {
        std::io::stdout().is_terminal()
    };
    if !screen_is_terminal {
        return Err("no terminal (use --print_xyz to pipe the result, or --snapshot)".into());
    }
    let terminal = |e: std::io::Error| format!("terminal: {e}");
    let stop = stop_signals().map_err(terminal)?;
    let result = if args.print_xyz {
        run(std::io::stderr(), &mut app, true, &stop)
    } else {
        run(std::io::stdout(), &mut app, false, &stop)
    };
    // Stopped from outside: nothing was asked to be written.
    let signal = stop.load(Ordering::Relaxed);
    if signal != 0 {
        return Ok(signal);
    }
    result.map_err(terminal)?;
    if args.print_xyz {
        to_stdout(&io::write_xyz(&app.frames))?;
    }
    Ok(0)
}

fn main() -> ExitCode {
    // Not eprintln!, which panics when the terminal is gone.
    let say = |text: String| {
        let _ = writeln!(std::io::stderr(), "tuimoledit: {text}");
    };
    match real_main() {
        Ok(0) => ExitCode::SUCCESS,
        Ok(signal) => {
            say(format!("stopped by signal {signal}"));
            // As a shell reports a program ended by a signal.
            ExitCode::from(u8::try_from(128 + signal).unwrap_or(1))
        }
        Err(e) => {
            say(e);
            ExitCode::FAILURE
        }
    }
}

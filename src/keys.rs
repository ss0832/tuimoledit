// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Keyboard and mouse: a vi-like normal mode (counts, operators with motions,
//! text objects, `.`), the `:` `/` `?` prompts with history and completion.

use std::collections::VecDeque;
use std::time::Instant;

use ratatui::crossterm::event::{
    KeyCode, KeyEvent, KeyModifiers, MouseButton, MouseEvent, MouseEventKind,
};

use crate::app::{App, Drag};
use crate::edit;
use crate::geom::v3;
use crate::vi;
use crate::view::{self, Labels, Look};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum PromptKind {
    #[default]
    Command,
    SearchForward,
    SearchBackward,
}

impl PromptKind {
    pub fn sign(self) -> char {
        match self {
            PromptKind::Command => ':',
            PromptKind::SearchForward => '/',
            PromptKind::SearchBackward => '?',
        }
    }
}

/// The unfinished part of a normal-mode command.
#[derive(Clone, Copy, Debug, Default)]
struct Pending {
    count: Option<usize>,
    operator: Option<char>,
    /// The count typed before the operator (`2d3w` acts on six atoms).
    before: Option<usize>,
    /// `g`, or `i`/`a` of a text object.
    prefix: Option<char>,
}

impl Pending {
    fn idle(&self) -> bool {
        self.count.is_none() && self.operator.is_none() && self.prefix.is_none()
    }
}

/// A change that `.` can do again.
#[derive(Clone, Debug, Default)]
struct Change {
    keys: Vec<KeyEvent>,
    /// What was entered at a prompt the keys opened.
    line: Option<String>,
}

#[derive(Default)]
pub struct Vi {
    pending: Pending,
    recording: Change,
    edits_before: u64,
    last: Option<Change>,
    replaying: bool,
    /// Atoms an operator hands to the command typed at its prompt.
    pub(crate) target: Option<Vec<usize>>,
    search: Option<(String, bool)>,
    searches: Vec<String>,
    commands: Vec<String>,
    browsing: Option<usize>,
    /// What had been typed before the history was walked.
    typed: String,
    completion: Option<Completion>,
}

struct Completion {
    head: String,
    words: Vec<String>,
    /// Which candidate is shown; `None` right after the common prefix.
    at: Option<usize>,
}

impl Vi {
    /// Another file was opened: `.` must not repeat what was done to this one.
    pub(crate) fn forget_change(&mut self) {
        self.pending = Pending::default();
        self.recording = Change::default();
        self.last = None;
        self.target = None;
    }

    /// The keys typed so far, shown like vi's `showcmd`.
    pub fn showcmd(&self) -> String {
        let p = &self.pending;
        let mut s = String::new();
        if let Some(n) = p.before {
            s.push_str(&n.to_string());
        }
        if let Some(op) = p.operator {
            s.push(op);
        }
        if let Some(n) = p.count {
            s.push_str(&n.to_string());
        }
        if let Some(c) = p.prefix {
            s.push(c);
        }
        s
    }
}

/// Longest line a prompt holds; only pasting comes near it.
const PROMPT_LIMIT: usize = 4096;

impl App {
    pub fn key(&mut self, mut key: KeyEvent) {
        let alt = key.modifiers.contains(KeyModifiers::ALT);
        let both = KeyModifiers::CONTROL | KeyModifiers::ALT;
        match key.code {
            // AltGr, reported as Ctrl+Alt on Windows, types { [ ] } @ on many
            // keyboards.
            KeyCode::Char(c) if key.modifiers.contains(both) && !c.is_ascii_alphabetic() => {
                key.modifiers.remove(both);
            }
            // Esc followed quickly by a key reaches a terminal program as
            // Alt+key; vi takes it for the two keys.
            KeyCode::Char(_) | KeyCode::Enter | KeyCode::Tab | KeyCode::Backspace if alt => {
                key.modifiers.remove(KeyModifiers::ALT);
                self.key(KeyEvent::new(KeyCode::Esc, KeyModifiers::NONE));
            }
            _ => {}
        }
        if self.prompt.is_some() {
            self.prompt_key(key);
        } else if self.help.is_some() {
            self.help_key(key);
            return;
        } else {
            if self.vi.pending.idle() {
                self.vi.recording = Change::default();
                self.vi.edits_before = self.edits;
            }
            self.vi.recording.keys.push(key);
            self.normal_key(key);
        }
        self.finish_change();
    }

    /// Text pasted into the terminal goes into an open prompt. It never acts
    /// as typed keys, which would edit at random.
    pub fn paste_text(&mut self, text: &str) {
        if self.help.is_some() {
            return;
        }
        let Some(prompt) = &mut self.prompt else {
            self.fail("pasted text ignored (open : or / to paste there)");
            return;
        };
        let line = text.trim_end_matches(['\r', '\n']);
        let room = PROMPT_LIMIT.saturating_sub(prompt.chars().count());
        prompt.extend(
            line.chars()
                .take(room)
                .map(|c| if c.is_control() { ' ' } else { c }),
        );
        self.vi.browsing = None;
        self.vi.completion = None;
    }

    /// A finished command that edited the structure becomes what `.` repeats.
    fn finish_change(&mut self) {
        if !self.vi.pending.idle() || self.prompt.is_some() || self.vi.replaying {
            return;
        }
        let first = self.vi.recording.keys.first().map(|k| k.code);
        let ex = matches!(
            first,
            Some(KeyCode::Char(':' | '/' | '?' | '.') | KeyCode::F(_))
        );
        if self.edits != self.vi.edits_before && !ex && !self.vi.recording.keys.is_empty() {
            self.vi.last = Some(std::mem::take(&mut self.vi.recording));
        }
        self.vi.recording = Change::default();
    }

    fn help_key(&mut self, key: KeyEvent) {
        let Some(scroll) = self.help else { return };
        self.help = match key.code {
            KeyCode::Down | KeyCode::Char('j') => Some(scroll.saturating_add(1)),
            KeyCode::Up | KeyCode::Char('k') => Some(scroll.saturating_sub(1)),
            KeyCode::PageDown | KeyCode::Char(' ') => Some(scroll.saturating_add(10)),
            KeyCode::PageUp => Some(scroll.saturating_sub(10)),
            KeyCode::Char('g') => Some(0),
            KeyCode::Char('G') => Some(u16::MAX),
            _ => None,
        };
    }

    fn open_prompt(&mut self, kind: PromptKind, text: &str) {
        self.prompt_kind = kind;
        self.prompt = Some(text.to_string());
        self.vi.browsing = None;
        self.vi.completion = None;
    }

    fn close_prompt(&mut self) {
        self.prompt = None;
        self.vi.target = None;
        self.vi.pending = Pending::default();
    }

    fn prompt_key(&mut self, key: KeyEvent) {
        let ctrl = key.modifiers.contains(KeyModifiers::CONTROL);
        let Some(mut text) = self.prompt.take() else {
            return;
        };
        if !matches!(key.code, KeyCode::Tab | KeyCode::BackTab) {
            self.vi.completion = None;
        }
        match key.code {
            KeyCode::Esc => return self.close_prompt(),
            KeyCode::Char('c') if ctrl => return self.close_prompt(),
            KeyCode::Enter => return self.submit(text),
            KeyCode::Up | KeyCode::Down => text = self.recall(key.code == KeyCode::Up, text),
            KeyCode::Tab | KeyCode::BackTab => {
                if self.prompt_kind == PromptKind::Command {
                    self.complete(&mut text, key.code == KeyCode::Tab);
                }
            }
            KeyCode::Backspace => {
                self.vi.browsing = None;
                if text.pop().is_none() {
                    return self.close_prompt();
                }
            }
            KeyCode::Char('u') if ctrl => {
                self.vi.browsing = None;
                text.clear();
            }
            KeyCode::Char('w') if ctrl => {
                self.vi.browsing = None;
                let kept = text.trim_end().rfind(' ').map_or(0, |i| i + 1);
                text.truncate(kept);
            }
            KeyCode::Char(c) if !ctrl && text.chars().count() < PROMPT_LIMIT => {
                self.vi.browsing = None;
                text.push(c);
            }
            _ => {}
        }
        self.prompt = Some(text);
    }

    fn submit(&mut self, text: String) {
        let kind = self.prompt_kind;
        let history = match kind {
            PromptKind::Command => &mut self.vi.commands,
            _ => &mut self.vi.searches,
        };
        if !text.trim().is_empty() && history.last() != Some(&text) {
            history.push(text.clone());
        }
        self.vi.browsing = None;
        match kind {
            PromptKind::Command => {
                // `.` repeats what was typed at a prompt opened by a key.
                let by_key = self
                    .vi
                    .recording
                    .keys
                    .first()
                    .is_some_and(|k| k.code != KeyCode::Char(':'));
                if by_key {
                    self.vi.recording.line = Some(text.clone());
                }
                self.command(&text);
            }
            _ => {
                let forward = kind == PromptKind::SearchForward;
                let pattern = if text.trim().is_empty() {
                    self.vi.search.as_ref().map(|s| s.0.clone())
                } else {
                    Some(text)
                };
                if let Some(pattern) = pattern {
                    self.vi.search = Some((pattern, forward));
                    self.find(true, 1);
                }
            }
        }
        self.vi.target = None;
    }

    /// Up and Down through the history. `text` is the line as it is: going
    /// past the newest entry brings back what had been typed.
    fn recall(&mut self, up: bool, text: String) -> String {
        let history = match self.prompt_kind {
            PromptKind::Command => &self.vi.commands,
            _ => &self.vi.searches,
        };
        let n = history.len();
        let at = match (up, self.vi.browsing) {
            (true, None) if n == 0 => return text,
            (false, None) => return text,
            (true, None) => {
                self.vi.typed = text;
                Some(n - 1)
            }
            (true, Some(i)) => Some(i.saturating_sub(1)),
            (false, Some(i)) if i + 1 < n => Some(i + 1),
            (false, Some(_)) => None,
        };
        self.vi.browsing = at;
        at.map_or_else(|| self.vi.typed.clone(), |i| history[i].clone())
    }

    /// Tab: extend to the common prefix, then walk through the candidates.
    fn complete(&mut self, text: &mut String, forward: bool) {
        if self.vi.completion.is_none() {
            let (start, words) = vi::complete(text);
            if words.is_empty() {
                self.info("no completion");
                return;
            }
            let head = text[..start].to_string();
            if words.len() == 1 {
                let word = &words[0];
                let gap = if word.ends_with(['/', '=']) { "" } else { " " };
                *text = format!("{head}{word}{gap}");
                return;
            }
            let shared = vi::common_prefix(&words);
            let extended = shared.len() > text.len() - start;
            if extended {
                *text = format!("{head}{shared}");
            }
            self.vi.completion = Some(Completion {
                head,
                words,
                at: None,
            });
            if extended {
                self.show_candidates();
                return;
            }
        }
        if let Some(c) = &mut self.vi.completion {
            let n = c.words.len();
            let at = match c.at {
                None => {
                    if forward {
                        0
                    } else {
                        n - 1
                    }
                }
                Some(i) => (i + if forward { 1 } else { n - 1 }) % n,
            };
            c.at = Some(at);
            *text = format!("{}{}", c.head, c.words[at]);
        }
        self.show_candidates();
    }

    fn show_candidates(&mut self) {
        let Some(c) = &self.vi.completion else { return };
        // Start the list so that the current candidate is in view.
        let from = c.at.unwrap_or(0);
        let shown: Vec<String> = c.words[from..]
            .iter()
            .take(40)
            .enumerate()
            .map(|(i, w)| {
                if c.at.is_some() && i == 0 {
                    format!("[{w}]")
                } else {
                    w.clone()
                }
            })
            .collect();
        let more = if from + shown.len() < c.words.len() {
            " ..."
        } else {
            ""
        };
        self.info(format!("{}{more}", shown.join("  ")));
    }

    /// Move to the `count`-th next match of the last search.
    fn find(&mut self, same_direction: bool, count: usize) {
        let Some((pattern, forward)) = self.vi.search.clone() else {
            self.fail("no previous search");
            return;
        };
        let forward = forward == same_direction;
        let found = match vi::search(&self.frame().atoms, &pattern) {
            Ok(f) if !f.is_empty() => f,
            Ok(_) => return self.fail(format!("pattern not found: {pattern}")),
            Err(e) => return self.fail(e),
        };
        let n = found.len();
        let start = if forward {
            found.iter().position(|&i| i > self.cursor).unwrap_or(0)
        } else {
            found
                .iter()
                .rposition(|&i| i < self.cursor)
                .unwrap_or(n - 1)
        };
        let step = (count.max(1) - 1) % n;
        let at = (start + if forward { step } else { n - step }) % n;
        self.cursor = found[at];
        let sign = if forward { '/' } else { '?' };
        self.info(format!("{sign}{pattern}  [{}/{n}]", at + 1));
    }

    /// First atom of every molecule, and the molecule of every atom.
    pub(crate) fn molecules(&self) -> (Vec<usize>, Vec<usize>) {
        let n = self.natoms();
        let mut of = vec![usize::MAX; n];
        let mut firsts = Vec::new();
        for i in 0..n {
            if of[i] != usize::MAX {
                continue;
            }
            of[i] = firsts.len();
            let mut queue = VecDeque::from([i]);
            while let Some(a) = queue.pop_front() {
                for b in self.graph.neighbors(a) {
                    if of[b] == usize::MAX {
                        of[b] = firsts.len();
                        queue.push_back(b);
                    }
                }
            }
            firsts.push(i);
        }
        (firsts, of)
    }

    /// The group at the cursor: the cursor atom and what hangs on it, seen
    /// from the chosen atom A (or from its only neighbour).
    fn side_at_cursor(&self) -> Result<Vec<usize>, String> {
        let b = self.cursor;
        let bonded: Vec<usize> = self.graph.neighbors(b).collect();
        let a = self
            .selection
            .iter()
            .copied()
            .find(|a| bonded.contains(a))
            .or_else(|| (bonded.len() == 1).then(|| bonded[0]))
            .ok_or("choose the neighbour the group hangs on (Space), then go to the group")?;
        self.graph
            .side(b, a)
            .ok_or_else(|| "the bond is part of a ring".to_string())
    }

    /// Atoms from the cursor over a motion, for an operator.
    fn motion(&self, motion: &str, count: Option<usize>) -> Result<Vec<usize>, String> {
        let n = self.natoms();
        let c = self.cursor;
        let k = count.unwrap_or(1);
        let between = |a: usize, b: usize| (a.min(b)..=a.max(b)).collect::<Vec<_>>();
        let target = count.map(|k| k.clamp(1, n) - 1);
        let out = match motion {
            "w" | "iw" | "aw" | "line" => (c..c.saturating_add(k).min(n)).collect(),
            "b" => (c.saturating_sub(k)..c).collect(),
            "$" => (c..n).collect(),
            "^" => (0..c).collect(),
            "G" => between(c, target.unwrap_or(n - 1)),
            "gg" => between(c, target.unwrap_or(0)),
            ")" | "(" => {
                let (_, of) = self.molecules();
                (0..n)
                    .filter(|&i| of[i] == of[c] && if motion == ")" { i >= c } else { i < c })
                    .collect()
            }
            "im" | "am" => {
                let (_, of) = self.molecules();
                (0..n).filter(|&i| of[i] == of[c]).collect()
            }
            "is" | "as" => self.side_at_cursor()?,
            _ => return Err(format!("no motion {motion:?}")),
        };
        Ok(out)
    }

    fn operate(&mut self, operator: char, motion: &str, count: Option<usize>) {
        if self.natoms() == 0 {
            return self.fail("the structure is empty");
        }
        let atoms = match self.motion(motion, count) {
            Ok(a) if !a.is_empty() => a,
            Ok(_) => return self.fail("the motion covers no atom"),
            Err(e) => return self.fail(e),
        };
        match operator {
            'd' => {
                let at = atoms[0];
                let r = self.delete(atoms);
                self.report(r);
                // As in vi, the cursor stays where the text was removed.
                self.cursor = at.min(self.natoms().saturating_sub(1));
            }
            'y' => self.yank(&atoms),
            _ => {
                self.info(format!(
                    "change {} atom(s): element, then Enter",
                    atoms.len()
                ));
                self.playing = false;
                self.vi.target = Some(atoms);
                self.open_prompt(PromptKind::Command, "element ");
            }
        }
    }

    fn repeat(&mut self, times: usize) {
        // `.` is never itself the change to repeat, even if the mouse edited
        // something between its count and the key: that would recurse.
        if self.vi.replaying {
            return;
        }
        let Some(change) = self.vi.last.clone() else {
            self.vi.recording = Change::default();
            return self.info("nothing to repeat");
        };
        self.vi.replaying = true;
        for _ in 0..times.min(1000) {
            let edits = self.edits;
            for &k in &change.keys {
                self.key(k);
            }
            if self.prompt.is_some() {
                if let Some(line) = &change.line {
                    self.prompt = None;
                    self.command(line);
                }
                self.close_prompt();
            }
            // A repeat that did nothing would do nothing again.
            if self.edits == edits {
                break;
            }
        }
        self.vi.replaying = false;
        self.vi.recording = Change::default();
    }

    fn normal_key(&mut self, key: KeyEvent) {
        let ctrl = key.modifiers.contains(KeyModifiers::CONTROL);
        let armed = self.quit_armed;
        self.quit_armed = false;
        if ctrl {
            let count = self.vi.pending.count.unwrap_or(1).min(1000);
            self.vi.pending = Pending::default();
            match key.code {
                KeyCode::Char('c') => {
                    self.quit_armed = armed;
                    self.try_quit();
                }
                KeyCode::Char('z') => (0..count).for_each(|_| self.history(true)),
                KeyCode::Char('r' | 'y') => (0..count).for_each(|_| self.history(false)),
                KeyCode::Char('s') => self.command("w"),
                _ => {}
            }
            return;
        }
        let free = self.vi.pending.operator.is_none();
        let ch = match key.code {
            KeyCode::Char(c) => Some(c),
            KeyCode::Left if free => Some('h'),
            KeyCode::Right if free => Some('l'),
            KeyCode::Up if free => Some('k'),
            KeyCode::Down if free => Some('j'),
            _ => None,
        };

        // Second key of `g.` or of a text object.
        if let Some(prefix) = self.vi.pending.prefix {
            let p = std::mem::take(&mut self.vi.pending);
            let count = combined(&p);
            match (prefix, ch, p.operator) {
                ('g', Some('g'), Some(op)) => self.operate(op, "gg", count),
                ('g', Some('g'), None) => self.goto(count.map_or(0, |k| k - 1)),
                ('g', Some('l'), None) => self.cycle_labels(),
                ('g', Some('p'), None) => self.open_prompt(PromptKind::Command, "pal "),
                ('i' | 'a', Some(o @ ('m' | 's' | 'w')), Some(op)) => {
                    self.operate(op, &format!("{prefix}{o}"), count);
                }
                _ if key.code == KeyCode::Esc => {}
                _ => self.fail("unknown key sequence"),
            }
            return;
        }

        // Counts.
        if let Some(d) = ch.and_then(|c| c.to_digit(10)) {
            if d != 0 || self.vi.pending.count.is_some() {
                let n = self.vi.pending.count.unwrap_or(0);
                self.vi.pending.count = Some((n * 10 + d as usize).min(vi::MAX_COUNT));
                self.quit_armed = armed;
                return;
            }
        }

        // Operator pending: what follows is a motion.
        if let Some(op) = self.vi.pending.operator {
            match ch {
                Some('g' | 'i' | 'a') => self.vi.pending.prefix = ch,
                Some(c) => {
                    let p = std::mem::take(&mut self.vi.pending);
                    let count = combined(&p);
                    let motion = match c {
                        _ if c == op => "line".to_string(),
                        '0' => "^".to_string(),
                        'w' | 'b' | '$' | '^' | 'G' | '(' | ')' => c.to_string(),
                        _ => return self.fail(format!("{op}{c}: not a motion")),
                    };
                    self.operate(op, &motion, count);
                }
                None => {
                    self.vi.pending = Pending::default();
                    if key.code != KeyCode::Esc {
                        self.fail("not a motion");
                    }
                }
            }
            return;
        }
        if let Some(op @ ('d' | 'c' | 'y')) = ch {
            self.vi.pending.operator = Some(op);
            self.vi.pending.before = self.vi.pending.count.take();
            return;
        }
        if ch == Some('g') {
            self.vi.pending.prefix = ch;
            return;
        }

        let given = self.vi.pending.count;
        self.vi.pending = Pending::default();
        let count = given.unwrap_or(1);
        // Repeats of view and history steps are bounded.
        let times = count.min(1000);
        let turns = count as f64;
        let n = self.natoms();
        match ch {
            Some('q') => {
                self.quit_armed = armed;
                self.try_quit();
            }
            Some(':') => {
                // A count becomes a range, as in vi.
                let range = match given {
                    Some(1) => ".".to_string(),
                    Some(k) => {
                        let more = k.min(n.saturating_sub(self.cursor)).saturating_sub(1);
                        format!(".,.+{more}")
                    }
                    None => String::new(),
                };
                self.open_prompt(PromptKind::Command, &range);
            }
            Some('/') => self.open_prompt(PromptKind::SearchForward, ""),
            Some('?') => self.open_prompt(PromptKind::SearchBackward, ""),
            Some('n') => self.find(true, count),
            Some('N') => self.find(false, count),
            Some('*') => {
                if let Some(a) = self.frame().atoms.get(self.cursor) {
                    let symbol = crate::element::symbol(a.z).to_string();
                    self.vi.search = Some((symbol, true));
                    self.find(true, count);
                }
            }
            Some('.') => self.repeat(count),
            Some('h') => self.rotate(v3(0.0, 1.0, 0.0), -10.0 * turns),
            Some('l') => self.rotate(v3(0.0, 1.0, 0.0), 10.0 * turns),
            Some('k') => self.rotate(v3(1.0, 0.0, 0.0), -10.0 * turns),
            Some('j') => self.rotate(v3(1.0, 0.0, 0.0), 10.0 * turns),
            Some('z') => self.rotate(v3(0.0, 0.0, 1.0), 10.0 * turns),
            Some('Z') => self.rotate(v3(0.0, 0.0, 1.0), -10.0 * turns),
            Some('H') => self.camera.pan.0 -= 4.0 * turns,
            Some('L') => self.camera.pan.0 += 4.0 * turns,
            Some('K') => self.camera.pan.1 -= 4.0 * turns,
            Some('J') => self.camera.pan.1 += 4.0 * turns,
            Some('+' | '=') => self.zoom(1.15f64.powi(times as i32)),
            Some('-') => self.zoom(1.15f64.powi(-(times as i32))),
            Some('f') => self.needs_fit = true,
            Some('0') => {
                self.camera.rot = crate::geom::Mat3::IDENTITY;
                self.needs_fit = true;
            }
            Some('w') if n > 0 => self.cursor = (self.cursor + count % n) % n,
            Some('b') if n > 0 => self.cursor = (self.cursor + n - count % n) % n,
            Some('^') => self.goto(0),
            Some('$') => self.goto(n.saturating_sub(1)),
            Some('G') => self.goto(given.map_or(n.saturating_sub(1), |k| k - 1)),
            Some(c @ ('(' | ')')) if n > 0 => {
                let (firsts, of) = self.molecules();
                let m = firsts.len();
                let step = count % m;
                let at = (of[self.cursor] + if c == ')' { step } else { m - step }) % m;
                self.cursor = firsts[at];
            }
            Some('x') => self.operate('d', "line", given),
            Some('D') => self.operate('d', "$", None),
            Some('C') => self.operate('c', "$", None),
            Some('Y') => self.operate('y', "line", given),
            Some('p') => {
                let r = self.paste(times.min(100));
                self.report(r);
            }
            Some(' ') if n > 0 => self.toggle(self.cursor),
            Some('[') => self.nudge(-turns, false),
            Some(']') => self.nudge(turns, false),
            Some('{') => self.nudge(-turns, true),
            Some('}') => self.nudge(turns, true),
            Some('m') => self.cycle_mode(),
            Some('v') => match edit::measure(self.frame(), &self.selection) {
                Some(x) => {
                    self.playing = false;
                    self.open_prompt(PromptKind::Command, &format!("value {x:.3}"));
                }
                None => self.fail("choose 2, 3 or 4 atoms first"),
            },
            // The answer is meant for the frame seen now.
            Some('e') => {
                self.playing = false;
                self.open_prompt(PromptKind::Command, "element ");
            }
            Some('r') => {
                self.playing = false;
                self.open_prompt(PromptKind::Command, "replace ");
            }
            Some('a') => {
                let r = self.add_h(count.min(12));
                self.report(r);
            }
            Some('A') => self.command("fillh"),
            Some('i') => {
                self.draw = !self.draw;
                let name = self.piece_name.clone();
                self.info(if self.draw {
                    format!("draw tool: {name} (click or Enter places it)")
                } else {
                    "choose tool".into()
                });
            }
            Some('u') => (0..times).for_each(|_| self.history(true)),
            Some('<') => self.step_frames(false, count),
            Some('>') => self.step_frames(true, count),
            Some('P') => {
                self.playing = !self.playing && self.frames.len() > 1;
                self.last_tick = Instant::now();
            }
            Some('B') => {
                self.bounce = !self.bounce;
                let state = if self.bounce { "on" } else { "off" };
                self.info(format!("back and forth: {state}"));
            }
            Some('s') => {
                self.needs_fit = true;
                self.look = match self.look {
                    Look::BallStick => Look::Spacefill,
                    Look::Spacefill => Look::Ascii,
                    Look::Ascii => Look::BallStick,
                };
            }
            Some(_) => {}
            None => match key.code {
                KeyCode::F(1) => self.help = Some(0),
                KeyCode::Tab if n > 0 => self.cursor = (self.cursor + count % n) % n,
                KeyCode::BackTab if n > 0 => self.cursor = (self.cursor + n - count % n) % n,
                KeyCode::Delete => {
                    let r = self.delete(Vec::new());
                    self.report(r);
                }
                KeyCode::Enter => {
                    if self.draw {
                        self.place(None);
                    } else if n > 0 {
                        self.toggle(self.cursor);
                    }
                }
                KeyCode::Esc => {
                    if self.selection.is_empty() {
                        self.draw = false;
                    }
                    self.selection.clear();
                    self.playing = false;
                }
                _ => {}
            },
        }
    }

    fn goto(&mut self, i: usize) {
        self.cursor = i.min(self.natoms().saturating_sub(1));
    }

    fn cycle_labels(&mut self) {
        self.labels = match self.labels {
            Labels::ElementNumber => Labels::Element,
            Labels::Element => Labels::Number,
            Labels::Number => Labels::None,
            Labels::None => Labels::ElementNumber,
        };
    }

    pub fn mouse(&mut self, m: MouseEvent) {
        if self.help.is_some() || self.prompt.is_some() {
            return;
        }
        let a = self.area;
        let inside = m.column >= a.x && m.row >= a.y && m.column < a.right() && m.row < a.bottom();
        match m.kind {
            MouseEventKind::ScrollUp => self.zoom(1.1),
            MouseEventKind::ScrollDown => self.zoom(1.0 / 1.1),
            MouseEventKind::Down(button) if inside => {
                self.drag = Some(Drag {
                    last: (m.column, m.row),
                    moved: false,
                    pan: button != MouseButton::Left || m.modifiers.contains(KeyModifiers::SHIFT),
                });
            }
            MouseEventKind::Drag(_) => {
                let Some(drag) = &mut self.drag else { return };
                let dx = f64::from(m.column) - f64::from(drag.last.0);
                let dy = f64::from(m.row) - f64::from(drag.last.1);
                if dx == 0.0 && dy == 0.0 {
                    return;
                }
                drag.last = (m.column, m.row);
                drag.moved = true;
                if drag.pan {
                    self.camera.pan.0 += dx * 2.0;
                    self.camera.pan.1 += dy * 4.0;
                } else {
                    self.rotate(v3(0.0, 1.0, 0.0), dx * 3.0);
                    self.rotate(v3(1.0, 0.0, 0.0), dy * 6.0);
                }
            }
            MouseEventKind::Up(button) => {
                let Some(drag) = self.drag.take() else { return };
                if drag.moved || button != MouseButton::Left || !inside {
                    return;
                }
                self.quit_armed = false;
                let (col, row) = (m.column - a.x, m.row - a.y);
                match view::pick(&self.spots, col, row).filter(|&i| i < self.natoms()) {
                    Some(i) if self.draw => {
                        self.cursor = i;
                        self.selection = vec![i];
                    }
                    Some(i) => self.toggle(i),
                    None if self.draw => self.place(Some((col, row))),
                    None => {}
                }
            }
            _ => {}
        }
    }
}

/// `2d3w` acts on six atoms.
fn combined(p: &Pending) -> Option<usize> {
    match (p.before, p.count) {
        (None, None) => None,
        (a, b) => Some(
            a.unwrap_or(1)
                .saturating_mul(b.unwrap_or(1))
                .min(vi::MAX_COUNT),
        ),
    }
}

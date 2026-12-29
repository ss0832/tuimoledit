// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! The parts of the vi-like interface that need no editor state: line ranges,
//! atom search and Tab completion.

use std::path::PathBuf;

use crate::element;
use crate::groups::{GROUPS, LINKERS};
use crate::ligand::{GEOMETRIES, LIGANDS};
use crate::mol::Atom;

type Res<T> = Result<T, String>;

/// Largest repeat count of a normal-mode command.
pub const MAX_COUNT: usize = 99_999;

/// Split a leading ex range off a command line. Addresses are atom numbers,
/// `.` (cursor), `$` (last), each with an optional `+n` or `-n`; `%` is all.
/// Returns zero-based inclusive bounds and the rest of the line.
pub fn split_range(line: &str, cursor: usize, n: usize) -> Res<(Option<(usize, usize)>, &str)> {
    let end = line
        .find(|c: char| !(c.is_ascii_digit() || ".$%+-, ".contains(c)))
        .unwrap_or(line.len());
    let (range, rest) = line.split_at(end);
    let range: String = range.chars().filter(|c| *c != ' ').collect();
    if range.is_empty() {
        return Ok((None, rest));
    }
    if n == 0 {
        return Err("the structure is empty".into());
    }
    let address = |s: &str| -> Res<usize> {
        let bad = || format!("bad address {s:?} (atoms 1 to {n})");
        let cut = s.find(['+', '-']).unwrap_or(s.len());
        let (base, offsets) = s.split_at(cut);
        let mut at: i64 = match base {
            "" | "." => cursor as i64 + 1,
            "$" => n as i64,
            _ => base.parse().map_err(|_| bad())?,
        };
        let mut offsets = offsets;
        while let Some(sign) = offsets.chars().next() {
            let tail = &offsets[1..];
            let stop = tail.find(['+', '-']).unwrap_or(tail.len());
            let step: i64 = match &tail[..stop] {
                "" => 1,
                d => d.parse().map_err(|_| bad())?,
            };
            at = at.saturating_add(if sign == '-' { -step } else { step });
            offsets = &tail[stop..];
        }
        if at < 1 || at > n as i64 {
            return Err(bad());
        }
        Ok(at as usize - 1)
    };
    let bounds = if range == "%" {
        (0, n - 1)
    } else {
        match range.split_once(',') {
            Some((a, b)) => (address(a)?, address(b)?),
            None => {
                let a = address(&range)?;
                (a, a)
            }
        }
    };
    if bounds.0 > bounds.1 {
        return Err("backwards range".into());
    }
    Ok((Some(bounds), rest))
}

/// Atoms matching a `/` pattern: an element (`Cl`), a label (`C12`) or an
/// atom number (`12`).
pub fn search(atoms: &[Atom], pattern: &str) -> Res<Vec<usize>> {
    let p = pattern.trim();
    let digits = p.find(|c: char| c.is_ascii_digit()).unwrap_or(p.len());
    let (name, number) = p.split_at(digits);
    let z = element::SYMBOLS
        .iter()
        .position(|s| s.eq_ignore_ascii_case(name));
    let number: Option<usize> = if number.is_empty() {
        None
    } else {
        Some(number.parse().map_err(|_| format!("bad pattern {p:?}"))?)
    };
    if (!name.is_empty() && z.is_none()) || p.is_empty() {
        return Err(format!("bad pattern {p:?}: an element, C12 or 12"));
    }
    Ok(atoms
        .iter()
        .enumerate()
        .filter(|(i, a)| {
            z.is_none_or(|z| usize::from(a.z) == z) && number.is_none_or(|k| k == i + 1)
        })
        .map(|(i, _)| i)
        .collect())
}

pub const COMMANDS: &[&str] = &[
    "add",
    "addh",
    "angle",
    "atom",
    "cell",
    "charge",
    "choose",
    "contract",
    "delete",
    "dihedral",
    "dist",
    "draw",
    "element",
    "excise",
    "fill",
    "fillh",
    "fit",
    "fps",
    "frame",
    "goto",
    "groups",
    "help",
    "insert",
    "ligand",
    "ligands",
    "linkers",
    "mode",
    "mult",
    "open",
    "pal",
    "paste",
    "pbc",
    "play",
    "quit",
    "redo",
    "replace",
    "reset",
    "rotate",
    "select",
    "set",
    "stop",
    "supercell",
    "undo",
    "unwrap",
    "value",
    "wframe",
    "wq",
    "wrap",
    "write",
    "yank",
    "zoom",
];

const SETTINGS: &[&str] = &[
    "axes",
    "bounce",
    "color",
    "fill",
    "fps=",
    "labels=element",
    "labels=full",
    "labels=none",
    "labels=number",
    "noaxes",
    "nobounce",
    "nocolor",
    "nofill",
    "style=ascii",
    "style=ball",
    "style=space",
];

/// `~/x` is `x` in the home directory.
pub(crate) fn expand_home(path: &str) -> PathBuf {
    let home = std::env::var_os("HOME").filter(|h| !h.is_empty());
    match (path.strip_prefix("~/"), home) {
        (Some(rest), Some(home)) => PathBuf::from(home).join(rest),
        _ => PathBuf::from(path),
    }
}

fn paths(word: &str) -> Vec<String> {
    let (dir, stem) = match word.rfind(['/', std::path::MAIN_SEPARATOR]) {
        Some(i) => word.split_at(i + 1),
        None => ("", word),
    };
    let read = std::fs::read_dir(if dir.is_empty() {
        PathBuf::from(".")
    } else {
        expand_home(dir)
    });
    let Ok(entries) = read else {
        return Vec::new();
    };
    let mut out: Vec<String> = entries
        .flatten()
        .filter_map(|e| {
            let name = e.file_name().into_string().ok()?;
            let visible = !name.starts_with('.') || stem.starts_with('.');
            if !name.starts_with(stem) || !visible || name.chars().any(char::is_control) {
                return None;
            }
            let slash = if e.path().is_dir() { "/" } else { "" };
            Some(format!("{dir}{name}{slash}"))
        })
        .take(500)
        .collect();
    out.sort();
    out
}

/// Candidates for the last word of a command line, and where that word starts.
pub fn complete(line: &str) -> (usize, Vec<String>) {
    // A range may precede the command name.
    let body = line.trim_start_matches(|c: char| c.is_ascii_digit() || ".$%+-, ".contains(c));
    let offset = line.len() - body.len();
    let Some(space) = body.find(' ') else {
        let found = COMMANDS
            .iter()
            .filter(|c| c.starts_with(body))
            .map(|c| c.to_string())
            .collect();
        return (offset, found);
    };
    let command = body[..space].trim_end_matches('!');
    let start = offset + body.rfind(' ').unwrap_or(space) + 1;
    let word = &line[start..];
    let pieces = || {
        GROUPS
            .iter()
            .map(|g| g.name)
            .chain(["B", "C", "N", "O", "P", "S", "Si"])
    };
    let of = |list: Vec<&str>| -> Vec<String> {
        list.into_iter()
            .filter(|c| c.starts_with(word))
            .map(String::from)
            .collect()
    };
    let found = match command {
        "w" | "write" | "wq" | "x" | "wframe" | "open" | "e" => {
            // A file name may contain blanks: it is the whole rest of the line.
            let start = line.len() - body[space..].trim_start().len();
            return (start, paths(&line[start..]));
        }
        "set" => of(SETTINGS.to_vec()),
        "add" | "replace" | "r" | "pal" | "palette" => of(pieces().collect()),
        "element" | "el" => of(element::SYMBOLS[1..].to_vec()),
        "insert" | "contract" | "resize" => of(LINKERS.iter().map(|l| l.name).collect()),
        "excise" => of(vec!["double", "single", "triple"]),
        "fillh" => of(vec!["all"]),
        "rotate" | "rot" => of(vec!["x", "y", "z"]),
        "fill" => of(vec!["off", "on"]),
        "ligand" => match word.strip_prefix("geom=") {
            Some(g) => GEOMETRIES
                .iter()
                .filter(|c| c.starts_with(g))
                .map(|c| format!("geom={c}"))
                .collect(),
            None => of(LIGANDS
                .iter()
                .map(|l| l.0)
                .chain(["ox", "geom=", "vacant=", "metal=", "remove="])
                .collect()),
        },
        _ => Vec::new(),
    };
    (start, found)
}

/// The longest prefix all candidates share.
pub fn common_prefix(words: &[String]) -> &str {
    let Some(first) = words.first() else {
        return "";
    };
    let mut len = first.len();
    for w in &words[1..] {
        len = first
            .char_indices()
            .zip(w.chars())
            .take_while(|((_, a), b)| a == b)
            .last()
            .map_or(0, |((i, a), _)| i + a.len_utf8())
            .min(len);
    }
    &first[..len]
}

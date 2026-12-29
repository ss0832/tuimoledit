// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Gaussian and ORCA input files, and what a file says beside each atom that
//! has to come back when it is saved (of a POSCAR too).

use std::fmt::Write;

use super::molfile::Record;
use super::{atom, checked_state, converted, full_state, note, number, state_line, title, Res};
use crate::element;
use crate::geom::{v3, Vec3};
use crate::mol::{Atom, Frame};

/// Route of a Gaussian input made from scratch.
const ROUTE: &str = "# hf/3-21g";
const KEYWORDS: &str = "! B3LYP def2-SVP";

/// What surrounds the structure in a Gaussian or ORCA input, so that saving
/// keeps the settings of the calculation; and what stands beside each atom
/// there or in a POSCAR (freeze flags, ONIOM layers, force-field types, ghost
/// marks).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Template {
    kind: Kind,
    head: String,
    tail: String,
    /// What stood beside each atom; `None` for an atom that is not from the
    /// file.
    atoms: Vec<Option<Beside>>,
    /// `atoms` has been matched to the atoms about to be written.
    matched: bool,
    /// A link atom was bonded to an atom that has since gone.
    lost_link: bool,
    /// The POSCAR has more after the positions (velocities).
    more: bool,
    /// The coordinates of the input are in bohr.
    bohr: bool,
    /// What the charge line of an ONIOM input says after charge and
    /// multiplicity: those of the model system.
    model_charges: String,
    /// Of a mol or SDF file, for every structure in it.
    records: Vec<Record>,
}

/// One bohr in Angstrom.
const BOHR: f64 = 0.529_177_210_903;

/// Whether the route of a Gaussian input, or the keywords of an ORCA input,
/// give the coordinates in bohr.
fn in_bohr(lines: &[&str], kind: Kind) -> bool {
    let mut words = String::new();
    if kind == Kind::Gaussian {
        // The route runs from the line with # to the next blank line.
        let start = lines.iter().position(|l| l.trim_start().starts_with('#'));
        for l in lines.iter().skip(start.unwrap_or(lines.len())) {
            if l.trim().is_empty() {
                break;
            }
            words.push_str(l);
            words.push(' ');
        }
        let route = words.to_ascii_lowercase();
        // units=au, units=(bohr,rad), units(au)
        route.match_indices("units").any(|(i, _)| {
            let rest = route[i + 5..].trim_start_matches([' ', '=', '(']);
            let options = rest.split([')', ' ', '/']).next().unwrap_or("");
            options.split(',').any(|o| matches!(o, "au" | "bohr"))
        })
    } else {
        lines
            .iter()
            .map(|l| l.split('#').next().unwrap_or("").trim())
            .filter(|l| l.starts_with('!'))
            .flat_map(|l| l[1..].split_whitespace())
            .any(|w| w.eq_ignore_ascii_case("bohrs"))
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum Kind {
    #[default]
    Gaussian,
    Orca,
    Poscar,
    Mol,
}

/// What an atom line says besides element and position.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
struct Beside {
    z: u8,
    label: String,
    /// A freeze flag, or the flags of selective dynamics: they are about the
    /// place, whatever element sits there.
    flag: String,
    tail: String,
}

impl Beside {
    /// The ONIOM layer, which every atom of such an input has.
    fn layer(&self, kind: Kind) -> &str {
        self.tail
            .split(' ')
            .next()
            .filter(|w| kind == Kind::Gaussian && matches!(*w, "H" | "M" | "L"))
            .unwrap_or("")
    }

    /// Whether the label or what follows says more than the element.
    fn marked(&self) -> bool {
        !self.tail.is_empty() || self.label.contains(['-', '(', ':'])
    }

    /// Whether writing just the element `z` here would lose something.
    fn lost_on(&self, z: u8, kind: Kind) -> bool {
        self.z != z && (self.label.contains(['-', '(', ':']) || self.tail != self.layer(kind))
    }
}

impl Template {
    /// The surroundings of the structure in `text`, if it is such a file.
    pub fn of(format: super::Format, text: &str) -> Option<Template> {
        let lines: Vec<&str> = text.lines().collect();
        let block = |l: &[&str]| l.iter().map(|x| format!("{x}\n")).collect::<String>();
        match format {
            super::Format::Gjf => {
                let title = sections(&lines)?.0;
                let mut charge = skip_to_blank(&lines, title) + 1;
                while lines
                    .get(charge)
                    .is_some_and(|l| l.trim_start().starts_with('!'))
                {
                    charge += 1;
                }
                let end = skip_to_blank(&lines, charge + 1);
                let inside = lines.get(charge + 1..end).unwrap_or(&[]);
                let inside = inside.iter().copied().filter(|l| !is_vector(l));
                Some(Template {
                    head: block(&lines[..title]),
                    tail: block(lines.get(end..).unwrap_or(&[])),
                    atoms: beside(inside, Kind::Gaussian),
                    bohr: in_bohr(&lines, Kind::Gaussian),
                    model_charges: lines
                        .get(charge)
                        .map(|l| words(l).iter().skip(2).map(|w| format!(" {w}")).collect())
                        .unwrap_or_default(),
                    ..Template::default()
                })
            }
            super::Format::Orca => {
                let start = lines.iter().position(|l| is_orca_block(l))?;
                let end = lines[start + 1..]
                    .iter()
                    .position(|l| l.trim().starts_with('*'))
                    .map_or(lines.len(), |k| start + 2 + k);
                let inside = lines[start + 1..]
                    .iter()
                    .copied()
                    .take_while(|l| !l.trim().starts_with('*'));
                Some(Template {
                    kind: Kind::Orca,
                    head: block(&lines[..start]),
                    tail: block(lines.get(end..).unwrap_or(&[])),
                    atoms: beside(inside, Kind::Orca),
                    bohr: in_bohr(&lines, Kind::Orca),
                    ..Template::default()
                })
            }
            super::Format::Poscar => {
                let parsed = super::poscar::parse(&lines).ok()?;
                let atoms = parsed
                    .atoms
                    .iter()
                    .zip(parsed.flags)
                    .map(|(a, flag)| {
                        Some(Beside {
                            z: a.z,
                            flag,
                            ..Beside::default()
                        })
                    })
                    .collect();
                Some(Template {
                    kind: Kind::Poscar,
                    atoms,
                    more: parsed.more,
                    ..Template::default()
                })
            }
            super::Format::Mol | super::Format::Sdf => Some(Template {
                kind: Kind::Mol,
                records: super::molfile::records(&lines).ok()?,
                ..Template::default()
            }),
            _ => None,
        }
    }

    /// What was kept of the structure written as number `k`.
    pub(super) fn record<'a>(
        template: Option<&'a Template>,
        k: usize,
        f: &Frame,
        notes: &mut Vec<&'static str>,
    ) -> Option<&'a Record> {
        let t = template.filter(|t| t.kind == Kind::Mol)?;
        let r = t.records.get(k)?;
        // Nothing says which atoms were removed: do not guess.
        if !t.matched && f.atoms.len() < r.atoms.len() {
            note(
                notes,
                "atoms were removed: charges and isotopes are not kept",
            );
            return None;
        }
        Some(r)
    }

    /// The unit of the coordinates in Angstrom.
    fn unit(&self) -> f64 {
        if self.bohr {
            BOHR
        } else {
            1.0
        }
    }

    /// Match what stood beside the atoms of the file to the atoms of now:
    /// `origin` gives for each of them the number it had in the file.
    pub(crate) fn matched(&self, written: &[(usize, Vec<Option<usize>>)]) -> Self {
        if self.kind == Kind::Mol {
            let record = |(k, origin): &(usize, Vec<Option<usize>>)| {
                let r = self.records.get(*k)?;
                let atoms = origin
                    .iter()
                    .map(|o| o.and_then(|i| r.atoms.get(i).copied().flatten()))
                    .collect();
                Some(Record {
                    atoms,
                    data: r.data.clone(),
                    // Only as long as the atoms are those of the file.
                    table: r.table.clone().filter(|t| {
                        origin.len() == t.atoms.len()
                            && origin.iter().enumerate().all(|(i, o)| *o == Some(i))
                    }),
                    had_bonds: r.had_bonds,
                })
            };
            return Template {
                kind: Kind::Mol,
                records: written.iter().filter_map(record).collect(),
                matched: true,
                ..Template::default()
            };
        }
        // The other kinds hold one structure.
        let origin = written.first().map_or(&[][..], |w| &w.1);
        let mut now = vec![None; self.atoms.len()];
        for (j, o) in origin.iter().enumerate() {
            if let Some(slot) = o.and_then(|i| now.get_mut(i)) {
                *slot = Some(j);
            }
        }
        let mut lost_link = false;
        let atoms = origin
            .iter()
            .map(|o| {
                let mut b = o.and_then(|i| self.atoms.get(i)).cloned().flatten()?;
                // "layer link-atom number [scales]": the number is that of an atom.
                let mut words: Vec<String> = b.tail.split(' ').map(String::from).collect();
                let link = (!b.layer(self.kind).is_empty())
                    .then(|| words.get(2)?.parse::<usize>().ok())
                    .flatten();
                if let Some(k) = link {
                    match now.get(k.wrapping_sub(1)).copied().flatten() {
                        Some(j) => words[2] = (j + 1).to_string(),
                        None => {
                            words.truncate(2);
                            lost_link = true;
                        }
                    }
                    b.tail = words.join(" ");
                }
                Some(b)
            })
            .collect();
        Template {
            atoms,
            matched: true,
            lost_link,
            ..self.clone()
        }
    }

    /// What stands beside each atom of `f`, saying what cannot be kept.
    fn beside(&self, f: &Frame, notes: &mut Vec<&'static str>) -> &[Option<Beside>] {
        let kind = self.kind;
        let any = |of: fn(&Beside) -> bool| self.atoms.iter().flatten().any(of);
        let flagged = any(|b| !b.flag.is_empty());
        // Nothing says which atoms were removed: do not guess.
        if !self.matched && f.atoms.len() < self.atoms.len() {
            if flagged || any(Beside::marked) {
                note(
                    notes,
                    "atoms were removed: flags, layers and marks are not kept",
                );
            }
            return &[];
        }
        let changed =
            |(b, a): (&Option<Beside>, &Atom)| b.as_ref().is_some_and(|b| b.lost_on(a.z, kind));
        if self.atoms.iter().zip(&f.atoms).any(changed) {
            note(
                notes,
                "types, marks and options of changed elements are not kept",
            );
        }
        let new = f.atoms.len() > self.atoms.len() || self.atoms.iter().any(Option::is_none);
        if new && kind == Kind::Poscar && flagged {
            note(notes, "new atoms are free to move (selective dynamics)");
        } else if new && (flagged || any(|b| !b.tail.is_empty())) {
            note(notes, "new atoms have no freeze flag or layer");
        }
        if self.lost_link {
            note(notes, "a link atom lost the atom it was bonded to");
        }
        &self.atoms
    }

    /// The flags of selective dynamics of each atom of `f`, if there are any.
    pub(super) fn selective(
        template: Option<&Template>,
        f: &Frame,
        notes: &mut Vec<&'static str>,
    ) -> Option<Vec<String>> {
        let t = template.filter(|t| t.kind == Kind::Poscar)?;
        if t.more {
            note(notes, "velocities are not kept");
        }
        let beside = t.beside(f, notes);
        if beside.iter().flatten().all(|b| b.flag.is_empty()) {
            return None;
        }
        let flags = |i: usize| {
            let own = beside.get(i).and_then(Option::as_ref);
            own.map(|b| b.flag.as_str())
                .filter(|f| !f.is_empty())
                .unwrap_or("T T T")
                .to_string()
        };
        Some((0..f.atoms.len()).map(flags).collect())
    }
}

/// One atom line of either input.
struct AtomLine<'a> {
    label: &'a str,
    flag: &'a str,
    xyz: [&'a str; 3],
    tail: Vec<&'a str>,
}

/// The words of a Gaussian atom line. Blanks and commas separate them, but not
/// inside brackets: `C(Iso=13,Spin=1) 0 0 0` is four words.
fn words(line: &str) -> Vec<&str> {
    let mut out = Vec::new();
    let (mut start, mut depth) = (None, 0_usize);
    for (i, c) in line.char_indices() {
        match c {
            '(' => depth += 1,
            ')' => depth = depth.saturating_sub(1),
            _ => {}
        }
        if depth == 0 && (c == ',' || c.is_whitespace()) {
            if let Some(s) = start.take() {
                out.push(&line[s..i]);
            }
        } else if start.is_none() {
            start = Some(i);
        }
    }
    out.extend(start.map(|s| &line[s..]));
    out
}

/// `None` if the line is not a Cartesian atom line.
fn gaussian_atom(line: &str) -> Option<AtomLine<'_>> {
    // A comment runs from ! to the end of the line.
    let (code, comment) = line.split_at(line.find('!').unwrap_or(line.len()));
    let f = words(code);
    // ONIOM marks the layer of an atom after its position.
    let layered = f.len() >= 5
        && matches!(f[4], "H" | "M" | "L")
        && f[1..4].iter().all(|x| number(x).is_ok());
    let (flag, at) = match f.len() {
        4 => ("", 1),
        _ if layered => ("", 1),
        // A freeze flag; Z-matrix references are never 0 or -1.
        n if n >= 5 && matches!(f[1], "0" | "-1") => (f[1], 2),
        _ => return None,
    };
    Some(AtomLine {
        label: f[0],
        flag,
        xyz: [f[at], f[at + 1], f[at + 2]],
        tail: f[at + 3..]
            .iter()
            .copied()
            .chain((!comment.is_empty()).then(|| comment.trim_end()))
            .collect(),
    })
}

/// `None` if the line is too short to be an atom line.
fn orca_atom(line: &str) -> Option<AtomLine<'_>> {
    // A comment runs from # to the end of the line.
    let (code, comment) = line.split_at(line.find('#').unwrap_or(line.len()));
    let f: Vec<&str> = code.split_whitespace().collect();
    if f.len() < 4 {
        return None;
    }
    let mut tail = f[4..].to_vec();
    if !comment.is_empty() {
        tail.push(comment.trim_end());
    }
    Some(AtomLine {
        label: f[0],
        flag: "",
        xyz: [f[1], f[2], f[3]],
        tail,
    })
}

/// The element of a label: `C-CT--0.1`, `C(Iso=13)`, `H:` (a ghost atom).
fn element_of(label: &str, kind: Kind) -> &str {
    let marks: [char; 2] = if kind == Kind::Gaussian {
        ['-', '(']
    } else {
        [':', '(']
    };
    label.split(marks).next().unwrap_or(label)
}

/// What stands beside the atoms in these lines of the coordinate block.
fn beside<'a>(lines: impl Iterator<Item = &'a str>, kind: Kind) -> Vec<Option<Beside>> {
    lines
        .filter_map(|l| {
            let a = if kind == Kind::Gaussian {
                gaussian_atom(l)
            } else {
                orca_atom(l)
            }?;
            let z = atom(element_of(a.label, kind), &a.xyz).ok()?.z;
            Some(Some(Beside {
                z,
                label: a.label.to_string(),
                flag: a.flag.to_string(),
                tail: a.tail.join(" "),
            }))
        })
        .collect()
}

/// A translation vector among the atoms of a periodic calculation.
fn is_vector(line: &str) -> bool {
    let f = words(line.split('!').next().unwrap_or(""));
    f.first().is_some_and(|w| w.eq_ignore_ascii_case("tv")) && f.len() >= 4
}

/// The first blank line at or after `from`.
fn skip_to_blank(lines: &[&str], from: usize) -> usize {
    (from..lines.len())
        .find(|&i| lines[i].trim().is_empty())
        .unwrap_or(lines.len())
}

/// Where the title of a Gaussian input starts, and where the route ends.
fn sections(lines: &[&str]) -> Option<(usize, usize)> {
    let route = lines.iter().position(|l| l.trim_start().starts_with('#'))?;
    let end = skip_to_blank(lines, route);
    (end < lines.len()).then_some((end + 1, end))
}

pub(super) fn read_gjf(lines: &[&str]) -> Res<Vec<Frame>> {
    let (start, _) = sections(lines).ok_or("no route section (#) in Gaussian input")?;
    let end = skip_to_blank(lines, start);
    let name = lines[start..end]
        .iter()
        .map(|l| l.trim())
        .collect::<Vec<_>>()
        .join(" ");
    let mut it = lines.iter().skip(end + 1).map(|l| l.trim());
    let head = it
        .find(|l| !l.starts_with('!'))
        .ok_or("no charge/multiplicity line in Gaussian input")?
        .split('!')
        .next()
        .unwrap_or("")
        .replace(',', " ");
    let mut f = head.split_whitespace();
    let charge: i64 = f.next().and_then(|x| x.parse().ok()).ok_or("bad charge")?;
    let mult: i64 = f
        .next()
        .and_then(|x| x.parse().ok())
        .ok_or("bad multiplicity")?;
    let state = checked_state(charge, mult).ok_or("charge or multiplicity out of range")?;
    let mut atoms = Vec::new();
    // Translation vectors of periodic calculations ("Tv x y z").
    let mut vectors = Vec::new();
    for l in it.take_while(|l| !l.is_empty()) {
        if l.starts_with('!') {
            continue;
        }
        if is_vector(l) {
            let f = words(l.split('!').next().unwrap_or(""));
            let x = &f[f.len() - 3..];
            vectors.push(v3(number(x[0])?, number(x[1])?, number(x[2])?));
            continue;
        }
        let a = gaussian_atom(l)
            .ok_or_else(|| format!("only Cartesian Gaussian input is supported: {l:?}"))?;
        atoms.push(atom(element_of(a.label, Kind::Gaussian), &a.xyz)?);
    }
    if in_bohr(lines, Kind::Gaussian) {
        atoms.iter_mut().for_each(|a| a.pos = a.pos * BOHR);
        vectors.iter_mut().for_each(|v| *v = *v * BOHR);
    }
    let mut frame = converted(atoms, &name, state);
    if !vectors.is_empty() {
        let (cell, pbc) = translation_cell(&frame.atoms, &vectors)?;
        frame.cell = Some(cell);
        frame.pbc = pbc;
    }
    Ok(vec![frame])
}

/// A cell from one to three translation vectors. Missing directions become
/// wide, non-periodic vectors at right angles.
fn translation_cell(atoms: &[Atom], vectors: &[Vec3]) -> Res<([Vec3; 3], [bool; 3])> {
    if vectors.len() > 3 {
        return Err("more than three translation vectors".into());
    }
    let far = atoms.iter().map(|a| a.pos.norm()).fold(0.0, f64::max);
    let width = (far * 2.0 + 15.0).min(super::MAX_COORDINATE);
    let first = vectors[0];
    let second = vectors
        .get(1)
        .copied()
        .unwrap_or_else(|| first.any_perpendicular() * width);
    let third = vectors.get(2).copied().unwrap_or_else(|| {
        let normal = first.cross(second).unit().unwrap_or(v3(0.0, 0.0, 1.0));
        normal * width
    });
    let pbc = [true, vectors.len() > 1, vectors.len() > 2];
    Ok(([first, second, third], pbc))
}

/// The line that opens the coordinate block: `* xyz charge multiplicity`.
pub(super) fn is_orca_block(line: &str) -> bool {
    line.trim()
        .strip_prefix('*')
        .and_then(|l| l.split_whitespace().next())
        .is_some_and(|w| w.eq_ignore_ascii_case("xyz"))
}

pub(super) fn read_orca(lines: &[&str]) -> Res<Vec<Frame>> {
    let start = lines.iter().position(|l| is_orca_block(l)).ok_or_else(|| {
        let elsewhere = lines.iter().any(|l| {
            let l = l.trim().to_ascii_lowercase();
            l.starts_with('*') && l.contains("xyzfile")
        });
        if elsewhere {
            "the ORCA coordinate block names another file (xyzfile): open that one"
        } else {
            "no \"* xyz charge mult\" block in ORCA input"
        }
    })?;
    let head: Vec<&str> = lines[start]
        .split('#')
        .next()
        .unwrap_or("")
        .trim()
        .trim_start_matches('*')
        .split_whitespace()
        .skip(1)
        .collect();
    let state = state_line(&head.join(" ")).ok_or("bad charge/multiplicity in ORCA input")?;
    let mut atoms = Vec::new();
    for l in &lines[start + 1..] {
        let l = l.trim();
        if l.starts_with('*') {
            break;
        }
        if l.is_empty() || l.starts_with('#') {
            continue;
        }
        let a = orca_atom(l).ok_or_else(|| format!("expected \"element x y z\", got {l:?}"))?;
        // "H:" marks a ghost atom, "C(1)" a fragment.
        atoms.push(atom(element_of(a.label, Kind::Orca), &a.xyz)?);
    }
    if in_bohr(lines, Kind::Orca) {
        atoms.iter_mut().for_each(|a| a.pos = a.pos * BOHR);
    }
    Ok(vec![converted(atoms, "", state)])
}

/// `unit` is the length of the unit of the file in Angstrom.
fn atom_lines(s: &mut String, f: &Frame, beside: &[Option<Beside>], kind: Kind, unit: f64) {
    for (i, a) in f.atoms.iter().enumerate() {
        let symbol = if a.z == 0 { "X" } else { element::symbol(a.z) };
        let own = beside.get(i).and_then(Option::as_ref);
        let same = own.filter(|b| b.z == a.z);
        let label = same.map_or(symbol, |b| b.label.as_str());
        let _ = write!(s, "{label:<2} ");
        if let Some(flag) = own.map(|b| b.flag.as_str()).filter(|f| !f.is_empty()) {
            let _ = write!(s, "{flag:>2} ");
        }
        let p = a.pos * (1.0 / unit);
        let _ = write!(s, "{:>16.10} {:>16.10} {:>16.10}", p.x, p.y, p.z);
        let tail = same
            .map(|b| b.tail.as_str())
            .or_else(|| own.map(|b| b.layer(kind)));
        if let Some(tail) = tail.filter(|t| !t.is_empty()) {
            let _ = write!(s, "  {tail}");
        }
        s.push('\n');
    }
}

fn settings_note(f: &Frame, tail: &str, notes: &mut Vec<&'static str>) {
    if f.edited && !tail.trim().is_empty() {
        note(notes, "check atom numbers used elsewhere in the input");
    }
}

pub(super) fn write_gjf(
    f: &Frame,
    template: Option<&Template>,
    notes: &mut Vec<&'static str>,
) -> String {
    let template = template.filter(|t| t.kind == Kind::Gaussian);
    let mut s = match template {
        Some(t) => t.head.clone(),
        None => {
            note(notes, "route set to hf/3-21g: edit it");
            format!("{ROUTE}\n\n")
        }
    };
    let name = title(f);
    let (q, m) = full_state(f);
    let _ = writeln!(
        s,
        "{}\n\n{q} {m}{}",
        if name.is_empty() { "tuimoledit" } else { &name },
        template.map_or("", |t| &t.model_charges)
    );
    let beside = template.map_or(&[][..], |t| t.beside(f, notes));
    let unit = template.map_or(1.0, Template::unit);
    atom_lines(&mut s, f, beside, Kind::Gaussian, unit);
    if let Some(cell) = f.cell {
        for (v, _) in cell.iter().zip(f.pbc).filter(|(_, p)| *p) {
            let v = *v * (1.0 / unit);
            let _ = writeln!(s, "Tv {:>16.10} {:>16.10} {:>16.10}", v.x, v.y, v.z);
        }
        if f.pbc != [true; 3] {
            note(notes, "only periodic cell vectors are stored");
        }
    }
    match template {
        Some(t) => {
            settings_note(f, &t.tail, notes);
            if t.tail.is_empty() {
                s.push('\n');
            }
            s.push_str(&t.tail);
        }
        None => s.push('\n'),
    }
    s
}

pub(super) fn write_orca(
    f: &Frame,
    template: Option<&Template>,
    notes: &mut Vec<&'static str>,
) -> String {
    let template = template.filter(|t| t.kind == Kind::Orca);
    let mut s = match template {
        Some(t) => t.head.clone(),
        None => {
            note(notes, "keywords set to B3LYP def2-SVP: edit them");
            format!("{KEYWORDS}\n")
        }
    };
    if f.cell.is_some() {
        note(notes, "cell not stored");
    }
    let (q, m) = full_state(f);
    let _ = writeln!(s, "* xyz {q} {m}");
    let beside = template.map_or(&[][..], |t| t.beside(f, notes));
    atom_lines(
        &mut s,
        f,
        beside,
        Kind::Orca,
        template.map_or(1.0, Template::unit),
    );
    s.push_str("*\n");
    if let Some(t) = template {
        // Constraints name atoms by their numbers, wherever they stand.
        let geom = if t.head.to_ascii_lowercase().contains("%geom") {
            &t.head
        } else {
            &t.tail
        };
        settings_note(f, geom, notes);
        s.push_str(&t.tail);
    }
    s
}

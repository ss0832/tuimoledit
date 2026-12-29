// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Reading and writing structure files.
//!
//! The format follows the file name (extension, or `POSCAR` / `CONTCAR`);
//! without a known name it is guessed from the content.

mod cif;
mod input;
mod mol2;
mod molfile;
mod pdb;
mod poscar;
mod xyz;

use std::path::{Path, PathBuf};

use crate::element;
use crate::geom::{v3, Vec3};
use crate::mol::{Atom, Frame, Graph};

pub use input::Template;
pub use xyz::{comment_for, write_xyz};

type Res<T> = Result<T, String>;

/// Largest number of atoms taken from one file, all structures together.
const MAX_ATOMS: usize = 20_000_000;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Xyz,
    Mol,
    Sdf,
    Mol2,
    Pdb,
    Cif,
    Poscar,
    Gjf,
    Orca,
}

impl Format {
    pub const ALL: [Format; 9] = [
        Format::Xyz,
        Format::Mol,
        Format::Sdf,
        Format::Mol2,
        Format::Pdb,
        Format::Cif,
        Format::Poscar,
        Format::Gjf,
        Format::Orca,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Format::Xyz => "xyz",
            Format::Mol => "mol",
            Format::Sdf => "sdf",
            Format::Mol2 => "mol2",
            Format::Pdb => "pdb",
            Format::Cif => "cif",
            Format::Poscar => "POSCAR",
            Format::Gjf => "Gaussian input",
            Format::Orca => "ORCA input",
        }
    }

    /// The format a file name stands for.
    pub fn from_path(path: &Path) -> Option<Format> {
        let lower = |s: &std::ffi::OsStr| s.to_string_lossy().to_ascii_lowercase();
        let ext = path.extension().map(lower).unwrap_or_default();
        let by_ext = match ext.as_str() {
            "xyz" | "extxyz" => Some(Format::Xyz),
            "mol" => Some(Format::Mol),
            "sdf" | "sd" => Some(Format::Sdf),
            "mol2" => Some(Format::Mol2),
            "pdb" | "ent" => Some(Format::Pdb),
            "cif" => Some(Format::Cif),
            "vasp" | "poscar" | "contcar" => Some(Format::Poscar),
            "gjf" | "com" => Some(Format::Gjf),
            "inp" => Some(Format::Orca),
            _ => None,
        };
        by_ext.or_else(|| {
            // VASP names its files POSCAR and CONTCAR, often with a suffix.
            let name = path.file_name().map(lower)?;
            let vasp = |stem: &str| {
                name.strip_prefix(stem)
                    .is_some_and(|rest| rest.is_empty() || rest.starts_with(['.', '_', '-']))
            };
            (vasp("poscar") || vasp("contcar")).then_some(Format::Poscar)
        })
    }

    /// The format the content looks like.
    pub fn detect(text: &str) -> Format {
        let lines: Vec<&str> = text.lines().collect();
        let any = |f: &dyn Fn(&str) -> bool| lines.iter().any(|l| f(l));
        let first = lines.iter().map(|l| l.trim()).find(|l| !l.is_empty());
        // The counts line of a connection table is the fourth; its title may
        // be a number (as in PubChem files), so it is looked at first.
        let counts = lines.get(3).map(|l| l.trim_end());
        if counts.is_some_and(|l| l.ends_with("V2000") || l.ends_with("V3000")) {
            Format::Sdf
        } else if poscar::looks_like(&lines) {
            // Before the others: its first line is free text, whatever it says.
            Format::Poscar
        } else if first.is_some_and(|l| l.parse::<usize>().is_ok()) {
            Format::Xyz
        } else if any(&|l| l.trim().starts_with("@<TRIPOS>")) {
            Format::Mol2
        } else if any(&|l| input::is_orca_block(l)) {
            Format::Orca
        } else if any(&|l| l.starts_with("data_")) && any(&|l| l.contains("_atom_site")) {
            Format::Cif
        } else if any(&|l| (l.starts_with("ATOM  ") || l.starts_with("HETATM")) && l.len() >= 54) {
            Format::Pdb
        } else if any(&|l| l.starts_with('#')) {
            Format::Gjf
        } else {
            Format::Xyz
        }
    }
}

/// The bytes of a file. Only what has an end is read: a directory, a named
/// pipe or a device such as /dev/zero is refused.
pub fn load(path: &Path) -> Res<Vec<u8>> {
    let kind = std::fs::metadata(path).map_err(|e| e.to_string())?;
    if !kind.is_file() {
        return Err("not a regular file".into());
    }
    std::fs::read(path).map_err(|e| e.to_string())
}

/// UTF-8 (with or without BOM) or UTF-16 with BOM, as Windows PowerShell may write.
pub fn decode(bytes: &[u8]) -> Res<String> {
    let utf16 = |rest: &[u8], le: bool| {
        if !rest.len().is_multiple_of(2) {
            return Err("broken UTF-16 text".to_string());
        }
        let units = rest.as_chunks::<2>().0.iter().map(|&c| {
            if le {
                u16::from_le_bytes(c)
            } else {
                u16::from_be_bytes(c)
            }
        });
        char::decode_utf16(units)
            .collect::<Result<String, _>>()
            .map_err(|_| "broken UTF-16 text".to_string())
    };
    let text = match bytes {
        [0xff, 0xfe, rest @ ..] => utf16(rest, true)?,
        [0xfe, 0xff, rest @ ..] => utf16(rest, false)?,
        [0xef, 0xbb, 0xbf, rest @ ..] => String::from_utf8_lossy(rest).into_owned(),
        _ => String::from_utf8_lossy(bytes).into_owned(),
    };
    if text.contains('\0') {
        return Err("binary data, not a structure file".into());
    }
    // Classic Mac line endings.
    if text.contains('\r') && !text.contains('\n') {
        return Ok(text.replace('\r', "\n"));
    }
    Ok(text)
}

/// Read every structure of `text`. The format is taken from `name`, else
/// from the content.
pub fn read(text: &str, name: &str) -> Res<Vec<Frame>> {
    let format = Format::from_path(Path::new(name)).unwrap_or_else(|| Format::detect(text));
    read_as(text, format)
}

pub fn read_as(text: &str, format: Format) -> Res<Vec<Frame>> {
    let lines: Vec<&str> = text.lines().collect();
    let frames = match format {
        Format::Xyz => xyz::read(&lines)?,
        Format::Mol | Format::Sdf => molfile::read(&lines)?,
        Format::Mol2 => mol2::read(&lines)?,
        Format::Pdb => pdb::read(&lines)?,
        Format::Cif => cif::read(text)?,
        Format::Poscar => poscar::read(&lines)?,
        Format::Gjf => input::read_gjf(&lines)?,
        Format::Orca => input::read_orca(&lines)?,
    };
    // An xyz file may say that it has none; an input without them takes its
    // geometry from elsewhere (geom=check).
    let input = matches!(format, Format::Gjf | Format::Orca);
    if frames.is_empty() || (input && frames.iter().all(|f| f.atoms.is_empty())) {
        return Err("no atoms found".into());
    }
    check_size(&frames)?;
    Ok(frames)
}

/// The largest coordinate (in Å, either sign) a structure may hold.
pub(crate) const MAX_COORDINATE: f64 = 9_999_999.0;

/// The largest number read from a file: room for `MAX_COORDINATE` in bohr.
const MAX_NUMBER: f64 = 2e7;

/// What is read can be written and what is written can be read: both sides
/// have the same limits on the number of atoms and on their positions.
fn check_size(frames: &[Frame]) -> Res<()> {
    if frames.iter().map(|f| f.atoms.len()).sum::<usize>() > MAX_ATOMS {
        return Err(format!("more than {MAX_ATOMS} atoms"));
    }
    let within = |v: &Vec3| [v.x, v.y, v.z].iter().all(|x| x.abs() <= MAX_COORDINATE);
    let fits = frames
        .iter()
        .all(|f| f.atoms.iter().all(|a| within(&a.pos)) && f.cell.iter().flatten().all(within));
    if !fits {
        return Err("atoms or a cell out of range (beyond 9999999 Å)".into());
    }
    Ok(())
}

/// The text of a file and what it could not keep.
#[derive(Debug)]
pub struct Written {
    pub text: String,
    pub notes: Vec<&'static str>,
}

/// Write `frames` in a format. `template` keeps what a frame does not hold of
/// the file read: settings of a calculation, flags, charges and data fields.
pub fn write(format: Format, frames: &[Frame], template: Option<&Template>) -> Res<Written> {
    if frames.iter().all(|f| f.atoms.is_empty()) {
        return Err("nothing to save".into());
    }
    let single = matches!(
        format,
        Format::Mol | Format::Poscar | Format::Gjf | Format::Orca
    );
    if single && frames.len() > 1 {
        return Err(format!(
            "{} holds one structure: use :wframe FILE",
            format.name()
        ));
    }
    check_size(frames)?;
    let mut notes = Vec::new();
    let text = match format {
        Format::Xyz => write_xyz(frames),
        Format::Mol => molfile::write(frames, false, template, &mut notes),
        Format::Sdf => molfile::write(frames, true, template, &mut notes),
        Format::Mol2 => mol2::write(frames, &mut notes),
        Format::Pdb => pdb::write(frames, &mut notes)?,
        Format::Cif => cif::write(frames, &mut notes)?,
        Format::Poscar => poscar::write(&frames[0], template, &mut notes)?,
        Format::Gjf => input::write_gjf(&frames[0], template, &mut notes),
        Format::Orca => input::write_orca(&frames[0], template, &mut notes),
    };
    // The cell is turned and the numbers rounded on the way: an atom at the
    // very edge of the range may end up beyond it.
    let far = |f: &Frame| f.atoms.iter().any(|a| a.pos.norm() > MAX_COORDINATE / 10.0);
    if matches!(format, Format::Pdb | Format::Cif | Format::Poscar) && frames.iter().any(far) {
        read_as(&text, format)?;
    }
    Ok(Written { text, notes })
}

fn number(s: &str) -> Res<f64> {
    let parsed = s.parse::<f64>().or_else(|_| {
        // Fortran writes exponents with D.
        s.replace(['D', 'd'], "e").parse()
    });
    let x: f64 = parsed.map_err(|_| format!("not a number: {s:?}"))?;
    if x.is_finite() && x.abs() < MAX_NUMBER {
        Ok(x)
    } else {
        Err(format!("number out of range: {s:?}"))
    }
}

/// An atom label of a file: symbol, label such as "C12", atomic number, or one
/// of the usual stand-ins (D and T for hydrogen; * and Du for dummies).
fn element_of(label: &str) -> Res<u8> {
    let name = label.trim_end_matches(|c: char| c.is_ascii_digit());
    if name.eq_ignore_ascii_case("d") || name.eq_ignore_ascii_case("t") {
        return Ok(1);
    }
    if matches!(name, "*" | "Du" | "LP" | "Xx") {
        return Ok(0);
    }
    element::parse(label).ok_or_else(|| format!("unknown element: {label:?}"))
}

fn atom(label: &str, xyz: &[&str]) -> Res<Atom> {
    Ok(Atom {
        z: element_of(label)?,
        pos: v3(number(xyz[0])?, number(xyz[1])?, number(xyz[2])?),
    })
}

/// The largest charge (either sign) and multiplicity a structure may have.
pub const STATE_LIMIT: u32 = 1000;

/// Charge and multiplicity within sensible bounds.
fn checked_state(q: i64, m: i64) -> Option<(i32, u32)> {
    let limit = i64::from(STATE_LIMIT);
    ((-limit..=limit).contains(&q) && (1..=limit).contains(&m)).then_some((q as i32, m as u32))
}

/// `charge multiplicity` on a line of its own.
fn state_line(s: &str) -> Option<(i32, u32)> {
    let f: Vec<&str> = s.split_whitespace().collect();
    if f.len() != 2 {
        return None;
    }
    checked_state(f[0].parse().ok()?, f[1].parse().ok()?)
}

/// `charge=1 multiplicity=2` anywhere in a comment.
fn state_words(s: &str) -> Option<(Option<i64>, Option<i64>)> {
    let (mut q, mut m) = (None, None);
    // Some programs write whole numbers as -1.0.
    let whole = |v: &str| {
        let x = v.parse::<f64>().ok().filter(|x| x.abs() < 1e9)?;
        (x.fract() == 0.0).then_some(x as i64)
    };
    for w in words(s) {
        if let Some(v) = value_of(&w, "charge") {
            q = whole(v);
        } else if let Some(v) = value_of(&w, "multiplicity").or_else(|| value_of(&w, "mult")) {
            m = whole(v);
        }
    }
    (q.is_some() || m.is_some()).then_some((q, m))
}

/// The state a comment announces, the multiplicity fitted to the atoms when
/// it is not given.
fn state_of(comment: &str, atoms: &[Atom]) -> Option<(i32, u32)> {
    state_line(comment).or_else(|| {
        let (q, m) = state_words(comment)?;
        let q = q.unwrap_or(0);
        let fitted = fit_multiplicity(atoms, i32::try_from(q).ok()?, 1);
        checked_state(q, m.unwrap_or(i64::from(fitted)))
    })
}

/// Multiplicity of the lowest spin that fits the electron count.
pub fn fit_multiplicity(atoms: &[Atom], charge: i32, wanted: u32) -> u32 {
    let electrons: i64 = atoms.iter().map(|a| a.z as i64).sum::<i64>() - charge as i64;
    let unpaired = wanted.max(1) as i64 - 1;
    if (electrons - unpaired).rem_euclid(2) == 0 && unpaired <= electrons.max(0) {
        wanted.max(1)
    } else if electrons.rem_euclid(2) == 0 {
        1
    } else {
        2
    }
}

/// Split a comment into words, keeping `key="a b c"` together.
fn words(s: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut quoted = false;
    for c in s.chars() {
        if c == '"' {
            quoted = !quoted;
        }
        if c.is_whitespace() && !quoted {
            if !cur.is_empty() {
                out.push(std::mem::take(&mut cur));
            }
        } else {
            cur.push(c);
        }
    }
    if !cur.is_empty() {
        out.push(cur);
    }
    out
}

fn value_of<'a>(word: &'a str, key: &str) -> Option<&'a str> {
    let (k, v) = word.split_once('=')?;
    k.eq_ignore_ascii_case(key).then(|| v.trim_matches('"'))
}

/// `pbc="T T F"`.
fn pbc_flags(s: &str) -> Option<[bool; 3]> {
    words(s).iter().find_map(|w| {
        let v: Vec<bool> = value_of(w, "pbc")?
            .split_whitespace()
            .map(|x| matches!(x.to_ascii_lowercase().as_str(), "t" | "true" | "1"))
            .collect();
        <[bool; 3]>::try_from(v).ok()
    })
}

/// Whether a space group, by name or number, repeats what a file lists. The
/// atoms of such an entry are only a part of the cell (the asymmetric unit):
/// joining them across its faces would invent bonds and distances.
fn has_symmetry(name: Option<&str>, number: Option<&str>) -> bool {
    if let Some(n) = number.and_then(|n| n.trim().parse::<u32>().ok()) {
        return n > 1;
    }
    name.map(|n| n.replace([' ', '\'', '"'], "").to_ascii_uppercase())
        .is_some_and(|n| !n.is_empty() && n != "P1")
}

/// A structure read from a format that has a title and a state of its own.
fn converted(atoms: Vec<Atom>, comment: &str, state: (i32, u32)) -> Frame {
    Frame {
        atoms,
        comment: comment.trim().to_string(),
        cell: None,
        pbc: [false; 3],
        state: Some(state),
        edited: false,
    }
}

/// The title of a structure for formats other than xyz: the comment without
/// the entries that only extended XYZ understands.
fn title(f: &Frame) -> String {
    const OWN: [&str; 5] = ["Lattice", "pbc", "Properties", "charge", "multiplicity"];
    if state_line(&f.comment).is_some() {
        return String::new();
    }
    words(&f.comment)
        .into_iter()
        .filter(|w| !OWN.iter().any(|k| value_of(w, k).is_some()))
        .collect::<Vec<_>>()
        .join(" ")
        .chars()
        .map(|c| if c.is_control() { ' ' } else { c })
        .collect::<String>()
        // Not to be taken for the marks of a format: "@<TRIPOS>", "$$$$".
        .trim_start_matches(|c: char| c.is_whitespace() || matches!(c, '@' | '#' | '$'))
        .trim_end()
        .to_string()
}

/// The charge and multiplicity worth writing down: not the default ones.
fn special_state(f: &Frame) -> Option<(i32, u32)> {
    let default = fit_multiplicity(&f.atoms, 0, 1);
    f.state.filter(|&(q, m)| q != 0 || m != default)
}

fn state_text((q, m): (i32, u32)) -> String {
    format!("charge={q} multiplicity={m}")
}

/// State for quantum chemistry inputs, which always need one.
fn full_state(f: &Frame) -> (i32, u32) {
    f.state
        .unwrap_or_else(|| (0, fit_multiplicity(&f.atoms, 0, 1)))
}

fn note(notes: &mut Vec<&'static str>, text: &'static str) {
    if !notes.contains(&text) {
        notes.push(text);
    }
}

/// Bonds that a non-periodic connection table can hold.
fn table_bonds(f: &Frame, notes: &mut Vec<&'static str>) -> Vec<(usize, usize, u8)> {
    let graph = Graph::of(f);
    if f.cell.is_some() {
        note(notes, "cell not stored");
    }
    if graph.bonds.iter().any(|b| b.shift != [0; 3]) {
        note(notes, "bonds across the boundary left out");
    }
    graph
        .bonds
        .iter()
        .enumerate()
        .filter(|(_, b)| b.shift == [0; 3])
        .map(|(k, b)| (b.i.min(b.j), b.i.max(b.j), graph.table_order(k)))
        .collect()
}

struct Standard {
    /// a, b, c, alpha, beta, gamma.
    parameters: [f64; 6],
    vectors: [Vec3; 3],
    /// The fractional coordinates of the atoms.
    fractional: Vec<[f64; 3]>,
}

/// The cell in the standard orientation (a along x, b in the xy plane) that
/// PDB and CIF assume, and the positions expressed in it. A left-handed cell
/// is described by the negated vectors, which span the same lattice.
fn standard_cell(f: &Frame) -> Option<Standard> {
    let mut c = f.cell?;
    if c[0].dot(c[1].cross(c[2])) < 0.0 {
        c = c.map(|v| -v);
    }
    let p = crate::cell::parameters(&c);
    let std = crate::cell::from_parameters(p)?;
    let volume = c[0].dot(c[1].cross(c[2]));
    if volume.abs() < 1e-9 {
        return None;
    }
    let rec = [c[1].cross(c[2]), c[2].cross(c[0]), c[0].cross(c[1])].map(|v| v * (1.0 / volume));
    let fractional = f
        .atoms
        .iter()
        .map(|a| [rec[0].dot(a.pos), rec[1].dot(a.pos), rec[2].dot(a.pos)])
        .collect();
    Some(Standard {
        parameters: p,
        vectors: std,
        fractional,
    })
}

/// Write through a temporary file so that a failure never truncates the
/// target. A symbolic link stays a link, and permissions are kept.
pub fn save(path: &Path, text: &str) -> Res<()> {
    let target: PathBuf = if path.is_symlink() {
        std::fs::canonicalize(path).unwrap_or_else(|_| path.to_path_buf())
    } else {
        path.to_path_buf()
    };
    let mut tmp = target.as_os_str().to_owned();
    tmp.push(format!(".tmp{}", std::process::id()));
    let tmp = Path::new(&tmp);
    let permissions = std::fs::metadata(&target).ok().map(|m| m.permissions());
    let result = std::fs::write(tmp, text)
        .and_then(|()| permissions.map_or(Ok(()), |p| std::fs::set_permissions(tmp, p)))
        .and_then(|()| std::fs::rename(tmp, &target));
    if result.is_err() {
        let _ = std::fs::remove_file(tmp);
    }
    result.map_err(|e| format!("cannot write {}: {e}", path.display()))
}

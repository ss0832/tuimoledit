// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Editor state, commands, keys and mouse.

use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use ratatui::layout::Rect;

use crate::bridge;
use crate::cell;
use crate::edit::{self, Piece, Plan};
use crate::element;
use crate::geom::{v3, Vec3};
use crate::groups::{self, GROUPS, LINKERS};
use crate::io::{self, Format, Template};
use crate::keys::{PromptKind, Vi};
use crate::ligand::{self, Exchange, LIGANDS};
use crate::mol::{Atom, Frame, Graph};
use crate::vi::{self, expand_home};
use crate::view::{Camera, Labels, Look, Spot};

type Res<T> = Result<T, String>;

const UNDO_LIMIT: usize = 200;
/// Atoms kept for undo, all steps together: large structures keep fewer steps.
const UNDO_ATOMS: usize = 4_000_000;
/// Steps that are kept whatever their size.
const UNDO_FLOOR: usize = 10;
const LETTERS: usize = 4;

#[derive(Clone)]
struct Snapshot {
    index: usize,
    /// Which state of the frame this is, to know whether it was saved.
    id: u64,
    frame: Frame,
    selection: Vec<usize>,
    cursor: usize,
}

pub(crate) struct Drag {
    pub(crate) last: (u16, u16),
    pub(crate) moved: bool,
    pub(crate) pan: bool,
}

pub struct App {
    pub frames: Vec<Frame>,
    pub current: usize,
    pub graph: Graph,
    pub camera: Camera,
    pub look: Look,
    pub labels: Labels,
    pub color: bool,
    /// Show the x, y, z indicator in the lower left corner.
    pub axes: bool,
    pub selection: Vec<usize>,
    pub cursor: usize,
    pub draw: bool,
    pub piece: Piece,
    pub piece_name: String,
    pub fill: bool,
    modes: [usize; 3],
    plan: Option<(Vec<usize>, usize, Plan)>,
    undo: Vec<Snapshot>,
    redo: Vec<Snapshot>,
    pub message: String,
    pub error: bool,
    pub prompt: Option<String>,
    pub prompt_kind: PromptKind,
    pub vi: Vi,
    /// Number of edits so far.
    pub(crate) edits: u64,
    /// Atoms copied with `y`.
    register: Vec<Atom>,
    pub help: Option<u16>,
    pub playing: bool,
    pub bounce: bool,
    forward: bool,
    pub fps: f64,
    pub(crate) last_tick: Instant,
    pub name: String,
    pub output: PathBuf,
    written: HashSet<PathBuf>,
    /// The state of every frame now and as saved; equal means nothing to save.
    ids: Vec<u64>,
    saved: Vec<u64>,
    next_id: u64,
    /// For each state, the number every atom had in the file read, to keep
    /// what that file says beside its atoms. A state not listed is as read.
    origins: HashMap<u64, Vec<Option<usize>>>,
    /// Settings of the Gaussian or ORCA input that was read.
    template: Option<Template>,
    pub dirty: bool,
    pub(crate) quit_armed: bool,
    pub quit: bool,
    /// The result goes to standard output at the end (`--print_xyz`).
    pub print_on_exit: bool,
    /// Canvas area of the last drawing, and the atoms in it.
    pub area: Rect,
    /// Canvas size the zoom belongs to: it follows the window.
    view_size: (u16, u16),
    /// The selection the last replacement left, until the user chooses again.
    replaced: Option<Vec<usize>>,
    pub spots: Vec<Spot>,
    pub needs_fit: bool,
    pub(crate) drag: Option<Drag>,
}

fn periodic_along(pbc: [bool; 3]) -> String {
    let along: String = ["a", "b", "c"]
        .iter()
        .zip(pbc)
        .filter_map(|(&n, p)| p.then_some(n))
        .collect();
    if along.is_empty() {
        "not periodic".into()
    } else {
        format!("periodic along {along}")
    }
}

/// Move each molecule by whole cells so that its centre is inside the cell.
/// Periodic networks have no centre and stay.
fn center_molecules(f: &mut Frame, g: &Graph, l: &cell::Lattice) {
    let mut seen = vec![false; f.atoms.len()];
    for start in 0..f.atoms.len() {
        if seen[start] {
            continue;
        }
        seen[start] = true;
        let mut molecule = vec![start];
        let mut next = 0;
        while let Some(&i) = molecule.get(next) {
            next += 1;
            for j in g.neighbors(i) {
                if !seen[j] {
                    seen[j] = true;
                    molecule.push(j);
                }
            }
        }
        if g.is_infinite(&molecule) {
            continue;
        }
        let sum = molecule
            .iter()
            .fold(Vec3::default(), |a, &i| a + f.atoms[i].pos);
        let shift = l.wrapping_shift(sum * (1.0 / molecule.len() as f64));
        let t = l.translation(shift);
        for i in molecule {
            f.atoms[i].pos = f.atoms[i].pos + t;
        }
    }
}

/// "1-3,5 8" (from 1) to indices, in the order written.
pub fn parse_atoms(args: &[&str], n: usize) -> Res<Vec<usize>> {
    let mut out = Vec::new();
    let mut seen = vec![false; n];
    for part in args
        .iter()
        .flat_map(|a| a.split(','))
        .filter(|p| !p.is_empty())
    {
        let (lo, hi) = part.split_once('-').unwrap_or((part, part));
        let num = |s: &str| {
            s.parse::<usize>()
                .ok()
                .filter(|&i| i >= 1 && i <= n)
                .ok_or_else(|| format!("no atom {s:?} (1 to {n})"))
        };
        let (lo, hi) = (num(lo)?, num(hi)?);
        if lo > hi {
            return Err(format!("bad range {part:?}"));
        }
        for (i, seen) in seen.iter_mut().enumerate().take(hi).skip(lo - 1) {
            if !*seen {
                *seen = true;
                out.push(i);
            }
        }
    }
    Ok(out)
}

/// A substituent name or an element symbol.
pub fn parse_piece(s: &str) -> Res<(Piece, String)> {
    let element = |z: u8| (Piece::Element(z), element::symbol(z).to_string());
    if let Some(z) = element::from_symbol_exact(s) {
        return Ok(element(z));
    }
    if let Some(i) = groups::find(s) {
        let g = &GROUPS[i];
        return Ok((Piece::Group(g), g.label.to_string()));
    }
    element::parse(s)
        .map(element)
        .ok_or_else(|| format!("unknown element or group: {s:?} (:groups lists them)"))
}

fn default_output(input: Option<&Path>, stem: &str) -> PathBuf {
    let dir = input.and_then(Path::parent).unwrap_or(Path::new(""));
    let stem = input
        .and_then(Path::file_stem)
        .map_or_else(|| stem.to_string(), |s| s.to_string_lossy().into_owned());
    dir.join(format!("{stem}_edited.xyz"))
}

impl App {
    pub fn new(frames: Vec<Frame>, input: Option<&Path>, stem: &str) -> App {
        let frames = if frames.is_empty() {
            vec![Frame::default()]
        } else {
            frames
        };
        let graph = Graph::of(&frames[0]);
        let large = frames[0].atoms.len() > 200;
        let name = input.map_or_else(
            || stem.to_string(),
            |p| {
                p.file_name()
                    .map_or_else(String::new, |n| n.to_string_lossy().into_owned())
            },
        );
        let ids = vec![0; frames.len()];
        App {
            saved: ids.clone(),
            ids,
            next_id: 0,
            origins: HashMap::new(),
            template: None,
            frames,
            current: 0,
            graph,
            camera: Camera::default(),
            look: Look::BallStick,
            // Large structures would be covered by their labels.
            labels: if large {
                Labels::None
            } else {
                Labels::ElementNumber
            },
            color: true,
            axes: true,
            selection: Vec::new(),
            cursor: 0,
            draw: false,
            piece: Piece::Element(6),
            piece_name: "C".into(),
            fill: true,
            modes: [0; 3],
            plan: None,
            undo: Vec::new(),
            redo: Vec::new(),
            message: "F1 for help".into(),
            error: false,
            prompt: None,
            prompt_kind: PromptKind::Command,
            vi: Vi::default(),
            edits: 0,
            register: Vec::new(),
            help: None,
            playing: false,
            bounce: false,
            forward: true,
            fps: 10.0,
            last_tick: Instant::now(),
            name,
            output: default_output(input, stem),
            written: HashSet::new(),
            dirty: false,
            quit_armed: false,
            quit: false,
            print_on_exit: false,
            area: Rect::default(),
            view_size: (0, 0),
            replaced: None,
            spots: Vec::new(),
            needs_fit: true,
            drag: None,
        }
    }

    /// Keep the settings of an input file for saving in the same format.
    pub fn set_template(&mut self, template: Option<Template>) {
        self.template = template;
    }

    pub fn set_output(&mut self, path: PathBuf) {
        self.written.insert(path.clone());
        self.output = path;
    }

    pub fn frame(&self) -> &Frame {
        &self.frames[self.current]
    }

    pub fn natoms(&self) -> usize {
        self.frame().atoms.len()
    }

    /// Index into the movement modes for the current selection.
    pub fn mode(&self) -> Option<(usize, &'static str)> {
        let names = edit::modes(self.selection.len());
        let k = self.selection.len().checked_sub(2)?;
        let m = *self.modes.get(k)?;
        names.get(m).map(|&n| (m, n))
    }

    pub(crate) fn info(&mut self, s: impl Into<String>) {
        self.message = s.into();
        self.error = false;
    }

    pub(crate) fn fail(&mut self, s: impl Into<String>) {
        self.message = s.into();
        self.error = true;
    }

    pub(crate) fn report(&mut self, r: Res<()>) {
        if let Err(e) = r {
            self.fail(e);
        }
    }

    fn refresh(&mut self) {
        self.graph = Graph::of(&self.frames[self.current]);
        let n = self.natoms();
        if self.selection.iter().any(|&i| i >= n) {
            self.selection.clear();
        }
        self.cursor = self.cursor.min(n.saturating_sub(1));
    }

    fn changed(&mut self) {
        self.edits += 1;
        self.refresh();
        self.dirty = self.ids != self.saved;
    }

    fn snapshot(&self, index: usize) -> Snapshot {
        Snapshot {
            index,
            id: self.ids[index],
            frame: self.frames[index].clone(),
            selection: self.selection.clone(),
            cursor: self.cursor,
        }
    }

    /// Replace the current frame as one undoable step.
    fn commit(&mut self, mut frame: Frame, remap: Option<&[Option<usize>]>) {
        let old = &self.frames[self.current];
        if frame.atoms == old.atoms
            && frame.state == old.state
            && frame.cell == old.cell
            && frame.pbc == old.pbc
        {
            return;
        }
        frame.edited = true;
        if let Some((q, m)) = frame.state {
            frame.state = Some((q, io::fit_multiplicity(&frame.atoms, q, m)));
        }
        let origin = self.template.is_some().then(|| {
            let old = self.origin(self.current);
            match remap {
                Some(map) => {
                    let mut new = vec![None; frame.atoms.len()];
                    for (&from, &to) in old.iter().zip(map) {
                        if let Some(slot) = to.and_then(|j| new.get_mut(j)) {
                            *slot = from;
                        }
                    }
                    new
                }
                // Nothing was renumbered: what is new comes at the end.
                None => {
                    let mut new = old;
                    new.resize(frame.atoms.len(), None);
                    new
                }
            }
        });
        let before = self.snapshot(self.current);
        self.undo.push(before);
        self.trim_undo();
        self.redo.clear();
        if let Some(map) = remap {
            let new = |i: usize| map.get(i).copied().flatten();
            self.selection = self.selection.iter().filter_map(|&i| new(i)).collect();
            self.cursor = new(self.cursor).unwrap_or(0);
        }
        self.frames[self.current] = frame;
        self.next_id += 1;
        self.ids[self.current] = self.next_id;
        if let Some(origin) = origin {
            let kept: HashSet<u64> = (self.undo.iter().map(|s| s.id))
                .chain(self.ids.iter().copied())
                .collect();
            self.origins.retain(|id, _| kept.contains(id));
            self.origins.insert(self.next_id, origin);
        }
        self.plan = None;
        // What was edited must stay on the screen.
        self.playing = false;
        self.changed();
    }

    /// The number in the file of each atom of a frame.
    fn origin(&self, index: usize) -> Vec<Option<usize>> {
        let as_read = || (0..self.frames[index].atoms.len()).map(Some).collect();
        self.origins
            .get(&self.ids[index])
            .cloned()
            .unwrap_or_else(as_read)
    }

    fn trim_undo(&mut self) {
        let mut atoms = 0;
        let mut keep = 0;
        for s in self.undo.iter().rev().take(UNDO_LIMIT) {
            atoms += s.frame.atoms.len();
            if atoms > UNDO_ATOMS && keep >= UNDO_FLOOR {
                break;
            }
            keep += 1;
        }
        self.undo.drain(..self.undo.len() - keep);
    }

    pub(crate) fn history(&mut self, back: bool) {
        let from = if back { &mut self.undo } else { &mut self.redo };
        let Some(s) = from.pop() else {
            self.info(if back {
                "nothing to undo"
            } else {
                "nothing to redo"
            });
            return;
        };
        let now = self.snapshot(s.index);
        if back {
            self.redo.push(now);
        } else {
            self.undo.push(now);
        }
        self.current = s.index;
        self.frames[s.index] = s.frame;
        self.ids[s.index] = s.id;
        self.selection = s.selection;
        self.cursor = s.cursor;
        self.plan = None;
        self.playing = false;
        self.refresh();
        self.dirty = self.ids != self.saved;
        self.info(if back { "undone" } else { "redone" });
    }

    pub fn set_frame(&mut self, i: usize) {
        if i < self.frames.len() && i != self.current {
            self.current = i;
            self.plan = None;
            self.refresh();
        }
    }

    pub(crate) fn step_frame(&mut self, forward: bool) {
        let n = self.frames.len();
        let i = if forward {
            (self.current + 1) % n
        } else {
            (self.current + n - 1) % n
        };
        self.set_frame(i);
    }

    pub(crate) fn step_frames(&mut self, forward: bool, count: usize) {
        let n = self.frames.len();
        let step = count % n;
        self.set_frame((self.current + if forward { step } else { n - step }) % n);
    }

    pub fn tick(&mut self) -> bool {
        if !self.playing || self.last_tick.elapsed() < self.frame_time() {
            return false;
        }
        self.last_tick = Instant::now();
        if self.bounce && self.frames.len() > 1 {
            if self.current + 1 >= self.frames.len() {
                self.forward = false;
            } else if self.current == 0 {
                self.forward = true;
            }
            self.step_frame(self.forward);
        } else {
            self.step_frame(true);
        }
        true
    }

    pub fn frame_time(&self) -> Duration {
        Duration::from_secs_f64(1.0 / self.fps)
    }

    // ----- edits -----

    fn need_atoms(&self) -> Res<()> {
        (self.natoms() > 0)
            .then_some(())
            .ok_or_else(|| "the structure is empty".to_string())
    }

    fn current_plan(&mut self) -> Res<Plan> {
        let (mode, _) = self.mode().ok_or("choose 2, 3 or 4 atoms first")?;
        match &self.plan {
            Some((sel, m, plan)) if *sel == self.selection && *m == mode => Ok(plan.clone()),
            _ => edit::plan(&self.graph, &self.selection, mode),
        }
    }

    fn set_value(&mut self, target: f64) -> Res<()> {
        let plan = self.current_plan()?;
        let key = (self.selection.clone(), self.mode().map_or(0, |m| m.0));
        let mut f = self.frame().clone();
        edit::set_value_with(&mut f, &self.graph, &self.selection, &plan, target)?;
        self.commit(f, None);
        // Kept so that repeated steps move the same atoms, even if bonds change.
        self.plan = Some((key.0, key.1, plan.clone()));
        let value = edit::measure(self.frame(), &self.selection).unwrap_or(target);
        // Past half a cell another image becomes the nearest one.
        let jumped = self.frame().lattice().is_some() && (value - target).abs() > 1e-3;
        let jumped = if jumped && self.selection.len() == 2 {
            "  (another periodic image is nearer now)"
        } else {
            ""
        };
        let what = ["distance", "angle", "dihedral"][self.selection.len() - 2];
        let note = plan.note.map(|n| format!(" ({n})")).unwrap_or_default();
        self.info(format!("{what} {value:.3}{jumped}{note}"));
        Ok(())
    }

    pub(crate) fn nudge(&mut self, steps: f64, coarse: bool) {
        let Some(value) = edit::measure(self.frame(), &self.selection) else {
            self.fail("choose 2, 3 or 4 atoms first");
            return;
        };
        let (step, big) = match self.selection.len() {
            2 => (0.05, 0.25),
            3 => (2.0, 10.0),
            _ => (5.0, 30.0),
        };
        let mut target = value + steps * if coarse { big } else { step };
        match self.selection.len() {
            // A step never goes the other way, however far apart they are.
            2 => target = target.clamp(value.min(0.1), value.max(1000.0)),
            3 => target = target.clamp(0.0, 180.0),
            _ => {}
        }
        let r = self.set_value(target);
        self.report(r);
    }

    pub(crate) fn cycle_mode(&mut self) {
        let names = edit::modes(self.selection.len());
        if names.is_empty() {
            self.fail("choose 2, 3 or 4 atoms first");
            return;
        }
        let k = self.selection.len() - 2;
        self.modes[k] = (self.modes[k] + 1) % names.len();
        self.info(format!("moves: {}", names[self.modes[k]]));
    }

    pub(crate) fn delete(&mut self, atoms: Vec<usize>) -> Res<()> {
        self.need_atoms()?;
        let atoms = if !atoms.is_empty() {
            atoms
        } else if !self.selection.is_empty() {
            self.selection.clone()
        } else {
            vec![self.cursor]
        };
        let mut f = self.frame().clone();
        let n = atoms.len();
        let map = edit::delete(&mut f, &atoms.into_iter().collect());
        self.commit(f, Some(&map));
        self.info(format!("deleted {n} atom(s) (u: undo)"));
        Ok(())
    }

    fn set_element(&mut self, symbol: &str, atoms: Vec<usize>) -> Res<()> {
        self.need_atoms()?;
        let z = element::parse(symbol).ok_or_else(|| format!("unknown element: {symbol:?}"))?;
        let atoms = if atoms.is_empty() {
            vec![self.cursor]
        } else {
            atoms
        };
        let mut f = self.frame().clone();
        for i in atoms {
            f.atoms[i].z = z;
        }
        self.commit(f, None);
        self.info(format!("element set to {}", element::symbol(z)));
        Ok(())
    }

    pub(crate) fn add_h(&mut self, count: usize) -> Res<()> {
        self.need_atoms()?;
        let mut f = self.frame().clone();
        edit::add_hydrogens(&mut f, &self.graph, self.cursor, count);
        self.commit(f, None);
        self.info(format!("added {count} H"));
        Ok(())
    }

    pub(crate) fn yank(&mut self, atoms: &[usize]) {
        // Molecules cut by a periodic boundary are copied in one piece.
        let mut whole = self.frame().clone();
        // One atom of each places it; the others follow along the bonds.
        let (_, of) = self.molecules();
        let mut seen = HashSet::new();
        let seeds: Vec<usize> = atoms
            .iter()
            .copied()
            .filter(|&i| of.get(i).is_some_and(|m| seen.insert(*m)))
            .collect();
        let shifts = cell::unwrap_shifts(&whole, &self.graph, &seeds);
        cell::apply_shifts(&mut whole, &shifts, false);
        let all = &whole.atoms;
        self.register = atoms.iter().filter_map(|&i| all.get(i).copied()).collect();
        self.info(format!("yanked {} atom(s)", self.register.len()));
    }

    /// Put copies of the yanked atoms to the right of the structure, as seen.
    pub(crate) fn paste(&mut self, times: usize) -> Res<()> {
        if self.register.is_empty() {
            return Err("nothing yanked (y)".into());
        }
        if self.register.len().saturating_mul(times) > 100_000 {
            return Err("too many atoms to paste".into());
        }
        let right = self.camera.rot.apply_transpose(v3(1.0, 0.0, 0.0));
        let mut f = self.frame().clone();
        let first = f.atoms.len();
        for _ in 0..times {
            let edge = f
                .atoms
                .iter()
                .map(|a| a.pos.dot(right))
                .fold(f64::NEG_INFINITY, f64::max);
            let start = self
                .register
                .iter()
                .map(|a| a.pos.dot(right))
                .fold(f64::INFINITY, f64::min);
            // Far enough that no bond is seen between the copies.
            let shift = if edge.is_finite() {
                right * (edge - start + 4.0)
            } else {
                Vec3::default()
            };
            f.atoms.extend(self.register.iter().map(|a| Atom {
                z: a.z,
                pos: a.pos + shift,
            }));
        }
        let added = f.atoms.len() - first;
        self.commit(f, None);
        self.cursor = first;
        let check = if self.frame().lattice().is_some() {
            " (periodic cell: look for overlaps across it)"
        } else {
            ""
        };
        self.info(format!("pasted {added} atom(s){check}"));
        Ok(())
    }

    fn fill_h(&mut self, atoms: Vec<usize>) -> Res<()> {
        self.need_atoms()?;
        let mut f = self.frame().clone();
        let n = edit::fill_hydrogens(&mut f, &self.graph, &atoms);
        self.commit(f, None);
        self.info(format!("added {n} H"));
        Ok(())
    }

    /// Bond the piece to `parent` (or place it free) and choose the new atom.
    fn add_piece(
        &mut self,
        piece: Piece,
        name: &str,
        parent: Option<usize>,
        dir: Option<Vec3>,
        free: Vec3,
    ) {
        let mut f = self.frame().clone();
        let (map, new) = edit::add_piece(&mut f, &self.graph, piece, parent, dir, free, self.fill);
        self.commit(f, map.as_deref());
        self.cursor = new;
        self.selection = vec![new];
        self.info(format!("added {name}"));
    }

    fn replace(&mut self, name: &str) -> Res<()> {
        let (piece, label) = parse_piece(name)?;
        self.need_atoms()?;
        let b = self.cursor;
        let around: Vec<usize> = self.graph.neighbors(b).take(2).collect();
        let at_cursor = match around[..] {
            [a] => Some((a, b)),
            _ => None,
        };
        // A and B left over from the last replacement give way to an end atom
        // that the cursor has moved to since (so `.` acts where the cursor is).
        let leftover = self.replaced.as_ref() == Some(&self.selection);
        let (a, b) = match self.selection[..] {
            [a, b] => at_cursor
                .filter(|&(_, c)| leftover && c != b)
                .unwrap_or((a, b)),
            _ => at_cursor.ok_or("choose A then B: the side of B is replaced")?,
        };
        let mut f = self.frame().clone();
        let (map, a_new, new) = edit::replace_side(&mut f, &self.graph, a, b, piece, self.fill)?;
        self.commit(f, Some(&map));
        self.selection = vec![a_new, new];
        self.replaced = Some(self.selection.clone());
        self.cursor = new;
        self.info(format!("replaced by {label}"));
        Ok(())
    }

    fn set_charge(&mut self, q: Option<i32>, m: Option<u32>) -> Res<()> {
        let mut f = self.frame().clone();
        let (q0, m0) = f.state.unwrap_or((0, 1));
        let q = q.unwrap_or(q0);
        // The limits of what a file is read with.
        let limit = io::STATE_LIMIT;
        if q.unsigned_abs() > limit || m.is_some_and(|m| m > limit) {
            return Err(format!(
                "charge from -{limit} to {limit}, multiplicity up to {limit}"
            ));
        }
        let fitted = io::fit_multiplicity(&f.atoms, q, m.unwrap_or(m0));
        if let Some(m) = m.filter(|&m| m != fitted) {
            return Err(format!(
                "multiplicity {m} does not fit the number of electrons"
            ));
        }
        // Saying what already holds is no edit.
        let now = f
            .state
            .unwrap_or_else(|| (0, io::fit_multiplicity(&f.atoms, 0, 1)));
        if (q, fitted) != now {
            f.state = Some((q, fitted));
            self.commit(f, None);
        }
        self.info(format!("charge {q}, multiplicity {fitted}"));
        Ok(())
    }

    // ----- periodic cell -----

    fn need_cell(&self) -> Res<[Vec3; 3]> {
        self.frame()
            .cell
            .ok_or_else(|| "there is no cell (:cell a b c)".to_string())
    }

    fn describe_cell(&mut self) {
        let f = self.frame();
        let Some(c) = f.cell else {
            self.info("no cell (:cell a b c [alpha beta gamma], or nine vector components)");
            return;
        };
        let [a, b, c, alpha, beta, gamma] = cell::parameters(&c);
        let pbc = periodic_along(f.pbc);
        self.info(format!(
            "a={a:.3} b={b:.3} c={c:.3} alpha={alpha:.1} beta={beta:.1} gamma={gamma:.1} {pbc}"
        ));
    }

    /// `:cell [off | a [b c [alpha beta gamma]] | 9 vector components]`
    fn set_cell(&mut self, args: &[&str]) -> Res<()> {
        if args.is_empty() {
            self.describe_cell();
            return Ok(());
        }
        let mut f = self.frame().clone();
        if args == ["off"] {
            f.cell = None;
            f.pbc = [false; 3];
            self.commit(f, None);
            self.info("cell removed");
            return Ok(());
        }
        let n: Vec<f64> = args
            .iter()
            .map(|s| {
                s.parse::<f64>()
                    .ok()
                    .filter(|x| x.abs() < 1e5)
                    .ok_or_else(|| format!("not a number (or out of range): {s:?}"))
            })
            .collect::<Res<_>>()?;
        let vectors = match n[..] {
            [a] => cell::from_parameters([a, a, a, 90.0, 90.0, 90.0]),
            [a, b, c] => cell::from_parameters([a, b, c, 90.0, 90.0, 90.0]),
            [a, b, c, al, be, ga] => cell::from_parameters([a, b, c, al, be, ga]),
            [ax, ay, az, bx, by, bz, cx, cy, cz] => {
                Some([v3(ax, ay, az), v3(bx, by, bz), v3(cx, cy, cz)])
            }
            _ => return Err(":cell takes 1, 3, 6 or 9 numbers, or off".into()),
        };
        let usable = vectors.filter(|&v| cell::Lattice::new(v, [true; 3]).is_some());
        let vectors = usable.ok_or("not a cell: flat, or thinner than 1 Angstrom")?;
        if f.cell.is_none() {
            f.pbc = [true; 3];
        }
        f.cell = Some(vectors);
        self.commit(f, None);
        self.needs_fit = true;
        self.describe_cell();
        Ok(())
    }

    /// `:pbc [on | off | letters of abc]`
    fn set_pbc(&mut self, args: &[&str]) -> Res<()> {
        let c = self.need_cell()?;
        let pbc = match args {
            [] => {
                self.describe_cell();
                return Ok(());
            }
            ["on"] => [true; 3],
            ["off"] => [false; 3],
            [s] if s.chars().all(|c| "abc".contains(c)) => ['a', 'b', 'c'].map(|x| s.contains(x)),
            _ => return Err(":pbc on, off, or directions such as ab".into()),
        };
        if pbc.contains(&true) && cell::Lattice::new(c, pbc).is_none() {
            return Err("the cell is too thin for that".into());
        }
        let mut f = self.frame().clone();
        f.pbc = pbc;
        self.commit(f, None);
        self.info(periodic_along(pbc));
        Ok(())
    }

    /// Bring every atom into the cell, or make the molecules whole again.
    fn wrap(&mut self, whole: bool) -> Res<()> {
        self.need_cell()?;
        let lattice = self
            .frame()
            .lattice()
            .ok_or("periodicity is off (:pbc on)")?;
        let mut f = self.frame().clone();
        if whole {
            let shifts = cell::unwrap_shifts(&f, &self.graph, &[]);
            cell::apply_shifts(&mut f, &shifts, false);
            center_molecules(&mut f, &self.graph, &lattice);
        } else {
            for a in &mut f.atoms {
                let s = lattice.wrapping_shift(a.pos);
                if s != [0; 3] {
                    a.pos = a.pos + lattice.translation(s);
                }
            }
        }
        self.commit(f, None);
        self.info(if whole {
            "molecules made whole"
        } else {
            "atoms wrapped into the cell"
        });
        Ok(())
    }

    /// `:supercell na nb nc`
    fn supercell(&mut self, args: &[&str]) -> Res<()> {
        let c = self.need_cell()?;
        self.need_atoms()?;
        let [a, b, z] = args else {
            return Err(":supercell needs three counts, e.g. :supercell 2 2 1".into());
        };
        let count = |s: &str| {
            s.parse::<usize>()
                .ok()
                .filter(|&k| (1..=50).contains(&k))
                .ok_or_else(|| format!("a count from 1 to 50, not {s:?}"))
        };
        let reps = [count(a)?, count(b)?, count(z)?];
        let mut f = self.frame().clone();
        if (0..3).any(|k| reps[k] > 1 && !f.pbc[k]) {
            return Err("only periodic directions can be repeated (:pbc)".into());
        }
        let copies = reps[0] * reps[1] * reps[2];
        if copies == 1 {
            return Ok(());
        }
        if f.atoms.len().saturating_mul(copies) > 20_000 {
            return Err("that would be more than 20000 atoms".into());
        }
        // The charge of the cell grows with it.
        let charge = f
            .state
            .map_or(0, |(q, _)| i64::from(q.unsigned_abs()) * copies as i64);
        if charge > i64::from(io::STATE_LIMIT) {
            return Err(format!(
                "that would charge the cell beyond {}",
                io::STATE_LIMIT
            ));
        }
        // The original atoms stay first and keep their numbers.
        let original = f.atoms.clone();
        for i in 0..reps[0] {
            for j in 0..reps[1] {
                for k in 0..reps[2] {
                    if (i, j, k) == (0, 0, 0) {
                        continue;
                    }
                    let t = c[0] * i as f64 + c[1] * j as f64 + c[2] * k as f64;
                    f.atoms.extend(original.iter().map(|a| Atom {
                        z: a.z,
                        pos: a.pos + t,
                    }));
                }
            }
        }
        f.cell = Some(std::array::from_fn(|k| c[k] * reps[k] as f64));
        f.state = f.state.map(|(q, m)| (q.saturating_mul(copies as i32), m));
        self.commit(f, None);
        self.needs_fit = true;
        if self.natoms() > 200 {
            self.labels = Labels::None;
        }
        self.info(format!("{copies} cells, {} atoms", self.natoms()));
        Ok(())
    }

    // ----- bridges and ligands -----

    /// `[atoms] [linker]`: atom lists start with a digit; without one the
    /// chosen atoms (else the cursor atom) are meant.
    fn atoms_and_word<'a>(&self, args: &[&'a str]) -> Res<(Vec<usize>, Option<&'a str>)> {
        let (lists, words): (Vec<&str>, Vec<&str>) = args
            .iter()
            .copied()
            .partition(|a| a.starts_with(|c: char| c.is_ascii_digit()));
        if words.len() > 1 {
            return Err(format!("too many words: {}", words.join(" ")));
        }
        let mut atoms = parse_atoms(&lists, self.natoms())?;
        if atoms.is_empty() {
            atoms = self.selection.clone();
        }
        if atoms.is_empty() && self.natoms() > 0 {
            atoms.push(self.cursor);
        }
        Ok((atoms, words.first().copied()))
    }

    fn insert(&mut self, args: &[&str]) -> Res<()> {
        self.need_atoms()?;
        let name = args.first().copied().unwrap_or("ch2");
        let linker = groups::find_linker(name)
            .ok_or_else(|| format!("unknown linker: {name:?} (:linkers lists them)"))?;
        let [a, b] = self.selection[..] else {
            return Err("choose the two bonded atoms A and B".into());
        };
        let mut f = self.frame().clone();
        let first = bridge::insert(&mut f, &self.graph, a, b, linker)?;
        self.commit(f, None);
        self.selection = vec![a, first];
        self.cursor = first;
        self.info(format!("inserted {}", linker.name));
        Ok(())
    }

    fn contract(&mut self, args: &[&str]) -> Res<()> {
        self.need_atoms()?;
        let (atoms, word) = self.atoms_and_word(args)?;
        let linker = match word {
            Some(w) => Some(
                groups::find_linker(w)
                    .ok_or_else(|| format!("unknown linker: {w:?} (:linkers lists them)"))?,
            ),
            None => None,
        };
        let mut f = self.frame().clone();
        let joined = bridge::contract(&mut f, &self.graph, &atoms, linker)?;
        self.commit(f, Some(&joined.map));
        self.selection = vec![joined.a, joined.b];
        self.cursor = joined.b;
        self.info(match linker {
            Some(l) => format!("replaced {} atom(s) by {}", joined.removed, l.name),
            None => format!("removed {} atom(s) and joined the ends", joined.removed),
        });
        Ok(())
    }

    fn excise(&mut self, args: &[&str]) -> Res<()> {
        self.need_atoms()?;
        let (atoms, word) = self.atoms_and_word(args)?;
        let order = match word {
            None | Some("single") => 1,
            Some("double") => 2,
            Some("triple") => 3,
            Some(w) => return Err(format!("bond order {w:?}: single, double or triple")),
        };
        let mut f = self.frame().clone();
        let joined = bridge::excise(&mut f, &self.graph, &atoms, order)?;
        self.commit(f, Some(&joined.map));
        self.selection = vec![joined.a, joined.b];
        self.cursor = joined.b;
        self.info(format!("excised {} atom(s)", joined.removed));
        Ok(())
    }

    /// `[metal=N] [remove=LIST] [geom=NAME] [vacant=N] [LIGAND ...]`: the metal
    /// is A, the atoms chosen after it are donors of ligands to remove.
    fn exchange(&mut self, args: &[&str]) -> Res<()> {
        self.need_atoms()?;
        let n = self.natoms();
        let mut metal = self.selection.first().copied().unwrap_or(self.cursor);
        let mut remove: Vec<usize> = self.selection.iter().skip(1).copied().collect();
        let (mut geometry, mut vacant, mut add) = (None, 0, Vec::new());
        for &arg in args {
            if let Some(v) = arg.strip_prefix("metal=") {
                metal = *parse_atoms(&[v], n)?
                    .first()
                    .ok_or("metal= needs an atom")?;
                remove.retain(|&r| r != metal);
            } else if let Some(v) = arg.strip_prefix("remove=") {
                remove = parse_atoms(&[v], n)?;
            } else if let Some(v) = arg.strip_prefix("geom=") {
                geometry = Some(v);
            } else if let Some(v) = arg.strip_prefix("vacant=") {
                vacant = v
                    .parse()
                    .ok()
                    .filter(|&v| v <= 6)
                    .ok_or("vacant= needs a small number")?;
            } else {
                add.push(
                    ligand::parse(arg)
                        .ok_or_else(|| format!("unknown ligand: {arg:?} (:ligands lists them)"))?,
                );
            }
        }
        if remove.is_empty() && add.is_empty() {
            return Err("nothing to do: choose donors to remove or name ligands".into());
        }
        if add.len() > 6 {
            return Err("at most six ligands".into());
        }
        let mut f = self.frame().clone();
        let (map, metal) = ligand::exchange(
            &mut f,
            &self.graph,
            &Exchange {
                metal,
                remove: &remove,
                add: &add,
                geometry,
                vacant,
            },
        )?;
        self.commit(f, Some(&map));
        self.selection = vec![metal];
        self.cursor = metal;
        self.info(format!(
            "{} ligand(s) removed, {} added",
            remove.len(),
            add.len()
        ));
        Ok(())
    }

    // ----- files -----

    fn check_overwrite(&self, path: &Path, force: bool) -> Res<()> {
        if !force && path.exists() && !self.written.contains(path) {
            return Err(format!("{} exists: add ! to overwrite", path.display()));
        }
        // Writing goes through a new file, which no permission of the old one
        // would stop.
        if !force && std::fs::metadata(path).is_ok_and(|m| m.permissions().readonly()) {
            return Err(format!(
                "{} is read-only: add ! to overwrite",
                path.display()
            ));
        }
        Ok(())
    }

    fn save(&mut self, path: Option<PathBuf>, force: bool, only_current: bool) -> Res<()> {
        let path = path.unwrap_or_else(|| self.output.clone());
        self.check_overwrite(&path, force)?;
        let frames = if only_current {
            std::slice::from_ref(&self.frames[self.current])
        } else {
            &self.frames[..]
        };
        let known = Format::from_path(&path);
        let format = known.unwrap_or(Format::Xyz);
        let written = if only_current {
            self.current..self.current + 1
        } else {
            0..self.frames.len()
        };
        let template = self.template.as_ref().map(|t| {
            let origins: Vec<_> = written.map(|i| (i, self.origin(i))).collect();
            t.matched(&origins)
        });
        let out = io::write(format, frames, template.as_ref())?;
        io::save(&path, &out.text)?;
        let count = frames.len();
        self.written.insert(path.clone());
        if !only_current || self.frames.len() == 1 {
            self.saved.clone_from(&self.ids);
            self.dirty = false;
        }
        let mut message = format!("saved {count} frame(s) to {}", path.display());
        if known.is_none() {
            message.push_str(" (xyz format)");
        }
        if !out.notes.is_empty() {
            message = format!("{message}  [{}]", out.notes.join("; "));
        }
        self.info(message);
        Ok(())
    }

    fn open(&mut self, path: &str, force: bool) -> Res<()> {
        if self.dirty && !force {
            return Err("unsaved changes: use :open! to drop them".into());
        }
        let file = expand_home(path);
        let bytes = io::load(&file).map_err(|e| format!("cannot read {path}: {e}"))?;
        let text = io::decode(&bytes)?;
        let name = file.to_string_lossy();
        let format = Format::from_path(&file).unwrap_or_else(|| Format::detect(&text));
        // An empty file of a known kind is edited like a new one.
        let blank = text.trim().is_empty() && Format::from_path(&file).is_some();
        let frames = if blank {
            Vec::new()
        } else {
            io::read(&text, &name)?
        };
        let mut next = App::new(frames, Some(&file), "untitled");
        if blank {
            next.set_output(file.clone());
        }
        next.set_template(Template::of(format, &text));
        next.color = self.color;
        next.axes = self.axes;
        next.look = self.look;
        next.labels = self.labels;
        next.print_on_exit = self.print_on_exit;
        next.area = self.area;
        // Copied atoms and the prompt history outlive the file, as in vi.
        next.register = std::mem::take(&mut self.register);
        next.vi = std::mem::take(&mut self.vi);
        next.vi.forget_change();
        next.written.extend(self.written.drain());
        next.info(format!("opened {path}"));
        *self = next;
        Ok(())
    }

    pub(crate) fn try_quit(&mut self) {
        if !self.dirty || self.quit_armed || self.print_on_exit {
            self.quit = true;
        } else {
            self.quit_armed = true;
            self.fail("unsaved changes: q again to drop them, :w to save");
        }
    }

    // ----- commands -----

    /// One line of the `:` prompt.
    pub fn command(&mut self, line: &str) {
        // An earlier failure is not about this command.
        if self.error {
            self.message.clear();
            self.error = false;
        }
        let r = self.try_command(line);
        self.report(r);
    }

    fn try_command(&mut self, line: &str) -> Res<()> {
        let line = line.trim();
        let line = line.strip_prefix(':').unwrap_or(line);
        let (range, line) = vi::split_range(line, self.cursor, self.natoms())?;
        let mut words: Vec<&str> = line.split_whitespace().collect();
        let Some(&head) = words.first() else {
            // A range alone goes to its last atom, as in vi.
            if let Some((_, last)) = range {
                self.cursor = last;
            }
            return Ok(());
        };
        let list = range.map(|(lo, hi)| format!("{}-{}", lo + 1, hi + 1));
        if let Some(list) = &list {
            const RANGED: [&str; 12] = [
                "d", "del", "delete", "el", "element", "fillh", "sel", "select", "contract",
                "resize", "excise", "y",
            ];
            if !RANGED.contains(&head) && head != "yank" {
                return Err(format!(":{head} takes no range"));
            }
            words.push(list);
        }
        let args = &words[1..];
        // Paths may contain blanks: take the rest of the line.
        let rest = line.trim().get(head.len()..).unwrap_or("").trim();
        let (cmd, force) = match head.strip_suffix('!') {
            Some(c) => (c, true),
            None => (head, false),
        };
        if !matches!(cmd, "q" | "quit") {
            self.quit_armed = false;
        }
        // A word too many is a mistake, not something to drop: in `:charge 1 2`
        // the 2 was meant to do something.
        let most = match cmd {
            "q" | "quit" | "h" | "addh" | "mode" | "paste" | "pu" | "put" | "undo" | "redo"
            | "fit" | "reset" | "play" | "stop" | "wrap" | "unwrap" | "draw" | "choose"
            | "groups" | "linkers" | "ligands" => Some(0),
            "goto" | "add" | "replace" | "r" | "fill" | "charge" | "mult" | "frame" | "fps"
            | "zoom" | "pal" | "palette" | "insert" => Some(1),
            _ => None,
        };
        if most.is_some_and(|most| args.len() > most) {
            let takes = if most == Some(0) {
                "no argument"
            } else {
                "one value"
            };
            return Err(format!(":{head} takes {takes}"));
        }
        let n = self.natoms();
        let one = || {
            args.first()
                .copied()
                .ok_or_else(|| format!(":{cmd} needs a value"))
        };
        let number = |s: &str| {
            s.parse::<f64>()
                .ok()
                .filter(|x| x.is_finite() && x.abs() <= io::MAX_COORDINATE)
                .ok_or_else(|| format!("not a number (or out of range): {s:?}"))
        };
        let path = (!rest.is_empty()).then(|| expand_home(rest));
        match cmd {
            "q" | "quit" => {
                if force {
                    self.quit = true;
                } else {
                    self.try_quit();
                }
            }
            "x" | "exit" => {
                if self.dirty || path.is_some() {
                    self.save(path, force, false)?;
                }
                self.quit = true;
            }
            "w" | "write" => self.save(path, force, false)?,
            "wframe" => {
                // Without a name it would replace the trajectory by one frame.
                if path.is_none() {
                    return Err(":wframe needs a file".into());
                }
                self.save(path, force, true)?;
            }
            "wq" => {
                self.save(path, force, false)?;
                self.quit = true;
            }
            "open" | "e" => {
                if rest.is_empty() {
                    return Err(":open needs a file".into());
                }
                self.open(rest, force)?;
            }
            "help" => self.help = Some(0),
            "groups" => {
                let names: Vec<&str> = GROUPS.iter().map(|g| g.name).collect();
                self.info(names.join(" "));
            }
            "sel" | "select" => {
                let atoms = parse_atoms(args, n)?;
                if atoms.len() > LETTERS {
                    return Err("at most four atoms can be chosen (A to D)".into());
                }
                if let Some(&last) = atoms.last() {
                    self.cursor = last;
                }
                self.selection = atoms;
                self.replaced = None;
            }
            "goto" => {
                let atoms = parse_atoms(args, n)?;
                let [atom] = atoms[..] else {
                    return Err(":goto needs one atom".into());
                };
                self.cursor = atom;
            }
            "element" | "el" => {
                let mut atoms = parse_atoms(args.get(1..).unwrap_or(&[]), n)?;
                if atoms.is_empty() {
                    atoms = self.vi.target.take().unwrap_or_default();
                    atoms.retain(|&i| i < n);
                }
                self.set_element(one()?, atoms)?;
            }
            "add" => {
                let (piece, name) = parse_piece(one()?)?;
                let parent = (n > 0).then_some(self.cursor);
                let free = self.camera.center;
                self.add_piece(piece, &name, parent, None, free);
            }
            "atom" => {
                let [el, x, y, z] = args else {
                    return Err(":atom needs an element and x y z".into());
                };
                let z_num = element::parse(el).ok_or_else(|| format!("unknown element: {el:?}"))?;
                let mut f = self.frame().clone();
                f.atoms.push(Atom {
                    z: z_num,
                    pos: v3(number(x)?, number(y)?, number(z)?),
                });
                self.commit(f, None);
                self.cursor = self.natoms() - 1;
            }
            "h" | "addh" => self.add_h(1)?,
            "fillh" => {
                let atoms = match args {
                    ["all"] => (0..n).collect(),
                    [] => (n > 0).then_some(self.cursor).into_iter().collect(),
                    _ => parse_atoms(args, n)?,
                };
                self.fill_h(atoms)?;
            }
            "delete" | "del" | "d" => {
                let atoms = parse_atoms(args, n)?;
                self.delete(atoms)?;
            }
            "dist" | "angle" | "dihedral" | "value" => {
                let (value, atoms) = args.split_last().ok_or("a value is needed")?;
                let value = number(value)?;
                let atoms = parse_atoms(atoms, n)?;
                let want = match cmd {
                    "dist" => Some(2),
                    "angle" => Some(3),
                    "dihedral" => Some(4),
                    _ => None,
                };
                if atoms.len() > LETTERS {
                    return Err("at most four atoms".into());
                }
                let chosen = if atoms.is_empty() {
                    self.selection.len()
                } else {
                    atoms.len()
                };
                if want.is_some_and(|w| w != chosen) {
                    return Err(format!(":{cmd} needs {} chosen atoms", want.unwrap_or(0)));
                }
                // A refused value leaves what was chosen as it was.
                let before = (self.selection.clone(), self.replaced.clone());
                if !atoms.is_empty() {
                    self.selection = atoms;
                    self.replaced = None;
                }
                if let Err(e) = self.set_value(value) {
                    (self.selection, self.replaced) = before;
                    return Err(e);
                }
            }
            "mode" => self.cycle_mode(),
            "yank" | "y" => {
                let mut atoms = parse_atoms(args, n)?;
                if atoms.is_empty() {
                    atoms = (n > 0).then_some(self.cursor).into_iter().collect();
                }
                self.yank(&atoms);
            }
            "paste" | "pu" | "put" => self.paste(1)?,
            "undo" => self.history(true),
            "redo" => self.history(false),
            "set" => self.set(args)?,
            "fit" => self.needs_fit = true,
            "reset" => {
                self.camera.rot = crate::geom::Mat3::IDENTITY;
                self.needs_fit = true;
            }
            "zoom" => {
                let f = number(one()?)?;
                if !(0.01..=100.0).contains(&f) {
                    return Err("zoom factor between 0.01 and 100".into());
                }
                self.zoom(f);
            }
            "rotate" | "rot" => {
                let [axis, deg] = args else {
                    return Err(":rotate needs an axis (x, y or z) and degrees".into());
                };
                let axis = match *axis {
                    "x" => v3(1.0, 0.0, 0.0),
                    "y" => v3(0.0, 1.0, 0.0),
                    "z" => v3(0.0, 0.0, 1.0),
                    _ => return Err("the axis is x, y or z".into()),
                };
                self.rotate(axis, number(deg)?);
            }
            "play" => {
                if self.frames.len() < 2 {
                    return Err("there is only one frame".into());
                }
                self.playing = true;
                self.last_tick = Instant::now();
            }
            "stop" => self.playing = false,
            "replace" | "r" => self.replace(one()?)?,
            "cell" => self.set_cell(args)?,
            "pbc" => self.set_pbc(args)?,
            "wrap" => self.wrap(false)?,
            "unwrap" => self.wrap(true)?,
            "supercell" => self.supercell(args)?,
            "insert" => self.insert(args)?,
            "contract" | "resize" => self.contract(args)?,
            "excise" => self.excise(args)?,
            "ligand" => self.exchange(args)?,
            "linkers" => {
                let names: Vec<&str> = LINKERS.iter().map(|l| l.name).collect();
                self.info(names.join(" "));
            }
            "ligands" => {
                let names: Vec<&str> = LIGANDS.iter().map(|l| l.0).collect();
                self.info(format!("{} ox", names.join(" ")));
            }
            "pal" | "palette" => {
                let (piece, name) = parse_piece(one()?)?;
                self.piece = piece;
                self.piece_name = name;
                self.draw = true;
                self.info(format!("draw tool: {}", self.piece_name));
            }
            "draw" => self.draw = true,
            "choose" => self.draw = false,
            "fill" => {
                self.fill = match args {
                    ["on"] => true,
                    ["off"] => false,
                    [] => !self.fill,
                    _ => return Err(":fill on or off".into()),
                };
                self.info(format!(
                    "fill new atoms with H: {}",
                    if self.fill { "on" } else { "off" }
                ));
            }
            "charge" => {
                let q = one()?.parse().map_err(|_| "charge must be an integer")?;
                self.set_charge(Some(q), None)?;
            }
            "mult" => {
                let m = one()?
                    .parse()
                    .map_err(|_| "multiplicity must be a positive integer")?;
                self.set_charge(None, Some(m))?;
            }
            "frame" => {
                let i: usize = one()?.parse().map_err(|_| "bad frame number")?;
                if i == 0 || i > self.frames.len() {
                    return Err(format!("frames run from 1 to {}", self.frames.len()));
                }
                self.set_frame(i - 1);
            }
            "fps" => self.fps = number(one()?)?.clamp(0.5, 60.0),
            _ => return Err(format!("unknown command :{head} (:help)")),
        }
        Ok(())
    }

    /// `:set style=space labels=none nocolor fps=20 bounce ...`
    fn set(&mut self, args: &[&str]) -> Res<()> {
        if args.is_empty() {
            let (look, labels) = (
                match self.look {
                    Look::BallStick => "ball",
                    Look::Spacefill => "space",
                    Look::Ascii => "ascii",
                },
                match self.labels {
                    Labels::ElementNumber => "full",
                    Labels::Element => "element",
                    Labels::Number => "number",
                    Labels::None => "none",
                },
            );
            let on = |b: bool, name: &str| {
                if b {
                    name.to_string()
                } else {
                    format!("no{name}")
                }
            };
            self.info(format!(
                "style={look} labels={labels} {} {} {} {} fps={}",
                on(self.axes, "axes"),
                on(self.color, "color"),
                on(self.fill, "fill"),
                on(self.bounce, "bounce"),
                self.fps
            ));
            return Ok(());
        }
        for &arg in args {
            let (key, value) = arg.split_once('=').unwrap_or((arg, ""));
            // The whole word: `color=off` is not a way to say `color`.
            let flag = |name: &str| {
                (arg == name)
                    .then_some(true)
                    .or((arg == format!("no{name}")).then_some(false))
            };
            if let Some(on) = flag("color") {
                self.color = on;
            } else if let Some(on) = flag("fill") {
                self.fill = on;
            } else if let Some(on) = flag("axes") {
                self.axes = on;
            } else if let Some(on) = flag("bounce") {
                self.bounce = on;
            } else {
                match (key, value) {
                    ("style", "ball") => self.look = Look::BallStick,
                    ("style", "space") => self.look = Look::Spacefill,
                    ("style", "ascii") => self.look = Look::Ascii,
                    ("labels", "full") => self.labels = Labels::ElementNumber,
                    ("labels", "element") => self.labels = Labels::Element,
                    ("labels", "number") => self.labels = Labels::Number,
                    ("labels", "none") => self.labels = Labels::None,
                    ("fps", v) => {
                        let fps: f64 = v
                            .parse()
                            .ok()
                            .filter(|x: &f64| x.is_finite())
                            .ok_or("fps= needs a number")?;
                        self.fps = fps.clamp(0.5, 60.0);
                    }
                    _ => {
                        return Err(format!(
                            "unknown setting {arg:?}: style=ball|space|ascii labels=full|element|number|none axes color fill bounce fps=N"
                        ))
                    }
                }
            }
        }
        self.needs_fit |= self.look == Look::Spacefill;
        Ok(())
    }

    // ----- input -----

    pub(crate) fn rotate(&mut self, axis: Vec3, degrees: f64) {
        self.camera.rot = self.camera.rot.rotated(axis, degrees.to_radians());
    }

    pub(crate) fn toggle(&mut self, i: usize) {
        self.cursor = i;
        self.replaced = None;
        if let Some(k) = self.selection.iter().position(|&x| x == i) {
            self.selection.remove(k);
        } else {
            if self.selection.len() == LETTERS {
                self.selection.remove(0);
            }
            self.selection.push(i);
        }
    }

    /// Bond the palette piece to the chosen atom, pointing toward the click.
    pub(crate) fn place(&mut self, at: Option<(u16, u16)>) {
        let parent = self
            .selection
            .last()
            .copied()
            .filter(|&i| i < self.natoms());
        let (w, h) = (self.area.width, self.area.height);
        let cam = self.camera;
        // Without a click, the middle of the view.
        let (mut dir, mut free) = (None, cam.unproject(w / 2, h / 2, 0.0, w, h));
        if let Some((col, row)) = at {
            match parent {
                Some(p) => {
                    let p = self.frame().atoms[p].pos;
                    let depth = cam.project(p, w, h).2;
                    dir = (cam.unproject(col, row, depth, w, h) - p).unit();
                }
                None => free = cam.unproject(col, row, 0.0, w, h),
            }
        }
        let name = self.piece_name.clone();
        self.add_piece(self.piece, &name, parent, dir, free);
    }

    /// The canvas has the size of `area` now: what was in view stays in view,
    /// larger in a larger window.
    pub(crate) fn resized(&mut self, area: Rect) {
        self.area = area;
        // Too small to hold anything: keep what the zoom belongs to.
        if area.width < 8 || area.height < 4 {
            return;
        }
        let pixels =
            |(w, h): (u16, u16)| f64::from((2 * u32::from(w)).min(4 * u32::from(h)) as u16);
        let size = (area.width, area.height);
        if !self.needs_fit && self.view_size.0 > 0 && self.view_size != size {
            let factor = pixels(size) / pixels(self.view_size);
            self.camera.zoom *= factor;
            self.camera.pan.0 *= factor;
            self.camera.pan.1 *= factor;
        }
        self.view_size = size;
    }

    pub(crate) fn zoom(&mut self, factor: f64) {
        // A fit of something very wide may start below the usual floor.
        let floor = self.camera.zoom.min(0.05);
        self.camera.zoom = (self.camera.zoom * factor).clamp(floor, 200.0);
    }
}

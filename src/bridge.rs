// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Edits of a bridge between two parts: insert a linker into a bond, contract
//! a linker, excise it. Atom indices are zero-based.

use std::collections::{BTreeSet, VecDeque};

use crate::cell;
use crate::edit::{self, fill_hydrogens};
use crate::element;
use crate::geom::{angle_between, rotate_about, v3, Vec3};
use crate::groups::Linker;
use crate::mol::{Atom, Frame, Graph};

type Res<T> = Result<T, String>;

/// Rotate `p` about `origin` by the shortest rotation that takes `from` to `to`.
pub(crate) fn align(p: Vec3, origin: Vec3, from: Vec3, to: Vec3) -> Vec3 {
    let (Some(from), Some(to)) = (from.unit(), to.unit()) else {
        return p;
    };
    let axis = from
        .cross(to)
        .unit()
        .unwrap_or_else(|| from.any_perpendicular());
    rotate_about(p, origin, axis, angle_between(from, to))
}

/// Short-range repulsion between two sets of positions (higher is worse).
pub(crate) fn clash(a: &[Vec3], b: &[Vec3]) -> f64 {
    a.iter()
        .flat_map(|&p| {
            b.iter()
                .map(move |&q| 1.0 / (p - q).norm().max(0.3).powi(6))
        })
        .sum()
}

fn pick(f: &Frame, set: &[usize]) -> Vec<Vec3> {
    set.iter().map(|&i| f.atoms[i].pos).collect()
}

/// Atoms of `set` close enough to `centre` to matter for clashes.
fn nearby(f: &Frame, set: impl Iterator<Item = usize>, centre: Vec3, reach: f64) -> Vec<Vec3> {
    set.map(|i| f.atoms[i].pos)
        .filter(|&p| (p - centre).norm() < reach)
        .collect()
}

/// Put `linker` into the bond A-B. A and its side stay; the side of B moves.
/// Returns the index of the atom of the linker bonded to A.
pub fn insert(f: &mut Frame, g: &Graph, a: usize, b: usize, linker: &Linker) -> Res<usize> {
    // Work on whole molecules, then put every old atom back into its image.
    let shifts = cell::unwrap_shifts(f, g, &[a, b]);
    cell::apply_shifts(f, &shifts, false);
    let result = insert_whole(f, g, a, b, linker);
    let same: Vec<Option<usize>> = (0..shifts.len()).map(Some).collect();
    cell::restore_shifts(f, &shifts, &same);
    result
}

fn insert_whole(f: &mut Frame, g: &Graph, a: usize, b: usize, linker: &Linker) -> Res<usize> {
    if !g.neighbors(a).any(|j| j == b) {
        return Err("choose two bonded atoms (A-B)".into());
    }
    let side = g
        .side(b, a)
        .ok_or("the bond is part of a ring: nothing can be inserted")?;
    if g.is_infinite(&side) {
        return Err("the side of B is a periodic network: it cannot be moved".into());
    }
    let (pa, pb) = (f.atoms[a].pos, f.atoms[b].pos);
    let u = (pb - pa).unit().ok_or("atoms A and B coincide")?;
    let x = v3(1.0, 0.0, 0.0);
    let origin = Vec3::default();

    let (mut piece, exit, out) = linker.build();
    let start = pa
        + u * (element::covalent_radius(f.atoms[a].z)
            + element::covalent_radius(linker.attach_element()));
    for atom in &mut piece {
        atom.pos = align(atom.pos, origin, x, u) + start;
    }
    let out = align(out, origin, x, u);
    let exit_pos = piece[exit].pos;
    let new_b = exit_pos
        + out * (element::covalent_radius(piece[exit].z) + element::covalent_radius(f.atoms[b].z));
    // B pointed back along -u to A; now it points back along -out to the linker.
    for &i in &side {
        f.atoms[i].pos = align(f.atoms[i].pos, pb, u, out) + (new_b - pb);
    }

    // Two torsions are free: about the bond A-linker and about linker-B.
    let moving: BTreeSet<usize> = side.iter().copied().collect();
    let fixed = nearby(
        f,
        (0..f.atoms.len()).filter(|i| !moving.contains(i)),
        start,
        12.0,
    );
    let part: Vec<Vec3> = piece.iter().map(|a| a.pos).collect();
    let tail = pick(f, &side);
    let step = if fixed.len() * tail.len() > 20_000 {
        30
    } else {
        15
    };
    let mut best = (f64::MAX, 0.0, 0.0);
    for t1 in (0..360).step_by(step) {
        let t1 = (t1 as f64).to_radians();
        let turn = |p: Vec3| rotate_about(p, start, u, t1);
        let part1: Vec<Vec3> = part.iter().map(|&p| turn(p)).collect();
        let tail1: Vec<Vec3> = tail.iter().map(|&p| turn(p)).collect();
        let (hinge, axis) = (turn(exit_pos), rotate_about(out, origin, u, t1));
        let first = clash(&fixed, &part1);
        for t2 in (0..360).step_by(step) {
            let t2 = (t2 as f64).to_radians();
            let tail2: Vec<Vec3> = tail1
                .iter()
                .map(|&p| rotate_about(p, hinge, axis, t2))
                .collect();
            let score = first + clash(&fixed, &tail2) + clash(&part1, &tail2);
            if score < best.0 - 1e-9 {
                best = (score, t1, t2);
            }
        }
    }
    let (_, t1, t2) = best;
    let turn = |p: Vec3| rotate_about(p, start, u, t1);
    let (hinge, axis) = (turn(exit_pos), rotate_about(out, origin, u, t1));
    for &i in &side {
        f.atoms[i].pos = rotate_about(turn(f.atoms[i].pos), hinge, axis, t2);
    }
    let first = f.atoms.len();
    f.atoms.extend(piece.into_iter().map(|a| Atom {
        z: a.z,
        pos: turn(a.pos),
    }));
    Ok(first)
}

/// The two ends of the bridge made of the chosen atoms and what hangs on them.
struct Bridge {
    /// Every atom that goes.
    gone: BTreeSet<usize>,
    /// (end atom that stays, atom of the bridge bonded to it)
    ends: [(usize, usize); 2],
    /// The atoms on the side of the second end.
    far: Vec<usize>,
}

fn bridge(f: &Frame, g: &Graph, chosen: &[usize]) -> Res<Bridge> {
    if chosen.is_empty() {
        return Err("choose the atoms of the linker".into());
    }
    let mut inside = vec![false; f.atoms.len()];
    for &i in chosen {
        inside[i] = true;
    }
    // The parts that remain when the chosen atoms are taken out.
    struct Part {
        atoms: Vec<usize>,
        bonds: Vec<(usize, usize)>,
        /// Whether it can be an end (not a lone H or a double-bonded atom).
        solid: bool,
        heavy: usize,
    }
    let mut seen = inside.clone();
    let mut parts: Vec<Part> = Vec::new();
    for &c in chosen {
        for n in g.neighbors(c) {
            if seen[n] {
                continue;
            }
            seen[n] = true;
            let mut atoms = vec![n];
            let mut bonds = Vec::new();
            let mut queue = VecDeque::from([n]);
            while let Some(i) = queue.pop_front() {
                for j in g.neighbors(i) {
                    if inside[j] {
                        bonds.push((i, j));
                    } else if !seen[j] {
                        seen[j] = true;
                        atoms.push(j);
                        queue.push_back(j);
                    }
                }
            }
            let double = g.orders(atoms[0]).any(|o| o >= 1.9);
            let solid = atoms.len() > 1 || (f.atoms[n].z != 1 && !double);
            let heavy = atoms.iter().filter(|&&i| f.atoms[i].z != 1).count();
            parts.push(Part {
                atoms,
                bonds,
                solid,
                heavy,
            });
        }
    }
    if parts.len() < 2 {
        return Err("the chosen atoms are not a bridge between two parts".into());
    }
    let key = |p: &Part| (p.solid, p.heavy, p.atoms.len());
    parts.sort_by_key(|p| std::cmp::Reverse(key(p)));
    if parts.len() > 2 && parts[2].solid && parts[2].heavy > 1 && key(&parts[2]) == key(&parts[1]) {
        return Err("more than two parts of the same size hang here: choose more atoms".into());
    }
    let [one, two] = [&parts[0], &parts[1]];
    if one.bonds.len() != 1 || two.bonds.len() != 1 {
        return Err("the chosen atoms are part of a ring".into());
    }
    let kept: BTreeSet<usize> = one.atoms.iter().chain(&two.atoms).copied().collect();
    // Atoms of other molecules stay as they are.
    let mut gone: BTreeSet<usize> = chosen.iter().copied().collect();
    for p in &parts[2..] {
        gone.extend(p.atoms.iter().filter(|i| !kept.contains(i)));
    }
    Ok(Bridge {
        gone,
        ends: [one.bonds[0], two.bonds[0]],
        far: two.atoms.clone(),
    })
}

/// The outcome of removing a bridge: the index map and the new ends.
pub struct Joined {
    pub map: Vec<Option<usize>>,
    pub a: usize,
    pub b: usize,
    pub removed: usize,
}

/// Remove the bridge made of `chosen` and join its ends by a bond of `order`.
fn join(f: &mut Frame, g: &Graph, chosen: &[usize], order: u32) -> Res<Joined> {
    let bridge = bridge(f, g, chosen)?;
    if g.is_infinite(&bridge.far) {
        return Err("a side of the linker is a periodic network: it cannot be moved".into());
    }
    let [(a, la), (b, lb)] = bridge.ends;
    if order > 1 {
        for end in [a, b] {
            let z = f.atoms[end].z;
            let others: f64 = g
                .neighbors(end)
                .zip(g.orders(end))
                .filter(|&(j, _)| f.atoms[j].z != 1 && !bridge.gone.contains(&j))
                .map(|(_, o)| o)
                .sum();
            let room = element::usual_valence(z).map_or(0.0, f64::from) - others;
            if !matches!(z, 6..=8 | 14..=16) || room < f64::from(order) - 0.01 {
                return Err(format!(
                    "{} cannot take a bond of order {order}",
                    element::symbol(z)
                ));
            }
        }
    }
    // Lengths the order is recognized from again.
    let factor = [1.0, 0.87, 0.79][order as usize - 1];
    let r =
        (element::covalent_radius(f.atoms[a].z) + element::covalent_radius(f.atoms[b].z)) * factor;
    let (pa, pb) = (f.atoms[a].pos, f.atoms[b].pos);
    let dir = (f.atoms[la].pos - pa).unit().ok_or("two atoms coincide")?;
    let back = f.atoms[lb].pos - pb;
    let new_b = pa + dir * r;
    for &i in &bridge.far {
        f.atoms[i].pos = align(f.atoms[i].pos, pb, back, -dir) + (new_b - pb);
    }
    // Turn about the new bond to the least crowded torsion.
    let far: BTreeSet<usize> = bridge.far.iter().copied().collect();
    let fixed = nearby(
        f,
        (0..f.atoms.len()).filter(|i| !far.contains(i) && !bridge.gone.contains(i) && *i != a),
        pa,
        12.0,
    );
    let tail: Vec<usize> = bridge.far.iter().copied().filter(|&i| i != b).collect();
    let tail_pos = pick(f, &tail);
    let mut best = (f64::MAX, 0.0);
    for t in (0..360).step_by(10) {
        let t = (t as f64).to_radians();
        let turned: Vec<Vec3> = tail_pos
            .iter()
            .map(|&p| rotate_about(p, pa, dir, t))
            .collect();
        let score = clash(&fixed, &turned);
        if score < best.0 - 1e-9 {
            best = (score, t);
        }
    }
    for &i in &bridge.far {
        f.atoms[i].pos = rotate_about(f.atoms[i].pos, pa, dir, best.1);
    }
    let removed = bridge.gone.len();
    let map = edit::delete(f, &bridge.gone);
    Ok(Joined {
        a: map[a].ok_or("an end was removed")?,
        b: map[b].ok_or("an end was removed")?,
        map,
        removed,
    })
}

/// Contract: remove the linker and join its ends, or put a shorter (or any
/// other) `linker` in its place.
pub fn contract(
    f: &mut Frame,
    g: &Graph,
    chosen: &[usize],
    linker: Option<&Linker>,
) -> Res<Joined> {
    whole(f, g, chosen, |f| contract_whole(f, g, chosen, linker))
}

/// Run a removal on whole molecules, then put old atoms back into their images.
fn whole(
    f: &mut Frame,
    g: &Graph,
    chosen: &[usize],
    edit: impl FnOnce(&mut Frame) -> Res<Joined>,
) -> Res<Joined> {
    let shifts = cell::unwrap_shifts(f, g, chosen);
    cell::apply_shifts(f, &shifts, false);
    let joined = edit(f)?;
    cell::restore_shifts(f, &shifts, &joined.map);
    Ok(joined)
}

fn contract_whole(
    f: &mut Frame,
    g: &Graph,
    chosen: &[usize],
    linker: Option<&Linker>,
) -> Res<Joined> {
    let joined = join(f, g, chosen, 1)?;
    if let Some(linker) = linker {
        let graph = Graph::of(f);
        insert(f, &graph, joined.a, joined.b, linker)?;
    }
    Ok(joined)
}

/// Excise: remove the bridge and join its ends by a single, double or triple
/// bond, with the hydrogens of the ends adjusted for the order.
pub fn excise(f: &mut Frame, g: &Graph, chosen: &[usize], order: u32) -> Res<Joined> {
    whole(f, g, chosen, |f| excise_whole(f, g, chosen, order))
}

/// Turn what hangs on the two ends of a new double (triple) bond into one
/// plane at 120 degrees (a straight line), as such a bond needs. An end with
/// more on it than the bond allows, or with a part of a ring, stays as it is.
fn flatten(f: &mut Frame, g: &Graph, a: usize, b: usize, order: u32) {
    let Some(axis) = (f.atoms[b].pos - f.atoms[a].pos).unit() else {
        return;
    };
    let most = if order == 2 { 2 } else { 1 };
    let arms = |end: usize, other: usize| -> Option<Vec<(usize, Vec<usize>)>> {
        let found: Option<Vec<_>> = g
            .neighbors(end)
            .filter(|&j| j != other)
            .map(|j| Some((j, g.side(j, end)?)))
            .collect();
        found.filter(|v| v.len() <= most)
    };
    let (Some(on_a), Some(on_b)) = (arms(a, b), arms(b, a)) else {
        return;
    };
    // The direction across the bond, in the plane to be.
    let across = |f: &Frame, end: usize, arms: &[(usize, Vec<usize>)]| -> Option<Vec3> {
        let d = |k: usize| f.atoms[arms[k].0].pos - f.atoms[end].pos;
        let v = match arms.len() {
            0 => return None,
            1 => d(0),
            _ => d(0) - d(1),
        };
        (v - axis * v.dot(axis)).unit()
    };
    let plane = across(f, a, &on_a)
        .or_else(|| across(f, b, &on_b))
        .unwrap_or_else(|| axis.any_perpendicular());
    let (sin, cos) = 60f64.to_radians().sin_cos();
    for (end, arms, inward) in [(a, on_a, axis), (b, on_b, -axis)] {
        let same = across(f, end, &arms).is_none_or(|v| v.dot(plane) >= 0.0);
        let first = if same { plane } else { -plane };
        let at = f.atoms[end].pos;
        for (k, (j, side)) in arms.into_iter().enumerate() {
            let to = if order == 2 {
                -inward * cos + first * if k == 0 { sin } else { -sin }
            } else {
                -inward
            };
            let from = f.atoms[j].pos - at;
            for i in side {
                f.atoms[i].pos = align(f.atoms[i].pos - at, Vec3::default(), from, to) + at;
            }
        }
    }
}

fn excise_whole(f: &mut Frame, g: &Graph, chosen: &[usize], order: u32) -> Res<Joined> {
    let mut joined = join(f, g, chosen, order.clamp(1, 3))?;
    if order < 2 {
        return Ok(joined);
    }
    let graph = Graph::of(f);
    let ends = [joined.a, joined.b];
    let hydrogens: BTreeSet<usize> = ends
        .iter()
        .flat_map(|&e| graph.neighbors(e))
        .filter(|&j| f.atoms[j].z == 1 && graph.degree(j) == 1)
        .collect();
    let map = edit::delete(f, &hydrogens);
    let ends = [
        map[joined.a].ok_or("an end was removed")?,
        map[joined.b].ok_or("an end was removed")?,
    ];
    let graph = Graph::of(f);
    flatten(f, &graph, ends[0], ends[1], order);
    let graph = Graph::of(f);
    fill_hydrogens(f, &graph, &ends);
    for new in &mut joined.map {
        *new = new.and_then(|i| map[i]);
    }
    [joined.a, joined.b] = ends;
    Ok(joined)
}

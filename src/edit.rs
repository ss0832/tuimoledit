// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Structure edits. Atom indices are zero-based here.

use std::collections::BTreeSet;
use std::f64::consts::PI;

use crate::cell;
use crate::element;
use crate::geom::{angle_between, angle_deg, dihedral_deg, rotate_about, v3, Vec3};
use crate::groups::Group;
use crate::mol::{Atom, Frame, Graph};

type Res<T> = Result<T, String>;

/// Which atoms move when a distance, angle or dihedral is changed.
/// The meaning of each variant depends on the number of chosen atoms.
pub fn modes(n: usize) -> &'static [&'static str] {
    match n {
        2 => &["fragment of B", "atom B", "both fragments", "both atoms"],
        3 => &[
            "fragment of C",
            "atom C",
            "fragment of A",
            "atom A",
            "both fragments",
        ],
        4 => &["side of C", "atom D", "side of B", "both sides"],
        _ => &[],
    }
}

/// Atom sets with the fraction (and sign) of the change that each one takes.
#[derive(Clone, Debug)]
pub struct Plan {
    pub moves: Vec<(Vec<usize>, f64)>,
    pub note: Option<String>,
}

/// The side of `keep` when its bond to `cut` is broken. It must carry the atom
/// `moving` and not `fixed`; otherwise (a ring, or atoms chosen out of chain
/// order) `moving` goes alone.
fn fragment(
    g: &Graph,
    keep: usize,
    cut: usize,
    moving: usize,
    fixed: usize,
    turns: bool,
    alone: &mut bool,
) -> Vec<usize> {
    match g.side(keep, cut) {
        // A periodic network can be shifted, but not turned.
        Some(set)
            if set.contains(&moving)
                && !set.contains(&fixed)
                && !(turns && g.is_infinite(&set)) =>
        {
            set
        }
        _ => {
            *alone = true;
            vec![moving]
        }
    }
}

pub fn plan(g: &Graph, sel: &[usize], mode: usize) -> Res<Plan> {
    let mut alone = false;
    let flag = &mut alone;
    let moves = match *sel {
        [a, b] => match mode {
            0 => vec![(fragment(g, b, a, b, a, false, flag), 1.0)],
            1 => vec![(vec![b], 1.0)],
            2 => vec![
                (fragment(g, b, a, b, a, false, flag), 0.5),
                (fragment(g, a, b, a, b, false, flag), -0.5),
            ],
            _ => vec![(vec![b], 0.5), (vec![a], -0.5)],
        },
        [a, b, c] => match mode {
            0 => vec![(fragment(g, c, b, c, a, true, flag), 1.0)],
            1 => vec![(vec![c], 1.0)],
            2 => vec![(fragment(g, a, b, a, c, true, flag), -1.0)],
            3 => vec![(vec![a], -1.0)],
            _ => vec![
                (fragment(g, c, b, c, a, true, flag), 0.5),
                (fragment(g, a, b, a, c, true, flag), -0.5),
            ],
        },
        [a, b, c, d] => match mode {
            0 => vec![(fragment(g, c, b, d, a, true, flag), 1.0)],
            1 => vec![(vec![d], 1.0)],
            2 => vec![(fragment(g, b, c, a, d, true, flag), -1.0)],
            _ => vec![
                (fragment(g, c, b, d, a, true, flag), 0.5),
                (fragment(g, b, c, a, d, true, flag), -0.5),
            ],
        },
        _ => return Err("choose 2, 3 or 4 atoms first".into()),
    };
    let note = alone.then(|| "no fragment can be cut off here, the atom alone moves".to_string());
    Ok(Plan { moves, note })
}

/// Distance (2 atoms), angle (3) or dihedral (4) of the chosen atoms, between
/// nearest images in a periodic cell.
pub fn measure(f: &Frame, sel: &[usize]) -> Option<f64> {
    match *cell::chain(f, sel)?.as_slice() {
        [a, b] => Some((b - a).norm()),
        [a, b, c] => Some(angle_deg(a, b, c)),
        [a, b, c, d] => Some(dihedral_deg(a, b, c, d)),
        _ => None,
    }
}

pub fn set_value(f: &mut Frame, sel: &[usize], plan: &Plan, target: f64) -> Res<()> {
    let g = match f.lattice() {
        Some(_) => Graph::of(f),
        None => Graph::default(),
    };
    set_value_with(f, &g, sel, plan, target)
}

/// `set_value` for a caller that has the bonds of `f` at hand.
pub fn set_value_with(
    f: &mut Frame,
    g: &Graph,
    sel: &[usize],
    plan: &Plan,
    target: f64,
) -> Res<()> {
    if f.lattice().is_none() {
        return set_contiguous(f, sel, plan, target);
    }
    measure(f, sel).ok_or("choose 2, 3 or 4 atoms first")?;
    // Work on whole molecules, then put every atom back into its image.
    let shifts = cell::unwrap_shifts(f, g, sel);
    let mut whole = f.clone();
    cell::apply_shifts(&mut whole, &shifts, false);
    whole.pbc = [false; 3];
    set_contiguous(&mut whole, sel, plan, target)?;
    whole.pbc = f.pbc;
    cell::apply_shifts(&mut whole, &shifts, true);
    *f = whole;
    Ok(())
}

fn set_contiguous(f: &mut Frame, sel: &[usize], plan: &Plan, target: f64) -> Res<()> {
    let current = measure(f, sel).ok_or("choose 2, 3 or 4 atoms first")?;
    if !target.is_finite() {
        return Err("not a finite number".into());
    }
    let p: Vec<Vec3> = sel.iter().map(|&i| f.atoms[i].pos).collect();
    match sel.len() {
        2 => {
            if !(0.1..=1000.0).contains(&target) {
                return Err("a distance must be between 0.1 and 1000 Angstrom".into());
            }
            let u = (p[1] - p[0]).unit().unwrap_or(v3(1.0, 0.0, 0.0));
            for (set, w) in &plan.moves {
                for &i in set {
                    f.atoms[i].pos = f.atoms[i].pos + u * ((target - current) * w);
                }
            }
        }
        3 | 4 => {
            let (origin, axis, delta) = if sel.len() == 3 {
                if !(0.0..=180.0).contains(&target) {
                    return Err("an angle must be between 0 and 180 degrees".into());
                }
                let (ba, bc) = (p[0] - p[1], p[2] - p[1]);
                let axis = ba
                    .cross(bc)
                    .unit()
                    .unwrap_or_else(|| ba.unit().unwrap_or(v3(1.0, 0.0, 0.0)).any_perpendicular());
                (p[1], axis, target - current)
            } else {
                let axis = (p[2] - p[1]).unit().ok_or("atoms B and C coincide")?;
                let linear = |a: Vec3, b: Vec3| angle_between(a, b).sin() < 1e-4;
                if linear(p[0] - p[1], axis) || linear(p[3] - p[2], axis) {
                    return Err("the dihedral is undefined: three atoms are collinear".into());
                }
                let delta = (target - current + 180.0).rem_euclid(360.0) - 180.0;
                (p[2], axis, delta)
            };
            for (set, w) in &plan.moves {
                for &i in set {
                    f.atoms[i].pos =
                        rotate_about(f.atoms[i].pos, origin, axis, delta.to_radians() * w);
                }
            }
        }
        _ => return Err("choose 2, 3 or 4 atoms first".into()),
    }
    Ok(())
}

fn fibonacci_sphere(n: usize) -> impl Iterator<Item = Vec3> {
    let golden = PI * (3.0 - 5f64.sqrt());
    (0..n).map(move |i| {
        let z = 1.0 - 2.0 * (i as f64 + 0.5) / n as f64;
        let r = (1.0 - z * z).sqrt();
        let (s, c) = (golden * i as f64).sin_cos();
        v3(r * c, r * s, z)
    })
}

/// The direction farthest (largest smallest angle) from all of `used`.
fn farthest(used: &[Vec3]) -> Vec3 {
    if used.is_empty() {
        return v3(1.0, 0.0, 0.0);
    }
    if used.len() == 1 {
        return -used[0];
    }
    let mut best = (f64::MIN, v3(1.0, 0.0, 0.0));
    for d in fibonacci_sphere(600) {
        let worst = used
            .iter()
            .map(|&u| angle_between(u, d))
            .fold(f64::MAX, f64::min);
        if worst > best.0 {
            best = (worst, d);
        }
    }
    best.1
}

/// Directions for `count` new neighbours of atom `i`, following the usual
/// linear, trigonal or tetrahedral arrangement where the valence tells which.
pub fn open_directions(f: &Frame, g: &Graph, i: usize, count: usize) -> Vec<Vec3> {
    let nbrs: Vec<usize> = g.neighbors(i).collect();
    let mut used: Vec<Vec3> = g.vectors(f, i).filter_map(|(_, v)| v.unit()).collect();
    let z = f.atoms[i].z;
    let extra = g.extra_bonds(i);
    // The lone pair of a nitrogen next to a multiple bond joins it: flat.
    // (Sulfonyl and phosphoryl groups do not flatten it.)
    let conjugated = z == 7
        && nbrs
            .iter()
            .any(|&j| matches!(f.atoms[j].z, 6 | 7) && g.extra_bonds(j) > 0);
    let shape = if matches!(z, 5..=8 | 14..=16) && extra >= 2 {
        2
    } else if z == 5 || (matches!(z, 6..=8 | 14..=16) && extra == 1) || conjugated {
        3
    } else {
        4
    };
    let mut out = Vec::new();
    while out.len() < count {
        let left = count - out.len();
        let next: Vec<Vec3> = match (shape, used.len()) {
            (_, 0) => {
                let t = 1.0 / 3f64.sqrt();
                let set = match shape {
                    2 => vec![v3(1.0, 0.0, 0.0), v3(-1.0, 0.0, 0.0)],
                    3 => vec![
                        v3(1.0, 0.0, 0.0),
                        v3(-0.5, 3f64.sqrt() / 2.0, 0.0),
                        v3(-0.5, -(3f64.sqrt()) / 2.0, 0.0),
                    ],
                    _ => vec![v3(t, t, t), v3(t, -t, -t), v3(-t, t, -t), v3(-t, -t, t)],
                };
                set.into_iter().take(left).collect()
            }
            (3, 1) | (4, 1) => {
                let axis = used[0];
                // A reference from the neighbour's other neighbour keeps sp2
                // atoms planar and sp3 atoms staggered.
                let reference = nbrs
                    .first()
                    .and_then(|&j| g.vectors(f, j).find(|&(k, _)| k != i).map(|(_, v)| v))
                    .and_then(|r| (r - axis * r.dot(axis)).unit())
                    .unwrap_or_else(|| axis.any_perpendicular());
                let (tilt, turns): (f64, &[f64]) = if shape == 3 {
                    (120.0, &[0.0, 180.0])
                } else {
                    (109.47, &[180.0, 60.0, -60.0])
                };
                let (s, c) = tilt.to_radians().sin_cos();
                turns
                    .iter()
                    .take(left)
                    .map(|t| {
                        axis * c
                            + rotate_about(reference, Vec3::default(), axis, t.to_radians()) * s
                    })
                    .collect()
            }
            (4, 2) => {
                let back = (-(used[0] + used[1]))
                    .unit()
                    .unwrap_or_else(|| used[0].any_perpendicular());
                let side = used[0]
                    .cross(used[1])
                    .unit()
                    .unwrap_or_else(|| back.any_perpendicular());
                let (s, c) = (109.47f64 / 2.0).to_radians().sin_cos();
                [back * c + side * s, back * c - side * s]
                    .into_iter()
                    .take(left)
                    .collect()
            }
            (3, 2) | (4, 3) => {
                let sum = used.iter().fold(Vec3::default(), |a, &b| a + b);
                vec![(-sum).unit().unwrap_or_else(|| farthest(&used))]
            }
            _ => vec![farthest(&used)],
        };
        for d in next {
            used.push(d);
            out.push(d);
        }
    }
    out
}

pub fn add_hydrogens(f: &mut Frame, g: &Graph, i: usize, count: usize) {
    let r = element::covalent_radius(f.atoms[i].z) + element::covalent_radius(1);
    let centre = f.atoms[i].pos;
    for d in open_directions(f, g, i, count) {
        f.atoms.push(Atom {
            z: 1,
            pos: centre + d * r,
        });
    }
}

/// Hydrogens the valence of atom `i` still allows, given the multiple bonds
/// estimated for the structure that `g` was made from.
pub fn missing_h(_f: &Frame, g: &Graph, i: usize) -> usize {
    g.open_valence(i)
}

/// Fill the given atoms; all counts come from the bonds before any change.
pub fn fill_hydrogens(f: &mut Frame, g: &Graph, atoms: &[usize]) -> usize {
    let before = f.atoms.len();
    let todo: Vec<(usize, usize)> = atoms
        .iter()
        .map(|&i| (i, missing_h(f, g, i)))
        .filter(|&(_, n)| n > 0)
        .collect();
    // The graph grows along, so that later atoms see the new hydrogens
    // (ethylene comes out planar).
    let mut g = g.clone();
    for (i, n) in todo {
        add_hydrogens(f, &g, i, n);
        while g.len() < f.atoms.len() {
            g.attach(i);
        }
    }
    f.atoms.len() - before
}

/// Remove atoms; returns the new index of every old atom.
pub fn delete(f: &mut Frame, drop: &BTreeSet<usize>) -> Vec<Option<usize>> {
    let mut map = Vec::with_capacity(f.atoms.len());
    let mut kept = Vec::with_capacity(f.atoms.len());
    for (i, a) in f.atoms.iter().enumerate() {
        if drop.contains(&i) {
            map.push(None);
        } else {
            map.push(Some(kept.len()));
            kept.push(*a);
        }
    }
    f.atoms = kept;
    map
}

/// Put a group so that its attaching atom sits at `at` and its bond points
/// along `dir`, turned (5 degree steps) as far from the other atoms as possible.
/// Returns the index of the attaching atom.
pub fn place_group(f: &mut Frame, group: &Group, at: Vec3, dir: Vec3) -> usize {
    let dir = dir.unit().unwrap_or(v3(1.0, 0.0, 0.0));
    let x = v3(1.0, 0.0, 0.0);
    let axis = x.cross(dir).unit().unwrap_or_else(|| x.any_perpendicular());
    let angle = angle_between(x, dir);
    let origin = Vec3::default();
    let atoms: Vec<Atom> = group
        .build()
        .into_iter()
        .map(|a| Atom {
            z: a.z,
            pos: rotate_about(a.pos, origin, axis, angle) + at,
        })
        .collect();

    // Only atoms that can be reached matter for the choice of the torsion.
    let lattice = f.lattice();
    let near: Vec<Vec3> = f
        .atoms
        .iter()
        .map(|a| lattice.map_or(a.pos, |l| at + l.minimum_image(a.pos - at)))
        .filter(|&p| (p - at).norm() < 12.0)
        .collect();
    let mut best = (f64::MIN, atoms.clone());
    for step in 0..72 {
        let turned: Vec<Atom> = atoms
            .iter()
            .map(|a| Atom {
                z: a.z,
                pos: rotate_about(a.pos, at, dir, (step as f64 * 5.0).to_radians()),
            })
            .collect();
        // Sum of short-range repulsions: smoother than the closest contact alone.
        let score: f64 = -turned
            .iter()
            .skip(1)
            .flat_map(|a| {
                near.iter()
                    .map(move |&p| 1.0 / (a.pos - p).norm().max(0.3).powi(6))
            })
            .sum::<f64>();
        if score > best.0 + 1e-9 {
            best = (score, turned);
        }
        if near.is_empty() || atoms.len() == 1 {
            break;
        }
    }
    let first = f.atoms.len();
    f.atoms.extend(best.1);
    first
}

/// What goes on an atom: a single element or a substituent.
#[derive(Clone, Copy)]
pub enum Piece {
    Element(u8),
    Group(&'static Group),
}

impl Piece {
    pub fn element(&self) -> u8 {
        match self {
            Piece::Element(z) => *z,
            Piece::Group(g) => g.attach_element(),
        }
    }
}

/// Add a piece bonded to `parent` (pointing along `dir`), or free at `free_at`.
/// With `fill`, a parent that has no free valence gives up the hydrogen closest
/// to `dir` and the piece takes its place; a parent that is itself a bonded
/// hydrogen is replaced.
/// Returns the index map (if a hydrogen went) and the new attaching atom.
pub fn add_piece(
    f: &mut Frame,
    g: &Graph,
    piece: Piece,
    parent: Option<usize>,
    dir: Option<Vec3>,
    free_at: Vec3,
    fill: bool,
) -> (Option<Vec<Option<usize>>>, usize) {
    let mut map = None;
    let (at, dir) = match parent {
        Some(mut p) => {
            let mut dir = dir.and_then(Vec3::unit);
            let mut graph = None;
            // Building on the H of a C-H means building on the C.
            let on_h = (f.atoms[p].z == 1 && g.degree(p) == 1)
                .then(|| g.vectors(f, p).next())
                .flatten();
            if let Some((q, towards)) = on_h.filter(|_| fill && piece.element() != 1) {
                dir = (-towards).unit().or(dir);
                let m = delete(f, &BTreeSet::from([p]));
                p = m[q].unwrap_or(0);
                map = Some(m);
                graph = Some(Graph::of(f));
            } else if fill && piece.element() != 1 && missing_h(f, g, p) == 0 {
                let turn = |v: Vec3| match (v.unit(), dir) {
                    (Some(h), Some(d)) => angle_between(h, d),
                    _ => 0.0,
                };
                let h = g
                    .vectors(f, p)
                    .filter(|&(j, _)| f.atoms[j].z == 1 && g.degree(j) == 1)
                    .min_by(|a, b| turn(a.1).total_cmp(&turn(b.1)));
                if let Some((h, towards)) = h {
                    dir = towards.unit().or(dir);
                    let m = delete(f, &BTreeSet::from([h]));
                    p = m[p].unwrap_or(0);
                    map = Some(m);
                    graph = Some(Graph::of(f));
                }
            }
            let g = graph.as_ref().unwrap_or(g);
            let dir = dir.unwrap_or_else(|| open_directions(f, g, p, 1)[0]);
            let r =
                element::covalent_radius(f.atoms[p].z) + element::covalent_radius(piece.element());
            (f.atoms[p].pos + dir * r, dir)
        }
        None => (free_at, v3(1.0, 0.0, 0.0)),
    };
    let new = match piece {
        Piece::Element(z) => {
            f.atoms.push(Atom { z, pos: at });
            f.atoms.len() - 1
        }
        Piece::Group(group) => place_group(f, group, at, dir),
    };
    // A group already carries its atoms; a free one still needs its open bond.
    let element_piece = matches!(piece, Piece::Element(_));
    let free_group = parent.is_none() && !element_piece;
    if (fill && element_piece) || free_group {
        let graph = Graph::of(f);
        fill_hydrogens(f, &graph, &[new]);
    }
    (map, new)
}

/// Replace atom B and everything on its side of the bond A-B by a piece.
/// Returns the index map and the new indices of A and of the attaching atom.
pub fn replace_side(
    f: &mut Frame,
    g: &Graph,
    a: usize,
    b: usize,
    piece: Piece,
    fill: bool,
) -> Res<(Vec<Option<usize>>, usize, usize)> {
    if a == b {
        return Err("choose two different atoms".into());
    }
    let side = g
        .side(b, a)
        .ok_or("the bond is part of a ring: the side of B cannot be replaced")?;
    if side.contains(&a) {
        return Err("A is on the side of B".into());
    }
    let dir = g
        .vectors(f, a)
        .find(|&(j, _)| j == b)
        .ok_or("choose the two bonded atoms A and B")?
        .1
        .unit()
        .ok_or("atoms A and B coincide")?;
    let map = delete(f, &side.into_iter().collect());
    let a = map[a].ok_or("A was removed")?;
    let r = element::covalent_radius(f.atoms[a].z) + element::covalent_radius(piece.element());
    let at = f.atoms[a].pos + dir * r;
    let new = match piece {
        Piece::Element(z) => {
            f.atoms.push(Atom { z, pos: at });
            let new = f.atoms.len() - 1;
            if fill {
                let graph = Graph::of(f);
                fill_hydrogens(f, &graph, &[new]);
            }
            new
        }
        Piece::Group(group) => place_group(f, group, at, dir),
    };
    Ok((map, a, new))
}

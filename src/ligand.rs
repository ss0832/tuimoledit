// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Ligand exchange at a metal centre: remove ligands by a donor atom and put
//! new ones on the sites of a coordination polyhedron.

use std::collections::{BTreeSet, VecDeque};

use crate::bridge::{align, clash};
use crate::cell;
use crate::edit::{self, open_directions, place_group};
use crate::element;
use crate::geom::{angle_between, v3, Vec3};
use crate::groups::{self, Group, GROUPS};
use crate::mol::{Atom, Frame, Graph};

type Res<T> = Result<T, String>;

pub const GEOMETRIES: [&str; 6] = [
    "linear",
    "trigonal",
    "tetrahedral",
    "square",
    "tbp",
    "octahedral",
];

/// Unit vectors from the metal to the sites of a polyhedron.
pub fn sites(name: &str) -> Option<Vec<Vec3>> {
    let (x, y, z) = (v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0), v3(0.0, 0.0, 1.0));
    let h = 3f64.sqrt() / 2.0;
    let three = [x, v3(-0.5, h, 0.0), v3(-0.5, -h, 0.0)];
    let t = 1.0 / 3f64.sqrt();
    Some(match name {
        "linear" => vec![x, -x],
        "trigonal" => three.to_vec(),
        "tetrahedral" => vec![v3(t, t, t), v3(t, -t, -t), v3(-t, t, -t), v3(-t, -t, t)],
        "square" => vec![x, y, -x, -y],
        "tbp" => vec![z, -z, three[0], three[1], three[2]],
        "octahedral" => vec![x, y, z, -x, -y, -z],
        _ => return None,
    })
}

fn default_geometry(count: usize, metal: u8) -> &'static str {
    // d8 centres with four ligands are usually square planar.
    let square = matches!(metal, 45 | 46 | 77 | 78 | 79 | 28);
    match count {
        0..=2 => "linear",
        3 => "trigonal",
        4 if square => "square",
        4 => "tetrahedral",
        5 => "tbp",
        _ => "octahedral",
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Ligand {
    /// A substituent bonded through its attaching atom.
    Group(&'static str),
    Water,
    Ammonia,
    Carbonyl,
    Acetonitrile,
    Nitrosyl,
    Dinitrogen,
    Pyridine,
    Pme3,
    Pph3,
    En,
    Bpy,
    Acac,
    Oxalate,
}

pub const LIGANDS: [(&str, Ligand); 22] = [
    ("nh3", Ligand::Ammonia),
    ("h2o", Ligand::Water),
    ("co", Ligand::Carbonyl),
    ("cn", Ligand::Group("cn")),
    ("f", Ligand::Group("f")),
    ("cl", Ligand::Group("cl")),
    ("br", Ligand::Group("br")),
    ("i", Ligand::Group("i")),
    ("h", Ligand::Group("h")),
    ("oh", Ligand::Group("oh")),
    ("ome", Ligand::Group("ome")),
    ("me", Ligand::Group("me")),
    ("ph", Ligand::Group("ph")),
    ("py", Ligand::Pyridine),
    ("mecn", Ligand::Acetonitrile),
    ("no", Ligand::Nitrosyl),
    ("n2", Ligand::Dinitrogen),
    ("pme3", Ligand::Pme3),
    ("pph3", Ligand::Pph3),
    ("en", Ligand::En),
    ("bpy", Ligand::Bpy),
    ("acac", Ligand::Acac),
];

pub fn parse(name: &str) -> Option<Ligand> {
    if name.eq_ignore_ascii_case("ox") {
        return Some(Ligand::Oxalate);
    }
    LIGANDS
        .iter()
        .find(|l| l.0.eq_ignore_ascii_case(name))
        .map(|l| l.1)
}

impl Ligand {
    pub fn denticity(self) -> usize {
        match self {
            Ligand::En | Ligand::Bpy | Ligand::Acac | Ligand::Oxalate => 2,
            _ => 1,
        }
    }

    fn donor(self) -> u8 {
        match self {
            Ligand::Group(n) => groups::find(n).map_or(6, |i| GROUPS[i].attach_element()),
            Ligand::Carbonyl => 6,
            Ligand::Water | Ligand::Acac | Ligand::Oxalate => 8,
            Ligand::Pme3 | Ligand::Pph3 => 15,
            _ => 7,
        }
    }
}

/// Atoms of a simple monodentate ligand: the donor at the origin, the metal
/// toward -x.
fn simple(ligand: Ligand) -> Vec<Atom> {
    let group = |name: &str| groups::find(name).map(|i| &GROUPS[i]);
    let built = |g: Option<&Group>| g.map_or_else(Vec::new, Group::build);
    // (element, position)
    let atom = |z: u8, x: f64, y: f64, zz: f64| Atom {
        z,
        pos: v3(x, y, zz),
    };
    match ligand {
        Ligand::Group(n) => built(group(n)),
        Ligand::Water => vec![
            atom(8, 0.0, 0.0, 0.0),
            atom(1, 0.56, 0.0, 0.78),
            atom(1, 0.56, 0.0, -0.78),
        ],
        Ligand::Ammonia => vec![
            atom(7, 0.0, 0.0, 0.0),
            atom(1, 0.34, 0.95, 0.0),
            atom(1, 0.34, -0.475, 0.823),
            atom(1, 0.34, -0.475, -0.823),
        ],
        Ligand::Carbonyl => vec![atom(6, 0.0, 0.0, 0.0), atom(8, 1.14, 0.0, 0.0)],
        Ligand::Nitrosyl => vec![atom(7, 0.0, 0.0, 0.0), atom(8, 1.15, 0.0, 0.0)],
        Ligand::Dinitrogen => vec![atom(7, 0.0, 0.0, 0.0), atom(7, 1.10, 0.0, 0.0)],
        Ligand::Acetonitrile => vec![
            atom(7, 0.0, 0.0, 0.0),
            atom(6, 1.15, 0.0, 0.0),
            atom(6, 2.61, 0.0, 0.0),
            atom(1, 2.97, 1.028, 0.0),
            atom(1, 2.97, -0.514, 0.890),
            atom(1, 2.97, -0.514, -0.890),
        ],
        // The ring of free pyridine: N-C 1.34, C-C 1.39 Å, C-N-C 117 degrees.
        Ligand::Pyridine => vec![
            atom(7, 0.0, 0.0, 0.0),
            atom(6, 0.703, 1.140, 0.0),
            atom(6, 2.096, 1.195, 0.0),
            atom(6, 2.810, 0.0, 0.0),
            atom(6, 2.096, -1.195, 0.0),
            atom(6, 0.703, -1.140, 0.0),
            atom(1, 0.156, 2.077, 0.0),
            atom(1, 2.613, 2.149, 0.0),
            atom(1, 3.895, 0.0, 0.0),
            atom(1, 2.613, -2.149, 0.0),
            atom(1, 0.156, -2.077, 0.0),
        ],
        _ => Vec::new(),
    }
}

/// Put a monodentate ligand on the site; returns the donor index.
fn place_one(f: &mut Frame, metal: usize, ligand: Ligand, site: Vec3) -> usize {
    let r = element::covalent_radius(f.atoms[metal].z) + element::covalent_radius(ligand.donor());
    let at = f.atoms[metal].pos + site * r;
    if let Ligand::Pme3 | Ligand::Pph3 = ligand {
        // Phosphorus, then its three substituents about the M-P axis.
        f.atoms.push(Atom { z: 15, pos: at });
        let p = f.atoms.len() - 1;
        let arm = groups::find(if ligand == Ligand::Pme3 { "me" } else { "ph" });
        let side = site.any_perpendicular();
        let other = site.cross(side);
        let (s, c) = 64f64.to_radians().sin_cos();
        for k in 0..3 {
            let (sk, ck) = (f64::from(k) * 120.0).to_radians().sin_cos();
            let dir = site * c + (side * ck + other * sk) * s;
            if let Some(arm) = arm {
                let group = &GROUPS[arm];
                let bond = element::covalent_radius(15) + element::covalent_radius(6);
                place_group(f, group, at + dir * bond, dir);
            }
        }
        return p;
    }
    // The same placement as a substituent: turned away from the other atoms.
    let atoms = simple(ligand);
    let first = f.atoms.len();
    let x = v3(1.0, 0.0, 0.0);
    let placed: Vec<Atom> = atoms
        .iter()
        .map(|a| Atom {
            z: a.z,
            pos: align(a.pos, Vec3::default(), x, site) + at,
        })
        .collect();
    let others: Vec<Vec3> = f.atoms.iter().map(|a| a.pos).collect();
    let mut best = (f64::MAX, placed.clone());
    for step in 0..36 {
        let turned: Vec<Atom> = placed
            .iter()
            .map(|a| Atom {
                z: a.z,
                pos: crate::geom::rotate_about(a.pos, at, site, (step as f64 * 10.0).to_radians()),
            })
            .collect();
        let tail: Vec<Vec3> = turned.iter().skip(1).map(|a| a.pos).collect();
        let score = clash(&others, &tail);
        if score < best.0 - 1e-9 {
            best = (score, turned);
        }
        if tail.is_empty() {
            break;
        }
    }
    f.atoms.extend(best.1);
    first
}

/// The skeleton of a chelating ligand: donors first at (0, +-half), the other
/// atoms (x away from the metal, y toward the first donor, z out of plane) with
/// the number of hydrogens each still gets.
struct Chelate {
    donor: u8,
    half: f64,
    atoms: Vec<(u8, Vec3, usize)>,
}

fn chelate(ligand: Ligand) -> Chelate {
    let mirror = |half: &[(u8, f64, f64, f64, usize)]| -> Vec<(u8, Vec3, usize)> {
        half.iter()
            .flat_map(|&(z, x, y, zz, h)| [(z, v3(x, y, zz), h), (z, v3(x, -y, -zz), h)])
            .collect()
    };
    match ligand {
        Ligand::En => Chelate {
            donor: 7,
            half: 1.37,
            atoms: mirror(&[(6, 1.30, 0.72, 0.23, 2)]),
        },
        Ligand::Oxalate => Chelate {
            donor: 8,
            half: 1.34,
            atoms: mirror(&[(6, 1.12, 0.77, 0.0, 0), (8, 2.15, 1.40, 0.0, 0)]),
        },
        Ligand::Acac => {
            let mut atoms = mirror(&[(6, 1.26, 1.22, 0.0, 0)]);
            atoms.push((6, v3(1.95, 0.0, 0.0), 1));
            Chelate {
                donor: 8,
                half: 1.40,
                atoms,
            }
        }
        _ => {
            // 2,2'-bipyridine: two hexagons on the N-C2 edges.
            let n = v3(0.0, 1.36, 0.0);
            let c2 = v3(1.19, 0.74, 0.0);
            let edge = c2 - n;
            let mut out = v3(-edge.y, edge.x, 0.0).unit().unwrap_or(v3(0.0, 1.0, 0.0));
            if out.y < 0.0 {
                out = -out;
            }
            let centre = (n + c2) * 0.5 + out * (edge.norm() * 3f64.sqrt() / 2.0);
            // Step round the ring from N to C2 and onwards to C6.
            let turn = if edge.cross(centre - n).z > 0.0 {
                1.0
            } else {
                -1.0
            };
            let mut ring = vec![c2];
            let mut p = c2;
            for _ in 0..4 {
                p = crate::geom::rotate_about(
                    p,
                    centre,
                    v3(0.0, 0.0, 1.0),
                    turn * std::f64::consts::FRAC_PI_3,
                );
                ring.push(p);
            }
            let mut half = vec![(7u8, n.x, n.y, 0.0, 0)];
            half.extend(
                ring.iter()
                    .enumerate()
                    .map(|(k, p)| (6u8, p.x, p.y, 0.0, usize::from(k > 0))),
            );
            let mut atoms = mirror(&half);
            // The two nitrogens are the donors, listed separately.
            atoms.drain(0..2);
            Chelate {
                donor: 7,
                half: 1.36,
                atoms,
            }
        }
    }
}

/// Positions of a chelate on the two sites; donors first.
fn chelate_atoms(
    centre: Vec3,
    metal: u8,
    ligand: Ligand,
    s1: Vec3,
    s2: Vec3,
) -> Vec<(Atom, usize)> {
    let c = chelate(ligand);
    let r = element::covalent_radius(metal) + element::covalent_radius(c.donor);
    let b = (s1 + s2).unit().unwrap_or_else(|| s1.any_perpendicular());
    let p = (s1 - s2).unit().unwrap_or_else(|| b.any_perpendicular());
    let n = b.cross(p);
    // The ligand keeps its own bite; the metal distance sets how deep it sits.
    let depth = (r * r - c.half * c.half).max(0.25).sqrt();
    let mid = centre + b * depth;
    let at = |v: Vec3| mid + b * v.x + p * v.y + n * v.z;
    let donor = |y: f64| {
        (
            Atom {
                z: c.donor,
                pos: at(v3(0.0, y, 0.0)),
            },
            0,
        )
    };
    let mut out = vec![donor(c.half), donor(-c.half)];
    out.extend(c.atoms.iter().map(|&(z, v, h)| (Atom { z, pos: at(v) }, h)));
    out
}

fn place_chelate(f: &mut Frame, metal: usize, ligand: Ligand, s1: Vec3, s2: Vec3) {
    let built = chelate_atoms(f.atoms[metal].pos, f.atoms[metal].z, ligand, s1, s2);
    let first = f.atoms.len();
    f.atoms.extend(built.iter().map(|b| b.0));
    // Explicit hydrogen counts: the ring carbons of a template would otherwise
    // be read from bond lengths.
    for (k, &(_, h)) in built.iter().enumerate() {
        if h > 0 {
            let g = Graph::of(f);
            edit::add_hydrogens(f, &g, first + k, h);
        }
    }
    match ligand {
        Ligand::En => {
            for donor in [first, first + 1] {
                let g = Graph::of(f);
                edit::add_hydrogens(f, &g, donor, 2);
            }
        }
        Ligand::Acac => {
            let centre = (f.atoms[first + 2].pos
                + f.atoms[first + 3].pos
                + f.atoms[first].pos
                + f.atoms[first + 1].pos)
                * 0.25;
            if let Some(me) = groups::find("me") {
                for carbon in [first + 2, first + 3] {
                    let dir = (f.atoms[carbon].pos - centre)
                        .unit()
                        .unwrap_or_else(|| open_directions(f, &Graph::of(f), carbon, 1)[0]);
                    let at = f.atoms[carbon].pos + dir * 1.50;
                    place_group(f, &GROUPS[me], at, dir);
                }
            }
        }
        _ => {}
    }
}

/// Every atom of the ligand that holds `donor`, not passing through the metal.
fn ligand_atoms(f: &Frame, g: &Graph, metal: usize, donor: usize) -> Res<Vec<usize>> {
    let mut seen = vec![false; f.atoms.len()];
    seen[metal] = true;
    seen[donor] = true;
    let mut queue = VecDeque::from([donor]);
    let mut out = vec![donor];
    while let Some(i) = queue.pop_front() {
        for j in g.neighbors(i) {
            if !seen[j] {
                if element::is_metal(f.atoms[j].z) {
                    return Err("the ligand bridges to another metal".into());
                }
                seen[j] = true;
                out.push(j);
                queue.push_back(j);
            }
        }
    }
    Ok(out)
}

/// Rotate the ideal polyhedron so that the existing donor directions fall on
/// its vertices as well as possible; returns all vertices and the free ones.
fn orient(ideal: &[Vec3], existing: &[Vec3]) -> (Vec<Vec3>, Vec<usize>) {
    let mut best: (f64, Vec<Vec3>, Vec<usize>) = (f64::MAX, ideal.to_vec(), Vec::new());
    let mut map = Vec::new();
    let mut used = vec![false; ideal.len()];
    search(ideal, existing, &mut map, &mut used, &mut best);
    let free = (0..ideal.len()).filter(|i| !best.2.contains(i)).collect();
    (best.1, free)
}

/// Orthonormal basis from two non-collinear vectors.
fn basis(a: Vec3, b: Vec3) -> Option<[Vec3; 3]> {
    let t1 = a.unit()?;
    let c = a.cross(b);
    (c.norm() > 0.2).then_some(())?;
    let t2 = c.unit()?;
    Some([t1, t2, t1.cross(t2)])
}

fn search(
    ideal: &[Vec3],
    existing: &[Vec3],
    map: &mut Vec<usize>,
    used: &mut [bool],
    best: &mut (f64, Vec<Vec3>, Vec<usize>),
) {
    if map.len() < existing.len() {
        for v in 0..ideal.len() {
            if !used[v] {
                used[v] = true;
                map.push(v);
                search(ideal, existing, map, used, best);
                map.pop();
                used[v] = false;
            }
        }
        return;
    }
    let k = existing.len();
    let pair = (0..k)
        .flat_map(|i| (i + 1..k).map(move |j| (i, j)))
        .find_map(|(i, j)| {
            let v = basis(ideal[map[i]], ideal[map[j]])?;
            let e = basis(existing[i], existing[j])?;
            Some((v, e))
        });
    let turned: Vec<Vec3> = match pair {
        Some((v, e)) => ideal
            .iter()
            .map(|&x| e[0] * v[0].dot(x) + e[1] * v[1].dot(x) + e[2] * v[2].dot(x))
            .collect(),
        None if k > 0 => ideal
            .iter()
            .map(|&x| align(x, Vec3::default(), ideal[map[0]], existing[0]))
            .collect(),
        None => ideal.to_vec(),
    };
    let error: f64 = existing
        .iter()
        .zip(map.iter())
        .map(|(&e, &v)| angle_between(e, turned[v]).powi(2))
        .sum();
    if error < best.0 - 1e-9 {
        *best = (error, turned, map.clone());
    }
}

pub struct Exchange<'a> {
    pub metal: usize,
    /// A donor atom of each ligand to remove.
    pub remove: &'a [usize],
    pub add: &'a [Ligand],
    pub geometry: Option<&'a str>,
    /// Sites to leave empty.
    pub vacant: usize,
}

/// Whether two sites are close enough for one chelate to hold both.
fn cis(vertices: &[Vec3], a: usize, b: usize) -> bool {
    (60.0..135.0).contains(&angle_between(vertices[a], vertices[b]).to_degrees())
}

/// Whether `count` chelates fit on the free sites, each on a pair of its own.
fn room_for(vertices: &[Vec3], free: &[usize], count: usize) -> bool {
    if count == 0 {
        return true;
    }
    let Some((&a, others)) = free.split_first() else {
        return false;
    };
    // The first free site is either one end of a chelate or left unused.
    others.iter().any(|&b| {
        let rest: Vec<usize> = others.iter().copied().filter(|&v| v != b).collect();
        cis(vertices, a, b) && room_for(vertices, &rest, count - 1)
    }) || room_for(vertices, others, count)
}

/// Returns the index map of the removal and the new index of the metal.
pub fn exchange(f: &mut Frame, g: &Graph, x: &Exchange) -> Res<(Vec<Option<usize>>, usize)> {
    // Work on whole molecules, then put every old atom back into its image.
    let shifts = cell::unwrap_shifts(f, g, &[x.metal]);
    cell::apply_shifts(f, &shifts, false);
    let (map, metal) = exchange_whole(f, g, x)?;
    cell::restore_shifts(f, &shifts, &map);
    Ok((map, metal))
}

fn exchange_whole(f: &mut Frame, g: &Graph, x: &Exchange) -> Res<(Vec<Option<usize>>, usize)> {
    let metal = x.metal;
    if !element::is_metal(f.atoms[metal].z) {
        return Err("choose the metal centre first".into());
    }
    let neighbours: Vec<usize> = g.neighbors(metal).collect();
    let mut gone = BTreeSet::new();
    for &d in x.remove {
        if !neighbours.contains(&d) {
            return Err(format!("atom {} is not bonded to the metal", d + 1));
        }
        gone.extend(ligand_atoms(f, g, metal, d)?);
    }
    let map = edit::delete(f, &gone);
    let metal = map[metal].ok_or("the metal was removed")?;
    if x.add.is_empty() {
        return Ok((map, metal));
    }

    let centre = f.atoms[metal].pos;
    let existing: Vec<Vec3> = neighbours
        .iter()
        .filter_map(|&i| map[i])
        .filter_map(|i| (f.atoms[i].pos - centre).unit())
        .collect();
    let wanted: usize = x.add.iter().map(|l| l.denticity()).sum();
    let count = existing.len() + wanted + x.vacant;
    let name = match x.geometry {
        Some(name) => name,
        None => {
            let mut sites = count.max(neighbours.len().min(6));
            // A chelate needs neighbouring sites, which a linear centre lacks.
            if x.add.iter().any(|l| l.denticity() > 1) {
                sites = sites.max(4);
            }
            default_geometry(sites, f.atoms[metal].z)
        }
    };
    let ideal = sites(name).ok_or_else(|| format!("geometry is one of {GEOMETRIES:?}"))?;
    if count > ideal.len() {
        return Err(format!(
            "{name} has {} sites, {count} are needed",
            ideal.len()
        ));
    }
    let (vertices, mut free) = orient(&ideal, &existing);

    // Chelates first: they need two neighbouring sites.
    let mut order: Vec<Ligand> = x.add.to_vec();
    order.sort_by_key(|l| std::cmp::Reverse(l.denticity()));
    let mut chelates = order.iter().filter(|l| l.denticity() == 2).count();
    for ligand in order {
        if ligand.denticity() == 2 {
            chelates -= 1;
            let others: Vec<Vec3> = f.atoms.iter().map(|a| a.pos).collect();
            let mut best: Option<(f64, usize, usize)> = None;
            for (i, &a) in free.iter().enumerate() {
                for (j, &b) in free.iter().enumerate() {
                    if i == j || !cis(&vertices, a, b) {
                        continue;
                    }
                    // The chelates still to come need their pairs too.
                    let rest: Vec<usize> =
                        free.iter().copied().filter(|&v| v != a && v != b).collect();
                    if !room_for(&vertices, &rest, chelates) {
                        continue;
                    }
                    let built =
                        chelate_atoms(centre, f.atoms[metal].z, ligand, vertices[a], vertices[b]);
                    let pos: Vec<Vec3> = built.iter().map(|b| b.0.pos).collect();
                    let score = clash(&others, &pos);
                    if best.is_none_or(|b| score < b.0 - 1e-9) {
                        best = Some((score, a, b));
                    }
                }
            }
            let (_, a, b) =
                best.ok_or("a chelate needs two cis sites, and the free ones are trans")?;
            free.retain(|&v| v != a && v != b);
            place_chelate(f, metal, ligand, vertices[a], vertices[b]);
        } else {
            let site = *free.first().ok_or("no free site is left")?;
            free.remove(0);
            place_one(f, metal, ligand, vertices[site]);
        }
    }
    Ok((map, metal))
}

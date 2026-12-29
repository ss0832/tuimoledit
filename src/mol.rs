// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Structures, perceived bonds and the bond graph.

use std::collections::{HashMap, VecDeque};

use crate::cell::{self, Lattice, Shift};
use crate::chem;
use crate::element;
use crate::geom::Vec3;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Atom {
    pub z: u8,
    pub pos: Vec3,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Frame {
    pub atoms: Vec<Atom>,
    pub comment: String,
    pub cell: Option<[Vec3; 3]>,
    /// The lattice directions along which the structure repeats.
    pub pbc: [bool; 3],
    /// Total charge and spin multiplicity, when the file gave them.
    pub state: Option<(i32, u32)>,
    /// The structure or its state was changed after reading.
    pub edited: bool,
}

impl Frame {
    /// The periodic lattice, if the structure has a usable one.
    pub fn lattice(&self) -> Option<Lattice> {
        self.cell.and_then(|c| Lattice::new(c, self.pbc))
    }
}

/// Largest number of periodic images looked at when bonds are searched.
const MAX_IMAGES: usize = 3_000_000;

/// Most bonds of one atom, far beyond any matter. Only piled-up atoms come
/// near it; without a limit their bonds grow with the square of their number.
const MAX_BONDS: usize = 200;

#[derive(Clone, Copy, Debug)]
pub struct Bond {
    pub i: usize,
    pub j: usize,
    /// 1, 2 or 3 as the valences of the atoms allow; 1.5 where the length
    /// lies between single and double.
    pub order: f64,
    /// The bond goes from `i` to the image of `j` moved by this many cells.
    pub shift: Shift,
}

#[derive(Clone, Debug, Default)]
pub struct Graph {
    pub bonds: Vec<Bond>,
    adj: Vec<Vec<(usize, f64, Shift)>>,
    /// For each atom the valence it is taken to have and how much of it goes
    /// into double and triple bonds (`chem::share`).
    shared: Vec<(u8, u8)>,
    /// The whole order of each bond, as a connection table writes it.
    table: Vec<u8>,
}

/// Single bonds from these elements to oxygen are already short (Si-O 1.63,
/// P-O 1.60 A): that length does not mean a partial double bond.
fn oxide(za: u8, zb: u8) -> bool {
    let other = |z: u8| matches!(z, 5 | 14..=16 | 32..=34);
    (za == 8 && other(zb)) || (zb == 8 && other(za))
}

fn guess_order(za: u8, zb: u8, dist: f64) -> f64 {
    let can_multiple = |z: u8| matches!(z, 5..=8 | 14..=16 | 32..=34);
    if !can_multiple(za) || !can_multiple(zb) {
        return 1.0;
    }
    let ratio = dist / (element::covalent_radius(za) + element::covalent_radius(zb));
    if ratio < 0.83 {
        3.0
    } else if ratio < 0.91 {
        2.0
    } else if ratio < 0.95 && za == 8 && zb == 8 {
        // O2 itself (1.21 A); there is no aromatic O-O.
        2.0
    } else if ratio < 0.95 && !oxide(za, zb) {
        1.5
    } else {
        1.0
    }
}

/// Side of the boxes of the cell list: the longest bond these atoms can form,
/// so that bonded atoms are always in the same or in adjacent boxes.
/// Half of the longest bond of an element, over 1.2.
fn reach(z: u8) -> f64 {
    if z == 9 {
        0.70
    } else {
        element::covalent_radius(z)
    }
}

fn box_size(atoms: &[Atom]) -> f64 {
    let largest = atoms.iter().map(|a| reach(a.z)).fold(0.0, f64::max);
    (2.4 * largest + 1e-6).max(1.0)
}

type Key = (i64, i64, i64);

fn key(p: Vec3, size: f64) -> Key {
    (
        (p.x / size).floor() as i64,
        (p.y / size).floor() as i64,
        (p.z / size).floor() as i64,
    )
}

/// Points sorted into boxes, to find those near a given one quickly.
struct Boxes {
    size: f64,
    low: Key,
    dims: Key,
    /// Dense boxes: where each starts in `items`. Empty for sparse ones.
    start: Vec<usize>,
    items: Vec<usize>,
    /// Structures spread thinly over a large volume.
    sparse: HashMap<Key, Vec<usize>>,
}

impl Boxes {
    fn new(points: &[Vec3], size: f64) -> Boxes {
        let keys: Vec<Key> = points.iter().map(|&p| key(p, size)).collect();
        let first = keys.first().copied().unwrap_or_default();
        let (low, high) = keys.iter().fold((first, first), |(l, h), k| {
            (
                (l.0.min(k.0), l.1.min(k.1), l.2.min(k.2)),
                (h.0.max(k.0), h.1.max(k.1), h.2.max(k.2)),
            )
        });
        let dims = (
            high.0.saturating_sub(low.0).saturating_add(1),
            high.1.saturating_sub(low.1).saturating_add(1),
            high.2.saturating_sub(low.2).saturating_add(1),
        );
        let mut boxes = Boxes {
            size,
            low,
            dims,
            start: Vec::new(),
            items: Vec::new(),
            sparse: HashMap::new(),
        };
        let cells = dims
            .0
            .checked_mul(dims.1)
            .and_then(|x| x.checked_mul(dims.2))
            .and_then(|x| usize::try_from(x).ok())
            .filter(|&c| c <= 8 * points.len() + 4096);
        let Some(cells) = cells else {
            for (i, k) in keys.into_iter().enumerate() {
                boxes.sparse.entry(k).or_default().push(i);
            }
            return boxes;
        };
        // Counting sort: indices stay in order inside each box.
        let slots: Vec<usize> = keys
            .iter()
            .map(|k| boxes.slot(*k).unwrap_or_default())
            .collect();
        let mut start = vec![0usize; cells + 1];
        for &c in &slots {
            start[c + 1] += 1;
        }
        for c in 0..cells {
            start[c + 1] += start[c];
        }
        let mut next = start.clone();
        let mut items = vec![0; points.len()];
        for (i, c) in slots.into_iter().enumerate() {
            items[next[c]] = i;
            next[c] += 1;
        }
        boxes.start = start;
        boxes.items = items;
        boxes
    }

    fn slot(&self, k: Key) -> Option<usize> {
        let (x, y, z) = (k.0 - self.low.0, k.1 - self.low.1, k.2 - self.low.2);
        let inside = x >= 0 && y >= 0 && z >= 0 && x < self.dims.0 && y < self.dims.1;
        (inside && z < self.dims.2).then(|| ((x * self.dims.1 + y) * self.dims.2 + z) as usize)
    }

    /// Call `f` with the index of every point in the boxes around `p`.
    fn around(&self, p: Vec3, mut f: impl FnMut(usize)) {
        let k = key(p, self.size);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let near = (
                        k.0.saturating_add(dx),
                        k.1.saturating_add(dy),
                        k.2.saturating_add(dz),
                    );
                    if self.start.is_empty() {
                        for &i in self.sparse.get(&near).into_iter().flatten() {
                            f(i);
                        }
                    } else if let Some(c) = self.slot(near) {
                        for &i in &self.items[self.start[c]..self.start[c + 1]] {
                            f(i);
                        }
                    }
                }
            }
        }
    }
}

fn bonded(a: Atom, b: Atom, dist: f64) -> Option<f64> {
    if a.z == 0 || b.z == 0 {
        return None;
    }
    // The bonds of F2 (1.41 Å) and FO-OF (1.58 Å) are long for their radii.
    let limit = match (a.z.min(b.z), a.z.max(b.z)) {
        (9, 9) => 1.55,
        (8, 9) => 1.65,
        _ => 1.2 * (element::covalent_radius(a.z) + element::covalent_radius(b.z)),
    };
    (dist < limit && dist > 0.1).then(|| guess_order(a.z, b.z, dist))
}

impl Graph {
    fn empty(n: usize) -> Graph {
        Graph {
            bonds: Vec::new(),
            adj: vec![Vec::new(); n],
            shared: Vec::new(),
            table: Vec::new(),
        }
    }

    /// Decide which bonds are multiple, once all of them are known.
    /// `vector` gives the vector along a bond.
    fn settle(&mut self, atoms: &[Atom], vector: impl Fn(&Bond) -> Vec3) {
        let z: Vec<u8> = atoms.iter().map(|a| a.z).collect();
        let links: Vec<chem::Link> = self
            .bonds
            .iter()
            .map(|b| chem::Link {
                i: b.i,
                j: b.j,
                vector: vector(b),
            })
            .collect();
        let sharing = chem::share(&z, &links);
        self.shared = sharing.valence.iter().copied().zip(sharing.extra).collect();
        for k in 0..self.bonds.len() {
            let b = self.bonds[k];
            let shared = 1 + sharing.placed[k];
            // The two N-O of a nitro group stay alike: without the charges, a
            // table with one of them single would read as N-OH.
            let nitro = |n: usize, o: usize| {
                z[n] == 7 && z[o] == 8 && sharing.valence[n] == 4 && self.adj[n].len() == 3
            };
            let (order, table) = if sharing.single[k] {
                (1.0, 1)
            } else if b.order > 1.0 && (nitro(b.i, b.j) || nitro(b.j, b.i)) {
                (b.order, 2)
            } else if b.order == 1.5 {
                (1.5, shared)
            } else {
                (f64::from(shared), shared)
            };
            self.table.push(table);
            if order != b.order {
                self.bonds[k].order = order;
                for (i, j, shift) in [(b.i, b.j, b.shift), (b.j, b.i, cell::neg(b.shift))] {
                    for e in &mut self.adj[i] {
                        if e.0 == j && e.2 == shift {
                            e.1 = order;
                        }
                    }
                }
            }
        }
    }

    /// The order of bond `k` for a connection table (1, 2 or 3).
    pub(crate) fn table_order(&self, k: usize) -> u8 {
        self.table.get(k).copied().unwrap_or(1)
    }

    /// Bonds atom `i` shares beyond one to each neighbour: 1 for a double
    /// bond, 2 for a triple bond or two double bonds.
    pub(crate) fn extra_bonds(&self, i: usize) -> u8 {
        self.shared.get(i).map_or(0, |s| s.1)
    }

    /// Hydrogens that atom `i` has room for.
    pub fn open_valence(&self, i: usize) -> usize {
        let Some(&(valence, extra)) = self.shared.get(i) else {
            return 0;
        };
        usize::from(valence).saturating_sub(self.degree(i) + usize::from(extra))
    }

    fn connect(&mut self, i: usize, j: usize, order: f64, shift: Shift) {
        if self.adj[i].len() >= MAX_BONDS || self.adj[j].len() >= MAX_BONDS {
            return;
        }
        self.bonds.push(Bond { i, j, order, shift });
        self.adj[i].push((j, order, shift));
        self.adj[j].push((i, order, cell::neg(shift)));
    }

    /// Atoms closer than 1.2 times the sum of their covalent radii are bonded.
    pub fn perceive(atoms: &[Atom]) -> Graph {
        // Cell list so that large structures stay responsive.
        let points: Vec<Vec3> = atoms.iter().map(|a| a.pos).collect();
        let boxes = Boxes::new(&points, box_size(atoms));
        let mut g = Graph::empty(atoms.len());
        let mut found = Vec::new();
        for (j, &a) in atoms.iter().enumerate() {
            boxes.around(a.pos, |i| {
                if i < j {
                    let b = atoms[i];
                    if let Some(order) = bonded(a, b, (a.pos - b.pos).norm()) {
                        found.push((i, order));
                    }
                }
            });
            found.sort_unstable_by_key(|f| f.0);
            for (i, order) in found.drain(..) {
                g.connect(i, j, order, [0; 3]);
            }
        }
        g.settle(atoms, |b| atoms[b.j].pos - atoms[b.i].pos);
        g
    }

    /// The bonds of a structure, across its periodic boundaries too.
    pub fn of(f: &Frame) -> Graph {
        f.lattice()
            .and_then(|l| Graph::periodic(&f.atoms, &l))
            .unwrap_or_else(|| Graph::perceive(&f.atoms))
    }

    /// `None` if the cell is so small for its contents that the images explode,
    /// or that no matter could be so dense.
    fn periodic(atoms: &[Atom], l: &Lattice) -> Option<Graph> {
        let cutoff = atoms.iter().map(|a| reach(a.z)).fold(0.0, f64::max) * 2.4;
        let margin: [f64; 3] = std::array::from_fn(|k| cutoff * l.reciprocal[k].norm());
        let range: [i32; 3] = std::array::from_fn(|k| {
            if l.periodic[k] {
                margin[k].ceil() as i32
            } else {
                0
            }
        });
        let per_atom: usize = range.iter().map(|&r| 2 * r as usize + 1).product();
        // Less than 1 cubic Angstrom an atom: a mistyped cell, not a crystal.
        let [a, b, c] = l.vectors;
        let packed = l.periodic == [true; 3]
            && atoms.len() > 500
            && a.dot(b.cross(c)).abs() < atoms.len() as f64;
        if packed || per_atom.saturating_mul(atoms.len()) > MAX_IMAGES {
            return None;
        }
        let home: Vec<(Shift, Vec3)> = atoms
            .iter()
            .map(|a| {
                let s = l.wrapping_shift(a.pos);
                (s, a.pos + l.translation(s))
            })
            .collect();
        // Images of the wrapped atoms in and just around the cell.
        let mut images: Vec<(usize, Shift)> = Vec::new();
        let mut points: Vec<Vec3> = Vec::new();
        for (j, &(_, p)) in home.iter().enumerate() {
            let frac = l.fractional(p);
            for a in -range[0]..=range[0] {
                for b in -range[1]..=range[1] {
                    for c in -range[2]..=range[2] {
                        let n = [a, b, c];
                        let inside = (0..3).all(|k| {
                            let f = frac[k] + f64::from(n[k]);
                            !l.periodic[k] || (f >= -margin[k] && f <= 1.0 + margin[k])
                        });
                        if inside {
                            images.push((j, n));
                            points.push(p + l.translation(n));
                        }
                    }
                }
            }
        }
        let boxes = Boxes::new(&points, box_size(atoms));
        let mut g = Graph::empty(atoms.len());
        let mut found = Vec::new();
        for (i, &(si, p)) in home.iter().enumerate() {
            boxes.around(p, |k| {
                let (j, n) = images[k];
                // Each bond once; an atom may be bonded to its own image.
                if j < i || (j == i && n <= [0; 3]) {
                    return;
                }
                if let Some(order) = bonded(atoms[i], atoms[j], (points[k] - p).norm()) {
                    found.push((j, n, order));
                }
            });
            found.sort_unstable_by_key(|f| (f.0, f.1));
            for (j, n, order) in found.drain(..) {
                let shift = cell::add(cell::add(n, home[j].0), cell::neg(si));
                g.connect(i, j, order, shift);
            }
        }
        g.settle(atoms, |b| {
            atoms[b.j].pos + l.translation(b.shift) - atoms[b.i].pos
        });
        Some(g)
    }

    /// Number of atoms.
    pub fn len(&self) -> usize {
        self.adj.len()
    }

    pub fn is_empty(&self) -> bool {
        self.adj.is_empty()
    }

    /// Add a new atom (the next index) bonded once to `i`.
    pub fn attach(&mut self, i: usize) {
        let j = self.adj.len();
        self.adj.push(Vec::new());
        self.shared.push((1, 0));
        self.table.push(1);
        self.connect(i, j, 1.0, [0; 3]);
    }

    pub fn neighbors(&self, i: usize) -> impl Iterator<Item = usize> + '_ {
        self.edges(i).map(|(j, _, _)| j)
    }

    pub fn orders(&self, i: usize) -> impl Iterator<Item = f64> + '_ {
        self.edges(i).map(|(_, o, _)| o)
    }

    /// Neighbour, bond order and cell shift of every bond of `i`.
    pub fn edges(&self, i: usize) -> impl Iterator<Item = (usize, f64, Shift)> + '_ {
        self.adj.get(i).into_iter().flatten().copied()
    }

    /// Neighbours of `i` and the vectors to them (to the bonded images).
    pub fn vectors<'a>(
        &'a self,
        f: &'a Frame,
        i: usize,
    ) -> impl Iterator<Item = (usize, Vec3)> + 'a {
        let lattice = f.lattice();
        self.edges(i).map(move |(j, _, s)| {
            let image = lattice.map_or(Vec3::default(), |l| l.translation(s));
            (j, f.atoms[j].pos + image - f.atoms[i].pos)
        })
    }

    /// Whether these atoms are bonded to their own periodic images: such a
    /// part cannot be turned as a rigid body.
    pub fn is_infinite(&self, set: &[usize]) -> bool {
        let mut inside = vec![false; self.adj.len()];
        for &i in set {
            inside[i] = true;
        }
        let mut shift: Vec<Option<Shift>> = vec![None; self.adj.len()];
        for &start in set {
            if shift[start].is_some() {
                continue;
            }
            shift[start] = Some([0; 3]);
            let mut queue = VecDeque::from([start]);
            while let Some(i) = queue.pop_front() {
                let here = shift[i].unwrap_or_default();
                for (j, _, s) in self.edges(i).filter(|e| inside[e.0]) {
                    let there = cell::add(here, s);
                    match shift[j] {
                        None => {
                            shift[j] = Some(there);
                            queue.push_back(j);
                        }
                        Some(seen) if seen != there => return true,
                        Some(_) => {}
                    }
                }
            }
        }
        false
    }

    pub fn degree(&self, i: usize) -> usize {
        self.adj.get(i).map_or(0, Vec::len)
    }

    /// Atoms reachable from `start` without using the bond `start`-`other`.
    /// `None` if `other` is still reachable (a ring: nothing can be cut off).
    pub fn side(&self, start: usize, other: usize) -> Option<Vec<usize>> {
        // Bonded through two images at once: the other one still holds.
        if self.neighbors(start).filter(|&j| j == other).count() > 1 {
            return None;
        }
        let mut seen = vec![false; self.adj.len()];
        seen[start] = true;
        let mut queue = VecDeque::from([start]);
        let mut out = vec![start];
        while let Some(i) = queue.pop_front() {
            for j in self.neighbors(i) {
                if i == start && j == other {
                    continue;
                }
                if j == other {
                    return None;
                }
                if !seen[j] {
                    seen[j] = true;
                    out.push(j);
                    queue.push_back(j);
                }
            }
        }
        out.sort_unstable();
        Some(out)
    }
}

/// Hill formula, e.g. "C2H6O".
pub fn formula(atoms: &[Atom]) -> String {
    let mut count: HashMap<&str, usize> = HashMap::new();
    for a in atoms {
        *count.entry(element::symbol(a.z)).or_default() += 1;
    }
    let mut keys: Vec<&str> = count.keys().copied().collect();
    let carbon = count.contains_key("C");
    keys.sort_by_key(|&s| {
        let rank = match s {
            "C" if carbon => 0,
            "H" if carbon => 1,
            _ => 2,
        };
        (rank, s)
    });
    keys.iter()
        .map(|&k| match count[k] {
            1 => k.to_string(),
            n => format!("{k}{n}"),
        })
        .collect()
}

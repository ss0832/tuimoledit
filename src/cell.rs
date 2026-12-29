// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Periodic boundary conditions: the lattice, minimum images and unwrapping.

use std::collections::VecDeque;

use crate::geom::{angle_between, v3, Vec3};
use crate::mol::{Frame, Graph};

/// A periodic direction narrower than this (between the faces of the cell, in
/// Angstrom) is not physical and would need huge numbers of images.
pub const MIN_WIDTH: f64 = 1.0;

/// Integer multiples of the three lattice vectors.
pub type Shift = [i32; 3];

pub fn add(a: Shift, b: Shift) -> Shift {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

pub fn neg(a: Shift) -> Shift {
    [-a[0], -a[1], -a[2]]
}

/// A usable cell with at least one periodic direction.
#[derive(Clone, Copy, Debug)]
pub struct Lattice {
    pub vectors: [Vec3; 3],
    /// Reciprocal vectors (without 2 pi): `reciprocal[i] . vectors[j] = delta_ij`.
    pub reciprocal: [Vec3; 3],
    pub periodic: [bool; 3],
}

fn reciprocal(v: &[Vec3; 3]) -> Option<[Vec3; 3]> {
    let volume = v[0].dot(v[1].cross(v[2]));
    (volume.is_finite() && volume.abs() > 1e-6).then(|| {
        [
            v[1].cross(v[2]) * (1.0 / volume),
            v[2].cross(v[0]) * (1.0 / volume),
            v[0].cross(v[1]) * (1.0 / volume),
        ]
    })
}

impl Lattice {
    /// `None` if nothing is periodic or the cell is flat or far too thin.
    pub fn new(vectors: [Vec3; 3], periodic: [bool; 3]) -> Option<Lattice> {
        let reciprocal = reciprocal(&vectors)?;
        let thick = (0..3).all(|i| !periodic[i] || reciprocal[i].norm() <= 1.0 / MIN_WIDTH);
        (periodic.contains(&true) && thick).then_some(Lattice {
            vectors,
            reciprocal,
            periodic,
        })
    }

    pub fn translation(&self, n: Shift) -> Vec3 {
        self.vectors[0] * f64::from(n[0])
            + self.vectors[1] * f64::from(n[1])
            + self.vectors[2] * f64::from(n[2])
    }

    pub fn fractional(&self, p: Vec3) -> [f64; 3] {
        [
            self.reciprocal[0].dot(p),
            self.reciprocal[1].dot(p),
            self.reciprocal[2].dot(p),
        ]
    }

    /// The shift that brings `p` into the cell along the periodic directions.
    pub fn wrapping_shift(&self, p: Vec3) -> Shift {
        let f = self.fractional(p);
        std::array::from_fn(|i| {
            if self.periodic[i] {
                -((f[i] + 1e-9).floor() as i32)
            } else {
                0
            }
        })
    }

    /// The shift `n` that makes `d + translation(n)` shortest, also in skewed cells.
    pub fn nearest_shift(&self, d: Vec3) -> Shift {
        let f = self.fractional(d);
        let mut best: Shift = std::array::from_fn(|i| {
            if self.periodic[i] {
                -(f[i].round() as i32)
            } else {
                0
            }
        });
        let mut length = (d + self.translation(best)).norm();
        // Anything shorter has |f_i + n_i| <= length * |reciprocal_i|.
        let range: [(i32, i32); 3] = std::array::from_fn(|i| {
            if !self.periodic[i] {
                return (0, 0);
            }
            let reach = length * self.reciprocal[i].norm();
            let lo = (-f[i] - reach).ceil() as i32;
            let hi = (-f[i] + reach).floor() as i32;
            // Bounded for absurdly skewed cells.
            (lo.max(best[i] - 8), hi.min(best[i] + 8))
        });
        for i in range[0].0..=range[0].1 {
            for j in range[1].0..=range[1].1 {
                for k in range[2].0..=range[2].1 {
                    let l = (d + self.translation([i, j, k])).norm();
                    if l < length - 1e-9 {
                        length = l;
                        best = [i, j, k];
                    }
                }
            }
        }
        best
    }

    /// The shortest periodic image of the vector `d`.
    pub fn minimum_image(&self, d: Vec3) -> Vec3 {
        d + self.translation(self.nearest_shift(d))
    }
}

/// Cell lengths and angles (degrees): a, b, c, alpha, beta, gamma.
pub fn parameters(v: &[Vec3; 3]) -> [f64; 6] {
    let angle = |a: Vec3, b: Vec3| angle_between(a, b).to_degrees();
    [
        v[0].norm(),
        v[1].norm(),
        v[2].norm(),
        angle(v[1], v[2]),
        angle(v[0], v[2]),
        angle(v[0], v[1]),
    ]
}

/// Lattice vectors from lengths and angles: a along x, b in the xy plane.
pub fn from_parameters(p: [f64; 6]) -> Option<[Vec3; 3]> {
    let [a, b, c, alpha, beta, gamma] = p;
    let lengths = [a, b, c].iter().all(|&l| l > 0.0 && l.is_finite());
    let angles = [alpha, beta, gamma].iter().all(|&x| x > 0.0 && x < 180.0);
    if !lengths || !angles {
        return None;
    }
    // Exact zeros for right angles.
    let cos = |x: f64| {
        if (x - 90.0).abs() < 1e-9 {
            0.0
        } else {
            x.to_radians().cos()
        }
    };
    let (ca, cb, cg) = (cos(alpha), cos(beta), cos(gamma));
    let sg = (1.0 - cg * cg).sqrt();
    let cy = (ca - cb * cg) / sg;
    let cz2 = 1.0 - cb * cb - cy * cy;
    (cz2 > 1e-9).then(|| {
        [
            v3(a, 0.0, 0.0),
            v3(b * cg, b * sg, 0.0),
            v3(c * cb, c * cy, c * cz2.sqrt()),
        ]
    })
}

/// Periodic images of the chosen atoms, each nearest to the one before:
/// what distances, angles and dihedrals are measured between.
pub fn chain(f: &Frame, atoms: &[usize]) -> Option<Vec<Vec3>> {
    let lattice = f.lattice();
    let mut out: Vec<Vec3> = Vec::with_capacity(atoms.len());
    for &i in atoms {
        let mut p = f.atoms.get(i)?.pos;
        if let (Some(l), Some(&q)) = (&lattice, out.last()) {
            p = q + l.minimum_image(p - q);
        }
        out.push(p);
    }
    Some(out)
}

/// Lattice shifts per atom that make the structure contiguous around the
/// `seeds`: bonded atoms become neighbours in space, and molecules holding no
/// seed come to the image nearest to the first one. All zero without a cell.
pub fn unwrap_shifts(f: &Frame, g: &Graph, seeds: &[usize]) -> Vec<Shift> {
    let n = f.atoms.len();
    let Some(l) = f.lattice() else {
        return vec![[0; 3]; n];
    };
    let mut shift: Vec<Option<Shift>> = vec![None; n];
    let mut queue = VecDeque::new();
    let mut previous: Option<Vec3> = None;
    for &i in seeds.iter().filter(|&&i| i < n) {
        let p = f.atoms[i].pos;
        let s = previous.map_or([0; 3], |q| l.nearest_shift(p - q));
        previous = Some(p + l.translation(s));
        shift[i] = Some(s);
        queue.push_back(i);
    }
    let anchor = seeds.first().filter(|&&i| i < n).map(|&i| f.atoms[i].pos);
    let mut next = 0;
    loop {
        while let Some(i) = queue.pop_front() {
            let here = shift[i].unwrap_or_default();
            for (j, _, s) in g.edges(i) {
                if shift[j].is_none() {
                    shift[j] = Some(add(here, s));
                    queue.push_back(j);
                }
            }
        }
        while next < n && shift[next].is_some() {
            next += 1;
        }
        if next == n {
            break;
        }
        let p = f.atoms[next].pos;
        shift[next] = Some(anchor.map_or([0; 3], |q| l.nearest_shift(p - q)));
        queue.push_back(next);
    }
    shift.into_iter().map(Option::unwrap_or_default).collect()
}

/// Move every atom by its shift (backwards with `undo`).
pub fn apply_shifts(f: &mut Frame, shifts: &[Shift], undo: bool) {
    let Some(l) = f.lattice() else { return };
    for (a, &s) in f.atoms.iter_mut().zip(shifts) {
        if s != [0; 3] {
            let t = l.translation(s);
            a.pos = if undo { a.pos - t } else { a.pos + t };
        }
    }
}

/// Undo `apply_shifts` after atoms were removed: `map` gives the new index of
/// every old atom. Atoms added by the edit keep their place.
pub fn restore_shifts(f: &mut Frame, shifts: &[Shift], map: &[Option<usize>]) {
    let Some(l) = f.lattice() else { return };
    for (old, &s) in shifts.iter().enumerate() {
        let new = map.get(old).copied().flatten();
        if let Some(a) = new.and_then(|i| f.atoms.get_mut(i)) {
            if s != [0; 3] {
                a.pos = a.pos - l.translation(s);
            }
        }
    }
}

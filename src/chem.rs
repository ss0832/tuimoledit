// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Where the multiple bonds are, estimated from the heavy atoms alone.
//!
//! A length says little by itself: the C-N of an amide is as short as many
//! double bonds, and the C-N of pyrrole as long as that of pyridine. What
//! settles it is that each atom has only so many electrons to share, so the
//! multiple bonds are chosen together: those that the lengths favour most,
//! within what every atom allows (a Kekulé structure). Hydrogens then fill
//! what is left.

use crate::element;
use crate::geom::Vec3;

/// A bond as the estimate sees it: its two atoms and the vector from the
/// first to the second.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Link {
    pub i: usize,
    pub j: usize,
    pub vector: Vec3,
}

/// The result for each atom and bond.
#[derive(Clone, Debug, Default)]
pub(crate) struct Sharing {
    /// Extra bonds (1 for a double, 2 for a triple) beyond the single one.
    pub extra: Vec<u8>,
    /// The total valence the atom is taken to have, neighbours included.
    pub valence: Vec<u8>,
    /// Bonds that must be drawn single, whatever their length suggests.
    pub single: Vec<bool>,
    /// Extra bonds placed on each bond.
    pub placed: Vec<u8>,
}

/// What is known of an atom before any multiple bond is placed.
#[derive(Clone, Copy, Default)]
struct Site {
    z: u8,
    degree: usize,
    /// Extra bonds it can take part in.
    room: u8,
    valence: u8,
    /// Added once if the atom gets a multiple bond at all, on top of what
    /// the lengths say: large for carbon, which is seldom left unsatisfied.
    pull: f64,
    /// Takes no hydrogen: whatever it ends up sharing is its valence.
    full: bool,
    /// Metal bonds the atom gives its lone pair to.
    donated: u8,
    /// Shares only along a bond that is closer to a double than to a single
    /// one in length.
    strict: bool,
}

/// Typical lengths of the single, double and triple bond between two elements.
fn lengths(a: u8, b: u8) -> [f64; 3] {
    match (a.min(b), a.max(b)) {
        (6, 6) => [1.52, 1.34, 1.20],
        (6, 7) => [1.46, 1.29, 1.155],
        (6, 8) => [1.41, 1.22, 1.128],
        (6, 15) => [1.83, 1.66, 1.54],
        (6, 14) => [1.87, 1.70, 1.59],
        (6, 16) => [1.81, 1.66, 1.53],
        (7, 7) => [1.43, 1.25, 1.10],
        (7, 8) => [1.43, 1.23, 1.07],
        (8, 8) => [1.47, 1.21, 1.12],
        (7, 14) => [1.74, 1.58, 1.48],
        (8, 14) => [1.63, 1.52, 1.45],
        (8, 33) => [1.75, 1.63, 1.55],
        (7, 15) => [1.70, 1.57, 1.49],
        (8, 15) => [1.62, 1.49, 1.42],
        (15, 16) => [2.11, 1.94, 1.85],
        (7, 16) => [1.71, 1.55, 1.45],
        (8, 16) => [1.62, 1.45, 1.40],
        (16, 16) => [2.05, 1.89, 1.80],
        _ => {
            let sum = element::covalent_radius(a) + element::covalent_radius(b);
            [sum, 0.87 * sum, 0.79 * sum]
        }
    }
}

/// How spread out the lengths of one kind of bond are.
const SPREAD: f64 = 0.045;

/// From this length on a metal holds a nitrogen or a lone oxygen by its lone
/// pair (NH3, H2O) rather than by a covalent bond (an amide or hydroxide).
const DONOR_N: f64 = 1.95;
const DONOR_O: f64 = 2.0;

/// A non-metal with more neighbours than this is in no molecule that has bond
/// orders (atoms piled up in a squashed cell, say). Leaving such atoms out also
/// bounds the searches below, which grow steeply with the number of neighbours.
const CROWDED: usize = 8;

/// A length this much worse for a double than for a single bond (1.49 A
/// between two carbons) rules the double bond out, whatever else follows.
const CLEARLY_SINGLE: f64 = -10.0;

/// How much better `extra` more bonds explain the length than a single bond.
fn fit(a: u8, b: u8, distance: f64, extra: u8) -> f64 {
    let l = lengths(a, b);
    let off = |x: f64| ((distance - x) / SPREAD).powi(2);
    off(l[0]) - off(l[usize::from(extra).min(2)])
}

fn angle(a: Vec3, b: Vec3) -> f64 {
    crate::geom::angle_between(a, b).to_degrees()
}

struct Structure<'a> {
    z: &'a [u8],
    links: &'a [Link],
    /// For every atom: (bond, neighbour, vector to the neighbour).
    around: Vec<Vec<(usize, usize, Vec3)>>,
}

impl Structure<'_> {
    fn distance(&self, bond: usize) -> f64 {
        self.links[bond].vector.norm()
    }

    fn degree(&self, i: usize) -> usize {
        self.around[i].len()
    }

    fn crowded(&self, i: usize) -> bool {
        self.degree(i) > CROWDED && !element::is_metal(self.z[i])
    }

    /// Neighbours of one of these elements within `limit` that have no other
    /// neighbour than hydrogen, so that filling does not change the count.
    fn terminal(&self, i: usize, elements: &[u8], limit: f64) -> usize {
        self.around[i]
            .iter()
            .filter(|&&(b, j, _)| {
                elements.contains(&self.z[j])
                    && self.distance(b) < limit
                    && self.around[j].iter().filter(|x| self.z[x.1] != 1).count() == 1
            })
            .count()
    }

    /// Two neighbours of the atom lie at less than 75 degrees to each other.
    fn in_triangle(&self, i: usize) -> bool {
        let around = &self.around[i];
        around
            .iter()
            .enumerate()
            .any(|(k, a)| around[k + 1..].iter().any(|b| angle(a.2, b.2) < 75.0))
    }

    /// Three neighbours in one plane with the atom.
    fn planar(&self, i: usize) -> bool {
        let v: Vec<Vec3> = self.around[i].iter().map(|x| x.2).collect();
        v.len() == 3 && angle(v[0], v[1]) + angle(v[1], v[2]) + angle(v[2], v[0]) > 345.0
    }

    /// Two neighbours in a straight line.
    fn straight(&self, i: usize) -> bool {
        self.degree(i) == 2 && angle(self.around[i][0].2, self.around[i][1].2) > 150.0
    }

    /// Metal bonds of a nitrogen that are donations of its lone pair: an
    /// ammine, amine or nitrile ligand. A flat nitrogen between two others
    /// (pyrrolide, pyridine) is left to the rule for its ring.
    fn donations(&self, i: usize) -> usize {
        let metals = self.around[i]
            .iter()
            .filter(|&&(_, j, _)| element::is_metal(self.z[j]));
        // A nitrile donates however close the metal is (the N of an
        // isocyanate or isothiocyanate, whose carbon ends in O or S, may not).
        let nitrile = self.straight(i)
            && self.around[i].iter().any(|&(b, c, _)| {
                self.z[c] == 6
                    && self.distance(b) < 1.19
                    && self.around[c]
                        .iter()
                        .all(|x| x.1 == i || !matches!(self.z[x.1], 7 | 8 | 16 | 34))
            });
        let far = metals
            .clone()
            .filter(|&&(b, ..)| nitrile || self.distance(b) >= DONOR_N)
            .count();
        let own = self.degree(i) - metals.count();
        if own == 2 && self.planar(i) {
            0
        } else {
            far
        }
    }

    /// The oxygen of a carbonyl held by one metal, as in a carboxylate or
    /// acac chelate: its C-O bond is shorter than that of an alkoxide.
    fn held_carbonyl(&self, i: usize) -> bool {
        let carbon = |&&(b, j, _): &&(usize, usize, Vec3)| {
            self.z[j] == 6
                && (self.planar(j) || (self.degree(j) == 2 && !self.straight(j)))
                && self.distance(b) < 1.30
        };
        self.z[i] == 8
            && self.degree(i) == 2
            && self.around[i].iter().filter(carbon).count() == 1
            && self.around[i]
                .iter()
                .any(|x| element::is_metal(self.z[x.1]))
    }

    /// A carbon of an alkene or alkyne bound side-on to a metal: it and one
    /// carbon neighbour touch the metal, and no further carbon of theirs does.
    fn side_on(&self, i: usize) -> bool {
        let carbons_on = |a: usize, metal: usize| {
            self.around[a].iter().filter(move |&&(_, c, _)| {
                self.z[c] == 6 && !self.crowded(c) && self.around[c].iter().any(|x| x.1 == metal)
            })
        };
        if self.crowded(i) {
            return false;
        }
        self.around[i].iter().any(|&(_, metal, _)| {
            element::is_metal(self.z[metal])
                && carbons_on(i, metal).count() == 1
                && carbons_on(i, metal).all(|&(_, c, _)| carbons_on(c, metal).count() == 1)
        })
    }

    fn site(&self, i: usize) -> Site {
        let z = self.z[i];
        let degree = self.degree(i);
        let usual = element::usual_valence(z).unwrap_or(0) as u8;
        let free = usize::from(usual).saturating_sub(degree) as u8;
        let mut s = Site {
            z,
            degree,
            room: 0,
            valence: usual,
            pull: 0.0,
            full: false,
            strict: false,
            donated: 0,
        };
        if self.crowded(i) {
            return s;
        }
        match z {
            6 if self.side_on(i) => {
                // The metal bond costs nothing while the double bond stays.
                s.room = (usual + 1).saturating_sub(degree as u8);
                if !self.in_triangle(i) {
                    s.pull = 5.0;
                }
            }
            6 => {
                // The angles bound what the lengths may claim: a pyramidal
                // carbon has its hydrogen rather than a double bond, and only
                // one in a straight line can have two double bonds.
                s.room = match degree {
                    3 if !self.planar(i) => 0,
                    2 if !self.straight(i) => free.min(1),
                    _ => free,
                };
                // In a three-membered ring, and at the end of a chain (a
                // methyl or =CH2), only the length may say so.
                if degree > 1 && !self.in_triangle(i) {
                    s.pull = 5.0;
                }
            }
            7 => {
                let given = self.donations(i);
                let free = usize::from(usual).saturating_sub(degree - given) as u8;
                s.valence = usual + given as u8;
                s.donated = given as u8;
                s.room = free;
                s.pull = 1.0;
                if degree == 3 && self.terminal(i, &[8], 1.36) >= 2 {
                    // Nitro and nitrate: N+ with one double bond to oxygen.
                    s.room = 1;
                    s.valence = 4;
                } else if degree == 2 && given == 0 && self.straight(i) {
                    // The middle of an azide or diazo group, or of N2O.
                    // A diazonium group too: its other bond is a single one.
                    let both = self.around[i]
                        .iter()
                        .all(|&(b, j, _)| matches!(self.z[j], 6..=8) && self.distance(b) < 1.36);
                    if both || self.terminal(i, &[7], 1.15) == 1 {
                        s.room = 2;
                        s.valence = 4;
                    }
                } else if degree == 3 && self.planar(i) {
                    // Pyridinium and N-oxides take a double bond; an amide
                    // or aniline nitrogen only where a carbon needs it.
                    s.room = 1;
                    if self.terminal(i, &[8], 1.36) == 0 {
                        s.pull = -4.0;
                    }
                }
            }
            8 => {
                // The oxygen of an N-oxide keeps to a single bond, so that
                // the nitrogen is free for the double bond in the ring.
                if !(degree == 1 && self.oxide_nitrogen(self.around[i][0].1)) {
                    s.room = if self.held_carbonyl(i) {
                        1
                    } else {
                        free.min(1)
                    };
                }
            }
            15 | 33 => {
                let oxide = if z == 15 { 1.56 } else { 1.67 };
                if self.terminal(i, &[8], oxide) + self.terminal(i, &[16], 2.03) > 0 {
                    // Phosphoryl and arsenate: one double bond, five in all.
                    s.room = 1;
                    s.valence = 5;
                } else if degree == 4 {
                    // Ylides and phosphazenes, told from phosphonium ions
                    // by a short bond.
                    s.room = 1;
                    s.valence = 5;
                    s.strict = true;
                } else {
                    s.room = free;
                }
            }
            16 | 34 => {
                let (o, n) = if z == 16 { (1.54, 1.56) } else { (1.70, 1.70) };
                let oxo = self.terminal(i, &[8], o) + self.terminal(i, &[7], n);
                if degree > 1 && oxo > 0 {
                    // SO2, sulfoxides, sulfones and their acids.
                    s.room = oxo.min(3) as u8;
                    s.full = true;
                } else if degree == 1 {
                    s.room = 1;
                }
            }
            17 | 35 | 53 | 54 => {
                let short = match z {
                    17 => 1.55,
                    35 => 1.70,
                    _ => 1.85,
                };
                let oxo = self.terminal(i, &[8], short);
                if degree > 1 && oxo > 0 {
                    // Chlorates, periodates, xenon oxides.
                    s.room = oxo.min(3) as u8;
                    s.full = true;
                }
            }
            14 | 32 => s.room = free,
            _ => {}
        }
        s
    }

    /// A flat nitrogen with three neighbours, one of them a lone oxygen.
    fn oxide_nitrogen(&self, i: usize) -> bool {
        self.z[i] == 7 && self.degree(i) == 3 && self.planar(i) && self.terminal(i, &[8], 1.36) == 1
    }

    /// An oxo or nitrido ligand: alone on a transition metal or actinide
    /// and too close to it to be a hydroxide or an amide.
    fn oxo_ligand(&self, i: usize) -> bool {
        let (7 | 8, &[(bond, metal, _)]) = (self.z[i], self.around[i].as_slice()) else {
            return false;
        };
        let longest = match self.z[metal] {
            21..=30 => 1.75,
            39..=48 | 72..=80 => 1.80,
            89..=103 => 1.85,
            _ => return false,
        };
        self.distance(bond) < longest
    }

    /// Whether atom `i` is a carbon that shares a triple bond and keeps a lone
    /// pair: carbon monoxide, free or on a metal, and isocyanides.
    fn carbene_like(&self, i: usize) -> bool {
        if self.z[i] != 6 {
            return false;
        }
        let mut others = self.around[i]
            .iter()
            .filter(|&&(_, j, _)| !element::is_metal(self.z[j]));
        let (Some(&(bond, j, _)), None) = (others.next(), others.next()) else {
            return false;
        };
        match self.z[j] {
            8 => self.degree(j) == 1 && self.distance(bond) < 1.17,
            7 => self.straight(j) && self.distance(bond) < 1.19,
            _ => false,
        }
    }
}

/// Choose the multiple bonds of a structure.
pub(crate) fn share(z: &[u8], links: &[Link]) -> Sharing {
    let mut around = vec![Vec::new(); z.len()];
    for (k, l) in links.iter().enumerate() {
        around[l.i].push((k, l.j, l.vector));
        around[l.j].push((k, l.i, -l.vector));
    }
    let structure = Structure { z, links, around };
    let sites: Vec<Site> = (0..z.len()).map(|i| structure.site(i)).collect();

    // What the length of each bond says for one and for two extra bonds.
    let worth: Vec<[f64; 3]> = links
        .iter()
        .enumerate()
        .map(|(k, l)| {
            let (a, b) = (sites[l.i], sites[l.j]);
            let mut w = [0.0; 3];
            for m in 1..=2u8 {
                let needed = if a.strict || b.strict {
                    0.0
                } else {
                    CLEARLY_SINGLE
                };
                let possible = l.i != l.j
                    && a.room >= m
                    && b.room >= m
                    && fit(a.z, b.z, structure.distance(k), 1) > needed;
                w[usize::from(m)] = if possible {
                    fit(a.z, b.z, structure.distance(k), m)
                } else {
                    f64::NEG_INFINITY
                };
            }
            w
        })
        .collect();

    let mut matching = Matching {
        extra: vec![0; links.len()],
        used: vec![0; z.len()],
        room: sites.iter().map(|s| s.room).collect(),
        pull: sites.iter().map(|s| s.pull).collect(),
        worth,
        around: &structure.around,
        links,
    };
    matching.greedy();
    matching.improve();

    let mut valence: Vec<u8> = sites.iter().map(|s| s.valence).collect();
    for i in 0..z.len() {
        if sites[i].full || structure.carbene_like(i) {
            valence[i] = sites[i].degree as u8 + matching.used[i];
        }
        // A nitrogen in a straight line carries no hydrogen, whether or not
        // the lengths gave it its second extra bond. (With one it would bend,
        // and the next filling would take the structure for another one.)
        if z[i] == 7 && sites[i].degree == 2 && sites[i].valence == 4 {
            valence[i] = 2 + matching.used[i];
        }
        // With one double bond the metal bond is an ordinary one: N=C=S, an
        // azide or an imine as a ligand.
        if sites[i].donated > 0 && matching.used[i] == 1 {
            valence[i] = sites[i].valence - sites[i].donated;
        }
        if matching.used[i] > 0 && structure.side_on(i) {
            valence[i] += 1;
        }
        if structure.held_carbonyl(i) {
            valence[i] = 2 + matching.used[i];
        }
        if structure.oxo_ligand(i) {
            valence[i] = 1;
        }
        if sites[i].degree == 1 && z[i] == 8 {
            let (bond, j, _) = structure.around[i][0];
            let d = structure.distance(bond);
            if element::is_metal(z[j]) && d >= DONOR_O {
                // Water, held by its lone pair.
                valence[i] = 3;
            } else if z[j] == 8 && d < 1.35 && matching.used[i] == 0 {
                // Ozone: too short for a peroxide.
                valence[i] = 1;
            }
        }
        // An unpaired terminal atom next to a cation carries the charge.
        if sites[i].degree == 1 && matching.used[i] == 0 {
            let &(bond, j, _) = &structure.around[i][0];
            let short = structure.distance(bond) < 1.36;
            let charged = sites[j].degree + usize::from(matching.used[j]) > 3;
            // Below 1.30 A an N-O is too short for a hydroxylamine at all.
            let oxide = z[i] == 8
                && z[j] == 7
                && (sites[j].degree > 3
                    || structure.distance(bond) < 1.30
                    || (short && (charged || sites[j].degree == 3)));
            if oxide {
                valence[i] = 1;
            }
        }
        // A phosphonium ion, which nothing turned into an ylide.
        if z[i] == 15 && sites[i].degree == 4 && matching.used[i] == 0 {
            valence[i] = 4;
        }
        // The end of an azide or diazo group has no hydrogen.
        if sites[i].degree == 1 && z[i] == 7 {
            let j = structure.around[i][0].1;
            if z[j] == 7 && sites[j].degree == 2 && sites[j].valence == 4 {
                valence[i] = 1 + matching.used[i];
            }
        }
    }

    // A bond left without a share next to a carbonyl (or C=NH, P=O ...) is
    // single, however short resonance has made it.
    let double_to_end: Vec<bool> = (0..z.len())
        .map(|i| {
            structure.around[i]
                .iter()
                .any(|&(b, j, _)| matching.extra[b] > 0 && sites[j].degree == 1)
        })
        .collect();
    let single = links
        .iter()
        .enumerate()
        .map(|(k, l)| {
            let centre = |i: usize| double_to_end[i] && sites[i].degree > 1;
            // Nitro groups keep both N-O as their lengths suggest: without the
            // charges, a table with one of them single would read as N-OH.
            let nitro = |i: usize| z[i] == 7 && sites[i].valence == 4;
            matching.extra[k] == 0 && (centre(l.i) || centre(l.j)) && !nitro(l.i) && !nitro(l.j)
        })
        .collect();

    // Carbon monoxide and isocyanides are drawn with a triple bond: their
    // oxygen or nitrogen gives the third one.
    let mut placed = matching.extra;
    for i in 0..z.len() {
        if structure.carbene_like(i) {
            for &(b, j, _) in &structure.around[i] {
                if !element::is_metal(z[j]) {
                    placed[b] = 2;
                }
            }
        }
    }

    // Six in all at most for sulfur and selenium: a third S=O, as the lengths
    // of a sulfonate or sulfate anion suggest, is drawn single.
    for (i, around) in structure.around.iter().enumerate() {
        if matches!(z[i], 16 | 34) {
            let mut total = around.len()
                + around
                    .iter()
                    .map(|x| usize::from(placed[x.0]))
                    .sum::<usize>();
            for &(b, j, _) in around {
                if total > 6 && placed[b] > 0 && z[j] == 8 && sites[j].degree == 1 {
                    placed[b] -= 1;
                    total -= 1;
                }
            }
        }
    }

    Sharing {
        extra: matching.used,
        valence,
        single,
        placed,
    }
}

/// The gain above which a rearrangement is made before any smaller one.
const CLEAR_GAIN: f64 = 5.0;

/// The longest chain of bonds that is rearranged at once: long enough for a
/// flake of a thousand carbons, and bounded so that the search stays quick
/// and the recursion shallow.
const REACH: usize = 128;

struct Matching<'a> {
    /// Extra bonds placed on each bond and each atom.
    extra: Vec<u8>,
    used: Vec<u8>,
    room: Vec<u8>,
    pull: Vec<f64>,
    worth: Vec<[f64; 3]>,
    around: &'a [Vec<(usize, usize, Vec3)>],
    links: &'a [Link],
}

impl Matching<'_> {
    fn spare(&self, i: usize) -> u8 {
        self.room[i] - self.used[i]
    }

    /// What atom `i` adds by getting its first extra bond now.
    fn first(&self, i: usize) -> f64 {
        if self.used[i] == 0 {
            self.pull[i]
        } else {
            0.0
        }
    }

    /// What the length of `b` says for one more (`up`) or one fewer extra
    /// bond on it.
    fn step(&self, b: usize, up: bool) -> Option<f64> {
        let m = usize::from(self.extra[b]);
        let next = if up { m + 1 } else { m.checked_sub(1)? };
        let value = *self.worth[b].get(next)?;
        value.is_finite().then(|| value - self.worth[b][m])
    }

    /// The whole gain of one more extra bond on `b`, if both ends can take it.
    fn gain(&self, b: usize) -> Option<f64> {
        let l = self.links[b];
        if self.spare(l.i) == 0 || self.spare(l.j) == 0 {
            return None;
        }
        Some(self.step(b, true)? + self.first(l.i) + self.first(l.j))
    }

    fn change(&mut self, b: usize, up: bool) {
        let l = self.links[b];
        let next = |count: u8| if up { count + 1 } else { count - 1 };
        self.extra[b] = next(self.extra[b]);
        self.used[l.i] = next(self.used[l.i]);
        self.used[l.j] = next(self.used[l.j]);
    }

    /// Take the most convincing bonds first.
    fn greedy(&mut self) {
        let mut order: Vec<(usize, f64)> = (0..self.links.len())
            .filter_map(|b| self.gain(b).map(|g| (b, g)))
            .filter(|&(_, g)| g > 0.0)
            .collect();
        order.sort_by(|x, y| y.1.total_cmp(&x.1).then(x.0.cmp(&y.0)));
        for (b, _) in order {
            while self.gain(b).is_some_and(|g| g > 0.0) {
                self.change(b, true);
            }
        }
    }

    /// Shift double bonds along alternating chains while that explains the
    /// structure better: the greedy choice can strand an atom (the carbons of
    /// pyrrole, say, or of a large ring system).
    fn improve(&mut self) {
        let n = self.room.len();
        let mut seen = vec![[0u32; 2]; n];
        let mut stamp = 0;
        // Chains that clearly help come first (two stranded carbons), so that
        // a marginal one (aniline turned quinone imine) does not use up an
        // atom they need.
        for least in [CLEAR_GAIN, 1e-6] {
            for _ in 0..4 {
                let mut changed = false;
                for start in 0..n {
                    while self.spare(start) > 0 {
                        stamp += 1;
                        let bonus = self.first(start);
                        let mut search = Search {
                            start,
                            bonus,
                            least,
                            path: Vec::new(),
                            seen: &mut seen,
                            stamp,
                        };
                        if !self.walk(start, true, bonus, &mut search) {
                            break;
                        }
                        for (b, up) in search.path {
                            self.change(b, up);
                        }
                        changed = true;
                    }
                }
                if !changed {
                    break;
                }
            }
        }
    }

    /// Depth-first search for a chain of alternately added and removed extra
    /// bonds from `at` with a positive sum.
    fn walk(&self, at: usize, up: bool, sum: f64, search: &mut Search) -> bool {
        if search.path.len() >= REACH {
            return false;
        }
        for &(b, next, _) in &self.around[at] {
            let Some(gain) = self.step(b, up) else {
                continue;
            };
            let side = &mut search.seen[next][usize::from(up)];
            if *side == search.stamp || search.path.iter().any(|p| p.0 == b) {
                continue;
            }
            *side = search.stamp;
            search.path.push((b, up));
            let total = sum + gain;
            // The chain may end here. After an added bond the far atom must
            // have room for it (twice over if the chain began there too);
            // after a removed one it simply keeps less.
            let back = next == search.start;
            let (possible, end) = if up {
                let end = if back { 0.0 } else { self.first(next) };
                (self.spare(next) > u8::from(back), end)
            } else if back {
                (true, -search.bonus)
            } else if self.used[next] == 1 {
                (true, -self.pull[next])
            } else {
                (true, 0.0)
            };
            if possible && total + end > search.least {
                return true;
            }
            if self.walk(next, !up, total, search) {
                return true;
            }
            search.path.pop();
        }
        false
    }
}

struct Search<'a> {
    start: usize,
    /// The gain a chain must exceed to be taken.
    least: f64,
    /// What the start adds by getting a first extra bond.
    bonus: f64,
    path: Vec<(usize, bool)>,
    seen: &'a mut [[u32; 2]],
    stamp: u32,
}

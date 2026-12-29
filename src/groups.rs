// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Substituents, defined by idealized internal coordinates.
//!
//! Reference indices: 0 is the host atom X, 1 the attaching atom, 2 a dummy that
//! fixes the torsion about X-attach. Atoms of `rest` are numbered from 3.
//! The bond X-attach points along +x and the attaching atom sits at the origin.

use crate::element;
use crate::geom::{v3, Vec3};
use crate::mol::Atom;

/// (element, bonded to, length, angle ref, angle, dihedral ref, dihedral)
type Z = (u8, usize, f64, usize, f64, usize, f64);

pub struct Group {
    pub name: &'static str,
    pub label: &'static str,
    attach: u8,
    rest: &'static [Z],
}

const H: u8 = 1;
const C: u8 = 6;
const N: u8 = 7;
const O: u8 = 8;
const F: u8 = 9;
const SI: u8 = 14;
const S: u8 = 16;
const T: f64 = 109.47;

/// Three hydrogens on the methyl carbon `$c`, bonded to `$p` whose neighbour is `$g`.
macro_rules! methyl_h {
    ($c:expr, $p:expr, $g:expr) => {
        [
            (H, $c, 1.09, $p, T, $g, 180.0),
            (H, $c, 1.09, $p, T, $g, 60.0),
            (H, $c, 1.09, $p, T, $g, -60.0),
        ]
    };
}

const ME: [Z; 3] = methyl_h!(1, 0, 2);
const ET: [Z; 6] = {
    let h = methyl_h!(3, 1, 0);
    [
        (C, 1, 1.53, 0, T, 2, 180.0),
        (H, 1, 1.09, 0, T, 2, 60.0),
        (H, 1, 1.09, 0, T, 2, -60.0),
        h[0],
        h[1],
        h[2],
    ]
};
const IPR: [Z; 9] = {
    let (a, b) = (methyl_h!(3, 1, 0), methyl_h!(4, 1, 0));
    [
        (C, 1, 1.53, 0, T, 2, 60.0),
        (C, 1, 1.53, 0, T, 2, -60.0),
        (H, 1, 1.09, 0, T, 2, 180.0),
        a[0],
        a[1],
        a[2],
        b[0],
        b[1],
        b[2],
    ]
};
/// Three methyls on the attaching atom with bond length `$r`.
macro_rules! trimethyl {
    ($r:expr) => {{
        let (a, b, c) = (methyl_h!(3, 1, 0), methyl_h!(4, 1, 0), methyl_h!(5, 1, 0));
        [
            (C, 1, $r, 0, T, 2, 180.0),
            (C, 1, $r, 0, T, 2, 60.0),
            (C, 1, $r, 0, T, 2, -60.0),
            a[0],
            a[1],
            a[2],
            b[0],
            b[1],
            b[2],
            c[0],
            c[1],
            c[2],
        ]
    }};
}
const TBU: [Z; 12] = trimethyl!(1.54);
const SIME3: [Z; 12] = trimethyl!(1.87);
const VINYL: [Z; 4] = [
    (C, 1, 1.33, 0, 122.0, 2, 0.0),
    (H, 1, 1.08, 0, 116.0, 2, 180.0),
    (H, 3, 1.08, 1, 121.0, 0, 0.0),
    (H, 3, 1.08, 1, 121.0, 0, 180.0),
];
const ETHYNYL: [Z; 2] = [
    (C, 1, 1.20, 0, 180.0, 2, 0.0),
    (H, 3, 1.06, 1, 180.0, 2, 0.0),
];
const PH: [Z; 10] = [
    (C, 1, 1.395, 0, 120.0, 2, 0.0),
    (C, 1, 1.395, 0, 120.0, 2, 180.0),
    (C, 3, 1.395, 1, 120.0, 4, 0.0),
    (C, 4, 1.395, 1, 120.0, 3, 0.0),
    (C, 5, 1.395, 3, 120.0, 1, 0.0),
    (H, 3, 1.08, 1, 120.0, 4, 180.0),
    (H, 4, 1.08, 1, 120.0, 3, 180.0),
    (H, 5, 1.08, 3, 120.0, 1, 180.0),
    (H, 6, 1.08, 4, 120.0, 1, 180.0),
    (H, 7, 1.08, 5, 120.0, 3, 180.0),
];
const OH: [Z; 1] = [(H, 1, 0.96, 0, 106.0, 2, 180.0)];
const OME: [Z; 4] = {
    let h = methyl_h!(3, 1, 0);
    [(C, 1, 1.43, 0, 112.0, 2, 180.0), h[0], h[1], h[2]]
};
const NH2: [Z; 2] = [
    (H, 1, 1.01, 0, 110.0, 2, 60.0),
    (H, 1, 1.01, 0, 110.0, 2, -60.0),
];
const NME2: [Z; 8] = {
    let (a, b) = (methyl_h!(3, 1, 0), methyl_h!(4, 1, 0));
    [
        (C, 1, 1.46, 0, 111.0, 2, 60.0),
        (C, 1, 1.46, 0, 111.0, 2, -60.0),
        a[0],
        a[1],
        a[2],
        b[0],
        b[1],
        b[2],
    ]
};
const CN: [Z; 1] = [(N, 1, 1.16, 0, 180.0, 2, 0.0)];
const NO2: [Z; 2] = [
    (O, 1, 1.22, 0, 117.5, 2, 0.0),
    (O, 1, 1.22, 0, 117.5, 2, 180.0),
];
const CHO: [Z; 2] = [
    (O, 1, 1.21, 0, 124.0, 2, 0.0),
    (H, 1, 1.10, 0, 115.0, 2, 180.0),
];
const AC: [Z; 5] = [
    (O, 1, 1.22, 0, 121.0, 2, 0.0),
    (C, 1, 1.51, 0, 117.0, 2, 180.0),
    (H, 4, 1.09, 1, T, 3, 0.0),
    (H, 4, 1.09, 1, T, 3, 120.0),
    (H, 4, 1.09, 1, T, 3, -120.0),
];
const COOH: [Z; 3] = [
    (O, 1, 1.21, 0, 125.0, 2, 0.0),
    (O, 1, 1.34, 0, 112.0, 2, 180.0),
    (H, 4, 0.97, 1, 106.0, 3, 0.0),
];
const COOME: [Z; 6] = {
    let h = methyl_h!(5, 4, 1);
    [
        (O, 1, 1.21, 0, 125.0, 2, 0.0),
        (O, 1, 1.34, 0, 112.0, 2, 180.0),
        (C, 4, 1.44, 1, 116.0, 3, 0.0),
        h[0],
        h[1],
        h[2],
    ]
};
const CONH2: [Z; 4] = [
    (O, 1, 1.23, 0, 121.0, 2, 0.0),
    (N, 1, 1.35, 0, 116.0, 2, 180.0),
    (H, 4, 1.01, 1, 120.0, 3, 0.0),
    (H, 4, 1.01, 1, 120.0, 3, 180.0),
];
const CF3: [Z; 3] = [
    (F, 1, 1.34, 0, T, 2, 180.0),
    (F, 1, 1.34, 0, T, 2, 60.0),
    (F, 1, 1.34, 0, T, 2, -60.0),
];
const SH: [Z; 1] = [(H, 1, 1.34, 0, 96.0, 2, 180.0)];
const SME: [Z; 4] = {
    let h = methyl_h!(3, 1, 0);
    [(C, 1, 1.81, 0, 100.0, 2, 180.0), h[0], h[1], h[2]]
};
const SO3H: [Z; 4] = [
    (O, 1, 1.43, 0, 107.0, 2, 60.0),
    (O, 1, 1.43, 0, 107.0, 2, -60.0),
    (O, 1, 1.60, 0, 103.0, 2, 180.0),
    (H, 5, 0.97, 1, 108.0, 0, 90.0),
];

macro_rules! g {
    ($name:literal, $label:literal, $attach:expr, $rest:expr) => {
        Group {
            name: $name,
            label: $label,
            attach: $attach,
            rest: $rest,
        }
    };
}

pub static GROUPS: &[Group] = &[
    g!("h", "H", H, &[]),
    g!("f", "F", F, &[]),
    g!("cl", "Cl", 17, &[]),
    g!("br", "Br", 35, &[]),
    g!("i", "I", 53, &[]),
    g!("me", "CH3", C, &ME),
    g!("et", "C2H5", C, &ET),
    g!("ipr", "iPr", C, &IPR),
    g!("tbu", "tBu", C, &TBU),
    g!("vinyl", "CH=CH2", C, &VINYL),
    g!("ethynyl", "C#CH", C, &ETHYNYL),
    g!("ph", "Ph", C, &PH),
    g!("oh", "OH", O, &OH),
    g!("ome", "OMe", O, &OME),
    g!("nh2", "NH2", N, &NH2),
    g!("nme2", "NMe2", N, &NME2),
    g!("cn", "CN", C, &CN),
    g!("no2", "NO2", N, &NO2),
    g!("cho", "CHO", C, &CHO),
    g!("ac", "COMe", C, &AC),
    g!("cooh", "COOH", C, &COOH),
    g!("coome", "COOMe", C, &COOME),
    g!("conh2", "CONH2", C, &CONH2),
    g!("cf3", "CF3", C, &CF3),
    g!("sh", "SH", S, &SH),
    g!("sme", "SMe", S, &SME),
    g!("so3h", "SO3H", S, &SO3H),
    g!("sime3", "SiMe3", SI, &SIME3),
];

pub fn find(name: &str) -> Option<usize> {
    GROUPS
        .iter()
        .position(|g| g.name.eq_ignore_ascii_case(name))
}

/// Natural extension reference frame: a point bonded to `c` with angle to `b`
/// and dihedral to `a`.
fn extend(a: Vec3, b: Vec3, c: Vec3, r: f64, angle: f64, torsion: f64) -> Vec3 {
    let bc = (c - b).unit().unwrap_or(v3(1.0, 0.0, 0.0));
    let n = (b - a)
        .cross(bc)
        .unit()
        .unwrap_or_else(|| bc.any_perpendicular());
    let m = n.cross(bc);
    let (st, ct) = angle.to_radians().sin_cos();
    let (sp, cp) = torsion.to_radians().sin_cos();
    c + bc * (-r * ct) + m * (r * st * cp) + n * (r * st * sp)
}

impl Group {
    pub fn attach_element(&self) -> u8 {
        self.attach
    }

    /// Atoms of the group; the first is the attaching atom at the origin.
    pub fn build(&self) -> Vec<Atom> {
        let x = -(0.76 + element::covalent_radius(self.attach));
        let mut p = vec![v3(x, 0.0, 0.0), v3(0.0, 0.0, 0.0), v3(x, 1.0, 0.0)];
        let mut atoms = vec![Atom {
            z: self.attach,
            pos: p[1],
        }];
        for &(z, b, r, a, angle, d, torsion) in self.rest {
            let pos = extend(p[d], p[a], p[b], r, angle, torsion);
            p.push(pos);
            atoms.push(Atom { z, pos });
        }
        atoms
    }
}

// ----- linkers: groups with a second bond -----

/// A two-ended piece. The last entry of its coordinates is a dummy (element 0)
/// that marks where the second neighbour goes.
pub struct Linker {
    pub name: &'static str,
    body: Group,
    /// Index (in `build`) of the atom bonded to the second neighbour.
    exit: usize,
}

impl Linker {
    /// Atoms (attaching atom first, at the origin), the index of the atom that
    /// carries the second bond, and the direction of that bond.
    pub fn build(&self) -> (Vec<Atom>, usize, Vec3) {
        let mut atoms = self.body.build();
        let dummy = atoms.pop().map_or(v3(1.0, 0.0, 0.0), |a| a.pos);
        let out = (dummy - atoms[self.exit].pos)
            .unit()
            .unwrap_or(v3(1.0, 0.0, 0.0));
        (atoms, self.exit, out)
    }

    pub fn attach_element(&self) -> u8 {
        self.body.attach
    }
}

/// The dummy: (bonded to, angle reference, angle, dihedral reference, dihedral).
const fn end(b: usize, a: usize, angle: f64, d: usize, torsion: f64) -> Z {
    (0, b, 1.5, a, angle, d, torsion)
}

const L_CH2: [Z; 3] = [
    (H, 1, 1.09, 0, 109.5, 2, 60.0),
    (H, 1, 1.09, 0, 109.5, 2, -60.0),
    end(1, 0, 111.0, 2, 180.0),
];
const L_CH2CH2: [Z; 6] = [
    (H, 1, 1.09, 0, 109.5, 2, 60.0),
    (H, 1, 1.09, 0, 109.5, 2, -60.0),
    (C, 1, 1.53, 0, 111.0, 2, 180.0),
    (H, 5, 1.09, 1, 109.5, 0, 60.0),
    (H, 5, 1.09, 1, 109.5, 0, -60.0),
    end(5, 1, 111.0, 0, 180.0),
];
const L_PROPYLENE: [Z; 9] = [
    (H, 1, 1.09, 0, 109.5, 2, 60.0),
    (H, 1, 1.09, 0, 109.5, 2, -60.0),
    (C, 1, 1.53, 0, 111.0, 2, 180.0),
    (H, 5, 1.09, 1, 109.5, 0, 60.0),
    (H, 5, 1.09, 1, 109.5, 0, -60.0),
    (C, 5, 1.53, 1, 111.0, 0, 180.0),
    (H, 8, 1.09, 5, 109.5, 1, 60.0),
    (H, 8, 1.09, 5, 109.5, 1, -60.0),
    end(8, 5, 111.0, 1, 180.0),
];
const L_O: [Z; 1] = [end(1, 0, 111.0, 2, 180.0)];
const L_S: [Z; 1] = [end(1, 0, 100.0, 2, 180.0)];
const L_NH: [Z; 2] = [(H, 1, 1.01, 0, 118.0, 2, 0.0), end(1, 0, 122.0, 2, 180.0)];
const L_NME: [Z; 5] = [
    (C, 1, 1.46, 0, 118.0, 2, 0.0),
    (H, 3, 1.09, 1, 109.5, 0, 180.0),
    (H, 3, 1.09, 1, 109.5, 0, 60.0),
    (H, 3, 1.09, 1, 109.5, 0, -60.0),
    end(1, 0, 122.0, 2, 180.0),
];
const L_CO: [Z; 2] = [(O, 1, 1.22, 0, 121.5, 2, 0.0), end(1, 0, 117.0, 2, 180.0)];
const L_COO: [Z; 3] = [
    (O, 1, 1.21, 0, 125.0, 2, 0.0),
    (O, 1, 1.34, 0, 111.0, 2, 180.0),
    end(4, 1, 116.0, 0, 180.0),
];
const L_CONH: [Z; 4] = [
    (O, 1, 1.23, 0, 121.0, 2, 0.0),
    (N, 1, 1.35, 0, 116.0, 2, 180.0),
    (H, 4, 1.01, 1, 119.0, 0, 0.0),
    end(4, 1, 122.0, 0, 180.0),
];
const L_SO2: [Z; 3] = [
    (O, 1, 1.43, 0, 108.0, 2, 60.0),
    (O, 1, 1.43, 0, 108.0, 2, -60.0),
    end(1, 0, 104.0, 2, 180.0),
];
const L_SIME2: [Z; 9] = {
    let (a, b) = (methyl_h!(3, 1, 0), methyl_h!(4, 1, 0));
    [
        (C, 1, 1.87, 0, 109.5, 2, 60.0),
        (C, 1, 1.87, 0, 109.5, 2, -60.0),
        a[0],
        a[1],
        a[2],
        b[0],
        b[1],
        b[2],
        end(1, 0, 109.5, 2, 180.0),
    ]
};
/// Vinylene with the given torsion about the double bond (180 trans, 0 cis).
macro_rules! vinylene {
    ($torsion:expr, $h:expr) => {
        [
            (H, 1, 1.08, 0, 117.0, 2, 0.0),
            (C, 1, 1.33, 0, 123.0, 2, 180.0),
            (H, 4, 1.08, 1, 118.0, 0, $h),
            end(4, 1, 123.0, 0, $torsion),
        ]
    };
}
const L_VINYLENE: [Z; 4] = vinylene!(180.0, 0.0);
const L_ZVINYLENE: [Z; 4] = vinylene!(0.0, 180.0);
const L_ETHYNYLENE: [Z; 2] = [(C, 1, 1.20, 0, 180.0, 2, 0.0), end(3, 1, 180.0, 2, 0.0)];
const L_AZO: [Z; 2] = [(N, 1, 1.25, 0, 113.0, 2, 180.0), end(3, 1, 113.0, 0, 180.0)];
/// Benzene ring attached at atom 1; `$out` (3 ortho, 5 meta, 7 para) is free.
macro_rules! phenylene {
    ($h3:expr, $h5:expr, $h7:expr) => {
        [
            (C, 1, 1.395, 0, 120.0, 2, 0.0),
            (C, 1, 1.395, 0, 120.0, 2, 180.0),
            (C, 3, 1.395, 1, 120.0, 4, 0.0),
            (C, 4, 1.395, 1, 120.0, 3, 0.0),
            (C, 5, 1.395, 3, 120.0, 1, 0.0),
            $h3,
            (H, 4, 1.08, 1, 120.0, 3, 180.0),
            $h5,
            (H, 6, 1.08, 4, 120.0, 1, 180.0),
            $h7,
        ]
    };
}
const H3: Z = (H, 3, 1.08, 1, 120.0, 4, 180.0);
const H5: Z = (H, 5, 1.08, 3, 120.0, 1, 180.0);
const H7: Z = (H, 7, 1.08, 5, 120.0, 3, 180.0);
// The dummy always takes the last slot; the hydrogens fill the others.
const L_PARA: [Z; 10] = phenylene!(H3, H5, end(7, 5, 120.0, 3, 180.0));
const L_META: [Z; 10] = phenylene!(H3, H7, end(5, 3, 120.0, 1, 180.0));
const L_ORTHO: [Z; 10] = phenylene!(H7, H5, end(3, 1, 120.0, 4, 180.0));

macro_rules! l {
    ($name:literal, $attach:expr, $rest:expr, $exit:expr) => {
        Linker {
            name: $name,
            body: g!($name, $name, $attach, $rest),
            exit: $exit,
        }
    };
}

// `exit` counts in `build`: entry 1 is atom 0, entry n >= 3 is atom n - 2.
pub static LINKERS: &[Linker] = &[
    l!("ch2", C, &L_CH2, 0),
    l!("ch2ch2", C, &L_CH2CH2, 3),
    l!("propylene", C, &L_PROPYLENE, 6),
    l!("o", O, &L_O, 0),
    l!("s", S, &L_S, 0),
    l!("nh", N, &L_NH, 0),
    l!("nme", N, &L_NME, 0),
    l!("co", C, &L_CO, 0),
    l!("coo", C, &L_COO, 2),
    l!("conh", C, &L_CONH, 2),
    l!("so2", S, &L_SO2, 0),
    l!("sime2", SI, &L_SIME2, 0),
    l!("vinylene", C, &L_VINYLENE, 2),
    l!("zvinylene", C, &L_ZVINYLENE, 2),
    l!("ethynylene", C, &L_ETHYNYLENE, 1),
    l!("azo", N, &L_AZO, 1),
    l!("phenylene", C, &L_PARA, 5),
    l!("mphenylene", C, &L_META, 3),
    l!("ophenylene", C, &L_ORTHO, 1),
];

pub fn find_linker(name: &str) -> Option<&'static Linker> {
    LINKERS.iter().find(|l| l.name.eq_ignore_ascii_case(name))
}

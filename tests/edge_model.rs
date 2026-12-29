#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Vector geometry, periodic cells, element data and bond perception.
//! Expected values are those of geometry and chemistry, worked out by hand.

use tuimoledit::cell::{self, Lattice};
use tuimoledit::element;
use tuimoledit::geom::{angle_deg, dihedral_deg, rotate_about, v3, Mat3, Vec3};
use tuimoledit::mol::{formula, Atom, Graph};

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-6, "{a} instead of {b}");
}

fn same(a: Vec3, b: Vec3) {
    assert!((a - b).norm() < 1e-6, "{a:?} instead of {b:?}");
}

/// The end of a unit arm at `deg` from the x axis in the xy plane.
fn arm(deg: f64) -> Vec3 {
    let (s, c) = deg.to_radians().sin_cos();
    v3(c, s, 0.0)
}

macro_rules! angle {
    ($($name:ident: $deg:expr;)*) => {$(
        #[test]
        fn $name() {
            let o = v3(1.0, -2.0, 0.5);
            close(angle_deg(o + arm(0.0) * 1.3, o, o + arm($deg) * 0.7), $deg);
        }
    )*};
}

angle! {
    angle_of_0: 0.0;
    angle_of_1: 1.0;
    angle_of_30: 30.0;
    angle_of_45: 45.0;
    angle_of_60: 60.0;
    angle_of_90: 90.0;
    angle_of_tetrahedron: 109.4712;
    angle_of_120: 120.0;
    angle_of_150: 150.0;
    angle_of_179: 179.0;
    angle_of_180: 180.0;
}

macro_rules! dihedral {
    ($($name:ident: $deg:expr;)*) => {$(
        #[test]
        fn $name() {
            // Looking along b -> c, d is turned clockwise from a by the angle.
            let (s, c) = f64::to_radians($deg).sin_cos();
            let (a, b) = (v3(1.0, 0.0, 0.0), v3(0.0, 0.0, 0.0));
            let (cc, d) = (v3(0.0, 0.0, 1.5), v3(c, s, 1.5));
            close(dihedral_deg(a, b, cc, d), $deg);
            // The same seen from the other end.
            close(dihedral_deg(d, cc, b, a), $deg);
        }
    )*};
}

dihedral! {
    dihedral_cis: 0.0;
    dihedral_plus_30: 30.0;
    dihedral_minus_30: -30.0;
    dihedral_gauche_plus: 60.0;
    dihedral_gauche_minus: -60.0;
    dihedral_plus_90: 90.0;
    dihedral_minus_90: -90.0;
    dihedral_plus_120: 120.0;
    dihedral_minus_150: -150.0;
    dihedral_near_trans: 179.5;
    dihedral_trans: 180.0;
}

#[test]
fn geometry_of_degenerate_points_is_finite() {
    let p = v3(1.0, 1.0, 1.0);
    let q = v3(2.0, 1.0, 1.0);
    for x in [
        angle_deg(p, p, q),
        angle_deg(p, p, p),
        dihedral_deg(p, p, p, p),
        dihedral_deg(p, q, p, q),
    ] {
        assert!(x.is_finite(), "{x}");
    }
}

macro_rules! direction {
    ($($name:ident: $v:expr;)*) => {$(
        #[test]
        fn $name() {
            let v: Vec3 = $v;
            let u = v.unit().unwrap();
            close(u.norm(), 1.0);
            close(u.dot(v), v.norm());
            let p = v.any_perpendicular();
            close(p.norm(), 1.0);
            close(p.dot(u), 0.0);
        }
    )*};
}

direction! {
    direction_x: v3(1.0, 0.0, 0.0);
    direction_minus_x: v3(-2.0, 0.0, 0.0);
    direction_y: v3(0.0, 3.0, 0.0);
    direction_minus_y: v3(0.0, -1.0, 0.0);
    direction_z: v3(0.0, 0.0, 1.0);
    direction_minus_z: v3(0.0, 0.0, -9.0);
    direction_diagonal: v3(1.0, 1.0, 1.0);
    direction_nearly_x: v3(1.0, 1e-9, 0.0);
    direction_small: v3(1e-4, -2e-4, 1e-4);
    direction_large: v3(3e7, 4e7, 0.0);
}

#[test]
fn a_zero_vector_has_no_direction() {
    assert!(Vec3::default().unit().is_none());
    assert!(v3(1e-30, 0.0, 0.0).unit().is_none());
}

macro_rules! turn {
    ($($name:ident: $point:expr, $origin:expr, $axis:expr, $deg:expr => $to:expr;)*) => {$(
        #[test]
        fn $name() {
            same(rotate_about($point, $origin, $axis, f64::to_radians($deg)), $to);
        }
    )*};
}

const O0: Vec3 = v3(0.0, 0.0, 0.0);
const X: Vec3 = v3(1.0, 0.0, 0.0);
const Y: Vec3 = v3(0.0, 1.0, 0.0);
const Z: Vec3 = v3(0.0, 0.0, 1.0);

turn! {
    turn_x_about_z: X, O0, Z, 90.0 => Y;
    turn_y_about_x: Y, O0, X, 90.0 => Z;
    turn_z_about_y: Z, O0, Y, 90.0 => X;
    turn_back: X, O0, Z, -90.0 => v3(0.0, -1.0, 0.0);
    turn_half: X, O0, Z, 180.0 => v3(-1.0, 0.0, 0.0);
    turn_full: v3(1.0, 2.0, 3.0), O0, Y, 360.0 => v3(1.0, 2.0, 3.0);
    turn_on_the_axis: v3(0.0, 0.0, 5.0), O0, Z, 77.0 => v3(0.0, 0.0, 5.0);
    turn_off_origin: v3(3.0, 1.0, 0.0), v3(2.0, 1.0, 0.0), Z, 90.0 => v3(2.0, 2.0, 0.0);
}

#[test]
fn view_rotations_are_undone_by_their_transpose() {
    let axes = [X, Y, Z, v3(1.0, 1.0, 0.0).unit().unwrap()];
    let mut m = Mat3::IDENTITY;
    let v = v3(0.3, -1.7, 2.2);
    for i in 0..1000 {
        m = m.rotated(axes[i % 4], 0.017 * (i % 37) as f64);
    }
    close(m.apply(v).norm(), v.norm());
    same(m.apply_transpose(m.apply(v)), v);
}

// ----- cells -----

macro_rules! cells {
    ($($name:ident: $p:expr;)*) => {$(
        #[test]
        fn $name() {
            let p: [f64; 6] = $p;
            let v = cell::from_parameters(p).unwrap();
            // a along x, b in the xy plane, right-handed.
            close(v[0].y, 0.0);
            close(v[0].z, 0.0);
            close(v[1].z, 0.0);
            assert!(v[0].x > 0.0 && v[1].y > 0.0 && v[2].z > 0.0);
            for (got, want) in cell::parameters(&v).iter().zip(p) {
                close(*got, want);
            }
            let l = Lattice::new(v, [true; 3]).unwrap();
            for i in 0..3 {
                for j in 0..3 {
                    close(l.reciprocal[i].dot(v[j]), f64::from(u8::from(i == j)));
                }
            }
        }
    )*};
}

cells! {
    cell_cubic: [5.0, 5.0, 5.0, 90.0, 90.0, 90.0];
    cell_tetragonal: [4.0, 4.0, 9.0, 90.0, 90.0, 90.0];
    cell_orthorhombic: [3.0, 7.0, 11.0, 90.0, 90.0, 90.0];
    cell_hexagonal: [3.2, 3.2, 5.2, 90.0, 90.0, 120.0];
    cell_hexagonal_60: [3.2, 3.2, 5.2, 90.0, 90.0, 60.0];
    cell_rhombohedral: [4.0, 4.0, 4.0, 57.0, 57.0, 57.0];
    cell_monoclinic: [5.0, 6.0, 7.0, 90.0, 104.0, 90.0];
    cell_triclinic: [5.0, 6.0, 7.0, 81.0, 95.0, 112.0];
    cell_flattened: [6.0, 6.0, 6.0, 30.0, 40.0, 50.0];
    cell_obtuse: [6.0, 7.0, 8.0, 115.0, 115.0, 115.0];
    cell_long: [2.0, 2.0, 200.0, 90.0, 90.0, 90.0];
}

macro_rules! not_a_cell {
    ($($name:ident: $p:expr;)*) => {$(
        #[test]
        fn $name() {
            assert!(cell::from_parameters($p).is_none());
        }
    )*};
}

not_a_cell! {
    no_cell_zero_a: [0.0, 5.0, 5.0, 90.0, 90.0, 90.0];
    no_cell_negative_b: [5.0, -5.0, 5.0, 90.0, 90.0, 90.0];
    no_cell_zero_c: [5.0, 5.0, 0.0, 90.0, 90.0, 90.0];
    no_cell_alpha_zero: [5.0, 5.0, 5.0, 0.0, 90.0, 90.0];
    no_cell_gamma_180: [5.0, 5.0, 5.0, 90.0, 90.0, 180.0];
    no_cell_beta_negative: [5.0, 5.0, 5.0, 90.0, -90.0, 90.0];
    no_cell_angles_do_not_close: [5.0, 5.0, 5.0, 150.0, 150.0, 150.0];
    no_cell_one_angle_too_wide: [5.0, 5.0, 5.0, 30.0, 30.0, 90.0];
    no_cell_nan_length: [f64::NAN, 5.0, 5.0, 90.0, 90.0, 90.0];
    no_cell_infinite_length: [5.0, f64::INFINITY, 5.0, 90.0, 90.0, 90.0];
    no_cell_nan_angle: [5.0, 5.0, 5.0, f64::NAN, 90.0, 90.0];
}

#[test]
fn a_lattice_needs_a_periodic_and_wide_enough_direction() {
    let cube = [X * 5.0, Y * 5.0, Z * 5.0];
    assert!(Lattice::new(cube, [false; 3]).is_none());
    assert!(Lattice::new([X, Y, X + Y], [true; 3]).is_none(), "flat");
    let thin = [X * 5.0, Y * 5.0, Z * 0.9];
    assert!(Lattice::new(thin, [true; 3]).is_none(), "thinner than 1 A");
    assert!(
        Lattice::new(thin, [true, true, false]).is_some(),
        "thin only where finite"
    );
    assert!(Lattice::new([X * 5.0, Y * 5.0, Z * 1.0], [true; 3]).is_some());
}

/// The shortest image found by trying every one nearby.
fn brute(l: &Lattice, d: Vec3) -> f64 {
    let range = |k: usize| if l.periodic[k] { -24..=24 } else { 0..=0 };
    let mut best = f64::MAX;
    for a in range(0) {
        for b in range(1) {
            for c in range(2) {
                best = best.min((d + l.translation([a, b, c])).norm());
            }
        }
    }
    best
}

fn probes() -> Vec<Vec3> {
    let mut out = vec![
        O0,
        v3(2.5, 2.5, 2.5),
        v3(-7.1, 0.2, 13.0),
        v3(4.9999, -5.0001, 2.5),
    ];
    let mut x = 0.37f64;
    for _ in 0..200 {
        let mut next = || {
            x = (x * 997.13 + 0.7131).fract();
            (x - 0.5) * 24.0
        };
        out.push(v3(next(), next(), next()));
    }
    out
}

macro_rules! images {
    ($($name:ident: $p:expr, $pbc:expr;)*) => {$(
        #[test]
        fn $name() {
            let l = Lattice::new(cell::from_parameters($p).unwrap(), $pbc).unwrap();
            for d in probes() {
                let m = l.minimum_image(d);
                close(m.norm(), brute(&l, d));
                // It is an image of d: the difference is whole periodic cells.
                let f = l.fractional(m - d);
                for k in 0..3 {
                    close(f[k], f[k].round());
                    assert!(l.periodic[k] || f[k].abs() < 1e-6);
                }
                // Wrapping ends inside the cell along periodic directions.
                let w = l.fractional(d + l.translation(l.wrapping_shift(d)));
                let raw = l.fractional(d);
                for k in 0..3 {
                    if l.periodic[k] {
                        assert!((-1e-9..1.0 + 1e-9).contains(&w[k]), "{w:?}");
                    } else {
                        close(w[k], raw[k]);
                    }
                }
            }
        }
    )*};
}

images! {
    images_cubic: [5.0, 5.0, 5.0, 90.0, 90.0, 90.0], [true; 3];
    images_cubic_x_only: [5.0, 5.0, 5.0, 90.0, 90.0, 90.0], [true, false, false];
    images_cubic_y_only: [5.0, 5.0, 5.0, 90.0, 90.0, 90.0], [false, true, false];
    images_cubic_z_only: [5.0, 5.0, 5.0, 90.0, 90.0, 90.0], [false, false, true];
    images_slab_xy: [5.0, 6.0, 20.0, 90.0, 90.0, 90.0], [true, true, false];
    images_slab_xz: [5.0, 20.0, 6.0, 90.0, 90.0, 90.0], [true, false, true];
    images_slab_yz: [20.0, 5.0, 6.0, 90.0, 90.0, 90.0], [false, true, true];
    images_hexagonal: [3.0, 3.0, 5.0, 90.0, 90.0, 120.0], [true; 3];
    images_sharp_60: [4.0, 4.0, 4.0, 60.0, 60.0, 60.0], [true; 3];
    images_very_skewed: [8.0, 8.0, 8.0, 90.0, 90.0, 25.0], [true; 3];
    images_very_obtuse: [8.0, 8.0, 8.0, 90.0, 90.0, 160.0], [true; 3];
    images_triclinic: [4.0, 7.0, 9.0, 70.0, 110.0, 50.0], [true; 3];
    images_triclinic_slab: [4.0, 7.0, 9.0, 70.0, 110.0, 50.0], [true, true, false];
    images_needle: [2.0, 2.0, 30.0, 80.0, 80.0, 80.0], [true; 3];
}

// ----- elements -----

macro_rules! label {
    ($($name:ident: $text:expr => $z:expr;)*) => {$(
        #[test]
        fn $name() {
            assert_eq!(element::parse($text), $z);
        }
    )*};
}

label! {
    label_upper: "C" => Some(6);
    label_lower: "c" => Some(6);
    label_two_letters: "Cl" => Some(17);
    label_all_capitals: "CL" => Some(17);
    label_all_small: "cl" => Some(17);
    label_numbered: "C12" => Some(6);
    label_two_letters_numbered: "Fe2" => Some(26);
    label_atomic_number: "6" => Some(6);
    label_number_heaviest: "118" => Some(118);
    label_number_beyond: "119" => None;
    label_number_byte_overflow: "300" => None;
    label_zero_is_dummy: "0" => Some(0);
    label_dummy: "X" => Some(0);
    label_deuterium: "D" => Some(1);
    label_tritium_numbered: "t3" => Some(1);
    label_empty: "" => None;
    label_blank: " " => None;
    label_unknown: "Qq" => None;
    label_word: "carbon" => None;
    label_number_first: "1C" => None;
    label_signed: "-6" => None;
    label_charged: "Na+" => None;
    label_non_ascii: "Ｃ" => None;
    label_oganesson: "Og" => Some(118);
}

#[test]
fn every_symbol_reads_back_and_has_sizes() {
    for z in 0..=118u8 {
        let s = element::symbol(z);
        assert_eq!(element::from_symbol_exact(s), Some(z), "{s}");
        assert_eq!(element::parse(&s.to_ascii_uppercase()), Some(z), "{s}");
        assert!(element::covalent_radius(z) > 0.0 || z == 0, "{s}");
        assert!(element::vdw_radius(z) > 0.0 || z == 0, "{s}");
    }
}

#[test]
fn exact_symbols_are_case_sensitive() {
    for s in ["c", "CL", "fe", "d", "C1"] {
        assert_eq!(element::from_symbol_exact(s), None, "{s}");
    }
}

macro_rules! valence {
    ($($name:ident: $z:expr => $v:expr, $metal:expr;)*) => {$(
        #[test]
        fn $name() {
            assert_eq!(element::usual_valence($z), $v);
            assert_eq!(element::is_metal($z), $metal);
        }
    )*};
}

valence! {
    valence_dummy: 0 => None, false;
    valence_h: 1 => Some(1), false;
    valence_he: 2 => None, false;
    valence_li: 3 => None, true;
    valence_b: 5 => Some(3), false;
    valence_c: 6 => Some(4), false;
    valence_n: 7 => Some(3), false;
    valence_o: 8 => Some(2), false;
    valence_f: 9 => Some(1), false;
    valence_na: 11 => None, true;
    valence_al: 13 => None, true;
    valence_si: 14 => Some(4), false;
    valence_p: 15 => Some(3), false;
    valence_s: 16 => Some(2), false;
    valence_cl: 17 => Some(1), false;
    valence_fe: 26 => None, true;
    valence_ge: 32 => Some(4), false;
    valence_br: 35 => Some(1), false;
    valence_pd: 46 => None, true;
    valence_i: 53 => Some(1), false;
    valence_xe: 54 => None, false;
    valence_pt: 78 => None, true;
    valence_u: 92 => None, true;
}

// ----- bonds -----

fn pair(a: u8, b: u8, d: f64) -> Graph {
    Graph::perceive(&[
        Atom { z: a, pos: O0 },
        Atom {
            z: b,
            pos: v3(d, 0.0, 0.0),
        },
    ])
}

/// Elements and distance, then the bond order; 0 stands for no bond.
macro_rules! bond {
    ($($name:ident: $a:expr, $b:expr, $d:expr => $order:expr;)*) => {$(
        #[test]
        fn $name() {
            for g in [pair($a, $b, $d), pair($b, $a, $d)] {
                let order = g.bonds.first().map_or(0.0, |b| b.order);
                assert_eq!(order, $order);
                assert_eq!(g.degree(0), usize::from($order > 0.0));
            }
        }
    )*};
}

bond! {
    bond_dihydrogen: 1, 1, 0.74 => 1.0;
    bond_o_h: 8, 1, 0.96 => 1.0;
    bond_c_h: 6, 1, 1.09 => 1.0;
    bond_n_h: 7, 1, 1.01 => 1.0;
    bond_s_h: 16, 1, 1.34 => 1.0;
    bond_c_c_single: 6, 6, 1.54 => 1.0;
    bond_c_c_aromatic: 6, 6, 1.40 => 1.5;
    bond_c_c_double: 6, 6, 1.33 => 2.0;
    bond_c_c_triple: 6, 6, 1.20 => 3.0;
    bond_c_o_single: 6, 8, 1.43 => 1.0;
    bond_c_o_double: 6, 8, 1.22 => 2.0;
    bond_carbon_monoxide: 6, 8, 1.128 => 3.0;
    bond_c_n_single: 6, 7, 1.47 => 1.0;
    bond_c_n_double: 6, 7, 1.27 => 2.0;
    bond_c_n_triple: 6, 7, 1.16 => 3.0;
    bond_dinitrogen: 7, 7, 1.10 => 3.0;
    bond_c_f: 6, 9, 1.35 => 1.0;
    bond_c_cl: 6, 17, 1.77 => 1.0;
    bond_c_br: 6, 35, 1.94 => 1.0;
    bond_c_i: 6, 53, 2.14 => 1.0;
    bond_c_s: 6, 16, 1.82 => 1.0;
    bond_disulfide: 16, 16, 2.05 => 1.0;
    bond_si_o: 14, 8, 1.63 => 1.0;
    bond_b_h: 5, 1, 1.19 => 1.0;
    bond_b_o: 5, 8, 1.37 => 1.0;
    bond_p_o_ester: 15, 8, 1.60 => 1.0;
    bond_p_o_double: 15, 8, 1.47 => 2.0;
    bond_s_o_ester: 16, 8, 1.62 => 1.0;
    bond_s_o_double: 16, 8, 1.44 => 2.0;
    bond_p_p: 15, 15, 2.21 => 1.0;
    bond_diiodine: 53, 53, 2.67 => 1.0;
    bond_fe_c: 26, 6, 1.85 => 1.0;
    bond_pt_cl: 78, 17, 2.32 => 1.0;
    bond_cu_n: 29, 7, 2.00 => 1.0;
    bond_zn_o: 30, 8, 1.98 => 1.0;
    bond_metal_metal_short_is_single: 42, 42, 2.20 => 1.0;
    no_bond_h_h_geminal: 1, 1, 1.75 => 0.0;
    no_bond_c_c_across_an_angle: 6, 6, 2.50 => 0.0;
    no_bond_hydrogen_bond: 8, 1, 1.80 => 0.0;
    no_bond_o_o_neighbours: 8, 8, 2.20 => 0.0;
    no_bond_c_h_geminal: 6, 1, 2.15 => 0.0;
    no_bond_far: 6, 6, 50.0 => 0.0;
    no_bond_to_dummy: 0, 6, 1.0 => 0.0;
    no_bond_between_dummies: 0, 0, 1.0 => 0.0;
    no_bond_on_top: 6, 6, 0.0 => 0.0;
    no_bond_almost_on_top: 6, 6, 0.05 => 0.0;
}

#[test]
fn bonds_reach_exactly_to_the_limit() {
    for (a, b) in [(1, 1), (6, 6), (26, 8), (55, 55)] {
        let limit = 1.2 * (element::covalent_radius(a) + element::covalent_radius(b));
        assert_eq!(pair(a, b, limit - 1e-6).bonds.len(), 1);
        assert_eq!(pair(a, b, limit + 1e-6).bonds.len(), 0);
    }
}

fn line(elements: &[u8], step: f64) -> Vec<Atom> {
    elements
        .iter()
        .enumerate()
        .map(|(i, &z)| Atom {
            z,
            pos: v3(i as f64 * step, 0.0, 0.0),
        })
        .collect()
}

#[test]
fn neighbours_come_in_order_whatever_the_positions() {
    let atoms = vec![
        Atom { z: 6, pos: O0 },
        Atom { z: 1, pos: Z },
        Atom { z: 1, pos: -X },
        Atom { z: 1, pos: Y },
        Atom { z: 1, pos: -Z },
    ];
    let g = Graph::perceive(&atoms);
    assert_eq!(g.neighbors(0).collect::<Vec<_>>(), [1, 2, 3, 4]);
    assert_eq!(g.degree(0), 4);
    assert_eq!(g.degree(99), 0);
}

#[test]
fn the_side_of_a_chain_bond_and_of_a_ring_bond() {
    let chain = Graph::perceive(&line(&[6; 6], 1.5));
    let sorted = |mut v: Vec<usize>| {
        v.sort_unstable();
        v
    };
    assert_eq!(sorted(chain.side(3, 2).unwrap()), [3, 4, 5]);
    assert_eq!(sorted(chain.side(2, 3).unwrap()), [0, 1, 2]);
    let ring: Vec<Atom> = (0..6)
        .map(|i| Atom {
            z: 6,
            pos: arm(60.0 * f64::from(i)) * 1.4,
        })
        .collect();
    assert!(Graph::perceive(&ring).side(0, 1).is_none());
}

#[test]
fn a_large_thin_structure_is_bonded_like_a_small_one() {
    // Far-apart clusters use the sparse cell list.
    let mut atoms = Vec::new();
    for k in 0..300 {
        let o = v3(f64::from(k) * 1.0e4, f64::from(k % 7) * -3.0e5, 0.0);
        atoms.push(Atom { z: 8, pos: o });
        atoms.push(Atom {
            z: 1,
            pos: o + X * 0.96,
        });
    }
    let g = Graph::perceive(&atoms);
    assert_eq!(g.bonds.len(), 300);
    assert!(g.bonds.iter().all(|b| b.j == b.i + 1));
}

#[test]
fn the_cell_list_finds_what_an_all_pairs_search_finds() {
    let mut x = 0.123f64;
    for round in 0..30 {
        let atoms: Vec<Atom> = (0..150)
            .map(|i| {
                let mut next = || {
                    x = (x * 997.13 + 0.7131).fract();
                    x * f64::from(4 + round)
                };
                let z = [1, 6, 8, 26, 55][i % 5];
                Atom {
                    z,
                    pos: v3(next(), next(), next()),
                }
            })
            .collect();
        let mut want = Vec::new();
        for i in 0..atoms.len() {
            for j in i + 1..atoms.len() {
                let d = (atoms[i].pos - atoms[j].pos).norm();
                let limit = 1.2
                    * (element::covalent_radius(atoms[i].z) + element::covalent_radius(atoms[j].z));
                if d < limit && d > 0.1 {
                    want.push((i, j));
                }
            }
        }
        let mut got: Vec<_> = Graph::perceive(&atoms)
            .bonds
            .iter()
            .map(|b| (b.i, b.j))
            .collect();
        got.sort_unstable();
        assert_eq!(got, want, "round {round}");
    }
}

macro_rules! hill {
    ($($name:ident: $z:expr => $text:expr;)*) => {$(
        #[test]
        fn $name() {
            assert_eq!(formula(&line(&$z, 10.0)), $text);
        }
    )*};
}

hill! {
    formula_water: [8, 1, 1] => "H2O";
    formula_methane: [1, 1, 6, 1, 1] => "CH4";
    formula_one_of_each: [6] => "C";
    formula_ethanol: [8, 6, 1, 6, 1, 1, 1, 1, 1] => "C2H6O";
    formula_carbon_first_then_alphabet: [35, 9, 6, 17] => "CBrClF";
    formula_without_carbon_is_alphabetical: [17, 1] => "ClH";
    formula_sulfuric_acid: [16, 8, 8, 8, 8, 1, 1] => "H2O4S";
    formula_salt: [11, 17] => "ClNa";
    formula_metal_complex: [78, 17, 17, 7, 7] => "Cl2N2Pt";
}

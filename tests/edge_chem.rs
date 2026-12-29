#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Hydrogen filling, every substituent, linker and ligand, and the
//! coordination polyhedra, against their textbook formulas and shapes.

mod common;

use common::sane;
use tuimoledit::app::App;
use tuimoledit::edit::{fill_hydrogens, missing_h};
use tuimoledit::geom::{angle_deg, v3, Vec3};
use tuimoledit::groups::{find, find_linker, GROUPS, LINKERS};
use tuimoledit::ligand::{self, LIGANDS};
use tuimoledit::mol::{formula, Atom, Frame, Graph};

fn molecule(atoms: &[(u8, f64, f64, f64)]) -> Frame {
    Frame {
        atoms: atoms
            .iter()
            .map(|&(z, x, y, zz)| Atom {
                z,
                pos: v3(x, y, zz),
            })
            .collect(),
        ..Frame::default()
    }
}

fn filled(mut f: Frame) -> (Frame, usize) {
    let g = Graph::of(&f);
    let all: Vec<usize> = (0..f.atoms.len()).collect();
    let added = fill_hydrogens(&mut f, &g, &all);
    (f, added)
}

fn apart(atoms: &[Atom]) {
    for i in 0..atoms.len() {
        for j in i + 1..atoms.len() {
            let d = (atoms[i].pos - atoms[j].pos).norm();
            assert!(d > 0.9, "atoms {i} and {j} at {d:.2} in {}", formula(atoms));
        }
    }
}

/// All angles between neighbours of atom 0.
fn angles(f: &Frame) -> Vec<f64> {
    let n: Vec<usize> = Graph::of(f).neighbors(0).collect();
    let mut out = Vec::new();
    for i in 0..n.len() {
        for j in i + 1..n.len() {
            out.push(angle_deg(
                f.atoms[n[i]].pos,
                f.atoms[0].pos,
                f.atoms[n[j]].pos,
            ));
        }
    }
    out
}

/// A lone atom and the number of hydrogens it takes.
macro_rules! hydride {
    ($($name:ident: $z:expr => $h:expr $(, $angle:expr)?;)*) => {$(
        #[test]
        fn $name() {
            let (f, added) = filled(molecule(&[($z, 0.3, -0.2, 0.1)]));
            assert_eq!(added, $h);
            assert_eq!(Graph::of(&f).degree(0), $h);
            // X-H lengths are sums of covalent radii: 0.62 A in H2.
            for i in 1..f.atoms.len() {
                assert!((f.atoms[i].pos - f.atoms[0].pos).norm() > 0.6);
                for j in i + 1..f.atoms.len() {
                    assert!((f.atoms[i].pos - f.atoms[j].pos).norm() > 1.0);
                }
            }
            $(for a in angles(&f) {
                assert!((a - $angle).abs() < 0.1, "{a}");
            })?
        }
    )*};
}

hydride! {
    hydride_of_h: 1 => 1;
    hydride_of_b: 5 => 3, 120.0;
    hydride_of_c: 6 => 4, 109.47;
    hydride_of_n: 7 => 3, 109.47;
    hydride_of_o: 8 => 2, 109.47;
    hydride_of_f: 9 => 1;
    hydride_of_si: 14 => 4, 109.47;
    hydride_of_p: 15 => 3, 109.47;
    hydride_of_s: 16 => 2, 109.47;
    hydride_of_cl: 17 => 1;
    hydride_of_ge: 32 => 4, 109.47;
    hydride_of_as: 33 => 3, 109.47;
    hydride_of_se: 34 => 2, 109.47;
    hydride_of_br: 35 => 1;
    hydride_of_sn: 50 => 4, 109.47;
    hydride_of_i: 53 => 1;
    no_hydride_of_dummy: 0 => 0;
    no_hydride_of_he: 2 => 0;
    no_hydride_of_li: 3 => 0;
    no_hydride_of_ar: 18 => 0;
    no_hydride_of_fe: 26 => 0;
    no_hydride_of_xe: 54 => 0;
    no_hydride_of_au: 79 => 0;
}

/// A skeleton of heavy atoms and the formula after filling it.
macro_rules! skeleton {
    ($($name:ident: $atoms:expr => $text:expr;)*) => {$(
        #[test]
        fn $name() {
            let (f, _) = filled(molecule(&$atoms));
            assert_eq!(formula(&f.atoms), $text);
            apart(&f.atoms);
            // Filling again changes nothing.
            assert_eq!(filled(f).1, 0);
        }
    )*};
}

const C: u8 = 6;
const N: u8 = 7;
const O: u8 = 8;

/// A planar ring with all bonds of one length.
fn ring(elements: &[u8], bond: f64) -> Vec<(u8, f64, f64, f64)> {
    let n = elements.len() as f64;
    let r = bond / (2.0 * (std::f64::consts::PI / n).sin());
    elements
        .iter()
        .enumerate()
        .map(|(i, &z)| {
            let t = 2.0 * std::f64::consts::PI * i as f64 / n;
            (z, r * t.cos(), r * t.sin(), 0.0)
        })
        .collect()
}

skeleton! {
    fill_ethane: [(C, 0.0, 0.0, 0.0), (C, 1.54, 0.0, 0.0)] => "C2H6";
    fill_ethene: [(C, 0.0, 0.0, 0.0), (C, 1.33, 0.0, 0.0)] => "C2H4";
    fill_ethyne: [(C, 0.0, 0.0, 0.0), (C, 1.20, 0.0, 0.0)] => "C2H2";
    fill_propane: [(C, 0.0, 0.0, 0.0), (C, 1.54, 0.0, 0.0), (C, 2.07, 1.45, 0.0)] => "C3H8";
    fill_allene: [(C, -1.31, 0.0, 0.0), (C, 0.0, 0.0, 0.0), (C, 1.31, 0.0, 0.0)] => "C3H4";
    fill_methanol: [(C, 0.0, 0.0, 0.0), (O, 1.43, 0.0, 0.0)] => "CH4O";
    fill_formaldehyde: [(C, 0.0, 0.0, 0.0), (O, 1.21, 0.0, 0.0)] => "CH2O";
    fill_carbon_dioxide: [(C, 0.0, 0.0, 0.0), (O, 1.16, 0.0, 0.0), (O, -1.16, 0.0, 0.0)] => "CO2";
    fill_methylamine: [(C, 0.0, 0.0, 0.0), (N, 1.47, 0.0, 0.0)] => "CH5N";
    fill_methanimine: [(C, 0.0, 0.0, 0.0), (N, 1.27, 0.0, 0.0)] => "CH3N";
    fill_hydrogen_cyanide: [(C, 0.0, 0.0, 0.0), (N, 1.16, 0.0, 0.0)] => "CHN";
    fill_hydrazine: [(N, 0.0, 0.0, 0.0), (N, 1.45, 0.0, 0.0)] => "H4N2";
    fill_diazene: [(N, 0.0, 0.0, 0.0), (N, 1.25, 0.0, 0.0)] => "H2N2";
    fill_dinitrogen: [(N, 0.0, 0.0, 0.0), (N, 1.10, 0.0, 0.0)] => "N2";
    fill_peroxide: [(O, 0.0, 0.0, 0.0), (O, 1.47, 0.0, 0.0)] => "H2O2";
    fill_dioxygen: [(O, 0.0, 0.0, 0.0), (O, 1.208, 0.0, 0.0)] => "O2";
    fill_methanethiol: [(C, 0.0, 0.0, 0.0), (16, 1.82, 0.0, 0.0)] => "CH4S";
    fill_silanol: [(14, 0.0, 0.0, 0.0), (O, 1.63, 0.0, 0.0)] => "H4OSi";
    fill_orthosilicic_acid: [(14, 0.0, 0.0, 0.0), (O, 0.94, 0.94, 0.94), (O, -0.94, -0.94, 0.94), (O, -0.94, 0.94, -0.94), (O, 0.94, -0.94, -0.94)] => "H4O4Si";
    fill_boric_acid: [(5, 0.0, 0.0, 0.0), (O, 1.37, 0.0, 0.0), (O, -0.685, 1.186, 0.0), (O, -0.685, -1.186, 0.0)] => "BH3O3";
    fill_benzene: ring(&[C; 6], 1.39) => "C6H6";
    fill_cyclohexane: ring(&[C; 6], 1.53) => "C6H12";
    fill_cyclopropane: ring(&[C; 3], 1.51) => "C3H6";
    fill_pyridine: [(N, 0.0, 1.416, 0.0), (C, 1.139, 0.716, 0.0), (C, 1.196, -0.677, 0.0), (C, 0.0, -1.382, 0.0), (C, -1.196, -0.677, 0.0), (C, -1.139, 0.716, 0.0)] => "C5H5N";
    fill_thiophene: [(16, 0.0, 1.19, 0.0), (C, 1.236, 0.0, 0.0), (C, 0.712, -1.276, 0.0), (C, -0.712, -1.276, 0.0), (C, -1.236, 0.0, 0.0)] => "C4H4S";
    fill_furan: [(O, 0.0, 1.163, 0.0), (C, 1.092, 0.348, 0.0), (C, 0.716, -0.960, 0.0), (C, -0.716, -0.960, 0.0), (C, -1.092, 0.348, 0.0)] => "C4H4O";
    fill_oxirane: ring(&[O, C, C], 1.45) => "C2H4O";
}

#[test]
fn filling_only_the_chosen_atoms() {
    let mut f = molecule(&[(C, 0.0, 0.0, 0.0), (C, 1.54, 0.0, 0.0)]);
    let g = Graph::of(&f);
    assert_eq!(missing_h(&f, &g, 0), 3);
    assert_eq!(fill_hydrogens(&mut f, &g, &[1]), 3);
    let g = Graph::of(&f);
    assert_eq!((missing_h(&f, &g, 0), missing_h(&f, &g, 1)), (3, 0));
}

#[test]
fn a_bond_to_a_metal_counts_once() {
    // A carbonyl carbon at 1.15 A from O still has one bond to the metal.
    let f = molecule(&[(26, 0.0, 0.0, 0.0), (C, 1.8, 0.0, 0.0)]);
    let g = Graph::of(&f);
    assert_eq!(missing_h(&f, &g, 1), 3);
}

fn single(z: u8) -> App {
    App::new(vec![molecule(&[(z, 0.0, 0.0, 0.0)])], None, "t")
}

fn ok(app: &mut App, command: &str) {
    app.command(command);
    assert!(!app.error, "{command}: {}", app.message);
    sane(app);
}

/// The group on a methane: formula of the product, then every valence used.
macro_rules! group {
    ($($name:ident: $group:expr, $alone:expr, $on_methane:expr;)*) => {$(
        #[test]
        fn $name() {
            let group = &GROUPS[find($group).unwrap()];
            let atoms = group.build();
            assert_eq!(formula(&atoms), $alone);
            assert_eq!(atoms[0].z, group.attach_element());
            apart(&atoms);
            let g = Graph::perceive(&atoms);
            let rings = usize::from($group == "ph");
            assert_eq!(g.bonds.len() + 1, atoms.len() + rings, "connected, without stray bonds");

            let mut app = single(6);
            ok(&mut app, "fillh all");
            ok(&mut app, "goto 2");
            ok(&mut app, &format!("replace {}", $group));
            assert_eq!(formula(&app.frame().atoms), $on_methane);
            apart(&app.frame().atoms);
            ok(&mut app, "fillh all");
            assert_eq!(formula(&app.frame().atoms), $on_methane, "a valence was left open");
        }
    )*};
}

group! {
    group_h: "h", "H", "CH4";
    group_f: "f", "F", "CH3F";
    group_cl: "cl", "Cl", "CH3Cl";
    group_br: "br", "Br", "CH3Br";
    group_i: "i", "I", "CH3I";
    group_methyl: "me", "CH3", "C2H6";
    group_ethyl: "et", "C2H5", "C3H8";
    group_isopropyl: "ipr", "C3H7", "C4H10";
    group_tertbutyl: "tbu", "C4H9", "C5H12";
    group_vinyl: "vinyl", "C2H3", "C3H6";
    group_ethynyl: "ethynyl", "C2H", "C3H4";
    group_phenyl: "ph", "C6H5", "C7H8";
    group_hydroxyl: "oh", "HO", "CH4O";
    group_methoxy: "ome", "CH3O", "C2H6O";
    group_amino: "nh2", "H2N", "CH5N";
    group_dimethylamino: "nme2", "C2H6N", "C3H9N";
    group_cyano: "cn", "CN", "C2H3N";
    group_nitro: "no2", "NO2", "CH3NO2";
    group_formyl: "cho", "CHO", "C2H4O";
    group_acetyl: "ac", "C2H3O", "C3H6O";
    group_carboxyl: "cooh", "CHO2", "C2H4O2";
    group_methoxycarbonyl: "coome", "C2H3O2", "C3H6O2";
    group_carbamoyl: "conh2", "CH2NO", "C2H5NO";
    group_trifluoromethyl: "cf3", "CF3", "C2H3F3";
    group_thiol: "sh", "HS", "CH4S";
    group_methylthio: "sme", "CH3S", "C2H6S";
    group_sulfonic: "so3h", "HO3S", "CH4O3S";
    group_trimethylsilyl: "sime3", "C3H9Si", "C4H12Si";
}

/// The linker alone, then in the C-C bond of ethane.
macro_rules! linker {
    ($($name:ident: $linker:expr, $alone:expr, $in_ethane:expr;)*) => {$(
        #[test]
        fn $name() {
            let linker = find_linker($linker).unwrap();
            let (atoms, exit, out) = linker.build();
            assert_eq!(formula(&atoms), $alone);
            assert_eq!(atoms[0].z, linker.attach_element());
            assert!(exit < atoms.len());
            assert!((out.norm() - 1.0).abs() < 1e-9);
            apart(&atoms);

            let mut app = single(6);
            ok(&mut app, "fillh all");
            ok(&mut app, "goto 2");
            ok(&mut app, "replace me");
            let c: Vec<String> = (0..app.natoms())
                .filter(|&i| app.frame().atoms[i].z == 6)
                .map(|i| (i + 1).to_string())
                .collect();
            ok(&mut app, &format!("sel {}", c.join(" ")));
            ok(&mut app, &format!("insert {}", $linker));
            assert_eq!(formula(&app.frame().atoms), $in_ethane);
            apart(&app.frame().atoms);
        }
    )*};
}

linker! {
    linker_methylene: "ch2", "CH2", "C3H8";
    linker_ethylene: "ch2ch2", "C2H4", "C4H10";
    linker_propylene: "propylene", "C3H6", "C5H12";
    linker_ether: "o", "O", "C2H6O";
    linker_thioether: "s", "S", "C2H6S";
    linker_imino: "nh", "HN", "C2H7N";
    linker_methylimino: "nme", "CH3N", "C3H9N";
    linker_carbonyl: "co", "CO", "C3H6O";
    linker_ester: "coo", "CO2", "C3H6O2";
    linker_amide: "conh", "CHNO", "C3H7NO";
    linker_sulfonyl: "so2", "O2S", "C2H6O2S";
    linker_dimethylsilylene: "sime2", "C2H6Si", "C4H12Si";
    linker_vinylene: "vinylene", "C2H2", "C4H8";
    linker_z_vinylene: "zvinylene", "C2H2", "C4H8";
    linker_ethynylene: "ethynylene", "C2", "C4H6";
    linker_azo: "azo", "N2", "C2H6N2";
    linker_para_phenylene: "phenylene", "C6H4", "C8H10";
    linker_meta_phenylene: "mphenylene", "C6H4", "C8H10";
    linker_ortho_phenylene: "ophenylene", "C6H4", "C8H10";
}

#[test]
fn every_group_and_linker_is_covered_here() {
    assert_eq!(GROUPS.len(), 28);
    assert_eq!(LINKERS.len(), 19);
    assert_eq!(LIGANDS.len(), 22);
}

/// One ligand on a ruthenium atom: what is added, and how many atoms of it
/// are bonded to the metal.
macro_rules! one_ligand {
    ($($name:ident: $ligand:expr, $product:expr, $donor:expr, $teeth:expr;)*) => {$(
        #[test]
        fn $name() {
            assert_eq!(ligand::parse($ligand).unwrap().denticity(), $teeth);
            assert_eq!(ligand::parse(&$ligand.to_ascii_uppercase()), ligand::parse($ligand));
            let mut app = single(44);
            ok(&mut app, &format!("ligand {}", $ligand));
            let f = app.frame();
            assert_eq!(formula(&f.atoms), $product);
            apart(&f.atoms);
            let bonded: Vec<u8> = app.graph.neighbors(0).map(|i| f.atoms[i].z).collect();
            assert_eq!(bonded, vec![$donor; $teeth]);
        }
    )*};
}

one_ligand! {
    ligand_ammine: "nh3", "H3NRu", 7, 1;
    ligand_aqua: "h2o", "H2ORu", 8, 1;
    ligand_carbonyl: "co", "CORu", 6, 1;
    ligand_cyanide: "cn", "CNRu", 6, 1;
    ligand_fluoride: "f", "FRu", 9, 1;
    ligand_chloride: "cl", "ClRu", 17, 1;
    ligand_bromide: "br", "BrRu", 35, 1;
    ligand_iodide: "i", "IRu", 53, 1;
    ligand_hydride: "h", "HRu", 1, 1;
    ligand_hydroxide: "oh", "HORu", 8, 1;
    ligand_methoxide: "ome", "CH3ORu", 8, 1;
    ligand_methyl: "me", "CH3Ru", 6, 1;
    ligand_phenyl: "ph", "C6H5Ru", 6, 1;
    ligand_pyridine: "py", "C5H5NRu", 7, 1;
    ligand_acetonitrile: "mecn", "C2H3NRu", 7, 1;
    ligand_nitrosyl: "no", "NORu", 7, 1;
    ligand_dinitrogen: "n2", "N2Ru", 7, 1;
    ligand_trimethylphosphine: "pme3", "C3H9PRu", 15, 1;
    ligand_triphenylphosphine: "pph3", "C18H15PRu", 15, 1;
    ligand_ethylenediamine: "en", "C2H8N2Ru", 7, 2;
    ligand_bipyridine: "bpy", "C10H8N2Ru", 7, 2;
    ligand_acetylacetonate: "acac", "C5H7O2Ru", 8, 2;
    ligand_oxalate: "ox", "C2O4Ru", 8, 2;
}

/// The angles between all pairs of sites, sorted.
macro_rules! polyhedron {
    ($($name:ident: $shape:expr => $angles:expr;)*) => {$(
        #[test]
        fn $name() {
            let sites = ligand::sites($shape).unwrap();
            let mut got = Vec::new();
            for (i, a) in sites.iter().enumerate() {
                assert!((a.norm() - 1.0).abs() < 1e-9);
                for b in &sites[i + 1..] {
                    got.push(angle_deg(*a, Vec3::default(), *b).round() as u32);
                }
            }
            got.sort_unstable();
            let want: Vec<u32> = $angles.iter().flat_map(|&(deg, times)| vec![deg; times]).collect();
            assert_eq!(got, want);
        }
    )*};
}

polyhedron! {
    shape_linear: "linear" => [(180, 1)];
    shape_trigonal: "trigonal" => [(120, 3)];
    shape_tetrahedral: "tetrahedral" => [(109, 6)];
    shape_square: "square" => [(90, 4), (180, 2)];
    shape_bipyramid: "tbp" => [(90, 6), (120, 3), (180, 1)];
    shape_octahedral: "octahedral" => [(90, 12), (180, 3)];
}

/// The geometry chosen for `n` chlorides on a metal.
macro_rules! default_shape {
    ($($name:ident: $metal:expr, $n:expr => $angles:expr;)*) => {$(
        #[test]
        fn $name() {
            let mut app = single($metal);
            ok(&mut app, &format!("ligand {}", vec!["cl"; $n].join(" ")));
            let mut got: Vec<u32> = angles(app.frame()).iter().map(|a| a.round() as u32).collect();
            got.sort_unstable();
            let want: Vec<u32> = $angles.iter().flat_map(|&(deg, times)| vec![deg; times]).collect();
            assert_eq!(got, want);
        }
    )*};
}

default_shape! {
    two_ligands_are_linear: 47, 2 => [(180, 1)];
    three_ligands_are_trigonal: 29, 3 => [(120, 3)];
    four_on_zinc_are_tetrahedral: 30, 4 => [(109, 6)];
    four_on_iron_are_tetrahedral: 26, 4 => [(109, 6)];
    four_on_platinum_are_square: 78, 4 => [(90, 4), (180, 2)];
    four_on_palladium_are_square: 46, 4 => [(90, 4), (180, 2)];
    four_on_nickel_are_square: 28, 4 => [(90, 4), (180, 2)];
    five_are_a_bipyramid: 26, 5 => [(90, 6), (120, 3), (180, 1)];
    six_are_an_octahedron: 27, 6 => [(90, 12), (180, 3)];
}

#[test]
fn unknown_shapes_and_ligands() {
    for name in ["", "cube", "Octahedral", "square "] {
        assert!(ligand::sites(name).is_none(), "{name:?}");
    }
    for name in ["", "cl2", "water", "oxx"] {
        assert!(ligand::parse(name).is_none(), "{name:?}");
    }
    for name in ligand::GEOMETRIES {
        assert!(ligand::sites(name).is_some(), "{name}");
    }
}

#[test]
fn three_chelates_fill_an_octahedron_without_clashes() {
    for name in ["en", "bpy", "acac", "ox"] {
        let mut app = single(27);
        ok(&mut app, &format!("ligand {name} {name} {name}"));
        assert_eq!(app.graph.degree(0), 6, "{name}");
        apart(&app.frame().atoms);
    }
}

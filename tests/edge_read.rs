#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The byte-string table is clearer with every row written the same way.
#![allow(clippy::unnecessary_to_owned, clippy::useless_vec)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Edge cases of reading, one test each.

use std::path::Path;

use tuimoledit::io::{self, Format};
use tuimoledit::mol::Frame;

/// The number of atoms of every frame.
macro_rules! counts {
    ($($name:ident: $file:expr, $text:expr => $atoms:expr;)*) => {$(
        #[test]
        fn $name() {
            let frames = io::read($text, $file).unwrap();
            let got: Vec<usize> = frames.iter().map(|f| f.atoms.len()).collect();
            assert_eq!(got, $atoms.to_vec());
        }
    )*};
}

/// Reading fails with a message containing the given words.
macro_rules! rejects {
    ($($name:ident: $file:expr, $text:expr => $words:expr;)*) => {$(
        #[test]
        fn $name() {
            let error = io::read($text, $file).unwrap_err();
            assert!(error.contains($words), "{error}");
        }
    )*};
}

macro_rules! check {
    ($($name:ident: $file:expr, $text:expr, $frames:ident => $body:expr;)*) => {$(
        #[test]
        fn $name() {
            let $frames: Vec<Frame> = io::read($text, $file).unwrap();
            $body
        }
    )*};
}

fn z(f: &Frame) -> Vec<u8> {
    f.atoms.iter().map(|a| a.z).collect()
}

fn near(f: &Frame, i: usize, want: [f64; 3]) {
    let p = f.atoms[i].pos;
    let off = (p.x - want[0])
        .abs()
        .max((p.y - want[1]).abs())
        .max((p.z - want[2]).abs());
    assert!(off < 1e-3, "atom {i} at {p:?}, not {want:?}");
}

// ----- xyz -----

counts! {
    xyz_one_atom: "a.xyz", "1\n\nH 0 0 0\n" => [1];
    xyz_no_final_newline: "a.xyz", "1\n\nH 0 0 0" => [1];
    xyz_count_zero: "a.xyz", "0\n\n" => [0];
    xyz_count_zero_and_nothing_else: "a.xyz", "0" => [0];
    xyz_count_zero_then_frame: "a.xyz", "0\n\n1\n\nH 0 0 0\n" => [0, 1];
    xyz_leading_blank_lines: "a.xyz", "\n\n1\n\nH 0 0 0\n" => [1];
    xyz_trailing_blank_lines: "a.xyz", "1\n\nH 0 0 0\n\n\n  \n" => [1];
    xyz_two_frames: "a.xyz", "1\n\nH 0 0 0\n2\n\nH 0 0 0\nH 1 0 0\n" => [1, 2];
    xyz_blank_between_frames: "a.xyz", "1\n\nH 0 0 0\n\n1\n\nH 0 0 0\n" => [1, 1];
    xyz_spaces_around_count: "a.xyz", "  1  \n\nH 0 0 0\n" => [1];
    xyz_tabs: "a.xyz", "1\n\nH\t0\t0\t0\n" => [1];
    xyz_crlf: "a.xyz", "1\r\n\r\nH 0 0 0\r\n" => [1];
    xyz_extra_columns: "a.xyz", "1\n\nH 0 0 0 0.1 0.2 0.3 extra\n" => [1];
    xyz_headerless: "a.xyz", "H 0 0 0\nH 0 0 1\n" => [2];
    xyz_headerless_blank_lines: "a.xyz", "H 0 0 0\n\nH 0 0 1\n" => [2];
    xyz_count_shorter_than_file_is_next_frame: "a.xyz", "1\n\nH 0 0 0\n1\n\nH 0 0 1\n" => [1, 1];
}

rejects! {
    xyz_empty_file: "a.xyz", "" => "no atoms";
    xyz_blank_file: "a.xyz", "  \n \n" => "no atoms";
    xyz_count_too_large: "a.xyz", "3\n\nH 0 0 0\n" => "ends early";
    xyz_count_huge: "a.xyz", "99999999999\n\nH 0 0 0\n" => "ends early";
    xyz_count_without_body: "a.xyz", "2" => "ends early";
    xyz_count_overflowing_usize: "a.xyz", "999999999999999999999999\n\nH 0 0 0\n" => "expected";
    xyz_negative_count: "a.xyz", "-1\n\nH 0 0 0\n" => "expected";
    xyz_fractional_count: "a.xyz", "1.5\n\nH 0 0 0\n" => "expected";
    xyz_garbage_after_frame: "a.xyz", "1\n\nH 0 0 0\nhello\n" => "atom count";
    xyz_missing_coordinate: "a.xyz", "1\n\nH 0 0\n" => "expected";
    xyz_word_coordinate: "a.xyz", "1\n\nH a 0 0\n" => "not a number";
    xyz_nan_coordinate: "a.xyz", "1\n\nH nan 0 0\n" => "out of range";
    xyz_inf_coordinate: "a.xyz", "1\n\nH 0 inf 0\n" => "out of range";
    xyz_enormous_coordinate: "a.xyz", "1\n\nH 0 0 1e400\n" => "out of range";
    xyz_coordinate_beyond_limit: "a.xyz", "1\n\nH 1e7 0 0\n" => "out of range";
    xyz_unknown_element: "a.xyz", "1\n\nQq 0 0 0\n" => "unknown element";
    xyz_atomic_number_too_large: "a.xyz", "1\n\n119 0 0 0\n" => "unknown element";
    xyz_error_names_the_line: "a.xyz", "2\n\nH 0 0 0\nH x 0 0\n" => "line 4";
}

check! {
    xyz_lower_case_element: "a.xyz", "1\n\ncl 0 0 0\n", f => assert_eq!(z(&f[0]), [17]);
    xyz_upper_case_element: "a.xyz", "1\n\nCL 0 0 0\n", f => assert_eq!(z(&f[0]), [17]);
    xyz_atomic_number: "a.xyz", "1\n\n26 0 0 0\n", f => assert_eq!(z(&f[0]), [26]);
    xyz_numbered_label: "a.xyz", "1\n\nC12 0 0 0\n", f => assert_eq!(z(&f[0]), [6]);
    xyz_deuterium_is_hydrogen: "a.xyz", "2\n\nD 0 0 0\nT 1 0 0\n", f => assert_eq!(z(&f[0]), [1, 1]);
    xyz_dummy_atom: "a.xyz", "2\n\nX 0 0 0\n0 1 0 0\n", f => assert_eq!(z(&f[0]), [0, 0]);
    xyz_heaviest_element: "a.xyz", "1\n\nOg 0 0 0\n", f => assert_eq!(z(&f[0]), [118]);
    xyz_fortran_exponent: "a.xyz", "1\n\nH 1.5D+01 -2.0d-1 0\n", f => near(&f[0], 0, [15.0, -0.2, 0.0]);
    xyz_plus_signs: "a.xyz", "1\n\nH +1 +2.5 -3\n", f => near(&f[0], 0, [1.0, 2.5, -3.0]);
    xyz_large_but_allowed: "a.xyz", "1\n\nH 9999999 -9999999 0\n", f => near(&f[0], 0, [9999999.0, -9999999.0, 0.0]);
    xyz_comment_kept: "a.xyz", "1\n  my title  \nH 0 0 0\n", f => assert_eq!(f[0].comment, "my title");
    xyz_unicode_comment: "a.xyz", "1\n水 ✓\nH 0 0 0\n", f => assert_eq!(f[0].comment, "水 ✓");
    xyz_state_line: "a.xyz", "1\n1 1\nH 0 0 0\n", f => assert_eq!(f[0].state, Some((1, 1)));
    xyz_negative_charge: "a.xyz", "1\n-1 1\nH 0 0 0\n", f => assert_eq!(f[0].state, Some((-1, 1)));
    xyz_multiplicity_zero_is_no_state: "a.xyz", "1\n0 0\nH 0 0 0\n", f => assert_eq!(f[0].state, None);
    xyz_absurd_numbers_are_no_state: "a.xyz", "1\n5000000 7\nH 0 0 0\n", f => assert_eq!(f[0].state, None);
    xyz_three_numbers_are_no_state: "a.xyz", "1\n0 1 2\nH 0 0 0\n", f => assert_eq!(f[0].state, None);
    xyz_charge_words: "a.xyz", "1\ncharge=1 multiplicity=1\nH 0 0 0\n", f => assert_eq!(f[0].state, Some((1, 1)));
    xyz_charge_word_alone: "a.xyz", "1\ncharge=0\nH 0 0 0\n", f => assert_eq!(f[0].state, Some((0, 2)));
    xyz_mult_word: "a.xyz", "1\nmult=2\nH 0 0 0\n", f => assert_eq!(f[0].state, Some((0, 2)));
    xyz_bad_charge_word: "a.xyz", "1\ncharge=abc\nH 0 0 0\n", f => assert_eq!(f[0].state, None);
    xyz_lattice: "a.xyz", "1\nLattice=\"5 0 0 0 6 0 0 0 7\"\nH 0 0 0\n", f => {
        assert_eq!(f[0].cell.unwrap()[2].z, 7.0);
        assert_eq!(f[0].pbc, [true; 3]);
    };
    xyz_lattice_key_case: "a.xyz", "1\nlattice=\"5 0 0 0 5 0 0 0 5\"\nH 0 0 0\n", f => assert!(f[0].cell.is_some());
    xyz_pbc_partial: "a.xyz", "1\nLattice=\"5 0 0 0 5 0 0 0 5\" pbc=\"T T F\"\nH 0 0 0\n", f => assert_eq!(f[0].pbc, [true, true, false]);
    xyz_pbc_words: "a.xyz", "1\nLattice=\"5 0 0 0 5 0 0 0 5\" pbc=\"true 1 false\"\nH 0 0 0\n", f => assert_eq!(f[0].pbc, [true, true, false]);
    xyz_pbc_without_lattice: "a.xyz", "1\npbc=\"T T T\"\nH 0 0 0\n", f => assert_eq!(f[0].pbc, [false; 3]);
    xyz_flat_lattice_is_not_periodic: "a.xyz", "1\nLattice=\"5 0 0 5 0 0 0 0 5\"\nH 0 0 0\n", f => assert!(f[0].lattice().is_none());
    xyz_thin_lattice_is_not_periodic: "a.xyz", "1\nLattice=\"0.5 0 0 0 5 0 0 0 5\"\nH 0 0 0\n", f => assert!(f[0].lattice().is_none());
    xyz_cell_per_frame: "a.xyz", "1\nLattice=\"5 0 0 0 5 0 0 0 5\"\nH 0 0 0\n1\n\nH 0 0 0\n", f => {
        assert!(f[0].cell.is_some() && f[1].cell.is_none());
    };
    xyz_properties_atomic_numbers: "a.xyz", "1\nProperties=Z:I:1:pos:R:3\n8 1 2 3\n", f => assert_eq!(z(&f[0]), [8]);
    xyz_properties_leading_id: "a.xyz", "1\nProperties=id:I:1:species:S:1:pos:R:3\n7 N 1 2 3\n", f => {
        assert_eq!(z(&f[0]), [7]);
        near(&f[0], 0, [1.0, 2.0, 3.0]);
    };
    xyz_properties_pos_first: "a.xyz", "1\nProperties=pos:R:3:species:S:1\n1 2 3 O\n", f => near(&f[0], 0, [1.0, 2.0, 3.0]);
}

rejects! {
    xyz_lattice_eight_numbers: "a.xyz", "1\nLattice=\"1 0 0 0 1 0 0 0\"\nH 0 0 0\n" => "nine";
    xyz_lattice_word: "a.xyz", "1\nLattice=\"a b c d e f g h i\"\nH 0 0 0\n" => "not a number";
    xyz_properties_without_pos: "a.xyz", "1\nProperties=species:S:1\nH 0 0 0\n" => "columns";
    xyz_properties_incomplete: "a.xyz", "1\nProperties=species:S\nH 0 0 0\n" => "columns";
    xyz_properties_zero_width: "a.xyz", "1\nProperties=species:S:0:pos:R:3\nH 0 0 0\n" => "columns";
    xyz_properties_huge_width: "a.xyz", "1\nProperties=a:R:99999999:species:S:1:pos:R:3\nH 0 0 0\n" => "columns";
    xyz_properties_line_too_short: "a.xyz", "1\nProperties=species:S:1:v:R:3:pos:R:3\nH 0 0 0\n" => "expected";
}

// ----- text encodings -----

fn utf16(text: &str, little: bool) -> Vec<u8> {
    let mut out = if little {
        vec![0xff, 0xfe]
    } else {
        vec![0xfe, 0xff]
    };
    for u in text.encode_utf16() {
        out.extend(if little {
            u.to_le_bytes()
        } else {
            u.to_be_bytes()
        });
    }
    out
}

macro_rules! decodes {
    ($($name:ident: $bytes:expr => $want:expr;)*) => {$(
        #[test]
        fn $name() {
            let want: Result<&str, &str> = $want;
            match (io::decode(&$bytes), want) {
                (Ok(got), Ok(want)) => assert_eq!(got, want),
                (Err(got), Err(want)) => assert!(got.contains(want), "{got}"),
                (got, want) => panic!("{got:?} instead of {want:?}"),
            }
        }
    )*};
}

decodes! {
    decode_plain: b"abc".to_vec() => Ok("abc");
    decode_utf8_bom: b"\xef\xbb\xbfabc".to_vec() => Ok("abc");
    decode_utf16_le: utf16("H 水", true) => Ok("H 水");
    decode_utf16_be: utf16("H 水", false) => Ok("H 水");
    decode_utf16_surrogates: utf16("𝔥", true) => Ok("𝔥");
    decode_utf16_odd_length: vec![0xff, 0xfe, 65] => Err("UTF-16");
    decode_utf16_lone_surrogate: vec![0xff, 0xfe, 0, 0xd8] => Err("UTF-16");
    decode_binary: vec![1, 0, 2, 3] => Err("binary");
    decode_binary_after_bom: vec![0xef, 0xbb, 0xbf, 0] => Err("binary");
    decode_invalid_utf8_is_replaced: vec![b'a', 0xff, b'b'] => Ok("a\u{fffd}b");
    decode_classic_mac_lines: b"1\r\rH 0 0 0\r".to_vec() => Ok("1\n\nH 0 0 0\n");
    decode_empty: Vec::new() => Ok("");
}

// ----- mol and sdf -----

const MOL: &str = "water\n\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 O   0  0\n    0.9600    0.0000    0.0000 H   0  0\n   -0.2400    0.9300    0.0000 H   0  0\n  1  2  1  0\n  1  3  1  0\nM  END\n";

fn mol(counts: &str, atoms: &str, rest: &str) -> String {
    format!("t\n\n\n{counts}\n{atoms}{rest}M  END\n")
}

fn one(symbol: &str) -> String {
    format!("    0.0000    0.0000    0.0000 {symbol:<3} 0  0\n")
}

const ONE: &str = "  1  0  0  0  0  0  0  0  0  0999 V2000";

fn v3000(atoms: &str, n: usize) -> String {
    format!("t\n\n\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS {n} 0 0 0 0\nM  V30 BEGIN ATOM\n{atoms}M  V30 END ATOM\nM  V30 END CTAB\nM  END\n")
}

counts! {
    mol_water: "a.mol", MOL => [3];
    mol_by_content: "-", MOL => [3];
    sdf_two_records: "a.sdf", &format!("{MOL}$$$$\n{MOL}$$$$\n") => [3, 3];
    sdf_data_fields_ignored: "a.sdf", &format!("{MOL}> <name>\nwater\n\n$$$$\n") => [3];
    sdf_trailing_blank_record: "a.sdf", &format!("{MOL}$$$$\n\n\n") => [3];
}

rejects! {
    mol_truncated_header: "a.mol", "t\n\n" => "truncated";
    mol_truncated_atoms: "a.mol", "t\n\n\n  5  0  0  0  0  0  0  0  0  0999 V2000\n" => "truncated";
    mol_bad_counts: "a.mol", "t\n\n\nxx\n" => "counts";
    mol_bad_atom_line: "a.mol", &mol(ONE, "rubbish\n", "") => "atom line";
    mol_v3000_truncated: "a.mol", &v3000("M  V30 1 C 0 0 0 0\n", 2) => "truncated";
    mol_v3000_bad_atom_line: "a.mol", &v3000("M  V30 1 C 0 0\n", 1) => "V3000";
    mol_only_separators: "a.sdf", "$$$$\n$$$$\n" => "no atoms";
}

check! {
    mol_title: "a.mol", MOL, f => assert_eq!(f[0].comment, "water");
    mol_neutral_state: "a.mol", MOL, f => assert_eq!(f[0].state, Some((0, 1)));
    mol_charge_list: "a.mol", &mol(ONE, &one("N"), "M  CHG  1   1   1\n"), f => assert_eq!(f[0].state, Some((1, 1)));
    mol_two_charges: "a.mol", &mol("  2  0  0  0  0  0  0  0  0  0999 V2000", &(one("Na") + &one("Cl")), "M  CHG  2   1   1   2  -1\n"), f => assert_eq!(f[0].state, Some((0, 1)));
    mol_old_charge_code: "a.mol", &mol(ONE, "    0.0000    0.0000    0.0000 N   0  3\n", ""), f => assert_eq!(f[0].state, Some((1, 1)));
    mol_old_negative_code: "a.mol", &mol(ONE, "    0.0000    0.0000    0.0000 O   0  5\n", ""), f => assert_eq!(f[0].state.unwrap().0, -1);
    mol_charge_lines_replace_codes: "a.mol", &mol(ONE, "    0.0000    0.0000    0.0000 N   0  3\n", "M  CHG  1   1  -1\n"), f => assert_eq!(f[0].state.unwrap().0, -1);
    mol_radical: "a.mol", &mol(ONE, &one("H"), "M  RAD  1   1   2\n"), f => assert_eq!(f[0].state, Some((0, 2)));
    mol_triplet: "a.mol", &mol(ONE, &one("O"), "M  RAD  1   1   3\n"), f => assert_eq!(f[0].state, Some((0, 3)));
    mol_query_atom_is_dummy: "a.mol", &mol(ONE, &one("*"), ""), f => assert_eq!(z(&f[0]), [0]);
    mol_deuterium: "a.mol", &mol(ONE, &one("D"), ""), f => assert_eq!(z(&f[0]), [1]);
    mol_touching_columns: "a.mol", &mol(ONE, "-1000.0000-2000.0000-3000.0000 C   0  0\n", ""), f => near(&f[0], 0, [-1000.0, -2000.0, -3000.0]);
    mol_v3000_atoms: "a.mol", &v3000("M  V30 1 C 1 2 3 0\nM  V30 2 O 2 2 3 0\n", 2), f => {
        assert_eq!(z(&f[0]), [6, 8]);
        near(&f[0], 0, [1.0, 2.0, 3.0]);
    };
    mol_v3000_charge: "a.mol", &v3000("M  V30 1 N 0 0 0 0 CHG=1\n", 1), f => assert_eq!(f[0].state, Some((1, 1)));
    mol_v3000_radical: "a.mol", &v3000("M  V30 1 H 0 0 0 0 RAD=2\n", 1), f => assert_eq!(f[0].state, Some((0, 2)));
    mol_v3000_continued_line: "a.mol", &v3000("M  V30 1 C 1 -\nM  V30 2 3 0\n", 1), f => near(&f[0], 0, [1.0, 2.0, 3.0]);
}

// ----- mol2 -----

const MOL2: &str = "@<TRIPOS>MOLECULE\nwater\n3 2 0 0 0\nSMALL\nNO_CHARGES\n\n@<TRIPOS>ATOM\n1 O 0 0 0 O.3 1 A 0\n2 H1 0.96 0 0 H 1 A 0\n3 H2 -0.24 0.93 0 H 1 A 0\n@<TRIPOS>BOND\n1 1 2 1\n2 1 3 1\n";

counts! {
    mol2_water: "a.mol2", MOL2 => [3];
    mol2_by_content: "-", MOL2 => [3];
    mol2_two_molecules: "a.mol2", &format!("{MOL2}{MOL2}") => [3, 3];
    mol2_comment_lines: "a.mol2", &format!("# made by hand\n{}", MOL2.replace("@<TRIPOS>BOND", "# bonds\n@<TRIPOS>BOND")) => [3];
    mol2_comment_among_atoms: "a.mol2", &MOL2.replace("2 H1", "# x\n2 H1") => [3];
}

rejects! {
    mol2_no_atoms: "a.mol2", "@<TRIPOS>MOLECULE\nx\n0 0\n" => "no atoms";
    mol2_short_atom_line: "a.mol2", "@<TRIPOS>ATOM\n1 O 0 0 0\n" => "mol2 atom line";
    mol2_unknown_type: "a.mol2", "@<TRIPOS>ATOM\n1 Q 0 0 0 Qz\n" => "unknown element";
}

check! {
    mol2_sybyl_types: "a.mol2", "@<TRIPOS>ATOM\n1 a 0 0 0 C.ar\n2 b 1 0 0 N.pl3\n", f => assert_eq!(z(&f[0]), [6, 7]);
    mol2_dummy_and_lone_pair: "a.mol2", "@<TRIPOS>ATOM\n1 a 0 0 0 Du\n2 b 1 0 0 LP\n", f => assert_eq!(z(&f[0]), [0, 0]);
    mol2_name: "a.mol2", MOL2, f => assert_eq!(f[0].comment, "water");
    mol2_placeholder_name_dropped: "a.mol2", &MOL2.replace("water", "MOL"), f => assert_eq!(f[0].comment, "");
    mol2_state_comment: "a.mol2", &MOL2.replace("NO_CHARGES\n\n", "NO_CHARGES\n****\ncharge=1 multiplicity=2\n"), f => assert_eq!(f[0].state, Some((1, 2)));
}

// ----- pdb -----

fn pdb_atom(name: &str, alt: &str, x: f64, element: &str, charge: &str) -> String {
    format!("ATOM      1 {name:<4}{alt:1}ALA A   1    {x:8.3}{:8.3}{:8.3}  1.00  0.00          {element:>2}{charge}\n", 0.0, 0.0)
}

const CRYST: &str = "CRYST1   10.000   11.000   12.000  90.00  90.00  90.00 P 1           1\n";

counts! {
    pdb_one_atom: "a.pdb", &pdb_atom(" C", "", 0.0, "C", "") => [1];
    pdb_by_content: "-", &pdb_atom(" C", "", 0.0, "C", "") => [1];
    pdb_ent_extension: "a.ent", &pdb_atom(" C", "", 0.0, "C", "") => [1];
    pdb_hetatm: "a.pdb", &pdb_atom(" O", "", 0.0, "O", "").replace("ATOM  ", "HETATM") => [1];
    pdb_two_models: "a.pdb", &format!("MODEL        1\n{a}ENDMDL\nMODEL        2\n{a}ENDMDL\nEND\n", a = pdb_atom(" C", "", 0.0, "C", "")) => [1, 1];
    pdb_alternate_locations_count_once: "a.pdb", &(pdb_atom(" CA", "A", 0.0, "C", "") + &pdb_atom(" CA", "B", 0.5, "C", "")) => [1];
    pdb_only_alternate_b_is_kept: "a.pdb", &pdb_atom(" CA", "B", 0.5, "C", "") => [1];
    pdb_ter_and_conect_ignored: "a.pdb", &format!("{}TER\nCONECT    1    2\nMASTER\nEND\n", pdb_atom(" C", "", 0.0, "C", "")) => [1];
    pdb_line_cut_after_coordinates: "a.pdb", &(pdb_atom(" C", "", 0.0, "C", "")[..54].to_string() + "\n") => [1];
}

rejects! {
    pdb_no_atoms: "a.pdb", "HEADER x\nEND\n" => "no atoms";
    pdb_line_too_short: "a.pdb", "ATOM      1  C\n" => "line 1";
    pdb_bad_coordinate: "a.pdb", &pdb_atom(" C", "", 0.0, "C", "").replace("   0.000   0.000", "   x.000   0.000") => "not a number";
    pdb_bad_cell: "a.pdb", &format!("CRYST1   10.000   10.000   10.000   0.00  90.00  90.00\n{}", pdb_atom(" C", "", 0.0, "C", "")) => "cell";
    pdb_non_ascii_line: "a.pdb", "ATOM  水水水水水水水水水水水水水水水水水水水水\n" => "line 1";
}

check! {
    pdb_element_from_name: "a.pdb", &pdb_atom(" CA", "", 0.0, "", ""), f => assert_eq!(z(&f[0]), [6]);
    pdb_two_letter_name: "a.pdb", &pdb_atom("CA", "", 0.0, "", "").replace("ATOM  ", "HETATM").replace("ALA", " CA"), f => assert_eq!(z(&f[0]), [20]);
    pdb_iron_from_name: "a.pdb", &pdb_atom("FE", "", 0.0, "", ""), f => assert_eq!(z(&f[0]), [26]);
    pdb_hydrogen_with_digit: "a.pdb", &pdb_atom("1HB", "", 0.0, "", ""), f => assert_eq!(z(&f[0]), [1]);
    pdb_element_column_wins: "a.pdb", &pdb_atom(" CA", "", 0.0, "CA", ""), f => assert_eq!(z(&f[0]), [20]);
    pdb_positive_charge: "a.pdb", &pdb_atom("NA", "", 0.0, "NA", "1+"), f => assert_eq!(f[0].state, Some((1, 1)));
    pdb_negative_charge: "a.pdb", &pdb_atom("CL", "", 0.0, "CL", "1-"), f => assert_eq!(f[0].state, Some((-1, 1)));
    pdb_title: "a.pdb", &format!("TITLE     my protein\n{}", pdb_atom(" C", "", 0.0, "C", "")), f => assert_eq!(f[0].comment, "my protein");
    pdb_cell: "a.pdb", &format!("{CRYST}{}", pdb_atom(" C", "", 0.0, "C", "")), f => {
        assert_eq!(f[0].pbc, [true; 3]);
        assert!((f[0].cell.unwrap()[1].y - 11.0).abs() < 1e-9);
    };
    pdb_placeholder_cell_ignored: "a.pdb", &format!("CRYST1    1.000    1.000    1.000  90.00  90.00  90.00 P 1\n{}", pdb_atom(" C", "", 0.0, "C", "")), f => assert!(f[0].cell.is_none());
    pdb_remark_state: "a.pdb", &format!("REMARK   1 charge=1 multiplicity=2\n{}", pdb_atom(" C", "", 0.0, "C", "")), f => assert_eq!(f[0].state, Some((1, 2)));
}

// ----- cif -----

fn cif(cell: bool, extra: &str, sites: &str) -> String {
    let cell = if cell {
        "_cell_length_a 10\n_cell_length_b 10\n_cell_length_c 10\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n"
    } else {
        ""
    };
    format!("data_t\n{cell}{extra}loop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n{sites}")
}

fn ops(list: &str) -> String {
    format!("loop_\n_symmetry_equiv_pos_as_xyz\n{list}")
}

counts! {
    cif_one_site: "a.cif", &cif(true, "", "C1 0.1 0.2 0.3\n") => [1];
    cif_by_content: "-", &cif(true, "", "C1 0.1 0.2 0.3\n") => [1];
    cif_inversion_doubles: "a.cif", &cif(true, &ops("x,y,z\n-x,-y,-z\n"), "C1 0.1 0.2 0.3\n") => [2];
    cif_special_position_once: "a.cif", &cif(true, &ops("x,y,z\n-x,-y,-z\n"), "C1 0 0 0\n") => [1];
    cif_body_centring: "a.cif", &cif(true, &ops("'x, y, z'\n'x+1/2, y+1/2, z+1/2'\n"), "Na 0 0 0\n") => [2];
    cif_new_operation_tag: "a.cif", &cif(true, "loop_\n_space_group_symop_operation_xyz\nx,y,z\n1/2-x,1/2+y,-z\n", "C1 0.1 0.2 0.3\n") => [2];
    cif_dotted_names: "a.cif", &cif(true, "", "C1 0.1 0.2 0.3\n").replace("_atom_site_", "_atom_site.") => [1];
    cif_upper_case_names: "a.cif", &cif(true, "", "C1 0.1 0.2 0.3\n").replace("_atom_site_fract", "_ATOM_SITE_FRACT") => [1];
    cif_comments_and_text_block: "a.cif", &cif(true, "# note\n_publ_title\n;\nloop_ data_ 'quoted\n;\n", "C1 0.1 0.2 0.3 # here\n") => [1];
    cif_two_blocks: "a.cif", &(cif(true, "", "C1 0 0 0\n") + &cif(true, "", "O1 0 0 0\nO2 0.5 0 0\n")) => [1, 2];
    cif_block_without_atoms_skipped: "a.cif", &format!("data_global\n_x 1\n{}", cif(true, "", "C1 0 0 0\n")) => [1];
}

rejects! {
    cif_no_sites: "a.cif", "data_t\n_cell_length_a 1\n" => "no atoms";
    cif_fractional_without_cell: "a.cif", &cif(false, "", "C1 0 0 0\n") => "no cell";
    cif_incomplete_row: "a.cif", &cif(true, "", "C1 0 0\n") => "incomplete";
    cif_group_without_operations: "a.cif", &cif(true, "_symmetry_space_group_name_H-M 'F m -3 m'\n", "C1 0 0 0\n") => "symmetry";
    cif_number_without_operations: "a.cif", &cif(true, "_space_group_IT_number 225\n", "C1 0 0 0\n") => "symmetry";
    cif_bad_operation: "a.cif", &cif(true, &ops("x,y\n"), "C1 0 0 0\n") => "operation";
    cif_operation_with_junk: "a.cif", &cif(true, &ops("x,y,q\n"), "C1 0 0 0\n") => "operation";
    cif_bad_number: "a.cif", &cif(true, "", "C1 a 0 0\n") => "not a number";
    cif_unknown_element: "a.cif", &cif(true, "", "Qq 0 0 0\n") => "unknown element";
    cif_impossible_cell: "a.cif", &cif(true, "", "C1 0 0 0\n").replace("_cell_angle_alpha 90", "_cell_angle_alpha 180") => "impossible";
    cif_sites_without_names: "a.cif", "data_t\nloop_\n_atom_site_Cartn_x\n_atom_site_Cartn_y\n_atom_site_Cartn_z\n1 2 3\n" => "element names";
}

check! {
    cif_uncertainties: "a.cif", &cif(true, "", "C1 0.1000(3) 0.2(1) 0.3\n"), f => near(&f[0], 0, [1.0, 2.0, 3.0]);
    cif_labels_give_elements: "a.cif", &cif(true, "", "Cl1 0 0 0\nC12A 0.5 0 0\nFe2+ 0 0.5 0\nOW1 0 0 0.5\n"), f => assert_eq!(z(&f[0]), [17, 6, 26, 8]);
    cif_type_symbol_wins: "a.cif", "data_t\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_Cartn_x\n_atom_site_Cartn_y\n_atom_site_Cartn_z\nX9 O2- 1 2 3\n", f => {
        assert_eq!(z(&f[0]), [8]);
        near(&f[0], 0, [1.0, 2.0, 3.0]);
        assert!(f[0].cell.is_none());
    };
    cif_translated_images_are_wrapped: "a.cif", &cif(true, &ops("x,y,z\nx+1/2,y,z\n"), "C1 0.75 0 0\n"), f => near(&f[0], 1, [2.5, 0.0, 0.0]);
    cif_single_identity_keeps_positions: "a.cif", &cif(true, &ops("x,y,z\n"), "C1 1.25 -0.5 0\n"), f => near(&f[0], 0, [12.5, -5.0, 0.0]);
    cif_partial_periodicity: "a.cif", &cif(true, "_tuimoledit_pbc 'T T F'\n", "C1 0 0 0\n"), f => assert_eq!(f[0].pbc, [true, true, false]);
    cif_state_comment: "a.cif", &cif(true, "# charge=1 multiplicity=2\n", "C1 0 0 0\n"), f => assert_eq!(f[0].state, Some((1, 2)));
}

// ----- POSCAR -----

fn poscar(scale: &str, species: &str, counts: &str, mode: &str, atoms: &str) -> String {
    format!("title\n{scale}\n5 0 0\n0 5 0\n0 0 5\n{species}{counts}\n{mode}\n{atoms}")
}

counts! {
    poscar_direct: "POSCAR", &poscar("1.0", "H O\n", "2 1", "Direct", "0 0 0\n0.1 0 0\n0.5 0.5 0.5\n") => [3];
    poscar_contcar: "CONTCAR", &poscar("1.0", "H\n", "1", "Direct", "0 0 0\n") => [1];
    poscar_suffixed_name: "POSCAR_relaxed", &poscar("1.0", "H\n", "1", "Direct", "0 0 0\n") => [1];
    poscar_vasp_extension: "a.vasp", &poscar("1.0", "H\n", "1", "Direct", "0 0 0\n") => [1];
    poscar_by_content: "-", &poscar("1.0", "H\n", "1", "Direct", "0 0 0\n") => [1];
    poscar_velocities_ignored: "POSCAR", &poscar("1.0", "H\n", "1", "Direct", "0 0 0\n\n1 1 1\n") => [1];
    poscar_selective_dynamics: "POSCAR", &poscar("1.0", "H\n", "1", "Selective dynamics\nDirect", "0 0 0 T T F\n") => [1];
}

rejects! {
    poscar_too_short: "POSCAR", "x\n1\n" => "truncated";
    poscar_bad_vector: "POSCAR", "x\n1\n1 0\n0 1 0\n0 0 1\nH\n1\nD\n0 0 0\n" => "lattice vector";
    poscar_flat: "POSCAR", "x\n1\n1 0 0\n1 0 0\n0 0 1\nH\n1\nD\n0 0 0\n" => "flat";
    poscar_zero_scale: "POSCAR", &poscar("0", "H\n", "1", "Direct", "0 0 0\n") => "scaling";
    poscar_no_species: "POSCAR", &poscar("1", "", "1", "Direct", "0 0 0\n") => "element names";
    poscar_fewer_names_than_counts: "POSCAR", &poscar("1", "H\n", "1 1", "Direct", "0 0 0\n0 0 0\n") => "element names";
    poscar_missing_atoms: "POSCAR", &poscar("1", "H\n", "3", "Direct", "0 0 0\n") => "ends before";
    poscar_absurd_count: "POSCAR", &poscar("1", "H\n", "99999999999", "Direct", "0 0 0\n") => "too many";
    poscar_bad_position: "POSCAR", &poscar("1", "H\n", "1", "Direct", "a b c\n") => "bad position";
}

check! {
    poscar_positions_direct: "POSCAR", &poscar("1.0", "H\n", "1", "Direct", "0.2 0.4 0.6\n"), f => {
        near(&f[0], 0, [1.0, 2.0, 3.0]);
        assert_eq!(f[0].pbc, [true; 3]);
    };
    poscar_scale_factor: "POSCAR", &poscar("2.0", "H\n", "1", "Cartesian", "1 1 1\n"), f => {
        near(&f[0], 0, [2.0, 2.0, 2.0]);
        assert!((f[0].cell.unwrap()[0].x - 10.0).abs() < 1e-9);
    };
    poscar_negative_scale_is_volume: "POSCAR", &poscar("-1000", "H\n", "1", "Direct", "0 0 0\n"), f => assert!((f[0].cell.unwrap()[0].x - 10.0).abs() < 1e-9);
    poscar_three_scales: "POSCAR", &poscar("1 2 3", "H\n", "1", "Cart", "1 1 1\n"), f => near(&f[0], 0, [1.0, 2.0, 3.0]);
    poscar_cartesian_k: "POSCAR", &poscar("1", "H\n", "1", "kartesisch", "1 2 3\n"), f => near(&f[0], 0, [1.0, 2.0, 3.0]);
    poscar_potential_names: "POSCAR", &poscar("1", "Fe_pv O/abc\n", "1 1", "D", "0 0 0\n0.5 0 0\n"), f => assert_eq!(z(&f[0]), [26, 8]);
    poscar_repeated_species: "POSCAR", &poscar("1", "H O H\n", "1 1 1", "D", "0 0 0\n0.5 0 0\n0 0.5 0\n"), f => assert_eq!(z(&f[0]), [1, 8, 1]);
    poscar_vasp4_names_in_title: "POSCAR", "H O\n1\n5 0 0\n0 5 0\n0 0 5\n1 1\nD\n0 0 0\n0.5 0 0\n", f => assert_eq!(z(&f[0]), [1, 8]);
    poscar_state_in_title: "POSCAR", &poscar("1", "H\n", "1", "D", "0 0 0\n").replace("title", "ion charge=1 multiplicity=1"), f => assert_eq!(f[0].state, Some((1, 1)));
}

// ----- Gaussian and ORCA -----

fn gjf(head: &str, atoms: &str) -> String {
    format!("%chk=a.chk\n#p hf/sto-3g opt\n\n a title\n\n{head}\n{atoms}\n")
}

counts! {
    gjf_simple: "a.gjf", &gjf("0 1", "H 0 0 0\nH 0 0 0.74\n") => [2];
    gjf_com_extension: "a.com", &gjf("0 1", "H 0 0 0\n") => [1];
    gjf_by_content: "-", &gjf("0 1", "H 0 0 0\n") => [1];
    gjf_commas: "a.gjf", &gjf("0,1", "H,0,0,0\n") => [1];
    gjf_freeze_flags: "a.gjf", &gjf("0 1", "C -1 0 0 0\nC 0 1 0 0\n") => [2];
    gjf_route_over_two_lines: "a.gjf", "#p hf/sto-3g\n opt freq\n\nt\n\n0 1\nH 0 0 0\n\n" => [1];
    gjf_connectivity_after_atoms: "a.gjf", &(gjf("0 1", "H 0 0 0\n") + "1\n") => [1];
    orca_simple: "a.inp", "! HF\n* xyz 0 1\nH 0 0 0\n*\n" => [1];
    orca_tight_star: "a.inp", "*xyz 0 1\nH 0 0 0\n*\n" => [1];
    orca_wide_spacing: "a.inp", "*   XYZ   0   1\nH 0 0 0\n*\n" => [1];
    orca_comments: "a.inp", "# input\n! HF\n* xyz 0 1\n# first\nH 0 0 0 # here\n\nH 0 0 1\n*\n" => [2];
    orca_by_content: "-", "! HF\n* xyz 0 1\nH 0 0 0\n*\n" => [1];
    orca_ghost_and_fragment: "a.inp", "* xyz 0 1\nH: 0 0 0\nH(2) 0 0 1\n*\n" => [2];
    orca_unclosed_block: "a.inp", "* xyz 0 1\nH 0 0 0\n" => [1];
}

rejects! {
    gjf_no_route: "a.gjf", "title\n\n0 1\nH 0 0 0\n" => "route";
    gjf_no_geometry: "a.gjf", "#p hf\n\ntitle\n\n" => "charge";
    gjf_bad_charge: "a.gjf", &gjf("x 1", "H 0 0 0\n") => "charge";
    gjf_bad_multiplicity: "a.gjf", &gjf("0", "H 0 0 0\n") => "multiplicity";
    gjf_zero_multiplicity: "a.gjf", &gjf("0 0", "H 0 0 0\n") => "out of range";
    gjf_z_matrix: "a.gjf", &gjf("0 1", "C\nH 1 1.0\n") => "Cartesian";
    gjf_four_vectors: "a.gjf", &gjf("0 1", "H 0 0 0\nTv 5 0 0\nTv 0 5 0\nTv 0 0 5\nTv 1 1 1\n") => "three";
    orca_no_block: "a.inp", "! HF\n" => "block";
    orca_xyzfile: "a.inp", "* xyzfile 0 1 a.xyz\n" => "block";
    orca_bad_state: "a.inp", "* xyz 0\nH 0 0 0\n*\n" => "multiplicity";
    orca_short_line: "a.inp", "* xyz 0 1\nH 0 0\n*\n" => "expected";
}

check! {
    gjf_title_and_state: "a.gjf", &gjf("-1 2", "H 0 0 0\n"), f => {
        assert_eq!(f[0].comment, "a title");
        assert_eq!(f[0].state, Some((-1, 2)));
    };
    gjf_labelled_atoms: "a.gjf", &gjf("0 1", "C-CA--0.25 0 0 0\nFe(Iso=54) 2 0 0\n8 4 0 0\n"), f => assert_eq!(z(&f[0]), [6, 26, 8]);
    gjf_one_translation_vector: "a.gjf", &gjf("0 1", "C 0 0 0\nTv 2.5 0 0\n"), f => assert_eq!(f[0].pbc, [true, false, false]);
    gjf_three_translation_vectors: "a.gjf", &gjf("0 1", "C 0 0 0\nTv 5 0 0\nTv 0 5 0\nTv 0 0 5\n"), f => assert_eq!(f[0].pbc, [true; 3]);
}

// ----- names and contents -----

macro_rules! named {
    ($($name:ident: $path:expr => $format:expr;)*) => {$(
        #[test]
        fn $name() {
            assert_eq!(Format::from_path(Path::new($path)), $format);
        }
    )*};
}

named! {
    name_xyz: "a.xyz" => Some(Format::Xyz);
    name_extxyz: "a.extxyz" => Some(Format::Xyz);
    name_capitals: "A.XYZ" => Some(Format::Xyz);
    name_sd: "a.sd" => Some(Format::Sdf);
    name_mol: "a.mol" => Some(Format::Mol);
    name_mol2: "a.MOL2" => Some(Format::Mol2);
    name_cif: "dir.x/a.cif" => Some(Format::Cif);
    name_contcar_dot: "CONTCAR.final" => Some(Format::Poscar);
    name_poscar_lower: "poscar" => Some(Format::Poscar);
    name_poscar_as_extension: "Si.POSCAR" => Some(Format::Poscar);
    name_poscar_but_xyz: "poscar.xyz" => Some(Format::Xyz);
    name_poscars_word: "poscars" => None;
    name_com: "job.com" => Some(Format::Gjf);
    name_inp: "job.inp" => Some(Format::Orca);
    name_unknown: "a.gro" => None;
    name_none: "file" => None;
    name_empty: "" => None;
    name_directory_only: "/" => None;
}

macro_rules! detects {
    ($($name:ident: $text:expr => $format:expr;)*) => {$(
        #[test]
        fn $name() {
            assert_eq!(Format::detect($text), $format);
        }
    )*};
}

detects! {
    detect_xyz_with_hash_comment: "1\n# comment\nH 0 0 0\n" => Format::Xyz;
    detect_headerless_xyz: "H 0 0 0\n" => Format::Xyz;
    detect_empty: "" => Format::Xyz;
    detect_cif_needs_sites: "data_x\n_atom_site_label\n" => Format::Cif;
    detect_v3000: "t\n\n\n 0 0 V3000\n" => Format::Sdf;
    detect_sdf_titled_with_a_number: "2244\n  x\n\n  0  0  0  0  0  0  0  0  0  0999 V2000\n" => Format::Sdf;
    detect_xyz_mentioning_tripos: "1\n@<TRIPOS>\nH 0 0 0\n" => Format::Xyz;
}

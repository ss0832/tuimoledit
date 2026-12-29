#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! What the saved files say, line by line: comment lines, settings of
//! calculation inputs, bond orders, cells and states.

mod common;

use std::path::PathBuf;

use common::{app, scratch, ETHANE, PERIODIC, WATER};
use tuimoledit::app::App;
use tuimoledit::io::{self, Format};

const BENZENE: &str = "12\nbenzene\nC 1.40 0 0\nC 0.70 1.212 0\nC -0.70 1.212 0\nC -1.40 0 0\nC -0.70 -1.212 0\nC 0.70 -1.212 0\nH 2.48 0 0\nH 1.24 2.148 0\nH -1.24 2.148 0\nH -2.48 0 0\nH -1.24 -2.148 0\nH 1.24 -2.148 0\n";
const CO2: &str = "3\n\nC 0 0 0\nO 1.16 0 0\nO -1.16 0 0\n";
const GJF: &str = "%chk=job.chk\n%mem=2GB\n# b3lyp/6-31g* opt\n\nmy title\n\n0 1\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n\nO H 0\n6-31g*\n****\n\n";
const ORCA: &str = "! PBE0 def2-TZVP opt\n%pal nprocs 4 end\n* xyz 0 1\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n*\n%geom maxiter 50 end\n";

/// Run the commands, save under `name` and return the text and the message.
fn saved(tag: &str, mut a: App, commands: &[&str], name: &str) -> (String, String) {
    let dir = scratch(tag);
    for command in commands {
        a.command(command);
        assert!(!a.error, ":{command}: {}", a.message);
    }
    let file = dir.join(name);
    a.command(&format!("w {}", file.display()));
    assert!(!a.error, "{}", a.message);
    let text = std::fs::read_to_string(&file).unwrap();
    std::fs::remove_dir_all(dir).unwrap();
    (text, a.message.clone())
}

/// An app that has opened `text` from a file called `name`.
fn opened(tag: &str, name: &str, text: &str) -> (App, PathBuf) {
    let dir = scratch(tag);
    let file = dir.join(name);
    std::fs::write(&file, text).unwrap();
    let mut a = app("");
    a.command(&format!("open {}", file.display()));
    assert!(!a.error, "{}", a.message);
    (a, dir)
}

fn comment(text: &str) -> &str {
    text.lines().nth(1).unwrap()
}

/// Commands, the file name, and what the text must and must not say.
macro_rules! says {
    ($($name:ident: $start:expr, [$($c:expr),*] => $file:expr, [$($yes:expr),*], [$($no:expr),*];)*) => {$(
        #[test]
        fn $name() {
            let commands: &[&str] = &[$($c),*];
            let (text, _) = saved(stringify!($name), app($start), commands, $file);
            let yes: &[&str] = &[$($yes),*];
            for part in yes {
                assert!(text.contains(part), "{part:?} missing in {text}");
            }
            let no: &[&str] = &[$($no),*];
            for part in no {
                assert!(!text.contains(part), "{part:?} in {text}");
            }
        }
    )*};
}

says! {
    a_new_cell_goes_into_the_xyz_comment: WATER, ["cell 10"] => "a.xyz",
        ["Lattice=\"10 0 0 0 10 0 0 0 10\"", "water"], ["pbc="];
    a_removed_cell_leaves_the_xyz_comment: PERIODIC, ["cell off"] => "a.xyz",
        [], ["Lattice", "pbc"];
    partial_periodicity_is_written_beside_the_lattice: PERIODIC, ["pbc ab"] => "a.xyz",
        ["Lattice=", "pbc=\"T T F\""], [];
    periodicity_switched_off_is_written: PERIODIC, ["pbc off"] => "a.xyz",
        ["pbc=\"F F F\""], [];
    a_charged_periodic_xyz_names_charge_and_multiplicity: PERIODIC, ["charge 1"] => "a.xyz",
        ["Lattice=", "charge=1 multiplicity=2"], [];
    a_changed_charge_replaces_the_old_entry: PERIODIC, ["charge 2", "charge -2"] => "a.xyz",
        ["charge=-2"], ["charge=2 "];
    an_anion_has_a_state_line: WATER, ["charge -1"] => "a.xyz",
        ["\n-1 2\n"], [];
    a_neutral_triplet_has_a_state_line: WATER, ["mult 3"] => "a.xyz",
        ["\n0 3\n"], [];
    a_charge_taken_back_is_not_written: WATER, ["charge 2", "charge 0"] => "a.xyz",
        [], ["\n2 1\n", "charge="];
    atom_lines_have_ten_decimals: WATER, [] => "a.xyz",
        ["0.9600000000", "-0.2400000000"], [];
    a_molecule_pdb_has_no_cell_record: WATER, [] => "a.pdb",
        ["HETATM", "END"], ["CRYST1", "MODEL"];
    the_pdb_cell_record_has_lengths_and_angles: WATER, ["cell 5 6 7 80 90 100"] => "a.pdb",
        ["CRYST1    5.000    6.000    7.000  80.00  90.00 100.00 P 1"], [];
    a_pdb_title_is_the_comment: WATER, [] => "a.pdb",
        ["TITLE     water"], [];
    the_pdb_charge_is_a_remark: WATER, ["charge 1"] => "a.pdb",
        ["REMARK   1 charge=1 multiplicity=2"], [];
    pdb_element_symbols_are_capitals: "2\n\nNa 0 0 0\nCl 2.4 0 0\n", [] => "a.pdb",
        ["NA\n", "CL\n"], ["Na", "Cl"];
    a_small_mol_file_is_v2000: WATER, [] => "a.mol",
        ["\n  3  2  0  0  0  0  0  0  0  0999 V2000\n", "M  END"], ["V3000", "$$$$"];
    the_mol_title_is_the_comment: WATER, [] => "a.mol",
        ["water\n  tuimoledit"], [];
    an_aromatic_ring_is_written_as_alternating_bonds_in_mol: BENZENE, [] => "a.mol",
        ["\n  1  2  2  0\n", "\n  1  6  1  0\n", "\n  2  3  1  0\n"], ["  4  0\n"];
    an_amide_is_written_with_one_double_bond: "6\n\nC 0 0 0\nO 1.23 0 0\nN -0.67 1.16 0\nH -0.55 -0.95 0\nH -0.17 2.03 0\nH -1.68 1.16 0\n", [] => "a.mol",
        ["\n  1  2  2  0\n", "\n  1  3  1  0\n"], [];
    double_bonds_are_type_two_in_mol: CO2, [] => "a.mol",
        ["\n  1  2  2  0\n", "\n  1  3  2  0\n"], [];
    a_triple_bond_is_type_three_in_mol: "2\n\nN 0 0 0\nN 1.10 0 0\n", [] => "a.mol",
        ["\n  1  2  3  0\n"], [];
    the_mol_state_is_on_the_third_line: WATER, ["charge 1"] => "a.mol",
        ["3D\ncharge=1 multiplicity=2\n"], [];
    an_sdf_record_ends_with_dollars: WATER, [] => "a.sdf",
        ["M  END\n$$$$\n"], [];
    an_aromatic_ring_is_written_as_alternating_bonds_in_mol2: BENZENE, [] => "a.mol2",
        ["     1      1      2 2\n", "     5      1      6 1\n"], [" ar\n"];
    mol2_counts_atoms_and_bonds: BENZENE, [] => "a.mol2",
        ["\n12 12 0 0 0\n"], [];
    mol2_atoms_are_named_by_number: WATER, [] => "a.mol2",
        ["O1", "H2", "H3", "NO_CHARGES"], [];
    a_dummy_atom_is_du_in_mol2: "2\n\nC 0 0 0\nX 3 0 0\n", [] => "a.mol2",
        ["Du2", " Du\n"], [];
    a_cif_block_is_named_after_the_title: "1\nmy first crystal\nHe 0 0 0\n", [] => "a.cif",
        ["data_my_first_crystal\n"], [];
    an_untitled_cif_block_is_numbered: "1\n\nHe 0 0 0\n1\n\nNe 0 0 0\n", [] => "a.cif",
        ["data_structure_1\n", "data_structure_2\n"], [];
    a_molecule_cif_has_cartesian_sites: WATER, [] => "a.cif",
        ["_atom_site_Cartn_x"], ["_cell_length_a", "fract"];
    a_periodic_cif_has_fractions_and_p1: PERIODIC, [] => "a.cif",
        ["_cell_length_a 6.0000000000", "_atom_site_fract_x", "'P 1'"], ["Cartn", "_tuimoledit_pbc"];
    a_slab_cif_says_which_directions_repeat: PERIODIC, ["pbc ab"] => "a.cif",
        ["_tuimoledit_pbc 'T T F'"], [];
    a_poscar_has_fractional_coordinates: PERIODIC, [] => "POSCAR",
        ["\nDirect\n", "0.950000000000"], [];
    a_poscar_without_a_title_is_named_by_formula: "3\nLattice=\"9 0 0 0 9 0 0 0 9\"\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n", [] => "POSCAR",
        ["H2O\n1.0\n"], [];
    a_poscar_title_carries_the_charge: PERIODIC, ["charge 1"] => "POSCAR",
        ["charge=1 multiplicity=2\n1.0\n"], [];
    a_periodic_gaussian_input_lists_translation_vectors: PERIODIC, ["pbc ab"] => "a.gjf",
        ["\nTv     6.0000000000", "\nTv     0.0000000000     6.0000000000"],
        ["Tv     0.0000000000     0.0000000000     6.0000000000"];
    a_new_gaussian_input_has_a_route_and_state: WATER, [] => "a.gjf",
        ["# hf/3-21g\n\nwater\n\n0 1\nO "], [];
    a_new_gaussian_input_without_a_title_gets_one: "1\n\nHe 0 0 0\n", [] => "a.com",
        ["\n\ntuimoledit\n\n0 1\nHe"], [];
    a_new_orca_input_has_keywords_and_a_block: WATER, [] => "a.inp",
        ["! B3LYP def2-SVP\n* xyz 0 1\nO ", "\n*\n"], [];
    a_charged_orca_input_has_the_state: WATER, ["charge 1"] => "a.inp",
        ["* xyz 1 2\n"], [];
    an_unknown_extension_holds_xyz: WATER, [] => "a.dat",
        ["3\nwater\nO "], [];
}

#[test]
fn sulfur_is_written_with_six_bonds_at_most() {
    // Methanesulfonate: three equal S-O.
    let anion = "8\n\nS 0 0 0\nC 0 0 -1.78\nO 1.3765 0 0.4867\nO -0.6882 1.1921 0.4867\nO -0.6882 -1.1921 0.4867\nH 1.03 0 -2.14\nH -0.52 0.89 -2.14\nH -0.52 -0.89 -2.14\n";
    let (text, _) = saved("sulfonate", app(anion), &[], "a.mol");
    let doubles = ["  1  3  2  0\n", "  1  4  2  0\n", "  1  5  2  0\n"]
        .iter()
        .filter(|b| text.contains(*b))
        .count();
    assert_eq!(doubles, 2, "{text}");
}

#[test]
fn carbon_monoxide_is_written_with_a_triple_bond() {
    let (text, _) = saved("co", app("2\n\nC 0 0 0\nO 1.128 0 0\n"), &[], "a.mol");
    assert!(text.contains("\n  1  2  3  0\n"), "{text}");
}

#[test]
fn a_nitro_group_is_written_with_two_like_bonds() {
    let nitro = "7\n\nC 0 0 0\nN 1.49 0 0\nO 2.04 1.09 0\nO 2.04 -1.09 0\nH -0.36 1.03 0\nH -0.36 -0.51 0.89\nH -0.36 -0.51 -0.89\n";
    let (text, _) = saved("nitro", app(nitro), &[], "a.mol");
    assert!(
        text.contains("\n  2  3  2  0\n") && text.contains("\n  2  4  2  0\n"),
        "{text}"
    );
}

/// A save message that names what the format could not keep.
macro_rules! warns {
    ($($name:ident: $start:expr, $file:expr => $words:expr;)*) => {$(
        #[test]
        fn $name() {
            let (_, message) = saved(stringify!($name), app($start), &[], $file);
            assert!(message.contains($words), "{message}");
        }
    )*};
}

warns! {
    mol_says_the_cell_is_dropped: PERIODIC, "a.mol" => "cell not stored";
    mol_says_bonds_across_the_boundary_are_dropped: PERIODIC, "a.sdf" => "bonds across the boundary left out";
    orca_says_the_cell_is_dropped: PERIODIC, "a.inp" => "cell not stored";
    pdb_says_what_it_rounds: WATER, "a.pdb" => "3 decimals";
    a_new_gaussian_route_is_to_be_checked: WATER, "a.gjf" => "route set to hf/3-21g";
    new_orca_keywords_are_to_be_checked: WATER, "a.inp" => "keywords set to B3LYP def2-SVP";
    an_unknown_extension_is_said_to_be_xyz: WATER, "a.dat" => "(xyz format)";
    poscar_says_it_grouped_the_atoms: "3\nLattice=\"9 0 0 0 9 0 0 0 9\"\nH 0.96 0 0\nO 0 0 0\nH -0.24 0.93 0\n", "POSCAR" => "grouped by element";
}

#[test]
fn a_poscar_counts_each_element_once() {
    let text = "3\nLattice=\"9 0 0 0 9 0 0 0 9\"\nH 0.96 0 0\nO 0 0 0\nH -0.24 0.93 0\n";
    let (text, _) = saved("poscar-counts", app(text), &[], "CONTCAR");
    let lines: Vec<&str> = text.lines().map(str::trim).collect();
    assert_eq!(&lines[5..7], ["H O", "2 1"]);
}

#[test]
fn the_edited_mark_is_written_once() {
    let (first, _) = saved("mark-first", app(WATER), &["el N"], "a.xyz");
    assert_eq!(comment(&first), "water (edited with tuimoledit)");
    let again = App::new(io::read(&first, "a.xyz").unwrap(), None, "again");
    let (second, _) = saved("mark-second", again, &["el F"], "a.xyz");
    assert_eq!(comment(&second), "water (edited with tuimoledit)");
}

#[test]
fn a_trajectory_has_a_model_for_every_frame() {
    let (text, _) = saved(
        "models",
        app("1\na\nH 0 0 0\n1\nb\nH 0 0 1\n"),
        &[],
        "a.pdb",
    );
    assert_eq!(text.matches("MODEL ").count(), 2);
    assert_eq!(text.matches("ENDMDL").count(), 2);
    assert_eq!(text.matches("\nEND\n").count(), 1);
}

#[test]
fn an_edited_frame_alone_carries_the_mark() {
    let (text, _) = saved(
        "mark-frame",
        app("1\na\nH 0 0 0\n1\nb\nH 0 0 1\n"),
        &["frame 2", "el He"],
        "a.xyz",
    );
    let comments: Vec<&str> = text.lines().skip(1).step_by(3).collect();
    assert_eq!(comments, ["a", "b (edited with tuimoledit)"]);
}

#[test]
fn a_saved_state_line_is_read_back() {
    let (text, _) = saved("state-back", app(ETHANE), &["charge -3"], "a.xyz");
    let back = io::read(&text, "a.xyz").unwrap();
    assert_eq!(back[0].state, Some((-3, 2)));
}

/// Save from an opened input file to another of the same kind.
fn resaved(tag: &str, name: &str, text: &str, commands: &[&str], out: &str) -> (String, String) {
    let (a, dir) = opened(&format!("{tag}-in"), name, text);
    let result = saved(tag, a, commands, out);
    std::fs::remove_dir_all(dir).unwrap();
    result
}

#[test]
fn gaussian_link_zero_and_route_are_kept() {
    let (text, _) = resaved("gjf-head", "job.gjf", GJF, &["el S"], "out.com");
    assert!(
        text.starts_with("%chk=job.chk\n%mem=2GB\n# b3lyp/6-31g* opt\n\nmy title\n\n0 1\nS "),
        "{text}"
    );
}

#[test]
fn gaussian_sections_after_the_atoms_are_kept_in_place() {
    let (text, _) = resaved("gjf-tail", "job.gjf", GJF, &[], "out.gjf");
    assert!(text.ends_with("\n\nO H 0\n6-31g*\n****\n\n"), "{text:?}");
}

#[test]
fn an_edited_gaussian_input_asks_to_check_atom_numbers() {
    let (_, message) = resaved("gjf-check", "job.gjf", GJF, &["el S"], "out.gjf");
    assert!(message.contains("check atom numbers"), "{message}");
}

#[test]
fn an_unedited_gaussian_input_asks_nothing() {
    let (_, message) = resaved("gjf-quiet", "job.gjf", GJF, &[], "out.gjf");
    assert!(!message.contains("check atom numbers"), "{message}");
    assert!(!message.contains("route set"), "{message}");
}

#[test]
fn a_new_charge_goes_into_the_gaussian_state_line() {
    let (text, _) = resaved("gjf-charge", "job.gjf", GJF, &["charge 1"], "out.gjf");
    assert!(text.contains("my title\n\n1 2\nO "), "{text}");
}

#[test]
fn a_gaussian_route_does_not_go_into_an_orca_input() {
    let (text, _) = resaved("gjf-to-orca", "job.gjf", GJF, &[], "out.inp");
    assert!(text.starts_with("! B3LYP def2-SVP\n"), "{text}");
    assert!(!text.contains("6-31g"), "{text}");
}

#[test]
fn orca_keywords_and_blocks_are_kept_around_the_atoms() {
    let (text, _) = resaved("orca-keep", "job.inp", ORCA, &["el S"], "out.inp");
    assert!(
        text.starts_with("! PBE0 def2-TZVP opt\n%pal nprocs 4 end\n* xyz 0 1\nS "),
        "{text}"
    );
    assert!(text.ends_with("*\n%geom maxiter 50 end\n"), "{text}");
}

#[test]
fn orca_keywords_do_not_go_into_a_gaussian_input() {
    let (text, _) = resaved("orca-to-gjf", "job.inp", ORCA, &[], "out.gjf");
    assert!(text.starts_with("# hf/3-21g\n"), "{text}");
    assert!(!text.contains("PBE0"), "{text}");
}

#[test]
fn input_settings_end_with_the_file_they_came_from() {
    let (mut a, dir) = opened("template-gone", "job.gjf", GJF);
    let other = dir.join("w.xyz");
    std::fs::write(&other, WATER).unwrap();
    a.command(&format!("open {}", other.display()));
    let (text, _) = saved("template-gone-out", a, &[], "out.gjf");
    assert!(text.starts_with("# hf/3-21g\n"), "{text}");
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn a_bare_save_goes_beside_the_input() {
    let (mut a, dir) = opened(
        "beside",
        "mol.pdb",
        &io::write(Format::Pdb, &common::frames(WATER), None)
            .unwrap()
            .text,
    );
    a.command("el N");
    a.command("w");
    assert!(!a.error, "{}", a.message);
    let text = std::fs::read_to_string(dir.join("mol_edited.xyz")).unwrap();
    assert!(text.starts_with("3\n"), "{text}");
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn writing_elsewhere_does_not_move_the_bare_save() {
    let (mut a, dir) = opened("elsewhere", "mol.xyz", WATER);
    a.command(&format!("w {}", dir.join("copy.xyz").display()));
    a.command("el N");
    a.command("w");
    assert!(std::fs::read_to_string(dir.join("mol_edited.xyz"))
        .unwrap()
        .contains("\nN "));
    assert!(std::fs::read_to_string(dir.join("copy.xyz"))
        .unwrap()
        .contains("\nO "));
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn ctrl_s_saves() {
    let (mut a, dir) = opened("ctrl-s", "mol.xyz", WATER);
    a.command("el N");
    common::press(&mut a, "<C-s>");
    assert!(!a.dirty, "{}", a.message);
    assert!(dir.join("mol_edited.xyz").exists());
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn saving_an_empty_structure_is_refused_and_writes_nothing() {
    let dir = scratch("empty-save");
    let mut a = app("");
    let file = dir.join("a.xyz");
    a.command(&format!("w {}", file.display()));
    assert!(
        a.error && a.message.contains("nothing to save"),
        "{}",
        a.message
    );
    assert!(!file.exists());
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn a_file_name_with_two_blanks_is_kept_exactly() {
    let dir = scratch("blanks");
    let mut a = app(WATER);
    let file = dir.join("two  blanks.xyz");
    a.command(&format!("w {}", file.display()));
    assert!(!a.error, "{}", a.message);
    assert!(file.exists());
    std::fs::remove_dir_all(dir).unwrap();
}

#[cfg(unix)]
#[test]
fn saving_through_a_link_keeps_the_link() {
    let dir = scratch("link");
    let real = dir.join("real.xyz");
    let link = dir.join("link.xyz");
    std::fs::write(&real, "old").unwrap();
    std::os::unix::fs::symlink(&real, &link).unwrap();
    io::save(&link, "new").unwrap();
    assert!(link.is_symlink());
    assert_eq!(std::fs::read_to_string(&real).unwrap(), "new");
    std::fs::remove_dir_all(dir).unwrap();
}

#[cfg(unix)]
#[test]
fn saving_over_a_file_keeps_its_permissions() {
    use std::os::unix::fs::PermissionsExt;
    let dir = scratch("mode");
    let file = dir.join("a.xyz");
    std::fs::write(&file, "old").unwrap();
    std::fs::set_permissions(&file, std::fs::Permissions::from_mode(0o600)).unwrap();
    io::save(&file, "new").unwrap();
    let mode = std::fs::metadata(&file).unwrap().permissions().mode() & 0o777;
    assert_eq!(mode, 0o600);
    std::fs::remove_dir_all(dir).unwrap();
}

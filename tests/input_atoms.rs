#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! What a Gaussian input, ORCA input or POSCAR says beside an atom (freeze
//! flags, ONIOM layers, force-field types, ghost marks, selective dynamics)
//! stays with that atom through editing and saving. What cannot be kept is
//! said when saving.

mod common;

use common::{app, scratch};
use tuimoledit::app::App;
use tuimoledit::io::{self, Format, Template};

/// Constrained optimisation: the first carbon is frozen.
const FROZEN: &str =
    "# opt\n\nfrozen\n\n0 1\nC -1 0.0 0.0 0.0\nC 0 1.53 0.0 0.0\nH 0 -0.4 1.0 0.0\n\nB 1 2 F\n\n";
const ONIOM: &str = "# oniom(b3lyp/6-31g*:uff)\n\nqm mm\n\n0 1 0 1 0 1\nC-CT--0.1 0 0.0 0.0 0.0 H\nC-CT--0.1 -1 1.53 0.0 0.0 L H-HC-0.1 1\nH-HC-0.05 0 1.9 1.0 0.0 L\n\n";
const FOUR: &str = "# opt\n\nfour\n\n0 1\nC -1 0 0 0\nN 0 3 0 0\nO -1 6 0 0\nF 0 9 0 0\n\n";
/// A helium, two carbons; the second carbon's link atom is bonded to atom 2.
const LINKED: &str = "# oniom(hf:uff)\n\nlink\n\n0 1 0 1 0 1\nHe 0 9 9 9 H\nC 0 0.0 0.0 0.0 H\nC 0 1.53 0.0 0.0 L H 2\n\n";
const GHOST: &str = "! HF def2-SVP\n* xyz 0 1\nO 0 0 0\nH: 0.96 0 0 # ghost\n# a comment line\nH(1) -0.24 0.93 0 newGTO \"def2-TZVP\" end\n*\n";

/// An app that has opened `text` from a file called `name`.
fn opened(dir: &str, name: &str, text: &str) -> App {
    let path = scratch(dir).join(name);
    std::fs::write(&path, text).unwrap();
    let mut a = app("");
    a.command(&format!("open {}", path.display()));
    assert!(!a.error, "{}", a.message);
    a
}

/// The text `a` saves under `name`, and the notes of the message.
fn saved(a: &mut App, dir: &str, name: &str) -> (String, String) {
    let path = scratch(&format!("{dir}-out")).join(name);
    a.command(&format!("w {}", path.display()));
    assert!(!a.error, "{}", a.message);
    let notes = a.message.split_once("  [").map_or("", |m| m.1);
    (std::fs::read_to_string(path).unwrap(), notes.to_string())
}

/// The words of the atom lines of a saved input, coordinates left out.
fn beside(text: &str) -> Vec<String> {
    text.lines()
        .filter(|l| l.split_whitespace().any(|w| w.contains('.') && w.len() > 8))
        .filter(|l| !l.starts_with("Tv"))
        .map(|l| {
            l.split_whitespace()
                .filter(|w| !(w.len() > 8 && w.parse::<f64>().is_ok()))
                .collect::<Vec<_>>()
                .join(" ")
        })
        .collect()
}

#[test]
fn freeze_flags_are_kept() {
    let mut a = opened("flags", "a.gjf", FROZEN);
    let (text, said) = saved(&mut a, "flags", "b.gjf");
    assert_eq!(beside(&text), ["C -1", "C 0", "H 0"], "{text}");
    assert!(!said.contains("flag"), "{said}");
}

#[test]
fn freeze_flags_stay_when_an_atom_moves() {
    let mut a = opened("flags-moved", "a.gjf", FROZEN);
    a.command("dist 1 2 1.6");
    let (text, said) = saved(&mut a, "flags-moved", "b.gjf");
    assert_eq!(beside(&text), ["C -1", "C 0", "H 0"], "{text}");
    assert!(!said.contains("flag"), "{said}");
}

#[test]
fn the_position_written_is_the_new_one() {
    let mut a = opened("flags-position", "a.gjf", FROZEN);
    a.command("dist 1 2 1.6");
    let (text, _) = saved(&mut a, "flags-position", "b.gjf");
    let back = io::read(&text, "b.gjf").unwrap();
    assert!((back[0].atoms[1].pos - back[0].atoms[0].pos).norm() - 1.6 < 1e-8);
    assert_eq!(back[0].atoms, a.frame().atoms);
}

#[test]
fn a_freeze_flag_belongs_to_the_place_not_the_element() {
    let mut a = opened("flags-element", "a.gjf", FROZEN);
    a.command("element N 2");
    let (text, said) = saved(&mut a, "flags-element", "b.gjf");
    assert_eq!(beside(&text), ["C -1", "N 0", "H 0"], "{text}");
    assert!(!said.contains("changed elements"), "{said}");
}

#[test]
fn appended_atoms_have_no_flag_and_it_is_said() {
    let mut a = opened("flags-added", "a.gjf", FROZEN);
    a.command("atom H 5 5 5");
    let (text, said) = saved(&mut a, "flags-added", "b.gjf");
    assert_eq!(beside(&text), ["C -1", "C 0", "H 0", "H"], "{text}");
    assert!(said.contains("new atoms have no freeze flag"), "{said}");
}

#[test]
fn after_a_deletion_each_flag_stays_with_its_atom() {
    let mut a = opened("flags-deleted", "a.gjf", FOUR);
    a.command("delete 2");
    let (text, said) = saved(&mut a, "flags-deleted", "b.gjf");
    assert_eq!(beside(&text), ["C -1", "O -1", "F 0"], "{text}");
    assert!(!said.contains("flag"), "{said}");
}

#[test]
fn deleting_the_last_atom_and_adding_another_is_not_the_same_atom() {
    let mut a = opened("flags-swapped", "a.gjf", FOUR);
    a.command("delete 4");
    a.command("atom F 5 5 5");
    let (text, said) = saved(&mut a, "flags-swapped", "b.gjf");
    assert_eq!(beside(&text), ["C -1", "N 0", "O -1", "F"], "{text}");
    assert!(said.contains("new atoms have no freeze flag"), "{said}");
}

#[test]
fn flags_follow_through_undo_and_redo() {
    let mut a = opened("flags-undo", "a.gjf", FOUR);
    a.command("delete 1");
    a.command("undo");
    let (text, _) = saved(&mut a, "flags-undo", "b.gjf");
    assert_eq!(beside(&text), ["C -1", "N 0", "O -1", "F 0"], "{text}");
    a.command("redo");
    let (text, _) = saved(&mut a, "flags-undo", "c.gjf");
    assert_eq!(beside(&text), ["N 0", "O -1", "F 0"], "{text}");
}

#[test]
fn flags_follow_through_several_edits() {
    let mut a = opened("flags-later", "a.gjf", FOUR);
    a.command("delete 2");
    a.command("atom H 7 7 7");
    a.command("delete 1");
    a.command("atom H 9 9 9");
    let (text, _) = saved(&mut a, "flags-later", "b.gjf");
    assert_eq!(beside(&text), ["O -1", "F 0", "H", "H"], "{text}");
}

#[test]
fn replacing_a_side_keeps_the_flags_of_what_stays() {
    let mut a = opened("flags-replaced", "a.gjf", FROZEN);
    a.command("sel 2 1");
    a.command("replace me");
    let (text, _) = saved(&mut a, "flags-replaced", "b.gjf");
    let lines = beside(&text);
    assert_eq!(lines[0], "C 0", "{text}");
    assert!(lines[1..].iter().all(|l| l.len() == 1), "{text}");
}

#[test]
fn a_link_atom_keeps_pointing_at_its_atom() {
    let mut a = opened("link-moved", "a.gjf", LINKED);
    a.command("delete 1");
    let (text, said) = saved(&mut a, "link-moved", "b.gjf");
    assert_eq!(beside(&text), ["C 0 H", "C 0 L H 1"], "{text}");
    assert!(!said.contains("link"), "{said}");
}

#[test]
fn a_link_atom_whose_atom_is_gone_is_said() {
    let mut a = opened("link-gone", "a.gjf", LINKED);
    a.command("delete 2");
    let (text, said) = saved(&mut a, "link-gone", "b.gjf");
    assert_eq!(beside(&text), ["He 0 H", "C 0 L H"], "{text}");
    assert!(said.contains("link atom lost"), "{said}");
}

#[test]
fn a_changed_element_keeps_its_oniom_layer() {
    let mut a = opened("layer", "a.gjf", ONIOM);
    a.command("element Si 1");
    let (text, said) = saved(&mut a, "layer", "b.gjf");
    assert_eq!(beside(&text)[0], "Si 0 H", "{text}");
    assert!(said.contains("changed elements"), "{said}");
}

#[test]
fn oniom_layers_and_link_atoms_are_kept() {
    let mut a = opened("oniom", "a.gjf", ONIOM);
    let (text, _) = saved(&mut a, "oniom", "b.gjf");
    assert_eq!(
        beside(&text),
        [
            "C-CT--0.1 0 H",
            "C-CT--0.1 -1 L H-HC-0.1 1",
            "H-HC-0.05 0 L"
        ],
        "{text}"
    );
}

#[test]
fn an_oniom_input_saved_and_opened_again_is_the_same() {
    let mut a = opened("oniom-again", "a.gjf", ONIOM);
    let (first, _) = saved(&mut a, "oniom-again", "b.gjf");
    let mut b = opened("oniom-again-2", "a.gjf", &first);
    let (second, _) = saved(&mut b, "oniom-again-2", "b.gjf");
    assert_eq!(first, second);
}

#[test]
fn isotope_and_spin_in_one_bracket_are_one_label() {
    let text = "# hf\n\nt\n\n0 1\nC(Iso=13,Spin=1) 0 0 0\nH(Iso=2) 1.1 0 0\n\n";
    let mut a = opened("isotope", "a.gjf", text);
    assert_eq!(a.natoms(), 2);
    let (text, _) = saved(&mut a, "isotope", "b.gjf");
    assert_eq!(beside(&text), ["C(Iso=13,Spin=1)", "H(Iso=2)"], "{text}");
}

#[test]
fn a_bracket_with_blanks_is_still_one_label() {
    let text = "# hf\n\nt\n\n0 1\nO(Fragment = 1) 0 0 0\n\n";
    let mut a = opened("fragment", "a.gjf", text);
    assert_eq!((a.natoms(), a.frame().atoms[0].z), (1, 8));
    let (text, _) = saved(&mut a, "fragment", "b.gjf");
    assert_eq!(beside(&text), ["O(Fragment = 1)"], "{text}");
}

#[test]
fn atoms_given_by_number_or_in_small_letters_stay_as_written() {
    let text = "# hf\n\nt\n\n0 1\n8 0 0 0\nh 0.96 0 0\nH -0.24 0.93 0\n\n";
    let mut a = opened("numbers", "a.gjf", text);
    let (text, said) = saved(&mut a, "numbers", "b.gjf");
    assert_eq!(beside(&text), ["8", "h", "H"], "{text}");
    assert!(said.is_empty(), "{said}");
}

#[test]
fn a_plain_input_that_loses_an_atom_says_nothing_about_flags() {
    let text = "# hf\n\nt\n\n0 1\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n\n";
    let mut a = opened("plain", "a.gjf", text);
    a.command("delete 3");
    let (_, said) = saved(&mut a, "plain", "b.gjf");
    assert!(!said.contains("flag"), "{said}");
}

#[test]
fn translation_vectors_do_not_shift_the_flags() {
    let text = "# pbepbe\n\nt\n\n0 1\nTv 6 0 0\nC -1 0 0 0\nC 0 1.5 0 0\n\n";
    let mut a = opened("vectors", "a.gjf", text);
    let (text, _) = saved(&mut a, "vectors", "b.gjf");
    assert_eq!(beside(&text), ["C -1", "C 0"], "{text}");
    assert_eq!(text.matches("Tv").count(), 1, "{text}");
}

#[test]
fn a_supercell_keeps_the_flags_of_the_first_cell() {
    let text = "# pbepbe\n\nt\n\n0 1\nC -1 0 0 0\nC 0 1.5 0 0\nTv 6 0 0\n\n";
    let mut a = opened("supercell", "a.gjf", text);
    a.command("supercell 2 1 1");
    let (text, said) = saved(&mut a, "supercell", "b.gjf");
    assert_eq!(beside(&text), ["C -1", "C 0", "C", "C"], "{text}");
    assert!(said.contains("new atoms"), "{said}");
}

#[test]
fn gaussian_flags_do_not_go_into_an_orca_input() {
    let mut a = opened("to-orca", "a.gjf", ONIOM);
    let (text, _) = saved(&mut a, "to-orca", "b.inp");
    assert_eq!(beside(&text), ["C", "C", "H"], "{text}");
}

#[test]
fn ghost_atoms_fragments_and_options_are_kept() {
    let mut a = opened("ghost", "a.inp", GHOST);
    let (text, said) = saved(&mut a, "ghost", "b.inp");
    assert_eq!(
        beside(&text),
        ["O", "H: # ghost", "H(1) newGTO \"def2-TZVP\" end"],
        "{text}"
    );
    assert!(!said.contains("ghost"), "{said}");
}

#[test]
fn ghost_marks_stay_with_their_atom_when_one_before_it_goes() {
    let mut a = opened("ghost-deleted", "a.inp", GHOST);
    a.command("delete 1");
    let (text, said) = saved(&mut a, "ghost-deleted", "b.inp");
    assert_eq!(
        beside(&text),
        ["H: # ghost", "H(1) newGTO \"def2-TZVP\" end"],
        "{text}"
    );
    assert!(!said.contains("marks"), "{said}");
}

#[test]
fn a_ghost_atom_given_another_element_is_said() {
    let mut a = opened("ghost-element", "a.inp", GHOST);
    a.command("element F 2");
    let (text, said) = saved(&mut a, "ghost-element", "b.inp");
    assert_eq!(beside(&text)[1], "F", "{text}");
    assert!(said.contains("changed elements"), "{said}");
}

#[test]
fn flags_of_the_input_are_not_an_xyz_matter() {
    let mut a = opened("to-xyz", "a.gjf", FROZEN);
    a.command("delete 1");
    let (_, said) = saved(&mut a, "to-xyz", "b.xyz");
    assert!(!said.contains("flag"), "{said}");
}

#[test]
fn another_file_brings_its_own_flags() {
    let mut a = opened("first", "a.gjf", FROZEN);
    a.command("delete 1");
    let path = scratch("second").join("c.gjf");
    std::fs::write(&path, FROZEN).unwrap();
    a.command(&format!("open! {}", path.display()));
    let (text, said) = saved(&mut a, "second", "d.gjf");
    assert_eq!(beside(&text), ["C -1", "C 0", "H 0"], "{text}");
    assert!(!said.contains("flag"), "{said}");
}

#[test]
fn a_shorter_structure_given_to_the_library_takes_no_flags() {
    let template = Template::of(Format::Gjf, FROZEN).unwrap();
    let mut frames = io::read(FROZEN, "a.gjf").unwrap();
    frames[0].atoms.remove(0);
    let out = io::write(Format::Gjf, &frames, Some(&template)).unwrap();
    assert_eq!(beside(&out.text), ["C", "H"], "{}", out.text);
    assert!(
        out.notes.iter().any(|n| n.contains("removed")),
        "{:?}",
        out.notes
    );
}

/// Sodium and chlorine alternating, so that writing has to group them.
const SELECTIVE: &str = "salt\n1.0\n8 0 0\n0 8 0\n0 0 8\nNa Cl Na\n1 1 1\nSelective dynamics\nDirect\n0.0 0.0 0.0 F F F\n0.5 0.0 0.0 T F T\n0.0 0.5 0.0 F F T\n";

/// Element and flags of each position line of a POSCAR.
fn places(text: &str) -> Vec<String> {
    let start = text
        .lines()
        .position(|l| l == "Direct" || l == "Cartesian")
        .unwrap();
    text.lines()
        .skip(start + 1)
        .filter(|l| !l.trim().is_empty())
        .map(|l| l.split_whitespace().skip(3).collect::<Vec<_>>().join(" "))
        .collect()
}

#[test]
fn selective_dynamics_flags_are_kept_with_their_atoms_when_grouped() {
    let mut a = opened("selective", "POSCAR", SELECTIVE);
    let (text, _) = saved(&mut a, "selective", "POSCAR");
    assert!(text.contains("\nSelective dynamics\nDirect\n"), "{text}");
    // Na, Na, Cl.
    assert_eq!(places(&text), ["F F F", "F F T", "T F T"], "{text}");
}

#[test]
fn a_saved_poscar_with_flags_reads_back_to_the_same_text() {
    let mut a = opened("selective-again", "POSCAR", SELECTIVE);
    let (first, _) = saved(&mut a, "selective-again", "POSCAR");
    let mut b = opened("selective-again-2", "POSCAR", &first);
    let (second, _) = saved(&mut b, "selective-again-2", "POSCAR");
    assert_eq!(first, second);
}

#[test]
fn deleting_from_a_poscar_keeps_the_flags_of_the_rest() {
    let mut a = opened("selective-deleted", "POSCAR", SELECTIVE);
    a.command("delete 1");
    let (text, said) = saved(&mut a, "selective-deleted", "POSCAR");
    assert_eq!(places(&text), ["T F T", "F F T"], "{text}");
    assert!(!said.contains("selective"), "{said}");
}

#[test]
fn an_atom_added_to_a_poscar_with_flags_is_free_and_it_is_said() {
    let mut a = opened("selective-added", "POSCAR", SELECTIVE);
    a.command("atom Cl 4 4 4");
    let (text, said) = saved(&mut a, "selective-added", "POSCAR");
    assert_eq!(
        places(&text),
        ["F F F", "F F T", "T F T", "T T T"],
        "{text}"
    );
    assert!(said.contains("free to move"), "{said}");
}

#[test]
fn a_substituted_site_stays_frozen() {
    let mut a = opened("selective-element", "POSCAR", SELECTIVE);
    a.command("element K 1");
    let (text, _) = saved(&mut a, "selective-element", "POSCAR");
    assert_eq!(places(&text), ["F F F", "T F T", "F F T"], "{text}");
}

#[test]
fn a_supercell_of_a_poscar_leaves_the_copies_free() {
    let mut a = opened("selective-supercell", "POSCAR", SELECTIVE);
    a.command("supercell 2 1 1");
    let (text, said) = saved(&mut a, "selective-supercell", "POSCAR");
    let flags = places(&text);
    assert_eq!(flags.len(), 6, "{text}");
    assert_eq!(flags.iter().filter(|f| *f == "T T T").count(), 3, "{text}");
    assert!(said.contains("free to move"), "{said}");
}

#[test]
fn a_poscar_without_selective_dynamics_gets_none() {
    let plain = "c\n1.0\n5 0 0\n0 5 0\n0 0 5\nC\n1\nDirect\n0 0 0\n";
    let mut a = opened("plain-poscar", "POSCAR", plain);
    let (text, said) = saved(&mut a, "plain-poscar", "POSCAR");
    assert!(!text.contains("Selective"), "{text}");
    assert!(said.is_empty(), "{said}");
}

#[test]
fn velocities_of_a_contcar_are_said_to_be_dropped() {
    let moving = "c\n1.0\n5 0 0\n0 5 0\n0 0 5\nC\n1\nDirect\n0 0 0\n\n0.01 0 0\n";
    let mut a = opened("velocities", "CONTCAR", moving);
    let (_, said) = saved(&mut a, "velocities", "POSCAR");
    assert!(said.contains("velocities are not kept"), "{said}");
}

#[test]
fn potential_names_after_the_flags_are_not_flags() {
    let named = "c\n1.0\n5 0 0\n0 5 0\n0 0 5\nC\n1\nSelective\nDirect\n0 0 0 F F F C\n";
    let mut a = opened("named", "POSCAR", named);
    let (text, _) = saved(&mut a, "named", "POSCAR");
    assert_eq!(places(&text), ["F F F"], "{text}");
}

#[test]
fn the_charges_of_an_oniom_model_system_are_kept() {
    let text = ONIOM.replace("\n0 1 0 1 0 1\n", "\n0,1,-1,2,-1,2\n");
    let mut a = opened("charges", "a.gjf", &text);
    let (text, _) = saved(&mut a, "charges", "b.gjf");
    assert!(text.lines().any(|l| l == "0 1 -1 2 -1 2"), "{text}");
}

#[test]
fn a_new_charge_leaves_the_model_charges() {
    let mut a = opened("charges-new", "a.gjf", ONIOM);
    a.command("charge 2");
    let (text, _) = saved(&mut a, "charges-new", "b.gjf");
    assert!(text.lines().any(|l| l == "2 2 0 1 0 1"), "{text}");
}

const BOHR_GJF: &str = "# hf/sto-3g Units=Bohr\n\nt\n\n0 1\nH 0.0 0.0 0.0\nH 1.4 0.0 0.0\n\n";

/// The distance between the first two atoms, in Angstrom.
fn first_bond(a: &App) -> f64 {
    (a.frame().atoms[1].pos - a.frame().atoms[0].pos).norm()
}

#[test]
fn a_gaussian_input_in_bohr_is_shown_in_angstrom() {
    let a = opened("bohr", "a.gjf", BOHR_GJF);
    assert!((first_bond(&a) - 1.4 * 0.529_177_210_903).abs() < 1e-9);
    assert_eq!(a.graph.bonds.len(), 1);
}

#[test]
fn a_gaussian_input_in_bohr_is_saved_in_bohr() {
    let mut a = opened("bohr-save", "a.gjf", BOHR_GJF);
    let (text, _) = saved(&mut a, "bohr-save", "b.gjf");
    assert!(text.contains("1.4000000000"), "{text}");
    assert!(text.contains("Units=Bohr"), "{text}");
}

#[test]
fn an_atom_added_to_a_bohr_input_is_written_in_bohr() {
    let mut a = opened("bohr-add", "a.gjf", BOHR_GJF);
    a.command("atom He 5.29177210903 0 0");
    let (text, _) = saved(&mut a, "bohr-add", "b.gjf");
    assert!(text.contains("10.0000000000"), "{text}");
}

#[test]
fn a_bohr_input_saved_as_xyz_is_in_angstrom() {
    let mut a = opened("bohr-xyz", "a.gjf", BOHR_GJF);
    let (text, _) = saved(&mut a, "bohr-xyz", "b.xyz");
    let back = io::read(&text, "b.xyz").unwrap();
    for (was, is) in a.frame().atoms.iter().zip(&back[0].atoms) {
        assert!((was.pos - is.pos).norm() < 1e-9, "{text}");
    }
    assert!(text.contains("0.740848"), "{text}");
}

#[test]
fn units_au_in_a_list_of_options_means_bohr() {
    let text = BOHR_GJF.replace("Units=Bohr", "units=(au,rad)");
    let a = opened("au", "a.gjf", &text);
    assert!(first_bond(&a) < 0.75);
}

#[test]
fn units_angstrom_and_a_title_naming_bohr_are_not_bohr() {
    let text = "# hf Units=(Ang,Deg)\n\nBohr units=au\n\n0 1\nH 0 0 0\nH 1.4 0 0\n\n";
    let a = opened("ang", "a.gjf", text);
    assert!((first_bond(&a) - 1.4).abs() < 1e-9);
}

#[test]
fn translation_vectors_in_bohr_are_converted_both_ways() {
    let text = "# pbepbe units=au\n\nt\n\n0 1\nH 0 0 0\nH 1.4 0 0\nTv 10 0 0\n\n";
    let mut a = opened("bohr-tv", "a.gjf", text);
    let cell = a.frame().cell.unwrap();
    assert!((cell[0].x - 5.291_772_109_03).abs() < 1e-9);
    let (text, _) = saved(&mut a, "bohr-tv", "b.gjf");
    let tv: Vec<&str> = text
        .lines()
        .find(|l| l.starts_with("Tv"))
        .unwrap()
        .split_whitespace()
        .collect();
    assert_eq!(tv[1], "10.0000000000", "{text}");
}

#[test]
fn an_orca_input_in_bohrs_is_converted_both_ways() {
    let text = "! HF STO-3G Bohrs\n* xyz 0 1\nH 0 0 0\nH 1.4 0 0\n*\n";
    let mut a = opened("orca-bohr", "a.inp", text);
    assert!(first_bond(&a) < 0.75);
    let (text, _) = saved(&mut a, "orca-bohr", "b.inp");
    assert!(text.contains("1.4000000000"), "{text}");
}

#[test]
fn a_commented_out_bohrs_is_not_bohr() {
    let text = "! HF # Bohrs\n* xyz 0 1\nH 0 0 0\nH 0.74 0 0\n*\n";
    let a = opened("orca-comment", "a.inp", text);
    assert!((first_bond(&a) - 0.74).abs() < 1e-9);
}

#[test]
fn constraints_before_the_atoms_of_an_orca_input_are_to_be_checked() {
    let text =
        "! Opt\n%geom Constraints\n  { C 1 C }\n end\nend\n* xyz 0 1\nH 0 0 0\nH 0.74 0 0\n*\n";
    let mut a = opened("geom-block", "a.inp", text);
    a.command("atom He 5 5 5");
    let (saved_text, said) = saved(&mut a, "geom-block", "b.inp");
    assert!(saved_text.contains("{ C 1 C }"), "{saved_text}");
    assert!(said.contains("check atom numbers"), "{said}");
}

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Formal charges, isotopes, radicals and data fields of mol and SDF files
//! come back when the structure is saved.

mod common;

use common::{app, scratch};
use tuimoledit::app::App;
use tuimoledit::io::{self, Format, Template};

fn mol(atoms: &[&str], properties: &[&str]) -> String {
    let mut s = format!(
        "t\n\n\n{:>3}  0  0  0  0  0  0  0  0999 V2000\n",
        atoms.len()
    );
    for (k, a) in atoms.iter().enumerate() {
        let x = 3.0 * k as f64;
        s += &format!("{x:>10.4}    0.0000    0.0000 {a:<3} 0  0  0  0  0  0  0  0  0  0  0  0\n");
    }
    for p in properties {
        s += &format!("{p}\n");
    }
    s + "M  END\n"
}

/// Ammonium-like N+, an oxide O-, a heavy carbon and a radical.
fn marked() -> String {
    mol(
        &["N", "O", "C", "C"],
        &[
            "M  CHG  2   1   1   2  -1",
            "M  ISO  1   3  13",
            "M  RAD  1   4   2",
        ],
    )
}

fn opened(dir: &str, name: &str, text: &str) -> App {
    let path = scratch(dir).join(name);
    std::fs::write(&path, text).unwrap();
    let mut a = app("");
    a.command(&format!("open {}", path.display()));
    assert!(!a.error, "{}", a.message);
    a
}

/// The saved text and the notes of the message.
fn saved(a: &mut App, dir: &str, name: &str, command: &str) -> (String, String) {
    let path = scratch(&format!("{dir}-out")).join(name);
    a.command(&format!("{command} {}", path.display()));
    assert!(!a.error, "{}", a.message);
    let notes = a.message.split_once("  [").map_or("", |m| m.1);
    (std::fs::read_to_string(path).unwrap(), notes.to_string())
}

/// The property lines of a mol file.
fn properties(text: &str) -> Vec<&str> {
    text.lines()
        .filter(|l| l.starts_with("M  ") && *l != "M  END")
        .collect()
}

#[test]
fn charges_isotopes_and_radicals_are_written_back() {
    let mut a = opened("marks", "a.mol", &marked());
    let (text, said) = saved(&mut a, "marks", "b.mol", "w");
    assert_eq!(
        properties(&text),
        [
            "M  CHG  2   1   1   2  -1",
            "M  ISO  1   3  13",
            "M  RAD  1   4   2"
        ],
        "{text}"
    );
    assert!(!said.contains("charge"), "{said}");
}

#[test]
fn a_saved_marked_file_reads_back_to_the_same_text() {
    let mut a = opened("marks-again", "a.mol", &marked());
    let (first, _) = saved(&mut a, "marks-again", "b.mol", "w");
    let mut b = opened("marks-again-2", "a.mol", &first);
    let (second, _) = saved(&mut b, "marks-again-2", "b.mol", "w");
    assert_eq!(first, second);
}

#[test]
fn a_net_charge_of_a_marked_file_is_still_in_the_comment_line() {
    let text = mol(&["N"], &["M  CHG  1   1   1"]);
    let mut a = opened("net", "a.mol", &text);
    let (text, said) = saved(&mut a, "net", "b.mol", "w");
    assert_eq!(
        text.lines().nth(2),
        Some("charge=1 multiplicity=1"),
        "{text}"
    );
    assert_eq!(properties(&text), ["M  CHG  1   1   1"], "{text}");
    assert!(!said.contains("charge"), "{said}");
}

#[test]
fn deleting_an_atom_moves_the_marks_with_the_others() {
    let mut a = opened("marks-deleted", "a.mol", &marked());
    a.command("delete 3");
    let (text, _) = saved(&mut a, "marks-deleted", "b.mol", "w");
    assert_eq!(
        properties(&text),
        ["M  CHG  2   1   1   2  -1", "M  RAD  1   3   2"],
        "{text}"
    );
}

#[test]
fn charges_that_no_longer_add_up_are_left_out_and_it_is_said() {
    let mut a = opened("unbalanced", "a.mol", &marked());
    a.command("delete 2");
    a.command("charge 0");
    let (text, said) = saved(&mut a, "unbalanced", "b.mol", "w");
    assert!(!text.contains("M  CHG"), "{text}");
    assert!(said.contains("do not add up"), "{said}");
}

#[test]
fn a_new_total_charge_replaces_the_charges_of_atoms() {
    let mut a = opened("recharged", "a.mol", &marked());
    a.command("charge 2");
    let (text, said) = saved(&mut a, "recharged", "b.mol", "w");
    assert!(!text.contains("M  CHG"), "{text}");
    assert!(said.contains("comment line only"), "{said}");
}

#[test]
fn a_changed_element_drops_its_marks_and_it_is_said() {
    let mut a = opened("marks-element", "a.mol", &marked());
    a.command("element Si 3");
    let (text, said) = saved(&mut a, "marks-element", "b.mol", "w");
    assert!(!text.contains("M  ISO"), "{text}");
    assert!(said.contains("changed elements"), "{said}");
}

#[test]
fn a_new_atom_has_no_marks() {
    let mut a = opened("marks-added", "a.mol", &marked());
    a.command("atom N 20 0 0");
    let (text, _) = saved(&mut a, "marks-added", "b.mol", "w");
    assert_eq!(properties(&text)[0], "M  CHG  2   1   1   2  -1", "{text}");
}

#[test]
fn deuterium_stays_deuterium() {
    let text = mol(&["O", "D", "T"], &[]);
    let mut a = opened("deuterium", "a.mol", &text);
    let (text, _) = saved(&mut a, "deuterium", "b.mol", "w");
    assert_eq!(properties(&text), ["M  ISO  2   2   2   3   3"], "{text}");
}

#[test]
fn old_charge_codes_become_charge_lines() {
    let mut text = mol(&["N", "O"], &[]);
    // Codes 3 (+1) and 5 (-1) in the atom block.
    text = text.replacen("N   0  0", "N   0  3", 1);
    text = text.replacen("O   0  0", "O   0  5", 1);
    let mut a = opened("codes", "a.mol", &text);
    let (text, _) = saved(&mut a, "codes", "b.mol", "w");
    assert_eq!(properties(&text), ["M  CHG  2   1   1   2  -1"], "{text}");
}

#[test]
fn more_than_eight_charges_take_two_lines() {
    let atoms: Vec<&str> = (0..10)
        .map(|k| if k % 2 == 0 { "Na" } else { "Cl" })
        .collect();
    let pairs: String = (1..=8)
        .map(|i| format!("{i:>4}{:>4}", if i % 2 == 1 { 1 } else { -1 }))
        .collect();
    let first = format!("M  CHG  8{pairs}");
    let text = mol(&atoms, &[&first, "M  CHG  2   9   1  10  -1"]);
    let mut a = opened("many", "a.mol", &text);
    let (text, _) = saved(&mut a, "many", "b.mol", "w");
    assert_eq!(
        properties(&text),
        [first.as_str(), "M  CHG  2   9   1  10  -1"]
    );
}

fn v3000() -> String {
    "t\n\n\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 3 0 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 N 0 0 0 0 CHG=1\nM  V30 2 O 3 0 0 0 CHG=-1 MASS=18\nM  V30 3 C 6 0 0 0 RAD=2\nM  V30 END ATOM\nM  V30 END CTAB\nM  END\n".to_string()
}

#[test]
fn v3000_marks_are_written_back() {
    let mut a = opened("v3000", "a.mol", &v3000());
    let (text, _) = saved(&mut a, "v3000", "b.mol", "w");
    assert_eq!(
        properties(&text),
        [
            "M  CHG  2   1   1   2  -1",
            "M  ISO  1   2  18",
            "M  RAD  1   3   2"
        ],
        "{text}"
    );
}

const DATA_A: &str = "> <name>\nfirst\n\n> <pKa>\n4.76\n\n";
const DATA_B: &str = "> <name>\nsecond\n\n";

fn two_records() -> String {
    let a = mol(&["O"], &[]);
    let b = mol(&["N", "N"], &["M  CHG  2   1   1   2  -1"]);
    format!("{a}{DATA_A}$$$$\n{b}{DATA_B}$$$$\n")
}

#[test]
fn data_fields_of_every_record_are_written_back() {
    let mut a = opened("data", "a.sdf", &two_records());
    let (text, said) = saved(&mut a, "data", "b.sdf", "w");
    let records: Vec<&str> = text.split("$$$$\n").collect();
    assert!(records[0].ends_with(&format!("M  END\n{DATA_A}")), "{text}");
    assert!(records[1].ends_with(&format!("M  END\n{DATA_B}")), "{text}");
    assert!(records[1].contains("M  CHG  2"), "{text}");
    assert!(!records[0].contains("M  CHG"), "{text}");
    assert!(said.is_empty(), "{said}");
}

#[test]
fn saving_one_record_takes_its_own_data_and_charges() {
    let mut a = opened("one", "a.sdf", &two_records());
    a.command("frame 2");
    let (text, _) = saved(&mut a, "one", "b.sdf", "wframe");
    assert!(text.contains("second") && !text.contains("first"), "{text}");
    assert!(text.contains("M  CHG  2"), "{text}");
}

#[test]
fn an_edit_of_one_record_leaves_the_others() {
    let mut a = opened("one-edited", "a.sdf", &two_records());
    a.command("frame 2");
    a.command("delete 1");
    a.command("charge -1");
    let (text, _) = saved(&mut a, "one-edited", "b.sdf", "w");
    let records: Vec<&str> = text.split("$$$$\n").collect();
    assert!(records[0].contains("pKa"), "{text}");
    assert!(records[1].contains("M  CHG  1   1  -1"), "{text}");
}

#[test]
fn data_fields_cannot_go_into_a_mol_file_and_it_is_said() {
    let text = format!("{}{DATA_A}$$$$\n", mol(&["O"], &[]));
    let mut a = opened("to-mol", "a.sdf", &text);
    let (text, said) = saved(&mut a, "to-mol", "b.mol", "w");
    assert!(!text.contains("pKa"), "{text}");
    assert!(said.contains("data fields are not kept"), "{said}");
}

#[test]
fn a_shorter_structure_given_to_the_library_takes_no_marks() {
    let template = Template::of(Format::Mol, &marked()).unwrap();
    let mut frames = io::read(&marked(), "a.mol").unwrap();
    frames[0].atoms.remove(0);
    let out = io::write(Format::Mol, &frames, Some(&template)).unwrap();
    assert!(!out.text.contains("M  CHG"), "{}", out.text);
    assert!(
        out.notes.iter().any(|n| n.contains("removed")),
        "{:?}",
        out.notes
    );
}

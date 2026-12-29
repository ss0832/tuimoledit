#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! One test for each fault found in version 0.5.2. Expected values come from
//! the descriptions of the formats and from known structures.

mod common;

use common::{app, press, sane, scratch, ETHANE, WATER};
use ratatui::backend::TestBackend;
use ratatui::Terminal;
use tuimoledit::app::App;
use tuimoledit::geom::Vec3;
use tuimoledit::io::{self, Format, Template};
use tuimoledit::mol::{formula, Frame, Graph};
use tuimoledit::ui;

fn read(text: &str, name: &str) -> Vec<Frame> {
    io::read(text, name).unwrap()
}

fn z(f: &Frame) -> Vec<u8> {
    f.atoms.iter().map(|a| a.z).collect()
}

fn made(app: &App) -> String {
    formula(&app.frame().atoms)
}

fn draw(app: &mut App, w: u16, h: u16) -> String {
    let mut t = Terminal::new(TestBackend::new(w, h)).unwrap();
    t.draw(|s| ui::draw(s, app)).unwrap();
    t.backend().to_string()
}

fn run(app: &mut App, commands: &[&str]) {
    for c in commands {
        app.command(c);
        assert!(!app.error, "{c}: {}", app.message);
        sane(app);
    }
}

// ----- files -----

fn pdb_line(name: &str, residue: &str, chain_number: &str, x: f64) -> String {
    format!("HETATM    1 {name:<4} {residue:<4}{chain_number}    {x:8.3}   0.000   0.000  1.00  0.00      ION")
}

#[test]
fn pdb_ions_of_charmm() {
    for (name, want) in [
        ("SOD", 11),
        ("POT", 19),
        ("CAL", 20),
        ("CES", 55),
        ("CLA", 17),
        ("LIT", 3),
        ("RUB", 37),
        ("BAR", 56),
    ] {
        for shown in [name.to_string(), format!(" {name}")] {
            let f = read(&pdb_line(&shown, name, "A   1", 0.0), "a.pdb");
            assert_eq!(z(&f[0]), [want], "{shown:?}");
        }
    }
    // An alpha carbon is not touched by this.
    let f = read(&pdb_line(" CA", "XYZ", "A   1", 0.0), "a.pdb");
    assert_eq!(z(&f[0]), [6]);
}

#[test]
fn pdb_alternatives_of_two_residues() {
    let mut a = pdb_line(" CA", "PRO", "A  22", 0.0);
    let mut b = pdb_line(" CA", "SER", "A  22", 0.1);
    let c = pdb_line(" CA", "SER", "A  23", 3.8);
    a.replace_range(16..17, "A");
    b.replace_range(16..17, "B");
    let f = read(&format!("{a}\n{b}\n{c}\nEND\n"), "a.pdb");
    assert_eq!(f[0].atoms.len(), 2);
    assert_eq!(f[0].atoms[0].pos.x, 0.0);
    // Atoms that only the second residue has go with it.
    let mut d = pdb_line(" CG2", "SER", "A  22", 1.5);
    d.replace_range(16..17, "B");
    let f = read(&format!("{a}\n{b}\n{d}\n{c}\nEND\n"), "a.pdb");
    assert_eq!(f[0].atoms.len(), 2);
}

#[test]
fn an_atom_pushed_out_of_range_by_the_cell_is_not_written() {
    let text = "1\nLattice=\"6 0 0 1 7 0 0 1 8\"\nC 2 2 9999999\n";
    for format in [Format::Cif, Format::Poscar, Format::Pdb] {
        if let Ok(out) = io::write(format, &read(text, "a.xyz"), None) {
            io::read_as(&out.text, format).unwrap();
        }
    }
}

fn acetate(kind: &str, charges: [&str; 4]) -> String {
    let at = [
        "C1 0.0 0.0 0.0 C.3",
        "C2 1.52 0.0 0.0 C.2",
        "O1 2.12 1.09 0.0 O.co2",
        "O2 2.12 -1.09 0.0 O.co2",
    ];
    let mut s = format!("@<TRIPOS>MOLECULE\nacetate\n4 0 1\nSMALL\n{kind}\n\n@<TRIPOS>ATOM\n");
    for (k, (a, q)) in at.iter().zip(charges).enumerate() {
        s += &format!("{} {a} 1 LIG {q}\n", k + 1);
    }
    s
}

#[test]
fn mol2_charge_is_the_sum_of_the_atoms() {
    let q = ["0.1001", "0.6", "-0.85", "-0.85"];
    let state = |t: &str| read(t, "a.mol2")[0].state.unwrap().0;
    assert_eq!(state(&acetate("USER_CHARGES", q)), -1);
    assert_eq!(state(&acetate("NO_CHARGES", q)), 0);
    // Not near a whole number: nothing to go by.
    assert_eq!(state(&acetate("USER_CHARGES", ["0.4", "0", "0", "0"])), 0);
    assert_eq!(state(&acetate("USER_CHARGES", ["1", "0", "0", ""])), 0);
}

const ACETONE_2D: &str = "acetone\n  test          2D\n\n  4  3  0  0  0  0  0  0  0  0999 V2000
   -1.2990   -0.7500    0.0000 C   0  0
    0.0000    0.0000    0.0000 C   0  0
    1.2990   -0.7500    0.0000 C   0  0
    0.0000    1.5000    0.0000 O   0  0
  1  2  1  0
  2  3  1  0
  2  4  2  0
M  END
$$$$
";

#[test]
fn bonds_of_a_flat_drawing_survive() {
    let template = Template::of(Format::Sdf, ACETONE_2D).unwrap();
    let frames = read(ACETONE_2D, "a.sdf");
    let out = io::write(Format::Sdf, &frames, Some(&template)).unwrap();
    assert!(out.text.contains("\n  2  4  2  0\n"), "{}", out.text);
    assert_eq!(out.notes.len(), 0, "{:?}", out.notes);

    // In the editor too, and an edit is announced.
    let dir = scratch("flat");
    let (from, to) = (dir.join("a.sdf"), dir.join("b.sdf"));
    std::fs::write(&from, ACETONE_2D).unwrap();
    let mut a = app(WATER);
    run(
        &mut a,
        &[
            &format!("open {}", from.display()),
            &format!("w {}", to.display()),
        ],
    );
    assert!(std::fs::read_to_string(&to)
        .unwrap()
        .contains("\n  2  4  2  0\n"));
    run(&mut a, &["atom He 9 9 9", &format!("w {}", to.display())]);
    assert!(
        a.message.contains("bonds and their orders"),
        "{}",
        a.message
    );
}

#[test]
fn bonds_of_v3000_survive() {
    let text = "x\n  t\n\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB
M  V30 COUNTS 2 1 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 2 O 0 1.5 0 0
M  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 2 1 2\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n";
    let t = Template::of(Format::Mol, text).unwrap();
    let out = io::write(Format::Mol, &read(text, "a.mol"), Some(&t)).unwrap();
    assert!(out.text.contains("\n  1  2  2  0\n"), "{}", out.text);
}

#[test]
fn bonds_of_v3000_go_by_the_numbers_of_the_atoms() {
    // The rows are atoms 2, 1 and 3; the bonds are 2-1 and 1-3.
    let text = "x\n  t\n\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB
M  V30 COUNTS 3 2 0 0 0\nM  V30 BEGIN ATOM\nM  V30 2 C 0 0 0 0\nM  V30 1 C 1.5 0 0 0
M  V30 3 O 2 1.3 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 2 1\nM  V30 2 1 1 3
M  V30 END BOND\nM  V30 END CTAB\nM  END\n";
    let t = Template::of(Format::Mol, text).unwrap();
    let out = io::write(Format::Mol, &read(text, "a.mol"), Some(&t)).unwrap();
    assert!(
        out.text.contains("\n  1  2  1  0\n  2  3  1  0\n"),
        "{}",
        out.text
    );
}

#[test]
fn mol_header_says_3d_in_its_columns() {
    let out = io::write(Format::Mol, &read(WATER, "w.xyz"), None).unwrap();
    // IIPPPPPPPPMMDDYYHHmmdd: the dimension is in columns 21 and 22.
    assert_eq!(&out.text.lines().nth(1).unwrap()[20..22], "3D");
}

#[test]
fn isotope_of_the_atom_block() {
    let line = |d: &str| {
        format!("x\n\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C  {d}  0  0\nM  END\n")
    };
    let save = |text: &str| {
        let t = Template::of(Format::Mol, text).unwrap();
        io::write(Format::Mol, &read(text, "a.mol"), Some(&t))
            .unwrap()
            .text
    };
    assert!(save(&line(" 1")).contains("M  ISO  1   1  13"));
    assert!(save(&line("-1")).contains("M  ISO  1   1  11"));
    assert!(!save(&line(" 0")).contains("M  ISO"));
    // `M  ISO` lines replace the differences of the atom block.
    let both = line(" 1").replace("M  END", "M  ISO  1   1  14\nM  END");
    assert!(save(&both).contains("M  ISO  1   1  14"));
}

fn disordered(columns: &str, rows: &[&str]) -> usize {
    let text = format!("data_x\n_cell_length_a 20\n_cell_length_b 20\n_cell_length_c 20\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\nloop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n{columns}\n{}\n", rows.join("\n"));
    read(&text, "a.cif")[0].atoms.len()
}

#[test]
fn cif_disorder_keeps_one_alternative() {
    let group = "_atom_site_disorder_group";
    let both = "_atom_site_disorder_assembly\n_atom_site_disorder_group";
    let two = ["P1 0 0 0 .", "F1A .08 0 0 1", "F1B 0 .08 0 2"];
    assert_eq!(disordered(group, &two), 2);
    // Three positions of one site, and a second site far away.
    let sites = [
        "F1 0 0 0 1",
        "F2 .03 0 0 2",
        "F3 .01 .03 0 3",
        "F4 .5 .5 .5 4",
        "F5 .5 .5 .53 5",
    ];
    assert_eq!(disordered(group, &sites), 2);
    let named = [
        "F1 0 0 0 A 1",
        "F2 .2 0 0 A 2",
        "F3 .5 .5 .5 B 1",
        "F4 .5 .5 .7 B 2",
        "O1 .8 0 0 . .",
    ];
    assert_eq!(disordered(both, &named), 3);
}

#[test]
fn charge_written_as_a_float() {
    let state = |c: &str| read(&format!("1\n{c}\nCl 0 0 0\n"), "a.xyz")[0].state;
    assert_eq!(state("charge=-1.0 multiplicity=1.0"), Some((-1, 1)));
    assert_eq!(state("charge=+1"), Some((1, 1)));
    // Half a charge is no charge of a molecule.
    assert_eq!(state("charge=0.5"), None);
    assert_eq!(state("charge=nan"), None);
}

#[test]
fn comments_in_a_gaussian_input() {
    let text = "# hf/3-21g\n\nt\n\n! the state\n0 1 ! neutral\n! water\nO 0.0 0.0 0.1 ! oxygen\nH 0 0.0 0.7 -0.4\nH 0.0 -0.7 -0.4\n\n";
    let f = read(text, "a.gjf");
    assert_eq!((z(&f[0]), f[0].state), (vec![8, 1, 1], Some((0, 1))));
    let t = Template::of(Format::Gjf, text).unwrap();
    let out = io::write(Format::Gjf, &f, Some(&t)).unwrap().text;
    let oxygen = out.lines().find(|l| l.starts_with("O ")).unwrap();
    assert!(oxygen.ends_with("! oxygen"), "{oxygen}");
    assert_eq!(z(&read(&out, "b.gjf")[0]), [8, 1, 1]);
    assert!(out.contains("\n0 1 ! neutral\n"), "{out}");
}

#[test]
fn comment_after_the_state_of_an_orca_input() {
    let f = read("! HF\n* xyz -1 1 # anion\nCl 0 0 0\n*\n", "a.inp");
    assert_eq!(f[0].state, Some((-1, 1)));
}

#[test]
fn poscar_is_right_handed() {
    let f = read(
        "2\nLattice=\"0 5 0 5 0 0 0 0 6\"\nNa 1 2 3\nCl 2 2 3\n",
        "a.xyz",
    );
    let out = io::write(Format::Poscar, &f, None).unwrap();
    assert!(out.notes.iter().any(|n| n.contains("right-handed")));
    let back = &read(&out.text, "POSCAR")[0];
    let c = back.cell.unwrap();
    assert!(c[0].dot(c[1].cross(c[2])) > 0.0);
    for (a, b) in back.atoms.iter().zip(&f[0].atoms) {
        assert!((a.pos - b.pos).norm() < 1e-9);
    }
}

// ----- structures -----

#[test]
fn a_whole_molecule_is_yanked_from_a_cell() {
    // Hexane: the carbon chain first, then the hydrogens.
    let mut a = app("6\n\nC 0 0 0\nC 1.25 .87 0\nC 2.5 0 0\nC 3.75 .87 0\nC 5 0 0\nC 6.25 .87 0\n");
    run(&mut a, &["fillh all"]);
    assert_eq!(made(&a), "C6H14");
    for cell in ["cell 11 8 8", "cell 12 12 12", "cell 20 20 20"] {
        let mut b = app("0\n\n");
        std::mem::swap(&mut a, &mut b);
        run(&mut b, &[cell, "%yank", "cell off", "paste"]);
        let g = Graph::of(b.frame());
        assert_eq!(g.bonds.len(), 38, "{cell}");
        run(&mut b, &["undo", "undo", "undo"]);
        a = b;
    }
}

#[test]
fn excise_makes_the_bond_it_says() {
    // Carbons of isopropyl methyl ether and of pentane, at tetrahedral angles.
    let ether = "5\n\nC -1.26 .5 .73\nC 0 0 0\nC 0 .5 -1.44\nO 1.16 .5 .67\nC 2.4 0 0\n";
    let chain = "5\n\nC 0 0 0\nC 1.25 .87 0\nC 2.5 0 0\nC 3.75 .87 0\nC 5 0 0\n";
    for (text, command, want) in [
        (ether, "excise 4 double", "C4H8"),
        (chain, "excise 3 double", "C4H8"),
        (chain, "excise 3 triple", "C4H6"),
        (chain, "excise 3 single", "C4H10"),
    ] {
        let mut a = app(text);
        run(&mut a, &["fillh all"]);
        // The linker with its hydrogens is found from its heavy atom.
        run(&mut a, &[command]);
        assert_eq!(made(&a), want, "{command}");
        run(&mut a, &["fillh all"]);
        assert_eq!(made(&a), want, "{command}, filled again");
    }
}

#[test]
fn ligands_stay_as_they_are_when_filled() {
    for (metal, command, want) in [
        ("Pd", "ligand geom=square cl cl py py", "C10H10Cl2N2Pd"),
        ("Zn", "ligand geom=tetrahedral cl cl acac", "C5H7Cl2O2Zn"),
        ("Fe", "ligand acac acac acac", "C15H21FeO6"),
        ("Zn", "ligand geom=tetrahedral cl cl cl mecn", "C2H3Cl3NZn"),
    ] {
        let mut a = app(&format!("1\n\n{metal} 0 0 0\n"));
        run(&mut a, &[command, "fillh all"]);
        assert_eq!(made(&a), want, "{metal}");
    }
}

#[test]
fn a_bound_isothiocyanate_gets_no_hydrogen() {
    let mut a = app("4\n\nZn 0 0 0\nN 1.9 0 0\nC 3.06 0 0\nS 4.68 0 0\n");
    run(&mut a, &["fillh all"]);
    assert_eq!(made(&a), "CNSZn");
}

#[test]
fn fluorine_bonds() {
    let mut a = app("2\n\nF 0 0 0\nF 1.412 0 0\n");
    run(&mut a, &["fillh all"]);
    assert_eq!(made(&a), "F2");
    // O2F2 (Jackson 1962): O-O 1.217, O-F 1.575, O-O-F 109.5, F-O-O-F 87.5.
    let (s, c) = 109.5f64.to_radians().sin_cos();
    let (st, ct) = 87.5f64.to_radians().sin_cos();
    let mut a = app(&format!(
        "4\n\nO 0 0 0\nO 1.217 0 0\nF {} {} 0\nF {} {} {}\n",
        1.575 * c,
        1.575 * s,
        1.217 - 1.575 * c,
        1.575 * s * ct,
        1.575 * s * st
    ));
    assert_eq!(Graph::of(a.frame()).bonds.len(), 3);
    run(&mut a, &["fillh all"]);
    assert_eq!(made(&a), "F2O2");
    // The fluorines of one carbon (2.16 A apart) are not bonded.
    let cf4 = "5\n\nC 0 0 0\nF .762 .762 .762\nF -.762 -.762 .762\nF -.762 .762 -.762\nF .762 -.762 -.762\n";
    assert_eq!(Graph::of(app(cf4).frame()).bonds.len(), 4);
}

#[test]
fn replace_needs_a_bond() {
    let two = "6\n\nO 0 0 0\nH .96 0 0\nH -.24 .93 0\nO 5 0 0\nH 5.96 0 0\nH 4.76 .93 0\n";
    let mut a = app(two);
    run(&mut a, &["sel 1 4"]);
    a.command("replace cl");
    assert!(a.error && a.message.contains("bonded"), "{}", a.message);
    assert_eq!(a.frame().atoms.len(), 6);
}

// ----- the program -----

const TWO: &str = "1\n\nH 0 0 0\n1\n\nH 1 0 0\n";

#[test]
fn wframe_needs_a_file() {
    let out = scratch("wframe").join("t.xyz");
    let mut a = app(TWO);
    a.set_output(out.clone());
    run(&mut a, &["w"]);
    a.command("wframe");
    assert!(a.error && a.message.contains("needs a file"));
    assert_eq!(
        io::read(&std::fs::read_to_string(&out).unwrap(), "t.xyz")
            .unwrap()
            .len(),
        2
    );
}

#[test]
fn a_flag_with_a_value_is_refused() {
    let mut a = app(WATER);
    run(&mut a, &["set nocolor nobounce nofill noaxes"]);
    for word in ["color=off", "bounce=off", "fill=no", "axes=0", "nocolor=1"] {
        a.command(&format!("set {word}"));
        assert!(a.error, "{word}");
    }
    run(&mut a, &["set"]);
    assert!(
        a.message.contains("noaxes nocolor nofill nobounce"),
        "{}",
        a.message
    );
}

#[test]
fn a_tiny_window_does_not_spoil_the_view() {
    let mut want = app(ETHANE);
    draw(&mut want, 80, 24);
    for (w, h) in [(80, 6), (4, 24), (80, 7), (1, 1)] {
        let mut a = app(ETHANE);
        draw(&mut a, w, h);
        draw(&mut a, 80, 24);
        assert!((a.camera.zoom - want.camera.zoom).abs() < 1e-9, "{w}x{h}");
    }
}

#[test]
fn a_question_stops_the_playback() {
    for keys in ["cc", "e", "r"] {
        let mut a = app(TWO);
        run(&mut a, &["play"]);
        press(&mut a, keys);
        assert!(!a.playing, "{keys}");
    }
    // A command line does not.
    let mut a = app(TWO);
    run(&mut a, &["play"]);
    press(&mut a, ":");
    assert!(a.playing);
}

#[test]
fn quit_names_the_command_that_saves() {
    let mut a = app(WATER);
    run(&mut a, &["element S"]);
    a.command("q");
    assert!(a.message.contains(":w to save"), "{}", a.message);
}

#[test]
fn enter_draws_in_the_middle_of_a_moved_view() {
    let mut a = app("0\n\n");
    draw(&mut a, 80, 24);
    press(&mut a, "10L");
    press(&mut a, "i<CR>");
    let p: Vec3 = a.frame().atoms[0].pos;
    let (w, h) = (a.area.width, a.area.height);
    let (x, y, _) = a.camera.project(p, w, h);
    assert!(
        (x - f64::from(w)).abs() < 3.0 && (y - f64::from(2 * h)).abs() < 5.0,
        "{x} {y} {w}x{h}"
    );
}

#[test]
fn a_long_name_leaves_room_for_the_mark() {
    let dir = scratch("long");
    let file = dir.join(format!("{}.xyz", "long_name_".repeat(12)));
    std::fs::write(&file, WATER).unwrap();
    let mut a = app(WATER);
    run(&mut a, &[&format!("open {}", file.display()), "element S"]);
    for w in [40, 80, 100] {
        assert!(draw(&mut a, w, 24).contains("[modified]"), "{w}");
    }
}

#[test]
fn files_of_this_session_stay_its_own_after_open() {
    let dir = scratch("own");
    let (a_file, b_file) = (dir.join("a.xyz"), dir.join("b.xyz"));
    std::fs::write(&a_file, WATER).unwrap();
    std::fs::write(&b_file, WATER).unwrap();
    let (open_a, open_b) = (
        format!("open {}", a_file.display()),
        format!("open {}", b_file.display()),
    );
    let mut a = app(WATER);
    run(
        &mut a,
        &[
            &open_a,
            "element S",
            "w",
            &open_b,
            &open_a,
            "element Se",
            "w",
        ],
    );
    // One that it did not write still needs the `!`.
    a.command(&format!("w {}", b_file.display()));
    assert!(a.error);
}

#[cfg(unix)]
#[test]
fn a_name_that_is_not_utf8_is_an_error() {
    use std::os::unix::ffi::OsStrExt;
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_tuimoledit"))
        .arg(std::ffi::OsStr::from_bytes(b"z\xff.xyz"))
        .args(["--snapshot", "10x5"])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(1));
}

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! What is written can be read again: huge numbers and titles that look like
//! the marks of a format.

use tuimoledit::io::{self, Format};
use tuimoledit::mol::Frame;

fn water(comment: &str) -> Vec<Frame> {
    let text = format!("3\n{comment}\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n");
    io::read(&text, "a.xyz").unwrap()
}

fn cif(a: &str, x: &str) -> String {
    format!(
        "data_t\n_cell_length_a {a}\n_cell_length_b 10\n_cell_length_c 10\n\
         _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
         loop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n\
         _atom_site_fract_z\nC1 {x} 0 0\n"
    )
}

#[test]
fn a_cell_too_long_for_pdb_is_refused() {
    let frames = water("Lattice=\"200000 0 0 0 10 0 0 0 10\"");
    let e = io::write(Format::Pdb, &frames, None).unwrap_err();
    assert!(e.contains("columns"), "{e}");
}

#[test]
fn the_longest_pdb_cell_still_reads_back() {
    let frames = water("Lattice=\"99999.5 0 0 0 10 0 0 0 10\"");
    let w = io::write(Format::Pdb, &frames, None).unwrap();
    let back = io::read(&w.text, "a.pdb").unwrap();
    assert!((back[0].cell.unwrap()[0].x - 99999.5).abs() < 1e-3);
}

#[test]
fn a_one_angstrom_cube_is_said_to_be_no_cell_in_pdb() {
    let frames = water("Lattice=\"1 0 0 0 1 0 0 0 1\"");
    let w = io::write(Format::Pdb, &frames, None).unwrap();
    assert!(w
        .notes
        .iter()
        .any(|n| n.contains("takes this cell for none")));
    assert!(io::read(&w.text, "a.pdb").unwrap()[0].cell.is_none());
}

#[test]
fn a_cell_that_rounds_to_nothing_is_refused_by_pdb() {
    let frames = water("Lattice=\"0.0001 0 0 0 10 0 0 0 10\"");
    assert!(io::write(Format::Pdb, &frames, None).is_err());
}

#[test]
fn fractional_coordinates_far_beyond_any_structure_are_refused() {
    let e = io::read(&cif("100", "1000000"), "a.cif").unwrap_err();
    assert!(e.contains("beyond"), "{e}");
}

#[test]
fn a_cell_beyond_the_limit_is_refused() {
    assert!(io::read(&cif("19000000", "0.5"), "a.cif").is_err());
}

#[test]
fn atoms_moved_beyond_the_limit_are_not_written() {
    let mut frames = water("w");
    frames[0].atoms[1].pos.x = 1.2e7;
    for format in Format::ALL {
        let e = io::write(format, &frames, None).unwrap_err();
        assert!(e.contains("beyond"), "{format:?}: {e}");
    }
}

#[test]
fn the_farthest_atoms_written_are_read_back_even_in_bohr() {
    let text = "# hf units=bohr\n\nt\n\n0 1\nH 0 0 0\nH 18000000 0 0\n\n";
    let frames = io::read(text, "a.gjf").unwrap();
    let template = io::Template::of(Format::Gjf, text);
    let w = io::write(Format::Gjf, &frames, template.as_ref()).unwrap();
    io::read(&w.text, "a.gjf").unwrap();
}

#[test]
fn one_translation_vector_of_a_wide_structure_can_be_saved_and_read() {
    let text = "# pbepbe\n\nt\n\n0 1\nH 4000000 0 0\nH 0 4000000 4000000\nTv 3 0 0\n\n";
    let frames = io::read(text, "a.gjf").unwrap();
    for format in [Format::Xyz, Format::Gjf, Format::Cif] {
        let w = io::write(format, &frames, None).unwrap();
        let name = match format {
            Format::Xyz => "a.xyz",
            Format::Gjf => "a.gjf",
            _ => "a.cif",
        };
        io::read(&w.text, name).unwrap();
    }
}

#[test]
fn titles_that_look_like_marks_do_not_break_a_file() {
    for title in ["$$$$", "$$$$ @<TRIPOS>ATOM", " # @x", "@ $ #"] {
        let frames = water(title);
        for (format, name) in [
            (Format::Mol2, "a.mol2"),
            (Format::Sdf, "a.sdf"),
            (Format::Mol, "a.mol"),
            (Format::Gjf, "a.gjf"),
        ] {
            let w = io::write(format, &frames, None).unwrap();
            let back = io::read(&w.text, name).unwrap();
            assert_eq!(back.len(), 1, "{title:?} {format:?}\n{}", w.text);
            assert_eq!(back[0].atoms.len(), 3, "{title:?} {format:?}");
        }
    }
}

#[test]
fn a_poscar_without_a_telling_name_is_known_whatever_its_title() {
    for title in [
        "2",
        "0",
        "HETATM",
        "* xyz 0 1",
        "@<TRIPOS>ATOM",
        "data_x",
        "#",
    ] {
        let text = format!("{title}\n1.0\n6 0 0\n0 6 0\n0 0 6\nH\n1\nDirect\n0 0 0\n");
        assert_eq!(Format::detect(&text), Format::Poscar, "{title:?}");
    }
}

#[test]
fn a_title_hetatm_does_not_make_a_gaussian_input_a_pdb_file() {
    let text = "# hf\n\nHETATM\n\n0 1\nH 0 0 0\nH 0.7 0 0\n\n";
    assert_eq!(Format::detect(text), Format::Gjf);
}

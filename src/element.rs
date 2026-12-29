// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Element data. Atomic number 0 is a dummy atom "X".

pub const SYMBOLS: [&str; 119] = [
    "X", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S",
    "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge",
    "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd",
    "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm",
    "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn",
    "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
];

/// Covalent radii in Angstrom (B. Cordero et al., Dalton Trans. 2008, 2832), Z = 1..=96.
const COVALENT: [f64; 96] = [
    0.31, 0.28, 1.28, 0.96, 0.84, 0.76, 0.71, 0.66, 0.57, 0.58, 1.66, 1.41, 1.21, 1.11, 1.07, 1.05,
    1.02, 1.06, 2.03, 1.76, 1.70, 1.60, 1.53, 1.39, 1.39, 1.32, 1.26, 1.24, 1.32, 1.22, 1.22, 1.20,
    1.19, 1.20, 1.20, 1.16, 2.20, 1.95, 1.90, 1.75, 1.64, 1.54, 1.47, 1.46, 1.42, 1.39, 1.45, 1.44,
    1.42, 1.39, 1.39, 1.38, 1.39, 1.40, 2.44, 2.15, 2.07, 2.04, 2.03, 2.01, 1.99, 1.98, 1.98, 1.96,
    1.94, 1.92, 1.92, 1.89, 1.90, 1.87, 1.87, 1.75, 1.70, 1.62, 1.51, 1.44, 1.41, 1.36, 1.36, 1.32,
    1.45, 1.46, 1.48, 1.40, 1.50, 1.50, 2.60, 2.21, 2.15, 2.06, 2.00, 1.96, 1.90, 1.87, 1.80, 1.69,
];

pub fn symbol(z: u8) -> &'static str {
    SYMBOLS.get(z as usize).copied().unwrap_or("X")
}

pub fn covalent_radius(z: u8) -> f64 {
    match z {
        0 => 0.0,
        1..=96 => COVALENT[z as usize - 1],
        _ => 1.6,
    }
}

/// Van der Waals radius (Bondi) for the space-filling style.
pub fn vdw_radius(z: u8) -> f64 {
    match z {
        0 => 0.5,
        1 => 1.20,
        6 => 1.70,
        7 => 1.55,
        8 => 1.52,
        9 => 1.47,
        14 => 2.10,
        15 => 1.80,
        16 => 1.80,
        17 => 1.75,
        35 => 1.85,
        53 => 1.98,
        _ => 2.0,
    }
}

/// Usual valence, used to fill hydrogens. `None` (metals, noble gases) is left as it is.
pub fn usual_valence(z: u8) -> Option<u32> {
    match z {
        1 | 9 | 17 | 35 | 53 => Some(1),
        8 | 16 | 34 | 52 => Some(2),
        5 | 7 | 15 | 33 | 51 => Some(3),
        6 | 14 | 32 | 50 => Some(4),
        _ => None,
    }
}

pub fn is_metal(z: u8) -> bool {
    matches!(z, 3 | 4 | 11..=13 | 19..=31 | 37..=50 | 55..=84 | 87..=116)
}

/// Exact, case-sensitive symbol ("Cl").
pub fn from_symbol_exact(s: &str) -> Option<u8> {
    SYMBOLS.iter().position(|&e| e == s).map(|i| i as u8)
}

/// Lenient parse of an atom label: "C", "cl", "C12", or an atomic number "6".
pub fn parse(label: &str) -> Option<u8> {
    if let Ok(n) = label.parse::<u8>() {
        return (n <= 118).then_some(n);
    }
    let name = label.trim_end_matches(|c: char| c.is_ascii_digit());
    // Deuterium and tritium are read as hydrogen; isotopes are not stored.
    if name.eq_ignore_ascii_case("D") || name.eq_ignore_ascii_case("T") {
        return Some(1);
    }
    SYMBOLS
        .iter()
        .position(|e| e.eq_ignore_ascii_case(name))
        .map(|i| i as u8)
}

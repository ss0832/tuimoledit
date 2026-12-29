# tuimoledit

A molecular structure viewer and editor for the terminal, with vi-like keys.
Written in Rust (no `unsafe` code of its own), usable from Cargo and pip.
The editing follows [`moledit`](https://mopt-rs.readthedocs.io/en/stable/moledit.html)
of mopt-rs; the terminal drawing is inspired by
[asciiMol](https://github.com/dewberryants/asciiMol). It calls no other program.

## Install

```
pip install tuimoledit          # from PyPI (wheels carry the executable)
cargo install tuimoledit        # from crates.io (Rust 1.89 or newer)
cargo install --path .          # from a checkout
```

## Use

```
tuimoledit mol.xyz                  # :w writes mol_edited.xyz
tuimoledit ts.gjf -o start.xyz
tuimoledit                          # empty: press i and click to build
tuimoledit - --print_xyz < a.xyz > b.xyz
tuimoledit mol.xyz --snapshot 80x24 # print one view and exit
```

From Python: `python -m tuimoledit mol.xyz`, or `tuimoledit.run(["mol.xyz"])`.

It draws with braille (ball and stick, shaded space-filling) or plain ASCII;
mouse and keyboard.

## Documentation

[docs/](docs/README.md) has a page for each part of the program, worked
examples with sample files, and the full list of keys and commands.

## Files

The format follows the file name; for reading, the content is checked when the
name says nothing.

| format | names | trajectory | cell | charge, multiplicity |
|---|---|---|---|---|
| (extended) xyz | `.xyz` `.extxyz` | yes | yes | yes |
| MDL mol / SDF (V2000, V3000) | `.mol` `.sdf` | sdf | no | yes |
| Tripos mol2 | `.mol2` | yes | no | yes |
| PDB | `.pdb` | yes | yes | yes |
| CIF | `.cif` | yes | yes | yes |
| VASP | `POSCAR` `CONTCAR` `.vasp` | no | required | yes |
| Gaussian input (Cartesian) | `.gjf` `.com` | no | yes (`Tv`) | yes |
| ORCA input | `.inp` | no | no | yes |

- `:w` picks the format from the name (an unknown name gets xyz, and says so).
  Single-structure formats save one frame with `:wframe FILE`.
- A Gaussian or ORCA input that was read keeps its route line, Link 0 lines,
  blocks and trailing sections when saved in the same format. A new one gets
  `# hf/3-21g` or `! B3LYP def2-SVP`: check it before running.
- Saving in the format that was read also keeps what belongs to each atom:
  freeze flags, ONIOM layers, MM types and ghost marks (gjf, inp), selective
  dynamics (POSCAR), atom charges, isotopes and radicals (mol, sdf), and the
  data fields (sdf). Marks of an atom whose element changed are dropped, and
  the message says so. Numbers elsewhere in an input (constraints and the like)
  are not renumbered after atoms are added or removed: check them.
- Inputs in bohr (`units=bohr`, `! Bohrs`) are shown in Å and written in bohr.
- Lost on saving: PDB residue and chain names and digits beyond three decimals
  (PDB also holds one cell and one title for all models); extra columns of
  extended XYZ; POSCAR atom order (grouped by element) and velocities; cells
  in formats without one; per-atom data when converting to another format.
  The message after saving names what could not be kept.
- What cannot be read back is not written: coordinates beyond 9,999,999 Å, or
  a cell or position that does not fit the columns of PDB.
- Files are written through a temporary file, so a failed save leaves the old
  one; symbolic links and permissions are kept.

## Keys (normal mode)

A count repeats a command: `5j`, `3a`, `2u`, `12G`.

| keys | action |
|---|---|
| `h j k l` `z Z` | rotate, roll |
| `H J K L` `+ -` `f` `0` | move, zoom, fit, reset |
| `w b` `gg G` `^ $` `( )` | next/previous atom, first/last, previous/next molecule |
| `/` `?` `n N` `*` | search (`/Cl`, `/C12`, `/12`), again, same element |
| `Space` `Esc` | choose up to four atoms (A B C D), let go |
| `[ ]` `{ }` `v` `m` | change distance/angle/dihedral, type it, which atoms move |
| `d` `c` `y` + motion | delete, change element, yank: `dw` `d3w` `dG` `d)` `dd` |
| `dim` `dis` | objects: the molecule; the group at the cursor |
| `x` `D` `p` `.` | delete atom, `d$`, paste, repeat the last change |
| `u` `Ctrl+R` | undo, redo |
| `e` `r` `a` `A` | element, replace a group, add H, fill H |
| `i` `gp` | draw tool, pick what it places |
| `s` `gl` | style, labels |
| `<` `>` `P` `B` | frames, play, back and forth |
| `:` `Ctrl+S` `q` `F1` | command, save, quit, help |

`dis` cuts the group off at the neighbour chosen with `Space` (or the only
neighbour): go to that neighbour, `Space`, go to the group, `dis`.

## Commands

`Tab` completes commands, names and files; `Up`/`Down` recall.

```
:w [FILE]  :wq  :x  :q!  :open FILE  :wframe FILE
:12            go to atom 12
:1,3delete     ranges: n  .  $  %  +n  -n  (delete, element, fillh, yank, sel, ...)
:%fillh  :.,+2element O  :5,$yank  :paste
:sel 1 2 3   :dist 1.5   :angle 109.5   :dihedral 60
:element O   :replace ph   :pal oh   :charge 1   :mult 2
:set style=ball|space|ascii labels=full|element|number|none nocolor noaxes fps=15
:rotate x 30  :zoom 1.5  :fit  :reset  :play  :stop
```

## Periodic boundary conditions

A cell is read from extended XYZ (`Lattice="..." pbc="T T F"`) and from
Gaussian `Tv` lines, or set with `:cell`. With a periodic cell:

- bonds are found across the boundaries and drawn as two half bonds;
- distances, angles and dihedrals are those of the nearest images;
- editing keeps molecules whole even when the boundary cuts them, and each
  atom stays in the image it was in;
- a part that is connected to its own images (a polymer, a slab) is never
  rotated as a rigid body.

```
:cell                        show the cell
:cell 10 10 12               orthorhombic (1, 3, 6 or 9 numbers)
:cell 2.46 2.46 10 90 90 120
:cell off
:pbc on|off|ab               periodic directions (letters of a, b, c)
:wrap      :unwrap           atoms into the cell / molecules in one piece
:supercell 4 4 1
```

A saved file carries `Lattice=` (and `pbc=` when not periodic in all three).
`:cell` and `:pbc` act on the current frame.

## Axes

The x, y and z directions, as currently seen, are drawn in the lower left
corner of the view. `:set noaxes` hides them.

## Bridges and ligands

Idealized geometry; no force field is applied.

```
:insert [linker]            into the bond A-B (CH2 by default; :linkers)
:contract [LIST] [linker]   remove the chosen linker, or swap it
:excise [LIST] [double|triple]
:ligand [LIGAND ...]        metal = A, B C D = donors to remove (:ligands)
        geom=octahedral vacant=1 metal=1 remove=2,4
```

Ligands fill the free sites in the order written: +x, +y, +z, -x, -y, -z on a
bare octahedral metal (1st and 4th are trans). The charge is not changed for
you: set it with `:charge`.

## Good to know

- Bonds are perceived from the geometry. Which of them are double or triple is
  estimated from the heavy atoms together: the lengths, the angles and what
  each valence allows (a Kekulé structure), so pyrrole gets its N-H, an amide
  keeps a single C-N and CO gets no hydrogen. It is still an estimate from
  geometry, without charges: check the result of filling. Where it is weakest:
  which nitrogen of a large ring carries the H (porphine), and strongly
  delocalised or zwitterionic rings (squaric acid, mesoionic compounds).
- mol and mol2 files are written with those bond orders (rings in Kekulé form).
  A mol or sdf file whose atoms were not touched keeps its own bonds.
- Building on a saturated atom replaces one of its hydrogens, and building on
  a hydrogen replaces that hydrogen (`:set nofill` turns both off).
- When a structure changes, numbers in the comment line are dropped. A charged
  or open-shell structure is saved as xyz with its charge and multiplicity: as
  the whole comment line (`1 2`), or, with a cell, as `charge=1 multiplicity=2`
  added to it.
- A command given more than it takes (`:charge 1 2`) is refused.
- An existing file this session did not write, or a read-only one, is only
  overwritten with `:w!`.
- About 1000 atoms stay responsive; labels start hidden above 200 atoms.
- Should the program ever stop responding, `Ctrl+C` ends it and restores the
  terminal (after two seconds of work; unsaved changes are lost).

## Development

```
cargo fmt --check
cargo clippy --all-targets -- -D warnings
cargo test --release             # unit, random-input and exhaustive tests
TUIMOLEDIT_FUZZ=40 cargo test --release --test fuzz
cargo deny check licenses bans sources
python3 scripts/third_party.py   # after changing dependencies
maturin build --release --zig --compatibility manylinux2014
```

## License

Apache-2.0, Copyright 2026 ss0832. Dependencies are under licenses usable with
Apache-2.0 (see `deny.toml`; texts in `THIRD_PARTY_LICENSES.txt`). No code or
data of mopt-rs or asciiMol is included. Covalent radii: B. Cordero et al.,
Dalton Trans. 2008, 2832.

# Files

## Formats

The name decides the format. When the name says nothing, the content is
examined for reading, and xyz is written.

| format | names | frames | cell | charge, multiplicity |
|---|---|---|---|---|
| (extended) xyz | `.xyz` `.extxyz` | many | yes | yes |
| MDL mol, SDF (V2000, V3000) | `.mol`, `.sdf` | sdf: many | no | yes |
| Tripos mol2 | `.mol2` | many | no | yes |
| PDB | `.pdb` | many | one for all | yes |
| CIF | `.cif` | many | yes | yes |
| VASP | `POSCAR` `CONTCAR` `.vasp` | one | required | yes |
| Gaussian input | `.gjf` `.com` | one | `Tv` lines | yes |
| ORCA input | `.inp` | one | no | yes |

Gaussian input must be Cartesian (no Z-matrix). CIF symmetry operations are
applied to build the whole cell.

Of alternative positions one is read: the first alternate location in PDB, the
first of the disorder groups that exclude each other in CIF. Two elements that
share one site of a CIF are both read. The charge of a mol2 file is the sum of
its atom charges, if that is a whole number.

## Saving and opening

| command | effect |
|---|---|
| `:w`, `Ctrl+S` | save to the output file |
| `:w FILE` | save to FILE, in the format of its name |
| `:wframe FILE` | save only the frame shown |
| `:wq`, `:x` | save and quit (`:x` only writes if something changed) |
| `:open FILE` (or `:e FILE`) | open another file; `:open!` drops changes |
| `:q`, `:q!` | quit; quit dropping changes |

A file that exists and was not written by this session is only replaced with
`:w!`; so is a read-only one. Files are written through a temporary file: a
failed save leaves the old one.

Convert by saving under another name:

```text session=water.xyz
:w water.mol        # "saved 1 frame(s) to water.mol"
:w water.pdb        # "3 decimals; residue names are not kept"
:w POSCAR           # error "POSCAR needs a cell"
:cell 8             # a cubic cell of 8 A
:w POSCAR           # "saved 1 frame(s) to POSCAR"
:cell 9             # a change that is not saved yet
:open water.xyz     # error "unsaved changes"
:open! water.xyz    # "opened water.xyz"
```

`Tab` completes file names at the prompt, and `~/` means your home directory.

## What is kept from an input file

Saving **in the format that was read** keeps what the program does not show:

- Gaussian and ORCA inputs: route and keyword lines, Link 0 lines, blocks and
  trailing sections, freeze flags, ONIOM layers, MM types, ghost atoms, units
  (bohr stays bohr);
- POSCAR: selective dynamics flags;
- mol and sdf: atom charges, isotopes, radicals, and the data fields of sdf; the
  bonds and their orders too, as long as no atom was added, removed, changed or
  moved. After such a change they are worked out from the geometry, and the
  message says so.

Marks that belong to an atom are dropped if its element is changed, and the
message says so. Numbers elsewhere in an input, such as the `B 1 2 F` of a
ModRedundant section, are **not** renumbered when atoms are added or removed.
Check them.

```text session=water_opt.gjf
:sel 2 1
:dist 1.0           # "distance 1.000"
:w changed.gjf      # "check atom numbers used elsewhere in the input"
```

The input:

```text example=water_opt.gjf
%chk=water.chk
%mem=2GB
# opt=modredundant b3lyp/6-31g(d) freq

water, one hydrogen frozen

0 1
O     0  0.000000   0.000000   0.117300
H     0  0.000000   0.757200  -0.469200
H    -1  0.000000  -0.757200  -0.469200

B 1 2 F

```

and what was written (the route, the freeze flags and the last section stay):

```text file=changed.gjf
%chk=water.chk
%mem=2GB
# opt=modredundant b3lyp/6-31g(d) freq

water, one hydrogen frozen

0 1
O   0     0.0000000000    -0.0333818483     0.1431563841
H   0     0.0000000000     0.7572000000    -0.4692000000
H  -1     0.0000000000    -0.7905818483    -0.4433436159

B 1 2 F

```

A Gaussian or ORCA input made from another format gets a placeholder method
(`# hf/3-21g`, `! B3LYP def2-SVP`): edit it before running.

## What is lost

The status line names what a format could not hold.

- PDB: residue and chain names, digits beyond three decimals, more than one
  title or cell.
- Extended XYZ: columns other than the element and position; the comment of a
  charged or open-shell structure without a cell (see below).
- POSCAR: atom order (grouped by element) and velocities. The vectors of a
  left-handed cell are reversed, since VASP refuses such a cell.
- Formats without a cell: the cell.
- Converting to another format: the per-atom marks listed above.

Coordinates beyond 9,999,999 Å, or values that do not fit the columns of a PDB
file, are refused rather than written wrongly.

## Charge and multiplicity

`:charge Q` and `:mult M`. The multiplicity is adjusted to the number of
electrons, and one that cannot be is refused. A charged or open-shell
structure saved as xyz without a cell has `Q M` as its comment line, in place
of the old comment; with a cell, `charge=Q multiplicity=M` is added to the
comment.

```text session=water.xyz
:charge 1           # "charge 1, multiplicity 2"
:mult 1             # error "does not fit the number of electrons"
:w cation.xyz
```

```text file=cation.xyz
3
1 2
O      0.0000000000     0.0000000000     0.1173000000
H      0.0000000000     0.7572000000    -0.4692000000
H      0.0000000000    -0.7572000000    -0.4692000000
```

## Pipes and snapshots

`-` reads standard input. `--print_xyz` writes the result to standard output
when you quit (the screen is then drawn on standard error):

```sh
generate_structure | tuimoledit - --print_xyz > fixed.xyz
```

`--snapshot [WxH]` prints one picture of the structure and exits, without
opening the editor:

```sh
tuimoledit water.xyz --snapshot 40x10
```

```text snapshot=water.xyz size=40x10


                    H2
                    ⡇
      y             ⡇
      ⡀             O1
      ⡇             ⡇
      z⠒⠒⠂ x        H3


```

`--ascii` uses only ASCII characters:

```text snapshot=water.xyz size=40x10 ascii


                    H2
                    |
      y             |
      |             O1
      |             |
      z--- x        H3


```

# Bridges and ligands

The geometry is idealized; no force field is applied. Optimize the result
with your own method.

## Linkers

A linker sits between two parts of a molecule, such as CH2, O or a phenylene.
[The names](reference.md#linkers) are listed by `:linkers`.

| command | effect |
|---|---|
| `:insert [linker]` | put a linker into the bond A-B (CH2 by default) |
| `:contract [LIST] [linker]` | remove the chosen linker and join its ends, or swap it |
| `:excise [LIST] [single\|double\|triple]` | the same, choosing the order of the new bond |

Ethane to dimethyl ether and back:

```text session=ethane.xyz
:sel 1 2
:insert o           # C2H6O, "inserted o"
:contract 9         # atom 9 is the O: C2H6, "removed 1 atom(s) and joined the ends"
u
:contract 9 nh      # "replaced 1 atom(s) by nh"
```

`:contract` acts on the listed atoms, else on the chosen ones, else on the atom
at the cursor. Name every atom of a larger linker (`:contract 3,4,5`); hydrogens
on them go too. `:insert` leaves atom A and the first linker atom chosen, so give
the list (or press `Esc`) before a `:contract` that follows it.

## Ligands

Choose the metal as atom A, then the donor atoms of the ligands to remove, and
name the new ligands. [The names](reference.md#ligands) are listed by
`:ligands`.

```text
:ligand [LIGAND ...] [geom=NAME] [vacant=N] [metal=N] [remove=LIST]
```

- `geom=` `linear`, `trigonal`, `tetrahedral`, `square`, `tbp`, `octahedral`.
  Without it the number of sites decides; four sites are square for Ni, Rh, Pd,
  Ir, Pt and Au, and tetrahedral otherwise.
- `vacant=N` leaves N sites free.
- `metal=N`, `remove=LIST` say the same as choosing atoms.
- Ligands fill the free sites in the order written, except that the two-tooth
  ones (`en`, `bpy`, `acac`, `ox`) are placed first. On a bare octahedral metal
  the sites are +x, +y, +z, -x, -y, -z (1st and 4th are trans); on a square one
  +x, +y, -x, -y (1st and 3rd are trans).
- The charge is not changed for you: set it with `:charge`.

Cisplatin and its trans isomer:

```text session=empty
:atom Pt 0 0 0
:ligand geom=square cl cl nh3 nh3   # Cl2H6N2Pt, "4 added"
:sel 2 1 3                          # Cl-Pt-Cl, measure 90.00
u
:ligand geom=square cl nh3 cl nh3
:sel 2 1 7                          # Cl-Pt-Cl, measure 180.00
```

Two chlorides of an octahedral complex for ethylenediamine:

```text session=complex.xyz
:sel 1 2 4          # Fe, then two cis Cl
:ligand en          # "2 ligand(s) removed, 1 added"
u
:sel 1 2
:ligand vacant=1    # an open site, 6 atoms
```

A bidentate ligand (`en`, `bpy`, `acac`, `ox`) needs two neighbouring sites;
with only opposite ones free the command says so.

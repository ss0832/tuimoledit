# Periodic structures

A cell is read from extended xyz (`Lattice="..." pbc="T T F"`), PDB (`CRYST1`),
CIF, POSCAR and Gaussian `Tv` lines, or set by hand.

With a periodic cell:

- bonds are found across the boundaries and drawn as two half bonds;
- distances, angles and dihedrals are those of the nearest images;
- editing keeps molecules whole even where the boundary cuts them, and each
  atom stays in the image it was in;
- a part connected to its own images (a polymer, a slab) is never turned as a
  rigid body.

| command | effect |
|---|---|
| `:cell` | show the cell |
| `:cell a` / `a b c` / `a b c alpha beta gamma` | set it (Å, degrees) |
| `:cell` with 9 numbers | the three vectors |
| `:cell off` | remove it |
| `:pbc on`, `off`, `ab` | which directions repeat |
| `:wrap` | every atom into the cell |
| `:unwrap` | molecules in one piece |
| `:supercell na nb nc` | repeat the cell (1 to 50 each, up to 20000 atoms) |

`:cell` and `:pbc` act on the frame shown.

## A molecule across the boundary

`dimer.xyz` holds two H2 in a box of 6 Å; one is cut by the boundary.

```text session=dimer.xyz
:sel 1 2            # measure 0.70
:cell               # "a=6.000 b=6.000 c=6.000 alpha=90.0 beta=90.0 gamma=90.0 periodic along abc"
:unwrap             # "molecules made whole"
:wrap               # "atoms wrapped into the cell"
```

## A graphene sheet with one nitrogen

`graphene.xyz` is the two-atom cell, periodic in a and b.

```text session=graphene.xyz
:supercell 4 4 1    # 32 atoms, "16 cells, 32 atoms"
:goto 1
e
n<CR>               # "element set to N", C31N
:sel 1 2
:w doped.vasp       # "POSCAR is periodic in all directions"
```

POSCAR has no open direction: the vacuum along c is what separates the sheets.

## A cell by hand

```text session=water.xyz
:cell 10 10 12      # "c=12.000"
:cell 2.46 2.46 10 90 90 120   # "gamma=120.0"
:pbc ab             # "periodic along ab"
:supercell 1 1 2    # error "only periodic directions"
:cell off           # "cell removed"
```

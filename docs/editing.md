# Editing

Every change can be undone with `u` and redone with `Ctrl+R`.

## Operators and motions

As in vi, an operator takes a motion: the atoms from the cursor to where the
motion goes, in the order of the file.

| operator | meaning |
|---|---|
| `d` | delete |
| `c` | change element (opens `:element `) |
| `y` | yank (copy) |

| motion | atoms |
|---|---|
| `w` | the atom at the cursor (`3w`: three atoms from it) |
| `b` | the atom before the cursor |
| `$` | the cursor to the last atom |
| `^` or `0` | all before the cursor |
| `G`, `gg` | the cursor to the last (first) atom, or to atom N with a count |
| `)` | the rest of the molecule from the cursor |
| `(` | the atoms of the molecule before the cursor |
| `dd` `cc` `yy` | the atom at the cursor |

| object | atoms |
|---|---|
| `im` | the whole molecule |
| `is` | the group at the cursor (see below) |

Short forms: `x` = `dd`, `D` = `d$`, `C` = `c$`, `Y` = `yy`. `Delete` removes
the chosen atoms. Counts multiply: `2d3w` deletes six atoms.

```text session=ethane.xyz
:goto 3             # the first H
x                   # 7 atoms
u                   # 8 atoms
3x                  # 5 atoms
u
d$                  # 2 atoms
u
dim                 # 0 atoms
u                   # 8 atoms
```

### A group: `dis`

`dis` takes the atom at the cursor and everything that hangs on it, seen from
the neighbour chosen with `Space` (or from its only neighbour).

Methyl off ethane: choose the carbon that stays, go to the other one.

```text session=ethane.xyz
:goto 1
<Space>             # C1 stays
w                   # cursor on C2
dis                 # 4 atoms, "deleted 4 atom(s)"
```

A bond in a ring has no "side": `dis` then says so and does nothing.

## Changing elements

`e` asks for an element for the atom at the cursor. `:element` takes a list or
a range.

```text session=ethane.xyz
:goto 1
e
si<CR>              # "element set to Si"
:element cl 3-5     # "element set to Cl"
:2element ge        # a range in front of the command works as well
```

## Ranges

`:delete`, `:element`, `:fillh`, `:yank`, `:sel`, `:contract` and `:excise`
accept a range in front: atom numbers, `.` (cursor), `$` (last), `%` (all),
each with `+n` or `-n`.

```text session=ethane.xyz
:3,5delete          # 5 atoms
u
:%yank              # "yanked 8 atom(s)"
:.,$delete          # 0 atoms
u
```

A count before `:` writes the range for you: `3:` starts with `.,.+2`.

## Hydrogens

| keys | action |
|---|---|
| `a`, `3a` | add one, three H to the atom at the cursor |
| `A` | fill the free valences of the atom at the cursor |
| `:fillh all`, `:fillh 1-4` | fill all, or the listed atoms |

Filling works out the bond orders from the geometry first; see
[Limits](troubleshooting.md#hydrogens-and-bond-orders).

Water from a bare oxygen:

```text session=empty
:add O              # an element comes with its hydrogens, 3 atoms
dim                 # 0 atoms
:atom O 0 0 0       # a bare atom at x y z, 1 atoms
A                   # "added 2 H"
```

## Adding and replacing groups

`:add PIECE` bonds a piece to the atom at the cursor. A piece is an element
symbol or a [group name](reference.md#groups) such as `me`, `oh`, `ph`,
`cooh`.

While filling is on (the default, `:fill`):

- on an atom with no free valence, one of its hydrogens gives way;
- on a hydrogen, that hydrogen is replaced;
- a single element brings its own hydrogens.

`:replace PIECE` (key `r`) swaps atom B and everything on its side for the
piece. With nothing chosen and the cursor on an atom with one neighbour (a
hydrogen, say), that atom is B.

```text session=ethane.xyz
:goto 6             # a hydrogen
:replace oh         # ethanol, C2H6O, "replaced by OH"
u
:goto 6
:add me             # propane, 11 atoms
u
:sel 1 2            # A = C1, B = C2
:replace cl         # C2 and its H give way: CH3Cl, 5 atoms
```

## The draw tool

`i` switches between choosing and drawing. `gp` (or `:pal PIECE`) picks what is
drawn.

- `Enter` with nothing chosen places the piece at the middle of the view.
- With an atom chosen, the new piece is bonded to it and becomes the chosen
  atom, so repeated `Enter` grows a chain.
- A click on empty space does the same, pointing toward the click; a click on
  an atom chooses it.

Benzene from nothing:

```text session=empty
:pal ph             # "draw tool: Ph"
<CR>                # 12 atoms, C6H6
```

`Esc` lets the atoms go; a second `Esc` returns to choosing.

## Yank and paste

`y` copies, `p` puts the copies to the right of the structure as you see it
(`3p` three of them). The copies survive opening another file.

```text session=water.xyz
yim                 # "yanked 3 atom(s)"
p                   # a second water, 6 atoms
)                   # next molecule
:sel 1 4            # the two oxygens
```

## Repeat, undo

`.` repeats the last change made with keys, at the cursor. `5.` does it five
times. `u`, `Ctrl+Z` undo; `Ctrl+R`, `Ctrl+Y` redo; both take a count.

```text session=ethane.xyz
:goto 3
x                   # 7 atoms
.                   # 6 atoms
2u                  # 8 atoms
```

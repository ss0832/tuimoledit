# Reference

## Command line

```text
tuimoledit [OPTIONS] [FILE | -]
```

| option | meaning |
|---|---|
| `-o FILE`, `--output FILE` | where `:w` saves (default `<name>_edited.xyz`) |
| `--print_xyz` | write the result to standard output on exit |
| `--ascii` | start in the ASCII style |
| `--snapshot [WxH]` | print one view and exit (default 80x24, up to 1000x1000) |
| `--no-color` | no colours; the `NO_COLOR` variable does the same |
| `--` | what follows is a file name, even if it starts with `-` |
| `-h`, `--help` | help |
| `-V`, `--version` | version |

A file that does not exist, with a known extension, starts a new structure that
`:w` saves under that name.

The exit status is 0 on a normal end, 1 on an error, and 128 plus the signal
number if a signal stopped the program.

## Python

```python
import tuimoledit

status = tuimoledit.run(["molecule.xyz", "-o", "out.xyz"])
print(tuimoledit.find_binary())
```

`python -m tuimoledit molecule.xyz` works too.

## Keys in normal mode

A count in front repeats: `5j`, `3a`, `2u`, `12G`.

### View

| key | action |
|---|---|
| `h` `j` `k` `l`, arrows | turn |
| `z` `Z` | roll |
| `H` `J` `K` `L` | move |
| `+` `=` `-` | zoom |
| `f` | fit |
| `0` | first orientation, and fit |
| `s` | next style |
| `gl` | next kind of label |

### Cursor, search, choosing

| key | action |
|---|---|
| `w` `Tab`, `b` `Shift+Tab` | next, previous atom |
| `gg` `G` `^` `$` | first, last atom (`12G`: atom 12) |
| `(` `)` | previous, next molecule |
| `/` `?` | search forward, backward |
| `n` `N` `*` | again, the other way, the element at the cursor |
| `Space`, `Enter` | choose or let go (`Enter` places a piece while drawing) |
| `Esc` | let all go; with nothing chosen, leave the draw tool |

### Editing

| key | action |
|---|---|
| `d` `c` `y` + motion | delete, change element, yank |
| `dd` `cc` `yy` | the atom at the cursor |
| `x` `D` `C` `Y` | `dd`, `d$`, `c$`, `yy` |
| `Delete` | delete the chosen atoms |
| `p` | paste |
| `.` | repeat the last change |
| `u`, `Ctrl+Z` | undo |
| `Ctrl+R`, `Ctrl+Y` | redo |
| `e` `r` | element, replace a group (opens the prompt) |
| `a` `A` | add H, fill H |
| `i` `gp` | draw tool, pick what it places |

Motions: `w` `b` `$` `^` `0` `gg` `G` `(` `)`. Objects: `im` (molecule), `is`
(group). See [Editing](editing.md).

### Geometry, frames, files

| key | action |
|---|---|
| `[` `]`, `{` `}` | change the distance, angle or dihedral |
| `v` | type the value |
| `m` | which atoms move |
| `<` `>` | previous, next frame |
| `P` `B` | play, back and forth |
| `:` | command |
| `Ctrl+S` | save |
| `q`, `Ctrl+C` | quit |
| `F1` | help (`j` `k` `g` `G` `Space` `PageUp` `PageDown` scroll, other keys close) |

### In the prompt

| key | action |
|---|---|
| `Enter` | run |
| `Esc`, `Ctrl+C` | cancel |
| `Backspace` | delete a character; on an empty line, cancel |
| `Ctrl+W`, `Ctrl+U` | delete the word, the line |
| `Up`, `Down` | earlier and later lines |
| `Tab`, `Shift+Tab` | complete commands, names and files |

Pasted text goes into an open prompt. Outside a prompt it is ignored, so that
it cannot act as a string of commands.

## Commands

Atoms are numbered from 1. A `LIST` is numbers and ranges: `3`, `3-7`,
`1,4,9-12`, or separated by spaces. A command given more than it takes is
refused.

### Files and program

| command | effect |
|---|---|
| `:write [FILE]` (`:w`), `:w!` | save |
| `:wframe FILE` | save the frame shown |
| `:wq` | save and quit |
| `:x` (`:exit`) | save if changed, and quit |
| `:open FILE` (`:e`), `:open!` | open a file |
| `:quit` (`:q`), `:q!` | quit |
| `:help` | key list |

### Cursor, choosing, clipboard, history

| command | effect |
|---|---|
| `:12` | cursor to atom 12 |
| `:goto N` | the same |
| `:select LIST` (`:sel`) | choose up to four atoms |
| `:yank [LIST]` (`:y`) | copy |
| `:paste` (`:pu`, `:put`) | paste |
| `:undo`, `:redo` | undo, redo |

### Atoms

| command | effect |
|---|---|
| `:element SYMBOL [LIST]` (`:el`) | change element |
| `:add PIECE` | bond a piece to the atom at the cursor |
| `:atom EL x y z` | a bare atom at these coordinates (Å) |
| `:addh` (`:h`) | add one H |
| `:fillh [all \| LIST]` | fill free valences |
| `:delete [LIST]` (`:del`, `:d`) | delete |
| `:replace PIECE` (`:r`) | replace atom B's side |
| `:palette PIECE` (`:pal`) | choose what the draw tool places, and draw |
| `:draw`, `:choose` | switch the tool |
| `:fill [on \| off]` | fill new atoms with hydrogens |
| `:charge Q` | total charge |
| `:mult M` | spin multiplicity |

### Geometry

| command | effect |
|---|---|
| `:dist [a b] X` | distance, Å |
| `:angle [a b c] X` | angle, degrees |
| `:dihedral [a b c d] X` | dihedral, degrees |
| `:value [atoms] X` | whichever fits the number of atoms |
| `:mode` | which atoms move |

### Bridges and ligands

| command | effect |
|---|---|
| `:insert [linker]` | into the bond A-B |
| `:contract [LIST] [linker]` (`:resize`) | remove or swap a linker |
| `:excise [LIST] [single \| double \| triple]` | remove and join |
| `:ligand [LIGAND ...] [geom=] [vacant=] [metal=] [remove=]` | exchange ligands |

### Periodic cell

| command | effect |
|---|---|
| `:cell [off \| a \| a b c \| a b c α β γ \| 9 numbers]` | show or set |
| `:pbc [on \| off \| letters of abc]` | periodic directions |
| `:wrap`, `:unwrap` | into the cell, molecules whole |
| `:supercell na nb nc` | repeat |

### View and frames

| command | effect |
|---|---|
| `:set ...` | settings, below; `:set` alone shows them |
| `:rotate x\|y\|z DEG` (`:rot`) | turn |
| `:zoom F` | zoom by 0.01 to 100 |
| `:fit`, `:reset` | fit; first orientation and fit |
| `:frame N` | show frame N |
| `:play`, `:stop` | animate |
| `:fps N` | frames a second |

### Lists

| command | shows |
|---|---|
| `:groups` | group names |
| `:linkers` | linker names |
| `:ligands` | ligand names |

### Settings

`:set style=ball|space|ascii labels=full|element|number|none color nocolor
fill nofill axes noaxes bounce nobounce fps=N`

## Ranges

`n`, `.` (cursor), `$` (last), each with `+n`/`-n`; two addresses joined by a
comma; `%` for all. Accepted by `:delete`, `:element`, `:fillh`, `:select`,
`:contract`, `:excise` and `:yank`. A range alone moves the cursor to its end.

## Groups

For `:add`, `:replace`, `:pal`. Element symbols work as well.

| name | group | name | group |
|---|---|---|---|
| `h` `f` `cl` `br` `i` | single atoms | `cho` | CHO |
| `me` | CH3 | `ac` | COCH3 |
| `et` | C2H5 | `cooh` | COOH |
| `ipr` | isopropyl | `coome` | COOCH3 |
| `tbu` | tert-butyl | `conh2` | CONH2 |
| `vinyl` | CH=CH2 | `cf3` | CF3 |
| `ethynyl` | C≡CH | `sh` | SH |
| `ph` | phenyl | `sme` | SCH3 |
| `oh` | OH | `so3h` | SO3H |
| `ome` | OCH3 | `sime3` | Si(CH3)3 |
| `nh2` | NH2 | `cn` | CN |
| `nme2` | N(CH3)2 | `no2` | NO2 |

Where a name is also an element symbol written with a capital (`:add Ac`), the
element is meant; write group names in lower case.

## Linkers

`ch2` `ch2ch2` `propylene` `o` `s` `nh` `nme` `co` `coo` `conh` `so2` `sime2`
`vinylene` (trans) `zvinylene` (cis) `ethynylene` `azo` `phenylene` (para)
`mphenylene` `ophenylene`

## Ligands

`nh3` `h2o` `co` `cn` `f` `cl` `br` `i` `h` `oh` `ome` `me` `ph` `py` `mecn`
`no` `n2` `pme3` `pph3`, and with two donor atoms `en` `bpy` `acac` `ox`.

## Common messages

| message | meaning |
|---|---|
| `choose 2, 3 or 4 atoms first` | nothing to measure or change yet |
| `nothing yanked (y)` | `p` before `y` |
| `choose the two bonded atoms A and B` | `:insert` needs them |
| `the bond is part of a ring ...` | that side cannot be cut off |
| `multiplicity N does not fit the number of electrons` | odd and even do not match |
| `X exists: add ! to overwrite` | use `:w!` |
| `unsaved changes: ...` | save, or use `!` |
| `pasted text ignored ...` | open `:` or `/` first |
| `no atoms found`, `line N: ...` | the file could not be read |

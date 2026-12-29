# Viewing and choosing atoms

## The view

| keys | action |
|---|---|
| `h` `j` `k` `l` or arrows | turn by 10 degrees |
| `z` `Z` | roll about the line of sight |
| `H` `J` `K` `L` | move the picture |
| `+` (or `=`) `-` | zoom in, out |
| `f` | fit the structure to the window |
| `0` | first orientation, and fit |
| `s` | style: ball and stick, space filling, ASCII |
| `gl` | labels: element and number, element, number, none |

A count repeats: `9l` turns by 90 degrees.

The same from the command line:

```text session=ethane.xyz
:rotate x 90        # turn about the horizontal axis
:rotate z -30
:zoom 1.5
:fit
:reset              # first orientation, and fit
:set style=space labels=none
:set                # "style=space labels=none axes color fill nobounce fps=10"
:set style=ball labels=full nocolor noaxes
:set color axes
```

Structures with more than 200 atoms start without labels.

## The cursor

One atom is the cursor: keys that act on "an atom" act on it, and it is drawn
highlighted.

| keys | action |
|---|---|
| `w` or `Tab`, `b` or `Shift+Tab` | next, previous atom |
| `gg`, `G`, `12G` | first atom, last atom, atom 12 |
| `^`, `$` | first, last atom |
| `(`, `)` | previous, next molecule |
| `:12` or `:goto 12` | atom 12 |

## Searching

`/` searches forward and `?` backward, for an element (`/Cl`), a label (`/C12`)
or a number (`/12`). `n` repeats, `N` goes the other way, `*` searches for the
element under the cursor.

```text session=ethane.xyz
/H                  # "/H  [1/6]"
n                   # "/H  [2/6]"
*                   # "/H  [3/6]"
/C2                 # "/C2  [1/1]"
:12                 # error "bad address"
/Xx                 # error "bad pattern"
```

## Choosing up to four atoms

Distances, angles, dihedrals, `:replace` and the linker commands work on chosen
atoms, lettered **A B C D** in the order chosen.

- `Space` chooses the atom at the cursor, or lets it go.
- `Esc` lets all go.
- `:sel 3 1 2` chooses atoms 3, 1 and 2 as A, B and C.

```text session=ethane.xyz
<Space>             # A = C1
w
<Space>             # B = C2; the panel shows the distance
<Esc>
:sel 3 1 2 6        # measure 180.00
```

## Mouse

| action | effect |
|---|---|
| click an atom | choose it, or let it go |
| drag with the left button | turn |
| drag with another button, or Shift + left | move |
| wheel | zoom |

With the [draw tool](editing.md#the-draw-tool), a click places atoms.

## Frames (trajectories)

A file with several structures (multi-frame xyz, sdf, mol2, pdb models, cif
blocks) is a list of frames.

| keys | command | action |
|---|---|---|
| `<` `>` | `:frame 3` | previous, next; a given frame |
| `P` | `:play` `:stop` | play |
| `B` | `:set bounce` | play back and forth |
| | `:fps 20` | speed, 0.5 to 60 frames a second |

```text session=scan.xyz
>                   # frame 2 of 3
>                   # frame 3
<                   # frame 2
:frame 3
:sel 1 2            # measure 1.10
:fps 20
:play               # Esc or :stop ends it
:stop
```

Editing acts on the frame shown, and stops playback. `:w` saves all frames,
`:wframe FILE` only the one shown.

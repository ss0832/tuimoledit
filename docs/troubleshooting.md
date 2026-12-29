# Limits and troubleshooting

## The terminal

| what you see | what to do |
|---|---|
| boxes or question marks instead of the structure | the font has no braille: use `--ascii` |
| wrong or no colours | `--no-color`, or set `NO_COLOR` |
| `no terminal (use --print_xyz ...)` | the output is a pipe; use `--print_xyz` or `--snapshot` |
| the side panel is missing | make the window wider (at least 70 columns) |
| clicks do nothing | the terminal does not send mouse events; the keys do everything except placing by click |
| `Alt` + a key acts like `Esc` then the key | that is how terminals send it |
| the program stops responding | press `Ctrl+C`: after two seconds of work it ends the program and gives the terminal back; unsaved changes are lost (Linux and macOS; on Windows close the window) |

## Bonds

Bonds shown on the screen are not read from files. They are found from the distances between atoms,
so a badly strained structure may show a bond too many or too few, and metal
complexes may be connected differently from how you would draw them.

## Hydrogens and bond orders

Filling hydrogens first estimates which bonds are double or triple, from the
heavy atoms together: lengths, angles and what each valence allows (a Kekulé
structure). It works well for ordinary organic molecules: pyrrole gets its
N-H, an amide keeps a single C-N, carbon monoxide gets no hydrogen.

It is still an estimate from geometry, without charges. Check the result, above
all for:

- which nitrogen of a large ring carries the H (porphine);
- strongly delocalised or zwitterionic rings (squaric acid, mesoionic
  compounds);
- ions: the total charge is not used to place hydrogens.

mol and mol2 files are written with the same bond orders; a mol or sdf file whose
atoms were not touched keeps its own.

## Idealized geometry

Added groups, linkers and ligands get standard lengths and angles. They may
clash with what is already there. Nothing is optimized.

## Size

About 1000 atoms stay responsive. Labels start hidden above 200 atoms.
`:supercell` makes at most 20000 atoms, and one paste at most 100 copies. Undo
keeps a bounded history, shorter for very large structures.

## Numbers

Coordinates and cells up to 9,999,999 Å. PDB holds three decimals and fixed
columns; what does not fit is refused.

## Reporting a problem

Give the version (`tuimoledit --version`), the input file if you can, and the
keys or commands that led to it.

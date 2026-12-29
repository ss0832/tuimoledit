# Distances, angles, dihedrals

Choose 2, 3 or 4 atoms. The side panel shows the distance, the angle A-B-C or
the dihedral A-B-C-D.

| keys | step (small, large) |
|---|---|
| `[` `]`, `{` `}` with 2 atoms | 0.05 Å, 0.25 Å |
| with 3 atoms | 2°, 10° |
| with 4 atoms | 5°, 30° |

`v` puts the present value into a prompt for you to overwrite. The commands
`:dist`, `:angle` and `:dihedral` set a value, on the chosen atoms or on atoms
listed before the value. `:value` does the same for whichever number of atoms
is chosen.

```text session=ethane.xyz
:sel 3 1 2 6        # H-C-C-H, measure 180.00
]                   # "dihedral -175.000"
}                   # "dihedral -145.000"
:dihedral 60        # measure 60.00
:dist 1 2 1.60      # choose and set in one go, "distance 1.600"
:angle 3 1 2 112    # "angle 112.000"
```

Distances may be set from 0.1 to 1000 Å and angles from 0° to 180°.

## What moves

By default the fragment on the side of the last atom moves as a rigid body and
the rest stays. `m` (or `:mode`) steps through the choices:

| atoms | modes |
|---|---|
| 2 | fragment of B, atom B, both fragments, both atoms |
| 3 | fragment of C, atom C, fragment of A, atom A, both fragments |
| 4 | side of C, atom D, side of B, both sides |

```text session=ethane.xyz
:sel 1 2
m                   # "moves: atom B"
]                   # only C2 moves, "distance 1.580"
u
m                   # "moves: both fragments"
]                   # the two methyls move apart equally
```

When a fragment cannot be cut off (the atoms are in a ring, say), only the atom
itself moves, and the status line says so.

```text session=empty
:pal ph
<CR>
:sel 1 2
]                   # "the atom alone moves"
```

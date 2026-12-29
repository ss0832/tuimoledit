# Getting started

## Install

```sh
pip install tuimoledit      # from PyPI; the wheel carries the program
cargo install tuimoledit    # from crates.io; needs Rust 1.89 or newer
cargo install --path .      # from a checkout of the source
```

The wheels for Linux are built for manylinux2014 (x86_64 and aarch64).

## Start

```sh
tuimoledit water.xyz               # open a file
tuimoledit water.xyz -o new.xyz    # choose where :w saves
tuimoledit                         # start with nothing
```

Without `-o`, `:w` saves next to the input as `<name>_edited.xyz`, so the input
is not overwritten by accident.

The program needs a terminal that draws Unicode braille. If yours does not,
start it with `--ascii`.

## The screen

`tuimoledit ethane.xyz` in a terminal of 92 by 24 characters:

```text screen=ethane.xyz size=92x24
┌ tuimoledit - ethane.xyz ───────────────────────────────┐┌────────────────────────────────┐
│                                                        ││C2H6                            │
│                                                        ││8 atoms, 7 bonds                │
│                                                        ││                                │
│              H3                                        ││tool: choose                    │
│              ⠸⡀                                        ││                                │
│               ⢱                                        ││cursor C1                       │
│                ⢇                        H7             ││  -0.7650    0.0000    0.0000   │
│                ⠘⡄                      ⡰⠁              ││bonded: C2 H3 H4 H5             │
│                 ⢱                    ⢀⠜                ││                                │
│                  ⢇                  ⢠⠊                 ││ethane, staggered               │
│                 ⡠C1⠉⠉⠉⠉⠉⠉⠉⠉⠉⠉⠉⠉⠉⠉⠉⠉⠉C2                 ││                                │
│                ⡔⠁                    ⢇                 ││                                │
│              ⢀⠎                      ⠘⡄                ││                                │
│       y      H4                       ⢱                ││                                │
│       ⢰                                ⢇               ││                                │
│       ⢸                                ⠈⡆              ││                                │
│       z⠤⠤⠤⠤⠄ x                          H6             ││                                │
│                                                        ││                                │
│                                                        ││                                │
│                                                        ││                                │
└────────────────────────────────────────────────────────┘└────────────────────────────────┘
F1 for help
 F1:help  ::command  /:search  d c y:edit  .:repeat  u:undo  q:quit
```

- **Left**: the structure. The title shows the file name, and `[modified]`
  after a change. The small x, y, z axes turn with the view.
- **Right**: formula, atom and bond counts, the tool in use, and the atom at
  the **cursor** (where keys such as `dd` or `e` act) with its coordinates in Å
  and its neighbours. Chosen atoms appear here too. The panel is hidden when
  the window is narrow.
- **Status line**: what the last key or command did, or why it did nothing.
- **Bottom line**: a key reminder, or the `:` `/` `?` prompt. Keys typed so far,
  such as `2d`, show at the right end.

Press `F1` for the key list and `q` to quit.

## A first session

Water with a wider angle and longer bonds. Start with `tuimoledit water.xyz`.

Choose the atoms H, O, H in that order (atoms are numbered from 1; here 1 is
the oxygen), then set the angle:

```text session=water.xyz
:sel 2 1 3          # measure 104.48
:angle 109.5        # "angle 109.500"
```

Now choose one O-H bond and set its length, then the other:

```text session=continue
:sel 1 2            # A = O1, B = H2
:dist 1.00          # "distance 1.000"
:sel 1 3
:dist 1.00          # "distance 1.000"
:sel 2 1 3          # measure 109.50
:w water_wide.xyz   # "saved 1 frame(s) to water_wide.xyz"
```

The saved file:

```text file=water_wide.xyz
3
water (edited with tuimoledit)
O      0.0000000000     0.0000000000     0.1173000000
H      0.0000000000     0.7905818483    -0.4950563841
H      0.0000000000    -0.8411341787    -0.4235264910
```

`q` quits. If there are unsaved changes it says so first; a second `q` drops
them.

Next: [choosing atoms](viewing.md), [editing](editing.md).

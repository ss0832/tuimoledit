# tuimoledit documentation

| page | what it covers |
|---|---|
| [Getting started](getting-started.md) | install, start, the screen, a first edit |
| [Viewing and choosing atoms](viewing.md) | rotate, zoom, styles, labels, mouse, search, frames |
| [Editing](editing.md) | delete, change, add, replace, draw, yank and paste, undo |
| [Distances, angles, dihedrals](geometry.md) | read and set them, choose what moves |
| [Files](files.md) | formats, saving, what is kept, pipes, snapshots |
| [Periodic structures](periodic.md) | cells, wrapping, supercells |
| [Bridges and ligands](bridges-and-ligands.md) | linkers and metal complexes |
| [Worked examples](examples.md) | complete tasks from start to saved file |
| [Reference](reference.md) | every key, command, name, option and message |
| [Limits and troubleshooting](troubleshooting.md) | what can go wrong and why |

The sample input files are in [examples/](examples).

## How to read the examples

Blocks like the one below are typed into the running program, one line after
another. The file they start from is named above the block.

Start with `tuimoledit water.xyz`:

```text session=water.xyz
:sel 2 1 3          # measure 104.48
:angle 109.5        # "angle 109.500"
u                   # "undone"
```

- A line that starts with `:`, `/` or `?` ends with Enter.
- `<Space>`, `<CR>` (Enter), `<Esc>`, `<Tab>` and `<C-r>` (Ctrl+R) are single keys.
- Everything else is typed as it is: `dd` is the key `d` twice.
- After `#` comes what you should see. `"..."` is the status line (the second
  line from the bottom), `measure` the distance or angle shown in the side
  panel, `9 atoms` the size of the structure. Other words are explanation.

These blocks, the screen pictures, the snapshots and the saved files shown are
checked by the test suite (`tests/docs.rs`), so they show what the program
does. After a change of the display, `DOCS_UPDATE=1 cargo test --test docs`
rewrites the pictures and files.

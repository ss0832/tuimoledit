# Worked examples

Each example is complete: start, type, save. The sample files are in
[examples/](examples).

## 1. Ethanol from nothing

`tuimoledit`

```text session=empty
:add me             # methane, CH4
:add me             # ethane, C2H6
:goto 6             # one of the new hydrogens
:add oh             # ethanol, C2H6O
:w ethanol.xyz      # "saved 1 frame(s) to ethanol.xyz"
```

## 2. Toluene and phenol from benzene

`tuimoledit`

```text session=empty
:pal ph
<CR>                # benzene, C6H6
<Esc>
<Esc>               # back to choosing
:goto 7             # a hydrogen
:replace me         # toluene, C7H8
:w toluene.xyz
u
:goto 7
:replace oh         # phenol, C6H6O
:w phenol.xyz
```

## 3. Eclipsed and staggered ethane

`tuimoledit ethane.xyz`

```text session=ethane.xyz
:sel 3 1 2 6        # H-C-C-H, measure 180.00
:w staggered.xyz
:dihedral 120       # measure 120.00
:w eclipsed.xyz
```

## 4. A series of bond lengths

`tuimoledit water.xyz`. Stretch one O-H bond and save each step.

```text session=water.xyz
:sel 1 2
:dist 0.9
:w oh090.xyz
:dist 1.1
:w oh110.xyz
:dist 1.3
:w oh130.xyz        # "saved 1 frame(s) to oh130.xyz"
```

## 5. From a Gaussian input to a new one

`tuimoledit water_opt.gjf -o water_long.gjf`. The route line, the freeze flags
and the ModRedundant section are kept.

```text session=water_opt.gjf
:sel 1 2
:dist 1.1
:w water_long.gjf   # "check atom numbers used elsewhere in the input"
```

## 6. An ether from an alkane

`tuimoledit ethane.xyz`

```text session=ethane.xyz
:add me             # propane, C3H8
:sel 1 2
:insert o           # ethyl methyl ether, C3H8O
:sel 1 2
```

## 7. Cisplatin

`tuimoledit`

```text session=empty
:atom Pt 0 0 0
:ligand geom=square cl cl nh3 nh3   # Cl2H6N2Pt
:charge 0           # "charge 0, multiplicity 1"
:w cisplatin.xyz
```

## 8. A nitrogen-doped graphene supercell as POSCAR

`tuimoledit graphene.xyz`

```text session=graphene.xyz
:supercell 3 3 1    # 18 atoms
:goto 1
:element n          # C17N
:w POSCAR           # "POSCAR is periodic in all directions"
```

## 9. Looking at a scan

`tuimoledit scan.xyz`: choose two atoms once and step through the frames.

```text session=scan.xyz
:sel 1 2            # measure 0.70
>                   # measure 0.90
>                   # measure 1.10
```

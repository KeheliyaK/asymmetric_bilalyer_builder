# asym_builder — clean v2 asymmetric bilayer builder

Build a DPPC-upper / DOPC-lower asymmetric bilayer from two separately
equilibrated pure symmetric bilayers.

## What it does, in plain English

You give it two `.gro` files: a pure DPPC bilayer and a pure DOPC bilayer,
each already equilibrated at its own area-per-lipid (so the XY box sizes
will generally differ). It does the following four things:

1. **Separate.** Each input bilayer is split into its upper and lower leaflet
   files (lipids + the waters that belong with that side).
2. **Trim.** The leaflet with the larger XY area is trimmed to fit inside
   the smaller leaflet's XY footprint, while keeping the source area-per-lipid.
3. **Stack.** The DPPC upper leaflet is placed above the DOPC lower leaflet
   at a target phosphate-to-phosphate (P-P) thickness (default 3.7 nm).
4. **Sort.** Residues in the final file are written in the order
   `DPPC -> DOPC -> TIP3`, ready for `gmx grompp`.

At every stage the pipeline prints a uniformly formatted report so you can
sanity-check the box, atom counts, mean P-Z, and APL per leaflet.

## Assumptions

- Force field: **CHARMM36 all-atom** (DPPC = 130 atoms/res, DOPC = 138 atoms/res).
- Water: **TIP3** only (oxygen named `OH2`, `OW`, or `O`).
- **Bilayer normal is Z.**
- The two input bilayers are **pure** and **equilibrated symmetric** at their
  own equilibrium APL.
- Velocities are **discarded** throughout. NVT regenerates them via
  `gen-vel = yes`.

## File layout

```
asym_builder/
    __init__.py
    utils.py               shared helpers (report_state, P-finder, water-O finder, ...)
    separate_leaflets.py   geometric leaflet split via LeafletFinder
    autotrim.py            trim the larger leaflet to the smaller's XY box
    merge_and_sort.py      stack at target P-P thickness, sort, final report
    build_asymmetric.py    orchestrator running all four stages
    README.md              this file
output/                    where every .gro produced by the pipeline lands
gro_files/                 input symmetric bilayers (DPPC.gro, DOPC.gro)
```

## How to run

The simplest way — full pipeline with defaults:

```
python -m asym_builder.build_asymmetric
```

That uses `gro_files/DPPC.gro` and `gro_files/DOPC.gro` and writes everything
to `output/`. Override any of those:

```
python -m asym_builder.build_asymmetric --dppc path/to/dppc.gro --dopc path/to/dopc.gro \
                                        --outdir output --thickness 3.7
```

Each stage is also runnable on its own:

```
python -m asym_builder.separate_leaflets -i gro_files/DPPC.gro --outdir output
python -m asym_builder.separate_leaflets -i gro_files/DOPC.gro --outdir output
python -m asym_builder.autotrim output/DPPC_upper.gro output/DOPC_lower.gro --outdir output
python -m asym_builder.merge_and_sort output/DPPC_upper.gro output/trimmed_dopc.gro \
       --thickness 3.7 --merged output/merged_dppc_dopc.gro --sorted output/dppc_dopc_sorted.gro
```

## What each report block means

Every printed `[report]` block has the same shape:

```
[report] <stage label>
  box (nm)  : Lx x Ly x Lz       <- box dimensions (nm)
  area (nm2): Lx*Ly               <- XY area (nm^2)
  total atoms: ...
  DPPC  : N=..., APL=... nm2, mean P-Z=... A
  DOPC  : N=..., APL=... nm2, mean P-Z=... A
  TIP3  : N=...
```

What to look at:

- **APL** for each lipid = area / N_lipids. After separation it should be the
  source's per-leaflet APL. After trim it should still be (approximately)
  that source APL — drift > 1% is a warning.
- **mean P-Z** for each lipid tells you where the bilayer sits along the
  membrane normal. After the final merge, the difference between the upper
  and lower means is exactly the target P-P thickness.
- **box** tells you which leaflet is the reference. After trim, both
  leaflets feeding the merge share the same XY box.
- **total atoms** must conserve through the merge -> sort step (the pipeline
  asserts this).

You will also see stage-specific lines, all tagged so you can grep:

- `[separate]` — leaflet split via `MDAnalysis.analysis.leaflet.LeafletFinder`.
  Reports the `optimize_cutoff` suggestion and which value it actually used.
- `[trim]` — number of PBC-split residues unwrapped, lipids selected,
  waters selected, residues that needed a rigid translation, and a check
  that all kept residue COGs lie inside the new box.
- `[merge]` — mean P-Z per leaflet, target Z planes, and the shifts applied.
- `[sort]` — final ordering and atom-count conservation.
- `[report]` — uniform per-stage report block.
- `[warn]` — every warning is tagged so it stands out in the log.

## Downstream workflow

The output `output/dppc_dopc_sorted.gro` is ready for:

```
gmx grompp -f em.mdp   ...  -c output/dppc_dopc_sorted.gro -o em.tpr
gmx mdrun  -deffnm em
gmx grompp -f nvt.mdp  ...     # set 'gen-vel = yes' in nvt.mdp
gmx mdrun  -deffnm nvt
gmx grompp -f npt.mdp  ...
gmx mdrun  -deffnm npt
gmx grompp -f md.mdp   ...     # production
gmx mdrun  -deffnm md
```

Velocities being absent is expected — NVT regenerates them.

## Dependencies

Python 3.9+, `MDAnalysis`, `numpy`. Nothing else.

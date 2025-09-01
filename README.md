# Asymmetric Bilayer Builder (DPPC↑ / DOPC↓)

This toolkit preserves your **original methods and process** while adding clean CLIs and a one-click builder. It constructs a DPPC↑ / DOPC↓ asymmetric bilayer from two *pure, symmetric* bilayers.

## What’s included

- `code_lib/separate_leaflets.py`
  - **Method:** Lipids split by `resid` halves (Upper = 1..N/2; Lower = N/2+1..N).  
    Waters (`TIP3`) assigned by **Z mid-plane** from headgroup **P** atoms.  
    **Implementation:** Writes each leaflet via `MDAnalysis.Merge(...)` (new Universe per leaflet).
- `code_lib/autotrim.py`
  - **Method:** Pick **smaller XY** leaflet as reference; trim the other to **preserve source APL**.  
    Lipids chosen by **COG-inside** on source torus; if insufficient, **nearest-outside** by toroidal distance.  
    **Waters:** **two-stage keep** — (a) residue **COG-inside** on source torus → (b) **O-atom inside** (no wrap).  
    **New (final change):** **Lipid post-filter** — after selection, **drop any lipid** whose **COG is outside** `[0,Lx_ref)×[0,Ly_ref)` (no wrap). Prints how many residues were dropped and warns that APL may drift if N_final < N_target.
- `code_lib/merge_and_sort.py`
  - **Method:** Merge two leaflets at target **P–P thickness** (default **3.7 nm**), **sort order** = `DPPC → DOPC → TIP3`, and report **counts** + **APL per leaflet** (DOPC=lower, DPPC=upper).
- `build_asymmetric.py`
  - **One-click builder**. Uses **in-file defaults**; if run with **no arguments**, it executes using those defaults. Also supports CLI flags.

## Assumptions

- Water = **TIP3** only.  
- **DPPC = Upper**, **DOPC = Lower**.  
- Rectangular PBC; XY from `.gro` box.  
- Sorting order (`DPPC → DOPC → TIP3`) is enforced in the final system.

> **Velocity note:** Because `separate_leaflets.py` and `autotrim.py` write via `MDAnalysis.Merge(...)`, the output Universes are newly constructed; velocities typically won’t be retained in those intermediate `.gro` files. The final `merge_and_sort.py` will only preserve velocities if they are present in its inputs.

## Typical pipeline

```bash
# 1) Separate each pure symmetric bilayer
python code_lib/separate_leaflets.py -i heavy_data_no_git/input/dppc.gro --out-upper out/DPPC_upper.gro --out-lower out/DPPC_lower.gro
python code_lib/separate_leaflets.py -i heavy_data_no_git/input/dopc_20_bar.gro --out-upper out/DOPC_upper.gro --out-lower out/DOPC_lower.gro

# 2) Autotrim (reference = smaller XY; preserve source APL)
python code_lib/autotrim.py out/DPPC_upper.gro out/DOPC_lower.gro --outdir out
# -> writes: out/trimmed_cog_target_dppc.gro (or dopc.gro, depending on which was trimmed)

# 3) Merge + sort + report
python code_lib/merge_and_sort.py out/trimmed_cog_target_dppc.gro out/trimmed_cog_target_dopc.gro --thickness 3.7 --merged out/merged_dppc_dopc.gro --sorted out/dppc_dopc_sorted.gro
```

## One-click build (PyCharm ▶)

Open `build_asymmetric.py`, update the **in-file defaults** at the top if needed:

```python
dppc_gro = "heavy_data_no_git/input/dppc.gro"
dopc_gro = "heavy_data_no_git/input/dopc_20_bar.gro"
outdir   = "heavy_data_no_git/output"
# RUN_WITH_DEFAULTS_WHEN_NO_ARGS = True  (already set)
```

Then just **Run ▶**. With no CLI args, it prints:
```
[run] No CLI args detected → using in-file defaults.
```
and executes the full pipeline.

You can still override via CLI:
```bash
python build_asymmetric.py --dppc path/to/dppc.gro --dopc path/to/dopc.gro --outdir out --thickness 3.7
```

## Outputs

- `out/DPPC_upper.gro`, `out/DPPC_lower.gro`, `out/DOPC_upper.gro`, `out/DOPC_lower.gro`
- `out/trimmed_cog_target_dppc.gro` and/or `out/trimmed_cog_target_dopc.gro`
- `out/merged_dppc_dopc.gro`, `out/dppc_dopc_sorted.gro`
- Console report: molecule counts and APL per leaflet.

## Method details (concise)

- **Separation:**  
  Lipids by `resid` halves (non-geometric); waters by **mid-plane** (mean Z of P atoms in each leaflet).  
  Implementation uses `MDAnalysis.Merge(...)` to build per-leaflet Universes for writing.

- **Autotrim:**  
  - Reference: leaflet with **smaller XY area**.  
  - Enforce **N_target ≈ (area_ref / APL_source)** (clamped).  
  - Lipids: **COG-inside** on torus; if not enough, **nearest outside** via toroidal distance.  
  - Waters: **COG-inside** (torus) → **O-atom inside** (no wrap).  
  - **New:** **Lipid post-filter** (no wrap) — removes any selected lipid whose COG is outside the reference rectangle; prints the number removed and notes possible **APL drift** if `N_final < N_target`.

- **Merge & sort:**  
  Aligns P-atom mean Zs to reach target **P–P thickness**; sorts `DPPC → DOPC → TIP3`; reports **counts** + **APL per leaflet** (DOPC lower, DPPC upper).

## Troubleshooting

- **“Can’t operate on objects from different Universes”**  
  Avoid adding (`+`) AtomGroups from different Universes. We use `Merge(...)` to build new Universes for writing outputs, so this shouldn’t occur with the provided scripts.

- **A DOPC is far outside XY**  
  The **lipid post-filter** in `autotrim.py` removes any selected lipid whose COG is outside `[0,Lx_ref)×[0,Ly_ref)` (no wrap). If you prefer to *wrap-in* instead of removing (to preserve APL exactly), replace the post-filter with a wrap-in step.

- **APL deviates after autotrim**  
  This can happen **by design** if the lipid post-filter removes residues after enforcing `N_target`. If exact APL preservation is critical, disable the post-filter or adjust `N_target`.

## Dependencies

- Python 3.9+  
- `MDAnalysis`, `numpy`

```bash
pip install MDAnalysis numpy
```

## Change log (this revision)

- Added **CLI wrappers**; methods/logic unchanged.  
- `build_asymmetric.py`: **zero-args default run** via in-file defaults.  
- `autotrim.py`: added **lipid post-filter** (COG outside → drop; no wrap).  
- `separate_leaflets.py`: uses your **original** `Merge(...)` approach for outputs.  
- `merge_and_sort.py`: unchanged in method; prints counts + APL and enforces sort order.

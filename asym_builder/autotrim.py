"""Trim one leaflet to fit the XY box of another, preserving source APL.

Pipeline behavior:

1. Auto-detect which input file has the smaller XY area; that is the reference.
   The other file becomes the "trim source" — we cut a sub-rectangle out of it
   that has the reference's XY footprint.

2. Source APL is preserved by setting N_target = round(area_ref / apl_source),
   clamped to [1, N_source].

3. Lipid selection:
   - Compute each lipid residue's wrapped COG on the source torus.
   - "Inside" = wrapped COG in [0, Lx_ref) x [0, Ly_ref).
   - If we have at least N_target inside residues, prefer those nearest the
     rectangle center (so the trimmed patch is spatially uniform).
   - Otherwise fill from outside, ascending toroidal distance to the rectangle.

4. Water selection: same wrapped-COG-in-rect criterion. No oxygen-only
   post-filter; instead we rigidly translate the residue into the new box
   (see step 5).

5. Rigid translation into the new box. The big v1 bug was: residues whose
   *wrapped* COG was inside but whose *raw* Cartesian COG was outside ended
   up physically outside the new (smaller) box after Merge. v1 patched that
   by deleting them, which dropped APL. We instead shift every selected
   residue by integer multiples of (Lx_src, Ly_src) so that all atoms end
   up inside [0, Lx_ref) x [0, Ly_ref). This translates the residue as a
   rigid body; bonds are preserved.

6. The merged Universe takes the reference's XY dimensions and the source's
   Z dimension (which is the leaflet's water column).
"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import List, Optional, Tuple

import numpy as np
import MDAnalysis as mda

from asym_builder.utils import (
    residue_cog_xy_nm,
    translate_residue_into_rect,
    unwrap_residue_xy,
    report_state,
)


WATER_RESNAME = "TIP3"
AREA_MATCH_TOL = 0.01  # 1% relative tolerance: skip trim if areas already match


# ---------------------------------------------------------------------------
# Small geometry helpers (toroidal distance to a rectangle anchored at origin)
# ---------------------------------------------------------------------------
def _torus_dist_1d(x: float, L: float, a: float, b: float) -> float:
    """Distance from x (mod L) to interval [a, b] under PBC of period L."""
    x = x % L
    if a <= x <= b:
        return 0.0
    if x < a:
        return min(a - x, x + (L - b))
    return min(x - b, (L - x) + a)


def _torus_dist_to_rect(pt_xy_nm: Tuple[float, float],
                        Lx_src: float, Ly_src: float,
                        Lx_ref: float, Ly_ref: float) -> float:
    dx = _torus_dist_1d(pt_xy_nm[0], Lx_src, 0.0, Lx_ref)
    dy = _torus_dist_1d(pt_xy_nm[1], Ly_src, 0.0, Ly_ref)
    return float(np.hypot(dx, dy))


def _box_xy_nm(u: mda.Universe) -> Tuple[float, float]:
    return float(u.dimensions[0]) / 10.0, float(u.dimensions[1]) / 10.0


def _detect_lipid_resname(u: mda.Universe) -> str:
    resnames = sorted({r.resname for r in u.residues if r.resname != WATER_RESNAME})
    if len(resnames) != 1:
        raise ValueError(
            f"[trim] Expected exactly one lipid type per leaflet; found: {resnames}"
        )
    return resnames[0]


# ---------------------------------------------------------------------------
# Lipid selection on the torus
# ---------------------------------------------------------------------------
def _select_lipid_residues(lipid_atoms: mda.AtomGroup,
                           Lx_src: float, Ly_src: float,
                           Lx_ref: float, Ly_ref: float,
                           N_target: int) -> List:
    """Return a list of lipid residues sized N_target.

    Prefers residues whose wrapped COG is inside the reference rectangle and,
    when there are extras, picks those nearest the rectangle center.
    Otherwise fills from outside by toroidal distance.
    """
    residues = list(lipid_atoms.residues)
    cogs_nm = np.array([residue_cog_xy_nm(res) for res in residues])
    wrapped = np.column_stack([cogs_nm[:, 0] % Lx_src, cogs_nm[:, 1] % Ly_src])

    inside = (wrapped[:, 0] < Lx_ref) & (wrapped[:, 1] < Ly_ref)
    inside_idx = np.where(inside)[0]
    outside_idx = np.where(~inside)[0]

    print(f"[trim]   lipid residues inside rect (wrapped COG): {inside_idx.size} / {len(residues)}")

    if inside_idx.size >= N_target:
        # Prefer residues nearer the rectangle center for spatial uniformity.
        center = np.array([Lx_ref * 0.5, Ly_ref * 0.5])
        d_center = np.linalg.norm(wrapped[inside_idx] - center, axis=1)
        order = np.argsort(d_center)
        chosen_idx = inside_idx[order[:N_target]]
    else:
        # Fill from nearest outside.
        if outside_idx.size > 0:
            d_out = np.array([
                _torus_dist_to_rect((wrapped[i, 0], wrapped[i, 1]),
                                    Lx_src, Ly_src, Lx_ref, Ly_ref)
                for i in outside_idx
            ])
            order = np.argsort(d_out)
            need = N_target - inside_idx.size
            extras = outside_idx[order[:need]]
            chosen_idx = np.concatenate([inside_idx, extras])
            print(f"[trim]   [warn] Only {inside_idx.size} inside; pulling {need} from "
                  f"nearest-outside on torus.")
        else:
            chosen_idx = inside_idx

    return [residues[i] for i in chosen_idx]


def _select_water_residues(water_atoms: mda.AtomGroup,
                           Lx_src: float, Ly_src: float,
                           Lx_ref: float, Ly_ref: float) -> List:
    """Return water residues whose wrapped COG is inside the reference rect."""
    if water_atoms.n_atoms == 0:
        return []
    kept = []
    for res in water_atoms.residues:
        x_nm, y_nm = residue_cog_xy_nm(res)
        if (x_nm % Lx_src) < Lx_ref and (y_nm % Ly_src) < Ly_ref:
            kept.append(res)
    return kept


# ---------------------------------------------------------------------------
# Build the trimmed Universe
# ---------------------------------------------------------------------------
def _translate_residues(residues: List,
                        Lx_src: float, Ly_src: float,
                        Lx_ref: float, Ly_ref: float) -> int:
    """Translate every residue rigidly so all atoms end up in the ref rect.

    Returns the number of residues that were actually shifted.
    """
    shifted = 0
    for res in residues:
        if translate_residue_into_rect(res, Lx_src, Ly_src, Lx_ref, Ly_ref):
            shifted += 1
    return shifted


def _atom_xy_bounds_nm(atoms: mda.AtomGroup) -> Tuple[float, float, float, float]:
    """Return (min_x, max_x, min_y, max_y) in nm for the AtomGroup."""
    p = atoms.positions / 10.0
    return float(p[:, 0].min()), float(p[:, 0].max()), float(p[:, 1].min()), float(p[:, 1].max())


def _merge_residues(residues_lipid: List, residues_water: List,
                    box_xy_ref_A, box_z_src_A) -> mda.Universe:
    """Merge selected residues into a fresh Universe; set its dimensions.

    XY come from the reference (this is the *new* footprint), Z from the
    trim source (this is the leaflet's water-column height).
    """
    lipid_groups = [r.atoms for r in residues_lipid]
    water_groups = [r.atoms for r in residues_water]

    if not lipid_groups and not water_groups:
        raise RuntimeError("[trim] Nothing to merge: no lipids or waters selected.")

    all_groups = lipid_groups + water_groups
    merged = mda.Merge(*all_groups)

    new_dims = list(merged.dimensions) if merged.dimensions is not None else [0.0]*6
    new_dims[0] = float(box_xy_ref_A[0])
    new_dims[1] = float(box_xy_ref_A[1])
    new_dims[2] = float(box_z_src_A)
    # Angles default to 90/90/90 (rectangular box).
    new_dims[3] = 90.0
    new_dims[4] = 90.0
    new_dims[5] = 90.0
    merged.dimensions = np.array(new_dims, dtype=np.float32)
    return merged


# ---------------------------------------------------------------------------
# Public entry
# ---------------------------------------------------------------------------
def auto_trim_leaflet(gro_A: Path, gro_B: Path, outdir: Path) -> Optional[Path]:
    """Trim the larger-XY leaflet to fit the smaller's footprint.

    Returns the path of the trimmed file, or None if the two areas already
    match within AREA_MATCH_TOL (no trim needed).
    """
    gro_A = Path(gro_A)
    gro_B = Path(gro_B)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    print(f"\n[trim] === inputs ===")
    print(f"[trim] A: {gro_A}")
    print(f"[trim] B: {gro_B}")

    uA = mda.Universe(str(gro_A))
    uB = mda.Universe(str(gro_B))

    LxA, LyA = _box_xy_nm(uA)
    LxB, LyB = _box_xy_nm(uB)
    areaA = LxA * LyA
    areaB = LxB * LyB

    rel_diff = abs(areaA - areaB) / max(areaA, areaB)
    if rel_diff < AREA_MATCH_TOL:
        print(f"[trim] Areas match within {AREA_MATCH_TOL*100:.1f}% "
              f"(A={areaA:.3f}, B={areaB:.3f} nm^2). No trim needed.")
        return None

    # Pick reference (smaller area) and trim source (larger area).
    if areaA <= areaB:
        ref_u, ref_path = uA, gro_A
        src_u, src_path = uB, gro_B
    else:
        ref_u, ref_path = uB, gro_B
        src_u, src_path = uA, gro_A

    Lx_ref, Ly_ref = _box_xy_nm(ref_u)
    Lx_src, Ly_src = _box_xy_nm(src_u)
    src_resname = _detect_lipid_resname(src_u)
    ref_resname = _detect_lipid_resname(ref_u)

    src_lipids = src_u.select_atoms(f"resname {src_resname}")
    src_waters = src_u.select_atoms(f"resname {WATER_RESNAME}")
    n_src_lipids = len(src_lipids.residues)
    apl_source = (Lx_src * Ly_src) / n_src_lipids

    # Repair PBC-split residues in the source (some lipids cross the box edge
    # with half their atoms wrapped to the other side). Without this, COG
    # selection and rigid translation break for those residues. Applied to
    # both lipids and waters before any selection.
    n_unwrap_lip = sum(unwrap_residue_xy(r, Lx_src, Ly_src) for r in src_lipids.residues)
    n_unwrap_wat = sum(unwrap_residue_xy(r, Lx_src, Ly_src) for r in src_waters.residues)
    if n_unwrap_lip or n_unwrap_wat:
        print(f"[trim] unwrapped PBC-split residues: lipids={n_unwrap_lip}, waters={n_unwrap_wat}")

    print(f"[trim] reference : {ref_path.name}  ({ref_resname}, {Lx_ref:.3f} x {Ly_ref:.3f} nm)")
    print(f"[trim] trim src  : {src_path.name}  ({src_resname}, {Lx_src:.3f} x {Ly_src:.3f} nm)")
    print(f"[trim] source APL: {apl_source:.4f} nm^2/lipid (preserve this)")

    # --- N_target ---
    area_ref = Lx_ref * Ly_ref
    raw_target = area_ref / apl_source
    N_target = max(1, min(int(round(raw_target)), n_src_lipids))
    if N_target != int(round(raw_target)):
        print(f"[trim] [warn] N_target clamped from {raw_target:.2f} to {N_target}")
    print(f"[trim] N_target  : {N_target} (= round({area_ref:.3f} / {apl_source:.4f}))")

    # --- Select residues ---
    chosen_lipids = _select_lipid_residues(src_lipids, Lx_src, Ly_src,
                                           Lx_ref, Ly_ref, N_target)
    chosen_waters = _select_water_residues(src_waters, Lx_src, Ly_src,
                                           Lx_ref, Ly_ref)
    print(f"[trim]   lipids selected: {len(chosen_lipids)}")
    print(f"[trim]   waters selected: {len(chosen_waters)} residues "
          f"({sum(len(r.atoms) for r in chosen_waters)} atoms)")

    # --- Rigid translation into the new box ---
    n_shift_lip = _translate_residues(chosen_lipids, Lx_src, Ly_src, Lx_ref, Ly_ref)
    n_shift_wat = _translate_residues(chosen_waters, Lx_src, Ly_src, Lx_ref, Ly_ref)
    print(f"[trim]   rigidly translated lipids: {n_shift_lip}/{len(chosen_lipids)}")
    print(f"[trim]   rigidly translated waters: {n_shift_wat}/{len(chosen_waters)}")

    # --- Merge ---
    box_xy_ref_A = (ref_u.dimensions[0], ref_u.dimensions[1])
    box_z_src_A = float(src_u.dimensions[2])
    merged = _merge_residues(chosen_lipids, chosen_waters, box_xy_ref_A, box_z_src_A)

    # --- Verify residue COGs are inside the new box (strict, must pass) ---
    cog_outside = []
    for res in list(merged.atoms.residues):
        cx, cy = residue_cog_xy_nm(res)
        if not (0.0 <= cx < Lx_ref and 0.0 <= cy < Ly_ref):
            cog_outside.append((res.resname, int(res.resid), cx, cy))
    if cog_outside:
        print(f"[trim] [warn] {len(cog_outside)} residue COGs outside the new box. "
              f"First few: {cog_outside[:5]}")
    else:
        print(f"[trim]   all residue COGs inside [0,{Lx_ref:.3f}) x [0,{Ly_ref:.3f}) nm  [OK]")

    # --- Atom-bound check (loose: lipid atoms naturally extend ~1 nm past COG) ---
    min_x, max_x, min_y, max_y = _atom_xy_bounds_nm(merged.atoms)
    print(f"[trim]   post-translation atom bounds: "
          f"x in [{min_x:.3f}, {max_x:.3f}], y in [{min_y:.3f}, {max_y:.3f}] nm "
          f"(ref box 0..{Lx_ref:.3f} / 0..{Ly_ref:.3f})")
    LIPID_RADIUS_TOL_NM = 2.0  # generous — lipid heads + first tail carbons can extend ~1.5 nm
    excess = max(0.0, -min_x, max_x - Lx_ref, -min_y, max_y - Ly_ref)
    if excess > LIPID_RADIUS_TOL_NM:
        print(f"[trim] [warn] atoms protrude {excess:.2f} nm past the new box "
              f"(> {LIPID_RADIUS_TOL_NM} nm tolerance). Likely a residue with a stray atom — investigate.")
    elif excess > 0.0:
        print(f"[trim]   atoms protrude up to {excess:.2f} nm past the new box "
              f"(within {LIPID_RADIUS_TOL_NM} nm lipid-radius tolerance — GROMACS will wrap at next step).")

    # --- Final APL & drift check ---
    n_final = len(chosen_lipids)
    area_new_nm2 = (merged.dimensions[0] / 10.0) * (merged.dimensions[1] / 10.0)
    apl_final = area_new_nm2 / n_final if n_final else float("nan")
    apl_drift_pct = abs(apl_final - apl_source) / apl_source * 100.0
    print(f"[trim]   final APL : {apl_final:.4f} nm^2 (source APL {apl_source:.4f}) "
          f"-> drift {apl_drift_pct:.2f}%")
    if apl_drift_pct > 1.0:
        print(f"[trim] [warn] APL drift > 1%: this is likely a clamp/edge-case in target count.")

    # --- Write ---
    out_path = outdir / f"trimmed_{src_resname.lower()}.gro"
    with mda.Writer(str(out_path), n_atoms=merged.atoms.n_atoms) as W:
        W.write(merged.atoms)
    print(f"[trim] wrote {out_path}")

    # --- Report blocks for both leaflets that go into the merge ---
    report_state(f"AFTER trim (reference, untouched): {ref_path.name}", ref_u)
    report_state(f"AFTER trim (trimmed): {out_path.name}", merged)

    return out_path


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Trim one leaflet to match the other's XY box, preserving source APL.")
    ap.add_argument("leaflet_A", help="Path to leaflet A .gro")
    ap.add_argument("leaflet_B", help="Path to leaflet B .gro")
    ap.add_argument("--outdir", default="output", help="Output directory (default: output)")
    args = ap.parse_args()
    auto_trim_leaflet(Path(args.leaflet_A), Path(args.leaflet_B), Path(args.outdir))


if __name__ == "__main__":
    main()

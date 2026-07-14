"""Separate a pure symmetric bilayer into upper/lower leaflet .gro files.

Uses MDAnalysis.analysis.leaflet.LeafletFinder on the headgroup P atoms.
LeafletFinder builds a graph where P atoms within `cutoff` are connected,
and returns the connected components. For a clean symmetric bilayer this
gives the same answer as a Z-midplane rule, but it is robust to input
ordering, slight curvature, and to whether the bilayer normal is
perfectly along Z. (v1 split lipids by resid halves — that is fragile;
this version replaces it.)

Waters are assigned to the leaflet whose mid-Z plane (mean of the two
P-plane Z values) is on the same side as the water oxygen.
"""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Tuple

import numpy as np
import MDAnalysis as mda
from MDAnalysis.analysis.leaflet import LeafletFinder, optimize_cutoff

from asym_builder.utils import (
    find_water_O,
    mean_p_z,
    report_state,
)


WATER_RESNAME = "TIP3"
DEFAULT_CUTOFF_A = 15.0  # Angstrom; standard starting point for LeafletFinder on P atoms
CUTOFF_TOLERANCE_A = 3.0  # Use optimized cutoff if it differs from default by more than this


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def _detect_lipid_resname(u: mda.Universe, water: str = WATER_RESNAME) -> str:
    """Return the single non-water resname; error if not exactly one present."""
    resnames = sorted({r.resname for r in u.residues if r.resname != water})
    if len(resnames) != 1:
        raise ValueError(
            f"[separate] Expected exactly one lipid resname (excluding {water}); "
            f"found: {resnames}"
        )
    return resnames[0]


def _pick_cutoff(u: mda.Universe) -> float:
    """Return cutoff to use for LeafletFinder (Angstrom).

    Asks optimize_cutoff for the "best" value but only uses it if it disagrees
    with the default by more than CUTOFF_TOLERANCE_A. Logs both numbers so the
    user can spot trouble.
    """
    try:
        opt_cutoff, n_groups = optimize_cutoff(u, "name P")
        print(f"[separate] optimize_cutoff suggests {opt_cutoff:.2f} A "
              f"(n_groups={n_groups})")
    except Exception as e:
        print(f"[separate] [warn] optimize_cutoff failed ({e}); using default {DEFAULT_CUTOFF_A:.2f} A")
        return DEFAULT_CUTOFF_A

    if abs(opt_cutoff - DEFAULT_CUTOFF_A) > CUTOFF_TOLERANCE_A:
        print(f"[separate] Optimized cutoff differs from default by >{CUTOFF_TOLERANCE_A:.1f} A; "
              f"using optimized value {opt_cutoff:.2f} A")
        return float(opt_cutoff)

    print(f"[separate] Using default cutoff {DEFAULT_CUTOFF_A:.2f} A")
    return DEFAULT_CUTOFF_A


def _split_lipids_by_leafletfinder(u: mda.Universe, cutoff_A: float) -> Tuple[mda.AtomGroup, mda.AtomGroup]:
    """Run LeafletFinder; return (upper_lipid_atoms, lower_lipid_atoms).

    Each AtomGroup is the *full* atoms of every residue in that leaflet
    (not only the P atoms). Upper = leaflet with higher mean P-Z.
    """
    L = LeafletFinder(u, "name P", cutoff=cutoff_A)
    groups = L.groups()
    sizes = [g.n_atoms for g in groups]
    if len(groups) != 2:
        raise RuntimeError(
            f"[separate] LeafletFinder returned {len(groups)} groups (sizes={sizes}); "
            f"expected exactly 2. Likely a stray flip-flopped lipid, wrong cutoff, "
            f"or a non-bilayer geometry. Try a different cutoff."
        )

    g0, g1 = groups
    z0 = float(np.mean(g0.positions[:, 2]))
    z1 = float(np.mean(g1.positions[:, 2]))
    if z0 >= z1:
        upper_p, lower_p = g0, g1
    else:
        upper_p, lower_p = g1, g0

    upper_atoms = upper_p.residues.atoms
    lower_atoms = lower_p.residues.atoms

    print(f"[separate] LeafletFinder groups: sizes (P atoms) = {sizes}")
    print(f"[separate]   upper leaflet: {len(upper_atoms.residues)} lipid residues, "
          f"mean P-Z = {z0 if upper_p is g0 else z1:.2f} A")
    print(f"[separate]   lower leaflet: {len(lower_atoms.residues)} lipid residues, "
          f"mean P-Z = {z1 if lower_p is g1 else z0:.2f} A")

    n_up = len(upper_atoms.residues)
    n_lo = len(lower_atoms.residues)
    if abs(n_up - n_lo) > 1:
        print(f"[separate] [warn] |N_upper - N_lower| = {abs(n_up - n_lo)} > 1 for a "
              f"symmetric input; check the bilayer for flip-flops or asymmetry.")

    return upper_atoms, lower_atoms


def _split_waters_by_midplane(u: mda.Universe,
                              upper_lipids: mda.AtomGroup,
                              lower_lipids: mda.AtomGroup) -> Tuple[mda.AtomGroup, mda.AtomGroup]:
    """Assign each TIP3 residue to the leaflet on the same side of the midplane.

    Midplane = mean of (mean P-Z upper, mean P-Z lower). Each water is
    classified by its oxygen Z (using OH2/OW/O — see utils.find_water_O).
    """
    waters = u.select_atoms(f"resname {WATER_RESNAME}")
    if waters.n_atoms == 0:
        empty = u.atoms[[]]
        return empty, empty

    z_up = mean_p_z(upper_lipids)
    z_lo = mean_p_z(lower_lipids)
    midplane = 0.5 * (z_up + z_lo)
    print(f"[separate] midplane Z = {midplane:.2f} A "
          f"(upper P-Z={z_up:.2f}, lower P-Z={z_lo:.2f})")

    upper_idx = []
    lower_idx = []
    for res in waters.residues:
        oxy = find_water_O(res)
        z = float(oxy.position[2])
        target = upper_idx if z >= midplane else lower_idx
        target.extend(int(i) for i in res.atoms.indices)

    return u.atoms[upper_idx], u.atoms[lower_idx]


def _build_leaflet_universe(lipid_atoms: mda.AtomGroup,
                            water_atoms: mda.AtomGroup,
                            box_dims) -> mda.Universe:
    """Build a fresh Universe holding lipids + waters; copy box dimensions."""
    if water_atoms.n_atoms == 0:
        # Avoid mda.Merge(empty_group) — pass only the non-empty group.
        new_u = mda.Merge(lipid_atoms)
    else:
        new_u = mda.Merge(lipid_atoms, water_atoms)
    new_u.dimensions = box_dims.copy()
    return new_u


# ---------------------------------------------------------------------------
# Public entry
# ---------------------------------------------------------------------------
def separate_symmetric_bilayer(input_gro: Path, outdir: Path) -> Tuple[Path, Path]:
    """Split a pure symmetric bilayer into upper/lower leaflet .gro files.

    Returns (upper_path, lower_path).
    """
    input_gro = Path(input_gro)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    print(f"\n[separate] === processing {input_gro} ===")
    u = mda.Universe(str(input_gro))
    lipid_resname = _detect_lipid_resname(u)
    print(f"[separate] detected lipid = {lipid_resname}, water = {WATER_RESNAME}")

    report_state(f"BEFORE separate ({input_gro.name})", u)

    cutoff = _pick_cutoff(u)
    upper_lipids, lower_lipids = _split_lipids_by_leafletfinder(u, cutoff)
    upper_waters, lower_waters = _split_waters_by_midplane(u, upper_lipids, lower_lipids)

    box_dims = u.dimensions
    if box_dims[2] is None:
        raise RuntimeError("[separate] input has no Z box dimension; cannot proceed.")

    u_upper = _build_leaflet_universe(upper_lipids, upper_waters, box_dims)
    u_lower = _build_leaflet_universe(lower_lipids, lower_waters, box_dims)

    base = input_gro.stem  # e.g. 'DPPC'
    upper_path = outdir / f"{base}_upper.gro"
    lower_path = outdir / f"{base}_lower.gro"
    with mda.Writer(str(upper_path), n_atoms=u_upper.atoms.n_atoms) as W:
        W.write(u_upper.atoms)
    with mda.Writer(str(lower_path), n_atoms=u_lower.atoms.n_atoms) as W:
        W.write(u_lower.atoms)
    print(f"[separate] wrote {upper_path}")
    print(f"[separate] wrote {lower_path}")

    report_state(f"AFTER separate: {upper_path.name}", u_upper)
    report_state(f"AFTER separate: {lower_path.name}", u_lower)

    return upper_path, lower_path


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Split a pure symmetric bilayer into upper/lower leaflets via LeafletFinder.")
    ap.add_argument("-i", "--input", required=True, help="Input .gro of a pure symmetric bilayer")
    ap.add_argument("--outdir", default="output", help="Output directory (default: output)")
    args = ap.parse_args()
    separate_symmetric_bilayer(Path(args.input), Path(args.outdir))


if __name__ == "__main__":
    main()

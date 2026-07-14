"""Stack two leaflets into one asymmetric bilayer at a target P-P thickness, then sort.

Inputs are two leaflet .gro files (one per lipid type), each containing the
lipids + the waters that belong with that side. We:

1. Find the mean Z of the headgroup P atoms in each leaflet (using one P
   per residue — no striding tricks, so this is robust to residues of
   different sizes).
2. Pick the merge box Z to be max(box_z_upper, box_z_lower) (warn if they
   differ by > 1 A; using the larger ensures every atom fits).
3. Shift each input rigidly along Z so the upper P-plane lands at
   center + thickness/2 and the lower P-plane at center - thickness/2.
4. Merge into one Universe.
5. Sort residues into the order DPPC, DOPC, TIP3. Assert no atoms were lost.
6. Run check_atom_counts and a final report_state.
"""
from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path
from typing import Tuple

import numpy as np
import MDAnalysis as mda

from asym_builder.utils import (
    mean_p_z,
    report_state,
    check_atom_counts,
)


SORT_ORDER = ["DPPC", "DOPC", "TIP3"]
WATER_RESNAME = "TIP3"


def _detect_lipid_resname(u: mda.Universe) -> str:
    resnames = sorted({r.resname for r in u.residues if r.resname != WATER_RESNAME})
    if len(resnames) != 1:
        raise ValueError(f"[merge] Expected single lipid resname; got {resnames}")
    return resnames[0]


def merge_leaflets(upper_gro: Path, lower_gro: Path,
                   merged_path: Path,
                   thickness_nm: float = 3.7) -> Path:
    """Stack two leaflets at target P-P thickness and write a merged .gro."""
    upper_gro = Path(upper_gro)
    lower_gro = Path(lower_gro)
    merged_path = Path(merged_path)
    merged_path.parent.mkdir(parents=True, exist_ok=True)

    print(f"\n[merge] === inputs ===")
    print(f"[merge] upper: {upper_gro}")
    print(f"[merge] lower: {lower_gro}")
    print(f"[merge] target P-P thickness: {thickness_nm:.3f} nm")

    u_upper = mda.Universe(str(upper_gro))
    u_lower = mda.Universe(str(lower_gro))

    upper_resname = _detect_lipid_resname(u_upper)
    lower_resname = _detect_lipid_resname(u_lower)
    upper_lipids = u_upper.select_atoms(f"resname {upper_resname}")
    lower_lipids = u_lower.select_atoms(f"resname {lower_resname}")

    # Mean P-Z per leaflet — loop over residues, exact name == "P".
    upper_p_z = mean_p_z(upper_lipids)
    lower_p_z = mean_p_z(lower_lipids)
    print(f"[merge] upper {upper_resname} mean P-Z = {upper_p_z:.2f} A")
    print(f"[merge] lower {lower_resname} mean P-Z = {lower_p_z:.2f} A")

    # Box Z: use the larger; warn if mismatch is significant.
    box_z_up = float(u_upper.dimensions[2])
    box_z_lo = float(u_lower.dimensions[2])
    if abs(box_z_up - box_z_lo) > 1.0:
        print(f"[merge] [warn] box_z mismatch: upper={box_z_up:.2f}, lower={box_z_lo:.2f} A; "
              f"using the larger so every atom fits.")
    box_z = max(box_z_up, box_z_lo)

    # Compute target Z planes.
    center_z = box_z / 2.0
    half_thick_A = (thickness_nm * 10.0) / 2.0  # nm -> A
    target_upper_z = center_z + half_thick_A
    target_lower_z = center_z - half_thick_A
    shift_upper = target_upper_z - upper_p_z
    shift_lower = target_lower_z - lower_p_z
    print(f"[merge] center Z = {center_z:.2f} A; "
          f"target upper P-plane = {target_upper_z:.2f} A, "
          f"target lower P-plane = {target_lower_z:.2f} A")
    print(f"[merge] shifting upper by {shift_upper:+.2f} A, lower by {shift_lower:+.2f} A")

    # u.atoms.positions returns a copy — slice-assign does not persist.
    # Reassign the full array to actually move the atoms.
    new_up = u_upper.atoms.positions.copy()
    new_up[:, 2] += shift_upper
    u_upper.atoms.positions = new_up

    new_lo = u_lower.atoms.positions.copy()
    new_lo[:, 2] += shift_lower
    u_lower.atoms.positions = new_lo

    # Validate XY agreement (this should hold after autotrim; warn otherwise).
    if abs(u_upper.dimensions[0] - u_lower.dimensions[0]) > 0.1 or \
       abs(u_upper.dimensions[1] - u_lower.dimensions[1]) > 0.1:
        print(f"[merge] [warn] XY box mismatch between leaflets: "
              f"upper={u_upper.dimensions[:2]} vs lower={u_lower.dimensions[:2]} A. "
              f"Using upper's XY for the merged box.")

    merged = mda.Merge(u_upper.atoms, u_lower.atoms)
    new_dims = list(merged.dimensions) if merged.dimensions is not None else [0.0]*6
    new_dims[0] = float(u_upper.dimensions[0])
    new_dims[1] = float(u_upper.dimensions[1])
    new_dims[2] = box_z
    new_dims[3:6] = [90.0, 90.0, 90.0]
    merged.dimensions = np.array(new_dims, dtype=np.float32)

    n_total = merged.atoms.n_atoms
    expected = u_upper.atoms.n_atoms + u_lower.atoms.n_atoms
    assert n_total == expected, f"[merge] atom-count mismatch after merge: {n_total} vs {expected}"

    with mda.Writer(str(merged_path), n_atoms=n_total) as W:
        W.write(merged.atoms)
    print(f"[merge] wrote {merged_path}  (atoms={n_total})")
    return merged_path


def sort_resnames(in_gro: Path, out_gro: Path,
                  order=SORT_ORDER) -> Path:
    """Reorder atoms so residues are grouped DPPC, DOPC, TIP3.

    Asserts atom-count conservation and aborts if any resname found in the
    input is not in `order` (silent drops are a v1 bug we do not repeat).
    """
    in_gro = Path(in_gro)
    out_gro = Path(out_gro)
    out_gro.parent.mkdir(parents=True, exist_ok=True)

    u = mda.Universe(str(in_gro))
    n_in = u.atoms.n_atoms
    present = sorted({r.resname for r in u.residues})
    missing = [rn for rn in present if rn not in order]
    if missing:
        raise ValueError(
            f"[sort] resnames in input not covered by sort order {order}: {missing}. "
            f"Refusing to silently drop them."
        )

    groups = [u.select_atoms(f"resname {rn}") for rn in order]
    sorted_atoms = groups[0]
    for g in groups[1:]:
        sorted_atoms = sorted_atoms + g

    n_out = sorted_atoms.n_atoms
    if n_out != n_in:
        raise RuntimeError(
            f"[sort] atom count changed during sort: input {n_in}, output {n_out}. "
            f"Sorted resnames {order}; input resnames {present}."
        )

    with mda.Writer(str(out_gro), n_atoms=n_out) as W:
        W.write(sorted_atoms)
    print(f"[sort] wrote {out_gro}  (order: {' -> '.join(order)}, atoms={n_out})")
    return out_gro


def report_final(sorted_gro: Path) -> None:
    """Final report: per-resname counts, APL per leaflet, atom-count check."""
    u = mda.Universe(str(sorted_gro))

    counts = Counter(r.resname for r in u.residues)
    Lx_nm = u.dimensions[0] / 10.0
    Ly_nm = u.dimensions[1] / 10.0
    Lz_nm = u.dimensions[2] / 10.0
    area_nm2 = Lx_nm * Ly_nm

    print(f"\n[report] === final asymmetric bilayer ({sorted_gro.name}) ===")
    print(f"  total atoms : {u.atoms.n_atoms}")
    print(f"  box (nm)    : {Lx_nm:.3f} x {Ly_nm:.3f} x {Lz_nm:.3f}")
    print(f"  area (nm^2) : {area_nm2:.4f}")
    print(f"  N_DPPC      : {counts.get('DPPC', 0)}")
    print(f"  N_DOPC      : {counts.get('DOPC', 0)}")
    print(f"  N_TIP3      : {counts.get('TIP3', 0)}")

    n_dppc = counts.get("DPPC", 0)
    n_dopc = counts.get("DOPC", 0)
    apl_upper = area_nm2 / n_dppc if n_dppc else float("nan")
    apl_lower = area_nm2 / n_dopc if n_dopc else float("nan")
    print(f"  APL_upper (DPPC) : {apl_upper:.4f} nm^2")
    print(f"  APL_lower (DOPC) : {apl_lower:.4f} nm^2")

    check_atom_counts(u)
    report_state(f"FINAL: {sorted_gro.name}", u)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Merge two leaflets at target P-P thickness, sort, and report.")
    ap.add_argument("upper_gro", help="Upper leaflet .gro (DPPC)")
    ap.add_argument("lower_gro", help="Lower leaflet .gro (DOPC)")
    ap.add_argument("--thickness", type=float, default=3.7, help="Target P-P thickness in nm (default 3.7)")
    ap.add_argument("--merged", default="output/merged_dppc_dopc.gro",
                    help="Path for merged .gro (default: output/merged_dppc_dopc.gro)")
    ap.add_argument("--sorted", dest="sorted_path",
                    default="output/dppc_dopc_sorted.gro",
                    help="Path for sorted .gro (default: output/dppc_dopc_sorted.gro)")
    args = ap.parse_args()

    merged = merge_leaflets(Path(args.upper_gro), Path(args.lower_gro),
                            Path(args.merged), thickness_nm=args.thickness)
    sorted_path = sort_resnames(merged, Path(args.sorted_path))
    report_final(sorted_path)


if __name__ == "__main__":
    main()

"""End-to-end orchestrator: build a DPPC-upper / DOPC-lower asymmetric bilayer.

Pipeline:
  1. Separate the pure DPPC bilayer into upper + lower leaflets.
  2. Separate the pure DOPC bilayer into upper + lower leaflets.
  3. Auto-trim DPPC_upper vs DOPC_lower so the larger leaflet fits the
     smaller's XY footprint (preserving the source APL).
  4. Merge DPPC_upper (or its trimmed version) on top of DOPC_lower (or its
     trimmed version) at a target P-P thickness, then sort residues to
     DPPC -> DOPC -> TIP3.

Each stage prints a uniformly formatted report block via
asym_builder.utils.report_state, so before/after numbers can be compared
directly across stages.
"""
from __future__ import annotations

import argparse
from pathlib import Path

from asym_builder.separate_leaflets import separate_symmetric_bilayer
from asym_builder.autotrim import auto_trim_leaflet
from asym_builder.merge_and_sort import merge_leaflets, sort_resnames, report_final


def _banner(text: str) -> None:
    bar = "=" * len(text)
    print(f"\n{bar}\n{text}\n{bar}")


def build_asymmetric(dppc_gro: Path, dopc_gro: Path,
                     outdir: Path, thickness_nm: float = 3.7) -> Path:
    """Run the full pipeline and return the path of the final sorted .gro."""
    dppc_gro = Path(dppc_gro)
    dopc_gro = Path(dopc_gro)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    _banner("[stage 1/4] Separate DPPC into leaflets")
    dppc_upper, dppc_lower = separate_symmetric_bilayer(dppc_gro, outdir)

    _banner("[stage 2/4] Separate DOPC into leaflets")
    dopc_upper, dopc_lower = separate_symmetric_bilayer(dopc_gro, outdir)

    _banner("[stage 3/4] Auto-trim DPPC_upper vs DOPC_lower")
    trimmed = auto_trim_leaflet(dppc_upper, dopc_lower, outdir)

    # auto_trim_leaflet writes trimmed_<resname>.gro for the larger leaflet.
    # Decide which file feeds each side of the merge from the returned path.
    upper_for_merge = dppc_upper
    lower_for_merge = dopc_lower
    if trimmed is not None:
        if trimmed.name == "trimmed_dppc.gro":
            upper_for_merge = trimmed
        elif trimmed.name == "trimmed_dopc.gro":
            lower_for_merge = trimmed
        else:
            print(f"[orchestrator] [warn] unexpected trimmed filename: {trimmed.name}; "
                  f"falling back to original leaflets.")

    print(f"[orchestrator] merge inputs: upper={upper_for_merge}, lower={lower_for_merge}")

    _banner("[stage 4/4] Merge at target P-P thickness, then sort")
    merged_path = outdir / "merged_dppc_dopc.gro"
    sorted_path = outdir / "dppc_dopc_sorted.gro"
    merge_leaflets(upper_for_merge, lower_for_merge, merged_path,
                   thickness_nm=thickness_nm)
    sort_resnames(merged_path, sorted_path)
    report_final(sorted_path)

    print()
    _banner("Next steps")
    print(f"  Final asymmetric bilayer: {sorted_path}")
    print( "  This .gro contains positions only (velocities discarded by design).")
    print( "  Suggested workflow:")
    print( "    1. gmx grompp -f em.mdp  ... -c <this .gro>  -o em.tpr")
    print( "    2. gmx mdrun  -deffnm em")
    print( "    3. gmx grompp -f nvt.mdp  ... (set 'gen-vel = yes' in nvt.mdp)")
    print( "    4. gmx grompp -f npt.mdp  ...")
    print( "    5. gmx grompp -f md.mdp   ... (production)")
    return sorted_path


def main():
    ap = argparse.ArgumentParser(description="Build a DPPC-upper / DOPC-lower asymmetric bilayer.")
    ap.add_argument("--dppc", default="gro_files/DPPC.gro",
                    help="Input pure symmetric DPPC bilayer .gro (default: gro_files/DPPC.gro)")
    ap.add_argument("--dopc", default="gro_files/DOPC.gro",
                    help="Input pure symmetric DOPC bilayer .gro (default: gro_files/DOPC.gro)")
    ap.add_argument("--outdir", default="output", help="Output directory (default: output)")
    ap.add_argument("--thickness", type=float, default=3.7,
                    help="Target P-P thickness in nm (default: 3.7)")
    args = ap.parse_args()
    build_asymmetric(Path(args.dppc), Path(args.dopc),
                     Path(args.outdir), thickness_nm=args.thickness)


if __name__ == "__main__":
    main()

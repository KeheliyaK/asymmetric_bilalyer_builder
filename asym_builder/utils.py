"""Shared helpers for the asym_builder pipeline.

All functions here are small building blocks used by separate_leaflets,
autotrim, and merge_and_sort. Coordinates inside MDAnalysis Universes are
in Angstrom; we convert to nanometers only for area / APL reporting.
"""
from __future__ import annotations

from typing import Iterable, Optional, Sequence, Tuple

import numpy as np
import MDAnalysis as mda


# Water oxygen atom names accepted by this pipeline (TIP3 uses OH2 in CHARMM36).
WATER_OXY_NAMES = {"OH2", "OW", "O"}

# Expected atoms per residue for CHARMM36 all-atom DPPC/DOPC + TIP3 water.
EXPECTED_ATOM_COUNTS = {"DPPC": 130, "DOPC": 138, "TIP3": 3}


# ---------------------------------------------------------------------------
# Headgroup P / water O finders
# ---------------------------------------------------------------------------
def find_P_index(residue) -> int:
    """Return the local atom index (within the residue) of the unique P atom.

    Uses an exact name match ('P'). Raises ValueError if the residue has zero
    or more than one phosphate atom — both situations indicate a malformed
    residue or wrong assumptions, and we want to fail loudly.
    """
    p_atoms = [i for i, a in enumerate(residue.atoms) if a.name == "P"]
    if len(p_atoms) == 0:
        raise ValueError(
            f"No 'P' atom found in residue {residue.resname} {residue.resid}; "
            f"available atom names: {[a.name for a in residue.atoms[:8]]}..."
        )
    if len(p_atoms) > 1:
        raise ValueError(
            f"Multiple 'P' atoms ({len(p_atoms)}) found in residue "
            f"{residue.resname} {residue.resid}; expected exactly one headgroup P."
        )
    return p_atoms[0]


def find_water_O(residue):
    """Return the water oxygen atom (OH2/OW/O). Errors if none found."""
    for a in residue.atoms:
        if a.name in WATER_OXY_NAMES:
            return a
    raise ValueError(
        f"No water oxygen ({sorted(WATER_OXY_NAMES)}) in residue "
        f"{residue.resname} {residue.resid}; atom names: {[a.name for a in residue.atoms]}"
    )


# ---------------------------------------------------------------------------
# Geometry helpers
# ---------------------------------------------------------------------------
def mean_p_z(lipid_atomgroup) -> float:
    """Mean Z of P atoms (in Angstrom) across all lipid residues in the group.

    Loops over residues and finds the unique P in each — robust to mixed
    residue sizes and to input atom ordering. Returns NaN for empty input.
    """
    if lipid_atomgroup.n_atoms == 0:
        return float("nan")
    zs = []
    for res in lipid_atomgroup.residues:
        i = find_P_index(res)
        zs.append(float(res.atoms.positions[i, 2]))
    return float(np.mean(zs))


def residue_cog_xy_nm(residue) -> Tuple[float, float]:
    """Center-of-geometry (mean of atom positions) XY in nanometers."""
    coords_nm = residue.atoms.positions / 10.0  # Å -> nm
    cog = coords_nm.mean(axis=0)
    return float(cog[0]), float(cog[1])


def unwrap_residue_xy(residue, Lx_src: float, Ly_src: float) -> bool:
    """Repair a residue whose atoms are split across the XY periodic boundary.

    Some equilibrated .gro files store positions wrapped per-atom: one half of
    a lipid sits near x=0, the other half near x=Lx_src, even though the
    molecule is physically connected. We pick atom 0 as the reference and
    apply the minimum-image convention to every other atom in XY: shift by
    +/- one box width in x or y if doing so brings the atom closer to atom 0.
    The Z coordinate is left untouched (the bilayer normal is Z and Z is not
    periodic in the same way for a bilayer slab).

    Returns True if any shift was applied.
    """
    if residue.atoms.n_atoms < 2:
        return False
    pos = residue.atoms.positions  # Angstrom; modify in-place via assignment below
    Lx_A = Lx_src * 10.0
    Ly_A = Ly_src * 10.0
    ref_xy = pos[0, :2].copy()
    delta = pos[:, :2] - ref_xy
    nx = np.round(delta[:, 0] / Lx_A)
    ny = np.round(delta[:, 1] / Ly_A)
    if not (np.any(nx != 0) or np.any(ny != 0)):
        return False
    new_pos = pos.copy()
    new_pos[:, 0] -= nx * Lx_A
    new_pos[:, 1] -= ny * Ly_A
    residue.atoms.positions = new_pos
    return True


def translate_residue_into_rect(residue, Lx_src: float, Ly_src: float,
                                Lx_ref: float, Ly_ref: float) -> bool:
    """Rigidly shift a residue's atoms so its COG sits in [0,Lx_ref) x [0,Ly_ref).

    The wrapped-into-source COG is checked against the reference rectangle.
    If the residue belongs there in PBC sense but its raw Cartesian COG sits
    outside, every atom is translated by an integer multiple of (Lx_src,
    Ly_src) so the whole residue moves as a rigid body (no broken bonds).

    All distances in nanometers. Atom positions are in Angstrom — we shift
    them by the appropriate amount in Angstrom.

    Returns True if a non-zero shift was applied, False otherwise.
    """
    cog_x_nm, cog_y_nm = residue_cog_xy_nm(residue)

    # How many source-box widths to shift by, so wrapped COG ends up in [0, L*_ref).
    # We compute the wrapped COG, then the integer shift k_x such that
    # cog_x + k_x * Lx_src lies in [0, Lx_ref). This may not be possible if
    # the wrapped COG itself is outside [0, Lx_ref); in that case, no shift
    # makes the atom group lie inside, so we return False (caller's job to
    # have already filtered).
    wrap_x = cog_x_nm % Lx_src
    wrap_y = cog_y_nm % Ly_src

    if not (0.0 <= wrap_x < Lx_ref and 0.0 <= wrap_y < Ly_ref):
        # Caller passed a residue whose wrapped COG is outside the reference
        # rectangle; no rigid translation can put it inside. No-op.
        return False

    # Find the integer k_x with cog_x_nm + k_x * Lx_src in [0, Lx_ref).
    # Equivalent: k_x = round((wrap_x - cog_x_nm) / Lx_src).
    kx = int(round((wrap_x - cog_x_nm) / Lx_src))
    ky = int(round((wrap_y - cog_y_nm) / Ly_src))

    if kx == 0 and ky == 0:
        return False

    shift_A = np.array([kx * Lx_src * 10.0, ky * Ly_src * 10.0, 0.0], dtype=float)
    residue.atoms.positions = residue.atoms.positions + shift_A
    return True


# ---------------------------------------------------------------------------
# Reporting
# ---------------------------------------------------------------------------
def _resolve_universe(obj):
    """Accept either a Universe or an AtomGroup; return (atoms, dimensions)."""
    if isinstance(obj, mda.Universe):
        return obj.atoms, obj.dimensions
    # Treat as AtomGroup
    return obj, obj.universe.dimensions


def report_state(label: str, obj,
                 lipid_resnames: Sequence[str] = ("DPPC", "DOPC"),
                 water_resname: str = "TIP3") -> None:
    """Uniformly formatted before/after report block.

    Prints counts per resname, box (nm), area (nm^2), APL per lipid species,
    and mean P-Z per lipid species. Used at every stage so the user can
    eyeball drift between stages by looking at numbers in the same columns.
    """
    atoms, dims = _resolve_universe(obj)
    print(f"[report] {label}")

    if dims is None or any(d is None for d in dims[:3]):
        print("  box       : <undefined>")
        return

    Lx_nm = dims[0] / 10.0
    Ly_nm = dims[1] / 10.0
    Lz_nm = dims[2] / 10.0
    area_nm2 = Lx_nm * Ly_nm
    print(f"  box (nm)  : {Lx_nm:.3f} x {Ly_nm:.3f} x {Lz_nm:.3f}")
    print(f"  area (nm2): {area_nm2:.4f}")
    print(f"  total atoms: {atoms.n_atoms}")

    # Per-resname counts. Show only resnames that are actually present plus
    # the known lipid/water set so absence is also visible.
    present = {r.resname for r in atoms.residues}
    for rn in list(lipid_resnames) + [water_resname]:
        n = sum(1 for r in atoms.residues if r.resname == rn)
        if n == 0 and rn not in present:
            print(f"  {rn:5s}     : 0")
            continue
        line = f"  {rn:5s}     : N={n}"
        if rn in lipid_resnames and n > 0:
            apl = area_nm2 / n
            sel = atoms.select_atoms(f"resname {rn}")
            try:
                z_p = mean_p_z(sel)
                line += f", APL={apl:.4f} nm2, mean P-Z={z_p:.2f} A"
            except ValueError as e:
                line += f", APL={apl:.4f} nm2, mean P-Z=<error: {e}>"
        print(line)

    # Note any residues outside the known set so they aren't silently invisible.
    extras = present - set(lipid_resnames) - {water_resname}
    for rn in sorted(extras):
        n = sum(1 for r in atoms.residues if r.resname == rn)
        print(f"  {rn:5s}     : N={n}  (other)")


def check_atom_counts(universe_or_atomgroup,
                      expected: Optional[dict] = None,
                      tag: str = "[report]") -> bool:
    """Warn if any residue has a non-CHARMM36-standard atom count.

    Prints up to 10 offending residues and returns True if everything matches.
    """
    if expected is None:
        expected = EXPECTED_ATOM_COUNTS

    atoms, _ = _resolve_universe(universe_or_atomgroup)
    bad = []
    for res in atoms.residues:
        if res.resname in expected and len(res.atoms) != expected[res.resname]:
            bad.append(res)

    if bad:
        print(f"{tag} [warn] {len(bad)} residues with unexpected atom counts (CHARMM36):")
        for r in bad[:10]:
            print(f"        {r.resname} resid={int(r.resid)} has {len(r.atoms)} atoms "
                  f"(expected {expected[r.resname]})")
        return False
    print(f"{tag} atom-count check passed (DPPC=130, DOPC=138, TIP3=3 where present).")
    return True

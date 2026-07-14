"""Measure what the ligand shell actually did. This is the part that answers the question.

THE CENTRAL QUESTION: the ligands are anchored on a SQUARE lattice (the surface Cd, 4.33 A
apart). Do the chains stay on a square lattice all the way up, or do their upper parts
rearrange into a TRIANGULAR (hexagonal) lattice, which is what alkane chains prefer?

The way to answer it is NOT to look at the picture. It is to compute the 2D
bond-orientational order parameters of the chain positions AS A FUNCTION OF HEIGHT z:

    psi_n(z) = < | (1/N_b) sum_k exp(i n theta_jk) | >_j

    theta_jk = in-plane angle of the vector from chain j to its neighbour k, at height z.
    psi_4 ~ 1  -> 4-fold  = SQUARE packing
    psi_6 ~ 1  -> 6-fold  = TRIANGULAR/HEXAGONAL packing

At the anchor (z = 0) psi_4 must be ~1 by construction. If psi_6 rises and psi_4 falls as
we move up the chains, the film really is doing the square -> triangular reorganisation.
If psi_4 stays high all the way up, it is NOT, and the "twist into a triangular lattice"
picture is wrong for this coverage. Both outcomes are publishable; the point is to measure.

Also reported:
  tilt theta        angle of each chain axis from the surface normal (PCA of its backbone C)
  tilt azimuth phi  and its collective order (do all chains lean the same way?)
  setting angle psi the backbone-plane rotation, and the c(2x2) HERRINGBONE order parameter
                    (staggered on the bipartite square lattice) -- see geometry.py for why
                    this can only be an output, never an input
  gauche fraction   backbone dihedrals away from trans; the "melting" indicator

Reference points to compare the tilt against:
  area-mismatch law   cos(theta) = A_chain / A_site
  A_site = a0^2/2 = 18.71 A^2 (MACE a0 = 6.118)
  A_chain(0 K) = 17.27 A^2  (polyethylene at 4 K; MACE-MH-1 reproduces this as 17.16)
  -> predicted theta = arccos(17.27/18.71) = 22.6 deg
  (Note: the ROOM-temperature PE value, 18.34 A^2, would instead predict ~10 deg. The 0 K
   number is the right one for a cold relaxation.)
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import sys

import numpy as np
from ase.io import read

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from geometry import A0_EXP  # noqa: E402

A_CHAIN_0K = 17.27  # A^2, polyethylene chain cross-section at 4 K


def ligand_chains(atoms):
    """Group the LIVE (top-face) ligands into chains; return list of backbone-C index arrays.

    Ligand atoms are contiguous in the builder's ordering: [O,O,C1,C2..Cn, H...] per ligand.
    Rather than rely on that, rebuild connectivity so this also works on annealed frames.
    """
    from ase.neighborlist import neighbor_list

    g = atoms.arrays["group"]
    sym = np.array(atoms.get_chemical_symbols())
    top = np.where(g == 3)[0]  # live top ligands

    # carbon-carbon connectivity within the top ligands
    cut = {("C", "C"): 1.85}
    i, j = neighbor_list("ij", atoms, cutoff=cut)
    keep = np.isin(i, top) & np.isin(j, top)
    i, j = i[keep], j[keep]

    adj = {}
    for a, b in zip(i, j):
        adj.setdefault(a, set()).add(b)

    seen, chains = set(), []
    for a in top:
        if sym[a] != "C" or a in seen:
            continue
        stack, comp = [a], []
        seen.add(a)
        while stack:
            x = stack.pop()
            comp.append(x)
            for y in adj.get(x, ()):
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        if len(comp) >= 4:
            chains.append(np.array(sorted(comp)))
    return chains


def chain_axis(pos):
    """Principal axis of a chain's backbone carbons, oriented outward (+z)."""
    c = pos - pos.mean(0)
    v = np.linalg.svd(c, full_matrices=False)[2][0]
    return v if v[2] > 0 else -v


def backbone_normal(pos):
    """Normal to the zigzag (backbone) plane = the LEAST-variance direction of the C atoms."""
    c = pos - pos.mean(0)
    return np.linalg.svd(c, full_matrices=False)[2][2]


def xy_at_height(pos, z):
    """(x,y) of a chain at height z, by interpolating along its backbone carbons."""
    order = np.argsort(pos[:, 2])
    p = pos[order]
    if z <= p[0, 2] or z >= p[-1, 2]:
        return None
    k = np.searchsorted(p[:, 2], z)
    z0, z1 = p[k - 1, 2], p[k, 2]
    if z1 == z0:
        return p[k, :2]
    t = (z - z0) / (z1 - z0)
    return p[k - 1, :2] * (1 - t) + p[k, :2] * t


def psi_n(points, cell_xy, n, n_neigh=4):
    """2D bond-orientational order parameter of a periodic point set."""
    N = len(points)
    if N < n_neigh + 1:
        return np.nan
    L = np.array([cell_xy[0], cell_xy[1]])
    d = points[:, None, :] - points[None, :, :]
    d -= L * np.round(d / L)  # minimum image in x,y
    r = np.linalg.norm(d, axis=-1)
    np.fill_diagonal(r, np.inf)
    vals = []
    for j in range(N):
        nb = np.argsort(r[j])[:n_neigh]
        th = np.arctan2(d[j, nb, 1], d[j, nb, 0])
        vals.append(np.abs(np.exp(1j * n * th).mean()))
    return float(np.mean(vals))


def analyze(atoms, label="", n_heights=22):
    sym = np.array(atoms.get_chemical_symbols())
    g = atoms.arrays["group"]
    z_surf = atoms.positions[(sym == "Cd") & (g != 0)][:, 2].max()  # top Cd plane

    chains = ligand_chains(atoms)
    cell_xy = atoms.cell.lengths()[:2]
    a0 = atoms.info.get("a0", A0_EXP)
    A_site = a0**2 / 2

    # ---- per-chain tilt, azimuth, setting angle ----
    tilts, azis, sets_, gauche = [], [], [], []
    for ch in chains:
        p = atoms.positions[ch]
        ax = chain_axis(p)
        th = np.degrees(np.arccos(np.clip(ax[2], -1, 1)))
        tilts.append(th)
        azis.append(np.degrees(np.arctan2(ax[1], ax[0])) % 360.0)
        # setting angle: rotate the backbone-plane normal into the plane perpendicular to
        # the chain axis, and measure its angle there. Defined mod 180 (a plane, not a vector).
        nrm = backbone_normal(p)
        e1 = np.cross(ax, [0, 0, 1.0])
        if np.linalg.norm(e1) < 1e-6:
            e1 = np.array([1.0, 0, 0])
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(ax, e1)
        sets_.append(np.degrees(np.arctan2(nrm @ e2, nrm @ e1)) % 180.0)
        # gauche fraction from the backbone dihedrals
        q = p[np.argsort(p[:, 2])]
        for k in range(len(q) - 3):
            b1, b2, b3 = q[k + 1] - q[k], q[k + 2] - q[k + 1], q[k + 3] - q[k + 2]
            n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
            if np.linalg.norm(n1) < 1e-8 or np.linalg.norm(n2) < 1e-8:
                continue
            n1 /= np.linalg.norm(n1)
            n2 /= np.linalg.norm(n2)
            m = np.cross(n1, b2 / np.linalg.norm(b2))
            dih = abs(np.degrees(np.arctan2(m @ n2, n1 @ n2)))
            gauche.append(dih < 120.0)

    tilts = np.array(tilts)
    azis = np.array(azis)
    sets_ = np.array(sets_)

    # tilt-azimuth collective order (4-fold-symmetrised: the lattice has 4-fold symmetry)
    az_order = float(np.abs(np.exp(4j * np.radians(azis)).mean()))

    # ---- herringbone (c(2x2) staggered setting-angle) order parameter ----
    anchors = np.array([atoms.positions[ch][:, 2].argmin() for ch in chains])
    base_xy = np.array([atoms.positions[ch][atoms.positions[ch][:, 2].argmin(), :2]
                        for ch in chains])
    s = a0 / np.sqrt(2)
    idx = np.round(base_xy / s).astype(int)
    stagger = (-1.0) ** (idx[:, 0] + idx[:, 1])
    uniform_set = float(np.abs(np.exp(2j * np.radians(sets_)).mean()))
    herring = float(np.abs((stagger * np.exp(2j * np.radians(sets_))).mean()))

    # ---- THE MONEY PLOT: psi_4 / psi_6 vs height above the surface ----
    top_z = min(atoms.positions[ch][:, 2].max() for ch in chains)
    heights = np.linspace(z_surf + 1.0, top_z - 0.5, n_heights)
    prof = []
    for z in heights:
        pts = [xy_at_height(atoms.positions[ch], z) for ch in chains]
        pts = np.array([p for p in pts if p is not None])
        if len(pts) < 8:
            continue
        prof.append(dict(z=float(z - z_surf),
                         psi4=psi_n(pts, cell_xy, 4, 4),
                         psi6=psi_n(pts, cell_xy, 6, 6),
                         n=len(pts)))

    # REFERENCE: the Cd anchor lattice itself. It is square by construction and is FIXED
    # (it is the crystal). Every psi below must be judged against this, not against the
    # bottom of the chain profile -- the chains are already displaced ~1.5 A from their Cd
    # by the carboxylate head swing, so even the lowest chain slice is not the anchor lattice.
    cd = (sym == "Cd") & (g != 0)
    ztop = atoms.positions[cd][:, 2].max()
    anch = atoms.positions[cd & (np.abs(atoms.positions[:, 2] - ztop) < 0.6)][:, :2]
    anchor_psi4 = psi_n(anch, cell_xy, 4, 4)
    anchor_psi6 = psi_n(anch, cell_xy, 6, 6)

    # mid-chain averages: more robust than a single slice
    mid = [p for p in prof if 4.0 < p["z"] < 13.0] or prof
    psi4_mid = float(np.mean([p["psi4"] for p in mid])) if mid else float("nan")
    psi6_mid = float(np.mean([p["psi6"] for p in mid])) if mid else float("nan")

    pred_tilt = float(np.degrees(np.arccos(min(A_CHAIN_0K / A_site, 1.0))))
    out = dict(
        label=label, n_chains=len(chains),
        A_site=float(A_site), coverage_per_nm2=float(100.0 / A_site),
        tilt_mean=float(tilts.mean()), tilt_std=float(tilts.std()),
        tilt_median=float(np.median(tilts)),
        tilt_predicted_area_law=pred_tilt,
        azimuth_order_4fold=az_order,
        setting_uniform_order=uniform_set,
        setting_herringbone_order=herring,
        gauche_fraction=float(np.mean(gauche)) if gauche else 0.0,
        anchor_psi4=anchor_psi4, anchor_psi6=anchor_psi6,
        psi4_mid=psi4_mid, psi6_mid=psi6_mid,
        profile=prof,
    )
    if prof:
        out["psi4_bottom"] = prof[0]["psi4"]
        out["psi6_bottom"] = prof[0]["psi6"]
        out["psi4_top"] = prof[-1]["psi4"]
        out["psi6_top"] = prof[-1]["psi6"]
    return out


def report(r):
    print(f"\n=== {r['label']} ===")
    print(f"  chains {r['n_chains']}   coverage {r['coverage_per_nm2']:.2f} /nm^2   "
          f"A_site {r['A_site']:.2f} A^2")
    print(f"  TILT        {r['tilt_mean']:5.1f} +- {r['tilt_std']:4.1f} deg   "
          f"(area-law prediction {r['tilt_predicted_area_law']:.1f} deg)")
    print(f"  tilt azimuth order (4-fold)   {r['azimuth_order_4fold']:.3f}   "
          f"(1 = all chains lean the same way)")
    print(f"  setting angle: uniform {r['setting_uniform_order']:.3f} | "
          f"HERRINGBONE {r['setting_herringbone_order']:.3f}")
    print(f"  gauche fraction  {100*r['gauche_fraction']:.1f} %  "
          f"(0 = perfectly all-trans)")
    if "psi4_bottom" in r:
        print(f"\n  PACKING SYMMETRY vs HEIGHT   (psi4 = square, psi6 = triangular)")
        print(f"     {'z above surface':>16} {'psi4':>7} {'psi6':>7}")
        for p in r["profile"]:
            bar = "sq" if p["psi4"] > p["psi6"] else "TRI"
            print(f"     {p['z']:14.1f} A {p['psi4']:7.3f} {p['psi6']:7.3f}   {bar}")
        print(f"\n  reference  Cd ANCHOR lattice (fixed, square) : "
              f"psi4={r['anchor_psi4']:.3f}  psi6={r['anchor_psi6']:.3f}")
        print(f"             CHAINS, mid-chain average         : "
              f"psi4={r['psi4_mid']:.3f}  psi6={r['psi6_mid']:.3f}")
        print("             (calibration: ideal square = 1.000/0.005 ; "
              "ideal triangular = 0.270/1.000)")
        if r["psi6_mid"] > r["psi4_mid"] and r["psi6_mid"] > 0.60:
            print("  => TRIANGULAR: the chains leave the square anchor lattice and pack "
                  "hexagonally,\n     while their Cd anchors stay square.")
        elif r["psi6_mid"] > r["anchor_psi6"] + 0.20:
            print("  => PARTIAL: the chain lattice is distorting away from square toward "
                  "hexagonal.")
        else:
            print("  => SQUARE: the chains stay on the square anchor lattice.")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("paths", nargs="+", help="relaxed .xyz files (globs ok)")
    p.add_argument("--out", default="runs/analysis.json")
    a = p.parse_args()

    files = []
    for g_ in a.paths:
        files.extend(sorted(glob.glob(g_)))
    allr = []
    for f in files:
        at = read(f)
        if "group" not in at.arrays:
            print(f"skip {f}: no 'group' array (not built by geometry.py)")
            continue
        r = analyze(at, label=os.path.basename(f).replace("_relaxed.xyz", ""))
        report(r)
        allr.append(r)
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w") as fh:
        json.dump(allr, fh, indent=2)
    print(f"\n[written {a.out}]")

"""Sanity-check the built structure BEFORE spending any GPU time on it.

Checks, in order of how badly they would ruin a run:
  1. no atom pair closer than a hard clash threshold  (a clash -> exploding forces)
  2. Cd-Se, Cd-O, C-O, C-C, C-H bond lengths are in physical windows
  3. every Cd is 4-coordinate, every interior Se 4-coordinate  (charge balance sanity)
  4. stoichiometry / charge balance: n_ligand == n_surface_Cd on each face
  5. the vacuum gap really is what we think it is (periodic images must not touch)
"""

from __future__ import annotations

import sys
import numpy as np
from ase.neighborlist import neighbor_list

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from geometry import build_npl, frozen_mask  # noqa: E402


def check(atoms, verbose=True):
    ok = True
    n = len(atoms)
    sym = np.array(atoms.get_chemical_symbols())
    g = atoms.arrays["group"]

    def say(good, msg):
        nonlocal ok
        ok = ok and good
        if verbose:
            print(f"  [{'ok ' if good else 'FAIL'}] {msg}")

    print(f"\n=== {n} atoms | cell {atoms.cell.lengths().round(2)} ===")
    for e in ("Cd", "Se", "C", "O", "H"):
        print(f"    {e:2s} {int((sym == e).sum()):5d}")
    print(f"    frozen {int(frozen_mask(atoms).sum())} / {n}"
          f"  ({100*frozen_mask(atoms).sum()/n:.0f}%)")

    # ---- 1. clashes ----
    i, j, d = neighbor_list("ijd", atoms, cutoff=1.4)
    m = i < j
    i, j, d = i[m], j[m], d[m]
    bad = []
    for a, b, dd in zip(i, j, d):
        pair = tuple(sorted((sym[a], sym[b])))
        # legitimate short bonds
        if pair == ("C", "H") and dd > 0.95:
            continue
        if pair == ("H", "H") and dd > 1.6:
            continue
        if pair == ("C", "O") and dd > 1.15:
            continue
        if pair == ("C", "C") and dd > 1.40:
            continue
        bad.append((sym[a], sym[b], round(float(dd), 2)))
    say(not bad, f"no steric clashes below 1.4 A  ({len(bad)} found{': ' + str(bad[:5]) if bad else ''})")

    # ---- 2. bond lengths ----
    # per-pair cutoffs: a blanket cutoff would pick up 1-3 pairs (e.g. the 2.5 A H...H
    # across a CH2) and mis-report them as bonds.
    windows = {
        ("Cd", "Se"): (2.50, 2.75, 3.10),
        ("Cd", "O"): (2.15, 2.55, 2.70),
        ("C", "O"): (1.18, 1.38, 1.60),
        ("C", "C"): (1.45, 1.60, 1.80),
        ("C", "H"): (1.00, 1.15, 1.30),
    }
    for pair, (lo, hi, rc) in windows.items():
        i, j, d = neighbor_list("ijd", atoms, cutoff={pair: rc, pair[::-1]: rc})
        m = i < j
        d = d[m]
        if d.size == 0:
            say(False, f"{pair}: NO bonds found")
            continue
        say(lo <= d.min() and d.max() <= hi,
            f"{pair[0]:2s}-{pair[1]:2s}  n={d.size:5d}  "
            f"min={d.min():.3f} max={d.max():.3f}  (want {lo}-{hi})")

    # ---- 3. coordination ----
    cut = {("Cd", "Se"): 3.1, ("Cd", "O"): 2.7, ("C", "C"): 1.8,
           ("C", "O"): 1.6, ("C", "H"): 1.3, ("Se", "Cd"): 3.1,
           ("O", "Cd"): 2.7, ("O", "C"): 1.6, ("H", "C"): 1.3}
    i, j = neighbor_list("ij", atoms, cutoff=cut)
    cn = np.bincount(i, minlength=n)
    info = atoms.info
    n_layers = 2 * info["n_ml"] + 1
    dz = info["a0"] / 4.0
    z = atoms.positions[:, 2] - atoms.positions[:, 2].min()
    z0 = z[sym == "Cd"].min()  # bottom Cd layer height

    cd = sym == "Cd"
    se = sym == "Se"
    say(bool((cn[cd] == 4).all()), f"every Cd is 4-coordinate (2 Se + 2 O for surface Cd) "
                                   f"[range {cn[cd].min()}-{cn[cd].max()}]")
    # interior Se are 4-coordinate; there are no surface Se on the (001) faces
    say(bool((cn[se] == 4).all()), f"every Se is 4-coordinate [range {cn[se].min()}-{cn[se].max()}]")

    c = sym == "C"
    say(bool(((cn[c] >= 3) & (cn[c] <= 4)).all()), f"every C has 3-4 neighbours [range {cn[c].min()}-{cn[c].max()}]")
    h = sym == "H"
    say(bool((cn[h] == 1).all()), f"every H has exactly 1 neighbour [range {cn[h].min()}-{cn[h].max()}]")

    # ---- 4. charge balance ----
    nx, ny = info["nx"], info["ny"]
    n_cd, n_se = int(cd.sum()), int(se.sum())
    n_lig = int((sym == "O").sum()) // 2
    net = 2 * n_cd - 2 * n_se - n_lig  # Cd2+, Se2-, carboxylate 1-
    say(n_cd == (info["n_ml"] + 1) * nx * ny, f"n_Cd = (n_ml+1)*nx*ny = {n_cd}")
    say(n_se == info["n_ml"] * nx * ny, f"n_Se = n_ml*nx*ny = {n_se}")
    say(n_lig == 2 * nx * ny, f"n_ligand = 2*nx*ny = {n_lig}  (1 per surface Cd, both faces)")
    say(net == 0, f"NET CHARGE = 2*{n_cd} - 2*{n_se} - {n_lig} = {net}  (must be 0)")

    # ---- 5. vacuum ----
    zt = z.max()
    gap = atoms.cell[2, 2] - (zt - z.min())
    say(gap > 12.0, f"vacuum gap between periodic images = {gap:.1f} A (need > 2*r_cut = 12 A)")

    # ---- geometry summary ----
    print(f"    surface square lattice s      = {info['s']:.3f} A")
    print(f"    area per ligand               = {info['s']**2:.2f} A^2  "
          f"({100.0/info['s']**2:.2f} ligands/nm^2)")
    print(f"    inorganic slab thickness      = {(n_layers-1)*dz:.2f} A")
    print(f"    chain tilt (initial)          = {info['chain_tilt_deg']:.1f} deg from normal")
    return ok


if __name__ == "__main__":
    all_ok = True
    for nx, ny, nc in ((2, 2, 10), (6, 6, 10), (8, 8, 10)):
        a = build_npl(n_ml=4, nx=nx, ny=ny, n_carbon_top=nc, chain_tilt_deg=0.0)
        all_ok &= check(a)
    print("\n" + ("ALL CHECKS PASSED" if all_ok else "*** SOME CHECKS FAILED ***"))
    sys.exit(0 if all_ok else 1)

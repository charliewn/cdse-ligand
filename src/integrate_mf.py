"""Integrate the constrained-MD mean forces into the permeability PMF W(z).

W(z) = - integral <F_z>(z') dz', by cumulative trapezoid over the windows, with the error
propagated from each window's block-average standard error. Referenced to the vacuum plateau
(high z), so W -> 0 far from the shell. Reports the barrier (max of W on the vacuum side of
the surface well) and the surface well depth.
"""

from __future__ import annotations

import argparse
import glob
import json
import os

import numpy as np


def load(mf_dir):
    z0, fz, se = [], [], []
    for jf in sorted(glob.glob(f"{mf_dir}/*.json")):
        m = json.load(open(jf))
        if "mean_Fz" not in m:
            continue
        z0.append(m["z0"])
        fz.append(m["mean_Fz"])
        se.append(m.get("stderr_Fz", np.nan))
    o = np.argsort(z0)
    return np.array(z0)[o], np.array(fz)[o], np.array(se)[o]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--mf-dir", default="runs/permeate/mf")
    p.add_argument("--out", default="runs/permeate/pmf_mf")
    p.add_argument("--surface-z", type=float, default=6.0,
                   help="z below which is 'surface side' (for barrier vs well bookkeeping)")
    a = p.parse_args()

    z, F, se = load(a.mf_dir)
    if len(z) < 3:
        print(f"only {len(z)} windows in {a.mf_dir}; run more.")
        return
    print(f"{len(z)} windows, z0 {z.min():.1f}..{z.max():.1f} A")

    # W(z) = -∫ F dz  (cumulative trapezoid from the LOW-z end up)
    dz = np.diff(z)
    incr = -0.5 * (F[:-1] + F[1:]) * dz          # -∫ over each interval
    W = np.concatenate([[0.0], np.cumsum(incr)])
    # error: each trapezoid ~ dz*sqrt(se_i^2+se_j^2)/2, accumulate in quadrature
    seg_err = 0.5 * dz * np.sqrt(np.nan_to_num(se[:-1]) ** 2 + np.nan_to_num(se[1:]) ** 2)
    Werr = np.concatenate([[0.0], np.sqrt(np.cumsum(seg_err ** 2))])

    # reference to the vacuum plateau (highest-z 20%)
    hi = z > (z.max() - 0.2 * (z.max() - z.min()))
    W = W - np.median(W[hi])

    vac = z > a.surface_z
    barrier = float(np.nanmax(W[vac])) if vac.any() else float("nan")
    barrier_z = float(z[vac][np.nanargmax(W[vac])]) if vac.any() else float("nan")
    well = float(np.nanmin(W))
    well_z = float(z[np.nanargmin(W)])

    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    np.savetxt(f"{a.out}.dat", np.column_stack([z, W, W * 23.061, Werr * 23.061]),
               header="z(A)  W(eV)  W(kcal/mol)  Werr(kcal/mol)")
    summ = dict(n_windows=len(z), barrier_eV=barrier, barrier_kcal=barrier * 23.061,
                barrier_z=barrier_z, well_eV=well, well_kcal=well * 23.061, well_z=well_z)
    json.dump(summ, open(f"{a.out}.json", "w"), indent=2)

    print(f"\n  PMF barrier = {barrier:+.3f} eV = {barrier*23.061:+.1f} kcal/mol  "
          f"at z={barrier_z:.1f} A")
    print(f"  surface well = {well:+.3f} eV = {well*23.061:+.1f} kcal/mol at z={well_z:.1f} A")
    print(f"  (barrier is the free-energy cost to REACH the surface from the solvent side;")
    print(f"   well is the driving force to STAY once there. Neutral-Pb / steric+vdW only.)")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(2, 1, figsize=(8, 8), sharex=True,
                               gridspec_kw=dict(height_ratios=[2, 1]))
        ax[0].fill_between(z, (W - Werr) * 23.061, (W + Werr) * 23.061, alpha=.25, color="#2b6cb0")
        ax[0].plot(z, W * 23.061, "o-", color="#2b6cb0")
        ax[0].axhline(0, ls=":", c="gray")
        ax[0].set_ylabel("W(z)  (kcal/mol)")
        ax[0].set_title("Pb permeability PMF (mean-force TI, neutral probe)\n"
                        f"barrier {barrier*23.061:+.1f} kcal/mol, "
                        f"well {well*23.061:+.1f} kcal/mol")
        ax[1].axhline(0, ls=":", c="gray")
        ax[1].errorbar(z, F, yerr=se, fmt="o-", color="#c05621", ms=3)
        ax[1].set_ylabel("mean force <F_z>  (eV/A)")
        ax[1].set_xlabel("z above surface (A)")
        plt.tight_layout()
        plt.savefig(f"{a.out}.png", dpi=130)
        print(f"  [plot: {a.out}.png]")
    except Exception as e:
        print(f"  (plot skipped: {e})")


if __name__ == "__main__":
    main()

"""WHAM: combine umbrella-sampling windows into the unbiased PMF W(z).

Standard 1D Weighted Histogram Analysis Method (Kumar et al., J.Comput.Chem. 13, 1011, 1992).
Self-contained -- no external WHAM binary. Reads the per-window z time series written by
permeate_us.py, iterates the WHAM equations to self-consistency, and outputs W(z) in eV and
kcal/mol plus a barrier/well summary and a diagnostic plot of the window histograms (to
eyeball overlap -- gaps here mean you need more windows).
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import sys

import numpy as np

KB = 8.617333e-5  # eV/K


def wham(windows, T=300.0, bins=200, z_range=None, tol=1e-8, max_iter=200000):
    """windows: list of dict(z0, k, samples[np.array]). Returns (z_centers, W_eV)."""
    kT = KB * T
    all_z = np.concatenate([w["samples"] for w in windows])
    lo, hi = (all_z.min(), all_z.max()) if z_range is None else z_range
    edges = np.linspace(lo, hi, bins + 1)
    zc = 0.5 * (edges[:-1] + edges[1:])

    hist = np.array([np.histogram(w["samples"], bins=edges)[0] for w in windows], float)
    N = hist.sum(axis=1)                                   # samples per window
    n_z = hist.sum(axis=0)                                 # total counts per bin
    # bias potential of each window at each bin center: 1/2 k (z - z0)^2
    c = np.array([np.exp(-0.5 * w["k"] * (zc - w["z0"]) ** 2 / kT) for w in windows])

    f = np.zeros(len(windows))                             # free-energy offsets (in kT)
    for it in range(max_iter):
        # P(z) = sum_bin counts / sum_i N_i exp(f_i) c_i(z)
        denom = (N[:, None] * np.exp(f)[:, None] * c).sum(axis=0)
        denom[denom < 1e-300] = 1e-300
        P = n_z / denom
        f_new = -np.log((c * P[None, :]).sum(axis=1))
        f_new -= f_new[0]
        if np.max(np.abs(f_new - f)) < tol:
            f = f_new
            break
        f = f_new

    P[P < 1e-300] = 1e-300
    W = -kT * np.log(P)
    W -= W[np.isfinite(W)].min()
    return zc, W, hist, edges, it


def load_windows(us_dir):
    windows = []
    for jf in sorted(glob.glob(f"{us_dir}/*.json")):
        meta = json.load(open(jf))
        dat = jf[:-5] + ".dat"
        if not os.path.exists(dat):
            continue
        s = np.loadtxt(dat)
        if s.size < 10:
            continue
        windows.append(dict(z0=meta["z0"], k=meta["k"], T=meta.get("T", 300.0),
                            samples=np.atleast_1d(s), tag=meta["tag"]))
    return windows


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--us-dir", default="runs/permeate/us")
    p.add_argument("--temp", type=float, default=300.0)
    p.add_argument("--bins", type=int, default=200)
    p.add_argument("--out", default="runs/permeate/pmf")
    p.add_argument("--equil-frac", type=float, default=0.0,
                   help="discard this leading fraction of each window as extra equilibration")
    a = p.parse_args()

    windows = load_windows(a.us_dir)
    if len(windows) < 3:
        print(f"only {len(windows)} windows found in {a.us_dir} -- need more.")
        sys.exit(1)
    if a.equil_frac > 0:
        for w in windows:
            n = len(w["samples"])
            w["samples"] = w["samples"][int(a.equil_frac * n):]

    windows.sort(key=lambda w: w["z0"])
    print(f"{len(windows)} windows, z0 from {windows[0]['z0']:.1f} to {windows[-1]['z0']:.1f} A")

    zc, W, hist, edges, nit = wham(windows, T=a.temp, bins=a.bins)
    print(f"WHAM converged in {nit} iterations")

    # reference W to the vacuum plateau (the highest-z 20% of the profile)
    hi_mask = zc > (zc.max() - 0.2 * (zc.max() - zc.min()))
    W = W - np.median(W[hi_mask])

    # barrier = max of W above the surface well; well = min of W
    surf_side = zc < 6.0
    vac_side = zc > 6.0
    barrier = float(np.nanmax(W[vac_side])) if vac_side.any() else float("nan")
    well = float(np.nanmin(W))
    well_z = float(zc[np.nanargmin(W)])

    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    np.savetxt(f"{a.out}.dat", np.column_stack([zc, W, W * 23.061]),
               header="z(A above surface)  W(eV)  W(kcal/mol)")
    summ = dict(temp=a.temp, n_windows=len(windows),
                barrier_eV=barrier, barrier_kcal=barrier * 23.061,
                well_eV=well, well_kcal=well * 23.061, well_z=well_z)
    json.dump(summ, open(f"{a.out}.json", "w"), indent=2)

    print(f"\n  PMF barrier (finite-T, {a.temp:.0f} K) = {barrier:.3f} eV "
          f"= {barrier*23.061:.1f} kcal/mol")
    print(f"  surface well = {well:.3f} eV = {well*23.061:.1f} kcal/mol at z={well_z:.1f} A")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(2, 1, figsize=(8, 8), sharex=True,
                               gridspec_kw=dict(height_ratios=[2, 1]))
        ax[0].plot(zc, W * 23.061, "-", lw=2, color="#2b6cb0")
        ax[0].axhline(0, ls=":", c="gray")
        ax[0].set_ylabel("W(z)  (kcal/mol)")
        ax[0].set_title(f"Pb permeability PMF through the ligand shell ({a.temp:.0f} K)\n"
                        f"barrier {barrier*23.061:.1f} kcal/mol, well {well*23.061:.1f} kcal/mol")
        cz = 0.5 * (edges[:-1] + edges[1:])
        for w, h in zip(windows, hist):
            ax[1].plot(cz, h / max(h.max(), 1), lw=0.8)
        ax[1].set_ylabel("window histograms\n(overlap check)")
        ax[1].set_xlabel("z above surface (A)")
        plt.tight_layout()
        plt.savefig(f"{a.out}.png", dpi=130)
        print(f"  [plot: {a.out}.png -- check the bottom panel for histogram overlap]")
    except Exception as e:
        print(f"  (plot skipped: {e})")


if __name__ == "__main__":
    main()

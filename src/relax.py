"""0 K ("cold") ground-state search for the ligand shell: multi-start relaxation.

WHY MULTI-START AND NOT ONE RELAXATION
--------------------------------------
A perfectly symmetric upright monolayer is a STATIONARY POINT of the energy: every
symmetry-odd force (collective tilt, sublattice-staggered rotation) cancels by symmetry.
LBFGS/FIRE will sit there, report fmax ~ 0, and hand you a "converged" structure that is
actually a saddle. The literature on alkanethiol SAMs is emphatic about this.

So we (a) rattle every free atom to break the symmetry, and (b) start from a spread of
physically-motivated initial conditions, relax each, and keep the lowest. Reporting the
SPREAD of final energies is part of the result: if all starts fall into one basin, that is
evidence we found the ground state; if they don't, we haven't, and we say so.

Each IC is independent -> run them on separate GPUs with --ic to parallelise.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
from ase.constraints import FixAtoms
from ase.io import read, write
from ase.optimize import FIRE, LBFGS

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from calc import make_calc, set_slab_pbc  # noqa: E402
from geometry import build_npl, frozen_mask  # noqa: E402

A0 = 6.118  # MACE-MH-1[omat_pbe]+D3 equilibrium a0 -> build at the MODEL's own lattice
#             constant, otherwise the slab carries a spurious biaxial strain that would
#             itself tilt the ligands.

# (label, chain_tilt, head_azimuth, azimuth_jitter, rattle, seed)
#
# WHY EVERY TILTED IC HAS azimuth_jitter = 0
# ------------------------------------------
# Measured: azimuthal jitter is fatal once the chains are tilted. A tilted C12 chain's top
# carbon sits ~6 A off its anchor, so a few degrees of azimuth difference between neighbours
# swings their tops ~1 A into each other -- at this coverage that is a hard clash (down to
# 0.69 A). Uniform azimuth builds cleanly at EVERY tilt; only the jitter breaks it.
# That is not a bug, it is the physics: the shell is so crowded that the chains can only lean
# COHERENTLY. Independent per-chain leaning is geometrically forbidden.
# So tilted ICs are seeded with a uniform lean and symmetry is broken by the atom-level
# rattle instead (which is small and isotropic, and cannot create this artifact).
ICS = [
    ("straight",       0.0, 45.0,  0.0, 0.05, 0),   # <- the picture: chains normal to the surface
    ("straight_j10a",  0.0, 45.0, 10.0, 0.10, 1),
    ("straight_j10b",  0.0, 45.0, 10.0, 0.10, 2),
    ("straight_100",   0.0,  0.0, 10.0, 0.10, 3),   # head combed along <100> instead of <110>
    ("tilt15_110",    15.0, 45.0,  5.0, 0.05, 4),
    ("tilt25_110",    25.0, 45.0,  0.0, 0.10, 5),
    ("tilt34_110",    34.0, 45.0,  0.0, 0.10, 6),   # the anchor-natural tilt
    ("tilt25_100",    25.0,  0.0,  0.0, 0.10, 7),
    ("tilt34_100",    34.0,  0.0,  0.0, 0.10, 8),
    ("disordered",     0.0, 45.0, 30.0, 0.15, 9),   # deliberately messy start (tilt=0, so safe)
    ("tilt20_110r",   20.0, 45.0,  0.0, 0.15, 10),  # bigger rattle instead of azimuth jitter
    ("tilt25_225",    25.0, 22.5,  0.0, 0.10, 11),
]


def build_ic(name, nx, ny, n_ml, nc_top, nc_bot, n_frozen, vacuum):
    for label, tilt, az, jit, rat, seed in ICS:
        if label != name:
            continue
        at = build_npl(n_ml=n_ml, nx=nx, ny=ny, a0=A0, n_carbon_top=nc_top,
                       n_carbon_bot=nc_bot, chain_tilt_deg=tilt, head_azimuth_deg=az,
                       azimuth_jitter_deg=jit, n_frozen_layers=n_frozen, rng_seed=seed)
        set_slab_pbc(at, vacuum=vacuum)
        # rattle ONLY the free atoms -- the frozen face must stay exactly where it is
        free = ~frozen_mask(at)
        rng = np.random.default_rng(1000 + seed)
        at.positions[free] += rng.normal(0.0, rat, at.positions[free].shape)
        at.set_constraint(FixAtoms(mask=frozen_mask(at)))
        at.info["ic"] = label
        return at
    raise KeyError(f"unknown IC {name!r}; choices: {[c[0] for c in ICS]}")


def relax_one(atoms, outdir, fmax=0.02, max_steps=1500, fire_steps=150, dtype="float64"):
    os.makedirs(outdir, exist_ok=True)
    label = atoms.info["ic"]
    atoms.calc = make_calc(dtype=dtype, cueq=True, dispersion=True, d3_cutoff=12.0,
                           verbose=False)
    e0 = atoms.get_potential_energy()
    write(f"{outdir}/{label}_initial.xyz", atoms)

    t0 = time.perf_counter()
    # FIRE first: robust against the initial strain at the carboxylate head.
    # LBFGS after: far fewer force calls to reach a tight fmax (and force calls are ~1 s).
    opt = FIRE(atoms, trajectory=f"{outdir}/{label}.traj", logfile=f"{outdir}/{label}.log")
    opt.run(fmax=fmax, steps=fire_steps)
    nfire = opt.get_number_of_steps()
    if atoms.get_forces().max() > fmax:
        opt = LBFGS(atoms, trajectory=f"{outdir}/{label}.traj",
                    logfile=f"{outdir}/{label}.log", append_trajectory=True)
        opt.run(fmax=fmax, steps=max_steps - nfire)
    dt = time.perf_counter() - t0

    f = np.linalg.norm(atoms.get_forces(), axis=1)
    free = ~frozen_mask(atoms)
    e1 = atoms.get_potential_energy()
    n_lig = int((np.array(atoms.get_chemical_symbols()) == "O").sum()) // 2
    res = dict(ic=label, E_initial=float(e0), E_final=float(e1),
               dE=float(e1 - e0), E_per_ligand=float(e1 / n_lig),
               fmax=float(f[free].max()), n_atoms=len(atoms), n_ligand=n_lig,
               steps=int(opt.get_number_of_steps() + nfire), seconds=dt,
               converged=bool(f[free].max() <= fmax * 1.5))
    write(f"{outdir}/{label}_relaxed.xyz", atoms)
    with open(f"{outdir}/{label}.json", "w") as fh:
        json.dump(res, fh, indent=2)
    print(f"[{label}] E={e1:.3f} eV  ({e1/n_lig:.4f} eV/ligand)  fmax={res['fmax']:.4f}  "
          f"{res['steps']} steps  {dt/60:.1f} min  converged={res['converged']}", flush=True)
    return res


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--ic", default="all", help="IC label, comma-list, or 'all'")
    p.add_argument("--nx", type=int, default=8)
    p.add_argument("--ny", type=int, default=8)
    p.add_argument("--n-ml", type=int, default=4)
    p.add_argument("--nc-top", type=int, default=12, help="carbons in the live ligand")
    p.add_argument("--nc-bot", type=int, default=2, help="carbons in the frozen passivant")
    p.add_argument("--n-frozen", type=int, default=3)
    p.add_argument("--vacuum", type=float, default=20.0)
    p.add_argument("--fmax", type=float, default=0.02)
    p.add_argument("--max-steps", type=int, default=1500)
    p.add_argument("--out", default="runs/relax")
    a = p.parse_args()

    names = [c[0] for c in ICS] if a.ic == "all" else a.ic.split(",")
    os.makedirs(a.out, exist_ok=True)

    # Resume: skip ICs that already have a result (so a re-launch costs nothing extra).
    todo = [n for n in names if not os.path.exists(f"{a.out}/{n}.json")]
    if len(todo) < len(names):
        print(f"[resume] already done: {sorted(set(names) - set(todo))}", flush=True)

    results = []
    for nm in todo:
        # One bad initial condition must NOT abort the sweep (it did, on the first run).
        try:
            at = build_ic(nm, a.nx, a.ny, a.n_ml, a.nc_top, a.nc_bot, a.n_frozen, a.vacuum)
            results.append(relax_one(at, a.out, fmax=a.fmax, max_steps=a.max_steps))
        except Exception as e:
            print(f"[{nm}] SKIPPED -- {type(e).__name__}: {e}", flush=True)

    # collect everything on disk, including ICs from earlier runs
    for nm in names:
        f = f"{a.out}/{nm}.json"
        if os.path.exists(f) and not any(r["ic"] == nm for r in results):
            results.append(json.load(open(f)))

    results.sort(key=lambda r: r["E_final"])
    print("\n=== ranked by total energy (lowest = best candidate ground state) ===")
    e0 = results[0]["E_final"]
    for r in results:
        print(f"  {r['ic']:16s} E = {r['E_final']:12.3f} eV   dE = "
              f"{1000*(r['E_final']-e0)/r['n_ligand']:+8.1f} meV/ligand   "
              f"{'ok' if r['converged'] else 'NOT CONVERGED'}")
    with open(f"{a.out}/summary.json", "w") as fh:
        json.dump(results, fh, indent=2)

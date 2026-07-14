"""Anneal + quench: the independent check that the 0 K multi-start didn't miss a basin.

Local relaxation can only slide downhill from where it starts. Annealing lets the film
melt its setting-angle/tilt order and re-freeze into whatever it actually prefers -- in
particular, the c(2x2) herringbone order that CANNOT be seeded by construction (see
geometry.py). If the anneal+quench lands at a LOWER energy than the best 0 K multi-start,
the multi-start missed the ground state and we say so.

Schedule: heat -> hold at T_hi -> slow linear cool -> quench to 0 K -> tight re-relax.
The frozen bottom face stays fixed throughout, so the slab cannot drift or curl.

RESUMABLE. This matters on a shared cluster: the MD is ~6.5 h and if SLURM evicts it at a
time limit you do NOT want to start over. Every `checkpoint` steps it writes restart.xyz
(positions AND momenta) plus restart.json (how many steps are done). Re-running with
--resume picks up mid-schedule and continues. Combined with a short --time, that means you
can ask for 4 h at a time, backfill quickly, and just resubmit until it finishes.

Honest cost note: the SAM literature anneals for 10-50 ns. At ~0.74 s per force call for
3392 atoms that is out of reach (10 ns would be ~5 months). What IS reachable is ~10-50 ps,
which is enough for LOCAL reordering (chain tilt, setting angle, gauche defects -- these
relax in tens of ps) but NOT for long-range domain growth. Say so in the writeup; do not
claim a converged anneal.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
from ase import units
from ase.constraints import FixAtoms
from ase.io import read, write
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution
from ase.optimize import LBFGS

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from calc import make_calc  # noqa: E402
from geometry import frozen_mask  # noqa: E402


def build_schedule(t_hi, ps_heat, ps_hold, ps_cool, dt_fs, n_cool_stages=40):
    """Flatten the whole anneal into a list of (n_steps, temperature) segments.

    Keeping the schedule as an explicit list is what makes resuming exact: we can replay
    it against a step counter and know precisely where we were.
    """
    seg = []
    n_hold = int((ps_heat + ps_hold) * 1000 / dt_fs)
    seg.append((n_hold, float(t_hi)))
    n_cool = int(ps_cool * 1000 / dt_fs)
    per = max(1, n_cool // n_cool_stages)
    for k in range(n_cool_stages):
        T = t_hi + (10.0 - t_hi) * (k + 1) / n_cool_stages
        seg.append((per, float(T)))
    return seg


def anneal(atoms, outdir, t_hi=400.0, ps_heat=2.0, ps_hold=6.0, ps_cool=8.0,
           dt_fs=0.5, friction=0.01, log_every=200, checkpoint=2000, fmax=0.02,
           resume=False):
    os.makedirs(outdir, exist_ok=True)
    traj = f"{outdir}/anneal.xyz"
    rst_x = f"{outdir}/restart.xyz"
    rst_j = f"{outdir}/restart.json"

    schedule = build_schedule(t_hi, ps_heat, ps_hold, ps_cool, dt_fs)
    total = sum(n for n, _ in schedule)

    done = 0
    if resume and os.path.exists(rst_j) and os.path.exists(rst_x):
        state = json.load(open(rst_j))
        done = int(state["done_steps"])
        prev = read(rst_x)
        atoms.positions[:] = prev.positions
        atoms.set_momenta(prev.get_momenta())
        print(f"[anneal] RESUMING at step {done}/{total} "
              f"({100*done/total:.0f}% done, {done*dt_fs/1000:.1f} ps in)", flush=True)
        if done >= total:
            print("[anneal] MD already complete; going straight to the final relaxation.")
    else:
        for f in (traj, rst_x, rst_j):
            if os.path.exists(f):
                os.remove(f)

    atoms.calc = make_calc(dtype="float32", cueq=True, dispersion=True, d3_cutoff=12.0,
                           verbose=False)
    free = ~frozen_mask(atoms)

    if done == 0:
        MaxwellBoltzmannDistribution(atoms, temperature_K=t_hi,
                                     rng=np.random.default_rng(0))
        atoms.set_momenta(np.where(free[:, None], atoms.get_momenta(), 0.0))

    dyn = Langevin(atoms, timestep=dt_fs * units.fs, temperature_K=t_hi,
                   friction=friction / units.fs)

    step = done
    t0 = time.perf_counter()

    def save_restart():
        atoms.calc = None if False else atoms.calc  # keep calc; ASE writes momenta anyway
        write(rst_x, atoms)
        with open(rst_j, "w") as fh:
            json.dump(dict(done_steps=int(step), total=int(total),
                           t_hi=t_hi, dt_fs=dt_fs), fh)

    if done < total:
        print(f"[anneal] {total} MD steps = {total*dt_fs/1000:.1f} ps at {dt_fs} fs "
              f"({'resuming' if done else 'starting'})", flush=True)
        # Walk the schedule with an ABSOLUTE position counter and compare it to `done`.
        # (Do not seed the counter with `done` and compare against `done` -- that never
        # skips anything, silently re-runs the whole heat segment, and overruns the total.)
        pos = 0
        for n_seg, T in schedule:
            seg_start, seg_end = pos, pos + n_seg
            pos = seg_end
            if seg_end <= done:                  # this segment finished in an earlier run
                continue
            todo = seg_end - max(seg_start, done)   # remaining steps (partial on resume)
            step = seg_end - todo
            dyn.set_temperature(temperature_K=T)
            while todo > 0:
                chunk = min(todo, checkpoint)
                dyn.run(chunk)
                step += chunk
                todo -= chunk
                e = atoms.get_potential_energy()
                print(f"  step {step:7d}/{total}  T_set={T:6.1f} K  "
                      f"T={atoms.get_temperature():6.1f} K  E={e:12.3f} eV  "
                      f"[{(time.perf_counter()-t0)/3600:.2f} h]", flush=True)
                write(traj, atoms, append=True)
                save_restart()
        assert step == total, f"schedule bookkeeping broken: ended at {step}, expected {total}"

    md_s = time.perf_counter() - t0
    write(f"{outdir}/quenched_md.xyz", atoms)

    print("[anneal] final 0 K relaxation (float64)", flush=True)
    atoms.calc = make_calc(dtype="float64", cueq=True, dispersion=True, d3_cutoff=12.0,
                           verbose=False)
    opt = LBFGS(atoms, logfile=f"{outdir}/requench.log")
    opt.run(fmax=fmax, steps=800)
    write(f"{outdir}/annealed_relaxed.xyz", atoms)

    e = atoms.get_potential_energy()
    n_lig = int((np.array(atoms.get_chemical_symbols()) == "O").sum()) // 2
    res = dict(E_final=float(e), E_per_ligand=float(e / n_lig),
               fmax=float(np.linalg.norm(atoms.get_forces(), axis=1)[free].max()),
               md_seconds=md_s, total_ps=(ps_heat + ps_hold + ps_cool), T_hi=t_hi,
               md_steps=int(total))
    with open(f"{outdir}/anneal.json", "w") as fh:
        json.dump(res, fh, indent=2)
    print(f"[anneal] E = {e:.3f} eV ({e/n_lig:.4f} eV/ligand)   MD {md_s/3600:.2f} h")
    return res


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("start", help="relaxed .xyz to anneal from (e.g. the best 0K candidate)")
    p.add_argument("--t-hi", type=float, default=400.0)
    p.add_argument("--ps-heat", type=float, default=2.0)
    p.add_argument("--ps-hold", type=float, default=6.0)
    p.add_argument("--ps-cool", type=float, default=8.0)
    p.add_argument("--checkpoint", type=int, default=2000,
                   help="write a restart file every N steps (2000 = every ~25 min)")
    p.add_argument("--resume", action="store_true",
                   help="continue from runs/anneal/restart.xyz if it exists")
    p.add_argument("--out", default="runs/anneal")
    a = p.parse_args()

    at = read(a.start)
    at.set_constraint(FixAtoms(mask=frozen_mask(at)))
    at.pbc = [True, True, False]
    anneal(at, a.out, t_hi=a.t_hi, ps_heat=a.ps_heat, ps_hold=a.ps_hold,
           ps_cool=a.ps_cool, checkpoint=a.checkpoint, resume=a.resume)

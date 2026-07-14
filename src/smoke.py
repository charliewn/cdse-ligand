"""Cheap pre-flight check. Run this on a NEW machine BEFORE queueing anything long.

It answers, in ~5 minutes on one GPU:
  1. Is the environment actually working (torch/cuda/mace/cueq/D3)?
  2. What GPU did SLURM give us, and how much memory does it have?
  3. Does the potential reproduce the two numbers the whole study rests on?
  4. How fast is a force call HERE -> how long will the real run take on THIS machine?
  5. What lateral size (NX) fits in this GPU's memory?

It deliberately does NOT run the production job. Nothing here takes more than a few minutes.
"""

from __future__ import annotations

import sys
import time

import numpy as np
import torch
from ase.build import bulk

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from calc import MODEL, make_calc, set_slab_pbc  # noqa: E402
from geometry import build_npl  # noqa: E402

A0_EXP = 6.077
REF = dict(a0=6.118, pe_area=17.16, ebind=-293.0)  # what the reference machine produced


def hr(t=""):
    print("\n" + "=" * 70)
    if t:
        print(t)
        print("=" * 70)


def main():
    ok = True

    hr("1. ENVIRONMENT")
    import ase
    import mace
    print(f"  python      {sys.version.split()[0]}")
    print(f"  torch       {torch.__version__}   cuda_available={torch.cuda.is_available()}")
    print(f"  ase         {ase.__version__}")
    print(f"  mace-torch  {mace.__version__}")
    try:
        import cuequivariance_torch  # noqa: F401
        import cuequivariance
        print(f"  cuequivariance {cuequivariance.__version__}  "
              f"{'<-- MUST be 0.6.x with torch 2.6' if torch.__version__.startswith('2.6') else ''}")
    except ImportError:
        print("  cuequivariance  *** NOT INSTALLED -- the run will need 27 GiB "
              "instead of 8 and be 4x slower ***")
        ok = False
    try:
        import torch_dftd  # noqa: F401
        print("  torch-dftd  present (D3 dispersion available)")
    except ImportError:
        print("  torch-dftd  *** NOT INSTALLED -- D3 is REQUIRED, the physics is wrong "
              "without it ***")
        ok = False
    print(f"  model       {MODEL}")

    if not torch.cuda.is_available():
        print("\n*** NO GPU VISIBLE. If this is a SLURM job, you forgot --gres=gpu:1 ***")
        return 1

    hr("2. THE GPU SLURM GAVE US")
    p = torch.cuda.get_device_properties(0)
    gib = p.total_memory / 2**30
    print(f"  {p.name}   {gib:.0f} GiB   sm_{p.major}{p.minor}   {p.multi_processor_count} SMs")

    # Are we sharing this GPU with someone else? It matters: a contended GPU can be ~60%
    # slower, which would make the projection below far too pessimistic and lead you to ask
    # SLURM for much more --time than you need (and wait longer in the queue for it).
    contended = False
    try:
        import subprocess
        used, util = subprocess.run(
            ["nvidia-smi", "--query-gpu=memory.used,utilization.gpu",
             "--format=csv,noheader,nounits", "-i", "0"],
            capture_output=True, text=True, check=True).stdout.strip().split(", ")
        if int(used) > 500:
            contended = True
            print(f"  !! {used} MiB already in use by someone else, GPU {util}% busy.")
            print("     The timings below will be PESSIMISTIC. Under SLURM with --gres=gpu:1")
            print("     you normally get the GPU to yourself, so the real run will be faster.")
    except Exception:
        pass

    hr("3. DOES THE POTENTIAL REPRODUCE? (the 2 numbers the study rests on)")
    calc = make_calc(dtype="float64", cueq=True, dispersion=True, d3_cutoff=12.0, verbose=False)

    # (a) bulk CdSe lattice constant
    a_s = np.linspace(6.00, 6.25, 6)
    e_s = []
    for a in a_s:
        at = bulk("CdSe", "zincblende", a=float(a), cubic=True)
        at.calc = calc
        e_s.append(at.get_potential_energy() / len(at))
    k = int(np.argmin(e_s))
    k = min(max(k, 1), len(a_s) - 2)
    c = np.polyfit(a_s[k - 1:k + 2], e_s[k - 1:k + 2], 2)
    a0 = -c[1] / (2 * c[0])
    d = abs(a0 - REF["a0"])
    print(f"  CdSe a0        = {a0:.4f} A   (reference machine: {REF['a0']:.4f};  "
          f"experiment {A0_EXP})   {'OK' if d < 0.01 else '*** MISMATCH ***'}")
    ok &= d < 0.01

    # (b) is D3 actually on? (the single easiest thing to get silently wrong)
    at = bulk("CdSe", "zincblende", a=6.118, cubic=True)
    at.calc = make_calc(dtype="float64", cueq=True, dispersion=False, verbose=False)
    e_nod3 = at.get_potential_energy()
    at.calc = calc
    e_d3 = at.get_potential_energy()
    print(f"  D3 contribution = {1000*(e_d3-e_nod3):.1f} meV / 8-atom cell   "
          f"{'OK (D3 is ON)' if abs(e_d3-e_nod3) > 1e-4 else '*** D3 IS NOT DOING ANYTHING ***'}")
    ok &= abs(e_d3 - e_nod3) > 1e-4

    hr("4. HOW FAST IS THIS GPU? (-> how long will the real run take here?)")
    print(f"  {'NX':>3} {'atoms':>6} {'ms/force-call':>14} {'peak GiB':>9}   fits in "
          f"{gib:.0f} GiB?")
    timings = {}
    for nx in (4, 6, 8):
        at = build_npl(n_ml=4, nx=nx, ny=nx, a0=REF["a0"], n_carbon_top=12, n_carbon_bot=2)
        set_slab_pbc(at, vacuum=20.0)
        at.calc = calc
        try:
            rng = np.random.default_rng(0)
            # WARM-UP MATTERS: cuEq compiles kernels per TENSOR SHAPE, so every new NX pays
            # a fresh compile on its first calls. With only 2 warm-ups that cost leaks into
            # the measurement and inflates it by ~50% -- which would make you ask SLURM for
            # far more --time than you need, and wait longer in the queue for it.
            for _ in range(4):
                at.positions += rng.normal(0, 1e-5, at.positions.shape)
                at.get_forces()
            torch.cuda.synchronize()
            torch.cuda.reset_peak_memory_stats()
            t0 = time.perf_counter()
            for _ in range(6):
                at.positions += rng.normal(0, 1e-5, at.positions.shape)
                at.get_forces()
            torch.cuda.synchronize()
            ms = (time.perf_counter() - t0) / 6 * 1e3
            mem = torch.cuda.max_memory_allocated() / 2**30
            timings[nx] = (ms, mem, len(at))
            print(f"  {nx:3d} {len(at):6d} {ms:14.0f} {mem:9.1f}   "
                  f"{'yes' if mem < 0.85 * gib else 'TOO BIG'}", flush=True)
            del at
            torch.cuda.empty_cache()
        except torch.cuda.OutOfMemoryError:
            print(f"  {nx:3d} {len(at):6d} {'OOM':>14} {'-':>9}   no")
            torch.cuda.empty_cache()

    hr("5. RECOMMENDATION FOR THIS MACHINE")
    best = max([nx for nx, (ms, mem, n) in timings.items() if mem < 0.85 * gib], default=None)
    if best is None:
        print("  *** even NX=4 does not fit. Something is wrong -- ask before proceeding. ***")
        return 1
    ms, mem, natoms = timings[best]
    # production = 12 starts x ~1250 optimiser steps, then a 16 ps anneal at 0.5 fs (float32,
    # which is ~0.75x the float64 cost measured here)
    relax_h = 12 * 1250 * ms / 1e3 / 3600
    anneal_h = 32000 * (ms * 0.75) / 1e3 / 3600
    print(f"  Largest size that fits: NX={best}  ({natoms} atoms, {mem:.1f} GiB)")
    if best < 8:
        print(f"  !! The reference result used NX=8 (3392 atoms). This GPU only fits NX={best}.")
        print(f"     Set NX={best} in slurm/cluster.env. The physics should hold, but the")
        print(f"     numbers will differ slightly from notes/RESULTS.md (smaller cell).")
    print(f"\n  Projected wall-clock ON THIS GPU (for NX={best}):")
    print(f"     stage 1  (12-start 0 K relax) : {relax_h:5.1f} h   <- ask for --time={int(relax_h*1.4)+1}:00:00")
    print(f"     stage 2  (16 ps anneal)       : {anneal_h:5.1f} h   <- ask for --time={int(anneal_h*1.4)+1}:00:00")
    print(f"     (reference, exclusive A100-40GB: 4.5 h and 6.5 h at ~0.9 s/call)")
    if contended:
        print("\n  NOTE: this GPU was already busy, so the numbers above are an OVERESTIMATE.")

    hr("VERDICT: " + ("READY -- go ahead and submit stage 1"
                      if ok else "*** PROBLEMS ABOVE -- fix them before submitting ***"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

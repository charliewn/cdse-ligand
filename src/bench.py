"""Time the REAL system, at several sizes, before committing GPU-days.

Reports ms/force-call and peak GPU memory for the actual CdSe+ligand slab, so the anneal
length can be planned from measurement rather than from scaled-from-H100 guesses.
"""

from __future__ import annotations

import argparse
import sys
import time

import torch

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from calc import make_calc, set_slab_pbc  # noqa: E402
from geometry import build_npl  # noqa: E402

A0 = 6.118  # MACE-MH-1[omat_pbe]+D3 equilibrium zinc-blende CdSe


def bench(atoms, calc, n=6, warmup=2):
    """NOTE: ASE caches get_forces() when the Atoms object is unchanged, so a naive
    repeat-call loop times a dict lookup (it reports ~0.2 ms and looks amazing). Nudge the
    positions every call to force a genuine recompute -- this is what an MD step does anyway."""
    import numpy as np
    atoms.calc = calc
    rng = np.random.default_rng(0)

    def one():
        atoms.positions += rng.normal(0, 1e-5, atoms.positions.shape)
        return atoms.get_forces()

    for _ in range(warmup):  # JIT + cueq kernel compile; timing this is a classic mistake
        one()
    torch.cuda.synchronize()
    torch.cuda.reset_peak_memory_stats()
    t0 = time.perf_counter()
    for _ in range(n):
        one()
    torch.cuda.synchronize()
    ms = (time.perf_counter() - t0) / n * 1e3
    mem = torch.cuda.max_memory_allocated() / 2**30
    return ms, mem


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--nc", type=int, default=12, help="carbons in the top ligand")
    args = p.parse_args()

    print(f"{'size':>6} {'atoms':>6} {'cell (A)':>12} | {'dtype':>7} {'cueq':>5} {'D3':>4} "
          f"| {'ms/step':>8} {'GiB':>6} | {'ns/day @0.5fs':>14}")
    print("-" * 96)
    for nx in (6, 8, 10):
        at0 = build_npl(n_ml=4, nx=nx, ny=nx, a0=A0, n_carbon_top=args.nc, n_carbon_bot=2)
        set_slab_pbc(at0, vacuum=20.0)
        L = at0.cell.lengths()[0]
        for dtype, cueq, d3 in [("float32", True, True),
                                ("float32", False, True),
                                ("float64", True, True),
                                ("float32", True, False)]:
            try:
                calc = make_calc(dtype=dtype, cueq=cueq, dispersion=d3, verbose=False)
                ms, mem = bench(at0.copy(), calc)
                nsday = 86400 / (ms * 1e-3) * 0.5e-6
                print(f"{nx}x{nx:<3} {len(at0):6d} {L:7.1f}^2      | {dtype:>7} "
                      f"{str(cueq):>5} {str(d3):>4} | {ms:8.1f} {mem:6.2f} | {nsday:14.2f}")
            except torch.cuda.OutOfMemoryError:
                print(f"{nx}x{nx:<3} {len(at0):6d} | {dtype} cueq={cueq} D3={d3} | OOM")
                torch.cuda.empty_cache()
            except Exception as e:
                print(f"{nx}x{nx:<3} {len(at0):6d} | {dtype} cueq={cueq} D3={d3} | "
                      f"{type(e).__name__}: {str(e)[:50]}")
                torch.cuda.empty_cache()
        print()

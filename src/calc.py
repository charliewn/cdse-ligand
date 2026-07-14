"""MACE calculator factory. The model choice here is measured, not assumed.

WHY MACE-MH-1 (head="omat_pbe") + D3
------------------------------------
This system is half inorganic semiconductor, half packed alkane, and the model has to be
right about BOTH. src/model_matrix.py measures exactly that; the result (notes/model_matrix.md):

  model                CdSe a0        PE chain area      decane pair binding
                       (exp 6.077)    (0K ref 17.27 A^2) (ref -299 meV, MACE-OFF23)
  ------------------------------------------------------------------------------
  mh-1 [omat_pbe] +D3  6.118  +0.7%   17.16   -0.6%      -293 meV    <-- USE THIS
  omat-0          +D3  6.129  +0.9%   17.27    0.0%      -1564 meV
  medium-0b3      +D3  6.120  +0.7%   17.29   +0.1%      -749 meV
  medium-mpa-0    +D3  6.141  +1.1%   21.82  +26.0%      -1889 meV   <-- MACE's DEFAULT

MACE's default model (mpa-0) overbinds an alkane pair by 6x and gets the polyethylene
chain cross-section 26% wrong. It would have produced a ligand shell that is far too
cohesive and too ordered -- a completely fake result that would still have "converged".
MH-1 lands within 2% of MACE-OFF23 (the wB97M-D3(BJ) organic gold standard, which cannot
be used here because it has no Cd/Se). This matches its published X23/S24 benchmarks.

The `omat_pbe` head is plain PBE -> D3 is REQUIRED, not optional (PBE has no vdW at all,
and chain-chain dispersion is the entire driving force for the packing we want to see).
Do NOT add D3 to the `omol`/`spice_wB97M` heads -- those already include dispersion.

pbc=[True, True, False]  -- THE ONE LINE THAT MATTERS MOST
-----------------------------------------------------------
MACE's cutoff is 6 A but D3's is 21 A. With full 3D pbc and a typical 15-30 A vacuum, the
slab's ligand shell would attract its own periodic image THROUGH THE VACUUM via D3 --
squeezing the ligand shell, which is precisely the observable we are trying to measure.
Both MACE (matscipy) and torch-dftd honour per-axis pbc, so turning off z-periodicity
removes the artifact exactly rather than papering over it with more vacuum.
"""

from __future__ import annotations

import os
import subprocess

# Prefer the checkpoint bundled in models/ -- that way a fresh clone on another cluster
# reproduces this run EXACTLY, with no network access and no risk of silently picking up a
# different upstream revision of "mh-1". Falls back to downloading by name if it is absent.
_LOCAL = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                      "models", "mace-mh-1.model")
MODEL = _LOCAL if os.path.exists(_LOCAL) else "mh-1"
HEAD = "omat_pbe"  # case-sensitive; a typo silently falls back to another head


def pick_free_gpu() -> int:
    """Index of the emptiest GPU (this box is shared, so never just grab cuda:0)."""
    out = subprocess.run(
        ["nvidia-smi", "--query-gpu=index,memory.used,utilization.gpu",
         "--format=csv,noheader,nounits"],
        capture_output=True, text=True, check=True).stdout
    best, best_score = 0, None
    for line in out.strip().splitlines():
        idx, used, util = (int(x) for x in line.split(","))
        if best_score is None or (used, util) < best_score:
            best, best_score = idx, (used, util)
    return best


def make_calc(dtype="float64", dispersion=True, cueq=True, d3_cutoff=21.167,
              model=MODEL, head=HEAD, device="cuda", verbose=True):
    """float64 for geometry optimisation, float32 for MD (2x faster, ~2x less memory)."""
    from mace.calculators import mace_mp

    kw = dict(model=model, device=device, default_dtype=dtype, enable_cueq=cueq)
    if head:
        kw["head"] = head
    if dispersion:
        kw.update(dispersion=True, damping="bj", dispersion_xc="pbe",
                  dispersion_cutoff=d3_cutoff)
    calc = mace_mp(**kw)
    if verbose:
        print(f"[calc] MACE {model}[{head}] | D3(BJ,pbe,{d3_cutoff:.1f}A)={dispersion} | "
              f"{dtype} | cueq={cueq}", flush=True)
    return calc


def set_slab_pbc(atoms, vacuum=20.0):
    """Periodic in-plane, open along the surface normal. See module docstring."""
    atoms.pbc = [True, True, False]
    atoms.center(vacuum=vacuum, axis=2)
    return atoms

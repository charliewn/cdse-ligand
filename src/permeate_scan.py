"""Stage 1: 0 K adiabatic insertion profile of a Pb probe through the ligand shell.

Thread the probe DOWN through the shell one step at a time. At each height z0:
  - the probe's z is pinned (ASE FixedPlane, normal = z), but it is FREE in x,y so it finds
    the easiest lateral channel between chains;
  - the frozen bottom face stays frozen (the existing FixAtoms);
  - everything else relaxes.
Each step is seeded from the previous relaxed structure, so the path is continuous (an
"adiabatic" scan) rather than 25 independent guesses.

E(z) - E(z_top) is the 0 K insertion PMF relative to the probe far away in vacuum. It shows
the ENTHALPIC barrier and the surface binding well. It omits entropy / thermal channel
opening -- that is Stage 2 (permeate_us.py). But it is cheap and it is the sanity check.

The probe is a NEUTRAL Pb atom (see notes/PERMEABILITY.md): MACE-MH-1 is neutral, so this is
the STERIC + vdW permeability, not the full Pb²⁺ energetics.

Run:
  python src/permeate_scan.py --nx 6 --gpu 2
  python src/permeate_scan.py --nx 6 --probe Cd     # compare a Cd probe
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np
from ase import Atom, Atoms
from ase.constraints import FixAtoms, FixedPlane
from ase.io import read, write
from ase.optimize import FIRE, LBFGS

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from calc import make_calc, set_slab_pbc  # noqa: E402
from geometry import build_npl, frozen_mask  # noqa: E402

A0 = 6.118


def make_shell(nx, ny, nc_top, source=None):
    """The ligand shell to insert into: either a prebuilt relaxed structure, or a fresh
    (relaxed-from-scratch is done by the caller) build. We use a fresh build at the requested
    size so the PMF is self-consistent with THIS cell; the T1 8x8 relaxed shell is a
    different size."""
    if source and os.path.exists(source):
        at = read(source)
        return at
    at = build_npl(n_ml=4, nx=nx, ny=ny, a0=A0, n_carbon_top=nc_top, n_carbon_bot=2,
                   chain_tilt_deg=0.0, head_azimuth_deg=0.0, azimuth_jitter_deg=10.0,
                   n_frozen_layers=3, rng_seed=3)
    set_slab_pbc(at, vacuum=32.0)  # room for the probe to sit truly above the ~17 A tails
    return at


def z_surface(atoms):
    sym = np.array(atoms.get_chemical_symbols())
    g = atoms.arrays["group"]
    return float(atoms.positions[(sym == "Cd") & (g != 0)][:, 2].max())


def probe_metrics(atoms, pb_idx, z_surf):
    from ase.neighborlist import neighbor_list
    sym = np.array(atoms.get_chemical_symbols())
    d = atoms.get_distances(pb_idx, np.arange(len(atoms)), mic=True)
    d[pb_idx] = np.inf
    dmin_c = float(d[sym == "C"].min())
    dmin_se = float(d[sym == "Se"].min()) if (sym == "Se").any() else np.nan
    dmin_h = float(d[sym == "H"].min())
    cn = int((d < 3.4).sum())  # rough coordination
    return dict(z=float(atoms.positions[pb_idx, 2] - z_surf),
                x=float(atoms.positions[pb_idx, 0]), y=float(atoms.positions[pb_idx, 1]),
                dmin_C=dmin_c, dmin_Se=dmin_se, dmin_H=dmin_h, coord=cn)


def scan(nx=6, ny=6, nc_top=12, probe="Pb", z_hi=None, z_lo=-1.0, dz=1.0,
         fmax=0.03, out="runs/permeate", tag=None, source=None):
    tag = tag or f"scan_{probe}_nx{nx}_nc{nc_top}"
    os.makedirs(out, exist_ok=True)
    calc = make_calc(dtype="float64", cueq=True, dispersion=True, d3_cutoff=12.0, verbose=False)

    # relax the bare shell first -- E(bare shell) is one half of the clean reference
    shell = make_shell(nx, ny, nc_top, source=source)
    shell.set_constraint(FixAtoms(mask=frozen_mask(shell)))
    shell.calc = calc
    LBFGS(shell, logfile=f"{out}/{tag}_shell.log").run(fmax=fmax, steps=800)
    e_shell = shell.get_potential_energy()
    z_surf = z_surface(shell)
    write(f"{out}/{tag}_shell.xyz", shell)

    # the OTHER half of the reference: the isolated probe atom, alone in a big box.
    # W(z) = E(shell + probe at z) - E(shell) - E(probe isolated). This is exact and does
    # not depend on how high z_hi is (the old "mean of the top 3 points" hack was
    # contaminated because even the top point was touching a 17 A tail).
    solo = Atoms([probe], positions=[[0, 0, 0]], cell=shell.cell, pbc=shell.pbc)
    solo.calc = calc
    e_probe = solo.get_potential_energy()

    # start the probe genuinely ABOVE the tallest chain atom, with margin
    sym = np.array(shell.get_chemical_symbols())
    g = shell.arrays["group"]
    z_tail = float(shell.positions[g == 3][:, 2].max()) - z_surf
    if z_hi is None:
        z_hi = round(z_tail + 6.0)
    print(f"  shell relaxed: tails reach +{z_tail:.1f} A; probe starts at +{z_hi:.0f} A "
          f"(E_shell={e_shell:.2f}, E_{probe}_isolated={e_probe:.3f})", flush=True)

    base = shell.copy()
    cx, cy = base.cell[0, 0] / 2, base.cell[1, 1] / 2
    base += Atom(probe, position=(cx, cy, z_surf + z_hi))
    pb = len(base) - 1

    frozen = frozen_mask(shell)
    frozen = np.append(frozen, False)  # the probe is never frozen

    zs = np.arange(z_hi, z_lo - 1e-6, -dz)
    rows = []
    t0 = time.perf_counter()
    for zi in zs:
        base.positions[pb, 2] = z_surf + zi
        base.set_constraint([FixAtoms(mask=frozen), FixedPlane(pb, (0, 0, 1))])
        base.calc = calc
        # FIRE is robust when the probe first contacts the chains and forces spike
        FIRE(base, logfile=f"{out}/{tag}.log").run(fmax=fmax, steps=400)
        e = base.get_potential_energy()
        m = probe_metrics(base, pb, z_surf)
        m["E"] = float(e)
        m["W"] = float(e - e_shell - e_probe)   # exact insertion PMF vs (shell + probe far away)
        m["z_target"] = float(zi)
        rows.append(m)
        write(f"{out}/{tag}_frames.xyz", base, append=(zi != zs[0]))
        print(f"  z={zi:6.1f} A  W={m['W']:8.3f} eV  dPbC={m['dmin_C']:.2f} "
              f"dPbSe={m['dmin_Se']:.2f} coord={m['coord']}  "
              f"xy_drift=({m['x']-cx:+.1f},{m['y']-cy:+.1f})", flush=True)

    # W is already absolute (referenced to isolated probe); the top point should read ~0.
    print(f"  [reference check: W at the top window = {rows[0]['W']:+.3f} eV "
          f"(should be near 0 if the probe starts clear of the shell)]")
    res = dict(tag=tag, probe=probe, nx=nx, ny=ny, nc_top=nc_top,
               e_shell=float(e_shell), e_probe=float(e_probe), z_surf=float(z_surf),
               barrier_eV=float(max(r["W"] for r in rows)),
               well_eV=float(min(r["W"] for r in rows)),
               seconds=time.perf_counter() - t0, profile=rows)
    with open(f"{out}/{tag}.json", "w") as fh:
        json.dump(res, fh, indent=2)
    print(f"\n  BARRIER (0 K, enthalpic) = {res['barrier_eV']:.3f} eV "
          f"= {res['barrier_eV']*23.06:.1f} kcal/mol")
    print(f"  SURFACE WELL depth       = {res['well_eV']:.3f} eV "
          f"= {res['well_eV']*23.06:.1f} kcal/mol")
    print(f"  [{res['seconds']/60:.1f} min, written {out}/{tag}.json]")
    return res


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--nx", type=int, default=6)
    p.add_argument("--ny", type=int, default=6)
    p.add_argument("--nc-top", type=int, default=12)
    p.add_argument("--probe", default="Pb")
    p.add_argument("--z-hi", type=float, default=20.0)
    p.add_argument("--z-lo", type=float, default=-1.0)
    p.add_argument("--dz", type=float, default=1.0)
    p.add_argument("--fmax", type=float, default=0.03)
    p.add_argument("--gpu", default=None, help="CUDA device index to pin to")
    p.add_argument("--out", default="runs/permeate")
    p.add_argument("--tag", default=None)
    a = p.parse_args()
    if a.gpu is not None:
        os.environ["CUDA_VISIBLE_DEVICES"] = str(a.gpu)
    scan(nx=a.nx, ny=a.ny, nc_top=a.nc_top, probe=a.probe, z_hi=a.z_hi, z_lo=a.z_lo,
         dz=a.dz, fmax=a.fmax, out=a.out, tag=a.tag)

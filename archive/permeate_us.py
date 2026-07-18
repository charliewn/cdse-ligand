"""Stage 2: one umbrella-sampling window for the finite-T permeability PMF.

Runs ONE window: the probe is held near height z0 by a harmonic restraint on its z,
    U_bias(z) = 1/2 k (z - z0)^2,
Langevin MD at temperature T samples the shell + probe, and we record the probe's actual z
each stride. WHAM (src/wham.py) later combines all windows into the unbiased PMF W(z).

Windows are INDEPENDENT -> one GPU each -> run them in parallel (src/run_umbrella.py).

Two things make this affordable and correct:
  - HYDROGEN MASS REPARTITIONING to 3 amu lets us use a 2 fs timestep. The PMF is a FREE
    ENERGY -- it depends only on the configurational Boltzmann distribution, which is
    completely independent of the masses. So HMR changes nothing about the answer; it only
    lets the C-H modes tolerate a bigger step. (Confirm: masses cancel in the config integral.)
  - Each window SEEDS from the matching 0 K adiabatic-scan frame, which already has a channel
    opened around the probe at that height -> almost no wasted equilibration.

The probe is a NEUTRAL Pb atom -> this is the steric+vdW permeability (see notes/ROADMAP.md).
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
from ase import Atom, Atoms
from ase import units
from ase.calculators.calculator import Calculator
from ase.calculators.mixing import SumCalculator
from ase.constraints import FixAtoms
from ase.io import read, write
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from calc import make_calc, set_slab_pbc  # noqa: E402
from geometry import build_npl, frozen_mask  # noqa: E402

A0 = 6.118


class HarmonicZBias(Calculator):
    """Adds U = 1/2 k (z_i - z0)^2 on one atom's z. Composes via SumCalculator with MACE+D3."""
    implemented_properties = ["energy", "forces"]

    def __init__(self, index, z0, k):
        super().__init__()
        self.index, self.z0, self.k = index, z0, k

    def calculate(self, atoms=None, properties=("energy",), system_changes=None):
        atoms = atoms if atoms is not None else self.atoms
        dz = atoms.positions[self.index, 2] - self.z0
        f = np.zeros((len(atoms), 3))
        f[self.index, 2] = -self.k * dz
        self.results = {"energy": 0.5 * self.k * dz**2, "forces": f}


def seed_structure(z0, z_surf_hint, nx, ny, nc_top, seed_dir, seed_tag):
    """Prefer the 0 K scan frame nearest z0 (channel already open); else build+insert fresh."""
    frames_path = f"{seed_dir}/{seed_tag}_frames.xyz"
    scan_json = f"{seed_dir}/{seed_tag}.json"
    if os.path.exists(frames_path) and os.path.exists(scan_json):
        meta = json.load(open(scan_json))
        z_surf = meta["z_surf"]
        frames = read(frames_path, index=":")
        zt = [f.positions[-1, 2] - z_surf for f in frames]   # probe height per frame
        k = int(np.argmin(np.abs(np.array(zt) - z0)))
        at = frames[k]
        return at, z_surf, len(at) - 1
    # fallback: fresh build + insert
    at = build_npl(n_ml=4, nx=nx, ny=ny, a0=A0, n_carbon_top=nc_top, n_carbon_bot=2,
                   chain_tilt_deg=0.0, head_azimuth_deg=0.0, azimuth_jitter_deg=10.0,
                   n_frozen_layers=3, rng_seed=3)
    set_slab_pbc(at, vacuum=32.0)
    sym = np.array(at.get_chemical_symbols())
    z_surf = float(at.positions[(sym == "Cd") & (at.arrays["group"] != 0)][:, 2].max())
    cx, cy = at.cell[0, 0] / 2, at.cell[1, 1] / 2
    at += Atom("Pb", position=(cx, cy, z_surf + z0))
    return at, z_surf, len(at) - 1


def run_window(z0, k=0.1, T=300.0, dt_fs=2.0, ps_equil=4.0, ps_prod=16.0,
               stride=10, hmass=3.0, probe="Pb", nx=6, ny=6, nc_top=12,
               seed_dir="runs/permeate", seed_tag="scan0K_Pb_nx6",
               out="runs/permeate/us", tag=None):
    os.makedirs(out, exist_ok=True)
    tag = tag or f"win_{z0:+05.1f}"

    atoms, z_surf, pb = seed_structure(z0, None, nx, ny, nc_top, seed_dir, seed_tag)
    # make sure the probe is the requested species and start it exactly at z0
    atoms[pb].symbol = probe
    atoms.positions[pb, 2] = z_surf + z0

    # hydrogen mass repartitioning (affects only the timestep, NOT the PMF)
    m = atoms.get_masses()
    m[np.array(atoms.get_chemical_symbols()) == "H"] = hmass
    atoms.set_masses(m)

    # freeze the bottom face, but NEVER the probe. (Appending the Pb pads its group value
    # with 0, which _frozen_with_probe would read as "frozen inorganic" -> the probe would be
    # held fixed and its z would never move: the tell is std(z)=0.)
    fmask = _frozen_with_probe(atoms)
    fmask[pb] = False
    atoms.set_constraint(FixAtoms(mask=fmask))
    atoms.pbc = [True, True, False]

    base = make_calc(dtype="float32", cueq=True, dispersion=True, d3_cutoff=12.0, verbose=False)
    bias = HarmonicZBias(pb, z_surf + z0, k)
    atoms.calc = SumCalculator([base, bias])

    free = ~fmask
    MaxwellBoltzmannDistribution(atoms, temperature_K=T,
                                 rng=np.random.default_rng(int(abs(z0 * 100)) + 1))
    atoms.set_momenta(np.where(free[:, None], atoms.get_momenta(), 0.0))

    dyn = Langevin(atoms, timestep=dt_fs * units.fs, temperature_K=T,
                   friction=0.02 / units.fs)

    n_equil = int(ps_equil * 1000 / dt_fs)
    n_prod = int(ps_prod * 1000 / dt_fs)
    dyn.run(n_equil)

    zs = []
    traj = f"{out}/{tag}.xyz"
    if os.path.exists(traj):
        os.remove(traj)

    def sample():
        zs.append(float(atoms.positions[pb, 2] - z_surf))

    dyn.attach(sample, interval=stride)
    dyn.attach(lambda: write(traj, atoms, append=True), interval=max(stride, n_prod // 40))
    dyn.run(n_prod)

    zs = np.array(zs)
    np.savetxt(f"{out}/{tag}.dat", zs, header=f"z_probe(A) relative to surface; z0={z0} k={k}")
    meta = dict(tag=tag, z0=float(z0), k=float(k), T=float(T), dt_fs=dt_fs,
                ps_equil=ps_equil, ps_prod=ps_prod, stride=stride, hmass=hmass,
                probe=probe, n_samples=len(zs), z_mean=float(zs.mean()),
                z_std=float(zs.std()), z_surf=float(z_surf))
    with open(f"{out}/{tag}.json", "w") as fh:
        json.dump(meta, fh, indent=2)
    print(f"[{tag}] z0={z0:+.1f}  <z>={zs.mean():+.2f}  std={zs.std():.2f}  "
          f"n={len(zs)}", flush=True)
    return meta


def _frozen_with_probe(atoms):
    """frozen mask that also covers the appended probe atom (which is never frozen)."""
    if "group" in atoms.arrays:
        g = atoms.arrays["group"]
        return (g == 0) | (g == 2)
    return np.zeros(len(atoms), bool)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--z0", type=float, required=True)
    p.add_argument("--k", type=float, default=0.1)
    p.add_argument("--temp", type=float, default=300.0)
    p.add_argument("--dt-fs", type=float, default=2.0)
    p.add_argument("--ps-equil", type=float, default=4.0)
    p.add_argument("--ps-prod", type=float, default=16.0)
    p.add_argument("--probe", default="Pb")
    p.add_argument("--nx", type=int, default=6)
    p.add_argument("--ny", type=int, default=6)
    p.add_argument("--nc-top", type=int, default=12)
    p.add_argument("--seed-tag", default="scan0K_Pb_nx6")
    p.add_argument("--out", default="runs/permeate/us")
    p.add_argument("--gpu", default=None)
    a = p.parse_args()
    if a.gpu is not None:
        os.environ["CUDA_VISIBLE_DEVICES"] = str(a.gpu)
    run_window(z0=a.z0, k=a.k, T=a.temp, dt_fs=a.dt_fs, ps_equil=a.ps_equil,
               ps_prod=a.ps_prod, probe=a.probe, nx=a.nx, ny=a.ny, nc_top=a.nc_top,
               seed_tag=a.seed_tag, out=a.out)

"""Stage 2 (revised): one constrained-MD window for the mean-force permeability PMF.

WHY MEAN FORCE, NOT UMBRELLA SAMPLING.
A quick umbrella test showed the probe is strongly CAGED by the surrounding chains: at
k=0.1 eV/A^2 its z fluctuates only ~0.1 A, far less than the ~0.5 A a free particle would.
Windows 1 A apart then do not overlap, and WHAM needs overlap. Caging is intrinsic (the
chains box the probe in), not a spring you can tune away.

Constrained-MD thermodynamic integration handles this cleanly:
  - pin the probe's z EXACTLY (ASE FixedPlane, normal z; free in x,y);
  - run Langevin MD; record the instantaneous z-force the system exerts on the probe,
    F_z = atoms.get_forces(apply_constraint=False)[probe, 2]  (raw MACE+D3 force, before the
    constraint zeroes it);
  - the mean force along the coordinate is <F_z>(z0), and the PMF is
        W(z) = - integral_{z_ref}^{z} <F_z> dz'.
No overlap requirement, no WHAM, and z is a Cartesian coordinate so there is no Jacobian /
Fixman metric correction (that only bites curvilinear coordinates).

HMR to 3 amu -> 2 fs timestep; masses do not affect a free energy, only the timestep.
Probe = neutral Pb -> steric+vdW permeability (see notes/ROADMAP.md).
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
from ase import Atom
from ase import units
from ase.constraints import FixAtoms, FixedPlane
from ase.io import read, write
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from calc import make_calc, set_slab_pbc  # noqa: E402
from geometry import build_npl, frozen_mask  # noqa: E402

A0 = 6.118


def seed_structure(z0, nx, ny, nc_top, seed_dir, seed_tag):
    """Prefer the 0 K scan frame nearest z0 (channel already open); else build + insert."""
    frames_path = f"{seed_dir}/{seed_tag}_frames.xyz"
    scan_json = f"{seed_dir}/{seed_tag}.json"
    if os.path.exists(frames_path) and os.path.exists(scan_json):
        meta = json.load(open(scan_json))
        z_surf = meta["z_surf"]
        frames = read(frames_path, index=":")
        zt = np.array([f.positions[-1, 2] - z_surf for f in frames])
        at = frames[int(np.argmin(np.abs(zt - z0)))]
        return at, z_surf, len(at) - 1
    at = build_npl(n_ml=4, nx=nx, ny=ny, a0=A0, n_carbon_top=nc_top, n_carbon_bot=2,
                   chain_tilt_deg=0.0, head_azimuth_deg=0.0, azimuth_jitter_deg=10.0,
                   n_frozen_layers=3, rng_seed=3)
    set_slab_pbc(at, vacuum=32.0)
    sym = np.array(at.get_chemical_symbols())
    z_surf = float(at.positions[(sym == "Cd") & (at.arrays["group"] != 0)][:, 2].max())
    cx, cy = at.cell[0, 0] / 2, at.cell[1, 1] / 2
    at += Atom("Pb", position=(cx, cy, z_surf + z0))
    return at, z_surf, len(at) - 1


def frozen_plus_probe(atoms, pb):
    m = (atoms.arrays["group"] == 0) | (atoms.arrays["group"] == 2) \
        if "group" in atoms.arrays else np.zeros(len(atoms), bool)
    m = np.asarray(m).copy()
    m[pb] = False
    return m


def run_window(z0, T=300.0, dt_fs=2.0, ps_equil=4.0, ps_prod=16.0, stride=5,
               hmass=3.0, probe="Pb", nx=6, ny=6, nc_top=12,
               seed_dir="runs/permeate", seed_tag="scan0K_Pb_nx6",
               out="runs/permeate/mf", tag=None):
    os.makedirs(out, exist_ok=True)
    tag = tag or f"win_{z0:+05.1f}"

    atoms, z_surf, pb = seed_structure(z0, nx, ny, nc_top, seed_dir, seed_tag)
    atoms[pb].symbol = probe
    atoms.positions[pb, 2] = z_surf + z0

    m = atoms.get_masses()
    m[np.array(atoms.get_chemical_symbols()) == "H"] = hmass
    atoms.set_masses(m)

    fmask = frozen_plus_probe(atoms, pb)
    atoms.set_constraint([FixAtoms(mask=fmask), FixedPlane(pb, (0, 0, 1))])
    atoms.pbc = [True, True, False]
    atoms.calc = make_calc(dtype="float32", cueq=True, dispersion=True, d3_cutoff=12.0,
                           verbose=False)

    free = ~fmask
    MaxwellBoltzmannDistribution(atoms, temperature_K=T,
                                 rng=np.random.default_rng(int(abs(z0 * 100)) + 7))
    atoms.set_momenta(np.where(free[:, None], atoms.get_momenta(), 0.0))
    dyn = Langevin(atoms, timestep=dt_fs * units.fs, temperature_K=T,
                   friction=0.02 / units.fs)
    dyn.run(int(ps_equil * 1000 / dt_fs))

    fz, xy = [], []
    traj = f"{out}/{tag}.xyz"
    if os.path.exists(traj):
        os.remove(traj)

    def sample():
        # raw system force on the probe in z, BEFORE the FixedPlane zeroes it = the mean-force
        # integrand. apply_constraint=False returns the cached calculator forces (no recompute).
        f = atoms.get_forces(apply_constraint=False)[pb, 2]
        fz.append(float(f))
        xy.append([float(atoms.positions[pb, 0]), float(atoms.positions[pb, 1])])

    dyn.attach(sample, interval=stride)
    dyn.attach(lambda: write(traj, atoms, append=True),
               interval=max(stride, int(ps_prod * 1000 / dt_fs) // 30))
    dyn.run(int(ps_prod * 1000 / dt_fs))

    fz = np.array(fz)
    xy = np.array(xy)
    np.savetxt(f"{out}/{tag}.dat", fz,
               header=f"instantaneous F_z on probe (eV/A); z0={z0}  <Fz>={fz.mean():.4f}")
    # block-averaged standard error (5 blocks) as a convergence estimate
    nb = 5
    blocks = [b.mean() for b in np.array_split(fz, nb) if len(b)]
    stderr = float(np.std(blocks) / np.sqrt(len(blocks))) if len(blocks) > 1 else float("nan")
    meta = dict(tag=tag, z0=float(z0), T=float(T), dt_fs=dt_fs, ps_prod=ps_prod,
                probe=probe, n_samples=len(fz), mean_Fz=float(fz.mean()),
                stderr_Fz=stderr, xy_drift=float(np.hypot(*(xy.max(0) - xy.min(0)))),
                z_surf=float(z_surf))
    with open(f"{out}/{tag}.json", "w") as fh:
        json.dump(meta, fh, indent=2)
    print(f"[{tag}] z0={z0:+.1f}  <Fz>={fz.mean():+.4f}±{stderr:.4f} eV/A  "
          f"n={len(fz)}  xy_drift={meta['xy_drift']:.1f} A", flush=True)
    return meta


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--z0", type=float, required=True)
    p.add_argument("--temp", type=float, default=300.0)
    p.add_argument("--dt-fs", type=float, default=2.0)
    p.add_argument("--ps-equil", type=float, default=4.0)
    p.add_argument("--ps-prod", type=float, default=16.0)
    p.add_argument("--probe", default="Pb")
    p.add_argument("--nx", type=int, default=6)
    p.add_argument("--ny", type=int, default=6)
    p.add_argument("--nc-top", type=int, default=12)
    p.add_argument("--seed-tag", default="scan0K_Pb_nx6")
    p.add_argument("--out", default="runs/permeate/mf")
    p.add_argument("--gpu", default=None)
    a = p.parse_args()
    if a.gpu is not None:
        os.environ["CUDA_VISIBLE_DEVICES"] = str(a.gpu)
    run_window(z0=a.z0, T=a.temp, dt_fs=a.dt_fs, ps_equil=a.ps_equil, ps_prod=a.ps_prod,
               probe=a.probe, nx=a.nx, ny=a.ny, nc_top=a.nc_top, seed_tag=a.seed_tag,
               out=a.out)

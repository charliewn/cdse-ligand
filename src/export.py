"""Export everything into formats VESTA and OVITO can actually open.

WHAT GOES WHERE
---------------
OVITO  <- extended XYZ (multi-frame). This is the one you want for the *movies* and for
          colouring atoms by a property. OVITO reads .xyz and .xyz.gz transparently.
VESTA  <- CIF and POSCAR (single frame). VESTA cannot animate a trajectory; use it for
          pretty static pictures of the initial / final / annealed structures.

The ASE .traj files are a binary ASE-only format -- neither program can read them, which
is why this script exists.

PER-ATOM PROPERTIES written into every extxyz frame (so you can colour by them in OVITO):
    group        0 = frozen inorganic, 1 = free inorganic,
                 2 = frozen bottom ligand (acetate), 3 = LIVE top ligand (C12)
    frozen       1 if the atom is held fixed, else 0
    ligand_id    which ligand this atom belongs to (-1 for the inorganic slab)
    mol_id       same thing, but named so OVITO picks it up as Molecule Identifier
    chain_tilt   the tilt (deg from the surface normal) of the chain this atom belongs to,
                 recomputed EVERY FRAME  ->  colour by this and watch the tilt evolve
    chain_z      height of the atom above the top Cd plane (A)

PER-FRAME info (shows up in OVITO's attributes / can be plotted):
    energy, step, and for the anneal, temperature_K

Run:
    python src/export.py                 # everything, ~100 frames per relaxation
    python src/export.py --stride 1      # every frame (big!)
    python src/export.py --gzip          # compress the trajectories (~4x smaller)
"""

from __future__ import annotations

import argparse
import glob
import gzip
import json
import os
import shutil
import sys

import numpy as np
from ase.io import read, write
from ase.io.trajectory import Trajectory

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from analyze import chain_axis, ligand_chains  # noqa: E402

OUT = "export"


def _annotate(atoms, chains, z_surf):
    """Attach the per-atom properties listed in the module docstring."""
    n = len(atoms)
    g = atoms.arrays["group"]
    frozen = ((g == 0) | (g == 2)).astype(np.int32)

    lig = np.full(n, -1, dtype=np.int32)
    tilt = np.zeros(n, dtype=np.float64)
    for k, ch in enumerate(chains):
        ax = chain_axis(atoms.positions[ch])
        th = float(np.degrees(np.arccos(np.clip(ax[2], -1, 1))))
        # the chain array holds only backbone C; extend to the whole ligand molecule by
        # taking every atom within the ligand's contiguous index block
        lo, hi = int(ch.min()), int(ch.max())
        blk = np.arange(max(lo - 2, 0), min(hi + 22, n))  # C block + its O's and H's
        blk = blk[g[blk] == 3]
        lig[blk] = k
        tilt[blk] = th

    atoms.set_array("frozen", frozen)
    atoms.set_array("ligand_id", lig)
    atoms.set_array("mol_id", lig.copy())
    atoms.set_array("chain_tilt", tilt)
    atoms.set_array("chain_z", atoms.positions[:, 2] - z_surf)
    return atoms


def _z_surf(atoms):
    sym = np.array(atoms.get_chemical_symbols())
    g = atoms.arrays["group"]
    return float(atoms.positions[(sym == "Cd") & (g != 0)][:, 2].max())


def export_traj(src, dst, stride, gz=False, temps=None, group_from=None):
    """ASE .traj (or multi-frame .xyz) -> extended XYZ that OVITO can animate.

    NOTE: ASE's .traj format only persists the standard arrays (numbers/positions/cell) --
    custom ones like `group` are silently dropped. So for a .traj we graft `group` back on
    from the matching _relaxed.xyz, which has identical atom ordering (same builder, same
    parameters, and the optimiser never reorders atoms).
    """
    frames = Trajectory(src) if src.endswith(".traj") else read(src, index=":")
    idx = list(range(0, len(frames), stride))
    if idx[-1] != len(frames) - 1:
        idx.append(len(frames) - 1)  # always keep the final, converged frame

    ref = frames[0]
    if "group" not in ref.arrays:
        if group_from is None or not os.path.exists(group_from):
            print(f"  !! {src}: no 'group' array and no reference to restore it, skipping")
            return None
        g_ref = read(group_from)
        if len(g_ref) != len(ref) or (g_ref.numbers != ref.numbers).any():
            print(f"  !! {src}: reference {group_from} does not match, skipping")
            return None
        group = g_ref.arrays["group"]
        ref = ref.copy()
        ref.set_array("group", group)
    else:
        g_ref = None
        group = ref.arrays["group"]

    # Identify the chains on the CLEAN relaxed structure, not on frame 0. Frame 0 is the
    # rattled start, where a 0.1 A rattle puts sigma ~0.14 A on each C-C bond -- a couple of
    # 2.5-sigma outliers exceed the 1.85 A bond cutoff and split a chain in two (we saw 66
    # "chains" instead of 64). Atom ordering is identical across frames, so the indices from
    # the relaxed structure are valid for every frame.
    chains = ligand_chains(g_ref if g_ref is not None else ref)
    zs = _z_surf(ref)

    tmp = dst + ".tmp"
    if os.path.exists(tmp):
        os.remove(tmp)
    for fi, i in enumerate(idx):
        at = frames[i]
        if "group" not in at.arrays:
            at.set_array("group", group)
        at.info = dict(at.info)
        at.info["step"] = int(i)
        try:
            at.info["energy"] = float(at.get_potential_energy())
        except Exception:
            pass
        if temps is not None and i < len(temps):
            at.info["temperature_K"] = float(temps[i])
        at.calc = None  # keep the writer from re-emitting forces on every frame
        _annotate(at, chains, zs)
        write(tmp, at, format="extxyz", append=True)

    if gz:
        with open(tmp, "rb") as fi_, gzip.open(dst + ".gz", "wb", compresslevel=6) as fo:
            shutil.copyfileobj(fi_, fo)
        os.remove(tmp)
        dst = dst + ".gz"
    else:
        os.replace(tmp, dst)
    mb = os.path.getsize(dst) / 2**20
    print(f"  {os.path.basename(dst):34s} {len(idx):4d} frames  {mb:6.1f} MB")
    return dst


def export_static(src, base):
    """Single structure -> CIF + POSCAR for VESTA (and an extxyz for OVITO)."""
    at = read(src)
    chains = ligand_chains(at)
    _annotate(at, chains, _z_surf(at))
    at.calc = None
    write(f"{base}.cif", at)                              # VESTA
    write(f"{base}.vasp", at, format="vasp", sort=True, vasp5=True, direct=True)  # VESTA
    write(f"{base}.xyz", at, format="extxyz")             # OVITO
    return at


def export_chain_lattice(src, path, height=8.0):
    """The square->triangular story as a point cloud you can open directly in OVITO.

    Writes a tiny xyz with two species:
      Au = the surface Cd anchors  (square, fixed -- this is the crystal)
      C  = each chain's (x,y) at `height` above the surface (this is what reorganises)
    Look down the z axis in OVITO and the square vs triangular arrangement is immediate.
    """
    from ase import Atoms
    from analyze import xy_at_height

    at = read(src)
    sym = np.array(at.get_chemical_symbols())
    g = at.arrays["group"]
    z = at.positions[:, 2]
    cd = (sym == "Cd") & (g != 0)
    ztop = z[cd].max()
    anchors = at.positions[cd & (np.abs(z - ztop) < 0.6)]

    pts = []
    for ch in ligand_chains(at):
        p = xy_at_height(at.positions[ch], ztop + height)
        if p is not None:
            pts.append([p[0], p[1], ztop + height])
    pts = np.array(pts)

    out = Atoms("Au" * len(anchors) + "C" * len(pts),
                positions=np.vstack([anchors, pts]),
                cell=at.cell, pbc=[True, True, False])
    out.set_array("kind", np.array([0] * len(anchors) + [1] * len(pts), dtype=np.int32))
    write(path, out, format="extxyz")
    return path


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--stride", type=int, default=0,
                   help="frame stride; 0 = auto (~100 frames per trajectory)")
    p.add_argument("--gzip", action="store_true", help="compress trajectories (~4x)")
    p.add_argument("--out", default=OUT)
    a = p.parse_args()

    for d in ("traj", "vesta", "ovito", "lattice"):
        os.makedirs(f"{a.out}/{d}", exist_ok=True)

    print("=== RELAXATION MOVIES (OVITO) ===")
    for f in sorted(glob.glob("runs/relax/*.traj")):
        ic = os.path.basename(f)[:-5]
        n = len(Trajectory(f))
        st = a.stride or max(1, n // 100)
        export_traj(f, f"{a.out}/traj/relax_{ic}.xyz", st, gz=a.gzip,
                    group_from=f"runs/relax/{ic}_relaxed.xyz")

    print("\n=== ANNEAL MOVIE (OVITO) ===")
    if os.path.exists("runs/anneal/anneal.xyz"):
        temps = None
        if os.path.exists("runs/anneal/anneal.json"):
            h = json.load(open("runs/anneal/anneal.json")).get("history", [])
            temps = [x["T"] for x in h]
        n = len(read("runs/anneal/anneal.xyz", index=":"))
        export_traj("runs/anneal/anneal.xyz", f"{a.out}/traj/anneal.xyz",
                    a.stride or max(1, n // 160), gz=a.gzip, temps=temps)

    print("\n=== KEY STRUCTURES (VESTA: .cif/.vasp  +  OVITO: .xyz) ===")
    key = [("runs/relax/straight_initial.xyz", "01_initial_as_built"),
           ("runs/relax/tilt25_100_relaxed.xyz", "02_ground_state_BEST"),
           ("runs/relax/straight_relaxed.xyz", "03_upright_start_relaxed"),
           ("runs/relax/tilt34_110_relaxed.xyz", "04_tilted_worst"),
           ("runs/anneal/annealed_relaxed.xyz", "05_after_400K_anneal")]
    for src, base in key:
        if os.path.exists(src):
            export_static(src, f"{a.out}/vesta/{base}")
            print(f"  {base}.cif / .vasp / .xyz")

    print("\n=== ALL 12 CONDITIONS, one file, step through them in OVITO ===")
    rs = [json.load(open(f)) for f in glob.glob("runs/relax/*.json")
          if "summary" not in f and "analysis" not in f]
    rs.sort(key=lambda r: r["E_final"])
    e0 = min(r["E_final"] for r in rs)
    dst = f"{a.out}/ovito/all_conditions.xyz"
    if os.path.exists(dst):
        os.remove(dst)
    for r in rs:
        at = read(f"runs/relax/{r['ic']}_relaxed.xyz")
        chains = ligand_chains(at)
        _annotate(at, chains, _z_surf(at))
        at.calc = None
        at.info = dict(at.info)
        at.info.update(ic=r["ic"], energy=r["E_final"],
                       dE_meV_per_ligand=1000 * (r["E_final"] - e0) / r["n_ligand"],
                       converged=int(r["converged"]))
        write(dst, at, format="extxyz", append=True)
    print(f"  all_conditions.xyz  ({len(rs)} frames, ranked best -> worst)")

    print("\n=== CHAIN-LATTICE POINT CLOUDS (the square -> triangular result) ===")
    for src, nm in [("runs/relax/straight_initial.xyz", "lattice_BEFORE_square"),
                    ("runs/relax/tilt25_100_relaxed.xyz", "lattice_AFTER_triangular"),
                    ("runs/anneal/annealed_relaxed.xyz", "lattice_annealed")]:
        if os.path.exists(src):
            export_chain_lattice(src, f"{a.out}/lattice/{nm}.xyz")
            print(f"  {nm}.xyz   (Au = Cd anchors, C = chain positions 8 A up)")

    tot = sum(os.path.getsize(os.path.join(dp, f))
              for dp, _, fs in os.walk(a.out) for f in fs) / 2**20
    print(f"\n=== total export size: {tot:.0f} MB  ->  {a.out}/ ===")

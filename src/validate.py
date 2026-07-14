"""Validate MACE-MP(+D3) on the two things this study actually depends on.

TEST 1 -- bulk zinc-blende CdSe lattice constant.
    We must build the slab at MACE's OWN equilibrium a0, not the experimental one.
    If we used a0_exp and MACE prefers a different value, every run would carry a
    built-in biaxial strain that would itself tilt the ligands -- a pure artifact.
    Reference: a0_exp = 6.077 A.

TEST 2 -- does dispersion actually bind alkyl chains?
    Two parallel all-trans decane chains, scanned over their separation, with D3 and
    without. PBE alone should show a nearly flat / repulsive curve; D3 should show a
    real minimum near the crystal chain-chain spacing (~4.5-5.0 A) with a binding
    energy of order 1 kcal/mol per CH2 pair (~40 meV). This is the interaction that
    drives the tilting/packing we are trying to reproduce, so if it is absent, the
    whole experiment is meaningless.

Run:  python src/validate.py            (both tests)
"""

from __future__ import annotations

import argparse
import sys

import numpy as np
from ase import Atoms
from ase.build import bulk

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from calc import make_calc  # noqa: E402
from geometry import A0_EXP, D_CC, D_CH, ANG_CCC, _unit, _rot  # noqa: E402


# ---------------------------------------------------------------- test 1
def test_bulk_a0(calc, lo=5.85, hi=6.35, n=11):
    print("\n" + "=" * 68)
    print("TEST 1: bulk zinc-blende CdSe lattice constant")
    print("=" * 68)
    a_s = np.linspace(lo, hi, n)
    e_s = []
    for a in a_s:
        at = bulk("CdSe", "zincblende", a=float(a), cubic=True)
        at.calc = calc
        e = at.get_potential_energy() / len(at)
        e_s.append(e)
        print(f"   a = {a:.3f} A   E = {e:9.5f} eV/atom")
    e_s = np.array(e_s)

    # parabola through the 3 points around the minimum
    k = int(np.argmin(e_s))
    k = min(max(k, 1), len(a_s) - 2)
    c = np.polyfit(a_s[k - 1:k + 2], e_s[k - 1:k + 2], 2)
    a0 = -c[1] / (2 * c[0])

    err = 100 * (a0 - A0_EXP) / A0_EXP
    print(f"\n   MACE a0      = {a0:.4f} A")
    print(f"   experiment   = {A0_EXP:.4f} A")
    print(f"   error        = {err:+.2f} %")
    print(f"   -> surface square lattice s = a0/sqrt(2) = {a0/np.sqrt(2):.4f} A")
    print(f"   -> area per ligand          = {a0**2/2:.2f} A^2")
    if abs(err) > 3:
        print("   *** WARNING: >3% off experiment. Check the model before trusting it.")
    return float(a0)


# ---------------------------------------------------------------- test 2
def _alkane(n_c=10):
    """Isolated all-trans n-alkane, chain axis along z, backbone zigzag in the x-z plane."""
    half = np.deg2rad(180.0 - ANG_CCC) / 2.0
    rise = D_CC * np.cos(half)
    swing = D_CC * np.sin(half)
    sym, pos = [], []
    cs = []
    for i in range(n_c):
        x = (+swing / 2) if i % 2 else (-swing / 2)
        cs.append([x, 0.0, i * rise])
    cs = np.array(cs)
    for i, ci in enumerate(cs):
        sym.append("C")
        pos.append(ci)
        nbr = [cs[j] for j in (i - 1, i + 1) if 0 <= j < n_c]
        if len(nbr) == 2:
            p, q = _unit(nbr[0] - ci), _unit(nbr[1] - ci)
            s, nrm = _unit(p + q), _unit(np.cross(p, q))
            a = np.deg2rad(107.0) / 2
            for sg in (+1, -1):
                sym.append("H")
                pos.append(ci + D_CH * (-s * np.cos(a) + sg * nrm * np.sin(a)))
        else:
            ax = _unit(ci - nbr[0])
            p = _unit(np.cross(ax, [0, 1, 0]))
            q = np.cross(ax, p)
            th = np.deg2rad(180 - 109.47)
            for phi in (60, 180, 300):
                phi = np.deg2rad(phi)
                d = np.cos(th) * ax + np.sin(th) * (np.cos(phi) * p + np.sin(phi) * q)
                sym.append("H")
                pos.append(ci + D_CH * _unit(d))
    return sym, np.array(pos)


def test_chain_dimer(model, dtype, device, n_c=10, lo=3.6, hi=7.5, n=14):
    print("\n" + "=" * 68)
    print("TEST 2: do two parallel decane chains bind?  (D3 on vs off)")
    print("=" * 68)
    sym, pos = _alkane(n_c)
    box = 40.0

    curves = {}
    for disp in (True, False):
        calc = make_calc(model=model, dispersion=disp, dtype=dtype,
                         device=device, verbose=False)
        # isolated monomer reference
        mono = Atoms(sym, positions=pos, cell=[box] * 3, pbc=False)
        mono.center()
        mono.calc = calc
        e1 = mono.get_potential_energy()

        es = []
        for d in np.linspace(lo, hi, n):
            two = Atoms(sym, positions=pos, cell=[box] * 3, pbc=False)
            b = Atoms(sym, positions=pos + np.array([d, 0.0, 0.0]))
            two += b
            two.center()
            two.calc = calc
            es.append(two.get_potential_energy() - 2 * e1)
        curves[disp] = np.array(es)

    ds = np.linspace(lo, hi, n)
    print(f"\n   {'d (A)':>7} {'E_bind D3 (meV)':>18} {'E_bind noD3 (meV)':>20}")
    for d, a, b in zip(ds, curves[True], curves[False]):
        print(f"   {d:7.2f} {1000*a:18.1f} {1000*b:20.1f}")

    for disp in (True, False):
        e = curves[disp]
        k = int(np.argmin(e))
        tag = "D3 ON " if disp else "D3 OFF"
        print(f"\n   {tag}: min E_bind = {1000*e[k]:.1f} meV at d = {ds[k]:.2f} A"
              f"  ({1000*e[k]/(n_c):.1f} meV per CH2 pair)")

    ok = curves[True].min() < -100 and curves[True].min() < 2 * curves[False].min()
    print("\n   VERDICT:", "D3 provides the chain-chain binding, as required."
          if ok else "*** D3 is NOT providing the expected binding -- investigate. ***")
    return ok


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--model", default="medium-mpa-0")
    p.add_argument("--dtype", default="float64")
    p.add_argument("--device", default="cuda")
    p.add_argument("--test", default="all", choices=["all", "bulk", "dimer"])
    a = p.parse_args()

    if a.test in ("all", "bulk"):
        calc = make_calc(model=a.model, dispersion=True, dtype=a.dtype, device=a.device)
        a0 = test_bulk_a0(calc)
        with open(__file__.rsplit("/", 2)[0] + "/structures/a0_mace.txt", "w") as f:
            f.write(f"{a0:.6f}\n")
        print(f"\n   [saved MACE a0 -> structures/a0_mace.txt]")
    if a.test in ("all", "dimer"):
        test_chain_dimer(a.model, a.dtype, a.device)

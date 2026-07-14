"""Can the potential describe ALKANE PACKING? This decides whether the study is trustworthy.

Everything we want to see (tilt, herringbone, ordering) is driven by chain-chain
dispersion. So the potential must get two things right:

  A) the CHAIN CROSS-SECTION -- because the tilt is set by the area-mismatch law
         cos(theta) = A_chain / A_site
     with A_site = a0^2/2 = 18.9 A^2 fixed by the Cd lattice. If the model's A_chain is
     wrong by 1 A^2, the predicted tilt moves by ~10 deg. We get A_chain from the model's
     own polyethylene crystal: orthorhombic Pnam, 2 chains/cell, A_chain = a*b/2.
         experiment: a = 7.42 A, b = 4.95 A  ->  A_chain = 18.36 A^2

  B) the CHAIN-CHAIN BINDING ENERGY, to ~the right magnitude. Reference: the n-decane
     pair contact is worth roughly 0.2 eV (from the ~0.65 eV sublimation enthalpy of
     crystalline decane shared over ~6 neighbours). A model that gives 1.4 eV would
     produce a ligand shell that is far too cohesive and too ordered.

We compare three potentials:
    MACE-MP (medium-mpa-0) + D3   <- what we want to use (it is the only one with Cd/Se)
    MACE-MP (medium-mpa-0), no D3 <- shows how much of the binding is the D3 add-on
    MACE-OFF23 (medium)           <- organics-only reference, trained on wB97M-D3(BJ);
                                     it CANNOT do Cd/Se, but it is the ground truth for
                                     the hydrocarbon part.

Run:  python src/validate_alkane.py
"""

from __future__ import annotations

import argparse
import sys

import numpy as np
from ase import Atoms
from ase.optimize import LBFGS
from ase.filters import FrechetCellFilter

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from calc import make_calc  # noqa: E402
from validate import _alkane  # noqa: E402

PE_EXP = dict(a=7.417, b=4.945, c=2.547, area=7.417 * 4.945 / 2)  # Bunn, orthorhombic PE


def pe_crystal(a=7.417, b=4.945, c=2.547, setting_deg=45.0):
    """Orthorhombic (Pnam) polyethylene: 2 all-trans chains, herringbone, axis along c."""
    d_cc, d_ch = 1.53, 1.09
    ang = np.deg2rad(112.0)
    rise = c / 2.0                       # 2 carbons per c repeat
    swing = d_cc * np.cos(ang / 2)       # zigzag half-width in the backbone plane

    sym, pos = [], []
    for icx, (cx, cy, psi) in enumerate([(0.0, 0.0, +setting_deg),
                                         (a / 2, b / 2, -setting_deg)]):
        p = np.deg2rad(psi)
        # backbone plane normal rotated by the setting angle about the chain axis (z)
        e_in = np.array([np.cos(p), np.sin(p), 0.0])    # in-plane (zigzag) direction
        e_out = np.array([-np.sin(p), np.cos(p), 0.0])  # out-of-plane (where the H go)
        for k in range(2):  # 2 carbons per repeat
            s = +1 if k == 0 else -1
            cpos = np.array([cx, cy, k * rise]) + s * (swing / 2) * e_in
            sym.append("C")
            pos.append(cpos)
            # Two H per carbon. The C-C-C bisector at this carbon points INTO the zigzag
            # "V", i.e. along -s*e_in (the z components of the two C-C bonds cancel). The
            # H's point the OPPOSITE way, +s*e_in, splayed +-HCH/2 out of the backbone
            # plane along e_out. (Getting this sign wrong buries the H's in the chain.)
            h_ax = np.deg2rad(107.0) / 2
            out = s * e_in
            for sg in (+1, -1):
                sym.append("H")
                pos.append(cpos + d_ch * (out * np.cos(h_ax) + sg * e_out * np.sin(h_ax)))
    return Atoms(sym, positions=pos, cell=[a, b, c], pbc=True)


def test_pe(calc, label):
    at = pe_crystal()
    at.calc = calc
    e0 = at.get_potential_energy()
    opt = LBFGS(FrechetCellFilter(at), logfile=None)
    opt.run(fmax=0.01, steps=400)
    a, b, c = at.cell.lengths()
    area = a * b / 2
    n_ch2 = 4  # 2 chains x 2 CH2 per repeat
    print(f"  {label:24s}  a={a:6.3f} b={b:6.3f} c={c:6.3f}  "
          f"A_chain={area:6.2f} A^2   (exp {PE_EXP['area']:.2f})   "
          f"dev {100*(area-PE_EXP['area'])/PE_EXP['area']:+6.1f}%")
    return area


def test_dimer(calc, label, axis="y", lo=3.4, hi=8.0, n=24, n_c=10):
    """Binding curve of two parallel decane chains.

    axis='y' displaces perpendicular to the backbone plane (the H-H "wide face" contact,
    which is the realistic packing contact). axis='x' displaces within the backbone plane
    and drives the carbons unphysically close -- kept only as a diagnostic.
    """
    sym, pos = _alkane(n_c)
    box = 45.0
    mono = Atoms(sym, positions=pos, cell=[box] * 3, pbc=False)
    mono.center()
    mono.calc = calc
    e1 = mono.get_potential_energy()

    ax = {"x": 0, "y": 1}[axis]
    ds = np.linspace(lo, hi, n)
    es = []
    for d in ds:
        shift = np.zeros(3)
        shift[ax] = d
        two = Atoms(sym, positions=pos, cell=[box] * 3, pbc=False)
        two += Atoms(sym, positions=pos + shift)
        two.center()
        two.calc = calc
        es.append(two.get_potential_energy() - 2 * e1)
    es = np.array(es)
    k = int(np.argmin(es))
    print(f"  {label:24s}  E_bind(min) = {1000*es[k]:8.1f} meV  at d = {ds[k]:.2f} A"
          f"   [ref ~ -200 meV]")
    return ds, es


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--device", default="cuda")
    a = p.parse_args()

    models = [
        ("MACE-MP mpa-0 +D3", dict(model="medium-mpa-0", dispersion=True)),
        ("MACE-MP mpa-0 noD3", dict(model="medium-mpa-0", dispersion=False)),
        ("MACE-MP 0b3 +D3", dict(model="medium-0b3", dispersion=True)),
        ("MACE-OFF23 medium", dict(off=True)),
    ]

    print("\n" + "=" * 78)
    print("A) POLYETHYLENE CRYSTAL  -> the model's own alkane chain cross-section A_chain")
    print("=" * 78)
    print(f"  {'':24s}  target: A_chain = {PE_EXP['area']:.2f} A^2 ; "
          f"our A_site = 18.86 A^2")
    print(f"  {'':24s}  tilt law: cos(theta) = A_chain / 18.86\n")
    areas = {}
    for label, kw in models:
        try:
            if kw.get("off"):
                from mace.calculators import mace_off
                calc = mace_off(model="medium", default_dtype="float64", device=a.device)
            else:
                calc = make_calc(dtype="float64", device=a.device, verbose=False, **kw)
            areas[label] = test_pe(calc, label)
        except Exception as e:
            print(f"  {label:24s}  FAILED: {type(e).__name__}: {e}")

    print("\n  implied ligand tilt from cos(theta) = A_chain / A_site, A_site = 18.86 A^2:")
    for label, ar in areas.items():
        r = ar / 18.86
        t = np.rad2deg(np.arccos(min(r, 1.0)))
        print(f"    {label:24s}  A_chain/A_site = {r:.3f}  ->  tilt = "
              f"{t:5.1f} deg{'  (over-compressed: no tilt possible)' if r >= 1 else ''}")

    print("\n" + "=" * 78)
    print("B) DECANE DIMER BINDING  (displaced perpendicular to the backbone plane)")
    print("=" * 78)
    for label, kw in models:
        try:
            if kw.get("off"):
                from mace.calculators import mace_off
                calc = mace_off(model="medium", default_dtype="float64", device=a.device)
            else:
                calc = make_calc(dtype="float64", device=a.device, verbose=False, **kw)
            test_dimer(calc, label)
        except Exception as e:
            print(f"  {label:24s}  FAILED: {type(e).__name__}: {e}")

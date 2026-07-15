"""Sanity-check the neutral-Pb probe interactions that underlie the permeability PMF.

Two worries about the PMF result (neutral Pb feels no barrier, gets pulled into the shell):
  (1) MACE-MH-1 was never trained on a lone neutral Pb atom in a hydrocarbon -- is the
      Pb-alkane interaction physical, or garbage? And how much of the ~-4 kcal/mol "funnel"
      is MACE vs the D3 dispersion add-on (which HAS real Pb C6 coefficients)?
  (2) Is the deep surface well (Pb on the ligated CdSe surface) a sane Pb-Se-ish bond?

This computes, decomposing MACE vs D3:
  A. Pb ... methane and Pb ... n-hexane binding curves (vdW well depth + equilibrium
     distance). Calibration: a Xe atom in liquid alkane transfers at ~ -2 to -3 kcal/mol;
     Pb is more polarizable, so a somewhat deeper vdW well is expected, but tens of kcal/mol
     would be unphysical (a red flag that MACE is inventing a covalent Pb-C bond).
  B. Pb ... Se and Pb ... Cd dimer curves, vs the known rock-salt PbSe Pb-Se bond (~3.06 A,
     and PbSe cohesive energy is ~ a few eV/f.u.) -- is the surface well a believable bond?
"""

from __future__ import annotations

import sys
import numpy as np
from ase import Atoms
from ase.build import molecule

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from calc import make_calc  # noqa: E402

KCAL = 23.061


def curve(build, ds, calc_d3, calc_no):
    """Return (E_with_D3, E_no_D3) binding curves vs separation, referenced to infinity."""
    e_d3, e_no = [], []
    for d in ds:
        at = build(d)
        at.calc = calc_d3
        e_d3.append(at.get_potential_energy())
        at.calc = calc_no
        e_no.append(at.get_potential_energy())
    e_d3 = np.array(e_d3) - e_d3[-1]
    e_no = np.array(e_no) - e_no[-1]
    return e_d3, e_no


def main():
    d3 = make_calc(dtype="float64", cueq=False, dispersion=True, d3_cutoff=12.0, device="cpu", verbose=False)
    no = make_calc(dtype="float64", cueq=False, dispersion=False, device="cpu", verbose=False)

    box = 40.0

    print("=" * 70)
    print("A. Pb ... hydrocarbon van der Waals (is the funnel physical?)")
    print("=" * 70)

    def pb_methane(d):
        ch4 = molecule("CH4")
        ch4.set_cell([box] * 3); ch4.center()
        c = ch4.get_center_of_mass()
        at = ch4 + Atoms("Pb", positions=[c + np.array([0, 0, d])])
        at.pbc = False
        return at

    def pb_hexane(d):
        hx = molecule("C6H14") if "C6H14" in dir() else None
        # ASE g2 has 'hexane'? build a simple linear C6 all-trans instead
        from ase.build import molecule as m
        try:
            hx = m("hexane")
        except Exception:
            # fallback: n-butane exists in g2? use decane-like from our own builder is overkill
            hx = m("butane") if _has("butane") else m("C4H10")
        hx.set_cell([box] * 3); hx.center()
        c = hx.get_center_of_mass()
        at = hx + Atoms("Pb", positions=[c + np.array([0, 0, d])])
        at.pbc = False
        return at

    ds = np.array([2.6, 2.8, 3.0, 3.3, 3.6, 4.0, 4.5, 5.0, 6.0, 8.0, 12.0])
    for name, build in [("Pb...CH4", pb_methane), ("Pb...hexane", pb_hexane)]:
        try:
            ed3, eno = curve(build, ds, d3, no)
            k = int(np.argmin(ed3))
            kk = int(np.argmin(eno))
            print(f"\n  {name}:")
            print(f"    with D3 : well {ed3[k]*KCAL:6.2f} kcal/mol at d={ds[k]:.2f} A")
            print(f"    no D3   : well {eno[kk]*KCAL:6.2f} kcal/mol at d={ds[kk]:.2f} A")
            print(f"    -> D3 supplies {(ed3[k]-eno[kk])*KCAL:+.2f} kcal/mol of the attraction")
            print(f"    (calibration: Xe in alkane ~ -2 to -3 kcal/mol; a few kcal/mol OK,")
            print(f"     tens of kcal/mol or a <2.5 A minimum = MACE inventing a Pb-C bond)")
        except Exception as e:
            print(f"  {name}: FAILED {type(e).__name__}: {e}")

    print("\n" + "=" * 70)
    print("B. Pb ... Se and Pb ... Cd dimers (is the surface well a sane bond?)")
    print("=" * 70)
    ds2 = np.array([2.4, 2.6, 2.8, 3.0, 3.06, 3.2, 3.5, 4.0, 5.0, 7.0, 12.0])
    for pair in ("PbSe", "PbCd", "PbPb"):
        def build(d, pair=pair):
            at = Atoms(pair, positions=[[0, 0, 0], [0, 0, d]], cell=[box] * 3, pbc=False)
            at.center()
            return at
        try:
            ed3, eno = curve(build, ds2, d3, no)
            k = int(np.argmin(ed3))
            print(f"  {pair[:2]}-{pair[2:]}: well {ed3[k]*KCAL:7.1f} kcal/mol "
                  f"({ed3[k]:.2f} eV) at d={ds2[k]:.2f} A   [rock-salt PbSe Pb-Se = 3.06 A]")
        except Exception as e:
            print(f"  {pair}: FAILED {type(e).__name__}: {e}")


def _has(name):
    from ase.collections import g2
    return name in g2.names


if __name__ == "__main__":
    main()

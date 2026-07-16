"""Quantify the barrier the neutral-Pb PMF CANNOT see: the electrostatic desolvation cost.

Our MACE PMF says the alkane tails are not a steric barrier to a NEUTRAL Pb. But the real
exchanging species is Pb2+, and the membrane-permeation literature says its barrier is the
Born/desolvation cost of moving a charge from a polar solvent (high dielectric) into the
apolar shell (low dielectric). A neutral potential is blind to this. Here we estimate it with
the standard Born continuum model, so the reframing is quantitative, not hand-waving.

    dG_Born = (N_A q^2 / 8 pi eps0 r) * (1/eps_shell - 1/eps_solvent)

CALIBRATION: bare Born OVERestimates real membrane barriers (the ion keeps partial solvation
/ water fingers, and the medium is not bulk eps=2 to the ion). We calibrate the overestimate
against the known MD barrier for Na+ crossing a lipid bilayer (~22 kcal/mol) and apply the
same reduction factor to Pb2+. This is an order-of-magnitude argument, stated as such.
"""

from __future__ import annotations

import numpy as np

NA = 6.02214e23
E = 1.602177e-19
EPS0 = 8.854188e-12
J_PER_MOL_TO_KCAL = 1.0 / 4184.0


def born(q, r_ang, eps_in, eps_out):
    """dG (kcal/mol) to move a charge q*e of radius r (A) from eps_out into eps_in."""
    r = r_ang * 1e-10
    dG_J = (q * E) ** 2 / (8 * np.pi * EPS0 * r) * (1.0 / eps_in - 1.0 / eps_out)
    return dG_J * NA * J_PER_MOL_TO_KCAL


def main():
    print("=" * 74)
    print("The electrostatic (Born) desolvation barrier -- what the neutral PMF misses")
    print("=" * 74)

    # --- calibrate the bare-Born overestimate against a known membrane ion barrier ---
    # Na+ crossing a lipid bilayer: MD PMF barrier ~ 22 kcal/mol (Herrera JACS 2008).
    na_bare = born(1, 1.02, eps_in=2.0, eps_out=80.0)   # water -> alkane core
    calib = 22.0 / na_bare
    print(f"\nCalibration (Na+, r=1.02 A, water eps=80 -> alkane eps=2):")
    print(f"  bare Born      = {na_bare:6.0f} kcal/mol")
    print(f"  MD membrane    =    ~22 kcal/mol (Herrera JACS 2008)")
    print(f"  -> bare Born overestimates by ~{1/calib:.1f}x (ion keeps partial solvation)")

    # --- Pb2+ from the polar exchange solvent into the alkane shell ---
    # The Cd->Pb exchange is run in a two-phase hexane/N-methylformamide (NMF) system; the Pb
    # precursor lives in the polar NMF phase (eps ~ 182). Shannon radius of 6-coord Pb2+ ~1.19 A.
    print(f"\nPb2+ (q=2, r=1.19 A) from the polar exchange solvent into the alkane shell (eps=2):")
    print(f"  {'solvent':<28}{'bare Born':>12}{'calibrated':>14}")
    for name, eps_s in [("NMF (exchange solvent, eps=182)", 182.0),
                        ("water (eps=80, reference)", 80.0),
                        ("moderately polar (eps=30)", 30.0)]:
        bare = born(2, 1.19, eps_in=2.0, eps_out=eps_s)
        print(f"  {name:<28}{bare:>9.0f}   {bare*calib:>10.0f} kcal/mol")

    print("\n" + "=" * 74)
    print("COMPARISON: steric (what we computed) vs electrostatic (what matters)")
    print("=" * 74)
    steric = 3.0  # generous upper bound on the neutral-Pb steric barrier from our PMF
    pb_calib = born(2, 1.19, 2.0, 182.0) * calib
    print(f"  steric/vdW barrier, neutral Pb (our MACE PMF)   :  ~0-{steric:.0f} kcal/mol"
          f"  (and likely 0)")
    print(f"  electrostatic desolvation, Pb2+ (Born, calibrated): ~{pb_calib:.0f} kcal/mol")
    print(f"  -> the electrostatic barrier is ~{pb_calib/max(steric,1):.0f}x larger.")
    print("\n  Even after every caveat (partial ligand retention, finite shell thickness,")
    print("  image-charge relief, the ion never fully baring), the desolvation term is TENS")
    print("  of kcal/mol -- one to two orders of magnitude above the steric term.")
    print("\n  CONCLUSION: the rate-limiting barrier to Pb ENTRY is electrostatic/desolvation,")
    print("  NOT steric passage through the wavy ligands. This is exactly the term a neutral,")
    print("  short-ranged MLIP cannot represent -> it needs charged-DFT or a charge-aware model.")
    print("\n  Caveats: Born is a crude continuum model (point charge, sharp dielectric")
    print("  boundary, bulk eps). Treat these as ORDER-OF-MAGNITUDE, not precise. The real")
    print("  process also swaps ligands en route (the ion is never fully bare), which lowers")
    print("  the effective cost -- but not below the steric term.")


if __name__ == "__main__":
    main()

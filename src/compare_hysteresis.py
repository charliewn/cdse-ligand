"""Compare the independent-seed (hysteresis) windows to the original 0K-seeded production run.

For z = 8, 10, 12 A prints <Fz> from both, their difference, and whether it is within the
combined statistical error. Agreement => the 0K seeding did not bias the PMF (no hidden
barrier from pre-opened channels). A systematically MORE POSITIVE (repulsive) <Fz> in the
independent run would mean the original underestimated a barrier there.
"""

from __future__ import annotations

import glob
import json
import os
import sys

import numpy as np

ORIG = "runs/permeate/mf"
INDEP = "runs/permeate/mf_indep"


def load(d, z0):
    f = f"{d}/win_{z0:+05.1f}.json"
    if not os.path.exists(f):
        return None
    return json.load(open(f))


def main():
    print(f"{'z0':>5} {'orig <Fz>':>16} {'indep <Fz>':>16} {'diff':>10}  verdict")
    print("-" * 66)
    any_found = False
    worst = 0.0
    for z0 in (8.0, 10.0, 12.0):
        a = load(ORIG, z0)
        b = load(INDEP, z0)
        if a is None or b is None:
            print(f"{z0:+5.0f}  {'(missing)' if b is None else 'ok':>16}  "
                  f"-- run ./run_hysteresis.sh first" if b is None else "")
            continue
        any_found = True
        fa, sa = a["mean_Fz"], a.get("stderr_Fz", np.nan)
        fb, sb = b["mean_Fz"], b.get("stderr_Fz", np.nan)
        diff = fb - fa
        comb = np.sqrt(np.nan_to_num(sa) ** 2 + np.nan_to_num(sb) ** 2)
        agree = abs(diff) <= 2 * comb + 0.02
        worst = max(worst, abs(diff))
        v = "consistent" if agree else ("INDEP MORE REPULSIVE -> orig underestimated barrier"
                                        if diff > 0 else "INDEP more attractive")
        print(f"{z0:+5.0f}  {fa:+8.4f}±{sa:.3f}  {fb:+8.4f}±{sb:.3f}  {diff:+8.4f}  {v}")

    if any_found:
        print("-" * 66)
        # a ~1 kcal/mol barrier hidden over ~4 A would need <Fz> off by ~0.1 eV/A
        print(f"largest |diff| = {worst:.3f} eV/A "
              f"(~{worst*4*23.061:.1f} kcal/mol integrated over the ~4 A mid-chain region)")
        if worst < 0.05:
            print("=> seeding did NOT bias the PMF; the barrierless result is robust.")
        elif worst < 0.12:
            print("=> minor seeding sensitivity (~<=1 kcal/mol); qualitative result holds, "
                  "note the uncertainty.")
        else:
            print("=> SIGNIFICANT seeding dependence: the original run may have missed a "
                  "barrier. Re-examine before trusting the barrierless conclusion.")
    else:
        print("\nNo independent-seed windows found yet. Run:  ./run_hysteresis.sh <gpu-index>")


if __name__ == "__main__":
    main()

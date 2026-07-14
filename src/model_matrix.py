"""Pick the potential, empirically, on BOTH halves of the system at once.

This system is half inorganic semiconductor and half packed alkane. Published benchmarks
say the MACE-MP family is good at the first and bad at the second (GMTKN55 WTMAD ~45
kcal/mol for mace-mp-0a vs ~11 for mace-mh-1), and nobody has ever validated any MACE
model on CdSe. So we measure it ourselves, on the two numbers this study actually rests on:

  INORGANIC :  bulk zinc-blende CdSe lattice constant a0     (exp 6.077 A)
               -> fixes the anchor lattice s = a0/sqrt(2) and the area per site a0^2/2

  ORGANIC   :  polyethylene crystal chain cross-section      (exp 18.34 A^2)
               -> this is A_chain in the tilt law cos(theta) = A_chain / A_site,
                  so an error here maps DIRECTLY onto a wrong predicted ligand tilt

  ORGANIC   :  decane pair binding energy                    (ref ~ -200 meV)
               -> sets how cohesive (and how over-ordered) the ligand shell will be

A model is only usable if it passes BOTH columns. Note MACE-OFF has no Cd/Se at all, so
it can never be the production model -- it is here as the organic ground truth.

Run:  python src/model_matrix.py            (writes notes/model_matrix.md)
"""

from __future__ import annotations

import argparse
import sys
import traceback

import numpy as np
from ase.build import bulk
from ase.optimize import LBFGS
from ase.filters import FrechetCellFilter

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from validate_alkane import pe_crystal, test_dimer, PE_EXP  # noqa: E402

A0_EXP = 6.077


def get_calc(spec, device, dtype="float64"):
    kind = spec["kind"]
    if kind == "off":
        from mace.calculators import mace_off
        return mace_off(model=spec.get("size", "medium"), default_dtype=dtype, device=device)
    from mace.calculators import mace_mp
    kw = dict(model=spec["model"], default_dtype=dtype, device=device,
              dispersion=spec.get("d3", False))
    if spec.get("head"):
        kw["head"] = spec["head"]
    return mace_mp(**kw)


def cdse_a0(calc, lo=5.85, hi=6.40, n=12):
    a_s = np.linspace(lo, hi, n)
    e_s = []
    for a in a_s:
        at = bulk("CdSe", "zincblende", a=float(a), cubic=True)
        at.calc = calc
        e_s.append(at.get_potential_energy() / len(at))
    e_s = np.array(e_s)
    k = int(np.argmin(e_s))
    if k == 0 or k == len(a_s) - 1:
        return float("nan")
    c = np.polyfit(a_s[k - 1:k + 2], e_s[k - 1:k + 2], 2)
    return float(-c[1] / (2 * c[0]))


def pe_area(calc):
    at = pe_crystal()
    at.calc = calc
    LBFGS(FrechetCellFilter(at), logfile=None).run(fmax=0.01, steps=500)
    a, b, c = at.cell.lengths()
    # guard: if the chain repeat c ran away, the relaxation destroyed the crystal
    if not (2.3 < c < 2.8):
        return float("nan"), c
    return a * b / 2, c


MODELS = [
    ("MACE-MP mpa-0  +D3", dict(kind="mp", model="medium-mpa-0", d3=True)),
    ("MACE-MP omat-0 +D3", dict(kind="mp", model="medium-omat-0", d3=True)),
    ("MACE-MP 0b3    +D3", dict(kind="mp", model="medium-0b3", d3=True)),
    ("MACE-MH-1      +D3", dict(kind="mp", model="mh-1", d3=True)),
    ("MACE-MH-1      noD3", dict(kind="mp", model="mh-1", d3=False)),
    ("MACE-OFF23 med (ref)", dict(kind="off", size="medium")),
]

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--device", default="cuda")
    args = p.parse_args()

    rows = []
    for label, spec in MODELS:
        row = dict(label=label, a0=float("nan"), area=float("nan"),
                   c=float("nan"), ebind=float("nan"), note="")
        try:
            calc = get_calc(spec, args.device)
        except Exception as e:
            row["note"] = f"load failed: {type(e).__name__}: {e}"[:80]
            rows.append(row)
            print(f"[{label}] LOAD FAILED: {e}", flush=True)
            continue

        # inorganic
        if spec["kind"] == "off":
            row["note"] = "no Cd/Se"
        else:
            try:
                row["a0"] = cdse_a0(calc)
            except Exception as e:
                row["note"] += f" a0 fail:{type(e).__name__} "
        # organic
        try:
            row["area"], row["c"] = pe_area(calc)
        except Exception:
            traceback.print_exc()
        try:
            _, es = test_dimer(calc, label)
            row["ebind"] = 1000 * float(es.min())
        except Exception:
            pass
        rows.append(row)
        print(f"[{label}] a0={row['a0']:.3f}  A_chain={row['area']:.2f}  "
              f"Ebind={row['ebind']:.0f} meV", flush=True)

    # ---- report ----
    lines = []
    lines.append("# Which MACE model can do BOTH halves of this system?\n")
    lines.append("| model | CdSe a0 (A) | err | A_chain (A^2) | err | implied tilt | "
                 "decane pair (meV) |")
    lines.append("|---|---|---|---|---|---|---|")
    lines.append(f"| **experiment / ref** | **{A0_EXP:.3f}** | - | "
                 f"**{PE_EXP['area']:.2f}** | - | - | **~ -200** |")
    for r in rows:
        a0, ar, eb = r["a0"], r["area"], r["ebind"]
        a0s = f"{a0:.3f}" if a0 == a0 else "-"
        a0e = f"{100*(a0-A0_EXP)/A0_EXP:+.1f}%" if a0 == a0 else "-"
        ars = f"{ar:.2f}" if ar == ar else "broke"
        are = f"{100*(ar-PE_EXP['area'])/PE_EXP['area']:+.1f}%" if ar == ar else "-"
        if ar == ar:
            # A_site from THIS model's own a0 where available, else experiment
            asite = (a0**2 / 2) if a0 == a0 else (A0_EXP**2 / 2)
            r_ = ar / asite
            tilt = "0 (compressed)" if r_ >= 1 else f"{np.rad2deg(np.arccos(r_)):.0f} deg"
        else:
            tilt = "-"
        ebs = f"{eb:.0f}" if eb == eb else "-"
        lines.append(f"| {r['label']} | {a0s} | {a0e} | {ars} | {are} | {tilt} | {ebs} |")
    lines.append("\n`implied tilt` = arccos(A_chain / A_site) with A_site = a0^2/2 from the "
                 "SAME model, i.e. the tilt that model's own physics implies for a "
                 "full-coverage ligand shell.\n")
    out = __file__.rsplit("/", 2)[0] + "/notes/model_matrix.md"
    with open(out, "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"\n[written to {out}]")

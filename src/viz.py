"""Render the structures so you can actually look at them (side view + top view)."""

from __future__ import annotations

import argparse
import glob
import os

from ase.io import read, write


def render(path, outdir):
    at = read(path)
    base = os.path.join(outdir, os.path.basename(path).rsplit(".", 1)[0])
    # side view: are the chains standing up or leaning over?
    write(f"{base}_side.png", at, rotation="-90x", show_unit_cell=2,
          radii=0.45, maxwidth=1400)
    # top view: is the chain lattice square or triangular?
    write(f"{base}_top.png", at, rotation="0x", show_unit_cell=2,
          radii=0.45, maxwidth=1400)
    print(f"  {base}_side.png / _top.png")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("paths", nargs="+")
    p.add_argument("--out", default="runs/png")
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)
    files = []
    for g in a.paths:
        files.extend(sorted(glob.glob(g)))
    for f in files:
        render(f, a.out)

# t1 — cold (0 K) ground state of alkyl ligands on a CdSe nanoplatelet

Self-contained. Env, code, notes and outputs all live under this directory.

    ./run.sh relax          # STAGE 1, the main run  -- ~5 h on one A100
    ./run.sh anneal         # STAGE 2, optional check -- ~8 h
    ./run.sh validate       # re-derive the model choice -- ~20 min

`run.sh` picks the emptiest GPU automatically; pass an index to override (`./run.sh relax 3`).
**This box is shared and has no scheduler — check `nvidia-smi` and take a free GPU.**

## Results
- **`notes/RESULTS.md`** — what happened: the chains reorganise from a SQUARE to a
  TRIANGULAR lattice, with no tilt and no gauche defects. Confirmed by 12 independent
  starts and by a 400 K melt+quench.
- **`export/VIEWING.md`** — open the results in **OVITO** (movies, colour-by-property) and
  **VESTA** (static .cif/.vasp). Start with `export/lattice/lattice_{BEFORE,AFTER}*.xyz`.
- **`notes/CLUSTER.md`** — mirror to a SLURM cluster and reproduce (`sbatch run.slurm`).

## Read this first
- **`notes/PLAN.md`** — the setup, the prediction, the cost, and the known weaknesses.
- **`notes/RESEARCH.md`** — the literature, with citations.
- **`notes/model_matrix.md`** — the measured model comparison.

## The two things most likely to be gotten wrong (both handled)
1. **MACE's default model is unusable here.** `mace-mpa-0` overbinds an alkane pair by **6×**
   and gets the polyethylene chain cross-section **26%** wrong. We use **MACE-MH-1
   (`omat_pbe` head) + D3**, which lands within 2% of the ωB97M-D3 organic reference *and*
   gets CdSe's lattice constant to 0.7%. See `src/calc.py`.
2. **A perfectly upright monolayer is a saddle point, not a minimum.** Symmetry makes the
   tilting forces cancel identically, so a single relaxation "converges" to the wrong answer.
   We rattle and use **12 independent starts**. See `src/relax.py`.

## Layout
    src/geometry.py        build the slab + ligands (crystallography, charge balance)
    src/check_geometry.py  45 assertions: no clashes, bonds, coordination, net charge = 0
    src/calc.py            the MACE calculator (model choice justified in the docstring)
    src/model_matrix.py    measures every candidate model on BOTH halves of the system
    src/validate*.py       bulk CdSe a0; polyethylene packing; D3 on/off
    src/relax.py           STAGE 1: 12-start 0 K ground-state search
    src/anneal.py          STAGE 2: 400 K anneal -> slow cool -> quench -> re-relax
    src/analyze.py         tilt, setting angle, gauche, and psi4/psi6 vs HEIGHT
    src/viz.py             side/top PNGs
    src/export.py          -> OVITO (extxyz trajectories) and VESTA (cif/POSCAR)
    src/bench.py           ms/step and GiB at 6x6 / 8x8 / 10x10
    notes/                 plan, literature, model matrix, RESULTS, CLUSTER
    runs/                  outputs (2.6 GB incl. raw .traj)
    export/                OVITO + VESTA bundle (124 MB) -- this is what you copy to your laptop
    models/                the exact MACE-MH-1 checkpoint used (59 MB) -- ship this, don't re-download
    run.slurm              SLURM submit script for the mirrored cluster
    requirements.txt       pinned env (cuequivariance MUST stay at 0.6.0 -- see notes/CLUSTER.md)

## System (defaults)
4 ML zinc-blende CdSe(001), 8×8 surface cells = **3392 atoms**, 34.6 × 34.6 Å.
64 dodecanoate (C12) ligands on the live face — one per surface Cd, which is what charge
balance *forces* and what DNP-NMR measures (5.3 nm⁻²). The frozen face carries acetate
(charge-correct and 30 atoms/site cheaper than a C12).

## The question it answers
The ligands are anchored on a **square** lattice but alkane chains want to pack
**triangular**. `analyze.py` measures ψ₄ (square) and ψ₆ (triangular) **as a function of
height above the surface**. Square at the anchors and hexagonal at the tails would confirm
the "twist into a triangular lattice" picture — and, per `notes/PLAN.md`, that can only
happen via gauche kinks near the head group, *not* by tilting.

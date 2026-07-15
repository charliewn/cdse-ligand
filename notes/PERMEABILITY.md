# Track A: how does Pb get through the wavy ligands? — the plan

The T1 result said the ligand shell is dense, upright, triangular, defect-free — i.e. a
GOOD barrier. This track quantifies that barrier: the free-energy cost for a Pb to cross the
shell and reach the CdSe surface, as a function of the knobs an experimentalist can tune
(chain length, coverage, temperature).

## The observable

The potential of mean force W(z) along the reaction coordinate

    z = height of the Pb probe above the top Cd plane

from z >> 0 (Pb on the solvent side, above the chain tails) down to z ~ 0 (Pb at the
surface). W(z) is the reversible work to bring the Pb from far away to height z, with every
other degree of freedom (the chains, the surface) equilibrated. Its shape tells us:
  - the BARRIER: the peak of W(z), the cost of squeezing between the packed chains
  - the WELL: the depth of W near the surface, i.e. how strongly Pb binds once it arrives
  - WHERE the barrier is: at the dense chain region? at the tail entry? at the surface?

## The honest caveat, stated up front (see notes/ROADMAP.md, bottleneck 2)

MACE-MH-1 is NEUTRAL and short-ranged. Our probe is therefore a **neutral Pb atom**, not
Pb²⁺. So what we compute is the **steric + van der Waals permeability** — the cost of
physically pushing a Pb-sized object through the dense chain mesh, plus its covalent
interaction with the surface. That is exactly the "getting through the wavy ligands" part the
project cares about, and it is charge-independent. The additional electrostatic /
desolvation cost that a real Pb²⁺ would carry is a SEPARATE contribution that needs
charged-DFT and is not in this number. We label every result accordingly.

## Two-stage method (same discipline as T1: cheap scoping first, then the real thing)

**Stage 1 — 0 K adiabatic insertion profile (`permeate_scan.py`). CHEAP, do first.**
Thread the Pb down through the shell one step at a time: constrain only its z (ASE
`FixedPlane` with normal z, so it is free to slide in x,y and find the easiest lateral
channel), relax everything else, record E(z). Seed each step from the previous relaxed
structure so the path is continuous. This is the ENTHALPIC barrier — no entropy, no thermal
channel-opening — but it is fast (relaxation, not sampling), shows immediately where the
barrier is and how big, and is the sanity check for Stage 2. ~25 relaxations, ~1 h on one GPU.

**Stage 2 — finite-T umbrella-sampling PMF (`permeate_us.py`). The real deliverable.**
Umbrella sampling along z: a ladder of windows, each a harmonic restraint k(z-z0)² on the
Pb, Langevin MD at 300 K, collect the z-histogram, and reconstruct W(z) by WHAM. This adds
what Stage 1 misses: the chains thermally open channels, and entropy matters for a barrier
made of floppy chains. Windows are INDEPENDENT → one GPU each → this is the natural place to
use the several free GPUs. Hydrogen-mass repartitioning (H->3 amu) allows a 2 fs timestep
(safe for a PMF, which needs the equilibrium ensemble, not real dynamics) for a ~4x speedup.

## The knobs to sweep (the actual science)

Once the pipeline works on one system, vary ONE thing at a time and re-measure W(z):
  - **coverage** (1.0, 0.9, 0.75 ligand/Cd) — vacancies should open low-barrier paths; this
    is where the T1 coverage series and this track merge, and it is the most exchange-relevant
    knob (vacancies are where real ions get in)
  - **chain length** (C8, C12, C16) — longer = thicker, more ordered barrier
  - **temperature** (300, 400 K) — 400 K is nearer the experimental exchange conditions
  - **lateral position / path** — does Pb prefer the triangular-lattice channels?

## System size

For the PMF we do NOT need 8x8. A 6x6 shell (1908 atoms + 1 Pb, 26 A lateral) is big enough
that the Pb does not see its own periodic image through the chains (~26 A >> the ~5 A chain
spacing) and is ~2x cheaper than 8x8. Stage 1 scoping can even use 6x6; Stage 2 uses 6x6.

## Compute etiquette (shared box)

Prototype tiny, then run. Stage 2 spreads windows over a FEW free GPUs (leave others for the
team). Never grab a GPU that already has memory in use.

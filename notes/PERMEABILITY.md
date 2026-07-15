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

---

# RESULTS (2026-07-15): neutral-Pb permeability PMF, C12 shell, 300 K

Method: constrained-MD mean-force thermodynamic integration, 21 windows (z = -1..19 A,
1 A spacing), each 3 ps equil + 12 ps production at 300 K, HMR/2 fs, seeded from the 0 K
adiabatic-scan frames. Ran 3 windows-at-a-time across GPUs 2/3/4 (~4 h wall). Per-window
mean forces well converged (block stderr <= 0.01 eV/A in the chain region).

![PMF](../runs/permeate/PMF_result.png)

## The finding: the shell is an attractive FUNNEL, not a gate

W(z), referenced to the solvent side (W -> 0 at z >= 17 A):

| region | z (A) | W (kcal/mol) |
|---|---|---|
| solvent side | 17-19 | 0 (reference) |
| upper chains | 13-16 | -1 -> -5 (attractive funnel) |
| mid chains | 7-12 | ~ -4 to -5 (broad shallow plateau) |
| approach | 4-6 | -5 -> -13 |
| **surface well** | **2** | **-23 +- 2** |
| hard surface | 0..-1 | rises (Pauli repulsion with the surface) |

**There is NO free-energy barrier above the solvent baseline.** The profile is downhill
(monotonically attractive, apart from a ~1 kcal/mol undulation near z=10-12 that is within
the error bars) all the way from the solvent side to a deep surface well at z=2 A, -23 kcal/mol.
A neutral Pb is pulled INTO the shell and binds at the surface; the chains do not block it.

## What this MEANS -- it reframes the exchange barrier

The result says the STERIC passage through the "wavy ligands" is not the bottleneck. A
Pb-sized neutral object slips through the chain mesh with no barrier, helped by van der Waals
attraction to the hydrocarbons (the same reason noble gases dissolve in alkanes), and binds
strongly at the Cd/Se surface.

So the real barrier to Pb ENTRY must live in the physics this neutral-probe calculation
cannot represent (see notes/ROADMAP.md, bottleneck 2):
  - **desolvation / charge**: a real Pb2+ must shed its solvation shell and counterions to
    cross the apolar, low-dielectric alkane region. That electrostatic penalty -- NOT the
    steric squeeze -- is the likely rate-limiting cost, and it needs charged-DFT.

This is a useful, testable reframing for the experimentalists: tuning the ligand PACKING
(chain length, coverage) changes the steric picture, which we now know is NOT the gate; the
knob that should matter is the DIELECTRIC / solvation environment the ion crosses. The
coverage/chain-length sweep below will confirm whether the steric picture is truly flat.

## Caveats (do not overclaim)
1. **Neutral probe.** This is steric+vdW only. The electrostatic/desolvation barrier -- the
   part that likely dominates for a real Pb2+ -- is absent by construction. This is the
   single biggest caveat and the reason the next real step is charged-DFT, not more MD.
2. **Accumulated integration error ~+-2 kcal/mol.** A shallow (1-2 kcal/mol) steric barrier
   could hide within it. The qualitative picture (funnel + deep well, no large barrier) is
   robust; a precise small-barrier number is not.
3. **Well depth is method-sensitive**: 0 K adiabatic scan gave -50 kcal/mol (fully bonded),
   finite-T mean force gives -23 (thermal average). Report it as "deep, tens of kcal/mol",
   not a precise value.
4. **Single lateral path**: the Pb is free in x,y and follows the easiest channel (seeded
   from the 0 K path). This is the minimum-resistance route (appropriate for permeability)
   but path-dependence is untested -- multiple lateral starts would check it.
5. One chain length (C12), one coverage (1.0/Cd), one T (300 K). The sweep is next.

## Next (the knob sweep -- the actual science)
- coverage 0.9, 0.75 (does a vacancy open an even easier / a qualitatively different path?)
- chain length C8, C16 (thickness dependence)
- T = 400 K (nearer experimental exchange conditions)
- a Cd probe (compare the leaving cation) and multiple lateral seeds (path-dependence)

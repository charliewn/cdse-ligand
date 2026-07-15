# Roadmap: from the ligand ground state toward Cd→Pb cation exchange

Written 2026-07-14, after the T1 ligand-shell result. This is the honest plan, with the
hard parts flagged as hard. Literature backing is in the citation block at the end.

## The one finding that frames everything

**No one has ever modeled CdSe→PbSe cation exchange (or any II-VI→IV-VI exchange) with a
modern MLIP.** The closest prior atomistics are classical-MD pseudoligand work (Fan 2016,
PbS↔CdS) and DFT+KMC (Ott 2014, CdSe→Ag2Se). So the program below is genuinely novel — which
is the opportunity — but it also means there is no recipe to copy and **every barrier we
compute must be validated against our own DFT.**

## The goal decomposes into three problems of increasing difficulty

| | problem | physics | status |
|---|---|---|---|
| **A** | ligand shell as a *barrier* | transport through a soft organic medium | **tractable now** — builds on T1 |
| **B** | the exchange *event* (Pb-in / Cd-out) | rare event, bond-breaking, charged species | **the hard core** — needs new methods + DFT |
| **C** | full-particle transformation | 10³–10⁷ correlated events across a platelet | **not an atomistic target** — feeds a KMC/continuum model |

The temptation is to jump to B. The disciplined path is to bank A first (it is publishable
on its own and uses the potential where we *know* it is good), and to build the DFT +
fine-tuning infrastructure that B requires in parallel.

## The three real bottlenecks (in order of how much they bite)

1. **Timescale — the wall.** Exchange takes ms–hours; barriers are likely 0.3–0.7 eV
   [estimate, from the isostructural PbS/CdS pair, Casu 2023]. MLIP-MD reaches ~µs. That is
   a 10⁹–10¹⁵ gap. **This is not solved by more GPUs** — it is solved by rare-event methods
   (NEB, OPES/metadynamics, aKMC). Size is not the bottleneck; time is.

2. **Charge — the deepest, and it is architectural, not a data gap.** Exchange is Pb²⁺ in,
   Cd²⁺ out, with counterions in solution. **MACE-MH-1 is neutral, short-range, and has no
   charge or oxidation-state variable at all** — the same local geometry gives the same
   energy regardless of charge. It literally cannot represent an isolated Pb²⁺, local charge
   imbalance, or the redox bookkeeping. Consequences:
   - A *net-neutral, correlated* swap (Pb enters where Cd leaves) is representable — do those.
   - A *single ion in isolation* is not well-posed for this potential.
   - The charged-defect energetics (Cd-vacancy or Pb-on-Cd formation energy in a definite
     charge state) must be handed to **charged-DFT** (Freysoldt/Kumagai corrections), and any
     imposed oxidation state to **constrained-DFT**. The MLIP does not replace this.
   - The Pb-source thermodynamics (Pb-oleate vs PbCl2 vs free Pb²⁺ in NMF) is a
     thermodynamic-cycle problem with explicit solvated/charged reference states — probably
     never a single simulation.

3. **MLIP softening at transition states.** Foundation MLIPs (MACE included) are trained
   near equilibrium and systematically *underpredict* forces and barriers — measured
   ion-migration barrier MAE for MACE ≈ 0.24–0.31 eV, biased low (Deng/Ceder 2024;
   Bheemaguli 2025). Barriers enter rates *exponentially*, so a 0.1–0.5 eV error is orders of
   magnitude in the rate. **Out-of-the-box barriers from MH-1 are not trustworthy.** The fix
   is known and cheap because the error is systematic: fine-tune on O(10²–10³) DFT frames
   sampled *along the reaction path* (NEB images + near-saddle biased-MD frames), with
   multi-head replay to avoid forgetting, in an active-learning loop using committee
   uncertainty. Sampling only the endpoints is the classic mistake that leaves the saddle
   untrained.

## What is already validated (the ground we can stand on)

- **CdSe + alkane packing**: MH-1 within 0.6% of the 0 K polyethylene reference and +0.7% on
  the CdSe lattice constant (T1, notes/model_matrix.md).
- **PbSe — the product phase (checked 2026-07-14, structures/pbse_gate.txt)**: rock-salt PbSe
  a0 = **6.147 Å (+0.37% vs exp 6.124)**, and MH-1 **correctly prefers rock-salt over
  zincblende by 245 meV/atom**. So the Pb half is at least structurally sound. This was NOT a
  given — we had never put a Pb atom through the potential before.

What is still completely untested: **Pb–Se and Cd–Se bonds at stretched/transition-state
geometries, the coherent CdSe/PbSe interface, and anything charged.** Those are exactly where
softening and the charge problem live.

## The staged program (ordered by scientific value × tractability)

**Stage 0 — finish T1 and reproduce on the cluster.** In progress. (coverage series below is
the natural T1 extension and it feeds Stage A1.)

**Stage A — the ligand-shell transport track (READY NOW, current potential, no DFT needed)**
- **A0. Coverage series** (0.75, 0.9, 1.0 ligand/Cd). Already planned as the T1 follow-up.
  Directly relevant: vacancies are where ions get in, and lower coverage should finally let
  the chains tilt. Cheap, same tooling.
- **A1. Ligand-shell permeability PMF.** Umbrella sampling / OPES (MACE + PLUMED) for pulling
  ONE representative *neutral* atom (Cd or Pb) from the solvent side, through the shell, to
  the surface. Produces a free-energy barrier for reaching the surface as a function of chain
  length, coverage, and order — a genuinely tunable, experimentally meaningful knob, and it
  uses MH-1 in its comfort zone (no bond-breaking). ⚠ interpret as a *neutral-proxy*
  permeability; the true ΔG needs the charged/solvated reference of bottleneck 2.
  *This is the single most valuable next calculation that is ready today.*

**Stage B — the exchange-core track (needs DFT infrastructure first)**
- **B0. Interface + Pb-Se transition-geometry validation vs DFT.** Before trusting any
  barrier: coherent zb-CdSe / rs-PbSe {001}/{011} interface energy and a few
  stretched-bond Pb-Se / Cd-Se configs, MH-1 vs our own DFT single-points. This is the gate
  for the whole B track. ⚠ likely the first place MH-1 needs help.
- **B1. Defect energetics: Cd-vacancy formation + Pb-interstitial insertion.** Cheapest test
  of the mechanism dichotomy (Fan 2016 found Cd-vacancy formation *prohibitive* → exchange
  goes by interstitial kick-out, not vacancy). ⚠ the physically correct number is a
  *charged* defect → charged-DFT; MH-1 gives only the neutral-composition proxy. Do both;
  the gap quantifies how much the charge problem matters here.
- **B2. CI-NEB barriers** for the candidate elementary steps (Pb interstitial through the
  octahedral channel; Cd escape; a Se-vacancy-assisted control), in ASE with MH-1. First
  quantitative barrier deliverable. ⚠ softening → validate every saddle vs DFT-NEB.
- **B3. Fine-tune MH-1** on the NEB + near-TS frames (multi-head replay + active learning).
  Produces a potential trustworthy *at the transition state*. O(10²–10³) DFT frames.
- **B4. Mechanism discovery + site selectivity** (aKMC/EON or TPS) at a vertex vs a facet, to
  test why exchange nucleates at vertices (Salzmann 2022). Highest value, highest cost, needs
  the B3 potential.

**Stage C — multiscale (the route to something predictive)**
- **C1. Whole-particle lattice KMC** parameterized by the validated B-stage barrier catalog
  (+ Coulomb/strain corrections, à la Ott 2014). Reaches seconds–hours and connects to the
  experimental kinetics. This — not full-particle MD — is how you get a tunable model the
  experimentalists can use.

## The critical-path dependencies

```
T1 (done) ── A0 coverage ── A1 permeability PMF        [transport answer, publishable]
     │
     └──── B0 interface/DFT gate ── B1 defects ── B2 NEB ── B3 fine-tune ── B4 mechanism ── C1 KMC
                    │                                              │
              needs a DFT code set up                       needs active-learning loop
```

The A track and the B0 gate can start immediately and in parallel. Everything past B0 is
gated on standing up a DFT workflow (VASP/QE/CP2K) — which we do not have yet and which is
the real infrastructure investment the exchange goal requires.

## What to tell the team at the checkpoint

1. T1 is done and reproducible: the ligand shell goes square→triangular with a novel
   head-swing mechanism (not tilt, not gauche).
2. The next ready calculation is the **ligand-shell permeability** (Stage A1) — it turns T1
   into a statement about how hard it is for an ion to reach the surface, with coverage/chain
   length as tunable knobs.
3. The exchange event itself is a bigger lift: it needs a **DFT workflow + a fine-tuned
   potential**, because (a) the migrating species is charged and MH-1 is neutral, and (b)
   MH-1 underestimates migration barriers by ~0.1–0.5 eV. Neither is fatal, but both must be
   handled before any exchange barrier is believable.
4. The honest end goal is not full-particle MD — it is a **validated barrier catalog feeding a
   whole-particle KMC**.

## Key references
Mechanism: Son *Science* 306,1009 (2004); De Trizio & Manna *Chem.Rev.* 116,10852 (2016);
Fan *Nat.Commun.* 7,11503 (2016); Ott *PRL* 113,156803 (2014); Salzmann *JPCC* 126,1513
(2022); Casu *ACS Nano* 17,17058 (2023).
Rare events: Henkelman CI-NEB *JCP* 113,9901 (2000); Invernizzi OPES *JPCL* 11,2731 (2020);
Chill EON *MSMSE* 22,055002 (2014).
Charge limits: Ko/Behler *Nat.Commun.* 11,5461 (2020); King/Cheng LES *Nat.Commun.* 16,8763
(2025); Freysoldt *PRL* 102,016402 (2009); OS-CDFT *JCTC* (2019).
MLIP softening / AL: Deng/Ceder *npj Comput.Mater.* (2024) 10.1038/s41524-024-01500-6;
Bheemaguli arXiv:2512.03642 (2025); Vandermause FLARE *npj Comput.Mater.* 6,20 (2020);
Ti3O5 transformation *Nat.Commun.* (2024) PMC11004112.
Multiscale: Bazant *Acc.Chem.Res.* 46,1144 (2013); Cogswell & Bazant *ACS Nano* 6,2215 (2012).

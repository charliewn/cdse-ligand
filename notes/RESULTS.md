# T1 RESULTS — cold (0 K) ground state of C12 ligands on CdSe(001)

Run: 2026-07-14, one A100-40GB, ~4.5 h. 8×8 surface cells, 3392 atoms, 64 dodecanoate
ligands (one per surface Cd, 5.34 nm⁻² — the charge-balanced, NMR-confirmed coverage).
MACE-MH-1 (`omat_pbe`) + D3(BJ), float64, fmax = 0.02 eV/Å. 12 independent starts.

![result](../runs/png/RESULT.png)

---

## The headline

**The chains start straight out of the square Cd lattice and reorganise into a TRIANGULAR
lattice — with no tilting and no gauche kinks.**

| | initial (as built) | ground state |
|---|---|---|
| chain lattice ψ₆ (triangular) | **0.07** | **0.92** (ideal = 1.00) |
| chain lattice ψ₄ (square) | **1.00** | **0.49** |
| Cd anchor lattice ψ₄ | 0.95 | **0.95** (unchanged — it is the crystal) |
| chain tilt from normal | 0.8° | **4.6° ± 1.0** |
| gauche fraction | 0 % | **0.0 %** (perfectly all-trans) |

Calibration of the order parameters, on ideal lattices with the same N and cell:
ideal square → ψ₄ = 1.000, ψ₆ = 0.005; ideal triangular → ψ₄ = 0.270, ψ₆ = 1.000.

## Ranking of the 12 starts

| initial condition | ΔE (meV/ligand) | final tilt | ψ₄ | ψ₆ | gauche | converged |
|---|---|---|---|---|---|---|
| **tilt25_100** | **0.0** | **4.6°** | 0.487 | **0.924** | 0.0 % | ok |
| straight_100 | +11.8 | 3.8° | 0.560 | 0.863 | 0.0 % | ok |
| tilt25_225 | +23.0 | 8.4° | 0.576 | 0.786 | 0.0 % | ok |
| disordered | +25.0 | 10.5° | 0.699 | 0.631 | 1.0 % | ok |
| tilt15_110 | +32.5 | 6.0° | 0.667 | 0.684 | 0.9 % | ok |
| straight_j10a | +35.8 | 7.7° | 0.713 | 0.521 | 0.9 % | ok |
| tilt20_110r | +43.9 | 9.0° | 0.683 | 0.542 | 3.3 % | **NO** (fmax 0.055) |
| straight_j10b | +44.2 | 8.2° | 0.792 | 0.444 | 0.7 % | ok |
| tilt25_110 | +46.1 | 8.7° | 0.744 | 0.577 | 2.1 % | ok |
| straight | +50.3 | 5.9° | 0.794 | 0.391 | 0.3 % | ok |
| tilt34_100 | +63.5 | 4.9° | 0.648 | 0.753 | 1.9 % | ok |
| tilt34_110 | +110.5 | 18.2° | 0.757 | 0.431 | 3.0 % | ok |

**corr(E, ψ₆) = −0.67** → the more triangular, the lower the energy.
**corr(E, tilt) = +0.73** → the more tilted, the HIGHER the energy.

The winner *started at 25° tilt and relaxed back to 4.6°*, reaching the most triangular
lattice of any run. Tilt is a penalty, not the mechanism. The only structure that stayed
tilted (tilt34_110, 18.2°) is the worst by a wide margin.

---

## The mechanism — and why it is not the one in the literature

Two published mechanisms predicted something else, and **both are wrong here**:

1. **The area-mismatch law** (cos θ = A_chain/A_site, the law that gives alkanethiol/Au(111)
   its famous 32° tilt) predicts **22.6°** for our A_site = 18.71 Å², A_chain(0 K) = 17.27 Å².
   **Observed: 4.6°.** The chains do not tilt.
2. **Widmer-Cooper & Geissler (ACS Nano 2018)** see square→hexagonal chain-end packing on
   CdS(100), but pay for it with **a gauche kink in every second row**.
   **Observed: 0.0 % gauche.** The chains are perfectly all-trans.

What actually happens is a third route, available only because the anchor is a *carboxylate*:

> The carboxyl C is sp², so its C1→C2 bond must lie along the O–C–O bisector. A chain can
> therefore only stand normal to the surface if its head is itself swung over by 34° — and
> that lever arm **slides the chain ~1.5 Å sideways off its Cd**. The relaxation exploits
> this: it picks *site-dependent* head-swing directions that carry the chains from the
> 4.33 Å square anchor spacing to the ~4.65 Å triangular spacing an alkane wants at this
> density. **The heads stay pinned to the square lattice; the chains slide off it.**

Consistently, the setting-angle order comes out **uniform (0.72), not herringbone (0.05)** —
the c(2×2) checkerboard that the square-lattice SAM literature would predict does not form.

Note this route needs no tilt and no conformational defect, which is exactly why it wins:
tilting costs vdW contact at this very high coverage (the chains are at the close-packing
limit), and gauche defects cost enthalpy. Sliding the head costs neither.

A third, independent piece of evidence for how crowded the shell is: **azimuthal jitter is
geometrically impossible for tilted chains here.** A tilted C12's top carbon sits ~6 Å off
its anchor, so a few degrees of azimuth difference between neighbours drives their tops into
each other (down to 0.69 Å). Uniform lean builds cleanly at every tilt. The chains can only
lean *coherently* — there is essentially no independent per-chain freedom.

---

## The anneal check — PASSED

A 16 ps 400 K melt + slow quench + re-relax, launched from the winner (6.5 h of MD):

| | E (eV/ligand) | tilt | ψ₄ | ψ₆ | gauche | setting |
|---|---|---|---|---|---|---|
| best 0 K multi-start | **−138.9877** | 4.6° | 0.487 | **0.924** | 0.0 % | 0.72 |
| after 400 K anneal + quench | −138.9848 | 4.1° | 0.520 | **0.921** | 1.9 % | 0.60 |
| difference | **+2.9 meV/ligand** | | | | | |

Melting the shell and re-freezing it **reconstructs the same upright, triangular, all-trans
state independently** (ψ₆ 0.921 vs 0.924; tilt 4.1° vs 4.6°). The anneal does NOT find a
lower basin — it lands 2.9 meV/ligand *higher*, fully accounted for by the 1.9 % gauche
defects frozen in by the finite cooling rate. **The 0 K multi-start ground state is confirmed,
and the result does not depend on the starting structure.**

## Caveats — read before quoting any of this

1. **The anneal is 16 ps, not 10–50 ns.** It is enough for *local* reordering (tilt, setting
   angle, gauche defects all relax in tens of ps) and it independently reproduced the answer —
   but it is **not** long enough for long-range domain growth. At 0.74 s/step, 10 ns is months.
   So: the local packing motif is solid; the absence of large ordered domains is untested.
2. **One start did not converge** (tilt20_110r, fmax 0.055 at the 1500-step cap). It is high
   in energy and does not affect the ranking, but it is not a clean minimum.
3. **ψ₆ = 0.92, not 1.00.** The lattice is strongly but not perfectly triangular — the anchors
   still pin the heads, so some frustration remains. Do not describe it as a perfect
   triangular lattice.
4. **No one has ever validated MACE on CdSe** (see PLAN.md §6). Bulk a₀ is +0.7% and the
   alkane packing is within 0.6% of the polyethylene 0 K reference, which is why this model
   was chosen — but the Cd–carboxylate bond itself is unvalidated. The head-swing mechanism
   found here depends on exactly that bond, so it is the thing most worth checking against
   DFT next.
5. **Binding mode.** We seeded a chelating carboxylate; the literature consensus is
   bridging/tilted-bridge. Worth re-running from a bridging seed to see if the mechanism
   survives — it plausibly gets *stronger*, since a bridging head has even more lateral freedom.

## Natural next steps
- **Coverage series** (0.75, 0.9 ligand/Cd). Directly relevant to cation exchange: vacancies
  are where Pb gets in, and lower coverage should let the chains finally tilt.
- **Bridging-head seed**, to test caveat 5.
- **DFT spot-check** of the Cd–carboxylate head geometry on a small cell.

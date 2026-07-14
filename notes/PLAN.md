# T1 — cold ground state of alkyl ligands on a CdSe nanoplatelet

Goal: reproduce the equilibrium (0 K) structure of the alkyl-carboxylate shell on a CdSe
nanoplatelet basal facet, as the first step toward modelling Pb diffusion through that
shell during Cd→Pb cation exchange.

Everything below that says "measured" was measured on this box, in this env. Everything
that says "literature" has a citation in `notes/RESEARCH.md`.

---

## 1. The system, and why it is built this way

**Zinc-blende CdSe, (001) basal facet, 4 ML platelet.** 5 Cd planes + 4 Se planes = 12.2 Å
thick — the standard experimental 4 ML (≡ "4.5 ML" in the Hens convention) platelet.
Both basal faces are **Cd-terminated**; they are ~80% of the NPL surface area.

**One carboxylate per surface Cd.** This is forced, not chosen. Per surface column the
slab carries (n+1) Cd²⁺ and n Se²⁻ → net +2 → it needs exactly 2 monovalent anions per
column, and a column has exactly 2 surface Cd (top + bottom). So: **1 X-type carboxylate
per surface Cd**, giving Cd(n+1)Se(n)(RCOO)₂. Independently confirmed by DNP-NMR
(Piveteau 2020: *"every single cadmium atom is coordinating to a carboxylate"*, 5.3 nm⁻²)
and by the DFT literature (Koster 2016). `src/check_geometry.py` asserts net charge = 0.

Each surface Cd keeps 2 back-bonds to Se and has 2 dangling bonds, which one bidentate
carboxylate saturates → **every Cd is exactly 4-coordinate**. Also asserted.

| quantity | value |
|---|---|
| surface Cd lattice | **square**, s = a₀/√2 = **4.33 Å** |
| area per ligand | a₀²/2 = **18.71 Å²** |
| ligand coverage | **5.34 nm⁻²** (experiment: 5.3) |
| live ligand | dodecanoate, C₁₂ (SAM ordering needs ≳C10) |
| frozen-face passivant | acetate, C₂ |

**a₀ = 6.118 Å, not the experimental 6.077 Å.** We build at *MACE's own* equilibrium
lattice constant. Building at the experimental value would put a ~0.7% biaxial strain into
the slab, and strain changes the area per site — which is the single quantity that
determines the ligand tilt. That would be a pure artifact.

**Freezing one face.** The bottom 3 inorganic planes + the whole bottom ligand layer are
held fixed. **Important honest note: freezing saves no GPU time** — the network still
evaluates every atom. What actually saves compute is putting a *short* ligand (acetate,
7 atoms) on the frozen face instead of a C12 (37 atoms): that removes 1920 atoms, ~36% of
the system, and buys the lateral expansion to 8×8. The freezing is there to (a) stop the
one-sided ligand pressure from curling the platelet, and (b) cut optimizer steps.

---

## 2. The potential — chosen by measurement, not by default

This system is half inorganic crystal and half packed alkane, and the model has to be
right about **both**. `src/model_matrix.py` measures exactly that.

| model | CdSe a₀ (exp 6.077) | PE chain area (0 K ref **17.27 Å²**) | decane pair (ref −299 meV) |
|---|---|---|---|
| **MACE-MH-1 `omat_pbe` +D3** | **6.118  (+0.7%)** | **17.16  (−0.6%)** | **−293** ✅ |
| MACE-OMAT-0 +D3 | 6.129 (+0.9%) | 17.27 (0.0%) | −1564 ✗ |
| MACE-MP-0b3 +D3 | 6.120 (+0.7%) | 17.29 (+0.1%) | −749 ✗ |
| MACE-MPA-0 +D3 **(MACE's default!)** | 6.141 (+1.1%) | 21.82 (**+26%**) ✗ | −1889 ✗ |
| MACE-OFF23 (organic gold standard, **no Cd/Se**) | — | 16.54 | −299 |

**MACE's default model would have silently ruined this study**: mace-mpa-0 overbinds an
alkane pair by **6×** and gets the polyethylene chain cross-section 26% wrong. It would
have produced a ligand shell far too cohesive and too ordered — and it would still have
"converged". MACE-MH-1 (`omat_pbe` head) lands within 2% of MACE-OFF23, the ωB97M-D3(BJ)
organic reference that we cannot use here because it has no Cd or Se.

**Reference subtlety that matters:** the usual quoted PE chain area, 18.34 Å², is the
**room-temperature** value. A geometry optimization is at 0 K, where PE contracts to
a = 7.12, b = 4.85 Å → **17.27 Å²**. Comparing 0 K models against the RT number makes every
model look ~6% too small and inflates the predicted tilt by ~15°. Use the 0 K number.

**D3 is mandatory, not a refinement.** The `omat_pbe` head is plain PBE, which has *zero*
van der Waals attraction — and chain–chain dispersion is the entire driving force for the
packing we are trying to see. Never add D3 to the `omol`/`spice_wB97M` heads (already
dispersion-corrected).

**Two settings that are easy to get wrong and matter a lot:**
- `pbc = [True, True, False]`. MACE's cutoff is 6 Å but D3's is 21 Å. With full 3D
  periodicity the ligand shell attracts its own periodic image *through the vacuum* and
  gets squeezed — corrupting the exact observable we want. Both MACE and torch-dftd honour
  per-axis pbc, so this removes the artifact exactly.
- `dispersion_cutoff = 12.0` Å. **Measured converged**: vs the 21.17 Å default it changes
  the PE chain area by 0.2% and the decane binding by 0.1 meV, and it is 2.7 s/step cheaper.

---

## 3. What we expect to see — a falsifiable prediction

The tilt of a grafted chain is set by the **area-mismatch law**, cos θ = A_chain / A_site
(this is what gives alkanethiol/Au(111) its famous ~30°: 18.4/21.6 → 32°).

Here: A_site = **18.71 Å²**, A_chain(0 K) = **17.27 Å²** →

> **θ = arccos(17.27 / 18.71) = 22.6°**

So the chains should tilt by **~20–25°** — not the ~30–35° of Au(111) (our lattice is much
denser), and not 0°.

### The "twist into a triangular lattice" question — sharper than it first looks

The anchors are pinned on a square lattice. **Tilting alone can never turn a square lattice
into a triangular one**: making the projected lattice hexagonal requires cos θ = 1/√3, i.e.
θ = 54.7°, which at this density would compress the perpendicular area to 10.7 Å² — far
below the 17.3 Å² a chain physically occupies. Geometrically impossible.

So there are two distinct things that could happen, and they must not be conflated:

1. **The chain lattice stays square all the way up.** The film relieves its frustration only
   through the *setting angle* (backbone-plane rotation), most likely a **c(2×2)
   checkerboard herringbone** — the square lattice is bipartite, so this makes every
   nearest-neighbour contact a herringbone contact.
2. **The chain TAILS reorganise into a triangular lattice while the HEADS stay square.**
   This is real and documented: Widmer-Cooper & Geissler (ACS Nano 2018) see exactly this
   for C18 on CdS(100) — hexagonal chain-*end* packing over a rectangular anchor lattice,
   achieved by **every second row of chains taking a gauche kink near the head group**.
   *"The two ends of a ligand molecule thus inhabit lattices with distinct symmetry."*

**Option 2 is the picture you described.** It is not achieved by tilting — it is achieved by
gauche kinks near the surface plus collective tilt. That is why `src/analyze.py` measures
ψ₄ (square) and ψ₆ (triangular) **as a function of height above the surface**, and measures
the gauche fraction. Square at the anchor and hexagonal at the tails would confirm it.

**Nobody has published this for the ZB-CdSe(001) square lattice at 5.4 nm⁻².** Widmer-Cooper's
substrate is a *rectangular* wurtzite m-plane at 3.6 nm⁻² — much sparser. At our (much
denser) coverage the chains may simply not have the room. This is a genuinely open question,
which is the good news: the calculation decides it.

---

## 4. The symmetry trap — why one relaxation is not enough

A perfectly symmetric upright monolayer is a **stationary point**: every symmetry-odd force
(collective tilt, sublattice-staggered rotation) cancels *identically*. LBFGS will sit there,
report fmax ≈ 0, and hand back a "converged" saddle point.

**This is not hypothetical — it already happened in our 4×4 smoke test:**

| start | final tilt | ψ₄ / ψ₆ at the tails |
|---|---|---|
| `straight` (upright) | **4.1°** — barely moved | 0.98 / 0.12 → square |
| `tilt25_110` | **21.2° ± 1.5°** (area law says 22.7°) | — |

Two different basins from the same system. Hence: **12 independent starts** (upright,
tilted 15/25/34° along ⟨100⟩ and ⟨110⟩, disordered), every free atom rattled, lowest final
energy wins. Reporting the *spread* of final energies is part of the result.

---

## 5. Measured cost (this box, one A100-40GB)

Steady state, 8×8 = 3392 atoms, MACE-MH-1 + D3(12 Å) + cuEq, after a one-time ~60 s kernel
compile:

| | force call | peak memory |
|---|---|---|
| float64 (relaxation) | **~1.0 s** | 15.7 GiB |
| float32 (MD) | **~0.74 s** | 8.0 GiB |

cuEq is **not optional**: without it the same system is 2.9 s/call and **26.9 GiB**, which
would not leave room for anyone else on a shared card. (`cuequivariance==0.6.0` — 0.10
needs torch ≥2.7 and crashes on our torch 2.6.)

| stage | cost on 1× A100 |
|---|---|
| **Stage 1 — 12-start 0 K relaxation (the answer)** | **~5 h** |
| Stage 2 — 20 ps anneal + quench (the check) | ~8 h |

**Honest limit:** the SAM literature anneals for 10–50 ns. At 0.74 s/step that is months.
We can afford ~20 ps, which is enough for *local* reordering (tilt, setting angle, gauche
defects relax in tens of ps) but **not** for long-range domain growth. Do not claim a
converged anneal.

---

## 6. Known weaknesses — read before trusting any number

1. **No one has ever validated MACE on CdSe.** Zero papers. Our bulk a₀ check (+0.7%) is
   reassuring but it is a bulk check; the *surface* and the Cd–carboxylate bond are what
   matter and are unvalidated. Both published MLIP studies of this exact system (DeePMD
   "QDFF", Nano Research 2024) **trained a bespoke potential** rather than using a
   foundation model. If the Cd–O energetics look off, budget a fine-tune.
2. **The tilt is exquisitely sensitive to A_chain/A_site** because arccos is steep near 1.
   MH-1's 0.6% error in chain area is ~1° of tilt — fine. But mpa-0's 26% error is the
   difference between "upright" and "tilted 35°". This is why the model matrix exists.
3. **Binding mode.** We build a *chelating* carboxylate. The DFT/ML-MD consensus (Peng JACS
   2019; Sowa 2024) is that the real motif is **bridging / "tilted-bridge"**, with a broad
   distribution rather than one well. Our relaxation is free to find it — but check what it
   actually does, and treat the initial chelate as a guess, not a result.
4. **Dispersion-bound cohesive energies carry ~15–25% error** (X23 benchmark) even for MH-1.
   Good enough for *structure*; **not** good enough for ligand binding/desorption free
   energies. Do not quote a Pb-diffusion barrier from this potential without a fine-tune.
5. Full coverage (1 ligand/Cd) is the *right* model for an NPL basal plane, but it is at the
   alkane close-packing limit. A coverage series (0.75, 0.9) would be the natural follow-up
   and is directly relevant to cation exchange — vacancies are the Pb entry points.

---

## 7. Why this matters for the Pb cation-exchange goal

Salzmann *et al.* (JPC C 2022) find Pb²⁺-for-Cd²⁺ exchange in CdSe NPLs **starts at the
vertices and side facets, not the basal planes**, precisely *because* "the top and bottom
(001) Cd-terminated facets are fully protected by ligands." The ligand shell is the reason
the exchange is edge-selective. So getting this shell right — its density, tilt, order, and
where its gaps are — is the prerequisite for modelling how Pb gets through it.

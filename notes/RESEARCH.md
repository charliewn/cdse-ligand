# Literature backing for the T1 setup

## A. CdSe nanoplatelet structure & surface chemistry

- **Zinc blende, a₀ = 6.077 Å.** Ithurria & Dubertret, *JACS* 130, 16504 (2008);
  Ithurria et al., *Nat. Mater.* 10, 936 (2011). Samarth et al., *APL* 54, 2680 (1989) for a₀.
- **The ligands are why it is zinc blende.** Koster, Fang, van Blaaderen, Dijkstra, van Huis,
  *PCCP* 18, 22021 (2016), DOI 10.1039/c6cp04935d: bare ZB(001) is *less* stable than WZ by
  +0.5–0.7 eV/cell, but **acetate-covered** ZB(001) is *more* stable by −1.06 to −1.38 eV/cell.
  Uses composition **Cd(n+1)Se(n)(CH₃COO)₂** — i.e. 1 acetate per surface Cd. This is the
  model we build.
- **Basal facets are {100}, Cd-terminated, ~80% of the surface.** Piveteau et al.,
  *Nano Lett.* 20, 3003 (2020), DOI 10.1021/acs.nanolett.9b04870 — DNP-enhanced ssNMR:
  *"a cadmium-terminated surface, on which every single cadmium atom is coordinating to a
  carboxylate ligand"*, and *"minimal surface disorder"* on the basal facets.
  Zhang…Peng, *JACS* 141, 15675 (2019); Christodoulou et al., *Nano Lett.* 18, 6248 (2018).
- **ML convention.** n ML = n Se planes + (n+1) Cd planes. "4 ML" (Dubertret) ≡ "4.5 ML"
  (Hens/Moreels), λ_em ≈ 512 nm, 5 Cd + 4 Se planes, **12.2 Å** nuclear-plane to
  nuclear-plane. Bertrand et al., *Chem. Commun.* 52, 11975 (2016).
- **Measured ligand coverage: 5.3 nm⁻²** (NPL, oleate/myristate/acetate) — Piveteau 2020,
  citing Singh et al. *JACS* 140, 13292 (2018). Ideal 1-per-Cd = 5.41 nm⁻². **The NPL basal
  plane really is essentially fully passivated** — unlike PbS QDs (3.0–3.9 nm⁻²) or CsPbBr₃
  (1.2–1.5 nm⁻²). Martinet et al., *Nanoscale* 13, 8639 (2021) use exactly 5.4 nm⁻².
  CdSe QD oleate ≈ 4.6 nm⁻²: Fritzinger, Hens et al., *JACS* 132, 10195 (2010).
- **Binding mode: bridging / "tilted-bridge", not chelating.** Zhang…Peng, *JACS* 141, 15675
  (2019), DOI 10.1021/jacs.9b07836 (NMR+IR+DFT on NPLs). Sowa, …, Rossky, *J. Chem. Phys.*
  (2024), arXiv:2403.18779 — ML-FF AIMD on PbS: the IR lineshape *"stems from a very wide
  range of 'tilted-bridge'-type geometries and does not indicate a coexistence of 'bridging'
  and 'chelating' binding modes as has been previously assumed."* They also show **oleate and
  butyrate adopt the same binding geometry**, which justifies short-chain surrogates.
  ⚠️ Several IR papers still assign chelating from Δν ≈ 90 cm⁻¹; the field is not unanimous.
- **Experimental ligands:** myristate (C14) + acetate (C2) from the canonical synthesis;
  oleate after washing. Simulation surrogates in the literature: acetate (Koster 2016),
  butyrate (Sowa 2024, validated against oleate), C16–C18 (Widmer-Cooper; Petersen 2022).
- **NPLs are strained.** Oleate-capped 4 ML NPLs show **+1.8% in-plane tensile** strain
  (a = 6.19 Å): Antanovich et al., *Nanoscale* 9, 18042 (2017), via Swift, Efros & Erwin,
  *Nat. Commun.* 15, 7745 (2024). Halide-terminated DFT gives in-plane *contraction*
  (Lebedev, *JPC C* 127, 9911 (2023)) — **strain is ligand-specific**; do not import one into
  the other. A lateral-strain sensitivity scan is the natural follow-up to T1.

## B. Alkyl chain packing — what sets the tilt

- **Area-mismatch law: cos θ = A_chain / A_site.** Love, Estroff, Kriebel, Nuzzo & Whitesides,
  *Chem. Rev.* 105, 1103 (2005): *"the spacing between sulfur groups … is on average 4.9 Å,
  whereas the van der Waals diameter of aliphatic chains is only about 4 Å, so the aliphatic
  chains … tilt from the normal to come into van der Waals contact."*
  - Au(111): A_site 21.6 Å² → 18.4/21.6 → **32°**; observed 30–35°. ✔
  - Ag(111): A_site 18.5–19 Å² → **13°**; observed 10–12°. ✔ ← closest analogue to our 18.7 Å²
- **Lattice-spacing scan (MD).** Vemparala, Karki, Kalia, Nakano & Vashishta,
  *J. Chem. Phys.* 121, 4323 (2004): *"the tilt angle increases rapidly from a nearly zero
  value at a = 4.7 Å to as high as 34° at a = 5.3 Å at 300 K."* → **tilting switches on around
  A_site ≈ 19–19.5 Å².** We sit at 18.7 Å² — right at the crossover.
- **Alkane chain cross-section.** Orthorhombic PE (Pnam, 2 chains/cell):
  - 293 K: a = 7.42, b = 4.95 Å → **18.34 Å²**
  - **4 K: a = 7.12, b = 4.85 Å → 17.27 Å²** ← the right reference for a 0 K relaxation
  - rotator RII (a thermal phase, not a 0 K ground state): 19.6–20 Å²
- **Square-lattice systems never sit at 1 chain/site.** Alkanethiol/Cu(100) saturates at
  5.1 nm⁻² (19.6 Å²/chain) in a c(2×6) superstructure (*JPC C* 2020); thiol/Au(100) at
  ≈18.9 Å² (*JPC C* 2015); oleate/PbS(100) at only 3.0–3.9 nm⁻² (*ACS Nano* 2025).
  CdSe NPLs at 5.3 nm⁻² are the exception — genuinely at the close-packing limit.
- **⭐ The square→hexagonal tail reorganisation is REAL and is the picture in the prompt.**
  Widmer-Cooper & Geissler, *ACS Nano* (2018), arXiv:1807.01407 — C18 on CdS(100), one ligand
  per surface Cd: below a sharp order–disorder transition (~360 K at full coverage) the chains
  tilt strongly and **their chain ENDS pack hexagonally even though the attachment sites form
  a rectangular lattice** — *"the two ends of a ligand molecule thus inhabit lattices with
  distinct symmetry."* At 100% coverage this is achieved by **every second row of ligands
  taking a gauche kink near the surface** (two-peak tilt distribution). Coverage dependence:
  T_order ≈ 345 K at 90%, 312 K at 75%, **no ordering at 50%**.
  ⚠️ Their substrate is a *rectangular* wurtzite m-plane at **3.6 nm⁻²** — much sparser than
  our square 5.34 nm⁻². **Nobody has done the ZB-CdSe(001) square lattice at full coverage.**
- **Herringbone on a square lattice is NOT frustrated** (the square lattice is bipartite → a
  c(2×2) checkerboard makes every NN bond a herringbone contact). But the *translational*
  lattice is: no tilt below ~55° can turn square into hexagonal, and 55° is impossible at this
  density. So square-anchored chains stay 4-fold *in the anchor plane* by construction.
- **Chain length:** ordered all-trans tilted films need n ≳ 9–12 at 300 K
  (Porter/Allara/Chidsey *JACS* 109, 3559 (1987); Ulman *Chem. Rev.* 96, 1533 (1996)).
  → **C12 is the sweet spot**; C8 is the floor for 0 K packing-motif questions.
- **Dispersion is the whole driving force.** With plain PBE *"the chemisorption energy does not
  change with the tilt angle of alkanethiol molecules"* (arXiv:1802.10298) — a dispersion-free
  functional gives a **flat PES in exactly the coordinate we are optimizing**.

## C. MACE — model choice and known failure modes

- **MACE-MH-1** (multi-head: OMat24 + OMol25 + OC20 + MATPES + MPtrj + SPICE + RGD1),
  arXiv:2510.25380. Heads available: `matpes_r2scan`, `mp_pbe_refit_add`, `spice_wB97M`,
  `oc20_usemppbe`, `omol`, `omat_pbe`. Benchmarks that matter here:
  - **X23** (dispersion-bound molecular crystals ≈ our ligand shell): mh-1-omat+D3 **15.82
    kJ/mol** — best PBE-class; mace-mp-0a+D3 17.42; mace-omat-1+D3 19.60.
  - **S24** (adsorbate-on-surface ≈ ligand-on-facet): mh-1-omat+D3 **0.095 eV** — best.
  - ~1.9× slower than mpa-0 medium. License: **ASL (academic, non-commercial)**.
- **MACE-MP is genuinely bad at organics.** GMTKN55 WTMAD: mace-mp-0a **45.04 kcal/mol** vs
  mace-mh-1 **11.23** (PBE-D3BJ baseline ≈ 10.6). Wiggle150 conformers: 25.90 vs 4.80.
  This is consistent with our own measurement (mpa-0 overbinds a decane pair 6×).
- **PES softening.** Deng et al., arXiv:2405.07105 / *npj Comput. Mater.*: MACE-MP-0 systematically
  under-predicts PES *curvature* → surface energies, defect and migration barriers, phonons.
  Not fixed by 0b3; partially mitigated by MPA-0/OMAT-0/MH-1. Relevant because an *anneal*
  deliberately explores exactly those high-energy configurations.
- **vdW gaps come out too long.** arXiv:2606.22234: MACE-OMAT-0 + D3 overestimates graphene
  interlayer spacing by **+0.74 Å (AB)**, h-BN by up to +1.05 Å; *"D3 proved insufficient."*
  → expect our interchain spacing to be somewhat too large and the shell somewhat too soft.
  This is the main reason to check the chain cross-section explicitly (we did: −0.6%).
- **No published validation of any MACE model on CdSe / any II-VI / ligand-capped II-VI.**
  Searched hard; none found. Treat as unvalidated territory.
- **Everyone who does this system fine-tunes.** DeePMD "QDFF" on ZB-CdSe QDs with carboxylate
  ligands: Zhang, Cao, Huang, Peng, Wang, *Nano Research* 17 (2024),
  DOI 10.1007/s12274-024-6983-9 — finds **bridging / tilted / chelating / "claw"** motifs and
  that alkyl chain length matters. *JPCL* (2023) DOI 10.1021/acs.jpclett.3c01618. Ligand-capped
  CsPbBr₃ NCs (arXiv:2603.16631, 2026) fine-tuned rather than using a FM zero-shot.
- **Practical settings** (mace-torch 0.3.16): `mace_mp(model="mh-1", head="omat_pbe",
  dispersion=True, damping="bj", dispersion_xc="pbe", dispersion_cutoff=…, enable_cueq=True)`.
  D3 → torch-dftd, default cutoff 40 Bohr = 21.17 Å. **`pbc=[True,True,False]`** — both MACE
  (matscipy) and torch-dftd honour per-axis pbc; without it the slab sees its own image
  through the vacuum via D3. Timestep 0.5 fs (C–H stretches, no bond constraints available).

## D. Cation exchange (the longer-term goal)

- **Salzmann, …, Vanmaekelbergh, *JPC C* 126, 1513 (2022)**, DOI 10.1021/acs.jpcc.1c09412 —
  from 4.5 ML oleate/acetate-capped CdSe NPLs, atomically-resolved HAADF-STEM shows Pb²⁺-for-Cd²⁺
  exchange **starts at the vertices and vertical side facets, not the basal planes**, because
  *"the top and bottom (001) Cd-terminated facets are fully protected by ligands."* The Se
  sublattice is preserved; ZB-CdSe → rock-salt PbSe, mismatch <1% (6.077 vs 6.128 Å).
  **→ The ligand shell is the reason the exchange is edge-selective. Any model of Cd→Pb
  exchange that omits the basal-plane carboxylates will get the reaction site wrong.**
- Galle, …, Eychmüller, *JPCL* 12, 5214 (2021) — simultaneous ligand + cation exchange
  (oleate → NH₄I, CdSe → PbSe); **stripping the carboxylate shell is what opens the surface to Pb²⁺**.
- *Chem. Mater.* 35, 9581 (2023), DOI 10.1021/acs.chemmater.3c01663 — NPL surface chemistry
  controls cation-exchange kinetics and thermodynamics.

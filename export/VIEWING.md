# How to view these results in OVITO and VESTA

Copy the whole `export/` folder to your laptop (124 MB):

```bash
rsync -avz <user>@<host>:/data/rbg/users/charlie/nrl/cdse-ligand/t1/export/ ./cdse-export/
```

**Which tool for what:**
- **OVITO** — trajectories/movies, colouring atoms by a computed property, and the
  square→triangular point clouds. This is where the result lives.
- **VESTA** — static, publication-quality stills of a single structure. VESTA cannot
  animate a trajectory, so use it for the "before" and "after" pictures only.

---

## 1. THE RESULT, in 30 seconds (OVITO)

Open **`lattice/lattice_BEFORE_square.xyz`** and **`lattice/lattice_AFTER_triangular.xyz`**.

Each is a tiny 128-point file:
- **Au** (gold) = the surface Cd anchors — the crystal. Square, and *fixed*.
- **C** = each ligand chain's position 8 Å above the surface — this is what moves.

Look straight **down the z axis** (in OVITO: the little axis tripod, or `View → Top`).
In BEFORE the chains sit on a perfect square lattice; in AFTER they've slid onto a
triangular one, while the gold anchors underneath have not moved at all. That is the whole
finding, in one picture.

---

## 2. THE MOVIE: chains relaxing (OVITO)

Open **`traj/relax_tilt25_100.xyz.gz`** (the ground-state run — starts tilted at 25° and
relaxes back to upright + triangular). OVITO reads `.gz` directly. Hit ▶.

Other useful ones:
- `traj/relax_straight.xyz.gz` — starts perfectly upright, the "symmetry-trapped" case
- `traj/relax_tilt34_110.xyz.gz` — the worst structure, stays tilted at 18°
- `traj/anneal.xyz.gz` — 400 K melt then quench, 161 frames (has `temperature_K` per frame)

### Make it look right
1. **Bonds.** OVITO shows no bonds by default. Add `Create bonds` with **pair-wise cutoffs**
   (not a single global one — a global cutoff big enough for Cd–Se will bond everything):

   | pair | cutoff (Å) |
   |---|---|
   | Cd–Se | 2.9 |
   | Cd–O  | 2.7 |
   | C–C   | 1.8 |
   | C–O   | 1.6 |
   | C–H   | 1.3 |

2. **Hide hydrogens** to see the chain packing: `Select type` → H → `Delete selected`.
3. **Radii**: Cd 1.5, Se 1.2, O 0.6, C 0.5, H 0.25 works well.

### Colour by a property (this is the good part)
Every frame carries these per-atom columns:

| property | meaning |
|---|---|
| `chain_tilt` | tilt of **that atom's chain** from the surface normal, in degrees, **recomputed every frame**. Add a `Color coding` modifier on this and scrub the timeline — you literally watch the tilt relax from 22.7° → 4.4°. |
| `group` | 0 = frozen inorganic, 1 = free inorganic, 2 = frozen bottom acetate, **3 = the live C12 ligands** |
| `frozen` | 1 = held fixed during the run (the bottom face) |
| `ligand_id` / `mol_id` | 0–63, which of the 64 ligands each atom belongs to. Colour by this to see individual chains. |
| `chain_z` | height above the top Cd plane (Å) |

Per-frame attributes: `energy`, `step`, and `temperature_K` (anneal only). OVITO's
**Data inspector → Attributes** will plot energy vs frame.

**To see only the live ligands**: `Expression selection` with `group != 3` → `Delete selected`.

---

## 3. STEP THROUGH ALL 12 CONDITIONS (OVITO)

**`ovito/all_conditions.xyz`** — the 12 relaxed structures as 12 frames, **ranked best →
worst**. Frame 0 is the ground state, frame 11 the worst. Each frame's attributes carry
`ic` (the initial-condition name) and `dE_meV_per_ligand`.

Scrub the timeline and watch the chains go from triangular-and-upright (frame 0) to
tilted-and-square (frame 11) as the energy rises.

---

## 4. STATIC PICTURES (VESTA)

`vesta/` holds each key structure as **`.cif`** and **`.vasp`** (POSCAR) — VESTA opens both:

| file | what it is |
|---|---|
| `01_initial_as_built` | chains straight out of the square lattice — the "before" |
| `02_ground_state_BEST` | **the answer**: upright, all-trans, triangular chain lattice |
| `03_upright_start_relaxed` | the symmetry-trapped upright start, +50 meV/ligand |
| `04_tilted_worst` | stayed tilted at 18°, +110 meV/ligand |
| `05_after_400K_anneal` | melt + quench reproduces the ground state independently |

In VESTA, `Objects → Boundary` → set ranges to `-0.1 to 1.1` in x and y to show a couple of
periodic images — the triangular chain lattice is much clearer that way.

⚠️ **VESTA and the vacuum**: the cell is ~34.6 × 34.6 × 73 Å with the slab in the middle and
vacuum above/below. That is intentional (the ligands need room, and the run used
`pbc = [True, True, False]`). Don't be alarmed by the tall box.

⚠️ **The `.cif` is P1** (no symmetry). That is correct — the relaxed ligand shell genuinely
has no crystallographic symmetry left.

---

## 5. What you're looking for (so the pictures are checkable)

| quantity | initial | ground state |
|---|---|---|
| chain lattice ψ₆ (triangular order) | 0.07 | **0.92** |
| chain lattice ψ₄ (square order) | 1.00 | **0.49** |
| **Cd anchor** lattice ψ₄ | 0.95 | **0.95** (unchanged) |
| chain tilt | 0.8° | **4.6°** |
| gauche defects | 0 % | **0 %** |

Reference values on ideal lattices: perfect square → ψ₄ = 1.00, ψ₆ = 0.005;
perfect triangular → ψ₄ = 0.27, ψ₆ = 1.00.

The numbers behind every structure are in `runs/relax/analysis.txt` and
`../notes/RESULTS.md`.

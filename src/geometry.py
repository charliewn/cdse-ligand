"""
Build a zinc-blende CdSe (001) nanoplatelet slab passivated with alkyl-carboxylate
ligands, in the "surface-adapted" cell (rotated 45 deg about z from the cubic cell).

Crystallography
---------------
Zinc blende CdSe: FCC, cubic constant a0 (~6.08 A exp).
Cd at fcc sites, Se at fcc + (1/4,1/4,1/4)a0.

We use the primitive surface cell of the (001) face:
    a1 = (a0/2)[1, 1, 0]      a2 = (a0/2)[-1, 1, 0]
which in the rotated frame (e1,e2,e3) is a SQUARE lattice of side

    s = a0 / sqrt(2)  ~= 4.30 A                      <-- the "square lattice" of surface Cd

with exactly ONE atom per layer per cell. Layers stack along z with spacing a0/4
(~1.52 A), alternating Cd / Se, and the in-plane offset of layer k (in fractional
units of the surface cell) cycles with period 4:

    k % 4 : 0 -> (0.0, 0.0)   1 -> (0.5, 0.0)   2 -> (0.5, 0.5)   3 -> (0.0, 0.5)

Layer k is Cd for even k, Se for odd k.  An "n ML" nanoplatelet has n Se layers and
n+1 Cd layers -> 2n+1 layers, thickness n*a0/2 (4 ML -> 12.2 A ~ 1.2 nm, as measured).

Charge balance
--------------
Per surface column: (n+1) Cd(2+) and n Se(2-)  ->  net +2  ->  needs 2 X-type anions
per column, i.e. exactly ONE carboxylate per surface Cd on each of the two faces.
Each surface Cd keeps 2 bonds to the Se layer beneath and has 2 dangling bonds, which
one chelating (bidentate) carboxylate saturates. Cd is then 4-coordinate (2 Se + 2 O).
So: 1 ligand / surface Cd, areal density 1/s^2 = 5.4 nm^-2, and Cd is never
over/under-coordinated. This is self-consistent and matches measured coverages.

Dangling-bond plane
-------------------
The two bonds from a Cd layer to the adjacent Se layer lie in the plane spanned by z
and whichever in-plane axis the layer offset changes along. For the TOP Cd layer the
Se beneath is offset along e2, so the two DOWN bonds lie in the (e2,z) plane and the
two DANGLING bonds lie in the (e1,z) plane, at +-54.74 deg from the surface normal.
For the BOTTOM Cd layer the roles of e1/e2 swap (a real feature of zinc blende: the
two faces are rotated 90 deg w.r.t. each other). The builder derives this, it is not
hard-coded.

Ligand
------
Alkyl carboxylate C_nH_(2n-1)O2^- (n = total C incl. the carboxyl C):
  n=2  acetate  CH3COO-      7 atoms   (used as a cheap, charge-correct passivant
                                        for the frozen bottom face)
  n=10 decanoate CH3(CH2)8COO-  31 atoms  (the "alkane ligand" on the live top face)

Built with ideal internal coordinates (all-trans), chelating the surface Cd with both
Cd-O = 2.35 A. `chain_tilt_deg` rigidly rotates the whole ligand about its anchoring Cd
(which preserves both Cd-O bond lengths exactly) so that the chain axis makes the
requested angle with the surface normal:
    chain_tilt_deg = 0   -> chain sticks STRAIGHT OUT along the surface normal
                            (the initial condition we want to watch relax)
    chain_tilt_deg = 34  -> the angle the sp2 carboxyl head prefers with a symmetric
                            chelate; a less biased starting guess.

Why 34 deg is special (important, and not obvious)
--------------------------------------------------
In an all-trans chain every C-C bond makes (180 - 112)/2 = 34 deg with the chain AXIS.
The carboxyl C is sp2, so the C1->C2 bond necessarily points along the bisector of the
O-C-O group, i.e. along the head's own symmetry axis. Therefore:

    a chain can only stand exactly NORMAL to the surface if its carboxylate head is
    itself tilted by 34 deg.

So the ~34 deg chain tilt is already baked into the anchor chemistry -- it is NOT purely
a van der Waals packing effect. Running with and without D3 dispersion separates the two
contributions (see notes/PLAN.md).

A consequence: with chain_tilt_deg=0 the head must swing over by 34 deg. If it swings
along a <100> lattice direction the trailing O lands 2.47 A from the NEXT Cd (4.30 A
away) and makes it 5-coordinate. Swinging it along the <110> diagonal instead (the next
Cd that way is 6.08 A off) keeps every Cd cleanly 4-coordinate -- hence
head_azimuth_deg=45 by default.

Why there is no c(2x2) "herringbone" seed option
------------------------------------------------
Tempting, but geometrically impossible at the head. Standing a chain vertical means
rotating the WHOLE ligand by 34 deg about its anchoring Cd, and that lever arm slides the
chain ~1.5 A sideways from its Cd. Giving neighbouring sites azimuths 90 deg apart
therefore pushes their chains 1.5 A toward each other from BOTH sides, leaving ~2.2 A
between chains that should be 4.33 A apart -- a hard clash (verified: min pair distance
0.18 A). The backbone-plane "setting angle" is NOT an independent knob at the head; it is
coupled to the head swing and to the C1-C2 torsion.

So herringbone/setting-angle order is treated as an OUTPUT to be measured (see
src/analyze.py), not an input to be seeded. The rattle + anneal has to find it.
"""

from __future__ import annotations

import numpy as np
from ase import Atoms

# ---------------------------------------------------------------- ideal geometry
A0_EXP = 6.077  # A, experimental zinc-blende CdSe cubic lattice constant

D_CD_O = 2.35  # A   Cd-O
D_C_O = 1.27  # A   carboxylate C-O (both equal, delocalised)
D_OO = 2.24  # A   carboxylate O...O bite
D_CC = 1.53  # A   C-C
D_CH = 1.09  # A   C-H
ANG_CCC = 112.0  # deg  C-C-C
ANG_HCH = 107.0  # deg  H-C-H

# in an all-trans chain each C-C bond makes ANG_CCC/2 complement with the chain axis:
_HALF = np.deg2rad(180.0 - ANG_CCC) / 2.0  # = 34 deg
CHAIN_ANCHOR_TILT_DEG = np.rad2deg(_HALF)  # 34.0: tilt of an all-trans chain whose
#                                            first C-C bond lies along the chelate axis


def _unit(v):
    return np.asarray(v, float) / np.linalg.norm(v)


def _rot(axis, angle_rad):
    """Rodrigues rotation matrix."""
    k = _unit(axis)
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(angle_rad) * K + (1 - np.cos(angle_rad)) * (K @ K)


# ---------------------------------------------------------------- the ligand
def build_carboxylate(n_carbon: int, chain_tilt_deg: float = 0.0, azimuth_deg: float = 0.0):
    """Alkyl carboxylate chelating a Cd at the origin, outward normal = +z.

    Returns (symbols, positions) with positions relative to the anchoring Cd.
    The local frame is u = +x (the dangling-bond plane), v = +y, w = +z (outward).

    Geometry is built with the ideal chelate: the two O sit symmetrically about the
    w axis at Cd-O = 2.35 A, the sp2 carboxyl C sits on the w axis, and the all-trans
    alkyl chain grows from it.  The whole ligand is then rotated rigidly about the Cd
    so the chain axis makes `chain_tilt_deg` with w, and about w by `azimuth_deg`.
    """
    if n_carbon < 2:
        raise ValueError("need at least 2 carbons (acetate)")

    u = np.array([1.0, 0.0, 0.0])
    w = np.array([0.0, 0.0, 1.0])

    # --- chelating carboxylate head, symmetric about w ---
    half_bite = D_OO / 2.0
    o_h = np.sqrt(D_CD_O**2 - half_bite**2)  # height of the O's above Cd
    o1 = +half_bite * u + o_h * w
    o2 = -half_bite * u + o_h * w
    # sp2 carboxyl C: apex of the isoceles O-C-O triangle, on the w axis
    c_h = o_h + np.sqrt(D_C_O**2 - half_bite**2)
    c1 = c_h * w  # C-O = 1.27, O-C-O = 124 deg by construction

    # --- all-trans alkyl chain ---
    # C1->C2 lies along the chelate bisector (+w): that is what sp2 geometry demands.
    # Subsequent C-C bonds then alternate between +0 deg and +68 deg from w, so the
    # chain AXIS comes out at 34 deg from w. We fix that by the rigid rotation below.
    b_lo = w
    b_hi = _rot([0, 1, 0], np.deg2rad(180.0 - ANG_CCC)) @ w  # 68 deg from w, toward +u

    carbons = [c1]
    for i in range(1, n_carbon):
        d = b_lo if (i % 2 == 1) else b_hi
        carbons.append(carbons[-1] + D_CC * d)
    carbons = np.array(carbons)

    # --- hydrogens ---
    symbols = ["O", "O", "C"] + ["C"] * (n_carbon - 1)
    pos = [o1, o2] + list(carbons)

    for i in range(1, n_carbon):  # C2 .. Cn  (C1 is the carboxyl C, no H)
        ci = carbons[i]
        prev = _unit(carbons[i - 1] - ci)
        if i < n_carbon - 1:  # CH2
            nxt = _unit(carbons[i + 1] - ci)
            s = _unit(prev + nxt)  # bisector, into the C-C-C "V"
            nrm = _unit(np.cross(prev, nxt))  # normal to the C-C-C plane
            a = np.deg2rad(ANG_HCH) / 2.0
            for sgn in (+1, -1):
                symbols.append("H")
                pos.append(ci + D_CH * (-s * np.cos(a) + sgn * nrm * np.sin(a)))
        else:  # terminal CH3
            a = _unit(-prev)  # chain continuation direction
            p = _unit(np.cross(a, [0, 1, 0]) if abs(a[1]) < 0.9 else np.cross(a, [1, 0, 0]))
            q = np.cross(a, p)
            theta = np.deg2rad(180.0 - 109.47)  # H-C-C = 109.47 -> H dir vs a
            for phi in (60.0, 180.0, 300.0):  # staggered w.r.t. the previous CH2
                phi = np.deg2rad(phi)
                d = np.cos(theta) * a + np.sin(theta) * (np.cos(phi) * p + np.sin(phi) * q)
                symbols.append("H")
                pos.append(ci + D_CH * _unit(d))

    pos = np.array(pos)

    # --- rigid re-orientation about the Cd (preserves both Cd-O bonds exactly) ---
    tilt = np.deg2rad(chain_tilt_deg - CHAIN_ANCHOR_TILT_DEG)
    pos = pos @ _rot([0, 1, 0], tilt).T
    if azimuth_deg:
        pos = pos @ _rot(w, np.deg2rad(azimuth_deg)).T

    return symbols, pos


# ---------------------------------------------------------------- the slab
_OFFSETS = [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)]  # in-plane offset of layer k%4


def build_npl(
    n_ml: int = 4,
    nx: int = 8,
    ny: int = 8,
    a0: float = A0_EXP,
    n_carbon_top: int = 10,
    n_carbon_bot: int = 2,
    chain_tilt_deg: float = 0.0,
    head_azimuth_deg: float = 45.0,
    azimuth_jitter_deg: float = 0.0,
    vacuum: float = 30.0,
    n_frozen_layers: int = 3,
    rng_seed: int = 0,
):
    """Ligated CdSe nanoplatelet slab, periodic in x/y, vacuum + frozen bottom in z.

    n_ml              number of Se layers ("4 ML" NPL -> n_ml=4, 9 atomic layers)
    nx, ny            lateral repeats of the 4.30 A square surface cell
    n_carbon_top      alkyl carboxylate on the LIVE top face (10 = decanoate)
    n_carbon_bot      alkyl carboxylate on the FROZEN bottom face (2 = acetate)
    chain_tilt_deg    initial tilt of the top chains from the surface normal (0 = straight out)
    head_azimuth_deg  azimuth the carboxylate head swings toward; 45 = the <110> diagonal,
                      which keeps every Cd 4-coordinate (see module docstring)
    azimuth_jitter_deg  random azimuthal spread of the top chains (0 = perfectly ordered start)
    n_frozen_layers   number of inorganic layers frozen from the bottom (plus all bottom ligands)

    Returns an ase.Atoms with `atoms.arrays['group']` tagging each atom as
    0 = frozen inorganic, 1 = free inorganic, 2 = frozen bottom ligand, 3 = free top ligand.
    """
    rng = np.random.default_rng(rng_seed)
    s = a0 / np.sqrt(2.0)  # 4.297 A square surface lattice
    dz = a0 / 4.0  # 1.519 A interlayer spacing
    n_layers = 2 * n_ml + 1

    symbols, positions, group = [], [], []

    # ---- inorganic layers ----
    for k in range(n_layers):
        elem = "Cd" if k % 2 == 0 else "Se"
        ox, oy = _OFFSETS[k % 4]
        for ix in range(nx):
            for iy in range(ny):
                symbols.append(elem)
                positions.append([(ix + ox) * s, (iy + oy) * s, k * dz])
                group.append(0 if k < n_frozen_layers else 1)

    # ---- which in-plane axis do the dangling bonds of a Cd layer lie along? ----
    def dangling_axis(k_cd, k_se):
        """Unit in-plane vector spanning the plane of the DANGLING bonds of Cd layer k_cd,
        given that its bonds to the interior go to Se layer k_se."""
        d = np.array(_OFFSETS[k_se % 4]) - np.array(_OFFSETS[k_cd % 4])
        d = np.abs((d + 0.5) % 1.0 - 0.5)  # -> (0.5, 0) or (0, 0.5)
        # bonds to the interior lie along the axis where the offset changes;
        # the dangling bonds lie along the OTHER axis.
        return np.array([0.0, 1.0, 0.0]) if d[0] > d[1] else np.array([1.0, 0.0, 0.0])

    k_top = n_layers - 1  # top Cd layer
    u_top = dangling_axis(k_top, k_top - 1)
    u_bot = dangling_axis(0, 1)

    # ---- ligands ----
    def attach(k_cd, u_axis, outward, n_carbon, tilt, az0, jitter, grp):
        ox, oy = _OFFSETS[k_cd % 4]
        # frame: u = dangling-bond in-plane axis, w = outward normal
        w = np.array([0.0, 0.0, float(outward)])
        u = np.asarray(u_axis, float)
        v = np.cross(w, u)
        R = np.stack([u, v, w], axis=1)  # local (u,v,w) -> global (x,y,z)
        for ix in range(nx):
            for iy in range(ny):
                az = az0 + (rng.uniform(-jitter, jitter) if jitter else 0.0)
                sym, p = build_carboxylate(n_carbon, chain_tilt_deg=tilt, azimuth_deg=az)
                cd = np.array([(ix + ox) * s, (iy + oy) * s, k_cd * dz])
                for sy, pp in zip(sym, p):
                    symbols.append(sy)
                    positions.append(cd + R @ pp)
                    group.append(grp)

    attach(k_top, u_top, +1, n_carbon_top, chain_tilt_deg, head_azimuth_deg,
           azimuth_jitter_deg, 3)
    # bottom face: symmetric chelate (no head swing needed), frozen -> keep it ideal
    attach(0, u_bot, -1, n_carbon_bot, CHAIN_ANCHOR_TILT_DEG, 0.0, 0.0, 2)

    positions = np.array(positions)

    # ---- cell: periodic in x,y; vacuum in z ----
    zmin, zmax = positions[:, 2].min(), positions[:, 2].max()
    height = (zmax - zmin) + vacuum
    positions[:, 2] -= zmin - vacuum / 2.0

    atoms = Atoms(
        symbols=symbols,
        positions=positions,
        cell=[[nx * s, 0, 0], [0, ny * s, 0], [0, 0, height]],
        pbc=True,
    )
    atoms.new_array("group", np.array(group, dtype=int))

    # Fail fast: a clash here becomes an exploding force on the GPU 20 minutes later.
    from ase.neighborlist import neighbor_list
    dmin = neighbor_list("d", atoms, cutoff=1.4)
    if len(dmin) and dmin.min() < 0.95:
        raise ValueError(f"steric clash in the built structure: min pair distance "
                         f"{dmin.min():.2f} A. Refusing to hand this to the calculator.")
    atoms.info.update(
        dict(a0=a0, s=s, n_ml=n_ml, nx=nx, ny=ny, n_carbon_top=n_carbon_top,
             n_carbon_bot=n_carbon_bot, chain_tilt_deg=chain_tilt_deg,
             head_azimuth_deg=head_azimuth_deg,
             azimuth_jitter_deg=azimuth_jitter_deg, rng_seed=rng_seed,
             n_frozen_layers=n_frozen_layers, vacuum=vacuum)
    )
    return atoms


def frozen_mask(atoms):
    """True for atoms that must be held fixed (frozen inorganic + bottom ligands)."""
    g = atoms.arrays["group"]
    return (g == 0) | (g == 2)


def apply_constraints(atoms):
    from ase.constraints import FixAtoms

    atoms.set_constraint(FixAtoms(mask=frozen_mask(atoms)))
    return atoms

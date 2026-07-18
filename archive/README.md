# archive/ — superseded code, kept for reference

- **permeate_us.py, wham.py** — the umbrella-sampling + WHAM approach to the permeability
  PMF. Superseded by constrained-MD mean-force integration (`src/permeate_mf.py` +
  `src/integrate_mf.py`) after a test showed the Pb is strongly caged by the chains
  (z-fluctuation ~0.1 A << window spacing), which breaks WHAM overlap. See
  notes/PERMEABILITY.md for the reasoning. Not imported by any live code.

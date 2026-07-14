# Which MACE model can do BOTH halves of this system?

| model | CdSe a0 (A) | err | A_chain (A^2) | err | implied tilt | decane pair (meV) |
|---|---|---|---|---|---|---|
| **experiment / ref** | **6.077** | - | **18.34** | - | - | **~ -200** |
| MACE-MP mpa-0  +D3 | 6.141 | +1.1% | 21.82 | +19.0% | 0 (compressed) | -1889 |
| MACE-MP omat-0 +D3 | 6.129 | +0.9% | 17.27 | -5.9% | 23 deg | -1564 |
| MACE-MP 0b3    +D3 | 6.120 | +0.7% | 17.29 | -5.7% | 23 deg | -749 |
| MACE-MH-1      +D3 | - | - | broke | - | - | - |
| MACE-MH-1      noD3 | - | - | broke | - | - | - |
| MACE-OFF23 med (ref) | - | - | 16.54 | -9.8% | 26 deg | -299 |

`implied tilt` = arccos(A_chain / A_site) with A_site = a0^2/2 from the SAME model, i.e. the tilt that model's own physics implies for a full-coverage ligand shell.


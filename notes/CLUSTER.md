# Mirroring to a SLURM cluster and reproducing the result

## What to transfer

The whole `t1/` directory is self-contained **except** for two things you should decide about:

```
t1/
  env/        4.5 GB   conda env  -- DO NOT rsync this, rebuild it (see below)
  models/      59 MB   the MACE-MH-1 checkpoint  -- DO transfer (see "Why" below)
  runs/       2.6 GB   raw outputs incl. 12 x .traj  -- optional, only if you want the old data
  export/     124 MB   the OVITO/VESTA bundle
  src/ notes/ run.sh run.slurm requirements.txt   -- small, transfer all
```

**Recommended rsync** (skips the 4.5 GB env and the 2.5 GB of raw trajectories):

```bash
rsync -avz --progress \
  --exclude 'env/' --exclude 'runs/relax/*.traj' --exclude '__pycache__' \
  /data/rbg/users/charlie/nrl/cdse-ligand/t1/ \
  <user>@<cluster>:/path/to/cdse-ligand/t1/
```

That moves ~250 MB. Add `--exclude 'runs/'` if you want to reproduce completely from scratch
(then it is ~70 MB).

**Why transfer `models/` rather than let MACE download it:** `mace_mp(model="mh-1")` resolves
a *name* to whatever checkpoint is currently published under that tag. Shipping the exact
59 MB file we ran with removes both the network dependency (many compute nodes have no
outbound access) and the risk of silently reproducing against a different revision.
`src/calc.py` automatically prefers `models/mace-mh-1.model` when it exists.

## Rebuilding the environment on the cluster

Do **not** rsync `env/` — conda envs contain absolute paths and compiled CUDA extensions and
will not relocate cleanly.

```bash
cd /path/to/cdse-ligand/t1
module load cuda/12.4          # or whatever your cluster calls it
conda create -p ./env python=3.11 -y
conda activate ./env
pip install torch==2.6.0 --index-url https://download.pytorch.org/whl/cu124
pip install -r requirements.txt
```

### ⚠️ The one pin that will bite you
```
cuequivariance*==0.6.0        # NOT the latest
```
cuequivariance 0.10 calls `torch.fx._symbolic_trace.is_fx_symbolic_tracing`, which only
exists in **torch ≥ 2.7**. With torch 2.6 it crashes at the first force call. If you upgrade
torch on the cluster, you may upgrade cuequivariance to match — but keep them consistent.

cuEq is **not optional**: without it this system needs **26.9 GiB and 2.9 s/force-call**
instead of 8 GiB and 0.74 s. It is what makes the run fit and finish.

If the cluster's CUDA is 12.6/12.8 rather than 12.4, use the matching torch wheel index
(`cu126` / `cu128`) — the cu124 build also works on newer drivers via minor-version
compatibility, but matching is safer.

### Verify before you queue anything
```bash
./env/bin/python src/check_geometry.py      # 45 assertions, no GPU needed, ~5 s
./env/bin/python src/model_matrix.py        # ~20 min, 1 GPU -- see below
```

`model_matrix.py` is the important one. It re-derives the model choice from scratch on the
new machine. **You should get:**

| | expected |
|---|---|
| CdSe a₀ (mh-1 + D3) | **6.118 Å** (+0.7% vs exp 6.077) |
| polyethylene chain area | **17.16 Å²** (0 K ref 17.27) |
| decane pair binding | **−293 meV** |

If those three numbers reproduce, the potential is set up identically and everything
downstream should follow.

## Running

```bash
sbatch run.slurm            # full pipeline (~11 h, 1 GPU)
sbatch run.slurm relax      # just the 0 K search (~4.5 h)
sbatch run.slurm anneal     # just the anneal (needs runs/relax/)
```

Edit the `--partition` / `--constraint` lines at the top of `run.slurm` — every cluster
names these differently, and that is the one thing I could not fill in for you.

**To use many GPUs**: the 12 relaxations are completely independent. `run.slurm` has a
commented job-array version at the bottom that runs them one-per-GPU and finishes the 0 K
search in **~25 min instead of 4.5 h**. `relax.py` is resumable (it skips any IC that already
has a `.json`), so a partially-failed array can simply be resubmitted.

**Do not ask for more than one GPU per task.** MACE cannot split a single system across GPUs
in the ASE path, and at 3392 atoms multi-GPU is a loss anyway.

## What "reproduced" should look like

Bitwise-identical energies are **not** expected — GPU reductions are non-deterministic in
their ordering, and cuEq kernels differ between CUDA versions. What should reproduce:

| quantity | this run | tolerance |
|---|---|---|
| ground-state energy | −138.9877 eV/ligand | ~1 meV/ligand |
| ground-state tilt | 4.6° ± 1.0 | a degree or two |
| ψ₆ (triangular order) | 0.92 | ±0.03 |
| ψ₄ (square order) | 0.49 | ±0.05 |
| gauche fraction | 0.0 % | should stay ~0 |
| corr(E, ψ₆) over the 12 starts | −0.67 | sign and rough magnitude |
| corr(E, tilt) over the 12 starts | +0.73 | sign and rough magnitude |

**The ranking of the 12 starts may reorder slightly** among the close ones (several sit
within 10–20 meV/ligand of each other). What must survive is the *physics*: the winner is
upright + triangular, the tilted structures are higher in energy, and the anneal does not
beat the 0 K search.

The one start that did not converge here (`tilt20_110r`, fmax 0.055 at the 1500-step cap)
may or may not converge there. It is high in energy either way and does not affect the
conclusion — but do not quietly include it in a ranking without flagging it.

## Resource requirements (measured on A100-40GB)

| | force call | peak GPU memory |
|---|---|---|
| float64 (relaxation) | ~1.0 s | 15.7 GiB |
| float32 (MD) | ~0.74 s | 8.0 GiB |

- **A 40 GB card is enough** for the 8×8 system (3392 atoms) with cuEq on.
- On a **24 GB card** (e.g. A5000/3090), drop to `NX=6` in `run.slurm` (1908 atoms).
- On **80 GB** (A100-80/H100) you could go to `NX=10` (5300 atoms) or run float64 MD.
- CPU: 8 cores is plenty. The neighbour-list build is on CPU and is a real fraction of each
  step, so don't starve it with `--cpus-per-task=1`.

# Running this on the SLURM cluster — step by step

Written assuming you have not used SLURM before. Follow the steps in order; each one is
cheap and tells you whether the next one will work.

## The 60-second mental model

You never run anything directly on a cluster. You **submit a request** and SLURM runs it
for you when resources free up.

| you type | it means |
|---|---|
| `sbatch job.slurm` | put this job in the queue; returns a job ID immediately |
| `squeue -u $USER` | show *my* jobs (`PD` = pending/waiting, `R` = running) |
| `scancel <jobid>` | kill my job |
| `sinfo -p gpu` | what the GPU partition looks like right now |
| `tail -f logs/xxx-<jobid>.out` | watch my job's output as it runs |

The machine you SSH into is the **login node**. It is shared by everyone and has no GPU —
never run the simulation there. It is fine for editing files, `rsync`, and `pip install`.

## ⚠️ Being a good citizen on this cluster

Your `sinfo` shows **only 3 GPU nodes** (`compute-10-0`, `compute-11-0`, `compute-11-1`) and
**all 3 are already busy**. GPUs are the scarce resource here. So:

- **Ask for exactly 1 GPU.** MACE cannot split one system across GPUs anyway, so a second
  one would sit idle while blocking a teammate.
- **Do NOT use the job-array trick** I mentioned earlier (12 GPUs at once). It would finish
  in 25 minutes and monopolise every GPU on the cluster. Not worth it.
- **Always set `--time`.** The partition says `infinite`, which is a trap: a job with no
  time limit can't be *backfilled* into a gap, so it waits longer AND blocks others. Our
  scripts set honest limits.
- **Run the probe first** so a mistake costs 20 minutes of GPU time, not 8 hours.

---

## Step 0 — Recon (login node, instant, no compute)

```bash
sinfo -p gpu -N -o "%N | gres=%G | cpus=%c | mem=%m | state=%t"
scontrol show node compute-10-0 | grep -E "Gres|CfgTRES|RealMemory|CPUTot"
squeue -p gpu -o "%.8i %.9P %.12u %.8T %.10M %.10l %R"
scontrol show partition gpu | tr ' ' '\n' | grep -E "MaxTime|QoS|AllowAccounts"
sacctmgr -n show assoc user=$USER format=Account,Partition,QOS
module avail cuda
```

The `gres=` field is the one that matters — it tells you what to put in `GRES=` below
(e.g. `gpu:a100:2` means you write `GRES=gpu:a100:1` to ask for one of them).

## Step 1 — Get the files across

From the **MIT box** (or your laptop, adjusting the paths):

```bash
rsync -avz --progress \
  --exclude 'env/' --exclude 'runs/' --exclude '__pycache__' --exclude 'export/' \
  /data/rbg/users/charlie/nrl/cdse-ligand/t1/ \
  <user>@<cluster>:~/cdse-ligand/t1/
```

That is ~70 MB (code + notes + the 59 MB MACE model). We exclude:
- **`env/`** — 4.5 GB, and conda envs contain absolute paths + compiled CUDA extensions.
  They do not survive being copied. We rebuild it in step 2.
- **`runs/`, `export/`** — the *old* results. Leave them behind; the point is to regenerate
  them. (If you want them for comparison, copy them to a different folder.)

We **do** ship `models/mace-mh-1.model`. That is deliberate: `mace_mp(model="mh-1")` resolves
a *name* to whatever checkpoint is currently published under that tag, and many compute nodes
have no outbound network anyway. Shipping the exact file makes the reproduction airtight.

### If your `$HOME` has a quota
The env is ~4.5 GB. Check with `quota -s` or `df -h ~`. If home is small, put the whole
project on scratch/work instead (e.g. `/scratch/$USER/cdse-ligand`) and rsync there.

## Step 2 — Build the environment (login node, ~10 min)

```bash
cd ~/cdse-ligand/t1
module load python/conda          # whatever your cluster calls it
./slurm/install.sh                # or: ./slurm/install.sh cu126  if the cluster has newer CUDA
```

**⚠️ If `module load python/conda` sets `PYTHONPATH`** (check with `echo $PYTHONPATH`): it points
at the shared admin conda, and an un-isolated env will try to uninstall read-only admin
packages and fail. `install.sh` unsets it internally, but confirm your env is clean after:
```bash
./env/bin/python -c "import sys; print([p for p in sys.path if 'Software' in p or '/extra/' in p])"
# must print []   -- if not, add `unset PYTHONPATH` to ~/.bashrc AFTER the module load
```

**Delete the `charlie-mace` env you already made** — it is Python 3.10, and our pinned
`numpy==2.4.6` requires ≥3.11 and will refuse to install:
```bash
conda env remove -n charlie-mace
```
`install.sh` builds the env at `t1/env/` (beside the code, not in your conda home) so it
travels with the project and cannot collide with your other work.

It ends by asserting `cuequivariance` is 0.6.x. **Do not "helpfully" upgrade it** — 0.10
calls a torch API that only exists in torch ≥ 2.7 and crashes on the first force call. And
we cannot drop cuEq: without it this system needs **27 GiB and 2.9 s/step** instead of
**8 GiB and 0.74 s**.

`cuda_available=False` on the login node is **expected and fine** — login nodes have no GPU.

## Step 3 — Tell the scripts about your cluster

Edit **`slurm/cluster.env`** (one file, every job reads it):

```bash
PARTITION=gpu          # from sinfo
GRES=gpu:1             # <-- the line most likely to be wrong; use the recon's gres= name
ACCOUNT=               # leave empty unless sacctmgr showed one
CPUS=8
MEM=32G
NX=8                   # the probe in step 4 will confirm this fits
```

## Step 4 — Probe: 20 minutes that saves you 8 hours

```bash
./slurm/submit.sh 00_probe
squeue -u $USER                       # PD = waiting, R = running
tail -f logs/probe-<jobid>.out        # ctrl-C to stop watching; the job keeps going
```

This checks the environment, prints **which GPU you actually got and how much memory it
has**, re-derives the CdSe lattice constant, confirms D3 is switched on, times a force call
**on that GPU**, and tells you the largest `NX` that fits and how long the real run will
take *there*.

**Read its recommendation and update `NX` in `cluster.env` if it says to.** The reference run
used NX=8 (3392 atoms, ~16 GiB). If the cluster's GPUs are smaller than 40 GB, it will tell
you to use NX=6.

Expected, if all is well:
```
CdSe a0        = 6.118 A   (reference: 6.118)   OK
D3 contribution = ... meV   OK (D3 is ON)
VERDICT: READY
```

## Step 5 — Validate the potential (~30–60 min, optional but recommended)

```bash
./slurm/submit.sh 01_validate
```

Re-derives the whole model choice from scratch on the new machine. You want:

| | expected |
|---|---|
| CdSe a₀ (mh-1 + D3) | **6.118 Å** |
| polyethylene chain area | **17.16 Å²** |
| decane pair binding | **−293 meV** |

If those three reproduce, the potential is set up identically and everything downstream
follows. (It also re-measures the models we rejected — that is why it takes a while.)

## Step 6 — The real run

```bash
./slurm/submit.sh 02_relax        # 12-start 0 K search, ~4.5 h on an A100
# when that finishes:
./slurm/submit.sh 03_anneal       # 400 K melt+quench check, ~6.5 h; also runs the export
```

`02_relax` is **resumable**: it skips any start that already has a `.json`. So if it hits
the time limit, just `./slurm/submit.sh 02_relax` again and it continues where it stopped.
Nothing is lost and nothing is recomputed.

## Step 7 — Check you reproduced it

```bash
cat runs/relax/analysis.txt
./env/bin/python - <<'PY'
import json; r=json.load(open('runs/relax/summary.json'))
r.sort(key=lambda x: x['E_final'])
print("winner:", r[0]['ic'], round(r[0]['E_per_ligand'],4), "eV/ligand")
PY
```

**What must reproduce** (see `../notes/CLUSTER.md` for the full tolerance table):

| | reference | tolerance |
|---|---|---|
| ground-state energy | −138.9877 eV/ligand | ~1 meV/ligand |
| ground-state tilt | 4.6° | a degree or two |
| ψ₆ (triangular order) | 0.92 | ±0.03 |
| corr(E, ψ₆) over 12 starts | −0.67 | sign + rough size |

**Bitwise-identical numbers are NOT expected** — GPU reductions are non-deterministic in
their ordering. And **the middle of the ranking may reorder** (several starts sit within
10–20 meV/ligand). What must survive is the physics: the winner is upright + triangular,
tilted structures are higher in energy, and the anneal does not beat the 0 K search.

## Step 8 — Bring the results home

`03_anneal` runs the exporter for you. Pull the viewable bundle back to your laptop:

```bash
rsync -avz <user>@<cluster>:~/cdse-ligand/t1/export/ ./cdse-export/
```
Then follow `export/VIEWING.md` for OVITO and VESTA.

---

## Troubleshooting

| symptom | cause / fix |
|---|---|
| job stuck in `PD` forever | `squeue -u $USER -o "%.8i %.8T %R"` — the last column gives the reason. `Resources` = just waiting for a GPU (normal here, only 3 nodes). `QOSMaxJobs`/`AssocGrp...` = you need an `ACCOUNT`/`QOS` in cluster.env. `PartitionConfig` = bad `--gres`. |
| `Invalid generic resource (gres) specification` | your `GRES=` is wrong. Re-read the `gres=` column from step 0. |
| `torch.cuda.is_available() == False` inside a job | you submitted without `--gres`. Use `./slurm/submit.sh`, not bare `sbatch`. |
| `CUDA out of memory` | the GPU is smaller than the reference A100-40GB. Lower `NX` in cluster.env (8 → 6) and resubmit. |
| `is_fx_symbolic_tracing` AttributeError | `cuequivariance` got upgraded past 0.6. `pip install cuequivariance==0.6.0 cuequivariance-torch==0.6.0 cuequivariance-ops-torch-cu12==0.6.0` |
| `ResolutionImpossible` / `nvidia-cublas-cu12 ... conflicting dependencies` during install | You ran `pip install -r requirements.txt` in one shot. Don't — torch pins cublas 12.4.5.8 but cuequivariance needs ≥12.5. Use **`./slurm/install.sh`**, which installs in 3 steps (torch, then `requirements-core.txt`, then `requirements-cueq.txt`) so cuequivariance upgrades cublas in its own transaction. |
| `pip check` warns torch wants an older `nvidia-cublas-cu12` | **Expected and harmless.** The newer cublas (12.9.2.10) is ABI-compatible and is exactly what produced the reference results. Not an error. |
| install dies with `Permission denied: 'top_level.txt'` / `Uninstalling wcwidth ... /home/cluster/Software/.../miniconda3/...` | **`PYTHONPATH` points at the shared admin conda** (usually set by `module load python/conda`). pip finds a package there and tries to uninstall a read-only admin file. Fix: `unset PYTHONPATH` (and `export PYTHONNOUSERSITE=1`), rebuild the env. `install.sh` and `_common.sh` now do this automatically, but if you run pip by hand, unset it first. Verify with `./env/bin/python -c "import sys; print([p for p in sys.path if 'Software' in p])"` → must be `[]`. |
| a job aborts with `FATAL: shared conda site-packages is on sys.path` | The isolation guard in `_common.sh` caught `PYTHONPATH` (or a `.pth`) still dragging in the shared conda. Find what sets it: `grep -rn PYTHONPATH ~/.bashrc ~/.bash_profile`; often it is the `module load` line. Unset it there, or add the unset before your `module load`. |
| job killed at the time limit | resubmit `02_relax`; it resumes. Or raise `--time` in the .slurm file. |
| `sbatch: error: Batch job submission failed: Invalid account` | set `ACCOUNT=` in cluster.env from `sacctmgr show assoc user=$USER` |

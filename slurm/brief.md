# tin cluster GPU work briefing

Design the install / submit / job scripts however is best for the project's own stack; just satisfy
these constraints. The deliverable should be: code + a pinned dependency spec + any model/data
blobs, packaged so it rsyncs over (excluding the built environment) and runs.

## The machine
- Login node is `tin`, and it has **no GPU**. Do env builds and installs here (it has network).
  Never run compute here. `cuda_available == False` on the login node is expected — only judge
  GPU behaviour from inside a job.
- Scheduler is SLURM. GPU partition is `gpu`; request one GPU with `--gres=gpu:1` (the gres has
  **no type name**, so a plain `gpu:1` is correct, not `gpu:a100:1`).
- **GPUs are few and heavily shared**: 3 GPU nodes, 2 GPUs each (6 total). Teammates routinely
  run **41-day and unlimited** jobs. Treat GPU time as scarce and contended.
- **GPUs are heterogeneous** across nodes (an A100-40GB and an H100-94GB have both shown up).
  Never hard-code GPU type, memory, or expected speed — detect them at runtime and size the
  problem/`--time` from measurement.
- **No SLURM accounting plugin.** No `--account`/`--qos` is needed. But `sacct` does not work,
  so you cannot query finished-job history — rely on log files and live `squeue`.
- Home is a large writable shared NFS (hundreds of TB). Multi-GB envs are fine here, but watch
  your *personal* quota (a quota overrun surfaces as "Permission denied" on writes, which is
  easy to misdiagnose).

## The trap that will bite first: `module load python/conda` sets `PYTHONPATH`
You need that module to get `conda`, but it injects `PYTHONPATH` pointing at the **shared admin
conda's site-packages**. This silently de-isolates any env you build, in two ways:
- At **install** time, pip finds packages in the shared, read-only location and tries to
  *uninstall* them → cryptic `Permission denied: 'top_level.txt'` (nothing to do with your own
  file permissions). The `--user` hint pip prints is wrong; do not follow it.
- At **run** time, your job imports the shared versions of common packages instead of your
  pinned ones — no error, just wrong results.

Neutralise it **everywhere python runs**: clear `PYTHONPATH` and ignore user-site packages, in
the installer *and* in every job script. SLURM copies your login environment into jobs by
default, so the leak follows you in unless the job script also clears it. Strongly consider a
guard that aborts a job if any shared path is still on `sys.path` — a run that "succeeds" with
the wrong packages is worse than one that stops loudly.

## Environment
- Build a **self-contained prefix env inside the project** (a dir the project owns), not a
  named/global conda env. **Never rsync a built env between machines** — absolute paths and
  compiled CUDA extensions do not relocate. Rebuild it on the cluster from a pinned spec.
- Match the framework's GPU build to the cluster's CUDA.
- **Do not ship a `pip freeze` as the install spec.** It captures un-relocatable local
  `file://` paths and over-pins framework-owned CUDA libraries, which then conflict on a fresh
  machine. Pin your real top-level dependencies; let the framework pull its own CUDA libs.
- Expect some pip `ERROR: ... dependency conflicts` lines that are **non-fatal** (it prints
  `Successfully installed` right after). If two packages genuinely disagree on a shared CUDA
  lib, installing them in **separate staged steps** usually resolves what the all-at-once
  resolver refuses. Verify success by **importing the packages**, not by the absence of scary
  text.
- rsync **excludes**: the built env dir, run outputs, package caches, `__pycache__`. **Include**:
  code, the pinned spec, and any model/data blobs that compute nodes may not be able to download
  (nodes are often offline).

## Be a good citizen (few GPUs, long-running neighbours)
- **One GPU per job.** If the framework can't parallelise one problem across GPUs, asking for
  more just idles them and blocks teammates.
- **Set an honest, TIGHT `--time`.** The partition allows unlimited, but that is a trap: SLURM
  **backfill** will slip a short job ahead of the 41-day pending jobs *only if it can prove the
  short job finishes in time*. Padding your `--time` makes you wait longer and blocks others.
- **Make long jobs resumable** (checkpoint + restart from disk). Then you can request short
  `--time` windows and just resubmit if evicted. Short asks + resume beats one long ask on a
  busy cluster.
- **Do not fan out job arrays that grab many/all GPUs.** Sequential on one GPU is the neighbourly
  default unless you have confirmed there is spare capacity.

## Workflow that avoids wasting scarce GPU time
- `#SBATCH` directives are parsed **before** any shell runs, so they can't read a config file.
  Keep cluster settings in one place and inject them via a small **submit wrapper** that passes
  them as `sbatch` command-line flags (which override the directives).
- `squeue` shows only PENDING/RUNNING jobs — a finished *or* failed-to-submit job never appears
  there. Diagnose from the submit command's return (`Submitted batch job N` vs an error) and the
  job's **log file** (jobs write to a logs dir relative to the submit directory, which is often
  not where you ran `squeue` from).
- **Probe before committing.** Make a cheap first job that: verifies the env imports, reports the
  actual GPU and memory it was allocated, checks the science reproduces a known reference number,
  and times a single step. Then size the real run's `--time` and problem size from that
  measurement — because you won't know if you're on a 40GB or a 94GB GPU until you're on it.

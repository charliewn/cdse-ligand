"""Launch all umbrella windows across several GPUs, politely.

Each window is an independent process pinned to one GPU. We round-robin the window list
over the GPUs you name, running at most one window per GPU at a time (so we never oversubscribe
a card a teammate may also want). Windows that already have a .dat are skipped -> resumable.

  python src/run_umbrella.py --gpus 3,4,5 --z-lo -1 --z-hi 22 --dz 1.0 --k 0.1
  python src/run_umbrella.py --gpus 3,4 --ps-prod 8      # cheaper first pass

Be a good citizen: pass only GPUs that `nvidia-smi` shows idle, and leave some for others.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import time


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--gpus", required=True, help="comma list of idle GPU indices, e.g. 3,4,5")
    p.add_argument("--z-lo", type=float, default=-1.0)
    p.add_argument("--z-hi", type=float, default=22.0)
    p.add_argument("--dz", type=float, default=1.0)
    p.add_argument("--k", type=float, default=0.1)
    p.add_argument("--temp", type=float, default=300.0)
    p.add_argument("--ps-equil", type=float, default=4.0)
    p.add_argument("--ps-prod", type=float, default=16.0)
    p.add_argument("--probe", default="Pb")
    p.add_argument("--nx", type=int, default=6)
    p.add_argument("--seed-tag", default="scan0K_Pb_nx6")
    p.add_argument("--out", default="runs/permeate/mf")
    a = p.parse_args()

    import numpy as np
    z0s = list(np.round(np.arange(a.z_hi, a.z_lo - 1e-6, -a.dz), 1))
    gpus = [g.strip() for g in a.gpus.split(",")]
    os.makedirs(a.out, exist_ok=True)
    os.makedirs("logs", exist_ok=True)

    # drop windows already done (resumable)
    todo = [z for z in z0s if not os.path.exists(f"{a.out}/win_{z:+05.1f}.dat")]
    print(f"{len(z0s)} windows, {len(todo)} to run, on GPUs {gpus}", flush=True)

    running = {}   # gpu -> Popen
    queue = list(todo)
    py = "./env/bin/python"

    def launch(gpu, z0):
        env = dict(os.environ, CUDA_VISIBLE_DEVICES=gpu)
        log = open(f"logs/us_win_{z0:+05.1f}.log", "w")
        cmd = [py, "src/permeate_mf.py", "--z0", str(z0),
               "--temp", str(a.temp), "--ps-equil", str(a.ps_equil),
               "--ps-prod", str(a.ps_prod), "--probe", a.probe, "--nx", str(a.nx),
               "--ny", str(a.nx), "--seed-tag", a.seed_tag, "--out", a.out]
        pr = subprocess.Popen(cmd, env=env, stdout=log, stderr=subprocess.STDOUT)
        print(f"  launch z0={z0:+.1f} on GPU {gpu} (pid {pr.pid})", flush=True)
        return pr

    # seed each GPU with one window
    for g in gpus:
        if queue:
            running[g] = launch(g, queue.pop(0))

    while running:
        time.sleep(15)
        for g, pr in list(running.items()):
            if pr.poll() is not None:      # finished
                rc = pr.returncode
                print(f"  GPU {g} window done (rc={rc})", flush=True)
                del running[g]
                if queue:
                    running[g] = launch(g, queue.pop(0))

    print("all windows complete. Now run:  ./env/bin/python src/wham.py", flush=True)


if __name__ == "__main__":
    main()

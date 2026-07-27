#!/usr/bin/env python3
"""Verify INFLOW_DENSITY_CONSERVATION: X-axis particle injection keeps the
background density constant at a point far from both walls.

Reads sim/tasks/04_VERIFICATION/INFLOW_DENSITY_CONSERVATION/test_params.txt
(written by main.lua, since verification tasks bypass sim_core.lua and
never get a lua_params.txt) and the diag/all_z_*_grd_*.dat equatorial
slices already produced every save step by diag.lua. Samples NP at the
grid point closest to the box center in X and Y, and checks it stays
within tolerance of backgr_dens across all but an initial warm-up window.

Usage:
    python tools/verify_inflow_density.py [task_dir] [--tol 0.02] [--warmup 3]
"""

import argparse
import re
import sys
from pathlib import Path

import numpy as np

DEFAULT_TASK_DIR = (
    Path(__file__).resolve().parent.parent
    / "sim" / "tasks" / "04_VERIFICATION" / "INFLOW_DENSITY_CONSERVATION"
)


def read_test_params(task_dir):
    path = task_dir / "test_params.txt"
    if not path.is_file():
        sys.exit(f"{path}: not found -- run the case first (opic main.lua from {task_dir})")
    values = {}
    for line in path.read_text().splitlines():
        m = re.match(r"^\s*(\w+)\s*=\s*([0-9.eE+\-]+)\s*$", line)
        if m:
            values[m.group(1)] = float(m.group(2))
    return values


def step_of(path):
    m = re.search(r"_grd_(\d+)\.dat$", path.name)
    return int(m.group(1)) if m else -1


def sample_center_np(path):
    data = np.genfromtxt(path, names=True, delimiter="\t")
    x = np.unique(data["X"])
    y = np.unique(data["Y"])
    if x.size * y.size != data.size:
        raise ValueError(f"{path}: slice is not a rectangular grid")
    np_field = data["NP"].reshape(x.size, y.size)  # Y changes fastest
    ix = np.argmin(np.abs(x - x.mean()))
    iy = np.argmin(np.abs(y - y.mean()))
    return np_field[ix, iy]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("task_dir", nargs="?", default=str(DEFAULT_TASK_DIR))
    ap.add_argument("--tol", type=float, default=0.02,
                     help="max allowed relative deviation from backgr_dens (default 0.02 = 2%%)")
    ap.add_argument("--warmup", type=int, default=3,
                     help="number of leading snapshots to skip as startup transient (default 3)")
    args = ap.parse_args()

    task_dir = Path(args.task_dir)
    params = read_test_params(task_dir)
    backgr_dens = params["backgr_dens"]
    N_scale = params.get("N_scale", backgr_dens)  # denormalization factor

    paths = sorted((task_dir / "diag").glob("all_z_*_grd_*.dat"), key=step_of)
    if not paths:
        sys.exit(f"{task_dir / 'diag'}: no all_z_*_grd_*.dat slices found -- run the case first")
    if len(paths) <= args.warmup:
        sys.exit(f"only {len(paths)} snapshots found, cannot skip {args.warmup} warm-up steps")

    steps = []
    values = []
    for path in paths:
        steps.append(step_of(path))
        values.append(sample_center_np(path))
    values = np.array(values)

    print(f"{'step':>8}  {'NP(center)':>14}  {'rel. dev.':>10}")
    values_denorm = values * N_scale  # denormalize to CGS units
    for s, v in zip(steps, values_denorm):
        print(f"{s:>8}  {v:>14.6e}  {(v / backgr_dens - 1.0):>+10.4%}")

    checked = values_denorm[args.warmup:]
    checked_steps = steps[args.warmup:]
    rel_dev = np.abs(checked / backgr_dens - 1.0)
    worst = rel_dev.max()
    worst_step = checked_steps[int(rel_dev.argmax())]

    print()
    print(f"backgr_dens = {backgr_dens:.6e}")
    print(f"checked {len(checked)} snapshots (skipped first {args.warmup} as warm-up)")
    print(f"max |relative deviation| = {worst:.4%} at step {worst_step} (tolerance {args.tol:.2%})")

    if worst > args.tol:
        print("FAIL: background density did not stay constant -- injection is not compensating outflow")
        sys.exit(1)

    print("PASS: background density stayed constant within tolerance")


if __name__ == "__main__":
    main()

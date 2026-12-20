#!/usr/bin/env python3
"""HTML report of the OpenPIC verification runs.

Builds one self-contained page per verification run (status, plots,
animations; images embedded as base64) and an index page that gathers
them: a summary table plus every case page in a collapsible frame.

Input is the run directories that tools/Run-VerificationBenchmarks.ps1
leaves next to each case: <case dir parent>/VV_<name>_<stamp>.  Whole-grid
dumps are taken from the step archives (<step>.7z), extracted into a cache
directory outside the run directories, or read in place when the run had
no 7-Zip and left them unpacked (all_xyz_grd_<step>.dat); plane dumps are
read from diag/.  Reduced data are kept in the cache, so a second call is
fast.

Usage:
    python tools/make_verification_report.py <04_VERIFICATION dir>
        [--stamp 20261216_220001] [--out DIR] [--cache DIR]
        [--case NAME ...] [--extra NAME=RUN_DIR ...]

Defaults: the latest stamp found; out = <root>/VV_report_<stamp>;
cache = <out>/cache.

The index lists every case built into <out> under the same stamp, also by
earlier calls: the runner builds the report one case at a time.
"""

import argparse
import base64
import html
import io
import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.animation import FuncAnimation, PillowWriter  # noqa: E402

# Proton gyrofrequency per gauss, rad/s.
WCI_PER_GAUSS = 9578.83
MAX_FRAMES = 60

# Whistler and ion-cyclotron branches of the cold two-fluid Hall MHD
# dispersion at k d_i = 0.5 (units Omega_ci, d_i, V_A):
#   whistler: w^2 = k^2 (1 + w);  ion cyclotron: w^2 + k^2 w - k^2 = 0.
WHISTLER_KD = 0.5


def whistler_branches(kd):
    """(whistler, ion cyclotron) frequencies / Omega_ci at k d_i = kd."""
    s = np.sqrt(kd**4 + 4 * kd**2)
    return (kd**2 + s) / 2, (-kd**2 + s) / 2


W_WHISTLER, W_ION_CYCLOTRON = whistler_branches(WHISTLER_KD)

# The Standard scheme's discrete relation for k along z and B0 along z is
# the same with k replaced by the Yee symbol K = (2/h) sin(kh/2): Faraday
# and Ampere are Yee differences along z; face_UE averages along x and y,
# not z; UP.x, UP.y and E.x, E.y sit on faces at z = (k+1/2) h, where the
# ions sit, so the CIC deposit and gather along z have weight one and the
# Hall term cancels exactly in the ion push. Measured omega / omega_d - 1:
# +0.0045 % (whistler), +0.0064 % (ion cyclotron) at both h = 2 d_i and
# h = d_i, so the remainder is the time step's, not the grid's.
# Criteria: both lines within 0.1 % of omega_d on both grids, which holds
# the scheme's error at its present level (COARSE -5.06 % and -3.14 %,
# FINE -1.28 % and -0.78 % from theory); and the error ratio COARSE/FINE
# against theory gives a convergence order log2(ratio) between 1.5 and 2.5
# on both lines.
WHISTLER_TOL = 0.001
WHISTLER_ORDER = (1.5, 2.5)
WHISTLER_FITS = {}

# Perpendicular fast wave in the cold hybrid model: omega = k V_A exactly.
# LINEAR_MAGNETOSONIC: k = 2 pi / 16 cm, d_i = 0.7200848 cm (n0 = 1e15, mp),
# so omega / Omega_ci = k d_i.
#
# The Standard scheme lowers this frequency, and the error is pinned, not
# bounded loosely: the test compares omega with the scheme's own discrete
# relation, for k along x and B0 along z,
#   (omega_d / k V_A)^2 = sinc^2(kh/2) cos^4(kh/2) + sin^4(kh/2) / (k d_i)^2.
# Its factors, read off the code: the Yee differences of Faraday and Ampere
# give sinc^2(kh/2); four averages over half a cell along x give cos^4(kh/2):
# the two in face_UE of the motional term (field_solver.cpp) and the CIC
# deposit of UP.x onto the x face and gather of E.x from it, with the ions
# at cell centres half a cell from that face. Smoothed in Ohm's law, the ion
# velocity no longer cancels the ion's own v x B in the push; the residue
# is the last term. At kh = 0.393, k d_i = 0.283 this is -3.48 %, and the
# run measured -3.46 % (omega / omega_d - 1 = +0.02 %). The bound, 0.5 %,
# sits above the fit residual of 0.42 % that the seven-digit dumps leave;
# a change that moves omega further from omega_d fails the test.
#
# LINEAR_MAGNETOSONIC_PAIR2 runs the same wave with the Pair2 Ohm law, whose
# particles run on CompatibleQuadratic (Parameters::resolve_particle_operator).
# Its x-face weight along x is linear, as CIC's; the y face lies on the ion's
# x, where the quadratic weights 3/4, 1/8, 1/8 give Q = (3 + cos kh) / 4
# instead of CIC's 1, in the deposit of UP.y and the gather of E.y. Pair2's
# Ohm law on the uniform background averages four faces as face_UE does. The
# magnetic force does not pass the ions' y faces, so Q enters only the
# residue: sin^4(kh/2) = (1 - cos^2(kh/2))^2 becomes (1 - Q cos^2(kh/2))^2,
# and omega_d is 2.37 % below k V_A. Q is chosen by the scatter line of the
# run's opic_config.txt, not by the case name.
MAGNETOSONIC_KD = 2 * np.pi / 16 * 0.7200848
MAGNETOSONIC_TOL = 0.005

# Runner criteria (tools/Run-VerificationBenchmarks.ps1, Measure-GridMetrics.ps1).
TOL_UNIFORM = 5e-2
TOL_DIVB = {"field-loop-divb": 1e-3, "orszag-tang-2d": 1e-3}
INFLOW_TOL = 0.02
INFLOW_WARMUP = 3


# ---------------------------------------------------------------- data access


class Run:
    def __init__(self, path, name, cache):
        self.path = path
        self.name = name
        self.cache = cache / path.name
        self.cache.mkdir(parents=True, exist_ok=True)
        self.log = read_text(path / "openpic.log")
        self.err = read_text(path / "openpic.log.err")
        self.config_text = read_text(path / "opic_config.txt")
        self.config = parse_config(self.config_text)
        m = re.search(r"nodes=\((\d+),(\d+),(\d+)\) particles=(\d+) tau=([0-9.eE+-]+) steps=(\d+)", self.log)
        if m:
            self.nodes = tuple(int(m.group(i)) for i in (1, 2, 3))
            self.particles, self.tau, self.steps = int(m.group(4)), float(m.group(5)), int(m.group(6))
        else:
            # Run by hand there is no openpic.log: opic_config.txt holds the
            # same numbers ("grid  129 x 12 x 12", "time steps  2250", ...).
            grid = config_value(self.config_text, "grid")
            nodes = re.fullmatch(r"(\d+) x (\d+) x (\d+)", grid or "")
            self.nodes = tuple(int(g) for g in nodes.groups()) if nodes else None
            particles = config_value(self.config_text, "total particles")
            self.particles = int(particles) if particles and particles.isdigit() else None
            self.tau = float(self.config.get("tau", "nan"))
            steps = config_value(self.config_text, "time steps")
            self.steps = int(steps) if steps and steps.isdigit() else None
        m = re.search(r"\*\*\* verification task: (.*?) \*\*\*", self.log)
        self.task = m.group(1) if m else ""
        m = re.search(r"SUCCESS\s+Simulation completed in ([0-9:]+)", self.log)
        self.success = m.group(1) if m else None
        trace = read_text(path / "opic_trace.log")
        m = re.search(r"Run time: (\d+) sec", trace)
        self.run_seconds = int(m.group(1)) if m else None
        # Run by hand, the code writes no openpic.log: the trace end stands in.
        if not self.log and trace.rstrip().endswith("Finished!") and self.run_seconds is not None:
            self.success = f"{self.run_seconds} s (from opic_trace.log; no openpic.log)"
        self.b_scale = float(self.config.get("B_scale", "nan"))
        # Omega_ci tau in full precision: energy.txt starts at step 1 with the
        # time tau / T_scale (sim/lib/verification_diag.lua), T_scale = 1/Omega_ci
        # of B_scale. opic_config.txt shows tau with two digits only, which
        # shifts the time axis of a run made by hand (no openpic.log) by ~0.6 %.
        self.wci_tau = None
        rows = read_text(path / "energy.txt").splitlines()
        if len(rows) > 1:
            try:
                self.wci_tau = float(rows[1].split()[0])
            except ValueError:
                pass

    # Time axis: Omega_ci t when there is a guide field, microseconds otherwise.
    def time_axis(self, steps, b_mean):
        b_gauss = b_mean * self.b_scale
        if self.wci_tau is not None and np.isfinite(b_gauss) and b_gauss > 1e-9:
            return np.asarray(steps) * self.wci_tau * b_mean, r"$\Omega_{ci} t$"
        if np.isfinite(b_gauss) and b_gauss > 1e-9:
            return np.asarray(steps) * self.tau * WCI_PER_GAUSS * b_gauss, r"$\Omega_{ci} t$"
        return np.asarray(steps) * self.tau * 1e6, "t, µs"

    def grid_dumps(self):
        """Sorted (step, path) of the whole-grid dumps: <step>.7z, or the
        unpacked all_xyz_grd_<step>.dat a run without 7-Zip leaves."""
        items = {}
        for p in self.path.glob("all_xyz_grd_*.dat"):
            m = re.search(r"_grd_(\d+)\.dat$", p.name)
            if m:
                items[int(m.group(1))] = p
        for p in self.path.glob("*.7z"):
            if p.stem.isdigit():
                items[int(p.stem)] = p
        return sorted(items.items())

    def diag_series(self, prefix):
        """Sorted (step, path) of diag/<prefix>_grd_<step>.dat."""
        items = []
        for p in (self.path / "diag").glob(prefix + "_grd_*.dat"):
            m = re.search(r"_grd_(\d+)\.dat$", p.name)
            if m:
                items.append((int(m.group(1)), p))
        return sorted(items)

    def diag_prefixes(self):
        """Plane names in diag/, the most recently written first: a case
        re-run by hand in its own directory with a new box leaves the old
        planes beside the new ones."""
        newest = {}
        for p in (self.path / "diag").glob("*_grd_*.dat"):
            name = re.sub(r"_grd_\d+\.dat$", "", p.name)
            newest[name] = max(newest.get(name, 0.0), p.stat().st_mtime)
        return sorted(newest, key=lambda n: -newest[n])

    def whole_grid_reduced(self, reducer, key, every=1):
        """Apply reducer(df) to each whole-grid dump (every n-th); results
        cached in <cache>/<key>.npz as stacked arrays."""
        cache_file = self.cache / (key + ".npz")
        dumps = self.grid_dumps()[::every]
        if cache_file.is_file():
            data = np.load(cache_file, allow_pickle=False)
            if len(data["steps"]) == len(dumps):
                return {k: data[k] for k in data.files}
        if any(p.suffix == ".7z" for _, p in dumps) and shutil.which("7z") is None:
            sys.exit(f"7z not found on PATH; it is needed to unpack the dumps of {self.path}")
        steps, rows = [], []
        work = Path(tempfile.mkdtemp(dir=self.cache))
        try:
            for step, dump in dumps:
                if dump.suffix == ".dat":
                    steps.append(step)
                    rows.append(reducer(read_dump(dump)))
                    continue
                subprocess.run(
                    ["7z", "e", "-y", "-o" + str(work), str(dump), "all_xyz_grd_*"],
                    check=True, stdout=subprocess.DEVNULL)
                files = list(work.glob("all_xyz_grd_*.dat"))
                if not files:
                    continue
                df = read_dump(files[0])
                for f in files:
                    f.unlink()
                steps.append(step)
                rows.append(reducer(df))
        finally:
            shutil.rmtree(work, ignore_errors=True)
        out = {"steps": np.asarray(steps)}
        for k in rows[0]:
            out[k] = np.stack([r[k] for r in rows])
        np.savez(cache_file, **out)
        return out


def read_text(path):
    try:
        return path.read_text(errors="replace")
    except OSError:
        return ""


def config_value(text, key):
    """The value of a line `key  value` of opic_config.txt (the key may hold
    spaces), or None if there is no such line."""
    m = re.search(rf"^\s+{re.escape(key)}\s{{2,}}(\S.*?)\s*$", text, re.M)
    return m.group(1) if m else None


def parse_config(text):
    values = {}
    for line in text.splitlines():
        m = re.match(r"^\s+(\S+)\s+([0-9.eE+-]+)\s*$", line)
        if m:
            values[m.group(1)] = m.group(2)
    return values


def read_dump(path):
    return pd.read_csv(path, sep="\t", engine="c")


def to_cube(df, column):
    """Column of a whole-grid dump as a 3D array indexed [x, y, z]."""
    xs, ys, zs = (np.unique(df[c].to_numpy()) for c in ("X", "Y", "Z"))
    ix = np.searchsorted(xs, df["X"].to_numpy())
    iy = np.searchsorted(ys, df["Y"].to_numpy())
    iz = np.searchsorted(zs, df["Z"].to_numpy())
    cube = np.full((len(xs), len(ys), len(zs)), np.nan)
    cube[ix, iy, iz] = df[column].to_numpy()
    return cube


def to_plane(df, column, a, b):
    av, bv = np.unique(df[a].to_numpy()), np.unique(df[b].to_numpy())
    ia = np.searchsorted(av, df[a].to_numpy())
    ib = np.searchsorted(bv, df[b].to_numpy())
    plane = np.full((len(av), len(bv)), np.nan)
    plane[ia, ib] = df[column].to_numpy()
    return av, bv, plane


def divb_stats(df):
    """Same definition as Measure-GridMetrics.ps1: centred differences over
    interior nodes, node index spacing (GridStep = 1)."""
    bx, by, bz = (to_cube(df, c) for c in ("Bx", "By", "Bz"))
    d = ((bx[2:, 1:-1, 1:-1] - bx[:-2, 1:-1, 1:-1])
         + (by[1:-1, 2:, 1:-1] - by[1:-1, :-2, 1:-1])
         + (bz[1:-1, 1:-1, 2:] - bz[1:-1, 1:-1, :-2])) / 2.0
    return float(np.nanmax(np.abs(d)))


def grid_metrics(df):
    up = np.sqrt(np.mean(df["UPx"] ** 2 + df["UPy"] ** 2 + df["UPz"] ** 2))
    e = np.sqrt(np.mean(df["Ex"] ** 2 + df["Ey"] ** 2 + df["Ez"] ** 2))
    return {
        "NP_mean": np.array(df["NP"].mean()),
        "NP_rms_error": np.array(np.sqrt(np.mean((df["NP"] - 1.0) ** 2))),
        "UP_rms": np.array(up),
        "E_rms": np.array(e),
        "B_mean": np.array(df["B"].mean()),
        "divB_Linf": np.array(divb_stats(df)),
    }


def line_profile(axis, columns):
    """Reducer: mean over the two transverse axes of each column, as a
    function of the given axis ('X', 'Y' or 'Z')."""
    def reduce(df):
        out = {}
        g = df.groupby(axis)
        out["coord"] = np.asarray(sorted(df[axis].unique()), dtype=float)
        for c in columns:
            out[c] = g[c].mean().to_numpy()
        out["B_mean"] = np.array(df["B"].mean())
        return out
    return reduce


# ---------------------------------------------------------------- rendering


def fig_html(fig, caption=""):
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=90, bbox_inches="tight")
    plt.close(fig)
    img = base64.b64encode(buf.getvalue()).decode()
    cap = f"<figcaption>{caption}</figcaption>" if caption else ""
    return f'<figure><img src="data:image/png;base64,{img}">{cap}</figure>'


def anim_html(fig, update, frames, caption="", fps=8):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "a.gif"
        FuncAnimation(fig, update, frames=frames, blit=False).save(path, writer=PillowWriter(fps=fps), dpi=80)
        data = path.read_bytes()
    plt.close(fig)
    img = base64.b64encode(data).decode()
    cap = f"<figcaption>{caption}</figcaption>" if caption else ""
    return f'<figure><img src="data:image/gif;base64,{img}">{cap}</figure>'


def subsample(n, limit=MAX_FRAMES):
    return list(range(0, n, max(1, int(np.ceil(n / limit)))))


def table_html(rows, header):
    head = "".join(f"<th>{html.escape(h)}</th>" for h in header)
    body = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in rows)
    return f"<table><tr>{head}</tr>{body}</table>"


def fmt(v):
    return f"{v:.3e}" if isinstance(v, (float, np.floating)) else html.escape(str(v))


class Verdict:
    """Outcome of a case: 'pass', 'fail' or 'smoke' (only the run itself is
    checked), with the numbers behind it."""

    def __init__(self, kind, text):
        self.kind, self.text = kind, text


def space_time(coord, t, values, xlabel, tlabel, title):
    fig, ax = plt.subplots(figsize=(7, 4))
    lim = np.nanmax(np.abs(values)) or 1.0
    pcm = ax.pcolormesh(coord, t, values, cmap="RdBu_r", vmin=-lim, vmax=lim, shading="auto")
    fig.colorbar(pcm, ax=ax)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(tlabel)
    ax.set_title(title)
    return fig


def line_animation(coord, t, series, labels, xlabel, tlabel, title):
    idx = subsample(len(t))
    fig, ax = plt.subplots(figsize=(7, 3.6))
    lim = max(np.nanmax(np.abs(s)) for s in series) or 1.0
    lines = [ax.plot(coord, s[0], label=l)[0] for s, l in zip(series, labels)]
    ax.set_ylim(-1.1 * lim, 1.1 * lim)
    ax.set_xlabel(xlabel)
    ax.legend(loc="upper right")
    ax.grid(alpha=0.3)

    def update(i):
        k = idx[i]
        for line, s in zip(lines, series):
            line.set_ydata(s[k])
        ax.set_title(f"{title}: {tlabel} = {t[k]:.3g}")
        return lines

    return anim_html(fig, update, len(idx))


def map_animation(planes, t, tlabel, title, cmap="viridis", symmetric=False):
    idx = subsample(len(planes))
    fig, ax = plt.subplots(figsize=(5, 4.4))
    if symmetric:
        lim = np.nanmax(np.abs(planes)) or 1.0
        vmin, vmax = -lim, lim
    else:
        vmin, vmax = np.nanmin(planes), np.nanmax(planes)
    im = ax.imshow(planes[0].T, origin="lower", cmap=cmap, vmin=vmin, vmax=vmax)
    fig.colorbar(im, ax=ax)

    def update(i):
        k = idx[i]
        im.set_data(planes[k].T)
        ax.set_title(f"{title}: {tlabel} = {t[k]:.3g}")
        return [im]

    return anim_html(fig, update, len(idx))


# ---------------------------------------------------------------- case pages


def energy_section(run):
    path = run.path / "energy.txt"
    if not path.is_file():
        return ""
    df = pd.read_csv(path, sep="\t")
    if len(df) < 2:
        return ""
    steps = np.arange(1, len(df) + 1)
    fig, ax = plt.subplots(figsize=(7, 3.4))
    for c in df.columns[1:]:
        v = df[c].to_numpy(dtype=float)
        if np.any(v != 0):
            ax.plot(steps, v, label=c)
    ax.set_yscale("symlog", linthresh=1e-12)
    ax.set_xlabel("energy.txt record")
    ax.legend()
    ax.grid(alpha=0.3)
    ax.set_title("Energies from energy.txt")
    return fig_html(fig)


def case_uniform(run):
    d = run.whole_grid_reduced(grid_metrics, "metrics")
    keys = ["NP_mean", "NP_rms_error", "UP_rms", "E_rms", "divB_Linf"]
    fig, ax = plt.subplots(figsize=(7, 3.6))
    for k in keys[1:]:
        ax.semilogy(d["steps"], np.maximum(d[k], 1e-30), "o-", label=k)
    ax.axhline(TOL_UNIFORM, color="k", ls="--", label="tolerance 5e-2")
    ax.set_xlabel("step")
    ax.legend()
    ax.grid(alpha=0.3)
    last = {k: float(d[k][-1]) for k in keys}
    fails = []
    if abs(last["NP_mean"] - 1.0) > TOL_UNIFORM:
        fails.append("NP_mean")
    for k in ("NP_rms_error", "UP_rms", "E_rms", "divB_Linf"):
        if not last[k] <= TOL_UNIFORM:
            fails.append(k)
    verdict = Verdict("fail" if fails else "pass",
                      ("failed: " + ", ".join(fails)) if fails else
                      f"all last-step metrics ≤ {TOL_UNIFORM} (|NP_mean−1| = {abs(last['NP_mean'] - 1):.2e})")
    rows = [[k, fmt(last[k])] for k in keys]
    prefix = [p for p in run.diag_prefixes() if p.startswith("all_z")]
    anim = ""
    if prefix:
        series = run.diag_series(prefix[0])
        planes = np.stack([to_plane(read_dump(p), "NP", "X", "Y")[2] for _, p in series])
        anim = map_animation(planes, [s for s, _ in series], "step", f"NP, {prefix[0]}")
    body = (table_html(rows, ["last-step metric", "value"]) + fig_html(fig, "Whole-grid metrics, defined as in Measure-GridMetrics.ps1") + anim)
    return verdict, body


def case_wave_profile(run, axis, columns, title):
    d = run.whole_grid_reduced(line_profile(axis, columns), "profile_" + axis)
    t, tl = run.time_axis(d["steps"], float(d["B_mean"][0]))
    coord = d["coord"][0]
    # A column that carries the unit background (NP, guide Bz) is shown as
    # its perturbation.
    shift = {c: 1.0 if abs(np.nanmean(d[c][0]) - 1.0) < 0.5 else 0.0 for c in columns}
    series = [d[c] - shift[c] for c in columns]
    labels = [f"{c} − 1" if shift[c] else c for c in columns]
    parts = [fig_html(space_time(coord, t, s, f"node {axis}", tl, lab)) for s, lab in zip(series, labels)]
    parts.append(line_animation(coord, t, series, labels, f"node {axis}", tl, title))
    amp = [np.nanmax(np.abs(s), axis=1) for s in series]
    fig, ax = plt.subplots(figsize=(7, 3.2))
    for a, lab in zip(amp, labels):
        ax.semilogy(t, np.maximum(a, 1e-30), label=f"max|{lab}|")
    ax.set_xlabel(tl)
    ax.legend()
    ax.grid(alpha=0.3)
    parts.append(fig_html(fig, "Perturbation amplitude vs time"))
    ratio = ", ".join(f"{lab}: {a[-1] / a[0]:.3g}" for a, lab in zip(amp, labels) if a[0] > 0)
    verdict = Verdict("smoke", f"no physics criterion in the runner; amplitude ratio end/start: {ratio}")
    return verdict, "".join(parts)


def case_divb(run):
    d = run.whole_grid_reduced(grid_metrics, "metrics")
    tol = TOL_DIVB.get(run.name, 5e-2)
    fig, ax = plt.subplots(figsize=(7, 3.2))
    ax.semilogy(d["steps"], np.maximum(d["divB_Linf"], 1e-30), "o-", label="divB_Linf")
    ax.axhline(tol, color="k", ls="--", label=f"tolerance {tol:g}")
    ax.set_xlabel("step")
    ax.legend()
    ax.grid(alpha=0.3)
    last = float(d["divB_Linf"][-1])
    verdict = Verdict("pass" if last <= tol else "fail", f"last-step divB_Linf {last:.3e}, tolerance {tol:g}")
    prefix = [p for p in run.diag_prefixes() if p.startswith("all_z")][0]
    series = run.diag_series(prefix)
    t, tl = run.time_axis([s for s, _ in series], float(d["B_mean"][0]))
    frames = []
    for _, p in series:
        df = read_dump(p)
        bx = to_plane(df, "Bx", "X", "Y")[2]
        by = to_plane(df, "By", "X", "Y")[2]
        frames.append(np.hypot(bx, by))
    planes = np.stack(frames)
    body = (fig_html(fig, "max |divB| over interior nodes, grid step 1 (as in the runner)")
            + map_animation(planes, t, tl, f"|B⊥|, {prefix}"))
    return verdict, body


def case_inflow(run):
    prefix = [p for p in run.diag_prefixes() if p.startswith("all_z")][0]
    series = run.diag_series(prefix)
    t, tl = run.time_axis([s for s, _ in series], 0.0)
    rows, center = [], []
    for _, p in series:
        xs, ys, np_plane = to_plane(read_dump(p), "NP", "X", "Y")
        rows.append(np.nanmean(np_plane, axis=1))
        center.append(np_plane[len(xs) // 2, len(ys) // 2])
    rows, center = np.stack(rows), np.asarray(center)
    dev = np.abs(center[INFLOW_WARMUP:] - 1.0)
    worst = float(np.max(dev))
    verdict = Verdict("pass" if worst <= INFLOW_TOL else "fail",
                      f"centre NP: max|NP−1| = {worst:.3e} after {INFLOW_WARMUP} warm-up records, tolerance {INFLOW_TOL} "
                      f"(criterion of tools/verify_inflow_density.py)")
    fig, ax = plt.subplots(figsize=(7, 3.2))
    ax.plot(t, center, label="NP at box centre")
    ax.axhspan(1 - INFLOW_TOL, 1 + INFLOW_TOL, color="g", alpha=0.15, label="±2 %")
    ax.set_xlabel(tl)
    ax.legend()
    ax.grid(alpha=0.3)
    fig2, ax2 = plt.subplots(figsize=(7, 4))
    pcm = ax2.pcolormesh(xs, t, rows, shading="auto")
    fig2.colorbar(pcm, ax=ax2)
    ax2.set_xlabel("node X")
    ax2.set_ylabel(tl)
    ax2.set_title(f"NP(x, t), mean over Y, {prefix}")
    body = fig_html(fig) + fig_html(fig2) + line_animation(xs, t, [rows - 1.0], ["NP − 1"], "node X", tl, "NP − 1")
    return verdict, body


def mode_coefficient(a, b, m):
    """Complex Fourier coefficient of (a + i b) for exp(i 2 pi m j / n) along
    the line, m of either sign (the sign is the helicity); the last node
    duplicates the first and is left out."""
    z = (a + 1j * b)[:, :-1]
    n = z.shape[1]
    return z @ np.exp(-2j * np.pi * m * np.arange(n) / n) / n


def mode_amplitude(coord, a, b, m):
    return np.abs(mode_coefficient(a, b, m))


# ION_BEAM_UNSTABLE: beam fraction, beam speed (V_A), growth rate of the
# fastest root (docs/model/ion_beam_dispersion.txt), tolerance on the growth
# rate error, start of the fit window (1/Omega_ci): by then the growing root
# has overtaken the neutral one the seed also excites.
ION_BEAM_FB, ION_BEAM_VB, ION_BEAM_GAMMA = 0.05, 10.0, 0.2981
ION_BEAM_TOL, ION_BEAM_T0 = 0.05, 5.0


def ion_beam_linear_solution(k, b0, t):
    """|b(t)| of the linear initial-value problem of the case for one mode
    b = dBy + i dBz ~ exp(i k x), seeded with b = b0 and no ion velocity, as
    the case seeds it. Units B0, V_A, 1/Omega_ci, d_i. Cold core at rest
    and cold beam with transverse velocities u_s; massless electrons carry
    the mean ion velocity V_e = f_b V_b and the current:
        db/dt = k e,  du_s/dt = -i k V_s u_s + e - i u_s + i V_s b,
        e = i (sum_s n_s u_s + k b) - i V_e b.
    Its fastest root is the gamma of docs/model/ion_beam_dispersion.txt; the
    seed excites all three roots, which a growth fit over a few e-foldings
    cannot separate."""
    n = np.array([1 - ION_BEAM_FB, ION_BEAM_FB])
    v = np.array([0.0, ION_BEAM_VB])
    eb = 1j * k - 1j * (n * v).sum()
    a = np.zeros((3, 3), complex)
    a[0, 0], a[0, 1:] = k * eb, k * 1j * n
    for s in range(2):
        a[1 + s, 0] = eb + 1j * v[s]
        a[1 + s, 1:] = 1j * n
        a[1 + s, 1 + s] += -1j * k * v[s] - 1j
    lam, vec = np.linalg.eig(a)
    c = np.linalg.solve(vec, np.array([b0, 0, 0], complex))
    return np.abs((vec[0] * c) @ np.exp(np.outer(lam, t)))


def case_ion_beam(run):
    plane = [p for p in run.diag_prefixes() if p.startswith("all_z")]
    if plane:
        # Wave along x; a z-plane holds the x axis. Mean over y.
        series = run.diag_series(plane[0])
        steps, by, bz = [], [], []
        for s, p in series:
            df = read_dump(p)
            g = df.groupby("X")
            steps.append(s)
            by.append(g["By"].mean().to_numpy())
            bz.append(g["Bz"].mean().to_numpy())
            coord = np.asarray(sorted(df["X"].unique()), dtype=float)
        d = {"steps": np.asarray(steps), "By": np.stack(by), "Bz": np.stack(bz), "B_mean": [1.0]}
    else:
        d = run.whole_grid_reduced(line_profile("X", ["By", "Bz"]), "profile_X")
        coord = d["coord"][0]
    t, tl = run.time_axis(d["steps"], float(d["B_mean"][0]))
    parts = [fig_html(space_time(coord, t, d["By"], "node X", tl, "By"))]
    parts.append(line_animation(coord, t, [d["By"], d["Bz"]], ["By", "Bz"], "node X", tl, "B⊥"))
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.6), sharey=True)
    for ax, sign in zip(axes, (-1, 1)):
        for m in range(1, 7):
            ax.semilogy(t, np.maximum(mode_amplitude(coord, d["By"], d["Bz"], sign * m), 1e-30), label=f"m = {m}")
        ax.set_xlabel(tl)
        ax.set_title(f"By + iBz ∝ exp({'−' if sign < 0 else '+'}i 2π m x / L)")
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("|Fourier amplitude|")
    axes[1].legend(ncol=2)
    parts.append(fig_html(fig, "Modes along x (m = wavelengths per box), both helicities"))
    # The box is open along x: the beam leaves at +x and is re-injected
    # unperturbed at -x, so the mode is reset from the inflow end and the
    # amplitude over the whole box falls behind the linear solution from
    # Omega_ci t ~ 3. The check reads the last wavelength (x >= 3L/4),
    # before the fresh beam reaches it (t <= x/V_b), and compares the
    # growth there with the linear initial-value solution of the same
    # seed. The growing helicity is By + iBz ~ exp(-i k x), m = -4.
    z = (d["By"] + 1j * d["Bz"])[:, :-1]
    nx = z.shape[1]
    h = grid_step_in_di(run, plane[0]) if plane else 1.0
    k = -2 * np.pi * 4 / (nx * h)
    j = np.arange(nx)
    lo = 3 * nx // 4
    phase = np.exp(2j * np.pi * 4 * j / nx)
    a_box = np.abs(z @ phase / nx)
    a_end = np.abs(z[:, lo:] @ phase[lo:] / (nx - lo))
    lin = ion_beam_linear_solution(k, a_box[0], t)
    t_end = lo * h / ION_BEAM_VB
    sel = (t >= ION_BEAM_T0 - 1e-9) & (t <= t_end + 1e-9)
    if sel.sum() >= 5:
        g_run = float(np.polyfit(t[sel], np.log(a_end[sel]), 1)[0])
        g_lin = float(np.polyfit(t[sel], np.log(lin[sel]), 1)[0])
        g_box = float(np.polyfit(t[sel], np.log(a_box[sel]), 1)[0])
        err = (g_run - g_lin) / ION_BEAM_GAMMA
        verdict = Verdict("pass" if abs(err) <= ION_BEAM_TOL else "fail",
                          f"mode m = 4 on the last wavelength (x ≥ {lo * h:.0f} d_i), Ω_ci t = {t[sel][0]:.3g}…{t[sel][-1]:.3g} "
                          f"(before the beam injected at −x reaches it): growth rate {g_run:.4f} Ω_ci against "
                          f"{g_lin:.4f} of the linear solution with the same seed, error {err:+.1%} of "
                          f"γ = {ION_BEAM_GAMMA}, tolerance {ION_BEAM_TOL:.0%}. Over the whole open box "
                          f"{g_box:.4f}: the inflow resets the mode")
    else:
        verdict = Verdict("fail", f"fewer than 5 records in Ω_ci t = {ION_BEAM_T0}…{t_end:.3g}")
    fig, ax = plt.subplots(figsize=(7, 3.4))
    ax.semilogy(t, a_end, label="|m = 4|, last wavelength")
    ax.semilogy(t, a_box, label="|m = 4|, whole box")
    ax.semilogy(t, lin, "k--", label="linear solution, same seed")
    ax.axvspan(ION_BEAM_T0, t_end, color="g", alpha=0.1, label="fit window")
    ax.set_xlabel(tl)
    ax.legend()
    ax.grid(alpha=0.3)
    parts.insert(0, fig_html(fig, "Growth of the fastest mode against the linear initial-value solution"))
    return verdict, "".join(parts)


def grid_step_in_di(run, prefix):
    """h / d_i of the run. The c_Wpi column of a dump holds the local d_i / h,
    so the first dump of a plane with the background density gives it."""
    _, path = run.diag_series(prefix)[0]
    return 1.0 / float(np.median(read_dump(path)["c_Wpi"]))


def case_whistler(run):
    prefix = [p for p in run.diag_prefixes() if p.startswith("all_z")][0]
    cache_file = run.cache / "point_series.npz"
    series = run.diag_series(prefix)
    if cache_file.is_file() and len(np.load(cache_file)["steps"]) == len(series):
        c = np.load(cache_file)
        steps, bx, by = c["steps"], c["bx"], c["by"]
    else:
        steps = np.asarray([s for s, _ in series])
        bx, by = [], []
        for _, p in series:
            df = read_dump(p)
            bx.append(df["Bx"].mean())
            by.append(df["By"].mean())
        bx, by = np.asarray(bx), np.asarray(by)
        np.savez(cache_file, steps=steps, bx=bx, by=by)
    t, tl = run.time_axis(steps, 1.0)
    b = bx + 1j * by
    # Two-tone fit b(t) = A1 exp(-i w1 t) + A2 exp(-i w2 t): the record is
    # only ~5 periods long, so an FFT bin (2 pi / T) cannot split the lines.
    from scipy.optimize import least_squares

    def resid(p):
        w1, w2, a1r, a1i, a2r, a2i = p
        model = (a1r + 1j * a1i) * np.exp(-1j * w1 * t) + (a2r + 1j * a2i) * np.exp(-1j * w2 * t)
        r = b - model
        return np.concatenate([r.real, r.imag])

    scale = np.max(np.abs(b))
    best = None
    for s1 in (1, -1):
        for s2 in (1, -1):
            p0 = [s1 * W_WHISTLER, s2 * W_ION_CYCLOTRON, scale / 2, 0, scale / 2, 0]
            r = least_squares(resid, p0)
            if best is None or r.cost < best.cost:
                best = r
    w1, w2 = best.x[0], best.x[1]
    a1 = abs(best.x[2] + 1j * best.x[3])
    a2 = abs(best.x[4] + 1j * best.x[5])
    rel = np.sqrt(2 * best.cost) / np.linalg.norm(b)
    fig, ax = plt.subplots(figsize=(7, 3.4))
    ax.plot(t, bx, label="Bx")
    ax.plot(t, by, label="By")
    ax.set_xlabel(tl)
    ax.legend()
    ax.grid(alpha=0.3)
    ax.set_title(f"B⊥ in plane {prefix} (plane mean)")
    pad = 16 * len(t)
    spec = np.fft.fftshift(np.abs(np.fft.fft(b - b.mean(), pad)))
    # np.fft.fft sums b exp(-i w t), so a line b ~ exp(-i w0 t) peaks at -w0:
    # flip the axis to the fit's convention.
    w = -np.fft.fftshift(np.fft.fftfreq(pad, d=t[1] - t[0])) * 2 * np.pi
    fig2, ax2 = plt.subplots(figsize=(7, 3.4))
    ax2.plot(w, spec / spec.max(), label="|FFT(Bx + iBy)|, zero-padded")
    for wv, lab, col in ((W_WHISTLER, "whistler 0.640", "r"), (W_ION_CYCLOTRON, "ion cyclotron 0.390", "b")):
        ax2.axvline(wv, color=col, ls="--", label=lab)
        ax2.axvline(-wv, color=col, ls="--")
    for wf in (w1, w2):
        ax2.axvline(wf, color="k", ls=":")
    ax2.set_xlim(-2, 2)
    ax2.set_xlabel(r"$\omega/\Omega_{ci}$ in $B_x + iB_y \propto e^{-i\omega t}$ (sign = sense of rotation)")
    ax2.legend(fontsize=8)
    ax2.grid(alpha=0.3)
    rows = [["line 1", f"{w1:+.4f}", f"{a1:.3e}"], ["line 2", f"{w2:+.4f}", f"{a2:.3e}"]]
    # The two branches rotate in opposite senses; |omega| tells them apart.
    w_hi, w_lo = sorted((abs(w1), abs(w2)), reverse=True)
    err = (w_hi / W_WHISTLER - 1, w_lo / W_ION_CYCLOTRON - 1)
    WHISTLER_FITS[run.name] = err
    kh = WHISTLER_KD * grid_step_in_di(run, prefix)
    wd_hi, wd_lo = whistler_branches(WHISTLER_KD * np.sin(kh / 2) / (kh / 2))
    err_d = (w_hi / wd_hi - 1, w_lo / wd_lo - 1)
    ok = all(abs(e) <= WHISTLER_TOL for e in err_d)
    text = (f"two-line fit (kh = {kh:.4f}): whistler {w_hi:.4f}, discrete {wd_hi:.4f} ({err_d[0]:+.3%}), "
            f"theory {W_WHISTLER:.4f} ({err[0]:+.2%}); ion cyclotron {w_lo:.4f}, discrete {wd_lo:.4f} "
            f"({err_d[1]:+.3%}), theory {W_ION_CYCLOTRON:.4f} ({err[1]:+.2%}); fit residual {rel:.2%}; "
            f"bound ±{WHISTLER_TOL:.1%} from discrete on both lines")
    coarse = WHISTLER_FITS.get("whistler-dispersion-coarse")
    if run.name == "whistler-dispersion-fine":
        if coarse is None:
            ok = False
            text += "; convergence order not measured: no COARSE run in this report"
        else:
            order = [np.log2(abs(c) / abs(f)) if f != 0 else np.inf for c, f in zip(coarse, err)]
            in_range = all(WHISTLER_ORDER[0] <= o <= WHISTLER_ORDER[1] for o in order)
            ok = ok and in_range
            text += (f"; convergence order against COARSE: whistler {order[0]:.2f}, ion cyclotron {order[1]:.2f} "
                     f"(bound {WHISTLER_ORDER[0]}–{WHISTLER_ORDER[1]})")
    verdict = Verdict("pass" if ok else "fail", text)
    # Spatial picture: the wave runs along z, so take B_perp(z) (mean over
    # x, y) from every n-th whole-grid dump.
    every = max(1, len(run.grid_dumps()) // MAX_FRAMES)
    d = run.whole_grid_reduced(line_profile("Z", ["Bx", "By"]), f"profile_Z_every{every}", every=every)
    tz, _ = run.time_axis(d["steps"], float(d["B_mean"][0]))
    coord = d["coord"][0]
    body = (table_html(rows, ["", "ω / Ω_ci", "amplitude"]) + fig_html(fig)
            + fig_html(fig2, "Dashed: theory (both branches, both signs); dotted: fit. FFT resolution 2π/T = "
                       f"{2 * np.pi / (t[-1] - t[0]):.3f}, hence the frequencies come from the fit")
            + fig_html(space_time(coord, tz, d["Bx"], "node Z", tl, "Bx(z, t), mean over x, y"))
            + line_animation(coord, tz, [d["Bx"], d["By"]], ["Bx", "By"], "node Z", tl, "B⊥(z)"))
    return verdict, body


def config_word(run, key):
    """The text value of a line `key  value` in the run's opic_config.txt."""
    value = config_value(run.config_text, key)
    if value is None:
        raise RuntimeError(f"opic_config.txt has no '{key}' line")
    return value.split()[0]


def magnetosonic_y_face_factor(run, kh):
    """Q, the deposit-gather factor of the ions' y faces (see MAGNETOSONIC_TOL).
    The relation is derived for Standard and for Pair order 2 only."""
    law = config_word(run, "Ohm law")
    # Builds with a single interpolation order do not write this line; their
    # order is 2.
    order = (config_value(run.config_text, "Ohm exp. interp order") or "2").split()[0]
    scatter = config_word(run, "scatter")
    if law not in ("Standard", "Pair") or order != "2":
        raise RuntimeError(f"no discrete relation derived for Ohm law {law}, order {order}")
    if scatter == "Standard":
        return 1.0, scatter
    if scatter == "CompatibleQuadratic":
        return (3 + np.cos(kh)) / 4, scatter
    raise RuntimeError(f"no discrete relation derived for scatter {scatter}")


def magnetosonic_discrete(kd, kh, q=1.0):
    """omega_d / Omega_ci; q = 1 for CIC (see MAGNETOSONIC_TOL)."""
    a = kh / 2
    return kd * np.sqrt((np.sin(a) / a) ** 2 * np.cos(a) ** 4 + (1 - q * np.cos(a) ** 2) ** 2 / kd**2)


def case_magnetosonic(run):
    """Bz at the centre cell of the mid x-plane against time; fit
    A sin(w t) + B cos(w t) + C and compare w with the discrete omega_d."""
    prefix = [p for p in run.diag_prefixes() if p.startswith("all_x")][0]
    cache_file = run.cache / "centre_series.npz"
    series = run.diag_series(prefix)
    if cache_file.is_file() and len(np.load(cache_file)["steps"]) == len(series):
        c = np.load(cache_file)
        steps, bz = c["steps"], c["bz"]
    else:
        steps = np.asarray([s for s, _ in series])
        bz = []
        for _, p in series:
            _, _, plane = to_plane(read_dump(p), "Bz", "Y", "Z")
            bz.append(plane[plane.shape[0] // 2, plane.shape[1] // 2])
        bz = np.asarray(bz)
        np.savez(cache_file, steps=steps, bz=bz)
    t, tl = run.time_axis(steps, float(np.mean(bz)))
    from scipy.optimize import least_squares

    def resid(p):
        w, a, b, c0 = p
        return a * np.sin(w * t) + b * np.cos(w * t) + c0 - bz

    span = np.max(bz) - np.min(bz)
    best = min((least_squares(resid, [MAGNETOSONIC_KD * f, span / 2, 0, np.mean(bz)]) for f in (0.8, 1.0, 1.2)),
               key=lambda r: r.cost)
    w, a, b, c0 = best.x
    w = abs(w)
    kh = MAGNETOSONIC_KD * grid_step_in_di(run, prefix)
    q, scatter = magnetosonic_y_face_factor(run, kh)
    w_d = magnetosonic_discrete(MAGNETOSONIC_KD, kh, q)
    err_d = w / w_d - 1
    err = w / MAGNETOSONIC_KD - 1
    rel = np.sqrt(2 * best.cost) / np.linalg.norm(bz - c0)
    ok = abs(err_d) <= MAGNETOSONIC_TOL
    text = (f"fit of Bz(t) at the box centre: ω = {w:.4f} Ω_ci; discrete ω_d = {w_d:.4f} Ω_ci "
            f"(kh = {kh:.4f}, k d_i = {MAGNETOSONIC_KD:.4f}, scatter {scatter}, Q = {q:.4f}): "
            f"{err_d:+.2%}, bound ±{MAGNETOSONIC_TOL:.1%}; "
            f"theory k V_A = {MAGNETOSONIC_KD:.4f} Ω_ci: ω {err:+.2%}, ω_d {w_d / MAGNETOSONIC_KD - 1:+.2%}; "
            f"fit residual {rel:.2%}")
    fig, ax = plt.subplots(figsize=(7, 3.4))
    ax.plot(t, bz - c0, "o", ms=3, label="Bz − C, centre cell of the mid x-plane")
    tt = np.linspace(t[0], t[-1], 400)
    ax.plot(tt, a * np.sin(w * tt) + b * np.cos(w * tt), "k-", lw=1, label=f"fit, ω = {w:.4f}")
    ax.set_xlabel(tl)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    _, profiles = case_wave_profile(run, "X", ["Bz", "NP"], "Bz − 1, NP − 1")
    return Verdict("pass" if ok else "fail", text), fig_html(fig) + profiles


HANDLERS = {
    "uniform-equilibrium": case_uniform,
    "uniform-equilibrium-ngp": case_uniform,
    "uniform-equilibrium-tsc": case_uniform,
    "linear-magnetosonic": case_magnetosonic,
    "linear-magnetosonic-pair2": case_magnetosonic,
    "field-loop-divb": case_divb,
    "orszag-tang-2d": case_divb,
    "inflow-density-conservation": case_inflow,
    "ion-beam-unstable": case_ion_beam,
    "whistler-dispersion-coarse": case_whistler,
    "whistler-dispersion-fine": case_whistler,
}

CSS = """
body{font-family:Segoe UI,Arial,sans-serif;max-width:1100px;margin:1.5em auto;padding:0 1em;color:#222}
table{border-collapse:collapse;margin:.8em 0}td,th{border:1px solid #ccc;padding:.3em .6em;font-size:14px;text-align:left}
th{background:#f2f2f2}figure{display:inline-block;margin:.5em}figcaption{font-size:13px;color:#555;max-width:640px}
.pass{background:#d9f2d9}.fail{background:#f8d0d0}.smoke{background:#fff3c4}.error{background:#f8d0d0}
details{margin:.6em 0;border:1px solid #ddd;padding:.3em .6em}summary{cursor:pointer;font-weight:600}
iframe{width:100%;height:1100px;border:0}pre{background:#f7f7f7;padding:.5em;font-size:12px;overflow:auto}
"""

KIND_TEXT = {"pass": "PASS", "fail": "FAIL", "smoke": "SMOKE", "error": "ERROR"}


# What each case sets up and what it checks; shown at the top of its page.
# Units: B0 in gauss, n0 in cm^-3, d_i = c/omega_pi, V_A the Alfven speed.
_UNIFORM = ("Uniform plasma at rest in a uniform magnetic field, 17<sup>3</sup> nodes, 4 steps{shape}. "
            "This is an exact equilibrium, and the scheme must keep it. "
            "<b>Criterion</b> (runner, last whole-grid dump): |NP_mean &minus; 1|, rms NP error, rms ion velocity, "
            "rms E and max |div B| all &le; 5e-2 in normalized units.")
_WHISTLER = ("Circularly polarized seed &delta;B<sub>x</sub> + i&delta;B<sub>y</sub> = 10<sup>-6</sup> B0 e<sup>ikz</sup> "
             "on B0 = 100 G along z, with k d_i = 0.5 and 7 wavelengths along z; {grid}; 500 steps = 10/&Omega;<sub>ci</sub>. "
             "The seed excites both cold Hall-MHD branches with this k: the whistler, &omega; = 0.6404 &Omega;<sub>ci</sub>, "
             "and the ion-cyclotron wave, &omega; = 0.3904 &Omega;<sub>ci</sub>. The page fits two lines to the "
             "plane-mean B<sub>&perp;</sub>(t) and compares them with theory. The Standard scheme's discrete "
             "relation along B0 is the same with k replaced by the Yee symbol K = (2/h) sin(kh/2): the face "
             "averages of Ohm's law run across the wave, and the ions sit on the planes of the transverse "
             "faces, so the CIC deposit and gather do not smooth along z. kh is k d_i times h/d_i of the run. "
             "The transverse walls leave the interior field of this wave untouched, so 12 nodes across are "
             "enough. {criterion}")
DESCRIPTIONS = {
    "uniform-equilibrium": _UNIFORM.format(shape=", default particle shape"),
    "uniform-equilibrium-ngp": _UNIFORM.format(shape=", NGP particle shape (push, NGP deposition, field solve)"),
    "uniform-equilibrium-tsc": _UNIFORM.format(shape=", TSC particle shape (push, TSC deposition, field solve)"),
    "linear-magnetosonic": ("Perpendicular fast magnetosonic wave: B0 = 100 G along z, n0 = 10<sup>15</sup>, "
                            "NP and B<sub>z</sub> perturbed in phase, &prop; 1 + 10<sup>-3</sup> sin(kx), with "
                            "&delta;v<sub>x</sub> = 10<sup>-3</sup> V_A sin(kx), a wave travelling along +x. "
                            "129&times;12&times;12 nodes, h = 1 cm, 8 wavelengths of 16 cm (k d_i = 0.283); "
                            "2250 steps = 45/&Omega;<sub>ci</sub>, two periods. With cold massless electrons the hybrid model gives "
                            "&omega; = k V_A exactly. The Standard scheme lowers it to &omega;<sub>d</sub> = k V_A "
                            "[sinc<sup>2</sup>(kh/2) cos<sup>4</sup>(kh/2) + sin<sup>4</sup>(kh/2)/(k d_i)<sup>2</sup>]<sup>1/2</sup>, "
                            "&minus;3.48 % here: Yee differences give the sinc; the two face averages of the electron "
                            "velocity in the motional term and the CIC deposit and gather of the ion velocity, half a "
                            "cell along x, each give cos(kh/2); the last term is the ion's own v&times;B that the "
                            "smoothed ion velocity in Ohm's law no longer cancels. kh is k d_i times h/d_i of the run. "
                            "<b>Criterion</b>: the frequency fitted to B<sub>z</sub>(t) at the box centre is within "
                            "0.5 % of &omega;<sub>d</sub>, so the scheme's error is held at its present level."),
    "linear-magnetosonic-pair2": ("The wave of linear-magnetosonic, run with the Pair2 Ohm law (order 2), whose particles "
                                  "use the CompatibleQuadratic shape: linear along the axis of a face component, "
                                  "quadratic along the two others. On the uniform background Pair2 averages four faces "
                                  "as Standard does, and the x-face weight along x is linear as in CIC. The y face lies "
                                  "on the ion's x, where the quadratic weights give Q = (3 + cos kh)/4 instead of 1; "
                                  "the magnetic force does not pass those faces, so Q enters only the last term: "
                                  "&omega;<sub>d</sub> = k V_A [sinc<sup>2</sup>(kh/2) cos<sup>4</sup>(kh/2) + "
                                  "(1 &minus; Q cos<sup>2</sup>(kh/2))<sup>2</sup>/(k d_i)<sup>2</sup>]<sup>1/2</sup>, "
                                  "&minus;2.37 % here (Standard: &minus;3.48 %). Q is taken from the scatter the run "
                                  "logged. Resistivity is zero: it would damp the wave. <b>Criterion</b>: the frequency "
                                  "fitted to B<sub>z</sub>(t) at the box centre is within 0.5 % of &omega;<sub>d</sub>, "
                                  "so the scheme's error is held at its present level."),
    "field-loop-divb": ("Weak azimuthal field loop, radius 0.22 L in the x&ndash;y plane, added to B0 = 100 G along z "
                        "and carried by a uniform flow (v<sub>x</sub>, v<sub>y</sub>) = (10<sup>3</sup>, 5&middot;10<sup>2</sup>) cm/s; "
                        "33<sup>3</sup> nodes, 8 steps. The field update must keep div B = 0. "
                        "<b>Criterion</b>: max |div B| &le; 10<sup>-3</sup> at the last step "
                        "(centred differences, node spacing 1)."),
    "orszag-tang-2d": ("Small-amplitude Orszag&ndash;Tang-type pattern on a guide field B0 = 100 G along z: "
                       "&delta;B<sub>x</sub> = &minus;10<sup>-6</sup> B0 sin(ky), &delta;B<sub>y</sub> = 10<sup>-6</sup> B0 sin(2kx), "
                       "velocity (&minus;10<sup>-6</sup> sin ky, 10<sup>-6</sup> sin kx) cm/s; 33<sup>3</sup> nodes, 8 steps. "
                       "The run stays linear, so this is not the nonlinear vortex problem. "
                       "<b>Criterion</b>: max |div B| &le; 10<sup>-3</sup> at the last step."),
    "inflow-density-conservation": ("No magnetic field. Uniform plasma, n0 = 10<sup>15</sup>, drifts along x at "
                                    "10<sup>6</sup> cm/s through a 21-node box; particles are injected at the inflow wall. "
                                    "2000 steps. <b>Criterion</b>, the same as tools/verify_inflow_density.py and "
                                    "re-implemented here: NP at the box centre stays within 2 % of the "
                                    "background after 3 warm-up records. With one macroparticle per cell on a regular "
                                    "lattice, linear (CIC) weighting gives exactly NP = 1, so the check finds gaps "
                                    "and seams of the injection, not noise."),
    "ion-beam-unstable": ("Cold proton beam, V_b = 10 V_A with beam fraction f_b = 0.05, through a cold core at rest; "
                          "B0 along x. Box of 189&times;12&times;12 nodes, h &asymp; 1.0 d_i, holding 4 wavelengths of the "
                          "fastest mode (|k| d_i = 0.134); seed 10<sup>-5</sup> B0; 2&times;2&times;2 particles per cell; "
                          "6000 steps = 30/&Omega;<sub>ci</sub>. Linear theory (docs/model/ion_beam_dispersion.py) gives "
                          "growth rate &gamma; = 0.2981 &Omega;<sub>ci</sub> and &omega;<sub>r</sub> = 0.4032 "
                          "&Omega;<sub>ci</sub> for box mode m = 4. The box is open along x: the beam leaves at +x and "
                          "enters unperturbed at &minus;x, so the mode is reset from the inflow end. "
                          "<b>Criterion</b>: on the last wavelength of the box, before the fresh beam reaches it "
                          "(&Omega;<sub>ci</sub>t = 5 &hellip; x/V<sub>b</sub>), the growth rate of mode m = 4 matches "
                          "that of the linear initial-value solution with the same seed within 5 % of &gamma;."),
    "whistler-dispersion-coarse": _WHISTLER.format(
        grid="h = 2 d_i, 12&times;12&times;45 nodes",
        criterion="<b>Criterion</b>: both fitted frequencies within 0.1 % of the discrete ones "
                  "(&minus;5.06 % and &minus;3.14 % from theory), so the scheme's error is held at its present level."),
    "whistler-dispersion-fine": _WHISTLER.format(
        grid="h = 1 d_i, 12&times;12&times;89 nodes",
        criterion="<b>Criterion</b>: both fitted frequencies within 0.1 % of the discrete ones "
                  "(&minus;1.28 % and &minus;0.78 % from theory), so the scheme's error is held at its present "
                  "level; and the convergence order log<sub>2</sub>(error<sub>COARSE</sub>/error<sub>FINE</sub>) "
                  "against theory between 1.5 and 2.5 on both lines."),
}


def run_facts(run):
    return [
        ["run directory", html.escape(str(run.path))],
        ["task", html.escape(run.task)],
        ["completion", html.escape(f"SUCCESS in {run.success}") if run.success else "<b>no SUCCESS line</b>"],
        ["openpic.log.err", "empty" if not run.err.strip() else f"<b>{len(run.err)} bytes</b>"],
        ["run time, s", fmt(run.run_seconds)],
        ["nodes / particles / steps", fmt(f"{run.nodes} / {run.particles} / {run.steps}")],
        ["tau, s", fmt(run.tau)],
    ]


def build_case(run, out_dir):
    handler = HANDLERS.get(run.name)
    try:
        if not run.success or run.err.strip():
            raise RuntimeError("the run did not finish cleanly (no SUCCESS, or output in openpic.log.err)")
        if handler is None:
            raise RuntimeError("make_verification_report.py has no handler for this case")
        verdict, body = handler(run)
    except Exception as exc:  # noqa: BLE001 -- one bad case must not stop the report
        verdict, body = Verdict("error", html.escape(f"{type(exc).__name__}: {exc}")), ""
    page = (f"<!DOCTYPE html><html lang='en'><meta charset='utf-8'><title>{run.name}</title><style>{CSS}</style>"
            f"<h1>{run.name}</h1>"
            f"<p>{DESCRIPTIONS.get(run.name, '')}</p>"
            f"<p class='{verdict.kind}'><b>{KIND_TEXT[verdict.kind]}</b>: {verdict.text}</p>"
            + table_html(run_facts(run), ["", ""]) + body + energy_section(run) + "</html>")
    (out_dir / f"{run.name}.html").write_text(page, encoding="utf-8")
    return verdict


def save_entry(run, verdict, out_dir):
    """Keeps the index row of a case in <out>/entries/<name>.json. The runner
    builds the report one case at a time, and the index of each call lists
    the cases of the earlier calls as well."""
    entries = out_dir / "entries"
    entries.mkdir(exist_ok=True)
    entry = {"name": run.name, "kind": verdict.kind, "text": verdict.text,
             "run_seconds": run.run_seconds, "nodes": f"{run.nodes}"}
    (entries / f"{run.name}.json").write_text(json.dumps(entry), encoding="utf-8")


def build_index(stamp, out_dir):
    order = list(HANDLERS)
    entries = [json.loads(p.read_text(encoding="utf-8")) for p in (out_dir / "entries").glob("*.json")]
    entries.sort(key=lambda e: (order.index(e["name"]) if e["name"] in order else len(order), e["name"]))
    rows = []
    for e in entries:
        rows.append([f"<a href='{e['name']}.html'>{e['name']}</a>",
                     f"<span class='{e['kind']}'>{KIND_TEXT[e['kind']]}</span>",
                     fmt(e["run_seconds"]), fmt(e["nodes"]), e["text"]])
    legend = ("<p><b>PASS/FAIL</b>: the case has a quantitative criterion (the runner's or the case's own), "
              "and the run met it or missed it. <b>SMOKE</b>: the runner only checks that the run finished "
              "and its dump can be read; the numbers on the case page are for judging by eye. "
              "<b>ERROR</b>: the run did not finish cleanly, or its page could not be built.</p>")
    frames = "".join(f"<details><summary>{e['name']} — {KIND_TEXT[e['kind']]}</summary>"
                     f"<iframe loading='lazy' src='{e['name']}.html'></iframe></details>"
                     for e in entries)
    page = (f"<!DOCTYPE html><html lang='en'><meta charset='utf-8'><title>OpenPIC verification {stamp}</title>"
            f"<style>{CSS}</style><h1>OpenPIC verification, run {stamp}</h1>" + legend
            + table_html(rows, ["case", "result", "run time, s", "nodes", "what was checked"])
            + "<h2>Case pages</h2>" + frames
            + "</html>")
    (out_dir / "index.html").write_text(page, encoding="utf-8")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root", type=Path)
    ap.add_argument("--stamp")
    ap.add_argument("--out", type=Path)
    ap.add_argument("--cache", type=Path)
    ap.add_argument("--case", action="append", help="only these case names (repeatable)")
    ap.add_argument("--extra", action="append", default=[], metavar="NAME=DIR",
                    help="also a run made by hand in DIR (e.g. ion-beam-unstable=<case dir>); repeatable")
    args = ap.parse_args()
    sys.stdout.reconfigure(encoding="utf-8")
    # A run directory holds its main.lua; this skips the report and its cache.
    dirs = [p for p in args.root.rglob("VV_*_*")
            if re.match(r"VV_.+_\d{8}_\d{6}$", p.name) and (p / "main.lua").is_file()]
    stamps = sorted({p.name[-15:] for p in dirs})
    if not stamps and not args.extra:
        sys.exit(f"no VV_<case>_<stamp> run directories under {args.root}")
    # Runs made by hand only (--extra): the report is labelled "manual".
    stamp = args.stamp or (stamps[-1] if stamps else "manual")
    out = args.out or args.root / f"VV_report_{stamp}"
    cache = args.cache or out / "cache"
    out.mkdir(parents=True, exist_ok=True)
    order = list(HANDLERS)
    runs = []
    for p in dirs:
        if p.name.endswith(stamp):
            name = p.name[3:-16]
            if args.case and name not in args.case:
                continue
            runs.append(Run(p, name, cache))
    for item in args.extra:
        name, _, path = item.partition("=")
        runs.append(Run(Path(path), name, cache))
    runs.sort(key=lambda r: (order.index(r.name) if r.name in order else len(order), r.name))
    verdicts = []
    for run in runs:
        print(f"== {run.name}", flush=True)
        v = build_case(run, out)
        print(f"   {KIND_TEXT[v.kind]}: {v.text}", flush=True)
        save_entry(run, v, out)
        verdicts.append(v)
    build_index(stamp, out)
    print(f"index: {out / 'index.html'}")
    # Non-zero when a case failed or could not be measured: the runner
    # takes its verdict on a case from this exit code.
    if any(v.kind in ("fail", "error") for v in verdicts):
        sys.exit(1)


if __name__ == "__main__":
    main()

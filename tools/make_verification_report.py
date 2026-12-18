#!/usr/bin/env python3
"""HTML report of the OpenPIC verification runs.

Builds one self-contained page per verification run (status, plots,
animations; images embedded as base64) and an index page that gathers
them: a summary table plus every case page in a collapsible frame.

Input is the run directories that tools/Run-VerificationBenchmarks.ps1
leaves next to each case: <case dir parent>/VV_<name>_<stamp>.  Whole-grid
dumps are taken from the step archives (<step>.7z) and extracted into a
cache directory outside the run directories; plane dumps are read from
diag/.  Reduced data are kept in the cache, so a second call is fast.

Usage:
    python tools/make_verification_report.py <04_VERIFICATION dir>
        [--stamp 20261216_220001] [--out DIR] [--cache DIR]
        [--case NAME ...] [--extra NAME=RUN_DIR ...]

Defaults: the latest stamp found; out = <root>/VV_report_<stamp>;
cache = <out>/cache.
"""

import argparse
import base64
import html
import io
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
W_WHISTLER = (WHISTLER_KD**2 + np.sqrt(WHISTLER_KD**4 + 4 * WHISTLER_KD**2)) / 2
W_ION_CYCLOTRON = (-WHISTLER_KD**2 + np.sqrt(WHISTLER_KD**4 + 4 * WHISTLER_KD**2)) / 2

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
        self.config = parse_config(read_text(path / "opic_config.txt"))
        m = re.search(r"nodes=\((\d+),(\d+),(\d+)\) particles=(\d+) tau=([0-9.eE+-]+) steps=(\d+)", self.log)
        self.nodes = tuple(int(m.group(i)) for i in (1, 2, 3)) if m else None
        self.particles = int(m.group(4)) if m else None
        self.tau = float(m.group(5)) if m else float(self.config.get("tau", "nan"))
        self.steps = int(m.group(6)) if m else None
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

    # Time axis: Omega_ci t when there is a guide field, microseconds otherwise.
    def time_axis(self, steps, b_mean):
        b_gauss = b_mean * self.b_scale
        if np.isfinite(b_gauss) and b_gauss > 1e-9:
            return np.asarray(steps) * self.tau * WCI_PER_GAUSS * b_gauss, r"$\Omega_{ci} t$"
        return np.asarray(steps) * self.tau * 1e6, "t, µs"

    def archives(self):
        items = []
        for p in self.path.glob("*.7z"):
            if p.stem.isdigit():
                items.append((int(p.stem), p))
        return sorted(items)

    def diag_series(self, prefix):
        """Sorted (step, path) of diag/<prefix>_grd_<step>.dat."""
        items = []
        for p in (self.path / "diag").glob(prefix + "_grd_*.dat"):
            m = re.search(r"_grd_(\d+)\.dat$", p.name)
            if m:
                items.append((int(m.group(1)), p))
        return sorted(items)

    def diag_prefixes(self):
        names = set()
        for p in (self.path / "diag").glob("*_grd_*.dat"):
            names.add(re.sub(r"_grd_\d+\.dat$", "", p.name))
        return sorted(names)

    def whole_grid_reduced(self, reducer, key, every=1):
        """Apply reducer(df) to the whole-grid dump of each archive (every n-th);
        results cached in <cache>/<key>.npz as stacked arrays."""
        cache_file = self.cache / (key + ".npz")
        archives = self.archives()[::every]
        if cache_file.is_file():
            data = np.load(cache_file, allow_pickle=False)
            if len(data["steps"]) == len(archives):
                return {k: data[k] for k in data.files}
        steps, rows = [], []
        work = Path(tempfile.mkdtemp(dir=self.cache))
        try:
            for step, archive in archives:
                subprocess.run(
                    ["7z", "e", "-y", "-o" + str(work), str(archive), "all_xyz_grd_*"],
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
    if run.name == "ion-beam-unstable":
        # Theory (docs/paper/ion_beam_dispersion.txt): m = 4 of the box is the
        # fastest root, gamma 0.2981, omega_r +0.4032.  The growing helicity is
        # By + iBz ~ exp(-i k x) (m = -4); the seed's other half does not grow
        # at this rate.  Growth window: from twice the seed level to a tenth
        # of the final amplitude, before saturation.
        c4 = mode_coefficient(d["By"], d["Bz"], -4)
        a4 = np.abs(c4)
        sel = (a4 > 2 * a4[0]) & (a4 < a4[-1] / 10) & (t > 0)
        if sel.sum() >= 3:
            gamma = float(np.polyfit(t[sel], np.log(a4[sel]), 1)[0])
            omega = float(np.polyfit(t[sel], np.unwrap(np.angle(c4[sel])), 1)[0])
            ok = abs(gamma / 0.2981 - 1) <= 0.15
            verdict = Verdict("pass" if ok else "fail",
                              f"measured: γ = {gamma:.4f} Ω_ci ({gamma / 0.2981 - 1:+.1%} vs theory 0.2981, tolerance 15 %), "
                              f"ω_r = {abs(omega):.4f} Ω_ci (theory 0.4032); mode m = 4, fit window Ω_ci t = {t[sel][0]:.3g}…{t[sel][-1]:.3g}")
            fig, ax = plt.subplots(figsize=(7, 3.4))
            ax.semilogy(t, a4, label="|m = 4|, simulation")
            t0 = t[sel][0]
            ax.semilogy(t, a4[sel][0] * np.exp(0.2981 * (t - t0)), "k--", label="theory γ = 0.2981")
            ax.semilogy(t, a4[sel][0] * np.exp(gamma * (t - t0)), "r:", label=f"fit γ = {gamma:.3f}")
            ax.axvspan(t[sel][0], t[sel][-1], color="g", alpha=0.1, label="fit window")
            ax.set_ylim(a4.min() / 2, a4.max() * 3)
            ax.set_xlabel(tl)
            ax.legend()
            ax.grid(alpha=0.3)
            parts.insert(0, fig_html(fig, "Growth of the fastest mode against linear theory"))
        else:
            verdict = Verdict("fail", "no exponential growth window found for mode m = 4")
    else:
        a = [mode_amplitude(coord, d["By"], d["Bz"], m) for m in range(1, 7)]
        ratio = max(x[-1] / x[0] for x in a if x[0] > 0)
        verdict = Verdict("smoke", f"no growth expected: V_b = 2 V_A, f_b = 0.1 is linearly stable "
                                   f"(docs/paper/ion_beam_dispersion.txt); largest mode amplitude ratio end/start {ratio:.3g}")
    return verdict, "".join(parts)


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
    text = (f"measured by a two-line fit: ω₁ = {w1:+.4f}, ω₂ = {w2:+.4f} Ω_ci, amplitudes {a1:.2e} / {a2:.2e}, "
            f"fit residual {rel:.2%}; cold Hall-MHD theory at k d_i = 0.5: whistler {W_WHISTLER:.4f}, "
            f"ion cyclotron {W_ION_CYCLOTRON:.4f}")
    verdict = Verdict("smoke", text)
    # Spatial picture: the wave runs along z, so take B_perp(z) (mean over
    # x, y) from every n-th whole grid in the archives.
    every = max(1, len(run.archives()) // MAX_FRAMES)
    d = run.whole_grid_reduced(line_profile("Z", ["Bx", "By"]), f"profile_Z_every{every}", every=every)
    tz, _ = run.time_axis(d["steps"], float(d["B_mean"][0]))
    coord = d["coord"][0]
    body = (table_html(rows, ["", "ω / Ω_ci", "amplitude"]) + fig_html(fig)
            + fig_html(fig2, "Dashed: theory (both branches, both signs); dotted: fit. FFT resolution 2π/T = "
                       f"{2 * np.pi / (t[-1] - t[0]):.3f}, hence the frequencies come from the fit")
            + fig_html(space_time(coord, tz, d["Bx"], "node Z", tl, "Bx(z, t), mean over x, y"))
            + line_animation(coord, tz, [d["Bx"], d["By"]], ["Bx", "By"], "node Z", tl, "B⊥(z)"))
    return verdict, body


HANDLERS = {
    "uniform-equilibrium": case_uniform,
    "uniform-equilibrium-ngp": case_uniform,
    "uniform-equilibrium-tsc": case_uniform,
    "linear-alfven": lambda r: case_wave_profile(r, "Z", ["Bx"], "Bx(z)"),
    "hybrid-condition-valid": lambda r: case_wave_profile(r, "Z", ["Bx"], "Bx(z)"),
    "hybrid-condition-violated": lambda r: case_wave_profile(r, "Z", ["Bx"], "Bx(z)"),
    "linear-magnetosonic": lambda r: case_wave_profile(r, "X", ["Bz", "NP"], "Bz − 1, NP − 1"),
    "field-loop-divb": case_divb,
    "orszag-tang-2d": case_divb,
    "inflow-density-conservation": case_inflow,
    "ion-beam-resonant": case_ion_beam,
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
_HYBRID = ("Alfv&eacute;n-type seed on B0 = 100 G along z: &delta;B<sub>x</sub> = 10<sup>-6</sup> B0 sin(kz), one "
           "wavelength in a 33-node box, h = 1 cm, 40 steps. {which} "
           "This is a smoke pair: compare it with the other page of the pair "
           "(HYBRID_CONDITION_H_GT_CWPI/README.md explains the condition).")
_WHISTLER = ("Circularly polarized seed &delta;B<sub>x</sub> + i&delta;B<sub>y</sub> = 10<sup>-6</sup> B0 e<sup>ikz</sup> "
             "on B0 = 100 G along z, with k d_i = 0.5 and 7 wavelengths along z; {grid}; 1500 steps = 30/&Omega;<sub>ci</sub>. "
             "The seed excites both cold Hall-MHD branches with this k: the whistler, &omega; = 0.6404 &Omega;<sub>ci</sub>, "
             "and the ion-cyclotron wave, &omega; = 0.3904 &Omega;<sub>ci</sub>. The page fits two lines to the "
             "plane-mean B<sub>&perp;</sub>(t) and compares them with theory. The runner itself checks only that the run finishes.")
DESCRIPTIONS = {
    "uniform-equilibrium": _UNIFORM.format(shape=", default particle shape"),
    "uniform-equilibrium-ngp": _UNIFORM.format(shape=", NGP particle shape (push, NGP deposition, field solve)"),
    "uniform-equilibrium-tsc": _UNIFORM.format(shape=", TSC particle shape (push, TSC deposition, field solve)"),
    "linear-alfven": ("Small-amplitude shear Alfv&eacute;n wave on B0 = 100 G along z, n0 = 10<sup>15</sup>: "
                      "&delta;B<sub>x</sub> = 10<sup>-6</sup> B0 sin(kz) and &delta;v<sub>x</sub> = 10<sup>-6</sup> V_A sin(kz), one "
                      "wavelength in a 33-node box, h = 1 cm (1.39 d_i), 8 steps. "
                      "This is a smoke test: the runner checks only that the run finishes. The page shows "
                      "whether the seeded profile is kept."),
    "linear-magnetosonic": ("Small-amplitude compressive (fast magnetosonic) wave across B0 = 100 G along z: NP and "
                            "B<sub>z</sub> are perturbed in phase, &prop; 1 + 10<sup>-6</sup> sin(kx), and "
                            "&delta;v<sub>x</sub> &prop; sin(kx), "
                            "one wavelength in a 33-node box, 8 steps. "
                            "This is a smoke test: the runner checks only that the run finishes."),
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
    "ion-beam-resonant": ("Cold proton beam, V_b = 2 V_A with beam fraction f_b = 0.1, through a cold core along B0 "
                          "(along x). Circularly polarized seed of 10<sup>-7</sup> B0; 25 nodes (4 wavelengths, 6 cells "
                          "each); 47000 steps. By the corrected linear theory "
                          "(docs/paper/ion_beam_instability_derivation.tex) these parameters are stable, so "
                          "no growth is expected and the case tests stability only."),
    "ion-beam-unstable": ("Cold proton beam, V_b = 10 V_A with beam fraction f_b = 0.05, through a cold core at rest; "
                          "B0 along x. Box of 189&times;12&times;12 nodes, h &asymp; 1.0 d_i, holding 4 wavelengths of the "
                          "fastest mode (|k| d_i = 0.134); seed 10<sup>-5</sup> B0; 2&times;2&times;2 particles per cell; "
                          "6000 steps = 30/&Omega;<sub>ci</sub>. Linear theory (docs/paper/ion_beam_dispersion.py, "
                          "branch feature/ion-beam-unstable) gives growth rate &gamma; = 0.2981 &Omega;<sub>ci</sub> and "
                          "&omega;<sub>r</sub> = 0.4032 &Omega;<sub>ci</sub> for box mode m = 4. "
                          "<b>Criterion</b>: the measured &gamma; of mode m = 4 is within 15 % of theory."),
    "hybrid-condition-valid": _HYBRID.format(which="n0 = 10<sup>15</sup> gives h/(c/&omega;<sub>pi</sub>) = 1.39, "
                                                   "so the hybrid condition h &gt; c/&omega;<sub>pi</sub> holds."),
    "hybrid-condition-violated": _HYBRID.format(which="n0 = 10<sup>14</sup> gives h/(c/&omega;<sub>pi</sub>) = 0.44, "
                                                      "so the hybrid condition h &gt; c/&omega;<sub>pi</sub> is violated."),
    "whistler-dispersion-coarse": _WHISTLER.format(grid="h = 2 d_i, 45<sup>3</sup> nodes"),
    "whistler-dispersion-fine": _WHISTLER.format(grid="h = 1 d_i, 89<sup>3</sup> nodes"),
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


def build_index(runs, verdicts, stamp, out_dir):
    rows = []
    for run, v in zip(runs, verdicts):
        rows.append([f"<a href='{run.name}.html'>{run.name}</a>",
                     f"<span class='{v.kind}'>{KIND_TEXT[v.kind]}</span>",
                     fmt(run.run_seconds), fmt(f"{run.nodes}"), v.text])
    legend = ("<p><b>PASS/FAIL</b>: the case has a quantitative criterion (the runner's or the case's own), "
              "and the run met it or missed it. <b>SMOKE</b>: the runner only checks that the run finished "
              "and its dump can be read; the numbers on the case page are for judging by eye. "
              "<b>ERROR</b>: the run did not finish cleanly, or its page could not be built.</p>")
    frames = "".join(f"<details><summary>{run.name} — {KIND_TEXT[v.kind]}</summary>"
                     f"<iframe loading='lazy' src='{run.name}.html'></iframe></details>"
                     for run, v in zip(runs, verdicts))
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
    if shutil.which("7z") is None:
        sys.exit("7z not found on PATH")
    # A run directory holds its main.lua; this skips the report and its cache.
    dirs = [p for p in args.root.rglob("VV_*_*")
            if re.match(r"VV_.+_\d{8}_\d{6}$", p.name) and (p / "main.lua").is_file()]
    stamps = sorted({p.name[-15:] for p in dirs})
    if not stamps:
        sys.exit(f"no VV_<case>_<stamp> run directories under {args.root}")
    stamp = args.stamp or stamps[-1]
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
        verdicts.append(v)
    build_index(runs, verdicts, stamp, out)
    print(f"index: {out / 'index.html'}")


if __name__ == "__main__":
    main()

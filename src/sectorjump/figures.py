"""Figures: annotated heatmaps, an ablation waterfall and mean/std band plots."""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .estimators import STEPS

NAMES = {"err_S": "Shannon entropy jump", "err_lnD": "log-disequilibrium jump",
         "err_I": "persistent current jump"}


def _save(fig: plt.Figure, path: Path) -> None:
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def _annotated(ax: plt.Axes, grid: np.ndarray, xt: list, yt: list, vmax: float) -> None:
    im = ax.imshow(grid, cmap="viridis", vmin=0, vmax=vmax, aspect="auto", origin="lower")
    ax.set_xticks(range(len(xt)), xt)
    ax.set_yticks(range(len(yt)), yt)
    for (i, j), v in np.ndenumerate(grid):
        ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=8,
                color="black" if v > 0.6 * vmax else "white")
    ax.figure.colorbar(im, ax=ax)


def cancellation_map(rows: list[dict], n: int, phi: float, path: Path) -> None:
    """Residual |dS + dlnD| / |dS| over anisotropy and sector boundary."""
    sel = [r for r in rows if r["n"] == n and np.isclose(r["phi"], phi)]
    deltas = sorted({r["delta"] for r in sel})
    ms = sorted({r["M_from"] for r in sel})
    look = {(r["delta"], r["M_from"]): r for r in sel}
    grid = np.array([[look[d, m]["residual_ratio"] for m in ms] for d in deltas])
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    _annotated(ax, grid, [f"{m} to {m + 1}" for m in ms], deltas, 1.0)
    for i, d in enumerate(deltas):
        for j, m in enumerate(ms):
            if not look[d, m]["opposite_sign"]:
                ax.add_patch(plt.Rectangle((j - .47, i - .47), .94, .94, fill=False, ec="black", lw=2, hatch="//"))
    ax.set_xlabel("sector boundary, magnetisation M (units of hbar)")
    ax.set_ylabel("anisotropy Delta (units of J)")
    ax.set_title(f"|dS + dlnD| / |dS|, N = {n} (hatched: same sign)", fontsize=10)
    _save(fig, path)


SHORT = {0: "raw", 3: "corrections 1 to 3", 4: "all four corrections"}


def shot_bands(rows: list[dict], path: Path) -> None:
    """Relative error versus shots for three pipelines, mean and std over seeds."""
    styles = {0: ("o", "-", 0.0), 3: ("s", "--", 0.45), 4: ("^", "-.", 0.8)}
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.6), sharey=True)
    for ax, key in zip(axes, NAMES):
        for step, (mk, ls, c) in styles.items():
            sel = [r for r in rows if r["step"] == step and r["ansatz"] == "sector"]
            xs = sorted({r["shots"] for r in sel})
            vals = [np.array([r[key] for r in sel if r["shots"] == x]) for x in xs]
            mean, std = np.array([v.mean() for v in vals]), np.array([v.std() for v in vals])
            col = plt.cm.viridis(c)
            ax.plot(xs, mean, marker=mk, ls=ls, color=col, label=SHORT[step])
            ax.fill_between(xs, np.maximum(mean - std, 1e-3), mean + std, color=col, alpha=0.2)
        ax.axhline(0.25, color="grey", lw=0.8, ls=":")
        ax.set(xscale="log", yscale="log", title=NAMES[key],
               xlabel="shots per setting and sector (count)")
    axes[0].set_ylabel("relative RMSE (dimensionless)")
    axes[0].legend(fontsize=7)
    _save(fig, path)


def noise_heatmap(rows: list[dict], step: int, path: Path) -> None:
    """Relative error of one pipeline (cumulative ``step``) over gate error and shots."""
    rows = [r for r in rows if r["step"] == step]
    ps = sorted({r["p"] for r in rows})
    shots = sorted({r["shots"] for r in rows})
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 3.8))
    for ax, key in zip(axes, NAMES):
        grid = np.array([[np.mean([r[key] for r in rows if r["p"] == p and r["shots"] == s])
                          for s in shots] for p in ps])
        _annotated(ax, grid, shots, ps, 1.0)
        ax.set(title=NAMES[key] + ", rel. RMSE", xlabel="shots (count)",
               ylabel="depolarising error per CNOT (probability)")
        ax.tick_params(axis="x", labelsize=7)
    fig.suptitle(f"Pipeline: all corrections up to '{STEPS[step]}'", fontsize=10)
    _save(fig, path)


def waterfall(rows: list[dict], p: float, shots: int, path: Path) -> None:
    """Change in mean error (against the noiseless circuit) as each correction is added."""
    rows = [r for r in rows if r["p"] == p]
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.2))
    for ax, key in zip(axes, NAMES):
        means = [np.mean([r[key] for r in rows if r["step"] == s])
                 for s in range(len(STEPS))]
        ax.bar(0, means[0], color=plt.cm.viridis(0.15))
        for s in range(1, len(STEPS)):
            diff = means[s] - means[s - 1]
            ax.bar(s, abs(diff), bottom=min(means[s], means[s - 1]),
                   color=plt.cm.viridis(0.65 if diff <= 0 else 0.95), edgecolor="black", lw=0.5)
            ax.plot([s - 1.4, s + 0.4], [means[s - 1]] * 2, color="black", lw=0.6)
            ax.text(s, max(means[s], means[s - 1]), f"{diff:+.3f}", ha="center", va="bottom", fontsize=7)
        ax.bar(len(STEPS), means[-1], color=plt.cm.viridis(0.4))
        ax.set_xticks(range(len(STEPS) + 1), [*STEPS, "final"], rotation=40, ha="right", fontsize=7)
        ax.set(title=NAMES[key], ylabel="relative RMSE (dimensionless)")
        ax.margins(y=0.12)
    fig.suptitle(f"Corrections scored against the noiseless circuit, p = {p}, {shots} shots (green: lower error)",
                 fontsize=10)
    _save(fig, path)

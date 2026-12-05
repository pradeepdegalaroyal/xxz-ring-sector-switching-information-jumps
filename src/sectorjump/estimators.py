"""Finite-shot estimators of entropy, disequilibrium and current, with error mitigation."""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from numpy.typing import NDArray

from .lattice import popcounts
from .noise import readout_matrix_apply

STEPS = ("raw", "+readout inversion", "+sector post-selection",
         "+finite-shot correction", "+depolarising inversion")


@dataclass(frozen=True)
class Mitigation:
    """Switches of the post-processing pipeline."""

    readout: bool = False
    postselect: bool = False
    finite_shot: bool = False
    depolarising: bool = False

    @staticmethod
    def cumulative(step: int) -> "Mitigation":
        """Pipeline with the first ``step`` corrections switched on."""
        return Mitigation(step >= 1, step >= 2, step >= 3, step >= 4)


def z_estimates(counts: NDArray[np.int64], n_up: int, q: float, signal: float,
                mit: Mitigation) -> tuple[float, float]:
    """Estimate (S, lnD) from Z-basis counts.

    ``signal`` is the calibrated survival probability of the circuit under global
    depolarising noise, used only when ``mit.depolarising`` is set. After sector
    post-selection it is converted to the in-sector signal weight.
    """
    n = int(np.log2(len(counts)))
    shots = counts.sum()
    prob = counts / shots
    if mit.readout:
        prob = readout_matrix_apply(prob, q, inverse=True)
    allowed = np.ones(len(prob), bool)
    kept = float(shots)
    if mit.postselect:
        allowed = popcounts(n) == n_up
        kept = max(2.0, float(counts[allowed].sum()))
        prob = np.where(allowed, prob, 0.0)
    prob = np.clip(prob, 0, None)
    prob = prob / prob.sum()
    collision = float((prob**2).sum())
    support = int((prob > 0).sum())
    bias_s = 0.0
    if mit.finite_shot:
        bias_s = (support - 1) / (2 * kept)  # Miller-Madow
        collision = max((kept * collision - 1) / (kept - 1), 1.0 / allowed.sum())
    if mit.depolarising:
        # p_noisy ~ f p_ideal + (1 - f) uniform on the allowed outcomes
        uniform = allowed / allowed.sum()
        if mit.postselect:
            # white noise survives post-selection only with weight |A| / 2^n
            signal = signal / (signal + (1 - signal) * allowed.sum() / len(allowed))
        inv = np.clip((prob - (1 - signal) * uniform) / signal, 0, None)
        inv = inv / inv.sum()
        d_inv = (collision - (1 - signal**2) / allowed.sum()) / signal**2
        collision = min(max(d_inv, 1.0 / allowed.sum()), 1.0) if mit.finite_shot else float((inv**2).sum())
        prob = inv
    nz = prob[prob > 0]
    return float(-(nz * np.log(nz)).sum()) + bias_s, float(np.log(collision))


@lru_cache(maxsize=None)
def _bond_signs(n: int, i: int) -> NDArray[np.float64]:
    idx = np.arange(2**n)
    parity = ((idx >> i) & 1) ^ ((idx >> ((i + 1) % n)) & 1)
    return 1.0 - 2.0 * parity


def current_estimate(counts: dict[str, NDArray[np.int64]], phi: float, q: float,
                     signal: float, mit: Mitigation) -> float:
    """Persistent current from the four alternating-basis settings.

    Sector post-selection is impossible here because these bases do not
    commute with the magnetisation.
    """
    n = int(np.log2(len(counts["XX"])))
    freq = {k: counts[k] / counts[k].sum() for k in ("XX", "YY", "XY", "YX")}
    alpha = phi / n
    total = 0.0
    for i in range(n):
        s = _bond_signs(n, i)
        even = i % 2 == 0
        xx_yy = s @ freq["XX"] + s @ freq["YY"]
        xy = s @ freq["XY" if even else "YX"]
        yx = s @ freq["YX" if even else "XY"]
        total += -np.sin(alpha) * xx_yy + np.cos(alpha) * (xy - yx)
    value = -total / (4 * n)
    if mit.readout:
        value /= (1 - 2 * q) ** 2
    if mit.depolarising:
        value /= signal
    return float(value)

"""Flux-threaded XXZ ring in a longitudinal field: exact diagonalisation and observables.

H = sum_i J/2 (exp(i phi/N) S+_i S-_{i+1} + h.c.) + J delta Sz_i Sz_{i+1} - h sum_i Sz_i.
Qubit i is bit i of the basis index; bit value 1 means spin up.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy.linalg import eigh

Array = NDArray[np.complex128]


def popcounts(n: int) -> NDArray[np.int64]:
    """Number of up spins of every basis state."""
    idx = np.arange(2**n)
    return sum((idx >> i) & 1 for i in range(n))


def sector_indices(n: int, n_up: int) -> NDArray[np.int64]:
    """Basis indices of the sector with ``n_up`` up spins."""
    return np.flatnonzero(popcounts(n) == n_up)


def _hopping(n: int, phase: complex) -> Array:
    """Sum over ring bonds of ``phase * S+_i S-_{i+1}``."""
    dim = 2**n
    op = np.zeros((dim, dim), dtype=complex)
    idx = np.arange(dim)
    for i in range(n):
        j = (i + 1) % n
        src = idx[(((idx >> i) & 1) == 0) & (((idx >> j) & 1) == 1)]
        op[src ^ (1 << i) ^ (1 << j), src] += phase
    return op


def hamiltonian(n: int, delta: float, phi: float) -> Array:
    """Dense XXZ ring Hamiltonian at zero field (J = 1)."""
    hop = _hopping(n, np.exp(1j * phi / n))
    idx = np.arange(2**n)
    diag = np.zeros(2**n)
    for i in range(n):
        j = (i + 1) % n
        diag += delta * (((idx >> i) & 1) - 0.5) * (((idx >> j) & 1) - 0.5)
    return 0.5 * (hop + hop.conj().T) + np.diag(diag)


def current_operator(n: int, phi: float) -> Array:
    """Persistent spin current operator ``-dH/dphi``."""
    hop = _hopping(n, 1j * np.exp(1j * phi / n) / n)
    return -0.5 * (hop + hop.conj().T)


@dataclass(frozen=True)
class SectorState:
    """Lowest state of one magnetisation sector, embedded in the full space."""

    n: int
    n_up: int
    energy: float
    gap: float
    psi: Array


def ground_state(n: int, n_up: int, delta: float, phi: float, h: Array | None = None) -> SectorState:
    """Exact lowest state of the sector with ``n_up`` up spins."""
    full = hamiltonian(n, delta, phi) if h is None else h
    idx = sector_indices(n, n_up)
    top = min(1, len(idx) - 1)
    vals, vecs = eigh(full[np.ix_(idx, idx)], subset_by_index=[0, top])
    psi = np.zeros(2**n, dtype=complex)
    psi[idx] = vecs[:, 0]
    gap = float(vals[1] - vals[0]) if len(vals) > 1 else float("inf")
    return SectorState(n, n_up, float(vals[0]), gap, psi)


def shannon(prob: NDArray[np.float64]) -> float:
    """Shannon entropy (nats) of an outcome distribution."""
    p = prob[prob > 1e-15]
    return float(-(p * np.log(p)).sum())


def log_disequilibrium(prob: NDArray[np.float64]) -> float:
    """Logarithm of the collision probability sum_x p(x)^2."""
    return float(np.log((prob**2).sum()))


def observables(psi: Array, phi: float) -> dict[str, float]:
    """Shannon entropy, log-disequilibrium and persistent current of a pure state."""
    n = int(np.log2(len(psi)))
    prob = np.abs(psi) ** 2
    cur = np.vdot(psi, current_operator(n, phi) @ psi).real
    return {"S": shannon(prob), "lnD": log_disequilibrium(prob), "I": float(cur)}

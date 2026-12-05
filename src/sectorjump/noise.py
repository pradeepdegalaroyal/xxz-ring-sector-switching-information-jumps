"""Exact density-matrix noise model and measurement distributions."""
from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from .circuits import Ansatz, apply, matrix
from .lattice import Array

SETTINGS = ("Z", "XX", "YY", "XY", "YX")
_H = np.array([[1, 1], [1, -1]], complex) / np.sqrt(2)
_BASIS = {"X": _H, "Y": _H @ np.diag([1, -1j])}


def depolarise_pair(rho: Array, qubits: tuple[int, int], p: float) -> Array:
    """Replace the two qubits by the maximally mixed state with probability ``p``."""
    n = int(np.log2(len(rho)))
    t = rho.reshape((2,) * (2 * n))
    row = [n - 1 - q for q in qubits]
    axes = row + [n + a for a in row]
    moved = np.moveaxis(t, axes, [0, 1, 2, 3])
    reduced = sum(moved[a, b, a, b] for a in (0, 1) for b in (0, 1))
    mixed = np.zeros_like(moved)
    for a in (0, 1):
        for b in (0, 1):
            mixed[a, b, a, b] = reduced / 4
    return ((1 - p) * moved + p * mixed).transpose(np.argsort(
        axes + [i for i in range(2 * n) if i not in axes])).reshape(rho.shape)


def noisy_density(ans: Ansatz, params: NDArray[np.float64], p_cnot: float) -> Array:
    """Output density matrix with depolarising noise of strength ``p_cnot`` per CNOT."""
    psi = ans.initial()
    rho = np.outer(psi, psi.conj())
    for g in ans.gates:
        u, _ = matrix(g.kind, params[g.first_param:g.first_param + g.n_params])
        rho = apply(apply(rho, u, g.qubits).conj().T, u, g.qubits).conj().T
        if g.cnots and p_cnot > 0:
            rho = depolarise_pair(rho, g.qubits, 1 - (1 - p_cnot) ** g.cnots)
    return rho


def readout_matrix_apply(prob: NDArray[np.float64], q: float, inverse: bool = False) -> NDArray[np.float64]:
    """Apply (or invert) independent symmetric bit-flip readout error."""
    n = int(np.log2(len(prob)))
    m = np.array([[1 - q, q], [q, 1 - q]])
    if inverse:
        m = np.linalg.inv(m)
    t = prob.reshape((2,) * n)
    for ax in range(n):
        t = np.moveaxis(np.tensordot(m, t, axes=(1, ax)), 0, ax)
    return t.reshape(-1)


def setting_distribution(rho: Array, setting: str, q: float) -> NDArray[np.float64]:
    """Outcome distribution for a measurement setting, including readout error.

    ``Z`` measures every qubit in Z; a two-letter setting alternates the bases on
    even and odd sites (``XY`` means X on even, Y on odd sites).
    """
    n = int(np.log2(len(rho)))
    out = rho
    if setting != "Z":
        for site in range(n):
            u = _BASIS[setting[site % 2]]
            out = apply(apply(out, u, (site,)).conj().T, u, (site,)).conj().T
    prob = np.clip(np.diag(out).real, 0, None)
    return readout_matrix_apply(prob / prob.sum(), q)

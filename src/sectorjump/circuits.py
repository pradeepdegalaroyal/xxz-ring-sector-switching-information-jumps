"""State preparation: sector-preserving and hardware-efficient ansatze, and a Jastrow baseline.

Gates are applied with index arithmetic to arrays whose first axis is the 2^n basis.
Gradients are computed with the adjoint (reverse-sweep) method.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize, minimize_scalar

from .lattice import Array, popcounts, sector_indices


@dataclass(frozen=True)
class Gate:
    """One circuit block: kind is ``xy`` (3 params), ``ry``, ``rz`` or ``cz``."""

    kind: str
    qubits: tuple[int, ...]
    first_param: int = -1
    cnots: int = 0

    @property
    def n_params(self) -> int:
        """Number of variational parameters of this gate."""
        return {"xy": 3, "ry": 1, "rz": 1, "cz": 0}[self.kind]


def matrix(kind: str, t: NDArray[np.float64]) -> tuple[Array, list[Array]]:
    """Gate matrix and its derivatives with respect to each parameter."""
    if kind == "xy":
        th, beta, gam = t
        c, s = np.cos(th), np.sin(th)
        e, g = np.exp(1j * beta), np.exp(1j * gam)
        u = np.diag([1, c, c, g]).astype(complex)
        u[1, 2], u[2, 1] = -e * s, np.conj(e) * s
        d0 = np.zeros((4, 4), complex)
        d1, d2 = d0.copy(), d0.copy()
        d0[1, 1] = d0[2, 2] = -s
        d0[1, 2], d0[2, 1] = -e * c, np.conj(e) * c
        d1[1, 2], d1[2, 1] = -1j * e * s, -1j * np.conj(e) * s
        d2[3, 3] = 1j * g
        return u, [d0, d1, d2]
    if kind == "cz":
        return np.diag([1, 1, 1, -1]).astype(complex), []
    c, s = np.cos(t[0] / 2), np.sin(t[0] / 2)
    if kind == "ry":
        return (np.array([[c, -s], [s, c]], complex),
                [0.5 * np.array([[-s, -c], [c, -s]], complex)])
    ph = np.exp(-0.5j * t[0])
    return np.diag([ph, ph.conjugate()]), [np.diag([-0.5j * ph, 0.5j * ph.conjugate()])]


@lru_cache(maxsize=None)
def _blocks(n: int, qubits: tuple[int, ...]) -> NDArray[np.int64]:
    """Index table: rows are local basis states of ``qubits``, columns the spectators."""
    idx = np.arange(2**n)
    mask = sum(1 << q for q in qubits)
    base = idx[(idx & mask) == 0]
    rows = []
    for local in range(2 ** len(qubits)):
        offset = sum(((local >> k) & 1) << q for k, q in enumerate(qubits))
        rows.append(base | offset)
    return np.array(rows)


def apply(state: Array, u: Array, qubits: tuple[int, ...]) -> Array:
    """Apply a local operator to ``state`` (vector, or matrix acting on its columns)."""
    n = int(np.log2(state.shape[0]))
    tab = _blocks(n, qubits)
    out = np.empty_like(state)
    sub = state[tab]
    out[tab] = (u @ sub.reshape(len(u), -1)).reshape(sub.shape)
    return out


@dataclass(frozen=True)
class Ansatz:
    """A gate list plus the product state it starts from."""

    n: int
    gates: tuple[Gate, ...]
    start: int
    n_params: int

    @property
    def cnot_count(self) -> int:
        """CNOT-equivalent two-qubit gate count."""
        return sum(g.cnots for g in self.gates)

    def initial(self) -> Array:
        """Initial computational basis state."""
        psi = np.zeros(2**self.n, complex)
        psi[self.start] = 1.0
        return psi

    def state(self, params: NDArray[np.float64]) -> Array:
        """Noiseless output state."""
        psi = self.initial()
        for g in self.gates:
            u, _ = matrix(g.kind, params[g.first_param:g.first_param + g.n_params])
            psi = apply(psi, u, g.qubits)
        return psi


def sector_ansatz(n: int, n_up: int, layers: int) -> Ansatz:
    """Brickwork of number-conserving blocks on a ring (3 CNOT-equivalents each)."""
    ups = np.round(np.linspace(0, n - 1, n_up, endpoint=False)).astype(int)
    gates: list[Gate] = []
    p = 0
    for _ in range(layers):
        for offset in (0, 1):
            for i in range(offset, n, 2):
                gates.append(Gate("xy", (i, (i + 1) % n), p, 3))
                p += 3
    return Ansatz(n, tuple(gates), int(sum(1 << int(i) for i in ups)), p)


def hea_ansatz(n: int, layers: int) -> Ansatz:
    """Hardware-efficient ansatz: Ry, Rz on every qubit then a ring of CZ gates."""
    gates: list[Gate] = []
    p = 0
    for layer in range(layers + 1):
        for q in range(n):
            for kind in ("ry", "rz"):
                gates.append(Gate(kind, (q,), p))
                p += 1
        if layer < layers:
            for offset in (0, 1):
                gates += [Gate("cz", (i, (i + 1) % n), p, 1) for i in range(offset, n, 2)]
    return Ansatz(n, tuple(gates), 0, p)


def energy_and_grad(params: NDArray[np.float64], ans: Ansatz, h: Array) -> tuple[float, NDArray[np.float64]]:
    """Energy and its exact gradient by the adjoint method."""
    mats = [matrix(g.kind, params[g.first_param:g.first_param + g.n_params]) for g in ans.gates]
    states = [ans.initial()]
    for g, (u, _) in zip(ans.gates, mats):
        states.append(apply(states[-1], u, g.qubits))
    lam = h @ states[-1]
    energy = float(np.vdot(states[-1], lam).real)
    grad = np.zeros(ans.n_params)
    for k in range(len(ans.gates) - 1, -1, -1):
        g, (u, du) = ans.gates[k], mats[k]
        for j, d in enumerate(du):
            grad[g.first_param + j] = 2 * np.vdot(lam, apply(states[k], d, g.qubits)).real
        lam = apply(lam, u.conj().T, g.qubits)
    return energy, grad


def optimise(ans: Ansatz, h: Array, seed: int, maxiter: int = 400,
             n_up: int | None = None, penalty: float = 2.0) -> NDArray[np.float64]:
    """Variational Quantum Eigensolver with L-BFGS-B.

    For ansatze that do not conserve magnetisation, pass ``n_up`` to add the
    penalty ``penalty * (N_up - n_up)^2`` to the objective.
    """
    cost = h
    if n_up is not None:
        cost = h + np.diag(penalty * (popcounts(ans.n) - n_up) ** 2)
    x0 = np.random.default_rng(seed).normal(0, 0.3, ans.n_params)
    res = minimize(energy_and_grad, x0, args=(ans, cost), jac=True, method="L-BFGS-B",
                   options={"maxiter": maxiter})
    return res.x


def jastrow_state(xx_psi: Array, h: Array, n_up: int) -> Array:
    """Classical baseline: free-fermion (XX) state times a one-parameter Jastrow factor."""
    n = int(np.log2(len(xx_psi)))
    idx = np.arange(2**n)
    pairs = sum(((idx >> i) & 1) * ((idx >> ((i + 1) % n)) & 1) for i in range(n))
    sec = sector_indices(n, n_up)
    sub = h[np.ix_(sec, sec)]

    def trial(g: float) -> Array:
        v = xx_psi[sec] * np.exp(-g * pairs[sec])
        return v / np.linalg.norm(v)

    best = minimize_scalar(lambda g: np.vdot(trial(g), sub @ trial(g)).real,
                           bounds=(-3, 3), method="bounded")
    out = np.zeros(2**n, complex)
    out[sec] = trial(best.x)
    return out

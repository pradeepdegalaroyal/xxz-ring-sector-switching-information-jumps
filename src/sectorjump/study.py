"""The experiments: exact sector map, state preparation, shot, noise and ablation sweeps."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import circuits, estimators, lattice, noise
from .estimators import STEPS, Mitigation, current_estimate, z_estimates

OBS = ("S", "lnD", "I")


@dataclass(frozen=True)
class Config:
    """Study settings. The noisy study targets one sector boundary ``n_up -> n_up + 1``."""

    n: int = 8
    n_up: int = 5
    delta: float = 0.5
    phi: float = float(np.pi / 2)
    layers: int = 3
    hea_layers: int = 3
    p: float = 0.003
    q: float = 0.01
    seeds: int = 3
    repeats: int = 40
    maxiter: int = 400
    shots: tuple[int, ...] = tuple(2**k for k in range(8, 19, 2))
    heat_shots: tuple[int, ...] = (512, 2048, 8192, 32768, 131072)
    heat_p: tuple[float, ...] = (0.0, 0.001, 0.003, 0.01, 0.02)
    q_sweep: tuple[float, ...] = (0.0, 0.01, 0.03, 0.05)
    ref_shots: int = 8192
    map_sizes: tuple[int, ...] = (6, 8, 10)
    map_deltas: tuple[float, ...] = (-0.5, 0.0, 0.5, 1.0, 2.0)
    map_phis: tuple[float, ...] = (float(np.pi / 4), float(np.pi / 2), float(3 * np.pi / 4))

    @staticmethod
    def quick() -> "Config":
        """Smoke-run settings (well under a minute)."""
        return Config(n=6, n_up=4, layers=2, hea_layers=2, seeds=1, repeats=5, maxiter=80,
                      shots=(256, 4096), heat_shots=(512, 8192), heat_p=(0.0, 0.01),
                      q_sweep=(0.0, 0.03), map_sizes=(6,), map_phis=(float(np.pi / 2),))


def sector_map(cfg: Config) -> list[dict]:
    """Exact boundaries and jumps for every size, anisotropy and flux."""
    rows = []
    for n in cfg.map_sizes:
        for phi in cfg.map_phis:
            cur = lattice.current_operator(n, phi)
            for delta in cfg.map_deltas:
                h = lattice.hamiltonian(n, delta, phi)
                states = [lattice.ground_state(n, k, delta, phi, h) for k in range(n // 2, n + 1)]
                obs = []
                for s in states:
                    prob = np.abs(s.psi) ** 2
                    obs.append((lattice.shannon(prob), lattice.log_disequilibrium(prob),
                                float(np.vdot(s.psi, cur @ s.psi).real)))
                fields = np.diff([s.energy for s in states])
                for m, (a, b) in enumerate(zip(obs, obs[1:])):
                    ds, dl, di = (b[i] - a[i] for i in range(3))
                    rows.append({
                        "n": n, "phi": phi, "delta": delta, "M_from": m, "M_to": m + 1,
                        "h_c": fields[m], "dS": ds, "dlnD": dl, "dI": di,
                        "opposite_sign": int(ds * dl < 0),
                        "residual_ratio": abs(ds + dl) / abs(ds),
                        "is_ground_state_boundary": int(m == 0 or fields[m] > fields[m - 1]),
                        "min_gap": min(states[m].gap, states[m + 1].gap if m + 1 < n // 2 else np.inf),
                    })
    return rows


def flux_crossing(cfg: Config) -> list[dict]:
    """Jumps across the momentum-sector crossing at flux pi, at fixed magnetisation."""
    rows = []
    for k in range(cfg.n // 2, cfg.n):
        a, b = (lattice.observables(lattice.ground_state(
            cfg.n, k, cfg.delta, np.pi + s * 1e-3).psi, np.pi + s * 1e-3) for s in (-1, 1))
        rows.append({"n": cfg.n, "n_up": k, "dS": b["S"] - a["S"],
                     "dlnD": b["lnD"] - a["lnD"], "dI": b["I"] - a["I"]})
    return rows


def prepare(cfg: Config, kind: str, n_up: int, seed: int):
    """Optimise one ansatz for one sector; returns (ansatz, parameters)."""
    h = lattice.hamiltonian(cfg.n, cfg.delta, cfg.phi)
    if kind == "sector":
        ans = circuits.sector_ansatz(cfg.n, n_up, cfg.layers)
        return ans, circuits.optimise(ans, h, seed, cfg.maxiter)
    ans = circuits.hea_ansatz(cfg.n, cfg.hea_layers)
    return ans, circuits.optimise(ans, h, seed, 2 * cfg.maxiter, n_up=n_up, penalty=1.0)


class Prepared:
    """Cached circuits for the two sectors either side of the boundary."""

    def __init__(self, cfg: Config, kind: str, seed: int) -> None:
        self.sectors = (cfg.n_up, cfg.n_up + 1)
        self.circuits = [prepare(cfg, kind, k, seed) for k in self.sectors]

    def measure(self, p: float, q: float) -> list[tuple[dict, float]]:
        """Outcome distributions of every setting and the calibrated signal, per sector."""
        out = []
        for ans, x in self.circuits:
            rho = noise.noisy_density(ans, x, p)
            dists = {s: noise.setting_distribution(rho, s, q) for s in noise.SETTINGS}
            out.append((dists, (1 - p) ** ans.cnot_count))
        return out


def exact_jumps(cfg: Config) -> dict[str, float]:
    """Exact-diagonalisation jumps at the studied boundary."""
    a, b = (lattice.observables(lattice.ground_state(cfg.n, k, cfg.delta, cfg.phi).psi, cfg.phi)
            for k in (cfg.n_up, cfg.n_up + 1))
    return {o: b[o] - a[o] for o in OBS}


def sampled_error(cfg: Config, measured: list, sectors: tuple[int, int], q: float, shots: int,
                  steps: tuple[int, ...], truth: dict, rng: np.random.Generator) -> dict:
    """Relative RMSE of each jump over repeated finite-shot experiments, per pipeline step.

    All pipeline steps see the same samples, so their differences are paired.
    """
    est = {step: np.zeros((cfg.repeats, 3)) for step in steps}
    for r in range(cfg.repeats):
        per_sector = []
        for (dists, signal), n_up in zip(measured, sectors):
            counts = {s: rng.multinomial(shots, d / d.sum()) for s, d in dists.items()}
            row = {}
            for step in steps:
                mit = Mitigation.cumulative(step)
                s, lnd = z_estimates(counts["Z"], n_up, q, signal, mit)
                row[step] = np.array([s, lnd, current_estimate(counts, cfg.phi, q, signal, mit)])
            per_sector.append(row)
        for step in steps:
            est[step][r] = per_sector[1][step] - per_sector[0][step]
    ref = np.array([truth[o] for o in OBS])
    return {step: np.sqrt(((v - ref) ** 2).mean(axis=0)) / np.abs(ref) for step, v in est.items()}


def _rows(errors: dict, **tags) -> list[dict]:
    return [{**tags, "step": step, "pipeline": STEPS[step],
             **{f"err_{o}": float(e[i]) for i, o in enumerate(OBS)}}
            for step, e in errors.items()]


def noisy_study(cfg: Config, log=print) -> dict[str, list[dict]]:
    """State preparation plus every finite-shot sweep, over all seeds."""
    truth = exact_jumps(cfg)
    out: dict[str, list[dict]] = {k: [] for k in
                                  ("prep", "shots", "heatmap", "ablation", "readout", "baselines")}
    all_steps = tuple(range(len(STEPS)))
    for seed in range(cfg.seeds):
        rng = np.random.default_rng(1000 + seed)
        for kind in ("sector", "hea"):
            prep = Prepared(cfg, kind, seed)
            for (ans, x), k in zip(prep.circuits, prep.sectors):
                exact = lattice.ground_state(cfg.n, k, cfg.delta, cfg.phi)
                psi = ans.state(x)
                h = lattice.hamiltonian(cfg.n, cfg.delta, cfg.phi)
                out["prep"].append({
                    "seed": seed, "ansatz": kind, "n_up": k, "cnots": ans.cnot_count,
                    "fidelity": float(abs(np.vdot(psi, exact.psi)) ** 2),
                    "energy_error": float(np.vdot(psi, h @ psi).real - exact.energy)})
            a, b = (lattice.observables(ans.state(x), cfg.phi) for ans, x in prep.circuits)
            out["baselines"].append({"seed": seed, "method": f"{kind} noiseless, infinite shots",
                                     **{f"err_{o}": abs(b[o] - a[o] - truth[o]) / abs(truth[o])
                                        for o in OBS}})
            measured = prep.measure(cfg.p, cfg.q)
            res = sampled_error(cfg, measured, prep.sectors, cfg.q, cfg.ref_shots,
                                all_steps, truth, rng)
            out["ablation"] += _rows(res, seed=seed, ansatz=kind, shots=cfg.ref_shots)
            for shots in cfg.shots:
                res = sampled_error(cfg, measured, prep.sectors, cfg.q, shots,
                                    all_steps, truth, rng)
                out["shots"] += _rows(res, seed=seed, ansatz=kind, shots=shots)
            if kind != "sector":
                continue
            for p in cfg.heat_p:
                m = prep.measure(p, cfg.q)
                for shots in cfg.heat_shots:
                    res = sampled_error(cfg, m, prep.sectors, cfg.q, shots, (3, 4), truth, rng)
                    out["heatmap"] += _rows(res, seed=seed, p=p, shots=shots)
            for q in cfg.q_sweep:
                m = prep.measure(cfg.p, q)
                res = sampled_error(cfg, m, prep.sectors, q, cfg.ref_shots, (0, 3, 4), truth, rng)
                out["readout"] += _rows(res, seed=seed, q=q, shots=cfg.ref_shots)
        log(f"seed {seed} done")
    out["baselines"] += jastrow_baseline(cfg, truth)
    return out


def jastrow_baseline(cfg: Config, truth: dict) -> list[dict]:
    """Classical Slater-Jastrow estimate of the same jumps (deterministic)."""
    h = lattice.hamiltonian(cfg.n, cfg.delta, cfg.phi)
    free = lattice.hamiltonian(cfg.n, 0.0, cfg.phi)
    rows = []
    for method, jastrow in (("classical free-fermion (XX) state", False),
                            ("classical Slater-Jastrow state", True)):
        obs = []
        for k in (cfg.n_up, cfg.n_up + 1):
            xx = lattice.ground_state(cfg.n, k, 0.0, cfg.phi, free).psi
            psi = circuits.jastrow_state(xx, h, k) if jastrow else xx
            obs.append(lattice.observables(psi, cfg.phi))
        rows.append({"seed": 0, "method": method,
                     **{f"err_{o}": abs(obs[1][o] - obs[0][o] - truth[o]) / abs(truth[o]) for o in OBS}})
    return rows


def circuit_reference_ablation(cfg: Config, p_values: tuple[float, ...] = (0.003, 0.01)) -> list[dict]:
    """Ablation scored against the *noiseless circuit* jumps instead of exact ones.

    This removes state-preparation error from the score, isolating how well each
    correction undoes gate noise, readout noise and finite sampling.
    """
    rows: list[dict] = []
    steps = tuple(range(len(STEPS)))
    for seed in range(cfg.seeds):
        rng = np.random.default_rng(2000 + seed)
        prep = Prepared(cfg, "sector", seed)
        a, b = (lattice.observables(ans.state(x), cfg.phi) for ans, x in prep.circuits)
        target = {o: b[o] - a[o] for o in OBS}
        for p in p_values:
            res = sampled_error(cfg, prep.measure(p, cfg.q), prep.sectors, cfg.q,
                                cfg.ref_shots, steps, target, rng)
            rows += _rows(res, seed=seed, p=p, shots=cfg.ref_shots)
    return rows

"""Reproduce every result and figure: ``python experiments/run_all.py [--quick]``."""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import tempfile
import time
from dataclasses import asdict
from pathlib import Path

# The matrices are small: one BLAS thread is faster and leaves the machine usable.
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from sectorjump import figures, study  # noqa: E402


def write_csv(path: Path, rows: list[dict]) -> None:
    """Write a list of homogeneous dictionaries."""
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def mean_std(rows: list[dict], keys: tuple[str, ...]) -> dict:
    """Mean and std of each key over the given rows."""
    return {k: [float(np.mean([r[k] for r in rows])), float(np.std([r[k] for r in rows]))] for k in keys}


def summarise(cfg: study.Config, smap: list[dict], flux: list[dict], res: dict) -> dict:
    """Headline numbers quoted in the documentation."""
    errs = ("err_S", "err_lnD", "err_I")
    gs = [r for r in smap if r["is_ground_state_boundary"]]
    inner = [r for r in gs if r["M_to"] < r["n"] // 2]
    out: dict = {
        "config": asdict(cfg), "exact_jumps": study.exact_jumps(cfg),
        "sector_map": {
            "boundaries": len(gs), "opposite_sign": sum(r["opposite_sign"] for r in gs),
            "residual_below_0.1": sum(r["residual_ratio"] < 0.1 for r in gs),
            "interior_boundaries": len(inner),
            "interior_opposite_sign": sum(r["opposite_sign"] for r in inner),
            "interior_residual_below_0.1": sum(r["residual_ratio"] < 0.1 for r in inner),
            "median_interior_residual": float(np.median([r["residual_ratio"] for r in inner])),
            "max_residual_last_boundary": max(r["residual_ratio"] for r in gs if r["M_to"] == r["n"] // 2),
        },
        "flux_pi_max_abs": {k: max(abs(r[k]) for r in flux) for k in ("dS", "dlnD", "dI")},
        "ablation": {}, "shots_to_0.25": {}, "baselines": {}, "preparation": {},
    }
    for kind in ("sector", "hea"):
        out["preparation"][kind] = mean_std([r for r in res["prep"] if r["ansatz"] == kind],
                                            ("fidelity", "energy_error", "cnots"))
        out["ablation"][kind] = {
            name: mean_std([r for r in res["ablation"] if r["ansatz"] == kind and r["step"] == s], errs)
            for s, name in enumerate(study.STEPS)}
        for s in (0, 3, 4):
            need = {}
            for k in errs:
                ok = [n for n in cfg.shots if np.mean([r[k] for r in res["shots"] if r["ansatz"] == kind
                                                       and r["step"] == s and r["shots"] == n]) <= 0.25]
                need[k] = min(ok) if ok else None
            out["shots_to_0.25"][f"{kind}, {study.STEPS[s]}"] = need
    for method in dict.fromkeys(r["method"] for r in res["baselines"]):
        out["baselines"][method] = mean_std([r for r in res["baselines"] if r["method"] == method], errs)
    out["readout"] = {f"q={q}, step={s}": mean_std(
        [r for r in res["readout"] if r["q"] == q and r["step"] == s], errs)
        for q in cfg.q_sweep for s in (0, 3, 4)}
    out["heatmap"] = {f"p={p}, shots={n}, step={s}": mean_std(
        [r for r in res["heatmap"] if r["p"] == p and r["shots"] == n and r["step"] == s], errs)
        for p in cfg.heat_p for n in cfg.heat_shots for s in (3, 4)}
    out["shot_curve_sector"] = {f"shots={n}, step={s}": mean_std(
        [r for r in res["shots"] if r["ansatz"] == "sector" and r["step"] == s and r["shots"] == n], errs)
        for n in cfg.shots for s in (0, 3, 4)}
    return out


def summarise_circuit(rows: list[dict]) -> dict:
    """Mean and std of the ablation scored against the noiseless circuit."""
    return {f"p={p}, {name}": mean_std([r for r in rows if r["p"] == p and r["step"] == s],
                                       ("err_S", "err_lnD", "err_I"))
            for p in sorted({r["p"] for r in rows}) for s, name in enumerate(study.STEPS)}


def main() -> None:
    """Run the full study (or the smoke version) and save results and figures."""
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--quick", action="store_true", help="smoke run, writes to a temporary folder")
    args = ap.parse_args()
    start = time.time()
    cfg = study.Config.quick() if args.quick else study.Config()
    base = Path(tempfile.mkdtemp(prefix="sectorjump_")) if args.quick else ROOT
    res_dir, fig_dir = base / "results", base / "figures"
    res_dir.mkdir(exist_ok=True)
    fig_dir.mkdir(exist_ok=True)

    smap = study.sector_map(cfg)
    flux = study.flux_crossing(cfg)
    write_csv(res_dir / "sector_map.csv", smap)
    write_csv(res_dir / "flux_crossing.csv", flux)
    print(f"exact sector map done ({time.time() - start:.0f} s)", flush=True)
    res = study.noisy_study(cfg, log=lambda m: print(f"{m} ({time.time() - start:.0f} s)", flush=True))
    for name, rows in res.items():
        write_csv(res_dir / f"{name}.csv", rows)
    circ = study.circuit_reference_ablation(cfg)
    write_csv(res_dir / "ablation_vs_circuit.csv", circ)

    summary = summarise(cfg, smap, flux, res)
    summary["ablation_vs_circuit"] = summarise_circuit(circ)
    summary["runtime_seconds"] = round(time.time() - start, 1)
    (res_dir / "summary.json").write_text(json.dumps(summary, indent=2))
    figures.cancellation_map(smap, cfg.n, cfg.phi, fig_dir / "cancellation_map.png")
    figures.shot_bands(res["shots"], fig_dir / "shot_bands.png")
    figures.noise_heatmap(res["heatmap"], 3, fig_dir / "noise_heatmap.png")
    figures.waterfall(circ, cfg.p, cfg.ref_shots, fig_dir / "ablation_waterfall.png")
    print(f"wrote {res_dir} and {fig_dir} in {time.time() - start:.0f} s")


if __name__ == "__main__":
    main()

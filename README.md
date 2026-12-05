# Information and current jumps at sector crossings in flux-threaded XXZ spin rings

[![License: MIT](https://img.shields.io/badge/license-MIT-black.svg)](LICENSE)
![Python 3.11](https://img.shields.io/badge/python-3.11-blue.svg)
[![Continuous integration](https://github.com/pradeepdegalaroyal/xxz-ring-sector-switching-information-jumps/actions/workflows/ci.yml/badge.svg)](https://github.com/pradeepdegalaroyal/xxz-ring-sector-switching-information-jumps/actions/workflows/ci.yml)

## Abstract

This study asks whether the information jumps that mark ground-state sector switching in a solvable single-particle ring
survive in an interacting spin ring (the XXZ model: equal X and Y exchange, separate Z anisotropy), and what they cost to
measure under simulated gate and readout noise. Exact diagonalisation (ED) shows that the entropy and disequilibrium jumps
usually have opposite signs but generically do not cancel, and that they vanish identically at flux-driven crossings where
the current still jumps. At the one boundary studied with noisy circuits, thousands of shots suffice at low noise, but a
one-parameter classical state is more accurate than the quantum circuits, so no quantum advantage is claimed.

## Motivation

Level crossings between symmetry sectors are finite-size counterparts of changes between quantum phases. On a quantum
device they must be read out from samples. Quantities computed from the sampled bit strings need no extra circuits, but
they are nonlinear in the probabilities and sensitive to noise. It is therefore useful to know which signatures exist, and
which can be trusted, before looking for them on hardware.

## Research gap

Njoku (2027, [10.1016/j.ssc.2026.116707](https://doi.org/10.1016/j.ssc.2026.116707)) derived, for a single particle in an
Aharonov-Bohm ring, opposite-sign jumps of the Shannon entropy and disequilibrium that cancel in a composite complexity
measure, together with a persistent-current jump. Other recent work in the supplied literature treats entanglement
structure (Zhou et al., 2027, [10.1016/j.cjph.2026.08.031](https://doi.org/10.1016/j.cjph.2026.08.031)) or reviews
single-molecule magnets and their Heisenberg Hamiltonians (Mahdi and Al-Ameed, 2027,
[10.1016/j.ccr.2026.218778](https://doi.org/10.1016/j.ccr.2026.218778)). None of these abstracts addresses the
interacting lattice case with finite, noisy measurement. The supplied corpus is small (eight papers, no reviews or
landmarks); the full table and this limitation are in [docs/RESEARCH_GAP.md](docs/RESEARCH_GAP.md).

## What is new here

- A test of the single-particle sign and cancellation behaviour across 135 interior sector boundaries of an interacting ring.
- An elementary time-reversal and gauge constraint, verified numerically: computational-basis information measures do
  not change across the flux-driven crossing at phi = pi.
- A shot-cost and noise account of three jump estimators, with state-preparation error separated from device error.
- A direct comparison with a one-parameter classical state.

## Hypotheses

Here dS is the jump in Shannon entropy and dlnD the jump in the logarithm of the disequilibrium (collision probability).

| | Statement | Verdict |
|---|---|---|
| H1 | dS and dlnD have opposite signs and cancel to within 10 % at interior boundaries | **Rejected** |
| H2 | Both information jumps reach relative root-mean-square error (RMSE) of at most 0.25 with at most 16 384 shots at gate error 0.003 and readout flip 0.01 | **Supported** (one boundary) |
| H3 | Error corrections reduce the shots needed for that threshold | **Partly**: entropy jump only |

## Method

```mermaid
%%{init: {'theme': 'base', 'themeVariables': {'primaryColor': '#ffffff', 'primaryTextColor': '#000000', 'primaryBorderColor': '#000000', 'lineColor': '#000000', 'secondaryColor': '#ffffff', 'tertiaryColor': '#ffffff', 'background': '#ffffff', 'noteBkgColor': '#ffffff', 'noteTextColor': '#000000', 'actorBkg': '#ffffff', 'actorBorder': '#000000', 'actorTextColor': '#000000', 'signalColor': '#000000', 'signalTextColor': '#000000', 'labelBoxBkgColor': '#ffffff', 'labelTextColor': '#000000', 'clusterBkg': '#ffffff', 'clusterBorder': '#000000'}}}%%
flowchart LR
    H["XXZ spin ring Hamiltonian<br/>with flux and field"]
    subgraph CL[" "]
        E["<b>Classical lane</b><br/>Exact diagonalisation<br/>per magnetisation sector"]
        J["Slater-Jastrow state<br/>one parameter"]
    end
    subgraph QU[" "]
        V["<b>Quantum lane, simulated</b><br/>Variational Quantum Eigensolver<br/>sector-preserving or<br/>hardware-efficient circuit"]
        N["Gate and readout noise<br/>exact density matrix"]
        S["Finite shots<br/>five measurement settings"]
        C["Four cumulative<br/>error corrections"]
    end
    M["Jump errors: entropy,<br/>log-disequilibrium, current"]
    H --> E
    H --> J
    H --> V
    V --> N --> S --> C --> M
    E --> M
    J --> M
    classDef bw fill:#ffffff,stroke:#000000,color:#000000,stroke-width:2px;
    class H,E,J,V,N,S,C,M bw;
```

The noisy study targets N = 8 sites, anisotropy Delta = 0.5, flux phi = pi/2 and the boundary from magnetisation M = 1 to
M = 2. The proposed circuit conserves magnetisation and uses 72 controlled-NOT (CNOT) gate equivalents. The standard
quantum baseline is a hardware-efficient ansatz (HEA) with 24. Relative RMSE is taken over 40 repeated experiments and
reported as mean ± standard deviation over 3 seeds. Details are in [docs/METHOD.md](docs/METHOD.md).

## System architecture

![Sector-jump measurement study](docs/architecture.png)

Editable source: [docs/architecture.drawio](docs/architecture.drawio) (open it in draw.io).

## Results

### 1. Opposite signs are common, cancellation is not

![Cancellation residual](figures/cancellation_map.png)

*Takeaway: at N = 8 and phi = pi/2 the residual |dS + dlnD| / |dS| is largest near zero magnetisation for repulsive anisotropy.*

Over N = 6, 8, 10, five anisotropies and three fluxes, 123 of 135 interior boundaries have opposite-sign jumps, but only
42 of 135 cancel to within 10 %. The median residual is 0.18.

**Caveat.** The boundary into the fully polarised state cancels to machine precision for a trivial reason (the one-magnon
state is uniform over N configurations and the polarised state is a single configuration), so it is excluded above.
Sizes are small and no thermodynamic-limit statement follows. Both measures refer to one basis, the Z basis.

### 2. Computational-basis information measures do not see the flux-driven crossing

| Up spins (N = 8) | jump in S | jump in lnD | jump in current I (units of the exchange coupling J) |
|---|---|---|---|
| 4 | < 1e-14 | < 1e-14 | 0.243 |
| 5 | < 1e-14 | < 1e-14 | 0.228 |
| 6 | < 1e-14 | < 1e-14 | 0.176 |
| 7 | < 1e-14 | < 1e-14 | 0.096 |

*Takeaway: at phi = pi the current jumps while the outcome distribution is continuous (Delta = 0.5).*

The reason is exact. Complex conjugation maps H(phi) to H(-phi), and a diagonal gauge transformation maps H(phi) to
H(phi + 2 pi). Together they give |psi(pi + e)|^2 = |psi(pi - e)|^2 for a non-degenerate sector ground state, so every
function of that distribution takes the same value on both sides. The field-driven switching of claim 1 changes the sector
and is not protected in this way.

**Caveat.** This holds for a uniform, disorder-free ring and for Z-basis measurements. It says nothing about measures that
use other bases. Data: `results/flux_crossing.csv`.

### 3. The jumps are measurable at low noise, but shots alone do not set the error floor

![Error versus shots](figures/shot_bands.png)

*Takeaway: raw and corrections 1 to 3 largely flatten by about 10^4 to 10^5 shots; where the curve with all four
corrections falls below the noiseless-circuit error, that is error cancellation, not accuracy (p = 0.003, q = 0.01).*

![Noise and shot map](figures/noise_heatmap.png)

*Takeaway: with corrections 1 to 3, the log-disequilibrium jump misses the 0.25 threshold at gate error 0.01 and above.*

At gate error p = 0.003 and readout flip q = 0.01, on the grid of shot counts tested (steps of a factor of four):

| Shots per setting and sector to reach relative RMSE of at most 0.25 | entropy jump | log-disequilibrium jump | current jump |
|---|---|---|---|
| Raw estimator | 1024 | 1024 | 4096 |
| Corrections 1 to 3 (without depolarising inversion) | 256 | 1024 | 4096 |
| All four corrections | 256 | 1024 | 4096 |

The two information jumps need one setting (2048 shots in total at 1024 per sector). The current needs four settings
(32 768 shots in total at 4096).

In the readout sweep (p = 0.003, 8192 shots, scored against ED), raising q from 0 to 0.05 takes the raw entropy-jump error
from 0.065 to 0.155 and the raw current-jump error from 0.116 to 0.252. With corrections 1 to 3 the entropy-jump error
stays between 0.102 and 0.109, and the current-jump error rises only from 0.116 to 0.143 (`results/readout.csv`).

![Ablation waterfall](figures/ablation_waterfall.png)

*Takeaway: scored against the noiseless circuit, sector post-selection gives the one large gain, and only for the entropy jump.*

The corrections are, in order: (1) readout inversion, (2) sector post-selection, (3) finite-shot correction and
(4) global depolarising inversion. Against the noiseless circuit at 8192 shots, post-selection cuts the entropy-jump error
from 0.125 to 0.039 at p = 0.003. It leaves the log-disequilibrium error unchanged there (0.062) and raises it at
p = 0.01 (0.087 to 0.189). Depolarising inversion raises all three errors (to 0.059, 0.073 and 0.191 at p = 0.003).

**Caveat.** One boundary, one size and one noise model. No single pipeline is best for all three observables.

### Comparison of methods

Relative RMSE against ED, mean ± standard deviation over 3 seeds. Noisy rows use p = 0.003, q = 0.01 and 8192 shots.

| Method | entropy jump | log-disequilibrium jump | current jump |
|---|---|---|---|
| Classical Slater-Jastrow state (exact evaluation) | 0.012 | 0.0008 | 0.0064 |
| Classical free-fermion state (exact evaluation) | 0.261 | 0.529 | 0.045 |
| Sector circuit, noiseless, infinite shots | 0.063 ± 0.016 | 0.112 ± 0.043 | 0.0077 ± 0.0016 |
| Sector circuit, noisy, raw | 0.092 ± 0.018 | 0.115 ± 0.034 | 0.145 ± 0.047 |
| Sector circuit, noisy, corrections 1 to 3 | 0.099 ± 0.022 | 0.168 ± 0.044 | 0.128 ± 0.031 |
| Sector circuit, noisy, all four corrections | 0.039 ± 0.003 | 0.080 ± 0.020 | 0.184 ± 0.077 |
| HEA, noiseless, infinite shots | 1.21 ± 0.20 | 1.05 ± 0.37 | 1.37 ± 0.09 |
| HEA, noisy, raw | 1.01 ± 0.20 | 1.02 ± 0.36 | 0.263 ± 0.078 |
| HEA, noisy, corrections 1 to 3 | 0.464 ± 0.233 | 0.560 ± 0.397 | 0.306 ± 0.091 |

Mean state fidelity is 0.9988 for the sector circuit and 0.48 for the HEA.

## Discussion

**The classical baseline is more accurate.** A one-parameter Slater-Jastrow state has lower error on all three jumps than
even the noiseless sector circuit. At these sizes the circuit study is a measurement-cost exercise only.

**High fidelity does not guarantee accurate jumps.** A jump is a difference of nonlinear functions of two prepared
states. With mean fidelity 0.9988, the noiseless sector circuit still has relative error 0.063 in the entropy jump and
0.112 in the log-disequilibrium jump.

**Apparent gains can be error cancellation.** The full pipeline scores below the noiseless-circuit error against ED
(0.039 against 0.063), yet it is worse than corrections 1 to 3 when scored against the circuit itself. Its apparent
improvement comes from over-correction offsetting preparation error and should not be relied on. The HEA current shows a
similar effect: the noisy raw value is closer to ED than the noiseless one. So does the raw sector-circuit estimator: at
8192 shots its entropy-jump error is 0.092 against ED but 0.129 against the noiseless circuit. The comparison table can
therefore suggest that corrections 1 to 3 hurt (0.099 against 0.092), while against the circuit they help (0.042 against
0.129).

**Why depolarising inversion may miss.** The noise is local and applied after each block, while the correction assumes one
global white-noise channel with survival probability (1-p)^(CNOT count). A plausible reading is that this mis-estimates the
damping of the measured quantities; the study does not test that mechanism separately.

**Reading the HEA comparison.** The HEA has a third of the CNOT count, a different start state and a penalty-based sector
constraint. The result shows that this optimisation failed to prepare the states, not that the HEA family cannot.

**Order of decisions.** The H1 threshold followed a preliminary exact probe. The choice to show corrections 1 to 3 in the
heatmap was made after seeing the circuit-referenced ablation.

## Limitations

- Simulation only: N = 6, 8, 10 for exact results and N = 8 for noisy circuits. N = 12 was left out of the exact map for
  compute cost. No size scaling of the noisy results was run.
- Three seeds; standard deviations are indicative.
- Noise is depolarising plus symmetric readout flips: no coherent, idling, single-qubit or crosstalk errors.
- Ring connectivity is assumed; routing on a line or grid would add two-qubit gates.
- Circuits are optimised on noiseless statevectors, so optimisation shot cost is not counted.
- The entropy estimator uses the full outcome histogram, whose sampling cost grows exponentially with N.

## Future work

- Collision probability from two-copy or randomised measurements, and scaling of the shot cost with N.
- Matrix product state references and classical baselines at larger N.
- Information measures in rotated bases, which are not covered by the symmetry argument of claim 2.
- Disorder or a flux impurity, which breaks that symmetry.
- Hardware execution with calibrated noise, randomised compiling and device connectivity, and extension to quench dynamics
  across the same sector boundaries.

## Reproducibility

```bash
pip install -r requirements.txt
pytest -q
python experiments/run_all.py --quick   # smoke run, writes to a temporary folder
python experiments/run_all.py           # all results and figures
```

The recorded full run took 145 s (an earlier identical run took 44 s) on the central processing unit (CPU) of a Windows 11 laptop with 16 threads (Python
3.11.9, one linear-algebra thread); run time depends on machine load. The graphics processing unit is not used.
Raw results are comma-separated values (CSV) files in `results/`, with headline numbers in `results/summary.json`.
Continuous integration (CI) runs the tests and the smoke run.

## Project structure

```
src/sectorjump/
    lattice.py       Hamiltonian, exact diagonalisation, observables
    circuits.py      circuits, adjoint gradients, Slater-Jastrow state
    noise.py         density-matrix noise and measurement distributions
    estimators.py    shot estimators and corrections
    study.py         experiments
    figures.py       plots
experiments/run_all.py
tests/               analytic checks and a Qiskit Aer cross-check
docs/                research gap, method, architecture specification
results/  figures/
```

## Related work by the author

- [geometric-entanglement-certification-ising-quench](https://github.com/pradeepdegalaroyal/geometric-entanglement-certification-ising-quench)
- [probe-qubit-backflow-vs-chaos-ising-environment](https://github.com/pradeepdegalaroyal/probe-qubit-backflow-vs-chaos-ising-environment)

## Citation

```bibtex
@software{degala2026sectorjumps,
  author  = {Degala, Chenchupradeep},
  title   = {Information and current jumps at sector crossings in flux-threaded XXZ spin rings: a shot-cost study},
  year    = {2026},
  version = {0.1.0},
  url     = {https://github.com/pradeepdegalaroyal/xxz-ring-sector-switching-information-jumps},
  license = {MIT}
}
```

MIT license (`LICENSE`). Citation metadata is in `CITATION.cff`.

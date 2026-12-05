# Method

## Reference: exact diagonalisation (ED)

Each magnetisation sector is diagonalised separately. Boundaries are h_c = E0(M+1) - E0(M), where E0 is the lowest
zero-field energy of a sector. For the computational-basis distribution p(x) of the sector ground state the study records
the Shannon entropy S, the logarithm of the disequilibrium (collision probability) lnD = ln sum p(x)^2, and the
persistent current I = -<dH/dphi>.

- Sector map: N = 6, 8, 10; Delta = -0.5, 0, 0.5, 1, 2; phi = pi/4, pi/2, 3pi/4.
- Flux crossing: N = 8, Delta = 0.5, phi = pi -/+ 0.001 at fixed magnetisation.

## Noisy study

One boundary: N = 8, Delta = 0.5, phi = pi/2, from 5 to 6 up spins (M = 1 to 2).

| Method | Role | Detail |
|---|---|---|
| Magnetisation-preserving brickwork | proposed circuit | 3 layers on a ring, 3 parameters per block, 72 controlled-NOT (CNOT) gate equivalents, trained as a Variational Quantum Eigensolver (VQE) |
| Hardware-efficient ansatz (HEA) | standard quantum baseline | 3 layers of single-qubit Y and Z rotations and controlled-Z (CZ) gates, 24 CNOT equivalents, starts from all spins down, sector enforced by a penalty |
| Slater-Jastrow state | classical baseline | free-fermion (Delta = 0) ground state times exp(-g sum n_i n_{i+1}), one parameter g, evaluated exactly |

Optimiser: limited-memory Broyden-Fletcher-Goldfarb-Shanno with bounds (L-BFGS-B) with adjoint gradients on noiseless
statevectors. Noise is applied after optimisation. The HEA is not matched to the proposed circuit in CNOT count.

**Noise.** Exact density matrices with two-qubit depolarising noise of strength 1-(1-p)^k after a block of k CNOT
equivalents, and independent symmetric readout bit flips q. Single-qubit gates and idling are noiseless. Ring
connectivity is assumed (no routing cost).

**Measurement.** One computational-basis setting gives S and lnD. Four alternating X/Y settings give I. Shots are counted
per setting and per sector, so all three jumps cost 5 x 2 x shots.

## Corrections (cumulative ablation)

1. Readout inversion.
2. Sector post-selection (computational basis only).
3. Finite-shot correction: Miller-Madow entropy bias term and unbiased collision estimator.
4. Global depolarising inversion with calibrated signal f = (1-p)^(CNOT count), converted after post-selection to
   f / (f + (1-f) |A| / 2^N), where A is the set of basis states in the sector.

## Metrics, sweeps and seeds

- Relative root-mean-square error (RMSE) of each jump over 40 repeated sampling experiments; mean and standard deviation
  over 3 seeds (optimiser start and sampling).
- Scored against ED (total error) and, separately, against the noiseless circuit (removes state-preparation error).
- Shots 256 to 262 144; p = 0, 0.001, 0.003, 0.01, 0.02; q = 0, 0.01, 0.03, 0.05.
- The Slater-Jastrow state is deterministic and scored with exact probabilities (no shot cost).

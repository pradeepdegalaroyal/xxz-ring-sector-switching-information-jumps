# Research gap

## Corpus and its limits

The literature set supplied for this study has eight papers in two roles (six recent, two adjacent). It contains no
landmark or review entries and no mined open-problem statements. The related-work table therefore lists all eight and
cannot reach ten papers from three roles without citing work outside the set. The gap below is derived from the
abstracts, mainly from one paper, and should be read with that narrow base in mind. Standard methods (exact
diagonalisation, variational eigensolvers, error mitigation) are named without citation for the same reason.

## Related work

| Paper (Digital Object Identifier, DOI) | Year | Role | What it does | What it does not cover |
|---|---|---|---|---|
| Njoku (10.1016/j.ssc.2026.116707) | 2027 | recent | Exactly solvable two-dimensional Aharonov-Bohm quantum ring: sector map, jumps in Shannon entropy and Onicescu disequilibrium of opposite sign, persistent-current jump; the jumps cancel in the López-Ruiz–Mancini–Calbet (LMC) complexity | Interactions, many-body lattices, finite measurement statistics, noise |
| Zhou et al. (10.1016/j.cjph.2026.08.031) | 2027 | recent | Constructs unextendible biseparable bases and genuinely entangled subspaces | Ground states of Hamiltonians, measurement cost |
| Mahdi and Al-Ameed (10.1016/j.ccr.2026.218778) | 2027 | recent | Reviews single-molecule magnets, including Heisenberg spin Hamiltonians and tunnelling | Gate-based preparation and shot-limited readout of spin-model observables |
| Pichon and Sutter (10.1016/j.ccr.2026.218734) | 2027 | recent | Reviews magnetic anisotropy in transition-metal complexes | Many-body information measures, quantum circuits |
| El Qars et al. (10.1016/j.optcom.2026.133982) | 2027 | recent | Nonreciprocal entanglement in cavity exciton-optomechanics | Lattice spin systems, sampling cost |
| Li and Rong (10.1088/1674-1137/aeaa12) | 2027 | recent | Quantum correlations of neutrinos in a curved space-time | Condensed-matter models, hardware noise |
| Métwalli et al. (10.1016/j.comnet.2026.112952) | 2027 | adjacent | Audits augmented wireless-channel data with fidelity and drift tests | Quantum systems; relevant only for its practice of separate fidelity tests |
| Kaya (10.1016/j.comnet.2026.112976) | 2027 | adjacent | Exact admission rule under aged channel estimates | Quantum systems; relevant only for its practice of exact decision maps |

## Gap

Njoku (2027) shows that ground-state sector switching in a single-particle continuum ring leaves exact information and
current signatures. The abstracts in this corpus do not address whether those signatures carry over to an interacting
lattice ring, or what it costs to measure them on a gate-based device from finite, noisy samples.

**Study system.** A ring of N spin-1/2 sites with XXZ coupling (equal exchange J for the X and Y components, anisotropy
Delta for the Z component), a flux phi through the ring and a uniform field h:

    H = sum_i J/2 (exp(i phi/N) S+_i S-_{i+1} + Hermitian conjugate) + J Delta Sz_i Sz_{i+1} - h sum_i Sz_i

The field drives the ground state through magnetisation sectors M, the lattice analogue of the angular sectors.
Everything here is classical simulation at N = 6, 8 and 10.

**Novelty in one sentence.** The study tests whether the opposite-sign, cancelling information jumps of a solvable
single-particle ring survive in an interacting lattice ring, and charges every jump estimate for shots, gate noise,
readout noise and state-preparation error.

## Hypotheses and success metrics

- **H1 (transfer).** At interior sector boundaries (all except the one into the fully polarised state), the Shannon
  entropy jump dS and the log-disequilibrium jump dlnD have opposite signs and nearly cancel:
  |dS + dlnD| / |dS| < 0.1. The threshold was set after a preliminary exact-diagonalisation probe.
- **H2 (measurability).** At depolarising error 0.003 per controlled-NOT (CNOT) gate and readout flip 0.01, both
  information jumps reach relative root-mean-square error (RMSE) of at most 0.25 with at most 16 384 shots per sector.
- **H3 (mitigation).** Error corrections lower the number of shots needed to reach that threshold.

H1 is falsified by any substantial fraction of boundaries that violate either condition.

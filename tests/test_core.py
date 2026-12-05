import numpy as np

from sectorjump import circuits, estimators, lattice, noise


def test_energy_derivative_matches_current():
    n, delta, phi, eps = 6, 0.7, 1.1, 1e-5
    e = [lattice.ground_state(n, 3, delta, phi + s * eps).energy for s in (1, -1)]
    obs = lattice.observables(lattice.ground_state(n, 3, delta, phi).psi, phi)
    assert np.isclose(obs["I"], -(e[0] - e[1]) / (2 * eps), atol=1e-6)


def test_adjoint_gradient_matches_finite_difference():
    ans = circuits.sector_ansatz(4, 2, 1)
    h = lattice.hamiltonian(4, 0.5, 0.9)
    x = np.random.default_rng(0).normal(size=ans.n_params)
    _, g = circuits.energy_and_grad(x, ans, h)
    for k in (0, 4, 8):
        d = np.zeros_like(x)
        d[k] = 1e-6
        fd = (circuits.energy_and_grad(x + d, ans, h)[0] - circuits.energy_and_grad(x - d, ans, h)[0]) / 2e-6
        assert np.isclose(g[k], fd, atol=1e-5)


def test_noisy_density_is_physical():
    ans = circuits.sector_ansatz(4, 2, 1)
    x = np.random.default_rng(1).normal(size=ans.n_params)
    rho = noise.noisy_density(ans, x, 0.02)
    assert np.isclose(np.trace(rho).real, 1)
    assert np.allclose(rho, rho.conj().T)
    assert np.linalg.eigvalsh(rho).min() > -1e-10
    psi = ans.state(x)
    assert np.allclose(noise.noisy_density(ans, x, 0.0), np.outer(psi, psi.conj()))


def test_estimators_recover_exact_values_with_exact_frequencies():
    phi = 1.3
    psi = lattice.ground_state(4, 2, 0.5, phi).psi
    rho = np.outer(psi, psi.conj())
    exact = lattice.observables(psi, phi)
    big = 10**12
    counts = {s: np.rint(big * noise.setting_distribution(rho, s, 0.0)).astype(np.int64)
              for s in noise.SETTINGS}
    s, lnd = estimators.z_estimates(counts["Z"], 2, 0.0, 1.0, estimators.Mitigation.cumulative(4))
    cur = estimators.current_estimate(counts, phi, 0.0, 1.0, estimators.Mitigation())
    assert np.allclose([s, lnd, cur], [exact["S"], exact["lnD"], exact["I"]], atol=1e-6)


def test_readout_inversion_roundtrip():
    p = np.random.default_rng(2).dirichlet(np.ones(16))
    noisy = noise.readout_matrix_apply(p, 0.05)
    assert np.allclose(noise.readout_matrix_apply(noisy, 0.05, inverse=True), p)


def test_noisy_density_matches_qiskit_aer():
    from qiskit import QuantumCircuit
    from qiskit.circuit.library import UnitaryGate
    from qiskit_aer import AerSimulator
    from qiskit_aer.noise import depolarizing_error

    ans = circuits.sector_ansatz(4, 2, 1)
    x = np.random.default_rng(3).normal(size=ans.n_params)
    p = 0.02
    qc = QuantumCircuit(4)
    for q in range(4):
        if ans.start >> q & 1:
            qc.x(q)
    for g in ans.gates:
        u, _ = circuits.matrix(g.kind, x[g.first_param:g.first_param + 3])
        qc.append(UnitaryGate(u), list(g.qubits))
        qc.append(depolarizing_error(1 - (1 - p) ** 3, 2), list(g.qubits))
    qc.save_density_matrix()
    sim = AerSimulator(method="density_matrix")
    aer = np.asarray(sim.run(qc).result().data()["density_matrix"])
    assert np.allclose(aer, noise.noisy_density(ans, x, p), atol=1e-8)


def test_depolarising_inversion_recovers_white_noise_after_post_selection():
    phi, f = 1.3, 0.6
    psi = lattice.ground_state(4, 2, 0.5, phi).psi
    exact = lattice.observables(psi, phi)
    prob = f * np.abs(psi) ** 2 + (1 - f) / 16
    counts = np.rint(10**12 * prob).astype(np.int64)
    for step in (estimators.Mitigation(True, True, False, True), estimators.Mitigation.cumulative(4)):
        s, lnd = estimators.z_estimates(counts, 2, 0.0, f, step)
        assert np.allclose([s, lnd], [exact["S"], exact["lnD"]], atol=1e-6)


def test_outcome_distribution_is_symmetric_about_flux_pi():
    a, b = (np.abs(lattice.ground_state(6, 4, 0.5, np.pi + s * 0.2).psi) ** 2 for s in (-1, 1))
    assert np.allclose(a, b)

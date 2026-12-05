#!/usr/bin/env python3
"""Classical compact Maxwell plus scalar-charge tensor: spectrum, constraint and probe checks.

The reduced Hamiltonian solves the neutralized Gauss equation nonlocally.
It is a diagnostic for the source obstruction in the local gauge theory.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from stringnet_gravity_test import EPS, spectrum, sym_basis


ELECTRIC = 1.3       # ASSUMED Maxwell stiffnesses.
MAGNETIC = 0.8
TENSOR_E = 1.7       # ASSUMED tensor electric stiffness.
TENSOR_B = (2.2, 0.45)  # ASSUMED independent magnetic-stiffness checks.
PLANES = ((0, 1), (0, 2), (1, 2))


def forward(field, axis):
    return np.roll(field, -1, axis=axis) - field


def adjoint(field, axis):
    return np.roll(field, 1, axis=axis) - field


def difference_symbol(size):
    axis = np.expm1(2j * np.pi * np.fft.fftfreq(size))
    return np.stack(np.meshgrid(axis, axis, axis, indexing="ij"))


def inverse_laplacian(symbol):
    k2 = np.sum(abs(symbol) ** 2, axis=0)
    return np.divide(1.0, k2, out=np.zeros_like(k2), where=k2 > 0)


def compact_energy(angle, electric):
    plaquettes = [forward(angle[j], i) - forward(angle[i], j) for i, j in PLANES]
    return (0.5 * ELECTRIC * np.sum(electric**2, axis=0)
            + MAGNETIC * sum(2 * np.sin(b / 2)**2 for b in plaquettes))


def rank2_constraint(density, symbol, inverse, coupling):
    source = coupling * (density - density.mean())
    solution = inverse**2 * np.fft.fftn(source)
    tensor = symbol[:, None] * symbol[None, :] * solution
    gauss = np.fft.ifftn(np.sum(np.conj(symbol[:, None] * symbol[None, :])
                                 * tensor, axis=(0, 1))).real
    potential = TENSOR_E * np.fft.ifftn(solution).real
    return gauss, source, potential


def scalar_modes(momentum, magnetic):
    d = np.expm1(1j * momentum)
    basis = np.array(sym_basis(False))
    gauge = np.einsum("aij,i,j->a", basis, d, d)
    curls = np.einsum("iab,a,mbj->ijm", EPS, d, basis).reshape(9, 6)
    _, _, vh = np.linalg.svd(gauge.conj()[None, :])
    physical = vh[1:].conj().T
    operator = curls @ physical
    w2, vectors = np.linalg.eigh(TENSOR_E * magnetic * operator.conj().T @ operator)
    return np.sqrt(w2), physical @ vectors, float(np.max(abs(curls @ gauge)))


def log_slope(k, frequency):
    return float(np.polyfit(np.log(k), np.log(frequency), 1)[0])


def spectrum_check():
    momenta = 2 * np.pi * np.arange(1, 7) / 1024  # ASSUMED small nonzero momenta.
    photon_eigenvalues = []
    for k in momenta:
        d = np.expm1(1j * np.array([0., 0., k]))
        curl = np.einsum("iab,a->ib", EPS, d)
        photon_eigenvalues.append(np.linalg.eigvalsh(ELECTRIC * MAGNETIC * curl.conj().T @ curl))
    photon_eigenvalues = np.array(photon_eigenvalues)
    photon_count = int(np.count_nonzero(photon_eigenvalues[0] > 1e-12))
    photon_freq = np.sqrt(photon_eigenvalues[:, -1])
    c_gamma = photon_freq[0] / (2 * np.sin(momenta[0] / 2))
    basis = np.array(sym_basis(False))
    rotation = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 0.]])
    generator = np.einsum("aij,bij->ab", basis, rotation @ basis - basis @ rotation)
    helicities = []
    scalar_runs = []
    for magnetic in TENSOR_B:
        axial = [scalar_modes(np.array([0., 0., k]), magnetic) for k in momenta]
        w = np.array([a[0] for a in axial])
        # The three degenerate fast modes are resolved by the rotation generator.
        vectors = axial[0][1]
        slow = vectors[:, :2]
        fast = vectors[:, 2:]
        helicities = [np.linalg.eigvalsh(-1j * sub.conj().T @ generator @ sub).round(12).tolist()
                      for sub in (slow, fast)]
        diagonal = [scalar_modes(k * np.ones(3) / np.sqrt(3), magnetic) for k in momenta]
        lattice_norm = np.linalg.norm(np.expm1(1j * momenta[:, None]
                                              * np.ones(3) / np.sqrt(3)), axis=1)
        diagonal_expected = lattice_norm[:, None] * np.sqrt(TENSOR_E * magnetic) * np.array(
            [1 / np.sqrt(2), 1 / np.sqrt(2), 1, 1, 1]
        )
        scalar_runs.append({
            "tensor_magnetic": magnetic,
            "exponents_vs_k": [log_slope(momenta, branch) for branch in w.T],
            "speed_ratio": float(w[0, -1] / (c_gamma * 2 * np.sin(momenta[0] / 2))),
            "diagonal_frequency_residual": float(np.max(
                abs(np.array([mode[0] for mode in diagonal]) - diagonal_expected)
            )),
            "gauge_null": max(row[2] for row in axial + diagonal),
        })
    cubic = []
    vector_constraint_residual = []
    for k in momenta:
        eigenvalues, vectors, nullity, _, cubic_basis = spectrum("tl_vector", (0., 0., k))
        cubic.append(np.sqrt(eigenvalues[nullity:]))
        polarizations = np.einsum("ab,aij->bij", vectors[:, nullity:], cubic_basis)
        vector_constraint_residual.append(float(np.max(abs(polarizations[:, 2, :]))))
    limits = momenta[[0, -1]]
    ratios = 3 * (2 * np.sin(limits / 2))**2 * np.cos(limits / 2) / c_gamma
    return {
        "photon_polarizations": photon_count,
        "photon_exponent_vs_k": log_slope(momenta, photon_freq),
        "photon_speed": float(c_gamma),
        "scalar_charge": scalar_runs,
        "scalar_helicities": helicities,
        "cubic_exponents_vs_k": [log_slope(momenta, branch) for branch in np.array(cubic).T],
        "cubic_group_speed_ratio_at_k_limits": ratios.tolist(),
        "cubic_vector_constraint_residual": max(vector_constraint_residual),
    }


def profile_maxwell_rhs(angle, electric, permittivity_weight, magnetic_weight):
    magnetic = np.sin(forward(angle, 0))
    return ELECTRIC * permittivity_weight * electric, -MAGNETIC * adjoint(magnetic_weight * magnetic, 0)


def bracket_check():
    # One link per transverse cross-section and two neighboring lattice cells.
    angle = np.array([0.2, -0.3, 0.1, 0.0])  # ASSUMED.
    electric = np.array([0.11, 0.37, -0.23, 0.13])  # ASSUMED.
    left = np.array([1., 0., 0., 0.]) - 0.25
    right = np.array([0., 1., 0., 0.]) - 0.25

    def generator(weight, a, e):
        energy = 0.5 * ELECTRIC * e**2 + 2 * MAGNETIC * np.sin(forward(a, 0) / 2)**2
        return float(weight @ energy)

    da, de = profile_maxwell_rhs(angle, electric, right, right)
    d_left_a = MAGNETIC * adjoint(left * np.sin(forward(angle, 0)), 0)
    d_left_e = ELECTRIC * left * electric
    bracket = float(d_left_a @ da + d_left_e @ de)
    step = 1e-5  # ASSUMED finite-difference step.
    finite = (generator(left, angle + step * da, electric + step * de)
              - generator(left, angle - step * da, electric - step * de)) / (2 * step)
    return {"projected_energy_bracket": bracket, "finite_difference": finite}


def continuity_check():
    # ASSUMED compactly supported Maxwell data, away from the periodic seam.
    angle = np.zeros(16)
    electric = np.zeros_like(angle)
    angle[7:10] = (0.2, -0.3, 0.1)
    electric[7:10] = (0.11, 0.37, -0.23)
    da, de = profile_maxwell_rhs(angle, electric, 1, 1)
    sin_b = np.sin(forward(angle, 0))
    energy_rate = ELECTRIC * electric * de + MAGNETIC * sin_b * forward(da, 0)
    flux = -ELECTRIC * MAGNETIC * sin_b * np.roll(electric, -1)
    return {
        "total_energy_rate": float(energy_rate.sum()),
        "energy_dipole_rate": float(np.arange(angle.size) @ energy_rate),
        "integrated_maxwell_flux": float(flux.sum()),
        "energy_continuity_residual": float(np.max(abs(energy_rate - adjoint(flux, 0)))),
    }


def charge_field(symbol, inverse, site):
    # Unit compact-U(1) electric probe with uniform compensating charge (ASSUMED).
    size = inverse.shape[0]
    charge = np.full(inverse.shape, -1 / size**3)
    charge[site] += 1
    field = np.fft.ifftn(symbol * (inverse * np.fft.fftn(charge)), axes=(1, 2, 3)).real
    divergence = sum(adjoint(field[i], i) for i in range(3))
    return 0.5 * ELECTRIC * np.sum(field**2, axis=0), float(np.max(abs(divergence - charge)))


def packet_energy(angle, electric, weight):
    return weight * (0.5 * ELECTRIC * electric**2 + 2 * MAGNETIC * np.sin(forward(angle, 0) / 2)**2)


def center(energy):
    phase = np.exp(2j * np.pi * np.arange(energy.size) / energy.size)
    return float(np.angle(phase @ energy) * energy.size / (2 * np.pi) % energy.size)


def packet_check(angle, electric, weight, duration, step):
    start = float(packet_energy(angle, electric, weight).sum())
    max_drift = 0.0
    for _ in range(round(duration / step)):
        _, rate = profile_maxwell_rhs(angle, electric, weight, weight)
        electric = electric + 0.5 * step * rate
        rate, _ = profile_maxwell_rhs(angle, electric, weight, weight)
        angle = angle + step * rate
        _, rate = profile_maxwell_rhs(angle, electric, weight, weight)
        electric = electric + 0.5 * step * rate
        max_drift = max(max_drift, abs(packet_energy(angle, electric, weight).sum() / start - 1))
    return center(packet_energy(angle, electric, weight)), float(max_drift)


def reduced_rhs(state, inverse, coupling):
    angle, electric = state
    density = packet_energy(angle, electric, 1)
    potential = TENSOR_E * coupling * np.fft.ifft(inverse**2 * np.fft.fft(density)).real
    weight = 1 + coupling * potential
    return np.array(profile_maxwell_rhs(angle, electric, weight, weight))


def reduced_energy(state, inverse, coupling):
    density = packet_energy(*state, 1)
    potential = TENSOR_E * coupling * np.fft.ifft(inverse**2 * np.fft.fft(density)).real
    return float(np.sum(density * (1 + 0.5 * coupling * potential)))


def reduced_check(state, inverse, coupling, step):
    energy = reduced_energy(state, inverse, coupling)
    start = state
    constraint_error = 0.0
    for _ in range(round(4 / step)):  # ASSUMED duration.
        k1 = reduced_rhs(state, inverse, coupling)
        k2 = reduced_rhs(state + 0.5 * step * k1, inverse, coupling)
        k3 = reduced_rhs(state + 0.5 * step * k2, inverse, coupling)
        k4 = reduced_rhs(state + step * k3, inverse, coupling)
        state = state + step / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        # E_xx = inverse double difference of the periodic, neutralized source.
        density = packet_energy(*state, 1)
        source = coupling * (density - density.mean())
        symbol = np.expm1(2j * np.pi * np.fft.fftfreq(density.size))
        field = np.fft.ifft(symbol**2 * inverse**2 * np.fft.fft(source)).real
        residual = adjoint(adjoint(field, 0), 0) - source
        constraint_error = max(constraint_error, float(np.max(abs(residual))))
    return {
        "relative_total_energy_error": abs(reduced_energy(state, inverse, coupling) / energy - 1),
        "relative_maxwell_energy_change": abs(
            float(packet_energy(*state, 1).sum() / packet_energy(*start, 1).sum() - 1)
        ),
        "rank2_gauss_error": constraint_error,
    }


def probe_check(size):
    symbol = difference_symbol(size)
    inverse = inverse_laplacian(symbol)
    x = np.arange(size)
    k_min = 2 * np.pi / size
    # ASSUMED external photon-sector background at one instant. The nonuniform
    # transverse electric field satisfies Maxwell Gauss and is held for the probes.
    electric_bg = np.zeros_like(symbol.real)
    electric_bg[1] = (0.25 * (2 * np.sin(k_min / 2))**2
                      * np.sqrt(1 + 0.6 * np.cos(k_min * x)))[:, None, None]
    density = compact_energy(np.zeros_like(electric_bg), electric_bg)
    _, _, potential = rank2_constraint(density, symbol, inverse, 1)
    profile = potential[:, 0, 0]
    site_x = size // 4
    charge, charge_gauss = charge_field(symbol, inverse, (site_x, size // 2, size // 2))
    line = charge.sum(axis=(1, 2))
    dx = (x - site_x + size / 2) % size - size / 2
    width = np.sqrt(size / 5)
    angle = 0.04 * np.exp(-0.5 * (dx / width)**2) * np.cos((np.pi / 4) * dx)
    k = 2 * np.pi * np.fft.fftfreq(size)
    omega = np.sqrt(ELECTRIC * MAGNETIC) * 2 * np.sin(k / 2)
    omega[size // 2] = 0  # real one-way wave-packet convention at Nyquist.
    electric = np.fft.ifft(-1j * omega * np.fft.fft(angle) / ELECTRIC).real
    packet = packet_energy(angle, electric, 1)
    halfpoint_derivative = 0.5 * (np.roll(profile, -1) - np.roll(profile, 1))
    flat_center, flat_drift = packet_check(angle, electric, np.ones(size), size / 4, 0.05)
    rows = {}
    for name, coupling, charge_mix in (("off", 0., 1.), ("em_only", 1., 1.), ("mismatched", 1., 0.5)):
        gauss, source, phi = rank2_constraint(density, symbol, inverse, coupling)
        g_force = float(-coupling * (halfpoint_derivative @ packet) / packet.sum())
        q_force = float(-coupling * charge_mix * (halfpoint_derivative @ line) / line.sum())
        end, drift = packet_check(angle, electric, 1 + coupling * phi[:, 0, 0], size / 4, 0.05)
        rows[name] = {
            "max_gauss_error": float(np.max(abs(gauss - source))),
            "raw_periodic_mean_obstruction": float(coupling * density.mean()),
            "max_background_potential": float(np.max(abs(phi))),
            "photon_normalized_force": g_force,
            "charge_normalized_force": q_force,
            "matter_minus_photon_fraction": q_force / g_force - 1 if g_force else None,
            "photon_centroid_shift_vs_off": float((end - flat_center + size / 2) % size - size / 2),
            "packet_max_relative_energy_drift": drift,
        }
    # Separately let a transverse packet source its own longitudinal tensor field.
    inverse_1d = inverse[:, 0, 0]
    state = np.stack([angle, electric])
    dynamics = {
        "off": reduced_check(state, inverse_1d, 0, 0.05),
        "on_dt_0.025": reduced_check(state, inverse_1d, 1, 0.025),
        "on_dt_0.0125": reduced_check(state, inverse_1d, 1, 0.0125),
    }
    return {"size": size, "electric_gauss_error": charge_gauss,
            "flat_packet_energy_drift": flat_drift, "probes": rows, "dynamics": dynamics}


def validate(result):
    bracket = result["bracket"]
    assert abs(bracket["projected_energy_bracket"]) > 0.01
    assert abs(bracket["projected_energy_bracket"] - bracket["finite_difference"]) < 1e-9
    continuity = result["continuity"]
    assert abs(continuity["total_energy_rate"]) < 1e-12
    assert abs(continuity["energy_dipole_rate"]) > 0.01
    assert abs(continuity["energy_dipole_rate"] - continuity["integrated_maxwell_flux"]) < 1e-12
    assert continuity["energy_continuity_residual"] < 1e-12
    s = result["spectrum"]
    assert s["photon_polarizations"] == 2 and abs(s["photon_exponent_vs_k"] - 1) < 0.001
    assert s["scalar_helicities"] == [[-1.0, 1.0], [-2.0, 0.0, 2.0]]
    for run, magnetic in zip(s["scalar_charge"], TENSOR_B):
        assert abs(run["speed_ratio"] - np.sqrt(TENSOR_E * magnetic / (ELECTRIC * MAGNETIC))) < 1e-12
        assert np.max(abs(np.array(run["exponents_vs_k"]) - 1)) < 0.001
        assert run["gauge_null"] < 1e-12 and run["diagonal_frequency_residual"] < 1e-12
    assert np.max(abs(np.array(s["cubic_exponents_vs_k"]) - 3)) < 0.001
    for run in result["probe_runs"]:
        off, shared, mismatch = (run["probes"][key] for key in ("off", "em_only", "mismatched"))
        assert off["photon_normalized_force"] == off["charge_normalized_force"] == 0
        assert off["photon_centroid_shift_vs_off"] == 0
        assert shared["raw_periodic_mean_obstruction"] > 0
        assert shared["max_gauss_error"] < 1e-12 and run["electric_gauss_error"] < 1e-12
        assert shared["photon_centroid_shift_vs_off"] != 0
        assert mismatch["charge_normalized_force"] == 0.5 * shared["charge_normalized_force"]
        assert abs(mismatch["matter_minus_photon_fraction"]) > 0.45
        for evolution in run["dynamics"].values():
            assert evolution["rank2_gauss_error"] < 1e-12
            assert evolution["relative_total_energy_error"] < 1e-6
        coarse = run["dynamics"]["on_dt_0.025"]
        fine = run["dynamics"]["on_dt_0.0125"]
        assert fine["relative_total_energy_error"] < coarse["relative_total_energy_error"]
        assert fine["relative_maxwell_energy_change"] > 1e-6


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="optional JSON output with checkpoints after each size")
    args = parser.parse_args()
    result = {"spectrum": spectrum_check(), "bracket": bracket_check(),
              "continuity": continuity_check(), "probe_runs": []}
    for size in (32, 64):  # ASSUMED refinement sizes.
        result["probe_runs"].append(probe_check(size))
        if args.out:
            with args.out.with_suffix(".tmp").open("w", encoding="utf-8") as checkpoint:
                json.dump(result, checkpoint, indent=2)
            args.out.with_suffix(".tmp").replace(args.out)
    validate(result)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

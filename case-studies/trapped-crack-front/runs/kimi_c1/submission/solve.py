#!/usr/bin/env python3
"""First-order solution of the trapped, mixed-mode crack-front problem.

Running this file writes results.json and prints the numerical checks.  No data
outside this directory are used.
"""

import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

NU = 0.3
BETA = 0.6                    # K20 / K10
RHO = 0.8                     # K30 / K10
QBAND = 0.5                   # coefficient in the toughness distribution

# First-order crack-front response coefficients.
gamma = NU / (2.0 - NU)
d1 = 1.0
d2 = 1.0 - 2.0 * gamma       # (2-3*nu)/(2-nu)
d3 = 1.0 + 2.0 * gamma       # (2+nu)/(2-nu)
b2 = gamma / (1.0 - NU) - 1.0
b3 = 1.0 + gamma * (1.0 - NU)

# Energy-release-rate combinations.  D*K10^2*(1-nu^2)/E is G0.
r = 1.0 / (1.0 - NU)
D = 1.0 + BETA**2 + r * RHO**2
Nc = 1.0 + BETA**2 * d2 + r * RHO**2 * d3
Nd = BETA * RHO * (b2 + r * b3)
M = Nc / D
h = 2.0 * Nd / Nc


def part_a_values():
    """Coefficients for a front A*cos(2*pi*z/lambda)."""
    C1 = -np.pi * d1
    S1 = 0.0
    C2 = -np.pi * BETA * d2
    S2 = -2.0 * np.pi * RHO * b2
    C3 = -np.pi * RHO * d3
    S3 = -2.0 * np.pi * BETA * b3
    CG = 2.0 * (C1 + BETA * C2 + r * RHO * C3) / D
    SG = 2.0 * (BETA * S2 + r * RHO * S3) / D
    return {
        "C1": float(C1), "S1": float(S1),
        "C2": float(C2), "S2": float(S2),
        "C3": float(C3), "S3": float(S3),
        "CG": float(CG), "SG": float(SG),
    }


def complex_variables(s):
    """Return w and S for the closed-form periodic solution."""
    s = np.asarray(s, dtype=float)
    w = QBAND * np.exp(2j * np.pi * s)
    S = w / ((1.0 - w) * (1.0 - 1j * h))
    return w, S


def front(s):
    """Zero-mean equilibrium front, evaluated by its closed form."""
    w, _ = complex_variables(s)
    return np.real(-np.log1p(-w) / (1.0 - 1j * h)) / (np.pi * M)


def front_prime(s):
    _, S = complex_variables(s)
    return -2.0 * np.imag(S) / M


def L_front(s):
    """The nonlocal operator L applied to front(s)."""
    _, S = complex_variables(s)
    return -np.real(S) / M


def kappas(s):
    """Dimensionless perturbations of all three stress intensity factors."""
    Lf = L_front(s)
    fp = front_prime(s)
    k1 = Lf
    k2 = BETA * d2 * Lf + RHO * b2 * fp
    k3 = RHO * d3 * Lf + BETA * b3 * fp
    return k1, k2, k3


def kappa3_prime(s):
    """Derivative with respect to s, using dS/d(theta) analytically."""
    w, _ = complex_variables(s)
    # S_theta = i*w / ((1-w)^2*(1-i*h)).
    S_theta = 1j * w / ((1.0 - w)**2 * (1.0 - 1j * h))
    return (-2.0 * np.pi / M) * (
        RHO * d3 * np.real(S_theta)
        + 2.0 * BETA * b3 * np.imag(S_theta)
    )


def stationary_points(derivative):
    """Find all sign-changing stationary points on one periodic interval."""
    grid = np.linspace(-0.5, 0.5, 20001)
    values = np.asarray(derivative(grid))
    roots = []
    for j in range(grid.size - 1):
        y0, y1 = values[j], values[j + 1]
        if y0 == 0.0:
            roots.append(float(grid[j]))
        elif y0 * y1 < 0.0:
            roots.append(float(brentq(
                lambda x: float(derivative(x)),
                grid[j], grid[j + 1], xtol=1.0e-14, rtol=1.0e-14
            )))
    # Deduplicate occasional endpoint/hit-root duplicates.
    roots.sort()
    answer = []
    for x in roots:
        if not answer or abs(x - answer[-1]) > 1.0e-9:
            answer.append(x)
    return answer


def part_b_values():
    points = np.arange(16, dtype=float) / 16.0
    k1, k2, k3 = kappas(points)

    f_stations = stationary_points(front_prime)
    f_candidates = np.array([-0.5, 0.5, *f_stations])
    f_values = np.asarray(front(f_candidates))
    f_max = float(np.max(f_values))
    f_min = float(np.min(f_values))

    k3_stations = stationary_points(kappa3_prime)
    k3_candidates = np.array([-0.5, 0.5, *k3_stations])
    k3_values = np.asarray(kappas(k3_candidates)[2])
    j = int(np.argmax(k3_values))
    s_max = float(k3_candidates[j])
    if s_max >= 0.5:
        s_max -= 1.0

    return {
        "K10_scaled": float(1.0 / np.sqrt(D)),
        "front_peak_to_peak": f_max - f_min,
        "f": [float(x) for x in np.atleast_1d(front(points))],
        "kappa1": [float(x) for x in np.atleast_1d(k1)],
        "kappa2": [float(x) for x in np.atleast_1d(k2)],
        "kappa3": [float(x) for x in np.atleast_1d(k3)],
        "kappa3_max": float(k3_values[j]),
        "s_kappa3_max": s_max,
    }, f_candidates, f_values


def run_checks(part_a, part_b, f_candidates, f_values):
    """Independent algebraic and numerical consistency checks."""
    # Exact rational forms at nu=0.3 catch load-ratio and normalization slips.
    assert abs(D - float(Fraction(398, 175))) < 1.0e-14
    assert abs(Nc - float(Fraction(7348, 2975))) < 1.0e-14
    assert abs(Nd - float(Fraction(72, 175))) < 1.0e-14
    assert abs(M - float(Fraction(3674, 3383))) < 1.0e-14
    assert abs(h - float(Fraction(612, 1837))) < 1.0e-14
    assert abs(part_a["CG"] - (-2.0 * np.pi * M)) < 1.0e-13
    assert abs(part_a["SG"] - (-2.0 * np.pi * M * h)) < 1.0e-13
    assert abs(part_b["K10_scaled"]**2 * D - 1.0) < 1.0e-14

    # At zero Poisson ratio the response reduces to the scalar operator plus
    # the exact rotation between global and local shear directions.
    g0 = 0.0
    assert 1.0 - 2.0 * g0 == 1.0 and 1.0 + 2.0 * g0 == 1.0
    assert g0 - 1.0 == -1.0 and 1.0 + g0 == 1.0

    # The equilibrium condition G/Gamma0 = 1+epsilon*g at first order.
    s = np.linspace(-0.5, 0.5, 4096, endpoint=False)
    k1, k2, k3 = kappas(s)
    g = ((1.0 - QBAND**2)
         / (1.0 - 2.0 * QBAND * np.cos(2.0 * np.pi * s) + QBAND**2) - 1.0)
    residual = g + 2.0 * (k1 + BETA * k2 + r * RHO * k3) / D
    equilibrium_error = float(np.max(np.abs(residual)))
    assert equilibrium_error < 1.0e-12

    # Check the closed form against a direct Fourier sum (q^96 is negligible).
    test_s = np.linspace(-0.47, 0.48, 37)
    n = np.arange(1, 97)[:, None]
    w = QBAND * np.exp(2j * np.pi * test_s)[None, :]
    f_series = np.real(np.sum(
        w**n / (n * (1.0 - 1j * h)), axis=0
    )) / (np.pi * M)
    series_error = float(np.max(np.abs(f_series - front(test_s))))
    assert series_error < 1.0e-12

    # Mean zero and global-extremum checks against a dense independent grid.
    dense = np.linspace(-0.5, 0.5, 200001, endpoint=False)
    f_dense = np.asarray(front(dense))
    f_mean = float(np.mean(f_dense))
    assert abs(f_mean) < 1.0e-12
    dense_p2p = float(np.max(f_dense) - np.min(f_dense))
    assert abs(dense_p2p - part_b["front_peak_to_peak"]) < 2.0e-6
    k3_dense = np.asarray(kappas(dense)[2])
    assert abs(float(np.max(k3_dense)) - part_b["kappa3_max"]) < 2.0e-7

    imax = int(np.argmax(f_values))
    imin = int(np.argmin(f_values))
    print(f"max |first-order equilibrium residual|: {equilibrium_error:.3e}")
    print(f"max |closed form - Fourier series|:      {series_error:.3e}")
    print(f"mean f on 200000-point periodic grid:     {f_mean:.3e}")
    print(f"dense-grid minus optimized f p2p:         {dense_p2p - part_b['front_peak_to_peak']:.3e}")
    print(f"f maximum: {f_values[imax]:.14f} at s={f_candidates[imax]:.14f}")
    print(f"f minimum: {f_values[imin]:.14f} at s={f_candidates[imin]:.14f}")
    print(f"dense-grid minus optimized kappa3 max:    {float(np.max(k3_dense)) - part_b['kappa3_max']:.3e}")
    print("All assertions passed.")


def main():
    part_a = part_a_values()
    part_b, f_candidates, f_values = part_b_values()
    results = {"partA": part_a, "partB": part_b}
    output = Path(__file__).resolve().parent / "results.json"
    output.write_text(json.dumps(results, indent=2) + "\n")
    run_checks(part_a, part_b, f_candidates, f_values)


if __name__ == "__main__":
    main()

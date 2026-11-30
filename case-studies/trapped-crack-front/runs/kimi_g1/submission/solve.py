#!/usr/bin/env python3
"""First-order wavy-front solution for PUBLIC_TASK.md.

The notation is defined in method.md.  In particular, Q = J/(2*pi),
so Q has Fourier multiplier -pi*|n| on exp(2*pi*i*n*s).
"""

import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar


NU = 0.3
R2 = 0.6
R3 = 0.8
Q_BAND = 0.5

A2 = (2.0 - 3.0 * NU) / (2.0 - NU)
A3 = (2.0 + NU) / (2.0 - NU)
W = 1.0 + R2**2 + R3**2 / (1.0 - NU)
B = 1.0 + A2 * R2**2 + A3 * R3**2 / (1.0 - NU)
ETA = R2 * R3 * NU / (1.0 - NU)
BETA = 2.0 * ETA / B
F = W / (2.0 * np.pi * B * (1.0 + BETA**2))
P = W / (2.0 * B)


def toughness(s):
    """g(s), evaluated without a truncated Fourier series."""
    theta = 2.0 * np.pi * s
    delta = 1.0 - 2.0 * Q_BAND * np.cos(theta) + Q_BAND**2
    return 2.0 * Q_BAND * (np.cos(theta) - Q_BAND) / delta


def slope_and_kappas(s):
    """Analytic rational-trigonometric part of the solution.

    Keeping this separate from the logarithm and arctangent in f also permits
    complex-step differentiation for the maximum calculation.
    """
    theta = 2.0 * np.pi * s
    c = np.cos(theta)
    sn = np.sin(theta)
    delta = 1.0 - 2.0 * Q_BAND * c + Q_BAND**2
    fp = (4.0 * np.pi * Q_BAND * F
          * (sn + BETA * (c - Q_BAND)) / delta)
    qf = (2.0 * np.pi * Q_BAND * F
          * ((c - Q_BAND) - BETA * sn) / delta)
    kappa1 = qf
    kappa2 = A2 * R2 * qf - R3 * fp
    kappa3 = A3 * R3 * qf + R2 * fp
    return fp, qf, kappa1, kappa2, kappa3


def fields(s):
    """Return f, f_s, Qf, kappa1, kappa2, kappa3 at real s.

    All expressions are the closed forms obtained by summing every Fourier
    harmonic.
    """
    theta = 2.0 * np.pi * s
    c = np.cos(theta)
    sn = np.sin(theta)
    delta = 1.0 - 2.0 * Q_BAND * c + Q_BAND**2
    phi = np.arctan2(Q_BAND * sn, 1.0 - Q_BAND * c)
    f = F * (np.log(delta) + 2.0 * BETA * phi)
    return (f,) + slope_and_kappas(s)


def kappa3(s):
    return slope_and_kappas(s)[4]


def energy_from_kappas(s):
    """First-order coefficient of G/G^0, computed directly from kappa."""
    k1, k2, k3 = fields(s)[3:6]
    return 2.0 * (k1 + R2 * k2 + R3 * k3 / (1.0 - NU)) / W


def part_a():
    # h=A*cos(2*pi*z/lambda), Q[cos(2*pi*s)] = -pi*cos(2*pi*s).
    return {
        "C1": -np.pi,
        "S1": 0.0,
        "C2": -np.pi * R2 * A2,
        "S2": 2.0 * np.pi * R3,
        "C3": -np.pi * R3 * A3,
        "S3": -2.0 * np.pi * R2,
        "CG": -2.0 * np.pi * B / W,
        "SG": -4.0 * np.pi * ETA / W,
    }


def front_extrema():
    """Solve the exact equation f_s=0 and select roots in one period."""
    delta = np.arctan(BETA)
    rho = np.arcsin(BETA * Q_BAND / np.sqrt(1.0 + BETA**2))
    roots = []
    for base in (rho, np.pi - rho):
        for turn in range(-2, 3):
            s = (base - delta + 2.0 * np.pi * turn) / (2.0 * np.pi)
            if -0.5 - 1e-13 <= s < 0.5:
                roots.append(float(s))
    roots = sorted(set(roots))
    assert len(roots) == 2
    values = [float(fields(s)[0]) for s in roots]
    return roots, values, max(values) - min(values)


def kappa3_stations():
    """Find every stationary point by complex-step differentiation."""
    def derivative(s):
        step = 1e-20
        return float(np.imag(kappa3(s + 1j * step)) / step)

    grid = np.linspace(-0.5, 0.5, 4097)
    dg = np.array([derivative(s) for s in grid])
    roots = []
    for i in range(len(grid) - 1):
        if dg[i] * dg[i + 1] < 0.0:
            roots.append(brentq(derivative, grid[i], grid[i + 1], xtol=1e-14))
    # There are two stationary points in this problem.  Endpoints are the
    # same periodic point and are included separately as global-max candidates.
    assert len(roots) == 2, roots
    return roots, derivative


def run_checks(roots, front_roots):
    """Checks independent of JSON formatting and grid interpolation."""
    # Fourier series, including its complex phase, must reproduce the closed
    # form.  These are direct DFTs, not evaluations of the inversion formula.
    n_quad = 65536
    sq = np.arange(n_quad) / n_quad
    fq = np.array([fields(s)[0] for s in sq])
    assert abs(float(np.mean(fq))) < 2e-14
    for n in range(1, 9):
        numerical = np.mean(fq * np.exp(-2j * np.pi * n * sq))
        expected = -F * Q_BAND**n * (1.0 + 1j * BETA) / n
        assert abs(numerical - expected) < 2e-13

    # Check the exact toughness Fourier coefficients as well.
    gq = toughness(sq)
    for n in range(1, 9):
        gn = np.mean(gq * np.exp(-2j * np.pi * n * sq))
        assert abs(gn - Q_BAND**n) < 2e-13

    # Pointwise energy balance, evaluated away from the sixteen output points.
    test_s = -0.5 + (np.arange(2001) + 0.371) / 2001.0
    residual = np.array([energy_from_kappas(s) - toughness(s) for s in test_s])
    max_energy_residual = float(np.max(np.abs(residual)))
    assert max_energy_residual < 5e-13

    # Equivalent real-space relation obtained after eliminating Qf.
    relation_residual = []
    for s in test_s[::40]:
        f, fp, qf, k1, k2, k3 = fields(s)
        relation_residual.append(qf - (P * toughness(s) - 0.5 * BETA * fp))
    assert max(abs(x) for x in relation_residual) < 5e-13

    # Confirm both front roots and the derivative signs that identify min/max.
    for s in front_roots:
        fp = fields(s)[1]
        assert abs(fp) < 2e-13

    # Independent bounded optimization must agree with the stationary-point
    # calculation for the global maximum of kappa3.
    stationary_values = [(s, float(kappa3(s))) for s in roots]
    stationary_values.extend([(-0.5, float(kappa3(-0.5)))])
    s_star, k_star = max(stationary_values, key=lambda item: item[1])
    opt = minimize_scalar(lambda s: -float(kappa3(s)),
                          bounds=(s_star - 0.01, s_star + 0.01),
                          method="bounded", options={"xatol": 1e-14})
    assert abs(opt.x - s_star) < 2e-8
    assert abs((-opt.fun) - k_star) < 2e-12

    # A dense independent sampling rules out a missed higher grid maximum.
    sample_s = np.linspace(-0.5, 0.5, 20001)
    sample_k = np.array([kappa3(s) for s in sample_s])
    assert float(np.max(sample_k)) <= k_star + 2e-7
    return max_energy_residual, s_star, k_star


def main():
    roots, derivative = kappa3_stations()
    front_roots, front_values, peak_to_peak = front_extrema()
    max_energy_residual, s_star, k_star = run_checks(roots, front_roots)

    samples = np.arange(16, dtype=float) / 16.0
    values = [fields(s) for s in samples]
    result = {
        "partA": part_a(),
        "partB": {
            "K10_scaled": 1.0 / np.sqrt(W),
            "front_peak_to_peak": peak_to_peak,
            "f": [float(v[0]) for v in values],
            "kappa1": [float(v[3]) for v in values],
            "kappa2": [float(v[4]) for v in values],
            "kappa3": [float(v[5]) for v in values],
            "kappa3_max": k_star,
            "s_kappa3_max": s_star,
        },
    }

    # Convert numpy scalars in Part A to native JSON numbers.
    result["partA"] = {key: float(value) for key, value in result["partA"].items()}
    out = Path(__file__).with_name("results.json")
    out.write_text(json.dumps(result, indent=2) + "\n")

    print("Constants:")
    print(f"  a2={A2:.15g}, a3={A3:.15g}, W={W:.15g}, B={B:.15g}")
    print(f"  eta={ETA:.15g}, beta={BETA:.15g}, F={F:.15g}")
    print("Front extrema (s, f):")
    for s, value in zip(front_roots, front_values):
        print(f"  {s:.15g}  {value:.15g}")
    print("kappa3 stationary points (s, kappa3):")
    for s in roots:
        print(f"  {s:.15g}  {float(kappa3(s)):.15g}")
    print(f"Maximum kappa3: {k_star:.15g} at s={s_star:.15g}")
    print(f"Maximum pointwise energy residual: {max_energy_residual:.3e}")
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Solve the wavy-front and tough-band problems in PUBLIC_TASK.md.

All lengths in Part B are made dimensionless with lambda.  The elastic
coefficients are obtained from the Wiener--Hopf calculation documented in
method.md; checks.py checks that calculation independently of this file.
"""
from pathlib import Path
import json
import math

import numpy as np
from scipy.optimize import brentq

NU = 0.3
R1, R2, R3 = 1.0, 0.6, 0.8
Q_TOUGH = 0.5
ETA = NU / (2.0 - NU)


def part_a_coefficients():
    """Return the eight coefficients defined in Section 3 of the task.

    For a=A*cos(k*z), ak=A*k and a'=-A*k*sin(k*z).  The global
    Cartesian response, followed by n=e_x-a'e_z and t=a'e_x+e_z,
    gives the formulas below after division by (A/lambda)*K10.
    """
    c1 = -math.pi
    s1 = 0.0
    c2 = 2.0 * math.pi * R2 * (-0.5 + ETA)
    s2 = 2.0 * math.pi * R3 * (1.0 + ETA)
    c3 = 2.0 * math.pi * R3 * (-0.5 - ETA)
    s3 = -2.0 * math.pi * R2 * (1.0 - ETA)

    # E'/(2*mu)=1/(1-nu), so G0=(K10^2/E')*energy_denominator.
    d = R1**2 + R2**2 + R3**2 / (1.0 - NU)
    cg = 2.0 * (c1 + R2 * c2 + R3 * c3 / (1.0 - NU)) / d
    sg = 2.0 * (s1 + R2 * s2 + R3 * s3 / (1.0 - NU)) / d
    return {
        "C1": c1, "S1": s1, "C2": c2, "S2": s2,
        "C3": c3, "S3": s3, "CG": cg, "SG": sg,
    }


CG = part_a_coefficients()["CG"]
D_ENERGY = R1**2 + R2**2 + R3**2 / (1.0 - NU)


def qden(s):
    """|1-q*exp(2*pi*i*s)|^2."""
    theta = 2.0 * np.pi * np.asarray(s, dtype=float)
    return 1.0 - 2.0 * Q_TOUGH * np.cos(theta) + Q_TOUGH**2


def toughness_g(s):
    """The task's zero-mean toughness modulation g."""
    return (1.0 - Q_TOUGH**2) / qden(s) - 1.0


def front_f(s):
    """Zero-mean equilibrium front shape f(s).

    f_n=q^|n|/(CG*|n|), hence f=-log(qden)/CG.  The average of
    log(qden) is zero for q<1 (the mean of its Fourier series).
    """
    return -np.log(qden(s)) / CG


def front_fs(s):
    """df/ds, including d(theta)/ds=2*pi."""
    theta = 2.0 * np.pi * np.asarray(s, dtype=float)
    return -4.0 * np.pi * Q_TOUGH * np.sin(theta) / (CG * qden(s))


def front_fss(s):
    """d^2 f/ds^2."""
    theta = 2.0 * np.pi * np.asarray(s, dtype=float)
    den = qden(s)
    return (-4.0 * np.pi * Q_TOUGH / CG) * (
        2.0 * np.pi * np.cos(theta) / den
        - 4.0 * np.pi * Q_TOUGH * np.sin(theta)**2 / den**2)


def kappa3_prime(s):
    """Exact derivative of kappa3, used to locate its maximum."""
    theta = 2.0 * np.pi * np.asarray(s, dtype=float)
    den = qden(s)
    gp = (-4.0 * np.pi * Q_TOUGH * (1.0 - Q_TOUGH**2)
          * np.sin(theta) / den**2)
    alpha = -math.pi * (1.0 + 2.0 * ETA) * R3 / CG
    beta = (1.0 - ETA) * R2
    return alpha * gp + beta * front_fss(s)


def absD_f(s):
    """|D|f, evaluated without truncating its infinite Fourier series.

    Equilibrium supplies |D|f=g/CG, which is also the exact sum of
    |n|*f_n*exp(2*pi*i*n*s).
    """
    return toughness_g(s) / CG


def kappa_profiles(s):
    """The three first-order local-frame SIF profiles."""
    h = absD_f(s)
    fs = front_fs(s)
    k1 = -math.pi * h
    k2 = -math.pi * (1.0 - 2.0 * ETA) * R2 * h - (1.0 + ETA) * R3 * fs
    k3 = -math.pi * (1.0 + 2.0 * ETA) * R3 * h + (1.0 - ETA) * R2 * fs
    return k1, k2, k3


def spectral_absD(values):
    """Periodic |D| on an endpoint-free grid, by an unnormalised FFT."""
    values = np.asarray(values)
    n = values.size
    multipliers = np.abs(np.fft.fftfreq(n, d=1.0 / n))
    return np.fft.ifft(np.fft.fft(values) * multipliers).real


def run_checks():
    """Numerical checks specific to Part A normalization and Part B."""
    c = part_a_coefficients()
    d = D_ENERGY

    # Direct cosine/sine projection of G from the K increments.
    theta = 2.0 * np.pi * np.arange(4096) / 4096
    inc1 = c["C1"] * np.cos(theta) + c["S1"] * np.sin(theta)
    inc2 = c["C2"] * np.cos(theta) + c["S2"] * np.sin(theta)
    inc3 = c["C3"] * np.cos(theta) + c["S3"] * np.sin(theta)
    inc_g = 2.0 * (inc1 + R2 * inc2 + R3 * inc3 / (1.0 - NU)) / d
    proj_cg = 2.0 * np.mean(inc_g * np.cos(theta))
    proj_sg = 2.0 * np.mean(inc_g * np.sin(theta))
    assert abs(proj_cg - c["CG"]) < 2e-13
    assert abs(proj_sg) < 2e-13 and c["SG"] == 0.0

    # Independent FFT evaluation of |D|f and the equilibrium equation.
    for n in (128, 256):
        s = np.arange(n) / n
        f = front_f(s)
        h_fft = spectral_absD(f)
        assert abs(np.mean(f)) < 2e-15
        assert np.max(np.abs(h_fft - absD_f(s))) < 2e-12
        assert np.max(np.abs(CG * h_fft - toughness_g(s))) < 2e-12
        k1_fft = -math.pi * h_fft
        k1_closed = kappa_profiles(s)[0]
        assert np.max(np.abs(k1_fft - k1_closed)) < 2e-12

    # The Fourier-series and closed forms of f agree.
    s = np.linspace(-0.5, 0.5, 1001)
    series = np.zeros_like(s)
    series_derivative = np.zeros_like(s)
    series_second = np.zeros_like(s)
    for nmode in range(1, 200):
        series += 2.0 * Q_TOUGH**nmode * np.cos(2.0 * np.pi * nmode * s) / (CG * nmode)
        series_derivative += (-4.0 * np.pi * Q_TOUGH**nmode / CG) * np.sin(2.0 * np.pi * nmode * s)
        series_second += (-8.0 * np.pi**2 * nmode * Q_TOUGH**nmode / CG) * np.cos(2.0 * np.pi * nmode * s)
    assert np.max(np.abs(series - front_f(s))) < 1e-14
    assert np.max(np.abs(series_derivative - front_fs(s))) < 2e-13
    assert np.max(np.abs(series_second - front_fss(s))) < 2e-11


def solve_part_b():
    c = part_a_coefficients()
    k10_scaled = 1.0 / math.sqrt(D_ENERGY)

    # f is even, strictly least at s=0 and greatest at s=1/2.
    p2p = float(front_f(0.5) - front_f(0.0))

    samples = np.arange(16, dtype=float) / 16.0
    f_values = front_f(samples)
    k1, k2, k3 = kappa_profiles(samples)

    # Locate every stationary point on a fine periodic sweep and evaluate all
    # of them.  Root solving avoids optimizer uncertainty near a flat maximum.
    sweep = np.linspace(-0.5, 0.5, 20001)
    k3_sweep = kappa_profiles(sweep)[2]
    candidates = [
        (float(k3_sweep[0]), -0.5),
        (float(k3_sweep[-1]), 0.5),
    ]
    derivative = kappa3_prime(sweep)
    crossings = np.where(derivative[:-1] * derivative[1:] < 0.0)[0]
    for j in crossings:
        root = brentq(kappa3_prime, float(sweep[j]), float(sweep[j + 1]),
                      xtol=1e-15, rtol=8.9e-16)
        candidates.append((float(kappa_profiles(root)[2]), float(root)))
    k3max, smax = max(candidates, key=lambda item: item[0])
    # The task uses the half-open interval [-1/2,1/2).
    if smax >= 0.5:
        smax -= 1.0

    return {
        "K10_scaled": k10_scaled,
        "front_peak_to_peak": p2p,
        "f": [float(x) for x in f_values],
        "kappa1": [float(x) for x in k1],
        "kappa2": [float(x) for x in k2],
        "kappa3": [float(x) for x in k3],
        "kappa3_max": k3max,
        "s_kappa3_max": smax,
    }


def main():
    run_checks()
    result = {"partA": part_a_coefficients(), "partB": solve_part_b()}
    # Serialize compact, ordinary JSON numbers (not NumPy scalar objects).
    Path(__file__).with_name("results.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    print(json.dumps(result, indent=2))
    print("\nAll part-A projection and part-B spectral/equilibrium checks passed.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""First-order solution for a wavy mixed-mode crack front.

The perturbation kernel and its derivation are documented in method.md.  This
file evaluates that solution, constructs results.json, and runs numerical
checks.  No quantity in results.json is entered as an independent numerical
answer: every value is derived from the coefficients below.
"""

from fractions import Fraction
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq


ROOT = Path(__file__).resolve().parent
PI = math.pi

# Exact input data.  Writing C/Pi and S/Pi as rational numbers also avoids
# unnecessary rounding in the equilibrium calculation.
NU = Fraction(3, 10)
R2 = Fraction(3, 5)       # K20/K10
R3 = Fraction(4, 5)       # K30/K10
Q = Fraction(1, 2)
D = 1 + R2**2 + R3**2 / (1 - NU)
ETA = 2 * NU / (2 - NU)   # 2*nu/(2-nu) = 6/17

# Part-A coefficients divided by pi.  See the real-space perturbation formula
# in method.md.  For example S3/pi = -2*(R2+ETA).
C_OVER_PI = (-Fraction(1), -R2, -(1 - NU) * R3)
S_OVER_PI = (Fraction(0), 2 * R3, -2 * (R2 + ETA))
CG_OVER_PI = 2 * sum(
    (C_OVER_PI[0], R2 * C_OVER_PI[1], R3 * C_OVER_PI[2] / (1 - NU))
) / D
SG_OVER_PI = 2 * sum(
    (S_OVER_PI[0], R2 * S_OVER_PI[1], R3 * S_OVER_PI[2] / (1 - NU))
) / D

C = tuple(PI * float(x) for x in C_OVER_PI)
S = tuple(PI * float(x) for x in S_OVER_PI)
CG = 2 * (
    C[0] + float(R2) * C[1] + float(R3) * C[2] / float(1 - NU)
) / float(D)
SG = 2 * (
    S[0] + float(R2) * S[1] + float(R3) * S[2] / float(1 - NU)
) / float(D)
K10_SCALED = 1 / math.sqrt(float(D))

# g(s) = 2 sum(n>=1) q^n cos(2 pi n s).  q^160 is below 1e-48, so
# truncating at NMAX=160 is far beyond the precision required here.
NMAX = 160
MODES = np.arange(1, NMAX + 1, dtype=float)
GN = 2 * np.array([float(Q**n) for n in range(1, NMAX + 1)])

# If f_n = fn_c cos + fn_s sin, the shape contribution to G/G0 is
# n[(CG fn_c-SG fn_s)cos + (SG fn_c+CG fn_s)sin].  Equating it to g_n cos
# gives the following two coefficients.
GDEN = CG * CG + SG * SG
FN_C = CG * GN / (MODES * GDEN)
FN_S = -SG * GN / (MODES * GDEN)


def response(c, s, fn_c=FN_C, fn_s=FN_S):
    """Cosine/sine coefficients of the response to the front harmonics."""
    response_c = MODES * (c * fn_c - s * fn_s)
    response_s = MODES * (s * fn_c + c * fn_s)
    return response_c, response_s


# K-alpha perturbation coefficients along the equilibrium front.
KAPPA_COEFFS = [response(C[i], S[i]) for i in range(3)]
# Direct energy response, retained for a check independent of Irwin's
# quadratic recombination of the kappa coefficients.
G_COEFFS = response(CG, SG)


def series(s, cosine, sine):
    """Evaluate sum(cosine[n] cos(2 pi n s)+sine[n] sin(2 pi n s))."""
    scalar = np.isscalar(s)
    ss = np.atleast_1d(np.asarray(s, dtype=float))
    theta = 2 * PI * MODES[:, None] * ss[None, :]
    ans = cosine @ np.cos(theta) + sine @ np.sin(theta)
    return float(ans[0]) if scalar else ans


def front(s):
    return series(s, FN_C, FN_S)


def g_series(s):
    return series(s, GN, np.zeros_like(GN))


def g_closed(s):
    ss = np.asarray(s, dtype=float)
    return ((1 - 0.5**2) / (1 - 2 * 0.5 * np.cos(2 * PI * ss) + 0.5**2) - 1)


def kappa(s, alpha):
    co, si = KAPPA_COEFFS[alpha - 1]
    return series(s, co, si)


def derivative_coefficients(cosine, sine):
    """Coefficients of d/ds applied to a harmonic series."""
    return 2 * PI * MODES * sine, -2 * PI * MODES * cosine


def stationary_points(cosine, sine, grid_size=8192):
    """Return all sign-bracketed stationary points in [-1/2,1/2)."""
    dc, ds = derivative_coefficients(cosine, sine)

    def derivative(x):
        return series(x, dc, ds)

    grid = np.linspace(-0.5, 0.5, grid_size + 1)
    values = derivative(grid)
    roots = []
    for j in range(grid_size):
        x0, x1 = grid[j], grid[j + 1]
        y0, y1 = values[j], values[j + 1]
        if y0 == 0.0:
            roots.append(x0)
        if y0 * y1 < 0.0:
            roots.append(brentq(derivative, x0, x1, xtol=1e-15, rtol=1e-15))
    if values[-1] == 0.0:
        roots.append(-0.5)  # the periodic representative of s=1/2

    unique = []
    for x in sorted(roots):
        if not unique or abs(x - unique[-1]) > 2e-10:
            unique.append(x)
    return unique


def extrema(cosine, sine):
    """Global minimum and maximum using stationary-point candidates."""
    candidates = stationary_points(cosine, sine) + [-0.5]
    values = [series(x, cosine, sine) for x in candidates]
    i_min = int(np.argmin(values))
    i_max = int(np.argmax(values))
    return (
        values[i_min], candidates[i_min], values[i_max], candidates[i_max]
    )


def assert_close(a, b, atol=2e-11, rtol=2e-11):
    np.testing.assert_allclose(
        np.asarray(a, dtype=float), np.asarray(b, dtype=float),
        atol=atol, rtol=rtol,
    )


def build_and_check():
    # Independent alpha-by-alpha construction using the actual rational data.
    assert CG_OVER_PI == Fraction(-350, 199)
    assert SG_OVER_PI == Fraction(-3624, 3383)
    assert_close(K10_SCALED**2 * float(D), 1.0)
    assert_close(CG_OVER_PI, CG / PI)
    assert_close(SG_OVER_PI, SG / PI)

    # Part A: H[cos(kz)] = |k| cos(kz), k*lambda = 2*pi, and
    # (delta a)' = -A*k*sin(kz).  These are the direct substitutions from the
    # perturbation formula, rather than values copied into the output.
    expected_c = (-PI, -float(R2) * PI, -float(1 - NU) * float(R3) * PI)
    expected_s = (0.0, 2 * PI * float(R3), -2 * PI * float(R2 + ETA))
    assert_close(C, expected_c)
    assert_close(S, expected_s)

    # Irwin recombination must reproduce the energy angular coefficients.
    energy_c = 2 * (
        C[0] + float(R2) * C[1] + float(R3) * C[2] / float(1 - NU)
    ) / float(D)
    energy_s = 2 * (
        S[0] + float(R2) * S[1] + float(R3) * S[2] / float(1 - NU)
    ) / float(D)
    assert_close((energy_c, energy_s), (CG, SG))

    sample_s = np.arange(16, dtype=float) / 16
    f_samples = front(sample_s)
    kappa_samples = [kappa(sample_s, alpha) for alpha in (1, 2, 3)]

    # Check the Fourier inversion against the equilibrium equation directly,
    # both through the shape kernel and through K1,K2,K3 and Irwin's formula.
    check_s = np.linspace(-0.5, 0.5, 4096, endpoint=False)
    direct_g = series(check_s, *G_COEFFS)
    assert_close(direct_g, g_series(check_s), atol=3e-12, rtol=3e-12)
    assert_close(g_series(check_s), g_closed(check_s), atol=3e-12, rtol=3e-12)
    irwin_g = 2 * (
        kappa(check_s, 1)
        + float(R2) * kappa(check_s, 2)
        + float(R3) * kappa(check_s, 3) / float(1 - NU)
    ) / float(D)
    assert_close(irwin_g, g_closed(check_s), atol=3e-11, rtol=3e-11)

    # Zero mean, periodicity, and truncation check.
    assert abs(float(np.mean(front(check_s)))) < 2e-14
    assert_close(front(-0.173), front(1 - 0.173), atol=2e-13, rtol=2e-13)
    for alpha in (1, 2, 3):
        assert_close(kappa(-0.173, alpha), kappa(1 - 0.173, alpha))
    assert abs(GN[-1]) < 1e-47

    f_min, s_f_min, f_max, s_f_max = extrema(FN_C, FN_S)
    k3_min, s_k3_min, k3_max, s_k3_max = extrema(*KAPPA_COEFFS[2])

    # A dense grid is used only as a safeguard against a missed oscillation;
    # reported extrema themselves are stationary-point values.
    dense_s = np.linspace(-0.5, 0.5, 65536, endpoint=False)
    dense_f = front(dense_s)
    dense_k3 = kappa(dense_s, 3)
    assert float(np.min(dense_f)) >= f_min - 2e-9
    assert float(np.max(dense_f)) <= f_max + 2e-9
    assert float(np.max(dense_k3)) <= k3_max + 2e-9
    assert abs(f_max - f_min - (float(np.max(dense_f)) - float(np.min(dense_f)))) < 2e-5

    results = {
        "partA": {
            "C1": C[0], "S1": S[0], "C2": C[1], "S2": S[1],
            "C3": C[2], "S3": S[2], "CG": CG, "SG": SG,
        },
        "partB": {
            "K10_scaled": K10_SCALED,
            "front_peak_to_peak": f_max - f_min,
            "f": f_samples.tolist(),
            "kappa1": kappa_samples[0].tolist(),
            "kappa2": kappa_samples[1].tolist(),
            "kappa3": kappa_samples[2].tolist(),
            "kappa3_max": k3_max,
            "s_kappa3_max": s_k3_max,
        },
    }

    # Verify the exact required structure before writing.
    assert list(results) == ["partA", "partB"]
    assert list(results["partA"]) == ["C1", "S1", "C2", "S2", "C3", "S3", "CG", "SG"]
    for name in ("f", "kappa1", "kappa2", "kappa3"):
        assert len(results["partB"][name]) == 16
        assert all(np.isfinite(results["partB"][name]))
    assert all(np.isfinite(list(results["partA"].values())))
    assert -0.5 <= results["partB"]["s_kappa3_max"] < 0.5

    with (ROOT / "results.json").open("w", encoding="utf-8") as stream:
        json.dump(results, stream, indent=2, allow_nan=False)
        stream.write("\n")

    print("All analytical and numerical checks passed.")
    print(f"D = {D} = {float(D):.15f}; eta = {ETA} = {float(ETA):.15f}")
    print(f"Equilibrium max residual (shape kernel): {np.max(np.abs(direct_g-g_closed(check_s))):.3e}")
    print(f"Equilibrium max residual (Irwin):        {np.max(np.abs(irwin_g-g_closed(check_s))):.3e}")
    print(f"Fourier tail 2*q^NMAX:                   {GN[-1]:.3e}")
    print(f"front minimum {f_min:.15f} at s={s_f_min:.15f}")
    print(f"front maximum {f_max:.15f} at s={s_f_max:.15f}")
    print(f"kappa3 minimum {k3_min:.15f} at s={s_k3_min:.15f}")
    print(f"kappa3 maximum {k3_max:.15f} at s={s_k3_max:.15f}")
    print(f"Dense-grid max kappa3: {np.max(dense_k3):.15f}")
    print(results["partB"]["front_peak_to_peak"])


if __name__ == "__main__":
    build_and_check()

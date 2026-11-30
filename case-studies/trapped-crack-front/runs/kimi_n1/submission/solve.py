#!/usr/bin/env python3
"""First-order wavy-front calculation for PUBLIC_TASK.md.

No closed-form shape is imposed in Part B: each Fourier coefficient is obtained
from the equilibrium equation G/G0 = Gamma/Gamma0.  The script also performs
independent truncation, Fourier-series, and equilibrium checks.
"""

import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq


ROOT = Path(__file__).resolve().parent
NU = 0.3
R2 = 0.6  # K20/K10
R3 = 0.8  # K30/K10
Q = 0.5   # toughness Fourier parameter
NMAX = 100


def elastic_response_coefficients(nu=NU, r2=R2, r3=R3):
    """Coefficients following from the first-order elastic front solution.

    If Lh(z) = PV integral [h(z')-h(z)]/[pi(z'-z)^2] dz', then
      dK1/K10 = Lh/2,
      dK2 = (2-nu)K20 Lh/2 - c23 K30 h',
      dK3 = K30 Lh/[2(1-nu)] + c32 K20 h'.
    For h=A cos(mz), Lh=-|m|h.
    """
    c23 = 2.0 * (1.0 - nu) / (2.0 - nu)
    c32 = 0.5 * (2.0 - nu)
    C1 = -np.pi
    C2 = -np.pi * (2.0 - nu) * r2
    S2 = 2.0 * np.pi * c23 * r3
    C3 = -np.pi * r3 / (1.0 - nu)
    S3 = -2.0 * np.pi * c32 * r2

    # B = G0*E/[(1-nu^2)K10^2].  Irwin's relation gives
    # G/G0 = (K1^2+K2^2+K3^2/(1-nu))/(K10^2*B).
    B = 1.0 + r2**2 + r3**2 / (1.0 - nu)
    CG = 2.0 * (C1 + r2 * C2 + r3 * C3 / (1.0 - nu)) / B
    SG = 2.0 * (r2 * S2 + r3 * S3 / (1.0 - nu)) / B
    return {
        "C1": C1, "S1": 0.0, "C2": C2, "S2": S2,
        "C3": C3, "S3": S3, "CG": CG, "SG": SG,
        "B": B, "c23": c23, "c32": c32,
    }


EL = elastic_response_coefficients()
ALPHA = -EL["CG"]  # positive restoring coefficient for mode n=1
BETA = EL["SG"]    # signed mixed-mode phase-coupling coefficient


def front_fourier_coefficients(nmax=NMAX):
    """Return F,H in f=sum_n F_n cos(2 pi n s)+H_n sin(2 pi n s).

    For one positive n the equilibrium equations are
      -n(ALPHA F+BETA H) = 2 Q^n,
       n(BETA F-ALPHA H) = 0.
    """
    n = np.arange(1, nmax + 1, dtype=float)
    den = n * (ALPHA**2 + BETA**2)
    F = -2.0 * ALPHA * Q**n / den
    H = -2.0 * BETA * Q**n / den
    return n, F, H


N, F, H = front_fourier_coefficients()


def evaluate(s, nmax=NMAX):
    """Evaluate f, kappa1, kappa2, kappa3, and dG/(epsilon*G0)."""
    if nmax != NMAX:
        n, fn, hn = front_fourier_coefficients(nmax)
    else:
        n, fn, hn = N, F, H
    scalar = np.ndim(s) == 0
    s = np.atleast_1d(np.asarray(s, dtype=float))
    theta = 2.0 * np.pi * s[:, None] * n[None, :]
    co, si = np.cos(theta), np.sin(theta)
    harmonic = fn * co + hn * si
    f = np.sum(harmonic, axis=1)
    derivative = np.sum(2.0 * np.pi * n * (-fn * si + hn * co), axis=1)
    k1 = np.sum(-np.pi * n * harmonic, axis=1)
    k2 = np.sum(-np.pi * n * (2.0 - NU) * R2 * harmonic, axis=1)
    k2 -= EL["c23"] * R3 * derivative
    k3 = np.sum(-np.pi * n * R3 / (1.0 - NU) * harmonic, axis=1)
    k3 += EL["c32"] * R2 * derivative
    dG = np.sum(-ALPHA * n * harmonic
                + BETA * n * (fn * si - hn * co), axis=1)
    values = (f, k1, k2, k3, dG)
    if scalar:
        return tuple(float(v[0]) for v in values)
    return values


def toughness(s):
    s = np.asarray(s, dtype=float)
    return (1.0 - Q**2) / (1.0 - 2.0 * Q * np.cos(2.0 * np.pi * s) + Q**2) - 1.0


def first_derivative(s, field_index):
    """Analytic s-derivative of f (index 0) or kappa3 (index 3)."""
    theta = 2.0 * np.pi * s * N
    co, si = np.cos(theta), np.sin(theta)
    harmonic = F * co + H * si
    derivative_of_harmonic = 2.0 * np.pi * N * (-F * si + H * co)
    if field_index == 0:
        return float(np.sum(derivative_of_harmonic))
    if field_index == 3:
        diagonal = -np.pi * N * R3 / (1.0 - NU)
        return float(np.sum(diagonal * derivative_of_harmonic
                            - EL["c32"] * R2 * (2.0 * np.pi * N)**2 * harmonic))
    raise ValueError("first_derivative is implemented only for f and kappa3")


def refine_extrema(field_index, grid_size=32768):
    """Globally scan a period, then bracket roots of the exact derivative."""
    grid = np.linspace(-0.5, 0.5, grid_size, endpoint=False)
    vals = evaluate(grid)[field_index]
    step = 1.0 / grid_size
    extrema = []
    for maximize in (False, True):
        idx = int(np.argmax(vals) if maximize else np.argmin(vals))
        center = grid[idx]
        # The optimum is internal here; the periodic extension permits a
        # bracket that extends beyond the representative period if required.
        left, right = center - 2.0 * step, center + 2.0 * step
        opt = brentq(lambda x: first_derivative(x, field_index), left, right,
                     xtol=2.0e-15, rtol=1.0e-14)
        location = (float(opt) + 0.5) % 1.0 - 0.5
        value = evaluate(location)[field_index]
        extrema.append((location, value))
    return extrema  # (minimum location/value), (maximum location/value)


def make_results():
    sample_s = np.arange(16, dtype=float) / 16.0
    f, k1, k2, k3, _ = evaluate(sample_s)
    (fmin_s, fmin), (fmax_s, fmax) = refine_extrema(0)
    (_, _), (k3max_s, k3max) = refine_extrema(3)
    return {
        "partA": {
            key: float(EL[key])
            for key in ("C1", "S1", "C2", "S2", "C3", "S3", "CG", "SG")
        },
        "partB": {
            "K10_scaled": float(1.0 / np.sqrt(EL["B"])),
            "front_peak_to_peak": float(fmax - fmin),
            "f": f.tolist(),
            "kappa1": k1.tolist(),
            "kappa2": k2.tolist(),
            "kappa3": k3.tolist(),
            "kappa3_max": float(k3max),
            "s_kappa3_max": float(k3max_s),
        },
    }, {
        "f_min_location": fmin_s,
        "f_min": fmin,
        "f_max_location": fmax_s,
        "f_max": fmax,
    }


def run_checks(results, extra):
    dense_s = np.linspace(-0.5, 0.5, 65536, endpoint=False)
    f_dense, _, _, _, dG_dense = evaluate(dense_s)
    equilibrium_residual = float(np.max(np.abs(dG_dense - toughness(dense_s))))

    # Check the analytical Fourier representation of the Poisson toughness
    # kernel without using the front solution.
    theta = 2.0 * np.pi * dense_s[:, None] * N[None, :]
    poisson_series = np.sum(2.0 * Q**N * np.cos(theta), axis=1)
    toughness_residual = float(np.max(np.abs(poisson_series - toughness(dense_s))))

    # Compare a short independent truncation with the delivered truncation.
    sample_s = np.arange(16, dtype=float) / 16.0
    short = np.array(evaluate(sample_s, nmax=40)[:4])
    long = np.array(evaluate(sample_s, nmax=NMAX)[:4])
    truncation_error = float(np.max(np.abs(short - long)))

    # Test the real-space/Hilbert identity L[cos(mz)] = -|m|cos(mz)
    # numerically on a finite interval.  Integration by parts gives
    # integral_0^M (1-cos u)/u^2 du = Si(M)-(1-cos M)/M.
    # The limiting value pi/2 is derived analytically in method.md.
    from scipy.integrate import quad
    from scipy.special import sici
    M = 1000.0
    integrand = lambda u: 0.5 if u == 0.0 else (1.0 - np.cos(u)) / u**2
    quadrature, _ = quad(integrand, 0.0, M, points=[0.0], limit=300,
                         epsabs=1.0e-11, epsrel=1.0e-11)
    sine_integral, _ = sici(M)
    integrated_by_parts = sine_integral - (1.0 - np.cos(M)) / M
    hilbert_identity_error = float(abs(quadrature - integrated_by_parts))

    # Confirm global extrema are stationary (periodic derivative from series).
    def fprime(s):
        theta = 2.0 * np.pi * s * N
        return float(np.sum(2.0 * np.pi * N * (-F * np.sin(theta) + H * np.cos(theta))))

    def k3prime(s):
        eps = 1.0e-5
        return float((evaluate(s + eps)[3] - evaluate(s - eps)[3]) / (2.0 * eps))

    checks = {
        "max_abs_equilibrium_residual_on_65536_points": equilibrium_residual,
        "max_abs_toughness_fourier_residual": toughness_residual,
        "max_abs_40_vs_100_mode_sample_difference": truncation_error,
        "hilbert_dirichlet_finite_interval_quadrature_error": hilbert_identity_error,
        "f_mean_on_65536_points": float(np.mean(f_dense)),
        "abs_fprime_at_f_min": abs(fprime(extra["f_min_location"])),
        "abs_fprime_at_f_max": abs(fprime(extra["f_max_location"])),
        "abs_k3prime_at_k3_max": abs(k3prime(results["partB"]["s_kappa3_max"])),
        "partB_f_min_location": extra["f_min_location"],
        "partB_f_max_location": extra["f_max_location"],
        "partB_f_min": extra["f_min"],
        "partB_f_max": extra["f_max"],
        "n_modes_delivered": NMAX,
    }
    assert len(results["partA"]) == 8
    for name in ("f", "kappa1", "kappa2", "kappa3"):
        assert len(results["partB"][name]) == 16
    assert equilibrium_residual < 1.0e-11
    assert toughness_residual < 1.0e-11
    assert truncation_error < 1.0e-10
    assert hilbert_identity_error < 1.0e-10
    assert abs(checks["f_mean_on_65536_points"]) < 1.0e-13
    assert checks["abs_fprime_at_f_min"] < 1.0e-8
    assert checks["abs_fprime_at_f_max"] < 1.0e-8
    assert checks["abs_k3prime_at_k3_max"] < 1.0e-7
    return checks


def main():
    results, extra = make_results()
    checks = run_checks(results, extra)
    (ROOT / "results.json").write_text(json.dumps(results, indent=2) + "\n")
    (ROOT / "checks.json").write_text(json.dumps(checks, indent=2) + "\n")
    print(json.dumps(results, indent=2))
    print("\nChecks:")
    print(json.dumps(checks, indent=2))


if __name__ == "__main__":
    main()

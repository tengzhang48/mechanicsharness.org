#!/usr/bin/env python3
"""Numerically verify the 3-D straight-crack weight functions in method.md.

This is a separate spectral calculation, not an evaluation of the final
front perturbation formulas.  A finite crack strip -L<x<0 is represented by
sqrt((x+L)*(-x))*T_n.  Its exact Fourier transforms (Bessel functions) are
collocated against the full-space elastic traction/COD symbol.  An adjoint
solve then gives the right-tip SIF due to a point force pair behind the tip.
A high-wavenumber subtraction makes the collocation matrices well conditioned.
"""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import jv


L = 30.0
N = 64
NP = 32768
PMAX = 400.0
Q = 0.1
NU = 0.3


def chebyshev_fourier(p, X, center, n):
    """Transform of sqrt((X+x-center)*(X-x+center))*T_n."""
    answer = np.zeros_like(p, dtype=complex)
    for m, coefficient in ((n, 0.5), (n + 2, -0.25), (n - 2, -0.25)):
        ma = abs(m)
        answer += coefficient * np.pi * (-1j)**ma * jv(ma, p * X)
    return X**2 * np.exp(-1j * p * center) * answer


def second_kind(n, u):
    if n == -2:
        return -np.ones_like(u)
    if n == -1:
        return np.zeros_like(u)
    if n == 0:
        return np.ones_like(u)
    old = np.ones_like(u)
    new = 2.0 * u
    if n == 1:
        return new
    for _ in range(2, n + 1):
        old, new = new, 2.0 * u * new - old
    return new


def fractional_derivative_action(n, u):
    # |D_x| acting on w*T_n, apart from its smooth common metric factor.
    if n == 0:
        return np.ones_like(u)
    return 0.5 * ((n + 1) * second_kind(n, u)
                  - (n - 1) * second_kind(n - 2, u))


def collocation_operator(nu, q, mode):
    """Build the normalized finite-strip traction/COD matrix."""
    X = L / 2.0
    center = -X
    theta = (np.arange(N) + 0.5) * np.pi / N
    x = center + X * np.cos(theta)
    u = np.cos(theta)
    derivative = np.array([fractional_derivative_action(n, u)
                           for n in range(N)]).T

    p = np.linspace(-PMAX, PMAX, NP)
    dp = p[1] - p[0]
    transforms = np.array([chebyshev_fourier(p, X, center, n)
                           for n in range(N)])
    phase = np.exp(1j * np.outer(x, p))
    rho = np.sqrt(p * p + q * q)

    if mode == "I":
        high = derivative / (2.0 * (1.0 - nu))
        correction = (rho - np.abs(p)) / (1.0 - nu)
        return x, theta, high + dp / (4.0 * np.pi) * (phase @ (correction * transforms).T)

    raw = {
        "xx": rho + nu / (1.0 - nu) * p * p / rho,
        "xz": nu / (1.0 - nu) * p * q / rho,
        "zz": rho + nu / (1.0 - nu) * q * q / rho,
    }
    base = {"xx": np.abs(p) / (1.0 - nu), "xz": 0.0 * p, "zz": np.abs(p)}
    blocks = {}
    for key in ("xx", "xz", "zz"):
        block = dp / (4.0 * np.pi) * (phase @ ((raw[key] - base[key]) * transforms).T)
        if key == "xx":
            block += derivative / (2.0 * (1.0 - nu))
        if key == "zz":
            block += derivative / 2.0
        blocks[key] = block
    return x, theta, np.block([[blocks["xx"], blocks["xz"]],
                               [blocks["xz"], blocks["zz"]]])


def interpolation_delta(theta, r):
    """Collocation weights approximating a point force at x=-r."""
    X = L / 2.0
    target = np.arccos(np.clip((-r + X) / X, -1.0, 1.0))
    weights = np.ones(N) / N
    for n in range(1, N):
        weights += (2.0 / N) * np.cos(n * theta) * np.cos(n * target)
    return weights * N / (np.pi * X * np.sin(target)), target


def mode_i_weight(nu, q, r):
    x, theta, operator = collocation_operator(nu, q, "I")
    adjoint = np.linalg.solve(operator.T, np.ones(N))
    weights, target = interpolation_delta(theta, r)
    scale = np.sqrt(2.0 * np.pi * L) / (4.0 * (1.0 - nu))
    return scale * np.dot(weights, adjoint)


def shear_weights(nu, q, rs):
    x, theta, operator = collocation_operator(nu, q, "shear")
    factor = np.sqrt(2.0 * np.pi * L)
    rhs_x = np.r_[np.ones(N), np.zeros(N)]
    rhs_z = np.r_[np.zeros(N), np.ones(N)]
    adjoint_x = np.linalg.solve(operator.T, rhs_x) * factor / (4.0 * (1.0 - nu))
    adjoint_z = np.linalg.solve(operator.T, rhs_z) * factor / 4.0
    result = []
    for r in rs:
        weights, target = interpolation_delta(theta, r)
        # Rows are output KII,KIII; columns are forces in fixed x,z directions.
        result.append(np.array([
            [np.dot(weights, adjoint_x[:N]), np.dot(weights, adjoint_x[N:])],
            [np.dot(weights, adjoint_z[:N]), np.dot(weights, adjoint_z[N:])],
        ]))
    return np.array(result)


def analytic_shear_weight(r, q, nu):
    """Fourier transform in zeta of the stated closed-form weight matrix."""
    C = np.sqrt(2.0 / np.pi**3)
    d = 2.0 * nu / (2.0 - nu)

    def pieces(zeta):
        rho2 = r * r + zeta * zeta
        base = C * np.sqrt(r) / rho2
        angular = (r * r - zeta * zeta) / rho2
        xx = base * (1.0 + d * angular)
        zz = base * (1.0 - d * angular)
        xz = base * d * 2.0 * r * zeta / rho2
        return xx, zz, xz

    def integrate(component, trig):
        # QAGI's native Fourier weights handle the slowly decaying tail more
        # reliably than explicitly multiplying by sin/cos on (0,infinity).
        weight = "cos" if trig is np.cos else "sin"
        value = quad(lambda zeta: pieces(zeta)[component], 0.0, np.inf,
                     weight=weight, wvar=q, epsabs=2e-11, epsrel=2e-11,
                     limit=200, maxp1=200, limlst=200)[0]
        return 2.0 * value

    xx = integrate(0, np.cos)
    zz = integrate(1, np.cos)
    # The full-line Fourier integral uses exp(-i*q*zeta); xz is odd.
    xz = -1j * integrate(2, np.sin)
    return np.array([[xx, xz], [xz, zz]])


def native_complex_matrix(matrix):
    return [[{"real": float(value.real), "imag": float(value.imag)}
             for value in row] for row in matrix]


def main():
    report = {"finite_strip_length": L, "collocation_order": N,
              "fourier_q": Q, "checks": []}

    # Exact q=0 limiting check: finite-strip central-crack point-force weight.
    q0_r = 1.0
    numerical_q0 = complex(mode_i_weight(NU, 0.0, q0_r))
    exact_q0 = np.sqrt(2.0 / (np.pi * q0_r)) * np.sqrt(1.0 - q0_r / L)
    assert abs(numerical_q0 - exact_q0) < 2e-5
    report["q0_mode_i"] = {"numerical": numerical_q0.real,
                           "closed_form": exact_q0}

    # A separate mode-I finite-q comparison with exp(-q*r)/sqrt(r).
    numerical_i = complex(mode_i_weight(NU, Q, 1.0))
    semi_infinite_i = np.sqrt(2.0 / np.pi) * np.exp(-Q)
    assert abs(numerical_i - semi_infinite_i) < 2e-3
    report["mode_i_finite_q"] = {"numerical": numerical_i.real,
                                  "semi_infinite": semi_infinite_i}

    for nu in (0.0, 0.15, 0.3, 0.45):
        rs = np.array([0.005, 0.01, 0.02, 0.04, 1.0])
        numerical_all = shear_weights(nu, Q, rs)
        numerical = numerical_all[-1]
        analytical = analytic_shear_weight(1.0, Q, nu)
        # Average the two independently solved reciprocal off-diagonal entries.
        off = (numerical[0, 1] + numerical[1, 0]) / 2.0
        numerical[0, 1] = numerical[1, 0] = off
        discrepancy = np.max(np.abs(numerical - analytical))
        assert discrepancy < 7e-4, (nu, numerical, analytical)

        # The short-r linear terms independently extract a2 and a3:
        # h*sqrt(pi*r/2) = I-q*r*diag(a2,a3)+O(r^2).
        normalized = numerical_all[:4] * np.sqrt(np.pi * rs[:4] / 2.0)[:, None, None]
        coeff2 = np.polynomial.polynomial.polyfit(rs[:4], normalized[:, 0, 0].real, 3)
        coeff3 = np.polynomial.polynomial.polyfit(rs[:4], normalized[:, 1, 1].real, 3)
        a2_fit = -coeff2[1] / Q
        a3_fit = -coeff3[1] / Q
        a2 = (2.0 - 3.0 * nu) / (2.0 - nu)
        a3 = (2.0 + nu) / (2.0 - nu)
        assert abs(a2_fit - a2) < 0.003
        assert abs(a3_fit - a3) < 0.003

        report["checks"].append({
            "nu": nu,
            "numerical": native_complex_matrix(numerical),
            "analytical_quadrature": native_complex_matrix(analytical),
            "max_absolute_discrepancy": float(discrepancy),
            "a2_short_distance_fit": float(a2_fit),
            "a2_exact": a2,
            "a3_short_distance_fit": float(a3_fit),
            "a3_exact": a3,
        })

    output = Path(__file__).with_name("weight_check.json")
    output.write_text(json.dumps(report, indent=2) + "\n")
    print(f"q=0 mode I: numerical={numerical_q0.real:.12f}, exact={exact_q0:.12f}")
    print(f"q=0.1 mode I: numerical={numerical_i.real:.12f}, semi-infinite={semi_infinite_i:.12f}")
    for check in report["checks"]:
        print(f"nu={check['nu']:.2f}: matrix max error={check['max_absolute_discrepancy']:.3e}, "
              f"a2 fit/exact={check['a2_short_distance_fit']:.6f}/{check['a2_exact']:.6f}, "
              f"a3 fit/exact={check['a3_short_distance_fit']:.6f}/{check['a3_exact']:.6f}")
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()

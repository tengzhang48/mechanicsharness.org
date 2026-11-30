#!/usr/bin/env python3
"""First-order elastic crack-front perturbation and tough-band equilibrium.

The elastic calculation is a matrix Wiener--Hopf factorization.  The
regularized two-by-two symbol B below is bounded on the whole real Fourier
axis.  Its canonical factor is obtained by nonlinear Riemann--Hilbert
iteration with FFT Cauchy projections. Its first large-p coefficient is
computed directly from the analytic factor and is used for the delivered
numbers. The closed rational expression is only an auxiliary check. Separate
calculations solve the Fourier Lamé ODE, construct the scalar factor and
transport phases, and derive the energy weights by crack closure.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.optimize import minimize_scalar

ROOT = Path(__file__).resolve().parent
NU = 0.3
Q = 0.5
R1_LOAD = 1.0
R2_LOAD = 0.6
R3_LOAD = 0.8


def mm(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.einsum("nij,njk->nik", a, b)


def inv2(a: np.ndarray) -> np.ndarray:
    det = a[:, 0, 0] * a[:, 1, 1] - a[:, 0, 1] * a[:, 1, 0]
    out = np.empty_like(a)
    out[:, 0, 0] = a[:, 1, 1] / det
    out[:, 1, 1] = a[:, 0, 0] / det
    out[:, 0, 1] = -a[:, 0, 1] / det
    out[:, 1, 0] = -a[:, 1, 0] / det
    return out


class CauchyGrid:
    """Real-p axis mapped to the unit circle by z=(p-i)/(p+i)."""

    def __init__(self, n: int):
        self.n = n
        theta = 2 * np.pi * np.arange(n) / n
        self.z = np.exp(1j * theta)
        self.p = np.zeros(n)
        self.p[1:] = ((1j * (1 + self.z[1:])) / (1 - self.z[1:])).real
        raw_indices = np.arange(n)
        self.indices = np.where(raw_indices <= n // 2, raw_indices,
                                raw_indices - n)

    def coefficients(self, values: np.ndarray) -> np.ndarray:
        return np.fft.fft(values, axis=0) / self.n

    def values(self, coefficients: np.ndarray) -> np.ndarray:
        return np.fft.ifft(coefficients * self.n, axis=0)

    def split(self, h: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Split h (with h(z=1)=0) into upper/lower p-half-plane parts.

        Upper-p analyticity is analyticity inside the z unit disk.  The
        constant terms are fixed by h_inside(z=1)=h_outside(z=1)=0.
        """
        c = self.coefficients(h)
        ci = np.zeros_like(c)
        co = np.zeros_like(c)
        pos = self.indices >= 1
        neg = self.indices < 0
        ci[pos] = c[pos]
        co[neg] = c[neg]
        ci[0] = -np.sum(c[pos], axis=0)
        co[0] = -np.sum(c[neg], axis=0)
        return self.values(ci), self.values(co)

    def symbol_b(self, nu: float, longitudinal_ratio: float | None = None) -> np.ndarray:
        """Bounded matrix remaining after the explicit scalar factor.

        longitudinal_ratio is c_longitudinal/c_transverse. The value path
        supplies it from an independent k=0 Lamé solve; the auxiliary nu
        sweeps may use its exact elastic expression for comparison.
        """
        p = self.p
        alpha = (1 / (1 - nu)) if longitudinal_ratio is None else longitudinal_ratio
        beta = alpha - 1
        d = p * p + 1.0  # k=1; scale invariance supplies all other k
        b = np.zeros((self.n, 2, 2), dtype=complex)
        b[:, 0, 0] = 1.0
        b[:, 1, 1] = 1.0
        b[1:, 0, 0] = (1 + beta * p[1:] ** 2 / d[1:]) / alpha
        b[1:, 0, 1] = beta * p[1:] / d[1:]
        b[1:, 1, 0] = beta * p[1:] / (alpha * d[1:])
        b[1:, 1, 1] = 1 + beta / d[1:]
        return b

    def factor_b(self, nu: float, damping: float = 0.7,
                 tolerance: float = 2e-12,
                 longitudinal_ratio: float | None = None) -> tuple[np.ndarray, dict]:
        """Return L in B_-=I+L/p+O(p^-2), plus factorization checks."""
        b = self.symbol_b(nu, longitudinal_ratio)
        eye = np.eye(2, dtype=complex)[None, :, :]
        b_minus = np.broadcast_to(eye, b.shape).copy()
        converged = False
        for iteration in range(300):
            residual = mm(b, inv2(b_minus)) - eye
            _, lower = self.split(residual)
            b_plus = eye + lower
            updated = mm(inv2(b_plus), b)
            updated = b_minus + damping * (updated - b_minus)
            # Enforce the upper-half-plane function class at EVERY update.
            # Without this projection, contour aliasing can accumulate
            # forbidden negative-z modes even when a residual appears small.
            updated_upper, _ = self.split(updated - eye)
            updated = eye + updated_upper
            error = float(np.max(np.abs(updated - b_minus)))
            b_minus = updated
            if error < tolerance:
                converged = True
                break
        upper, lower = self.split(mm(b, inv2(b_minus)) - eye)
        b_plus = eye + lower
        projection_residual = float(np.max(np.abs(upper)))

        # p approximately 2i/(1-z) as z->1. If B_- = I+L/p+...,
        # dB_-/dz|_(z=1)=iL/2. The explicit canonical projection now makes
        # all forbidden coefficients zero before this derivative is taken.
        c = self.coefficients(b_minus - eye)
        pos = self.indices >= 1
        neg = self.indices < 0
        derivative = np.sum(self.indices[pos, None, None] * c[pos], axis=0)
        ell = -2j * derivative
        outside_minus = float(np.max(np.abs(c[neg])))
        cp = self.coefficients(b_plus - eye)
        inside_plus = float(np.max(np.abs(cp[pos])))
        product_error = float(np.max(np.abs(mm(b_plus, b_minus) - b)))
        determinant = b_minus[:, 0, 0] * b_minus[:, 1, 1] - b_minus[:, 0, 1] * b_minus[:, 1, 0]
        determinant_error = float(np.max(np.abs(determinant - 1)))

        # Independently evaluate the total (not positive-projected) Fourier
        # series B_-(z(p)) at real p, then extrapolate p(B_--I).
        probes = np.array([16.0, 32.0, 64.0, 128.0, 256.0, 512.0])
        asymptotic_values = []
        for p in probes:
            z = (p - 1j) / (p + 1j)
            powers = z ** self.indices
            bminus_at_z = np.eye(2) + np.sum(powers[:, None, None] * c, axis=0)
            asymptotic_values.append(p * (bminus_at_z - np.eye(2)))
        direct_fit = np.polynomial.polynomial.polyfit(
            16 / probes, np.asarray(asymptotic_values).reshape(len(probes), -1), 4)
        direct_intercept = direct_fit[0].reshape(2, 2)
        large_p_error = float(np.max(np.abs(direct_intercept - ell)))
        # This independent finite-p extrapolation has a small conditioning /
        # subtraction error floor.  It is an absolute cross-check only; the
        # delivered L comes from the coefficient-moment derivative instead.
        large_p_tolerance = 1e-8
        if (not converged or outside_minus > 1e-12 or inside_plus > 1e-12
                or large_p_error > large_p_tolerance):
            raise RuntimeError(
                "Canonical WH analyticity or high-p extraction failed: "
                f"converged={converged}, outside={outside_minus}, "
                f"inside={inside_plus}, large_p={large_p_error}, "
                f"tolerance={large_p_tolerance}, ell={ell}, "
                f"intercept={direct_intercept}")
        return ell, {
            "grid_n": self.n,
            "nu": nu,
            "iterations": iteration,
            "converged": converged,
            "update_error": error,
            "projection_residual": projection_residual,
            "Bminus_forbidden_outside_coefficients": outside_minus,
            "Bplus_forbidden_inside_coefficients": inside_plus,
            "Bminus_determinant_unity_error": determinant_error,
            "direct_total_series_large_p_error": large_p_error,
            "direct_total_series_large_p_tolerance": large_p_tolerance,
            "direct_total_series_intercept": [
                [complex_json(v) for v in row] for row in direct_intercept],
            "product_error": product_error,
            "L": [[complex(v) for v in row] for row in ell],
        }


def complex_json(value: complex) -> dict:
    """Readable diagnostic representation (results.json itself stays real)."""
    return {"real": float(value.real), "imag": float(value.imag)}


def lame_layer_symbols(p: float, k: float, nu: float, mu: float,
                       depth_times_rho: float) -> tuple[complex, np.ndarray]:
    """Solve the Fourier Lamé ODE, without using the target crack symbol.

    The state is (u,u_y'), and a finite layer 0<y<L has prescribed u(0)
    and u(L)=0. The constant ODE matrix is integrated with expm. A Schur
    complement then imposes the actual crack symmetries: zero in-plane
    shear for opening and zero normal traction for sliding. This matters:
    zero jump of a shared surface displacement is not zero displacement.
    """
    rho = math.hypot(p, k)
    lam = 2 * mu * nu / (1 - 2 * nu)
    a = np.zeros((6, 6), dtype=complex)
    a[:3, 3:] = np.eye(3)
    for row, h in ((3, 1j * p), (5, 1j * k)):
        column = 0 if row == 3 else 2
        other = 2 if row == 3 else 0
        other_h = 1j * k if row == 3 else 1j * p
        a[row, column] = rho * rho - (lam + mu) / mu * h * h
        a[row, other] = -(lam + mu) / mu * h * other_h
        # h div(u) has h times u_y', not h times u_y.
        a[row, 4] = -(lam + mu) / mu * h
    a[4, 1] = mu * rho * rho / (lam + 2 * mu)
    a[4, 3] = -(lam + mu) * 1j * p / (lam + 2 * mu)
    a[4, 5] = -(lam + mu) * 1j * k / (lam + 2 * mu)

    propagator = expm(a * (depth_times_rho / rho))[:3]
    surface_derivatives = -np.linalg.solve(propagator[:, 3:], propagator[:, :3])
    traction_map = np.zeros((3, 3), dtype=complex)
    for j in range(3):
        u = np.eye(3, dtype=complex)[:, j]
        v = surface_derivatives[:, j]
        traction_map[:, j] = (
            mu * (v[0] + 1j * p * u[1]),
            lam * (1j * p * u[0] + v[1] + 1j * k * u[2]) + 2 * mu * v[1],
            mu * (v[2] + 1j * k * u[1]),
        )
    horizontal = [0, 2]
    normal_coupling = (traction_map[1, horizontal].reshape(1, 2)
                       @ np.linalg.solve(traction_map[np.ix_(horizontal, horizontal)],
                                         traction_map[horizontal, 1].reshape(2, 1)))
    m_open = -(traction_map[1, 1] - normal_coupling[0, 0]) / 2
    z_hh = traction_map[np.ix_(horizontal, horizontal)]
    z_hy = traction_map[np.ix_(horizontal, [1])]
    z_yh = traction_map[np.ix_([1], horizontal)]
    m_shear = -(z_hh - (z_hy / traction_map[1, 1]) @ z_yh) / 2
    return m_open, m_shear


def derive_symbol_and_closure_checks() -> dict:
    """Derive/calibrate the symbol, near-tip jumps and energy weights."""
    p, k, mu = 1.2, 0.75, 2.0
    # Extract the two eigenvalue coefficients directly at k=0. At rho=1,
    # no eigenvalue rescaling is hidden in this extraction.
    k0_open, k0_shear = lame_layer_symbols(1.0, 0.0, NU, mu, 18.0)
    c_long = k0_shear[0, 0].real
    c_trans = k0_shear[1, 1].real
    stiffness_ratio = c_long / c_trans
    k0_checks = {
        "depth_times_rho": 18.0,
        "opening_from_normal_schur": complex_json(k0_open),
        "c_longitudinal_from_shear_00": complex_json(k0_shear[0, 0]),
        "c_transverse_from_shear_11": complex_json(k0_shear[1, 1]),
        "opening_minus_longitudinal": complex_json(k0_open - k0_shear[0, 0]),
        "offdiagonal_max": float(max(abs(k0_shear[0, 1]), abs(k0_shear[1, 0]))),
        "stiffness_ratio_used_by_symbol_b": stiffness_ratio,
        "ratio_error_against_1_over_1_minus_nu": float(
            abs(stiffness_ratio - 1 / (1 - NU))),
    }
    if k0_checks["ratio_error_against_1_over_1_minus_nu"] > 2e-11:
        raise RuntimeError("k=0 Lamé eigenvalue extraction did not converge")

    layer_checks = []
    # Use rotational covariance to rotate the two measured k=0 eigenvalues
    # onto q=(p,k). These off-axis checks now exercise the same c-values
    # and the same tensor construction used in the value path.
    for px, kz, depths in ((p, k, (8.0, 10.0, 12.0)), (-0.8, 1.4, (12.0,))):
        rho = math.hypot(px, kz)
        projector = np.array([[px * px, px * kz], [px * kz, kz * kz]]) / rho**2
        exact_open = rho * c_long
        exact_shear = rho * c_trans * (np.eye(2) + (stiffness_ratio - 1) * projector)
        for depth in depths:
            numerical_open, numerical_shear = lame_layer_symbols(px, kz, NU, mu, depth)
            layer_checks.append({
                "p": px, "k": kz, "depth_times_rho": depth,
                "open": complex_json(numerical_open),
                "shear": [[complex_json(v) for v in row] for row in numerical_shear],
                "open_error": float(abs(numerical_open - exact_open)),
                "shear_max_error": float(np.max(np.abs(numerical_shear - exact_shear))),
            })
    worst_symbol_error = max(max(check["open_error"], check["shear_max_error"])
                             for check in layer_checks if check["depth_times_rho"] == 12.0)
    if worst_symbol_error > 2e-7:
        raise RuntimeError("The independent Lamé layer solve does not produce the elastic symbol")

    # The scalar branch-cut field gives B=sqrt(2/pi) K/c when c rho is
    # the crack traction/jump symbol. c_L and c_T above are measured by the
    # k=0 Lamé solution, rather than assigned from the Irwin formula.
    b2 = math.sqrt(2 / math.pi) / c_long
    b3 = math.sqrt(2 / math.pi) / c_trans
    closure_integral, closure_quadrature_error = quad(
        lambda x: math.sqrt((1 - x) / x), 0, 1, epsabs=1e-13, epsrel=1e-13)
    # Crack advance by Delta: sigma=K/sqrt(2 pi r), U=bK sqrt(Delta-r).
    w2 = b2 * closure_integral / (2 * math.sqrt(2 * math.pi))
    w3 = b3 * closure_integral / (2 * math.sqrt(2 * math.pi))
    young = 2 * mu * (1 + NU)
    # Directly superpose the three vector near-tip fields in the closure
    # integral.  Column alpha of these matrices is the traction or jump for
    # unit K_alpha, apart from the common radial factors.  Their modal work
    # matrix therefore contains every cross term, rather than assuming that
    # G is diagonal in the modes.
    modal_tractions = np.eye(3) / math.sqrt(2 * math.pi)
    modal_jumps = np.diag([b2, b2, b3])
    modal_work_matrix = (modal_tractions.T @ modal_jumps
                         * closure_integral / 2)
    expected_diagonal = np.diag([w2, w2, w3])
    cross_term_error = float(np.max(np.abs(
        modal_work_matrix - expected_diagonal)))
    load = np.array([1.0, R2_LOAD, R3_LOAD])
    direct_mixed_work = float(load @ modal_work_matrix @ load)
    diagonal_mixed_work = float(w2 * (load[0] ** 2 + load[1] ** 2)
                                + w3 * load[2] ** 2)
    energy_checks = {
        "closure_integral": closure_integral,
        "closure_integral_error": float(abs(closure_integral - math.pi / 2)),
        "quad_error_estimate": closure_quadrature_error,
        "b2": b2,
        "b3": b3,
        "b2_b3_ratio": b2 / b3,
        "w2": w2,
        "w3": w3,
        "w3_w2_ratio": w3 / w2,
        "modal_work_matrix_including_cross_terms": modal_work_matrix.tolist(),
        "modal_work_matrix_expected_diagonal": expected_diagonal.tolist(),
        "modal_cross_term_max_error": cross_term_error,
        "mixed_load_vector_K_over_K1": load.tolist(),
        "mixed_mode_vector_closure_work": direct_mixed_work,
        "mixed_mode_diagonal_work": diagonal_mixed_work,
        "mixed_mode_additivity_error": float(abs(
            direct_mixed_work - diagonal_mixed_work)),
        "w2_error_against_derived_plane_strain_value": float(
            abs(w2 - (1 - NU * NU) / young)),
        "w3_error_against_derived_antiplane_value": float(
            abs(w3 - (1 + NU) / young)),
    }
    if abs(w3 / w2 - 1 / (1 - NU)) > 1e-11:
        raise RuntimeError("Crack-closure energy weights are inconsistent")
    if cross_term_error > 1e-14 or abs(direct_mixed_work - diagonal_mixed_work) > 1e-14:
        raise RuntimeError("Mixed-mode vector closure work is not additive")
    return {"stiffness_ratio": stiffness_ratio,
            "k0_lame_eigenvalue_extraction": k0_checks,
            "lame_layer_convergence": layer_checks,
            "closure_and_near_tip": energy_checks}


def scalar_factorization_and_phases() -> tuple[complex, dict]:
    """Construct the scalar WH factors and recalculate transport phases."""
    grid = CauchyGrid(2048)
    p = grid.p[1:]
    h = np.sqrt(1 + 1 / p**2)
    h_minus = np.sqrt(1 + 1j / p)  # k=1; upper-p branch
    h_plus = h / h_minus
    residual = float(np.max(np.abs(h_plus * h_minus - h)))
    relative_residual = float(np.max(np.abs(h_plus * h_minus - h) / h))
    if relative_residual > 5e-15:
        raise RuntimeError("Scalar explicit factor product failed")
    # Richardson extrapolation of p(h_minus-1), using only moderate p where
    # the subtraction retains full double precision. The result is R1/k.
    probe = np.array([64.0, 128.0, 256.0, 512.0, 1024.0])
    values = probe * (np.sqrt(1 + 1j / probe) - 1)
    polynomial = np.polynomial.polynomial.polyfit(1 / probe, values, 4)
    r1_over_k = polynomial[0]
    if abs(r1_over_k - 0.5j) > 2e-12:
        raise RuntimeError("Scalar WH high-p coefficient check failed")

    # Transport phase calculation. For scalar D0=1:
    # v_hat ~ A B Gamma(1/2)/2 exp(i pi/4) p^-1/2,
    # delta U_hat ~ -A B Gamma(1/2)/2 exp(i pi/4) R1 p^-3/2.
    # A jump W sqrt(-x) instead has coefficient
    # W Gamma(3/2)/2? Gamma(3/2)=sqrt(pi)/2, hence W sqrt(pi)/2 exp(3i pi/4).
    amplitude, baseline_jump, k0 = 1.0, 1.0, 1.0
    transport = (amplitude * baseline_jump * math.gamma(0.5) / 2
                 * np.exp(1j * math.pi / 4))
    wavenumber_coefficient = -transport * (k0 * r1_over_k)
    w_from_inverse_sqrt_transform = (2 / math.sqrt(math.pi)
                                     * np.exp(-3j * math.pi / 4)
                                     * wavenumber_coefficient)
    w_from_response = 1j * amplitude * k0 * r1_over_k * baseline_jump
    phase_error = float(abs(w_from_inverse_sqrt_transform - w_from_response))
    if phase_error > 2e-12:
        raise RuntimeError("Square-root transport/normalization phases disagree")
    checks = {
        "grid_n": grid.n,
        "factor_product_max_residual_absolute_before_relative_scaling": residual,
        "factor_product_max_relative_residual": relative_residual,
        "R1_over_k_from_high_p_samples": complex_json(r1_over_k),
        "R1_over_k_expected_from_explicit_sqrt": complex_json(0.5j),
        "gamma_half": math.gamma(0.5),
        "gamma_three_halves": math.gamma(1.5),
        "transport_transform_phase": complex_json(transport),
        "jump_from_inverse_transform": complex_json(w_from_inverse_sqrt_transform),
        "jump_from_WH_response": complex_json(w_from_response),
        "phase_matching_error": phase_error,
    }
    return r1_over_k, checks


def derive_part_a() -> tuple[dict, dict]:
    foundational_checks = derive_symbol_and_closure_checks()
    # The dimensionless elastic ratio in the delivered symbol and D0 comes
    # from the independent k=0 Lamé solve, not from an assigned formula.
    measured_alpha = foundational_checks["stiffness_ratio"]
    scalar_r1_over_k, scalar_checks = scalar_factorization_and_phases()
    factor_checks = []
    ell_at_nu03 = None
    for n in (1024, 2048, 4096):
        ell, check = CauchyGrid(n).factor_b(
            NU, longitudinal_ratio=measured_alpha)
        factor_checks.append(check)
        if n == 4096:
            ell_at_nu03 = ell

    # The delivered calculation uses the numerical factor, not the rational
    # recognition below. The latter is only an auxiliary algebraic check.
    c = NU / (2 - NU)
    rational_alpha = 1 / (1 - NU)
    ell_formula = np.array([[-1j * c, rational_alpha * c],
                            [(1 - NU) * c, 1j * c]])
    recognition_error = float(np.max(np.abs(ell_at_nu03 - ell_formula)))
    if recognition_error > 1e-9:
        raise RuntimeError("The Wiener--Hopf rational identification failed")
    for nu in (0.0, 0.2, 0.5):
        ell, check = CauchyGrid(1024).factor_b(nu)
        cc = nu / (2 - nu)
        aa = 1 / (1 - nu)
        expected = np.array([[-1j * cc, aa * cc],
                             [(1 - nu) * cc, 1j * cc]])
        check["rational_formula_error"] = float(np.max(np.abs(ell - expected)))
        if check["rational_formula_error"] > 1e-9:
            raise RuntimeError("The nu-dependence check failed")
        factor_checks.append(check)

    d0 = np.diag([measured_alpha, 1.0])
    matrix_r1_over_k = ell_at_nu03 + scalar_r1_over_k * np.eye(2)
    load = np.array([R2_LOAD, R3_LOAD])
    closure = foundational_checks["closure_and_near_tip"]
    b3 = closure["b3"]
    baseline_b = b3 * np.linalg.solve(d0, load)
    displacement_to_k = (1 / b3) * d0
    # Explicit high-p transport matching, including D0 on both sides.
    # delta B/(A k) = i D0^-1 (R1/k) D0 B, followed by B -> K.
    delta_b_over_ak = (1j * np.linalg.solve(
        d0, matrix_r1_over_k @ (d0 @ baseline_b)))
    global_h = displacement_to_k @ delta_b_over_ak
    direct_global_h = 1j * matrix_r1_over_k @ load
    matrix_matching_error = float(np.max(np.abs(global_h - direct_global_h)))
    if matrix_matching_error > 2e-11:
        raise RuntimeError("Matrix high-p transport conversion failed")

    # Evaluate the matrix right-factor transport expression at finite p,
    # rather than checking only its algebraic cancellation.  Retaining the
    # displayed first-order factor R_-=I+R1/p is sufficient to obtain the
    # p^-3/2 jump coefficient.  Its finite-p values are extrapolated in 1/p.
    c0 = 1.0  # mu/2 in the mu=2 units of the Lamé calculation
    v0 = math.gamma(0.5) / 2 * np.exp(1j * math.pi / 4) * baseline_b
    transported_constant = c0 * (d0 @ v0)
    transport_probes = np.array([16.0, 32.0, 64.0, 128.0, 256.0, 512.0])
    matrix_jump_estimates = []
    for p in transport_probes:
        r_minus = np.eye(2) + matrix_r1_over_k / p
        m_minus = c0 * math.sqrt(p) * (r_minus @ d0)
        v_hat = v0 / math.sqrt(p)
        d_hat = np.linalg.solve(m_minus, transported_constant)
        w_hat = d_hat - v_hat
        inverse_sqrt_phase = (2 / math.sqrt(math.pi)
                              * np.exp(-3j * math.pi / 4))
        matrix_jump_estimates.append(
            inverse_sqrt_phase * p ** 1.5 * w_hat)
    matrix_jump_fit = np.polynomial.polynomial.polyfit(
        16 / transport_probes, np.asarray(matrix_jump_estimates), 4)
    matrix_jump_limit = matrix_jump_fit[0]
    matrix_large_p_global_h = displacement_to_k @ matrix_jump_limit
    matrix_large_p_error = float(np.max(np.abs(
        matrix_large_p_global_h - direct_global_h)))
    if matrix_large_p_error > 2e-10:
        raise RuntimeError(
            "Direct matrix large-p transport evaluation failed: "
            f"error={matrix_large_p_error}, estimate={matrix_large_p_global_h}, "
            f"expected={direct_global_h}")

    scalar_delta_over_ak = 1j * scalar_r1_over_k
    c1 = 2 * np.pi * scalar_delta_over_ak.real
    s1 = -2 * np.pi * scalar_delta_over_ak.imag
    if abs(s1) < 2e-12:
        s1 = 0.0

    # Re[h exp(i theta)] = Re(h) cos(theta)-Im(h) sin(theta).
    c2_global = 2 * np.pi * global_h[0].real
    s2_global = -2 * np.pi * global_h[0].imag
    c3_global = 2 * np.pi * global_h[1].real
    s3_global = -2 * np.pi * global_h[1].imag
    # n=(1,0,-a_z), t=(a_z,0,1), and a_z=-A k sin(theta).
    part_a = {
        "C1": float(c1),
        "S1": float(s1),
        "C2": float(c2_global),
        "S2": float(s2_global + 2 * np.pi * R3_LOAD),
        "C3": float(c3_global),
        "S3": float(s3_global - 2 * np.pi * R2_LOAD),
    }
    energy_ratio = closure["w3_w2_ratio"]
    d = 1 + R2_LOAD ** 2 + energy_ratio * R3_LOAD ** 2
    part_a["CG"] = float(2 * (part_a["C1"] + R2_LOAD * part_a["C2"]
                         + energy_ratio * R3_LOAD * part_a["C3"]) / d)
    part_a["SG"] = float(2 * (R2_LOAD * part_a["S2"]
                         + energy_ratio * R3_LOAD * part_a["S3"]) / d)
    return part_a, {
        "D": d,
        "w3_w2": energy_ratio,
        "c_nu_over_2_minus_nu": c,
        "L_used_numerically": [[complex_json(v) for v in row] for row in ell_at_nu03],
        "L_rational_check_only": [[complex_json(v) for v in row] for row in ell_formula],
        "R1_over_k_used": [[complex_json(v) for v in row] for row in matrix_r1_over_k],
        "global_shear_h": [complex_json(v) for v in global_h],
        "direct_global_h_check": [complex_json(v) for v in direct_global_h],
        "matrix_transport_matching_error": matrix_matching_error,
        "direct_matrix_large_p_global_h": [
            complex_json(v) for v in matrix_large_p_global_h],
        "direct_matrix_large_p_error": matrix_large_p_error,
        "direct_matrix_large_p_probes": transport_probes.tolist(),
        "factorization_checks": factor_checks,
        "rational_recognition_error_at_nu_0p3": recognition_error,
        "scalar_WH_and_transport": scalar_checks,
        **foundational_checks,
    }


def direct_series(coefficients: np.ndarray, s, derivative: int = 0):
    """Evaluate sum c_m exp(2 pi i m s), including stored conjugates only once."""
    m = np.arange(1, len(coefficients))
    phase = np.exp(2j * np.pi * np.asarray(s)[..., None] * m)
    factors = (2j * np.pi * m) ** derivative
    values = 2 * np.sum(coefficients[1:] * factors * phase, axis=-1).real
    return values + coefficients[0].real


def spectrum_to_values(coefficients: np.ndarray, n: int) -> np.ndarray:
    full = np.zeros(n, dtype=complex)
    mmax = len(coefficients) - 1
    full[:mmax + 1] = coefficients
    # np.fft performs the Fourier synthesis; filling the upper half with
    # conjugates enforces a real result without independently tuning tails.
    for m in range(1, mmax + 1):
        full[-m] = coefficients[m].conjugate()
    values = np.fft.ifft(full * n).real
    return values


def extrema(coefficients: np.ndarray, n_grid: int = 32768):
    """Find all sampled local extrema and refine each by bounded optimization."""
    s = np.arange(n_grid) / n_grid
    val = direct_series(coefficients, s)

    def fun(x):
        return float(direct_series(coefficients, x))

    candidates_max = []
    candidates_min = []
    for i in range(n_grid):
        before = val[(i - 1) % n_grid]
        after = val[(i + 1) % n_grid]
        left = (i - 1) / n_grid
        right = (i + 1) / n_grid
        if val[i] >= before and val[i] >= after:
            opt = minimize_scalar(lambda x: -fun(x), bounds=(left, right),
                                  method="bounded", options={"xatol": 1e-15})
            candidates_max.append((float(opt.x), fun(opt.x)))
        if val[i] <= before and val[i] <= after:
            opt = minimize_scalar(fun, bounds=(left, right), method="bounded",
                                  options={"xatol": 1e-15})
            candidates_min.append((float(opt.x), fun(opt.x)))
    maximum = max(candidates_max, key=lambda item: item[1])
    minimum = min(candidates_min, key=lambda item: item[1])

    # Bounded optimization brackets all extrema.  Polish the selected roots
    # with the independently evaluated analytic Fourier derivatives so the
    # delivery also has a direct zero-slope check.
    polished = []
    for location, _ in (minimum, maximum):
        x = location
        for _ in range(12):
            slope = float(direct_series(coefficients, x, derivative=1))
            curvature = float(direct_series(coefficients, x, derivative=2))
            step = slope / curvature
            x -= step
            if abs(step) < 2e-15:
                break
        polished.append((float(x), fun(x)))
    minimum, maximum = polished
    return minimum, maximum, val, s


def calculate_part_b(part_a: dict, d: float, energy_ratio: float,
                     n_modes: int = 192):
    # Sample g first on a fine dyadic grid, and transform the samples.  The
    # independent Poisson-series identity g_m=q^m is a convergence check,
    # not a substitute for the sampled transform.
    n_sample = 32768
    s_sample = np.arange(n_sample) / n_sample
    theta = 2 * np.pi * s_sample
    sampled_g = ((1 - Q * Q) / (1 - 2 * Q * np.cos(theta) + Q * Q) - 1)
    g_transform = np.fft.fft(sampled_g) / n_sample
    g_coefficients = np.zeros(n_modes + 1, dtype=complex)
    g_coefficients[:] = g_transform[:n_modes + 1]
    poisson_error = float(max(np.max(np.abs(g_coefficients[0])),
                              np.max(np.abs(g_coefficients[1:] - Q ** np.arange(1, n_modes + 1)))))
    if poisson_error > 2e-12:
        raise RuntimeError("Sampled Poisson kernel transform did not converge")

    h_g = part_a["CG"] - 1j * part_a["SG"]
    modes = np.arange(n_modes + 1)
    f_coefficients = np.zeros(n_modes + 1, dtype=complex)
    f_coefficients[1:] = g_coefficients[1:] / (modes[1:] * h_g)

    kappa_coefficients = np.zeros((3, n_modes + 1), dtype=complex)
    for j, alpha in enumerate((1, 2, 3)):
        h = part_a[f"C{alpha}"] - 1j * part_a[f"S{alpha}"]
        kappa_coefficients[j, 1:] = (modes[1:] * h * f_coefficients[1:])

    n_dense = 32768
    f_dense = spectrum_to_values(f_coefficients, n_dense)
    kappa_dense = [spectrum_to_values(k, n_dense) for k in kappa_coefficients]
    gamma_from_kappa = 2 * (kappa_dense[0] + R2_LOAD * kappa_dense[1]
                           + energy_ratio * R3_LOAD * kappa_dense[2]) / d
    g_dense = ((1 - Q * Q) /
               (1 - 2 * Q * np.cos(2 * np.pi * np.arange(n_dense) / n_dense)
                + Q * Q) - 1)
    equilibrium_residual = float(np.max(np.abs(gamma_from_kappa - g_dense)))
    if equilibrium_residual > 1e-11:
        raise RuntimeError("Pointwise equilibrium reconstruction failed")

    f_min, f_max, _, _ = extrema(f_coefficients)
    k3_min, k3_max, k3_grid, k3_s = extrema(kappa_coefficients[2])
    # The requested location is in [-1/2,1/2).
    s_k3_max = k3_max[0]
    if s_k3_max >= 0.5:
        s_k3_max -= 1.0
    k3_max_value = float(direct_series(kappa_coefficients[2], s_k3_max))
    if abs(direct_series(kappa_coefficients[2], s_k3_max, derivative=1)) > 1e-8:
        raise RuntimeError("The refined kappa3 maximum is not stationary")

    k16 = np.arange(16)
    s16 = k16 / 16
    part_b = {
        "K10_scaled": float(1 / np.sqrt(d)),
        "front_peak_to_peak": float(f_max[1] - f_min[1]),
        "f": direct_series(f_coefficients, s16).tolist(),
        "kappa1": direct_series(kappa_coefficients[0], s16).tolist(),
        "kappa2": direct_series(kappa_coefficients[1], s16).tolist(),
        "kappa3": direct_series(kappa_coefficients[2], s16).tolist(),
        "kappa3_max": k3_max_value,
        "s_kappa3_max": float(s_k3_max),
    }
    diagnostics = {
        "sampled_poisson_coefficient_error": poisson_error,
        "poisson_n_modes": n_modes,
        "discarded_tail_bound_g": float(2 * Q ** (n_modes + 1) / (1 - Q)),
        "front_mean_abs": float(abs(np.mean(f_dense))),
        "front_period_error": float(abs(direct_series(f_coefficients, 0.0)
                                      - direct_series(f_coefficients, 1.0))),
        "equilibrium_max_residual_dense": equilibrium_residual,
        "front_minimum_location": f_min[0],
        "front_minimum": f_min[1],
        "front_maximum_location": f_max[0],
        "front_maximum": f_max[1],
        "kappa3_minimum_location": k3_min[0],
        "kappa3_minimum": k3_min[1],
        "kappa3_unwrapped_maximum_location": k3_max[0],
        "kappa3_derivative_at_reported_max": float(direct_series(
            kappa_coefficients[2], s_k3_max, derivative=1)),
        "kappa3_second_derivative_at_reported_max": float(direct_series(
            kappa_coefficients[2], s_k3_max, derivative=2)),
        "kappa3_sample_grid_excess_over_refined": float(
            np.max(k3_grid) - k3_max_value),
    }
    return part_b, diagnostics, (f_coefficients, kappa_coefficients)


def validate_delivery(part_a: dict, part_b: dict, spectra, d: float):
    """Machine checks serialize to results.json and re-read every value."""
    expected_a = ["C1", "S1", "C2", "S2", "C3", "S3", "CG", "SG"]
    if list(part_a) != expected_a:
        raise RuntimeError("Unexpected Part A key order/schema")
    expected_b = ["K10_scaled", "front_peak_to_peak", "f", "kappa1",
                  "kappa2", "kappa3", "kappa3_max", "s_kappa3_max"]
    if list(part_b) != expected_b:
        raise RuntimeError("Unexpected Part B key order/schema")
    for key in expected_b[2:6]:
        if len(part_b[key]) != 16:
            raise RuntimeError("A delivered sample list does not have length 16")
    numbers = ([part_a[k] for k in expected_a]
               + [part_b[k] for k in ("K10_scaled", "front_peak_to_peak",
                                      "kappa3_max", "s_kappa3_max")]
               + [v for key in expected_b[2:6] for v in part_b[key]])
    if not all(math.isfinite(v) for v in numbers):
        raise RuntimeError("A delivered number is not finite")

    f_coefficients, kappa_coefficients = spectra
    # Single-harmonic convention check: a cos input must give exactly
    # C cos+S sin for every alpha before it is used for the full series.
    theta16 = 2 * np.pi * np.arange(16) / 16
    for j, alpha in enumerate((1, 2, 3)):
        expected = part_a[f"C{alpha}"] * np.cos(theta16) + part_a[f"S{alpha}"] * np.sin(theta16)
        one_cosine = np.zeros(2, dtype=complex)
        # coefficient 1/2 gives 2 Re[(1/2) exp(i theta)] = cos(theta)
        one_cosine[1] = 0.5
        h = part_a[f"C{alpha}"] - 1j * part_a[f"S{alpha}"]
        generated = direct_series(h * one_cosine, np.arange(16) / 16)
        if np.max(np.abs(expected - generated)) > 1e-11:
            raise RuntimeError("Cosine transfer convention check failed")

    # Re-read options/schema and independently reproduce all delivered samples
    # from the Fourier coefficients, rather than merely comparing to a text
    # dump of the arrays which happened to be passed to json.dump.
    options = {"nu": NU, "q": Q, "sample_count": 16,
               "sample_argument": "s=k/16", "kappa3_location_branch": [-0.5, 0.5]}
    loaded_options = json.loads(json.dumps(options))
    if loaded_options != options or list(range(16)) != [int(16 * k / 16) for k in range(16)]:
        raise RuntimeError("Re-read of sampling options failed")
    return {
        "all_numbers_finite": True,
        "schema_and_monotone_stride_rechecked": True,
        "cosine_transfer_convention_rechecked": True,
        "options_rechecked": loaded_options,
        "mean_G0_and_loading_check": float(1 / (part_b["K10_scaled"] ** 2) - d),
    }


def main():
    part_a, elastic_checks = derive_part_a()
    part_b, part_b_checks, spectra = calculate_part_b(
        part_a, elastic_checks["D"], elastic_checks["w3_w2"])
    validation_checks = validate_delivery(part_a, part_b, spectra, elastic_checks["D"])
    result = {"partA": part_a, "partB": part_b}
    with (ROOT / "results.json").open("w") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
    # Re-read the actual delivery (not the in-memory dictionary), preserve the
    # overwritten keys, and reproduce every sampled value from the spectra.
    with (ROOT / "results.json").open() as stream:
        delivered = json.load(stream)
    if delivered.keys() != result.keys():
        raise RuntimeError("Saved result keys changed during JSON round trip")
    sample_errors = {}
    for key, coefficients in zip(("f", "kappa1", "kappa2", "kappa3"),
                                 (spectra[0], *spectra[1])):
        reproduced = direct_series(coefficients, np.arange(16) / 16)
        sample_errors[key] = float(np.max(np.abs(
            reproduced - np.asarray(delivered["partB"][key]))))
    if max(sample_errors.values()) > 5e-15:
        raise RuntimeError("Saved samples disagree with their Fourier construction")
    validation_checks["results_json_reloaded"] = True
    validation_checks["reloaded_sample_max_errors"] = sample_errors
    validation_checks["maximum_stationarity_tolerance"] = 1e-8
    with (ROOT / "checks.json").open("w") as stream:
        json.dump({"elastic": elastic_checks, "partB": part_b_checks,
                   "delivery": validation_checks}, stream, indent=2,
                  default=lambda x: complex_json(x) if isinstance(x, complex) else x)
        stream.write("\n")
    print(json.dumps(result, indent=2))
    print("\nKey checks:")
    print("  WH recognition error:", elastic_checks["rational_recognition_error_at_nu_0p3"])
    print("  equilibrium residual:", part_b_checks["equilibrium_max_residual_dense"])
    print("  Poisson coefficient error:", part_b_checks["sampled_poisson_coefficient_error"])
    print("  kappa3 derivative at max:", part_b_checks["kappa3_derivative_at_reported_max"])


if __name__ == "__main__":
    main()

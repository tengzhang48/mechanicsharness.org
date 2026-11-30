#!/usr/bin/env python3
"""Independent checks of the elastic and Wiener--Hopf steps in method.md."""
import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

import solve


def check_halfspace_and_surface_operator():
    """Build the decaying half-space solutions and verify Navier's ODE.

    In coordinates (w,y), u=(U,V)*exp(i*rho*w-rho*y dependence),
    Y=rho*y.  The two independent decaying solutions have a=1,d=0 and
    a=0,d=1 in the parametrization below.  The Dirichlet-to-Neumann
    matrix is calculated from those solutions rather than inserted.
    """
    max_pde = 0.0
    max_matrix = 0.0
    max_operator = 0.0
    for nu in (0.0, 0.17, 0.3, 0.45):
        mu = 2.7
        lam = 2.0 * mu * nu / (1.0 - 2.0 * nu)
        kappa = (lam + 3.0 * mu) / (lam + mu)
        rho = 1.31

        def fields(a, d, y):
            b = -1j * d
            c = 1j * a + kappa * d
            ee = np.exp(-y)
            u = (a + b * y) * ee
            v = (c + d * y) * ee
            uy = (b - a - b * y) * ee
            uyy = (a - 2.0 * b + b * y) * ee
            vy = (d - c - d * y) * ee
            vyy = (c - 2.0 * d + d * y) * ee
            return u, v, uy, uyy, vy, vyy

        for a, d in ((1.0, 0.0), (0.0, 1.0), (0.7, -0.2)):
            for y in (0.0, 0.13, 0.8, 2.0):
                u, v, uy, uyy, vy, vyy = fields(a, d, y)
                e1 = mu * uyy - (lam + 2.0 * mu) * u + 1j * (lam + mu) * vy
                e2 = (lam + 2.0 * mu) * vyy - mu * v + 1j * (lam + mu) * uy
                max_pde = max(max_pde, abs(e1), abs(e2))

        # Columns correspond to amplitude a and d at Y=0.
        boundary = np.array([[1.0, 0.0], [1j, kappa]], dtype=complex)
        tractions = np.empty((2, 2), dtype=complex)
        for j, (a, d) in enumerate(((1.0, 0.0), (0.0, 1.0))):
            u, v, uy, _, vy, _ = fields(a, d, 0.0)
            # sigma_yw and sigma_yy, with wavenumber rho restored.
            tractions[0, j] = rho * mu * (uy + 1j * v)
            tractions[1, j] = rho * (1j * lam * u + (lam + 2.0 * mu) * vy)
        raw_tdn = tractions @ np.linalg.inv(boundary)
        aa = 2.0 * mu * (lam + 2.0 * mu) / (lam + 3.0 * mu)
        bb = 2.0 * mu**2 / (lam + 3.0 * mu)
        expected_tdn = rho * np.array([[-aa, 1j * bb], [-1j * bb, -aa]])
        max_matrix = max(max_matrix, float(np.max(np.abs(raw_tdn - expected_tdn))))

        # Opening and in-plane shear both require the complementary
        # traction to vanish.  Schur elimination in raw_tdn gives the
        # half-space stiffness aa-bb^2/aa.  A crack jump is twice the
        # displacement of one face, hence the additional factor 1/2.
        top_stiffness = aa - bb**2 / aa
        assert abs(top_stiffness - mu / (1.0 - nu)) < 2e-12
        m_v = rho * top_stiffness / 2.0
        m_w = mu * rho / 2.0  # antiplane displacement is b_perp/2 on a face
        m_i = mu * rho / (2.0 * (1.0 - nu))
        assert abs(m_v - m_i) < 2e-12

        # Rotate the (along-wavevector, perpendicular) shear operator
        # back to fixed Cartesian x,z coordinates.
        for p, k in ((1.0, 0.0), (-0.7, 1.2), (2.0, -0.3)):
            rr = math.hypot(p, k)
            rot = np.array([[p / rr, -k / rr], [k / rr, p / rr]])
            ms = rot @ np.diag([m_v * rr / rho, m_w * rr / rho]) @ rot.T
            q = rr
            c = nu / (1.0 - nu)
            vv = np.array([p, k])
            reference = mu / 2.0 * (q * np.eye(2) + c * np.outer(vv, vv) / q)
            max_operator = max(max_operator, float(np.max(np.abs(ms - reference))))

    print("half-space Navier residual (normalized ODE):", max_pde)
    print("half-space DtN matrix absolute error:", max_matrix)
    print("full crack traction/jump operator absolute error:", max_operator)
    assert max_pde < 2e-11
    assert max_matrix < 2e-11
    assert max_operator < 2e-11


def check_wiener_hopf():
    """Check the exact split and restore the physical mu/2 normalization."""
    nu = solve.NU
    mu = 2.7  # deliberately the same non-unit modulus as the half-space check
    traction_scale = 2.0 / mu  # scaled traction = traction_scale * physical
    c = nu / (1.0 - nu)
    gamma = c / 2.0
    d = 1.0 + c / 2.0
    eta = gamma / d
    u = np.array([[1.0, 1.0], [1j, -1j]], dtype=complex)
    ui = np.linalg.inv(u)

    def scaled_surface(p, k):
        """P_s in M_s=(mu/2)*P_s; no physical prefactor is omitted."""
        q = np.sqrt(p * p + k * k + 0j)
        vv = np.array([p, k], dtype=complex)
        return q * np.eye(2) + c * np.outer(vv, vv) / q

    def helicity(p, k):
        s = k - 1j * p
        r = k + 1j * p
        q = np.sqrt(s * r)
        return np.array([[d * q, -gamma * r**1.5 * s**-0.5],
                         [-gamma * s**1.5 * r**-0.5, d * q]])

    def split(dvec, p, k):
        """B has displacement units; returned T has traction units mu/2."""
        d1, d2 = np.asarray(dvec, dtype=complex)
        s = k - 1j * p
        r = k + 1j * p
        e = 2.0 * k * gamma * d2 / d
        b = np.array([d1 * s**-0.5 + e * s**-1.5, d2 * s**-0.5])
        t = np.array([
            -(d * d1 + gamma * d2) * r**0.5,
            -(gamma * d1 + d * d2) * r**0.5
            + (2.0 * k * gamma * d1 + gamma * e) * r**-0.5,
        ])
        return b, t

    rng = np.random.default_rng(20261116)
    max_basis = max_wh = max_dimensional = 0.0
    for k in (-1.3, -0.2, 0.2, 1.3):
        for p in rng.uniform(-4.0, 4.0, 80):
            ph = helicity(p, k)
            pp = scaled_surface(p, k)
            dim_ph = (mu / 2.0) * ph
            dim_pp = (mu / 2.0) * pp
            max_basis = max(max_basis, float(np.linalg.norm(u @ dim_ph @ ui - dim_pp)))
            for dvec in ((1.0, 0.0), (0.0, 1.0), (0.3 + 0.1j, 1.2 - 0.2j)):
                b, t = split(dvec, p, k)
                max_wh = max(max_wh, float(np.linalg.norm(t + ph @ b)))
                t_dimensional = (mu / 2.0) * t
                residual = t_dimensional + dim_ph @ b
                max_dimensional = max(max_dimensional, float(np.linalg.norm(residual)))

    # Also test the common analyticity strip, not only its real axis.
    k = 1.3
    for p in (0.3 + 0.4j, -1.2 - 0.7j, 2.0 + 0.9j):
        b, t = split(np.array([0.4 + 0.2j, 1.1 - 0.3j]), p, k)
        assert np.linalg.norm(t + helicity(p, k) @ b) < 1e-11

    # Start with the physical B_alpha displacement amplitudes.  The scaled
    # source condition is C0*D=a*(2/mu)*K0/sqrt(2).  This explicitly joins
    # the dimensional half-space operator to the dimensionless helicity P_h.
    c0 = np.diag([1.0 / (1.0 - nu), 1.0])
    max_response = max_source = 0.0
    for k in (0.2, 1.0, 1.7):
        for k0 in (np.array([1.0, 0.0]), np.array([0.0, 1.0]),
                   np.array([0.6, 0.8])):  # physical SIF units
            b_amplitude = np.array([
                4.0 * (1.0 - nu) * k0[0] / (mu * math.sqrt(2.0 * math.pi)),
                4.0 * k0[1] / (mu * math.sqrt(2.0 * math.pi)),
            ])
            d_physical = b_amplitude * math.sqrt(math.pi) / 2.0  # a=1
            source_left = c0 @ d_physical
            source_right = traction_scale * k0 / math.sqrt(2.0)
            max_source = max(max_source, float(np.linalg.norm(source_left - source_right)))
            dh = ui @ d_physical
            d1, d2 = dh

            # Recompute the large-p stress coefficients from the split.  T
            # is scaled, so sqrt(2)*U*W is a scaled SIF until divided by
            # traction_scale.  No mu=2 or silently unit-stiffness assumption.
            ulead = np.array([-(d * d1 + gamma * d2),
                              -(gamma * d1 + d * d2)])
            vlead = np.array([0.0, 2.0 * k * gamma * d1
                              + 2.0 * k * gamma**2 * d2 / d])
            w = 0.5 * k * ulead + vlead
            dk_scaled = math.sqrt(2.0) * (u @ w)
            dk = dk_scaled / traction_scale
            matrix = np.array([[-0.5 + eta, -1j * eta],
                               [-1j * eta, -0.5 - eta]])
            expected = k * (matrix @ k0)
            max_response = max(max_response, float(np.linalg.norm(dk - expected)))

    print("dimensional Wiener--Hopf basis-change absolute error:", max_basis)
    print("scaled Wiener--Hopf equation absolute residual:", max_wh)
    print("dimensional Wiener--Hopf equation absolute residual:", max_dimensional)
    print("physical source/jump normalization absolute error:", max_source)
    print("physical near-tip response absolute error:", max_response)
    assert max_basis < 1e-11
    assert max_wh < 1e-11
    assert max_dimensional < 1e-11
    assert max_source < 1e-13
    assert max_response < 1e-11


def check_real_front_and_frame():
    """Assemble +/-k explicitly, then rotate to the task's local frame."""
    eta = solve.ETA
    coeff = solve.part_a_coefficients()
    k10 = 1.7
    k20, k30 = 0.6 * k10, 0.8 * k10
    k0 = np.array([k20, k30])
    response = np.array([[-0.5 + eta, -1j * eta],
                         [-1j * eta, -0.5 - eta]])
    k = 2.0 * np.pi / 0.9
    ak = 1.0e-4  # A*k; no approximation is made in this algebraic check
    a = ak / k
    plus = (a / 2.0) * k * (response @ k0)
    theta = np.linspace(0.0, 2.0 * np.pi, 257, endpoint=False)
    max_error = 0.0
    for th in theta:
        global_shear = 2.0 * np.real(plus * np.exp(1j * th))
        az = -ak * np.sin(th)
        local2 = global_shear[0] - az * k30
        local3 = global_shear[1] + az * k20
        scale = ak / (2.0 * np.pi) * k10
        expected2 = scale * (coeff["C2"] * np.cos(th) + coeff["S2"] * np.sin(th))
        expected3 = scale * (coeff["C3"] * np.cos(th) + coeff["S3"] * np.sin(th))
        max_error = max(max_error, abs(local2 - expected2), abs(local3 - expected3))
    print("real +/-k assembly and local-frame error:", max_error)
    assert max_error < 1e-17


def finite_part_periodic(z):
    """Bounded one-period calculation of I[cos(2*pi*s)] at s=z."""
    def integrand(u):
        if u == 0.0:
            # a''/2 times the limit of pi^2*csc^2(pi*u)
            return -2.0 * np.pi**2 * np.cos(2.0 * np.pi * z)
        a_diff = np.cos(2.0 * np.pi * (z + u)) - np.cos(2.0 * np.pi * z)
        regularized = a_diff - u * (-2.0 * np.pi * np.sin(2.0 * np.pi * z))
        return regularized * np.pi**2 / np.sin(np.pi * u)**2

    left = quad(integrand, -0.5, 0.0, epsabs=2e-12, epsrel=2e-12, limit=200)[0]
    right = quad(integrand, 0.0, 0.5, epsabs=2e-12, epsrel=2e-12, limit=200)[0]
    return left + right


def check_front_integral():
    # sum_m (u+m)^(-2)=pi^2*csc^2(pi*u); subtracting u*a'(z)
    # makes the one-period integrand bounded at u=0.
    error = 0.0
    for z in (0.0, 0.0713, 0.173, 0.269, 0.39, 0.5):
        direct = finite_part_periodic(z)
        exact = -2.0 * np.pi**2 * np.cos(2.0 * np.pi * z)
        error = max(error, abs(direct - exact))
    print("bounded finite-part integral max error:", error)
    assert error < 1e-8


def check_part_b_maximum():
    # Independently differentiate the Fourier series (rather than reusing
    # solve.kappa3_prime), then solve kappa3'(s)=0.
    eta, q = solve.ETA, solve.Q_TOUGH
    alpha = -np.pi * (1.0 + 2.0 * eta) * solve.R3 / solve.CG
    beta = (1.0 - eta) * solve.R2
    modes = np.arange(1, 200)

    def derivative(x):
        theta = 2.0 * np.pi * x * modes
        # g=2 sum(q^n cos(n theta)); f=2/CG sum(q^n/n cos(n theta)).
        gp = -4.0 * np.pi * np.sum(modes * q**modes * np.sin(theta))
        fss = -8.0 * np.pi**2 / solve.CG * np.sum(modes * q**modes * np.cos(theta))
        return alpha * gp + beta * fss

    s = np.linspace(-0.5, 0.5, 400001)
    vals = solve.kappa_profiles(s)[2]
    j = int(np.argmax(vals))
    root = brentq(derivative, float(s[j - 1]), float(s[j + 1]), xtol=1e-14)
    reported = solve.solve_part_b()
    err_s = abs(root - reported["s_kappa3_max"])
    err_v = abs(float(solve.kappa_profiles(root)[2]) - reported["kappa3_max"])
    print("independent kappa3 maximum location difference:", err_s)
    print("independent kappa3 maximum value difference:", err_v)
    assert err_s < 1e-11
    assert err_v < 1e-12


def main():
    check_halfspace_and_surface_operator()
    check_wiener_hopf()
    check_real_front_and_frame()
    check_front_integral()
    solve.run_checks()
    check_part_b_maximum()
    print("All elastic, Wiener--Hopf, integral and Part-B checks passed.")


if __name__ == "__main__":
    main()

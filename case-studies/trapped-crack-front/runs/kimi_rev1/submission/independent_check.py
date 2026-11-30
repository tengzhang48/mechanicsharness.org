#!/usr/bin/env python3
"""Independent numerical checks for the first-order mixed-mode front.

Only the standard library is needed for the coefficient calculation.  SciPy,
when available, is used for an additional numerical cosine-integral check.
"""
import math

nu = 0.3
r2, r3 = 0.6, 0.8

# Delta K advance = -|k| a Kalpha^0 / 2; k lambda = 2 pi.
# Rotation gives K2 <- -a' K3 and K3 <- +a' K2.
coefficients = {
    "C1": -math.pi,
    "S1": 0.0,
    "C2": -math.pi * r2,
    "S2": 2.0 * math.pi * r3,
    "C3": -math.pi * r3,
    "S3": -2.0 * math.pi * r2,
}

d = (1.0 - nu**2) * (1.0 + r2**2) + (1.0 + nu) * r3**2
coefficients["CG"] = -2.0 * math.pi
coefficients["SG"] = -4.0 * math.pi * nu * (1.0 + nu) * r2 * r3 / d

for name in ("C1", "S1", "C2", "S2", "C3", "S3", "CG", "SG"):
    print(f"{name}: {coefficients[name]:.12f}")
print(f"d: {d:.12f}")


def evaluate_front(z_over_lambda, A_over_lambda=1.0):
    """Return first-order C cos + S sin contributions, separately."""
    theta = 2.0 * math.pi * z_over_lambda
    return {
        "K1": A_over_lambda * (coefficients["C1"] * math.cos(theta)
                                 + coefficients["S1"] * math.sin(theta)),
        "K2": A_over_lambda * (coefficients["C2"] * math.cos(theta)
                                 + coefficients["S2"] * math.sin(theta)),
        "K3": A_over_lambda * (coefficients["C3"] * math.cos(theta)
                                 + coefficients["S3"] * math.sin(theta)),
    }


# Direct real-space construction at z=0 and z=lambda/4.  These checks also
# guard against a rotation-sign error: a'=-A k sin(kz).
k = 2.0 * math.pi
for s, ap in ((0.0, 0.0), (0.25, -k)):
    direct = {
        "K2": -math.pi * r2 * math.cos(k*s) - ap * r3,
        "K3": -math.pi * r3 * math.cos(k*s) + ap * r2,
    }
    tabulated = evaluate_front(s)
    assert math.isclose(direct["K2"], tabulated["K2"], abs_tol=1e-12)
    assert math.isclose(direct["K3"], tabulated["K3"], abs_tol=1e-12)

try:
    import scipy.integrate as integrate
    import scipy.special as special
except ImportError:
    print("SciPy unavailable: analytic cosine integral check not rerun")
else:
    # Full-line integral: int_{-inf}^{inf} (1-cos(u))/u^2 du = pi.
    # Subtracting 1/(1+u^2) regularizes quadrature on 0 < u < L.
    def regularized(u):
        if u == 0.0:
            return -0.5  # removable limit at the origin
        return (1.0 - math.cos(u)) / u**2 - 1.0 / (1.0 + u**2)

    L = 50.0 * math.pi
    correction, error = integrate.quad(
        regularized, 0.0, L, points=[j * math.pi for j in range(1, 50)],
        epsabs=2e-10, epsrel=2e-10, limit=500)
    # Integration by parts gives the tail in terms of the sine integral:
    # int_L^inf (1-cos u)/u^2 du
    #   = (1-cos L)/L + pi/2 - Si(L).
    si, unused_ci = special.sici(L)
    tail = (1.0 - math.cos(L)) / L + math.pi / 2.0 - si
    half_integral = correction + math.atan(L) + tail
    estimate = 2.0 * half_integral
    print(f"cosine integral estimate: {estimate:.10f}; pi: {math.pi:.10f}")
    assert abs(estimate - math.pi) < 2e-7

print("Front-rotation sign and nonlocal-cosine sign checks passed.")

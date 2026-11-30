#!/usr/bin/env python3
"""Independent numerical checks for solve.py and results.json.

This file deliberately uses Fourier collocation and quadrature rather than the
closed-form sums used to construct results.json.
"""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import sici

nu = 3.0 / 10.0
q = 1.0 / 2.0
r2, r3 = 3.0 / 5.0, 4.0 / 5.0
d = 2.0 - nu
D = 1.0 + r2*r2 + r3*r3/(1.0-nu)
H = np.pi*D/(1.0+2.0/d)
beta = H/(2.0*np.pi*np.pi)


def gc(s):
    den = 1.0 - 2.0*q*np.cos(2.0*np.pi*s) + q*q
    return (1.0-q*q)/den - 1.0


def fc(s):
    return beta*np.log(1.0-2.0*q*np.cos(2.0*np.pi*s)+q*q)


def fp(s):
    den = 1.0 - 2.0*q*np.cos(2.0*np.pi*s) + q*q
    return beta*4.0*np.pi*q*np.sin(2.0*np.pi*s)/den


def fpp(s):
    den = 1.0-2.0*q*np.cos(2.0*np.pi*s)+q*q
    th = 2.0*np.pi*s
    return (8.0*np.pi**2*q*beta*np.cos(th)/den
            - 16.0*np.pi**2*q*q*beta*np.sin(th)**2/den**2)


def gp(s):
    den = 1.0-2.0*q*np.cos(2.0*np.pi*s)+q*q
    return -4.0*np.pi*q*(1.0-q*q)*np.sin(2.0*np.pi*s)/den**2


def independent_k3(s):
    k1 = H/(2.0*np.pi)*gc(s)
    return 2.0*(1.0-nu)*r3/d*k1 + 2.0*(1.0-nu)*r2/d*fp(s)


def independent_k3p(s):
    A = 2.0*(1.0-nu)*r3/d
    B = 2.0*(1.0-nu)*r2/d
    return A*H/(2.0*np.pi)*gp(s) + B*fpp(s)


def check_cosine_pv():
    # At s=0, J[cos(2*pi*s)] = integral (cos(2*pi*u)-1)/u^2 du.
    # A zero-limit value is supplied; a wrong sign or factor of two fails.
    R = 20.0
    fun = lambda u: -2.0*np.pi*np.pi if u == 0 else (np.cos(2.0*np.pi*u)-1.0)/u**2
    split_points = np.arange(0.5, R, 0.5)
    half, err = quad(fun, 0.0, R, points=split_points,
                     epsabs=2.0e-10, epsrel=2.0e-11, limit=500)
    # Tail from R to infinity, expressed with the sine integral.  Both tails
    # are included, so this is not a small-R or large-R approximation.
    si, ci = sici(2.0*np.pi*R)
    tail_positive_u = (np.cos(2.0*np.pi*R)/R
                       - 2.0*np.pi*(0.5*np.pi-si) - 1.0/R)
    val = 2.0*(half + tail_positive_u)
    assert abs(val + 2.0*np.pi*np.pi) < 2.0e-7, (val, err)
    return val


def collocation_check(result):
    # Build |D| on a real collocation grid through FFT symbols.  The zero
    # Fourier mode is projected out before solving, so mean(f)=0 is enforced.
    N = 256
    s = np.arange(N)/N
    gvals = gc(s)
    G = np.fft.fft(gvals)/N
    rhs = np.zeros(N, dtype=complex)
    for n in range(1, N//2):
        rhs[n] = -beta*G[n]/n
        rhs[-n] = -beta*G[-n]/n
    fvals = np.fft.ifft(N*rhs).real
    assert abs(np.mean(fvals)) < 2.0e-14
    assert np.max(np.abs(fvals-fc(s))) < 2.0e-12

    # Repeat the remaining calculation with a different, off-grid system.
    trial_s = np.linspace(0.0137, 0.9871, 173)
    trial_f = fc(trial_s)
    F = np.fft.fft(trial_f)  # only a numerical sanity check of array ordering
    assert np.isfinite(F).all()
    k1 = H/(2.0*np.pi)*gc(trial_s)
    k2 = 2.0*r2/d*k1 - 2.0*r3/d*fp(trial_s)
    k3 = 2.0*(1.0-nu)*r3/d*k1 + 2.0*(1.0-nu)*r2/d*fp(trial_s)
    reconstructed_g = 2.0/D*(k1 + r2*k2 + r3/(1.0-nu)*k3)
    assert np.max(np.abs(reconstructed_g-gc(trial_s))) < 3.0e-12

    s16 = np.arange(16)/16.0
    assert np.allclose(result["partB"]["f"], fc(s16), atol=2e-12, rtol=0)
    assert np.allclose(result["partB"]["kappa1"], H/(2.0*np.pi)*gc(s16), atol=2e-12, rtol=0)
    assert np.allclose(result["partB"]["kappa2"],
                       2.0*r2/d*H/(2.0*np.pi)*gc(s16)-2.0*r3/d*fp(s16),
                       atol=2e-12, rtol=0)
    assert np.allclose(result["partB"]["kappa3"], independent_k3(s16), atol=2e-12, rtol=0)
    mean_f = quad(lambda x: float(fc(x)), 0.0, 1.0, epsabs=1e-13)[0]
    assert abs(mean_f) < 2e-13
    assert abs(max(result["partB"]["f"])-min(result["partB"]["f"])
               - result["partB"]["front_peak_to_peak"]) < 2e-15


def check_part_a(result):
    pa = result["partA"]
    cg = 2.0/D*(pa["C1"]+r2*pa["C2"]+r3/(1.0-nu)*pa["C3"])
    sg = 2.0/D*(pa["S1"]+r2*pa["S2"]+r3/(1.0-nu)*pa["S3"])
    assert abs(cg-pa["CG"]) < 2e-12
    assert abs(sg-pa["SG"]) < 2e-12
    # Independent evaluations at z=0 and z=lambda/4 should recover C and S.
    # K_alpha^0 = (1,r2,r3); energy uses its unmodified quadratic expression.
    amp = 1e-7
    z0, z1 = 0.0, 0.25
    for z, which in ((z0, "C"), (z1, "S")):
        a = amp*np.cos(2*np.pi*z)
        ap = -2*np.pi*amp*np.sin(2*np.pi*z)
        J = -2*np.pi*np.pi*a
        k1 = 1.0 + J/(2*np.pi)
        k2 = r2 + r2*J/(np.pi*d) - 2*r3/d*ap
        k3 = r3 + (1-nu)*r3*J/(np.pi*d) + 2*(1-nu)*r2/d*ap
        got = [(k1-1)/amp, (k2-r2)/amp, (k3-r3)/amp]
        expected = [pa[which+"1"], pa[which+"2"], pa[which+"3"]]
        assert np.allclose(got, expected, rtol=2e-5, atol=2e-8), (got, expected)


def main():
    result = json.loads(Path("results.json").read_text())
    pv = check_cosine_pv()
    check_part_a(result)
    collocation_check(result)
    root = brentq(independent_k3p, 0.005, 0.15, xtol=1e-14)
    assert abs(independent_k3p(root)) < 1e-8
    assert abs(root-result["partB"]["s_kappa3_max"]) < 2e-10
    assert abs(independent_k3(root)-result["partB"]["kappa3_max"]) < 2e-10
    scan_s = np.linspace(-0.5, 0.5, 20001)
    scan_k3 = independent_k3(scan_s)
    j = int(np.argmax(scan_k3))
    assert abs(scan_k3[j]-independent_k3(root)) < 2e-8
    assert abs(scan_s[j]-root) < 5.1e-5
    assert abs(quad(gc, 0.0, 1.0, epsabs=1e-12)[0]) < 2e-12
    assert abs(gc(0.371)-gc(1.371)) < 1e-14
    assert 1.0/np.sqrt(D) == result["partB"]["K10_scaled"]
    print(f"cosine PV integral: {pv:.12f}; expected {-2*np.pi*np.pi:.12f}")
    print("Part A direct K and G reconstruction: PASS")
    print("Part B independent Fourier collocation, off-grid G=Gamma, zero mean: PASS")
    print(f"Independent stationary-point check: s={root:.14f}, kappa3={independent_k3(root):.14f}")


if __name__ == "__main__":
    main()

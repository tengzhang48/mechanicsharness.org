#!/usr/bin/env python3
"""First-order mixed-mode crack-front perturbation calculation.

All lengths in the Fourier inversion are made dimensionless with lambda.
The sign convention is n proportional to (1,0,-a_z), t=n cross e_y.
"""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

NU = 0.3
Q = 0.5
R2 = 0.6
R3 = 0.8
TWO_MINUS_NU = 2.0 - NU
D = 1.0 + R2**2 + R3**2 / (1.0 - NU)
ETA_D = 2.0 / TWO_MINUS_NU
ETA_3 = 2.0 * (1.0 - NU) / TWO_MINUS_NU


def g(s):
    s = np.asarray(s)
    return (1.0 - Q**2) / (1.0 - 2.0 * Q * np.cos(2.0 * np.pi * s) + Q**2) - 1.0


def g_scalar(s):
    return float(g(np.array(s)))


# J is the principal-value front operator for a period-one function.
# On exp(2*pi*i*n*s), J has multiplier -2*pi^2*abs(n).
# Equilibrium gives J[f] = H*g.
H = np.pi * D / (1.0 + 2.0 / TWO_MINUS_NU)
BETA = H / (2.0 * np.pi**2)


def f(s):
    s = np.asarray(s)
    return BETA * np.log(1.0 - 2.0 * Q * np.cos(2.0 * np.pi * s) + Q**2)


def f_scalar(s):
    return float(f(np.array(s)))


def ds_f(s):
    s = np.asarray(s)
    den = 1.0 - 2.0 * Q * np.cos(2.0 * np.pi * s) + Q**2
    return BETA * 4.0 * np.pi * Q * np.sin(2.0 * np.pi * s) / den


def kappas(s):
    # kappa1 is also obtained directly from the equilibrium equation.
    k1 = H / (2.0 * np.pi) * g(s)
    k2 = 2.0 * R2 / TWO_MINUS_NU * k1 - 2.0 * R3 / TWO_MINUS_NU * ds_f(s)
    k3 = 2.0 * (1.0 - NU) * R3 / TWO_MINUS_NU * k1 + ETA_3 * R2 * ds_f(s)
    return k1, k2, k3


def dkappa3_ds(s):
    den = 1.0 - 2.0 * Q * np.cos(2.0 * np.pi * s) + Q**2
    theta = 2.0 * np.pi * s
    dg = -4.0 * np.pi * Q * (1.0 - Q**2) * np.sin(theta) / den**2
    d2f = (8.0 * np.pi**2 * Q * BETA * np.cos(theta) / den
           - 16.0 * np.pi**2 * Q**2 * BETA * np.sin(theta)**2 / den**2)
    return (2.0 * (1.0 - NU) * R3 / TWO_MINUS_NU * H / (2.0 * np.pi) * dg
            + ETA_3 * R2 * d2f)


def part_a():
    c1 = -np.pi
    c2 = -2.0 * np.pi * R2 / TWO_MINUS_NU
    c3 = -2.0 * np.pi * (1.0 - NU) * R3 / TWO_MINUS_NU
    s2 = 4.0 * np.pi * R3 / TWO_MINUS_NU
    s3 = -4.0 * np.pi * (1.0 - NU) * R2 / TWO_MINUS_NU
    cg = 2.0 / D * (c1 + R2 * c2 + R3 / (1.0 - NU) * c3)
    sg = 2.0 / D * (R2 * s2 + R3 / (1.0 - NU) * s3)
    return dict(C1=c1, S1=0.0, C2=c2, S2=s2,
                C3=c3, S3=s3, CG=cg, SG=sg)


def main():
    # On symmetry grounds kappa3 is odd.  It is positive at the start of
    # (0,1/2), negative at its end, and its unique zero derivative brackets
    # the global positive maximum.
    smax = brentq(dkappa3_ds, 0.0, 0.5, xtol=1.0e-14)
    kmax = float(kappas(smax)[2])
    ss = (np.arange(16, dtype=float) / 16.0)
    ff = f(ss)
    kk = kappas(ss)
    out = {
        "partA": {key: float(value) for key, value in part_a().items()},
        "partB": {
            "K10_scaled": float(1.0 / np.sqrt(D)),
            "front_peak_to_peak": float(BETA * np.log(((1.0 + Q) / (1.0 - Q))**2)),
            "f": [float(x) for x in ff],
            "kappa1": [float(x) for x in kk[0]],
            "kappa2": [float(x) for x in kk[1]],
            "kappa3": [float(x) for x in kk[2]],
            "kappa3_max": kmax,
            "s_kappa3_max": float(smax),
        },
    }
    Path("results.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()

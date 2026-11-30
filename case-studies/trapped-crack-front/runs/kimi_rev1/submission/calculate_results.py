"""Evaluate the Fourier solution derived in method.md.

All lengths in Part B are made dimensionless with lambda.  If h_n is the
complex exponential Fourier coefficient of a period-one function, the front
translation operator acts as -pi*|n| on each normalized SIF coefficient.
"""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar

NU = 0.3
R2, R3 = 0.6, 0.8
Q = 0.5
BETA3 = 1.0/(1.0-NU)
D = 1.0 + R2**2 + BETA3*R3**2
T = 2.0*NU*R2*R3/((1.0-NU)*D)
PI = np.pi


def front(s):
    """Closed form of sum -q^|n| exp(2*pi*i*n*s)/(2*pi*(|n|-i*T*n))."""
    theta = 2*PI*np.asarray(s,dtype=float)
    logrho = np.log(1.0-Q*np.exp(1j*theta))
    ans = np.real(logrho/(PI*(1.0-1j*T)))
    return ans if np.ndim(s) else float(ans)


def H(s):
    z = Q*np.exp(2j*PI*np.asarray(s,dtype=float))
    ans = z/((1.0-z)*(1.0-1j*T))
    return ans if np.ndim(s) else complex(ans)


def kappas(s):
    h = H(s)
    return (
        h.real,
        R2*h.real-2*R3*h.imag,
        R3*h.real+2*R2*h.imag,
    )


def refine_extremum(fun, grid, want_max):
    vals = fun(grid)
    j = int(np.argmax(vals) if want_max else np.argmin(vals))
    step = grid[1]-grid[0]
    res = minimize_scalar((lambda x: -fun(x)) if want_max else fun,
                          bounds=(grid[j]-step,grid[j]+step),method='bounded',
                          options={'xatol':1e-15})
    return float(res.x if want_max else res.x), float(fun(res.x))


def period_extreme(fun, want_max):
    # Maxima are found on a centered interval after translating a preliminary
    # periodic grid maximum into that interval.
    grid = np.linspace(-1,1,20001)[:-1]
    vals = np.asarray(fun(grid))
    j = int(np.argmax(vals) if want_max else np.argmin(vals))
    center = grid[j]
    step = grid[1]-grid[0]
    wrapped = (center+0.5)%1.0-0.5
    res = minimize_scalar((lambda x: -fun(x)) if want_max else fun,
                          bounds=(center-step,center+step),method='bounded',
                          options={'xatol':1e-14})
    s = (float(res.x)+0.5)%1.0-0.5
    return s, float(fun(res.x))


def dictionary():
    part_a = {
        'C1': -PI, 'S1': 0.0,
        'C2': -PI*R2, 'S2': 2*PI*R3,
        'C3': -PI*R3, 'S3': -2*PI*R2,
        'CG': -2*PI, 'SG': -2*PI*T,
    }
    s16 = np.arange(16)/16.0
    k1,k2,k3 = kappas(s16)
    smax,k3max = period_extreme(lambda s: kappas(s)[2],True)
    smin,fmin = period_extreme(front,False)
    sxmax,fmax = period_extreme(front,True)
    part_b = {
        'K10_scaled': 1.0/np.sqrt(D),
        'front_peak_to_peak': fmax-fmin,
        'f': [float(x) for x in front(s16)],
        'kappa1': [float(x) for x in k1],
        'kappa2': [float(x) for x in k2],
        'kappa3': [float(x) for x in k3],
        'kappa3_max': k3max,
        's_kappa3_max': smax,
    }
    return {'partA':part_a,'partB':part_b}


if __name__ == '__main__':
    result = dictionary()
    Path('results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
    print('D =',D,'T =',T,'(36/199 =',36/199,')')
    print('f extrema:',period_extreme(front,False),period_extreme(front,True))

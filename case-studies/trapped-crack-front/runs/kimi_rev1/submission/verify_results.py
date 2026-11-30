"""Independent numerical checks of calculate_results.py and results.json."""
import json
import numpy as np
from scipy.integrate import quad
from scipy.special import sici
import calculate_results as cr
import independent_check as ic


def geometric_partA_check(reported):
    # Independent of the closed-form Part B solution: construct local n,t and
    # project fixed spatial shear strengths before comparing the coefficients.
    for s in (0.0,.13,.25,.41):
        th=2*np.pi*s; co=np.cos(th); si=np.sin(th)
        ap=-2*np.pi*si  # derivative of A*cos(kz), divided by A/lambda
        adv=np.array([-np.pi*co,-np.pi*cr.R2*co,-np.pi*cr.R3*co])
        # Resolve the advance plus reference values onto n=(1,-ap), t=(ap,1),
        # working directly in the requested first-order perturbation units.
        k2pert=adv[1]-ap*cr.R3
        k3pert=adv[2]+ap*cr.R2
        expected=np.array([adv[0],k2pert,k3pert])
        from_table=np.array([reported['C1']*co+reported['S1']*si,
                             reported['C2']*co+reported['S2']*si,
                             reported['C3']*co+reported['S3']*si])
        assert np.max(np.abs(expected-from_table))<1e-12
        Gpert=2/cr.D*(from_table[0]+cr.R2*from_table[1]+cr.R3*from_table[2]/(1-cr.NU))
        assert abs(Gpert-(reported['CG']*co+reported['SG']*si))<1e-12


def direct_front_equilibrium_check(ss):
    # Rebuild the nonlocal energy operator directly from f, without using the
    # closed-form kappas or H.  This catches a sign error in front rotation.
    ff=cr.front(ss); N=len(ss)
    fhat=np.fft.fft(ff)/N
    n=np.fft.fftfreq(N,d=1/N).astype(int)
    If=np.fft.ifft((-np.pi*np.abs(n))*fhat*N).real
    fp=np.fft.ifft((2j*np.pi*n)*fhat*N).real
    gvar=2*If+cr.T*fp
    theta=2*np.pi*ss
    g=2*sum(cr.Q**j*np.cos(j*theta) for j in range(1,101))
    assert np.max(np.abs(gvar-g))<1e-12,np.max(np.abs(gvar-g))


def f_series(s,N=10000):
    s=np.asarray(s,dtype=float)
    n=np.arange(1,N+1)
    z=np.exp(2j*np.pi*n[:,None]*s[None,:])
    c=-cr.Q**n/(2*np.pi*n*(1-1j*cr.T))
    v=2*np.real((c[:,None]*z).sum(axis=0))
    return v


def k_series(s,N=10000):
    s=np.asarray(s,dtype=float)
    n=np.arange(1,N+1)
    z=np.exp(2j*np.pi*n[:,None]*s[None,:])
    h=((cr.Q**n/(1-1j*cr.T))[:,None]*z).sum(axis=0)
    return np.array([h.real,cr.R2*h.real-2*cr.R3*h.imag,
                     cr.R3*h.real+2*cr.R2*h.imag])


def main():
    r=json.load(open('results.json'))
    for key,val in ic.coefficients.items():
        key2={'CG':'CG','SG':'SG'}.get(key,key)
        assert abs(r['partA'][key2]-val)<1e-12,key
    geometric_partA_check(r['partA'])
    ss=np.linspace(0,1,1001)[:-1]
    f=cr.front(ss)
    assert abs(f.mean())<1e-14
    assert np.max(np.abs(f[:17]-f_series(ss[:17],3000)))<2e-6
    assert np.max(np.abs(np.array(cr.kappas(ss[:17]))-
                       k_series(ss[:17],3000)))<2e-6
    # The fracture-energy balance in complex Fourier form is also checked
    # pointwise.  This is the direct derivative of the local Irwin relation.
    k1,k2,k3=cr.kappas(ss)
    gvar=2/cr.D*(k1+cr.R2*k2+cr.R3*k3/(1-cr.NU))
    theta=2*np.pi*ss
    g=2*sum(cr.Q**n*np.cos(n*theta) for n in range(1,101))
    energy_error=np.max(np.abs(gvar-g))
    assert energy_error<1e-12,energy_error
    direct_front_equilibrium_check(ss)
    # Check the scalar PV integral on a cosine.  Inserting u=z'-z and using
    # cos(k(z+u))-cos(kz)=cos(kz)(cos(ku)-1)-sin(kz)sin(ku),
    # the sine term is odd.  The remaining standard integral is evaluated
    # here, not assumed.
    kv=1.23
    cutoff=25.0
    si,ci=sici(kv*cutoff)
    finite=quad(lambda u:(np.cos(kv*u)-1)/u**2,0,cutoff,
                points=[0],epsabs=1e-11,limit=400)[0]
    tail=(np.cos(kv*cutoff)-1)/cutoff-kv*(np.pi/2-si)
    integ=2*(finite+tail)
    assert abs(integ+np.pi*kv)<1e-8,integ
    sgrid=np.linspace(-.5,.5,20001)
    vals=cr.kappas(sgrid)[2]
    j=np.argmax(vals)
    assert vals[j]<=r['partB']['kappa3_max']+1e-10
    assert abs(vals[j]-r['partB']['kappa3_max'])<1e-6
    assert abs(r['partB']['s_kappa3_max']-sgrid[j])<3e-4
    # Exactly sixteen values are present at each requested sample array.
    for key in ('f','kappa1','kappa2','kappa3'):
        assert len(r['partB'][key])==16
        assert np.all(np.isfinite(r['partB'][key]))
    print('front mean:',f.mean())
    print('max closed-form/series difference:',np.max(np.abs(f[:17]-f_series(ss[:17],3000))))
    print('equilibrium max error:',energy_error)
    print('cosine PV integral:',integ,'expected',-np.pi*kv)
    print('grid maximum kappa3:',vals[j],'at',sgrid[j])
    print('refined maximum:',r['partB']['kappa3_max'],'at',r['partB']['s_kappa3_max'])
    print('all checks passed')


if __name__=='__main__':main()

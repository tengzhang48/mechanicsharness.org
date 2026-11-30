"""Algebraic elasticity calculations used in method.md (no web/data inputs).

Run with python3.  This derives the plane-strain half-space impedance from
Navier's equations, verifies the crack-plane discontinuity operator, performs
the Wiener--Hopf series extraction, and evaluates the Irwin closure factor.
"""
import math
import numpy as np
from scipy.special import gamma
from scipy.integrate import quad


def impedance(nu=.3,mu=2.0,rho=3.0):
    """Return t=rho-independent matrix mapping surface u^+ to traction.

    Fourier wavevector is rho in the sagittal horizontal direction.  A
    decaying displacement is U(Y)=(a+bY)exp(-Y), Y=rho*y.  Substitution in
    Navier's equations gives d1=i*b_x-b_y=0 and the second polynomial
    equation printed below.  Eliminating b gives the surface impedance.
    """
    lam=2*mu*nu/(1-2*nu)
    L=lam+mu
    P=L+2*mu
    # Unknowns a_x,a_y,c=b_y.  Navier gives b_x=-i*c and
    # i*a_x-a_y = -(L+2*mu)/L*c.  Given a, c=L/(L+2*mu)*(a_y-i*a_x).
    def trac(a):
        ax,ay=a
        c=L/P*(ay-1j*ax)
        bx=-1j*c
        d0=-2*mu*c/L
        syx=rho*mu*(bx-ax+1j*ay)
        syy=rho*(2*mu*(c-ay)+lam*d0)
        return np.array([syx,syy])
    H=np.column_stack([trac(np.array([1+0j,0])),trac(np.array([0,1+0j]))])
    # For an opening/sliding crack jump, the common surface displacement is
    # eliminated by the zero shear/normal face traction, respectively.  This
    # is the Schur complement of H.  The jump is 2*u^+, giving H_eff/2.
    Hyy=H[1,1]-H[1,0]*H[0,1]/H[0,0]
    Hxx=H[0,0]-H[0,1]*H[1,0]/H[1,1]
    Ceff=np.diag([-Hxx/2,-Hyy/2])
    return H,Ceff


def weight_extraction(kappa=2.7):
    """Print WH asymptotics and obtain beta/kappa=1/2.

    The half-sided weight transform is C/q_-, with q_-=(kappa+p)^(1/2).
    Its large-p expansion follows directly from the binomial series.
    The reference inverse-root and root traces have the same p^-1/2 and
    p^-3/2 terms as in method.md, with beta multiplying the latter.
    """
    # 1/sqrt(p+kappa) = p^-1/2 * [1-kappa/(2p)+3*kappa^2/(8p^2)+...].
    c1=-.5
    beta=-c1*kappa
    coeffs={'c1_p^-1':c1,'c2_p^-2':3/8,'beta/kappa':beta/kappa}
    return coeffs


def trace_transform_checks(B=1.7,p=2.3):
    """Directly evaluate the two one-sided Laplace/Fourier trace transforms."""
    vals=[]
    for alpha,amplitude in ((.5,B),(-.5,-B/2)):
        numerical=quad(lambda t:amplitude*t**alpha*np.exp(-p*t),0,np.inf,
                       epsabs=2e-11,epsrel=2e-11,limit=200)[0]
        analytic=amplitude*gamma(alpha+1)*p**(-alpha-1)
        assert abs(numerical-analytic)<1e-11
        vals.append((numerical,analytic))
    W,Wx=vals
    assert abs(W[1]-B*np.sqrt(np.pi)/2*p**(-1.5))<1e-13
    assert abs(Wx[1]+B*np.sqrt(np.pi)/2*p**(-.5))<1e-13
    return vals


def transverse_impedance(mu=2.,rho=3.):
    """Derive the antiplane channel from u=B exp(i*rho*X-rho*y)."""
    # sigma_yz/mu = du_z/dy = -rho*B at the surface; d_z=2*B.
    traction=-mu*rho
    return -traction/2  # positive stiffness multiplying the jump


def closure_factor():
    """Crack-closure integral for general mixed-mode loading.

    The near-tip displacement jumps are
      du_{y,x}=(kappa+1)/mu*K_{1,2}*sqrt(r/(2*pi)),
      du_z=4/mu*K_3*sqrt(r/(2*pi)),
    and the ahead tractions are K_alpha/sqrt(2*pi*r).  The energy release is
    1/(2*Delta) times the traction-jump closure work over 0..Delta.
    """
    # Let r=Delta*sin(theta)^2.  The required integral is
    # int_0^Delta sqrt((Delta-r)/r) dr = Delta*int sin -> pi*Delta/2.
    theta=np.linspace(0,np.pi/2,2000001)
    r=np.sin(theta)**2
    integ=np.trapz(2*np.cos(theta)**2,theta)
    assert abs(integ-np.pi/2)<1e-10
    # A factor c*K^2/(2*pi)*int / (2*Delta) = c*K^2/8.
    return integ


def angular_displacements(theta, kappa_plane):
    """The two separated plane-strain r^(1/2) angular vector functions."""
    c=np.cos(theta/2); s=np.sin(theta/2)
    UI=np.array([c*(kappa_plane-1+2*s*s),
                 s*(kappa_plane+1-2*c*c)])
    UII=np.array([s*(kappa_plane+1+2*c*c),
                  -c*(kappa_plane-1-2*s*s)])
    return UI,UII


def tip_displacement(x,y,mode,K=1.3,mu=2.,nu=.3):
    r=np.hypot(x,y); th=np.arctan2(y,x)
    pref=K*np.sqrt(r/(2*np.pi))
    if mode=='III':
        return np.array([2/mu*pref*np.sin(th/2)])
    U=angular_displacements(th,3-4*nu)[0 if mode=='I' else 1]
    return pref/(2*mu)*U


def derivative_checks():
    """Numerically differentiate the separated angular fields."""
    nu=.3;mu=2.;lam=2*mu*nu/(1-2*nu);h=2e-4
    def derivs(mode,x,y):
        def vals(dx,dy):
            return [tip_displacement(x+j*h*dx,y+j*h*dy,mode,mu=mu,nu=nu) for j in (-2,-1,1,2)]
        def first(dx,dy):
            v=vals(dx,dy)
            return (v[0]-8*v[1]+8*v[2]-v[3])/(12*h)
        def second(dx,dy):
            f0=tip_displacement(x,y,mode,mu=mu,nu=nu);v=vals(dx,dy)
            return (-v[0]+16*v[1]-30*f0+16*v[2]-v[3])/(12*h*h)
        ux,uy=first(1,0),first(0,1)
        uxx,uyy=second(1,0),second(0,1)
        uxy=(tip_displacement(x+h,y+h,mode,mu=mu,nu=nu)-tip_displacement(x+h,y-h,mode,mu=mu,nu=nu)-tip_displacement(x-h,y+h,mode,mu=mu,nu=nu)+tip_displacement(x-h,y-h,mode,mu=mu,nu=nu))/(4*h*h)
        return ux,uy,uxx,uyy,uxy
    for mode in ('I','II'):
        for th in (.3,1.2,2.4):
            x=.4*np.cos(th);y=.4*np.sin(th)
            ux,uy,uxx,uyy,uxy=derivs(mode,x,y)
            divgrad=np.array([uxx[0]+uxy[1],uxy[0]+uyy[1]])
            residual=mu*(uxx+uyy)+(lam+mu)*divgrad
            assert np.max(np.abs(residual))<2e-6,(mode,th,residual)
        # Ahead traction on theta=0 and its singular normalization.
        r=.4;ux,uy,*_=derivs(mode,r,0.)
        div=ux[0]+uy[1]
        syx=mu*(uy[0]+ux[1]);syy=lam*div+2*mu*uy[1]
        target=1.3/np.sqrt(2*np.pi*r)
        if mode=='I':
            assert abs(syx)<2e-6 and abs(syy-target)<2e-6,(syx,syy,target)
        else:
            assert abs(syy)<2e-6 and abs(syx-target)<2e-6,(syx,syy,target)
    for th in (.3,1.2,2.4):
        x=.4*np.cos(th);y=.4*np.sin(th)
        ux,uy,uxx,uyy,uxy=derivs('III',x,y)
        assert np.max(np.abs(uxx+uyy))<2e-6
    ux,uy,*_=derivs('III',.4,0.)
    assert abs(mu*uy[0]-1.3/np.sqrt(2*np.pi*.4))<2e-6
    return True


def check_tip_angular_fields():
    """Check the separated near-tip fields using exact trigonometric values.

    For mode I/II, the r^1/2 angular functions in method.md are evaluated at
    the two faces.  For mode III the PDE and stress are checked analytically.
    The finite-domain square-root derivatives have already been checked by
    the independent crack solutions, so only the face coefficients enter G.
    """
    nu=.3; kappa_plane=3-4*nu
    UIp,UIIp=angular_displacements(np.pi,kappa_plane)
    UIm,UIIm=angular_displacements(-np.pi,kappa_plane)
    assert abs(UIp[1]-(kappa_plane+1))<1e-12
    assert abs(UIm[1]+(kappa_plane+1))<1e-12
    assert abs(UIIp[0]-(kappa_plane+1))<1e-12
    assert abs(UIIm[0]+(kappa_plane+1))<1e-12
    # On theta=+pi, mode I has u_y=(kappa+1)/(2mu)*KI*sqrt(r/(2pi));
    # on theta=-pi it has the negative value.  The jump coefficient is
    # therefore (kappa+1)/mu.  The Irwin factor is that coefficient divided
    # by 8 from closure_factor().
    mu=7.0
    G_over_K2_mode12=(kappa_plane+1)/(8*mu)
    assert abs(G_over_K2_mode12-(1-nu**2)/(2*(1+nu)*mu))<1e-14
    # E=2(1+nu)mu; G3=K3^2/(2mu).
    G_over_K2_mode3=1/(2*mu)
    assert abs(G_over_K2_mode3-2*(1+nu)/(2*2*(1+nu)*mu))<1e-14
    return G_over_K2_mode12,G_over_K2_mode3


if __name__=='__main__':
    H,C=impedance()
    print('Half-space sagittal traction/displacement matrix H=')
    print(H)
    print('Crack discontinuity matrix after eliminating the common field:')
    print(C)
    print('real expected diagonal (in-plane sliding/opening):',
          2*3/(2*(1-.3))*np.ones(2))
    assert np.max(np.abs(C-2*3/(2*(1-.3))*np.eye(2)))<1e-12
    # Construct C_s from its sagittal and transverse eigenchannels.
    mu=2.; rho=3.; nu=.3
    sagittal=mu*rho/(2*(1-nu)); transverse=mu*rho/2
    for angle in (0,.2,.7,1.2):
        v=np.array([np.cos(angle),np.sin(angle)])
        R=np.array([[v[0],-v[1]],[v[1],v[0]]])
        Cc=R@np.diag([sagittal,transverse])@R.T
        formula=mu*rho/2*(np.eye(2)+nu/(1-nu)*np.outer(v,v))
        assert np.max(np.abs(Cc-formula))<1e-12
        det_expected=mu**2*rho**2/(4*(1-nu))
        assert abs(np.linalg.det(Cc)-det_expected)<1e-10
    assert abs(transverse_impedance(mu,rho)-mu*rho/2)<1e-12
    full_det=(mu*rho/(2*(1-nu)))**2*(mu*rho/2)
    assert abs(full_det-(mu*rho/(2*(1-nu)))*np.linalg.det(Cc))<1e-10
    print('Rotated sliding operator, transverse impedance, and determinant checks passed.')
    print('Wiener-Hopf expansion:',weight_extraction())
    print('Direct trace transforms (numeric, Gamma):',trace_transform_checks())
    closure_factor()
    print('Angular-field Navier and traction derivative checks:',derivative_checks())
    print('Closure integral: pi/2; Irwin factors per K^2:',check_tip_angular_fields())
    print('All algebraic elasticity checks passed.')

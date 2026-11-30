# Method

## 1. First-order response to a front perturbation

All calculations use linear elasticity in the infinite body and retain only terms linear in the front perturbation.  I used the Fourier traction/displacement-discontinuity formulation of a planar crack.  If `p` and `k` are Fourier variables conjugate to `x` and `z`, its symbol contains
\[
h=\sqrt{p^2+k^2},\qquad \alpha=\frac{\nu}{1-\nu},\qquad
N=h^2I+\alpha(p,k)^T(p,k),
\]
with normal-opening stiffness proportional to \(h/(1-\nu)\), transverse-slip stiffness proportional to \(h\), and the in-plane shear block proportional to \(N/h\).  Wiener--Hopf factorization \(h=h_+h_-\), followed by expansion about the straight-front square-root opening profile, gives the nonlocal response.  In real space it is convenient to define
\[
(\mathcal L a)(z)=\frac{1}{2\pi}\,\operatorname{PV}\int_{-\infty}^{\infty}
 \frac{a(z')-a(z)}{(z'-z)^2}\,dz',
\qquad \widehat{\mathcal L a}=-\frac{|k|}{2}\hat a .
\]

Writing \(\beta=K_2^0/K_1^0=0.6\) and \(\rho=K_3^0/K_1^0=0.8\), the resulting first-order factors are
\[
\begin{aligned}
K_1-K_1^0 &= K_1^0\mathcal L a,\\
K_2-K_2^0 &= d_2K_2^0\mathcal L a+b_2K_3^0a_{,z},\\
K_3-K_3^0 &= d_3K_3^0\mathcal L a+b_3K_2^0a_{,z},
\end{aligned}
\]
where, for \(\nu=0.3\),
\[
\begin{array}{lll}
d_2=\dfrac{2-3\nu}{2-\nu}=\dfrac{11}{17}=0.6470588235294, &
d_3=\dfrac{2+\nu}{2-\nu}=\dfrac{23}{17}=1.3529411764706,\\[6pt]
b_2=\dfrac{\nu}{(2-\nu)(1-\nu)}-1=-\dfrac{89}{119}=-0.7478991596639, &
b_3=1+\dfrac{\nu(1-\nu)}{2-\nu}=\dfrac{191}{170}=1.1235294117647.
\end{array}
\]
The derivative terms include rotation of the fixed global `x,z` shears into the local front basis \(n,t\): these rotations contribute \(-K_3^0a_{,z}\) to `K2` and \(+K_2^0a_{,z}\) to `K3`.  As a limiting check, at \(\nu=0\) the nonlocal coefficients become \(d_2=d_3=1\), and the response is just the scalar operator plus these local rotations.

## 2. Part A

For \(a=A\cos(kz)\), \(k=2\pi/\lambda\),
\[
\mathcal L a=-\pi(A/\lambda)\cos kz,\qquad
a_{,z}=-2\pi(A/\lambda)\sin kz.
\]
Substitution gives
\[
\begin{array}{lll}
C_1=-\pi, & C_2=-\pi\beta d_2=-33\pi/85, & C_3=-\pi\rho d_3=-92\pi/85,\\
S_1=0, & S_2=-2\pi\rho b_2, & S_3=-2\pi\beta b_3.
\end{array}
\]

For the energy release rate, define
\[
r=\frac{1}{1-\nu},\qquad
D=1+\beta^2+r\rho^2=\frac{398}{175},
\]
so that \(G^0=K_1^{0\,2}(1-\nu^2)D/E\).  Then
\[
C_G=\frac{2(C_1+\beta C_2+r\rho C_3)}{D},\qquad
S_G=\frac{2(\beta S_2+r\rho S_3)}{D}.
\]
This direct evaluation of Irwin's relation is what is reported in `results.json`.

## 3. Part B

At zeroth order, \(G^0=\Gamma_0\), hence
\[
\boxed{\mathtt{K10\_scaled}=D^{-1/2}=0.6630976492661631.}
\]

For the first-order front write
\[
\mathcal L a=\epsilon\lambda\,L f,\qquad
\widehat{Lf}_n=-\pi|n|\hat f_n ,
\]
where `L` is the periodic version of the normalized nonlocal operator.  The stress-factor perturbations are
\[
\kappa_1=Lf,\qquad
\kappa_2=\beta d_2Lf+\rho b_2f',\qquad
\kappa_3=\rho d_3Lf+\beta b_3f'.
\]
Consequently the equilibrium condition \(g+\delta G/G^0=0\) becomes
\[
0=g+\frac{2}{D}(N_cLf+N_df'),
\]
with
\[
N_c=1+\beta^2d_2+r\rho^2d_3=\frac{7348}{2975},\qquad
N_d=\beta\rho(b_2+rb_3)=\frac{72}{175}.
\]
Set
\[
M=\frac{N_c}{D}=\frac{3674}{3383}=1.0860183269287615,\qquad
h=\frac{2N_d}{N_c}=\frac{612}{1837}=0.33315187806205765.
\]
Since \(g(s)=2\sum_{n\ge1}q^n\cos(2\pi ns)\), solving harmonic by harmonic and setting the mean of `f` to zero gives, for \(n>0\),
\[
\hat f_n=\frac{q^n}{2\pi nM(1-ih)}.
\]
The closed-form summations used for the output are
\[
w=qe^{2\pi is},\qquad S=\frac{w}{(1-w)(1-ih)},
\]
\[
f=\frac{1}{\pi M}\operatorname{Re}\!\left[-\frac{\log(1-w)}{1-ih}\right],
\qquad f'=-\frac{2}{M}\operatorname{Im}S,
\qquad Lf=-\frac{1}{M}\operatorname{Re}S.
\]
These expressions directly give `f` and all three `kappa` lists.  Stationary points of `f` and `kappa3` were located with `scipy.optimize.brentq` applied to their analytic derivatives.  The front reaches
\[
f_{\max}=0.19000704238190\quad(s=-0.02592402906017),
\qquad
f_{\min}=-0.11411162494704\quad(s=0.42355963264615),
\]
giving `front_peak_to_peak = 0.30411866732894566`.  The global maximum of \(\kappa_3\) is \(0.583811351283195\) at \(s=-0.26967465693861636\).

## 4. Code and checks

`solve.py` generates `results.json`; its output is saved in `checks.txt`.  The following checks passed:

- exact rational checks of all energy and equilibrium normalization coefficients;
- direct Part-A energy coefficients checked against the compact expressions \(C_G=-2\pi M\) and \(S_G=-2\pi Mh\);
- maximum first-order residual in \(g+\delta G/G^0=0\): \(1.332\times10^{-15}\) on 4096 points;
- closed-form front versus a direct 96-harmonic Fourier sum: maximum difference \(2.22\times10^{-16}\);
- mean of `f` over 200,000 equally spaced periodic points: \(1.14\times10^{-18}\);
- dense-grid front peak-to-peak and \(\kappa_3\) maximum agree with the stationary-point values to better than \(3\times10^{-11}\);
- \(D\,\mathtt{K10\_scaled}^2=1\) to machine precision.

Only the requested first-order asymptotic problem was solved.  Terms of order \((A/\lambda)^2\) in Part A and \(\epsilon^2\) in Part B were not computed, and no full-field finite-element/BEM simulation or comparison with an external reference was performed.

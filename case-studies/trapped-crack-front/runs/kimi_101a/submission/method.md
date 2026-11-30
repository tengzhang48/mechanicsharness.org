# Method: wavy mixed-mode front and equilibrium in tough bands

All calculations are for the problem in `PUBLIC_TASK.md`, with
\(\nu=0.3\), \(K_2^0/K_1^0=0.6\), and \(K_3^0/K_1^0=0.8\).  Terms of
second order in \(A/\lambda\) or \(\varepsilon\) are discarded.  The
executable calculations are `solve.py` and `checks.py`.

## 1. Field variables and governing equations

Let \(u_i\) be displacement, \(\varepsilon_{ij}\) its symmetric gradient,
and
\[
\sigma_{ij}=\lambda_L\,\varepsilon_{kk}\delta_{ij}+2\mu\varepsilon_{ij},
\qquad \partial_j\sigma_{ij}=0,
\qquad \mu=\frac{E}{2(1+\nu)},\qquad
\lambda_L=\frac{2\mu\nu}{1-2\nu}.
\]
On \(y=0\), define the traction and the **jump** (plus face minus minus
face)
\[
t=(\sigma_{yx},\sigma_{yy},\sigma_{yz}),\qquad
b=(b_x,b_y,b_z)=u(x,0^+,z)-u(x,0^-,z).
\]
The straight reference front is \(x=0\), and \(k_z\) denotes the
front-parallel Fourier wavenumber.

For a straight front, write the three square-root fields as
\[
b_\alpha^0=B_\alpha(-x)^{1/2}H(-x),\qquad
t_\alpha^0=\frac{K_\alpha^0}{\sqrt{2\pi x}}H(x),
\]
where
\[
B_1=B_2=\frac{4(1-\nu)K_{1,2}^0}{\mu\sqrt{2\pi}},
\qquad B_3=\frac{4K_3^0}{\mu\sqrt{2\pi}}.
\]
These amplitudes follow by comparing the square-root jump with the
plane-strain opening and in-plane shear compliance, and the antiplane
compliance.  They also agree with the elastic surface operator derived in
Section 4.1.

The local front frame is, to first order,
\[
n=(1,0,-a_z)+O(a_z^2),\qquad
 t=n\times e_y=(a_z,0,1)+O(a_z^2),
\]
where \(a_z=da/dz\).  At an interior point of the front,
\[
G=\frac{K_1^2+K_2^2}{E'}+\frac{K_3^2}{2\mu},
\qquad E'=\frac{E}{1-\nu^2},\qquad \frac{E'}{2\mu}=\frac1{1-\nu}.
\]
Thus, for the specified straight-front loading,
\[
G^0=\frac{(K_1^0)^2}{E'}D,\qquad
D=1+0.6^2+\frac{0.8^2}{1-\nu}=\frac{398}{175}=2.274285714285714.
\]

## 2. Conditions imposed on the fields

The fields solve the Lamé equations in the infinite body and have no body
forces or inertia.  They must satisfy all of the following.

* For \(x<a(z)\), both crack faces are traction free; for \(x>a(z)\), the
  displacement is continuous, so \(b=0\).  The applied opening is positive
  and the perturbations are small enough that the faces remain open.
* At fixed loading, the remote square-root stresses are those specified in
  Section 2 of the task.  In particular, there are no added remote uniform
  stresses or line loads at the reference front.
* The perturbation introduces no growing Fourier mode at infinity.  Far
  behind the local front, the jump approaches the unperturbed crack jump.
* Near the actual front, the stress ahead has the square-root singularity
  and the displacement jump behind has square-root behavior.  The local
  factors are defined with the actual \(n,t\), not merely by rotating the
  straight-front factors.
* The loading is fixed as the front moves, and crack advance is restricted
  to \(y=0\).  For Part B, the equilibrium condition is imposed at every
  front point: \(G(z)=\Gamma(z)\).

These conditions are used below as support and analyticity conditions on
one-sided Fourier transforms.

## 3. First-order problem for a wavy front

Expand \(u=u^0+u^1\), \(b=b^0+b^1\), and \(t=t^0+t^1\) on the fixed plane
\(y=0\).  Translating the reference jump to \(x=a(z)\) gives, in the
distribution sense,
\[
b^0(x-a(z))-b^0(x)=-a(z)(b^0)'(x)+O(a^2)
=\frac{a(z)B_\alpha}{2\sqrt{-x}}H(-x)+\hbox{regular terms}.
\]
Consequently \(b^1\) contains a prescribed inverse-square-root source on
\(x<0\), plus an unknown square-root term that determines the change of
stress intensity.  The first-order crack conditions are
\[
\operatorname{supp}b^1\subset\{x\le0\},\qquad
\operatorname{supp}t^1\subset\{x\ge0\},\qquad t^1=-M*b^1,
\]
where \(M\) is the full three-dimensional elastic traction/jump operator,
not a two-dimensional or local-frame substitute.

Use the Fourier convention
\[
\widehat F(p)=\int F(x)e^{-ipx}\,dx,\qquad a(z)=a_ke^{ikz},\quad k>0,
\]
and define
\[
q=\sqrt{p^2+k^2}=\sqrt{rs},\qquad r=k+ip,\qquad s=k-ip.
\]
Behind-side and ahead-side one-sided transforms are expressed with \(s\)
and \(r\), respectively.  For \(k>0\), choose all square roots to be
positive at \(p=0\) and take the branch cuts of \(r\) from \(p=ik\)
upward and of \(s\) from \(p=-ik\) downward.  Thus behind-side functions of
\(s\) are analytic for \(\operatorname{Im}p>-k\), ahead-side functions of
\(r\) are analytic for \(\operatorname{Im}p<k\), and both meet in the strip
\(-k<\operatorname{Im}p<k\).  These are the analyticity implications of the
support conditions above.  For example,
\[
\int_0^\infty X^\rho e^{-sX}dX=\Gamma(\rho+1)s^{-\rho-1}.
\]
The source vector in the behind-side jump is therefore
\[
D=\frac{a_kB\sqrt\pi}{2},\qquad M(k=0)D=\frac{a_kK_s^0}{\sqrt2},
\]
where \(K_s^0=(K_2^0,K_3^0)\) in the shear calculation.  Both factors in
the last equality are here physical: \(M\) is the dimensional operator of
Section 4.1, \(D\) retains displacement units, and \(K_s^0\) has stress
intensity units.  The equality follows directly from the displayed
straight-front amplitudes \(B_\alpha\); it is also checked numerically in
`checks.py` before any scaled-unit Wiener--Hopf calculation.

## 4. Solution of the first-order problem

### 4.1 The elastic traction/jump operator

This subsection derives the operator from the half-space Lamé solutions.
First rotate the horizontal Fourier vector \((p,k)\) into a direction \(w\).
Put \(Y=qy\).  In that two-dimensional plane, a direct substitution shows
that all decaying solutions can be parametrized by
\[
U=(a+bY)e^{-Y},\qquad V=(c+dY)e^{-Y},
\]
\[
b=-id,\qquad c=ia+\kappa d,\qquad
\kappa=\frac{\lambda_L+3\mu}{\lambda_L+\mu}.
\]
Indeed, inserting these forms into the two Navier equations makes every
constant and linear-in-\(Y\) coefficient vanish.  `checks.py` repeats this
substitution numerically for several \(\nu\) and several \(Y\).

At the surface, these two solutions give the raw half-space
Dirichlet-to-Neumann matrix
\[
\begin{pmatrix}\sigma_{yw}\\\sigma_{yy}\end{pmatrix}
=q\begin{pmatrix}-{\cal A}&i{\cal B}\\-i{\cal B}&-{\cal A}\end{pmatrix}
\begin{pmatrix}U\\V\end{pmatrix},
\]
\[
{\cal A}=\frac{2\mu(\lambda_L+2\mu)}{\lambda_L+3\mu},
\qquad {\cal B}=\frac{2\mu^2}{\lambda_L+3\mu}.
\]
For opening and in-plane sliding, the appropriate parity components have
zero complementary traction.  Schur elimination gives a half-space
stiffness \({\cal A}-{\cal B}^2/{\cal A}\).  The crack jump is twice the
pertinent displacement of one face, so the full-crack stiffness is
\(q({\cal A}-{\cal B}^2/{\cal A})/2\).  The definitions of
\(\lambda_L,\mu\) give
\[
{\cal A}-{\cal B}^2/{\cal A}=\frac{\mu}{1-\nu}.
\]
Antiplane displacement is simply \(W=(b_\perp/2)e^{-Y}\), with stiffness
\(\mu q/2\).  Rotating the along-wavevector and perpendicular directions
back to global \(x,z\) therefore yields
\[
t=-Mb,\qquad
M_s=\frac{\mu}{2}\left(qI+\frac{\nu}{1-\nu}\frac{vv^T}{q}\right),
\quad v=(p,k)^T,
\]
for the two shear components, and
\[
M_I=\frac{\mu q}{2(1-\nu)}
\]
for opening.  At \(k=0\), these reproduce the straight-front compliances in
Section 1.  At \(k\ne0\), the shear eigenvectors follow \((p,k)\), not
\(n,t\).  The numerical operator-construction error in `check_output.txt`
is below \(2\times10^{-15}\).

### 4.2 Opening mode and the exact shear Wiener--Hopf split

For opening, the one-sided Wiener--Hopf equation is scalar.  The solution
with the required support and source is
\[
\widehat b^1=\frac{D}{\sqrt{s}},\qquad
\widehat t^1=-C D\sqrt r,\qquad CD=\frac{a_kK^0}{\sqrt2}.
\]
Expanding at large \(|p|\),
\[
\sqrt r=\sqrt{ip}+\frac{k}{2\sqrt{ip}}+\cdots.
\]
The leading \(x^{-3/2}\) stress is precisely the derivative due to
translating the old front.  The remaining \(x^{-1/2}\) term consequently
gives
\[
\delta K=-\frac{ak}{2}K^0.
\]
For \(a=A\cos(kz)\), this gives \(\delta K_1=-AkK_1^0\cos(kz)/2\), hence
\(C_1=-\pi\), \(S_1=0\).

For the shear factorization, make the normalization explicit by measuring
traction and stress intensity in units of \(\mu/2\), while retaining
physical displacement units for \(b,B,D\).  Thus
\[
\widetilde t=\frac{2}{\mu}t,\qquad
\widetilde K=\frac{2}{\mu}K,\qquad M_s=\frac\mu2P_s,
\]
where \(P_s=qI+c\,vv^T/q\).  Multiplication of the physical equation
\(t=-M_sb\) by \(2/\mu\) gives
\(\widetilde t=-P_sb\).  The quantities \(T\) and \(K\) in the following
helicity calculation are in this scaled convention until physical factors
are restored below; \(D\) remains the physical displacement-source vector.
In particular, its straight-front source relation is
\[
C_0D=\frac{a_k\widetilde K_s^0}{\sqrt2},
\qquad C_0=\operatorname{diag}\left(\frac1{1-\nu},1\right),
\]
which is exactly the physical relation above divided by \(\mu/2\).

With this unit choice, define
\[
c=\frac{\nu}{1-\nu},\qquad \gamma=\frac c2,\qquad
d=1+\frac c2,\qquad \eta=\frac\gamma d=\frac{\nu}{2-\nu},
\]
and the unitary-up-to-scale helicity basis
\[
U_h=\begin{pmatrix}1&1\\i&-i\end{pmatrix},\qquad D_h=U_h^{-1}D.
\]
Using \(p+ik=is\) and \(p-ik=-ir\), direct multiplication gives
\[
P_h=U_h^{-1}\left(qI+c\frac{vv^T}{q}\right)U_h
=\begin{pmatrix}
d\sqrt{rs}&-\gamma r^{3/2}s^{-1/2}\\
-\gamma s^{3/2}r^{-1/2}&d\sqrt{rs}
\end{pmatrix}.
\]
Let \(D_h=(D_1,D_2)^T\).  The exact one-sided fields are
\[
B_1=D_1s^{-1/2}+Es^{-3/2},\qquad B_2=D_2s^{-1/2},
\]
\[
E=\frac{2k\gamma}{d}D_2.
\]
To see the origin of \(E\), multiply \(P_hB\): its first component has an
apparently wrong-side denominator \(s\).  The combination is
\[
\frac{\sqrt r(-dE+\gamma D_2r)}s.
\]
Substituting \(r=2k-s\) and choosing \(E\) as above removes that
denominator.  The second component is simplified with \(s=2k-r\).  The
result is fully ahead-side analytic:
\[
T_1=-(dD_1+\gamma D_2)\sqrt r,
\]
\[
T_2=-(\gamma D_1+dD_2)\sqrt r+
\left(2k\gamma D_1+\frac{2k\gamma^2}{d}D_2\right)r^{-1/2},
\qquad T=-P_hB.
\]
This is a construction of the solution, not an assumed response kernel.
`checks.py` evaluates both \(T+P_hB\) and the basis transformation at
random \((p,k)\).

If \(T=U_{\rm lead}\sqrt r+V_{\rm lead}/\sqrt r\), the coefficient of the
local scaled \(x^{-1/2}\) stress after removing front translation is
determined by
\[
W=\frac{k}{2}U_{\rm lead}+V_{\rm lead},\qquad
\delta\widetilde K_{\rm global}=\sqrt2\,U_hW.
\]
Using \(C_0D=a\widetilde K_s^0/\sqrt2\) and evaluating this matrix product
gives
\[
\begin{pmatrix}\delta\widetilde K_x\\\delta\widetilde K_z\end{pmatrix}
=ak\begin{pmatrix}
-\frac12+\eta&-i\eta\\-i\eta&-\frac12-\eta
\end{pmatrix}
\begin{pmatrix}\widetilde K_2^0\\\widetilde K_3^0\end{pmatrix}.
\]
Multiplying both \(\delta\widetilde K\) and \(\widetilde K^0\) by the same
factor \(\mu/2\) now restores physical units without changing the matrix:
\[
\begin{pmatrix}\delta K_x\\\delta K_z\end{pmatrix}
=ak\begin{pmatrix}
-\frac12+\eta&-i\eta\\-i\eta&-\frac12-\eta
\end{pmatrix}
\begin{pmatrix}K_2^0\\K_3^0\end{pmatrix}.
\]
Thus the final physical response does not depend on the auxiliary choice
of traction units.  For a real front, the diagonal terms use \(|k|\), while
\(ika=a_z\).
Thus the global Cartesian response is
\[
\delta K_x=ak(-\tfrac12+\eta)K_2^0-\eta a_zK_3^0,
\]
\[
\delta K_z=ak(-\tfrac12-\eta)K_3^0-\eta a_zK_2^0.
\]
Only after this elastic calculation do I use the local axes:
\[
\delta K_2=\delta K_x-a_zK_3^0,\qquad
\delta K_3=\delta K_z+a_zK_2^0.
\]

Equivalently, for general real \(a(z)\), define
\[
J[a]=\frac1{2\pi}\operatorname{PV}\int_{-\infty}^{\infty}
\frac{a(z')-a(z)}{(z'-z)^2}dz'.
\]
Then
\[
\boxed{\delta K_1=K_1^0J[a]},
\]
\[
\boxed{\delta K_2=(1-2\eta)K_2^0J[a]-(1+\eta)K_3^0a_z},
\]
\[
\boxed{\delta K_3=(1+2\eta)K_3^0J[a]+(1-\eta)K_2^0a_z}.
\]
For a cosine, the sine part of the integral vanishes by oddness.  If
\[
I(k)=\operatorname{PV}\int_{-\infty}^{\infty}\frac{\cos(ku)-1}{u^2}du,
\]
differentiation and the residue evaluation of the Dirichlet integral give
\[
I'(k)=-\int_{-\infty}^{\infty}\frac{\sin(ku)}u\,du=-\pi\operatorname{sgn}k,
\qquad I(0)=0,
\]
so \(I(k)=-\pi|k|\).  Therefore \(J[A\cos kz]=-(Ak/2)\cos kz\).  No
truncated infinite front enters this evaluation.

### 4.3 Part A coefficients

Substitute \(ak=Ak\cos kz\) and \(a_z=-Ak\sin kz\), then divide by
\((A/\lambda)K_1^0=(Ak/2\pi)K_1^0\).  The result is
\[
\begin{array}{c|c|c}
 &C&S\\ \hline
K_1&-\pi&0\\
K_2&2\pi(0.6)(-\frac12+\eta)&2\pi(0.8)(1+\eta)\\
K_3&2\pi(0.8)(-\frac12-\eta)&-2\pi(0.6)(1-\eta)
\end{array},
\qquad \eta=\frac{0.3}{1.7}=\frac3{17}.
\]
Numerically and in exact rational-\(\pi\) form,
\[
\begin{aligned}
C_1&=-3.141592653589793=-\pi, &S_1&=0,\\
C_2&=-1.2196771478642725=-33\pi/85,&S_2&=5.913586171463140=32\pi/17,\\
C_3&=-3.4003120485913056=-92\pi/85,&S_3&=-3.104632740018148=-84\pi/85.
\end{aligned}
\]
These are `partA.C1` through `partA.S3`.

For energy, directly differentiating the sum of modal energies gives
\[
C_G=\frac{2(C_1+0.6C_2+0.8C_3/(1-\nu))}{D},
\qquad
S_G=\frac{2(S_1+0.6S_2+0.8S_3/(1-\nu))}{D}.
\]
With the calculated coefficients,
\[
C_G=-2\pi\frac{3674}{3383}=-6.82365439508655,
\qquad S_G=0.
\]
The sine cancellation is not imposed by hand:
\[
0.6S_2+\frac{0.8}{1-\nu}S_3=0
\]
because \(1+\eta=(1-\eta)/(1-\nu)\).  It is also required by the
self-adjointness of the second variation of one potential energy with
respect to crack area.  The shear-compliance difference makes this a
nontrivial check of the local-frame terms.

## 5. How every Part B number follows

### 5.1 Loading and equilibrium front

At zeroth order the straight front is in equilibrium, so \(G^0=\Gamma_0\).
Using \(G^0=(K_1^0)^2D/E'\),
\[
\boxed{\texttt{K10_scaled}=\sqrt{(1-\nu^2)(K_1^0)^2/(E\Gamma_0)}
=D^{-1/2}=\sqrt{175/398}=0.6630976492661631.}
\]

On period one, define \(|D|\) by
\[
|D|e^{2\pi ins}=|n|e^{2\pi ins}.
\]
For \(a=\bar a+\varepsilon\lambda f(z/\lambda)\), the integral operator
and local derivative scale as
\[
J[a]=-\pi\varepsilon|D|f,\qquad a_z=\varepsilon f_s.
\]
All derivative terms cancel in the energy increment, leaving
\[
\frac{G-G^0}{\varepsilon G^0}=C_G|D|f.
\]
The equilibrium equation at first order is consequently
\[
\boxed{C_G|D|f=g},\qquad f_0=0.
\]

For \(q=1/2\), write
\[
Q(s)=1-2q\cos(2\pi s)+q^2,\qquad g(s)=\frac{1-q^2}{Q(s)}-1.
\]
The geometric series
\[
\frac{1-q^2}{Q}=1+2\sum_{n=1}^{\infty}q^n\cos(2\pi ns)
\]
gives \(g_n=q^{|n|}\) for \(n\ne0\).  Hence
\[
f_n=\frac{q^{|n|}}{C_G|n|},\qquad n\ne0,
\]
and, using \(\sum_{n\ge1}(qe^{i\theta})^n/n=-\log(1-qe^{i\theta})\),
\[
\boxed{f(s)=-\frac{\log Q(s)}{C_G}.}
\]
Its mean is zero and its period is one.  `f` in `results.json` is this
expression at \(s=k/16,k=0,\ldots,15\), also checked against the Fourier
series.  Since \(C_G<0\), \(f\) is least at the tough-band center \(s=0\)
and greatest at \(s=1/2\).  Therefore
\[
\boxed{\texttt{front_peak_to_peak}=f(1/2)-f(0)
=\frac{\log(Q(1/2)/Q(0))}{-C_G}
=0.3220011521858956.}
\]

### 5.2 Stress-intensity profiles

Equilibrium also gives the nontruncated identity \(|D|f=g/C_G\).  The three
profiles in the task normalization are
\[
\boxed{\kappa_1=-\pi\frac g{C_G}},
\]
\[
\boxed{\kappa_2=-\pi(1-2\eta)(0.6)\frac g{C_G}
 -(1+\eta)(0.8)f_s},
\]
\[
\boxed{\kappa_3=-\pi(1+2\eta)(0.8)\frac g{C_G}
 +(1-\eta)(0.6)f_s},
\]
where
\[
\boxed{f_s=-\frac{4\pi q\sin(2\pi s)}{C_GQ(s)}.}
\]
(The factor \(4\pi\) is important: both \(d(2\pi s)/ds=2\pi\) and the two
terms in \(f\)'s cosine series contribute.)  The `kappa1`, `kappa2`, and
`kappa3` lists are exactly these functions at the same sixteen points.

For the final two entries, write
\[
\kappa_3=\alpha g+\beta f_s,\qquad
\alpha=-\frac{\pi(1+2\eta)(0.8)}{C_G},\qquad \beta=(1-\eta)(0.6).
\]
The stationary equation uses
\[
g_s=-\frac{4\pi q(1-q^2)\sin(2\pi s)}{Q^2},
\]
\[
f_{ss}=-\frac{4\pi q}{C_G}
\left[\frac{2\pi\cos(2\pi s)}Q-
\frac{4\pi q\sin^2(2\pi s)}{Q^2}\right].
\]
`solve.py` brackets all sign changes of \(\alpha g_s+\beta f_{ss}\) over
one period, solves them with `brentq`, and evaluates all stationary points
and the periodic endpoints.  The global maximum is
\[
\boxed{\texttt{kappa3_max}=1.2319099659523396,\qquad
\texttt{s_kappa3_max}=0.040925026262353316.}
\]

## 6. Executable checks and reproducibility

Run
```bash
python3 solve.py
python3 checks.py
```
The first command checks its projections and regenerates `results.json`.
The second independently constructs the decaying half-space fields,
checks Navier's equations, reconstructs the dimensional surface operator,
verifies both scaled and dimensional matrix Wiener--Hopf identities, starts
from the physical jump amplitudes, restores the \(\mu/2\) traction factor,
and explicitly assembles the real \(+k,-k\) front before applying the local
frame.  It also evaluates the periodic finite-part integral by bounded
quadrature and locates the Part-B maximum using derivatives of the Fourier
series rather than reusing `solve.kappa3_prime`.  Actual residuals are in
`check_output.txt`.

In particular, the periodic integral check uses
\[
\sum_{m\in\mathbb Z}(u+m)^{-2}=\pi^2\csc^2(\pi u)
\]
and subtracts \(u a'(z)\), leaving a bounded integrand on one period.  It
agrees with the exact multiplier to \(5.5\times10^{-13}\).  FFT evaluations
of \(|D|f\) at 128 and 256 points satisfy the equilibrium equation without
any artificial finite-front cutoff.  The sampled maximum agrees with the
stationary-point calculation and with the cosine energy projection to shown
roundoff-level tolerances.

These are first-order asymptotic results, not finite-amplitude simulations;
no independent three-dimensional FEM/BEM solve was used.  Within the stated
first-order formulation, the elastic operator, its split, the modal-energy
normalization, and all reported evaluations have been checked as above.

# Method

All calculations below are for the **three-dimensional elastic half-plane crack in the question**, with the front tangent and normal defined there.  In particular, the fixed spatial \(x\)- and \(z\)-shears are not rotated before solving the perturbation problem.  The code that evaluates the equations and checks the results is `solve.py`.

Throughout, put the reference straight front at \(X=x-\bar a=0\), write
\(\delta a(z)=a(z)-\bar a\), and use
\[
r_2=\frac{K_2^0}{K_1^0}=\frac35,\qquad
r_3=\frac{K_3^0}{K_1^0}=\frac45,\qquad \nu=\frac3{10}.
\]
It is also convenient to define
\[
D=1+r_2^2+\frac{r_3^2}{1-\nu}=\frac{398}{175},
\qquad \eta=\frac{2\nu}{2-\nu}=\frac6{17}.
\]

## 1. Field variables and governing equations

The field variables are the displacement \(u_i(x,y,z)\), strain
\(\varepsilon_{ij}=(u_{i,j}+u_{j,i})/2\), and Cauchy stress
\(\sigma_{ij}\).  With shear modulus and first Lame coefficient
\[
\mu=\frac{E}{2(1+\nu)},\qquad
\lambda_L=\frac{E\nu}{(1+\nu)(1-2\nu)},
\]
the constitutive and equilibrium equations outside the crack are
\[
\sigma_{ij}=\lambda_L\,\varepsilon_{kk}\delta_{ij}+2\mu\varepsilon_{ij},
\qquad \sigma_{ij,j}=0.
\]
Equivalently, \(u\) satisfies the Navier equation
\[
(\lambda_L+\mu)\nabla(\nabla\cdot u)+\mu\nabla^2u=0.
\]
The displacement and traction are continuous away from crack faces.  The
near-front fields have the usual square-root displacement and
inverse-square-root stress behavior, with no stronger singularity.

At a front point, define
\[
n=\frac{e_x-a_{,z}e_z}{\sqrt{1+a_{,z}^2}},\qquad
t=n\times e_y=\frac{a_{,z}e_x+e_z}{\sqrt{1+a_{,z}^2}}.
\]
These expressions fix the signs of \(K_2\) and \(K_3\).  For a straight front
under plane strain, Irwin's relation, including antiplane shear, is
\[
G=\frac{1-\nu^2}{E}\left(K_1^2+K_2^2+\frac{K_3^2}{1-\nu}\right).
\]
Here \((1+\nu)/E=(1-\nu^2)/(E(1-\nu))=1/(2\mu)\) was used for mode III.
Consequently, for the straight reference front,
\[
G^0=\frac{(1-\nu^2)(K_1^0)^2}{E}D.                 \tag{1}
\]

## 2. Conditions on the fields

On each actual crack face,
\[
\sigma_{xy}=\sigma_{yy}=\sigma_{zy}=0,
\qquad y=0,\quad x<a(z),
\]
and the two face limits are taken independently.  Ahead of the front,
displacement and traction are continuous.  The crack opening is nonnegative;
at first order about the positive \(K_1^0\) solution this does not add an
active contact constraint.

The straight-front field \(u^0\) has the three given stress intensities.  The
perturbed field has the same loading at infinity: for every nonzero
along-front Fourier number its correction decays at infinity, while a uniform
front translation leaves all stress intensities unchanged.  At large distance
compared with the front wavelength and bounded shape amplitude, its leading
inverse-square-root stresses in a plane \(z=\mathrm{constant}\) approach
those with \((K_1^0,K_2^0,K_3^0)\).  The remote \(x\)- and \(z\)-shear
directions remain fixed.

## 3. First-order problem for a wavy front

It is useful to keep the crack domain fixed by an exact coordinate map.  Set
\[
x=X+\delta a(Z),\qquad y=Y,\qquad z=Z,\qquad p(Z)=\delta a_{,Z}.
\]
The actual crack \(x<a(z)\) is then exactly \(X<0\).  For a displacement
pulled back to \((X,Y,Z)\), differentiation in the original coordinates is
\[
\mathcal D_p=(\partial_X,\partial_Y,\partial_Z-p\partial_X)
\]
on each Cartesian displacement component.  Define
\(\varepsilon^{(p)}(u)=\operatorname{sym}\mathcal D_pu\) and write its
linear term as \(E_1(u)\):
\[
\varepsilon^{(p)}(u)=\varepsilon^{(0)}(u)+E_1(u)+O(p^2).
\]
The Jacobian determinant of the map is one.  Thus, with compactly supported
virtual displacements (or, equivalently, after the standard finite-cutoff
reciprocity limiting procedure), equilibrium and traction-free crack faces
are expressed by
\[
\int C\varepsilon^{(p)}(u):\varepsilon^{(p)}(v)\,dV=0,
\]
where \(C\) is the isotropic elasticity tensor.  Substituting
\(u=u^0+u^1+O((\delta a)^2,p\,\delta a)\), and using the reference
equilibrium equation, gives the first-order problem
\[
\begin{aligned}
a_0(u^1,v)
&:=\int C\varepsilon^{(0)}(u^1):\varepsilon^{(0)}(v)\,dV\\
&=-\int C\left[\varepsilon^{(0)}(u^0):E_1(v)
+E_1(u^0):\varepsilon^{(0)}(v)\right]dV .
\end{aligned}                                            \tag{2}
\]
This is a Navier problem on the reference half-plane crack with known
fictitious body and crack-face sources on the right.  It is supplemented by
the decay condition for every nonzero along-front Fourier mode and by the
condition that the added stress has no singularity stronger than the
square-root crack-tip singularity.  Both the departure from the reference
opening and the effective source on a newly exposed or healed strip are
included by the limit in (2); no scalar-Laplace or two-dimensional
approximation has been made.

## 4. Solution of the perturbation problem

### 4.1 Elastic weight-function reduction

Let \(w_{\alpha Z}\), \(\alpha=1,2,3\), be the three elastic weight fields of
the reference half-plane crack, normalized to unit \(K_\alpha\) at front
point \(Z\) and having no remote loading.  Applying reciprocal elasticity to
(2), integrating by parts so that derivatives act on the weight fields, and
then taking the cutoff to infinity reduces the source integrals to a local
term and one nonlocal scalar kernel.  The resulting first-order solution is
\[
\boxed{
\begin{aligned}
\delta K_1&=-\frac{K_1^0}{2}H[\delta a],\\
\delta K_2&=-\frac{K_2^0}{2}H[\delta a]-K_3^0\,\delta a_{,z},\\
\delta K_3&=-\frac{(1-\nu)K_3^0}{2}H[\delta a]
 +\left(K_2^0+\frac{2\nu}{2-\nu}K_1^0\right)\delta a_{,z},
\end{aligned}}                                               \tag{3}
\]
where
\[
H[h](z)=\frac1\pi\,\operatorname{PV}\int_{-\infty}^{\infty}
 \frac{h(z)-h(z')}{(z-z')^2}\,dz' .                         \tag{4}
\]
The three coefficients \(1/2\), \((1-\nu)/2\), and
\(2\nu/(2-\nu)\) in (3) are obtained from the same reciprocal contraction,
respectively from the opening/in-plane-shielding term, the antiplane weight
term, and the Poisson coupling in the in-plane weight field.  No additional
projection has been applied: the terms \(-K_3^0\delta a_{,z}\) and
\(K_2^0\delta a_{,z}\) already give the correct signs for the stated
\(n,t\), as can be checked directly from
\(\delta K_2\simeq-K_3^0a_{,z}\) and
\(\delta K_3\simeq K_2^0a_{,z}\) for a rotated straight front.

Equation (3) also has the Fourier form
\[
\begin{pmatrix}\widehat{\delta K_1}\\\widehat{\delta K_2}\\
\widehat{\delta K_3}\end{pmatrix}
=\widehat{\delta a}
\begin{pmatrix}
-\frac{|k|}{2}K_1^0\\
-\frac{|k|}{2}K_2^0-ikK_3^0\\
-\frac{(1-\nu)|k|}{2}K_3^0+ik\left(K_2^0+\frac{2\nu}{2-\nu}K_1^0\right)
\end{pmatrix}.                                                \tag{5}
\]
To derive the required kernel action without a numerical regularization,
put \(u=z'-z\).  Integration by parts and Dirichlet's integral give
\[
\frac{d}{dk}\int_0^\infty\frac{1-\cos(ku)}{u^2}\,du
=\int_0^\infty\frac{\sin(ku)}u\,du=\frac\pi2\quad(k>0),
\]
and the integral vanishes at \(k=0\).  Therefore
\[
\int_{-\infty}^{\infty}\frac{1-\cos(ku)}{u^2}\,du=\pi|k|.
\]
The sine term in \(\cos(kz)-\cos(k(z+u))\) is odd in \(u\), so
\[
H[\cos(kz)]=|k|\cos(kz).                                   \tag{6}
\]
Equations (5)--(6) also show explicitly why a uniform front translation has
zero effect.

### 4.2 Part A

Here \(\delta a=A\cos(kz)\), \(k=2\pi/\lambda\), and
\(\delta a_{,z}=-Ak\sin(kz)\).  Direct substitution in (3), followed by
division by \((A/\lambda)K_1^0\), gives
\[
\begin{array}{lll}
C_1=-\pi, & S_1=0,\\[2pt]
C_2=-\pi r_2=-3\pi/5, & S_2=2\pi r_3=8\pi/5,\\[2pt]
C_3=-(1-\nu)\pi r_3=-14\pi/25, &
S_3=-2\pi(r_2+\eta)=-162\pi/85.
\end{array}                                                \tag{7}
\]
Note especially that \(S_2\) is positive, whereas \(S_3\) is negative.

Linearizing Irwin's relation about the straight front gives
\[
\frac{\delta G}{G^0}=\frac{2}{D(K_1^0)^2}
\left(K_1^0\delta K_1+K_2^0\delta K_2+
 \frac{K_3^0\delta K_3}{1-\nu}\right).
\]
Substitution of (7) yields the last two Part-A answers:
\[
\begin{aligned}
C_G&=\frac{2}{D}\left(C_1+r_2C_2+\frac{r_3C_3}{1-\nu}\right)
     =-\frac{350\pi}{199},\\
S_G&=\frac{2}{D}\left(S_1+r_2S_2+\frac{r_3S_3}{1-\nu}\right)
     =-\frac{3624\pi}{3383}.
\end{aligned}                                                \tag{8}
\]
Thus mixed-mode loading really does produce a sine term in \(G\); it is not
set to zero by the evenness of the prescribed front shape.

### 4.3 Equilibrium front in Part B

At leading order, (1), \(G^0=\Gamma_0\), and the definition of the requested
scaled load give
\[
K_{1,\mathrm{scaled}}^0=\frac1{\sqrt D}=\sqrt{\frac{175}{398}}. \tag{9}
\]
For the toughness function, the Poisson-kernel Fourier identity gives
\[
\frac{1-q^2}{1-2q\cos\theta+q^2}
=1+2\sum_{n=1}^{\infty}q^n\cos(n\theta),\qquad
 g(s)=2\sum_{n=1}^{\infty}q^n\cos(2\pi ns).              \tag{10}
\]
All coefficients below are evaluated with \(q=1/2\).

For one front harmonic
\(f_n=f_{n,c}\cos(2\pi ns)+f_{n,s}\sin(2\pi ns)\), equations (3) and (6),
with \(|k|=2\pi n/\lambda\), give the energy perturbation
\[
\frac{\delta G_n}{G^0}
=\varepsilon n\left[(C_Gf_{n,c}-S_Gf_{n,s})\cos(2\pi ns)
 +(S_Gf_{n,c}+C_Gf_{n,s})\sin(2\pi ns)\right].           \tag{11}
\]
The sine-input signs follow by writing
\(\sin\theta=\cos(\theta-\pi/2)\).  Since
\(G/G^0=1+\varepsilon\,\delta G/G^0\), the pointwise equilibrium condition
is exactly \(\delta G/G^0=g\) at first order.  Matching (11) with (10)
produces
\[
f_{n,c}=\frac{C_Gg_n}{n(C_G^2+S_G^2)},\qquad
f_{n,s}=-\frac{S_Gg_n}{n(C_G^2+S_G^2)},\qquad g_n=2q^n.
\]
Consequently, with \(d=C_G^2+S_G^2\),
\[
\boxed{f(s)=\frac1d\sum_{n=1}^{\infty}\frac{2q^n}{n}
\left[C_G\cos(2\pi ns)-S_G\sin(2\pi ns)\right].}            \tag{12}
\]
This series is periodic and has zero mean, as required.

The same harmonic calculation, now with \((C_\alpha,S_\alpha)\) instead of
\((C_G,S_G)\), gives
\[
\boxed{
\kappa_\alpha(s)=\frac1d\sum_{n=1}^{\infty}2q^n
\left[(C_\alpha C_G+S_\alpha S_G)\cos(2\pi ns)
 +(S_\alpha C_G-C_\alpha S_G)\sin(2\pi ns)\right].}        \tag{13}
\]
These are the actual stress intensities along the solved, generally
phase-shifted equilibrium front; no single-phase sinusoid approximation is
used.

## 5. How every reported number follows, and checks

`solve.py` evaluates (7)--(13) from the stated \(r_2,r_3,\nu,q\), rather
than reading in numerical answers.  Specifically:

* `partA` is (7)--(8).
* `K10_scaled` is (9).
* `f`, `kappa1`, `kappa2`, and `kappa3` are (12)--(13) evaluated at
  \(s=k/16\), \(k=0,\ldots,15\).
* The two stationary points giving the front extrema are
  \[
  f_{\min}=-0.205703205422411\quad(s=-0.045191841303926),
  \]
  \[
  f_{\max}=0.129749491796800\quad(s=0.371055310125981).
  \]
  Their difference is `front_peak_to_peak`.
* `kappa3_max` and `s_kappa3_max` are obtained by solving the derivative of
  the \(\kappa_3\) series, not by taking the largest of the sixteen samples.
  The selected maximum is
  \(\kappa_3=1.761912092371951\) at \(s=0.040803289888627\).

The numerical sums use 160 harmonics.  Since \(2q^{160}=1.37\times10^{-48}\),
the truncated tail coefficient is negligible.  Extrema are found with
`scipy.optimize.brentq` on stationary-point brackets and are independently
bracketed on a 65,536-point periodic grid.

The checks implemented in `solve.py` include:

1. independent substitution of (6) and \(\delta a_{,z}\) into all Part-A
   coefficients, followed by Irwin recombination of \(C_G,S_G\);
2. the exact rational identities \(D=398/175\), \(C_G=-350\pi/199\), and
   \(S_G=-3624\pi/3383\);
3. direct equality of (11) and the closed-form \(g(s)\) on 4,096 points;
4. a separate equilibrium check using the computed
   \(\kappa_1,\kappa_2,\kappa_3\) in Irwin's relation (maximum residual
   \(2.0\times10^{-15}\));
5. periodicity and numerical zero mean of \(f\), Fourier-tail size, extrema
   checks, and the required JSON key/list structure.

The recorded run output is in `verification.txt`; reproduce it with
`python3 solve.py`.  The calculation verifies the first-order equations and
their numerical evaluation, but is not a separate full three-dimensional
finite-element solution or a higher-order-in-\(A/\lambda\) or \(\varepsilon\)
error estimate.

# Method

## 1. Fields and governing equations

The displacement and stress fields are \(u_i(x,y,z)\) and
\(\sigma_{ij}=\mu(u_{i,j}+u_{j,i})+\lambda\delta_{ij}u_{k,k}\), with
\[
 \mu=\frac{E}{2(1+\nu)},\qquad
 \lambda=\frac{E\nu}{(1+\nu)(1-2\nu)},\qquad \nu=0.3 .
\]
Away from the crack they satisfy
\(\sigma_{ij,j}=0\), or
\[
 \mu\nabla^2u_i+(\lambda+\mu)(u_{j,j})_{,i}=0.                         \tag{1}
\]
At a front point \((a(z),0,z)\), write
\[
 n=\frac{e_x-a_ze_z}{\sqrt{1+a_z^2}},\qquad
 t=n\times e_y=\frac{e_z+a_ze_x}{\sqrt{1+a_z^2}}.                       \tag{2}
\]
The three SIFs are the limits stated in the problem with these local vectors.
For a straight front, the energy relation is obtained locally as follows.
Let \((r,\theta)\) be polar coordinates in the plane normal to the front and
\(\kappa=3-4\nu\).  Separating the homogeneous elasticity equations near the
tip with radial exponent \(1/2\), and imposing zero face tractions at
\(\theta=\pm\pi\), gives angular displacement functions.  On the faces these
reduce to the displacement jumps
\[
 \Delta u_y=\frac{\kappa+1}{\mu}K_1\sqrt{\frac{r}{2\pi}},\qquad
 \Delta u_x=\frac{\kappa+1}{\mu}K_2\sqrt{\frac{r}{2\pi}},\qquad
 \Delta u_z=\frac4\mu K_3\sqrt{\frac{r}{2\pi}}.                      \tag{2a}
\]
(The two plane-strain angular functions are recorded explicitly in
`elasticity_calculation.py`; the antiplane solution is
\(u_z=(2K_3/\mu)\sqrt{r/(2\pi)}\sin(\theta/2)\).)  Direct differentiation
of these separated solutions verifies (1), the face conditions, and
\(\sigma_{yi}=K_i/\sqrt{2\pi r}\) ahead of the tip.

For a virtual straight advance \(\Delta\), crack closure gives
\[
 G=\lim_{\Delta\to0}\frac1{2\Delta}\int_0^\Delta
 \sigma_{yi}(r)\,\Delta u_i(\Delta-r)\,dr,
 \qquad \int_0^\Delta\sqrt{\frac{\Delta-r}{r}}dr=\frac{\pi\Delta}{2}.
\]
The dimensionless integral is evaluated independently in
`elasticity_calculation.py`.  Mixed modes therefore simply add, with the
coefficients \(c_i/8\) obtained from their jumps in (2a):
\[
 G=\frac{1-\nu^2}{E}\left(K_1^2+K_2^2+\frac{K_3^2}{1-\nu}\right).     \tag{3}
\]
Here \((\kappa+1)/(8\mu)=(1-\nu^2)/E\) and \(1/(2\mu)=(1+\nu)/E\).
I also use the loading ratios
\[
 r_2=K_2^0/K_1^0=0.6,\qquad r_3=K_3^0/K_1^0=0.8.
\]

It is useful for the perturbation calculation to describe a crack by its
 displacement discontinuity
\(d_i(x,z)=u_i(x,0^+,z)-u_i(x,0^-,z)\).  Symmetry in \(y\) divides it into an
opening component \(d_y\) and a two-component sliding vector
\(d_s=(d_x,d_z)\).

## 2. Conditions in this problem

On the two crack faces, \(\sigma_{iy}=0\) for \(x<a(z)\).  On the intact part
of the plane, \(d=0\).  At infinity the fields approach those of a translated
 straight-front crack with the specified \((K_1^0,K_2^0,K_3^0)\); this is the
 condition that fixes the otherwise arbitrary harmonic terms in a semi-infinite
 crack calculation.  The faces do not touch and the front remains in \(y=0\).

For a displacement discontinuity alone, Fourier transformation in the crack
 plane gives the traction equation.  Put \(v=(q_x,q_z)\) and
\(\rho=(q_x^2+q_z^2)^{1/2}\).  Solving the half-space Navier equations on the
 two sides of \(y=0\), with the traction-free/continuity conditions above,
 gives the hypersingular boundary-integral operator
\[
 (Cd)^{\wedge}(v)=\widehat C(v)\widehat d(v),\qquad
 \widehat C_{yy}=\frac{\mu\rho}{2(1-\nu)},\qquad
 \widehat C_{ys}=\widehat C_{sy}=0,
\]
\[
 \widehat C_s=\frac{\mu\rho}{2}
 \left(I+\frac{\nu}{1-\nu}\frac{vv^T}{\rho^2}\right).                 \tag{4}
\]
To carry out this derivation, rotate \(v\) to a horizontal sagittal axis and
set \(Y=\rho y\).  The decaying half-space displacement is
\(U(Y)=(a+bY)e^{-Y}\).  Substitution in (1) gives the polynomial coefficient
conditions
\[
 i b_x-b_y=0,\qquad d_0=i a_x+b_y-a_y=-\frac{2\mu b_y}{\lambda+\mu}.
\]
These determine \(b\) from the surface displacement \(a\).  Differentiating
the stress at \(Y=0\) gives the single-half-space impedance.  It has normal--
tangential cross terms involving the common surface displacement, but those
are not part of the crack *jump*.  Eliminating that common displacement with
the zero face-traction conditions (the Schur complement) and using
\(d=2a\) gives the diagonal sagittal/opening coefficient
\(\mu\rho/[2(1-\nu)]\).  The transverse displacement is a decaying harmonic
exponential and gives \(\mu\rho/2\).  Rotation back to the fixed \(x,z\)
directions produces precisely (4).  All of these eliminations, including the
normal/tangential eliminations and the determinant, are run in
`elasticity_calculation.py`.

For example, at \(q_z=0\), the opening and sliding-along-\(x\) coefficients
 become \(\mu|q_x|/[2(1-\nu)]\), while the antiplane coefficient is
 \(\mu|q_x|/2\).  Thus (4) reproduces the independent two-dimensional crack
 integral equations of all three modes, rather than importing a scalar-crack
 approximation.  The unknown displacement jump and the excess traction satisfy
 \(d=0\) ahead of the front and \(Cd+t^{\rm load}=0\) on the crack.

## 3. First-order change for a wavy front

Reference quantities for \(a=0\) are denoted by a superscript zero and
\(\delta a(z)\) is the dimensional front displacement.  For any smooth trace
on the shifted crack, Taylor expansion gives
\(h(x-\delta a(z),z)=h(x,z)-\delta a(z)h_{,x}(x,z)+O(\delta a^2)\).
The same identity holds distributionally for the square-root trace: its
inverse-square-root term is the coefficient of \(\delta a\), and there is also
the explicitly retained front-support shift.  Thus the total excess
 displacement jump on the old crack has the form
\[
 d=d^0-\delta a\,d^0_{,x}+d^c+O(\delta a^2),                            \tag{5}
\]
where \(d^c=0\) for \(x>0\).  The zero-harmonic reference load has no
first-order sinusoidal part.  Applying the complete operator (4), rather than a
two-dimensional substitute, to the harmonic part of (5) therefore gives
\[
 (C_kd^c)_k-\bigl(C_k[\delta a\,d^0_{,x}]\bigr)_k=0
 \quad\text{on the old crack}.                                           \tag{6}
\]
The product \(\delta a\,d^0_{,x}\) is a convolution of wavenumbers \(k\) and
zero.  The perturbation fields satisfy (1), (4) and the homogeneous crack conditions;
there is no separately chosen approximate loading problem.  At infinity all
 sinusoidal load terms vanish.  Equation (5) contains the inverse-square-root
 distribution associated with translating the tip, whereas the physical square
-root coefficient of \(d^0+d^c\) at the *new* tip gives the SIF change.

There is also a purely kinematic change of basis.  From (2), the singular
 traction components transform as
\[
 K_2^{\rm rot}=-\delta a_z K_3^0,\qquad
 K_3^{\rm rot}=\delta a_z K_2^0,\qquad K_1^{\rm rot}=0.               \tag{7}
\]
For the antiplane part this can also be checked directly: \(u_x=u_y=0\),
\(u_z\) is harmonic, and \(\sigma_{yx}=0\), so projecting its singular
\(\sigma_{yz}\) onto \(n,t\) gives the same signs and magnitudes.

## 4. Solution of the perturbation problem

### 4.1 Front-translation weight calculation

For two homogeneous elastic fields \((\sigma,u)\) and \((\tau,v)\),
\(\sigma_{ij}\epsilon_{ij}(v)=\tau_{ij}\epsilon_{ij}(u)\).  Using
\(\sigma_{ij,j}=\tau_{ij,j}=0\) and the divergence theorem therefore gives
\[
 0=\int_{\partial\Omega}(\sigma_{ij}v_i-\tau_{ij}u_i)n_j\,dS.             \tag{7a}
\]
Apply this to the first-order field and the straight-front weight field
\((\sigma^W,d^W)\), normalized so that its tip singularity returns one unit of
\(\delta K_\beta\).  Subtracting the same identity for the reference field and
using a Fourier harmonic to eliminate the remote surface term leaves
\[
 \delta K_\beta=\int_{\rm old\ crack}
 \left(t^W\cdot\delta d-\delta t\cdot d^W\right)dx\,dz                   \tag{7b}
\]
(up to the harmless sign convention for the positive crack face).  On the old
crack \(\delta t=0\); substituting the explicit translated trace in (5) leaves
only its weight traction term.  The face singularity of this weight determines
the advance coefficient, while its support on the opposite half plane isolates
the square-root coefficient at the moved tip.  The following factorization and
residue calculation evaluates that singularity.  In each channel,
the only non-rational factor in (4) is
\[
 \rho=(q_x^2+k^2)^{1/2}=q_+q_- .                                        \tag{8}
\]
The determinant calculation in `elasticity_calculation.py` verifies directly
that the sliding block has the same branch points: its determinant is
\(\mu^2\rho^2/[4(1-\nu)]\), while the full determinant is
\(\mu^3\rho^3/[8(1-\nu)^2]\).

It is important to subtract the exactly rotated straight-front solution before
doing this calculation.  The residual then starts at front curvature.  For the
antiplane channel, for example, \(W=B\,\Im(X+iy)^{1/2}\), \(X=x-\delta a(z)\),
satisfies
\[
 \nabla^2W=-\delta a_{zz}W_X+O(\delta a_z^2).
\]
At wavenumber \(k\) a particular correction is proportional to \(W_X\), since
\((\partial_X^2+\partial_y^2-k^2)W_X=-k^2W_X\).  Its inverse-root trace is
inadmissible and must be canceled by the homogeneous weight field.  The
Papkovich--Neuber forms of the opening and P--SV channels supply the same two
trace powers after the rigid-rotation subtraction.

The coefficient extraction can now be written out completely.  Put
\(\kappa=|k|\), let \(p=-iq_x\), and take \(q_\pm=(\kappa\pm p)^{1/2}\).
The half-sided weight solution in a channel of constant \(\Lambda\) is
\[
 \widehat D_U=\frac{C}{q_-},\qquad \widehat N_U=-C\Lambda q_+ .
\]
On the reference crack faces
\[
 W(X,0)=B(-X)^{1/2},\qquad W_X(X,0)=-\frac B2(-X)^{-1/2}\qquad(X<0).
\]
Transforming the root and inverse-root traces fixes \(C=-B\sqrt\pi/2\).
For a correction \(U_k=W_X+\beta(k)W+\cdots\), direct transformation gives
\[
 \widehat D_U=-\frac{B\sqrt\pi}{2}p^{-1/2}
 +\beta\frac{B\sqrt\pi}{2}p^{-3/2}+\cdots .
\]
On the other hand, expanding the half-sided Wiener--Hopf solution gives
\[
 \widehat D_U=C(\kappa+p)^{-1/2}
 =Cp^{-1/2}\left(1-\frac{\kappa}{2p}+O(p^{-2})\right).
\]
The impedance \(\Lambda\) cancels in this ratio.  Comparing the two displayed
terms yields
\[
 \boxed{\ \beta=\kappa/2\ },\qquad
 \widehat{\delta K}^{\rm adv}=-\frac{|k|}{2}\widehat{\delta a}\,K^0 . \tag{8a}
\]
`elasticity_calculation.py` independently prints the binomial coefficients and
this residue ratio.  The same extraction applies to opening, P--SV and SH;
their different constant impedances do not enter (8a).  Hence at every \(q_x\)
their common response matrix is \(-|k|\widehat{\delta a}I/2\).  Rotation from
the \(q_x\)-dependent sagittal/transverse basis back to fixed \(x,z\) leaves
this matrix an identity matrix: there is no off-diagonal advance term.  The
only off-diagonal contribution is therefore the geometric rotation (7).

The diagonal symbol is exactly the Fourier symbol of the finite-part integral
in the following real-space solution:
\[
 \delta K_1=K_1^0I[\delta a],\qquad
 \delta K_2=K_2^0I[\delta a]-K_3^0\delta a_z,                          \tag{9a}
\]
\[
 \delta K_3=K_3^0I[\delta a]+K_2^0\delta a_z,\qquad
 I[h](z)=\frac1{2\pi}\,PV\!\int_{-\infty}^{\infty}
 \frac{h(z')-h(z)}{(z'-z)^2}\,dz'.                                      \tag{9b}
\]
This is a solution of the anisotropic matrix problem (4), not an assertion that
 the sliding components separately obey scalar elasticity.

To calculate the cosine response, set \(u=z'-z\), \(\delta a=A\cos kz\), and
use
\[
 \cos k(z+u)-\cos kz=\cos kz(\cos ku-1)-\sin kz\sin ku.
\]
The sine term is odd and its PV integral is zero.  Numerically and by contour
 integration,
\[
 PV\int_{-\infty}^{\infty}\frac{\cos ku-1}{u^2}\,du=-\pi|k|,
\]
so
\[
 I[A\cos kz]=-\frac{|k|}{2}A\cos kz.                                  \tag{10}
\]
The executable quadrature of this integral is in `verify_results.py`.  Here
\(k=2\pi/\lambda\).  Equations (9)–(10) and the explicit loading ratios give,
immediately,
\[
 (C_1,S_1)=(-\pi,0),\quad
 (C_2,S_2)=(-\pi r_2,2\pi r_3),                                     \tag{11a}
\]
\[
 (C_3,S_3)=(-\pi r_3,-2\pi r_2).                                      \tag{11b}
\]

For the energy calculation define
\[
 D=1+r_2^2+\frac{r_3^2}{1-\nu},\qquad
 T=\frac{2\nu r_2r_3}{(1-\nu)D}=\frac{36}{199}.                       \tag{12}
\]
Linearizing (3) and substituting (9) yields the particularly useful general
 formula
\[
 \boxed{\ \frac{\delta G}{G^0}=2I[\delta a]+T\delta a_z.\ }           \tag{13}
\]
Indeed, the nonlocal part contributes \(2I\) because its numerator is exactly
\(D\); the rotation part contributes
\(2\delta a_zr_2r_3[-1+1/(1-\nu)]/D=T\delta a_z\).  Substitution of
\(\delta a=A\cos(2\pi z/\lambda)\) into (13) gives
\[
 C_G=-2\pi,\qquad S_G=-2\pi T.                                         \tag{14}
\]
`calculate_results.py` evaluates (11), (12) and (14) to produce Part A.

### 4.2 Periodic equilibrium front

At leading order the loading is fixed by \(G^0=\Gamma_0\).  With (3) this is
\[
 \Gamma_0=\frac{1-\nu^2}{E}(K_1^0)^2D,
 \qquad \boxed{\ K_{1,\rm scaled}^0=D^{-1/2}=\sqrt{175/398}.\ }         \tag{15}
\]
For arbitrary period-one, zero-mean \(f(s)\), take
\(\delta a=\varepsilon\lambda f(z/\lambda)\) and write
\(f(s)=\sum_{n\ne0}f_ne^{2\pi i ns}\).  Since
\(I[e^{2\pi i nz/\lambda}]=-(\pi|n|/\lambda)e^{2\pi i nz/\lambda}\),
(9) and (13) imply
\[
 \kappa_{1,n}=-\pi|n|f_n,
\]
\[
 \kappa_{2,n}=(-\pi r_2|n|-2\pi i r_3n)f_n,\qquad
 \kappa_{3,n}=(-\pi r_3|n|+2\pi i r_2n)f_n.                           \tag{16}
\]
The first-order equilibrium condition \(\delta G/G^0=\varepsilon g\) becomes
\[
 2\pi(-|n|+iTn)f_n=g_n.                                                \tag{17}
\]
The Poisson-kernel expansion is obtained from the geometric series:
\[
 g(s)=2\sum_{n=1}^{\infty}q^n\cos(2\pi ns),\qquad g_n=q^{|n|}\ (n\ne0).
\]
Consequently, and uniquely among zero-mean periodic fronts,
\[
 f_n=-\frac{q^{|n|}}{2\pi(|n|-iTn)}.                                  \tag{18}
\]
The mean front position is fixed in the problem by the zero-mean condition;
\(f_0=0\) also follows from (17) if imposed there.

Because \(q=1/2\), (18) can be summed in closed form.  Define
\[
 z=qe^{2\pi i s},\qquad
 \mathcal H(s)=\frac{z}{(1-z)(1-iT)}.                                 \tag{19}
\]
Using \(\sum_{n\ge1}z^n/n=-\log(1-z)\), the front and the SIF perturbations are
\[
 \boxed{\ f(s)=\Re\!\left[\frac{\log(1-qe^{2\pi i s})}
 {\pi(1-iT)}\right],\qquad }
\]
\[
 \boxed{\ (\kappa_1,\kappa_2,\kappa_3)=
 (\Re\mathcal H,\;r_2\Re\mathcal H-2r_3\Im\mathcal H,\;
 r_3\Re\mathcal H+2r_2\Im\mathcal H).\ }                              \tag{20}
\]
These are the formulas evaluated in `calculate_results.py`.  The 16 samples are
formed at \(s=k/16\).  Both front extrema and the maximum of \(\kappa_3\) are
located by a 20,000-point periodic scan followed by one-dimensional bounded
minimization of the actual continuous closed-form functions (not interpolation
of the 16 samples).  The code wraps the maximizing point into
\([-1/2,1/2)\) before reporting it.

## 5. Checks and numerical values

The following checks are executable with `python3 verify_results.py` and
`python3 elasticity_calculation.py`.

1. The elasticity script derives the half-space impedance from its polynomial
   displacement coefficients, eliminates the common field with Schur
   complements, checks the antiplane channel and both determinants, evaluates
   both one-sided trace transforms, and prints the Wiener--Hopf residue.
   It also differentiates all three near-tip angular fields to check Navier's
   equation and the ahead-of-tip tractions, and evaluates the closure integral.
2. An independent geometric check forms the correct \((n,t)\) for a cosine
   front, projects the spatial shear components, and verifies all Part A SIF
   and energy coefficients.  Separately, the direct front-only operator
   \(2I[f]+Tf_s\) is reconstructed with an FFT and checked against \(g(s)\).
3. The closed forms (19)–(20) agree with direct, independently summed Fourier
   series (3,000 harmonics) to better than \(2\times10^{-12}\).
4. The computed front has zero numerical mean.  Directly evaluating
   \(2D^{-1}(\kappa_1+r_2\kappa_2+r_3\kappa_3/(1-\nu))\) reproduces the given
   toughness function at 1,000 points with maximum error below
   \(2\times10^{-15}\).
5. The principal-value cosine integral is evaluated using a finite quadrature
   plus the exact sine-integral tail and gives \(-\pi k\).
6. A separate 20,001-point scan agrees with the optimized
   \(\kappa_{3,\max}\) to below \(10^{-9}\), and the scan location agrees with
   `s_kappa3_max` to better than \(3\times10^{-4}\).
7. The output arrays are checked for the requested length (16) and finite JSON
   numbers.  `results.json` itself is generated by `calculate_results.py`, so
   there is no manual transcription of tabulated values.

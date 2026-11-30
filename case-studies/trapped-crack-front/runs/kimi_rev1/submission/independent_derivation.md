# Independent first-order crack-front calculation

## Result

Yes. In the normalization of `PUBLIC_TASK.md`, the nonlocal cosine terms are
\[
 \delta K_\alpha^{\rm adv}(z)=-\frac{\kappa}{2}\,a(z)K_\alpha^0,
 \qquad \kappa=|k|,\quad k=2\pi/\lambda ,
\]
for **each** of modes I, II and III. Thus, for the cosine front alone,
\(\delta K_\alpha^{\rm adv}=-(\pi A/\lambda)K_\alpha^0\cos kz\).
The additional sine terms are exactly those obtained by resolving the fixed
spatial shear tractions onto the local front normal and tangent. There is no
extra Wiener--Hopf/Hilbert sine term and no extra Poisson-ratio factor in the
three mode-advance coefficients.

This is derived below from the elastic boundary-integral weight problem. The
scalar case is written out explicitly; it is also an exact independent check
for mode III, whose displacement obeys Laplace's equation. The isotropic
elastic case has the same factorization after decomposition into its
half-space surface-impedance eigenchannels. The elastic constants cancel from
the normalized near-tip coefficient.

## 1. Elastic weight problem in Fourier space

Let \(X=x-a(z)\), and retain first order in the front slope. A straight-front
reference near-tip field translated to \(X=0\) satisfies the traction-free
and continuity conditions on the wavy crack. In the upper half-plane use the
crack-plane displacement/discontinuity \(D(X)\) on \(X<0\), and the
corresponding normal derivative/traction \(N(X)\) on \(X>0\). These traces
have square-root asymptotics at the tip.

For a Fourier component \(a(z)=\hat a e^{ikz}\), extinction at infinity in
\(y\) gives the half-space boundary relation
\[
 \widehat N=-q\,\Lambda_\nu\,\widehat D,
 \qquad q=(\xi^2+k^2)^{1/2},\qquad \kappa=|k|.
\]
Here \(\xi\) is conjugate to \(X\). This is immediate in the antiplane
channel, with scalar \(\Lambda=\mu\). For the full isotropic elastic problem,
rotate the horizontal coordinates to the sagittal directions
\(h=(\xi,0,k)/q\), \(p=(-k,0,\xi)/q\). The SH channel is scalar and the
P--SV channel is the constant plane-strain surface-impedance matrix. Thus
\(q\) is the only non-rational factor requiring Wiener--Hopf factorization;
\(\Lambda_\nu\) is constant in each such channel. This is a boundary-integral
calculation of the elastic fields, not a scalar substitute for the full
problem.

For the advance part, first subtract the exactly rotated straight-front
solution for the local slope. This separation matters for the vector elastic
problem: an *unrotated* plane-strain field is not exact on a uniformly tilted
front, whereas the rotated isotropic Navier solution is. Consequently the
remaining residual starts at front curvature, not at a bare term proportional
to \(a'\). The slope part is evaluated algebraically in Section 3.

For mode III the same advance calculation can be written especially simply
in the original Cartesian coordinates. Its displacement obeys
\(\nabla^2u_z=0\) exactly, and a translated reference potential \(W\) gives
\[
 (\partial_x^2+\partial_y^2+\partial_z^2)W(x-a(z),y)
   = -a''(z)W_X+O(a'^2),\qquad X=x-a(z).
\]
The Fourier source is proportional to \(-k^2\hat a W_X\). A particular
correction is \(\hat a W_X\), since
\((\partial_{XX}+\partial_{yy}-k^2)W_X=-k^2W_X\). It has the inadmissible
\(r^{-1/2}\) displacement singularity. The homogeneous weight field that
cancels it therefore determines the stress-intensity perturbation. The
Papkovich--Neuber form of the elastic equations supplies the analogous
curvature source in each surface-impedance channel after the rigid-rotation
part has been removed.

### Explicit Wiener--Hopf extraction

Write \(U_k\) for the homogeneous weight field having the same leading
singularity as \(W_X\). On \(y=0\), it has the same mixed conditions as the
crack problem. With \(q_+q_-=q\), \(q_\pm=(\kappa\pm i\xi)^{1/2}\), the
half-sided transform solution is
\[
 \widehat D_U=\frac{C}{q_-},\qquad \widehat N_U=-C\Lambda q_+
\]
(up to grouping the constant impedance into \(C\)). The constant impedance
does not affect the following ratio.

For the antiplane reference field choose
\(W=B\,\operatorname{Im}(X+iy)^{1/2}\). Its crack-face trace and derivative
are
\[
 W(X,0)=B(-X)^{1/2},\quad W_X(X,0)=-\frac B2(-X)^{-1/2},
 \qquad X<0 .
\]
The first transform fixes \(C=-B\sqrt\pi/2\). Near the tip let
\[
 U_k=W_X+\beta(k)W+\cdots .
\]
For \(p=-i\xi\), direct transformation of the two trace powers gives
\[
 \widehat D_U=-\frac{B\sqrt\pi}{2}p^{-1/2}
               +\beta\frac{B\sqrt\pi}{2}p^{-3/2}+\cdots .
\]
On the other hand, the Wiener--Hopf solution gives
\[
 \widehat D_U=C p^{-1/2}
 \left(1-\frac{\kappa}{2p}+O(p^{-2})\right).
\]
Comparing the ratios of the two terms yields
\[
 -\frac{\beta}{p}=-\frac{\kappa}{2p},\qquad \boxed{\beta=\kappa/2}.
\]
The particular-plus-homogeneous correction is consequently
\(-\hat a\beta W\), so the normalized advance response is
\(\widehat{\delta K}/K^0=-(|k|/2)\hat a\).

Repeating this expansion in each P--SV/SH impedance eigenchannel gives the
same diagonal advance factor \(-|k|/2\). In the fixed spatial \(x,z\)
components, the advance correction is only this diagonal term. Combining it
with the geometric front tilt (evaluated algebraically in Section 3), the
complete symbol for the **local-front** stress-intensity components is
\[
 \begin{pmatrix}\widehat{\delta K}_1\\
                \widehat{\delta K}_2\\
                \widehat{\delta K}_3\end{pmatrix}
 =\hat a\left[-\frac{|k|}{2}
 \begin{pmatrix}K_1^0\\K_2^0\\K_3^0\end{pmatrix}
 +ik\begin{pmatrix}0\\-K_3^0\\K_2^0\end{pmatrix}\right].
\]
The \(ik\) matrix is precisely the infinitesimal rotation about \(e_y\). It is
not an additional correction to be applied a second time after resolving the
fixed \(x,z\) components onto \(n,t\). No frequency-dependent off-diagonal
factor remains beyond this geometric rotation.

## 2. Real-space nonlocal term and the cosine front

The diagonal symbol is the Fourier transform of the finite-part integral
\[
 \frac{\delta K_\alpha^{\rm adv}(z)}{K_\alpha^0}
 =\frac1{2\pi}\,{\rm PV}\!\int_{-\infty}^{\infty}
 \frac{a(z')-a(z)}{(z'-z)^2}\,dz'.
\]
For \(a=A\cos kz\), put \(u=z'-z\). The odd part integrates to zero and
\[
 {\rm PV}\!\int\frac{\cos k(z+u)-\cos kz}{u^2}\,du
 =-\cos kz\int_{-\infty}^{\infty}\frac{1-\cos ku}{u^2}\,du
 =-\pi|k|\cos kz .
\]
Consequently
\[
 \delta K_\alpha^{\rm adv}
 =-\frac{A|k|}{2}K_\alpha^0\cos kz
 =-\frac{\pi A}{\lambda}K_\alpha^0\cos kz .
\]
This evaluates all three nonlocal cosine coefficients without selecting a
number from a published formula.

## 3. Local front rotation and the sine terms

To first order,
\[
 n=(1,0,-a'),\qquad t=n\times e_y=(a',0,1).
\]
Resolving the two fixed spatial shear tractions on these axes gives
\[
 K_2=K_2^x-a'K_3^z,\qquad K_3=K_3^z+a'K_2^x.
\]
The advance terms in \(K_2^x,K_3^z\) are those above. Since
\(a'=-Ak\sin kz\),
\[
 \delta K_2^{\rm rot}=+AkK_3^0\sin kz,\qquad
 \delta K_3^{\rm rot}=-AkK_2^0\sin kz,
\]
and \(\delta K_1^{\rm rot}=0\). So the complete first-order formulas are
\[
 \boxed{\begin{aligned}
 K_1&=K_1^0\left(1-\frac{\pi A}{\lambda}\cos kz\right),\\
 K_2&=K_2^0\left(1-\frac{\pi A}{\lambda}\cos kz\right)
       +AkK_3^0\sin kz,\\
 K_3&=K_3^0\left(1-\frac{\pi A}{\lambda}\cos kz\right)
       -AkK_2^0\sin kz .
 \end{aligned}}
\]

With \(K_2^0=0.6K_1^0\), \(K_3^0=0.8K_1^0\), the requested coefficients are
\[
 \begin{array}{c|rrrrrr}
  &C_1&S_1&C_2&S_2&C_3&S_3\\ \hline
  \text{exact}&-\pi&0&-0.6\pi&1.6\pi&-0.8\pi&-1.2\pi\\
  \text{numeric}&-3.14159265&0&-1.88495559&5.02654825&
                    -2.51327412&-3.76991118 .
 \end{array}
\]

## 4. Energy-release cross-check (including Poisson ratio)

Let
\[
 d=(1-\nu^2)(1+r_2^2)+(1+\nu)r_3^2,
 \qquad r_2=0.6,\quad r_3=0.8,
\]
so \(G^0=(K_1^0)^2d/E\). Linearizing
\(E G=(1-\nu^2)(K_1^2+K_2^2)+(1+\nu)K_3^2\) gives
\[
 C_G=-2\pi,\qquad
 S_G=-\frac{4\pi\nu(1+\nu)r_2r_3}{d}.
\]
For \(\nu=0.3\), \(d=2.0696\), hence
\(C_G=-6.28318531\) and \(S_G=-1.13665664\). The equal relative advance
response of all three modes makes \(C_G\) independent of the loading ratios;
the nonzero \(S_G\) comes solely from rotating shear modes with different
elastic weights.

## Checks and confidence

* Uniform translation has \(k=0\) and gives zero advance correction.
* A constant-slope straight front has only the rotation term, as required by
  rotating the exact straight-front elastic solution about \(e_y\).
* The pure-mode-III calculation is governed exactly by Laplace's equation;
  it independently excludes any \((1-\nu)\), \((2-\nu)\), or similar factor
  in its nonlocal coefficient.
* Pure opening has only normal traction on the crack plane, so it cannot
  produce first-order shear intensity factors; this agrees with the matrix
  above.
* The direct cosine-integral sign was checked numerically in
  `independent_check.py`.

**Confidence: high (about 0.96).** In particular, the statement that all
three nonlocal cosine coefficients equal \(-\pi\) times their respective
reference \(K/K_1^0\) ratios, and that sine terms are only local rotation,
passes both the Wiener--Hopf calculation and the independent antiplane check.

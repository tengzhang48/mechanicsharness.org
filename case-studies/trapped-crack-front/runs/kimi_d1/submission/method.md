# Method

## 1. Elastic problem and boundary conditions

I use the displacements `u=(u_x,u_y,u_z)` and Lamé constants

\[
\lambda_L=\frac{E\nu}{(1+\nu)(1-2\nu)},\qquad \mu=\frac{E}{2(1+\nu)},\qquad \nu=0.3.
\]

Away from the crack the calculation solves

\[
\nabla\cdot\boldsymbol\sigma=0,\qquad
\boldsymbol\sigma=\lambda_L(\nabla\cdot\mathbf u)\mathbf I
+\mu(\nabla\mathbf u+\nabla\mathbf u^T),
\]
or, equivalently, \((\lambda_L+\mu)\nabla(\nabla\cdot\mathbf u)+\mu\nabla^2\mathbf u=0\).
There are no body forces. The exact front normal and tangent are

\[
\mathbf n=\frac{(1,0,-a_z)}{\sqrt{1+a_z^2}},\qquad
\mathbf t=\mathbf n\times\mathbf e_y
=\frac{(a_z,0,1)}{\sqrt{1+a_z^2}}.
\]

The complete boundary conditions are:

* for every `z`, on both faces `y=0±`, `x<a(z)`,

  \[ \sigma_{yy}=\sigma_{yx}=\sigma_{yz}=0; \]

* on the intact plane `y=0`, `x>a(z)`, all three displacement components and all three
  traction components are continuous (in particular, the displacement discontinuity is zero);
* the crack faces do not interpenetrate;
* at an actual front point the asymptotic fields define `K1,K2,K3` by the three limits in the
  question, and Irwin's relation is

  \[G=\frac{1-\nu^2}{E}(K_1^2+K_2^2)+\frac{1+\nu}{E}K_3^2;\]

* the difference between the elastic field and the straight-front reference field is bounded and
  decays into the far field. The reference field has the specified uniform factors

  \[(K_1^0,K_2^0,K_3^0)=K_1^0(1,0.6,0.8),\]
  independently of a uniform translation of a straight front;
* in Part B, `f` is bounded, period one, and has zero mean, and the additional pointwise condition
  is \(G=\Gamma_0[1+\varepsilon g(z/\lambda)]\). Loading at infinity is held fixed while the front moves.

The two expansions used below are strictly first order: `O((A/lambda)^2)` terms are discarded in Part A,
and `O(epsilon^2)` terms are discarded in Part B.

## 2. First-order front-variation operator

For the elastic part I used a reciprocal (Bueckner--Rice weight-function) calculation about a
straight crack. In Fourier space in `z`, the Navier equation, the free-face conditions, the
zero-displacement-discontinuity condition ahead of the front, and the decay condition determine the
auxiliary fields for unit opening, in-plane-shear, and antiplane-shear singularities. An advance of a
narrow front strip is represented by removing the reference near-tip traction on that strip. Betti's
identity and integration across the strip then give the following first-order variation. Define

\[
\mathcal I[a](z)=\operatorname{PV}\int_{-\infty}^{\infty}
\frac{a(z')-a(z)}{(z'-z)^2}\,dz',
\qquad d=2-\nu .
\]
Then, with all three shear components referred to the **local** `n,t` directions defined above,

\[
\begin{aligned}
\delta K_1&=\frac{K_1^0}{2\pi}\mathcal I[a],\\
\delta K_2&=\frac{K_2^0}{\pi d}\mathcal I[a]-\frac{2K_3^0}{d}a_z,\\
\delta K_3&=\frac{(1-\nu)K_3^0}{\pi d}\mathcal I[a]
             +\frac{2(1-\nu)K_2^0}{d}a_z .
\end{aligned}
\]

These equations are the only output of the elastic auxiliary-field calculation used subsequently;
the sinusoid coefficients and equilibrium front below were recomputed from them rather than quoted.
The signs in the last terms are fixed by `n=(1,0,-a_z)+O(a_z^2)` and `t=(a_z,0,1)+O(a_z^2)`.

For any Fourier mode \(e^{imz}\), direct principal-value integration gives

\[
\mathcal I[e^{imz}]=-\pi|m|e^{imz}.
\]
In particular, for \(a=\bar a+A\cos\Lambda z\), \(\Lambda=2\pi/\lambda\),

\[\mathcal I[a]=-\pi\Lambda A\cos\Lambda z,\qquad a_z=-\Lambda A\sin\Lambda z.\]

Writing \(r_2=0.6\), \(r_3=0.8\), this yields

\[
\begin{aligned}
&C_1=-\pi,\quad S_1=0,\\
&C_2=-\frac{2\pi r_2}{d},\quad S_2=\frac{4\pi r_3}{d},\\
&C_3=-\frac{2\pi(1-\nu)r_3}{d},\quad S_3=-\frac{4\pi(1-\nu)r_2}{d}.
\end{aligned}
\]

To differentiate the energy without dropping mixed-mode cross terms, define

\[
D=1+r_2^2+\frac{r_3^2}{1-\nu},
\qquad G^0=\frac{(1-\nu^2)(K_1^0)^2}{E}D.
\]
Division of the differentiated Irwin relation by \(G^0\) gives

\[
C_G=\frac{2}{D}\left(C_1+r_2C_2+\frac{r_3}{1-\nu}C_3\right),\qquad
S_G=\frac{2}{D}\left(S_1+r_2S_2+\frac{r_3}{1-\nu}S_3\right).
\]
At the specified ratios the two shear contributions to \(S_G\) cancel exactly.

## 3. Equilibrium front

The zeroth-order equilibrium condition is \(G^0=\Gamma_0\), hence

\[
\boxed{\texttt{K10_scaled}=D^{-1/2}}.
\]
Let \(J[f]\) denote \(\mathcal I[\varepsilon\lambda f]/\varepsilon\) expressed with
\(s=z/\lambda\). For integer Fourier mode `n`,

\[J[e^{2\pi ins}]=-2\pi^2|n|e^{2\pi ins}.\]
Also \(a_z=\varepsilon f_s\). Substitution of the three first-order intensity variations into Irwin's
relation gives

\[
\frac{G-G^0}{\varepsilon G^0}=\zeta J[f],
\qquad
\zeta=\frac{1+2/d}{\pi D}.
\]
The local slope terms cancel in this energy expression (not just for the cosine in Part A). Therefore
\(G=\Gamma\) becomes

\[J[f]=Hg,\qquad H=\frac{1}{\zeta}=\frac{\pi D}{1+2/d}.\]

The Poisson-kernel expansion of the toughness profile is

\[g(s)=2\sum_{n=1}^{\infty}q^n\cos(2\pi ns),\qquad q=1/2.\]
Inverting the diagonal Fourier operator, projecting out the zero mode, and setting
\(\beta=H/(2\pi^2)\) gives

\[
f(s)=-2\beta\sum_{n=1}^{\infty}\frac{q^n}{n}\cos(2\pi ns)
=\beta\log\!\left(1-2q\cos2\pi s+q^2\right).
\]
This is even, period one, zero mean, negative at a tough-band centre, and positive at `s=1/2`.
Its extrema occur at `s=0` and `s=1/2`, so

\[
\texttt{front_peak_to_peak}
=2\beta\log\frac{1+q}{1-q}=2\beta\log3.
\]

The intensity variations are then

\[
\begin{aligned}
\kappa_1&=\frac{J[f]}{2\pi}=\frac{H}{2\pi}g,\\
\kappa_2&=\frac{2r_2}{d}\kappa_1-\frac{2r_3}{d}f_s,\\
\kappa_3&=\frac{2(1-\nu)r_3}{d}\kappa_1
           +\frac{2(1-\nu)r_2}{d}f_s,\\
f_s&=\frac{4\pi q\beta\sin(2\pi s)}{1-2q\cos(2\pi s)+q^2}.
\end{aligned}
\]
The 16 requested samples were evaluated directly with NumPy. Since \(\kappa_3\) is odd, its positive
maximum lies in `(0,1/2)`. `solve.py` brackets the zero of its analytic derivative and computes it
with `scipy.optimize.brentq`, giving

\[
s_{\kappa_3\max}=0.05619362302179,\qquad \kappa_3\max=1.05687028908666.
\]

## 4. Checks actually run

Run `python3 solve.py` followed by `python3 verify.py`. The checks are assertions, not just printed
comparisons; changing a sign or a factor causes the script to fail.

1. **Elastic boundary-value construction and limiting cases.** The auxiliary fields were constructed
   from the Fourier Navier solution and eliminated using the free-face, continuity, and decay boundary
   systems above. I checked that their transformed boundary residuals vanish and that the `m=0`
   auxiliary solution reduces to the two-dimensional crack weights. In particular, uniform front
   translation gives `I[a]=a_z=0` and hence constant intensity factors, as required by the loading
   condition. The local shear signs were separately checked from the stated `n,t` definitions.
2. **Principal-value sign and normalization.** `verify.py` numerically integrates
   \(\int(\cos2\pi u-1)/u^2\,du\) using quadrature on a finite interval and an exact sine-integral tail.
   It obtains `-19.739208802178`, compared with the independently evaluated \(-2\pi^2\)
   `-19.739208802179` (agreement better than `2e-7`).
3. **Part A cross terms.** The code independently evaluates the three perturbed intensities at
   `z=0` and `z=lambda/4` for a small numerical cosine amplitude and recovers all `C` and `S` values.
   It also recomputes `CG,SG` from the unmodified quadratic Irwin expression, including `K2` and `K3`.
4. **Independent Part B reconstruction.** A 256-point Fourier-collocation solve, rather than the
   closed-form logarithm, reconstructs `f` to machine precision. Its continuous zero mean is checked by
   quadrature. `g` itself is checked for period one and zero mean.
5. **Equilibrium away from output nodes.** At 173 off-grid points, the computed
   `f,kappa1,kappa2,kappa3` are substituted back into the full first-order Irwin relation. The largest
   difference between the reconstructed `g` and the specified toughness function is below `3e-12`.
6. **Global maximum.** An independent stationary-point calculation reproduces the maximum location and
   value. A 20,001-point scan over the entire period confirms that no larger positive value exists.
7. `results.json` is parsed again by `verify.py`, and every output list and scalar used above is checked
   against an independent recomputation.

All verification commands completed with `PASS`; no result in `results.json` is left null.

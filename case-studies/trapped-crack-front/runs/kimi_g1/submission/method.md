# Method

The calculations below are for a coplanar perturbation of the front, not a kink out of the crack plane.  All expansions are first order in the front slope/amplitude or in `epsilon`, as appropriate.  The executable calculations are in `solve.py`; a separate spectral elasticity calculation is in `elastic_weight_check.py`.

## 1. Field variables and governing equations

Use displacement `u`, strain and stress

\[
 \varepsilon_{ij}=\tfrac12(u_{i,j}+u_{j,i}),\qquad
 \sigma_{ij}=\lambda\,\varepsilon_{kk}\delta_{ij}+2\mu\varepsilon_{ij},
\]

where

\[
 \mu=\frac{E}{2(1+\nu)},\qquad
 \lambda=\frac{2\mu\nu}{1-2\nu}.
\]

Away from the crack, the Navier equations are

\[
 \mu u_{i,jj}+(\lambda+\mu)u_{j,ji}=0.                 \tag{1}
\]

It is also useful to subtract the remote, uncracked elastic solution.  The remaining field decays at infinity and is represented on the crack by its displacement discontinuity

\[
 d_i(x,z)=u_i(x,0^+,z)-u_i(x,0^-,z).                  \tag{2}
\]

Write `h(z)` for a small front advance from a reference straight front, so that `a(z)=a_bar+h(z)`.  The three fields sought in the perturbation calculation are the first-order displacement (or crack displacement discontinuity), the three SIF changes, and the first-order energy change.

For a point of the actual curved front, with `h'` denoting `dh/dz`,

\[
 \mathbf n=\frac{\mathbf e_x-h'\mathbf e_z}{\sqrt{1+h'^2}},\qquad
 \mathbf t=\mathbf n\times\mathbf e_y
 =\frac{h'\mathbf e_x+\mathbf e_z}{\sqrt{1+h'^2}}.      \tag{3}
\]

The SIF definitions in the task are applied in this local basis.  With `K10=K_1^0`, `r2=K20/K10=0.6`, and `r3=K30/K10=0.8`, Irwin's relation for the local front is

\[
 G=\frac{1-\nu^2}{E}(K_1^2+K_2^2)+\frac{1+\nu}{E}K_3^2. \tag{4}
\]

Thus

\[
 G^0=\frac{(1-\nu^2)K_{10}^2}{E}W,\qquad
 W=1+r_2^2+\frac{r_3^2}{1-\nu}.                         \tag{5}
\]

## 2. Conditions imposed on the fields

The displacement and stress must satisfy the following conditions.

* On `y=0, x<a(z)`, both crack faces are traction free: `sigma_xy=sigma_yy=sigma_zy=0`.
* On `y=0, x>a(z)`, displacement and traction are continuous, equivalently `d=0` before subtracting the smooth remote solution.
* There is no body force, and (1) holds everywhere off the crack.
* The loading at infinity is fixed while the front moves.  After subtraction of the remote solution, the perturbation field has zero remote loading and satisfies the decay/radiation condition appropriate to the static Fourier problem.
* The solution has the square-root crack-tip displacement and inverse-square-root stress behavior.  Evaluation in the basis (3) gives the local SIFs in the task.

For the reference straight crack these conditions give uniform `K10`, `K20=r2*K10`, and `K30=r3*K10`.  In a Fourier representation with wavevector `(p,k)` in the `(x,z)` directions, the traction/COD operator on the reference crack plane is

\[
 \widehat p_n=-\frac{\mu}{2(1-\nu)}\rho\,\widehat d_n,\qquad
 \widehat{\mathbf p}_s=-\frac{\mu}{2}\rho
 \left(I+\frac{\nu}{1-\nu}\frac{\mathbf k\mathbf k^T}{\rho^2}\right)
 \widehat{\mathbf d}_s,                                      \tag{6}
\]

where `d_n=d_y`, `d_s=(d_x,d_z)`, `k_vector=(p,k)`, and

\[
 \rho=\sqrt{p^2+k^2}.                                      \tag{7}
\]

For real Fourier variables `rho` is nonnegative; its analytic continuation is taken with `Re(rho)>0`.  This is the branch used in the numerical transforms.  Equation (6), together with zero jump ahead of the crack and prescribed negative remote traction on its faces, is the reference crack boundary-value problem.

## 3. First-order problem for a wavy front

Write the displacement and crack jump as `u=u0+u1+O(h^2)` and `d=d0+d1+O(h^2)`.  Then:

* `u1` satisfies the homogeneous Navier equation (1) away from the reference crack and has no remote loading;
* on the unchanged open crack faces it has zero first-order traction;
* on unchanged ligament it has zero first-order displacement jump;
* advancement and retreat of the front produce distributions supported at the reference edge, obtained by matching the square-root `d0` behind the edge and the inverse-square-root ligament traction ahead of it.

Rather than regularize those edge distributions by hand, I use the reciprocal (Bueckner--Rice) form of exactly the same problem.  A point-force-pair weight field supplies an adjoint solution of (1); reciprocity converts the effective edge loads into a SIF change.  Translation invariance supplies the zero mode: a constant `h` must give zero change of every SIF.

There is one additional, purely geometric condition.  For an exactly straight tilted front `h=sz`, all nonlocal edge terms vanish.  Resolving the fixed global shears in (3) gives, to first order in `s`,

\[
 K_2=K_{20}-h'K_{30},\qquad K_3=K_{30}+h'K_{20},\qquad K_1=K_{10}. \tag{8}
\]

This independently fixes the signs and coefficients of all local slope terms.  It also distinguishes the local SIFs requested here from SIFs left in fixed `x,z` axes.

## 4. Solution of the first-order problem

### 4.1 Weight functions and the front-response operator

Let `r>0` be distance behind a straight front and `zeta` be distance along it from the observation point to a force pair on the crack faces.  Define

\[
 C=\sqrt{\frac{2}{\pi^3}},\qquad d=\frac{2\nu}{2-\nu},\qquad
 H=\frac{1}{r^2+\zeta^2}
 \begin{pmatrix}
 r^2-\zeta^2&2r\zeta\\
 2r\zeta&-(r^2-\zeta^2)
 \end{pmatrix}.                                                \tag{9}
\]

Wiener--Hopf factorization of (6), followed by inversion of the ligament transform, gives the mode-I weight and the fixed-axis shear weight matrix

\[
 \mathsf h_1=C\frac{\sqrt r}{r^2+\zeta^2},\qquad
 \mathsf h_s=C\frac{\sqrt r}{r^2+\zeta^2}(I+dH).                \tag{10}
\]

The rows of `h_s` are `(K2,K3)` in fixed axes and the columns are force pairs in the fixed `(x,z)` directions.  Integrating (10) over `zeta` gives the ordinary two-dimensional weight `sqrt(2/(pi*r))`.  Its mode-I Fourier transform is

\[
 \widetilde{\mathsf h}_1(r,k)=\sqrt{\frac{2}{\pi r}}e^{-|k|r}.  \tag{11}
\]

For `k>0`, the short-distance expansion of the shear transform is

\[
 \widetilde{\mathsf h}_s=\sqrt{\frac{2}{\pi r}}
 \left[I-kr\begin{pmatrix}a_2&id\\id&a_3\end{pmatrix}+O(k^2r^2)\right],
 \quad a_2=1-d=\frac{2-3\nu}{2-\nu},\quad
 a_3=1+d=\frac{2+\nu}{2-\nu}.                                  \tag{12}
\]

To obtain the response to an advance, integrate the known base ligament traction against the weight function over the newly opened strip.  At an observation point separated from a narrow advanced strip, `r/|zeta|` is small, and (9)--(10) reduce to diagonal multipliers `(1,a2,a3)`.  The required edge integral is

\[
 \int_0^h \xi^{-1/2}(h-\xi)^{1/2}\,d\xi=\frac{\pi h}{2}.        \tag{13}
\]

The normalization `(1/sqrt(2*pi))*C*(pi/2)=1/(2*pi)` and removal of the uniform-translation zero mode therefore give the fixed-axis result below.  Adding (8) changes it to the required local basis:

\[
 \boxed{\begin{aligned}
 \delta K_1&=K_{10}\,\mathcal Qh,\\
 \delta K_2&=a_2K_{20}\,\mathcal Qh-K_{30}h',\\
 \delta K_3&=a_3K_{30}\,\mathcal Qh+K_{20}h',
 \end{aligned}}                                                   \tag{14}
\]

where

\[
 J[h](z)=\operatorname{PV}\int_{-\infty}^{\infty}
 \frac{h(z')-h(z)}{(z'-z)^2}\,dz',\qquad \mathcal Q=\frac{J}{2\pi}. \tag{15}
\]

The only Fourier identity needed to apply (14) is

\[
 \int_{-\infty}^{\infty}\frac{1-\cos u}{u^2}\,du=\pi
 \quad\Longrightarrow\quad
 \widehat{J[h]}(k)=-\pi|k|\widehat h(k),\qquad
 \widehat{\mathcal Qh}(k)=-\tfrac12|k|\widehat h(k).             \tag{16}
\]

In particular, `Q` annihilates a uniform translation and gives zero for a straight tilt.  For an advanced cosine crest it gives a negative SIF change, as expected for shielding.

**Independent calculation of the weight functions.** `elastic_weight_check.py` does not use (14).  It expands a finite-strip COD in `sqrt((x+L)(-x))*T_n`, transforms the basis exactly with Bessel functions, collocates the elastic symbol (6), and solves the adjoint system for point-force SIF weights.  The high-wavenumber part is treated analytically.  At `q=0` it returns `0.784473781135`, exactly the finite-strip closed form `sqrt(2/pi)*sqrt(1-1/30) = 0.784473781135`.  At `q=0.1, r=1, nu=0.3`, the spectral and independently integrated (10) matrices are

\[
 \begin{pmatrix}0.74739525&-0.02550885i\\-0.02550885i&0.69650044\end{pmatrix},
 \qquad
 \begin{pmatrix}0.74743660&-0.02548079i\\-0.02548079i&0.69647501\end{pmatrix}.
\]

Repeating for `nu=0,0.15,0.30,0.45`, the largest matrix discrepancy over all four values is `1.64e-4`.  Short-distance fits give the following direct checks of (12):

| nu | fitted a2 | exact a2 | fitted a3 | exact a3 |
|---:|---:|---:|---:|---:|
| 0.00 | 0.998966 | 1.000000 | 0.998966 | 1.000000 |
| 0.15 | 0.837257 | 0.837838 | 1.161099 | 1.162162 |
| 0.30 | 0.647391 | 0.647059 | 1.352549 | 1.352941 |
| 0.45 | 0.421048 | 0.419355 | 1.582300 | 1.580645 |

All matrices and fit values are saved in `weight_check.json`.

### 4.2 General energy perturbation

Linearizing (4), using (14), gives the general physical-coordinate formula

\[
 \frac{\delta G}{G^0}=\frac{2}{W}
 \left(B\,\mathcal Qh+\eta h_{,z}\right).                        \tag{17}
\]

For `h=epsilon*lambda*f(s)` in Part B, `Qh=epsilon*Qf` and `h_(,z)=epsilon*f_(,s)`, so the coefficient of `epsilon` is `2*(B*Qf+eta*f_(,s))/W`, as used in (20).  The constants are

\[
 B=1+a_2r_2^2+\frac{a_3r_3^2}{1-\nu},\qquad
 \eta=r_2r_3\left(\frac{1}{1-\nu}-1\right)
 =\frac{\nu r_2r_3}{1-\nu}.                                   \tag{18}
\]

For the prescribed cosine in Part A, the literal local term is `eta*h_(,z)`.  The nonzero `eta` is important: because modes II and III have different compliances, rotating a mixed shear can change `G` at first order.

### 4.3 Fourier inversion for the equilibrium front

Now set `h=epsilon*lambda*f(s)`, `s=z/lambda`, and let a prime on `f` mean `d/ds`.  On `exp(2*pi*i*n*s)`, `Q` has multiplier `-pi*|n|`, and (14) becomes

\[
 \kappa_1=\mathcal Qf,\qquad
 \kappa_2=a_2r_2\mathcal Qf-r_3f',\qquad
 \kappa_3=a_3r_3\mathcal Qf+r_2f'.                              \tag{19}
\]

At zeroth order, equilibrium is `G0=Gamma0`.  At first order, (17) gives the equation to be solved:

\[
 \frac{2}{W}(B\mathcal Qf+\eta f')=g(s).                          \tag{20}
\]

Since

\[
 g(s)=\sum_{n\ne0}q^{|n|}e^{2\pi ins}
 =2\sum_{n=1}^{\infty}q^n\cos(2\pi ns),                          \tag{21}
\]

the Fourier form of (20) is

\[
 \frac{2}{W}(-\pi B|n|+2\pi i\eta n)f_n=q^{|n|},
 \qquad n\ne0,\qquad f_0=0.                                    \tag{22}
\]

Define

\[
 \beta=\frac{2\eta}{B},\qquad
 F=\frac{W}{2\pi B(1+\beta^2)},\qquad P=\frac{W}{2B}.              \tag{23}
\]

For `n>0`, (22) yields

\[
 f_n=-F\frac{q^n}{n}(1+i\beta),\qquad f_{-n}=\overline{f_n}.     \tag{24}
\]

The division by `n`, rather than an additional `|n|`, is a useful check of the Fourier/Hilbert inversion.

All harmonics can be summed in closed form.  Put

\[
 \theta=2\pi s,\qquad
 \Delta=1-2q\cos\theta+q^2,\qquad
 \Phi=\arg(1-qe^{-i\theta})=\operatorname{atan2}(q\sin\theta,1-q\cos\theta). \tag{25}
\]

Then

\[
 \boxed{f=F(\ln\Delta+2\beta\Phi)}.                              \tag{26}
\]

Differentiating (26), and independently summing `Qf` using (24), gives

\[
 f'=\frac{4\pi qF[\sin\theta+\beta(\cos\theta-q)]}{\Delta},      \tag{27}
\]
\[
 \mathcal Qf=\frac{2\pi qF[(\cos\theta-q)-\beta\sin\theta]}{\Delta}. \tag{28}
\]

Substitution into (19) determines all three `kappa` arrays.  Another equivalent expression, useful as an equilibrium check, is

\[
 \mathcal Qf=Pg-\frac{\beta}{2}f',\qquad
 g=\frac{2q(\cos\theta-q)}{\Delta}.                               \tag{29}
\]

The front extrema follow analytically from (27):

\[
 \sin\theta+\beta\cos\theta=\beta q.                              \tag{30}
\]

`solve.py` solves (30) using `atan`, `asin`, and shifts by whole periods.  It finds the maximum of `kappa3` by complex-step differentiation, all derivative sign changes on a 4096-interval grid, and Brent root solves.  A bounded optimization and a separate 20001-point sampling confirm the global maximum.

## 5. How the reported numbers follow

### 5.1 Part A

At `nu=0.3`,

\[
 a_2=\frac{11}{17},\qquad a_3=\frac{23}{17},\qquad
 W=\frac{398}{175},\qquad B=\frac{7348}{2975},\qquad
 \eta=\frac{36}{175}.
\]

For `h=A*cos(kz)`, `k=2*pi/lambda`, (15)--(16) give

\[
 \mathcal Qh=-\frac{kA}{2}\cos kz=-\pi\frac{A}{\lambda}\cos kz,
 \qquad h'=-2\pi\frac{A}{\lambda}\sin kz.                         \tag{31}
\]

Substitution in (14) yields

\[
 \begin{array}{c|c}\hline
 C_1=-\pi&S_1=0\\
 C_2=-\pi r_2a_2=-33\pi/85&S_2=2\pi r_3=8\pi/5\\
 C_3=-\pi r_3a_3=-92\pi/85&S_3=-2\pi r_2=-6\pi/5\\ \hline
 \end{array}                                                      \tag{32}
\]

and (17) yields

\[
 C_G=-2\pi B/W=-\frac{7348\pi}{3383},\qquad
 S_G=-4\pi\eta/W=-\frac{72\pi}{199}.                              \tag{33}
\]

The corresponding numerical entries written by `solve.py` are

```text
C1  = -3.141592653589793     S1  = 0
C2  = -1.219677147864273     S2  =  5.026548245743669
C3  = -3.400312048591305     S3  = -3.769911184307752
CG  = -6.823654395086551     SG  = -1.136656638484749
```

### 5.2 Loading normalization and front amplitude

The zeroth-order equilibrium condition and (5) give

\[
 1=\frac{(1-\nu^2)K_{10}^2}{E\Gamma_0}W
 \quad\Longrightarrow\quad
 \texttt{K10\_scaled}=W^{-1/2}=\sqrt{\frac{175}{398}}
 =0.6630976492661631.                                            \tag{34}
\]

For `q=0.5`, (23) gives

\[
 \beta=\frac{306}{1837}=0.1665759390310289,\qquad
 F=0.1425924496743334,\qquad P=\frac{3383}{7348}.                 \tag{35}
\]

Equation (30) locates the front extrema at

```text
minimum: s = -0.0131798982898088, f = -0.1996409829063464
maximum: s =  0.4606395409681526, f =  0.1175984000297694
```

Thus `front_peak_to_peak = 0.3172393829361158` (roundoff at the last digit is immaterial).

### 5.3 Sixteen-point front and SIF table

Direct evaluation of (26)--(28), followed by (19), at `s=k/16` gives the following table.  These are the lists in `results.json`, in exactly the same order.

| k | s | f | kappa1 | kappa2 | kappa3 |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.0000 | -0.197675108922 | 0.895934784709 | 0.109047619734 | 1.148807063020 |
| 1 | 0.0625 | -0.143542304434 | 0.494688809188 | -0.804188910385 | 1.282611311879 |
| 2 | 0.1250 | -0.063326556516 | 0.073702081360 | -0.950481805847 | 0.814093330842 |
| 3 | 0.1875 | 0.004357120915 | -0.140080838222 | -0.801726071249 | 0.408889402114 |
| 4 | 0.2500 | 0.053844138573 | -0.238883428171 | -0.618384063226 | 0.135674632843 |
| 5 | 0.3125 | 0.087474427196 | -0.284411430398 | -0.451453727709 | -0.052057168911 |
| 6 | 0.3750 | 0.107883453155 | -0.303258466677 | -0.303058802967 | -0.189240321122 |
| 7 | 0.4375 | 0.116907347942 | -0.306552251115 | -0.166986864689 | -0.295818384632 |
| 8 | 0.5000 | 0.115632526045 | -0.298644928236 | -0.036349206578 | -0.382935687673 |
| 9 | 0.5625 | 0.104542540561 | -0.280280268044 | 0.095561253708 | -0.456644131977 |
| 10 | 0.6250 | 0.083608867134 | -0.249337316302 | 0.235800274961 | -0.519322343612 |
| 11 | 0.6875 | 0.052330322609 | -0.199960968602 | 0.392498926448 | -0.569026466415 |
| 12 | 0.7500 | 0.009793032648 | -0.119490485712 | 0.574765015332 | -0.595197458051 |
| 13 | 0.8125 | -0.044953544662 | 0.018893260711 | 0.786975871688 | -0.564281454494 |
| 14 | 0.8750 | -0.110876537102 | 0.268085516981 | 0.992082070386 | -0.375838210348 |
| 15 | 0.9375 | -0.176004076752 | 0.669814665946 | 0.945925043754 | 0.210566361293 |

### 5.4 Maximum of kappa3 and final checks

The two stationary points in `-1/2 <= s < 1/2` are

```text
s = -0.2426234609160694, kappa3 = -0.5955903157839334
s =  0.0368802723070562, kappa3 =  1.3614616911303534
```

The second is the global maximum, hence the last two JSON entries.

The executable checks in `solve.py` establish the following, independently of output formatting:

* a 65536-point DFT reproduces the first eight complex coefficients in (24) and the zero mean of `f`;
* the toughness has coefficients `q^n` through `n=8`;
* direct evaluation of `2*(kappa1+r2*kappa2+r3*kappa3/(1-nu))/W - g` at 2001 non-table points has maximum absolute residual `1.11e-15`;
* the equivalent relation (29), both front stationarity conditions, and the independently optimized `kappa3` maximum also pass their stated numerical tolerances.

To regenerate everything:

```bash
python3 elastic_weight_check.py
python3 solve.py
```

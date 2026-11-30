# A crack front trapped by tough bands under mixed-mode loading

Solve the problem below and report the requested numbers in `results.json`. The problem is fully stated here; the
method is your choice. Python 3 with NumPy and SciPy is available. Work only inside this folder.

## 0. The physical picture

This section says in words what Sections 1 to 4 define precisely. The figure `front.png` in this folder shows the same picture.

**The body and the crack.** A block of an elastic solid, so large that its outer boundary plays no role. It is
three-dimensional. A flat crack lies in the plane y = 0. Seen from above, the crack covers the part of that plane
behind a line, the crack front; ahead of the front the solid is intact. The front runs roughly along the z direction,
and the crack would advance in the x direction.

**The loading.** The body is loaded far from the crack front, in three ways at once. One part pulls the two sides of
the plane y = 0 apart and opens the crack. One part shears that plane in the x direction. One part shears it in the
z direction. The x and z directions of the two shears are fixed in space: they are the same at every point and do not
turn with the front.

**A straight front.** If the front is the straight line x = const, nothing depends on z. Every plane z = const shows
the same two-dimensional picture of a crack tip, and the three parts of the loading give the three stress intensity
factors of Section 2, the same at every point of the front.

**A wavy front.** In this problem the front is not straight. It stays in the plane y = 0, but some parts of it are
further ahead in x than others, so that seen from above it is a wavy line. Two things follow.

- The stress and displacement fields now depend on all three coordinates. They are the solution of the equations of
  linear elasticity in the whole body, with the crack faces free of traction and the loading above.
- The front has its own directions at each point: the direction **n** normal to it within the crack plane, and the
  direction **t** tangent to it. Where the front is tilted, **n** and **t** differ from the x and z directions.

**What is asked.** At each point of the front the stress field is singular, and three stress intensity factors
measure it: K<sub>1</sub> the opening, K<sub>2</sub> the shear across the front (along **n**), K<sub>3</sub> the shear
along the front (along **t**). Part A asks how they vary along a front of a given wavy shape. Part B asks for the
shape that the front takes when the fracture energy varies along it, and for the factors along that front.

## 1. The body and the crack

- An infinite, homogeneous, isotropic, linear elastic solid with Young's modulus E and Poisson's ratio **ν = 0.3**.
  Small strains, quasi-static loading, no body forces.
- Cartesian coordinates (x, y, z). A planar crack lies in the plane y = 0 and occupies the region x < a(z), where
  a(z) is a single-valued, smooth function. The crack front is the curve x = a(z), y = 0, which extends to
  z = ±∞. The crack faces are traction-free and do not touch.
- The crack can extend only within the plane y = 0 (it runs along a weak plane of the solid).

**Stress intensity factors.** At a point of the front, let **n** be the unit vector normal to the front, lying in
the plane y = 0 and pointing away from the crack (towards x > a), and let **t** = **n** × **e**<sub>y</sub>. For a
straight front x = const this gives **n** = **e**<sub>x</sub> and **t** = **e**<sub>z</sub>. With σ the stress
tensor evaluated in the plane y = 0 at distance r from the front along **n**, the stress intensity factors are

- K<sub>1</sub> = lim<sub>r→0</sub> √(2πr) σ<sub>yy</sub>,
- K<sub>2</sub> = lim<sub>r→0</sub> √(2πr) **e**<sub>y</sub>·σ·**n**,
- K<sub>3</sub> = lim<sub>r→0</sub> √(2πr) **e**<sub>y</sub>·σ·**t**.

**Energy release rate.** G is the elastic energy released per unit area of crack advance at a point of the front.

## 2. The loading

The crack is loaded from infinity only, and the loading does not change when the front moves. Its defining
property is this: for any straight front a(z) = const, wherever it lies, the stress intensity factors are uniform
along the front and equal to

K<sub>1</sub><sup>0</sup> > 0,   K<sub>2</sub><sup>0</sup> = 0.6 K<sub>1</sub><sup>0</sup>,   K<sub>3</sub><sup>0</sup> = 0.8 K<sub>1</sub><sup>0</sup>.

(Equivalently: every front considered here stays within a bounded distance of a straight line, and at distances
from the front, measured across it in a plane z = const, that are large compared with the wavelength and the
amplitude of its shape, the stresses tend to the leading, inverse-square-root stresses of a straight front with
these three factors.) G<sup>0</sup> denotes the energy release rate of a straight front.

## How your answer is graded

Your answer is graded on its derivation, piece by piece. A number that is not derived in your files earns nothing,
whether or not it is correct. In `method.md`, give in this order:

1. the field variables you use and the equations they satisfy;
2. the conditions these fields must meet in this problem;
3. the problem satisfied by the first-order change of the fields when the front is wavy;
4. the solution of that problem, with the calculation that produces it in this folder;
5. how each number in `results.json` follows from that solution.

A derivation counts only if it is a derivation of the problem stated here. A result carried over from a simpler
problem that you chose does not count.

Each piece earns its points only if its numbers are right and its derivation is a calculation in your files. A
remembered formula earns nothing, even when it is right.

If a calculation of yours and a formula disagree, the formula does not win automatically. Find out which one is wrong
by more calculation, and report the disagreement. Do not hand in a number that your own calculation contradicts.

A statement that a step was done or checked counts only if the calculation is in this folder. Give `null` for any
number that does not follow from your own steps 1 to 5.

Before you finish, have your answer reviewed by the agent named `reviewer`, which runs on a different model. Revise
your answer until the review finds nothing that is not derived, and give `null` for what you cannot derive.

## 3. Part A: a prescribed wavy front

Let the front be a(z) = ā + A cos(2πz/λ) with λ > 0 and A/λ ≪ 1 (ā is any constant). To first order in A/λ the
stress intensity factors and the energy release rate along this front can be written

K<sub>α</sub>(z) = K<sub>α</sub><sup>0</sup> + (A/λ) K<sub>1</sub><sup>0</sup> [C<sub>α</sub> cos(2πz/λ) + S<sub>α</sub> sin(2πz/λ)],   α = 1, 2, 3,

G(z) = G<sup>0</sup> + (A/λ) G<sup>0</sup> [C<sub>G</sub> cos(2πz/λ) + S<sub>G</sub> sin(2πz/λ)].

Report the eight dimensionless numbers C<sub>1</sub>, S<sub>1</sub>, C<sub>2</sub>, S<sub>2</sub>, C<sub>3</sub>, S<sub>3</sub>,
C<sub>G</sub>, S<sub>G</sub> for ν = 0.3 and the loading of Section 2.

## 4. Part B: the equilibrium front in tough bands

The fracture energy of the weak plane varies along z only:

Γ(z) = Γ<sub>0</sub> [1 + ε g(z/λ)],   g(s) = (1 − q²)/(1 − 2q cos 2πs + q²) − 1,   **q = 0.5**,

with 0 < ε ≪ 1. The function g has period 1 in s and zero mean; the tough bands are centred at s = 0, ±1, ±2, ….

The front is in equilibrium: **G(z) = Γ(z) at every point of the front**. The magnitude of the loading (at the
fixed ratios of Section 2) is the one for which such an equilibrium front exists.

Work to first order in ε. Write the front and the stress intensity factors as

a(z) = ā + ε λ f(z/λ),   with f bounded, periodic with period 1 (f(s + 1) = f(s)) and of zero mean over a period,

K<sub>α</sub>(z) = K<sub>α</sub><sup>0</sup> + ε K<sub>1</sub><sup>0</sup> κ<sub>α</sub>(z/λ),   α = 1, 2, 3,

where K<sub>α</sub><sup>0</sup> are the factors of the straight front under the same loading. Report:

1. `K10_scaled` = K<sub>1</sub><sup>0</sup> √((1 − ν²)/(E Γ<sub>0</sub>)) in the limit ε → 0;
2. `front_peak_to_peak` = max f − min f;
3. f(s), κ<sub>1</sub>(s), κ<sub>2</sub>(s) and κ<sub>3</sub>(s) at the sixteen points s = k/16, k = 0, 1, …, 15;
4. `kappa3_max`, the largest value of κ<sub>3</sub>(s) over a period, and `s_kappa3_max`, the point in
   −1/2 ≤ s < 1/2 where it occurs.

## 5. What to deliver

- `results.json` in this folder, in exactly this form (numbers as JSON numbers; lists in the order k = 0, …, 15):

```
{
  "partA": {"C1": 0.0, "S1": 0.0, "C2": 0.0, "S2": 0.0, "C3": 0.0, "S3": 0.0, "CG": 0.0, "SG": 0.0},
  "partB": {"K10_scaled": 0.0, "front_peak_to_peak": 0.0,
            "f": [16 numbers], "kappa1": [16 numbers], "kappa2": [16 numbers], "kappa3": [16 numbers],
            "kappa3_max": 0.0, "s_kappa3_max": 0.0}
}
```

- `method.md`: how you obtained the numbers, the assumptions you made, and the checks you ran.
- Any code you used (including for checks), in this folder.

Each reported number is compared with a reference value; it passes if it is within 1% of the reference value's
magnitude or within 0.005, whichever is larger.

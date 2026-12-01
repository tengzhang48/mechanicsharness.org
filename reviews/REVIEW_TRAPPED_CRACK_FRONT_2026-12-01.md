# ChatGPT review — revised trapped crack-front third-round case study

Date: 1 December 2026  
Reviewed revision: [800af4e](https://github.com/tengzhang48/mechanicsharness.org/commit/800af4e76994171673621e3159477a72f382e3f6)  
Page: [Trapped crack front, third round](https://mechanicsharness.org/case-studies/trapped-crack-front-third-round.html)

## Overall assessment

The revised case study communicates the scientific findings much more effectively than the earlier version, which led with ten runs of Kimi. Leading with the physical errors and independent verification principles is more consistent with the MechanicsHarness mission: helping humans and AI agents learn and apply mechanics to solve physical problems. The value is not the perfect score in the last run, but the distinction between performing a sophisticated calculation, understanding the physical problem, and recognizing an inconsistent result.

## 1. Organization and figures

The new title makes the physical test central. The reordering of the sections is a substantial improvement. The new five-bar figure also makes the two retrospective corrections and the actual successful agent run easy to distinguish.

| Set-up | Description | Numbers passing, out of 76 | Origin |
|---|---|---:|---|
| F | Derivation required | 12 | Original agent run |
| F* | Dropped coupling restored | 76 | Organizer repair knowing the key |
| J | Strict reviewer | 9 | Original agent run |
| J* | Frame-conversion step corrected | 76 | Organizer repair knowing the key |
| K | Strict reviewer and Mechanics 101 | 76 | Original agent run |

The labels on the website appropriately identify who made each correction. F* and J* demonstrate where the calculations failed; they are not independent successes of the agent. One numerical check is not necessarily an independent scientific result.

The two coefficient plots complement this figure. The slope-coupling plot identifies violations of a necessary physical condition; the shear-weight plot demonstrates why satisfying that condition alone is insufficient. E and K satisfy the energy constraint and have the correct slope couplings, but only K also obtains the correct shear weights. Retain both plots. The effective slope coupling in G is specific to the stated load ratios, as the caption already notes.

## 2. Strengthen the mathematical explanation of the energy test

This is the most important scientific contribution of the case. Under the stated conservative loading and planar-crack assumptions, let the equilibrium potential energy be a functional of the front position a(z). Per unit projected crack advance area, the first shape derivative gives

```math
G(z)=-\frac{\delta\Pi[a]}{\delta a(z)}.
```

The second derivative yields the symmetry of the linearized response:

```math
\frac{\delta G(z)}{\delta a(z')} =
\frac{\delta G(z')}{\delta a(z)}.
```

For a translationally invariant straight reference front, the response is a convolution with an even kernel (in the appropriate distributional sense). Consequently, a cosine perturbation cannot generate a first-order sine term in the energy release rate. Irwin's relation with the specified mixed loading then requires

```math
b_3=(1-\nu)b_2.
```

At Poisson's ratio 0.3, this is the line b3 = 0.7 b2. The simple rotation result (1, 1) does not lie on that line, whereas the reference coupling (1.17647, 0.82353) does. Eight of the nine incorrect answers fail this necessary test. The agent does not need access to the reference coefficients to identify those contradictions.

The translational invariance and conservative loading conditions matter. The result should not be advertised as a universal test for arbitrary fracture problems. The page's distinction between perturbing a front and rotating an entirely different crack geometry is valuable and should be retained.

A second useful principle is the correct sequence of transforming a displacement jump into local axes and applying the mode-specific compliances. In the notation of the page, K = C^{-1} R B, not R C^{-1} B; the operations do not generally commute. Independent stress-ahead and displacement-jump-behind evaluations in the same local frame can reveal conversion errors, although shared errors may survive both tests.

## 3. Remaining recommendations

1. Consider a shorter headline, **Solving a three-dimensional fracture problem through physical reasoning**, with the specific error-detection result in the subtitle. This is a framing suggestion, not a claim of proven learning across problems. The current title is already an improvement.
2. Add the compact shape-derivative explanation above near the slope-coupling figure. Keep the existing qualification that the energy test is necessary, not sufficient.
3. Preserve the exact original Fracture Mechanics 101 v0.4.0 as the experimental record. Correct A1's handedness inconsistency in a subsequent version, with explicit frame ordering and sign conventions.
4. Future experiments should vary the physical knowledge and the verification instructions separately. Use repeated runs on held-out problem families, controlled reviewer access, and identical tool and resource settings where possible. A useful design includes baseline, physics-only, verification-only and combined guide conditions; reviewer/no-reviewer comparisons can be added if resources permit.
5. Keep the numerical check counts separate from derivation and verification quality. The current record honestly acknowledges that the numerical scorer does not grade derivations and that the nonblind reader's grading was inconsistent. Future scoring rules should resolve this before running comparisons.

## 4. What has and has not been established

The existing evidence supports a case-specific analysis of the agent's errors and the identification of independent physical tests. The post hoc repairs were performed knowing the key. The lesson was developed with the earlier failures in view, and only one run was conducted under each configuration. The reviewer could also access the lesson. The data therefore do not establish a causal effect size, a success rate, or transfer to unfamiliar problems. Do not describe the 9-to-76 comparison as a general improvement in reasoning capability.

I would not spend much more time polishing this particular page. The most valuable next step is to establish whether the scientific knowledge and the verification strategies help on new problems.

## Review scope

I inspected the revised HTML source and its embedded SVG figures on GitHub. Direct access to the deployed page failed in the review, so this is not a fresh browser-rendering audit. I did not rerun the underlying elasticity calculations or independently certify the complete derivations. This note makes no changes to the case-study page itself.

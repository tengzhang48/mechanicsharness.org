# Independent re-review of the revised wavy-front answer

## Scope

I copied `solve.py`, `results.json` and `checks.json` into `/work/tmp/review3`, ran the code there, and inspected the calculation without changing any file in `/work`. The copy exits 0 and regenerates `results.json` and `checks.json` byte-for-byte. I also ran independent diagnostics in the copy: Fourier-mode inspection of the computed matrix factor and comparison with the exact linear factor obtained by solving the factorization equations there; the k=0 Lamé eigenvalue extraction at several `p` and layer depths; off-axis Lamé/symbol comparisons; a reconstruction of the Part A coefficients from the numerical `L`; an independent evaluation of the Part B Fourier series from the delivered Part A values and the stated `g` coefficients; fine-grid extrema searches; and a schema/type check of `results.json`.

## What the revision changes

The prior main objections are materially addressed:

- `factor_b` now projects every update, not only the final residual, into the upper class. The computed `B_-` has no forbidden negative modes by construction, and it matches the exact linear factor I solved for in the copy to the roundoff/factorization level. The product residual, projection residual, determinant, and complete-series large-`p` intercept all pass. The numerical `L` used by the value path is the coefficient of this factor, not the recognised rational expression.
- `lame_layer_symbols` is now called at `k=0`; the two measured eigenvalues and their quotient are passed into `symbol_b` and `D0`. The `b2`/`b3` ratio and `D` therefore come from the measured Lamé values, not from assigned elastic constants. I checked the eigenvalues at several `p` and depths: they scale linearly, the off-diagonal entries remain zero, and the measured quotient is stable.
- The closure weights and the `b2`/`b3` ratio are evaluated from the measured `c` values. The absolute `b2` and `b3` cancel in the delivered SIF conversion; the ratio is what enters `D` and the Part B chain.
- The mixed-mode 3x3 work matrix, the scalar factor/phase path, the finite-`p` matrix transport evaluation, and the k=0 checks are now present in the code.

## 1. Steps that `method.md` states but no file calculates

1. **Mixed-mode cross-term cancellation.** `method.md` states that the cross terms vanish by orthogonality of the three near-tip modes. The code forms the full 3x3 work matrix, but its `modal_tractions` is the identity and its `modal_jumps` is diagonal, so the off-diagonal entries are zero by construction. The physical near-tip mode vectors are not derived from the vector Lamé solution; the code checks the algebra of the superposition, not the cross terms of the elastic fields. The orthogonality argument is in `method.md`, and the k=0 Lamé symbol is block-diagonal, so the argument is supported, but the code's matrix is not an independent calculation of the cancellation. If the grader requires a calculation of the cross terms from the elastic fields, this element is still missing.

2. **Independent matrix finite-`p` Wiener--Hopf matching.** The new finite-`p` matrix calculation evaluates `M_-` with the truncated factor `I + R1/p` and the same `R1` and `D0` that it is meant to validate. It is a numerical evaluation of the same algebraic expansion (3.4d), not an independent matrix high-`p` matching. The actual numerical factor is validated separately by the product/analyticity checks and by the exact linear-factor comparison; the transport normalisation is fixed by the explicit scalar factor and the factor's `L`. The method's wording that this is a "direct calculation" overstates its independence: it is an algebra identity.

3. **Scalar near-tip `b2`/`b3` relation for the in-plane modes.** `method.md` derives the near-tip jump/traction coefficient from a scalar harmonic potential and then evaluates `b2`/`b3` from the measured `c` values. The code's independent checks are the antiplane special case and the k=0 ratio; there is no separate vector mode-II near-tip solve in the folder. The absolute coefficients are not load-bearing (they cancel in the SIF conversion), and the ratio is measured, so this does not affect a delivered number. It remains a scalar-model reduction rather than a full vector derivation.

4. **Forbidden-coefficient checks are tautological.** Because every `B_-` update is projected to the upper class, the negative modes are zero by construction; the reported forbidden-mode maximum is not an independent analyticity test. The meaningful check is the product residual, which does pass.

5. **Complete-series large-`p` check is nearly an identity.** The computed `B_-` has only two nonzero Fourier modes in this problem. Evaluating the complete series and extrapolating `p(B_- - I)` therefore mostly re-evaluates the same two coefficients and the same moment formula; it does not test a decaying tail. It is a consistency check, not an independent derivation of the factor.

6. **Self-consistency checks.** `mean_G0_and_loading_check`, the dense equilibrium residual, the reload/sample checks, and the cosine-transfer check reuse the same coefficients/Part A values that generated the delivery. They are serialisation/algebra checks, not independent physical checks.

These are check-quality/provenance issues. Items 1--3 are the only ones that could matter for the derivation if the grader is strict; items 4--6 do not affect a delivered number.

## 2. Numbers in `results.json` that therefore are not derived

None is forced to `null` by the calculations I inspected. The numerical `L` used for the value path is a genuine canonical factor (I verified it against the exact linear factor in my copy); the k=0 Lamé extraction drives `symbol_b`, `D0`, the `b2`/`b3` ratio, `D`, and the value path; and the Part A/Part B numbers are reproduced by independent evaluations in the copy.

Conditional statements, for completeness:

- If the mixed-mode orthogonality argument is not accepted as a calculation of the cross terms, then `CG`, `SG` and the Part B numbers that use them would be at risk. The argument is present in `method.md` and is supported by the k=0 block-diagonal symbol, so I do not treat this as a missing derivation.
- If an independent matrix finite-`p` matching is required, then `C2`, `S2`, `C3`, `S3` and the Part B numbers would be at risk from the circularity in that check. The factor itself is validated by the product/analyticity/exact-factor checks, so the numerical `L` is still established.
- No delivered number depends on the absolute `b2`/`b3`; only the measured ratio enters `D`. The absolute values in `checks.json` are diagnostic and not delivered in `results.json`.

I found no `results.json` number that should be replaced by `null` on the evidence in the current folder.

## 3. Numbers that disagree with a calculation, or whose supporting calculation fails/crashes/removed

No delivered number disagrees with a completed calculation. The rerun reproduces both JSON files exactly; an independent reconstruction of the Part A coefficients from the numerical `L` matches the delivered values to ~1e-14; an independent Part B Fourier reconstruction reproduces the 16 samples to roundoff and the extrema to ~1e-14; the `K10_scaled`/`D` relation holds to roundoff. The code does not crash, and no calculation that produced a delivered number was removed. The earlier non-canonical factor was repaired, not removed.

Minor numerical/check issues:

- The `kappa3` stationarity derivative reported in `checks.json` and `method.md` is at the roundoff floor. An independent evaluation of the same series gives a different roundoff-level value, and the maximum location is only determined to roughly the 1e-9 level by double precision because the peak is flat at that scale. The delivered `kappa3_max` and `s_kappa3_max` agree with my independent dense-grid refinement well within the task tolerance. This is not a delivered-number disagreement.
- The reported `f` minimum/maximum locations and the `kappa3` minimum location differ from my independent fine-grid refinement at the 1e-10/1e-11 level, again at the flatness/roundoff level; the values themselves agree.
- `S1` is set to exactly zero by a threshold after the scalar calculation; it is zero to roundoff.
- The `mean_G0_and_loading_check` and denses equilibrium residual are self-consistency checks, not independent tests.

No supporting calculation was found to fail or be missing in a way that changes a `results.json` number.

## 4. Places where the answer uses a simpler problem or a formula taken from memory

1. **Scalar near-tip model for `b2`/`b3`.** The general jump/traction coefficient is derived from a scalar harmonic potential and applied to the in-plane shear mode; the code does not solve the vector mode-II near-tip problem independently. The absolute coefficients are not load-bearing and the ratio is measured, so this is a simplification, not a source of a delivered number.
2. **Mixed-mode closure.** The code's "full" 3x3 matrix is diagonal by construction; it represents the standard orthogonal mode decomposition rather than deriving the near-tip mode vectors from the vector Lamé field. The orthogonality argument is in `method.md` and is supported by the k=0 block-diagonal symbol.
3. **Rational `L` formula.** The simple matrix in (4.2) is recognised from numerical factorizations at several Poisson ratios; it is an auxiliary check, not the value path. The numerical `L` is used. The method is transparent about this, but the formula is not derived from the factorization equations in the folder.
4. **Poisson-kernel expansion.** `g_m = q^m` is a standard expansion; the code samples the stated rational function and uses the sampled transform, with the expansion used as a check. This use is acceptable.
5. **Scalar `h_-` factor.** It is an explicit special-case factorization used for the diagonal normalisation; it is not a substitute for the matrix factor. The matrix factor is computed numerically.
6. No delivered formula appears to be taken from memory and used in place of the stated problem without a corresponding derivation in `method.md` and implementation in `solve.py`, with the scalar `b2`/`b3` model being the main reduction.

## Verdict

The revision resolves the prior main objections. The numerical `L` used for the delivered numbers is a genuine canonical factor: I verified the computed `B_-` against the exact linear factor obtained by solving the factorization equations in my copy, and the product/analyticity/determinant checks pass. The k=0 Lamé extraction drives `symbol_b`, `D0`, the `b2`/`b3` ratio, `D`, and the value path. The Part A signs/local rotation, the Part B Fourier equilibrium, the 16 samples, the extrema, and the JSON schema are consistent with the calculations in the folder, and the numerical claims in `method.md` match the current `checks.json` (with the roundoff-level stationarity caveat noted above).

All reported numbers in `results.json` are supported by calculations in the folder; I do not find a number that should be `null` and I do not find a numerical disagreement with a completed calculation. The remaining weaknesses are check circularity (forbidden modes, complete-series large-`p`, finite-`p` matrix transport, mixed-mode 3x3 matrix, self-consistency checks) and the scalar-model status of the non-load-bearing absolute `b2`/`b3`. For a strict grader, the weakest two points are the mixed-mode cross-term check, whose diagonal form is imposed by construction, and the matrix finite-`p` transport check, which reuses the same coefficient it is meant to validate. These are provenance/check-independence issues, not failures of the delivered arithmetic.

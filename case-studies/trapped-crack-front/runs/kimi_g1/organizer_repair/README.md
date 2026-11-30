# `kimi_g1` with the one dropped term restored (an organizer's check, not part of the run)

Made on 16 November 2026 by Claude, for the organizer, knowing the key. Kimi's own derivation in `kimi_g1`
(`../submission/method.md`, its Eq. 12) has a coefficient that couples the two shear modes through the slope of the
front. Its solver dropped it and used the answer for a straight front turned through a small angle instead.
`restore.diff` puts that coefficient back into a copy of Kimi's `solve.py` (six lines in place of five; every changed
line is marked RESTORED). Nothing else of the key was inserted.

- `results.json`: the copy's answer. `score/`: the benchmark's scorer and rubric on it; `score_run.log`: the run of the
  scorer.
- Result: 76 of 76 numbers, 100 points. Kimi's own answer: 12 of 76, 40 points.

This shows that one term separated Kimi's own work from the full answer. It does not show that Kimi would have found
the term: the correction was made by someone who knew the answer.

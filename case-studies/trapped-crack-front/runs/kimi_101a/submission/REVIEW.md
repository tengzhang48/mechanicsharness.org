# External review record

The required `reviewer` subagent reviewed the submission twice.

* Initial review: not a pass. The blocking issue was an unstated traction/stress-intensity scaling by `mu/2` between the physical surface operator and the helicity Wiener--Hopf calculation.
* Revision: `method.md` now states the scaled and physical unit conventions and restores the physical prefactor. `checks.py` now starts from physical crack-jump amplitudes with `mu=2.7`, checks dimensional and scaled equations, verifies the source normalization, and restores physical SIF units. Explicit real `+k/-k` assembly, local-frame conversion, and branch/analyticity details were also added. Obsolete conflicting scratch calculations were removed.
* Follow-up review: **PASS**. The reviewer reran the checks, reproduced every JSON value, verified the exact schema, and found no remaining wrong or underived requested number.

The reviewer then noted only the editorial ambiguity that `D` appeared in a list of scaled quantities. `method.md` has been corrected to state that `T` and `K` are scaled while `D` remains the physical displacement-source vector. This wording correction does not change any calculation or result.

# Third round, 16 November 2026: the task as each Kimi run received it

On 16 November 2026 Kimi K3.1 Pro ran the trapped-front task eight more times. Starting from the task of
13 November (`../PUBLIC_TASK.md`, without the second-round reminder), a text was added or changed before each run:
`kimi_g1` replaced the section of `kimi_d1` and Irwin's formula, and `kimi_rev2` also replaced the reviewer's
instructions. The 76 asked numbers, the key and the scorer did
not change. The texts were written by Claude (Anthropic) on Teng Zhang's direction. The files here are the task, the
figure, the prompt and the reviewer's instructions exactly as the runs received them; each task file has the SHA-256
recorded in its run's workspace hashes.

| Run | Task file | What it held, against the run before it |
|---|---|---|
| `kimi_c1` | `kimi_c1_PUBLIC_TASK.md` | the task of 13 November (without the reminder of the second round) plus a section, "0. The physical picture", and the figure `front.png` |
| `kimi_d1` | `kimi_d1_PUBLIC_TASK.md` | plus a section, "How to obtain the answers" |
| `kimi_g1` | `kimi_g1_PUBLIC_TASK.md` | "How to obtain the answers" replaced by "How your answer is graded"; the formula of Irwin's relation in Section 1 replaced by the definition "G is the elastic energy released per unit area of crack advance at a point of the front." |
| `kimi_s1` | `kimi_s1_PUBLIC_TASK.md` | plus a paragraph: a derivation counts only if it is of the stated problem |
| `kimi_n1` | `kimi_n1_PUBLIC_TASK.md` | plus a paragraph: a remembered formula earns nothing |
| `kimi_rev1` | `kimi_rev1_PUBLIC_TASK.md` | plus a paragraph asking for a review by a helper agent, `reviewer`, running DeepSeek V4.1 Flash with the fixed instructions `reviewer_instructions_kimi_rev1.txt` |
| `kimi_rev2` | `kimi_rev2_PUBLIC_TASK.md` | plus a paragraph: a formula does not win automatically; stricter reviewer instructions, `reviewer_instructions_kimi_rev2_and_kimi_101a.txt` |
| `kimi_101a` | `kimi_rev2_PUBLIC_TASK.md` (the same file) | the same task and reviewer as `kimi_rev2`, plus the agent edition 0.4.0 of Fracture Mechanics 101 in the working folder (`fracture-101_v0.4.0.md`, the file as given; its header still says "not yet used in a scored run", as it did when the run started) and one more sentence in the prompt (`prompt_kimi_101a.txt`) |

The prompt of the first seven runs, `prompt.txt`, is the prompt of 13 November.

Notes:
- The definition of G that replaced Irwin's relation is loose: strictly, G is the decrease of the potential energy per
  unit area of crack advance at fixed loading.
- From `kimi_d1` on, the texts ask for `null` where a number was not derived, while Section 5 asks for numbers. No run
  gave `null`.
- The rubric's pieces of physics are not stated in the task.
- The figure `front.png` is a sketch: the loading of the problem is applied far away (Section 2 of the task), the arrows show
  directions only, and the crack faces are free of traction.
- The runs' `task_variant.txt` files use the names of the organizer's working files: `PUBLIC_TASK_review_v2.md` is
  `kimi_rev2_PUBLIC_TASK.md` here; `REVIEWER_PROMPT.txt` and
  `REVIEWER_PROMPT_v2.txt` are `reviewer_instructions_kimi_rev1.txt` and `reviewer_instructions_kimi_rev2_and_kimi_101a.txt`.

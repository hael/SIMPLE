# The pose student's two bands from the teacher's FSC: reduced plan

Status, 2026-12-09: planned; decisions 2 and 3 are Hans's rulings. Premises checked at `3a2eab272` (master; radial
attention is not on it). Replaces Phases 1–3 of the full plan `pose_student_spectral_band.md` (2026-12-08, not on
master). Its Phase 0 record stands and is reused: base `b7533c070`, run directory, frozen cohorts, split receipts,
harness and FSC estimator. Depends on: that harness (validated: yes, Phase 0).

## 1. Why

Phase 0, five-seed means on two frozen teachers, unseen-particle map against the teacher at FSC 0.143:

| Teacher rows and cone alignment | Student input | Streptavidin | Hemoglobin |
| --- | --- | ---: | ---: |
| 15 Å | 15 Å | 4.26 Å | 6.78 Å |
| 8 Å | 8 Å | 3.47 Å | 4.34 Å |
| 8 Å | cut at 15 Å | 3.37 Å | 4.32 Å |

The band of the rows and the alignment decides the map (0.79 and 2.44 Å). The band of the input does not: cutting it
lost 5.3 and 0.4 points of top-10 agreement with dense search and no resolution. The two bands are therefore set
separately, and neither is a typed number: both follow the FSC of the teacher's half maps, which are reconstructed from
the training particles. Today's only production caller, `validate_pose_student`, passes 15 Å for everything.

A limit in Å does not serve every size. At 15 Å streptavidin (85 Å mask) is left with 8 rings, and that is where the
5.3 points went. The simulated medium assembly (26 rings at 15 Å) seeded fewer particles as its band widened: 9.4% at
15 Å, 4.3% at 8 Å (an earlier student and another metric). The input is therefore bounded in resolution elements
across the mask, not in Å.

## 2. Contract

- With `lp` given there is one band for rows, input and alignment, as today: the model, rows and tables equal the
  base's bit for bit at one thread and a fixed seed, and no line of the automatic mode runs. Every production caller
  keeps passing `lp` until decision 5 adopts.
- With `lp` absent the model stores both limits. Prediction builds its features on the input band and aligns over the
  cone on the alignment band, both read from the model. A model without the alignment key (every existing one)
  predicts as before.
- The shared core `simple_polar_student` keeps one band, the input's. The class student, refine3D, refine2D, the sieves
  and `STUDENT_LP_VALIDATE` are unchanged. No new command-line key: `lplim_crit` and `lpstop` exist.

## 3. Decisions and rulings

1. (2026-12-09) No radial taper. A hard input cutoff is the extreme taper and did not move the map, and the top-10
   recall that would select a taper did not track the map (streptavidin: 5.3 points lower, map 0.10 Å finer).
2. (Hans, 2026-12-09) Input band. The student's input ends at the ring of max(resolution at FSC 0.5, `mskdiam`/N),
   and never beyond the alignment band. N, the resolution elements across the mask, is 10 and is frozen for decision
   5. Its origin: the 8 Å input that Phase 0 validated is N = 10.6 on streptavidin and 12.5 on hemoglobin (measured
   on small particles; guessed for large ones). N = 10 gives 8.5 and 10 Å here and 20 Å for a 200 Å mask, an outer
   input ring of 16 to 18 on any particle whose box is 1.6 to 1.8 masks wide. This replaces the 8 Å bound ruled earlier the
   same day; no limit is typed in Å. The network is built on these rings only (a smaller input, not zeroed weights),
   so its angular sampling and training cost follow the input band.
3. (Hans, 2026-12-09) Alignment band. The teacher rows, the cone alignment and the dense reference use a low-pass
   limit set from the same FSC by refine3D's own rule (confirmed the same day): the resolution at `lplim_crit` (0.143)
   as `set_bp_range3D` finds it, bounded by `lpstop` when that is given, with no 8 Å floor.
4. One FSC curve serves both: the teacher's two unfiltered half maps beside `vol1` (`<body>_even_unfil.mrc`,
   `<body>_odd_unfil.mrc`, checked distinct), each under the zero-background `mask3D_soft` of `mskdiam`. Missing or
   identical half maps, a nonfinite curve or an input band under 8 rings (three ring-pair poolings): stop and ask
   for `lp`.
5. Verdict of Phase 2, frozen now. F is trained with `lp` omitted, A8 at an explicit 8 Å; seeds 1–5 paired, production
   width selection, on the reserved halves of the Phase 0 splits (about 3,200 and 20,000 particles, never read). Loss
   is resolution(F) − resolution(A8) at FSC 0.143; its one-sided 95% bound is the mean plus 2.132 standard errors.
   The automatic mode is adopted if the bound is below 0.15 Å on both specimens (guessed 2026-12-08; Phase 0's paired
   standard deviations were 0.07 and 0.04 Å). The gain with its bound, the cost per particle of training, prediction
   and alignment, recall and cone size are reported for Hans, not gated. Alignment cost 2.2–2.7 times more at 8 Å
   than at 15 Å (measured); `lpstop` is the bound if a finer band costs too much.
6. If F fails decision 5 on a specimen, one arm says why: Af, an explicit `lp` at F's alignment limit (one band,
   input not capped), same seeds. F against Af isolates the input band, Af against A8 the alignment band.
7. A scan of N, reported and not gated: N = 6, 8, 10 and 12 at F's alignment band, seeds 1–5, on the Phase 0 half of
   streptavidin (about a minute of training per point), with map, top-10 recall and training time per N. Hemoglobin
   is not scanned: its recall moved 0.4 points between 6.7 and 12.5 elements in Phase 0. Two small particles cannot
   fix N, so the scan is a lead, not a finding, and does not change N within this plan.
8. N on a large particle is unmeasured. The real set on record that would measure it is trpv1 (c2, 35,645 particles,
   box 256 at 1.2156 Å, `mskdiam=175`; paths in [the completed study](../completed/learned_pose_state_assignment.md)),
   where N = 10 puts the input at 17.5 Å. It is outside this plan (Hans, 2026-12-09: not now), so the size scaling
   stays unread on a large particle and is listed as open in the report.

Defaults taken without a question: the constant's name, `STUDENT_INPUT_NRES = 10.`; the alignment ring as one more
key of the pose student's own model header; the input's FSC criterion stays 0.5 (0.8 was considered; Phase 1 reports
the resolution at 0.8 so the two can be compared on both teachers).

## 4. Not in this plan

Tapers and gains. The neighbour-contrast curve of the full plan, its 95% rule, null curves and sector checks: the FSC
replaces them. The held-out particle margin and opposite-half teacher rows. Radial attention (rebase before Phase 1 if
it lands first). Alignment pruning (`student_align_pruning.md`). Changing `STUDENT_LP_VALIDATE`. A teacher for a larger
particle (decision 8).

## 5. Phases

| Phase | Work | Kind | Exit |
| --- | --- | --- | --- |
| 1 · Two bands | In `run_learn_pose_student`, when `lp` is absent: compute the FSC of decision 4, set the alignment band through the existing band logic and the input band by decision 2, build features, templates and network on the input rings, store the alignment ring in the model. `run_predict_poses` reads both. `lp` becomes optional for the private program. Run learning once per frozen teacher. | Identical with `lp` given | Explicit-`lp` learn and predict on streptavidin seed 1 reproduce the 8 Å teacher-row SHA-256 `f3b8a5f4…` and the model hash at one thread. A Phase 0 model predicts the same poses. A saved two-band model read back reproduces its predictions. Perturbing rings above the input band changes no feature tensor and does change the cone alignment's scores. Fast gate, `unit_numerics`, `pose_student` and `class_student` pass. Per teacher: the FSC curve, the resolutions at 0.8, 0.5 and 0.143, both rings and the training time. |
| 2 · Compare | Reuse Phase 0's five A8 models (hashes recorded); train F; predict, align and reconstruct both on the reserved halves. Then the scan of decision 7 on streptavidin's Phase 0 half. | Result-changing | Decision 5 per specimen, with the five paired differences, full FSC curves and costs. The scan's table per N. Adopted: `validate_pose_student` omits `lp` and takes its dense reference at the model's alignment band; `docs/algorithms/pose_student.md` updated. Not adopted: explicit `lp` stays, and decision 6's arm is run and reported. |

Unit tests of Phase 1: an FSC with planted crossings gives both rings; the input takes `mskdiam`/N for a fine teacher
and the FSC 0.5 ring for a coarse one, scales with `mskdiam`, and never passes the alignment ring; `lpstop` bounds the
alignment ring; each stop of decision 4 fires.

## 6. Rules and stops

Run under [the autonomous run policies](../../guides/how2run_autonomous_agents.md) and [the Slurm workflow](../../../docs/guides/slurm.md),
built as Phase 0 was (cluster GCC 15.2, Release). No new parameter, no margin moved, no code comment that cites this
plan. Stop on a frozen-input or split checksum mismatch, a reserved ID read before Phase 2's run is frozen, a failed
identity exit, or a file outside the table. No ruling waives the explicit-`lp` identity.

| File | What | Phases |
| --- | --- | --- |
| `src/main/learn/simple_pose_student.f90` and its tester | The alignment ring in the model header, the two band rules, their tests | 1 |
| `src/main/strategies/parallelization/simple_strategy_pose_student.f90` | Both bands in learning; prediction on two bands | 1 |
| `src/main/ui/simple_private_prgs.f90` | `lp` optional for `learn_pose_student` | 1 |
| `src/defs/simple_defs_hhcnn.f90` | `STUDENT_INPUT_NRES` | 1 |
| `src/main/commanders/simple/simple_commanders_pose_student.f90` | The validator's `map_fsc` moved to one owner that learning also calls, not copied (1); the validator takes the bands from the model (2) | 1, 2 |
| `src/main/learn/simple_polar_student.f90`, `simple_polar_feats.f90` | Only if the core cannot take an input band narrower than the calculator's | 1, if needed |
| `docs/algorithms/pose_student.md` | Adopted behaviour only | 2 |

## Progress

No entries. Phase 0 is recorded in the full plan.

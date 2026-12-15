# The HHCNN's convolution: the ring axis, the angular reach and the class student's kernel symmetry

Status, 2026-12-14: planned. The three arms ruled by the maintainer on 2026-12-14 ("Write it"); their details and
the verdict proposed. Base: `130961d73`. Supersedes: the "Students' network" row of the implementation notes'
README (planned 2026-11-19 as run `hhcnn_arch`, plan file not in the repository); its tied-templates arm is not in
this plan (section 4). Depends on: the pose student with the physical teacher and the alignment over the cone
(`a26f57437`; validated: yes, `completed/pose_student_physical_raw_picks_report.md`), the class student on raw picks
with the physical teacher (validated: yes, `completed/class_student_raw_picks_report.md`), the network's half ring
capped at twice π k_max (`NET_ANGLE_OVERSAMPLING`; validated: yes, measured 2026-11-11,
`docs/algorithms/pose_student.md`). Run: arun `hhcnn_arch` on the Dell.

Terms. The *HHCNN* (Harmonic Hermitian convolutional neural network, `src/main/learn/simple_hhcnn.f90`) is the
network both polar students share: three blocks of a 3 by 3 convolution on the polar Fourier half ring, circular
along the angle (with the conjugate wrap) and zero-padded along the ring, a modulus gate and a ring pooling, then a
readout of learned class templates correlated over every rotation (`docs/algorithms/pose_student.md`). The *pose
student* proposes a cone of projection directions (3D), the *class student* a shortlist of 2D classes. *A* is
today's network. An *arm* is A with one change. A *decisive read* is the unseen particles' map (pose student) or
their class averages (class student) against the teacher's or the truth's. *SE* is the standard error of a paired
mean difference over seeds.

## 1. Why

The students work: on bgal the unseen particles' map from the pose student's route is 4.32 Å at FSC 0.143 against
the full search's own 4.31 Å, and on streptavidin finer than the full search's (4.90 against 5.06 Å). The network is
a small part of the route's cost (0.1 to 0.6 ms a particle, against 0.5 to 5 ms for the alignment after prediction),
and a wider network rarely pays (the class student kept width 32 in 2 of 6 trpv1 learns, at 2 to 4 times the time).
Three properties of the convolution are fixed by construction, not by measurement:

- **The ring axis.** The convolution shares its weights along the rings and every block averages pairs of rings,
  yet the ring index is no symmetry of the data (the CTF, the noise power and the structure all depend on it). The
  readout sees what is left: bgal's 22 rings at its 15 Å band reach it as 2 radial bands (22, 11, 5, 2), the truth
  sets' 25 as 3. Views whose difference lies in the radial structure inside a band look alike to the templates.
- **The angular reach.** A kernel's two angle offsets share one weight, so a filter's angular response is
  a + 2b cos(mΔθ) and three blocks see seven angle samples, about 9° of the ring on bgal (140 angles over the half
  turn). Everything wider is left to the linear readout.
- **The class student's kernels are mirror-symmetric** although it has no mirror classes: `impose_symmetry` and
  `tie_kernel_grads` run whatever the network's `reflect` says. Nothing is lost (its templates are not symmetric),
  but its filters cannot respond oddly along the angle.

Each is a hypothesis about where the students lose accuracy, tested here as one arm against A. On the real sets the
teacher is broad (one dense search from nothing puts 6 to 69% of its directions within 6° of the reference
alignment), so a gain of the network shows first on the truth sets, where the teacher is the truth.

## 2. Contract

- The arms live outside the tree until the verdict: each is a patch on a `git archive` export of the base. Only
  what is adopted enters the tree, in Phase 4. No command-line key, no parameter.
- Every arm keeps the network's symmetries: rotation equivariance exact on the rotation grid, commutation with
  conjugation (the half ring with the conjugate wrap equals the full ring), the pose student's mirror invariance, and
  the same training step's weights at any thread count.
- The teachers, the rows, the training schedule, the design choice, the shift augmentation, the calibration, the
  alignment after prediction and the routes are the base's in every arm.
- refine2D, refine3D and solve3D never run the network; they are untouched. If an arm is adopted, the weights file
  and the changed student's model file raise their versions, and models of today's network are refused, as at the
  readout's change of 2026-11-07.

## 3. Decisions

1. (2026-12-14, Hans: "Write it") Three arms, each A with one change, read against A:
   - **R, rings as channels.** Each block's convolution runs along the angle only (three taps, symmetric as A's,
     shared over the rings), then a real ring-mixing matrix per output channel (`nk` by `nk`, all rings to all rings)
     acts pointwise in the angle; no ring pooling, so every block keeps every ring and the readout's eight bands
     cover all of them, split evenly (sizes differing by at most one: bgal's 22 rings in bands of 2 or 3; today's
     split puts the remainder in the last band, which without pooling would average bgal's outer 8 rings). Block 1's
     normaliser applies to the angular convolution's response at each ring, before the rings are mixed. About 54,000
     ring-mixing weights on bgal at width 16 (112 channels by 22 by 22); the templates grow with the bands, from
     272,000 trained weights on bgal (2 bands) to about 1.1 million (8). Both students.
   - **H, a full-ring angular filter.** In each block, after the 3 by 3 convolution (in block 1 after its normaliser,
     which is constant along the angle and so commutes with it) and before the gate, each channel is filtered along
     the angle by a real kernel over the whole ring (2 `pftsz` positions), symmetric (h(o) = h(−o): `pftsz` + 1
     free taps), with the conjugate wrap. It starts at the identity (h(0) = 1, every other tap 0), so the network
     starts as A. About 16,000 added weights on bgal at width 16 (112 channels by 141 taps). Both students.
   - **S, unsymmetrised kernels.** With no reflected score (`reflect=.false.`) the kernels are drawn and trained
     without `impose_symmetry` and `tie_kernel_grads`. The class student only; the pose student needs the mirror
     invariance.
2. **Outside the tree.** Every arm is a patch on the base's export, built Release (and Debug for the testers). An
   arm's change is confined to the network module, its tester and its bench; anything else is a stop.
3. **Sets**, read in place, checksums checked:
   - pose student, truth sets: the simulated medium assembly's `T200`, `T1000`, `T5000`, `T` (24,000) and the
     centred test half `S`, `/data2/agent_runs/student_speed/scratch/keep/sets/`, the truth as the teacher and the
     truth map; eight training seeds;
   - pose student, real sets: bgal, streptavidin and trpv1 with the three frozen solve3D teachers each of run
     `pose_raw` (`/data2/agent_runs/pose_raw/scratch/keep/teachers/<set>_t<t>/`, `validate_pose_student
     dir_refine=`, that run's command lines), three training seeds a teacher, nine pairs a set; each teacher's
     reference recomputed once on this base in Phase 0 and frozen, the same for every arm;
   - class student: `validate_class_student` on the raw picks of streptavidin
     (`/data/10335-streptav/tst/1_import_particles/tst.simple`, `nsample=5000 ncls=30 mskdiam=85`), bgal
     (`/data2/bgal_addon/1_import_particles/bgal_addon.simple`, `2500 50 180`) and trpv1
     (`/data2/trpv1_c2/1_import_particles/trpv1_c2.simple`, `2500 50 175`), `nthr=24`, seeds 1 to 8 (each seed its own
     solve2D teacher; arms at one seed share the seed and the drawn training set, not the teacher).
4. **Reads**, per set and seed:
   - pose student, decisive: the unseen particles' map from the committed poses, FSC 0.143 and 0.5 against the truth
     map (truth sets, on `S`) or the teacher's map (real sets, `validate_pose_student`'s report);
   - pose student, agreement: the seeded share; the cone holding the truth's or the reference's direction; the
     committed direction within 6° of it; the held-out recovery and seeded share of the model header;
   - class student, decisive: the class averages of the committed assignment against the teacher's, FRC 0.5;
   - class student, agreement: the committed class's agreement with the reference; the candidate list holding the
     reference's class; the share given a shortlist;
   - both, reported and not judged (Hans, 2026-11-15: the students are not closed by cost on small sets): training
     time, prediction and alignment time per particle, and `test=pose_student_bench`'s kernels per arm.
5. **Verdict, written now.** Paired by seed (by teacher and seed on the real 3D sets); a read is better or worse when
   the mean paired difference lies beyond twice its SE in that direction. An arm is adopted for a student when:
   - (a) it is worse on no read of decision 4 on any of that student's sets; and
   - (b) it is better on a decisive read on at least two of the pose student's seven sets, or on at least one of the
     class student's three sets (the counts guessed).
   If two arms pass for a student, their combination (R with H's filter; S with the passing arm) is read against the
   better of the two by the same rule; adopted if it passes, else the arm with the larger mean decisive gain over the
   sets. Otherwise A stays and the record goes to `rejected/`.
6. **Screen.** Phase 2 reads every arm at seeds 1 to 3 on `T1000`, bgal's first teacher (3D) and bgal (2D). An arm is
   dropped for a student when no read of decision 4 moves beyond A's three-seed range in the better direction on any
   screening set, or when a decisive read lies beyond A's range in the worse direction on every screening set.
7. **One schedule.** Every arm trains with A's schedule, design choice (the pose student 16, 32 and, from 10,000
   rows, 64 channels by the held-out rule; the class student 16), shift augmentation, early stopping and calibration.
   No capacity control is run. H and S add few weights. R adds many, mostly templates (decision 1), but those are the
   readout's radial bands, the information the arm tests; whether they overfit shows on the small sets (`T200`,
   `T1000`) and in the held-out reads. The bench reports each arm's cost.
8. **Order and load.** The arms of one set and seed run back to back with A, their order rotated by seed, each job
   alone at 24 threads with the one-minute load recorded before and after.

Defaults taken without a question: the file's name (the README's planned name named the tied-templates arm, which
this plan does not run); R's ring-mixing matrices start at the identity; H's kernel spans the whole ring rather than a
band of angular orders; the combination rule of decision 5.

## 4. Not in this plan

- The tied templates of the 2026-11-19 row (templates computed by the network from the references, with a transfer
  test to another teacher's references): a readout change whose question is transfer, not the convolution. A plan of
  its own.
- The shift. No convolution that keeps the phases removes it, and the phase-free variants learned nothing or almost
  nothing (the modulus-only head, the power-spectrum student); the alignment after prediction owns it.
- Real-space equivariant networks (Worrall's Harmonic Networks, group CNNs, E(2)-steerable networks): they trade
  exact rotation on the search's grid, the per-ring CTF and noise weighting and the search's own polar memo for
  translation equivariance, which the record shows is not where the students lose.
- Width and depth beyond the design choice; the readout; the teachers; the alignment after prediction; the routes;
  the stream (`class_student_stream.md`).
- Any file outside the table.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | measurement on the base | the sets' and teachers' checksums; A's reads at seeds 1 to 3 on the screening sets, frozen |
| 1 | patches outside the tree | `unit_numerics`'s HHCNN and student suites on every arm's Release and Debug build; H's wiring check; the bench |
| 2 | experiment | decision 6 |
| 3 | experiment | decision 5 |
| 4 | result-changing for the students (if adopted) | fast gate; `unit_numerics`; the `pose_student` and `class_student` workflow tests; `validate_pose_student` and `validate_class_student` on bgal |

## 6. Acceptance

- A's spreads come from Phase 0 (*measured*) and Phase 3's own A runs (*measured*, paired); the screen's ranges are
  frozen at Phase 0's exit, before any arm is read. The 2 SE rule is the record's
  (`completed/class_student_raw_picks.md`, `completed/pose_student_physical_raw_picks.md`); the set counts of
  decision 5 (b) are *guessed*.
- H's wiring check: with h held at the identity (its gradient zeroed), H's build trains A's weights byte for byte at
  a fixed thread count on `T1000` seed 1.
- Each arm's testers: the Hermitian contract (a rotation by one grid step moves every feature map by one step, bit
  for bit; conjugation; the half ring equals the full ring), the mirror invariance (R and H with `reflect`), the
  gradient checks, the templates' set-up across a team, the weights' round trip and the toy problem; S's tester
  asserts that the kernels of a network without the reflected score are not symmetric after training. The training
  step's identity across thread counts is the bench's check (`test=pose_student_bench`), run on every arm.
- Reported, not gated: the seed-1 class averages and unseen maps of A and of each arm that reaches Phase 3, for Hans
  to inspect; the costs of decision 4.

## 7. Common rules and stop conditions

- No new parameter; no floor or tolerance relaxed; fix as you go with a file-table row first; the thread policy (the
  arms' new loops tested at 24 threads, repeated). Code comments are self-contained: none cites this plan, a
  decision, a section or any other document.
- Stops: a set or frozen teacher whose checksum fails or that this base cannot read; an arm that would have to give
  up a symmetry of section 2; H's wiring check fails; a change outside the network module, its tester and its bench
  before Phase 4; a training step whose weights depend on the thread count.
- Gates no ruling may waive: the symmetries of section 2 in the testers, H's wiring check, decision 5 (a).

## 8. Phases

- **Phase 0, baseline.** Pin the base; Release and Debug builds, the fast gate, `unit_numerics`; the machine and load.
  The sets' and teachers' checksums; one `validate_pose_student dir_refine=` on bgal's first teacher, seed 1 (the
  frozen teachers load on this base, or stop); each real teacher's reference recomputed and frozen
  (`REFERENCE_MD5SUMS`). A at seeds 1 to 3 on the screening sets; one case run twice at 24 threads (the same
  weights); `test=pose_student_bench` on A.
  Exit: A's screening reads with their ranges in Progress, the references' checksums, the bench table.
- **Phase 1, the arms.** R, H and S as patches on the export, with their tests (section 6) in the HHCNN tester and
  their kernels in the bench.
  Exit: every arm's build passes `unit_numerics`'s HHCNN and student suites (Release and Debug); H's wiring check
  holds; the bench table per arm (forward, backward, a training step of 256 at one thread and at 24) with its
  step identity across thread counts.
- **Phase 2, the screen.** Decision 6.
  Exit: the screening table and each arm's continue or drop, per student, in Progress.
- **Phase 3, the matrix.** The surviving arms and A on every set at every seed (decision 3), then a combination if
  decision 5 calls for one.
  Exit: the paired tables (mean, difference, SE per read and set) and decision 5's verdict per arm and student.
- **Phase 4, adoption or record, and the report.** Adopted: the arm into the tree with its tests, `CNN_WEIGHTS_VERSION`
  3 and the changed student's model version raised (`POSE_STUDENT_VERSION` 5, `CLASS_STUDENT_VERSION` 3), the
  algorithm pages updated. Rejected: the record beside this plan as `hhcnn_convolution_arms_rejected.md`, which the
  maintainer moves to `rejected/`. The report `hhcnn_convolution_arms_report.md` either way.
  Exit: section 5's Phase 4 gates, or the rejected record; the report.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/learn/simple_hhcnn.f90` | the arms: R's angular convolution, ring mixing and even band split, H's angular filter, S's symmetry switch; the weights file's version | 1 (export), 4 |
| `src/main/learn/simple_hhcnn_tester.f90` | the arms' tests and H's wiring check | 1 (export), 4 |
| `src/main/learn/simple_hhcnn_bench.f90` | the arms' kernels timed, the step's identity across threads | 1 (export), 4 |
| `src/main/learn/simple_pose_student.f90`, `simple_class_student.f90` | the model versions, if the arm is adopted | 4 |
| `src/main/learn/simple_polar_student.f90` | the network's construction, if the adopted arm changes its arguments | 4 (if needed) |
| `docs/algorithms/pose_student.md`, `docs/algorithms/class_student.md` | the network's description | 4 |
| `doc/implementation_notes/planned/hhcnn_convolution_arms_rejected.md` | the record, if no arm is adopted | 4 |
| `doc/implementation_notes/README.md`; this plan; `hhcnn_convolution_arms_report.md` | the record | all |

## Progress

(one entry per phase, written by the run)

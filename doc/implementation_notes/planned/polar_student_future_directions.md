# Polar students: directions beyond the supervised assignment

Status, 2026-12-17. Section 7.5 records the bgal experiments and the proposed nine-dataset evaluation.
The other open ideas remain exploratory. Base: `5c9de89d7` (first written 2026-11-12 on
`f2e907c24`). The supervised 2D student is `completed/class_student_2D.md`; the 3D student is
`docs/algorithms/pose_student.md`. Each open idea lists what it would give, what it needs, the pitfalls, and the
first measurement that would decide whether to pursue it. Settled ideas keep their section number, cut to a short
record, because completed and rejected notes cite them by number.

| Section | Idea | Where it stands |
|---|---|---|
| 1 | Rotation-invariant embeddings from the HHCNN | Open, not tried. |
| 2 | A shift-robust front end | Settled 2026-11-18: no front end. Both students align after prediction; a learned centring network was rejected. |
| 3 | Generative models of the polar transform | Open, not tried. A related denoised-particle objective was removed from the code on 2026-10-01. |
| 4 | The angle cap in the polar machinery | Open; its measurement has not been run. |
| 5 | The continuous machinery after prediction | Open; not measured. |
| 6 | The candidate list as a neighbourhood | Adopted by both students. |
| 7 | Common lines inside the network | Shared-volume templates improved bgal shortlists in three seeds. The [nine-dataset plan](#nine-dataset-evaluation-plan) tests repeatability, search cost and encoder transfer. |

## 1. Rotation-invariant embeddings from the HHCNN

**The observation.** The network is rotation-equivariant along the angle. Its convolutions are circular on
the half ring with the conjugate wrap, and its gate and ring pooling act pointwise. The readout takes the
angular Fourier coefficients F_ch,band(m) of its map (orders m = 0 to 16, eight channels by eight ring
bands). An in-plane rotation by α multiplies F(m) by exp(-i m α). Invariant summaries follow:
- **power invariants** |F(m)|^2: about 1,100 numbers, cheap, but blind to the relative phase between
  orders;
- **bispectrum-type invariants** F(m1) F(m2) F*(m1 + m2) over chosen triples: complete up to rotation, and
  without bias from Gaussian noise in expectation. The cryo-EM literature uses bispectrum invariants with
  steerable PCA for class averaging (ASPIRE); here they would be taken on learned feature maps;
- **the class posterior** of a trained student: invariant by construction (the readout maximises over
  rotations), but limited to the teacher's classes.

**Three ways to obtain one.**
1. *From a trained student* (comes almost free with the 2D student). Uses: novelty detection in the
   stream (a confident-nowhere particle far from every template is a view the pool lacks, and a group of
   them is the signal to add classes); splitting a class whose members' embeddings are bimodal; merging
   classes whose member clouds overlap; a per-particle fit score beside `cavg_quality`.
2. *Fixed invariants without training.* Bispectrum invariants of the polar Fourier rings, compressed by
   PCA. Use: class proposals for millions of particles by mini-batch k-means or a nearest-neighbour graph,
   to seed solve2D instead of random references. The cost is linear: at the 3D student's 670 particles
   per second, a million particles in about 25 minutes on 24 threads.
3. *Self-supervised training of the HHCNN* (contrastive). Two augmented copies of one particle (rotation,
   shift, noise, another defocus's CTF) map to the same invariant vector, and different particles apart.
   Rotation invariance comes from the architecture; shift and CTF invariance are learned. The data sets of
   millions of particles supply the volume this needs. Section 7 argues for the opposite design: features
   that rotate with the particle and are tied to 3D through common lines.

**Pitfalls.**
- **The CTF.** Untrained invariants of CTF-multiplied data cluster by defocus. Option 2 needs phase
  flipping or Wiener filtering first; options 1 and 3 learn around it.
- **Shift.** The readout invariants are not shift-invariant, since the network sees complex Fourier values
  whose phases move with a shift.
- **Mirror.** The 2D search treats a class and its reflection as distinct. In the HHCNN's mirror convention,
  reflection conjugates each angular harmonic. Its power is identical for the two images, even when the order
  m is recorded. To distinguish them, retain a phase-sensitive quantity such as the imaginary part of a complex
  bispectrum triple, which changes sign under reflection.
- **Invariants discard angular structure.** The pose student's first head pooled rotation-invariant
  statistics (harmonic magnitudes among them) and was replaced because it lost the angular structure that
  tells views apart (`docs/algorithms/pose_student.md`, the readout). Power invariants carry the same risk for
  clustering.

**First measurement.** On the fixed 2D teachers of the supervised plan: do clusters in embedding space
reproduce the teacher's classes (adjusted Rand index), and does the distance to the assigned template
predict which held-out assignments are wrong?

## 2. A shift-robust front end — settled

**Settled 2026-11-18: no shift-robust front end.** The idea was a step before the student that would make it
tolerate the picking error, either a centring step or a learned equivariance to shifts. What was decided instead:
- **The class student** predicts on the raw picks, then aligns each particle over the shift disk against the class
  averages of its candidate list (adopted 2026-11-16, `completed/class_student_raw_picks.md`; section 6).
- **The pose student** takes the solve2D run's shifts as its centring and aligns over its cone after prediction
  (Hans's centring policy, 2026-11-18). Predicting on raw picks was measured and not adopted
  (`completed/pose_student_physical_raw_picks.md`, Phase 4).
- **The learned centre estimator**, the remaining candidate here, was rejected before launch on its measured
  ceiling (`rejected/center_student.md`, `rejected/center_student_ceiling.md`).
- **The shift-invariant front ends learned almost nothing:** a power-spectrum student, and the amplitude channel
  (rejected 2026-11-16).

The measurements behind it (2026-11-13): the real sets' picking error has a median of 8 to 10 Å and a 90th
percentile of 16 to 22 Å; classical centring brought 19% of trpv1's picks within 3 Å of the converged shift; the
full polar search reached 36% after three passes, against 69% between two converged solve2D runs.

## 3. Generative models of the polar transform

A network that predicts the clean polar Fourier transform of a particle at its read-out pose could serve
two purposes:
- **denoising for alignment:** match against a denoised particle and keep the noise model for the
  likelihood;
- **shift-invariant registration by design:** align raw particles to their own generated clean version.

It needs:
- a decoder, which the HHCNN has not, and a loss that respects the Euclidean objective's noise model;
- a guard against the model's own reference bias, for example training on one half and applying it to the
  other.

**Related history.** Alignment against denoised particles existed in another form: `denoise_project` with the
hybrid objective `objfun_den`, removed from the code on 2026-10-01 (`rejected/denoise_project_flex3d_generative.md`;
no measured verdict is recorded there). ARCHER ([arXiv 2608.22029](https://arxiv.org/abs/2608.22029)) feeds a
denoised copy of each particle to its pose network; the measured gain was confined to fine precision (median error
5.07° against 5.22° on held-out simulated proteins, the fraction within 15° unchanged).

**First measurement.** Whether polar alignment of denoised particles against the same references beats raw
alignment, on truth-pose simulated data at the SNR of the fixed sets.

## 4. The angle cap in the polar machinery

The student caps its network's half ring at twice the band's angular sampling limit (2 π k_max). bgal
trained twice as fast with its reads inside the seed spread, and the student lost accuracy at 1 π k_max.
The polar calculator still sizes its half ring from the mask (`magic_pftsz`), which oversamples a
low-pass band 2 to 3 times at the native box. On cropped solve3D stages it lands near 1 π k_max, where the
student failed. This was raised with Cyril on 2026-11-11.

**First measurement.** A refine3D stage at a fixed crop with the calculator's half ring at 1, 1.5 and
2 π k_max: the search's accuracy against truth poses and its time.

## 5. The continuous machinery after prediction

After the 3D student, the fastest route to a refined map is the continuous pose refinement
(`refine3D_auto refine=cont`) from the student's poses and aligned shifts, with no polar search. As of
2026-11-12 it did not yet match the polar machinery's quality, and the maintainer was working on it. The same holds
in 2D for continuous in-plane refinement after the 2D student's assignment.

**First measurement.** The student's poses and shifts into `refine3D_auto refine=cont`, against the same
poses into `refine3D_auto prob_neigh_mode=geom`, at equal iterations on bgal.

## 6. The candidate list as a neighbourhood for the alignment after prediction — adopted

**Adopted by both students.** Instead of trusting the network's mode, each particle is aligned after prediction
over the network's whole candidate set, at every in-plane rotation and over the shift disk. The network serves as
a neighbourhood structure, not as an answer (Hans, 2026-11-16).
- **The class student** aligns over every class of its candidate list. On raw picks the list held the reference's
  class for about 90% of particles while the mode agreed for about a third, and aligning over the list beat
  aligning against the predicted class alone on all three sets (`completed/class_student_raw_picks.md`, Phases 0
  and 2; adopted 2026-11-16).
- **The pose student** aligns over every direction of its cone with its mirror partner (at most 128 references).
  Aligning over the mode's mirror pair alone agreed with the reference far less often and was removed
  (`completed/pose_student_physical_raw_picks.md`, Phase 2; `docs/algorithms/pose_student.md`). The same route on
  raw picks, with no 2D shift, was measured and not adopted (section 2).

## 7. Common lines inside the network: a learned feature volume

Added 2026-12-15 from a discussion of representation learning, after reading ARCHER
([arXiv 2608.22029](https://arxiv.org/abs/2608.22029)) and NUViT ([arXiv 2610.32041](https://arxiv.org/abs/2610.32041)).
Extended 2026-12-17 with two ideas from PatternFormer ([arXiv 2608.12286](https://arxiv.org/abs/2608.12286)).
The supervised comparison has reached the bgal pilot. The terms below introduce the later experiments
for readers coming from cryo-EM.

### Words used in this section

| Term | Meaning here |
|---|---|
| Features | The numbers a network computes from a particle before it decides anything (its representation). The polar Fourier transform is a fixed, hand-made representation; a network learns its own. Each kind of number computed per Fourier sample is a channel. |
| Encoder | The part of a network that computes the features. In the HHCNN, its three convolution blocks. |
| Training, loss | Adjusting the network's numbers (its weights) to make a score, the loss, smaller. The pose student's loss is the mismatch between its predicted posterior and the teacher's. |
| Gradient | How the loss changes when each weight changes. Training steps the weights downhill along it (the pose student uses the Adam rule). |
| Pretraining, tuning | Pretraining: learning features once, on all the data available, for a general task. Tuning: adapting them afterwards to one task or one data set, usually by training only a small part. |
| Warm start | Starting a network's training from weights learned on another data set or task instead of from random values. |

### 7.1 The question

Can the pose student give better shortlists if its templates share one 3D structure? Two clean, centred
projections of the same molecule sample the same Fourier values along the line where their planes intersect.
Locating that line from one noisy pair is difficult (7.7). A shared 3D volume lets many views constrain its values
at once. The first question is whether that constraint helps the supervised student on one data set, at a fixed
search budget. Learning across molecules and using the features to infer poses from scratch are later experiments.

### 7.2 How common lines enter reconstruction

Write the projection-matching objective of a data set as the sum, over particles i, of |y_i − S_i V|². Here y_i is
the particle's Fourier transform (CTF and whitening left out for clarity), V the volume's transform, and S_i the
operator that cuts the central section at particle i's pose.

For fixed poses, backproject the sections to form $b=\sum_i S_i^* y_i$, where the star denotes the adjoint.
The least-squares reconstruction solves $HV=b$ with $H=\sum_i S_i^* S_i$. Substituting that solution into
the loss gives $\sum_i \|y_i\|^2-\langle b,H^\dagger b\rangle$, where the dagger inverts the observed modes.
Expanding the last term pairs every backprojected section with every other one, including itself. SIMPLE's
reconstruction solves $(H+\Lambda)V=b$, with unit noise per shell and an optional shell prior $\Lambda$, so its
version of the last term has $(H+\Lambda)^{-1}$ in place of $H^\dagger$.

In the idealization where each sample lands on a voxel and $H$ is a diagonal count of observations, two
distinct, nonparallel sections contribute to their pair term at the voxels they share along their common line.
In SIMPLE, Kaiser–Bessel interpolation couples neighbouring voxels. The inverse normal operator can couple
samples beyond the intersection, and each particle's term with itself can change when the poses change.
Many projections still constrain the same Fourier values through one volume, without an explicit search over
particle pairs. [SIMPLE reconstruction and normal equations](../../../docs/algorithms/reconstruction.md#solve)

During ab initio reconstruction the poses are unknown and a particle can fit several orientations at low
signal. A probabilistic search can retain and weight several poses, and a coarse-to-fine search can defer
fine angular distinctions. In the first student experiment the teacher supplies those pose probabilities.

### 7.3 Where common lines are in today's HHCNN

The teacher scores particles against the training set's reconstructed map. Each of the student's 500
mirror-pair classes starts with the untrained network's response to a reprojection of that map. During training the
templates change independently, so nothing keeps two of them consistent along their common line.
[Current student and readout](../../../docs/algorithms/pose_student.md#model)

### 7.4 Putting them in: templates cut from one learned feature volume

Replace the free templates by polar sections of a learned 3D Fourier volume, with several Hermitian feature
channels per voxel. Cut each section in the frame of its mirror pair's representative, then apply the same
ring-band and angular-harmonic readout used for scoring. Two templates that sample the same 3D coordinate
share its value before that readout.

**Point group and starting values.** Keep the volume symmetric under the point group: put each gradient back at
every symmetry-related orientation, as the reconstruction inserts each particle (bgal and streptavidin are D2,
trpv1 C4). Start the volume where today's templates start: reconstruct it from the untrained encoder's responses
to reprojections of the teacher map, computed with a unit CTF.
[Reconstruction forward model](../../../docs/algorithms/reconstruction.md#forward-model)

**What the geometry guarantees.** On clean, centred projections with identical sampling and scaling, a radial
encoder receives identical values along a common line. Mixing radii or channels along that line, pooling radial
neighbours, and applying a pointwise modulus gate all preserve this equality. The HHCNN's angular convolution
also reads the adjacent lines, which generally lie in different planes for the two views. Giving up that angular
context may cost accuracy. Real weights and a modulus gate preserve conjugation on the half ring, so grid
rotations and reflections permute the encoded lines in the same way as the input.

**What the particle supplies.** Today's input uses a scale computed from the power in the whole image band.
Even two clean views can give a common line different amplitudes under this normalization. The input builder
also retains the ring mean of the squared CTF, which loses the angular profile of an astigmatic CTF. For both
radial models in 7.5, take the centred complex line from the calculator, apply a common fixed radial scale and
pass the calculator's CTF profile at the same radii and angle beside it. This gives the encoder a chance to
estimate clean features. Different CTF zeros and independent noise limit the agreement attainable on particles.
Keep the scaled line itself as one output channel, passed through unchanged, so the classical comparison stays
inside both radial models; the other channels are the learned ones.
[Current input construction](../../../src/main/learn/simple_polar_feats.f90)

**Two checks before training.** First, take two oblique, noiseless projections of a known volume, with unit CTF
and known centres. Locate their intersection from the poses and measure the mismatch on the raw and encoded
common line, allowing for polar sampling and interpolation; any encoder weights will do, since the equality does
not depend on training. Then vary defocus at fixed noise and noise at fixed CTF to measure how agreement degrades.
Second, check the gradient used to learn the volume. For the actual polar projector $P$, a test volume $U$ and
section residuals $g$, verify $\operatorname{Re}\langle PU,g\rangle=\operatorname{Re}\langle U,P^*g\rangle$ on
oblique sections. The backprojection used for training must match the interpolation weights, padding scale and
Hermitian half-ring convention of `fproject_polar_batch_opt`.
[Polar projector](../../../src/main/image/simple_projector_pft_batch.f90)

### 7.5 Three steps: tune within a data set, pretrain, then solve

**1. Within one data set, supervised.** Train three students on the same frozen teacher rows, with the same
mirror-pair targets, particle splits, shift augmentation, channel width, training budget and paired seeds. Predict
on unseen particles at their solve2D shifts and use the same raw polar alignment over each shortlist.

| Student | Particle encoder | Direction templates |
|---|---|---|
| Current pose student | HHCNN with angular and radial convolutions | Independent |
| Radial control | Line-by-line encoder with the input of 7.4 | Independent |
| Proposed pose student | Same line-by-line encoder | Sections of one learned feature volume |

Start the two radial students with the same encoder weights and template values. The independent templates
are initialized by copying the shared volume's starting sections through the same readout. Their subsequent
difference measures the effect of sharing. Comparing the proposed student with today's measures the practical
effect of changing the whole model.

The student supplies a shortlist, so compare the models at the same number of searched directions. In the
previous validation, 44% of bgal cones, 90% of trpv1 cones and all streptavidin cones reached the cap of 64
mirror pairs. For each chosen shortlist length up to that cap, take exactly that many highest-ranked pairs per
particle and align both members over the same rotations and shift disk. Record the fraction of unseen particles
whose list contains the nearest grid pair to the true direction on simulations, or the dense reference's pair on
real data, with the direction folded into the point group's asymmetric unit.
[Measured cone sizes and costs](../completed/pose_student_physical_raw_picks_report.md)

Use the paired differences to judge whether sharing raises inclusion at a fixed number of searched pairs, or
reaches the same inclusion with fewer pairs: against the radial control to test sharing, and against today's
student to justify changing the model. The unseen maps should hold within a tolerance chosen before the unseen
particles are evaluated. Reconstruct them after identical alignment and compare them with the truth map on
simulations or the frozen teacher map on real data. On the simulated truth sets FSC 0.143 crosses at Nyquist in
every aligned run (6.00 Å at 3 Å per pixel), so read there the mean FSC over shells finer than 20 Å and the
orientation error against the truth. Retain the calibrated-cone recovery, seeded fraction and timings from
`validate_pose_student` to see how the fixed-budget result carries over to the usual prediction route.
[Validation protocol](../../../docs/algorithms/pose_student.md#validation-and-benchmarks)

**Running the supervised comparison.** Validation defaults to the shared-volume student. Select
`student_arch=hhcnn`, `radial` or `volume` explicitly on either `validate_pose_student` or
`learn_pose_student` to run a particular arm. Give all three runs the same positive `student_width` and
`SIMPLE_SEED`. Use separate execution directories. The first run writes the physical teacher rows beside
its model. On subsequent runs, `infile=/path/to/first/learn/pose_student.txt` reuses those loss vectors and
temperatures. Give validation the same `dir_refine`, including its `pose_reference.txt`, for the same map
and unseen reference. If the particle poses are already known, give `projfile_ref` the project with those
`ptcl3D` angles and shifts. The first run reconstructs the training particles at the supplied poses and
scores the unseen particles against theirs. Reuse that run's `teacher/` with `dir_refine` and its
`learn/pose_student.txt` with `infile` to compare students on the same map and training rows.
Keep the frozen teacher's `sigma2_state.bin` beside the model header when replaying validation.
Set `student_k` on validation or `predict_poses` to search a fixed number of pairs.
The prediction table records `ncone` and `in_cone` for the searched list. Its `k99`, confidence, radius
and route describe the calibrated cone. A zero `student_k` searches that cone.

For D2 and other nontrivial point groups, compare shortlist inclusion across runs that both assigned the
reference direction over the point group. An earlier lookup confined to the stored orientation can give a
different reference pair for a symmetry-equivalent pose.

Both radial students use the calculator's native angles. Channel one multiplies each complex observation
by its signed CTF before averaging over the same eight rings as the pooling layers. Reprojections use
a unit CTF. The seven learned channels take the observation and CTF as separate inputs and share
those output coordinates. Each section samples the centre of each pooled group on the twice-padded Fourier
lattice. The volume checkpoint stores the Hermitian coefficients and derives the direction templates on load.
The paired inclusion and unseen-map measurements above remain the criteria for adopting the volume student.

**Workflow check on the blob phantom.** The split-half blob fixture used 1,000 training particles (100 held out for
early stopping) and 1,000 unseen particles. All three runs read the same saved teacher rows, used seed
20260923, first-block width 4 and a budget of 30 epochs with the same early-stopping rule. The test searched
16 of 500 mirror pairs for every unseen particle and reconstructed the aligned particles without another search.

| Student | Unseen truth pair in top 16 | Mean aligned direction error | Mean map FSC against truth, shells finer than 20 Å |
|---|---:|---:|---:|
| HHCNN | 136/1,000 | 50.60° | 0.1975 |
| Radial control | 134/1,000 | 50.60° | 0.1956 |
| Shared volume | 143/1,000 | 49.80° | 0.2030 |

On the same particles, the shared volume gained 31 truth pairs missed by the radial control and lost 22
that the control included. All three maps crossed FSC 0.143 at 8.53 Å.

The dense physical posterior explains the large direction errors in this fixture. On the same 1,000 unseen
particles, a search over all 1,000 directions against the generating map at 8 Å gave a mean viewing-direction
error of 49.20° against the simulator and recovered 36 directions within 6°. The volume student's 16-pair
alignment also recovered 36 within 6° of the simulator, and **929 within 6° of the dense posterior's best
direction**. With its usual calibrated shortlist it recovered 37 and 927, respectively. The blob's smooth
views gave poor absolute pose recovery even in the original dense-search control.
[Original fixture measurements](../completed/learned_pose_state_assignment.md)

On real particles `validate_pose_student` measures agreement with that dense reference and compares the
unseen reconstructions with the frozen teacher map. The established molecular simulations also measure
agreement with generating poses. Those simulations and the frozen real-data teachers remain the tests
for judging the new architectures across seeds.
[Established validation results](../completed/pose_student_physical_raw_picks_report.md)

**Known-pose comparison on beta-galactosidase.** The `pft_io/10_solve3D` project supplied the reference
poses for 5,513 particles with D2 symmetry. We reconstructed the teacher from 2,756 of those particles
at their stored poses, used 275 of them for early stopping, and evaluated the other 2,757 particles at their
2D shifts. All three students used the same teacher rows, seed 20260923, first-block width 16, nominal
15 Å band and 180 Å mask. Each particle received exactly 16 of 500 mirror pairs. Both radial students
used the signed-CTF pass-through described above.

| Student | Stored reference pair in top 16 | Aligned direction within 6° | Mean direction error | Median direction error |
|---|---:|---:|---:|---:|
| HHCNN | 2,327 (84.4%) | 2,495 (90.5%) | 4.34° | 2.40° |
| Radial control | 2,341 (84.9%) | 2,480 (90.0%) | 4.35° | 2.42° |
| Shared volume | 2,463 (89.3%) | 2,520 (91.4%) | 3.94° | 2.36° |

Volume included 158 reference pairs missed by the radial control and lost 36, a net gain of 122.
All three aligned maps crossed FSC 0.143 at 4.03 Å against the training map. Reconstructing the
same unseen particles at their stored poses gave 3.63 Å. On this split, CTF weighting changed top-16
inclusion by −2 particles for radial and +7 for volume. These angular errors measure agreement with
the full-data solve3D solution.

The volume scatter assigns each absolute Fourier z plane and its Friedel partners to one worker.
Within a plane the contributions arrive in serial order. Each reprojection writes its own direction
template. On eight CPU threads, parallelizing these operations reduced the time for 340 reduction
and Adam steps from 114.42 s to 34.31 s (3.33×), and total volume training from 147.19 s to 68.26 s
(2.16×). Full validation took 164.32 s, down from 241.88 s (1.47×). Training on one, eight and
eleven threads, including a second eleven-thread run, reproduced every byte of the previous volume
checkpoint. All three eight-thread students also reproduced their previous per-particle predictions.

**Two more training seeds on bgal.** Each new run used the original teacher rows, 275 early-stopping particles,
2,757 unseen particles and 16-pair shortlist budget. The table counts unseen particles whose shortlist included
the stored reference pair. The last two columns give the paired net gain in particles.

| Training seed | HHCNN | Radial | Shared volume | Volume vs radial | Volume vs HHCNN |
|---|---:|---:|---:|---:|---:|
| 20260923 | 2,327 | 2,341 | 2,463 | +122 | +136 |
| 20260924 | 2,344 | 2,328 | 2,491 | +163 | +147 |
| 20260925 | 2,373 | 2,434 | 2,509 | +75 | +136 |

Volume led on all three seeds on this split. Its mean top-16 advantage was 4.35 percentage points over radial
and 5.07 over HHCNN. After alignment it also led within 6° on every seed, by 1.46 and 1.00 points on average,
respectively. The volume maps crossed FSC 0.143 against the teacher at 4.03 Å on every seed. Radial reached
4.03–4.08 Å and HHCNN reached 4.03–4.18 Å.

**Replaying bgal at 13 mirror pairs.** The saved reference ranks identified 13 as the shortest volume
list that matched or exceeded both 16-pair controls on reference-pair inclusion for every seed.
Replaying the three volume checkpoints at 13 pairs aligned 2,513, 2,525 and 2,528 of the same
2,757 unseen particles within 6° of their stored directions. These counts were 7, 2 and 6 below
volume at 16, and above both 16-pair controls on every seed. The aligned maps reached 4.03 Å at
FSC 0.143 against the frozen teacher in all six volume runs. Mean prediction-plus-alignment time
on eight CPU threads fell from 22.59 s to 19.50 s (13.7%). These times cover the particle loops.
The full prediction command averaged 26.39 s at 16 pairs and 23.41 s at 13, including setup and I/O.

#### Nine-dataset evaluation plan

The panel is **PorF, SLC, streptavidin, trpv1, PfCRT, ribosome, Tat, RAG and embb**. Bgal is the
development dataset that selected 13 pairs. Report it separately. The first experiment asks whether the
architecture and that search budget work on other molecules when trained on each molecule's own teacher.
The second asks whether weights learned on one or more molecules help on a new molecule.

**1. Assemble the panel on one machine.** All nine entries are awaiting staging. Fill one row per
dataset in the [staging manifest](../data/pose_student_panel_manifest.tsv). Source and destination
locations, particle counts, geometry and state choices are deliberately open. On the source machine:

- Identify the input project carrying the particle selection and solve2D shifts, and the converged
  solve3D/refine3D project carrying reference angles and shifts. One project may supply both. Record
  the source run, acquisition, selected state, half-set convention, point group and mask diameter.
  For a multistate project, choose a named state with consistent poses or an established consensus
  before viewing student results. Keep other states as separately labelled follow-ups.
- Copy the project(s), all referenced particle stacks and the optics/CTF and per-particle metadata
  needed to read them. Keep the stable micrograph or acquisition IDs for splitting. Include any
  external mask or noise file used by the reference project and retain its final map and half-maps for
  provenance when available. List paths, sizes and checksums for the transfer and reserve working
  space for the teacher map, rows, checkpoints
  and unseen reconstructions. A final map alone cannot supply particle poses or centring.
- On the destination, keep an immutable copy of the inputs. Use `update_project` to remap the
  working projects to the staged stack paths. Verify stack checksums, image counts, box and sampling. Match each active
  row in both projects by stack identity and image index. Check finite reference poses, actual 2D shifts,
  CTFs, half-sets and state counts. Set the manifest status to `ready` only after those checks. If
  reliable poses are unavailable, record that fact and propose one frozen dense reference on the
  training map. Report that dataset's dense-reference agreement separately from stored-pose agreement.
  [Relocating SIMPLE projects](../../../docs/guides/relocating_project_data.md)

Stage the saved-checkpoint replay driver and its build recipe with the SIMPLE revision. On the first
ready dataset, replay one completed 16-pair validation at 16 and compare its per-particle predictions,
directions and map FSC before dispatching the other jobs. That validation counts in the panel.

**2. Freeze the comparison before fitting.** Use one build and a fixed CPU configuration across all
nine. Take one deterministic, disjoint teacher and unseen split per dataset. Target the bgal scale
of 2,756 teacher and 2,757 unseen particles. On smaller sets use approximately half for each. Select
across acquisition groups and views with the same rule for every arm. Keep duplicate extractions
and symmetry-expanded copies of a particle together. Split by micrograph where IDs permit, preserve
the existing even/odd labels, and record realized counts. If only particle IDs survive, record the
weaker split. Prepare the selected projects and ID lists explicitly for a grouped split.

Reconstruct each target's teacher from its teacher particles at the supplied poses. Reserve the
learner's approximately 10% early-stopping rows within that pool and save their IDs. Keep the unseen
particles out of gradient updates, calibration and epoch selection. Freeze the teacher directory,
physical rows, noise spectra, grid, starting 2D shifts and reference poses. Store hashes and the
identity of each particle alongside the run commands. Full-data solve3D poses are an agreement
reference; an unseen map reconstructed at those same stored poses gives a dataset-specific benchmark.

**3. Test the architecture and the 13-pair budget on all nine.** Keep the bgal settings of width 16,
nominal 15 Å band, 500 mirror pairs, the standard shift augmentation and early-stopping rule, eight
CPU threads, and seeds 20260923, 20260924 and 20260925. Use each target's verified symmetry, sampling
and mask. Record the actual band and grid. Reuse `dir_refine` and `infile` for the same teacher and
rows in every fit. Make one run per architecture and seed, then replay each saved volume checkpoint
at 13 pairs on the original unseen particles and their 2D shifts.

| Comparison | What changes | What it measures |
|---|---|---|
| Volume 16 vs radial 16 | Shared 3D coefficients vs independent direction templates, with the same radial encoder design | Contribution of template sharing at equal search cost in pairs |
| Volume 16 vs HHCNN 16 | Both encoder and template representation | Practical gain over the original student at the same shortlist length |
| Volume 13 vs volume 16 | Shortlist length only, same checkpoint | Pose and map quality traded for measured time |
| Volume 13 vs radial 16 and HHCNN 16 | Architecture and deployed search budget | Whether the cheaper volume search still matches the controls |

This is **81 fits and 27 shorter-list replays**, yielding 108 aligned evaluations. The three seeds
vary training on a fixed split. For the inclusion curves at 4, 8, 13, 16, 32 and 64 pairs, read the
stored reference ranks from all 81 prediction tables. Check ties at the cutoff against the chosen
pair order. Pose error, FSC and timing at a new shortlist length require actual alignment and
reconstruction. Keep the other lengths exploratory and 13 fixed for the panel.

**4. Score each target before summarizing the panel.** Report the denominator, reference-pair
inclusion, paired gains and losses, and the fraction of committed viewing directions within 6° of
the reference after symmetry correction. Report the median and 90th-percentile direction error.
For each aligned unseen map record the masked FSC curve and 0.143 crossing against the frozen
teacher, the unseen half-map crossing, and the reference-pose reconstruction's crossing. Keep the
mask, box and shell grid fixed within a target. Mark Nyquist-limited or absent crossings explicitly.
Report prediction plus alignment in ms/particle and seconds, full prediction-command wall time, and
one-time training cost separately. Interleave timed runs on the same idle hardware. Repeat paired
timings if their spread changes a speed conclusion.

Pair by particle and seed within each dataset. Average the three seed differences within a dataset
and give each of the nine datasets equal weight in the panel mean. Show all nine rows, seed ranges,
win/tie/loss counts and the largest regression. Estimate uncertainty in pose differences by resampling
matched micrographs with the same draws across models and seeds. Where grouping is unavailable, label
particle-level intervals accordingly. Report the spread across datasets separately.

Settle these proposed decision criteria before opening unseen results.

- **Sharing.** Compare volume 16 with radial 16 on top-16 inclusion. Report how many datasets improve
  and whether the equal-dataset mean is positive. Show the corresponding HHCNN comparison. Use each
  target's pose and map results to identify gains confined to ranking.
- **Shorter search.** A proposed practical margin against volume 16 is at most **0.5 percentage
  points** lost within 6° and at most **one Fourier shell** coarser at the map FSC 0.143 crossing.
  Use the lower end of a paired 95% interval for the volume 13 minus volume 16 pose difference.
  An interval spanning the margin makes the result inconclusive. Compare FSC crossings in shell
  units within each dataset. If both curves remain above 0.143 through Nyquist, record a tie at
  the measurable limit. An uninterpretable crossing leaves that target inconclusive. Target **at least 10% less**
  prediction-plus-alignment time on the equal-weight mean of per-dataset percentage savings. Publish
  the 13-pair comparisons against both controls as well. A panel-wide change of budget requires
  every target to meet the quality margins. A mixed result supports a dataset-specific decision.

**5. Test encoder transfer as a separate experiment.** Start with a fixed donor, bgal. On each of
the nine targets compare a fresh volume model with one initialized from the radial encoder of the
corresponding seed's saved bgal **volume** checkpoint. Stage those three checkpoints with their
training geometry for this phase. Transfer only the encoder kernels, gate parameters and learned channel readout.
Initialize each target's feature volume from its own training map through that encoder. Refit on
identical target rows with the same data budget and stopping rule. The full-data comparison adds
**27 warm-start fits** if the scratch controls can be reused. Report inclusion at 16, aligned poses,
map FSC, best epoch, training time and targets where transfer hurts. A paired run at a fixed 25% of
the target's gradient rows, with common early-stopping and test IDs, measures sample efficiency.

The current checkpoint reader expects the original geometry and seed. This stage needs an encoder-only
loader and a common physical-frequency convention: the same ring offset must span the same inverse
ångströms across targets. Verify this with known frequencies and verify a same-geometry encoder
round trip before transfer. If harmonization requires resampling, rerun the scratch controls on the
same resampled inputs. Record this extra work separately from the 81 native-geometry fits.

If pursuing a shared multi-molecule encoder, use **nine leave-one-dataset-out folds**. Train one
shared encoder on the eight source training pools with equal dataset sampling and a separate feature
volume per source. Lock hyperparameters using source data. Exclude all states, duplicate particles
and acquisition variants of the held-out target from encoder pretraining and donor selection. On
that target, initialize a new volume from its training map and compare a frozen encoder and a
fine-tuned encoder with the matched scratch model. Score the untouched target test IDs once the
protocol is fixed. These are tests of transfer with target supervision. Report source pretraining
cost separately from the cost of adapting to a new target.

PatternFormer reported its largest gains from warm starts. On Gray–Scott, starting from an earlier Gray–Scott model
gave 5.18 coexisting solutions per parameter, against 3.23 from the pretrained language model and 1.44 from frozen
random weights (one run per arm). The warm-started arm is the smallest version of step 2.

**Likelihood feedback on particles without teacher rows.** The alignment after prediction already computes the
physical likelihood of every shortlisted direction, over every in-plane rotation and the shift disk: a teacher
row restricted to the shortlist, at no extra cost.
- A student could keep training on such restricted rows for particles outside the teacher's sample, in the
  stream or as solve3D updates new particles, leaving the directions off the list out of the loss.
- This is the counterpart of PatternFormer's physics residual, which trains outputs beyond the reference data
  against the governing equations.
- The risk is confirmation: a direction the student never lists is never corrected, so a fraction of the
  particles must keep receiving full dense rows.
- It does not widen a broad teacher, which is the same likelihood; it only adds rows. It would follow step 1.

**2. Pretraining across molecules.** Train a shared line encoder on particles simulated from many EMDB maps,
with known poses, real CTFs and measured noise spectra. Fit one feature volume per map. A common pixel size and
real-space box after masking and padding or cropping give each ring the same spatial frequency across maps.
The encoder could learn the radial power profile, correlations over a frequency interval of order 1/D for a
particle of diameter D, and the effect of the CTF. Use the known pose to identify the correct mirror pair.
For a held-out molecule, freeze the encoder, fit that molecule's feature volume on one set of simulated
particles, and measure shortlist inclusion on fresh particles with the learned channels enabled and disabled.
Because the passed-through line also enters the score, accurate classification alone can hide an encoder whose
learned channels contribute little.

**3. Tuning by solving.** On a new data set, freeze the encoder and build a feature volume alongside the ordinary
density map, weighting candidate poses by their posterior probabilities. One candidate score for pose $q$
(including the in-plane rotation) and shift $t$ is

$$
s_i(q,t)=-T_i L_{\mathrm{raw},i}(q,t)+\lambda s_{\mathrm{feat},i}(q,t).
$$

Here $L_{\mathrm{raw},i}$ is SIMPLE's normalized Euclidean loss against the density map at the candidate pose
and shift. It includes the weighted power of the CTF-filtered reference as well as its cross term with the
particle. Apply the particle's physical temperature $T_i$ to this complete loss. For the learned term, centre
the observed particle by the candidate shift **before** radial mixing. Take the negative squared distance
between its encoded features and the oriented section of the feature volume, using fixed channel scales.
[SIMPLE's Euclidean loss](../../../src/main/pftc/simple_polarft_corr.f90)

With the encoder frozen and this squared distance, the best feature volume for given pose weights is a
reconstruction of the encoded particles: the same weighted insertion and solve as the density map, one channel at
a time, with the CTF taken as one because the encoder estimates CTF-free features. No learned volume is needed in
this step. Like the density map, it is built separately for the even and odd halves.

The weight $\lambda\geq0$ sets the influence of the learned term on pose assignment. Both terms read the same
image, so for $\lambda>0$ the posterior is sharper than the physical one: choose $\lambda$ on development
simulations and report how well the posterior's spread matches the true errors. At $\lambda=0$, verify the raw
score against SIMPLE on the same grid. Applying the same pose and shift priors and cell weights must then recover
the raw posterior.

The experiment would compare the combined score, its raw-only control and plain solve3D on about 2,000
simulated particles with known poses and paired random starts. Read convergence frequency and orientation error
after aligning each reconstruction's global frame and hand to the truth and accounting for point-group symmetry.
This tests whether the learned term helps the solver reach the correct solution more often.

### 7.6 What stays outside

- **The shift.** The supervised student relies on solve2D centring and the raw search over shifts after prediction
  (section 2). A translation gives different phases to different radii. Once a filter has mixed those radii, a
  single phase ramp on its output generally cannot reproduce a shift of its input. The later solve in 7.5 would
  therefore need to account for the cost of evaluating the encoder at candidate shifts.
- **Errors particular to one data set** (flexibility against a consensus map, junk, ice). Pretraining cannot know
  them; the per-data-set students and the posteriors they are trained on remain the place for them.

### 7.7 Alternatives set aside

- **A network handed the reference map** (ARCHER). With the map known, the best score is the likelihood, which the
  search computes without training, so such a network can at best match it. In ARCHER's own real-data comparison
  (its Table S13), the classical matched filter, with the same particles, reference and grid, is ahead of both its
  network and its full pipeline on all four CESPED targets.
- **Pairs of particles.** For a 300 Å particle at a 15 Å band a line holds about 20 independent samples. At a
  per-sample signal-to-noise ratio near 0.05 the expected correlation of a true common-line pair is about 0.05,
  against noise of about 0.2, before the search over about 10⁴ candidate line pairs. Each pair is near chance; only
  a global fit gathers enough evidence.
- **A general vision transformer on the polar grid** (NUViT). It samples the same polar grid as SIMPLE but builds in
  neither the CTF, nor the whitening, nor rotation equivariance, nor the projection-slice relation.
- **A text-pretrained language model as the network** (PatternFormer). It keeps a 7-billion-weight model frozen,
  trains small corrections to it and feeds it vectors from an autoencoder that is itself trained on each problem.
  Over the radial lines of one particle its forward pass costs about 2 × 7×10⁹ × 220 ≈ 3×10¹² operations, against
  0.56 ms per particle for today's student on CPUs. Its attention reads in one direction and its positions are
  absolute, which breaks the exact in-plane rotation equivariance the radial students have. Its own comparison
  favours warm starts from related physics over language pretraining, which the warm-started arm above tests.

**First measurement.** Step 1 of 7.5. Shortlist inclusion at fixed lengths against the radial control tests
sharing a volume. Against today's HHCNN, with the unseen maps, it decides whether the proposed student earns a
trial in its place.

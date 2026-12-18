# Measuring the effect of PCG solve support on the half-map FSC

**Decision, 2026-12-05.** Measure one state in one iteration from a single set of raw accumulators.
Compare the direct FSC of the density-constrained base halves with the solvent-corrected FSC of
spherical base halves reconstructed from the same observations. Report the gap at FSC=0.143 before
choosing a reconstruction policy. On the production baseline, `4f73e94ba`, the direct base-half FSC
in `fsc_stateNN.bin` supplies the ML prior, NU filtering, matching low-pass, solve3D stage decisions
and reported resolution. Density is the global PCG support under automasking. NU and order masks
serve matching. [Reconstruction policy](../../policies/3D/reconstruct3D_policy.md)

## First measurement — one reduction, two prior-free base pairs

1. Choose a state with particles in both halves, an interior FSC=0.143 crossing, and a lagged
   density envelope actually installed for the base solve. Save that exact window `W` on the solve
   grid after resampling and clipping. The `automask3D_stateNN.mrc` published for matching can come
   from the current base pair. A spherical bootstrap with a density-supported ML replay has no
   density base pair for this comparison.
2. Accumulate the particles once, preserving the half assignments, poses, CTFs, weights and
   sampling. In a scratch worktree, capture each half's reduced complex right-hand side `B` and
   real density `D` in `close_distributed_half_job`, after any population blending and immediately
   before `end_accum`. The master deletes worker part files as it reduces them. Finalization consumes
   the raw arrays and applies the current hard support to the right-hand side. A scratch snapshot
   here allows two independent finalizations without another particle read or worker pass.
   [Master reduction](../../../src/main/strategies/parallelization/simple_rec3D_exec.f90) ·
   [Operator finalization](../../../src/main/volume/simple_reconstructor.f90)
3. From each snapshot, run the ordinary cold, prior-free base solve once with the production
   density support and once with a containing sphere. Hold the iteration budget, stopping rule,
   numerical settings and data scale fixed. The regularized replay requires `P_tau` and therefore
   cannot supply the second base solve. Record accumulator hashes, particle counts, support geometry,
   residuals and timings. Preserve both pairs before any ML replay, NU filtering or postprocessing.
4. Compute the curves below. The spherical base is free of the **density envelope** and retains its
   ordinary outer spherical window. Check that the density envelope and signal lie inside the
   flat part of that sphere. Flag overlap with its taper when interpreting the comparison.
   Run the scorer in a separate directory per state, iteration and phase seed because
   `phase_rand_fsc` writes state-named files. [FSC arithmetic](../../../src/utils/filter/simple_fsc.f90)

| Curve | Input and operation |
| --- | --- |
| Density raw | FSC of the shipped density-supported base halves, with no additional window. Verify every shell against the production `fsc_stateNN.bin` for the same inputs. |
| Sphere raw | FSC of the spherical base halves as supplied. This establishes the onset for phase randomization. |
| Sphere masked | Apply the lagged density envelope to the spherical halves using the existing soft-envelope background treatment, then calculate FSC. |
| Sphere randomized | Independently randomize the spherical halves above the onset **before** applying that same background treatment and density envelope. Calculate their FSC. |
| Sphere corrected | Use `phase_rand_fsc` on the spherical pair and `W`. Verify the masked branch below `k + 2` and the corrected shells against `(FSC_t - FSC_n)/(1 - FSC_n)` with the routine's clamps. Record the onset, phase seed and any fallback to sphere raw. |

**Report the signed gap** `G = r_sphere_corrected − r_density_raw` in Å at FSC=0.143. Positive
`G` means the production density pair reports finer resolution. Give both shell indices and both
resolutions, the shellwise FSC differences on either side of the crossing, and the FSC=0.5
crossings. Record missing crossings or an inactive correction as inconclusive. Repeat the
phase draw on the same spherical maps to quantify how often its crossing changes shell. An earlier
frozen APOF pair gave 3.47 or 3.67 Å from five phase seeds on identical inputs.
[Frozen phase-draw measurements](../completed/fsc_phase_randomization_transfer_plan.md)

A small gap compared with shell spacing and phase-draw variability supports retaining the current
policy for this case. A reproducible gap large enough to change the reported or operational cutoff
deserves a calibration test. It includes the effect of changing the inverse problem as well as
changing the FSC calculation. Tighter support can improve the reconstructed map itself. Report
the gap as a measured difference and use known truth to determine how much is resolution bias.
The spherical pair is a diagnostic for the sampled iteration. The density base supplies the
production FSC, and the ordinary base/replay path supplies the shipped maps and matching inputs.
This lets us measure the value of tight
support without giving it up or adding a spherical solve to each ordinary iteration.

## Why the constrained halves cannot supply the correction

Decision 3 of the original proposal randomized the density-supported output. Even in the simple
model `x = W v`, shared low-frequency signal in `v` has already leaked into high shells of `x`.
Randomizing those high shells destroys the leaked phases in the surrogate. Applying `W` again
generates leakage from the low-frequency part of `W v`. The first window acted on the low-frequency
part of `v`, which the shipped halves cannot recover wherever `W` is zero. The real PCG solve also
projects its operator and right-hand side onto `W > 0`. A map-level phase draw cannot replay that
fit. The missing contribution can leave the reported FSC optimistic, and its size depends on the
signal and support. A soft-edge phantom can test arithmetic but cannot establish that size.
[PCG support operator](../../../src/main/volume/simple_rec_lattice.f90) ·
[RELION randomizes the pre-envelope halves](https://github.com/3dem/relion/blob/c8a33f568bc47a00408db3f4e602514fde839007/src/ml_optimiser_mpi.cpp#L3314-L3385)

## Calibration and reproducibility checks

- Start from simulated particles with known poses and a known generating volume. An existing
  120-particle probe randomized particle phases beyond 16 Å. Across eight draws the sphere and
  fixed density window both gave a median **raw** crossing of 16 Å (range 13.71–16 Å). The
  paired measurements and continuous high-shell control are recorded below.
- For a gap that warrants follow-up, scale the 1JYX fixture recipe to 5,000 particles at fixed poses. Compare
  each estimator's FSC=0.143 crossing with its own merged base map against the generating volume at
  FSC=0.5, on a common grid and in a fixed evaluation region. Also check each curve against a
  planted particle cutoff. This separates improved reconstruction from overstatement of resolution.
  Record signed errors in Å (estimate minus truth), paired differences and their spread. Ties or
  fallback supply no evidence of improvement. [1JYX fixture recipe](../../../src/main/commanders/test/simple_commanders_test_highlevel_cont.f90) · [Half-map and map-to-truth criteria](https://pubmed.ncbi.nlm.nih.gov/14568533/)
- Freeze SNR, cutoff, supports and scoring bands on a separate pilot draw. Use original observations,
  independent high-frequency noise substitution **before PCG**, and noise-only controls. Compare a
  fixed independently derived density envelope and the production lagged envelope. In the latter
  case distinguish holding the installed envelope fixed from rebuilding it from the corresponding
  preceding reconstruction. Estimate null variability through each window using independent particle
  draws. Start with offsets 1 through 5, repeat offset 1 and verify the hashes of paired inputs.
  `simple_test_exec` takes `seed_offset=<n>` and resets the inherited `SIMPLE_SEED`. Repeated
  phase draws on one pair quantify scorer variability. [Test entry point](../../../production/simple_test_exec.f90)
- Verify the paired measurement in shared memory and with `nparts=2` local workers, at one and
  eight threads. Verify that both arms of each run received identical half-specific accumulators,
  and compare full curves, convergence and crossings across routes. The existing same-pair,
  same-seed scorer tolerance is 2e-6. Run a soft explicit-window case alongside the lagged density
  case. A binary `mskfile` is valid PCG support but has no soft-edge voxels for
  `zero_env_background`. Record the raw result and flag the soft-envelope correction as inapplicable.
  [Background subtraction](../../../src/main/image/simple_image_ops.f90)
- Simulated data suffice to start. To repeat the first measurement on experimental data, supply the
  even/odd raw reductions with the exact base support and solve settings, or a rerunnable project
  with its particle stacks, half assignments, poses, shifts and CTFs. Existing spherical and
  density base pairs of verified common origin plus the installed envelope also suffice to compare
  saved maps. A lone density-constrained pair cannot supply the spherical comparator.

## Ruling after the measurement

| Choice | Scientific and computational consequences |
| --- | --- |
| Keep the direct base-half FSC | Retain global density support for base and replay, including `ml_reg=no`. Report the measured gap, variability and scope alongside the support kind. This adds no routine solve or insertion. |
| Spherical base, density-supported ML replay | Calculate the corrected FSC by applying the lagged density envelope to the spherical prior-free pair. Use that curve for `P_tau` and run the regularized replay on density support. Derive the next lagged envelope from the spherical prior-free pair. With `ml_reg=no` the shipped map is spherical. NU evidence uses its existing spherical mixture null. This reopens the base/replay split retired on 2026-09-09. |
| Noise substitution through the constrained estimator | Keep density support for both solves. In the same worker pass, retain low frequencies and independently randomize each particle's high-frequency phases above a recorded onset, keyed by run, iteration and particle. Use the previous iteration's onset when available and specify a bootstrap rule. Insert a second right-hand side per observation while reusing the original geometry, CTFs, weights and operator. Cold-solve a second pair on the same support. Its high-shell FSC estimates residual correlation under this substitution, conditional on the fixed poses and support. This adds one RHS insertion per observation and one extra base solve per half. Measure wall time, memory and reduction traffic. |

Choose among the three after reviewing the crossing gap and its variability. If the density map
also gains the resolution its FSC claims, that supports keeping the tight base solve and its direct
FSC. If the density FSC overstates that gain, test particle-level substitution first. It measures
leakage while preserving the estimator whose calibration matters. Specify how its surrogate enters
the corrected curve and test it above onset. Weigh the spherical-base architecture against the
measured loss or gain in base-map resolution and the cost of substitution. A production change
requires evidence of improved calibration and a separate ruling.
[Earlier base/replay decision](../completed/pcg_decision_log.md) · [NU null regimes](../../../src/main/nu_filt/simple_nu_filter_envmask.f90) · [Chen et al.](https://pubmed.ncbi.nlm.nih.gov/23872039/)

For the spherical-base option, specify the conversion of the spherical warm start to the replay
window. The current ML shrink assumes its input already carries the installed window and divides
by it. This matters even at the default `maxits_ml=0`, which ships the closed-form result.
[Regularized solve](../../../src/main/volume/simple_reconstructor.f90)

Any later production proposal must address ML feedback, matching, and version-3 handoffs that
carry the old FSC and matching low-pass, including regeneration when the original mask is missing.
For `reconstruct3D_wave`, compare its flat-start FSC with a matched flat solve and its final FSC
with its own saved wave halves under its supported sphere or explicit-mask settings. Treat a new
envelope derived from arbitrary `nu_filt3D` inputs as a separate postprocessing case.
[Local handoff](../../../src/main/strategies/parallelization/simple_refine3D_strategy.f90) ·
[Provenance](../../../src/main/volume/simple_refine3D_provenance.f90)

## Progress

2026-12-05. Review identified the pre-finalization capture point and retired decision 3.

### 120-particle phantom at 2 Å per pixel

The wide-sphere comparison gave a **median gap of 0 Å at FSC=0.143**. Density and the 94 Å
sphere both reached shell 9 (10.67 Å) on four of the five phase draws. The fifth moved the
corrected sphere to shell 10 (9.60 Å). At FSC=0.5 both reached 12.00 Å. Only 0.022% of the
envelope weight lay outside the sphere's flat interior. The spherical onset was shell 7 and
correction started at shell 9. On shell 10 alone, corrected FSC ranged from 0.076 to 0.153
on identical maps. The 0.039 half-range measures scorer variability on this particular pair.

The 64 Å fixture sphere gave a −1.07 Å gap. Its raw, masked and corrected curves all reached
shell 10. With onset at shell 9, the value 0.243 at shell 10 was the masked FSC on every draw.
Subtraction first applied at shell 11, about 1.94 Å finer than the onset. Also, 83.77% of the
envelope weight lay in or beyond the spherical taper. This arm measures sensitivity to the
comparator geometry and provides no calibration of the density pair.

**Particle-phase substitution provides a known signal limit.** Particle phases were independently
replaced at radii above shell 6 (16 Å) before reconstruction. The frozen density support gave a
16.00 Å crossing on seven of eight draws and 13.71 Å on one. The corrected 64 Å sphere reached
13.71 Å on four of eight, within the region where its masked curve still passes through.
The substituted images share the same low frequencies, high-frequency amplitudes and poses across draws.

| Density FSC after substitution | Equal-shell mean | SE across eight phase draws | Approximate 95% interval |
| --- | ---: | ---: | ---: |
| Shells 7–8, immediately above the cutoff | +0.06117 | 0.01507 | +0.02554 to +0.09679 |
| Shells 9–24, leaving two guard shells | +0.00237 | 0.00394 | −0.00695 to +0.01168 |
| Shells 8–24, leaving one guard shell | +0.00480 | 0.00364 | −0.00382 to +0.01342 |
| Shells 9–23, excluding Nyquist | +0.00138 | 0.00395 | −0.00795 to +0.01071 |

Each draw contributes one signed mean over the band. The interval uses its between-draw SE and
a two-sided Student t multiplier with seven degrees of freedom. The requested per-shell
approximation, `1/sqrt(8 n_k)`, uses the number of stored real-FFT coefficients in each rounded
shell. It ranges from 0.0144 at shell 9 to 0.0059 at shell 24. Assuming independent shells
would give a band SE of 0.00238. The empirical SE retains dependence between shells.
Leakage is detectable immediately above the cutoff. The mean two shells farther out is consistent
with zero, though this average permits larger effects on individual shells. The higher-frequency
tail at shells 13–24 averages −0.00080.

This is a clean-edge, 48³ phantom with 60 particles per half. In the supplied truth map the RMS
density is 0.195 on the envelope plateau, 0.000354 in its soft edge and 0.000000499 outside.
The original crossing has about 1 Å shell spacing. These results bound leakage on this phantom
and give no evidence of a resolution gain at FSC=0.5.

The lagged 20 Å envelope came from a preceding spherical prior-free pair. Both arms used C1,
fixed poses, five cold PCG iterations, `rtol=0` and `ml_reg=no`. Density replay reproduced the
master half-map voxels exactly in all 20 launches. The 64 Å original-particle arm had identical
crossings on one partition and two local workers, each at one and eight master threads. Its
largest corrected-curve difference was 4.25 × 10⁻⁷. The wide-sphere and substitution controls also
agreed in crossing between one partition/one thread and two workers/eight threads. The maximum
difference over all eight direct substitution curves was 4.77 × 10⁻⁷.
[Crossings and onsets](../data/pcg_phantom_fsc_crossings.tsv) ·
[Per-shell FSC, uncertainty and all eight draws](../data/pcg_phantom_substitution_shells.tsv)

### 5,000-particle 1JYX phantom at fixed poses

Five independent particle simulations at the fixture SNR of 1 used C1, a 144³ box, 1.3 Å pixels, CTFs
and 2,500 particles per half. The simulations used the repository 1JYX atomic fixture and its
120 Å simulator mask. The measured poses, shifts, half labels and CTFs in each reconstruction
project matched the generating particle table. Each draw used its own lagged 20 Å envelope and
five cold PCG iterations per half. The diagnostic sphere had a 185.9 Å diameter. All nonzero
envelope and generating-density voxels were on its flat plateau in every draw.

| Resolution criterion | Density PCG pair | Containing spherical PCG pair |
| --- | ---: | ---: |
| Half-map FSC=0.143, first scorer seed on each of five stacks | 2.925 Å on 5/5 | Corrected 2.925 Å on 3/5, 2.880 Å on 2/5 |
| Merged map to generating truth, FSC=0.5 in common 120 Å particle region | 2.880 Å on 5/5 | 2.880 Å on 5/5 |
| Merged map to truth, FSC=0.5 in the common containing sphere | 2.925 Å on 5/5 | 3.120 Å on 5/5 |
| Merged map to truth, FSC=0.5 over the whole box | 2.925 Å on 5/5 | 3.120 Å on 5/5 |

Both maps and the generating truth were scored in their original coordinates with the same
evaluation window. Against particle-region truth the density estimate was 0.045 Å coarser on
every stack. The spherical estimate matched truth twice and was 0.045 Å coarser three times.
Against whole-box truth the density estimate matched, and the corrected sphere reported 0.195–0.240 Å
finer resolution than its own map. The particle-region score removes most of the noisy solvent in
the spherical reconstruction. Specifying the truth-evaluation region matters to the calibration claim.

The median paired gap was 0 Å. At a fixed particle draw, changing the map-phase seed sometimes
moved the corrected crossing by one shell. Across five phase seeds per stack, 20/25 crossings
tied the density estimate, four were one shell finer and one was one shell coarser. All five
particle draws gave onset shell 50 and subtraction from shell 52, well before the crossings at
shells 63–65. A separate single-partition SNR=0.02 pilot gave 3.744 Å for both estimates at the
first scorer seed versus 3.600 Å density and 3.671 Å sphere in the common particle region.
The pilot is separate from the five fixture-SNR replicates.

Each fixture draw completed on one partition and with two local workers at eight master threads.
The two routes agreed on every reported shell across all 25 pair/phase combinations. Density
replay matched the production-path half maps voxel for voxel within each route. The largest
route difference across the checked FSC curves was 1.98 × 10⁻⁶. [Per-draw estimates, map-to-truth
scores, accumulator hashes and geometry](../data/pcg_1jyx_5000_fsc.tsv)

### Production-size PfCRT experiment

The archived SIMPLE `nu_test` project indexes 16,879 of the 16,905 images in the EMPIAR-10330
final particle stack, with 8,440 even and 8,439 odd poses. Both captures used the original stack indices and
3D half assignments from the archived project. PfCRT–Fab was prepared in a lipid nanodisc,
which supplies experimental density near the molecular boundary.
[EMPIAR-10330](https://www.ebi.ac.uk/empiar/EMPIAR-10330/) ·
[PfCRT sample and structure](https://pmc.ncbi.nlm.nih.gov/articles/PMC6911266/)

The Jul02 `14_refine3D_auto/nu_test.simple` archive has different 2D and 3D half labels on
7,748 rows. All 16,879 stack indices, particle indices and states agree. In both scratch projects
we copied the archived 3D labels into the corresponding 2D records. A full text readback of
the 3D field matched the archive byte for byte before each capture. The experiment is conditional
on those fixed poses and their 3D split. Their refinement history cannot be audited from this capture.

Each run used the native 300³ box at 1.035 Å per pixel, the archived unfiltered half pair for
the lagged 20 Å envelope, and five cold PCG iterations per half. The 309.47 Å diameter diagnostic
sphere contained all 1,001,879 nonzero envelope voxels on its plateau. The particle substitution
cutoff was the archived FSC's first shell below 0.8, shell 51 (6.09 Å). A single particle draw
(seed 20261211) retained each image's low frequencies and amplitudes, replacing higher phases
independently before normalization and insertion. The installed window and both raw operator
densities were byte-identical across the original and substitution captures. Both right-hand sides
changed. Within each capture the density and wide-sphere replays read the same raw accumulators,
and density replay matched the master half-map voxels exactly.

| PfCRT measurement | Direct density FSC=0.143 | Corrected wide-sphere FSC=0.143 |
| --- | ---: | ---: |
| Original observations | 3.98 Å, shell 78 | 3.98 Å, shell 78 on all five scorer seeds |
| Particle phases replaced above 6.09 Å | 6.09 Å, shell 51 | 6.09 Å, shell 51 on all five scorer seeds |

On the original particles, shell 78 had density FSC 0.204 and corrected spherical FSC 0.198–0.209.
At shell 79 these fell to 0.122 and 0.123–0.133. Both arms also reached shell 73 (4.25 Å) at
FSC=0.5. The original sphere raw reached only shell 41 at FSC=0.143, and its phase correction
started at shell 18, well before both observed crossings.

| Density FSC after particle substitution | Equal-shell mean | Sector jackknife SE | Approximate 95% interval | Nominal shell-count SE |
| --- | ---: | ---: | ---: | ---: |
| Shells 52–53, immediately beyond the imposed cutoff | +0.04702 | 0.01503 | +0.01637 to +0.07767 | 0.00533 |
| Shells 54–150, leaving two guard shells | +0.00021 | 0.00137 | −0.00259 to +0.00301 | 0.00045 |
| Shells 76–80, centered on the original crossing | −0.01682 | 0.00820 | −0.03355 to −0.00009 | 0.00228 |
| Shells 54–149, excluding Nyquist | +0.00015 | 0.00138 | −0.00267 to +0.00296 | 0.00045 |

One particle draw supplies no between-draw SE. The intervals use a spatial jackknife over 32
equal-solid-angle sectors of Fourier half-space and a t multiplier with 31 degrees of freedom.
Each omission recomputes the pooled shell correlations. Nominal SE assumes independent Fourier
components and shells. The negative estimate around shell 78 describes this one draw. The positive
transition signal falls from 0.0804 at shell 52 to 0.0136 at shell 53, below 0.143 in both.
Both captures completed with two local workers and eight master threads on macOS arm64.
[Original and substituted per-shell curves, including all scorer seeds](../data/pcg_pfcrt_substitution_fsc.tsv)

**Ruling, 2026-12-05.** Retain the direct density-supported base-half FSC in production.
Both substitution controls show measurable leakage close to the planted cutoff. Neither shows
a sustained positive mean beyond the two guard shells. PfCRT recovered the planted cutoff and
had no positive residual around its original 3.98 Å crossing. The 1JYX truth comparison also
gave no evidence of an optimistic density estimate. These measurements support keeping the
current estimator on the tested cases. A reproducible positive residual around an operational
crossing on other data would warrant testing particle-level substitution through PCG.
[PCG decision log](../completed/pcg_decision_log.md)

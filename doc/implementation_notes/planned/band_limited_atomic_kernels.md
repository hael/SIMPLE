# Band-limited atomic kernels for SINGLE

Status, 2026-12-03: planned. Base: `97bdea423`. Supersedes: the first draft of this note (commit `7b1381245`,
R. Meana-Paneda), which framed the model as an element-candidate fit in `detect_atomic_species`; that text is in
git history. Redrafted the same day on the maintainer's review. Depends on: the density model of `detect_atoms`
(`simple_nano_density.f90`; validated on synthetic particles: yes, on real maps: no, see section 1), the
`autorefine3D_nano` loop with the atomicity prior (validated: products only; acceptance open in
[the PCG open-work note](single_pcg_integration_unfinished.md), section 3), `single_workflow_alloy` (delivered;
its 20-seed profile is outstanding).

Terms. SINGLE is the nanoparticle workflow of SIMPLE. The loop is `autorefine3D_nano`: each round runs
`refine3D_nano` and then `detect_atoms`, whose density model gives every atom a position, an integrated
intensity `I` and a width `B` (Å²). The transfer `T(s)` is the band of the map: how much of an atom's signal the
map holds at spatial frequency `s` (cycles/Å). It is why atoms sit in negative wells. Its cause is not modelled;
it is measured on the map. The gauge is the convention that fixes
what a map alone cannot: the scale of `T` and its Gaussian tilt. The coordination `c` of an atom is its number
of neighbours within the bond cutoff. A `_base` map is the prior-free reconstruction of a round.

## 1. Why

Per-atom intensities and B factors are only useful if two atoms with the same characteristics come out the same.
Today they do not, and the cause is the transfer, not the atom's shape:

- On the 66 real Pt maps the measured transfer is a band-pass (medians 0.22 at 50-6.2 Å, 0.20 at 6.2-3.3 Å,
  0.905 at 3.3-2.0 Å, 0.30 at 1.9-1.6 Å). It is measured from each map's own fitted atoms, and that measurement
  is not a fixed point: the rounds reach their limit on 31 of 66 maps and an earlier round is kept on 40. `B_p`
  ranges from 1.1 to 93 Å² across the maps, and B falls from about 39 Å² at 4-5 neighbours to 31.9 Å² at 12
  ([run report](../completed/atomic_density_model_report.md), second run, 2026-10-27).
- A per-atom fit that ignores the transfer invents a core-to-surface B rise of 4.4 Å² on a particle rendered with
  one B. A transfer estimated against the model moves the real map's rise to 3.0, 7.8 or 15.8 Å² depending only
  on which surface sites the model holds
  ([checks of 2026-10-09](../completed/atom_bfactor_model.md#1a-checks-of-2026-10-09-what-a-per-atom-fit-measures-on-a-filtered-map)).
- In the loop every round measures its own curve again, so the band changes under the atoms that the loop is
  refining (code check, section 3a).
- The Pt/Ni sweep of 2026-12-02 on base `e966fb46e` completed 14 of 45 cases; the five that accepted two classes
  recovered 12.4-40.7 % of the truth sites with Ni/Pt intensity ratios near 0.001-0.002. The species call cannot
  be judged before the per-atom numbers under it are right.

## 2. Contract

The map of a round is modelled as

    m(x) = b(x) + sum_i I_i K(x - r_i; B_i) + n(x),    K(r; B) = IFT[ F0(s) T(s) exp(-B s^2 / 4) ]

with `F0 = 1` (decision 4), `b` the smooth background and `n` the noise. This is the kernel `nano_density` fits
today. What this plan changes is where `T` comes from, how long it is held, how the result is validated, and what
error the per-atom numbers carry.

Invariants:

- This is map analysis. The map is the measurement domain (ruling of 2026-10-25): nothing is taken from the
  images or from the reconstruction, and no CTF is modelled.
- No species enters the loop. `detect_atoms`, `autorefine3D_nano` and the atomicity prior take no element and
  read no element table.
- What is claimed are differences between atoms of one map: `ln I_i - ln I_j` and `B_i - B_j`. A change of the
  gauge multiplies every `I` by one factor and shifts every `B` by one amount, so differences do not depend on
  it. Absolute `I` and `B` are gauge numbers and nothing absolute is claimed.
- One transfer per `autorefine3D_nano` run (decision 5).
- The thread-count identity of the density fit holds as today (cell colouring; a second fit on the same threads
  is the same bit for bit).
- Off state: a standalone `detect_atoms` without `transfer_tab` measures its own curve in rounds exactly as at
  the base. Through Phase 4 its existing columns of `_atoms.csv` and keys of `_model.txt` are byte-identical at
  one thread; new columns and keys are appended.
- No switch is added. The loop change of Phase 3 stays in the working tree and becomes the behaviour only when
  the maintainer merges it after the real-data read of Phase 5 (decision 13).

## 3. Decisions and rulings

1. (2026-12-03, maintainer) The loop refines per-atom intensities and B factors with no species input. Species is
   addressed afterwards, on the final model.
2. (2026-12-03, maintainer) The purpose of the model is to tell whether two atoms have different characteristics.
   Whether a difference is due to species is the chemist's decision. Separating a given pair of elements (Au from
   Pt) is not an acceptance criterion anywhere in this plan.
3. (2026-12-03, maintainer) The earlier handling of the negative wells is not the right fix; the band-limited
   kernel is.
4. (2026-12-03, review, accepted as the basis of this redraft; decisions 4-13 likewise) The atom is
   `I F0(s) exp(-B s^2/4)` with `F0 = 1`. Computed for this note (isolated atom, white noise, the Peng table as
   coded in `atoms%convolve`, script outside the repository): through the pooled band of the 66 maps one Gaussian
   with a free `I` and `B` reproduces C, Al, Fe, Ni, Se, Pd, Cd, Pt and Au within 0.8-3.5 % of the atom's in-band
   signal, an atom-shaped kernel within 0.1-2.2 %; out to 1.0 Å the figures are 2.7-8.0 % and 0.4-5.2 %. The
   Gaussian stays unless Phase 1's rule (decision 12) says otherwise.
5. One radial transfer per `autorefine3D_nano` run. It is taken at the first round that runs at the loop's final
   low-pass limit (round 2 with the default command line; round 1 runs at the user's `lp`) and held for every
   later round and the final detection. Reason: from one round to the next the data and the reconstruction
   settings are the same, so the band of the map is the same; a curve measured again from each round's atoms
   moves with the errors of those atoms. A uniform sharpening between rounds changes every B by one amount and
   leaves differences alone. This replaces, for the loop only, the per-map rule of the fifth ruling of
   [the density model](../completed/atomic_density_model.md) (section 12).
6. The held curve is the one today's rounds measure on the map (`fit_transfer_rounds`), provided Phase 2's
   verdict accepts it. If the verdict is negative the run stops; the named follow-up, still on the map, is a
   smoother low-order form of the curve or a curve pooled over a particle's time points, in a plan of its own.
7. The gauge stays: unity and zero Gaussian tilt over 3.1-2.0 Å.
8. The transfer is measured on the map and nowhere else. (The review of 2026-12-03 proposed deriving it from the
   reconstruction operator; withdrawn: reconstruction is a separate problem, and SINGLE models no CTF there.)
9. Fixtures are rendered from a truth that is not the fit's own model: atoms by `atoms%convolve` with the element
   kernels and `bfac_pdb` (B and occupancy from the PDB), band-passed with the planted curve of section 6. For
   a reconstructed map the band-pass is applied to the simulated views before the noise, so that the
   reconstruction returns a map that carries it. This is a device of the fixture, not part of the method.
10. The error of an atom is the 2 x 2 covariance of `(ln I, ln B)` from the fit's Fisher information, inflated by
    the phantom-site factor `f_corr` as the variances are today. It is calibrated on fixtures with independent
    noise realisations. `detect_atoms` keeps refusing half maps (ruling of 2026-10-26); a refit on the loop's
    own even/odd maps needs a new ruling before Phase 4 and is not assumed.
11. Two atoms `i`, `j` differ at level `alpha` when `d^T (kappa (C_i + C_j))^-1 d` exceeds the chi-square
    quantile with two degrees of freedom, `d = (ln I_i - ln I_j, ln B_i - ln B_j)`, `C` the covariances of
    decision 10 and `kappa` the calibration factor measured in Phase 4. The table carries `c`, so the reader can
    restrict a comparison to atoms of equal coordination.
12. Atom shape, measured first. If the oracle arm of Phase 1 (direct map, transfer known, uniform Pt) meets the
    existing floors of the density tester with `F0 = 1` (width rise from 12 to 5 neighbours within 1 Å², `beta`
    within 0.01), `F0 = 1` stands and Phase 6 does not run. If it does not, Phase 6 runs before Phase 2. The
    shape tried there is one element-free curve, the five-Gaussian fit to the geometric mean of `f_Z(s) / f_Z(0)`
    over Z = 1-96 on 0-2 Å⁻¹.
13. Promotion. Nothing in this plan becomes a default on the day it lands. The run leaves its changes in the
    working tree; the maintainer merges after reading Phase 5.

14. (2026-12-03, maintainer) Order of work: first the density model of `detect_atoms` is validated on the 66
    experimental Pt maps (`/home/elmlundho/data2/new_atom_model`: `mrcs/`, the old approach's models in `pdbs/`,
    0.358 Å) against the old approach, by map agreement (correlation, the residual within the mask, per-atom
    correlation); then the loop re-reconstructs the Pt time series; then the multi-species particles. The old
    approach's render is regenerated from its PDBs with the current element renderer. The multi-species particles
    are the held-out data. The new model may be fitted at the old sites to separate the model from the detection.
    This adds Phase V before Phase 0.
15. (2026-12-03, maintainer, after Phase V) One atomic density model in the library: every atom with its own
    intensity and B, through the transfer measured on the map. `_FIT.mrc` is that model and the only model map
    `detect_atoms` writes (the fitted background stays a nuisance term inside the fit and is no longer added to
    `_FIT.mrc`); `_SIM.mrc`, the identical-atom and no-transfer renders and their `corr_equal`/`corr_sim` keys, the
    two-Gaussian halo form (`halo_kernel`, the halo arguments of `render_atoms` and `atoms%convolve`) and the Phase V
    program go. The notch stays only as a closed-form test case in `simple_test_nano_density_fixture`. Through
    `_FIT.mrc` the loop's reference follows. Not touched: the detection's pseudo-atom template and the element kernels
    of the simulators.
16. (2026-12-03, maintainer) The PCG atomicity prior uses the same model: with the density model's table beside the
    PDB (`_atoms.csv` or `_species.csv`) each kernel is the atom's B through the transfer of `_transfer.tsv` beside
    it (missing: stop), normalised by its Gaussian's peak so that a flat transfer gives the former Gaussian kernels
    bit for bit; the footprint reaches to where the atom falls below 1 % of its peak (at most 16 voxels; 2.9 Å on
    the notch test, 3 Å on a real Pt curve). A PDB without the density model keeps the one-width Gaussian: no
    transfer is known for it. Reverses the out-of-bounds row for `src/main/volume/` and `simple_rec3D_exec.f90`.

Defaults taken without a question: the study entry is named `single_transfer_study`; the new column is
`COV_LNINT_LNBFAC`, the new keys `transfer_held` and `covariance_scale`; seeds per arm are 20 for direct maps and
10 for reconstructed maps.

### 3a. What the code check changed

Checked at the base with `rg` and by reading the routines named.

- The kernel is already band-limited. `nano_density` keeps the model as `S - H` with `S` the Gaussians and
  `H = IFT[F_S (1 - T)]`, which is `sum_i I_i IFT[exp(-B_i s^2/4) T(s)]`. The first draft's forward model differs
  from it by the element form factor and by where `T` comes from.
- `detect_atoms` and `autorefine3D_nano` refuse `element`. The first draft's entry point
  (`detect_atomic_species species_model=electron element=Pt,Ni`) cannot reach the loop.
- The simulated workflows cannot test this plan as they are. Their views are plain reprojections plus noise
  (`single_workflow` imports them with `ctf=no`, as SINGLE imports real trajectories), so their maps carry no
  band-pass and no wells. A band-pass common to the views comes back unchanged as the map's radial band-pass,
  which is how the fixture plants one.
- The loop copies its command line to every round's `detect_atoms`, which measures its own curve in up to six
  rounds. Round 1 runs at the user's `lp` (UI default 1.5 Å), later rounds at 1.0 Å, so the band edge moves
  between rounds 1 and 2.
- `detect_atoms` already holds a curve given as `transfer_tab` (only the unit tests use it), without the
  report's measurement on that path.
- With an `_atoms.csv` beside the PDB the atomicity prior draws every atom as the plain Gaussian of its fitted
  `B` with a free amplitude: the fit's atom without the transfer. The one-voxel floor applies only to a PDB
  without a table. The prior therefore needs no change while `F0 = 1`. (The review of 2026-12-03 said otherwise.)
- The density tester's particles and the density cases of `species_discovery` are rendered with the fit's own
  Gaussian-and-notch model.
- The readers of `_atoms.csv` (`read_atoms_table`, the prior's `read_species_prior_fields`) go by column name:
  appending a column is safe.
- The sweep tables the first draft cites (`tmp/nipt-reconstructed-sweep-20261201/`) are not in the checkout, and
  the 66 Pt maps (`/data/NanoX/zenodo`) are on dell, not on the machine this note was written on.

## 4. Not in this plan

- The element-candidate fit of the first draft (`K_Z = sum_j a_Zj K_T(B + b_Zj)` per candidate at fixed sites).
  It belongs to the species step and gets its own plan after this one reports. Section 9 keeps its mathematics.
- Any change to `detect_atomic_species`, `simple_nano_species.f90` or the class call.
- Any change under `src/main/volume/` or to `simple_rec3D_exec.f90`. The PCG reconstructor changed this week
  (`f2d47c6ac`, `bf3de7ae8`); this plan does not touch it. The data-fitted amplitudes of
  `fit_atom_amplitudes` are not exported here.
- Moving the scattering-factor table out of `atoms%convolve`. A `convolve` change moves `state_fixture` and the
  simulated workflows.
- New command-line keys, anything estimated from the images or from the reconstruction, a curve shared between
  separate runs, anisotropic widths, position refinement beyond the centroid step of the fit.
- Absolute B or occupancy on a physical scale.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | none (measurement) | recorded base |
| 1 | tests-only | fast gate; the oracle arm's floors (decision 12) |
| 2 | tests-only (measurement) | the verdict rule of section 6 |
| 3 | result-changing: the loop | paired before-profile of section 6; `single_workflow` floors unchanged |
| 4 | result-changing: appended columns and keys only | existing columns and keys byte-identical at one thread; the calibration rule |
| 5 | none (real-data read) | reported, not gated |
| 6 | result-changing: the fit (only if decision 12 calls it) | the oracle arm's floors; `unit_single`, `species_discovery` |
| 7 | documents | the report exists |

## 6. Acceptance

**The planted transfer** (fixture, decision 9). Linear in `s` between the rows, every step a ramp one transfer
shell (0.02 Å⁻¹) wide. Origin: measured, the pooled curve of the 66 maps
([density model](../completed/atomic_density_model.md), section 12) down to 1.9 Å; guessed below it.

| Resolution (Å) | 50-10 | 10-6 | 6 → 3.3 | 3.3 → 3.1 | 3.1-2.0 | 2.0 → 1.9 | 1.9-1.3 | below 1.3 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| T | 0.20 | 0.05 | 0.15 → 0.40 | 0.85 → 1.00 | 1.00 | 1.00 → 0.20 | 0.20 | 0 |

**The truths**, on the 285-site, 20 Å FCC cluster of `single_workflow` at 0.358 Å per voxel. The renderer adds
`64 smpd^2` (8.2 Å²) to every planted B; only differences are scored.

| Tag | Truth | What it tests |
| --- | --- | --- |
| U | Pt, B = 12.8 Å² on every atom | identical atoms come out identical |
| G | Pt, `ln B = ln B_p + 0.03 (12 - c)` | a planted width rise comes back |
| A | the frozen 71 Ni / 214 Pt sites of `single_workflow_alloy`, B = 12.8 Å² | a planted difference comes back, with no element given |
| S | U with the sites of coordination 6 or less at occupancy 0.4, and those sites left out of the fitted model | an incomplete model |

**The observations.** O1: the truth map band-passed with the planted curve, plus white noise at the density
tester's `PEAK_SNR`. O2: the same band-pass carried by a reconstructed map: views of the truth band-passed with
the planted curve, noise as in `single_workflow`, reconstructed at the known poses with the production settings
and no prior.

**The metrics**, per case and seed, at the truth sites first and at the detected sites second:

- curve error: the largest difference between the measured curve and the planted one over the reliable shells,
  by band (above 3.3 Å, 3.3-2.0 Å, below 2.0 Å);
- null (U, S): the slope of `ln I` on `c`, and the fitted width rise from 12 to 5 neighbours;
- gradient (G): the fitted rise less the planted one;
- difference (A): at the 12-coordinated sites, the median `ln I` and the median `B` of the Ni sites less those
  of the Pt sites. Computed expectation for orientation, not a floor: -0.58 and +2.5 Å²;
- pull (U): the statistic of decision 11 of every atom against the particle's weighted mean.

**Numbers and their origin.**

| Number | Origin | Frozen |
| --- | --- | --- |
| width rise within 1 Å², `beta` within 0.01 on U through a known transfer | measured: the density tester's floors (`check_profiles`) | now |
| planted transfer reproduced by the regression of the O2 map of U on its truth within 0.06 over the shells where the truth has power | measured: the tester's `T_TOL` | now |
| the oracle's seed spread of every metric (standard deviation over its seeds) | measured in Phase 1 | at the exit of Phase 1, before Phase 2 runs |
| `kappa` | measured in Phase 4 on half the seeds of U | before the other half is judged |
| false-difference rate between 2 % and 10 % at a nominal 5 % | guessed | now |
| 20 and 10 seeds per arm | guessed (the repository's profile size; ten is the smallest split the stage-3 diagnosis found usable) | now |

**The verdict of Phase 2** (pre-registered). On O2, paired per seed, compare the fit through the measured curve
with the fit through the planted curve. The measured curve is accepted when, for U, G and A, the median paired
difference of every metric is within one seed spread of the oracle arm, and the same holds for S. Failing on U, G
or A, or on S alone, are both negative verdicts; they are reported apart, because the second says the
measurement is sound and the model's completeness is the limit.

**The loop's acceptance** (Phase 3). A before-profile of the base over 20 seed offsets on `single_workflow_fcc`,
`_alloy` and `_wurtzite`, and over 10 on the loop arm of the study (O2 views run through `autorefine3D_nano`).
Paired per seed: the workflow floors hold, the map and pose metrics are inside the base profile's spread, the
null, gradient and difference errors of the final model are no worse than the base's by more than one seed
spread, and the round-to-round change of `(ln I, ln B)` of matched atoms after the hold is lower than the base's
in at least 8 of 10 seeds (guessed, frozen now).

**Reported, not gated:** the residual maps of U and A (`_RES.mrc`) for the maintainer's eye; every number of
Phase 5.

## 7. Common rules and stop conditions

- No new parameter. No floor, tolerance or assertion relaxed. A file outside the table gets a row before the
  edit and a line in the report. Never pass by reseeding.
- The study runs at one thread; the density fit's identity checks run at 1 and at the machine's thread count.
- The base is pinned. If master changes a file of the table during the run, stop and name the merge point.
- Phase 0 records the base's failures and leaves them.

Stop when: a floor of section 6 would have to move; Phase 2's verdict is negative; the oracle arm fails with both
atom shapes; a fixture cannot be made with the existing programs; a decision of section 3 contradicts the code;
the 66 maps are absent when Phase 5 starts.

No ruling may waive: the fast gate; `unit_single`; `species_discovery`; the bit-for-bit repeat of the density fit
on the same threads; the refusal of `element` by `detect_atoms` and `autorefine3D_nano`.

## 8. Phases

**Phase V, the density model against the old approach on the 66 maps** (decision 14; done, and its program removed
by decision 15, the results kept on disk). The developer program
`single_exec prg=atom_model_validation vol1= pdbfile= smpd=` ran `detect_atoms` on the map, fits the same model at
the sites of `pdbfile` (`nanoparticle%fit_density_at_sites`: no detection, no weak-atom recovery, products named
`_SITES`), and scores nine renders against the map (`simple_atom_model_validation`). Every render gets one scale and
one offset by least squares inside the envelope (within d_NN of a reference or a detected site) and is scored there.

| Arm | Sites | Atoms | Transfer |
| --- | --- | --- | --- |
| `old_pt` | old | Pt element kernel, identical (the old approach) | no |
| `old_pt_band` | old | the same | the map's measured curve |
| `det_equal` | detected | identical Gaussians (median I and B) | no |
| `det_equal_band` | detected | the same | yes |
| `det_sim` | detected | per-atom I and B | no |
| `det_model` | detected | per-atom I and B | yes |
| `det_fit` | detected | `det_model` plus the smooth background | yes |
| `site_model` | old, refitted | per-atom I and B | yes |
| `site_fit` | old, refitted | `site_model` plus the background | yes |

Scores: correlation in the envelope, correlation by band (20-5, 5-3.3, 3.3-2.0, 2.0-1.5 Å), the rms residual over the
map's noise, and the median correlation within d_NN/2 of each old and each detected site. The background arms are
reported apart because the background is a fitted field the old approach does not have. The full model has more free
numbers than the old render, so a better fit on the same map shows the model describes the map, not that it
predicts; prediction is judged on the held-out data of decision 14.
Exit: all 66 maps scored; per arm the median over the maps and, against `old_pt`, the median paired difference and
the count of maps improved; `detect_atoms` byte-identical to the base on a map; the fast gate passes.

**Phase 0, baseline.** No edit. Build Release and Debug, run the fast gate, record machine, compiler and load,
keep the base build. Run twice with the fixed seed: `unit_single`, `lib_single`, `unit_reconstruction` (its
`atomic prior` suite), `species_discovery`, the four `single_atoms_stats` entries, `single_workflow_fcc` and
`_alloy`. From the two loop runs record per round the curve of `_transfer.tsv`, its largest change from the
previous round over the reliable shells by band, the gauge pair, `beta`, `gamma` and the edge where the curve
crosses one half. Verify the command lines of sections 6 and 8 against the UI. Dry-run one O2 case by hand and
time it. Check the data: `/data/NanoX/zenodo` (66 pairs), and whether a real trajectory for a loop
read has been named.
Exit: a Progress entry with the builds, which outputs repeat byte for byte, the per-round table, the timings, and
the list of base failures; a stated answer on each data precondition.

**Phase 1, the fixtures and the oracle.** Add the measure-only entry `single_transfer_study` in the test
commanders: the four truths, O1 and O2 (the band-pass of the views is test code), the regression of a map on a truth
per shell, the fits through `nano_density` at given sites and through `detect_atoms` at detected sites, and
`metrics.tsv`. Run the oracle arm (O1, planted curve given) over 20 seeds.
Exit: the entry is registered and the fast gate passes; the O2 map of U regressed on its truth gives the planted
curve within 0.06, and its interstitial wells are negative; the oracle arm's metrics and seed spreads are in
Progress; decision 12 is applied and the result stated (Phase 6 runs next, or does not run).

**Phase 2, the verdict on the measured curve.** Run O2 for U, G, A and S over 10 seeds, each fitted through the
planted and through the measured curve, at truth sites and at detected sites.
Exit: the table of paired differences against the frozen spreads and the verdict by the rule of section 6. A
negative verdict stops the run here with the report of Phase 7.

**Phase 3, the loop holds the curve.** In `exec_autorefine3D_nano`, after the detection of the round of decision
5, set `transfer_tab` on the detection command line to that round's copied `_transfer.tsv` for every later
detection. On the held path `fit_density_model` also takes the report's measurement (`measure_transfer` without
applying it), so `_transfer.tsv` and `transfer_change` show how far a round's own curve is from the held one, and
`_model.txt` says `transfer_held`.
Exit: the acceptance of section 6 for the loop; `single_workflow_fcc`, `_alloy` and `_wurtzite` pass; a
standalone `detect_atoms` on the Phase 0 maps is byte-identical to the base at one thread.

**Phase 4, the error of an atom.** `fit_atom` returns the covariance of `(I, ln B)` it already forms;
`nano_density` keeps it per atom, inflated as the variances are; `_atoms.csv` gains `COV_LNINT_LNBFAC`. In the
study, measure `kappa` on U over half the seeds of O1 and of O2, then judge the other half: the false-difference
rate between pairs of U, and the rate at which a Ni and a Pt site of A at equal coordination are told apart.
Exit: every atom with finite variances has a positive-definite covariance (a tester check); existing columns
byte-identical to Phase 3 at one thread; the false-difference rate inside 2-10 %; the Ni/Pt detection rate
reported; `covariance_scale` written with its origin.

**Phase 5, the real-data read.** Reported, not gated; on dell. For every particle of the 66 maps take the median
of its time points' curves (a script in the run's scratch) and run `detect_atoms` on each time point twice: with
its own curve and with `transfer_tab` set to the particle's. Report beside the 2026-10-27 numbers: the residual
over the noise, the wells within 10 %, the spread of `B_p` across a particle's time points, B by coordination,
and the pull of decision 11 between the time points of one particle. If the maintainer has named a real
trajectory, run the loop on it at the base and with Phase 3 and report the per-round table of Phase 0.
Exit: the tables and their paths in Progress; the artifacts the maintainer reads are listed; nothing is promoted.

**Phase 6, the atom shape (only if decision 12 calls it).** The five coefficients of the mean atom in
`simple_defs_atoms.f90` with their derivation in Progress; `K` and the halo `h` as sums over the five terms on
the existing split (the table widened to the range of `B + b_j`); the same sum in `add_atom`.
Exit: the oracle arm meets its floors with the shape; `unit_single` and `species_discovery` pass; the density
fit's thread identity holds. If it does not meet them either, stop.

**Phase 7, the report.** `band_limited_atomic_kernels_report.md` in the order of
[the how-to](../../how2s/how2write_agent_plans.md), section 8, with the proposed edits to the
`simple-main-nano` skill for the maintainer to apply.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/nano/simple_atom_model_validation.f90`, the program's commander, router case and UI entry | Phase V's program, removed by decision 15 | V |
| `src/main/volume/simple_rec_atomic_prior.f90` and its tester, `src/main/strategies/parallelization/simple_rec3D_exec.f90`, `read_transfer_tsv` in `simple_nano_density.f90` | the prior on the same model (decision 16) | 16 |
| `src/main/nano/simple_nano_density.f90`, `simple_nanoparticle.f90`, `simple_atoms.f90` and their testers, `src/main/commanders/test/simple_test_nano_density_fixture.f90`, `simple_commanders_test_single.f90`, `src/main/commanders/single/single_commanders_nano3D.f90`, `src/main/ui/single/single_ui_atom.f90` | one model (decision 15) | 15 |
| `src/main/commanders/test/simple_commanders_test_single.f90` | `single_transfer_study`: truths, observations, fits, metrics | 1, 2, 3, 4 |
| the registration files `scripts/simple_check.py test_registry` checks (registry row, `production/CMakeLists.txt`, test UI group, test router) | the entry; a row per file is added here before the edit | 1 |
| `src/main/commanders/single/single_commanders_nano3D.f90` | the loop hands the held curve to later detections | 3 |
| `src/main/nano/simple_nanoparticle.f90` | `fit_density_at_sites`; the report's measurement on the held path, `transfer_held`, the new column and key | V, 3, 4 |
| `src/main/nano/simple_nano_density.f90` | the covariance; the atom shape | 4, 6 |
| `src/main/nano/simple_nano_density_tester.f90` | checks of the covariance and of the shape's kernels | 4, 6 |
| `src/defs/simple_defs_atoms.f90` | the mean atom's coefficients | 6 |
| `doc/implementation_notes/planned/band_limited_atomic_kernels.md`, its report, `doc/implementation_notes/README.md` | Progress, the report, the status row | all |

Out of bounds: `src/main/volume/`, `src/main/strategies/`, `src/main/params/`, `src/main/ui/single/` beyond the
program of Phase V, `simple_atoms.f90`, `simple_atomic_species.f90`, `simple_nano_species.f90`.

## 9. Reference: element kernels (not fitted in this plan)

Kept from the first draft for the truths of section 6 and for the later species step. Checked against the code
at the base.

For a radial transfer the kernel of element Z is

$$
K_Z(r;B,T) = 4\pi\int_0^\infty s^2\, T(s)\, f_Z^{(e)}(s)\, e^{-Bs^2/4}\, \frac{\sin(2\pi sr)}{2\pi sr}\,ds,
$$

with `s` in cycles/Å. The Peng table's `s` is sin θ/λ, half of that, so
`f_Z(s) = sum_j a_Zj exp(-b_Zj s^2/4)` in this convention and B adds to every `b_Zj`:
`K_Z = sum_j a_Zj K_T(r; B + b_Zj)`. The constant 2132.79 of `atoms%convolve` is 47.878 V Å² times `(4 pi)^1.5`,
which confirms the convention.
[Peng et al.](https://doi.org/10.1107/S0108767395014371),
[Urzhumtsev and Lunin](https://journals.iucr.org/m/issues/2022/06/00/tf5001/)

Through a band an element is close to another element at a different intensity and B. Computed as in decision 4,
through the pooled band, relative to Pt:

| Atom | Au | Cd | Pd | Se | Fe | Ni | Al | C |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Intensity | 0.99 | 0.81 | 0.73 | 0.67 | 0.59 | 0.56 | 0.47 | 0.24 |
| B (Å²) | -0.3 | +1.1 | -0.5 | +2.5 | +3.4 | +2.5 | +8.6 | +3.2 |

This is why two numbers per atom suffice in the loop, and it is the chemist's lookup afterwards: Pt and Au
coincide, Ni sits at about half of Pt's intensity with 2.5 Å² more width. A species call that leaves intensity
and B free per candidate cannot separate what this table says is one point.

## Progress

(one entry per phase, written by the run)

- 2026-12-03. First draft (commit `7b1381245`). Reviewed by the maintainer the same day and redrafted to this
  text at base `97bdea423`: species-free, in the loop, the transfer as the object of the work. Nothing has been
  built or run for this plan.
- 2026-12-03, Phase V, on the maintainer's 96-core Linux machine (gfortran 15.2.0), base `97bdea423` plus the
  uncommitted changes of the file table's Phase V rows. Built incrementally and installed; the fast gate passes 15 of
  15. `detect_atoms` on `ECT1_time04s` at 24 threads is byte-identical to the base build in `_atoms.csv`,
  `_ATMS.pdb`, `_transfer.tsv`, `_FIT.mrc`, `_SIM.mrc` and `_model.txt`. The 66 maps ran 8 at a time at 12
  threads each, 5 min 10 s in all, none failed. Products, per-map tables and the pooling script are in
  `/home/elmlundho/data2/new_atom_model/validation_97bdea42/` (`summary.txt`, `all_arms.tsv`, `summarize.sh`).
  Medians over the 66 maps; in brackets, the maps on which the arm beats `old_pt`:

  | Arm | Corr. envelope | 20-5 Å | 5-3.3 Å | 3.3-2.0 Å | 2.0-1.5 Å | Residual / noise | Per-atom corr. |
  | --- | --- | --- | --- | --- | --- | --- | --- |
  | `old_pt` | 0.734 | 0.492 | 0.284 | 0.897 | 0.605 | 2.06 | 0.856 |
  | `old_pt_band` | 0.833 [56] | 0.409 | 0.283 | 0.905 | 0.674 | 1.62 [56] | 0.908 |
  | `det_equal` | 0.716 [33] | 0.477 | 0.367 | 0.910 | 0.634 | 2.24 [33] | 0.875 |
  | `det_equal_band` | 0.892 [66] | 0.386 | 0.367 | 0.925 | 0.694 | 1.42 [66] | 0.949 |
  | `det_sim` | 0.703 [30] | 0.615 | 0.540 | 0.920 | 0.654 | 2.34 [30] | 0.871 |
  | `det_model` | 0.907 [66] | 0.596 | 0.540 | 0.937 | 0.721 | 1.32 [66] | 0.952 |
  | `det_fit` | 0.909 [66] | 0.780 | 0.541 | 0.937 | 0.722 | 1.30 [66] | 0.952 |
  | `site_model` | 0.899 [66] | 0.600 | 0.527 | 0.930 | 0.714 | 1.37 [66] | 0.948 |
  | `site_fit` | 0.902 [66] | 0.773 | 0.528 | 0.930 | 0.714 | 1.36 [66] | 0.948 |

  (Per-atom correlation at the old sites; at the detected sites it differs by at most 0.009.) What it means, in
  short: the density model beats the old render on every map, by +0.15 in correlation and from 2.06 to 1.32 noise
  units of residual (median paired differences). The transfer carries most of it (identical atoms 0.716 → 0.892);
  per-atom intensity and width add the rest, mostly in the 5-3.3 Å band (0.367 → 0.540), and are meaningful only
  through the transfer: rendered without it they score below identical atoms. Refitting at the old sites gives
  0.899 against 0.907 at the detected ones, so the gain is the model's, not the detection's; the sites move a median
  0.10 Å (largest median per map 0.17 Å), and detection finds a median of 9 atoms more than the old models (-13 to
  +126). The measured curve is weakest beyond 5 Å: through it the 20-5 Å band falls (0.49 → 0.39 with identical
  atoms), and only the fitted background recovers it. The residual stays above the noise (1.32), so the model is not
  complete. Smallest gains: ECT2_time15s, ECT2_time22s, ESC1_time28s (0.65-0.69 → 0.78-0.80); largest: EFC4_time03s
  and _10s (residual 3.8-4.0 → 1.7-1.8). The full model has more free numbers than the old render; prediction is
  judged on the held-out multi-species particles (decision 14).

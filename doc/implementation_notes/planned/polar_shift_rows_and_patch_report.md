# Report: the shift screen as rows of shifted particles and the in-cell search as a patch, on the central processor

Run `shift_rows`, 2026-12-06, on the Dell (Intel Core Ultra 9 285, 24 cores, Oracle Linux 8.10), unattended, under
the plan [polar_shift_rows_and_patch.md](polar_shift_rows_and_patch.md) as ruled by Hans on 2026-12-06. Base:
`302f78766` (the code of `31d79f680`). **The read on Apple silicon was made on 2026-12-07: both maps clear 1.00
there.** The plan requires the benchmark table of every adopted form to be repeated on the M5 Ultra, and a form below
1.00 there is not committed without the maintainer's word. Section 8 holds that read's commands with the Dell's and
the M5's numbers. The plan's Progress section holds the detail of every phase; this report is the summary.
**The maintainer accepted the 6vxx profile's one extra failure (ruling of 2026-12-07, "Accept the flip").** After
the adoption the profile failed one seed more than before (5 of 20 against 4), against the plan's criterion that the
failure rate not rise. The run stopped on it in its last phase. The ruling takes the single flip as the profile's
noise, so the adoption stands and no wider profile was run (section 6 gives the reasons).

The run asked whether two forms that mlx-fortran's toy found on a graphics processor (GPU) pay on SIMPLE's central
processor (CPU) code. Both forms belong to the map path of the dense probability table. That table scores every
particle against every projection direction in `refine=prob`. For each particle the table screens a pool of likely
references with a shift map: a coarse grid of shifts over a box, called the window for centred particles and the
disk for the others. It then refines the best few pairs with an in-cell shift search started from the screen's best
cell. That search is L-BFGS-B, a limited-memory quasi-Newton optimiser (Broyden-Fletcher-Goldfarb-Shanno) with
bounds. The first form computes the screen as rows of shifted particles: one copy of the particle for each shift of
the map's grid, and one row for each copy and reference, taken through the block kernel's matrix product and an
inverse Fourier transform. The second form replaces the search with a patch of 81 shifts and a quadratic fit. The
real data are bgal: 5,061 particles of beta-galactosidase, refined from scratch by `solve3D`, SIMPLE's de novo 3D
map determination.

## 1. What was learned

1. **The screen as rows pays on the CPU, and is now production's screen for both maps.**
   - On the benchmark, at bgal's pool of 80 references, the rows cost 1/2.36 of the shift maps' thread-time on the
     window at six threads (1/2.61 at one thread) and 1/1.82 on the disk (1/1.89). The maintainer's bar is 1.30.
   - The two forms cost the same at pools of about 10 (window) and 18 to 20 (disk), where making the particle's
     copies dominates.
   - In production on bgal, the screen's thread-time for each screened pair fell from 94 to 102 µs in four base
     runs to 32.7 µs. That is about three times as cheap: four times in the first dense stage, three to three and a
     half in the next two, 1.6 times in the finest.
   - The probability table's fill, which scores all particles against all directions, now takes 21 to 27 % fewer
     thread-seconds for each particle and iteration. Over the whole run the saving is 11 to 17 %, because the
     adopted run made 34 dense iterations against 30.
2. **The rows give the maps' answers where the two coincide.** At rotations that are whole steps of the map's
   direction grid, every cell of a map equals its copy's row to 4.8e-7 (frozen tolerance 1e-4). Elsewhere the rows
   sample the same posterior at shifts that stay in the particle's axes, while the map's cells turn with the
   reference. The adoption is therefore result-changing. On bgal the final map correlates with the base's at 0.998
   (0.9986 between two base runs) and crosses both resolution thresholds within one Fourier shell of the base's.
3. **The patch does not pay on the CPU, and it was removed.**
   - Each of its 81 nodes needs the pair's terms at its own shift. On the CPU that is a scan of the full band, 51 to
     56 µs: about 18 times a block-kernel pair without its draw (2.9 µs), 11 to 12 times one with it.
   - The patch needs 58 to 81 such scans for each search. The L-BFGS-B search needs 4.4 scans and about 12 cheap
     gradient steps. So the patch cost 7 to 10 times the search: a gain of 0.14 on the window and 0.10 on the disk,
     against 1.30.
   - Because it scores its whole box at every rotation, it also ended at another rotation than the search in four
     cells of five, against a frozen bar of one in five.

   Its adoption phase was therefore struck.
4. **Both premises passed by arithmetic, and only one form passed by measurement.** A premise is the least possible
   cost of a form, priced from the block kernel's pair, against production's measured cost.
   - On bgal's own records the rows' least possible cost was 6 to 15 times below a map's on the window and 4 to 9
     times on the disk.
   - The patch's least possible cost was 1.5 to 3.5 times below a search's. Every run-level reading cleared 1.30;
     in the scaled reading of the patch the last five dense iterations (6.8 % of the searches) fell below it.
   - Neither premise was violated, but both were loose. The rows measured 3 to 5 times less gain than their premise
     and still cleared the bar. The patch measured 25 times less, because a node costs a scan, not a kernel pair.
5. **Moving `shiftmap_draw`'s three arrays into per-thread work is identical in bytes, 2 to 4 % faster in the
   width's reduction on the Dell and 3 to 9 % slower on the M5 Ultra** (section 8). It was dropped after the read on
   Apple silicon, on the maintainer's word (2026-12-07): `simple_polarft_shiftmap.f90` is the base's again.
6. Side findings, each with its evidence in the plan's Progress:
   - OpenBLAS (the Basic Linear Algebra Subprograms library) rounds an element of a complex matrix product (`cgemm`)
     by its column's place in the product. A pair's values are bit-identical whatever its neighbours, and a pool is
     fixed per particle, so fills stay identical on any team.
   - The benchmark's `suite=block_prod` writes zeros in its parts columns (`us_sums`, `us_fft`, `us_draw`), so
     Phase 0 timed the parts on an instrumented copy.
   - A seeded SIMPLE run (`SIMPLE_SEED`) plans its transforms with FFTW's (the "Fastest Fourier Transform in the
     West" library's) estimate planner, while unseeded production measures them. In the benchmark the estimate
     makes the maps' construction 4 to 31 % slower.
   - bgal's `solve3D` with four parts of six threads is reproducible only sometimes. Of three further base runs, one
     matched base run 1 byte for byte, and two diverged after iteration 63.
   - The stage exit of `solve3D` reacts to a one-shell flicker of the 0.143 Fourier shell correlation (FSC). The
     adopted run spent three more iterations in one stage: the flicker restarted the exit's count, and the exit
     then waited for the poses to stall.
7. **The 6vxx profile misses its criterion by one seed.** `simulated_workflow_6vxx` is SIMPLE's high-level test that
   simulates 160 particles of the 6VXX spike protein in 16 movies and takes them through motion correction,
   picking, `solve2D` and `solve3D`. It is gated on the map's agreement with the truth and on the poses' errors.
   - Run at 20 seed offsets at one thread before and after, every gate row's median stays inside the before
     profile's spread.
   - But 5 executions fail after the adoption against 4 before. Offsets 4, 11, 16 and 19 fail in both; offset 9
     passes before and fails after. The plan's criterion, a failure rate not above the before profile's, is
     therefore not met.
   - The adoption changes every seed's result. Offset 9 is identical through iteration 42 and diverges at 43, the
     dense table's third iteration. It ends in the other four's failure mode: map correlation with the truth 0.55,
     pose error 75°. It was the weakest passing seed before (correlation 0.86, against a median of 0.89).
   - One flip in 20, with none the other way, is no evidence of a systematic loss, and no evidence against one. The
     run stopped here, and the maintainer ruled that the flip is the profile's noise (section 6).

## 2. What changed, phase by phase

The driver's diffs are in `/home/elmlundho/agent_runs/shift_rows/review/phase_N.diff`.

- **Phase 0, the base and the premises** (`phase_0.diff`, 1 file: the plan). Phase 0 measured the base, recorded
  the rulings that apply at it, and evaluated both premises with their inputs. Both premises passed.
- **Phase 1, the rows as a benchmark form** (`phase_1.diff`, 11 files):
  - the new calculator submodule `simple_polarft_shiftrows.f90` (467 lines then, 473 after Phase 3);
  - its tester (355 lines then, 393 after Phase 3; 30 checks);
  - the rows' types, per-thread work and interfaces in `simple_polarft_calc.f90`;
  - the draw's three arrays moved into the map's per-thread work in `simple_polarft_shiftmap.f90` (dropped after
    the read on Apple silicon, section 8);
  - the memo workspace's kill releasing the rows in `simple_polarft_memo.f90`;
  - suite `rows` in the matching benchmark and its driver;
  - the suite's help, and the tester's place in `unit_pftc_align2D3D`;
  - one file added to the file table before its edit: the test user interface's sub-suite list.

  Production stayed identical in bytes. Both maps passed the bar.
- **Phase 2, the patch as a benchmark form** (`phase_2.diff`, 1 file: the plan). The phase built the patch beside
  `minimize_in_cell` with a tester and suite `patch`, measured it, and removed it when it failed its bar. The source
  then equalled Phase 1's again. The form's full diff is kept as `scratch/keep/patches/p2_patch_form.patch`.
- **Phase 3, the screen adopted** (`phase_3.diff`, 6 files):
  - `finish_particle_map` in `simple_eul_prob_tab.f90` screens each particle's pool with the rows in one call;
  - the fill's records in `simple_eul_prob_tab_utils.f90` show the rows' stages;
  - the rows keep their set-up while the maps are unchanged, and count their pairs by map
    (`simple_polarft_shiftrows.f90` and the interface in `simple_polarft_calc.f90`);
  - the tester gains a reuse check (34 checks).

  It passed the fills' identity and bgal's map tolerance.
- **Phase 4, the searches adopted** (`phase_4.diff`, 1 file: the plan). Struck because the patch failed. It ended
  without a source edit and recorded the strike rule in the plan's section 7.
- **Phase 5, the profile and the report** (4 files; stopped on the profile's failure rate, then ended under the
  maintainer's ruling that accepted it):
  - this report (new);
  - the plan: its status line, a count corrected in Phase 2's entry and Phase 3's, and its Progress entry;
  - `doc/policies/test_environment_policy.md`: the benchmark's suite `rows` and the unit suite `polar shift rows`;
  - `doc/implementation_notes/README.md`: the index row.

Final diff: 699 lines added and 42 removed in 10 existing source files, 866 lines in 2 new ones; and four
documents.

## 3. Decisions taken under delegation

Each is recorded in the Progress entry or the journal of its phase (`/home/elmlundho/agent_runs/shift_rows/state/`).

- **Phase 0:**
  - The kernel's sums and transform were timed on an instrumented scratch copy, because the base benchmark writes
    zeros there. The copy changed no result, and its patch is kept.
  - The premises were read four ways: literally, with the kernel's cost scaled to bgal's contention, on the
    benchmark at bgal's sizes, and at the benchmark's own sizes. Every run-level reading cleared the bar.
  - The kernel's parts were timed with estimated FFTW plans, as the seeded bgal runs plan.
- **Phase 1:**
  - The rows' per-thread work is its own type, allocated by the rows' set-up (its size depends on the map's grid) and
    released with the memo workspace. The run's instructions let the run choose where this work lives.
  - The tile stays 16 copies by 32 references, plus a half tile of 16 references for a short last tile, with its
    own transform plan made at set-up.
  - The width is always reduced; the fill's width budget is applied by the caller in the pool's order, which gives
    production's rule.
  - The refinement's outcome rule was read as every pooled pair's final entry, compared as a log-probability
    (distance times the physical temperature).
  - The tile test checks that a pair does not depend on its neighbours rather than demanding bits across column
    positions, because OpenBLAS rounds by column.
- **Phase 2:**
  - "The solver's tolerance" in the patch's loss bar was read as the search's `ftol` (1e-5).
  - The base's spread was measured from a start moved by a tenth of the map's step, turning by the golden angle from
    cell to cell, and frozen before the patch was built.
- **Phase 3:**
  - The map tolerance's "within one shell of the base's" was read as within one shell of at least one of Phase 0's
    base runs, with correlation against base run 1. This was written in the journal before the adopted run.
  - The coarse maps' counts and times are no longer written in the fill's records (the fill makes none).
    `fill coarse maps (all)` keeps its name and counts screened pairs.
  - The pairs by map come through an optional argument that the probability table passes and the benchmark (not in
    Phase 3's file table) does not (journal of Phase 3).
- **Phase 4:** the strike rule was written into the plan's section 7, where the other rulings of the run sit.
- **Phase 5** (this report and the journal of Phase 5):
  - The profile ran each build's 20 executions with the profile entry's own packing on 24 cores, before then after.
  - The crossing numbers of section 7 follow the plan's order, because the ledger on the Dell ends at crossing 15.
  - The profile's failure rate was taken as a stop, not read as noise by the run. The maintainer then ruled it noise.

## 4. Deviations from the plan

- **The restore rule.** The run's instructions restore a failed form with `git show <base>:<path>`. Phase 2 restored
  from the phase-start copies instead, as the plan's own rule says, because five of the files it touched carry
  Phase 1's changes (the suite `rows` and the tester's registration). The source equals Phase 1's in bytes.
- **Where the rows' work lives.** The plan's file table gives `simple_polarft_memo.f90` "the work's allocation". The
  rows' per-thread work is allocated by `setup_shiftrows` instead, because its size depends on the map's grid; the
  memo workspace only releases it.
- **The tile's shape.** The tile keeps the default 16 copies by 32 references and adds a half tile of 16 references,
  so that a pool of 80 is 32 + 32 + 16 references rather than three tiles of 32.
- **The flip count's base runs.** Phase 0's base runs kept no per-particle shift width by iteration, so Phase 3 ran
  the base twice more with project snapshots. One of those re-runs reproduced base run 1 byte for byte and stands
  for it. The count reads each iteration's first project write, which reproduces every run's recorded disk count
  in all 90 iteration cells.
- **The flip count's alignment.** The count is by iteration number. From iteration 49 the adopted run is three
  iterations behind the base in stages, so some flips come from different stage windows rather than from the rows'
  widths.
- **Expected effects that did not occur, or differed:**
  - The toy put the disk "only just" open. On bgal the disk's rows pass comfortably: on bgal's smaller crops (108 to
    130 pixels at the dense stages, against the benchmark's 160) the rows gain more than on the benchmark.
  - The toy saw the draw's allocation cost three to five times on macOS. The Dell shows 2 to 4 %; on the M5, with
    the small-allocation zone on, removing the allocation was 3 to 9 % slower.
  - The patch was expected to lose. It lost by more than the premise allowed, for the mechanism in section 1.
- **An unplanned effect:** the adopted bgal run took 92 iterations against 88 or 89. Most of the difference is one
  stage exit (section 5).
- **The 6vxx criterion.** The after-profile's failure rate rose from 0.20 to 0.25 against the criterion that it
  not rise. The maintainer's ruling accepted it: the adoption stands, without a wider profile.
- **Files outside the table:** none. One file (`simple_test_ui_class.f90`) was added to the file table in Phase 1,
  before its edit.

## 5. Evidence against the baseline

Paths are under `/home/elmlundho/agent_runs/shift_rows/scratch/keep` unless they start with `../logs`.

- **Gates.**
  - Fast gate 15 of 15 on the Release tree after every round of edits, and on the Debug tree with bounds checks at
    Phase 1, 2 and 3's final code (`build_debug_1.gate_p3.log`).
  - The rows' tester passes 34 of 34 on both trees.
  - The fast gate on the final tree in Phase 5: 15 of 15 (`../logs/p5_gate.log`, again after the document edits,
    `../logs/p5_gate2.log`, and once more after the ruling, `../logs/p5_gate3.log`).
- **Identity while nothing was adopted** (Phases 1 and 2, at one thread on frozen installs against Phase 0):
  - `simulated_workflow_6vxx` `test=identity`: 182 of 182 outputs the same (`identity/cmp_p0a_p1_*`);
  - the shift maps' identity files under estimated plans: byte-identical;
  - `suite=fills`: identical in every configuration.
- **Thread identity after the adoption.** `suite=fills` on the adopted install: 96 configurations (one thread
  against the team, batches, parts, one and two states), 0 differing entries (`bench/p3_fills_adopted`).
- **The premises (Phase 0)**, from bgal's fill records (base run 1, base run 2 in brackets) and the block kernel
  timed at bgal's sizes (six threads, estimated plans). The dense stages have four geometries: crops of 108, 120 and
  130 pixels with the band of Fourier shells k = 2 to 26, 36, 48 and 65.
  - Inputs:
    - the grid's distinct shifts: window 8, 8, 8 and 25; disk 73, 145, 241 and 441;
    - the coarse band's share of the shells: 0.48 to 0.49;
    - the kernel's sums a pair: 0.452, 0.578, 0.924 and 1.436 µs;
    - its inverse transform a pair: 0.183, 0.186, 0.272 and 0.281 µs.
  - The rows' least cost (shifts times the band's share of the sums plus the transform) against production's map:
    - window 3.2, 3.7, 5.8 and 24.4 µs against 62, 78, 107 and 210 µs;
    - disk 29.2, 67.7, 174.5 and 430.7 µs against 248, 468, 898 and 1,697 µs.

    Ratio over the run: window 15.0 (15.4), disk 8.3 (9.3). Scaled by bgal's own kernel cost (1.95 to 2.6 times the
    benchmark's) it is 6.3 and 4.1; on the benchmark at bgal's sizes, 9.5 and 5.5.
  - The patch's least cost, 83 kernel pairs: 52.7, 63.4, 99.3 and 142.5 µs against production's search at 163, 247,
    339 and 434 µs.

    Ratio over the run: 3.46 (3.55); scaled, 1.50; on the benchmark at bgal's sizes, 1.73; at the benchmark's own
    sizes, 1.60 and 1.70 (six threads and one).

    With 50 kernel pairs, the toy's two-level patch (never built, reported only): 5.75 (5.90), 2.50 scaled, and 2.66
    and 2.83 at the benchmark's sizes.
- **Benchmark (Phase 0)**, box 180 and the toy's grids (window 43 shifts, disk 351), medians of three rounds, spread
  at most 2.1 %, at six threads / one thread:
  - a map costs 339 / 313 µs on the window and 1,833 / 1,739 µs on the disk, every width taken;
  - a block-kernel pair costs 4.72 / 4.27 µs;
  - a search costs 388 / 364 µs, with 11.8 evaluations.
- **Rows against maps (Phase 1)**: the gain (maps' thread-time over the rows'), one state, two rounds, six threads /
  one thread (`bench/p1_rows_table.txt`):

  | pool | window | disk |
  | --- | --- | --- |
  | 16 | 1.29 / 1.32 | 0.87 / 0.92 |
  | 64 | 2.26 / 2.50 | 1.74 / 1.81 |
  | 80 | **2.36 / 2.61** | **1.82 / 1.89** |
  | 256 | 2.87 / 3.16 | 2.25 / 2.33 |

  - At four states the results are the same within 0.06.
  - The checks passed 48 of 48:
    - agreement 4.8e-7 against 1e-4;
    - team identity 0;
    - the refinement's outcome (pairs worse under the rows less pairs better): window +6 against the bound 81.9,
      disk +33 against 84.5; at four states -7 and -44 against about 63.
  - At bgal's own sizes, an experimental copy measured gains of 3.1 to 5.5 (window) and 1.8 to 3.6 (disk).
- **Patch against search (Phase 2)**, 20,000 production cells a map:
  - gain 0.137 / 0.137 (window) and 0.102 / 0.101 (disk), six threads / one thread;
  - another rotation in 80.15 % and 79.23 % of cells against the frozen 20.46 % and 20.07 %;
  - a loss above the search's in 10.38 % and 4.57 % of cells against 12.60 % and 12.26 %.
- **The draw's arrays (Phase 1)**, three interleaved rounds: the width's reduction went from 175.4 to 171.6 µs a map
  (window, six threads), 167.0 to 160.9 (one thread); disk 1,081.8 to 1,047.6 and 1,039.2 to 1,006.9. The base's own
  spread was 1.4 to 3.6 % of a map's whole cost, and 0.1 to 3.2 % of the reduction alone.
- **bgal, the map tolerance (Phase 3)**:

  | run | FSC < 0.5 first at shell | FSC < 0.143 first at shell | correlation with base 1, whole / mask |
  | --- | --- | --- | --- |
  | base 1 (Phase 0) | 78 (4.24 Å reported) | 88 (3.75 Å) | 1 |
  | base 2 (Phase 0) | 77 (4.29 Å) | 89 (3.71 Å) | 0.99858 / 0.99847 |
  | base 3 (re-run) | 78 | 88 | 0.99857 / 0.99845 |
  | base 4 (re-run, byte-identical to base 1) | 78 | 88 | 1.00000 / 1.00000 |
  | **adopted** | **77 (4.29 Å)** | **89 (3.71 Å)** | **0.99813 / 0.99798** |

  The tolerance is one shell, and the correlation floor is 0.98: **passed**.
- **The fill on bgal, before and after**, by stage. Thread-µs per screened pair; the four base runs' range, then the
  adopted run (`bgal/tables/p3_stage_table.txt`):

  | stage (directions, Fourier shells) | base | adopted |
  | --- | --- | --- |
  | 1,000, k = 2 to 26 | 84.5 to 96.7 | 21.3 |
  | 1,000, k = 2 to 36 | 74.2 to 80.8 | 22.3 |
  | 2,500, k = 2 to 48 | 108.8 to 115.2 | 35.6 |
  | 2,500, k = 2 to 65 | 207.1 to 214.5 | 130.2 |
  | all dense iterations | 93.8 to 101.8 | 32.7 |

  - The fill's thread-seconds per particle and iteration fell from 23.7 to 25.4 ms to 18.6 ms.
  - The screen's share of the fill fell from 0.32 to 0.14.
  - A search costs the same (229 to 247 µs against 220).
  - Peak memory is unchanged.
  - Whole run: 11:50.8 for 92 iterations, against 11:51 to 12:27 for 88 or 89. The dense iterations took 9.5 s each,
    against 10.8 to 11.1 s.
  - Three stages differ in length:
    - the 12.55 Å stage takes three more iterations: its 0.143 FSC estimate flickered by one shell, and the exit
      needs two iterations without gain;
    - the first 5.02 Å stage takes one more;
    - the final stage takes one fewer.
- **The flip count**, by iteration: particles whose disk flag `shift_needs_disk(shsig, trs)` differs between runs.
  Here `shsig` is the particle's recorded shift width and `trs` the stage's window
  (`bgal/tables/p3_decision3_vs_base4.txt`).
  - Adopted against base 1 (through its byte-identical re-run): **1,066** over iterations 41 to 70. None differ at
    41, where every particle is on the disk; 30 to 63 of 5,061 particles an iteration from 42 to 64; then 1 to 21.
  - Between two base runs: 27, none through iteration 64.
  - Over iterations 42 to 70 the disk holds 0.6 % of the particles an iteration on average in the base, 0.65 %
    after the adoption.
- **The 6vxx profile**: `simple_test_exec test=profile target=simulated_workflow_6vxx nseeds=20 nthr=1 ncunits=24
  keep_outputs=no`, on the base install and then on the adopted install (`profiles/p5_before`, `profiles/p5_after`;
  verdict `profiles/p5_profile_cmp.txt`).
  - Before: 23:11:38 to 23:48:10, load 0.17 at the start. After: 23:48:10 to 00:24:55, load 1.34 (the before
    profile's tail).

  | gate row (floor) | median before | median after | spread before |
  | --- | --- | --- | --- |
  | map correlation with the truth (at least 0.80) | 0.8938 | 0.8960 | 0.0154 |
  | resolution at FSC 0.143, Å (at most 6.0) | 4.026 | 4.026 | 0.187 |
  | median pair pose error, degrees (at most 15) | 0.994 | 0.960 | 0.155 |
  | pairs within 5 degrees (at least 0.45) | 0.975 | 0.972 | 0.037 |
  | extracted particles, 2D classes, and every check row | the same | the same | |

  - Gate rows outside the before spread: none.
  - Failure rate: 0.20 before (offsets 4, 11, 16, 19), **0.25 after** (offsets 4, 9, 11, 16, 19). Every failing
    execution fails the same four rows: truth correlation, resolution, pose error and pairs within 5 degrees.
  - For context, an earlier run's base profile of the same entry at another commit (`f32_pcg`, 2026-11-28) failed 5
    of 20 (offsets 3, 4, 11, 16, 19).
  - Every failed execution keeps its log and metrics. Offset 9's outputs were kept until the ruling and then
    deleted.

## 6. Left open for the maintainer

- **Resolved: the 6vxx profile.** After the adoption 5 of 20 seeds failed against 4 before, against the plan's
  criterion that the failure rate not rise. The run stopped and offered three options: accept the flip, run a wider
  profile, or reject the adoption. The maintainer ruled on 2026-12-07, "Accept the flip". The single flip is the
  profile's noise because:
  - seeds 4, 11, 16 and 19 fail in both profiles;
  - the discordant seeds are one to none;
  - every gate row's median is inside the before spread;
  - seed 9 was the weakest passing seed before;
  - the entry failed 5 of 20 at `f32_pcg`'s commit.

  The adoption stands, and no wider profile was run.
- **The read on Apple silicon** (section 8) was made on 2026-12-07: both maps clear 1.00 (window 2.14, disk 1.43
  at bgal's pool, six threads). Decision 9's change, 3 to 9 % slower in `us_reduce` there, was
  dropped on the maintainer's word.
- **Reported, not gated:** the flip count, the fill's records, bgal's whole wall time and its stage lengths.
- **Data-dependent:**
  - The rows lose to the maps for pools below about 10 (window) or 20 (disk). bgal's dense pools are twice the
    refined count: 110 in the first dense stages, falling to 40 and below in the last iterations (12 at the adopted
    run's end, 14 at the base runs'). A
    data set with very small pools would see less gain; bgal's finest stage already shows only 1.6×.
  - Several states run through the same per-state width budget. `suite=fills` at two states is identical across
    teams, but no multi-state real-data run was made.
- **Follow-ups outside this plan:**
  - The neighbourhood table and the 2D tables still screen with coarse maps. On bgal the neighbourhood table's maps
    cost 374 thread-seconds over iterations 71 to 89 (base run 1), about a third of the dense screen's 1,187 before
    the adoption.
  - The rows' width keeps the maps' definition; what that width should mean stays with
    `polar_shift_laplace_width.md`.

## 7. For mlx-fortran

The plan lifts crossings 16 and 17 of mlx-fortran's ledger. The ledger on this machine (mlx-fortran `1fb697a`) ends at
crossing 15, so the pairing below follows the plan's order. SIMPLE was read and measured at `302f78766`.

- **Crossing 16, the screen as rows: kept, for both maps, in the dense 3D probability table.** The constants SIMPLE
  kept:
  - copies of the particle at every distinct shift of the map's grid (`1 + (nrho - 1) nalpha`): the origin's from
    the particle's memoised terms, the others made by `memoize_shifted_ptcl`, all kept on the coarse band
    (`kscreen = max(kfrom + 1, kto / 2)`);
  - tiles of 16 copies by 32 references through `cgemm`, as the block kernel tiles, with a half tile of 16
    references for a short last tile;
  - one complex-to-real transform for each copy of a tile, batched over the tile's references;
  - the mode of the tempered posterior, and the physical width. Each row's weights are taken relative to its own
    least loss. Points 40 nats (natural units of log-probability) below the peak are dropped, and whole rows 40 nats
    below the running peak are skipped. The rest is combined with that running peak in double precision;
  - the origin counting as many cells as the map has directions;
  - the width budget applied afterwards in the pool's order.

  Gain on the Dell at a pool of 80: 2.36 and 2.61 (window, six threads and one), 1.82 and 1.89 (disk); three times
  in production on bgal. A copy costs about 47 µs on the Dell, which sets the pool of equal cost at about 10
  (window) and 18 to 20 (disk). The disk passes more easily on bgal than the toy suggested: on bgal's smaller crops
  (108 to 130 pixels at the dense stages, against the benchmark's 160) the rows gain more than on the benchmark.
- **Crossing 17, the in-cell patch: dropped.** A node needs the pair's terms at its own shift: a full-band scan of 51
  to 56 µs on the Dell, not a memoised kernel pair (2.9 µs). With 58 to 81 nodes, the patch cost 7 to 10 times the
  L-BFGS-B search (gain 0.14 window, 0.10 disk). It also ended at another rotation in 80 % of cells. The toy's gain
  rests on the GPU's parallel scans; on the CPU only a search that scans little is cheap.
- **Findings a toy's CPU baseline may rest on:**
  - OpenBLAS rounds `cgemm` by column position (`score_block_posterior` and the rows: a pair is bit-identical
    whatever its neighbours, not across positions).
  - Seeded SIMPLE runs plan FFTW with the estimate planner, production measures (`has_global_seed` in
    `simple_polarft_memo.f90`). A seeded CPU baseline runs slower plans: 4 to 31 % on the maps' construction.
  - After the adoption, bgal's dense fill spends 14 % of its thread-seconds on the screen and 47 % on the searches.
    Before, the shares were 32 % and 39 %.

## 8. The read on Apple silicon

A scratch copy of SIMPLE at `302f78766` with the run's diff applied, and a second copy at `302f78766` alone for the
draw's comparison. Each is built Release with its tests (`cmake -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTS=ON`), then
`make`, `make install` and `scripts/run_fast_gate.sh <tree>`. Every timing runs under `env -u MallocNanoZone`,
nothing else heavy runs during it, and the load is recorded. The Dell pinned six threads to CPUs 0-5 and one thread
to CPU 0; the Mac does not pin.

| command (in an empty directory, on the run's build unless said) | what it reads | Dell | M5 Ultra |
| --- | --- | --- | --- |
| `scripts/run_fast_gate.sh <tree>` (both builds) | gate | 15 of 15 | 15 of 15 (both) |
| `simple_test_exec test=unit_pftc_align2D3D suite=polar_shift_rows` | the rows' tester | 34 of 34 | 34 of 34 |
| `env -u MallocNanoZone simple_test_exec test=polar_matching_bench suite=rows nthr=6`, its one-state rows | gain at pools 16 / 64 / 80 / 256, window | 1.29 / 2.26 / **2.36** / 2.87 | 1.02 / 2.02 / **2.14** / 2.61 |
| the same, its one-state rows | the same, disk | 0.87 / 1.74 / **1.82** / 2.25 | 0.65 / 1.35 / **1.43** / 1.80 |
| the same | `polar_rows_check.tsv`: checks passed | 16 of 16 | 16 of 16 |
| `env -u MallocNanoZone simple_test_exec test=polar_matching_bench suite=rows nthr=1`, its one-state rows | gain at pools 16 / 64 / 80 / 256, window | 1.32 / 2.50 / **2.61** / 3.16 | 1.03 / 2.04 / **2.16** / 2.65 |
| the same, its one-state rows | the same, disk | 0.92 / 1.81 / **1.89** / 2.33 | 0.67 / 1.39 / **1.47** / 1.86 |
| `env -u MallocNanoZone simple_test_exec test=polar_matching_bench suite=shiftmap nthr=6`, base then run's build, three rounds interleaved | `us_reduce`, window / disk, µs a map | 175.4 → 171.6 / 1,081.8 → 1,047.6 | 160.1 → 175.4 / 963.6 → 1,016.6 |
| the same runs' one-thread rows (the suite times teams of six, three and one) | the same | 167.0 → 160.9 / 1,039.2 → 1,006.9 | 139.3 → 143.4 / 895.0 → 944.4 |
| `simple_test_exec test=polar_matching_bench suite=fills nthr=6` (run's build) | configurations differing | 0 of 96 | 0 of 96 |

Read on the M5 Ultra on 2026-12-07 (30 cores, macOS, GCC 16 of Homebrew, `USE_ARCHOPT=ON`, `.deps` copied), from
scratch copies built as above; medians of the three interleaved rounds for `suite=shiftmap`. The load was 9.6 falling
to 3 during the six-thread `rows` run (the builds' tail; both forms are timed interleaved within it, and its one-thread
rows agree with the separate one-thread run, at load 1.1 to 2.1, within 0.1), 1.1 to 4.5 during the rest. The map
named `screen` in the benchmark's tables is this report's disk.

- **Both maps clear 1.00 on the M5, and 1.30 too**, at bgal's pool of 80: window 2.14 and 2.16, disk 1.43 and 1.47 at
  six threads and one. The gains are lower than the Dell's, the disk's most; the pool at which the forms cost the
  same is about 16 for the window and between 16 and 64 for the disk (0.65 at 16, 1.35 at 64), against about 10 and
  18 to 20 on the Dell. At four states the gains are the same within 0.03.
- **Decision 9's change is slower on the M5**: `us_reduce` rises 9 % (window) and 5 % (disk) at six threads, 3 % and
  6 % at one, where the Dell gained 2 to 4 %. The rounds agree within 1 to 4 %, so the sign is clear. The maps' whole
  thread-time rises 1 to 4 %. A likely mechanism, not tested: the three arrays are now components reached through the
  per-thread work (`wk%row_weights`, `wk%delta`, `wk%prefix`), whose aliasing with `wk%lw` the compiler cannot rule
  out, while with the small-allocation zone on (`env -u MallocNanoZone`) the removed per-call allocation was cheap.
  Since the adoption, the dense fill no longer makes shift maps; the neighbourhood and 2D tables still do.
- **Decision 9 dropped** (Hans, 2026-12-07: "Drop decision 9"). `simple_polarft_shiftmap.f90` is the base's again and
  the three components left `shiftmap_work`. After the drop, on the M5: `make`, the fast gate 15 of 15,
  `unit_pftc_align2D3D` 8,139 of 8,139 assertions, `suite=fills` 0 of 96 differing. The shift maps' arithmetic is the
  base's, so their identity files are the base's.

## 9. Proposed skill lines

Not applied (the run edits no skill):

- `simple-main-pftc`, Rules, after the shift maps' rule:

  > The dense 3D table screens with the rows (`_shiftrows`): `setup_shiftrows` after `setup_shiftmaps` (kept while
  > no map is rebuilt), then `shiftrows_copies` and `shiftrows_screen` on the same thread. The rows give
  > `shiftmap_mode`'s answers (mode, loss, shift in the reference's frame, physical width) for a pool at once. A pair's
  > values depend on its column's position in `cgemm`, not on its neighbours; keep a particle's pool order fixed.
  > `gen_shiftmap` and `shiftmap_mode` stay for the neighbourhood and 2D tables, the classic map search, the
  > matching benchmark, the rows' agreement hook (`shiftrows_agreement`) and the testers.
- `simple-main-pftc`, Tests:

  > `unit_pftc_align2D3D suite=polar_shift_rows`; `polar_matching_bench suite=rows` compares rows and maps on
  > production's pools, with checks against the plan's bounds in `polar_rows_check.tsv`.
- `simple-main-strategies-probabilistic`:

  > `finish_particle_map` screens a particle's pool with the rows in one call. The width budget
  > (`update_screen_best`) is applied by the caller in the pool's order. The fill records write `fill rows ...`
  > stages, and `fill coarse maps (all)` counts the screened pairs.

## 10. The working tree

`git status --porcelain` against `302f78766` at the end of the run:

```
 M doc/implementation_notes/README.md
 M doc/implementation_notes/planned/polar_shift_rows_and_patch.md
 M doc/policies/test_environment_policy.md
 M src/main/commanders/test/simple_commanders_test_class.f90
 M src/main/commanders/test/simple_commanders_test_highlevel_matchbench.f90
 M src/main/commanders/test/simple_polar_matching_bench.f90
 M src/main/pftc/simple_polarft_calc.f90
 M src/main/pftc/simple_polarft_memo.f90
 M src/main/strategies/search/probabilistic/simple_eul_prob_tab.f90
 M src/main/strategies/search/probabilistic/simple_eul_prob_tab_utils.f90
 M src/main/ui/simple_test/simple_test_ui_class.f90
 M src/main/ui/simple_test/simple_test_ui_highlevel.f90
?? doc/implementation_notes/planned/polar_shift_rows_and_patch_report.md
?? src/main/pftc/simple_polarft_shiftrows.f90
?? src/main/pftc/simple_polarft_shiftrows_tester.f90
```

## 11. Commit message

For the commit after the read on Apple silicon and the maintainer's review:

```
Screen the dense table's shift maps as rows of shifted particles

The dense 3D probability table screened each pooled reference with a
coarse shift map (gen_shiftmap, shiftmap_mode). It now makes the
particle's copies at every shift of the map's grid once, scores the pool
in tiles of 16 copies by 32 references through the block kernel's cgemm
and one batched inverse transform a copy, and reduces each pair's rows
to the map's answers: the mode, its loss and shift, and the physical
width.

- pftc: new submodule simple_polarft_shiftrows (set-up kept while no map
  is rebuilt, copies, screen) and its tester (unit_pftc_align2D3D suite
  polar_shift_rows).
- probabilistic: finish_particle_map screens with the rows; the fill
  records write the rows' stages.
- polar_matching_bench: suite rows (both screens on production's pools,
  the agreement, team identity and refinement-outcome checks).
- docs: plan, report, test environment policy, index row.

On the Dell the rows cost 1/2.36 (window) and 1/1.82 (disk) of the maps'
thread-time at bgal's pool of 80 at six threads (1/2.61 and 1/1.89 at
one), a third of a map per screened pair in production. bgal's fill
takes 21-27 % fewer thread-seconds per particle and iteration; its final
map stays within one Fourier shell of the base's at correlation 0.998.
The in-cell patch of 81 shifts was measured and dropped: 0.14 and 0.10
of the L-BFGS-B search's speed.

Plan and report: doc/implementation_notes/planned/polar_shift_rows_and_patch*.md
```

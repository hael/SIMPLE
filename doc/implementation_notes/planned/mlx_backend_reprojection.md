# The MLX backend's reprojection: the model's polar projection on the device

Status, 2026-12-11: planned; decisions 1 to 10 were ruled by the maintainer the same day, together and as
proposed ("Launch as proposed"). Base: `1da3e2d32`
(the code check and the measurements were made at `287e7e096`; the one commit between adds a plan for the dell and
touches no file of this one).
Supersedes: none; it follows [`mlx_backend_tile_pipeline.md`](mlx_backend_tile_pipeline.md) ("the fourth run")
and the first plan [`mlx_backend_polar_matching.md`](mlx_backend_polar_matching.md), whose Phase 6 (the searches
on the device) is closed by section 1. Depends on: the GPU route as committed at the base (validated: yes, the
fourth run's gates and this session's two real-data runs); mlx-fortran at the head of the maintainer's checkout,
`55f27a0` when this was written (validated: yes for custom kernels, `mlx_from` and `mlx_to`, which the route uses
today). To be run unattended on the Apple M5 Ultra as `mlx_backend_e`.

## 1. Why

Every refine3D iteration the master makes the *reprojection model*: for each state and each half map it pads and
transforms the volume, expands it, and interpolates every reference direction's polar transform from it
(`fproject_polar_batch_opt`, a 27-term Kaiser-Bessel sum a sample); the two banks are written to the files the
parts read. The parts wait while it does.

*Measured* on 2026-12-11 on the M5, `solve3D`, seed 1, 3 parts of 10 threads, `mlx=yes`, the base's tree, the
master's main thread sampled every 10 ms through the whole run (the sampler slows the master by about a tenth):

| | bgal | strep |
| --- | --- | --- |
| Run's wall, final resolution | 291.8 s, 4.03 Å | 387.5 s, 3.12 Å |
| The model (`materialize_reprojection_model_master`) | 31.6 s | 9.6 s |
| The projection (`vol_pad2ref_pfts_opt`) | 19.0 s, 6.5 % of the wall | 4.3 s, 1.1 % |
| of it, the Kaiser-Bessel weights (`apod_fast_device`) | 9.2 s | 2.2 s |
| `pad_fft`, `expand_cmat`, `write_ref_pfts` | 1.8, 2.5, 2.5 s | 0.9, 0.8, 0.8 s |

Without the sampler the fourth run's records give the model 27.6 s of bgal's 264.5 s and 9.6 s of strep's 378.6 s,
over 96 and 98 iterations of 500 to 5,000 directions.

mlx-fortran's toy of this step (its kernel K2, the "fused gather") projects 55.5 million samples in 0.006 s on
this machine against 0.76 s for the toy's host loop at 3 parts of 10 threads (*measured* there, never in SIMPLE;
a motive, not a floor). *Derived*: if the device and the two copies to and from it cost a sixth of the host's
projection, a bgal run gains about 15 s (5 to 6 % of its wall) and a strep run about 3.5 s (1 %). That is the whole
prize: this plan is small and is stopped early if Phase 0 says the prize is not there (decision 9).

*Why not the searches (the first plan's Phase 6).* The toy's device search costs 9.3e-5 s a search with the GPU
to itself; SIMPLE's host search costs 236 to 267 thread-microseconds on real data, 25 to 35 microseconds of a
ten-thread team's wall (*measured*, the fourth run's final tree). The toy's 1.52 times was against the toy's own
host search, about 13 times slower than SIMPLE's. Phase 6 is not run.

## What the code check found (at `287e7e096`)

- The projection is one fused loop over directions, shells and in-plane samples
  (`src/main/image/simple_projector_pft_batch.f90`): rotate the padded polar coordinate, three weights an axis by
  the degree-14 polynomial of `apod_fast_device`, each axis divided by its sum, 27 terms summed with the last
  index outermost, times `OSMPL_PAD_FAC**3`. No bounds test. With `mirr_proj=yes` half the directions are
  projected and `mirror_ref_bank` fills the rest on the host.
- Its callers: `vol_pad2ref_pfts_opt` (`simple_polarft_core.f90`), called twice a state by
  `read_filter_reproject_refvols` (`simple_matcher_refvol_utils.f90`), which the refine3D strategy's two model
  entries reach through `materialize_reprojection_model_from_volumes` (`simple_refine3D_strategy.f90`: the
  distributed master's, and the shared-memory one). The pose students and six testers call the same routines.
- The toy's kernel (`mlx-fortran/src/test/toys/projector/mlxf_toy_projector_workspace.f90`, `GATHER_SOURCE` and
  `GATHER_CUDA_SOURCE`, 45 lines each) is this arithmetic in the same order: one thread an output sample, a
  plain write, no atomics. Three differences from SIMPLE's loop: its coefficients are rounded from double
  (three differ from SIMPLE's literals by one unit in the last place), it rounds by `floor(|x| + 0.5)` where
  SIMPLE uses `nint`, and the kernel's fused multiply-adds are the compiler's. The toy also pads, transforms and
  expands on the device (no gain measured over the host: 0.049 and 0.018 s against 0.058 and 0.011 s) and never
  uploads a host volume or times the fetch of a bank alone.
- The seam's check (`scripts/checks/mlx_seam.py`) and the build (`src/CMakeLists.txt`, the fast gate's
  `check_consumer.py`) are written for any class: a device folder is `src/main/<class>/mlx/`, its port
  `simple_<x>_device.f90` and its factory `simple_<x>_device_factory.f90` beside it.
- The look at the GPU costs a part 0.028 s and its device 0.014 to 0.024 s (*measured*, the parts' records).
- Not checked: whether a part's process is alive, holding MLX's cache, while the master makes the model.

## 2. Contract

- With the key off (`mlx=no`, the default) every result is the base's, byte for byte, and the master's record
  shows zero library calls. The body of `fproject_polar_batch_opt_kernel` is not edited.
- The host's loop is the definition. The device's bank is float32-close to it (section 6), not its bits; the
  files the parts read keep their format.
- The parts' GPU route (the rows, the joint in-plane screen, the tile pipeline) is not edited, and with the key
  on its results change only through the bank it is given.
- The seam's rules as `simple_check.py mlx_seam` holds them, for a second device class. The library is called
  outside every parallel region. One kernel text for Metal and CUDA, proven on a trial when the device is made.
- No new command-line key, no environment variable, no edit of mlx-fortran, no module variable.

## 3. Decisions (ruled as proposed, 2026-12-11)

1. **Where and what is timed.** The M5, 3 parts of 10 threads, bgal and strep seed 1. The judged number is the
   master's model seconds summed over a run (`refine3D reprojection model` of `REFINE3D_STRATEGY_BENCH.txt`),
   with its projection seconds beside it on a new line.
2. **The form.** Only the interpolation goes to the device. The host pads, transforms and expands as today,
   uploads the expanded volume once a half (`mlx_from`), the kernel writes the bank in tiles of directions, the
   host fetches it (`mlx_to`) into the calculator's bank and mirrors and writes it as today.
3. **The kernel** is the toy's, with SIMPLE's arithmetic: SIMPLE's coefficient literals, rounding that agrees
   with `nint` (halves away from zero), the 27 terms in the host's order. A window other than the default
   (`KBWINSZ` 1.5, `KBALPHA` 2) has no device form.
4. **The seam.** A second device class, the projector's: the port `src/main/image/simple_projector_device.f90`
   (an abstract type in host terms: project a bank from an expanded volume, describe, kill), its factory, and
   the device under `src/main/image/mlx/`, which holds its kernel objects and coefficients. The host's bounds
   test of the largest padded coordinate against the expanded volume is made before the upload.
5. **Who makes it.** The refine3D strategy's two model entries ask the route once a model from `params%mlx`,
   look, make the device, and hand it down as an optional argument to `fproject_polar_batch_opt`, which calls
   it in place of its kernel when it is there. The pose students and the testers hand none. The key's table of
   the policy holds: `no` nothing tried; `auto` falls back with the reason in the log; `yes` stops the master on
   a refusal. One line a model: `>>> COMPUTE ROUTE    reprojection: <route and reason>`.
6. **Memory.** Alive at once: one expanded volume and one tile's output, a tile cut to at most 256 MiB
   (*guessed*). A volume above the device's largest buffer is a refusal. After a model the device is killed and
   MLX's cache cleared: MLX's active memory is then zero (asserted in the tester, written to the record).
7. **Agreement** (the acceptance, frozen here). A sample of the device's bank is within 5.8e-5 of the host
   loop's, relative to eight times the sum of its 27 absolute terms (*guessed*: the toy's bound between its two
   routes). Where a rotated coordinate is within 1e-3 of a half-integer the window is a tie: there the device's
   sample is within the bound of the double-precision sum over one of the two adjacent windows, and ties are
   under 0.5 % of the samples (*guessed*; the toy counted 0.06 %). The bank is bit for bit repeatable and does
   not depend on the tile.
8. **Keep rule.** Kept if the larger of two final runs' model seconds on bgal is at least 1.30 times shorter
   than the smaller of two base runs' (*derived*: the project's standing bar; at 27.6 s it asks 6.4 of the
   projection's 16 to 19 s) and strep's larger final is not above its larger base. Otherwise the phase-start
   text is restored and the numbers kept: that is a result.
9. **Strike rule** (Phase 0). If the upload of a volume and the fetch of a bank at bgal's largest sizes take
   more than half the host's projection seconds at those sizes, the run stops with the numbers.
10. **The real-data check** is the fourth run's (its ruling R13): the four final runs each exit 0, make every
    model on the device, hold decision 6, and end inside 3.886 to 5.022 Å (bgal) and 2.984 to 3.710 Å (strep)
    at FSC 0.143 (*measured*: the fourth run's pooled CPU ranges widened by one shell).

## 4. Not in this plan

The Kaiser-Bessel weights on the host (half of the host's loop; work without a GPU, for the dell); the pad, the
transform, the expansion or the file write on the device; a bank that stays on the device; the parts; the pose
students; the searches; anything on NVIDIA (the kernel's CUDA text is written and not run).

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | measurement only | builds, gates, the base runs, decision 9 |
| 1 | new code no production path calls; nothing on either route | decision 7 in the tester; key off byte for byte; the three trees |
| 2 | rounding changes with the key on; nothing with it off | key off byte for byte; decisions 6, 8 and 10 |
| 3 | documents | the fast gate; the docs checks |

## 6. Acceptance

- *Key off.* The sixteen `suite=fills` identity files of `polar_matching_bench` at one thread and the
  `simulated_workflow suite=6vxx` identity, against Phase 0's (base against base first); zero library calls in
  the master's records of one `solve3D` run.
- *Agreement.* Decision 7, in the device's tester on banks of three sizes (the smallest and largest of bgal's
  run and one between), with and without `mirr_proj`, one state and two; a kernel planted with a wrong
  coefficient fails it, then the plant is removed. A source that does not compile is a refusal with the
  library's message, not a crash.
- *Memory.* Decision 6 in the tester and in every master record of every run with the key on.
- *The builds.* Release and Debug with MLX and Release without, each passing the fast gate; in the tree without
  MLX the factory refuses with `built without MLX` and `mlx=yes` is refused as today.
- *Reported, not gated.* The dense rows' scores from a device-made bank beside a host-made one on the bench's
  case; the upload's and the fetch's seconds and bytes; the first kernel compile's seconds; the run's wall.

## 7. Common rules and stop conditions

- Nothing is done before it is built in the three trees and run with its exit checked. The fast gate after
  every edit that compiles. No bound is moved; a comparison is never rerun until it passes.
- Fix as you go only inside the file table. Code comments are self-contained and cite no document.
- Timed runs: the one-minute load at most 2.0 before each (wait at most 30 minutes), nothing else of the run's
  on the machine or the GPU, `env -u MLX_ENABLE_TF32`, `uptime` recorded. Base and final interleaved.
- Instrumented builds are copies under the run's scratch with their patch beside them.

Stops: a file outside the table; the key-off identity failing; decision 7 failing after diagnosis (say which
samples, the two values and the term); decision 9; decision 10 failing; the base not building or not passing
its gate; the GPU not usable with custom kernels; a decision the code contradicts (say what was found).

Gates no ruling may waive: the key-off identity; the build without MLX passing the fast gate at each phase's
exit; `simple_check.py all` and the formatter's `--check` on every file touched.

## 8. Phases

- **Phase 0, the base measured.** No edit but Progress. The three trees and their gates; `info_machine`;
  `test=gpu_route` under both keys. The key-off identity files, base against base. Bgal and strep seed 1 with
  `mlx=yes`, twice each: the model's seconds, and its split (the projection, the pad, the expansion, the write)
  from an instrumented copy; the sizes of every model (padded box, directions, rotations, shells). Whether a
  part's process is alive while the master makes the model. A scratch program against the library: the upload
  of a volume and the fetch of a bank at bgal's largest and smallest sizes, ten times each. Decision 9.
  Exit: every item recorded with its log; decision 8's two base numbers and decision 9's verdict in Progress.
- **Phase 1, the projector's device.** The port, the factory, the device and its tester; the optional argument
  through `vol_pad2ref_pfts_opt` to `fproject_polar_batch_opt`. No production caller hands a device yet.
  Exit: section 6's agreement, memory and builds; key off byte for byte; `mlx_seam` holding with the new folder.
- **Phase 2, the master's model on the device.** Decision 5 in the strategy's two entries; the record's lines
  (the projection's seconds, the route, the bytes sent and fetched, MLX's peak and active memory). Then two
  final runs a set, interleaved with nothing, on a frozen install.
  Exit: key off byte for byte; decisions 6 and 10 on the four runs; decision 8, kept or restored.
- **Phase 3, the record.** `doc/policies/mlx_backend_policy.md` (the second device class, the key's table for
  the master, what was measured), `doc/policies/test_environment_policy.md` where a test changed, the index row
  and the report `mlx_backend_reprojection_report.md`, what was learned first.
  Exit: the fast gate on the three final trees; `git status --porcelain` and `git diff --stat` in the report.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/image/simple_projector_device.f90` | new: the port | 1, 2 |
| `src/main/image/simple_projector_device_factory.f90` | new: the factory | 1, 2 |
| `src/main/image/mlx/simple_projector_device_mlx.f90` | new: the device, its kernel text, the tiles | 1, 2 |
| `src/main/image/simple_projector_pft_batch.f90` | the optional device and the call in place of the kernel | 1, 2 |
| `src/main/pftc/simple_polarft_calc.f90`, `src/main/pftc/simple_polarft_core.f90` | `vol_pad2ref_pfts_opt` hands the device on | 1, 2 |
| `src/main/strategies/search/simple_matcher_refvol_utils.f90` | the model's routines hand the device on | 2 |
| `src/main/strategies/parallelization/simple_refine3D_strategy.f90` | the two model entries make the device; the record's lines | 2 |
| `src/main/mlx/simple_gpu_traffic.f90`, `src/main/mlx/simple_gpu_budget.f90` | a kind of bytes or a bound, if needed | 1, 2 |
| `src/defs/simple_defs_image.f90` | new, if needed: a constant the port and the device share | 1, 2 |
| `src/main/commanders/test/simple_commanders_test_class.f90` | the tester in `gpu_route` | 1, 2 |
| `scripts/checks/mlx_seam.py` | the header's words, if a rule's words change | 1 |
| `doc/policies/mlx_backend_policy.md`, `doc/policies/test_environment_policy.md`, `doc/implementation_notes/README.md` | the policy page, the tests' page, the index row | 3 |
| `doc/implementation_notes/planned/mlx_backend_reprojection_report.md` | new: the report | 3 |
| `doc/implementation_notes/planned/mlx_backend_reprojection.md` | Progress | each |

## Progress

(The run writes one entry a phase.)

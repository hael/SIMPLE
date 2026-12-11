# GTK optional: building SIMPLE without GTK 3 (HPC hosts)

Status, 2026-11-30: approved by the owner ("implement the plan"); Phases 1-2 written and built; Phase 1
exits a-d met on the owner's Mac (ON -> OFF -> ON, second Progress entry); Phase 0 waived (not run, see
Progress). Open: the Phase 2 owner-side exits (the nightly `Build_coarray` Linux leg and a plain
`./compile_csbclust.sh` on the HPC box), both after the change is committed and pushed. Base: `36107a9b7`
(one untracked file, `doc/implementation_notes/planned/cryosparc_particle_import.md`, not touched). Owner:
Dibyajyoti Maity. Revises the 2026-11-24 ruling "GTK in every build" ([select2D.md](../completed/select2D.md), context line 15, which
points here) into "GTK by default, with an opt-out".
Nothing is compiled in the agent's sandbox: every build and run below is the owner's (Mac, gfortran 16; the
HPC box when available).

## Why

Since `3b09dd734` (GTK 3 since `ca87dcf6e`) GTK and pkg-config are REQUIRED: configure stops with a FATAL banner when the
`gtk+-3.0` development files are missing, and it downloads gtk-fortran 3.24.49 from GitHub. HPC login and
compute nodes often have no `gtk3-devel`, often no outbound network, and never need a desktop viewer. Also,
`simple_test_exec` links `libgtk-3`, so a compute node without the GTK runtime cannot start
`simple_test_exec` even when the build node had GTK (validated: no; Phase 0 checks it with `ldd` on the HPC
box). Only two executables use GTK, `simple_viewer` and `simple_test_exec`; `simple_exec` has not linked GTK
since `7d2096f96`.

## What the code check found (at `36107a9b7`)

- GTK-dependent compile set: everything in `src/main/gtk/` (`simple_gtk_utils`, `_draw`, `_image_grid`,
  `_display_panel`, `simple_select2D_window`, `simple_pick_positions_window`, `simple_gtk_tester`);
  `commanders/simple/simple_commanders_select2D.f90` and `simple_commanders_pick_positions.f90`, used only by
  `src/main/exec/simple_viewer_views.f90`; `production/simple_viewer.f90`; and
  `test/simple_commanders_test_class.f90`, which uses `simple_gtk_tester` for `test=gtk`.
- GTK-free despite the name, so kept in every build: `src/defs/simple_defs_gtk.f90` (constants also used by
  `image/simple_stack_display`), `simple_stack_display`, `project/simple_cls2D_selection`,
  `pick/simple_manual_picker`, `commanders/simple/simple_select2D_tester.f90` (`unit_project`),
  `ui/simple/simple_ui_viewer.f90`.
- Precedent for a capability-gated tester: `src/utils/simple_openmp_offload_tester.f90` is always compiled,
  wraps its body in `#ifdef USE_OPENMP_OFFLOAD` and prints "skipped" otherwise; its CTest entry is registered
  only with the capability and counted on top of `SIMPLE_CTEST_BUDGET`.
- Precedent for option-driven source filtering: the `BUILD_TESTS=OFF` block of `src/CMakeLists.txt`
  (`/main/commanders/test/`, `/main/exec/simple_test_exec*`).
- Commander subfolders are per executable: `simple/`, `single/`, `stream/`, `test/`, each with `<dir>.inf`.
- NICE offers only programs whose executable is `simple_exec` or `single_exec`
  (`nice/nice_lite/views/job_builder_views.py`, `batch_views.py`), so the UI registry can stay identical in
  both builds.
- `scripts/simple_check.py test_registry` reads `production/CMakeLists.txt` as text; a registration inside `if()`
  still counts (as `openmp_offload` does). `scripts/default_audit.py` rglobs `src/main/commanders`, so a
  move into a subfolder is seen. `cmake/FindFFTW.cmake` uses pkg-config only `QUIET`; the FATAL pkg-config
  banner exists for GTK alone.

## Contract

- `USE_GTK=ON` (default): the same executables, link lines, CTest entries (47) and `test=gtk` result as at
  the base. The one difference is the global `-DUSE_GTK` define, which costs one full rebuild.
- `USE_GTK=OFF`: configure needs neither GTK 3 nor pkg-config nor network for gtk-fortran; no source of the
  GTK set compiles; no executable links GTK; `simple_viewer` is neither built nor installed; `test=gtk`
  prints "skipped" and stops normally; CTest has 46 entries. The UI registry, the UI JSON, `cmdline` and every
  other executable are unchanged.
- No new parameter, no program behaviour change, no new CMake target, no per-file compile option
  (`doc/policies/compile_time_policy.md`).

## Decisions and rulings

1. (2026-11-30, owner: "ON, explicit opt-out") CMake option `USE_GTK`, BOOL, default ON, declared beside
   `USE_MPI` in the top-level `CMakeLists.txt` and printed in its configuration summary. With ON, the global
   compile definition `USE_GTK` (precedent: `USE_OPENMP_OFFLOAD`, `USE_COARRAYS`). No AUTO detection: a
   host without GTK stops at configure unless the build says OFF. (2026-11-30, owner approved the plan as
   written after the alternative was put to them: a `configure_file` include read by the tester alone, which
   would make switching `USE_GTK` in an existing tree recompile one file instead of the library; not taken.
   A fresh build costs the same either way; the define costs every existing tree one full rebuild on its
   first build after this change, and one per switch.)
2. (agent default) ON with GTK missing keeps both FATAL banners and adds two lines to each: "To build without
   the GTK viewer (e.g. on an HPC cluster): cmake -DUSE_GTK=OFF, or ./compile_<x>.sh --exclude-gtk".
3. (agent default) OFF skips the whole GTK block of `cmake/Dependencies.cmake` (no pkg-config requirement, no
   `pkg_check_modules`, no gtk-fortran fetch or ExternalProject), sets `SIMPLE_GTK_LIBRARIES` empty and
   prints "GTK: OFF (USE_GTK=OFF): simple_viewer is not built"; the dependency summary says NO.
4. (agent default) With OFF, `src/CMakeLists.txt` removes, after the `BUILD_TESTS` filter: every source under
   `/main/gtk/` except `*_tester`, every source under `/main/commanders/viewer/`, and
   `/main/exec/simple_viewer_*.f90`. The gtk-fortran module directory is a PRIVATE include of the library
   (and of the coarray library) only with ON.
5. (2026-11-30, owner: "move to commanders/viewer/") The two viewer commanders move with `git mv` from
   `commanders/simple/` to a new
   `commanders/viewer/` (with `viewer.inf`): the folder of `simple_viewer`'s commanders, as `single/` is
   `single_exec`'s. Module names and the `use` lines of `simple_viewer_views.f90` are unchanged. A future GTK
   commander goes there and is excluded with no CMake edit.
6. (agent default) `production/CMakeLists.txt`: `add_executable(simple_viewer)` and its GTK link only with
   ON; `simple_test_exec` links `SIMPLE_GTK_LIBRARIES` only with ON.
7. (agent default) `simple_gtk_tester` follows the offload tester: always compiled with tests; its gtk, g,
   cairo and `simple_gtk_*` uses, the `gtk_run` type and the private tests and callbacks sit under
   `#ifdef USE_GTK`; with OFF each `run_all_gtk_*` writes
   `>>> gtk: skipped, this build has no GTK (USE_GTK=OFF)`. `simple_commanders_test_class`, the test UI and
   the router are unchanged. This is the only `#ifdef` the change adds.
8. (agent default) The `gtk` platform CTest entry is registered only with ON. `SIMPLE_CTEST_BUDGET` 47 -> 46
   (15 fast + 1 platform + 23 highlevel + 7 library), and `if(TEST gtk)` adds 1, as for `coarrays` and
   `openmp_offload`; with ON the total stays 47. The budget goes down, so no owner raise is needed.
9. (2026-11-30, owner: "--exclude-gtk everywhere, csbclust defaults off") `--exclude-gtk` (passes
   `-DUSE_GTK=OFF`) in the nine `compile_*.sh` that parse `--exclude-tests`, listed in each `--help`. Eight
   keep GTK on by default; `compile_csbclust.sh` (the `module load` cluster script) builds with
   `USE_GTK=OFF` by default, accepts `--exclude-gtk` as a no-op and `--include-gtk` to turn GTK on (the
   flag name is an agent default).
10. (2026-11-30, owner: "Linux coarray leg without GTK") CI: the Linux leg of `ci_build.yml`'s `Build_coarray`
    job runs `./compile_coarrays.sh --exclude-gtk` and drops `libgtk-3-dev` from its apt line, proving the OFF
    path on a host without GTK at no extra CI cost; every other job keeps GTK.
11. (agent default) Docs: `README.md`, `docs/installation.md` (GTK becomes optional: how to turn it off, what
    is lost, an HPC paragraph that also says the pinned OpenBLAS archive is still downloaded at the first
    configure whatever `USE_GTK` says, so an offline host needs `.deps/downloads/` copied from a connected
    one), `doc/how2s/how2set_up_claude_code_dev.md` (dependency line),
    `doc/policies/test_environment_policy.md` (`gtk` joins "when CMake has the capability"). A one-line
    mention of `viewer/` in the `simple-main-commanders` skill is proposed only, applied on approval
    (CLAUDE.md, "Maintaining this config").

Defaults taken without a question: the names `USE_GTK`, `--exclude-gtk`, `commanders/viewer/`;
`simple_viewer` absent rather than a stub saying "no GTK" (a stub needs `#ifdef`s in the router or the
commanders); the UI registry unchanged (`select2D` and `pick_positions` keep executable `simple_viewer`);
`simple_defs_gtk` keeps its name; a `build/bin/simple_viewer` left by an earlier ON install is not removed by
reconfiguring (install never deletes).

## Not in this plan

Any change to the GTK code itself, GTK 4, runtime display handling (`gtkui_display_available` stays), NICE,
making OpenBLAS or libcurl optional, vendoring gtk-fortran, a new build directory (Phase 1 toggles the
existing `build/`), committing (the owner's).

## Phases

### Phase 0: base measurement (owner)

Mac, `36107a9b7`, the existing `build/` (GTK on): `make -C build -j`, `scripts/run_fast_gate.sh build`,
`build/bin/simple_test_exec test=gtk`, `(cd build && ctest -N | tail -1)`, and
`grep -a -c libgtk build/production/{simple_exec,simple_viewer,simple_test_exec}`. HPC box, if at hand: the
configure output (the current GTK banner if `gtk3-devel` is absent) and, where a build exists,
`ldd simple_test_exec | grep gtk` on a compute node.

Exit: fast gate result, `test=gtk` result, CTest count (expected 47) and the three libgtk counts (expected
0, >0, >0) recorded in Progress; base failures recorded, not judged.

### Phase 1: the switch (decisions 1-8)

Exit, all on the Mac in the existing `build/`:
- a. ON: `cmake build && make -C build -j` builds; fast gate 15/15; `test=gtk` PASS; CTest count 47; libgtk
  counts as in Phase 0.
- b. OFF: `cmake -DUSE_GTK=OFF build && make -C build -j` builds (one full rebuild); the configure output has
  no gtk-fortran line and says GTK OFF; fast gate 15/15; `simple_viewer` is no target
  (`make -C build help | grep -c simple_viewer` = 0); `build/production/simple_test_exec test=gtk` prints "skipped" and exits 0; CTest
  count 46; `grep -a -c libgtk build/production/simple_test_exec` = 0.
- c. Back to ON: `cmake -DUSE_GTK=ON build`, rebuild, a. again, then `make -C build install`.
- d. The static gate scripts (registry, descr, cli chain, guide imports, submodule linkage) pass in a. and b.

### Phase 2: scripts, CI, docs (decisions 9-11)

Exit: `bash -n` passes for the nine scripts; each `--help` lists `--exclude-gtk` and `compile_csbclust.sh`'s
also `--include-gtk` (`--help` exits before cmake); `rg -l -- --exclude-gtk compile_*.sh` lists nine;
`ci_build.yml` parses as YAML, its Linux coarray step carries `--exclude-gtk` and its apt line has no
`libgtk-3-dev`. Owner-side: the next nightly `Build_coarray` Linux leg is green; on the HPC box a plain
`./compile_csbclust.sh` configures without `gtk3-devel`, builds, passes the fast gate, and `ldd` of
`simple_test_exec` shows no gtk.

## Change types

| Phase | Type | Gate |
| --- | --- | --- |
| 0 | measurement | none |
| 1 | identical with ON (same executables and outputs); new configuration with OFF | Phase 1 exits a-d |
| 2 | scripts, CI and docs only | Phase 2 exit |

## Stop conditions

- The OFF build needs a GTK module in a source outside the decision-4 set: stop and report; add no `#ifdef`
  elsewhere.
- A gate script must change to accept either build.
- With ON, the executable list, the CTest count or `test=gtk` differs from Phase 0.
- An edit outside the file table.

Gates no ruling may waive: the ON fast gate and `test=gtk` PASS; the OFF build with no libgtk in
`simple_test_exec`.

## File table

| Path | Purpose | Phases |
| --- | --- | --- |
| `CMakeLists.txt` | `option(USE_GTK ...)`, summary line | 1 |
| `cmake/Dependencies.cmake` | GTK block under `if(USE_GTK)`, define, banner lines, summary | 1 |
| `src/CMakeLists.txt` | OFF source filter; conditional gtk-fortran include dirs | 1 |
| `production/CMakeLists.txt` | conditional `simple_viewer`, GTK links, `gtk` CTest entry, budget 46 + 1 | 1 |
| `src/main/gtk/simple_gtk_tester.f90` | `#ifdef USE_GTK`, skip message | 1 |
| `src/main/commanders/simple/simple_commanders_select2D.f90` -> `commanders/viewer/` | moved (decision 5; `mv`, see Progress) | 1 |
| `src/main/commanders/simple/simple_commanders_pick_positions.f90` -> `commanders/viewer/` | moved (decision 5; `mv`, see Progress) | 1 |
| `src/main/commanders/viewer/viewer.inf` | new folder description | 1 |
| `compile_{clean,debug,coarrays,conda,csbclust,gpu,gpu_debug,gui,windows}.sh` | `--exclude-gtk` | 2 |
| `.github/workflows/ci_build.yml` | Linux coarray leg without GTK | 2 |
| `README.md`, `docs/installation.md`, `doc/how2s/how2set_up_claude_code_dev.md` | GTK optional | 2 |
| `doc/policies/test_environment_policy.md` | `gtk` platform row | 2 |
| `.github/skills/simple-main-commanders/SKILL.md` | `viewer/` line, only if approved | 2 |
| `doc/implementation_notes/planned/optional_gtk_build.md` | this plan, Progress | 0-2 |
| `doc/implementation_notes/completed/select2D.md` | pointer from its "GTK in every build" dependency to this plan (added on the owner's go-ahead) | 2 |

## Progress

### 2026-11-30, Phases 1-2 written (agent sandbox: no gfortran, no cmake; base `36107a9b7`)

Phase 0 was not run: the owner asked for the implementation directly and the checkout has no `build/`, so
the base build numbers (expected: 47 CTest entries; libgtk in `simple_exec` 0, in `simple_viewer` and
`simple_test_exec` more than 0) are still to be recorded by the owner. Static base, recorded: the six gate
scripts (`test_registry`, `descr`, `flex_dag`, `guide_imports`, `cli_chain`,
`submodule_linkage`) pass; `scripts/default_audit.py` generates a UI-defaults module with MD5
`a8ce71488445a36bee29d391e35653d8`.

Phase 1 (decisions 1-8): `CMakeLists.txt` (option `USE_GTK`, summary line), `cmake/Dependencies.cmake` (the
GTK block under `if(USE_GTK)`, reindented; `add_compile_definitions(USE_GTK)`; the opt-out lines in both
banners; the OFF status line; the summary), `src/CMakeLists.txt` (the OFF filter after the `BUILD_TESTS`
filter; both gtk-fortran include dirs conditional), `production/CMakeLists.txt` (`simple_viewer` and both
GTK links only with ON; the `gtk` entry under `if(USE_GTK)` beside the other capability-gated entries;
budget 46 plus `if(TEST gtk)`), `src/main/gtk/simple_gtk_tester.f90` (`#ifdef USE_GTK`), the two commanders
moved to `src/main/commanders/viewer/` (byte-identical to `HEAD`), `viewer/viewer.inf`. Static evidence:
- `cpp -traditional-cpp -P` of the tester: without `USE_GTK` the module is the two entry points writing
  `>>> gtk tile|window: skipped, this build has no GTK (USE_GTK=OFF)` and uses only `simple_defs`; with it,
  the output equals the base file's preprocessed output except two comment lines.
- The OFF filter, applied in Python to the 731 sources under `src/main`, removes exactly 9: the six GTK
  modules of `src/main/gtk`, the two viewer commanders and `simple_viewer_views.f90`. No source outside that
  set uses gtk, gdk, g, cairo, pango or a SIMPLE GTK module, apart from `simple_commanders_test_class`'s use
  of the kept tester.
- The six gate scripts pass; `cli_chain` prints the base's output; `default_audit.py` regenerates the
  UI-defaults module byte-identical to the base; `if`/`endif` balance in the four CMake files.

Phase 2 (decisions 9-11): the nine `compile_*.sh`, `.github/workflows/ci_build.yml`, `README.md`,
`docs/installation.md` (new section "Building Without GTK (HPC Clusters)", with the OpenBLAS offline note),
`doc/how2s/how2set_up_claude_code_dev.md`, `doc/policies/test_environment_policy.md` (the platform row and,
by the AGENTS.md rule, the "process budget" paragraph: 46 plus the gated entries). Evidence: `bash -n` passes
for all nine; each `--help` lists `--exclude-gtk` (`compile_csbclust.sh`: `[--exclude-gtk|--include-gtk]`);
with stub `cmake`/`make` in a scratch copy, `compile_clean.sh` passes `-DUSE_GTK=ON`, with `--exclude-gtk`
`-DUSE_GTK=OFF`; `compile_csbclust.sh` passes OFF by default and with `--exclude-gtk`, ON with
`--include-gtk`; `ci_build.yml` parses as YAML, its Linux coarray step runs
`./compile_coarrays.sh --exclude-gtk`, its apt line has no `libgtk-3-dev`, the macOS step is unchanged.

Decisions taken under delegation and deviations:
- The commanders were moved with `mv`, not `git mv`: the sandbox cannot remove the `.git/index.lock` a
  git write leaves. `git status` shows two deletions and an untracked `src/main/commanders/viewer/`;
  `git add -A src/main/commanders` records the rename. Until then the fast gate warns that two compiled
  sources are untracked.
- `compile_conda.sh --exclude-gtk` still creates its conda environment with `gtk3` and `pkg-config`; only
  the CMake option changes.
- The CI apt line keeps `pkg-config` (FindFFTW tries it first).
- The `simple-main-commanders` skill line for `viewer/` is not applied (proposed in the session).
- `select2D.md` is not edited (outside the file table); this plan's banner carries the cross-reference.

Still open: Phase 0 and the Phase 1 exits a-d on the owner's Mac; the Phase 2 owner-side exits (the
nightly `Build_coarray` Linux leg, a plain `./compile_csbclust.sh` on the HPC box with `ldd` of
`simple_test_exec`).

What it means, in short: the switch is written and every static check that can run without a compiler
passes; nothing has been compiled yet.

### 2026-11-30, Mac ON -> OFF -> ON verification (base `36107a9b7`)

Verified on `master`, HEAD `36107a9b79105bd395eea5ea3151b5f3ed61af3c`, with the uncommitted
implementation above. Preflight status matched the implementation entry, including the two deleted
commander paths and untracked `commanders/viewer/`; the unrelated CryoSPARC note was preserved. Machine:
`FNM-S113581`, arm64, Darwin 25.6.0 (kernel `xnu-12377.161.15.701.48~2/RELEASE_ARM64_T6020`), 10 CPUs;
GNU Fortran/C/C++ 16.2.0, CMake 4.4.5, GTK 3.24.52, pinned gtk-fortran 3.24.49. The initial sandboxed
`sysctl -n hw.ncpu` was denied; the same read succeeded outside the sandbox. Builds and runtime checks
then ran outside the sandbox, including real macOS GTK window tests. No network or window-server
failure occurred. Only the existing `build/` was used; each build ran in the background to completion.

Phase 1 exits:
- a. ON: `./compile_clean.sh` exited 0, including configure, build, fast gate (15/15) and install. Both
  configuration summaries showed GTK ON / GTK 3 and gtk-fortran YES; CTest reported 47 entries with
  `gtk` and `forked_process` under `platform`, with no budget mismatch. Installed
  `simple_test_exec test=gtk` exited 0: cairo tile 9/9 and window 5/5, 14 assertions passed.
  `simple_viewer prg=list` listed `select2D` and `pick_positions`. `otool -L` found no libgtk in
  installed `simple_exec`, and libgtk-3 in installed `simple_viewer` and `simple_test_exec`. Parsing the
  compile database found all seven GTK sources, both viewer commanders and `simple_viewer_views.f90`.
- b. OFF: `cmake -DUSE_GTK=OFF build` and `make -C build -j10` exited 0; the explicit fast gate exited 0,
  15/15. Configure printed the exact OFF banner and dependency summary NO, without pkg-config or
  gtk-fortran fetch/build activity; the build had no gtk-fortran external-project activity.
  `make -C build help` contained zero `simple_viewer` matches; the stale installed viewer remained, as
  expected. `build/production/simple_test_exec test=gtk` exited 0 and printed both exact tile/window
  `skipped, this build has no GTK (USE_GTK=OFF)` lines. CTest reported 46 entries, with only
  `forked_process` under `platform`. `otool -L` found no libgtk in any of the six current production
  executables (`simple_exec`, `simple_test_exec`, `single_exec`, `simple_stream`, `simple_private_exec`,
  `simple_persistent_worker`). The compile database kept only `simple_gtk_tester.f90` under GTK and
  neither viewer commander nor `simple_viewer_views.f90`.
- c. Back ON: `cmake -DUSE_GTK=ON build`, `make -C build -j10`, the fast gate (15/15), and
  `make -C build install` all exited 0. Repeated every ON check above: 47 CTest entries, both platform
  entries, cairo 9/9 and real window 5/5 (14 assertions), both viewer programs, the expected three
  linkage results and all ten specified source files. The restored compile-database source set equalled
  the first ON set. Final cache: `USE_GTK:BOOL=ON`, `BUILD_TESTS:BOOL=ON`; installed.
- d. All six static checks (`simple_check.py test_registry`, `simple_check.py descr`, `simple_check.py flex_dag`,
  `simple_check.py guide_imports`, `simple_check.py cli_chain`, `simple_check.py submodule_linkage`) exited 0 before the clean
  build and ran successfully again in all three fast gates. CLI chain: 598 accepted keys, 559 bindings,
  1848 UI inputs, 53 stream launcher keys, 52 private programs.

Build wall times (measured from process start through exit; not comparable performance benchmarks):

| Setting / command | Exit | Wall time | Log (under `build/test_runs/optional_gtk/`) |
| --- | --- | --- | --- |
| Clean ON, `./compile_clean.sh` (configure + dependencies + build + gate + install) | 0 | 440.154 s (7m 20.154s) | `build_on.log` |
| OFF, `make -C build -j10` | 0 | 206.616 s (3m 26.616s) | `build_off.log` |
| Back ON, `make -C build -j10` | 0 | 208.837 s (3m 28.837s) | `build_back_on.log` |

Each build log has `.rc` and `.time.json` companions. Initial logs were written to `/tmp/optional_gtk/`
and copied after the clean build into `/Users/maityd2/SIMPLE/build/test_runs/optional_gtk/`; all later logs
are there. Evidence: `preflight.log`, `static_checks.log`, `configure_{off,back_on}.log`,
`fast_{on,off,back_on}.log` (CTest wall times 18.29 s, 15.00 s, 15.00 s),
`install_back_on.log`, `gtk_{on,off,back_on}.log`, `viewer_{on,back_on}.log`,
`ctest_{on,off,back_on}.log`, `platform_{on,off,back_on}.log`, `otool_*.log`,
`sources_{on,off,back_on}.log`, `compile_commands_{on,off,back_on}.json`, and `checks_*.json`.

Unexpected / limits: every fast gate issued the expected warning for the two untracked compiled viewer
commanders. A supplemental audit after the requested checks exited 1 because its assertion incorrectly
expected nine removals from the *whole* compile database: there are ten, the specified nine library
sources plus `production/simple_viewer.f90`, as required when the executable target is removed. This was
an audit expectation error, not a product failure; scope the count to `src/` for nine, or expect ten over
the whole database. The paths and error are recorded in `source_set_comparison.log` and
`supplemental_audit_error.log`; no build/test or audit was rerun. No requested configure, build, gate,
runtime, count or linkage check failed, and no implementation fix was made. SHA-256 comparison before
this entry confirmed all existing tracked/untracked non-ignored files unchanged and identical Git
status (`worktree_audit_before_record.log`). `.codex/branch-context/master.md` does not exist, so no
context pointer was written. Phase 0 at the unchanged base was not run; neither were
`compile_coarrays.sh`, `compile_csbclust.sh`, high-level CTest labels, Linux/nightly CI or the HPC host.
The OFF run was on this Mac with GTK installed; an actually GTK/pkg-config-free host remains an HPC/CI
check.

What it means, in short: all requested Mac ON -> OFF -> ON build and runtime checks pass, including
both real GTK window runs; `build/` is left GTK ON and installed, with no implementation changes.

### 2026-11-30, status after the Mac verification (agent)

The agent checked the second entry against its logs in `build/test_runs/optional_gtk/` (build and CTest exit
codes, the configure lines, `Total Tests` 47/46/47, the fast gate 15/15 three times, `test=gtk`, `otool`,
and the compile databases: OFF drops exactly the nine library sources plus `production/simple_viewer.f90`,
and back-ON equals the first ON set). On the owner's go-ahead: the status banner updated, Phase 0 recorded as
waived, and a pointer to this plan added to `select2D.md` (its "GTK in every build" dependency; the first
entry's "not edited" no longer holds). The owner has staged the move: git records both commanders as
renames with no change, and `viewer.inf` as added. The `simple-main-commanders` skill line is applied on
the owner's approval ("Where to start": `viewer/`, left out with `USE_GTK=OFF`). Awaiting the owner: the commit. Open exits: the nightly `Build_coarray` Linux
leg and a plain `./compile_csbclust.sh` on the HPC box, both after commit and push.

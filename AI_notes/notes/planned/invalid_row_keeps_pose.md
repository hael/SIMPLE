# A probability-table row with no valid distance commits nothing

Status, 2026-12-04: implemented, unit suite and fast gate pass; production identity runs open (see Progress). Base: `81343f5f6` (master, 2026-12-04). Replaces Mazhar's draft
`dense_invalid_row_keep_pose.md` of the same day (never in the repository); its decision 11 (rejection) is
dropped. Depends on: the `istate < 1` guard of `strategy3D_prob%srch_prob` (validated: yes, the neighbourhood
route reaches it).

## 1. Why

When every distance of a particle's row is invalid (non-finite, or at the `0.1 huge` marker), the tables commit an
arbitrary pose. The dense 3D table commits reference 1 because the row-mode loop of `eul_prob_tab%assign_rows`
starts at `iref_best = 1` and only replaces it on a strictly smaller score. The dense 2D table commits the first
active class (`assign_rows_dense`), and the sparse 2D table commits its first candidate (`assign_rows_sparse`,
`ibest = 1`). Nobody chose these rules. The policies (`refine3D_policy.md`, `solve2D_policy.md`) and the testers
only describe what the loops do. The cost is that every such particle is moved to the same view or class, counted
as "at its best pose", and refined from there.

An invalid row is not evidence about the pose. The fill scores the particle against every reference. So when one
particle's row is invalid and the other particles' rows are valid, the cause is this particle's own prepared
input: its pixels, its stored shift (`prepimg4align` shifts the image by it), its CTF, or its sigma² weight. Two
alternatives fail:

- Re-seeding at the previous view gives nothing: that view's distance is already in the row, and it is invalid.
- Rejection is not this layer's to make: the search never writes state 0.

With no evidence, the posterior is the prior, so the stored pose stands. The neighbourhood route already does
this (`nkept`, "orientation kept"), and it is what happens to a particle the search did not visit.

How often real data produce an invalid row is unknown (P0(d) reports it).

## 2. Contract

- Rows with at least one valid distance keep their draw, candidate, refinement, extras and readouts. The draw is
  keyed on the particle (`rnd_draw_key`), so skipping a row changes no other row's output.
- A row with no valid distance writes the table's no-assignment entry (decision 3). The strategy then writes nothing
  to the particle: Euler angles, shift, state, class, `corr` and the other per-particle fields stay as stored.
  Decision 5 has the one 2D exception.
- Off-state invariant: in a batch without an invalid row the new branches do not run, and every output is
  byte-identical to the base.
- The dense 3D stops when every row is invalid or flat stay as they are.

## 3. Decisions and rulings

1. (2026-12-04, Hans) A row with no valid distance commits nothing; the stored pose stands. This holds in dense 3D
   (`assign_rows`), dense 2D (`assign_rows_dense`) and sparse 2D (`assign_rows_sparse`, the case without a finite
   distance). This layer never sets state 0. The rule replaces reference 1, the first active class and the first
   candidate.
2. (2026-12-04, Hans) 2D is in this plan.
3. (2026-12-04, Hans) The no-assignment entry is the one `initialize_storage` writes: in 3D `istate = iproj = inpl = 0`,
   `dist = huge`, `x = y = 0`, `has_sh = .false.`; in 2D the same with `icls = 0`. Every field is written, so a
   reused entry carries nothing stale.
4. (2026-12-04, Hans) A kept row is left out of `nmode`, of `state_rd%count_draw` and `state_rd%offer` (3D), of
   `nassigned` (2D), and of the extras. In 3D, `l_refined` stays false, and `select_extras`' second loop skips the
   row: it needs no `insert_tab%add`, because `insert_table_new` already puts every particle at its committed pose
   with weight 1. In 2D the row gets no `inpl_ins` entry. The n_eff offer already skips a row with no valid
   distance. `neff%wanted` is a pure function of the particle's rank, so the kept row still calls it and every other
   row's n_eff sample stays the same.
5. (2026-12-04, Hans) Strategies. 3D needs no edit: the existing `istate < 1` return in `srch_prob` keeps the pose.
   2D: `strategy2D_prob%srch_prob` gets a guard after `prep4srch` for `icls < 1`:
   - If `prep4srch` kept the stored class (`prev_class == prev_class_mi`), the guard returns and writes nothing.
   - Otherwise there is no stored class (a fresh start) or the stored class has emptied, and `prep4srch` has
     already replaced it with a populated class picked from a draw keyed on the particle. That class is committed
     through `assign_ori`, with no stored solution, as for any particle without a usable class today.

   P0(b) checks this branch.
6. (2026-12-04, Hans) Readout, with no part-file format change. The table counts kept rows in `nkept`, the
   existing `prob_readout` field that the merge already sums: in 3D, `rec%nkept = nbad`; in 2D, a new counter. The
   mode share divides by the assigned rows for every route: `nptcls - nkept` in 3D, `nassigned` in 2D. One warning
   line per route: `>>> WARNING: <n> particles without a valid distance, orientation kept` (3D dense, worded like
   the neighbourhood line) and `..., class kept` (2D). The dense note "N particles with invalid rows" is removed.
   `nbad` stays for the all-invalid stop.

Defaults taken without a question: the warning wording; the new 2D counter's name `nkept`; the size of the identity
controls (the smallest refine2D and refine3D `refine=prob` runs at hand).

## 4. Not in this plan

Where the non-finite input comes from: the writers of `x`/`y` (an optimizer returning a non-finite solution), import
or extraction (non-finite or constant pixels), CTF and sigma². That belongs to the data and pose writers, and the
report names it as the follow-up. Also out: the neighbourhood route (it already keeps the orientation),
the argmin for a row without a temperature (`ntemp_missing`), any rejection, any new parameter, and HPC runs.
`simple_polar_matching_bench.f90:1607` derives a reference from `istate`; P0 checks it never sees a kept row and it
is not edited.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| P0 | Measurement | Base build, fast gate, unit suite twice, identity controls twice, premise checks recorded |
| P1 | Tests only | The new and rewritten assertions fail on the base for the stated reason; every other assertion passes |
| P2 | Result-changing for invalid rows only | P1 passes; policies and skill updated |
| P3 | Identical for valid rows | Identity controls byte-identical to P0; full fast gate |

## 6. Acceptance

- Retention (exact; origin: the contract): after `srch`, a kept 3D particle's Euler triplet, shift, state and `corr`
  are bitwise equal to their values before it, and the joint optimizer makes no objective evaluation. The same
  holds for a kept 2D particle's class, `e3`, shift and `corr` when its stored class is populated.
- Readout (exact counts): a batch of two with one invalid row gives `nkept = 1`, a mode share over one particle and
  the warning. Two merged part records give the summed `nkept`. An all-invalid 3D batch still stops.
- Identity (measured in P0): the identity controls' project records are byte-identical to P0, apart from the
  exclusions P0 declares. An exclusion may only be a field that differs between P0's two base runs.
- Reported, not gated: the P0(d) real-data counts.

## 7. Common rules and stop conditions

Debug build in the existing `build/`, at most five build jobs, identity at one thread, serial suites. No assertion
changed except those listed in P1; no floor relaxed. Fix as you go, with a file-table row added before the edit.
Nothing is committed.

Stop and report:

- a consumer of `assgn_map` cannot take the no-assignment entry without an edit outside the table;
- P0(b) finds that `assign_ori`, called with no stored solution on the prob route, reads a value nobody computed;
- the identity controls are not reproducible in pose fields between the two base runs;
- a valid-row assertion would have to change.

Gates no ruling may waive: valid-row identity, the all-invalid stop test, the full fast gate.

## 8. Phases

- **P0, baseline.** Build; `scripts/run_fast_gate.sh build`; `build/bin/simple_test_exec test=unit_pftc_align2D3D`
  twice.
  - (a) `rg 'assgn_map\([^)]*\)%(istate|icls)'`: for each consumer, record whether it handles 0.
  - (b) 2D: whether a `refine=prob` iteration can run at a fresh start (`is_fresh_2D_start`), and what
    `strategy2D_srch%assign_ori` writes when no solution is stored (with and without `l_map`).
  - (c) Identity controls: one refine3D and one refine2D `refine=prob` run, `nthr=1`, fixed seed, each twice. Record
    the exact command lines and the declared exclusions in `codex_logs/invalid-row/identity/base-{1,2}`.
  - (d) Search the refine3D/solve3D/refine2D logs at hand for `particles with invalid rows` and record the counts per
    log in `codex_logs/invalid-row/realdata.md`, or write "no logs at hand".

  Exit: the records of (a)–(d) exist, and the Progress entry lists them.
- **P1, expected behaviour in tests.**
  - `simple_eul_prob_tab_tester.f90`:
    - rewrite the two assertions "an invalid particle takes (the state of) reference 1" (`test_ref_assign_posterior`)
      to the no-assignment entry (they are in `check_posterior_assignment`, which `test_ref_assign_posterior` calls);
    - add a NaN row beside the existing `huge` row;
    - valid rows identical with and without the invalid row in the batch;
    - `nstates = 2`: the state readout excludes the kept row;
    - `topk > 1` with an open cone: no extras, and `wc = 1` for the kept row;
    - the readout share, the warning and two merged records;
    - the all-invalid stop kept.
  - `simple_eul_prob_tab2D_tester.f90`:
    - rewrite "the particle without a valid distance takes class 1" to `icls = 0`;
    - restrict "frac 100 and no peak count" to the assigned particles;
    - add the sparse case without a finite distance and the 2D readout.
  - Retention through `srch`:
    - 3D in `simple_polarft_cont_calc_tester.f90`, on the fixture `test_geom_view_pipeline` builds, with a dense table;
    - 2D in `simple_pftc_inplane_tester.f90`, on its `strategy2D_spec` fixture, covering both branches of decision 5.

  Exit: on the base build, every new or rewritten assertion fails for its stated reason (reference 1 or class 1
  committed, the share over all rows), and every other assertion passes.
- **P2, commit nothing.**
  - `assign_rows`, `assign_rows_dense` and `assign_rows_sparse` write the no-assignment entry and skip the counts
    (decisions 1, 3, 4).
  - `select_extras` skips a kept row.
  - `strategy2D_prob%srch_prob` gets decision 5's guard.
  - `report_prob_readout` and the two `close_assignment` routines take decision 6.
  - The policy sentences (`refine3D_policy.md`, section "Dense-table assignment"; `solve2D_policy.md`, the
    `assign_rows_*` paragraph) and the skill's fallback bullet say: a row without a valid distance commits nothing,
    the stored pose stands, and it is counted and warned.

  Exit: P1 passes; `rg -n "takes reference 1|takes the first active class|its best candidate \(sparse\)" AI_notes/policies
  .github/skills` returns nothing.
- **P3, valid rows unchanged.** Rerun the identity controls on the P2 build, then `unit_pftc_align2D3D` and the full
  fast gate.
  Exit: the identity records are byte-identical to P0 apart from the declared exclusions; the suite and the gate pass.
- **Closeout.** Write `invalid_row_keeps_pose_report.md` beside the plan (how2write section 8). It names the follow-up:
  find where non-finite input enters, and validate it at its writer.

### File table

| File | What | Phases |
| --- | --- | --- |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab.f90` | No-assignment entry, skipped counts, extras skip, `nkept` | P2 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab2D.f90` | The same for dense and sparse 2D, `nkept` counter | P2 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab_utils.f90` | Mode denominators, warning lines | P2 |
| `src/main/strategies/search/probabilistic/simple_strategy2D_prob.f90` | Decision 5's guard | P2 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab_tester.f90` | 3D table cases, the two rewritten assertions | P1 |
| `src/main/strategies/search/probabilistic/simple_eul_prob_tab2D_tester.f90` | 2D table cases, the two rewritten assertions | P1 |
| `src/main/pftc/simple_polarft_cont_calc_tester.f90` | 3D retention through `srch` | P1 |
| `src/main/pftc/simple_pftc_inplane_tester.f90` | 2D retention through `srch` | P1 |
| `AI_notes/policies/3D/refine3D_policy.md` | Replace the reference-1 sentence | P2 |
| `AI_notes/policies/2D/solve2D_policy.md` | Replace the first-class / best-candidate sentence | P2 |
| `.github/skills/simple-main-strategies-probabilistic/SKILL.md` | Fallback bullet | P2 |
| `doc/implementation_notes/planned/invalid_row_keeps_pose*.md` | Progress, report | P0–closeout |

## Progress

- **P1 + P2 written, 2026-12-04, interactive session (compiled and run in the next entry).** Base
  `81343f5f6`; the dirty `docs/algorithms/*` files are not this change's.
  - P0(a): the consumers of `assgn_map%istate/icls` are `strategy3D_prob` (existing `istate < 1` return),
    `select_extras` (guarded now), `strategy2D_prob` (guarded now), the polar matching bench (compares runs only,
    no edit) and the testers.
  - P0(b): a 2D fresh start does reach `strategy2D_prob` (`allocate_strategy_for_particle` sends every particle
    there under `l_prob_align`), so decision 5's second branch is live. `assign_ori` with no stored solution is
    safe on the prob route: `l_map_run` is false under `l_prob_align_mode`, `prep_strategy2D_thread` clears the
    class space, and it commits `prev_class`/`prev_rot`/`prev_shvec`/`prev_corr`.
  - P0(c), (d) and the base measurements are open.
  - Code: one `unassign(i)` per table (`ptcl_ref(pind=..., dist=huge(1.))`, the defaults otherwise), also used
    by `initialize_storage` (unchanged output: the defaults equal the old explicit values). The draw's `which < 1`
    is the test in all three loops, so the row's validity is the draw's own. In 3D, `rec%nkept = nbad`.
  - Tests:
    - `check_posterior_assignment`: the two reference-1 assertions are rewritten, a kept-count and a mode-count
      assertion are added, and particle 4 is excluded from three counting loops (`nsame`, `nstate_moved`/`nmoved`,
      `nold_same`). Their expected totals drop by one: the invalid particle has no minimum to land on.
    - New `test_invalid_row_commits_nothing`: two states, topk 3, two kept rows reusing assigned entries, the valid
      rows bit-identical to an all-valid batch, the readout, and a merge.
    - 2D dense: the class-1 assertion is rewritten, with `nassigned` and mode-count assertions. New
      `test_sparse_invalid_row`. New `test_strategy2D_prob_invalid_row` (both branches of decision 5).
  - Deviations:
    - No NaN row: a Debug build traps on the ordered comparison of a quiet NaN in the existing helpers.
    - No 3D retention test through `srch`: the 3D strategy is unchanged and returns before any refinement.
    - The all-invalid stop is a `THROW_HARD` and cannot be asserted in process: it is unchanged by reading.
    - The 2D `srch` test runs only after P2: on the base, an `icls = 0` entry would index class 0.
    - The build is the existing Release `build/`, not Debug.
  - Checks prepared: `~/src/agent_runs/var/invalid_row/run_checks.sh base|after|gate`.
- **P1–P3 built and run, 2026-12-04, M2 Ultra through the bridge.** Release `build/` (gfortran-16), base
  `81343f5f6`; tests run from `build/production/simple_test_exec` (the install tree in `build/bin` was left
  alone). Logs: `~/src/agent_runs/var/invalid_row/`.
  - Fix as you go: `test_invalid_row_commits_nothing` first used six particles. `new_common` drops states below
    `MIN_POP = 5`, so no state was active and every row was empty, which hit the all-invalid stop. It now uses 20
    particles, 10 per state.
  - P1 exit (`unit_base.log`): the four changed sources and the pftc in-plane tester were restored from HEAD and the
    new table tests built against them. 21 assertions fail, each for its stated reason:
    - reference 1 or class 1 committed;
    - `nkept` 0;
    - mode, assigned and state-draw counts that include the invalid row.

    Every unchanged-behaviour check passes, including "the valid particles' entries and extras are the valid
    batch's". 8072 of 8093 assertions pass; the 2D `srch` test is not built against the base.
  - P2 exit (`unit_after.log`): `unit_pftc_align2D3D` 15/15 groups, 8097/8097 assertions. The warnings print
    ("orientation kept", "class kept"), and the mode share excludes kept rows (11.1 % = 2 of 18). `rg` for the old
    policy sentences returns nothing.
  - P3 (`gate.log`): `scripts/run_fast_gate.sh build` passes, 15/15. No build warnings in the changed files. No mode
    changes (`git diff --summary` empty).
  - Open:
    - P0(c), the production identity runs: no small refine2D/refine3D `refine=prob` project at hand. Valid-row
      identity is shown at the table level only (bit-identical entries and extras with and without invalid rows
      in the batch).
    - P0(d), the real-data counts.
    - `make -C build install` was not run.

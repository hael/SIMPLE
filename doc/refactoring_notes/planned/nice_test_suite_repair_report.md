# NICE test suite repair: report

Report, 2026-12-01, on the plan `doc/refactoring_notes/planned/nice_test_suite_repair.md`, whose Progress
section holds the detail of every phase. The run carried out Phases 0 to 5 on the base `5d587f987` in the
sandbox (Python 3.10.12, with the pure-Python packages of the maintainer's `compile_gui.sh` venv: Django 5.2.5,
asgiref 3.13.0, sqlparse 0.6.1, mrcfile 1.5.4, dirsync 2.2.6, and a `pysqlite3` stand-in), then Phase 6, which
the maintainer added by ruling (decision 18) after a Mac run failed 21 tests. Nothing is committed: the change
is one working-tree diff over eleven tracked files plus this note and the plan. The plan stays in `planned/`
until the maintainer's dispatched `ci_build.yml` run (section 6 of the plan), which has not run yet.

## What was learned

- **All 15 failures were test-side, as diagnosed.** Phase 0 reproduced the frozen list exactly (272 tests, 13
  failures, 2 errors, the same ids in forward and reverse order), and Phases 1 and 2 turned them green without
  touching a production file, template, view or CSS. The causes were the four dispatch stubs without the
  `XXXSIMPLEPATHXXX` placeholder that `SIMPLEBatch.dispatch` has required since `e35454eb0`, an expected
  `niceserver='...'` that `shlex.quote` never produces, the rerun gate removed on purpose in `75895b99c`, a view
  test run without the messages middleware, the dropdown change of `66b10aef5`, and pins on template text.
- **The live batch heartbeat defect was real and is fixed.** With the six heartbeat tests moved to
  `BatchJob.update_stats` but production unchanged, the suite failed exactly the four cases the plan froze: a
  stopped job went back to `running`, a failed job became `finished`, a heartbeat without status wrote
  `unknown`, and a stop committed between the API loading the job and storing the heartbeat was overwritten.
  After the change all six pass, both called directly and posted through `api.index` (each answering 200).
- **The whole-row save also risked losing a terminate request** (from reading the code, not tested). The old
  `update_stats` saved every field of the copy the API loaded before the heartbeat arrived, `master_update`
  included, so a `terminate` request that `BatchJob.terminate()` wrote in between could be dropped. The new
  code saves only the fields it changes, from the row re-read under the lock, and answers `get_master_update`
  from that row.
- **Substring counts in rendered pages also count inline scripts.** `data-nice-message-footer` counted 4 and
  `data-batch-section` 3 because a script names each attribute; counting parsed elements gives 3 and 2, and a
  plant that adds the name only inside a script string leaves the parsed count passing.
- **A kept passing check can hide whether a new one works.** M8 (`font-bold` dropped) failed first at the kept
  class count; only with that count removed in a scratch copy did the run show that the new parsed label check
  catches it alone.
- **The suite had a second, macOS-only failure set that the Linux sandbox could not see.** On the Mac (Homebrew
  Python 3.12.16) the finished Phase 5 tree failed 21 tests. Every one compares a path built from a `tempfile`
  name (`/var/folders/...`) with one the code resolved on purpose (`/private/var/folders/...`); on macOS `/var` is
  a symlink, and GitHub's macOS runner has its `TMPDIR` there too, so the planned CI gate would have failed. With
  `TMPDIR` pointing at a symlinked directory the sandbox reproduces them exactly, and the base fails the frozen
  15 plus the same 21: they predate this run, and the plan's "the Mac gave the same failures" held only for a
  temporary directory that is not behind a symlink. The fix is in the tests (decision 18): the code's path
  resolution is its symlink containment, which other tests check.

## What changed, phase by phase

- **Phase 0 (measurement, no file):** first stopped at its precondition, because the checkout had been
  re-cloned and had no `build/`; resumed after the maintainer ran `compile_gui.sh`.
- **Phase 1 (4 test files):** `test_batch_job.py` gains `_dispatch_stub(**overrides)`, used by all seven stubs
  of `SimpleBatchDispatchTests`, the corrected `niceserver` expectation and the new
  `test_start_rejects_template_without_simple_path_placeholder`; `test_batch_views.py` renames and splits the
  rerun tests (decision 7); `test_index_jobbuilder_workspace_branches.py` patches `messages.add_message` and
  asserts one `INFO` call; `test_workspace.py` makes `test_workspace_init` assert id 0 and no model.
- **Phase 2 (1 test file):** `test_template_integrations.py` gains `_parsed_tags(html)` (standard library
  `html.parser`), two parsed counts, parsed dropdown checks with a second input carrying a saved value, parsed
  label checks, and loses eleven failing text and CSS pins and one helper variable (ruling 2).
- **Phase 3 (1 production file, 2 test files):** `batchjob.py` gains `REPORTABLE_STATUSES` and the heartbeat
  rule in `update_stats` (rewritten docstring), and loses `updateStats`; `test_batch_job.py` replaces the four
  `updateStats` tests by six `update_stats` tests on the payload `assemble_batch_heartbeat` writes;
  `test_api_views.py` gains `BatchHeartbeatEndpointTests`, a database-backed test of `api.index`.
- **Phase 4 (1 workflow, 1 policy):** `ci_build.yml` gains the step `Test NICE (Linux/MacOS)` after the GUI
  build of the `Build` job; `test_environment_policy.md` section 6.3 gains one sentence with the command.
- **Phase 5:** Progress entries and this report.
- **Phase 6 (5 test files, decision 18):** the 21 tests resolve their temporary roots with `os.path.realpath`
  where they are made: `self.root_dir` in the `setUp` of `BatchJobLifecycleTests` and of
  `BatchClassSelectionTests` (each class then uses it for every path), and the test's own root in two
  `test_workspace.py` tests, four `test_file_browser_views.py` tests and
  `test_class_selection_prefill_resolves_regular_source_files`, whose mock `get_safe_job_dir` now returns a
  resolved path as the real method does.

Diff against the base, lines added/removed: `batchjob.py` 50/68, `test_batch_job.py` 124/100,
`test_template_integrations.py` 94/38, `test_api_views.py` 52/0, `test_batch_views.py` 47/49,
`test_index_jobbuilder_workspace_branches.py` 9/4, `test_class_selection.py` 6/4, `test_file_browser_views.py`
4/0, `test_workspace.py` 4/1, `ci_build.yml` 4/0, `test_environment_policy.md` 3/1.

Test names changed by decisions 7 and 14:

| Before | After |
| --- | --- |
| `test_rerun_opens_job_builder_for_owned_terminal_batch_job` | `test_rerun_opens_job_builder_for_any_status` (subtests over five statuses) |
| `test_rerun_rejects_active_or_unsupported_batch_jobs` | `test_rerun_rejects_non_batch_packages` |
| `test_late_heartbeat_does_not_resurrect_stopped_job` (`updateStats`) | `test_late_heartbeat_does_not_resurrect_stopped_job` (`update_stats`) |
| `test_terminal_callback_uses_reported_finished_status` | `test_final_heartbeat_finishes_running_job` |
| `test_terminal_callback_preserves_reported_failure` | `test_reported_failure_fails_running_job` |
| `test_late_callback_does_not_replace_terminal_status` | `test_late_heartbeat_does_not_replace_terminal_status` |
| (new) | `test_heartbeat_without_status_leaves_running_job_running` |
| (new) | `test_stop_between_load_and_heartbeat_is_kept` |
| (new) | `BatchHeartbeatEndpointTests.test_batch_heartbeat_sets_running_and_returns_master_update` |
| (new) | `test_start_rejects_template_without_simple_path_placeholder` |

## Decisions taken under delegation

- `update_stats` returns `False` when the row is gone at the locked re-read, so `api.index` answers 400; at the
  base `save()` would have inserted the deleted row again. Decision 13 does not name this case; `stop` and
  `markComplete` treat a missing row the same way (Phase 3 entry).
- A reported status is written only if it is a `str` as well as a member of `REPORTABLE_STATUSES`, so an
  unhashable value in the payload cannot raise (Phase 3 entry).
- The docstring of `update_stats`, which described stream payloads, was rewritten for the batch rule (Phase 3).
- The failing `assertNotIn('option value=""', rendered)` went with the line-639 assertion: both pinned the
  dropdowns that `66b10aef5` changed, and decision 10's blank-first-option check replaces them (Phase 2).
- Decision 11's label checks also assert that a label lacks the other weight class and that its span carries
  `data-batch-argument-label`, the argument key and the label text, the fields the deleted exact markup pinned;
  nothing was relaxed (Phase 2).
- After decision 7 the single remaining case of `test_rerun_rejects_non_batch_packages` is written without its
  loop (Phase 1).
- Helper names beyond the plan's defaults: `_VOID_TAGS`, `_batch_heartbeat`, `_heartbeat_jobmodel`, and
  `self.root_dir` in Phase 6.
- In Phase 6 the "outside" paths of `BatchJobLifecycleTests`' rejection tests also use the resolved root, so the
  class has one root throughout; they passed either way (Phase 6 entry).

## Deviations from the plan

- Phase 0 stopped once at its precondition (no `build/nice/venv` after a re-clone) and was resumed from its
  first step once the maintainer had built the GUI; the base was unchanged.
- The M2 plant's three lines also guard `SIMPLEStream`, so it was anchored on the batch copy; the M8 plant was
  additionally run with the kept class count removed (above). Neither changes a gate.
- `test_helpers.py` was not needed. No file outside the plan's table changed; `test_class_selection.py` and
  `test_file_browser_views.py` joined the table by decision 18 before their edits.
- The maintainer's Mac run of the Phase 5 tree failed 21 tests (above). The run stopped on it, as section 7
  requires for a file outside the table, and Phase 6 was added by ruling. Section 6's frozen claim about the Mac
  is annotated, not changed; section 7's recipe now runs every suite a second time with a symlinked `TMPDIR`.

## Evidence against the baseline

| Point | Tests | Failures | Errors | Wall time |
| --- | --- | --- | --- | --- |
| Base `5d587f987` (and `--reverse`) | 272 | 13 | 2 | 0.38 s (0.37 s) |
| After Phase 1 | 273 | 8 (the template ids) | 0 | 0.47 s |
| After Phase 2 | 273 | 0 | 0 | 0.41 s |
| Phase 3 tests on unchanged `batchjob.py` | 276 | 4 (the frozen heartbeat cases) | 0 | 0.40 s |
| Phase 5 tree | 276 | 0 | 0 | 0.42 to 0.44 s |
| Base, symlinked `TMPDIR` | 272 | 34 (the 13 + the 21) | 2 | 0.38 s |
| Phase 5 tree, symlinked `TMPDIR` (sandbox) | 276 | 21 | 0 | 0.40 s |
| Phase 5 tree, maintainer's Mac | 276 | 21 (the same ids) | 0 | 1.93 s |
| Final tree, default and symlinked `TMPDIR` | 276 | 0 | 0 | 0.40 to 0.43 s |
| Final tree, maintainer's Mac | 276 | 0 | 0 | 0.61 s |

Order checks on the final tree: `--reverse`, `--shuffle` with seeds 1 to 5 and `--parallel 4` (four database
clones) all `OK`, under the default and the symlinked `TMPDIR` (16 runs); the same held after Phases 2 and 3
under the default `TMPDIR`. Wall times are reported, not gated.

Mutation plants, each in a scratch copy and discarded (rerun on the final tree, same results):

| Plant | Result |
| --- | --- |
| M1: `subprocess.run` accepts the LSF submission | `test_start_fails_when_lsf_rejects_submission` fails |
| M2: placeholder check removed from batch `dispatch` | only the placeholder test fails, of 8 dispatch tests |
| M3: default re-selected in the simple-batch select | dropdown test fails (`['two']` selected, `[]` expected) |
| M4: fourth `data-nice-message-footer` element / name only in a script | fails `4 != 3` / passes |
| M5: terminal guard removed | exactly the stopped, terminal and stop-between-load tests fail |
| M6: terminal guard read from `self.jobmodel` | only the stop-between-load test fails |
| M7: `Workspace` starts from id 1 | only `test_workspace_init` fails, of 9 |
| M8: `font-bold` dropped from the required label | label test fails; alone at the parsed check once the class count is removed |

Other checks: `rg -n updateStats nice src` finds nothing; `api.index` is the only caller of
`BatchJob.update_stats`; `yaml.safe_load` parses `ci_build.yml` and the new step follows the GUI build;
`scripts/simple_check.py guide_imports` and `scripts/simple_check.py test_registry` exit 0; no `__pycache__` was written into
the checkout.

## Left open for the maintainer

Reserved and closing the plan: after the push, a `workflow_dispatch` run of `ci_build.yml` on the day of the
push. Pass: both `Build` jobs green and the `Test NICE` log shows `Ran 276 tests` and `OK`. Not yet run. It is
the first run of the step's exact command, the first with the real `pysqlite3` on Linux and the first with a
macOS venv in CI; the sandbox used a stand-in for both. If it fails for a reason that is not a test failure (a
missing package, a path), the plan stays open and the log goes into Progress.

The Mac run of the final tree, the only real macOS check before CI, passed: `Ran 276 tests in 0.612s`, `OK`
(Homebrew Python 3.12.16, default `TMPDIR` under `/var/folders`).

Reported, not gated: the wall times above.

Follow-ups this plan left out (its section 4):

- A ruling, if wanted, that names decision 13 and lets a late `finished` replace a `failed` that `get_status`
  set after 60 s of silence; under the rule as built the job stays failed, as under the legacy callback.
- The passing checks that copy template text or CSS (29 of 51 tests in `test_template_integrations.py`, and
  `test_file_browser_views.py`).
- Names only tests use, candidates only: `RERUNNABLE_STATUSES`, `get_pick_micrograph_previews`,
  `get_artifact_summary`, `ensureTrashfolder`, `_collect_batch_snapshot_sources`.
- `Job.get_master_update`, which saves the whole row when a snapshot key is present (stream jobs).
- Test coverage of the stream and single-batch dropdowns.

## Commit message

```text
NICE: repair the nice_lite suite, guard batch heartbeats, run it in CI

manage.py test nice_lite had failed since 9e8690179 (272 tests, 13
failures, 2 errors at 5d587f987). All 15 were test-side: dispatch stubs
without XXXSIMPLEPATHXXX, a quoting expectation shlex never produces, the
rerun gate removed in 75895b99c, a missing messages patch, the dropdown
change of 66b10aef5 and pins on template text. Fix them in the tests;
count rendered elements parsed with html.parser instead of substrings,
which also counted inline scripts; delete failing template-text pins.

BatchJob.update_stats, the live batch heartbeat path, let a late heartbeat
turn a stopped or failed job back into running or finished, wrote
"unknown" for a heartbeat without status, and saved the whole row from a
copy loaded before a concurrent stop. It now re-reads the row under a
lock, keeps a terminal status, writes only running/finished/failed
(REPORTABLE_STATUSES) and saves only the changed fields. The four tests of
the dead BatchJob.updateStats move to update_stats on the payload
assemble_batch_heartbeat sends; updateStats is deleted. A new test posts a
batch heartbeat through api.index.

ci_build.yml runs the suite after compile_gui.sh; test policy 6.3 says so.

21 tests failed wherever the temporary directory sits behind a symlink,
as on macOS (/var -> /private/var) and its GitHub runner: they compared
tempfile paths with the resolved paths the code returns on purpose. Their
temporary roots are now resolved where they are made.

276 tests, OK, also reversed, shuffled and in parallel, with the default
and with a symlinked TMPDIR, and on macOS.
```

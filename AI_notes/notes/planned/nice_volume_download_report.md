# NICE volume download: automated verification report

Date: 2026-12-01. Status: automated gates met; browser checks not yet checked.
Plan: `nice_volume_download.md`, retained in `planned/`.
HEAD: `4a030ddcd6aa1668ca0e591fbf8fe63bc6c39822`. Pinned base: `0de946a07a2f31bca092d2da085f9b4f03ae9f91`.
All evidence is under `/Users/maityd2/SIMPLE/codex_logs/nice_volume_download/`.

## 1. What was learned

The change adds **27 passing tests**, taking the NICE suite from **243 to 270**.
Both suites complete with the same **13 failures and 2 errors** (15 outcome entries
across 13 test methods). There are **no new failures and no fixed failures**.
The pre-existing failures were left alone. Evidence: `base.log`, `after.log`,
`suite_comparison.txt`, and `suite_comparison.json` in the log folder.

The new tests distinguish original float32 MRCs from Mol*'s gzip/mode-0 display
copy; original bytes, values outside the viewer mask, stored ZIP members,
changed-file aborts, lifecycle closure, guards, owner methods, and template
contracts pass. All 27 `... ok` records are in `new_tests.txt`.

The real ZIP generator also passes `unzip -t` on three multi-chunk byte fixtures
from two folders, including duplicate basenames, plus an empty file. Stored-member
sizes and all extracted SHA-256 values match their sources. Evidence:
`archive_verification.txt` and `archive_hashes.json`. This fixture check does not
replace the browser downloads from a real job.

Structure checks, `ast.parse` on eight Python files, `node --check`, and all **42**
compiled CSS classes pass (`structure_checks.txt`, `python_structure_syntax.txt`,
`css_check.txt`). No implementation or test fix was needed on the Mac.

## 2. What changed, phase by phase

- **Phase 0:** measured the untouched HEAD export after verifying that its `nice/`
  tree equals the pinned base. Machine: macOS 26.7.3 (25G342), arm64;
  Python 3.12.16, Django 5.2.5, mrcfile 1.5.4, NumPy 2.2.6 (`versions.txt`).
- **Phase 1, server:** **7 implementation/test files**: the project owner methods,
  thin API views, routes, original-file/ZIP module, and their direct tests.
  Five tracked files contribute **292 insertions and 27 deletions**; the two
  new files contribute **406 lines** (174 module, 232 tests).
- **Phase 2, UI:** **4 files**, **253 insertions and 1 deletion**: shared viewer
  controls and per-option URLs, batch stage label, JavaScript behavior, and
  three template/JS tests.
- **Phase 3, this verification run:** **2 documentation files**: appended dated
  Progress evidence to the plan and wrote this report. No implementation or test
  file changed during verification. Logs and scratch remain in the authorized
  ignored log folder. No commit, build, install, CSS regeneration, or deployment
  operation was performed.

Full feature scope: **11 implementation/test files**, comprising nine tracked
modified files plus two new Python files; **951 insertions and 28 deletions**
when the two new files are counted. The plan and report add two documentation
files. The maintainer's `cryosparc_particle_import.md` is outside this scope.

`git diff --stat` (tracked feature files; the new files are counted above):

```text
 nice/nice_lite/api.py                              |  92 ++++++++++----
 nice/nice_lite/data_structures/project.py          |  35 ++++++
 .../static/nice_lite/molstar_volume_viewer.js      | 117 +++++++++++++++++
 .../templates/includes/_cls3D_viewer.html          |   2 +-
 .../templates/includes/_cls3D_volume_viewer.html   |  52 ++++++++
 nice/nice_lite/test/test_api_views.py              | 138 +++++++++++++++++++++
 nice/nice_lite/test/test_project.py                |  52 +++++++-
 nice/nice_lite/test/test_template_integrations.py  |  83 +++++++++++++
 nice/nice_lite/urls.py                             |   2 +
 9 files changed, 545 insertions(+), 28 deletions(-)
```

Evidence: `diff_stat.txt`, `new_files_line_counts.txt`, `status_before.txt`,
`status_after.txt`, and `preservation_check.txt`.

## 3. Decisions taken under delegation

- Existing plan defaults remain as recorded in decisions 5-17 and the original
  Progress entries: route/module/method names, 256-file cap, 1 MiB chunks, naming,
  split-button behavior, framing, error text and its duration. This run changed
  none of them.
- Used a clean `git archive HEAD nice` export, after proving `nice/` equals
  `0de946a07`, so baseline and changed source differ only by this feature and no
  worktree/index operation is needed. Recorded in the Mac Phase 0 entry.
- Set `TMPDIR` under the log folder and `PYTHONDONTWRITEBYTECODE=1` so tests do
  not put temporary files or bytecode in the build/source trees. Django used an
  in-memory test database. Recorded in the Mac Phase 0 entry.
- Compared actual unittest failure headers rather than application log messages
  that happen to start with `ERROR:`. Preserved the frozen base file and raw
  comparisons; no tests changed. Recorded in the Mac Phase 0 and Phase 1 entries.
- Repeated the ZIP integrity/identity exit using the real Django module on the Mac,
  in addition to the sandbox result already recorded in Progress. Recorded in
  the Mac Phase 1 entry.

## 4. Deviations from the plan

The following deviations are copied from the original Progress record:

- **Constant name:** the chunk constant is `VOLUME_DOWNLOAD_CHUNK_BYTES`, not
  `VOLUME_ZIP_CHUNK_BYTES`, because both downloads use it.
- **Extra imports in `volume_download.py`,** beyond decision 9:
  - `helpers.print_error`, which decision 12's log line needs;
  - `django.utils.cache.patch_cache_control`, as `compress_volume.py` uses;
  - `contextlib.closing`, so the ZIP closes its file reader explicitly instead of
    leaving it to garbage collection.
- **Extra private helpers:**
  - `_file_snapshot` reads the version on both sides of the size, so
    `Content-Length` and the version describe the same file;
  - `VolumeChangedError`;
  - `_is_downloadable_volume` in `api.py`.
- **Import alignment:** in `api.py` the long `clickjacking` import line breaks the
  column alignment, to keep the import block's diff to added lines.
- **Observation, out of scope:** the multistate-3D zoom page reloads after 10 s
  without a state or kind selection, which closes an open download menu. A download
  that has started continues.

Additional deviations in this verification run:

- The prompt's broad failure grep includes application diagnostics and random
  temporary paths. `base_failures.txt` remains frozen and unchanged, verified
  against `base_failures_frozen.sha256`. Raw `comm` results remain in
  `new_failures_raw.txt` / `fixed_failures_raw.txt`. Exact unittest headers are
  in `base_test_failures.txt` / `after_test_failures.txt`, and their comparisons
  are the empty `new_failures.txt` / `fixed_failures.txt`. The reproducible
  extractor is `compare_suites.py`. This corrects evidence classification only.
- Temporary-file routing and bytecode suppression were added to the supplied
  runner to honor the requested scratch/build restrictions.
- The prompt's clean-export procedure supersedes the original Progress's pending
  worktree instruction. Earlier Progress entries remain intact.
- No implementation/test correction was needed, and no file outside the table was
  edited, apart from the explicitly authorized logs and scratch. No expected
  automated feature result failed to occur.

## 5. Evidence against the baseline

| Gate | Base | After / result | Evidence in log folder |
| --- | --- | --- | --- |
| NICE suite | 243 tests, exit 1, 13 failures + 2 errors | 270 tests, exit 1, same 13 failures + 2 errors | `base.log`, `after.log`, `*_status.txt`, `*_count.txt` |
| New/fixed failures | Frozen baseline | None / none | `base_test_failures.txt`, `after_test_failures.txt`, `new_failures.txt`, `fixed_failures.txt` |
| Added tests | Absent | 27/27 `ok`: module 11, API 9, owner 4, UI 3 | `new_tests.txt`, `suite_comparison.json` |
| Original-file / viewer-copy distinction | New contract | Pass: byte equality, float32 mode 2, mask-exterior values; gzip mode-0 control differs | `after.log`, `test_volume_download` entries |
| Changed file / lifecycle | New contract | Pass: truncated single response, ZIP lacks central directory, early close releases files | `after.log`, `test_volume_download` entries |
| Guards / owner / routes | Existing results plus new cases | Pass; no existing image/file-browser result changes | `after.log`, comparison files |
| Structure / imports / thin views / migrations | Plan rules | Pass; views 15 and 22 total lines, no new migration | `structure_checks.txt`, `python_structure_syntax.txt` |
| Python syntax | Plan rule | All 8 Python files parse | `python_structure_syntax.txt` |
| JS syntax and source restrictions | Plan rules | Pass | `structure_checks.txt` |
| Compiled CSS | 42 classes expected | 42 present, none missing | `css_check.txt` |
| ZIP integrity / names / sizes / bytes | Sandbox result recorded in plan | Repeated successfully with real module on Mac; 4/4 SHA-256 matches and `unzip -t` exit 0 | `archive_verification.txt`, `archive_hashes.json` |

All 15 failing/error entries are identical between `base_test_failures.txt` and
`after_test_failures.txt`; their full ids and package subcases are also recorded
in the Mac Phase 0 Progress entry. The two errors are the batch-rerun fixture's
missing `id` and the workspace-create request's missing message storage; they
occur on both sides and were not changed. Suite times (1.861 s base, 0.969 s
after) are one run each, with no spread measured and no performance claim.

The final changed-suite run is `after`; there was no corrective rerun.
`base_tree` is deleted at close, and `status_after.txt` records the remaining
worktree. No automated stop condition was encountered.

## 6. Left open for the maintainer

**Reported, not yet checked in a browser.** On the batch, stream multistate,
and generate-pickrefs viewers, each section 6 browser check remains open:

- **(a) not yet checked:** the button follows state, kind, and stage.
- **(b) not yet checked:** a browser-downloaded ZIP opens in Archive Utility and
  passes `unzip -t`, including stored members with data descriptors.
- **(c) not yet checked:** rename a listed volume; "all volumes" shows the error
  and leaves the page visible.
- **(d) not yet checked:** Mol* behavior is unchanged.
- **(e) not yet checked:** `shasum -a 256` of the browser-downloaded file and its
  ZIP member equals the original file in the job folder.

The Mac fixture's ZIP/hash checks are automated evidence, not a claim that these
browser checks passed. Leave the plan in `planned/` until the maintainer finishes
those checks and moves it.

**Data/deployment-dependent checks.** Large real-job downloads still need a worker
configuration decision: gunicorn sync workers can time out after 30 s in the
example unit. The plan's rough estimates include four 512-cubed float32 volumes
at about 172 s on 100 Mbit/s. Consider `gthread` or a higher timeout in separate
deployment work; no deployment file was changed here.

**Follow-up runs.** Move the guard copy in
`nice/nice_lite/views/file_browser_views.py` (containment at lines 102 and 128)
and other inline containment checks to their owners, with their own baseline
and tests. Current view sites include `job_builder_views.py` (390, 442, 493,
668), `batch_views.py` (385), and `workspace_views.py` (210); domain checks also
exist in `data_structures/batchjob.py` and `class_selection.py`.
`containment_followup_sites.txt` records the scan. None was refactored here.

The multistate page's 10 s idle reload still closes an open download menu;
Progress records that a download already started continues. Browser behavior
remains to be checked by the maintainer. Existing baseline suite failures also
remain outside this change's authorized scope.

## 7. Commit message

```text
Add original MRC and ZIP downloads to NICE volume viewers

Let users save the displayed job volume or all volumes listed by the
viewer without downloading Mol*'s reduced display copy. Stream original
bytes, abort changing files, and keep project access checks on Project.

Add viewer controls and tests for original-file identity, guarded paths,
stream lifecycle, archive naming, and template integration. Verify all
27 added tests pass with no failures beyond the measured NICE baseline.
```

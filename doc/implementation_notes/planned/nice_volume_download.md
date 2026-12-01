# NICE volume viewer: download the displayed volume or all volumes as a ZIP

Status, 2026-12-01: planned. Base: `0de946a07`. Supersedes: none. Depends on: the
`nice_lite:volume` route and `_cls3D_volume_viewer.html` at the base (validated: yes).
Consolidated the same day, before any phase ran.

## 1. Why

A user who wants a map from the NICE Mol* viewer (for ChimeraX, model building, a
figure) has to find it in the job folder. Users who reach NICE through the proxy often
cannot do that. The bytes the viewer loads are no substitute: `compressed_volume_response`
sends an 8-bit, solvent-masked gzip copy that is only fit for display. The maintainer
asked (2026-12-01) for a download button that saves the displayed volume, with a
dropdown that offers all volumes as one ZIP.

## 2. Contract

- Until the new controls are used, every page behaves as at the base. Mol* loading,
  the iso surface, state/kind/stage selection and the stream pages' idle reload are
  unchanged.
- `api.volume`, `api.image`, `view_batch_volume_data` and `compress_volume.py` keep
  their behaviour. `_resolve_safe_image_path` keeps its name and its return values.
- A download is the `.mrc` file the SIMPLE job wrote, byte for byte, and never the
  viewer copy. The new routes reach no file that `api.volume` cannot reach.
- Fortran, `src/`, the UI JSON, SIMPLE parameters, the NICE models and the deployment
  files are not changed.

What the base showed (`rg` over `nice/nice_lite`, plus the Fortran that records the
viewer's paths):

- **Every viewer path is a SIMPLE output.**
  - Batch stages come from `gui_project_builder%add_vols3D`: for the final stage, the
    `vol` records and their `_lp`, `_pproc` and `_pproc_mirr` siblings; for earlier
    stages, `recvol_stateNN_stageMM_lp.mrc`.
  - The stream multistate page gets its paths from
    `stream_stage_solve3D%send_state_volume`.
  - The generate-pickrefs page gets `reproj_vol` from `stream_stage_initial_analysis`.

  The compressed copy is built in memory on every request and never exists as a file.
- **The volume list has three makers:** `stream_views._state_volume_outputs`,
  `_single_volume_outputs` and `BatchJob.get_stage_volume_outputs`.
- **Nothing to extend:** no code builds a ZIP, a streamed response or an attachment.
- **The project guard is written out twice**, in `api._resolve_safe_image_path` and in
  `file_browser_views`. `Project`, which owns the project root, has no such method.
- **Local facts:** `nice_lite` has no type hints, and `api.py` logs through
  `print_error`. There is no `GZipMiddleware`, and `XFrameOptionsMiddleware` is
  enabled (`DENY`).

## 3. Decisions

All decisions are dated 2026-12-01. M marks a maintainer ruling, D a default.

1. (M) "All volumes" means every option the viewer lists: every state × kind on a stream
   page, and every state × kind of the selected stage on a batch job. Nothing new is
   enumerated on the server.
2. (M) No deployment change; the risk is recorded in section 4.
3. (M) A download is the original file the SIMPLE job wrote, byte for byte, never the
   viewer copy. Each layer holds this:
   - **Template:** `data-volume-download` is built from the same `volume.path` as the
     Mol* `value`, through `nice_lite:volume_download`, with no `?v=`.
   - **JS:** reads only `dataset.volumeDownload` and `dataset.volumeName`. It never
     reads `option.value` and never builds a `Blob` from Mol* data.
   - **Server:** copies bytes from `open(path, "rb")` and never calls
     `compressed_volume_response`, `to_int8`, `spherical_mask`, `mrcfile` or `numpy`.
     No response sets `Content-Encoding`, and ZIP members are `ZIP_STORED`.
4. (M) The Python follows SIMPLE's structural rules (`CLAUDE.md`, sections 1, 2 and 7
   of the layering policy, and the owner rule), applied to Django as
   `urls -> api/views -> data_structures -> models`. Imports point down, views only
   sequence, owners decide, and nothing is copied. Decisions 7-11 apply the rule.
5. (D) Routes follow the `volume <path:src>` pattern:
   - `GET volumedownload <path:src>` → `api.volume_download`;
   - `POST volumezip` → `api.volume_zip`, with `src` repeated and an optional `label`.

   The ZIP route is a POST because a GET carrying up to 256 absolute paths can pass
   gunicorn's 4094-byte `limit_request_line`.
6. (D) ZIP requests: 400 for zero `src` or more than 256 (the cap is guessed); 404
   when any `src` fails the guard or is not a regular file, so there are no partial
   archives. Repeated paths are collapsed, keeping their order.
7. (D) `Project` owns the guard. It gets two methods:
   - `is_accessible_to(username)`: true when one of the user's workspaces is in the
     project;
   - `contained_path(path)`: exactly today's strip, join, `realpath` and `commonpath`
     steps. It returns `None` outside the root, for `""`, or when the project has no
     root.

   In `api.py`, `_selected_project(request)` chains `get_project_id`, `Project`, and
   the root and access checks. `_resolve_safe_image_path` becomes `_selected_project`
   followed by `contained_path`, and the `ProjectModel` import, now unused, is
   removed. The ZIP view loads the project once. `file_browser_views` keeps its copy
   (section 4), so the inline copies drop from two to one.
8. (D) Thin views. Each view:
   - reads the request and checks the `src` count;
   - checks each path (`contained_path`, `_is_allowed_volume_path`, `isfile`);
   - calls the builder;
   - maps failures to 404 or 400 with `print_error`.

   No file I/O or naming happens in a view. Each stays under 30 lines (guessed), and
   each docstring gives its I/O contract in one line.
9. (D) The builders go in a new module, `volume_download.py`, the same way `api.volume`
   uses `compress_volume.py`.
   - **Public:** `volume_download_response(path)` and
     `volume_zip_response(paths, label)`.
   - **Testable helpers:** `zip_member_names`, `zip_archive_name`, `iter_volume_zip`,
     `_iter_file_chunks` and `_ZipChunkSink`.
   - **Imports:** the standard library, `django.http`, `django.utils.http`, and
     `volume_cache_version` from `compress_volume`. Nothing from `api`, `views`,
     `data_structures` or `models`.
   - **Constants:** `VOLUME_ZIP_MAX_FILES = 256` and
     `VOLUME_ZIP_CHUNK_BYTES = 1 << 20`, both module-level. `api.py` imports the first
     by name.
10. (D) Reuse rather than copy: `_is_allowed_volume_path`, `get_project_id`,
    `print_error`, `content_disposition_header`, the standard library's `zipfile` and
    `volume_cache_version`. No new package, no new copy of the volume list and no new
    copy of `_VOLUME_KINDS`.
11. (D) Follow the neighbouring conventions:
    - a module docstring and one-line function docstrings, `_` for private helpers;
    - explicit, grouped imports as in `api.py`, and no type hints;
    - nothing newer than Python 3.10, Django 5.2's floor (the venv runs 3.12);
    - owner routines tested directly: `Project` in `test_project.py`, the module
      functions in `test_volume_download.py`;
    - views tested through `RequestFactory` and `patch.object`.
12. (D) Reading. Both downloads read through `_iter_file_chunks(path)`.
    - **Version check.** It records `volume_cache_version` when it opens the file,
      reads at most the size recorded then, and reads one chunk ahead. If the version
      has changed by the last chunk, it raises without yielding that chunk, and
      `print_error` names the file.
    - **Why.** A stream job can rewrite a volume during a download, and this stops a
      torn file from being saved.
    - **Lifecycle.** Files are opened in `with`, so they close on completion and on a
      client disconnect (`GeneratorExit`).
    - **Prototype.** Tried in the sandbox: a forced version change raised before the
      last chunk.
13. (D) Responses.
    - **Single file:** a `StreamingHttpResponse` with `application/octet-stream` and
      `Content-Length` set to the size at open, so a cut-short body fails in the
      browser. The read cap stops gunicorn from trimming a changed file into one that
      looks complete. This gives up `sendfile`.
    - **ZIP:** `zipfile` with `ZIP_STORED`, `allowZip64`, and `force_zip64` on each
      member, streamed in 1 MiB pieces through an unseekable sink. There is no copy on
      disk and no `Content-Length`; an aborted archive lacks its central directory.
      Prototyped: three 3 MB members passed `unzip -t`.
    - **Both:** `content_disposition_header`, `nosniff`, and
      `Cache-Control: private, no-store`.
14. (D) Names.
    - **Single file:** its own basename.
    - **ZIP members:** each path relative to the members' common folder, which cannot
      collide.
    - **Archive:** `<common folder>[_<label>]_volumes.zip`, with each part reduced to
      `[A-Za-z0-9._-]`, and `volumes.zip` when nothing is left. The batch page passes
      `label=stage.key`.
15. (D) UI. A split button at the right end of the toolbar in
    `_cls3D_volume_viewer.html`.
    - The main `<a download>` follows the select's `change` event, which
      `applyVolumeSelection()` already dispatches.
    - A caret menu ("displayed volume (.mrc)", "all volumes (.zip)") appears only when
      the viewer lists more than one volume. (Menu entries amended the same day by a
      maintainer ruling: one entry per volume type, see the last Progress entry.)
    - Only classes already in the compiled `nice_lite.css` are used. This was checked,
      so `rounded-l`, `rounded-r` and `border-l` are avoided.
16. (D) The ZIP entry is a POST form rendered by the server (`csrf_token`, one hidden
    `src` per option, `label`).
    - **Hidden frame.** JS submits the form into a hidden iframe, so an error never
      replaces the page.
    - **Framing.** `api.volume_zip` carries `@xframe_options_sameorigin`.
    - **Error message.** A `load` event with a non-blank document shows "download
      failed, reload the page" for 6 s (guessed).
    - **No JS.** The form submits normally.
17. (D) `initializeVolumeDownload(root)` runs at script load for every
    `[data-volume-viewer]`, not behind the `IntersectionObserver` or `window.molstar`.
    Downloads therefore work while the panel is hidden or when the CDN cannot be
    reached.

Defaults taken without a question: the names of the routes, module, methods and
constants; the button and menu labels; the 256 cap, the 1 MiB chunk, the 30-line
budget, the error text and its 6 s; the archive naming; the menu closing on an outside
click or Escape, with `aria-haspopup` and `aria-expanded`.

## 4. Not in this plan

- `_3D_viewer.html` (no page includes it) and the `batch_volume_data` route.
- A whole-job ZIP across batch stages, resumable downloads, a `Content-Length` for the
  ZIP, compression.
- The Mol* proxy, viewer rendering, CSS regeneration.
- Moving the guard copy in `file_browser_views` and the other inline containment
  checks onto their owners. Their tests patch the inline code, so this is a follow-up
  run, and the report lists the sites.
- `helpers.py`, `compress_volume.py`, `stream_views.py`, `batch_views.py`, `batchjob.py`.
- Deployment. Risk: in the example unit, gunicorn's sync workers are killed after 30 s
  on one request. Four 256³ float32 maps (268 MB) take about 21 s at 100 Mbit/s; four
  512³ maps (2.1 GB) take about 17 s at 1 Gbit/s and 172 s at 100 Mbit/s. Large
  downloads need `--worker-class gthread` or a higher `--timeout`.

## 5. Change types and gates

| Phase | Kind | Gate |
| --- | --- | --- |
| 0 | measurement | NICE suite on the base, recorded |
| 1 | guard moved to `Project` (identical results); new server routes | section 6 tests; no new suite failure; structure checks; syntax check |
| 2 | new UI | template tests; no new suite failure; `node --check`; JS and CSS checks |
| 3 | record | report |

## 6. Acceptance

After each phase, the NICE suite fails exactly the tests that fail on the base (that
set is measured in Phase 0 and frozen there), and every new test passes. The new
tests:

- **Original file.** The source is a float32 MRC written with `mrcfile`; its values
  reach outside the viewer's mask, and its header `dmin`/`dmax` are narrower than the
  data.
  - The single download equals the file byte for byte, has no `Content-Encoding` and
    does not start with `\x1f\x8b`. It reads back as mode 2 with the source array,
    including the voxels the viewer copy sets to -128.
  - On the same file, `compressed_volume_response` gives a gzip, mode-0 body, which
    shows that the test can tell the two apart.
  - Every ZIP member is `ZIP_STORED` with the source's size and bytes, `testzip()`
    returns `None`, and names follow decision 14.
- **Changed file.** With `volume_cache_version` patched to change at end of file, the
  single download raises before its last chunk (fewer bytes than `Content-Length`),
  and the ZIP raises before its central directory.
- **Lifecycle.** Closing the iterator after the first chunk leaves no file open.
- **Guard.**
  - 404 on both routes for each of: a path outside the root, `..`, a symlink out of
    the root, a non-`.mrc` file, a missing file, no project selected, an inaccessible
    project.
  - One bad `src` among good ones gives 404, and zero or 257 `src` give 400.
  - A wrong method gives 405, and an anonymous request is redirected to `/login`.
- **Owner.**
  - `Project.contained_path` matches the base guard for an absolute path, a relative
    path, `""`, whitespace, `..`, a symlink out, and a project without a root.
  - `is_accessible_to` is true for the owner and false for another user.
  - The existing `image` and file-browser tests keep their base results.
- **Template.**
  - Every option's `data-volume-download` holds the same path as its Mol* `value`,
    with no `?v=`.
  - The form posts every path and the stage label.
  - The caret appears only with two or more volumes.

Structure checks (`rg`, tests excluded):

- `api.py` has no `commonpath`, no `ProjectModel`, and no `256` or `1 << 20`, and the
  new views stay under 30 lines.
- `zipfile` and `StreamingHttpResponse` appear only in `volume_download.py`, and
  `FileResponse` appears nowhere.
- `volume_download.py` imports only `volume_cache_version` from `compress_volume`,
  nothing from `api`, `views`, `data_structures` or `models`, and neither `mrcfile`
  nor `numpy`.
- `compressed_volume_response`, `to_int8` and `spherical_mask` are absent from
  `volume_download.py` and from the new views.
- `project.py` imports nothing from `django.http`, `api` or `views`.
- `initializeVolumeDownload` reads no `option.value`, and the JS has no `Blob` and no
  `createObjectURL`.
- There is no new migration.

Reserved for the maintainer, in a browser on the three pages:

- the button follows state, kind and stage;
- the ZIP opens in Archive Utility and passes `unzip -t` (stored members with data
  descriptors defeat some streaming readers);
- after a listed volume is renamed, "all volumes" shows the error and the page stays;
- Mol* is unchanged;
- `shasum -a 256` of a downloaded file, and of its ZIP member, equals the file in the
  job folder.

## 7. Rules and stops

- Fix as you go, adding the file-table row before the edit.
- In the sandbox, use `git --no-optional-locks`, and check syntax with `ast.parse`
  rather than `py_compile`.
- Stop when:
  - a file outside the table needs an edit;
  - a needed Tailwind class is missing;
  - the suite cannot run on the base;
  - a browser refuses the framed download despite `SAMEORIGIN`;
  - moving the guard changes an existing test result;
  - an import would point up, or a view needs logic that decision 8 excludes;
  - any path would serve bytes derived from the viewer copy, or a viewer path turns
    out not to be a SIMPLE output.
- No ruling waives the guard, owner, original-file or changed-file tests, the
  structure checks, or a suite with no new failures.

## 8. Phases

- **Phase 0, baseline.** Run on the Mac, because the sandbox has no Django and no
  package index:
  `cd nice && DJANGO_SETTINGS_MODULE=nice_project.settings_local ../build/nice/venv/bin/python3 manage.py test nice_lite`.

  Exit: the run count and the failing test ids are recorded in Progress.
- **Phase 1, server.**
  - The `Project` methods and their tests.
  - `volume_download.py` and its tests.
  - The guard and the two views in `api.py`, and the routes in `urls.py`.
  - View tests that patch `_selected_project` with a `Project` on a temporary folder.

  Exit: the section 6 server tests pass on the Mac; no new failure; the structure
  checks hold; `ast.parse` passes; a sandbox standard-library run of the generator
  over three files from two folders, two of them sharing a basename, passes
  `unzip -t` with matching `sha256`.
- **Phase 2, UI.**
  - The viewer template: per-option `data-volume-download`, split button, menu, form,
    header comment.
  - `_cls3D_viewer.html` passes `volume_download_label=stage.key`.
  - `initializeVolumeDownload` in `molstar_volume_viewer.js`.
  - The template tests.

  Exit: the template tests pass; no new failure; `node --check` is OK; the JS check
  holds; every class in the new markup is in the compiled CSS.
- **Phase 3, record.** Progress entries, and `nice_volume_download_report.md` in the
  order of `doc/how2s/how2write_agent_plans.md` section 8, with the maintainer's
  browser findings or "not yet checked".

  Exit: the report exists.

### File table

| File | What | Phases |
| --- | --- | --- |
| `nice/nice_lite/data_structures/project.py` | `is_accessible_to`, `contained_path` | 1 |
| `nice/nice_lite/api.py` | `_selected_project`; guard on `Project`; drop `ProjectModel`; two views | 1 |
| `nice/nice_lite/volume_download.py` (new) | responses, reader, ZIP stream, names, constants | 1 |
| `nice/nice_lite/urls.py` | two routes | 1 |
| `nice/nice_lite/test/test_project.py` | owner tests | 1 |
| `nice/nice_lite/test/test_api_views.py` | route and guard tests | 1 |
| `nice/nice_lite/test/test_volume_download.py` (new) | original-file, changed-file, lifecycle, naming tests | 1 |
| `nice/nice_lite/templates/includes/_cls3D_volume_viewer.html` | button, menu, form, per-option URL, comment | 2 |
| `nice/nice_lite/templates/includes/_cls3D_viewer.html` | stage label | 2 |
| `nice/nice_lite/static/nice_lite/molstar_volume_viewer.js` | `initializeVolumeDownload` | 2 |
| `nice/nice_lite/test/test_template_integrations.py` | markup tests | 2 |
| `doc/implementation_notes/planned/nice_volume_download.md` | Progress | 0-3 |
| `doc/implementation_notes/planned/nice_volume_download_report.md` (new) | report | 3 |

## Progress

**Phase 0, 2026-12-01: pending (maintainer).** The baseline suite has to run on the
Mac, so it has not run yet. The order is changed: the code is in the working tree, so
run the base suite from a clean checkout of the base (see "To finish" below) before
judging Phases 1 and 2. `node --check` on the base JS: OK.

**Phase 1, 2026-12-01 (sandbox, Linux; base `0de946a07`, uncommitted): code written,
Mac exit pending.**

- **Files:**
  - `data_structures/project.py`: `is_accessible_to`, `contained_path`.
  - `volume_download.py` (new).
  - `api.py`: `_selected_project`; `_resolve_safe_image_path` on top of it;
    `_is_downloadable_volume`; `volume_download`, `volume_zip`; the `ProjectModel`
    import dropped.
  - `urls.py`: two routes.
  - Tests: `test_project.py` (`ProjectAccessTest`), `test_volume_download.py` (new),
    `test_api_views.py` (`SelectedProjectTests`, `VolumeDownloadViewTests`).
- **Met in the sandbox:**
  - `ast.parse` passes on every touched Python file.
  - A standard-library harness ran the real `volume_download.py`, with Django's
    response classes stubbed:
    - Four files, one of them empty, downloaded identical, with `Content-Length`
      equal to the file size and no `Content-Encoding`.
    - The ZIP of three files from two folders, two of them sharing a basename, plus
      the empty one gave names
      `9_refine3D/recvol_state01.mrc, 10_refine3D/recvol_state01.mrc,
      9_refine3D/recvol_state01_lp.mrc, 9_refine3D/empty.mrc`. All members are
      `ZIP_STORED`, `testzip()` is clean, `unzip -t` reports "No errors", and every
      extracted `sha256` equals its source's.
    - A changed file stopped the single download after 2,097,152 of 2,800,900 bytes,
      and stopped the ZIP after 2,097,220 bytes, leaving the archive unreadable.
    - Closing early left all opened files closed.
    - A file that changed between the two snapshot looks was refused with
      `OSError`.
  - `Project.contained_path` returned the base `_resolve_safe_image_path` result on
    19 inputs. The oracle was the base body taken verbatim from `0de946a07`, and the
    inputs included `..`, symlinks out, in and through a folder, a sibling folder with
    the root as name prefix, `/` and `None`.
  - `is_accessible_to` held against stub models.
  - Every section 6 structure check holds. The view bodies are 16 and 21 lines.
- **Not met yet:** the Django suites on the Mac.

**Phase 2, 2026-12-01 (sandbox): code written, Mac exit pending.**

- **Files:** `_cls3D_volume_viewer.html`, `_cls3D_viewer.html`,
  `molstar_volume_viewer.js`, and `test_template_integrations.py` (three tests, one of
  which checks the JS never uses `option.value` or a `Blob`).
- **Met in the sandbox:** `node --check` OK; the JS structure check holds; all 42
  classes of the new markup are in the compiled `nice_lite.css`.
- **Not met yet:** the template tests and the suite on the Mac.

**Deviations so far** (no file outside the table changed):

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

**To finish (maintainer, on the Mac):**

1. Base: `git worktree add /tmp/simple_base 0de946a07 && cd /tmp/simple_base/nice &&
   DJANGO_SETTINGS_MODULE=nice_project.settings_local <repo>/build/nice/venv/bin/python3
   manage.py test nice_lite`. Record the failing ids, then
   `git worktree remove /tmp/simple_base`.
2. After: the same command in `<repo>/nice`. The failing ids must equal the base's.
3. The browser checks of section 6, then Phase 3 (the report).


**Phase 0, 2026-12-01 (Mac verification): baseline measured.**

- Machine: macOS 26.7.3 (25G342), arm64; Python 3.12.16, Django 5.2.5,
  mrcfile 1.5.4, NumPy 2.2.6. Evidence: `/Users/maityd2/SIMPLE/codex_logs/nice_volume_download/versions.txt`.
- HEAD: `4a030ddcd6aa1668ca0e591fbf8fe63bc6c39822`. Planned base: `0de946a07a2f31bca092d2da085f9b4f03ae9f91`.
  `git diff --quiet 0de946a07 HEAD -- nice/` succeeded: HEAD's `nice/` is
  identical to the planned base, so HEAD was the clean-export reference.
  Evidence: `/Users/maityd2/SIMPLE/codex_logs/nice_volume_download/head.txt`.
- Preflight: exactly the expected nine modified and four untracked files, and all
  required imports present. Evidence: `/Users/maityd2/SIMPLE/codex_logs/nice_volume_download/status_before.txt` and
  `file_hashes_before.json` in that folder. The maintainer's
  `cryosparc_particle_import.md` was read only to hash its bytes for preservation.
- Ran the requested suite from a `git archive HEAD nice` export at
  `/Users/maityd2/SIMPLE/codex_logs/nice_volume_download/base_tree/nice`, using the build venv and source-local settings.
  Django created and destroyed its in-memory test database; no rebuild or build
  database operation was performed. `TMPDIR` was set to the log folder's `tmp/`,
  and bytecode writes were disabled to keep scratch out of the build and source.
- Exit met: **243 tests**, **13 failures and 2 errors**, exit **1**; the suite ran
  to completion. Evidence: `/Users/maityd2/SIMPLE/codex_logs/nice_volume_download/base.log`, `base_count.txt`, and
  `base_status.txt`. The frozen `base_failures.txt` remains byte-for-byte unchanged;
  its SHA-256 is recorded in `base_failures_frozen.sha256`.
- Actual failing entries (the same entries occur after the change):

```text
ERROR: test_rerun_rejects_active_or_unsupported_batch_jobs (nice_lite.test.test_batch_views.BatchViewTests.test_rerun_rejects_active_or_unsupported_batch_jobs) (status='running', package='simple')
ERROR: test_workspace_create_post_creates_once_and_redirects_to_selection (nice_lite.test.test_index_jobbuilder_workspace_branches.IndexViewBranchTests.test_workspace_create_post_creates_once_and_redirects_to_selection)
FAIL: test_batch_inputs_render_current_ui_json_schema (nice_lite.test.test_template_integrations.TemplateIntegrationTests.test_batch_inputs_render_current_ui_json_schema)
FAIL: test_batch_panels_match_stream_spacing (nice_lite.test.test_template_integrations.TemplateIntegrationTests.test_batch_panels_match_stream_spacing)
FAIL: test_batch_required_argument_labels_are_bold (nice_lite.test.test_template_integrations.TemplateIntegrationTests.test_batch_required_argument_labels_are_bold)
FAIL: test_batch_start_submits_selected_registered_program_form (nice_lite.test.test_template_integrations.TemplateIntegrationTests.test_batch_start_submits_selected_registered_program_form)
FAIL: test_batch_tabs_restore_selected_commanders (nice_lite.test.test_template_integrations.TemplateIntegrationTests.test_batch_tabs_restore_selected_commanders)
FAIL: test_batch_visibility_hides_sections_without_visible_fields (nice_lite.test.test_template_integrations.TemplateIntegrationTests.test_batch_visibility_hides_sections_without_visible_fields)
FAIL: test_browser_messages_remain_visible (nice_lite.test.test_template_integrations.TemplateIntegrationTests.test_browser_messages_remain_visible)
FAIL: test_dispatch_omits_status_callback_wrapper (nice_lite.test.test_batch_job.SimpleBatchDispatchTests.test_dispatch_omits_status_callback_wrapper) (package='simple')
FAIL: test_dispatch_omits_status_callback_wrapper (nice_lite.test.test_batch_job.SimpleBatchDispatchTests.test_dispatch_omits_status_callback_wrapper) (package='single')
FAIL: test_new_project_dispatch_creates_project_in_job_directory (nice_lite.test.test_batch_job.SimpleBatchDispatchTests.test_new_project_dispatch_creates_project_in_job_directory)
FAIL: test_start_dispatches_corresponding_executable_and_quotes_values (nice_lite.test.test_batch_job.SimpleBatchDispatchTests.test_start_dispatches_corresponding_executable_and_quotes_values) (package='simple')
FAIL: test_start_dispatches_corresponding_executable_and_quotes_values (nice_lite.test.test_batch_job.SimpleBatchDispatchTests.test_start_dispatches_corresponding_executable_and_quotes_values) (package='single')
FAIL: test_workspace_has_job_style_title_bar_with_parent_project_back_link (nice_lite.test.test_template_integrations.TemplateIntegrationTests.test_workspace_has_job_style_title_bar_with_parent_project_back_link)
```

- Measurement deviation: the supplied `grep '^(FAIL|ERROR): '` also captures
  application `print_error` output, including random temporary paths. The original
  `base_failures.txt` and `after_failures.txt` are preserved. The original `comm`
  results are preserved as `new_failures_raw.txt` and `fixed_failures_raw.txt`.
  `compare_suites.py` extracts only unittest headers containing fully qualified
  `nice_lite` test ids into `base_test_failures.txt` and `after_test_failures.txt`;
  `new_failures.txt` and `fixed_failures.txt` compare those actual test failures.
  No test or assertion was changed. Evidence: `/Users/maityd2/SIMPLE/codex_logs/nice_volume_download/suite_comparison.txt`.

This baseline entry supersedes the earlier Phase 0 pending claim and the earlier
"To finish" worktree command; the clean export leaves the working tree untouched.

**Phase 1, 2026-12-01 (Mac verification): server exits met.**

- Files changed by this verification run: no implementation or test file. No fix,
  Django-header assertion correction, test weakening, skip, or deletion was needed.
- Full suite from `/Users/maityd2/SIMPLE/nice`: **270 tests**, **13 failures and 2 errors**,
  exit **1**, in **0.969 s**, versus **243** tests in **1.861 s** on the base.
  These are single-run durations, not a performance result. Exactly **27** added
  tests passed: **24 server** and **3 UI**. Final run is `after`; no rerun needed.
  Evidence: `/Users/maityd2/SIMPLE/codex_logs/nice_volume_download/after.log`, `after_count.txt`, `after_status.txt`,
  `new_tests.txt`, `suite_comparison.json`, and `suite_comparison.txt`.
- No new or fixed test failures: `new_failures.txt` and `fixed_failures.txt` are
  empty. The 15 baseline failure/error entries, including package subtests, are
  identical after the change. Existing image and file-browser tests keep their
  baseline results.
- Section 6 server tests: **met**. Original float32 MRC bytes and full precision,
  the contrasting gzip/mode-0 viewer copy, stored ZIP members, changed-file aborts,
  early-close lifecycle, path/access guards, method/authentication rules, count
  limits, duplicate collapse, and owner methods pass. The 24 new server tests are:

```text
test_refuses_no_selection_no_root_and_inaccessible_projects (nice_lite.test.test_api_views.SelectedProjectTests.test_refuses_no_selection_no_root_and_inaccessible_projects) ... ok
test_returns_an_accessible_project_with_a_root (nice_lite.test.test_api_views.SelectedProjectTests.test_returns_an_accessible_project_with_a_root) ... ok
test_download_refuses_paths_the_guard_rejects (nice_lite.test.test_api_views.VolumeDownloadViewTests.test_download_refuses_paths_the_guard_rejects) ... ok
test_download_serves_the_original_bytes (nice_lite.test.test_api_views.VolumeDownloadViewTests.test_download_serves_the_original_bytes) ... ok
test_routes_refuse_the_wrong_method (nice_lite.test.test_api_views.VolumeDownloadViewTests.test_routes_refuse_the_wrong_method) ... ok
test_routes_send_anonymous_users_to_login (nice_lite.test.test_api_views.VolumeDownloadViewTests.test_routes_send_anonymous_users_to_login) ... ok
test_zip_refuses_a_request_with_one_bad_path (nice_lite.test.test_api_views.VolumeDownloadViewTests.test_zip_refuses_a_request_with_one_bad_path) ... ok
test_zip_refuses_no_file_or_too_many_files (nice_lite.test.test_api_views.VolumeDownloadViewTests.test_zip_refuses_no_file_or_too_many_files) ... ok
test_zip_serves_the_original_files_once_each (nice_lite.test.test_api_views.VolumeDownloadViewTests.test_zip_serves_the_original_files_once_each) ... ok
test_contained_path_accepts_paths_inside_the_root (nice_lite.test.test_project.ProjectAccessTest.test_contained_path_accepts_paths_inside_the_root) ... ok
test_contained_path_refuses_everything_without_a_root (nice_lite.test.test_project.ProjectAccessTest.test_contained_path_refuses_everything_without_a_root) ... ok
test_contained_path_refuses_paths_outside_the_root (nice_lite.test.test_project.ProjectAccessTest.test_contained_path_refuses_paths_outside_the_root) ... ok
test_is_accessible_to_the_workspace_owner_only (nice_lite.test.test_project.ProjectAccessTest.test_is_accessible_to_the_workspace_owner_only) ... ok
test_download_stops_before_its_last_chunk (nice_lite.test.test_volume_download.VolumeDownloadChangedFileTests.test_download_stops_before_its_last_chunk) ... ok
test_zip_stops_before_its_central_directory (nice_lite.test.test_volume_download.VolumeDownloadChangedFileTests.test_zip_stops_before_its_central_directory) ... ok
test_closing_a_download_early_closes_its_file (nice_lite.test.test_volume_download.VolumeDownloadLifecycleTests.test_closing_a_download_early_closes_its_file) ... ok
test_closing_a_zip_early_closes_its_files (nice_lite.test.test_volume_download.VolumeDownloadLifecycleTests.test_closing_a_zip_early_closes_its_files) ... ok
test_archive_name_uses_folder_and_label (nice_lite.test.test_volume_download.VolumeDownloadNameTests.test_archive_name_uses_folder_and_label) ... ok
test_member_names_keep_original_names_relative_to_the_shared_folder (nice_lite.test.test_volume_download.VolumeDownloadNameTests.test_member_names_keep_original_names_relative_to_the_shared_folder) ... ok
test_download_is_the_original_file_byte_for_byte (nice_lite.test.test_volume_download.VolumeDownloadOriginalFileTests.test_download_is_the_original_file_byte_for_byte) ... ok
test_download_reads_back_as_the_full_precision_map (nice_lite.test.test_volume_download.VolumeDownloadOriginalFileTests.test_download_reads_back_as_the_full_precision_map) ... ok
test_viewer_copy_differs_from_the_download (nice_lite.test.test_volume_download.VolumeDownloadOriginalFileTests.test_viewer_copy_differs_from_the_download) ... ok
test_zip_members_are_the_stored_original_files (nice_lite.test.test_volume_download.VolumeDownloadOriginalFileTests.test_zip_members_are_the_stored_original_files) ... ok
test_zip_response_is_a_named_attachment (nice_lite.test.test_volume_download.VolumeDownloadOriginalFileTests.test_zip_response_is_a_named_attachment) ... ok
```

- Structure exit: **met**, with no forbidden imports or viewer-copy operations,
  no copied guard in `api.py`, no response/archive logic outside its owner, and
  no new migration. The two views are **15** and **22** total definition lines
  (both below 30). Evidence: `/Users/maityd2/SIMPLE/codex_logs/nice_volume_download/structure_checks.txt` and
  `python_structure_syntax.txt`.
- Python syntax exit: **met**, `ast.parse` succeeds on all eight changed/new
  Python files; no `py_compile` or bytecode generation was used.
- ZIP identity exit: **met again on this Mac using the real module and Django**.
  Three files from two folders (two sharing a basename), plus an empty file,
  download unchanged. Their ZIP uses stored members and data descriptors,
  `testzip()` returns `None`, `unzip -t` exits 0, and all four extracted SHA-256
  values equal their sources. These are deterministic byte fixtures; the suite
  separately verifies actual float32 MRCs. Evidence:
  `/Users/maityd2/SIMPLE/codex_logs/nice_volume_download/archive_verification.txt`, `archive_hashes.json`, and
  `verify_archive.py`.
- Delegated decisions: use HEAD only after checking equality with the pinned
  base; isolate temporary files and disable bytecode; distinguish unittest failure
  headers from application diagnostics while preserving every original log.
  No feature decision changed and no file outside the file table was edited
  (logs and scratch are under the explicitly authorized ignored folder).

This entry supersedes Phase 1's earlier "Mac exit pending" and "Not met yet"
claims; the maintainer's browser checks remain open.

**Phase 2, 2026-12-01 (Mac verification): automated UI exits met.**

- No UI or test correction was needed in this run.
- Template-test exit: **met**. All three added template/JS tests show `... ok`
  in `/Users/maityd2/SIMPLE/codex_logs/nice_volume_download/after.log` and `new_tests.txt`:

```text
test_volume_download_script_never_uses_the_viewer_copy (nice_lite.test.test_template_integrations.TemplateIntegrationTests.test_volume_download_script_never_uses_the_viewer_copy) ... ok
test_volume_viewer_downloads_name_the_original_files (nice_lite.test.test_template_integrations.TemplateIntegrationTests.test_volume_viewer_downloads_name_the_original_files) ... ok
test_volume_viewer_with_one_volume_offers_only_the_download_button (nice_lite.test.test_template_integrations.TemplateIntegrationTests.test_volume_viewer_with_one_volume_offers_only_the_download_button) ... ok
```

- No-new-suite-failure exit: **met**, as measured in Phase 1 above.
- `node --check` exit: **met**; JavaScript structure exit: **met**, with no
  `option.value` or `sourceSelect.value` in `initializeVolumeDownload` and no
  `Blob` or `createObjectURL` anywhere in the script. Evidence:
  `/Users/maityd2/SIMPLE/codex_logs/nice_volume_download/structure_checks.txt`.
- Compiled CSS exit: **met**, **42 classes; missing: none**. Evidence:
  `/Users/maityd2/SIMPLE/codex_logs/nice_volume_download/css_check.txt`. CSS was not rebuilt.
- Additional deviations: only the evidence-extraction correction and scratch
  isolation recorded in Phase 0. There are no implementation or test deviations
  introduced by this verification run.

This entry supersedes Phase 2's earlier "Mac exit pending" and "Not met yet"
claims; it does not claim the browser checks passed.

**Phase 3, 2026-12-01 (Mac verification): report written; browser checks pending.**

- Exit met: `doc/implementation_notes/planned/nice_volume_download_report.md`
  follows section 8 of `how2write_agent_plans.md` and records all automated gates,
  existing deviations, and the maintainer's outstanding browser/follow-up work.
- Verification-run edits are this Progress append and the new report only. The
  feature remains uncommitted and the plan stays in `planned/`.
- Cleanup/final preservation evidence: `/Users/maityd2/SIMPLE/codex_logs/nice_volume_download/status_after.txt` and
  `preservation_check.txt`; the scratch `base_tree` is removed at close.

**Amendment, 2026-12-01 (after `fdeec9094`): one menu entry per volume type.**

- **Ruling (M).** The caret menu lists every volume type of the displayed state
  ("raw (.mrc)", "lowpass (.mrc)", "postprocessed (.mrc)", "postprocessed mirror
  (.mrc)", whichever exist), then "all volumes (.zip)". The ZIP keeps decision 1
  (every state × kind the viewer lists), and the split button's main half still
  saves the displayed volume. "displayed volume (.mrc)" is gone; the displayed type
  is marked instead.
- **How.** The template renders one `data-volume-download-item` per volume, in the
  `volume_outputs` order, with its own `nice_lite:volume_download` href, its state
  and kind, and its label from `volume_kinds`; other states' items start `hidden`.
  `initializeVolumeDownload` shows only the displayed option's state and marks its
  kind (`font-medium text-streamtext`, `aria-current`), on the same `change` event.
  Decision 3 holds: items never read `option.value`, and their hrefs are never
  rewritten. No Python, route or server change.
- **Files:** `_cls3D_volume_viewer.html`, `molstar_volume_viewer.js`,
  `test_template_integrations.py` (one test updated, one added, one extended).
- **Met in the sandbox (Linux, Python 3.10, Django 5.2.5 copied from the build
  venv):** NICE suite 271 tests, the same 13 failures and 2 errors as `HEAD`
  (270 tests); the five volume-viewer template tests pass; `node --check` OK; a
  DOM-stub run of the real `initializeVolumeDownload` follows state and kind
  changes; all 45 classes of the control are in the compiled CSS.
- **Browser, not yet checked:** on a multistate page the menu lists only the shown
  state's types and follows the state tile and kind buttons.

**Fix, 2026-12-01: the caret did nothing (maintainer, batch solve3D page).**

- **Cause.** `initializeVolumeDownload` looked up its control with
  `root.querySelector("[data-volume-download]")`, but every `<option>` of the hidden
  volume select carries `data-volume-download` (its URL) and comes first. The lookup
  returned the first option, so since `fdeec9094`, on every page, the caret had no
  handler, the main link never followed the displayed volume (it kept the first
  volume's URL), and the ZIP form was never pointed at the hidden frame. The
  automated gates missed it: the template tests read markup, and the sandbox
  DOM stub handed the script its elements directly.
- **Fix.** The control is `data-volume-download-control`. The Mol* viewport also
  gets `isolation:isolate` (inline; `isolate` is not in the compiled CSS), so Mol*'s
  own z-indexes stay under the menu; this one is a precaution, as Mol*'s stylesheet
  could not be read from the sandbox.
- **Test.** `test_volume_download_script_selectors_each_find_one_element` checks that
  every `querySelector("[…]")` name in the download script matches exactly one
  element of the rendered viewer. Against the pre-fix code it fails (3 matches).
- **Met in the sandbox:** NICE suite 272 tests, the same 13 failures and 2 errors as
  `HEAD`; `node --check` OK. The real script, run on a DOM parsed from the rendered
  `batchview.html` (two stages, two states, one and four types) with real attribute
  lookups, failed "caret click opens the menu" before the fix and passes after: the
  caret opens and an outside click closes the menu, the main link and the menu follow
  each of the volumes, picking a type closes the menu, and the ZIP form targets the
  hidden frame with every path.
- **Browser, not yet checked:** the batch solve3D page and the two stream pages.

**Fix, 2026-12-01: menu entries looked disabled (maintainer).** The entries carried
`text-streamicon` (`#d4d4d4`, the icon grey), copied from the panel-header status
menu, and the amendment above set only the displayed type in `text-streamtext`, so
the other types read as greyed out. Every entry, the ZIP included, is now
`text-streamtext`; the displayed type is `font-medium bg-streamring/20`, the
toolbar's selected-kind look. Tests assert both; suite and batch-page DOM run as
above, 45 classes present.

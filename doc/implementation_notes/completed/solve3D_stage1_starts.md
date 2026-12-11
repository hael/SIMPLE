# solve3D: several random starts for stage 1, averaged by map agreement

Status, 2026-12-02: implemented and compiled at `eef2daff1` plus the working tree; not run on data. Testing
is the maintainer's, outside this note (ruling R1). Supersedes the plan first written under this name the
same day (selection by a frozen threshold, a 120-start study before any code), which rulings R1 to R3 replaced.
Depends on: `dock_vols` and `compare_volpair` (validated: yes); the stage-1 agreement measure of section 1
(validated: no, one failure).

## 1. Why

A single-state `solve3D` run from a noise start occasionally ends in a wrong map, and the wrong map
is already there after stage 1. Measured on PorF (`/home/elmlundho/data1/PorF_Refined_Particles/tst`,
`simple_exec prg=solve3D pgrp=c1 mskdiam=170 nparts=10 nthr=8 projfile=2_solve2D/tst.simple
nrestarts=10` at `eef2daff1`, restarts 1 to 3 read on 2026-12-02 while the batch was running):

- Restart 1 (`4_solve3D`) ended at 8.91 / 7.09 A (FSC 0.5 / 0.143); restarts 2 and 3 (`5_solve3D`,
  `6_solve3D`) at 4.59 / 4.05 and 4.52 / 4.05 A.
- Agreement of the stage low-pass snapshots (`recvol_state01_stage<NN>_lp.mrc`) after docking, the
  better hand, as the mean FSC from 80 A to the stage's limit:

  | stage | failed against good (4-5, 4-6) | good against good (5-6) |
  | --- | --- | --- |
  | 1 | 0.452, 0.422 | 0.908 |
  | 2 | 0.531, 0.508 | 0.926 |
  | 3 | 0.436, 0.435 | 0.947 |
  | 4 | 0.467, 0.462 | 0.963 |
  | 8 | 0.370, 0.352 | 0.966 |

  The failed run is not the other hand of the good map: its better hand stays near 0.5.
- Nothing the log prints separates the runs in stages 1 and 2 (iterations 1 to 40): score 0.422 to
  0.434, overlap 0.12 to 0.13, 21 to 26 effective poses, FSC=0.143 at 16.4 A and FSC=0.5 at 22.3 to
  24 A in all three, at a matching limit of 20.8 and 19.5 A. The log separates in stage 3: at its end
  the good runs are at FSC=0.5 12.0 A with 13.6 and 15.3 deg mean angular movement, the failed run at
  16.4 A with 23.0 deg.
- The ten restarts of `tst/Nov24_final` (older code, all ended at 4.52 to 4.59 A FSC=0.5): the 45
  stage-1 pair agreements range from 0.57 to 0.92, the per-run medians from 0.66 to 0.87.
- Stage 1 took 77 s of the 2346 s run (file times 09:24:41 to 09:25:58), 3.3 %.

So a start can be judged at the end of stage 1 by its agreement with other starts, at a cost of about
3 % of a run per extra start. The evidence is one failure: a lead, not a finding.

The measurement is reproduced by `doc/implementation_notes/data/solve3D_stage1_starts/stage_map_agreement.sh`
(`<simple_exec> 1 3.54545 20 170 <workdir> tst/4_solve3D tst/5_solve3D tst/6_solve3D`).

## 2. What the code does

`nstarts` of 2 to 5 on `solve3D` (default 1; single-state runs from a noise start only, any other run is refused):

1. The run directory's regular files and the stage command line are stashed before stage 1
   (`stage1_start0/`).
2. Stage 1 runs `nstarts` times through the existing stage executor (`exec_refine3D`). Every start after the
   first begins by restoring the stash and drawing new random orientations (`rnd_oris`) and new noise volumes
   (`generate_random_volumes`). The sticky subset is the same in every start (its draw is deterministic).
   Each start's files and command line are stashed (`stage1_start<k>/`).
3. The stage-1 low-pass snapshots are docked pairwise (`dock_vols`, 100 A to the stage-1 limit, `mskdiam`),
   the second as it is and mirrored in x. A pair's agreement is the mean FSC from 80 A to the stage-1 limit of
   the better hand: the measure of section 1.
4. With maps of one signal and independent errors a pair's agreement is the product of the two signal
   amplitudes: `log a_ij = log c_i + log c_j`, solved by least squares for each start's signal fraction
   `s_i = c_i^2` (clamped to 0.99). For three starts that is exactly `s_i = a_ij * a_ik / a_jk`; two starts
   cannot be told apart and share `s = a_12`. A start's weight is `sqrt(s_i) / (1 - s_i)`, normalized. No
   threshold. On the PorF triple of section 1 (0.908, 0.452, 0.422) the weights are 0.84, 0.14 and 0.01.
5. The start with the largest signal fraction continues: its files are restored and its command line taken.
   Its merged, even and odd volumes (and the unfiltered halves when present at the same box) and its display
   are replaced by the weighted average of the starts', the others docked into its frame in their better hand.
   The stage-1 map (`recvol_state01_stage01_pproc.mrc`) is that averaged display.
6. The matrix, signal fractions, weights and the continuing start go to the log and `stage1_starts.txt`. The
   stash directories are removed once the average is made (ruling R5).

What the average can and cannot do: the particle poses are those of the continuing start. Stage 2 rebuilds the
map from the poses after its first iteration, so the averaged volume is the reference of one iteration; what
carries through the run is which start's poses continue. When all starts disagree the weights are near
equal and the average is of unrelated maps.

With `nstarts=1` the new code that runs is the value check before `params%new` and one logical test per stage.

## 3. Rulings

- R1 (2026-12-02, Hans): implement so that it compiles; the tests are run by the maintainer outside the
  implementation. The phases, the stage-1 study and the frozen threshold of the first plan are dropped.
- R2 (2026-12-02, Hans): no more than three starts. `nstarts` takes 1 or 3. Replaced by R4.
- R4 (2026-12-02, Hans): `nstarts` takes any value from 1 to 5.
- R5 (2026-12-06, Hans): no stashes are kept; the per-start stage-1 maps become one stage map, the averaged
  display.
- R3 (2026-12-02, Hans): no agreement threshold and no selection rule; the starts are averaged with weights
  that put bad starts down.

Taken without a question: the weight formula of item 4; the continuing start's poses (item 5); the key name
`nstarts`, recorded in the manifest's input keys, not replayed by the add-on.

## 4. Not done, not verified

- No run: the stash and restore of a live run directory, a second stage 1 in one process, and stage 2
  reading the replaced volumes are untested. A file a running process holds open in the run directory would
  be replaced under it by the restore.
- No unit test of `solve3D_starts` (weights, stash, restore).
- `doc/policies/3D/solve3D_policy.md` and `doc/algorithms/solve3d.md` do not describe `nstarts` yet; they
  follow once the feature is kept.
- Multi-state runs, the class-average route and the add-on are not covered.

## 5. Files

| File | What |
| --- | --- |
| `src/main/solve/simple_solve3D_starts.f90` | new: `solve3D_starts` (stash, restore, agreement, weights, average, report) |
| `src/main/commanders/simple/simple_commanders_solve3D.f90` | the `nstarts` checks; `exec_stage1_starts` in `exec_solve3D` |
| `src/defs/simple_defs_solve3D.f90` | `STARTS_*` constants |
| `src/main/params/simple_parameters.f90`, `simple_parameters_parse.f90` | `nstarts` |
| `src/main/ui/simple/simple_ui_solve3D.f90` | `nstarts` input of `solve3D` |
| `src/main/solve/simple_solve3D_manifest.f90` | `nstarts` in `MANIFEST_INPUT_KEYS` |
| `doc/implementation_notes/data/solve3D_stage1_starts/stage_map_agreement.sh` | the measurement of section 1 |

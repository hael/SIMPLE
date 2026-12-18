# SIMPLE tutorial: from movies to a 3D map

This tutorial follows a beta-galactosidase dataset through movie preprocessing,
particle picking and extraction, 2D classification, class selection, and 3D
reconstruction. It uses the commands in the current `master` branch of SIMPLE.
The [installation guide](../../installation.md) describes how to build that version.

Two 3D routes start from the same selected 2D project:

- [Particle-based map determination](#8-determine-a-3d-map-from-particles) with
  `solve3D`, following the recorded beta-galactosidase workflow.
- [Map determination from class averages](#9-alternative-determine-a-3d-map-from-class-averages)
  with `solve3D_cavgs`, followed by reconstruction from the constituent particles.

The scientific introduction and exercises are adapted from the SIMPLE Tutorial
2017 by Dominika Elmlund and Hans Elmlund, with contributions from Cyril Reboul
and Michael Eager. The examples below use beta-galactosidase in place of the
original proteasome, TRPV1, and ribosome exercises. The
[original LaTeX tutorial](https://github.com/hael/SIMPLE/blob/master/doc/simple_tutorials/Tutorials.tex) remains available as a historical
reference for SIMPLE 2.5; its command lines are obsolete.

## 1. Prepare the data and working directory

Install SIMPLE with `simple_exec` on `PATH`. Interactive class selection also
uses `simple_viewer`, which requires a GTK-enabled build and a desktop session.
An [external-selection alternative](#selection-without-the-simple-viewer) is
provided for installations without the viewer. Use a volume viewer to inspect
the reconstructed MRC maps.

### Dataset

Use the 24-movie beta-galactosidase training subset distributed with the
[RELION tutorial](https://relion.readthedocs.io/en/latest/SPA_tutorial/Introduction.html)
as `relion30_tutorial_data.tar`. It includes TIFF movies and their gain reference.
The data were provided by Takayuki Kato from the Namba group at Osaka University,
Japan. The full acquisition is deposited as
[EMPIAR-10204](https://www.ebi.ac.uk/empiar/EMPIAR-10204/); the tutorial subset
contains fewer movies and frames than that full acquisition.

For reference-based picking, also download and decompress the primary map from
[EMD-6840](https://www.ebi.ac.uk/emdb/EMD-6840). Its native sampling is
0.885 Å/pixel. This map supplies picking templates; the 3D exercises below
start from the selected project without supplying this map as a starting volume.

The following settings describe the training subset used for the recorded
SIMPLE run:

| Setting | Value |
| --- | --- |
| Movies | 24 TIFF files, each containing 24 frames |
| Native sampling | 0.885 Å/pixel |
| Acceleration voltage | 200 kV |
| Spherical aberration | 1.4 mm |
| Fraction of amplitude contrast | 0.1 |
| Dose per frame | 1.277 e⁻/Å² |
| Total dose per movie | $24 \times 1.277 = 30.648$ e⁻/Å² |
| Processing sampling | 1.3 Å/pixel |
| Particle extraction box | 256 × 256 pixels at the processing sampling |
| Molecular mask diameter | 195 Å |
| Point-group symmetry | D2 (`pgrp=d2`) |

Use the gain image supplied with these movies. Set these variables to their
**absolute paths**, adjusting for the layout of your downloaded data, then
create a fresh working directory:

```bash
BETAGAL_MOVIES=/absolute/path/to/Movies
BETAGAL_GAIN=/absolute/path/to/Movies/gain.mrc
BETAGAL_MAP=/absolute/path/to/emd_6840.map

mkdir betagal_tutorial
cd betagal_tutorial
BETAGAL_ROOT="$PWD"

printf '%s\n' "$BETAGAL_MOVIES"/*.tiff > movies.txt
wc -l movies.txt
```

The file table should contain 24 absolute movie paths. These variables remain
available in the current shell; set them again if you open another terminal.
For different input data, establish their sampling, gain convention, frame
count, microscope settings, and dose before using the examples.

### Execution and project files

SIMPLE takes a program name followed by `key=value` arguments. Inspect the
available programs and the inputs of an individual program with:

```bash
simple_exec prg=list
simple_exec prg=solve2D usage=yes
simple_exec prg=solve3D_cavgs usage=yes
```

`simple_exec` runs both shared-memory and distributed workflows. `nparts`
specifies the number of partitions; `nthr` specifies OpenMP threads per process.
The preprocessing, picking, and extraction examples use eight partitions with
one thread each. The 2D and 3D examples use shared memory with `nthr=8`.
Adjust these settings to the CPUs and memory available on your workstation.
On a single workstation, `solve3D` and `refine3D` can also choose them: `nparts=0`
plans the parts and their threads from the node's cores and free memory
(`ncpus` and `ngpus` cap it; `mlx` names the route of every part and `nthr`, when
given, the threads of each).
The recorded run used `nthr=0` for these shared-memory jobs, allowing SIMPLE to
choose its runtime thread count.

Run each block below from `BETAGAL_ROOT`, unless the block explicitly changes
directory. Workflow commands normally create a numbered execution directory
and a working copy of the input `.simple` project. The examples explicitly
identify which project each step consumes. If you run extra steps or restart
jobs, use the directory names actually printed by SIMPLE in later commands.

These commands target local workstation execution. For cluster setup, see
the repository's [SLURM guide](https://github.com/hael/SIMPLE/blob/master/doc/how2s/how2slurm.md)
and your site's scheduler configuration. The 2017 `simple_distr_config.env`
example is not a configuration template for this workflow.

## 2. Create a project and import the movies

```bash
simple_exec prg=new_project projname=betagal dir=.

simple_exec prg=import_movies \
  projfile=betagal.simple filetab="$BETAGAL_ROOT/movies.txt" \
  smpd=0.885 kv=200 cs=1.4 fraca=0.1
```

The first command creates `betagal.simple` in the working directory. The import
creates `1_import_movies/betagal.simple` and registers the movies and microscope
metadata. The project stores the relationship between movies, micrographs,
particle stacks, classes, and reconstructions through the subsequent steps.

Inspect it with:

```bash
simple_exec prg=print_project_info \
  projfile=1_import_movies/betagal.simple
```

## 3. Correct movie motion and estimate the CTF

### Why motion correction matters

Beam-induced motion, charging, and stage drift blur an unaligned movie sum.
Individual frames contain little signal, so motion estimation combines
information across frames and spatial regions. Dose weighting reduces the
contribution of radiation-damaged information at high spatial frequencies.
SIMPLE's `preprocess` workflow performs motion correction and CTF estimation:

```bash
simple_exec prg=preprocess \
  projfile=1_import_movies/betagal.simple \
  gainref="$BETAGAL_GAIN" total_dose=30.648 smpd_downscale=1.3 \
  nparts=8 nthr=1
```

The resulting project is `2_preprocess/betagal.simple`. The integrated
micrographs have a sampling of 1.3 Å/pixel; the original movies remain at
0.885 Å/pixel. The registered micrograph paths and fitted CTF values are carried
forward in the project. There is no separate legacy `ctffind_output.txt` file
to pass to extraction.

Inspect the integrated micrographs (`*_intg.mrc`), their thumbnails
(`*_thumb.jpg`), and CTF diagnostics (`*_ctf_estimate_diag.jpg`) in the execution
directory. Look for drift, contamination, poor ice, and convincing Thon rings.
The presence of output files alone does not establish that a micrograph is useful.

![Power spectrum and motion-corrected beta-galactosidase micrograph from the recorded run](images/micrograph.jpg){ width="650" }

*Preprocessing diagnostic from the recorded run: power spectrum on the left
and the integrated micrograph on the right.*

### What the CTF fit describes

The contrast transfer function describes how the electron microscope changes
the amplitude and sign of spatial frequencies in an image. Under the usual
weak-phase image model, the image is a projection of the specimen's potential
modified by the CTF, with noise added. Defocus shifts the CTF zero crossings;
astigmatism makes the defocus depend on direction, producing elliptical rings.

In SIMPLE's positive-underfocus convention, a schematic expression is:

$$
\begin{aligned}
\operatorname{CTF}(s,\theta)
  &= \sqrt{1-a^2}\sin\chi(s,\theta)
     + a\cos\chi(s,\theta), \\
\chi(s,\theta)
  &= \pi\lambda s^2
     \left[D(\theta)-\frac{\lambda^2 s^2 C_s}{2}\right]
     + \phi.
\end{aligned}
$$

Here $s$ is spatial frequency, $\theta$ is the in-plane direction, $\lambda$ is the
electron wavelength, $D(\theta)$ is directional defocus, $C_s$ is spherical
aberration, $a$ is the amplitude-contrast fraction, and $\phi$ is any additional
phase shift. Lengths must use consistent units in this expression. The CLI
uses kV for voltage, mm for `cs`, and Å/pixel for `smpd`; SIMPLE converts these
internally. With $a=0.1$, the phase-contrast coefficient is $\sqrt{0.99}$.

The microscope constants come from acquisition metadata. SIMPLE estimates
defocus and astigmatism from micrograph spectra. Compare observed rings and
the fitted CTF model in its diagnostic image:

![Observed power spectrum and fitted CTF for a beta-galactosidase micrograph](images/ctf_fit.jpg){ width="512" }

*Measured spectrum and fitted model from the recorded preprocessing run.*

For workflows requiring separate stages, the current program names are
`motion_correct` and `ctf_estimate`; inspect their inputs using `usage=yes`.
They operate on project metadata. The combined command above already performs
both stages.

## 4. Prepare references for particle picking

This example uses projections of EMD-6840 to locate beta-galactosidase
particles. First resample the map to the processing sampling:

```bash
simple_exec prg=scale \
  vol1="$BETAGAL_MAP" smpd=0.885 smpd_target=1.3 nthr=8
```

This creates `3_scale/outvol.mrc`. Generate 60 projection directions under D2
symmetry, writing the projection stack in the project root:

```bash
simple_exec prg=reproject \
  vol1="$BETAGAL_ROOT/3_scale/outvol.mrc" \
  smpd=1.3 nspace=60 pgrp=d2 \
  outstk="$BETAGAL_ROOT/reprojs.mrcs" mkdir=no nthr=8
```

`reproject` also writes `reproject_oris.txt`. Setting `smpd=1.3` here describes
the already-resampled map; it does not itself resample the map. See the
[reproject guide](../../reference/reproject.md) for other projection controls.

A known reference can influence which particles are picked. Inspect the picks
and the subsequent class averages, and remember this reference use when
evaluating model bias. Repeat initial model generation to check whether
structural features are consistently supported by the images.

## 5. Pick and extract particles

```bash
simple_exec prg=pick \
  projfile=2_preprocess/betagal.simple \
  pickrefs="$BETAGAL_ROOT/reprojs.mrcs" nparts=8 nthr=1

simple_exec prg=extract \
  projfile=4_pick/betagal.simple box=256 nparts=8 nthr=1
```

Picking creates `4_pick/betagal.simple` and per-micrograph box files. Extraction
creates `5_extract/betagal.simple`, particle stacks in `*.mrcs` format, and
particle thumbnails. The box is 256 pixels at 1.3 Å/pixel, spanning 332.8 Å.
CTF metadata are inherited through the micrograph-to-particle relationship.

The recorded run extracted 5,750 particles. A different picking result can
change this count. Examine the picks and a sample of the extracted images:
particles should fit within their boxes, and false detections such as ice or
overlapping particles need to be screened during 2D analysis.

![Sample of extracted beta-galactosidase particles from the recorded run](images/particles.jpg){ width="650" }

*A sample before class-based cleaning. Some boxes are poor picks; the next
steps identify and reject unsuitable classes.*

## 6. Determine 2D class averages

Grouping images with similar projected structure improves their
signal-to-noise ratio and reveals different views of the molecule. SIMPLE's
`solve2D` workflow couples initial classification with staged 2D refinement:

```bash
simple_exec prg=solve2D \
  projfile=5_extract/betagal.simple ncls=50 mskdiam=195 nthr=8
```

This creates `6_solve2D/betagal.simple`. `ncls=50` requests 50 classes;
`mskdiam=195` specifies the molecular mask **diameter in Å**. It differs from
the old `msk` radius in pixels. For an old dataset with radius $r$ pixels and
sampling $s$ Å/pixel, the corresponding diameter is $2rs$ Å.
The 195 Å value here belongs to the current beta-galactosidase exercise.

Monitor the iteration log and inspect successive `cavgs_iterNNN.mrc` stacks.
The recorded run ended at iteration 30. Its final products include:

| Product | Purpose |
| --- | --- |
| `cavgs_iter030.mrc` | Class averages in the project's class order |
| `cavgs_iter030_even.mrc`, `cavgs_iter030_odd.mrc` | Even/odd class-average stacks |
| `cavgs_iter030_ranked.mrc` | Ranked class averages for inspection |
| `clusters2D_iter030.star` | Class metadata |
| `betagal.simple` | Particle assignments, class metadata, and output registrations |

Use the final iteration from **your** run. Keep the project and its registered
stacks together; the class-average 3D route needs both half stacks as well as
the full stack. A ranked inspection stack has a different ordering from the
original classes.

![Final beta-galactosidase class averages from the recorded 2D run](images/classes.jpg){ width="600" }

*Iteration-30 class averages, including clear molecular views and unsuitable
classes. These illustrate selection criteria; class numbers and iteration
counts can change in another run.*

## 7. Select useful classes and their particles

Ice, carbon edges, overlapping particles, and inaccurate picks can form
unhelpful classes. Retain classes with coherent molecular features and reject
obvious artifacts or poorly defined averages. Several viewing directions
should remain represented.

```bash
simple_viewer prg=select2D projfile=6_solve2D/betagal.simple
```

Click classes to adjust their selection, inspect the resolution/population
sorting options, and choose **Save selection**. Saving creates
`7_selection/betagal.simple` beside the numbered run directories and propagates
class selection to the particles. The input 2D project is preserved. In the
recorded run, 25 classes containing 4,946 particles were retained.

Inspect the selected project before either 3D route:

```bash
simple_exec prg=print_project_info projfile=7_selection/betagal.simple
```

### Selection without the SIMPLE viewer

As an alternative to the preceding viewer step, inspect the unranked final
class-average stack with your image viewer. Prepare `class_states.txt` with one
integer per line for every class in the project's original class order:
`1` keeps a class and `0` rejects it. For this exercise's 50-class project,
the file must have 50 lines, including any empty classes. Do not use the
positions in the ranked stack as original class indices.

Then apply the selection from the project root:

```bash
simple_exec prg=selection \
  projfile=6_solve2D/betagal.simple oritype=cls2D \
  infile="$BETAGAL_ROOT/class_states.txt" prune=no
```

Run **one** selection method to retain the example directory numbering. This
command also creates `7_selection/betagal.simple` and maps class states to
particles. `prune=no` retains particle rows and marks rejected ones inactive.
If you selected a subset stack in an external GUI, the current
`map_cavgs_selection` program provides correlation-based selection mapping;
inspect its `usage=yes` help for `stk` and `stk2`.

## 8. Determine a 3D map from particles

`solve3D` couples de novo map determination with initial particle-based 3D
refinement. Start from the selected project:

```bash
simple_exec prg=solve3D \
  projfile=7_selection/betagal.simple pgrp=d2 mskdiam=195 nthr=8
```

This creates `8_solve3D/betagal.simple`. `pgrp=d2` specifies the target
symmetry. The staged workflow handles its initial symmetry and axis search;
the old `pgrp_known` flag is not used. No starting volume is supplied here.

Inspect intermediate maps and the final original-sampling products:

| Product in `8_solve3D/` | Purpose |
| --- | --- |
| `rec_final_state01.mrc` | Final map: the average of the half maps, unmasked, unsharpened and unfiltered |
| `rec_final_state01_even.mrc`, `rec_final_state01_odd.mrc` | The half maps |
| `rec_final_state01_mask.mrc` | The density mask of the FSC |
| `rec_final_state01_fsc.tsv` | Final FSC curves (corrected, unmasked, masked, randomized) and reported thresholds |
| `rec_final_state01_pproc.mrc`, `rec_final_state01_pproc_mirr.mrc` | Postprocessed map inside the spherical mask, and its mirror |
| `orthogonal_reprojs_state01.jpg` | Orthogonal projection montage |

![Orthogonal projections of the recorded beta-galactosidase reconstruction](images/reprojections.jpg){ width="700" }

*Orthogonal projections of the recorded particle-based reconstruction.*

### Resolution and map interpretation

Fourier shell correlation (FSC) measures the correlation between two half maps
as a function of spatial frequency. Inspect the complete curve and its
processing context as well as a threshold crossing. The recorded particle
run reported:

```text
RESOLUTION AT FSC=0.500 DETERMINED TO:   4.06
RESOLUTION AT FSC=0.143 DETERMINED TO:   3.40
FSC MODE: backend=gridding support=sphere posthoc_mask=none phase_randomization=no
```

The recorded run predates the final's phase-randomization-corrected FSC
(December 2026), so its curve is the spherical one; a run of the current release
reports the corrected curve and its thresholds in `rec_final_state01_fsc.tsv`.
These values describe the supplied run, rather than a guaranteed outcome for
another execution. The images above are also from that run. Changes to
picking, class selection, random initialization, thread settings, and current
workflow defaults can change the result.

View the final and postprocessed maps, examine angular coverage, and compare
recognizable projections with observed class averages. Agreement is a
consistency check; it does not by itself establish an unbiased or correct model.

## 9. Alternative: determine a 3D map from class averages

This exercise retains the class-average route of the original tutorial while
using the new beta-galactosidase project. Start again from
`7_selection/betagal.simple`, independently of the particle-based result:

```bash
simple_exec prg=solve3D_cavgs \
  projfile=7_selection/betagal.simple pgrp=d2 mskdiam=195 nthr=8
```

If you completed the particle route first, this creates
`9_solve3D_cavgs/betagal.simple`. If you skipped that route, use the actual
numbered directory created by this command in the next step.

The project identifies the full, even, and odd class-average stacks and their
selection. Keep all three registered stacks available. An exported
selected-image stack alone does not preserve this relationship. The workflow
builds a temporary project from the class halves, determines their 3D poses,
and maps class orientations and shifts back to the original particles
in its output project. There is no separate `map2ptcls` command to run.

Let the full stage schedule finish to obtain its final validation outputs.
Inspect `rec_final_state01.mrc`, `rec_final_state01_raw_lp.mrc`,
`final_oris.txt`, and `cavgs_reprojs.mrc` in the class-average execution
directory. The last stack alternates an original class average and its model
reprojection, making disagreement visible. The class-average route does not
retain the particle route's postprocessed-map products.

### Reconstruct the constituent particles

Use the project written by `solve3D_cavgs`, which now contains the mapped
particle poses:

```bash
simple_exec prg=reconstruct3D \
  projfile=9_solve3D_cavgs/betagal.simple \
  pgrp=d2 mskdiam=195 nthr=8
```

This reconstructs selected particle images with their CTF metadata and
existing half labels. It creates another execution directory containing the
updated project, reconstructed maps, and FSC diagnostics. Inspect the output
paths and resolution report printed by this command. `reconstruct3D` uses
the supplied orientations; it does not refine them.

If both 3D routes were run in the order above, this directory is
`10_reconstruct3D/`. Its final products include:

| Product | Purpose |
| --- | --- |
| `recvol_state01.mrc` | Map reconstructed from the selected particles |
| `recvol_state01_even.mrc`, `recvol_state01_odd.mrc` | Reconstructed half maps |
| `recvol_state01_lp.mrc` | Low-pass diagnostic map |
| `recvol_state01_pproc.mrc` | Postprocessed map |
| `RESOLUTION_STATE01` | FSC curve and threshold report |

The mapped particle poses share class-derived orientation information.
Consequently, this exercise's FSC is a diagnostic of that reconstruction,
and should not be described as an independent particle-half refinement.
Use the [particle-based route](#8-determine-a-3d-map-from-particles) to perform
particle-level map determination and initial refinement.

## 10. Inspect handedness and preserve the project

Initial reconstructions can have opposite handedness. Compare with known
structural features using a volume viewer. To make a mirrored **display copy**
of the particle-based map:

```bash
simple_exec prg=volops \
  vol1="$BETAGAL_ROOT/8_solve3D/rec_final_state01.mrc" \
  smpd=1.3 mirr=x outvol="$BETAGAL_ROOT/betagal_mirrored.mrc" \
  mkdir=no nthr=8
```

This mirrors the volume along x. It does not change the project's particle
poses or half maps. Keep the original map and project for subsequent processing.

Retain the numbered execution directories while later projects reference
their images, class halves, or other registered state. The old
`prime_cleanup.pl` recipe does not apply to this project-based workflow.
See [relocating project data](../../guides/relocating_project_data.md) when moving a run.

## Changes from the 2017 tutorial

| Historical interface | Current workflow used here |
| --- | --- |
| `simple_distr_exec` | `simple_exec`, with compute settings appropriate to the workflow |
| `unblur` | `motion_correct`, included here in `preprocess` |
| `ctffind` wrapper | SIMPLE CTF estimation through `ctf_estimate`, included here in `preprocess` |
| External picking as the only option | SIMPLE `pick`, using reference projections here |
| `prime2D` | Project-based `solve2D` |
| `ini3D_from_cavgs` | Project-based `solve3D_cavgs` |
| `map2ptcls` selection and pose documents | Viewer/`selection` or `map_cavgs_selection` for selection; automatic pose mapping in `solve3D_cavgs` |
| `recvol` | Project-based `reconstruct3D` |
| `msk` radius in pixels | `mskdiam` diameter in Å |
| `deftab`/`oritab` passed separately at each processing step | Metadata carried by the input project after import |

For related tasks, see [Project workflows](../../guides/project_workflows.md),
or browse the [command reference](../../reference/index.md).
The [2017 source and figures](https://github.com/hael/SIMPLE/tree/master/doc/simple_tutorials)
remain available for historical context.

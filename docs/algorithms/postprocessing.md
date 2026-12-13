# Map postprocessing

## Problem

The amplitudes of a reconstruction fall off with spatial frequency faster than
the molecule's own, and beyond the resolution the data support the map holds
noise. SIMPLE's `postprocess` writes the map to look at: weighted by the half-map
FSC, sharpened by one global B-factor and low-passed at the FSC=0.143 resolution.
The display carries one window, the soft sphere of the mask diameter (`mskdiam`),
and never a density mask. The final map of a refinement
uses the corrected FSC of the full-box half-maps
([Final delivery](#final-delivery)).

| Output suffix | What to read from it |
| --- | --- |
| `_pproc.mrc` | Display of the selected reconstruction, with global B-factor correction. |
| `_lp.mrc` | The same display with B set to zero. Compare it with `_pproc` to see the effect of sharpening. Written by standalone `postprocess` only; reconstructions and refinements write `_pproc` alone. |
| `_pproc_mirr.mrc` | `_pproc` mirrored along x, the other hand. Not written with `mirr=no` or for an iteration's display. |

## Model

Let $E$ and $O$ be the half-maps reconstructed on the spherical support, without
an ML or atomic prior, and let $A=(E+O)/2$. For shell $k$ with positive half-map Fourier shell
correlation $r_k$, the merged-map amplitude weight is

$$
C_k = \sqrt{\frac{2r_k}{1+r_k}}.
$$

At $r_k=0.143$ the weight is about one half. From the first shell below
$10^{-4}$ onward the weight is zero. Every display starts from $A$ and applies
the weight once. The ML-regularized reference a refinement matches against
already carries FSC-dependent shrinkage and is not displayed.

The FSC also supplies a global resolution $d$ at the 0.143 crossing. The
B-factor corrects the falloff of Fourier amplitudes with spatial frequency.
A negative B sharpens. During refinement the sharpening gain stays at its cutoff
value above the cutoff shell, where the low-pass takes over; a final map's B
runs to Nyquist and the weight tapers it.

## Algorithm

1. **Resolve the state and its FSC.** Standalone `postprocess` takes a project
   and a state (`state=1` by default). Use the corresponding volume key for an override
   (for example, `state=2 vol2=map.mrc`). `fsc=` selects a specific curve. Ordinarily the current state's reference
   set supplies $A$ and the FSC: the average of its prior-free pair, or, when the
   reference was reconstructed on a density envelope or a `mskfile`, the
   spherical average its reconstruction saved as `recvol_stateNN_sphere.mrc`.
   A map without a reference set is filtered as it is given; a single
   map plus an FSC or an explicit `lp=` suffices, and without a curve SIMPLE
   measures it from the prior-free pair beside the map.

    ```shell
    simple_exec prg=postprocess projfile=project.simple state=1
    ```

2. **Choose one B-factor per state.** An explicit `bfac=` sets B directly.
   Otherwise, for a cutoff finer than 5 Å, SIMPLE builds a density envelope
   from $A$, windows a copy of it, and fits the Guinier slope of the log of the
   shell mean of $\lvert F\rvert$ from 10 Å to the cutoff. A map without a reference
   set is its own fit source. At 5 Å
   or coarser, or if the envelope lacks a usable rim for background estimation,
   the automatic B is zero. A fit with too few shells, unusable amplitudes or
   zero slope also yields zero.
3. **Filter the map.** Apply the B-factor, any applicable FSC
   weighting, and a Butterworth low-pass at the global cutoff. The no-B
   companion uses the same weighting and cutoff.
4. **Apply no mask.** $A$ already carries the soft sphere of `mskdiam` (one
   inside, zero outside, a cosine edge of 12 pixels centred on the radius): the
   reconstruction solved it on that support. Masking it again would taper the
   edge twice, so postprocessing leaves it alone. A display never carries a
   density mask, whatever `automsk`: the density envelope supports the
   reconstruction of the reference, the B-factor fit of step 2 and a final map's
   FSC, never the map you look at.

### Final delivery

The last all-particle reconstruction of `refine3D`, `refine3D_auto`,
`solve3D` and `solve3D_addon` uses the following procedure.

1. **One source.** $E$ and $O$ are solved over the full box without a prior;
   $A=(E+O)/2$ is delivered as `rec_final_stateSS.mrc`, $E$ and $O$ as `_even.mrc` and
   `_odd.mrc`, unmasked, unsharpened and unfiltered.
2. **One mask.** $M$ is the density envelope of $A$ (or the explicit `mskfile`),
   delivered as `_mask.mrc`. It is the FSC mask and the support of the shipped
   reconstruction. Under `automsk=nu` $M$ is the last refinement iteration's NU
   evidence envelope, kept before the final as `final_nu_envmask3D_stateSS.mrc`,
   and the support stays the density envelope. It never masks the display.
3. **The corrected FSC.** The FSC of $M E$ and $M O$ is corrected for the
   correlation the mask adds by randomizing the phases of both halves beyond the
   first shell where the unmasked FSC falls below 0.8, with RELION's formula
   $c=(t-n)/(1-n)$. The four curves are in `_fsc.tsv`. The resolution $d$ is taken at the shell before the
   first drop below 0.143, or at Nyquist if the curve stays at or above threshold.
4. **One B-factor.** An explicit `bfac=` wins. Otherwise, for $d < 5$ Å, the
   straight line through $\ln$ of the shell mean of $\lvert F\rvert$ of the
   weighted, unmasked $A$ against $1/\mathrm{res}^2$ gives the fitted B as four times
   its slope. The fit runs from 10 Å through the last nonzero FSC weight. The
   automatic display applies half the fitted B. At 5 Å or coarser the automatic
   B is zero. An explicit `bfac=` is applied in full.
5. **The display.** $P$ is $A$ weighted by $C_k$ from $c$ and by
   $\exp(-B s^2/4)$ to Nyquist, with no low-pass. `_pproc` is $P$ inside the
   soft sphere of `mskdiam`, and `_pproc_mirr` its mirror. The sphere is this
   map's only window, since $E$ and $O$ were solved without one. RELION writes $P$
   unmasked and times its mask; SIMPLE writes this one display and never
   multiplies it by $M$.

Standalone `postprocess` on a final map finds the record that binds it and
recalculates an automatic B from the delivered files using the current display policy.
An explicit B recorded in the original run carries over, and a new `bfac=` takes
precedence. The record supplies the display sphere. In a state sweep, the
parent's state number identifies the child's set. The display goes to the execution directory of
`postprocess` as `rec_final_stateNN_pproc.mrc` and its mirror, with `NN` the
state you asked for; the delivered files are read and left as they are.

Run by itself, `postprocess` makes its own execution directory
(`<n>_postprocess/`) and writes its display products there. With `mkdir=no`,
which is how another workflow runs it, they are written to the current
directory.

## Rationale

A final uses RELION's FSC correction, amplitude weighting and Guinier slope convention.
The wider fit includes the decline in weighted amplitude beyond the corrected
FSC=0.143 resolution. Applying half the fitted B moderates the influence of
these weakly correlated shells and gives the square root of the full sharpening
gain at each frequency. Only the final fits B on the FSC-weighted map. The iterations keep
the unweighted fit inside the density envelope: their FSC is measured on a sphere (and, with `envfsc=yes`,
corrected in the iteration's mask, which is not the display's window either) and
does not describe the map they sharpen.

The density envelope of step 2 answers *where to estimate sharpening*. It is
a window of the estimate, never a mask of the display: the display shows
everything inside the sphere, so an envelope's boundary is not imprinted on
the map you inspect. Under `automsk=density` the reference of an iteration is
solved on the density envelope, and the same observations are also solved on the
sphere: that spherical pair gives the iteration's FSC (corrected in the
iteration's mask under `envfsc=yes`) and its display, so the
display does not show the envelope. Every map is windowed exactly once: an
iteration's display by the sphere of its reconstruction, a final map's display
by the sphere applied to its full-box average. The envelope the reference was
solved on is written as `automask3D_stateNN.mrc` in the execution directory for
inspection. A standalone `reconstruct3D` on a density envelope or a `mskfile`
solves no spherical pair and writes no display.

Postprocessing applies one cutoff to the whole map. Where the level of detail
varies across the molecule, [nonuniform filtering](nonuniform_filtering.md) of
the half-maps gives the cutoff at each voxel (`_nu_locres`).

During refinement, shared-memory and distributed runs with `postprocess=yes`
write one display per state, numbered by iteration: `_iterNNN_pproc`. The
previous iteration's display is removed (`keepvol=yes` keeps them all); no `_lp`
or mirror is written.

Each completed stage writes one
display per state into the solve3D execution directory, `_stageNN_pproc`. For example,
`recvol_state01_stage05_pproc.mrc` is the display for state 1 at stage 5.
Volumes from class averages are filtered, never postprocessed: `solve3D_cavgs`
stages (and the `cavg_ini=yes` initializer, for example
`recvol_state01_stage04_ini3D_lp.mrc`) keep the state map low-passed at the stage's
limit as `_stageNN_lp`, and standalone `postprocess` on a class-average volume writes
only `_lp`, at `lp=` or at its FSC=0.143 resolution. Standalone `postprocess` writes `_pproc` and
`_lp`, and mirrors `_pproc` when requested.
Read the saved displays to inspect an older iteration. A replay uses the
current reference set, or for a final map its record. [Solve3D](solve3d.md#final-reconstruction)

## Implementation

- Standalone input, FSC fallback and the reference-set lookup are in
  `src/main/strategies/parallelization/simple_postprocess_strategy.f90` and
  `src/main/volume/simple_refine3D_provenance.f90`.
- The display of a state's average (`write_state_display`, called in memory by
  the reconstruction and from files by `postprocess`) is in
  `src/main/strategies/parallelization/simple_postprocess_strategy.f90`; B
  fitting, FSC weighting and the filters are in
  `src/main/volume/simple_vol_pproc_policy.f90`.
- A final's mask, curves, record and set are in `src/main/volume/simple_final_halfmaps.f90`;
  its displays and B fit are `write_final_displays` and `final_bfac_fit` in
  `src/main/volume/simple_vol_pproc_policy.f90`; the policy is
  `doc/policies/3D/final_delivery_policy.md`.
- Iteration and final delivery are selected in
  `src/main/strategies/parallelization/simple_rec3D_exec.f90`.

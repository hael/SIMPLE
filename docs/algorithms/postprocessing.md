# Map postprocessing

## Problem

A rigid core and a flexible domain can have very different levels of detail in
the same reconstruction. SIMPLE's `postprocess` produces two views of each
state. The classical view uses one low-pass cutoff for the whole map. The
nonuniform (NU) view chooses a cutoff at each voxel from the agreement between
the even and odd half-maps. Both views use the same global B-factor and respect
the support selected for the state.

| Output suffix | What to read from it |
| --- | --- |
| `_pproc.mrc` | Classical display of the selected reconstruction, with global B-factor correction. |
| `_lp.mrc` | The same classical display with B set to zero. Compare it with `_pproc` to see the effect of sharpening. |
| `_pproc_nu.mrc` | Locally filtered display of the prior-free half-map average. |
| `_pproc_nu_locres.mrc` | The filter cutoff chosen at each voxel, in Å. Smaller positive values admit finer detail. Zero marks an unobserved or unassigned voxel. |

## Model

Let $E$ and $O$ be the half-maps reconstructed before applying an ML or atomic
prior, and let $A=(E+O)/2$. For shell $k$ with positive half-map Fourier shell
correlation $r_k$, the merged-map amplitude weight is

$$
C_k = \sqrt{\frac{2r_k}{1+r_k}}.
$$

At $r_k=0.143$ the weight is about one half. From the first shell below
$10^{-4}$ onward the weight is zero. A shipped ML-regularized reconstruction
already carries FSC-dependent shrinkage, so its classical display omits this
extra weight. The NU display always starts from $A$ and applies the weight.

The FSC also supplies a global resolution $d$ at the 0.143 crossing. The
B-factor corrects the falloff of Fourier amplitudes with spatial frequency.
A negative B sharpens. Above the cutoff shell the sharpening gain stays at its
cutoff value, even where the local filter admits finer detail.

## Algorithm

1. **Resolve the state and its FSC.** Standalone `postprocess` takes a project
   and a state (`state=1` by default). Use the corresponding volume key for an override
   (for example, `state=2 vol2=map.mrc`). `fsc=` selects a specific curve. Ordinarily the current state's reference
   set supplies the half pair and FSC. If no compatible curve is available,
   SIMPLE can measure it from Fourier copies of the prior-free pair. A single
   map plus an FSC or an explicit `lp=` suffices for classical output. NU
   requires a compatible prior-free pair and a 0.143 crossing before Nyquist.
   To compare both filters on the same input average, use `imgkind=unfil`.

    ```shell
    simple_exec prg=postprocess projfile=project.simple state=1
    ```

2. **Choose one B-factor per state.** An explicit `bfac=` sets B directly.
   Otherwise, for a cutoff finer than 5 Å, SIMPLE builds a density envelope
   from the unsharpened half-map average, windows a copy of the average, and
   fits the Guinier slope from 10 Å to the cutoff. Classical single-map
   processing uses that map for the fit when the pair is unavailable. At 5 Å
   or coarser, or if the envelope lacks a usable rim for background estimation,
   the automatic B is zero.
3. **Filter the classical map.** Apply the B-factor, any applicable FSC
   weighting, and a Butterworth low-pass at the global cutoff. The no-B
   companion uses the same weighting, cutoff and display mask.
4. **Filter the NU map.** Within the sphere of diameter `mskdiam`, compare
   low-pass candidates by how well each filtered half predicts the other
   half. Use only the fixed low-pass candidates, even if matching admitted an
   ML candidate. Smooth the cutoff labels spatially and force the coarsest
   candidate where the density envelope is below half height. Apply the
   resulting local filters to the B-corrected, FSC-weighted average $A$.
   The accompanying cutoff map records these filter choices. [Nonuniform filtering](nonuniform_filtering.md)
5. **Apply the selected display support after filtering.** Both paths use the
   actual per-state selection for this reconstruction (`no`, `density`, `nu`,
   `order`, or the recorded density fallback). A display-only soft mask
   contributes its weights here. With frozen PCG support $W$, reconstruction
   has already applied the taper. Keep the filtered density wherever $W>0$,
   including the rim, and set exterior leakage to zero. The cutoff map keeps
   its Å values at positive weights and is zero outside the support. If a
   shipped ML map already carries the current density taper, the classical
   path applies only any remaining mask factor.

## Rationale

The density envelope answers *where to estimate sharpening and allow finer
local cutoffs*. The display support answers *which density to show*. Thus
`automsk=no` can produce a NU map with coarse filtering in solvent, and a
state with an order mask still fits B through its own density envelope. The
cutoff map explains why a feature looks smoother in the NU display. For
example, a value of 12 Å in a loop and 4 Å in the core means that the NU
display admits finer detail in the core. These are selected filter cutoffs.
The half-map FSC supplies the global resolution measurement.

During refinement, shared-memory and distributed runs with `postprocess=yes`
write the same numbered classical displays and update the unnumbered
`_pproc` and `_lp` previews. Set `nu_iter_display=yes` to also write NU
iteration displays (default `no`). An
eligible iteration reuses the winning low-pass candidates from its live
matching bank, then smooths a separate display field with the density envelope.
An iteration without compatible precalculated candidates skips NU display.
Matching keeps its own references and its own `_nu_locres` field. Final
delivery reuses the native bank for the delivered half pair when available.
Standalone processing and final delivery can build a bank when needed.

In `solve3D`, a zero-B iteration's `_iterNNN_pproc` already contains the no-B
view, so the duplicate `_iterNNN_lp` is omitted. The `_stageNN_lp` files are
stage previews. Each completed stage writes its available maps directly into the
solve3D execution directory. For example,
`recvol_state01_stage05_pproc_nu.mrc` is the NU display for state 1 at stage 5.
Standalone `solve3D_cavgs` uses the same volume names. During `cavg_ini=yes`,
initializer maps such as `recvol_state01_stage04_ini3D.mrc` sit beside the
particle maps for the same stage and state.
Read the saved displays to inspect an older iteration. Masked replay uses the
current reference set or the matching final reconstruction. The final particle
reconstruction fits B automatically and also writes `_raw_lp`, a low-pass
snapshot of the reconstruction before display processing. [Solve3D](solve3d.md#final-reconstruction)

## Implementation

- Standalone input, FSC fallback and generation-specific mask lookup are in
  `src/main/strategies/parallelization/simple_postprocess_strategy.f90` and
  `src/main/volume/simple_refine3D_provenance.f90`.
- Shared B fitting, FSC weighting and output masking are in
  `src/main/volume/simple_vol_pproc_policy.f90`.
- Live candidate reuse and rendering are in `src/main/nu_filt/simple_nu_filter_bank.f90`
  and `src/main/volume/simple_nu_state_filter.f90`. Iteration and final delivery
  are selected in `src/main/strategies/parallelization/simple_rec3D_exec.f90`.

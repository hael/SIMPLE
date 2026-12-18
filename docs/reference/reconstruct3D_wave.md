# reconstruct3D_wave — Reconstruct Under a Wave Model of the Image

`simple_exec prg=reconstruct3D_wave` reconstructs half maps from oriented particles with known CTF, like
`reconstruct3D`, but predicts each particle image with wave optics instead of SIMPLE's weak-phase model (image =
CTF times the central section of the map's transform). The wave models account for two effects the weak-phase
model leaves out:

- **Ewald-sphere curvature**: a thick specimen's image samples the map's transform on a curved surface (the
  Ewald paraboloid), not on the central plane. It limits large particles, low voltages and high resolution: beyond
  roughly $\sqrt{2\lambda D}$ (wavelength $\lambda$, particle diameter $D$; 4.7 A for a 300 A particle at 100 kV) a
  flat reconstruction loses the particle's periphery.
- **Strong phase**: when the specimen shifts the electron wave's phase by much more than a few tenths of a radian
  (metal nanoparticles, very large complexes at low voltage), the image is no longer linear in the potential.

The models follow those of Ghostbuster, the reconstruction inside the specter package, against which they were
checked.

The program takes poses, shifts, states, half sets and CTF from the project as fixed inputs. Use uncorrected
particles whose stacks carry CTF metadata (`ctf=yes`). The program runs in shared memory on one machine.

## Models

`wave_model` selects the image formation; `ewald` the curvature sign of the paraboloid.

- `rytov` (default): the exponential of the wave's phase and amplitude change, on the paraboloid. Accounts for
  both effects; the cheapest model with curvature. Use it for cryo-EM data.
- `first_born`: the exit wave is linear in the potential and samples the Ewald paraboloid when curvature is
  enabled. The detector records the squared modulus of the wave after the lens.
- `projection`: the exponential on the central section (`ewald=no` required). The strong phase only.
- `multislice`: slice-by-slice transmission and propagation through the rotated potential, multiple scattering
  included (`ewald=neg` or `pos` required: the sign is the beam direction). Some sixty times more expensive than
  Rytov; meant for nanoparticle boxes and small sets.

`ewald=neg` (default) is the sign of specter's default and of data simulated with it: the beam enters through the
map's first `z` section, and a feature at $+z$ of the box centre images as if at larger underfocus. If the sign of your data is unknown,
reconstruct with both and compare their half-map FSC (Fourier shell correlation) beyond the curvature limit; the wrong sign is clearly worse.

## Running

```sh
simple_exec prg=reconstruct3D_wave projfile=my_proj.simple \
  wave_model=rytov ewald=neg total_dose=40 \
  mskdiam=320 pgrp=c1 nthr=24
```

Required: `projfile` (particles with poses, states, CTF parameters `dfx`, `dfy`, `angast`, `phshift`, `kv`, `cs`,
`fraca`), `total_dose`, `pgrp`, `mskdiam`.

- `total_dose`: the exposure in electrons per square angstrom. Its square root times the pixel size is the gain
  that links SIMPLE's noise-normalised particles to the relative intensity the wave models predict. The nonlinear
  models need the potential in absolute units (volts), so this is not optional.
- The misfit weights every frequency alike: the particles are normalised to unit background noise, and the
  program reads no noise spectra. `objfun` does not change the solve.
- `maxits` (default 4): nonlinear conjugate-gradient iterations per half, one pass over its particles each.
- `mskfile` supplies a fixed real-space support for the flat PCG start, ML replay, and wave solve.
  The default is the `mskdiam` sphere. This command accepts only `automsk=no`.
- `box_crop`: reconstruct at a Fourier-cropped box, as in `reconstruct3D`.
- `maxits_rec`, `maxits_ml`: the flat start solve, as for `reconstruct3D`.
- `tau` (default 1) scales the signal-to-noise ratio used by both priors. A higher value weakens regularization.
  `hp` sets the high-pass cutoff for the flat PCG prior.
- `winsz` (default 1.5): the Kaiser-Bessel window of the operator's lattice; 3 gives seven taps and ten times
  smaller interpolation errors at about 1.4 times the run time. The default is far below a particle's noise.

`nparts` is refused: distributed execution comes when the wave models join `reconstruct3D` and `refine3D`.

## What it does

For every state:

1. The particles are read once into memory when they fit (the log reports `particle buffer: filled`); otherwise
   every pass reads them from the stacks. The even and odd halves are the project's.
2. Flat PCG (preconditioned conjugate gradients) reconstructs each half. The FSC of the two maps sets the
   per-shell PCG prior. The regularised flat starts are written as `recvol_stateNN_even_flat.mrc` and
   `_odd_flat.mrc`.
3. The wave solve uses the FSC of the prior-free PCG pair for its half-map SSNR. It averages five adjacent
   shells and copies shell 1's estimate to DC. Curvature probes at each regularised start set the
   absolute scale of the Fourier prior and preconditioner. Nonlinear conjugate gradients solve for
   the potential in volts on the fixed real-space support.
4. The maps are written at the scale of `reconstruct3D` maps, so the two compare directly.

## Outputs

In the new numbered execution directory (`mkdir=yes` by default):

| File | Contents |
| --- | --- |
| `recvol_stateNN.mrc` | the mean of the regularised halves |
| `recvol_stateNN_even.mrc`, `_odd.mrc` | the regularised half maps |
| `recvol_stateNN_even_unfil.mrc`, `_odd_unfil.mrc` | the half maps with the Wiener filter undone inside the Nyquist sphere and the corners zeroed before support is reapplied |
| `recvol_stateNN_even_flat.mrc`, `_odd_flat.mrc` | the regularised flat starts |
| `fsc_stateNN.bin`, `RESOLUTION_STATENN` | the FSC of the unfiltered pair |
| `reconstruct3D_wave_stateNN_<half>_diagnostics.txt` | model, gains, run seed, shell FSC and effective SSNR, band and low-shell curvatures, evaluation counts, calibration time and solver history |

Set `SIMPLE_SEED` to replay the particle subsets and Fourier probes. The run log warns when a half accepts
zero wave steps and the published half is the flat start.

The merged map and the FSC are registered in the project's output segment. The particles' records are not changed.

The log prints `GAIN FROM DOSE` and `GAIN FITTED` per half. The fitted gain is the scale the data prefer for the
nonlinear part of the image; it is reported, never used. Within a few percent of the dose's gain the scale link is
sound. Well below it, the particles' noise normalisation saw signal in the background (a box with little margin
at high defocus) or the dose is not the dose of the images (dose-weighted sums); the nonlinear terms are then
scaled wrongly by that factor. For first Born the fitted value is not a gain and can be ignored.

## What to expect

The following simulations used a prior derived from the flat operator. The current wave solver
calibrates its prior using wave-model curvature, so the results can differ.

- An ordinary protein at 300 kV, 1 A pixels: every model agrees with the flat map; Rytov is slightly ahead
  (truth FSC 0.762 against 0.733 between 3 and 2 A).
- A 300 A ribosome at 100 kV, where the curvature limits the map beyond 4.7 A: Rytov with the data's sign raises
  the truth FSC between 3 and 2.4 A from 0.66 (flat) to 0.81; the wrong sign drops it to 0.21.
- A Pt nanoparticle at 300 kV: Rytov and multislice place the atoms more accurately than the flat map (0.029 against
  0.035 A error) and partly repair the band near the particle's own curvature limit (about 1 A).

With the flat-operator prior, the 4,000-particle ribosome took about 9 minutes for Rytov and
1.5 minutes for flat PCG on 24 threads. The 2,000-particle Pt multislice reconstruction at box
size 160 took 90 minutes on 12 threads. These timings exclude wave-curvature calibration.

With a box of at least 90 and 1,000 particles per half, calibration evaluates particle curvature
25,344 times per half (99 probes of 256 particles), the equivalent of 25.3 passes by particle count.
Four iterations without backtracking use five full objective evaluations plus four subset curvatures
and four subset line searches. Their per-particle costs differ. The calibration costs most for small
multislice datasets because each particle's tangent calculation propagates through the volume.

A flat model can lose signal beyond the Ewald limit. A low flat FSC strengthens the wave prior
over the five-shell averaging window. If the flat FSC stays low throughout a recoverable band, the
whole band receives a strong penalty. Inspect the shell SSNR alongside the curvature and truth FSC
where a reference is available.

# The species-agnostic atomic density model

Source checked 2026-12-03. The design record, the rulings and the measurements behind each choice are in
[the density model note](https://github.com/hael/SIMPLE/blob/master/doc/implementation_notes/completed/atomic_density_model.md) and
[the band-limited kernel plan](https://github.com/hael/SIMPLE/blob/master/doc/implementation_notes/planned/band_limited_atomic_kernels.md).

## Problem

A SINGLE reconstruction is an atomic-resolution 3D map of one nanoparticle, often one time point of a liquid-cell
trajectory. From the map alone we want every atom's position, its integrated intensity and the width of its
density (an isotropic B factor). The aim is a model in which two atoms with the same characteristics come out the
same, so that a difference between two atoms can be read as a difference between the atoms. Whether that
difference is a different element, a partly occupied site or a more mobile surface atom is a later question for
the chemist, so the model takes no element as input.

Three facts of the data shape the model:

- **The map is the measurement.** Half maps are often unavailable, and the code must accept maps reconstructed
  elsewhere. Every parameter is fitted to the one map.
- **The map is band-limited and band-passed.** Image normalisation, the reconstruction and the detector suppress
  the low spatial frequencies and cut off the high ones. Every atom therefore sits in a negative well, and in the
  interior of a particle the wells of up to twelve neighbours overlap.
- **A Gaussian fitted to each atom of such a map invents structure.** On a particle rendered with one B for every
  atom, per-atom Gaussians with the neighbours subtracted report a core-to-surface B rise of 4.4 Å², because the
  interior atoms sit in deeper overlapping wells than the surface atoms.

## Model

The map as read is modelled as

$$
m(\mathbf x) = b(\mathbf x) + \sum_i I_i\,K_T(\mathbf x - \mathbf r_i; B_i) + n(\mathbf x)
$$

$$
K(r;B) = \left(\frac{4\pi}{B}\right)^{3/2} e^{-4\pi^2 r^2/B},
\qquad
K_T(r;B) = \mathcal F^{-1}\!\left[T(s)\,e^{-Bs^2/4}\right](r)
= 4\pi\int_0^\infty s^2\,T(s)\,e^{-Bs^2/4}\,\frac{\sin 2\pi s r}{2\pi s r}\,ds
$$

$K$ is the unit-integral Gaussian.

Each atom $i$ has a position $\mathbf r_i$, an integrated intensity $I_i \ge 0$ and a width $B_i$ (Å²; per axis a
Gaussian of variance $B/8\pi^2$), with $s$ in cycles per Å. $T(s)$ is the radial transfer of the map: what
the imaging and the reconstruction did to an atom at frequency `s`. It is one curve for the whole map, measured
on the map (below). $b(\mathbf x)$ is a smooth background and $n(\mathbf x)$ noise of standard deviation $\sigma_n$.

$K_T$ is the atom of this map: the transform of a Gaussian seen through $T$. It has a positive core and, where `T`
suppresses the low frequencies, a negative ring. Through the transfer measured on a real Pt map the ring has its
minimum, about -9 % of the peak, at 1.8-2.0 Å, and the atom falls below 1 % of its peak by about 3 Å. The overlap of
neighbouring rings is therefore part of the model, not a property of the atoms. With $T = 1$ the atom is the plain
Gaussian $K$.

**One model.** The rendered model of the map, the `_FIT.mrc` product, is $\sum_i I_i K_T(\mathbf x - \mathbf r_i; B_i)$. The
background is a nuisance term of the fit and is left out of it. The same atoms are the next round's reference in
`autorefine3D_nano` and the kernels of the [atomicity prior](atomicity_prior.md).

**What the map can and cannot fix.** The map determines $I\,e^{-Bs^2/4}\,T(s)$ and nothing else, so the triple
$(T, I, B)$ is fixed only up to

$$
T(s) \to \frac{T(s)}{c\,e^{g s^2}},\qquad I \to c\,I,\qquad B \to B - 4g.
$$

The fit fixes that freedom by a convention, the gauge: $T$ has unit scale and no Gaussian tilt over 3.1-2.0 Å,
where the pooled transfer of 66 real Pt maps is close to one. Absolute $I$ and $B$ are therefore numbers in the
gauge. Differences between atoms of one map, $\ln I_i - \ln I_j$ and $B_i - B_j$, are not touched by it, and they
are what the model is for.

**Structure across the particle.** The atoms of one particle share a coordination-dependent profile. With $c_i$
the number of neighbours within 1.267 nearest-neighbour distances $d_{NN}$ (the close-packed shell),

$$
\begin{aligned}
\ln I_i &= \ln S + \beta\,(c_i - 12) + e_i, & e_i &\sim \mathcal N\!\left(0, \tau_I(c_i)^2\right)\\
\ln B_i &= \ln B_p + \gamma\,(12 - c_i) + f_i, & f_i &\sim \mathcal N\!\left(0, \tau_B^2\right)
\end{aligned}
$$

$\beta$ is the fractional loss of intensity per missing neighbour, $\gamma$ the width rise towards the surface, and
$\tau_I(c)$ the spread of intensities at coordination $c$. The width profile serves as the prior of a weak atom's
width, whose own density rarely determines it.

**Why no element enters.** An element's atom is $f_Z(s)$, its electron scattering factor, in place of the Gaussian
form. Through the band of a real map the shapes of $f_Z$ differ only slightly, and one Gaussian with a free
intensity and width absorbs the difference: through the pooled transfer of the 66 Pt maps, one Gaussian reproduces
C, Al, Fe, Ni, Se, Pd, Cd, Pt and Au within 0.8-3.5 % of each atom's in-band signal (computed from the
five-Gaussian scattering factors of Peng et al., 1996). Elements land at different points of $(I, B)$. Relative
to Pt, for an isolated atom in white noise:

| Atom | Au | Cd | Pd | Se | Fe | Ni | Al | C |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| $I/I_{\mathrm{Pt}}$ | 0.99 | 0.81 | 0.73 | 0.67 | 0.59 | 0.56 | 0.47 | 0.24 |
| $B - B_{\mathrm{Pt}}$ (Å²) | -0.3 | +1.1 | -0.5 | +2.5 | +3.4 | +2.5 | +8.6 | +3.2 |

Two numbers per atom therefore carry what the map says about the atom. Pt and Au coincide, and a partly occupied
Pt site lies near a Ni atom: the map cannot separate those, and the model does not pretend to.

## Algorithm

`detect_atoms` runs four steps on one map.

**1. Detection.** The map is correlated with a pseudo-atom template (a Gaussian of B = 13.9 Å²) and binarised at the
threshold whose connected components, rendered as template atoms, correlate best with the map. The components'
centres are the first atoms; $d_{NN}$ is their median nearest-neighbour distance, and every length scale below is a
fraction of it. Small components are dropped, merged atoms are split by a correlation test, and poorly connected
outer atoms are pruned by their contact score. These are the strong atoms.

**2. Provisional fit and recovery of weak atoms.** The strong atoms are fitted (step 3) with $T = 1$. The residual
$m - b - \text{model}$ is filtered with the template and standardised to a z-map over the voxels where only noise can be.
Its local maxima are candidate atoms. The threshold $k_A$ is calibrated from the counts of noise maxima above 2.5,
3 and 3.5 in the noise voxels, so that 0.2 false atoms are expected over the particle. A second stage searches one
unit lower, $k_B = k_A - 1$, but accepts a candidate only where at least three atoms already found lie within
$1.15\,d_{NN}$. Candidates closer than $0.7\,d_{NN}$ ($0.85\,d_{NN}$ in the second stage) to an atom are refused. Each
accepted candidate is fitted on the residual, and the levels repeat until nothing is added. The weak atoms are
pruned by contacts with strong atoms only. Every atom, strong or weak, is then the same five parameters; the label
records how it was found and enters no equation.

**3. The fit at a fixed transfer.** Three sweeps over the atoms, each followed by the profiles. For atom $i$, the
data are the residual within $d_{NN}/2$ of the atom with the atom's own contribution added back (exactly, including
its share of the transfer's ring). The atom moves to the centroid of that positive residual, at most $0.35\,d_{NN}$
from where it started. Then, with $y$ the data and $k_B = K_T(\cdot - \mathbf r_i; B)$ on the sphere,

$$
I_i(B) = \max\!\left(0, \frac{\langle y, k_B\rangle}{\langle k_B, k_B\rangle}\right),
\qquad
B_i = \arg\min_B \frac{\lVert y - I_i(B)\,k_B\rVert^2}{\sigma_n^2} + \left(\frac{\ln B - \mu_i}{s_i}\right)^2 .
$$

The intensity is the non-negative least-squares amplitude in closed form. $\ln B$ is searched on a 40-point grid
over 1-400 Å², refined by golden section to 0.3 %. The prior's mean $\mu_i = \ln B_p + \gamma(12 - c_i)$ and spread
$s_i = \max(\tau_B, 0.1)$ come from the width profile, or from a start width before there is one. A sweep is
Gauss-Seidel: atoms are binned into cells larger than twice a fit's reach and coloured by the parity of the cell
indices. The cells of one colour are fitted in parallel against the fields as they stand, and the atoms within a
cell one after another with the changes of the earlier ones applied. The result does not depend on the thread
count. After each sweep the background is refitted as the residual smoothed with a Gaussian of standard deviation
$d_{NN}$, the coordination is recounted, and the profiles are refitted by weighted regression over the atoms with
$I$ above ten times its noise, with $\tau_I$ measured in coordination bins of at least 20 atoms.

**4. The transfer, measured in rounds.** From the complete model $S = \sum_i I_i K(\mathbf x - \mathbf r_i; B_i)$ (the atoms before
the transfer),

$$
T(s) = \frac{\sum_{\mathbf k \in s} \operatorname{Re}\!\left(M(\mathbf k)\,\overline{S(\mathbf k)}\right)}{\sum_{\mathbf k \in s} \lvert S(\mathbf k)\rvert^2}
$$

over Fourier shells of 0.02 Å⁻¹, $M$ the map's transform. The curve is smoothed by a three-shell running median and
held at its last reliable value beyond the shells where the atoms carry less than 1 % of their peak power. Then it
is gauged: $\ln T = \ln c + g s^2$ is fitted over the reliable shells of 3.1-2.0 Å, weighted by the atoms' power, and
divided out ($I \to cI$, $B \to B - 4g$). A round measures $T$ this way, holds it, and refits the atoms to
convergence (step 3). Rounds stop when the curve changes by 0.01 or less over the reliable shells, six at most. The
last round is kept unless its residual over the noise is more than 0.1 % above the best round's.

The provisional fit of step 2 is deliberately not seen through a measured transfer. A transfer measured on the
strong atoms alone absorbs, at the lattice frequencies, the density of atoms not yet found, and the recovery then
loses them. The transfer is measured only on the complete model.

**The atom through the transfer.** $K_T$ is a one-dimensional radial integral. It is tabulated as
$K_T = K - h$ with the ring

$$
h(r;B) = 4\pi\int_0^{s_{\max}} s^2\,e^{-Bs^2/4}\,\bigl(1 - T(s)\bigr)\,\frac{\sin 2\pi s r}{2\pi s r}\,ds
$$

and its derivative in $\ln B$, on a radial step of 0.1 voxel out to 16 Å and 161 widths log-spaced over 1-400 Å²,
interpolated bilinearly. The model is kept as two fields: the Gaussians $S$, drawn atom by atom out to five
standard deviations, and the ring field $H = \mathcal F^{-1}[\hat S\,(1 - T)]$, one transform each way. The model is $S - H$.

**Noise and errors.** $\sigma_n$ is the standard deviation of the residual in the empty region (farther than
$1.5\,d_{NN}$ from every atom), or, when the map fills its box, the robust spread of the residual between the atoms,
which is an upper bound. The intensity estimator is applied at about 1000 phantom sites in that region. Their
spread $s_{\mathrm{int}}$ gives the intensity noise, and its ratio to the white-noise prediction, $f_{\mathrm{corr}}$, measures the
correlation of the map's noise. Each atom's variances of $\ln I$ and $\ln B$ are the inverse Fisher information of
its fit, multiplied by $f_{\mathrm{corr}}$.

**The atomicity prior.** When a reconstruction is regularised by the model, the prior's kernels are the same atoms:
each column of $G$ is $K_T(\mathbf x - \mathbf r_i; B_i)/K(0; B_i)$, with the transfer of the run, cut where the atom falls below
1 % of its peak. The prior penalises $\lambda\bigl(x - G(G^{\mathsf T}G)^{-1}G^{\mathsf T}x\bigr)$, leaving every amplitude free ([the
atomicity prior](atomicity_prior.md)).

## Rationale and evidence

**Why the transfer is in the kernel.** On a particle rendered with one B through a known transfer, the fit through
that transfer reads a core-to-surface B rise of 0.5 Å² where per-atom Gaussians read 4.4 Å². What looked like
surface mobility was the overlap of the wells.

**Why the transfer is measured, not parametrised.** The two-parameter notch $1 - a\,e^{-B_h s^2/4}$ cannot express
the measured curves. Pooled over the 66 maps, the measured transfer is about 0.2 from 50 to 6 Å, 0.9 over the
lattice band of 3.3-2.0 Å, and 0.3 below 1.9 Å. Its shape recurs on every map, and its edge moves by about 1 Å
within a particle's time points.

**Why the transfer comes from the complete model.** A transfer estimated against an incomplete model absorbs the
missing atoms' density: on a real Pt map the fitted B rise came out 3.0, 7.8 or 15.8 Å² depending only on which
surface sites the model held. The recovery runs first, and the measurement uses every atom found.

**The fit to experimental maps.** On 66 reconstructions of 15 Pt particles, every map was scored inside the
envelope of its atoms (within one $d_{NN}$ of any atom), each render given one scale and one offset. The old
approach, identical Pt atoms at the earlier model's sites without a transfer, gives a median correlation of 0.734
and a residual of 2.06 noise units. The model gives 0.907 and 1.32, and is better on all 66 maps. The transfer
carries most of the gain: identical atoms through it give 0.892. The per-atom intensities and widths add the rest,
mostly at 5-3.3 Å (correlation 0.37 to 0.54); rendered without the transfer they score below identical atoms. The
model fitted at the earlier sites gives 0.899, so the gain is the model's rather than the detection's.

**Limits.**
- The model has more free numbers than an identical-atom render, so the fit shows that it describes the maps, not
  that it predicts them. Prediction is judged on held-out data, such as multi-species particles with an
  independently known composition.
- The residual stays above the noise (median 1.32), so the model is not complete. Partly occupied surface sites
  are the first suspects.
- The measured transfer is weakest beyond 5 Å, where the atoms carry little power, and the fitted background
  absorbs what it misses there.
- In the gauge, absolute $I$ and $B$ are conventions. Only differences within a map are claimed.
- At low coordination, a lower occupancy, a lighter element and a larger B are close to degenerate through the band
  (see the table above). The coordination profile and the per-atom variances are the error bars of any reading.

## References

- Peng, L.-M., Ren, G., Dudarev, S. L. & Whelan, M. J. (1996). Robust parameterization of elastic and absorptive
  electron atomic scattering factors. *Acta Cryst.* A52, 257-276.
  [doi:10.1107/S0108767395014371](https://doi.org/10.1107/S0108767395014371)
- Rullgård, H., Öfverstedt, L.-G., Masich, S., Daneholt, B. & Öktem, O. (2011). Simulation of transmission electron
  microscope images of biological specimens. *J. Microsc.* 243, 234-256. The electrostatic potential from the
  five-Gaussian factors, as SIMPLE's simulators render it.
- Kirkland, E. J. (2010). *Advanced Computing in Electron Microscopy*, 2nd ed. Springer. Atomic potentials and
  Debye-Waller factors in electron scattering.
- Urzhumtsev, A. & Lunin, V. Y. (2022). *IUCrJ* 9(6): atoms in resolution-limited maps.
  [journals.iucr.org/m/issues/2022/06/00/tf5001](https://journals.iucr.org/m/issues/2022/06/00/tf5001/)
- Park, J. et al. (2015). 3D structure of individual nanocrystals in solution by electron microscopy. *Science*
  349, 290-295. The SINGLE approach.
- Kim, B. H. et al. (2020). Critical differences in 3D atomic structure of individual ligand-protected
  nanocrystals in solution. *Science* 368, 60-67.
- Yang, Y. et al. (2017). Deciphering chemical order/disorder and material properties at the single-atom level.
  *Nature* 542, 75-79. The FePt atomic electron tomography reconstruction used as a two-species test.

## Implementation

- [The density model](https://github.com/hael/SIMPLE/blob/master/src/main/nano/simple_nano_density.f90): `nano_density` (`sweep`, `fit_one`,
  `measure_transfer`, `fit_transfer_rounds`, `fit_profiles`, `noise_from_region`, `noise_from_residual`,
  `render_fit`), `transfer_kernels` (the `K_T` table), `fit_atom`, `regress_profile`, `read_transfer_tsv`.
- [Detection and the products](https://github.com/hael/SIMPLE/blob/master/src/main/nano/simple_nanoparticle.f90): `identify_atomic_pos`,
  `fit_density_model` (recovery, rounds, `_FIT.mrc`, `_RES.mrc`, `_atoms.csv`, `_model.txt`, `_transfer.tsv`).
- [The atomicity prior](https://github.com/hael/SIMPLE/blob/master/src/main/volume/simple_rec_atomic_prior.f90): the kernels through the transfer.
- [The loop](https://github.com/hael/SIMPLE/blob/master/src/main/commanders/single/single_commanders_nano3D.f90): `autorefine3D_nano`.
- Tests: `simple_test_exec test=unit_single suite=density`, `test=lib_single suite=density_particles`,
  `test=species_discovery`, `test=unit_reconstruction suite=atomic_prior`.

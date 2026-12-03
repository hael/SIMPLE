# Band-limited atomic kernels for SINGLE

**Proposed 2026-12-03.** The first milestone is a map-level experiment on the existing Pt/Ni
benchmark with known atomic sites. It must establish which part of the observed contrast comes from the
reconstruction before we interpret fitted species, occupancy, or B-factors. Record implementation decisions
and validation results in this note as the work proceeds.

## Contract

Fit a real-space map as a sum of element-specific electrostatic potential kernels passed through the same
effective transfer as the reconstructed map. Start with isotropic displacement and a shared radial transfer.
The fit runs after species-free atom detection, uses the reconstructed map as its observation, and compares
a supplied set of candidate elements. Half maps are optional sources of noise and repeatability
measurements.

The first delivery is a diagnostic fit at fixed detected coordinates. It reports which elements the measured
band supports, how much of the map residual remains around the cores and halos, and whether B and occupancy
are calibrated, relative, or unresolved. Site recovery, coordinate refinement, and promotion into
reconstruction feedback are later decisions informed by those results.

## Findings that drive the design

- The previous Pt analysis found a spurious surface-minus-core B rise of 4.4 Å² on a filtered uniform-B
  particle. Fitting a Pt kernel through the transfer gave a 0.5 Å² rise with all sites supplied. On the real
  particle, the inferred gradient changed substantially when the model included more surface sites.
  Learn the transfer from a complete known reference and hold it during the site fit.
  [Previous Pt analysis](../completed/atom_bfactor_model.md#1a-checks-of-2026-10-09-what-a-per-atom-fit-measures-on-a-filtered-map)
- The current density fit renders Gaussians through a radial transfer and fixes the transfer's gain and
  Gaussian slope by convention. Low-frequency suppression and band edges produce negative structure in that
  model. The current species fit infers classes from log intensity with a coordination correction. Element
  names on those classes are supplied by the caller.
  [Current density fit](../../../src/main/nano/simple_nano_density.f90),
  [current species fit](../../../src/main/nano/simple_atomic_species.f90)
- The 2026-12-02 Pt/Ni sweep on base `e966fb46e` completed 14 of 45 cases. The other 31 stopped before
  species fitting. All nine completed no-B cases rejected two classes. The five completed B-profile cases
  that accepted two classes recovered 12.4–40.7% of truth sites, gave Ni/Pt intensity ratios near
  0.001–0.002, and had at most 28.2% Ni recall even with symmetry-optimistic scoring. Use the existing local
  `tmp/nipt-reconstructed-sweep-20261201/results_e966fb46/{summary,site_scores}.tsv` to pick matched
  controls. The run used a campaign extension on that historical base. Recheck the selected cases on the
  implementation baseline before interpreting differences.

## Forward model

For a real, even radial transfer, use the three-dimensional inverse Fourier transform

$$
K_Z(r;B,T) =
4\pi\int_0^\infty s^2 T(s) f_Z^{(e)}(s)e^{-Bs^2/4}
\frac{\sin(2\pi sr)}{2\pi sr}\,ds.
$$

Use $s$ in cycles/Å, $r$ in Å, $B$ in Å², and the limiting sinc value of one at the origin. The predicted
map is a background plus the sum of $o_i K_{Z_i}(|\mathbf x-\mathbf r_i|;B_i,T)$. Put the shared
gain in $T$ and require $o_i$ to be nonnegative. Use a measured global contrast sign or a signed
frequency-dependent transfer. An isolated atom viewed through nonnegative Fourier weighting has a central
maximum. A signed line profile through known sites, compared with the **sum** of all neighbouring contributions,
distinguishes a core inside a halo from a minimum centred on the site. Apply the same map offset or DC
convention and, where applicable, the same real-space mask to the observed and predicted maps.

The first element basis is the neutral-atom Peng five-Gaussian table already used by SIMPLE. In this
frequency convention $f_Z^{(e)}(s)=\sum_j a_{Zj}\exp(-b_{Zj}s^2/4)$. Hence
$K_Z=\sum_j a_{Zj}K_T(r;B+b_{Zj})$, where $K_T=\mathcal F^{-1}[T\exp(-Bs^2/4)]$. Keep the relative scale of
the elemental factors and evaluate $B=0$ as the undisplaced case. Check units and factor-of-two conventions
against the published table before fixing the numerical fixtures.
[Peng et al.](https://doi.org/10.1107/S0108767395014371),
[Urzhumtsev and Lunin](https://journals.iucr.org/m/issues/2022/06/00/tf5001/)

The transfer and displacements have an exact ambiguity. Multiplying $T$ by $\exp(-\Delta B\,s^2/4)$ and
subtracting $\Delta B$ from every site B preserves the map prediction, within admissible B bounds. A scale
factor in $T$ can also be traded against all amplitudes. Calibrate those two quantities independently to
report physical-scale B and occupancy. Known Pt composition alone leaves the absolute B ambiguous. The
fitted B represents displacement over the reconstruction window, including unresolved disorder. If two
elemental profiles differ over the supported band only by a scale and a Gaussian slope, the fit must report
ambiguous species when occupancy and B can account for that difference.

## Phase 1 Transfer calibration with planted truth

1. **Select paired controls.** Use a uniform Pt particle, a reconstructed Pt/Ni case at one diameter and
   composition with zero and uniform nonzero B, and a case with a planted radial B rise. Start from the
   completed 20 Å, 25% Ni pair with B = 0 and 12.8 Å². Retain one upstream failure as a diagnostic. Freeze
   the sites, truth labels, B values, map lineage, and scoring alignment for each run. Estimate geometry
   from coordinates alone, with a label-independent tie rule for symmetry-equivalent mappings.
2. **Make three observations of the same truth.** Generate an independent direct-Fourier map on the
   experimental grid, the same truth under a known transfer with a low-frequency notch and high-frequency
   cutoff or taper, and a prior-free reconstruction from simulated views. Start the third arm at known poses
   with the production weights and map processing. Compare progressively with refined poses and the existing
   atomic-prior pipeline after the fixed-pose case is understood. Record grid, pixel size, dose and frame
   weighting, normalization, mask and sharpening. Save both the unblurred truth and the volume supplied
   to the view simulator so any simulator preblur can be measured separately. Score the published or
   regularized map as a separate observation with its own transfer.
3. **Measure the signed response.** Compare maps against a known-B complete element truth on the same grid.
   With a matched Fourier convention, estimate a shell slope as `sum(Re(M * conj(S))) / sum(abs(S)**2)` from
   map $M$ and reference $S$. Use independent noise or held-out reconstructions to mark supported shells,
   and group directions to check whether a radial transfer is adequate. Fit the experimental sites with the
   resulting calibrated curve held fixed. For unsupported shells, apply the recorded map support or taper.
   Use a prior-free unmasked product where available or model the mask explicitly. An FSC is useful for
   delimiting reliable support. Compare the signed core and halo, extrema, directionality, and weighted
   residuals on held-out maps. Record whether one transfer can be shared across particles or whether
   processing differences require separate calibrations.
4. **Separate fit errors from detection errors.** On each observation first fit at truth sites with fixed
   labels, then hide the labels at the same sites, then use the detected sites. Include a fixed-coordinate
   Gaussian-through-transfer baseline evaluated with comparable fit freedoms and the legacy intensity
   classifier on its normal inputs. Ablate missing light and surface sites deliberately to see how omissions
   change the residual and bias neighbouring estimates. Report both matched-site performance and all-truth
   site recall. A good fit on a small selected subset cannot establish end-to-end species recovery.

Advance the radial model when it reproduces the known-transfer controls and improves held-out reconstructed
core and halo residuals without inventing a B gradient. If it passes direct-map tests but fails
reconstructed maps, locate the first divergent processing stage. Direction-dependent residuals call for a 3D
transfer trial. If residuals depend on thickness, orientation, or the atomic environment after transfer and
missing-site checks, compare representative multislice simulations before treating the linear map model as
quantitative. [SINGLE reconstruction assumptions](https://escholarship.org/uc/item/73n3d75h)

## Phase 2 Map fitting in SINGLE

| Owner | Proposed work |
| --- | --- |
| [Element data](../../../src/defs/simple_defs_atoms.f90) and [atomic renderer](../../../src/main/nano/simple_atoms.f90) | Put the existing coefficient table behind one lookup shared by the renderer and the new fitter. Preserve the renderer's legacy blur, units, and outputs for its existing callers. Evaluate bare scattering factors for the new model, with reconstruction filtering supplied by the forward operator. Keep pseudo-atoms and compound selectors out of the elemental lookup. |
| [Atomic density numerics](../../../src/main/nano/simple_nano_density.f90) | Reuse the radial quadrature, tabulation, interpolation and rendering. Cover the full $B+b_{Zj}$ range, including small widths and values beyond the current pseudo-atom table. Tabulate derivatives with respect to B, including a one-sided check at zero. Share tables across sites and use whole-map FFTs for reference checks and residual refreshes. Use the same transfer, support, and coordinates for the local update and full-map prediction. Compare radial profiles, off-grid site rendering, and long-tail accumulation against a full-grid Fourier reference before choosing a truncation radius. |
| [Species fit](../../../src/main/nano/simple_atomic_species.f90) | Add a fixed-site element-fit path. Given a shared transfer, start from the current site list and subtract neighbouring contributions using the current joint model, updating the residual when an atom changes. For each candidate, profile the nonnegative amplitude and optimize B. Compare the residual on the same weighted voxels and with the same parameter freedoms. Use a shared or pooled B and report weakly constrained parameters when per-site B cannot be estimated. Compare evidence margins under noise and permitted transfer uncertainty. Count poorly resolved or ambiguous sites explicitly. |
| [Transfer input](../../../src/main/nano/simple_nanoparticle.f90) and [SINGLE atom UI](../../../src/main/ui/single/single_ui_atom.f90) | Share the radial table reader with the new path. Accept today's six leading columns and validate shell spacing, finite values and map-grid compatibility for the new fit. Record source map, pixel size, passband, polarity, normalization and calibration anchors with the transfer. A legacy table alone carries a relative calibration. Route options through the existing parameter registry and the [atoms commander](../../../src/main/commanders/simple/simple_commanders_atoms.f90). |

The initial invocation proposal is
`detect_atomic_species species_model=electron element=Pt,Ni transfer_tab=...` with the usual `vol1` and
`pdbfile` inputs. In this mode the list defines candidate elements and its order carries no intensity prior.
A candidate receives a site assignment only when its fit is distinguishable from the others. With one
supplied element, report a fit conditional on that element. Require at least one element for this mode.
The existing intensity-class mode continues through its current entry point. Review the switch and default
after the Phase 1 comparison.

With a background- and neighbour-subtracted local map `y` and fixed candidate kernel `k`, solve the weighted
amplitude as `max(0, dot(k, W*y) / dot(k, W*k))`. A zero or negligible denominator leaves the site
unresolved. Search B with zero as a valid endpoint. Apply the physical occupancy ceiling of one only on the
calibrated scale. Estimate noise weights from independent half-map differences where available, or from a
map noise region. Use repeated particles or simulations to check that the reported uncertainty reflects
correlated reconstruction noise.

Write diagnostic products under a separate stem such as `_element_fit` so they can be compared with existing
outputs. The per-site table should carry the input atom index, winning and runner-up candidates, decision or
ambiguity, fitted B and uncertainty, amplitude or occupancy and its calibration status, and the fit margin.
The run summary should identify the map and transfer, usable band, gain/B anchors, background convention,
counts by outcome, and held-out residuals where available. Write fitted and residual maps on the input grid
with the same mask and zero-level convention. Keep the established formats for `_ATMS.pdb`, `_atoms.csv`,
`_species.csv`, and atomic-prior inputs. Physical occupancy requires calibrated gain and a forward model on
the matching scale. In relative mode report an amplitude and its reference. A probability or interval needs
calibration against planted cases with known truth.

## Phase 3 Validation and adoption

| Level | Checks and decision |
| --- | --- |
| Kernel mathematics | Compare the radial implementation with the analytic 3D ball and shell transforms, including the centre, first zero and negative lobe. Test DC removal, inverted polarity, finite B derivatives, a tapered signed transfer, and near-zero and out-of-range widths. Use an independent discrete Fourier sum for a small off-grid multi-atom fixture. Assert local-update residuals agree with full rendering. Check that permuting candidate order leaves the decisions and ambiguity flags unchanged. |
| Known-transfer particle controls | At high SNR, target median absolute B error below 1 Å², an artificial surface-minus-core rise below 1 Å² on uniform truth, error below 1 Å² on the planted rise, and median absolute occupancy error below 0.05 where gain is calibrated. Include partially occupied Pt sites and labels with deliberately indistinguishable profiles as negatives. Include Pt/Ni and Pt/Al positives with fixed seeds. At truth sites on the identifiable high-SNR controls, target at least 90% Ni recall with a false Ni call rate of at most 2% on Pt. Add a forward-model mismatch check using an independent factor parameterization. These are proposed development targets. Derive any CI floors from a seed profile per test policy. |
| Prior-free reconstructions | Compare with the Gaussian baseline at matched sites and matched false-positive rate. Report Ni precision and recall, false Ni calls on Pt, call coverage, all-truth site recall, B bias and radial trend by element, and core/halo residuals by coordination and direction. Report failed runs in the denominator. Rerun the representative subset before expanding to the full 45-case campaign. Determine the passband, noise and B regimes where the elemental signal survives. |
| Real Pt and promotion | Fit a nominally pure Pt reference and held-out trajectories separately, splitting by particle or trajectory. Check the sign and residual around cores and at the surface, how often a competitor is called confidently, and whether relative B trends recur in matched half maps when available. Use the existing pure-Pt target of at least 95% of maps without an admissible spurious second class. Define a spurious population using the synthetic-control thresholds before opening the held-out maps. Real mixed-element accuracy needs an independently supported composition or site reference. Decide on default or reconstruction integration only after the synthetic and real controls are reviewed. |

Add focused assertions to the existing `unit_single` density/species and `lib_single` density-particle
sub-suites. Extend the existing `species_discovery` integration for the strong-signal and negative controls
after profiling. Run `single_atoms_stats` for Pt and the CdSe cases plus the `pdb2mrc` library regression
when moving coefficient data. Use the registered `single_workflow` alloy route for the reconstructed-map
comparison and verify any later atomic-prior changes independently. Build incrementally with
`make -C build -j<n>`, run `scripts/run_fast_gate.sh build`, and install after the gate. Exercise the
threaded fitter at one and multiple threads, and verify on Linux before changing defaults. Follow the
[test environment policy](../../policies/test_environment_policy.md) and
[compile-time policy](../../policies/compile_time_policy.md).

## Implementation decisions and validation record

- 2026-12-03. Plan drafted from the current source and the Pt/Ni campaign summaries. Proposed choices are a
  fixed-site radial prototype, a shared transfer held during the fit, prior-free maps for calibration, and
  diagnostic products before promotion.
- First implementation task. Reproduce the selected controls, save a signed transfer and matched core/halo
  residual summaries for each map stage, and record whether fixed truth sites recover B and species before
  changing detection, reconstruction, or defaults.

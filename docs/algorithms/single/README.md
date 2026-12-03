# SINGLE: atomic models of nanoparticles

SINGLE reconstructs individual nanoparticles at atomic resolution, often one time point of a liquid-cell
trajectory at a time, and builds an atomic model of each map. The reconstruction is the single-particle machinery of
the rest of this series. What SINGLE adds is an atomic model of the map, and the use of that model in the
reconstruction.

`autorefine3D_nano` alternates the two: a round of refinement and reconstruction, then the atomic model fitted to the
map. The model's map is the next round's reference, and on request its atoms regularise the next reconstruction.
Atom detection and resolution always use the prior-free map.

- [The species-agnostic atomic density model](atomic_density_model.md). Every atom a Gaussian of its own intensity
  and B factor, seen through the transfer measured on the map, with no element as input. The model that
  `detect_atoms` fits and that the rest of SINGLE uses.
- [The atomicity prior](atomicity_prior.md). The reconstruction regularised towards the span of the model's atoms,
  each with a free amplitude.

The species call (`detect_atomic_species`), which reads the model's per-atom intensities and widths, has no chapter
yet.

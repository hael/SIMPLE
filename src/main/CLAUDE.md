Place each Fortran module in its owning subsystem and its tester beside it.
Give each new subsystem a `CLAUDE.md` that imports its skill and a one-line `<folder>.inf` description.

- `params/` owns command lines and typed parameters. `builder/` constructs the project and toolboxes.
- `refine3D/` and `solve/` own the workflow controllers. `strategies/parallelization/` owns refinement iterations and convergence.
- `project/` owns the class-average work project. `image_processing/` owns particle-image simulation.

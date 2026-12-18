# Guides

These guides each take you through one task, from start to finish.

## Using SIMPLE

- [Quickstart](quickstart.md) — take the tutorial's dataset from its movies to its first 2D class
  averages.
- [How SIMPLE is developed](development_model.md) — why the installation follows `master`, and the
  checks every change passes.
- [Project workflows](project_workflows.md) — create and inspect projects,
  process images, select subsets, and exchange particle metadata with RELION.
- [Relocating project data](relocating_project_data.md) — update project paths
  after moving dataset files to new storage.
- [Processing heterogeneous data sets](process_heterogeneous_datasets.md) — find
  and separate the states of a data set that holds more than one.
- [Sorting class averages with the CNN](train_cavg_cnn.md) — train and run the
  network that sorts 2D class averages into junk and protein.
- [Memory estimator](memory_estimator.md) — estimate the memory a run needs.
- [Simulated validation workflows](simulated_workflows.md) — generate synthetic
  data and check processing results against known truth with `simple_test_exec`.
- [SLURM for beginners](slurm.md) and [SLURM job arrays](slurm_job_arrays.md) —
  run SIMPLE on a cluster.

## Developing SIMPLE

- [Setting up a machine with Claude Code](set_up_claude_code.md) — prepare a
  Linux box or a Mac on which Claude Code builds, tests and changes SIMPLE.
- [Debugging Fortran](debug_fortran.md) and [useful GDB commands](gdb.md) —
  find a crash or a wrong result in a debug build.
- [Useful Git commands](git.md) — the commands a contributor needs day to day.
- [The batch GUI](gui_onboarding.md) — where a new developer of the NICE batch
  GUI starts.

For a guided introduction using a specific dataset, follow the
[beta-galactosidase tutorial](../tutorials/betagal/index.md). For command inputs,
options, and outputs, use the [command reference](../reference/index.md).

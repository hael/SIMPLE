# SIMPLE

**Computational environment for electron microscopy methods development.**

SIMPLE is an open-source computational environment for
[electron microscopy methods development](https://doi.org/10.2139/ssrn.6234381),
spanning biological single-particle cryo-EM and nanoparticle imaging. Its shared
Fortran core provides reusable tools for image processing, simulation,
reconstruction, and structural analysis.

For cryo-EM, SIMPLE combines movie motion correction, CTF estimation, particle
picking, and reference-free 2D classification with
[probabilistic *ab initio* 3D reconstruction](https://doi.org/10.1107/S2059798325005686),
structural-state separation, and high-resolution refinement. Companion SINGLE
workflows support nanoparticle time-series processing, 3D reconstruction, and
atomic-structure analysis. CPU-based batch and
[streaming workflows](https://doi.org/10.1016/j.yjsbx.2020.100040) run on
workstations and HPC clusters, including automated processing during microscope
data acquisition.

## Start here

<div class="grid cards" markdown>

-   **Learn with a dataset**

    Follow the beta-galactosidase dataset from movies to a 3D map, with routes
    through particles and class averages.

    [Explore tutorials](tutorials/index.md)

-   **Work with your project**

    Create and inspect projects, select particle subsets, relocate data, and
    run simulated validation workflows.

    [Browse guides](guides/index.md)

-   **Find a command**

    Look up inputs, options, outputs, and limitations for simulation,
    reconstruction, and project-management commands.

    [Open command reference](reference/index.md)

-   **Develop methods**

    Explore the source code and find contributor onboarding, architecture,
    and design documentation.

    [Read developer documentation](https://github.com/hael/SIMPLE/blob/master/doc/for_developers/index.md)
    · [Browse source](https://github.com/hael/SIMPLE/tree/master/src)

</div>

## Project resources

- [Releases](https://github.com/hael/SIMPLE/releases) — published software releases.
- [Public unit tests](https://zenodo.org/records/18789533) — archived test resources on Zenodo.
- [Release notes](release_notes/index.md) — historical release announcements.

## License

SIMPLE is distributed under the
[GNU General Public License, version 3 or later](https://github.com/hael/SIMPLE/blob/master/LICENSE),
without any warranty, including the implied warranties of merchantability or
fitness for a particular purpose.

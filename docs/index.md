# SIMPLE-Cryo

<div class="home-logo" markdown>
![SIMPLE](assets/images/SIMPLE_logo.png){ width="640" }
</div>

<p class="home-tagline">From the microscope's movies to 3D maps and atomic models: single-particle cryo-EM and
nanoparticle electron microscopy in one open-source program.</p>

<figure class="figure-placeholder" style="--figure-width: 720px; --figure-ratio: 21 / 9" markdown>
<div class="figure-placeholder__box" markdown>:material-image-outline:</div>
<figcaption>Suggested image: a beta-galactosidase map determined by solve3D and rendered in ChimeraX, beside a strip
of the 2D class averages it was determined from; the tutorial's recorded run has both.</figcaption>
</figure>

These pages are for people who process electron microscopy data with SIMPLE, who review its methods, or who start to
contribute to it. SIMPLE is a computational environment for electron microscopy methods development whose shared
Fortran core does the image processing, the simulation, the reconstruction and the structural analysis of biological
single-particle cryo-EM and of nanoparticle imaging.

---

## Why SIMPLE?

<div class="grid cards" markdown>

-   :material-cube-outline:{ .lg .middle } **Maps without a reference**

    `solve2D` and `solve3D` determine class averages and 3D maps from the particles alone, by
    [probabilistic *ab initio* reconstruction](https://doi.org/10.1107/S2059798325005686) that goes from coarse to
    fine.

    [:octicons-arrow-right-24: Solve3D](algorithms/solve3d.md)

-   :material-timer-sand:{ .lg .middle } **Processing during collection**

    The [streaming workflows](https://doi.org/10.1016/j.yjsbx.2020.100040) correct, pick and classify while the
    microscope collects, so that a problem with the sample shows while there is time to act on it.

    [:octicons-arrow-right-24: Streaming](algorithms/streaming_pipeline.md)

-   :material-layers-triple-outline:{ .lg .middle } **States and flexibility**

    State refinement, reference-guided classification and flex PCA separate the discrete states and the continuous
    motions of a molecule that one map cannot describe.

    [:octicons-arrow-right-24: Heterogeneity analysis](algorithms/heterogeneity_analysis/README.md)

-   :material-atom:{ .lg .middle } **Nanoparticles, atom by atom**

    The companion [SINGLE](https://doi.org/10.1126/sciadv.abe6679) workflows reconstruct individual nanoparticles
    in solution from time series recorded in a graphene liquid cell, and build their atomic models.

    [:octicons-arrow-right-24: SINGLE](algorithms/single/README.md)

</div>

<figure class="figure-placeholder" style="--figure-width: 640px; --figure-ratio: 2 / 1" markdown>
<div class="figure-placeholder__box" markdown>:material-image-outline:</div>
<figcaption>Suggested image: a screenshot of the streaming interface in NICE during a session, with the micrographs
coming in, their CTF fits and the growing set of 2D class averages.</figcaption>
</figure>

The workflows run in batch on a workstation or an HPC cluster, from the command line or from NICE, SIMPLE's web
interface.

---

## Get started

<div class="grid cards" markdown>

-   :material-download:{ .lg .middle } **Installation**

    Build SIMPLE with one command, `pixi run build`, which brings its own compilers and libraries, or with those
    of your system.

    [:octicons-arrow-right-24: Install](installation.md)

-   :material-rocket-launch-outline:{ .lg .middle } **Quickstart**

    Take the tutorial's dataset from its movies to its first 2D class averages, and see where to go from there.

    [:octicons-arrow-right-24: Quickstart](guides/quickstart.md)

-   :material-school-outline:{ .lg .middle } **Tutorial**

    Follow beta-galactosidase from movies to a 3D map, through particles or through class averages.

    [:octicons-arrow-right-24: The tutorial](tutorials/betagal/index.md)

-   :material-source-branch:{ .lg .middle } **How SIMPLE is developed**

    Why the installation follows `master`, and the checks every change passes before it reaches you.

    [:octicons-arrow-right-24: The development model](guides/development_model.md)

</div>

---

## Go further

<div class="grid cards" markdown>

-   :material-book-open-variant:{ .lg .middle } **Guides**

    Work with projects and their data, separate heterogeneous data sets, estimate memory, and run on a cluster.

    [:octicons-arrow-right-24: User guide](guides/index.md)

-   :material-function-variant:{ .lg .middle } **Algorithms**

    The estimators behind every step, from motion correction to 3D refinement, for a reader who knows the field.

    [:octicons-arrow-right-24: Algorithms](algorithms/README.md)

-   :material-console:{ .lg .middle } **Command reference**

    The inputs, options, outputs and limits of the simulation, reconstruction and project commands.

    [:octicons-arrow-right-24: Reference](reference/index.md)

-   :material-code-braces:{ .lg .middle } **Develop SIMPLE**

    Set up a machine, debug Fortran, work with Git, and find your way into the source.

    [:octicons-arrow-right-24: Develop](guides/set_up_claude_code.md)
    · [:octicons-mark-github-16: Source](https://github.com/hael/SIMPLE-Cryo/tree/master/src)

</div>

---

## How SIMPLE is developed

SIMPLE is developed in `master` by continuous integration and delivery: every change is built and tested
automatically, and `master` is the version to install and to update by pulling it. [How SIMPLE is
developed](guides/development_model.md) describes the checks a change passes.

## Getting help

Every program describes its inputs with `simple_exec prg=<program> usage=yes`, and the
[command reference](reference/index.md), the [guides](guides/index.md) and the
[tutorial](tutorials/betagal/index.md) cover the common tasks. Questions about SIMPLE go to its developers through
the [repository on GitHub](https://github.com/hael/SIMPLE-Cryo). SIMPLE is developed by the Elmlund lab at the
National Institutes of Health with Susan Lea's lab at St. Jude Children's Research Hospital, and supported by the
Anthropic AI for Science program.

## License

SIMPLE is distributed under the
[GNU General Public License, version 3 or later](https://github.com/hael/SIMPLE-Cryo/blob/master/LICENSE),
without any warranty, including the implied warranties of merchantability or fitness for a particular purpose. The
public unit tests are archived on [Zenodo](https://zenodo.org/records/18789533), and the
[release notes](release_notes/index.md) keep the announcements of the earlier releases.

## References

- Probabilistic *ab initio* 3D reconstruction:
  [doi:10.1107/S2059798325005686](https://doi.org/10.1107/S2059798325005686)
- Streaming workflows during data acquisition:
  [doi:10.1016/j.yjsbx.2020.100040](https://doi.org/10.1016/j.yjsbx.2020.100040)
- SINGLE, atomic-resolution structures of individual nanocrystals by graphene liquid cell EM:
  [doi:10.1126/sciadv.abe6679](https://doi.org/10.1126/sciadv.abe6679)

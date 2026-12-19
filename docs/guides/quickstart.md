# Quickstart

This page is for someone who has just [installed SIMPLE](../installation.md) and wants a first result before reading
further. It takes the beta-galactosidase dataset of the [tutorial](../tutorials/betagal/index.md) from its movies to
its first 2D class averages, then shows where to go next. The commands are the tutorial's: this page says which of its
sections to follow and what each one produces.

## Check that SIMPLE runs

```shell
simple_exec prg=list
simple_exec prg=solve2D usage=yes
```

Every SIMPLE program is run the same way, `simple_exec prg=<program>` followed by `key=value` arguments, and
`usage=yes` lists the inputs a program takes. If your shell cannot find `simple_exec`, run
`source build-pixi/add2.bashrc` from the checkout for a Pixi installation or `source build/add2.bashrc`
for a default build without Pixi.

## Get the data

The tutorial uses the 24-movie beta-galactosidase subset that the
[RELION tutorial](https://relion.readthedocs.io/en/latest/SPA_tutorial/Introduction.html) distributes as
`relion30_tutorial_data.tar`, with the gain reference of its camera, and the map
[EMD-6840](https://www.ebi.ac.uk/emdb/EMD-6840), from which SIMPLE makes templates to pick particles with.
Download both and unpack them where you have a few gigabytes of room.

## From movies to class averages

Each step is one block of commands in the tutorial, run from the working folder it sets up:

1. [Prepare the data and the working folder](../tutorials/betagal/index.md#1-prepare-the-data-and-working-directory):
   point three variables at the movies, the gain and the map, and list the movies in a file.
2. [Create a project and import the movies](../tutorials/betagal/index.md#2-create-a-project-and-import-the-movies):
   `new_project` makes the project file that every later step reads and extends, and `import_movies` adds the
   movies with the microscope's settings.
3. [Correct the motion and estimate the CTF](../tutorials/betagal/index.md#3-correct-movie-motion-and-estimate-the-ctf):
   `preprocess` turns each movie into a motion-corrected micrograph and fits its contrast transfer function.
4. [Prepare the picking references](../tutorials/betagal/index.md#4-prepare-references-for-particle-picking):
   `scale` and `reproject` turn the EMD-6840 map into 2D templates at the processing sampling.
5. [Pick and extract the particles](../tutorials/betagal/index.md#5-pick-and-extract-particles): `pick` finds the
   particles and `extract` cuts them out of the micrographs into boxes.
6. [Determine the 2D class averages](../tutorials/betagal/index.md#6-determine-2d-class-averages): `solve2D` sorts the
   particles into classes and averages each class, without a reference. These class averages are the first result.

<figure class="figure-placeholder" style="--figure-width: 600px; --figure-ratio: 16 / 9" markdown>
<div class="figure-placeholder__box" markdown>:material-image-outline:</div>
<figcaption>Suggested image: the beta-galactosidase class averages that solve2D gives in the last step, a grid of
the clearest views, side and top, from the tutorial's recorded run.</figcaption>
</figure>

## Where next

- A 3D map: the tutorial goes on to [select the good classes](../tutorials/betagal/index.md#7-select-useful-classes-and-their-particles)
  and to [determine a 3D map from their particles](../tutorials/betagal/index.md#8-determine-a-3d-map-from-particles)
  with `solve3D`.
- Your own data: the tutorial's table of the dataset's settings lists what SIMPLE needs to know about any dataset,
  among them the pixel size, the voltage, the spherical aberration and the dose.
- A web interface: [NICE](../installation.md#nice-the-web-interface) runs the same workflows from a browser.
- A cluster: [SLURM for beginners](slurm.md) shows how to run SIMPLE under a scheduler.
- How the methods work: the [algorithms](../algorithms/README.md) describe each estimator, from motion correction to
  3D refinement.

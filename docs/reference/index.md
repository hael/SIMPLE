# Command reference

Look up a command's inputs, options, outputs, and limitations. For task-oriented
instructions, see the [Guides](../guides/index.md).

## Project management

- [update_project](update_project.md) — update project metadata and remap paths
  after relocating dataset files.

## Image simulation

- [reproject](reproject.md) — generate projection images from a volume.
- [simulate_movie](simulate_movie.md) — generate a movie and its aligned average
  micrograph from a projection stack.
- [simulate_particles](simulate_particles.md) — generate boxed particle images
  and their simulation metadata from a volume.
- [simulate_scattering](simulate_scattering.md) — simulate detector intensities
  under projection, first Born, Rytov, or multislice wave models.

## Wave-model reconstruction

- [reconstruct3D_wave](reconstruct3D_wave.md) — reconstruct half maps from
  oriented particles under a wave model of the image.

## Discover other commands

List the available programs and inspect a program's accepted inputs with:

```shell
simple_exec prg=list
simple_exec prg=reproject usage=yes
```

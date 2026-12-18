# How SIMPLE is developed

This page is for anyone who installs SIMPLE and wants to know which version they get, and for anyone who starts to
contribute. It explains why the instructions clone and pull `master`, and which checks every change passes before it
reaches you.

## One branch, built and tested all the time

SIMPLE is developed in one branch, `master`, by continuous integration and continuous delivery. Continuous
integration means that the developers merge their work into `master` in small, frequent steps, and that every change
is built and tested automatically. Continuous delivery means that `master` is kept ready to install at any moment.
There is no separate stable version that lags behind it.

We recommend that you clone `master` and update it by pulling `master`. That is how you get the latest developments.
Pulling `master` does not give you unfinished or untested code: every change has passed the checks below, and the
nightly runs show the next morning whether something broke.

There is no release branch now. One will be offered later; until then, `master` is the version to install.

## The checks a change passes

The *fast gate* is the set of checks that a build of SIMPLE runs before it installs anything: the static checks
of the sources, the instructions and these pages, which need no compiler, then the fast test suites, which are kept
to about a minute. `pixi run build` runs it, and so do the build scripts in the repository; a build whose gate fails
installs nothing. The developers run it before they push, and after a push GitHub runs the rest:

- On every push, to any branch, and on every pull request: the static checks, `scripts/check_tree.sh`.
- On every push to `master` that changes code: a Release build on Linux from a clean checkout, with the fast gate.
- Every night, on Linux and on macOS: the debug build and the build with the NICE web interface and its tests; then
  a Release build that runs the longer test suites, the library tests and the high-level workflow tests, which
  process simulated data from start to finish.

The README of the repository shows the nightly build and test runs as badges. It also links two series of runs on
real cryo-EM data, kept in a separate repository: restart comparisons, and benchmark datasets that are processed
end to end with their results published on a web page.

## Updating

From the checkout, with the [Pixi build](../installation.md#install-with-pixi):

```shell
git pull --ff-only
pixi run build
```

`git pull --ff-only` only moves your `master` forward to the developers' `master`. If you change SIMPLE yourself,
keep your changes on a branch of your own: the pull then never mixes the two. With the
[build without Pixi](../installation.md#build-without-pixi), rebuild as its
[update section](../installation.md#update-a-build-without-pixi) shows.

## Earlier releases

SIMPLE used to be published as numbered releases. Their announcements are kept in the
[release notes](../release_notes/index.md) as history; the instructions on these pages describe `master`.

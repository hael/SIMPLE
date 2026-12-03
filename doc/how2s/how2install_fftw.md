# Install FFTW

Use the maintained [FFTW installation instructions](../../docs/installation.md#fftw-installation)
for package-manager dependencies, a two-precision source build, and CMake search
paths. SIMPLE needs FFTW 3 development headers, double- and single-precision
libraries, and single-precision threading support.

The upstream [Unix installation manual](https://www.fftw.org/fftw3_doc/Installation-on-Unix.html)
describes `--enable-float`, `--enable-threads`, and `--enable-openmp`.

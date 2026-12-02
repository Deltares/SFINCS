# Running SFINCS

You can run sfincs using the `sfincs` command. It assumes the input file are in the current working directory. This assumes the sfincs executable is in your path and the corresponding libraries are in the library path (the directory containing the libraries should be in the `LD_LIBRARY_PATH` variable in linux, in `DYLD_LIBRARY_PATH` under OSX).

``` shell
    $ sfincs
```

You can also run sfincs using a docker container. For docker we have two versions, the cpu version (compiled with gfortran) and the gpu version (compiled with the nvidia hpc sdk).

``` shell
    $ docker pull deltares/sfincs-cpu
    $ docker run -v$(pwd):/data deltares/sfincs-cpu
```

If you are on a cluster that supports singularity, you can start sfincs using the singularity run command.

``` shell
    $ singularity run -B$(pwd):/data --nv docker://deltares/sfincs-gpu
```

# Building the linux version

Make sure you have the following tools installed:
- compiler (gnu fortran or intel for CPU only, nvidia HPC SDK for GPU version)
- autotools (autoconf, automake, libtool, m4, make, also collectively available as build-essentials in many linux distributions)

This is a short summary of the installation and building procedure. See the general INSTALL file for detailed instructions.

To prepare the source code directory for building you need to run autoreconf once like this:

```
    $ autoreconf -vif
```

At this point you should be able to build the software. Please consult `./configure --help` for extra options, such as compiler selection (`FC=gfortran`) and the install location (`--prefix`). If you change the compiler make sure you also specify the corresponding C compiler (for example CC=gcc FC=gfortran or CC=nvc FC=nvfortran). You might need to pass `--with-pic` or `--disable-shared` on certain platforms.

```
    $ ./configure
    $ make
```

OpenACC (GPU) support is off by default. To build the GPU version, use the NVIDIA HPC SDK, pass `--enable-openacc` and give the GPU target in `FCFLAGS`. Configure then adds the OpenACC flag (`-acc`) to the Fortran compile and link commands of SFINCS, leaves OpenMP off (the OpenACC and OpenMP directives cannot be compiled together) and reports `OpenACC: enabled (-acc)` at the end. For example, for compute capability 8.6:

```
    $ ./configure CC=nvc FC=nvfortran FCFLAGS="-fast -O3 -gpu=cc86 -DSIZEOF_PTRDIFF_T=999" --enable-openacc --disable-shared
    $ make
```

This should give you an sfincs executable in the src directory and a libsfincs.la that you can link to.
To install it into your system you can use make install.

```
    $ make install
```

The build records the source revision it was built from (`git describe --tags --always --dirty` of this source tree) and SFINCS writes it as `Source-Revision` to `sfincs.log` and to the netCDF output. Without git metadata (for example a release tarball, or a Docker build context without `.git`) the value is `unknown`. To set it yourself, set `SFINCS_GIT_REVISION` in the environment (or pass it to both `make` and `make install`, which check the value again):

```
    $ export SFINCS_GIT_REVISION=v2.5.0
    $ make
    $ make install
```

See the [autobook](https://www.sourceware.org/autobook/autobook/autobook_toc.html) for documentation on the build system.

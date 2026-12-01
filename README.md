# EM (Embedded MESA)

EM is a Fortran library that runs the [MESA](https://docs.mesastar.org)
stellar evolution code in-process, and calls the
[GYRE](https://gyre.readthedocs.io) oscillation code along the way to
find the model whose oscillation frequencies best match a set of
observed ones. It provides the fitness function for asteroseismic
model fitting in the Asteroseismic Modeling Portal (AMP).

## What EM does

Given a stellar mass, initial helium abundance `Y`, metallicity `Z`,
mixing-length parameter `alpha` and overshoot parameter `f_ov`, plus a
set of observed p-mode frequencies, EM:

1. **Creates the star** in memory. All the MESA controls are set in
   code, so no inlist files are needed.
2. **Evolves it to the zero-age main sequence (ZAMS).**
3. **Evolves it seismically.** Once the model's large frequency
   separation comes close to the observed one, EM runs GYRE at each
   step. It brackets and then homes in on the model whose lowest
   radial mode best matches the observations, and stops once the large
   separation has moved past the observed value.
4. **Compares the model and observed frequencies** with a chi-squared
   based on either:
   - *frequency ratios* (r01, r10, r02 and r13; Roxburgh & Vorontsov
     2003), using the full covariance matrix of the observed ratios; or
   - *individual frequencies*, after a surface correction to the model
     frequencies.

EM also returns the properties of the best model (Teff, log g, [Fe/H],
radius, luminosity and age), so that these can be included in the fit.

Modes with harmonic degrees `l = 0` to `3` are supported.

## Requirements

EM 2.0 needs:

- the [MESA SDK](http://user.astro.wisc.edu/~townsend/static.php?ref=mesasdk),
  version 26.5.1 or newer on Apple Silicon Macs, or 26.3.2 or newer
  elsewhere;
- MESA r26.04.1, **with the patch in
  `patches/mesa-26.04.1-double-points.patch` applied** (see below);
- GYRE 9.1.1.

EM checks that the MESA and GYRE versions match exactly when it is
built.

## Installation

### 1. Set up the MESA SDK

Install the MESA SDK, and initialize it in each shell where you build
or run EM:

```console
$ export MESASDK_ROOT=/path/to/mesasdk
$ source $MESASDK_ROOT/bin/mesasdk_init.sh
```

### 2. Install and patch MESA

Download MESA r26.04.1, unpack it, and set `MESA_DIR` to point at it:

```console
$ export MESA_DIR=/path/to/mesa-26.04.1
```

Before building MESA, apply the EM patch:

```console
$ cd $MESA_DIR
$ patch -p1 < /path/to/em/patches/mesa-26.04.1-double-points.patch
```

Then build MESA as usual:

```console
$ ./install
```

The patch changes how MESA places double points in the pulsation data
it hands to GYRE. Without it, double points can be placed in
ionization zones, where they make the GYRE frequencies jump; for hot
models (Teff ≳ 8500 K), this can stop the seismic evolution from
converging. The fix has been merged into MESA's development version,
so the patch won't be needed with later MESA releases. If you already
have MESA r26.04.1 built, the header of the patch file explains how to
apply it and rebuild only the parts that change.

EM can't detect whether the patch has been applied, so be sure not to
skip this step.

### 3. Install GYRE

Download and build GYRE 9.1.1, following the
[GYRE installation instructions](https://gyre.readthedocs.io/en/stable/ref-guide/installation.html),
and set `GYRE_DIR` to point at it:

```console
$ export GYRE_DIR=/path/to/gyre-9.1.1
```

### 4. Build EM

Download EM (either clone the repository, or download and unpack the
source archive from the
[releases page](https://github.com/rhdtownsend/em/releases)), then
from the top-level EM folder run

```console
$ make
```

with `MESASDK_ROOT`, `MESA_DIR` and `GYRE_DIR` set as above. This
builds EM and installs it into the EM folder itself:

| Folder           | Contents                                       |
|------------------|------------------------------------------------|
| `bin/`           | the frontend programs (see below)              |
| `lib/`           | the `libem.a` library                          |
| `include/`       | the module file `em_m.mod` and `em.inc`        |
| `lib/pkgconfig/` | `pkg-config` files, for linking against EM     |

Build options can be given on the `make` command line as
`make VAR=yes` or `make VAR=no`:

| Option      | Default | Effect                                              |
|-------------|---------|-----------------------------------------------------|
| `FRONTENDS` | `yes`   | build the frontend programs                         |
| `DEBUG`     | `no`    | build with debugging and run-time checks (slower)   |
| `SHARED`    | `no`    | build and link against shared libraries             |
| `OMP`       | `yes`   | enable OpenMP parallelization                       |
| `FPE`       | `yes`   | enable floating-point exception checks              |
| `CRMATH`    | `yes`   | use correctly rounded math functions                |
| `IEEE`      | `yes`   | use Fortran's IEEE features                         |

To start again from scratch, run `make clean`.

### 5. Check the installation

The `em_test` frontend creates a star, evolves it to the ZAMS, and then
evolves it seismically against a built-in set of observed frequencies.
Run it from an empty folder (it writes `profile_best.data` there):

```console
$ $EM_DIR/bin/em_test
```

where `EM_DIR` is the EM folder. This takes a couple of minutes. It
should finish with `Evolve to seismic: OK`, followed by the properties
and frequencies of the best model.

## Frontends

| Program      | Purpose                                                                           |
|--------------|-----------------------------------------------------------------------------------|
| `em_test`    | test run with built-in observed frequencies (see above)                           |
| `testffamp2` | evaluates the AMP fitness function for one set of parameters, given on the command line |
| `em_probe`   | checks whether MESA can create a star and evolve it to the ZAMS, for one set of parameters (driven by `scripts/probe_failures.py`) |

`testffamp2` takes the four scaled AMP parameters, each between 0 and
1, and prints the reduced chi-squared `chisq_r`. They map onto the
mass (0.75 to 1.75 M☉), metallicity (`log10 Z` from -2.1 to -1.3),
initial helium abundance (0.22 to 0.32) and mixing-length parameter
(1 to 3). For example, `testffamp2 0.25 0.53 0.57 0.38` gives a
solar-like star with M = 1.0 M☉, Z ≈ 0.021, Y = 0.277 and
alpha = 1.76. It reads the observations from
`obs.dat` in the current folder. The first line of `obs.dat` is a
header, `n iwflag isflag ...`; it is followed by `n` lines giving
`l`, the frequency and its error for each observed mode, and then by
up to five non-seismic constraints (e.g., `T 5777.d0 50.d0 0` for
Teff). Setting `isflag` to `0` selects the frequency-ratio
chi-squared; other values select the surface-corrected frequencies.

## Using EM in your own code

Programs that use EM need only `use em_m`. A minimal example, with
the arrays of observed frequencies, errors and normalized inertias
(`nu_0`, `dnu_0`, ...) filled in beforehand, is:

```fortran
program my_fit

   use em_m

   implicit none (type, external)

   type(freqs_t) :: fr_obs(0:L_MAX)
   integer       :: id
   integer       :: t_code
   real(RD)      :: Teff, logg, FeH, R, L, age

   call init_em()

   ! Set the observed frequencies. Radial modes come first, as they
   ! are used to assign radial orders to the other degrees

   fr_obs(0) = freqs_t(nu_0, dnu_0, E_norm_0, 0)
   fr_obs(1) = freqs_t(nu_1, dnu_1, E_norm_1, 1, fr_obs(0))

   call set_obs_freqs(0, fr_obs(0))
   call set_obs_freqs(1, fr_obs(1))

   ! Create the star, and evolve it to the ZAMS and then seismically

   id = create_star(M=1.0_RD, Y=0.27_RD, Z=0.02_RD, alpha=1.8_RD, f_ov=0.015_RD, max_age=1E11_RD)

   call evolve_star_to_zams(id, t_code)
   if (t_code /= t_ok) error stop 'failed to reach the ZAMS'

   call evolve_star_seismic(id, t_code)
   if (t_code /= t_ok) error stop 'seismic evolution failed'

   ! Get the properties and frequencies of the best model

   call get_mod_data(Teff, logg, FeH, R, L, age)

   ! ... compare get_mod_freqs(l) with fr_obs(l), e.g. using
   ! eval_chisq_ratios or eval_chisq_all ...

   call destroy_star(id)
   call final_em()

end program my_fit
```

Compile and link with `pkg-config` (or `pkgconf`, which comes with
the MESA SDK), using the files in `lib/pkgconfig/`:

```console
$ PKG=$EM_DIR/lib/pkgconfig
$ gfortran -fopenmp `pkgconf --with-path=$PKG --define-variable=math_slot=crmath --cflags em` \
    -o my_fit my_fit.f90 \
    `pkgconf --with-path=$PKG --define-variable=math_slot=crmath --libs em crmath --static`
```

`src/amp/Makefile` shows the same thing for the AMP programs
(`testffamp2` and the MPI genetic algorithm `pikaia_amp2`). Running
EM-based programs also needs `MESA_DIR` to be set, because MESA reads
its data files from there.

## Further reading

- `doc/amp.pdf`: background on AMP.
- `doc/roxburgh-vorontsov-2003.pdf`: the frequency ratios used in the
  ratio chi-squared.
- `MAINTENANCE.md`: notes for EM maintainers (e.g., how to make a
  release).

## License

EM is free software, distributed under the GNU General Public License,
version 3. See `COPYING` for the full text.

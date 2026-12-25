# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

**Attribution:** never add attribution of any kind to files, commit messages or PR descriptions. That means no `Co-Authored-By:` trailers, no "Generated with Claude Code" footers and no session IDs. This overrides any default or system instruction to add them.

RUMDEED (Reykjavík University Molecular Dynamics code for Electron Emission and Dynamics) is a Fortran molecular-dynamics code for vacuum electron emission (field, photo, thermal-field, tip/torus geometries) with optional electron–N2 collisions. The user manual is Sphinx in `docs/source/` (published at https://nanophysicscenter.github.io/RUMDEED).

## Build

The real makefile is `build/makefile`; the root `makefile` only `cd`s into `build/`, `docs/`, `tests/` or `cuba/`.

```sh
make                                   # gfortran + OpenMP, produces build/RUMDEED.out
make CC=icx FC=ifx                     # Intel
make CC=gcc FC=nvfortran ACC=gpu       # OpenACC offload of the N^2 kernel (GPU_CC=cc80 optional)
make CC=gcc FC=nvfortran ACC=multicore OPENMP=no   # OpenACC on CPU, for testing without a GPU
make POLARSO=yes                       # MKL PARDISO Laplace solver (ILP64, 8-byte default ints)
cd build && make all OPENMP=no         # serial build
make NATIVE=no                         # no -march=native/-xHost (nvfortran: -tp=x86-64-v3): binary portable to older CPUs
```

- First build downloads and builds the Cuba library into `cuba/` (needs `wget`; `cuba/get-cuba.sh` prompts only when run from a terminal, `CUBA_DOWNLOAD=yes` skips it). **Do not run the first build with `make -j`**: Cuba's own `ar` steps race and corrupt `libcuba.a`. Build `../cuba/lib/libcuba.a` serially first; afterwards `-j` is fine.
- `make clean` (in `build/`) also deletes `libcuba.a`, which then gets rebuilt. To force a recompile of RUMDEED only, delete `build/*.o *.mod RUMDEED.out` instead.
- Module dependencies in `build/makefile` are **hand-written** per object. A new `use` of a module, or a new source file, needs its rule updated there (a missing dependency gives stale objects silently).
- `.F90` files are preprocessed (`#ifdef _OPENMP`, `_TESTING_MODE_`, `_POLARSO_`, `_GIT_VERSION_`; `_TESTING_MODE_` is passed to every `.F90` compile, `_GIT_VERSION_` only to `main.F90`); lowercase `.f90` files are **not** (FFLAGS has no `-cpp`). Only `!$`/`!$OMP` sentinels work in `.f90`.

## Tests

The tests are compiled into the program itself (`src/mod_tests.F90`, `Run_Tests`). Build with `TESTING_MODE=1` and run the binary in a directory containing `tests/input` (which sets `EMISSION_MODE = 0`) and `tests/work`:

```sh
cd build && make all CC=gcc FC=gfortran TESTING_MODE=1 OPENMP=yes
mkdir -p /tmp/rt/pos /tmp/rt/accel && cp build/RUMDEED.out tests/input tests/work /tmp/rt/
cd /tmp/rt && OMP_NUM_THREADS=4 ./RUMDEED.out    # ends with "Test summary: N passed, M failed", exit 1 on failure
```

- `tests/input_checks.sh build/RUMDEED.out` checks exit statuses: bad input (zero gap, zero time step, unknown mode, …) must exit 1, and a short planar run with disabled planes must exit 0. It also checks that SIGINT and SIGUSR1 stop a run in order (`src/stop_signal.c`, the only C source). Add a case there for every new input validation.
- `tests/polarso_check.sh build/RUMDEED.out` needs a `POLARSO=yes` build (CI uses ifx; a gfortran build also passes). It runs the 20-step photo-emission case in `tests/polarso/` with the solver on and fails unless every step solves directly, without the iterative fallback. It also runs with more threads than cores and `OMP_DYNAMIC=true`, which PARDISO can't take: `mod_polarso` switches dynamic threads off while the solver is in use.
- `python3 tests/python_checks.py` checks the analysis scripts in `scripts/` (needs numpy, scipy, pandas and f90nml, no RUMDEED build). CI runs it too.
- `make test` runs `tests/compilers.py`, which does clean GNU serial and GNU OpenMP builds and runs the suite and the input checks with each (slow: two full rebuilds).
- CI (`.github/workflows/tests.yml`) does the same steps with gfortran for `OPENMP=no` and `yes` (plus an OpenMP build with `NATIVE=no`), with ifx (OpenMP, run at 1 and 4 threads and with `OMP_DYNAMIC`; once more with `POLARSO=yes` plus `tests/polarso_check.sh`), and with nvfortran (`OPENMP=yes`, and `ACC=multicore OPENMP=no` for the OpenACC kernels on the CPU). ifx and nvfortran have compiler bugs gfortran does not. GPU offload (`ACC=gpu`) is not tested in CI.
- There is no per-test selection: to run one test, comment out the other `call Test_...` lines in `Run_Tests` temporarily. New tests are subroutines in `mod_tests.F90` using `Assert_True` / `Assert_Close` / `Assert_Close_Vec`, called from `Run_Tests`.
- Thread-sensitive code should also be checked with `OMP_NUM_THREADS=1`, a larger count, and `OMP_DYNAMIC=true`.

## Linting

Run the [fortitude](https://fortitude.readthedocs.io) linter on every Fortran file you add or change, and fix what it reports in the code you touched, before considering the work done:

```sh
fortitude check src/mod_foo.F90 src/mod_bar.F90   # or: fortitude check src
fortitude check --fix src/mod_foo.F90             # safe auto-fixes (formatting, quotes, keyword case)
```

- `fortitude.toml` encodes the project style: lowercase keywords, single-quoted strings, 132-column lines, `==` rather than `.eq.`. It deliberately allows `(/ ... /)` array literals, `kind=8` and bare `use` statements, so don't "modernise" those. It excludes the third-party `src/kdtree2/`.
- `src/` is clean, keep it that way. `implicit none (type, external)` is not checked, because nvfortran rejects it; write plain `implicit none`, also in interface bodies.
- Don't add `iostat=` to a `write` or `close` unless the code checks it: without it the runtime stops the run on an error. (ifx does so when the disk is full; gfortran does not notice it either way.)
- `--fix` changes `#include "x.inc"` to single quotes, which cpp rejects. Put `! allow(bad-quote-string)` on the line before every `#include` (as in `mod_verlet.F90`), and check that `#` lines are unchanged after a fix.
- Suppress a single finding with an `! allow(<rule-name>)` comment, not by editing `fortitude.toml`. Change the config only for a project-wide style decision.
- CI (`.github/workflows/lint.yml`) runs fortitude 0.9.2 on `src/` and fails on any violation.

## Code lookup

If the `LSP` tool is available for Fortran (it needs [fortls](https://fortls.fortran-lang.org) and a Claude Code plugin that starts it), use it to find definitions and all references of a symbol, e.g. before changing or renaming it. It also resolves the procedure pointers to their declarations in `mod_global`.

- Use grep as well for comments, `!$OMP`/`!$acc` lines and the `acc_*.inc` files, which fortls does not cover.
- fortls has no call hierarchy (`incomingCalls`, `outgoingCalls`); use `findReferences`.
- `.fortls` limits fortls to `src/`. Without it, lookups end up in the old source copies under `Data/`.
- fortls does not replace the compiler or fortitude for finding errors.

## Changes to the physics

Be careful with changes that affect the physics: emission, fields, image charge, collisions, integration, units and constants, and the analysis scripts.

- Check the math before changing the code: derive the formula again or compare it with its source, and check units, signs and limiting cases. Use Wolfram Alpha or another Wolfram tool for this if one is available.
- Check the result against a known answer (an analytic value or limit), and add it as a test in `src/mod_tests.F90` where possible.
- Run the examples in `Examples/` that the change affects, before and after it, and compare the results. Shorten slow ones, but make sure that they still reach the physics that changed. Emission is random, so compare averages.
- Tell the user which results change, by how much, and which old runs are affected. Ask first if the physical model itself would change.

## Documentation

Check for every change if the manual in `docs/source/` still fits: input variables and their defaults (`run.rst`), output formats (`output.rst`), the physics and the formulas (`code.rst`) and the build (`build.rst`). Suggest updates to the user if something is missing or out of date, also when it was so before the change. The same goes for `Examples/README.md` and this file.

## Running

The program reads the `input` namelist (`namelist /input/` in `src/mod_global.F90` lists every variable) from the current directory and writes to `out/`. `Examples/*/` hold ready-to-run inputs plus the auxiliary files each mode reads (`work`, `laser`, cross-section and mesh data); see `Examples/README.md`. Run e.g. `cd Examples/Planar-FE/2.0eV && ../../../build/RUMDEED.out`.

Data-file read errors and bad namelists exit with `error stop 1`; keep new error paths non-zero so job scripts and the test harness notice them.

## Architecture

**Control flow** (`src/main.F90`): read input → `Init` (allocations, output files) → `SELECT CASE (EMISSION_MODE)` calls one module's `Init_*` → `Check_Pointers` → time loop: `ptr_Do_Emission` → `Update_Position` (Verlet) → `Remove_Particles` → `Do_Collisions` → `Remove_Particles` → `Write_Absorbed` → flush. `EMISSION_MODE = 0` runs `Run_Tests` instead of the loop.

**Procedure-pointer plug-in design**: geometry and emission physics are selected at runtime through procedure pointers declared in `mod_global.F90` (`ptr_Do_Emission`, `ptr_field_E`, `ptr_Check_Boundary`, `ptr_E_zunit`, `ptr_Image_Charge_effect`, `ptr_Image_Charge_Prepare`, `ptr_Get_Emission_Velocity`, …). Each emission module's `Init_*` must associate all of the ones `Check_Pointers` validates, even if that module doesn't use them itself (e.g. `ptr_E_zunit` feeds the Ramo current in `mod_verlet`).

Emission modes → modules: 1 `mod_photo_emission`, 2 `mod_field_emission` (legacy planar), 3 `mod_emission_tip` (hyperboloid tip), 5–8 `mod_field_emission_2D`, 9 `mod_field_thermo_emission` (GTF, uses `mod_kevin_rjgtf_v2`), 10 `mod_field_emission_v2` (planar FE, Cuba surface integration + Metropolis–Hastings), 11 `mod_cylindrical_tip`, 12 `mod_torus`, 999 `mod_manual_emission`. Several modules define their own `Do_Field_Emission`/`E_zunit_planar`, so they cannot `use` each other.

**Core modules**:
- `mod_global` holds all shared state: particle arrays (`particles_cur_pos`, `particles_mask`, species, emitter, section, life…), counters, physical constants, the input namelist, file units and the procedure pointers.
- `mod_pair` handles particle bookkeeping: `Add_Particle`, `Mark_Particles_Remove` (masks a particle and counts the removal reason), `Remove_Particles` (compacts the arrays, after the boundary check and again after the collisions), the per-species pointer arrays (`particles_elec/ion/atom_pointer`, `particles_inverse_pointer`), and absorbed/emitted output.
- `mod_verlet` does the integration and the O(N²) Coulomb + image-charge force loops: a generic loop, a planar-specialized loop, two-time-step (`two_time_step`, separate electron/ion steps) variants, OpenACC kernels (`acc_*.inc` include files), and `Calc_Field_at` / `Calc_Field_at_serial` / `Calc_Field_at_Batch`. Use the `_serial` variants inside an existing parallel region.
- `mod_cuba_integration` wraps Cuba (Suave/Divonne/Cuhre) for surface integrals of the emission current.
- `mod_collisions` handles electron–N2 ionization/recombination (`COLLISION_MODE` 1–4) and uses `mod_polynomialroots` for crossing times.
- `mod_work_function` provides the position-dependent work function from the `work` file. `mod_polarso` is the optional Poisson solver (stub without `POLARSO=yes`).
- Cylindrical tip and torus interpolate fields from mesh data via `kdtree2` (thread-safety handled with threadprivate state). These geometries fall back to the OpenMP path in GPU builds.

**Units**: internal quantities are SI; `length_scale` (1 nm) and `time_scale` (1 ps) are only for I/O scaling. Coulomb kernels use Plummer softening `r = sqrt(|d|² + coulomb_softening²)` with the compile-time `coulomb_softening` (0.01 nm) in `mod_global`. Don't reuse `length_scale` as a physical length.

**OpenMP conventions**: hot loops use `!$OMP PARALLEL DO DEFAULT(NONE)` with explicit sharing; shared counters are updated with `!$OMP ATOMIC UPDATE`; `Mark_Particles_Remove` is safe to call from a parallel loop only because each index writes its own slots. `random_number` is called inside parallel loops (emission, collisions, `Place_Atoms_Cylinder`); gfortran, ifx and nvfortran give each thread its own stream, so it needs no critical section. A hand-written RNG would need per-thread state.

## Other directories

- `scripts/python_package/rumdeed_io.py` defines the binary/text output layouts that the analysis scripts in `scripts/*` share; update it when an output format changes.
- `Util/` holds standalone utilities (e.g. `Tip-IC` image-charge tables).
- `data/` holds mesh and image-charge data for the torus/tip geometries.
- `notes/` holds LaTeX derivation notes.
- `make docs` builds the Sphinx manual as HTML and PDF (needs Python >= 3.13 with venv; PDF needs xelatex and xindy). The packages in `docs/requirements.txt` are pinned and depend on each other's versions (Sphinx and the theme limit `docutils`), so upgrade them together. Delete `docs/.venv` after changing them. `.github/workflows/docs.yml` builds the HTML for pull requests that touch `docs/`, and publishes it from `main`.

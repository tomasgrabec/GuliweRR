# Changelog

For users of the public GuliweRR release. `Unreleased` collects changes not yet in a tagged
release. Versioning (MAJOR.MINOR.PATCH, DOIs, the **Breaking** heading) is described in the
[README](../README.md#versioning).

Format: [Keep a Changelog](https://keepachangelog.com/) style (Breaking / Added / Changed / Fixed / Removed).

## [6.0.1] – 2026-12-09

### Added

- `GreenSolver.setup` and `GreenSetup` (MATLAB), `green_setup`, `green_component` and
  `green_gfull` (Julia): build the Green's-function setup for one structure and angle once, then
  evaluate it at many velocities. Callers that evaluate one velocity at a time (e.g. a peak
  refinement by `fminbnd` or golden section) run 16–28 % faster in MATLAB and about 2.5× in
  Julia; results are bitwise equal to the direct call.
- `examples/demos/`: three short MATLAB scripts for a first look (material and structure, a
  Cu(001) angular sweep, a NiTi film on MgO), each ending in a viewer; the README names the
  tutorials that explain each step.

### Changed

- `examples/caseStudies/` removed: the Cu(001) case study is covered by tutorials 02 and 03,
  and the NiTi-on-MgO film by demo 3 and tutorials 05–07.

- GuliwerrJ's linear-algebra library, by platform (`blasBackend()` reports the active one):
  - **Apple silicon**: Apple's Accelerate, as in 6.0.0.
  - **AMD, and Intel without MKL.jl**: OpenBLAS. Use **Julia 1.13.4 or newer**: the OpenBLAS
    bundled with Julia 1.13.0–1.13.3 takes one process-wide lock on every call, so threads
    stopped gaining at about 8. With the fixed OpenBLAS (0.3.30+1) threaded runs scale again:
    on a 44-core machine at 44 threads, Ritz sensitivities ran 4.1× and an inversion 3.5× faster.
    Worker processes were never affected. `using GuliwerrJ` now warns once when it finds the
    old OpenBLAS (`pitfallsJ.md` jNUM7).
  - **Intel**: Intel MKL, now chosen automatically when MKL.jl is installed in your environment
    (it is not a dependency; how to add it and measured gains in `quickStartJ.md`).
  - `GULIWERRJ_BLAS=openblas` or `=mkl` (any non-Apple CPU) overrides the choice.

- `Inv.elasticity` (MATLAB) / `elasticity` (Julia): the default `AnchorPolicy` is now `'fixed'`
  (was `'chained'`). Under `'chained'` a pseudo-surface-wave branch could drift onto a
  neighbouring near-degenerate mode during the fit and stay there while the fit looked
  converged (up to ~2.7 % off in C44 on exact Cu(001) data from a 5–10 % off start guess).
  Inversions that include pseudo-surface-wave points therefore give different, closer results;
  Rayleigh-only inversions are unchanged; a fit takes about 10 % longer. `'chained'` stays
  available. From a distant start guess, run a second pass from the first result
  (`pitfalls.md` OTH6, tutorial 9).
- GuliwerrJ is faster, with results unchanged to round-off:
  - faster Christoffel and Ritz matrix assembly (angular sweeps ~15 % faster, single Ritz
    solves up to 75 %);
  - Green's function: near-isotropic layers and cold starts use the Aberth root iteration
    instead of a companion-matrix eigensolve, and the layered kernel solves only the columns it
    needs (3–4-layer stacks 1.5–1.6× faster on one thread);
  - Ritz: the full-spectrum eigensolve uses LAPACK's divide-and-conquer driver (1.3–1.9×
    faster), and work arrays are reused, so multi-threaded sweeps run 1.2–1.4× faster.
- Documentation: the Julia-vs-MATLAB speed figures (README, Atlas, `matlabVsJuliaJ.md`) were
  re-measured: Julia is typically 2 to 7 times faster, up to about 16 times for a single
  Green's-function solve. `largeCalculationsJ.md` gained guidance on threads against
  processes, hyperthreading and Windows; `pitfallsJ.md` on BLAS libraries.
- Versioning (README): a MINOR release now means a new calculation type or new physics; fixes,
  speed-ups and convenience changes are PATCH releases. Every public release, patches included,
  is archived on Zenodo with its own DOI.

### Fixed

- `GreenSolver`: at a shear degeneracy along the surface (e.g. cubic [100] at √(c44/ρ)) with a
  very small damping η (below ~1e-8), G could be NaN or, in a film, wrong. Below η = 1e-5 a
  parallel pair of polarisations is now replaced by orthogonal ones (MATLAB and Julia); results
  at the default η are unchanged. `calc` warns once for η < 1e-7.
- Julia plots: a map drawn into a caller's axis no longer squashes the neighbouring panel with
  its colour bar; TeX labels are drawn as maths.
- Warnings marked "shown once per session" (e.g. the near-isotropic Green's-function notice)
  printed once per parallel worker in a parallel sweep; they now print once (MATLAB and Julia).
- Polar heatmaps (`plotPolarHeatmap`, and the polar view of `plotGreenMap`/`plotDispersionMap`):
  the wedge no longer extends half an angle step past the first and last angle; a sweep that
  goes round the full circle is still drawn as one closed disc. The outer angle labels are no
  longer cut off at the edge of the plot.
- Julia viewers: a field filled in by the viewer itself (default colour or axis range, mode,
  branch or kParRange number, structure editor values) now shows its value; it could stay
  blank although the value was set.
- Iso-frequency angular-sweep viewer, polar view: the angle and kParRange range fields now act
  there too, drawing only that wedge and annulus (kParRange stays the true radius); before, they
  were disabled (MATLAB) or ignored until the Cartesian view (Julia). `plotPolarHeatmap` and
  `plotDispersionMap` take the same crop as an optional argument (`angRange`/`radRange`,
  `polarRange`). In Julia, the colour range also applies in the polar view now.
- Sweep viewers: the wavelength (or wavevector) in the dropdowns and info panels reads `10000`,
  not `1e+04` (MATLAB) or `10000.0` (Julia); the same rule gives `12.5`, `0.0025`, `3500`. The
  structure builder shows the library entry (e.g. "Cu") for a layer that equals one, instead of
  "custom" (MATLAB, on loading a structure; Julia, on switching back to a layer). A loaded
  structure of two or more layers opens on "Full stack (Layered)" instead of "Single layer (HS)"
  (MATLAB).

## [6.0.0] – 2026-11-16

First public release of GuliweRR, together with its Julia version, `GuliwerrJ`.

### Added

- **Forward calculations** for anisotropic half-spaces, layered structures (one or more films on
  a substrate), and free plates: the Ritz–Rayleigh solver (surface and Lamb waves), the
  Green's-function solver (half-space and layered), and Christoffel bulk and limiting velocities.
- **Calculation types**: single direction, angular sweep, wavelength–angle and frequency–angle
  maps, and isofrequency scans; modal shapes; dispersion-branch tracking; zero-group-velocity
  points of free plates, with the group velocity perpendicular to k and a flag that tells a true
  ZGV point from a TGV wave (the Newton refinement is adapted from GEWtool's `ZGVNewtonBeta`,
  D. A. Kiefer, ISC licence; Kiefer, Plestenjak, Gravenkamp & Prada, JASA 153, 1386 (2023)).
- **Results**: plotting functions (`Vis`), interactive viewers for every calculation type (`Gui`,
  with axis ranges settable from a script), and saving and reloading of finished results
  (`Calc.saveResult`, `Gui.viewSaved`).
- **Sensitivities**: exact (Hellmann–Feynman) derivatives of the layered Ritz modes' velocities
  with respect to every layer's elastic constants, density and thickness, the angle and |k|
  (`RitzSolverSAW.ritzSensitivities`; new, interface may change).
- **Julia version** (`juliaPort/`): the same calculations, one to one, checked against MATLAB.
- **Experimental** — working and tested, but their results and interfaces may still change:
  - surface-wave classification (`'green'`, `'refined'`, `'ritz'`), which decides which spectral
    peaks count as surface waves. Its thresholds are checked against the measured maps
    published in Grabec et al. 2024 and the UTGS paper (arXiv:2510.10696), and there is no
    general agreement on this question for strongly anisotropic materials;
  - spot-averaged Green maps (`ProbeKernel`, `calcSpotGreenMap`);
  - the inverse module (`Inv`): elasticity from measured velocities, for one or several
    crystallographic cuts, with pseudo-surface-wave tracking.

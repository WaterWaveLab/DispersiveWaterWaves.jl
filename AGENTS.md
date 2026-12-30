<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Working with DispersiveWaterWaves

DispersiveWaterWaves unifies flat-bed periodic one- and two-dimensional
dispersive equations, deep-water and arbitrary-depth variational systems,
steep-bathymetry and multilayer models, wave-breaking closures, six spatial
discretisations (`FourierSpectral`, `ChebyshevUltraspherical`, `CompactFD` and
`SBPSATFD`, `FiniteVolume`, `ContinuousGalerkin`, and `DiscontinuousGalerkin`),
Bloch-wave dispersion analysis, and open-boundary wavemakers and forcings.
Keep `regime_check=:strict` on periodic models; treat `RegimeValidityError` as
a prompt to switch equations rather than silence the check.

On periodic one-dimensional Fourier models, the state is a named tuple of
half-spectrum Fourier coefficients (`(; η, q)` for two-way models, `(; η)` for
one-way models) whose zeroth mode is real; two-dimensional two-way spectral
models add the transverse conjugate component `qperp` (`(; η, q, qperp)`),
deep-water variational models store a surface potential in `q` rather than a
depth-averaged velocity, and variable-bed column models (`FNWDBaseModel`,
`ModifiedShallowWater`, `ModifiedBoussinesq`, `HyperbolicSGN`,
`MultilayerNonhydrostatic`, `PressurizedLid`) store physical-space nodal
tuples (such as `(; η, q)` or `(; η, q, r)`). Never add two states directly:
add elevations and velocities in physical space and call `coefficients`. On
non-periodic backends (`ChebyshevDispersiveSolver`, `CompactFDSolver`,
`SBPSATSolver`, `FiniteVolumeSolver`, `ContinuousGalerkinSolver`,
`DiscontinuousGalerkinSolver`), use the spatial nodes returned by
`spatial_nodes` and the solver's documented state constructor (such as
`fv_state`).

Seven decision-driven tutorials live in `docs/examples/tut_*.jl`:
[wall](docs/src/tutorial-wall.md), [digits](docs/src/tutorial-digits.md),
[equation](docs/src/tutorial-equation.md), [front](docs/src/tutorial-front.md),
[discretisations](docs/src/tutorial-discretizations.md),
[two-dimensional, deep, and open-boundary waves](docs/src/tutorial-2d-deep-whitham.md),
and [breaking on a shoal](docs/src/tutorial-breaking.md).

## A reusable step

Follow the [installation steps](README.md#install) and start Julia
with `julia --project=@longwaves`. Reuse the same `TimeStepper` across
consecutive equal steps so scratch arrays and FFT plans are reused (achieving
zero allocations per step on the classical flat-bed periodic solvers).

```julia
using DispersiveWaterWaves, WaterWaveBase, WaveTimeSteppers
p = SerreGreenNaghdi(PeriodicBoxDomain(60.0, 257; depth=1); β=2/15)
w, speed = solitary_wave(p, 0.3; center=20)
s = TimeStepper(p, w)
for j in 1:64
    step!(w, s, 1/16)
end
@assert current_time(s) ≈ 4
there, _ = solitary_wave(p, 0.3; center=20 + 4speed)
@assert surface_elevation(p, w) ≈ surface_elevation(p, there)
```

For adaptive runs use `evolve!` with `rtol` (`LawsonDP54()` by default;
`LawsonVerner(8)` near 10⁻⁹ without damping). Stochastic gusts require a fixed
`step`. Set `POCL_CACHE_DIR` to a writable folder when running the `arrays`
test group under sandboxed OpenCL runtimes.

## Checks

From the DispersiveWaterWaves checkout prepare the test project once with
`julia --project=test -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'`
after adding `General` and `WaterWaveRegistry`, then run the 21 groups in
batches with single threading (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`,
`JULIA_NUM_THREADS=1`):

```sh
julia --project=test test/runtests.jl readers
julia --project=test test/runtests.jl waves meetings balances symmetries forcing precision
julia --project=test test/runtests.jl solver regime arrays laws ladder
julia --project=test test/runtests.jl steady guards numbers manual
julia --project=test test/runtests.jl spectral_extended deep_and_variable_bed
julia --project=test test/runtests.jl discretizations_cheb_fd discretizations_fv discretizations_cg_dg_bc
```

Run `python3 docs/verify/ladder.py`, `python3 docs/verify/law.py`, and
`python3 docs/verify/climb.py` to repeat all symbolic derivations and verified
errata checks. Run `make tutorials`, `make figures`, `make docs`, and
`make check` to build and verify the manual and online pages (see
[docs](docs/README.md)).

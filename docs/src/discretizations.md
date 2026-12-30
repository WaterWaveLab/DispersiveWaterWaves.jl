<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Choose a grid for a wave packet

Choose a grid that carries a packet to a gauge ten wavelengths downstream. A packet that travels at a fraction `r` of the correct speed arrives `10(1/r − 1)` wave periods late. How many intervals per wavelength keep the group speed within one per cent? Begin with uniform translation so that every error comes from the grid. See [discretizations](@manual).

## Measure the speed of the packet

[six_discretizations](@example)

The fourth-order compact grid misses the target at eight intervals per wavelength and meets it at sixteen. The second-order summation-by-parts grid needs 45. Its group speed ratio is `cos(2π/n)` for `n` intervals per wavelength. The two element methods here use degree two. Count one interval per element, with two independent values for continuous elements and three for discontinuous ones.

For a quick run from the package directory use `julia --project=. --threads=1 --compile=min docs/examples/six_discretizations.jl`. Minimal compilation saves time on the small eigenvalue problems.

Give `bloch_dispersion` a mesh or its symbol, the model and the phase `θ = kh` in radians per interval of length `h`, with `|θ| ⩽ π`. Set `kd_grid = d/h` for still depth `d`. To refine the same physical wave, halve `θ` and double `kd_grid`. Use `compare_bloch_dispersion` for several meshes or phases.

The field `phase_ratio` compares crest speeds and `group_ratio` compares packet speeds. Positive `damping` means decay at a rate in units of `√(gd)/h`. These numbers describe continuous time. For a wider packet check the full range of phases. The finite volume calculation freezes the slopes in smooth water as in [Kurganov2000a](@cite). A moving front needs a separate test.

An element can support several waves at the same phase. Inspect `branches` and `physical_index` near a crossing, where the group speed may be undefined. The wave that best fits a sampled plane wave in the mass norm is the physical one. Other branches can carry stationary oscillations. For the dispersion analysis see [Ainsworth2004](@cite). The proof in [bloch-analysis](@manual) corrects the necessity claim in Theorem 4.2 of [LeRoux2020](@cite). Every non-central real trace excludes those stationary oscillations on a periodic mesh.

## Resolve a smooth wave near an end

A finite Chebyshev grid has its widest gaps near the centre. The returned `min_ppw` counts intervals per wavelength there. The speed ratios are `missing` because neighbouring intervals differ in length. Double the grid size and compare the arrival times.

Use `ChebyshevUltraspherical` with `mapping=:bounded` for both endpoints, `:semi_infinite` for a half line or `:infinite` for a full line. Give the last two a positive length `scale` in the maps of Boyd (2001). The call `ChebyshevDispersiveSolver` accepts `bc=:open` on those mapped lines. The bounded velocity solve uses the coefficient method of [Olver2013](@cite). See [chebyshev-ultraspherical](@manual) for the maps, the measured Neumann condition numbers and the corrected cosine factors.

## Keep a uniform spacing

For high accuracy on smooth waves use `CompactFD` with the fourth- or sixth-order formulas of [Lele1992](@cite). To track energy at a boundary use `SBPSATFD` and inspect the quadrature and derivatives with `sbp_operators`. The bounded diagonal-norm formulas have half the interior order at the ends, as in Gustafsson (2013). Both grids allow rectangles. The time solvers `CompactFDSolver` and `SBPSATSolver` advance a line. See [compact-sbp-fd](@manual) for both constructions and the energy calculation.

## Follow a moving shore

For a bore or a dry island choose `FiniteVolume` on a line or rectangle. Give `FiniteVolumeSolver` the bed depth and pass the elevation and velocity to `fv_state`. First check that a level lake stays still over a step. The hydrostatic reconstruction follows [Audusse2004](@cite). Before advancing, ask `cfl_step` for a step in seconds. The cell supplying a face limits the water leaving it as in [Bollermann2013](@cite). See [finite-volume](@manual) for the proof and the dispersive options.

## Inspect the breaking zone

Use `breaking=false` or `nothing` for a control. The original `breaking=true` switch retains `slope_threshold`, `froude_threshold` and constant `eddy_viscosity` in m²/s. A zero threshold flags every wet cell. For local mixing try `breaking=EddyViscosityBreaking(criterion=DAlessandroCriterion())` or `breaking=RollerBreaking()`. The [three shared rules](deep-variable-bed.md) separate detection from the mixing laws adapted from [Kennedy2000](@cite) and [Kazakova2019](@cite).

The calls `breaking_model(p)` and `breaking_criterion(p)` return the attached objects, or `nothing` when disabled. Read the actual `breaking` mask and `viscosity` in m²/s with `breaking_onset(p, state)`. Each stage uses zero age, zero reference velocity and a long-wave crest proxy. The roller uses instantaneous compression. Cells with `H ⩽ dry_tol` stay inactive. The solver limits the step for diffusion and mixes momentum across wet faces without changing water transfer. See [finite-volume](@manual) for the energy calculation and [the gauge comparison](tutorial-breaking.md) for a grid check.

## Raise the polynomial degree

The mesh `ContinuousGalerkin` shares endpoint values. The mesh `DiscontinuousGalerkin` keeps both traces. Choose `variant=:ldg` for alternating traces, `:dgsem` for diagonal mass or `:hdg` for a global solve on the faces of an interval as in [Samii2018](@cite). The call `gll_nodes_weights(p)` gives the nodes, weights and derivative for degree `p` after [Shen2011](@cite).

Use `ContinuousGalerkinSolver` or `DiscontinuousGalerkinSolver` with positive depths for a dispersive velocity solve. For wetting and drying on a line the latter offers `model=:sv` with a subcell limiter. The smaller subcells determine the step. See [cg-dg-methods](@manual) for its bound and [boundaries-forcing](@manual) for sending a wave into the tank.

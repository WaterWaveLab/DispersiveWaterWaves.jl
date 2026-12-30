# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Shared abstract contracts for all flat-domain dispersive, shallow-water, steep-bed,
# deep-water, and arbitrary-depth water-wave models and all six core spatial discretisations.

"""
    AbstractDispersiveProblem{D, T <: AbstractFloat} <: AbstractWaveProblem{D, T}

Abstract supertype for every dispersive, shallow-water, bore-regularised,
full-dispersion Whitham, deep-water, and arbitrary-depth variational water-wave
model in `D ∈ {1, 2}` horizontal dimensions over scalar floating-point type `T`.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = SerreGreenNaghdi(PeriodicBoxDomain(40.0, 64; depth=1.0));

julia> p isa AbstractDispersiveProblem{1, Float64}
true
```
"""
abstract type AbstractDispersiveProblem{D, T <: AbstractFloat} <: AbstractWaveProblem{D, T} end

"""
    AbstractDiscretization

Abstract supertype for the six permanent, user-selectable core spatial
discretisations of `DispersiveWaterWaves`: `FourierSpectral`,
`ChebyshevUltraspherical`, `CompactFD` and `SBPSATFD`, `FiniteVolume`,
`ContinuousGalerkin`, and `DiscontinuousGalerkin`.

```jldoctest
julia> using DispersiveWaterWaves

julia> FourierSpectral() isa AbstractDiscretization
true
```
"""
abstract type AbstractDiscretization end

"""
    AbstractBoundaryCondition

Abstract supertype for spatial boundary conditions on bounded and non-periodic
flat-domain dispersive wave models (periodic, reflective wall, transparent
Dirichlet-to-Neumann, dispersion-stable PML, active-absorption wavemaker, and
sponge layers).

```jldoctest
julia> using DispersiveWaterWaves

julia> PeriodicBC() isa AbstractBoundaryCondition
true
```
"""
abstract type AbstractBoundaryCondition end

"""
    AbstractForcing

Abstract supertype for external physical forcings applied to dispersive
water-wave problems, including parametric Faraday gravity modulation,
electrohydrodynamic forcing, and moving or stationary bottom topography.

```jldoctest
julia> using DispersiveWaterWaves

julia> FaradayForcing(9.81, 0.2, 2.0) isa AbstractForcing
true
```
"""
abstract type AbstractForcing end

"""
    FourierSpectral()

Exact-dealiased Fourier Galerkin and pseudo-spectral spatial discretisation
over periodic one- and two-dimensional domains ([Gottlieb and Orszag (1977)](@cite:Gottlieb1977);
[Shen et al. (2011)](@cite:Shen2011), Chapter 2).

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = KortewegDeVries(PeriodicBoxDomain(20.0, 32; depth=1.0));

julia> discretization(p) === FourierSpectral()
true
```
"""
struct FourierSpectral <: AbstractDiscretization end

"""
    discretization(p)

Return the spatial discretisation backend attached to the dispersive problem `p`.
Periodic spectral models default to `FourierSpectral()`.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = SerreGreenNaghdi(PeriodicBoxDomain(20.0, 32; depth=1.0));

julia> discretization(p)
FourierSpectral()
```
"""
discretization(p::AbstractDispersiveProblem) = FourierSpectral()

"""
    spatial_nodes(disc, dom)

Return the spatial collocation, quadrature, or cell-centre coordinates of
discretisation `disc` on domain `dom` (or directly on `disc` when the
discretisation already carries its bounds).

```jldoctest
julia> using DispersiveWaterWaves

julia> x = spatial_nodes(ChebyshevUltraspherical(9; bounds=(-1.0, 1.0)));

julia> length(x), round(first(x); digits=1), round(last(x); digits=1)
(9, -1.0, 1.0)
```
"""
function spatial_nodes end

"""
    differentiate!(du, disc, u; order = 1)

Apply the discrete spatial derivative operator of `disc` of the requested
`order` to `u`, writing into `du`.

```jldoctest
julia> using DispersiveWaterWaves

julia> disc = ChebyshevUltraspherical(9; bounds=(-1.0, 1.0));

julia> x = spatial_nodes(disc);

julia> du = similar(x);

julia> differentiate!(du, disc, x .^ 2; order=1);

julia> maximum(abs, du .- 2 .* x) < 1e-13
true
```
"""
function differentiate! end

"""
    elliptic_solve!(u, disc, H, γ, rhs; kwargs...)

Solve the dispersive Sturm–Liouville elliptic system
`H u − ∂ₓ(γ H³ uₓ) = rhs` (or its two-dimensional tensor analogue) using the
operator structure native to spatial discretisation `disc`.

```jldoctest
julia> using DispersiveWaterWaves

julia> disc = ChebyshevUltraspherical(17; bounds=(0.0, 1.0));

julia> x = spatial_nodes(disc);

julia> u = similar(x);

julia> elliptic_solve!(u, disc, 1, 1/3, ones(length(x)); bc=:neumann);

julia> maximum(abs, u .- 1.0) < 1e-13
true
```
"""
function elliptic_solve! end

"""
    bloch_dispersion(disc, model, θ; kwargs...)

Compute the discrete Bloch-wave dispersion relation `ω_h(θ)` for spatial
discretisation `disc` applied to linearised `model` at dimensionless grid
wavenumber `θ = k Δx`, returning a named tuple with exact and discrete
frequencies, phase and group speed ratios, and numerical damping rate.

```jldoctest
julia> using DispersiveWaterWaves

julia> info = bloch_dispersion(FourierSpectral(), :kdv, 0.5; kd_grid=0.25);

julia> round(info.phase_ratio; digits=6)
1.0
```
"""
function bloch_dispersion end

function well_posedness_monitor end

function multisymplectic_problem end

"""
    boundary_conditions(p)

Return the boundary-condition specification attached to problem `p`.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = SerreGreenNaghdi(PeriodicBoxDomain(20.0, 32; depth=1.0));

julia> isnothing(boundary_conditions(p))
true
```
"""
boundary_conditions(p::AbstractDispersiveProblem) = nothing

"""
    forcing(p)

Return the external forcing specification attached to problem `p`, or `nothing`.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = SerreGreenNaghdi(PeriodicBoxDomain(20.0, 32; depth=1.0));

julia> isnothing(forcing(p))
true
```
"""
forcing(p::AbstractDispersiveProblem) = nothing

"""
    AbstractBreakingModel

Use this shared WaterWaveBase type for a rule coupled to dissipation.
The two closures here use compression after [Kazakova and Richard (2019)](@cite:Kazakova2019)
or mixing after [Kennedy et al. (2000)](@cite:Kennedy2000).

```jldoctest
julia> using DispersiveWaterWaves

julia> RollerBreaking() isa AbstractBreakingModel
true
```
"""
AbstractBreakingModel

"""
    AbstractBreakingCriterion

Select a local test independently of the closure, as in the separation
of onset and dissipation by [Kazolea and Ricchiuto (2018)](@cite:Kazolea2018a).
Pass the test to either closure with `criterion`.

```jldoctest
julia> using DispersiveWaterWaves

julia> breaking_criterion(RollerBreaking()) isa AbstractBreakingCriterion
true
```
"""
AbstractBreakingCriterion

"""
    KazoleaRicchiutoCriterion(T=Float64; slope_onset=0.35, rate_onset=0.65,
                             rate_final=0.15, duration_factor=5, froude_onset=Inf)

Test slope magnitude, signed rise in m/s or an optional Froude number.
Any inclusive crossing suffices. Pass total depth in m, gravity in m/s²
and `age` in seconds. The rise threshold uses the ramp of
[Kennedy et al. (2000)](@cite:Kennedy2000) with total depth. This variant
of [Kazolea and Ricchiuto (2024)](@cite:Kazolea2024) excludes rapid falls
from the rate test. Read `rate_threshold` and the three trigger flags.

```jldoctest
julia> using DispersiveWaterWaves

julia> c = KazoleaRicchiutoCriterion();

julia> breaking_onset(c, 0.1, 0.4, 1, 1; age=[0,5]).breaking == [false,true]
true
```
"""
KazoleaRicchiutoCriterion

"""
    DAlessandroCriterion(T=Float64; ctfn=1.47)

Test whether the rise rate exceeds `bci = (√(gH) − u_ref)/ctfn`, following
[D'Alessandro and Tomasicchio (2008)](@cite:DAlessandro2008), formula (14).
Give rise and reference velocity in m/s, total depth in m and gravity
in m/s². Supply still-water `depth` in m for the equivalent slope.
The signed `margin` is the excess rise rate in m/s.

```jldoctest
julia> using DispersiveWaterWaves

julia> breaking_onset(DAlessandroCriterion(), 0.7, 1, 0, 1).breaking
true
```
"""
DAlessandroCriterion

"""
    BarthelemyBannerCriterion(T=Float64; threshold=0.855)

Test the flux speed against a tracked crest as in
[Barthelemy et al. (2018)](@cite:Barthelemy2018) and
[Banner et al. (2014)](@cite:Banner2014). Give velocities in m/s and a
nonzero crest speed. Choose `projection=:along` for the signed component
or `:norm` for magnitudes. For subsurface data give both `p` and `E`
in Pa. The index must exceed the threshold. A depth-averaged proxy
in shallow water requires its own calibration.

```jldoctest
julia> using DispersiveWaterWaves

julia> breaking_onset(BarthelemyBannerCriterion(), (0.9,0), (1,0)).index
0.9
```
"""
BarthelemyBannerCriterion

"""
    zone_froude(H_max, H_min)

Give the largest and smallest positive total depths of one identified
zone in the same units. The dimensionless result is √(r(r+1)/2) for
their ratio r, following [Kazolea and Ricchiuto (2018)](@cite:Kazolea2018a),
p. 20. A single cell gives one. A local speed test uses different data.

```jldoctest
julia> using DispersiveWaterWaves

julia> zone_froude(0.4, 0.2) ≈ sqrt(3)
true
```
"""
zone_froude

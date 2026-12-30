<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Public names

Look up the inputs and results for every public type and function in the library, with a runnable example in Julia for each name.

## The water and shared contracts

Domains come from WaterWaveBase: `PeriodicBoxDomain(L, n; depth=d, gravity=g, density=ρ)` for periodic one- and two-dimensional channels, `BoundedBasinDomain` for walled basins, and `CoastalGridDomain` for bathymetric grids.

```@docs
DispersiveWaterWaves.DispersiveWaterWaves
AbstractDispersiveProblem
AbstractDiscretization
AbstractBoundaryCondition
AbstractForcing
FourierSpectral
discretization
spatial_nodes
differentiate!
elliptic_solve!
frequency
surface_nodes
boundary_conditions
forcing
```

## Fully nonlinear Serre–Green–Naghdi and regularised models

These constructors build the one- and two-dimensional fully nonlinear long-wave systems of [Serre1953a](@cite), [Su1969](@cite), [Green1976](@cite), [Clamond2015c](@cite), [Duchene2017](@cite), [Clamond2018](@cite) and [Clamond2024](@cite).

```@docs
SerreGreenNaghdi
GeneralizedSGN
adaptive_beta
WhithamGreenNaghdi
RegularisedSaintVenant
```

## Boussinesq, Whitham, and unidirectional hierarchies

These constructors span the unidirectional models of [Korteweg1895](@cite), [Benjamin1972a](@cite), [Kawahara1972](@cite) and [Whitham1967a](@cite), the extended and nonlocal Whitham family ([Fornberg1978](@cite); [Carter2018](@cite); [Flamarion2025](@cite); [Dinvay2018](@cite)), and the four-parameter Boussinesq family of [Bona2002](@cite).

```@docs
KortewegDeVries
BenjaminBonaMahony
Kawahara
Whitham
CubicWhitham
SqrtWhitham
FornbergWhitham
ExtendedKdVWhitham
WhithamOstrovsky
FractionalKdV
WhithamKP
Boussinesq
WhithamBoussinesq
BidirectionalWhitham
```

## Community shallow-water, integrable, and high-order coastal models

These constructors cover canonical shallow-water, coastal, rotational, viscous, and high-order dispersion models ([Camassa1993](@cite); [Klein2007](@cite); [Madsen1992](@cite); [Wei1995](@cite); [Svard2025a](@cite); [Duchene2021](@cite); [Fuhrman2009](@cite); [DutykhDias2007](@cite); [Dutykh2008a](@cite)).

```@docs
Gardner
Ostrovsky
KadomtsevPetviashvili
CamassaHolm
TwoComponentCamassaHolm
KaupBoussinesq
MadsenSorensen
WeiKirby
SvardKalisch
IsobeKakinuma
MadsenBinghamLiu
visco_potential_damping
ForcedKdV
```

## Deep-water, arbitrary-depth, and multi-symplectic variational models

These constructors build the deep-water and arbitrary-depth variational systems of [Clamond2009](@cite), [Dutykh2015](@cite), [Dutykh2017](@cite) and [Clamond2024](@cite), together with canonical multi-symplectic problem builders ([Chhay2016](@cite)).

```@docs
GeneralizedKleinGordon
DeepSerreGreenNaghdi
ArbitraryDepthVariational
multisymplectic_problem
```

## Variable-bathymetry, multilayer, floating-lid, and surf-zone models

These constructors implement uneven-bed shallow-water and dispersive systems ([SV1871](@cite); [Clamond2014](@cite); [Guinot2014](@cite); [Dutykh2013](@cite); [Khakimzyanov2019](@cite); [Favrie2017](@cite); [Escalante2019a](@cite)), multilayer non-hydrostatic flows ([Popinet2020](@cite)), floating-structure pressurised lids ([Bosi2019](@cite)), and wave-breaking closures ([Kennedy2000](@cite); [Kazolea2018a](@cite); [Kazolea2024](@cite)). For vertical velocity profiles beneath a wave column, `FNWDBaseModel` also extends `WaterWaveBase.subsurface_velocity(p, w, x, z)` (see [deep-variable-bed.md](deep-variable-bed.md)).

```@docs
SaintVenant
ModifiedShallowWater
msv_steady_flow
FNWDBaseModel
nonhydrostatic_pressure
well_posedness_monitor
ModifiedBoussinesq
HyperbolicSGN
AdaptiveMovingGrid
adapt_grid!
MultilayerNonhydrostatic
PressurizedLid
```

## Choose a breaking rule and a closure

Follow the [shoaling experiment](tutorial-breaking.md) to compare the three rules, then inspect the finite-volume mask with `breaking_onset(p, state)`. The same WaterWaveBase names work in both packages. See [breaking-rules](@manual) for the units, thresholds and limits of the crest proxy.

```@docs
AbstractBreakingModel
AbstractBreakingCriterion
KazoleaRicchiutoCriterion
DAlessandroCriterion
BarthelemyBannerCriterion
breaking_model
breaking_criterion
zone_froude
RollerBreaking
EddyViscosityBreaking
breaking_onset
```

## Spatial discretisations and Bloch-wave dispersion

These types and helpers implement the five non-Fourier spatial backends alongside `FourierSpectral` ([Olver2013](@cite); [Lele1992](@cite); [Gustafsson2013](@cite); [Audusse2004](@cite); [Mitsotakis2017c](@cite); [Samii2018](@cite); [Lampert2025a](@cite)) and unified Bloch-wave dispersion analysis ([Ainsworth2004](@cite); [LeRoux2020](@cite)).

```@docs
ChebyshevUltraspherical
chebyshev_coefficients
chebyshev_values
ultraspherical_diff
ultraspherical_convert
ultraspherical_multiply
ultraspherical_elliptic_matrix
clenshaw_curtis_weights
ChebyshevDispersiveSolver
CompactFD
CompactFDSolver
SBPSATFD
SBPSATSolver
sbp_operators
FiniteVolume
FiniteVolumeSolver
fv_state
cfl_step
ContinuousGalerkin
ContinuousGalerkinSolver
gll_nodes_weights
DiscontinuousGalerkin
DiscontinuousGalerkinSolver
bloch_dispersion
compare_bloch_dispersion
```

## Open boundaries, wavemakers, and external forcing

These types and routines impose bounded-domain boundary conditions, absorbing layers, active wave generation and absorption, and external physical forcings ([Cohen2012](@cite); [Higuera2013](@cite); [Kazakova2018](@cite); [Doak2022](@cite)).

```@docs
PeriodicBC
ReflectiveWallBC
SpongeLayer
DispersionPML
TransparentBoundary
ActiveWavemaker
FaradayForcing
EHDForcing
TopographyForcing
apply_boundary!
apply_sponge!
apply_pml!
wavemaker_boundary
effective_gravity
electric_dispersion_shift
```

## Waves, motion, and diagnostics

```@docs
solitary_wave
cnoidal_wave
between_walls
coefficients
evolve!
reverse_flow!
surface_elevation
velocity
conserved_quantities
```

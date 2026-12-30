<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Changelog

## 0.1.1

The two breaking closures now share the WaterWaveBase v0.1.3 interface.
Choose a Kazolea–Ricchiuto, D’Alessandro or Barthelemy–Banner criterion
and attach the closure to `FiniteVolumeSolver`. The solver reports the
wet-cell mask and viscosity, limits the time step for momentum diffusion
and keeps the original `breaking=true` switch. The default roller now
also tests signed rise. The seventh [illustrated tutorial](docs/src/tutorial-breaking.md)
compares first crossings and energy loss over a shoal.

The periodic Serre–Green–Naghdi and Whitham–Boussinesq time steps
now avoid temporary allocations on Julia 1.10 with bounds checks enabled.

## 0.1.0

Initial public release of `DispersiveWaterWaves.jl` under `AGPL-3.0-only` (with optional commercial licensing via Eudaemonic Enterprises Inc.).

- Flat-bed periodic one-dimensional ladder unifying `KortewegDeVries`, `BenjaminBonaMahony`, `Kawahara`, `Whitham`, four-parameter `Boussinesq`, `WhithamBoussinesq`, `SerreGreenNaghdi` (classical and dispersion-improved `β`), `WhithamGreenNaghdi`, and `RegularisedSaintVenant`, supporting `surface_tension`, `damping`, `noise`, `evolve!`, `conserved_quantities`, `frequency`, and automatic `RegimeValidityError` guards across the family, `between_walls` and `reverse_flow!` on bidirectional models, and `solitary_wave` and `cnoidal_wave` on all dispersive members (excluding `RegularisedSaintVenant`, which admits no smooth solitary or periodic wave).
- Two-parameter and two-dimensional `GeneralizedSGN` with `adaptive_beta` and smooth periodic topography, plus two-dimensional `SerreGreenNaghdi`, `WhithamGreenNaghdi`, and `Boussinesq`.
- Extended unidirectional and bidirectional Whitham hierarchy (`CubicWhitham`, `SqrtWhitham`, `FornbergWhitham`, `ExtendedKdVWhitham`, `WhithamOstrovsky`, `FractionalKdV`, `WhithamKP`, and five-form 1D/2D `BidirectionalWhitham`) and community models (`Gardner`, `Ostrovsky`, `KadomtsevPetviashvili`, `CamassaHolm`, `TwoComponentCamassaHolm`, `KaupBoussinesq`, `MadsenSorensen`, `WeiKirby`, `SvardKalisch`, `IsobeKakinuma`, `MadsenBinghamLiu`, `visco_potential_damping`, and `ForcedKdV`).
- Deep-water (`GeneralizedKleinGordon`, `DeepSerreGreenNaghdi` with the corrected positive-definite Sherman–Morrison inverse operator), arbitrary-depth (`ArbitraryDepthVariational`), and canonical multi-symplectic (`multisymplectic_problem`) formulations.
- Variable-bathymetry, multilayer, floating-lid, and surf-zone models: `SaintVenant`, `ModifiedShallowWater` with corrected `msv_steady_flow`, `FNWDBaseModel` with `subsurface_velocity`, `nonhydrostatic_pressure`, and `well_posedness_monitor`, `ModifiedBoussinesq`, `HyperbolicSGN`, `AdaptiveMovingGrid` and `adapt_grid!`, `MultilayerNonhydrostatic`, `PressurizedLid`, `RollerBreaking`, `EddyViscosityBreaking`, and `breaking_onset`.
- Six spatial discretisation families (seven named constructors): `FourierSpectral`, `ChebyshevUltraspherical` (bounded, semi-infinite, infinite, `O(1)`-conditioned banded ultraspherical operators), finite differences (`CompactFD` and `SBPSATFD`), 1D/2D well-balanced positivity-preserving `FiniteVolume`, `ContinuousGalerkin`, and `DiscontinuousGalerkin` (`:ldg`, `:dgsem`, `:hdg`), plus unified Bloch-wave dispersion analysis (`bloch_dispersion` and `compare_bloch_dispersion`).
- Open-boundary, wavemaker, and external forcing toolkit: `PeriodicBC`, `ReflectiveWallBC`, `SpongeLayer`, `DispersionPML` (with backward-wave stability guard), `TransparentBoundary`, `ActiveWavemaker`, `FaradayForcing`, `EHDForcing`, and `TopographyForcing`.
- Synchronized Typst mathematical manual, searchable online documentation with plain-text copies, and six progressive assertion-checked tutorials.

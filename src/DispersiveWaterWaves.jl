# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    DispersiveWaterWaves

Compute nonlinear dispersive, shallow-water, deep-water, arbitrary-depth,
variable-bathymetry, multilayer, and surf-zone water waves across one and two
horizontal dimensions. The library spans the full modelling hierarchy from
unidirectional models ([Korteweg and de Vries (1895)](@cite:Korteweg1895);
[Benjamin et al. (1972)](@cite:Benjamin1972a); [Kawahara (1972)](@cite:Kawahara1972);
[Whitham (1967)](@cite:Whitham1967a)) through bidirectional Boussinesq
([Bona et al. (2002)](@cite:Bona2002)), Whitham–Boussinesq
([Dinvay et al. (2019)](@cite:Dinvay2018)), and community models
([Klein et al. (2007)](@cite:Klein2007);
[Camassa and Holm (1993)](@cite:Camassa1993);
[Duchêne and Iguchi (2021)](@cite:Duchene2021); [Fuhrman and Madsen (2009)](@cite:Fuhrman2009))
to fully nonlinear Serre–Green–Naghdi systems ([Serre (1953)](@cite:Serre1953a);
[Su and Gardner (1969)](@cite:Su1969); [Green and Naghdi (1976)](@cite:Green1976);
[Clamond et al. (2017)](@cite:Clamond2015c); [Duchêne et al. (2017)](@cite:Duchene2017);
[Clamond and Dutykh (2018)](@cite:Clamond2018); [Clamond et al. (2024)](@cite:Clamond2024)),
deep-water and arbitrary-depth variational systems ([Dutykh et al. (2017)](@cite:Dutykh2017)),
variable-bed and multilayer formulations ([Dutykh and Clamond (2016)](@cite:Dutykh2013);
[Khakimzyanov et al. (2020)](@cite:Khakimzyanov2019); [Popinet (2020)](@cite:Popinet2020)),
and six spatial discretisation families: Fourier spectral, Chebyshev ultraspherical,
finite differences (compact Padé and summation-by-parts), well-balanced finite volumes,
continuous Galerkin finite elements, and discontinuous Galerkin schemes,
together with Bloch-wave dispersion analysis and open-boundary forcing.

A solitary wave half a metre high in one metre of water travels at
`√(g(d + a))`, here 3.84 m/s:

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = SerreGreenNaghdi(PeriodicBoxDomain(60.0, 257; depth=1.0, gravity=9.81));

julia> wave, speed = solitary_wave(p, 0.5; center=20.0);

julia> evolve!(wave, p, 20 / speed);

julia> η, x = surface_elevation(p, wave), surface_nodes(p);

julia> round(speed; digits=2), round(x[argmax(η)]; digits=1)
(3.84, 39.9)
```
"""
module DispersiveWaterWaves

using FFTW: plan_bfft!, plan_brfft, plan_fft!, plan_rfft
using LinearAlgebra: det, dot, issuccess, lu, norm
import LinearAlgebra: mul!
using WaterWaveBase: AbstractWaveProblem, PeriodicBoxDomain, RegimeValidityError, SolverCapabilities, check_regime
using WaterWaveBase: AbstractBreakingModel, AbstractBreakingCriterion, BarthelemyBannerCriterion,
                     DAlessandroCriterion, KazoleaRicchiutoCriterion, zone_froude
import WaterWaveBase: breaking_model, breaking_criterion, breaking_onset
import WaterWaveBase: bathymetry, capabilities, conserved_quantities, domain, energy, evolve!, excess_volume,
                      kinetic_energy, momentum, potential_energy, reverse_flow!, surface_elevation, surface_nodes, volume
using WaveTimeSteppers: DiagonalLinear, EvolutionRestart, LawsonDP54, LawsonVerner, PairLinear, SemilinearProblem, WhiteNoise
import WaveTimeSteppers: TimeStepper

export KortewegDeVries, BenjaminBonaMahony, Kawahara, Whitham, Boussinesq, WhithamBoussinesq
export SerreGreenNaghdi, RegularisedSaintVenant, WhithamGreenNaghdi, coefficients, solitary_wave, cnoidal_wave, between_walls, surface_nodes, surface_elevation, velocity
export evolve!, reverse_flow!, conserved_quantities, frequency
export AbstractDispersiveProblem, AbstractDiscretization, AbstractBoundaryCondition, AbstractForcing
export AbstractBreakingModel, AbstractBreakingCriterion, BarthelemyBannerCriterion, DAlessandroCriterion,
       KazoleaRicchiutoCriterion, breaking_model, breaking_criterion, breaking_onset, zone_froude
export FourierSpectral, discretization, spatial_nodes, differentiate!, elliptic_solve!, bloch_dispersion, well_posedness_monitor, multisymplectic_problem, boundary_conditions, forcing

include("interface.jl")
include("transforms.jl")
include("model.jl")
include("serre.jl")
include("ring.jl")
include("velocity.jl")
include("products.jl")
include("oneway.jl")
include("twoway.jl")
include("regime.jl")
include("motion.jl")
include("quantities.jl")
include("steady.jl")
include("exact.jl")
include("gsgn_2d.jl")
include("whitham_community.jl")
include("community_models.jl")
include("deep_variational.jl")
include("variable_bed_models.jl")
include("multilayer_m4.jl")
include("discretizations/chebyshev.jl")
include("discretizations/compact_sbp_fd.jl")
include("discretizations/finite_volume.jl")
include("discretizations/continuous_galerkin.jl")
include("discretizations/discontinuous_galerkin.jl")
include("boundaries_forcing.jl")
include("bloch_dispersion.jl")

end

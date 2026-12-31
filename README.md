<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# DispersiveWaterWaves.jl

How high does a wave climb a wall, how far does a bore overtop a canal bank,
and which equation and spatial discretisation should you trust?
DispersiveWaterWaves computes nonlinear dispersive, shallow-water, deep-water,
variable-bathymetry, multilayer, and surf-zone water waves across one and two
horizontal dimensions. From Korteweg–de Vries and the full Whitham hierarchy
through Boussinesq, community coastal, deep-water variational, and
Serre–Green–Naghdi systems, the library pairs its models with six spatial
discretisations: Fourier spectral, Chebyshev ultraspherical, compact and
summation-by-parts finite differences, well-balanced positivity-preserving
finite volumes, continuous Galerkin finite elements, and discontinuous Galerkin
schemes, alongside Bloch-wave dispersion analysis and open-boundary forcing.

The [manual](https://waterwavelab.org/docs/DispersiveWaterWaves/manual.pdf)
derives the equations, exact waves, wall-climb theorem, spatial discretisation
theory, and verified corrections to published formulas, and benchmarks the
flat-bed ladder against independent full-Euler solvers. The
[online pages](https://waterwavelab.org/docs/DispersiveWaterWaves/) give
runnable examples and seven progressive tutorials. Follow the
[shoaling wave](https://waterwavelab.org/docs/DispersiveWaterWaves/tutorial-breaking.html)
to see how the choice of a breaking rule changes the first flagged
position and the energy lost downstream.

## Install

Use Julia 1.10 or later. Run this command once from any folder.

```sh
julia --project=@longwaves -e '
  using Pkg
  Pkg.Registry.add("General")
  Pkg.Registry.add(Pkg.RegistrySpec(
      url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
  Pkg.add(["DispersiveWaterWaves", "WaterWaveBase", "WaveTimeSteppers"])'
```

Start Julia with `julia --project=@longwaves`.

## A wave meets a wall

A solitary wave half a metre high runs over one metre of water towards a
vertical wall 15 m away.

```julia
using DispersiveWaterWaves, WaterWaveBase
box = PeriodicBoxDomain(80.0, 512; depth=1, gravity=9.81)
p = SerreGreenNaghdi(box)
wave, speed = solitary_wave(p, 0.5; center=25)
w = between_walls(p, wave)
run = evolve!(w, p, 8.0; saveat=0:0.01:8)
climb = maximum(s -> surface_elevation(p, s, 40.0), run.samples)
@assert isapprox(speed, 3.836; atol=1e-3)
@assert isapprox(climb, 1.151; atol=1e-3)
climb
```

The walls stand at 0 m and 40 m. The water rises 1.151 m above still water,
while the full equations give 1.238 m (7 per cent higher). The
[wall tutorial](https://waterwavelab.org/docs/DispersiveWaterWaves/tutorial-wall.html)
explains why every long-wave model underpredicts high climbs and how to test it.

## Choose a model and a spatial discretisation

| Setting | Recommended model or backend |
|:---|:---|
| Flat periodic channel, general waves | `SerreGreenNaghdi(box; β=2/15)` |
| Broadband troughs or mixed lengths | `WhithamGreenNaghdi(box)` |
| Two-dimensional or two-parameter SGN | `GeneralizedSGN(box; β1=2/15, β2=2/15)` |
| Deep water or arbitrary finite depth | `DeepSerreGreenNaghdi`, `ArbitraryDepthVariational` |
| Steep uneven beds or multilayer shear | `ModifiedShallowWater`, `FNWDBaseModel`, `MultilayerNonhydrostatic` |
| Walled basins, wet–dry shores, open flumes | `ChebyshevUltraspherical`, `SBPSATFD`, `FiniteVolume`, `ContinuousGalerkin`, `DiscontinuousGalerkin` |

Periodic models also include `KortewegDeVries`, `BenjaminBonaMahony`,
`Kawahara`, `Whitham`, `CubicWhitham`, `BidirectionalWhitham`, `Boussinesq`,
`WhithamBoussinesq`, `RegularisedSaintVenant`, `Gardner`, `Ostrovsky`,
`KadomtsevPetviashvili`, `CamassaHolm`, `IsobeKakinuma`, `MadsenBinghamLiu`,
`ForcedKdV`, and `HyperbolicSGN`. Before advancing a periodic wave, `evolve!`
checks linear phase speeds and stops with `RegimeValidityError` when the model
cannot represent the starting sea.

```julia
using DispersiveWaterWaves, WaterWaveBase
box = PeriodicBoxDomain(60.0, 512; depth=1)
ripples(x) = 0.01cos(2π * 30x / 60)
p = KortewegDeVries(box)
stopped = try
    evolve!(coefficients(p, ripples), p, 1.0)
    false
catch problem
    problem isa RegimeValidityError
end
@assert stopped
q = Whitham(box)
evolve!(coefficients(q, ripples), q, 1.0)
```

## Follow a breaking front

Pass `breaking=EddyViscosityBreaking(criterion=DAlessandroCriterion())`
or `breaking=RollerBreaking()` to `FiniteVolumeSolver`. Read the closure
with `breaking_model(p)` and its rule with `breaking_criterion(p)`.
The call `breaking_onset(p, state)` returns the current mask and viscosity.
See the [three rules and their sources](https://waterwavelab.org/docs/DispersiveWaterWaves/deep-variable-bed.html)
before using a depth-averaged velocity to estimate a crest speed.

## Checks and licence

See [validation](VALIDATION.md) for waves with a known answer,
[contributing](CONTRIBUTING.md), [voluntary support](SUPPORT.md) and
[commercial licences](COMMERCIAL.md). Prepare the [test project](AGENTS.md#checks)
and run the reader and help checks (omit `readers` for all 21 groups):

```sh
julia --project=test test/runtests.jl readers
```

Dr. Denys Dutykh releases DispersiveWaterWaves under the [GNU Affero General
Public License, version 3 only](LICENSE).

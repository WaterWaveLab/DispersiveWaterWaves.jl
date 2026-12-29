---
name: dispersive-water-waves
description: Compute dispersive, shallow-water, deep-water, variable-bed, multilayer, and bounded-basin water waves in Julia with DispersiveWaterWaves across six spatial discretisations, choose the right equation and discretisation, and check the answer against independent references and finer grids.
---
<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Compute a dispersive water wave and check it

Use Julia 1.10 or later with `DispersiveWaterWaves`, `WaterWaveBase`, and `WaveTimeSteppers` installed (see [README.md](../../README.md)). Consult the [short programs](../examples), the [waves with a known answer](../../VALIDATION.md), and the [manual](../manual/manual.typ), or the online pages at `https://waterwavelab.org/docs/DispersiveWaterWaves/`.

## Describe the wave and geometry first

Write down the still depth `d` (or `Inf` in deep water), bathymetry variation `b(x)`, wave height `a`, wavelength `λ`, horizontal dimension (`1` or `2`), boundary type (periodic, walls, wet–dry shoreline, or open wavemaker/absorbing boundaries), and duration `T`. Compute `a/d`, `k d = 2π d/λ`, and the Ursell number `Ur = a λ² / d³`.

## Choose the equation and discretisation

For flat periodic channels, take `SerreGreenNaghdi(box; β=2/15)` when in doubt, `WhithamGreenNaghdi(box)` for short troughs and broadband low waves, `Boussinesq(box, :nwogu)` for fast low-wave runs (`a/d ⩽ 0.2`), `Whitham(box)` for one-way low short waves (`Ur ⩽ 1`), `BenjaminBonaMahony(box)` for one-way long humps (`Ur ⩾ 5`), `GeneralizedSGN` for 2D or two-parameter dispersion, `IsobeKakinuma` or `MadsenBinghamLiu` for deep periodic dispersion, `DeepSerreGreenNaghdi` or `ArbitraryDepthVariational` for deep/arbitrary water, and `ModifiedShallowWater`, `FNWDBaseModel`, `HyperbolicSGN`, or `MultilayerNonhydrostatic` for steep uneven beds and multilayer vertical shear.

Choose the spatial discretisation to match the geometry: `FourierSpectral` for smooth periodic domains, `ChebyshevUltraspherical` or `SBPSATFD` for smooth walled basins, `FiniteVolume` (`FiniteVolumeSolver`) for exact lake-at-rest over steps, dry islands, wet–dry shorelines, and breaking bores, and `ContinuousGalerkin` or `DiscontinuousGalerkin` for high-order non-periodic or variable-bed dispersive waves. Check resolution requirements beforehand with `bloch_dispersion` and `compare_bloch_dispersion`.

## Run it

```julia
using DispersiveWaterWaves, WaterWaveBase
box = PeriodicBoxDomain(120.0, 513; depth=2, gravity=9.81)
hump(x) = 0.3 * exp(-(x - 40)^2 / 30)
flow(x) = sqrt(9.81 / 2) * hump(x)
function gauge(p, x, T)
    w = coefficients(p, hump, flow)
    before = conserved_quantities(p, w)
    evolve!(w, p, T; rtol=1e-8)
    after = conserved_quantities(p, w)
    @assert isapprox(after.energy, before.energy; rtol=1e-6)
    return surface_elevation(p, w, x)
end
first_answer = gauge(SerreGreenNaghdi(box; β=2/15), 75.0, 8.0)
second_answer = gauge(WhithamGreenNaghdi(box), 75.0, 8.0)
@assert abs(first_answer - second_answer) < 0.01
(first_answer, second_answer)
```

A periodic state belongs to one equation. Build it with `coefficients(p, elevation, velocity)` (two-way) or `coefficients(p, elevation)` (one-way) and never add two states directly.

## Check it in this order

Double the spatial resolution and tighten `rtol` by a factor of 100. For uneven beds verify `well_posedness_monitor(p, w)` and lake-at-rest preservation. Compare against a second equation family or a second spatial discretisation. At a vertical wall use the three-term formula on the [wall page](../src/wall.md) or full-Euler data. Treat `RegimeValidityError` as a signal to change models, never pass `regime_check=:off` to silence a valid warning.

## Report it

State the equation, spatial discretisation, domain, resolution, boundary conditions, starting state, `rtol` or CFL number, library version, grid-refinement change, and cross-model difference.

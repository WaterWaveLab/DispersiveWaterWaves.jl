<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Models

Choose an equation by the wave that you have. This page says of each one which waves it suits, how far it can be trusted, what stays constant and which exact wave can test a run.

| Your wave | Take | Constructor |
|:---|:---|:---|
| You are not sure | The improved equations of Serre, Green and Naghdi | `SerreGreenNaghdi(box; β=2/15)` |
| A trough, or low waves of mixed lengths | The Whitham–Green–Naghdi equations | `WhithamGreenNaghdi(box)` |
| A high wave at a wall | The classical equations of Serre, Green and Naghdi | `SerreGreenNaghdi(box)` |
| Low waves in both directions, many runs | A Boussinesq system | `Boussinesq(box, :nwogu)` |
| One direction, a trough or a short low hump | The equation of Whitham | `Whitham(box)` |
| One direction, a hump wider than five depths | The equation of Benjamin, Bona and Mahony | `BenjaminBonaMahony(box)` |
| A layer a few millimetres deep | Any equation with surface tension | `KortewegDeVries(box; surface_tension=0.073)` |
| A bore whose crests do not matter | The regularised Saint-Venant equations | `RegularisedSaintVenant(box)` |

The measurements behind this table are on the page [Compare with the full equations](trust.md). There sixteen waves run in all the equations beside the full potential-flow equations of an ideal fluid ([Zakharov1968](@cite); [Craig1993](@cite); [Lannes2013](@cite)).

Each equation lives in a channel of constant depth that closes on itself. Integrals run over one period, and a subscript denotes a derivative. For the derivations see [ladder](@manual).

## Waves that run one way

The state of these equations holds the elevation alone, spanning the classical model of [Korteweg1895](@cite), the regularised form of [Benjamin1972a](@cite), the fifth-order capillary–gravity extension of [Kawahara1972](@cite) and the full-dispersion nonlocal equation of [Whitham1967a](@cite). The product of the elevation with itself makes high water run faster, and a derivative makes short waves run slower.

[kdv](@model)

[bbm](@model)

[kawahara](@model)

[whitham](@model)

## Low waves that run both ways

A second field `q` stands beside the elevation, and only products of two fields occur, covering the four-parameter Boussinesq family of [Bona2002](@cite) and the bidirectional Whitham systems compared in [Dinvay2018](@cite). Waves can meet and climb a wall.

[boussinesq](@model)

[whitham-boussinesq](@model)

## Waves that run both ways, low or high

These equations keep every power of the elevation, from the classical system of [Serre1953a](@cite), [Su1969](@cite) and [Green1976](@cite) through its dispersion-improved family ([Clamond2015c](@cite)) and full-dispersion variant ([Duchene2017](@cite)) to the non-dispersive regularisation of [Clamond2018](@cite). The velocity follows from a linear system at each step, which makes a run dearer.

[serre](@model)

[improved-serre](@model)

[whitham-green-naghdi](@model)

[regularised-saint-venant](@model)

## Losses and wind

[driven-long-waves](@model)

The page on [losses and wind](losses.md) has a whole program, using linear stochastic balances derived from Itô calculus ([Gardiner2004](@cite)).

## Two-dimensional, Whitham, and community models

These entries summarize the two-parameter and two-dimensional Serre–Green–Naghdi systems, the full unidirectional and bidirectional Whitham hierarchy, and the community integrable, coastal, and high-order periodic models, see [extended models](extended-models.md).

[generalized-sgn](@model)

[whitham-extended](@model)

[community-shallow](@model)

## Deep water, uneven beds, multilayer flows, and wave breaking

These entries summarize the deep-water and arbitrary-depth variational systems, steep-bed shallow-water and variable-bathymetry dispersive formulations, hyperbolic relaxation, multilayer non-hydrostatic flows, floating lids, and surf-zone breaking closures, see [deep water and uneven beds](deep-variable-bed.md).

[deep-variational](@model)

[saint-venant-msv](@model)

[fnwd-boussinesq](@model)

[hyperbolic-sgn](@model)

[multilayer-m4](@model)

[breaking](@model)

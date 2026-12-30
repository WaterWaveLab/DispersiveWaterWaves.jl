<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# DispersiveWaterWaves.jl

Compute nonlinear dispersive, shallow-water, deep-water, variable-bathymetry, multilayer, and surf-zone water waves across one and two horizontal dimensions. The library spans the hierarchy from the one-way equation of [Korteweg1895](@cite) through Boussinesq, Whitham, community coastal, deep-water variational, and Serre–Green–Naghdi systems to uneven-bed and multilayer formulations, paired with six spatial discretisations, Bloch-wave dispersion analysis, and open-boundary forcing.

## Install

Use Julia 1.10 or later. Start Julia in any folder and run these lines once.

```text
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("longwaves"; shared = true)
Pkg.add(["DispersiveWaterWaves", "WaterWaveBase", "WaveTimeSteppers"])
```

Start a fresh session with `julia --project=@longwaves`. Each example runs on its own.

## How high does the water climb?

A wave half a metre high runs along a channel with one metre of still water and meets a vertical wall.

[first](@example)

[The wave comes from the left, stands at the wall and runs back, here with β = 2/15 on the left. The returning crest is still changing, from 0.472 m at 6.5 s to 0.481 m at 8 s. On the right the dotted line marks twice its height.](@drawing:wall)

The program returns the speed of the wave in m/s, the highest water at the wall in metres above the still level and the time at which it stands there. The wall is in the middle of the box, at `x = 40`, which is point 257 of 512. The water climbs to 2.3 times the height of the wave in the classical equations of [Serre1953a](@cite) and [Green1976](@cite). The full equations of an ideal fluid give 1.238 m ([Cooker1997](@cite), p. 152, Table 2; see [the comparison](trust.md)).

Five equations give five answers to this question, and all of them are too low. The [tutorial on a wall](tutorial-wall.md) shows how to notice it.

The state `w` holds Fourier coefficients. The call [`evolve!`](@ref) replaces them in place. Use `deepcopy(w)` before advancing to keep the start.

## Choose a model

If you are not sure on a flat periodic channel, take `SerreGreenNaghdi(box; β=2/15)` ([Clamond2015c](@cite)). Beyond the flat one-dimensional channel, see [two-dimensional, Whitham, and community models](extended-models.md), [deep water, uneven beds, and multilayer flows](deep-variable-bed.md), [the six spatial discretisations and Bloch dispersion](discretizations.md), and [open boundaries, wavemakers, and forcing](boundaries.md). The [comparison](trust.md) measures fourteen flat-bed models beside the full equations of an ideal fluid, and the [models catalogue](models.md) summarises every family.

[models](@models)

## Choose a tutorial

Each tutorial starts from a physical decision, lets one sensible step go wrong, and ends with a verified check for your own data. Follow [the height of a wall](tutorial-wall.md), [which digits you can trust](tutorial-digits.md), [which equation fits your wave](tutorial-equation.md), [whether a bore forms crests](tutorial-front.md), [which spatial discretisation fits your basin](tutorial-discretizations.md), [two-dimensional, deep-water, steep-bed, and open-boundary waves](tutorial-2d-deep-whitham.md), and [when a shoaling wave breaks](tutorial-breaking.md). Each needs ten minutes in one session.

## Choose a calculation

For a wall, [change the wave or the channel](wall.md). For exact waves, [start a solitary wave or a train](waves.md). Then [let two waves meet](meetings.md) or [break up a front](bore.md). Give [a shape of your own](state.md), add [damping or a random wind](losses.md), and look up [the equations and their symbols](equations.md). Move beyond periodic channels with [extended models](extended-models.md), [deep water and uneven beds](deep-variable-bed.md), [the six spatial discretisations](discretizations.md), and [open boundaries and forcing](boundaries.md). Before you rely on a number, [choose the points and the steps](accuracy.md) and [compare with the full equations](trust.md). See [unexpected results](problems.md) and [public names](reference.md) for single calls.

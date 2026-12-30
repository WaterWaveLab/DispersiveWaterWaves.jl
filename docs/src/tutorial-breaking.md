<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# When does a shoaling wave break?

A gauge stands six metres along a flume. A pulse travels towards it as the water shallows from 40 to 14 cm. Would you start damping the wave upstream of the gauge? The first flagged cell answers this question for a particular rule. The energy left in the wave tells you what your choice costs.

Allow ten minutes. [Install the three packages](index.md) and run the five parts in order in one session with `julia --project=@longwaves`. Lengths are in metres and times in seconds. Follow the derivation in [breaking-rules](@manual) and the calculation in [finite-volume](@manual) for the assumptions.

## Bet by hand

Imagine a front over a local total depth of `0.25 m`. Its slope has magnitude 0.38, the surface rises at 0.90 m/s and the depth-averaged water speed is 0.72 m/s. The long-wave speed is `c = √(gH) ≈ 1.57 m/s`. Either a slope of 0.35 or a rise of `0.65c` suffices at onset in the rule adapted from [Kazolea2018a](@cite) and [Kazolea2024](@cite). Only the slope passes. The rise also falls short of the separate [DAlessandro2008](@cite) limit `c/1.47` when the reference velocity is zero. Across a patch with total depths from 20 to 30 cm, the depth ratio `r = 1.5` gives the zone Froude number `√(r(r+1)/2) ≈ 1.37`. That number describes the patch, while `u/c` describes a single cell.

The crest test of [Barthelemy2018](@cite) needs a tracked crest and surface velocity. Crest speed varies even in deep water [Banner2014](@cite). Here we have a depth average and use `u/c` as a shallow-water proxy. Try a deliberately illustrative threshold of 0.44, below the proxy value 0.46. Save the published deep and intermediate water range for a check in the last part.

[tut_breaking-1](@example)

Two tests would flag the imagined front. Which one will first flag the travelling pulse?

## Follow the pulse without breaking

Use the elliptic Serre–Green–Naghdi formulation ([Serre1953a](@cite), [Green1976](@cite)) and the two-stage step of [Shu1988a](@cite). Start a Gaussian pulse 16 cm high at 2 m. Give the water a rightward velocity of five times the elevation per second. The ends are closed. The function `surf_bed` gives positive depth below still water. The mask is the array of breaking flags. Check cells beyond 4 m to exclude a disturbance near the entrance. The solver chooses shorter steps within each 0.05 s observation interval. Subtract the still lake energy before measuring losses as a percentage of the initial wave energy.

[The pulse moves towards the gauge at 6 m over a smooth shoal. The bed rises by 26 cm along the flume. The vertical scale is enlarged.](@drawing:breaking_depth)

[tut_breaking-2](@example)

Read the steepest neighbouring surface difference divided by the spacing. The slope has passed 0.75 with no breaking closure. The numerical flux alone removes about one per cent of the wave energy. Use this run as the control. The equations keep the surface single valued even where a real wave might overturn.

## Change only the rule

Attach [`EddyViscosityBreaking`](@ref) with the rise ramp adapted from [Kennedy2000](@cite). Inspect the rule and closure on the solver. Sample the mask every 0.05 s and record the leftmost flagged centre beyond 4 m, so that the returning disturbance near the entrance cannot set the answer.

[tut_breaking-3](@example)

[Only the crest proxy at 0.44 starts before the gauge at 6 m. The default 0.855 misses the wave. The middle three rows use eddy viscosity. The roller uses the second row’s rule. The control measures the loss from the numerical scheme alone.](@drawing:breaking_criteria)

Only the crest proxy would start damping upstream. The same closure loses more than twice as much energy with that choice as with the rise test. These are sampled crossings. The solver also checks between observations. The slope or rise rule adds about 6.5 percentage points of loss over the control. This includes the effect of the changed profile on numerical dissipation. The final proxy mask covers one connected patch. Its zone number of 1.32 describes the contrast in depth across the patch and cannot replace the local threshold of 0.44.

## Change only the closure

Keep the slope or rise rule of Kazolea and Ricchiuto. Replace the eddy viscosity by the compressive roller inspired by [Kazakova2019](@cite). The roller mixes momentum only where the flow converges.

[tut_breaking-4](@example)

[The upper profiles separate as the wave shoals. The lower profiles magnify the change in elevation relative to the control. Both closures lower the crest, with the larger change for eddy viscosity.](@animation:breaking_surf)

Both closures first flag the wave at the same time and place. Read the highest elevation anywhere along the flume at 2.5 s. The smaller peak roller viscosity leaves a higher and steeper crest. A first crossing alone cannot determine how much energy the wave will lose.

## Test a missed crossing and halve the spacing

Restore the default crest threshold of 0.855. The depth average never reaches that fraction of the long-wave speed. The profile now agrees with the control even though the front has become steep. Use tracked crests and surface velocities to apply the original test. For the grid check the bare eddy constructor selects the same Kazolea–Ricchiuto rule as the middle run.

[tut_breaking-5](@example)

With the Kazolea–Ricchiuto rule, doubling the grid from 120 to 240 and then 480 cells reduces the changes in both position and energy loss. The last two positions differ by about a centimetre, but one sampling interval still separates the times. The losses differ by 0.78 percentage points. The fine control loses 0.11 per cent. Halve the interval in `surf_times` too, since stopping at different observation times can change the internal steps.

[Each gauge averages its two neighbouring cell levels. The dotted line marks the first sampled slope or rise flag at 1.70 s. The records nearly coincide at 6 m. At 7.25 m the sampled peak falls from 20.7 cm in the control to 19.1 cm with the roller and 18.8 cm with eddy mixing.](@drawing:breaking_gauges)

For a flume experiment compare first visible breaking with the flagged position and compare measured elevations with these traces. A single gauge cannot measure the total energy loss of the flume.

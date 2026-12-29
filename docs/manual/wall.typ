// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= A wave meets a wall <wall>

A _solitary wave_ is a single hump that travels without changing shape. Measure its height $a$ from still water and call the depth at rest $d$. In @fig-wall the wave has $a=0.5$~m and $d=1$~m. Let us put a gauge at the wall.

== A first answer <first-answer>

Use Julia 1.10 or later. WaterWaveBase describes the channel and names the physical quantities. WaveTimeSteppers advances the waves in time. Start Julia in any folder and run these lines once.

```julia
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("longwaves"; shared = true)
Pkg.add(["DispersiveWaterWaves", "WaterWaveBase"])
```

Start again with `julia --project=@longwaves` and run the program.

#example("first")

The crest travels at 3.836 m/s. The gauge reads 1.151 m above still water after 4.08 s. The crest would take only $15\/3.836=3.91$~s to reach the wall if it travelled alone. The water goes on rising after that instant.

The box repeats every $L=80$~m. The call #name("solitary_wave") returns a state and a speed. The crest starts at 25 m. The call #name("between_walls") adds its mirror image in the other half of the box. The first half becomes a channel with walls at 0 and 40 m. Julia counts from one, so point 257 lies at $256 dot 80\/512=40$~m. The call #name("evolve!") changes `w` in place and saves the state every hundredth of a second.

The program takes $β=0$ by default. For the other curve in @fig-wall replace the line defining `p` by `p = SerreGreenNaghdi(box; β=2/15)` and run the program again.

*New to Julia?* Type `\beta` and press Tab to get `β`. A dot applies a call to each entry, as in `round.(...)`. Options such as `β=2/15` follow a semicolon. A name such as `:strict` stands for the word itself. The final `!` in `evolve!` warns that the call changes its argument, here the wave `w`.

== What the program solves <motion>

Measure $x$ along the channel and $z$ upwards from still water. The bed lies at $z=-d$, the surface at $z=η(x,t)$. Write $H=d+η$ for the total depth, $u$ for the horizontal velocity averaged over that depth and $g$ for gravity. Subscripts denote derivatives.

*The water.* The volume flow per unit width past a section is $H u$. If more leaves a column than enters it, the level falls. Thus
$ η_t+(H u)_x=0. $ <continuity>

*The velocity.* When neighbouring columns move apart, the water between them sinks. Their vertical motion gives them extra inertia. The program carries this effect in a second velocity $q$ and recovers $u$ from
$ H q=H u-γ(H^3 u_x)_x,quad γ=1/3+β/2. $ <variable>
The factor $H^3$ comes from integrating the square of the vertical velocity over the depth. For uniform motion $q=u$. For a wave the answer at one point depends on the neighbouring columns.

*The force.* The rate of change of $q$ is minus the spatial derivative of a flux,
$ q_t+E_x=0,quad E=q u+g η-1/2 u^2-(3γ)/2 H^2 u_x^2-β/2 g(H^2 H_(x x)+H H_x^2). $ <second>
The first term transports $q$ with the water. Gravity drives water down a slope. Subtracting the horizontal kinetic energy leaves $u^2\/2$ from the two velocity terms when $q=u$. The term in $u_x^2$ accounts for the dependence of vertical kinetic energy on depth. The last term measures curvature and slope and vanishes in the classical model. Every term of $E$ has units m²/s².

*The choice.* Increasing $β$ strengthens both the inertia in @variable and the restoring force in @second. Their leading effects on the speed of long, low waves cancel. With $β=0$ these are the classical equations of #cite(<Serre1953a>,supplement:[p. 860]), #cite(<Su1969>,supplement:[p. 536]) and #cite(<Green1976>,supplement:[p. 244]); for shorter waves the choice $β=2\/15$ of #cite(<Clamond2015c>,supplement:[pp. 249–251]) improves that speed. We derive both effects in @principle and @small-waves.

*What is given.* Specify $η$ and $u$ at the start. The program forms $q$ from @variable and advances $η$ and $q$. Without damping or forcing these are all the equations it needs.

*Change the scale.* A run with $d=g=1$ gives results for any depth and gravity. Multiply horizontal distances and elevations by $d$, times by $sqrt(d\/g)$ and velocities by $sqrt(g d)$. The variable $q$ scales as a velocity too. Each derivative in $x$ divides by $d$ and each derivative in time multiplies by $sqrt(g\/d)$. The common factors of @continuity, @variable and @second are therefore $sqrt(g d)$, $d sqrt(g d)$ and $g$ respectively. Divide them out. For a forced sea the rates and noise must change units too.

== A wall is a mirror <mirror>

Imagine that the channel continues beyond the wall and a second crest comes towards the first. If the motion stays symmetric, no water crosses the place where the crests meet.

#proposition[Suppose a smooth solution of @continuity, @variable and @second of period $L$ is unique for its initial data. If $η$ is even and $u$ odd initially, they keep these symmetries throughout that solution. In particular
$ u=0 quad "and" quad η_x=0 quad "at" x=0 "and at" x=L\/2. $ <no-flow>] <symmetric>
#proof[Replace $η,u,q$ by $η(-x,t),-u(-x,t),-q(-x,t)$. Every derivative in $x$ contributes a minus sign. Thus $H^3 u_x$ and $E$ reflect without a change of sign, whereas $H u$ changes sign. The three equations hold again. The reflected solution has the same initial data, hence equals the original one by hypothesis. Both $u$ and $η_x$ are odd. An odd periodic function vanishes at zero and at $L\/2$, since its values at $±L\/2$ are equal and opposite.]

The program writes each field as a finite sum of sines and cosines. Reflection keeps the cosines and changes the sign of the sines. Equivalently it conjugates each Fourier coefficient. To add the mirror image, #name("between_walls") doubles the real part of the elevation coefficients and keeps twice $i$ times the imaginary part of the velocity coefficients. It then forms $q$ at the new depth. Adding two values of $q$ would in general give a different result.

At positive depth the velocity solves a positive definite linear system (@one-velocity). Its inverse varies smoothly with the depth. The ordinary differential equations for the coefficients therefore have a unique local solution. In a long computation check the velocity at both walls for growing errors. Random gusts would destroy the symmetry and are refused.

== Draw the gauge record <draw-wall>

Run these lines after the first program to draw the gauge trace of @fig-wall for one choice of $β$. Open `wall.svg` in a browser. The line across the trace marks one metre. The record runs from 0 to 8 s.

```julia
open("wall.svg", "w") do io
    println(io, """<svg xmlns="http://www.w3.org/2000/svg"
        viewBox="0 0 560 180" fill="none" stroke="#17365D">""")
    println(io, """<path d="M30 10V150H530 M30 50H530"
        stroke="#5C6670"/>""")
    points = ["$(30 + 62.5t),$(150 - 100y)"
              for (t, y) in zip(run.sample_times, climb)]
    println(io, """<polyline points="$(join(points, " "))"/>
        <g stroke="none" fill="#1C1C1C" font-size="14">
        <text x="1" y="55">1 m</text>
        <text x="22" y="172">0</text>
        <text x="220" y="172">Time (seconds)</text>
        <text x="526" y="172">8</text></g></svg>""")
end
```

== The law of the climb <law>

For the climb alone up to half a depth, measure the incident height in depths, $α=a\/d$. Use
$ η_max ≈ d (2α+α^2/2+3/4 α^3). $ <estimate>

*In a flume.* A 9 cm wave on 30 cm of water has $α=0.3$. The three terms give $30(0.6+0.045+0.02025)=19.96$ cm, or 20.0 cm to the nearest millimetre. The full equations give 19.8 cm. Both heights are measured above still water.

*What to compare.* The full Euler equations follow the velocity at every depth. They assume incompressible water without viscosity or vorticity. We write them in @full-water. The cheaper models of this library follow a whole column at once.

#figure(kind:table,placement:none,numbers-table("climbs"),caption:[Climb above still water divided by depth. The second column gives the full equations from #cite(<Cooker1997>,supplement:[p. 152, table 2]). Compare @estimate and the two long-wave models on the right.]) <climbs>

*In the laboratory.* The squares of #cite(<Maxworthy1976>,supplement:[p. 181, figure 4]) give a climb near $0.7d$ at $α≈0.3$. The triangles are meetings of two free waves. At $α≈0.5$ the experimental points in #cite(<Chan1970a>,supplement:[p. 88, figure 11]) lie near $1.25d$, beside a computed curve. The three terms give $1.219d$. These are readings from graphs, too coarse to decide between predictions a few millimetres apart in a small flume.

*Which answer to use.* Through $0.5d$ the three terms are within two per cent at the tabulated heights. For motion at the wall take the classical model. Neither model captures a thin jet. Above $0.5d$ use the full equations. At $0.7d$ even the three terms miss about 18 per cent.

== Why stop at three terms? <coefficients>

For small $α$ at fixed $β$ both models give
$ η_max/d=2α+α^2/2+c_3 α^3+c_4 α^4+…,\
  c_3=3/4-(15β)/8,quad c_4=(135β^2)/32-(51β)/4-3/8-27/8 log 2. $ <climb-law>
The cubic coefficient $c_3$ is $3\/4$ for the classical equations and $1\/2$ for the improved ones. For the full equations #cite(<Su1980>,supplement:[p. 519, Eq. (59b)]) found $3\/4$. This is why @estimate keeps the classical cubic. Adding the fourth term of a different model can make matters worse. At $α=0.5$ the classical fourth term alone subtracts $0.170d$.

#drawing("runup",placement:none,width:94%,caption:[Left, climb divided by incident height. The dotted curve is @estimate. Right, subtract $2α+α^2\/2$ from the computed climb in depths and divide by $α^3$. The dashed lines give $c_3+c_4 α$ for the two models.]) <fig-runup>

We computed seven of the eleven diamonds of @fig-runup at $α=0.1,0.2,0.3,0.4,0.45,0.5,0.525$ by reflecting a wave in conformal coordinates in the full equations (#cite(<Dyachenko1996a>,supplement:[pp. 73–77])). Doubling the grid changed the climb by less than $4 times 10^(-5)d$ and tightening the time tolerance by less than $10^(-10)d$. The five heights shared with @climbs agree within $0.0001d$. The four at $0.55,0.6,0.65,0.7$ come from #cite(<Cooker1997>,supplement:[p. 152, table 2]). At $α=0.525$ the full computation gives $1.3310d$.

At $α=0.0125$ the two points on the right give #number("third_classical") and #number("third_improved"). The lines give #number("third_classical_line") and #number("third_improved_line"). We derive the third coefficient for every equation in @climb-theorem, and both for these equations in @third-term.

== A wall of your own <own-wall>

By @far the tail falls by a factor $e$ over $ℓ=d sqrt((d+3γ a)\/(3a))$. In the first program $ℓ=1$~m. Start at least six such lengths from either wall. At $α=0.1$ and $0.5$ that left less than two parts in a million in the climb. Stop before the wave meets the other wall, about 14 s here. For another shape use `coefficients(p, η, u)` with functions of position or values at the grid points. Leave the other half at rest, then call #name("between_walls").

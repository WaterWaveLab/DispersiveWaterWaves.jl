// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Which equation for which wave? <trust>

A computation can go wrong in two ways. The computer may solve the equations badly, which @numbers shows how to detect. Or the equations may describe the water badly, and then no finer grid will tell. We sent the same waves through fourteen of the sixteen equations of @ladder and through the full equations of an ideal fluid. Two are missing. In the form `:aceves_sanchez` short waves grow over a hollow, and the equations of @regularised-section serve for fronts without crests. Here is what we learned.

== The short answer <choice>

#figure(kind:table,placement:none,{set par(justify:false);table(columns:(1.25fr,1.35fr,auto),align:(left,left,center),
  table.header([*Your wave*],[*Take*],[*Price*]),
  [You do not know yet],[`SerreGreenNaghdi(box; β=2/15)`],[1],
  [Troughs, or low waves of many lengths],[`WhithamGreenNaghdi(box)`],[#number("cost_wgn")],
  [Low waves, many runs],[`Boussinesq(box, :nwogu)` or `:beji_nadaoka`],[1/#number("cost_boussinesq")],
  [A low wave or a trough that runs one way],[`Whitham(box)`],[1/50],
  [A long hump that runs one way],[`BenjaminBonaMahony(box)`],[1/50],
  [A wave at a wall],[@estimate, or `WhithamGreenNaghdi(box)`],[#number("cost_wgn")])},
  caption:[Where to begin. The price is the time of one evaluation on 1000 points over that of the first row. @cost-table has the details.]) <short-answer>

A wave is low here up to about a fifth of the depth. A hump is long when its number @ursell is about 5 or more. For the shallow water front without crests see @regularised-section, and for thin layers with a large surface tension @kawahara-equation.

*Take two* when you do not know. Two equations from different families disagree by about what both neglect. Their distance warns, but it does not bound the error. At a wall all of them err to the same side (@fig-steady).

== Sixteen humps and troughs <beside-full>

The waves start as humps $a sech^2(f x)$ or as troughs of the same shape, less their mean, with the velocity $ψ_x=sqrt(g\/d)η$ of a wave that runs to the right. The heights $a$ go from a tenth to four tenths of the depth and the lengths $λ$ at half the height from one to ten depths. We follow each wave over 3 to 60 units $sqrt(d\/g)$, until it has changed its shape. Six of the humps are those of #cite(<Moldabayev2015>,supplement:[p. 103, table 1]). The error is the root mean square of the difference from the full equations at the end, divided by that of the elevation.

#drawing("humps",placement:auto,width:99%,caption:[Error at the end of the run in per cent. The first row leaves out every product and keeps the exact speed of each small wave. A cross marks a run that became too sharp for the grid. The smallest error of each column is bold.]) <fig-humps>

The full equations were solved twice, by a conformal map (#cite(<Dyachenko1996a>,supplement:[pp. 73–77])) and in physical space (#cite(<Craig1993>,supplement:[p. 75, Eqs. (2.5a)–(2.5b)])), with two programs written apart. Their elevations at the end agree within $4 times 10^(-8)d$. In the long-wave equations twice the points and a tolerance a hundred times smaller move no number of @fig-humps by more than 0.03.

*What do the rows tell?* Leaving out all products fails first. After 60 units the error in the first row is as large as the hump. Among the equations for one direction none is good everywhere. That of #cite(<Korteweg1895>) makes a short trough shed waves which run the wrong way (@fig-failures). That of #cite(<Whitham1967a>) follows the trough and turns the high hump into a spike. For a hump up to a fifth of the depth the number @ursell decides between them. Up to 1 the speed of short waves matters more, and the equation of Whitham wins. From 5 on steepening matters more, and the older equations (such as #cite(<Benjamin1972a>)) win. At four tenths of the depth all of them miss by more than ten per cent.

#drawing("failures",placement:auto,width:96%,caption:[Two waves after 20 units $sqrt(d\/g)$. On the left a trough that began $0.2d$ deep and $2.2d$ long, on the right a hump that began $0.4d$ high and $3.5d$ long.]) <fig-failures>

The systems with products of two fields know both directions. With the numbers of #cite(<Nwogu1993>) or of #cite(<Beji1996>) the error stays below ten per cent up to a fifth of the depth, but for one short trough. The exact speed of small waves alone does not help much. The systems `:dinvay` and `:hur_pandey` (#cite(<Dinvay2018>,supplement:[pp. 249 and 253])) have it and do no better on humps. In troughs `:dinvay` keeps up with them.

With every power of the elevation and a good speed the errors drop once more. The improved equations of #cite(<Clamond2015c>) with $β=2\/15$ are first or second on thirteen of the sixteen waves and the Whitham–Green–Naghdi equations of #cite(<Duchene2017>) on twelve. The first follow high humps better and the second troughs. With $β=0$ (#cite(<Serre1953a>)) short waves run too slowly, and most of the gain is lost.

== Solitary waves, the climb and trains <steady-errors>

A steady wave tests one property at a time. An independent program gave us solitary waves and trains of the full equations. @fig-steady shows how far each of our equations is from them, and from the climb at a wall.

#drawing("steady",placement:auto,width:99%,caption:[Errors in per cent. The first column gives the $k d$ at which the speed of a small wave is wrong by one per cent. The width is that at half the height. The trains stand at half of the greatest height that the full equations allow for their length. A dash marks what an equation does not have.]) <fig-steady>

The speed of a solitary wave is nearly right in all of them. The width is not. Whitham's wave of half a depth is only half as wide as it should be. From two tenths of the depth on every equation gives too low a climb at the wall, and the error grows with the height. For the equations of Serre, @fig-limits and @limits-table say more.

#drawing("limits",placement:auto,width:99%,caption:[Solitary waves of the equations of Serre beside those of the full equations with the same height. On the left the shape for $a=0.5d$. On the right three differences. Dashed lines have $β=0$ and solid ones $β=2\/15$. Circles mark the momentum and squares the highest climb at a wall. The speed is the same for both.]) <fig-limits>

#figure(kind:table,placement:none,numbers-table("limits",compact:true),caption:[Differences from the full equations in per cent, for solitary waves of the height $a$. The width is that of the wave at half its height.]) <limits-table>

The formula $c=sqrt(g(d+a))$ stays within one per cent up to $a=0.5d$ and within two per cent up to $a=0.7d$. The shape is another matter. A classical wave of half the depth is #number("widthOld") per cent too wide and carries #number("momentumOld") per cent too much momentum. The corresponding excesses for the improved wave are #number("widthNew") and #number("momentumNew") per cent.

At a wall the order is reversed. The classical equations have the right law of the climb through the third order (@third-numbers), and at $a=0.5d$ their error is a little more than half of that of the improved ones. The climbs of the full equations are those of #cite(<Cooker1997>,supplement:[p. 152, table 2]). None of our equations describes the thin jet that rises when a higher wave meets a wall.

*Trains.* @train-errors compares waves at 10, 30, 50, 70 and 90 per cent of the greatest height in the full equations for each wavelength $λ$. The speed of a short train and the level of its crest can tell different stories.

#figure(kind:table,placement:none,numbers-table("trains",compact:true),caption:[Largest absolute errors of the equations of Serre in per cent. Read three columns for $β=0$, then three for $β=2\/15$. Each group gives speed errors through 50 and 70 per cent of limiting height, then crest error through 90 per cent.]) <train-errors>

At ten depths and longer the classical speed stays within one per cent through half height. At four depths it misses even for the lowest wave. The improved speed stays within one per cent through 70 per cent at every length tried. The highest short crest is still about eight per cent too low.

== What does it cost? <price>

#figure(kind:table,placement:none,numbers-table("cost",compact:true),caption:[The hump of the height $0.2d$ and the length $10d$ over 60 units on 1000 points with `rtol=1e-6`. The times are multiples of those of the first row, on one thread.]) <cost-table>

The equations with every power solve for the velocity at each evaluation, in some ten passes (@velocity-search). This makes one evaluation about #number("cost_boussinesq") times dearer than in a system with products. The number of evaluations changes little from one equation to the next. Only that of Kawahara, whose shortest waves run fastest by far, needs nine times as many.

== Will the short waves travel at the right speed? <initial-sea>

In water 4000~m deep a wave 200~km long passes the check. One 100~m long runs 89 per cent too slowly in the equations of Serre with $β=0$. A finer grid cannot help.

Before a run the solver compares the speed of each small wave in your equations with the full one, $sqrt(g\/k tanh(k d))$ or @tension with surface tension. For the equations of Serre and $x=k d>0$ the absolute relative error is
$ abs(sqrt(x/(tanh x) (1+β x^2\/2)/(1+γ x^2))-1). $ Each mode $j>0$ contributes $2 abs(hat(η)_j)^2$ to the variance, counting both directions. The mean and velocity do not count. For a number type `T`, if the root mean square about the mean is within `eps(T)` times the depth, the sea counts as flat. A flat start passes even under noise.

Both `evolve!` and `TimeStepper(p, w; …)` accept the option `regime_check`. With the default `regime_check=:strict` the solver warns if more than a tenth of the variance travels at a speed wrong by over 2.5 per cent. It stops with a `RegimeValidityError` if more than a tenth has an error above 10 per cent. To study the failure of the theory use `:warn` to continue with a warning or `:off` for silence.

For instance, on a period $2π$ with $d=1$, $β=0$ and zero velocity, the single wave $0.01 cos(2x)$ goes #number("slow2") per cent too slowly. In exact arithmetic the warning share is one and the stopping share zero. The wave $0.01 cos(3x)$ goes #number("slow3") per cent too slowly and stops the run.

*Two checks of the height.* The equations for one direction with the option `:quadratic` or `:cubic` let high water run at the speed $c_0+f'(η)$ in place of @simple-force. The same two limits apply to this error, where each place counts with the square of its elevation about the mean. The option `:full` passes always. In a system with products long water below its level can turn small waves into growing ones (@growth). The solver looks at the lowest place of the surface and stops if any wave of the grid would grow there.

For `result = evolve!(w, p, duration)` read `regime_check`, `warn_share` and `stop_share` in `result.restart.model`. A restart keeps the equations and the original check. Give a new duration to check the present surface again. A pressure or the motion itself can produce short waves later.

*What the checks do not see.* They judge speeds. The wave of @tutorial-wall passes them in five equations, and all five keep it too low at the wall.

For many equal steps make one stepper and reuse it. Each call to `step!` changes `w`. Here ten steps take the wave to time 0.1. The last line concerns the surface at the start alone. A single long cosine has no share above the stopping limit, up to rounding.

#example("steps")

== What the equations leave out <left-out>

*Breaking.* The flat-bed periodic equations of @ladder conserve energy as long as the waves are smooth, and solitary waves of the full equations end at $a≈0.833d$ (#cite(<Williams1981>,supplement:[p. 157])). Those periodic models omit breaking dissipation (see @variable-bed-multilayer for surf-zone roller and eddy-viscosity breaking closures); the equations of @regularised-section lose energy only at a front while the grid can follow it.

*An uneven bed.* The depth is constant in the periodic ladder of @ladder. For steep slopes, submerged bars, and moving beds use the uneven-bed and finite-volume solvers of @variable-bed-multilayer and @finite-volume.

*The second direction.* The benchmark comparison of @ladder runs waves along one line. For two-dimensional waves, oblique interactions, and rectangular basins see @gsgn-2d and @discretizations.

*Friction.* The rates of @losses are given by the user and do not come from a law of friction (see @community-models for viscous potential boundary-layer damping).

*Vorticity.* The depth-averaged shallow-water models assume uniform horizontal flow over depth; for vertical shear and multi-layer velocity profiles see `MultilayerNonhydrostatic` in @variable-bed-multilayer.

*A dry bed.* The spectral solver of @ladder requires positive depth on all $M$ points of @truncated, and a dry trial has no velocity. For wet–dry shorelines and dry-bed dam breaks use the positivity-preserving `FiniteVolumeSolver` of @finite-volume or the dry-front `DiscontinuousGalerkinSolver` of @cg-dg-methods.

== Before you publish a number <before-publishing>

Repeat the run with twice as many points and with `rtol` a hundred times smaller. Both changes should leave your number alone. Look at the short waves of the result (@points) and at the energy (@integrals). Make the box longer and see that nothing returns from its other end. Then change the equation. If the last change moves your number more than you can accept, the water needs the full equations.

*Problem 3. Can a fine grid rescue the wall experiment?* A wave half a metre high runs over one metre of water. In the classical computation the wall gauge reads 1.15 m. Doubling the grid and tightening the step tolerance leave the first three digits unchanged. Would you quote the result for an ideal fluid to the nearest centimetre?

*Answer.* The refinement checks the numerical solution of one model. For $a=0.5$ m, @estimate gives about 1.22 m and the full calculation 1.24 m. The discrepancy of about 9 cm between the classical and full equations survives grid refinement. For a laboratory comparison the incident profile and the gauge itself must also be checked.

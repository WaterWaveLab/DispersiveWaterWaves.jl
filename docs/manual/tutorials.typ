// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Tutorials <tutorials>

Each section below starts from a decision and ends with a check of it. On the way one sensible step goes wrong, and you will see how to notice it. The parts of a program follow one another in one session. Write down your guess before you run a part.

== Is the wall high enough? <tutorial-wall>

A solitary wave 1.6 m high comes over 4 m of still water and meets a vertical wall. The top of the wall stands 3.65 m above still water. Does the water run over it?

*Bet by hand.* Very low waves pass through one another unchanged. A wall acts like the mirror image of the wave, which comes from the other side at the same moment (@mirror). At the wall the two heights add.

#example("tut_wall-1")

#drawing("harbour_section", placement:none, width:98%, caption:[The wave starts 80 m from the wall. The drawing shows the physical half of the 320 m periodic box with the vertical scale enlarged. The other half holds the reflected image.]) <fig-harbour_section>

By this rule 45 cm of the wall stay dry. But a wave of 40 per cent of the depth is not very low.

*Compute the climb.* The crest starts 80 m from the left end, and the wall stands in the middle of the box, at 160 m. The run gives the wave time to reach the wall and to come back. The last line of the function reads the level at the wall at 1601 moments.

#example("tut_wall-2")

#animation("wall_return", placement:none, width:98%, caption:[The Serre wave climbs the wall, reaches its highest level at 11.06 s and returns to the left. The dashed line gives the height to test for overtopping. (Animated on the online tutorial page.)]) <fig-wall_return>

The water climbs 38 cm higher than the bet and stays 7 cm below the top. Would you stop here?

#drawing("wall_gauge", placement:none, width:98%, caption:[The wall gauge in the Serre calculation gives 1601 readings. Even the highest reading falls 6.7 cm short of the wall top. Can the choice of equation change the answer?]) <fig-wall_gauge>

*Ask for a second opinion.* Alongside the classical system of #cite(<Serre1953a>), take four more equations from @ladder: the dispersion-improved system of #cite(<Clamond2015c>), the Whitham–Green–Naghdi system of #cite(<Duchene2017>), the Boussinesq system of #cite(<Peregrine1966>) and the Whitham–Boussinesq system of #cite(<Dinvay2018>). Before each run the solver checks the speeds of the small waves (@initial-sea), and it stays silent.

#example("tut_wall-3")

All five say that the wall holds. It does not. In the full equations this wave climbs 0.9237 depths by #cite(<Cooker1997>,supplement:[p. 152, table 2]). The water runs over the top.

What was the mistake? We took agreement for a proof. All five equations drop terms of the same order, and at a wall all of them lose height (@fig-tut_wall). The answers lie 18 cm apart, and the truth lies outside. The check was silent because it judges speeds and not climbs.

#drawing("tut_wall",placement:none,width:80%,caption:[The band shows the climb predicted by five models divided by twice the incident height. The diamonds give full Euler calculations. At a height of 0.4 depths the Euler climb exceeds the wall top.]) <fig-tut_wall>

*Find the missing part.* All equations share the first two terms of the climb with the water. By @universal-climb and @third-numbers the third is $3a^3\/(4d^2)$ in the full water-wave equations (#cite(<Su1980>,supplement:[p. 519, (59b)])) and in the first and the third of our five equations. The others have $1\/2$, $-1\/2$ and $-1\/2$ in place of $3\/4$. For a wave of 40 per cent the terms after the third matter too, and there even the best two fall short. Take the three terms of the water and test them on the published climbs.

#example("tut_wall-4")

Up to half a depth the formula stays within 1.6 per cent of the water. For our wave this makes 6 cm either way. The wall needs at least 3.77 m, and more if splashes count.

*Go past the edge.* Let the wave be 2.4 m high, six tenths of the depth. Guess first whether three terms still do.

#example("tut_wall-5")

They miss half a metre. The water rises at the wall as a thin sheet, which no equation for long waves describes. Above half a depth take the full equations or an experiment.

*Use your own wave.* Measure the height of the incoming wave alone, before the reflected one returns, and count it from still water. Take the depth in front of the wall. The bed must be nearly flat over several wavelengths. A solitary wave of the full equations ends at 0.83 depths (#cite(<Williams1981>,supplement:[p. 157])), and waves on a beach break much earlier. Then double the points and tighten `rtol`. The climb should stay. Air, spray and the give of the wall are not in the equations.

== How many digits can I trust? <tutorial-digits>

Two solitary waves, 1 m and 0.7 m high, run towards each other over 2 m of still water. The channel is 120 m long and closes on itself, so they meet again and again. You need the surface after one minute to 0.3 mm. How will you know that you have it?

*Count the meetings by hand.* In the classical equations of #cite(<Serre1953a>,supplement:[pp. 861–864]), a solitary wave of height $a$ over the depth $d$ runs at $sqrt(g(d+a))$, here at 5.4 m/s and 5.1 m/s. The crests start 50 m apart and close in at 10.6 m/s. From one meeting to the next they share the whole length of the channel.

#example("tut_digits-1")

#drawing("opposing_crests", placement:none, width:98%, caption:[Both crests rise above still water. The depth-averaged velocity points right under the taller crest at 35 m and left under the smaller one at 85 m.]) <fig-opposing_crests>

Each meeting holds both crests back a little (@lag) and leaves small waves behind them, see #cite(<Su1980>,supplement:[p. 509]). No formula gives the surface after five meetings.

*Check the energy.* Put 257 points along the channel, one every 47 cm. The option `rtol` says how careful the steps in time are. Begin with a loose `1e-3`.

#example("tut_digits-2")

#drawing("five_meetings", placement:none, width:98%, caption:[Follow each ridge upwards in time, continuing at the opposite edge of the channel. The ridges cross five times. This separate run uses the improved Serre equations with 513 points and a relative tolerance of one part in a million.]) <fig-five_meetings>

The exact motion keeps the energy by @constants. The run changes it by 0.008 per cent, and you allow 0.03 per cent of the height. Would you stop here?

*Run the film backwards.* Without friction and gusts the equations run backwards as well as forwards. Turn the velocity round with #name("reverse_flow!") and go on for one more minute. The two crests should then stand where they started. This check needs no formula either.

#example("tut_digits-3")

The loose run misses the start by twice what you allow. Its surface after one minute was indeed #number("digits_loose") mm off, measured against the same 257 points with `rtol=1e-11`. The energy is one number for the whole channel, and it hardly feels a crest in a slightly wrong place. With `rtol=1e-6`, which is also the default, the way back is right to a tenth of a micrometre. Would you stop now?

*Save some points.* A quarter of the points would make the run cheaper. Let the new check decide. Take 65 points, one every 1.85 m, and keep the careful steps.

#example("tut_digits-4")

The check is content, and the surface is wrong by 11 mm. How can that be? So few points leave out the short waves that make a crest sharp. The waves that remain obey projected Galerkin equations of their own, which keep an energy by @general-constants (#cite(<Gottlieb1977>,supplement:[p. 17])) and run backwards just as well. The way back tests the steps in time. It knows nothing of waves that were never there (@fig-tut_digits).

#drawing("tut_digits",placement:none,width:99%,caption:[On the left the steps in time become more careful, on the right the number of points grows. The way back follows the error of the surface on the left and misses it on the right. The shortest waves see it.]) <fig-tut_digits>

*Double the points.* So change the points as well, and double them until the surface stays.

#example("tut_digits-5")

#animation("grid_return", placement:none, width:98%, caption:[The upper profile follows the fifth meeting on 513 points. The lower curves show maximum differences from this run on a logarithmic scale. Each profile is evaluated at the same 257 positions. Only the 257-point grid finishes below the dotted line marking 0.3 mm. (Animated on the online tutorial page.)]) <fig-grid_return>

The first two doublings move the surface by more than you allow. The third moves it eighty times less, so 257 points are enough. The shortest waves tell the same story from a single run. They compare the last five coefficients of the elevation with the largest one, as in @points. For a smooth wave such coefficients shrink faster than any power of the wavenumber (#cite(<Shen2011>,supplement:[pp. 34–36, Theorems 2.1–2.3])) and by a nearly steady factor from one to the next, see #cite(<Boyd2001>,supplement:[pp. 45–46, theorem 5]). On 65 points a share of 0.005 was the warning.

Now you have your 0.3 mm, but of what? The last line repeats the run in the Whitham–Green–Naghdi equations of #cite(<Duchene2017>) (@wgn-equations), and the surface moves by 22 cm. More points will not close this gap. Your digits belong to the equation and not to the water. By @limits-table the speed of a solitary wave half as high as the depth is 0.7 per cent too large here. On a way of 325 m this puts the crest more than 2 m from its place.

*Check your own run.* Make `rtol` smaller until the way back misses the start by much less than you allow. With friction or gusts there is no way back. Then compare with a run whose `rtol` is a hundred times smaller. Next double the points until the surface stays, and see that the share of the shortest waves is small at the end. Report the last change of your number beside the number. At the end ask how much of it belongs to the water (@trust).

== Which equation may I use for my wave? <tutorial-equation>

A short trough, 0.2 m deep and 2.8 m wide at half its depth, starts moving to the right over 2.0 m of still water in a 200 m channel. You want the surface after 2.3 s. Its depth is only a tenth of the water depth, so the wave looks low. May you run it in the equation of Korteweg and de Vries?

*Bet by hand.* Two dimensionless numbers govern a long wave of height $a$ and length $λ$ over depth $d$ by #cite(<Ursell1953>,supplement:[pp. 685–687]): the height ratio $a\/d$ and the length ratio $d\/λ$, combined in the Ursell number @ursell. For this trough $a\/d = 0.1$ looks small, yet $λ\/d = sqrt(2) ≈ 1.4$ is short, so $(d\/λ)^2 = 0.5$ is not small and $"Ur" = 0.2$.

#example("tut_equation-1")

Compare the small-wave speeds in the Benjamin–Bona–Mahony equation (BBM) of #cite(<Benjamin1972a>), Eq. (1.2), the Serre–Green–Naghdi equations (SGN) of #cite(<Serre1953a>) and the improved equations of #cite(<Clamond2015c>).

#drawing("trough_speeds", placement:none, width:98%, caption:[The Whitham curve gives the exact linear phase speed in both panels. Only the Korteweg–de Vries curve (KdV) changes sign. The right panel expands the vertical scale to show how the correction changes the Serre speed.]) <fig-trough_speeds>

In the equation of Korteweg and de Vries, a small wave of wavenumber $k$ travels at $c_0 (1 - (k d)^2 \/ 6)$ (@ladder). At $k d = 4.4$ that formula gives $-2.29 c_0$: short components run backwards at more than twice the long-wave speed. Write down your guess first: will the small amplitude save the run, or will those backward components spoil it?

*Meet the guardrail.* Build the trough as in #cite(<Moldabayev2015>,supplement:[p. 103, table 1]) on 1025 points, pair it for two-way runs with the linear right-going mode current $hat(u)(k) = (C(k)\/d) hat(η)(k)$ using the exact phase speed $C(k)$ from `frequency`, and call `evolve!` with `KortewegDeVries`. Before the first step, the solver compares the speed of every mode in the starting surface against the full equations (@initial-sea).

#example("tut_equation-2")

The library refuses to run and throws `RegimeValidityError`. More than a quarter of the trough's surface variance lies at wavenumbers where the equation's speed misses the full water-wave speed by over 10 per cent, and the message already suggests a stronger model.

*Try the wrong cure.* A tempting shortcut is to silence the check with `regime_check=:off`. The equation runs in a fraction of a second, stays smooth, and conserves volume and energy. Look at the surface behind the starting place, to the left of 90 m, where a right-going trough should leave the water nearly calm.

#example("tut_equation-3")

Silencing the check produces a spurious train of waves 3.4 cm high running backwards to the left, seventeen per cent of the starting trough depth, while the real crest behind the trough shrinks to 7 cm instead of 10 cm (@fig-tut_equation, left). Against the matching right-going full-Euler solution, the root-mean-square error is 76 per cent. Doubling the grid or tightening `rtol` changes nothing: the computer has solved the wrong equation accurately.

#drawing("tut_equation",placement:none,width:99%,caption:[On the left, the short trough after $5 sqrt(d\/g)$ beside the matching right-going full-Euler solution: silencing the speed check in `KortewegDeVries` sends a spurious wave train backwards while `WhithamGreenNaghdi` hugs the water within 4.2 per cent. On the right, the high hump after $20 sqrt(d\/g)$: `Whitham` rises into a breaking spike while `SerreGreenNaghdi` with $β = 2\/15$ stays within 5.3 per cent of full Euler.]) <fig-tut_equation>

The file `data/tut_equation.csv` in the manual sources gives the plotted elevations divided by the still depth. The third column holds the full Euler profiles. The last column gives Whitham–Green–Naghdi for the trough and improved Serre for the hump.

*Move up the ladder.* Keep the default `regime_check=:strict` and pass four stronger equations to `solve_trough`: `Whitham` for one direction with exact linear dispersion, `Boussinesq` with `:nwogu` for low two-way waves, `SerreGreenNaghdi` with $β = 2\/15$, and `WhithamGreenNaghdi` with every power of the elevation and exact linear dispersion.

#example("tut_equation-4")

#animation("trough_motion", placement:none, width:98%, caption:[The upper row follows the short trough in the Whitham–Green–Naghdi equations. The lower row subtracts that surface from each of the three other predictions. Positive differences mark places where the other model gives a higher surface. (Animated on the online tutorial page.)]) <fig-trough_motion>

All four pass the check without a warning. The backward wave drops to the 0.3 cm background level and the crest rises to 10 cm. Against the matching right-going full-Euler solution, the error falls from 76 per cent in `KortewegDeVries` to 10.2 per cent in `Whitham`, 7.8 per cent in `SerreGreenNaghdi` with $β = 2\/15$, 5.3 per cent in `Boussinesq` with `:nwogu`, and 4.2 per cent in `WhithamGreenNaghdi`. Even without full-Euler data, comparing two rungs exposes the failure at once: `KortewegDeVries` disagrees with `WhithamGreenNaghdi` by 75 per cent, while the improved Serre equations stay within 7 per cent.

*Flip the wave.* Since `Whitham` passed the speed check and beat `KortewegDeVries` by more than seven to one on the short trough, does it win on every wave? Test a high, wider hump ($a\/d = 0.4$, $λ\/d ≈ 3.5$, $"Ur" = 5$, the steepest wide hump in @fig-humps) evolved for about 9 s ($20 sqrt(d\/g)$).

#example("tut_equation-5")

Here the ranking reverses. The `Whitham` equation keeps the exact linear speed, yet its quadratic nonlinearity triggers the height warning on 48 per cent of the variance; running it anyway sharpens the crest into a breaking spike 1.6 m tall, nearly double the 0.84 m full-Euler crest (82 per cent error), in line with finite-time wave breaking in #cite(<Hur2017>,supplement:[p. 412, theorem 1.1]) (@fig-tut_equation, right). Meanwhile `SerreGreenNaghdi` with $β = 2\/15$ passes silently and keeps a smooth 0.82 m crest, within 5.3 per cent of the matching full-Euler solution.

*Choose for your own wave.* Compute $a\/d$, $λ\/d$ and $"Ur" = a λ^2 \/ d^3$ before choosing an equation, and treat a `RegimeValidityError` as a signal to change the model rather than to pass `regime_check=:off`. Across all sixteen test waves in @choice and @fig-humps, start with `SerreGreenNaghdi(box; β=2/15)`, switch to `WhithamGreenNaghdi(box)` for short troughs or broadband low waves, and take `Boussinesq(box, :nwogu)` for many fast runs of low waves ($a\/d lt.eq.slant 0.2$). When in doubt, run two models from different families and compare their surfaces (@before-publishing).

== Does my bore have crests? <tutorial-front>

A stream 0.40 m higher than the still water ahead enters a 2.0 m deep canal. The canal bank stands 0.55 m above still water. Will the bore stay below the bank, or will crests run over the top?

*Bet by hand.* Behind the front the depth is $H_0 = 2.4$ m, a ratio of 1.20 over the still depth $d = 2.0$ m. Hydrostatic shock balance predicts a bore moving at $sqrt(g H_0 (H_0 + d) \/ (2 d)) = 5.09$ m/s, advancing about 102 m in 20 s, with the water behind it flat at 0.40 m, fifteen centimetres below the 0.55 m bank. Yet laboratory measurements by Favre, reported by #cite(<Peregrine1966>,supplement:[p. 321]), show that a step smaller than $0.28 d$ forms an undular bore with unbroken waves rather than a turbulent roller. For the Serre equations the modulation formula @first-crest of #cite(<El2006>,supplement:[p. 10, (54)]) gives a leading crest of 0.80 m, twice the step and well above the bank. In the next part we define a small helper `bore_metrics` to measure the crest, slope, and front position for any model in the library.

#example("tut_front-1")

Predict the highest water level after 20 s. Will it stay near 0.40 m above still water or pass the bank at 0.55 m?

*Follow the front without dispersion.* Start a smooth step at $x = 200$ m inside a 400 m periodic channel, with a gentle rear transition at 80 m and the simple-wave current $2(sqrt(g H) - sqrt(g d))$ (@bore-section). Run `RegularisedSaintVenant` for 20 s on 513 points (0.78 m apart), where every small wave travels at $sqrt(g d)$ with zero dispersion by #cite(<Clamond2018>,supplement:[p. 240, (18)–(25)]). Evaluate the elevation on 8001 places to read the peak, the steepest slope, and the half-height position of the front.

#drawing("canal_inflow", placement:none, width:98%, caption:[The initial plateau rises 40 cm above still water between a gentle slope at 80 m and a steep front at 200 m. The current carries the front to the right. The dashed line marks the bank.]) <fig-canal_inflow>

#example("tut_front-2")

The water rises to 0.40 m, stays fifteen centimetres below the 0.55 m bank, and puts the front at 301.5 m, within 30 cm of the hand travel distance 301.8 m. No crests appear. Would you trust the bank and stop here?

*Ask a dispersive equation.* Keep the exact same starting front, channel, grid and duration, and switch the one argument from `RegularisedSaintVenant` to `SerreGreenNaghdi`.

#example("tut_front-3")

#animation("bore_crests", placement:none, width:98%, caption:[The leading Serre–Green–Naghdi crest (SGN) rises above the bank while the regularised Saint-Venant front (RSV) stays below it. Both runs use 513 points. The bank is a reference level and neither run models overflow. (Animated on the online tutorial page.)]) <fig-bore_crests>

Now the front breaks into a train of crests (@fig-tut_front, left). By 20 s the leading crest already reaches 0.64 m, nine centimetres above the 0.55 m bank, and it is still rising towards the 0.80 m limit. Why did the two equations disagree by 24 cm on the same front? Because a modest bore below $0.28 d$ sheds excess energy into dispersive waves rather than turbulent dissipation. Having no dispersion, `RegularisedSaintVenant` leaves the water in one flat step; it tracks the mean depth behind the front and the speed of the bore, never the highest water of an undular bore.

#drawing("tut_front",placement:none,width:99%,caption:[The leading Serre–Green–Naghdi crest exceeds the bank at 20 s. Read the right panel from right to left as the grid gets finer. The maximum front slope stays near 0.103 in Serre–Green–Naghdi and increases from 0.17 to 0.34 in regularised Saint-Venant.]) <fig-tut_front>

*Widen and narrow the spacing.* Test what happens to the front of `RegularisedSaintVenant` when you run the same 20 s bore on 257, 513 and 1025 points (spacings 1.56 m, 0.78 m and 0.39 m).

#example("tut_front-4")

Across all three grids the front stands at the exact same place, 301.5 m, and the water behind it stays near 0.40 m. Yet the steepest slope refuses to settle (@fig-tut_front, right): widening the points from 0.39 m to 1.56 m flattens the slope from 0.34 down to 0.19, while narrowing the spacing makes the front steeper every time. By @no-front, these equations admit no smooth travelling front between two different depths. The true travelling bore has a vertical tangent at one point where energy is dissipated by #cite(<Pu2018>,supplement:[pp. 1361–1363]), and smooth fronts reach a vertical slope in finite time by #cite(<Liu2019>,supplement:[pp. 4366–4367, theorem 5.2]). A smooth Fourier solver steepens the front only as far as the grid allows, leaving grid-scale ripples behind it so that the slope belongs to the grid rather than the water (@regularised-section).

*Compare grid refinement with dispersion.* Run the exact same three grids in `SerreGreenNaghdi`, and follow the bore to 30 s to watch the leading crest continue growing.

#example("tut_front-5")

With dispersion, all three grids agree to the millimetre on the leading crest (0.642 m) and to three digits on the steepest slope (0.103), because dispersion sets a physical width for every crest independent of the grid spacing (@points). At 30 s the leading crest has climbed to 0.70 m, still approaching the 0.80 m height of @first-crest (and at longer times can slightly exceed it, as #cite(<Pitt2018>,supplement:[p. 75]) noted).

*Choose for your own bore.* Measure the step ratio $Δ h \/ d$ first. Below about 0.28, a real bore is undular by #cite(<Peregrine1966>,supplement:[p. 321]): take `SerreGreenNaghdi` to predict the highest water, leave enough room behind the rear slope so the periodic ends do not meet, and check the short-wave tail. Use `RegularisedSaintVenant` when you want the mean depth behind a bore and the speed of its front without crests, never to read the highest water of an undular bore or the slope of the front.

#include "tut_discretizations.typ"
#include "tut_2d_deep_whitham.typ"

#pagebreak(weak:true)
== When does a shoaling wave break? <tutorial-breaking>

A gauge stands six metres along a flume. A pulse travels towards it as the water shallows from 40 to 14 cm. Would you start damping the wave before it reaches the gauge? Choose a rule for the first crossing, then measure what that choice costs in energy. Use one Julia session for the five parts, with lengths in metres and times in seconds.

#drawing("breaking_depth",placement:none,width:88%,caption:[The crest starts at 2 m. The bed rises by 26 cm and the dashed line marks the gauge at 6 m. The vertical scale is enlarged.]) <fig-breaking_depth>

*Bet by hand.* Imagine a front with total depth $H=0.25$ m, slope magnitude 0.38, rise rate 0.90 m/s and depth-averaged velocity 0.72 m/s. Its long-wave speed is $c=sqrt(g H)≈1.57$ m/s. Either a slope of 0.35 or a rise of $0.65 c$ suffices at onset in the rule adapted from #cite(<Kazolea2018a>) and #cite(<Kazolea2024>). Only the slope passes. The rise also falls short of the separate limit $c\/1.47$ of #cite(<DAlessandro2008>) at zero reference velocity. For a patch with depths of 20 to 30 cm the ratio $r=1.5$ gives a zone Froude number $sqrt(r(r+1)\/2)≈1.37$.

The crest test of #cite(<Barthelemy2018>) needs a tracked crest and surface velocity. Crest speed varies even in deep water, as #cite(<Banner2014>) observed. Here we have a depth average. Try the proxy $u\/c$ with an illustrative threshold of 0.44, just below the estimated ratio 0.46. Keep the original threshold for a check at the end.

#example("tut_breaking-1")

Which rule will first flag the travelling pulse? See @breaking-rules for all three tests.

#pagebreak(weak:true)
*Follow the pulse without breaking.* Start a Gaussian pulse 16 cm high. Give the water a rightward velocity of five times the elevation per second. Use the elliptic Serre–Green–Naghdi formulation of @finite-volume (#cite(<Serre1953a>), #cite(<Green1976>)) and the two-stage step of #cite(<Shu1988a>,supplement:[p. 446, (2.15)]). The ends are closed and `surf_bed` gives positive depth below still water. Subtract the still lake energy. The mask is the array of breaking flags. Sample beyond 4 m to exclude the returning disturbance near the entrance. Each 0.05 s observation interval contains shorter steps chosen by the solver.

#example("tut_breaking-2")

The steepest neighbouring difference divided by the spacing reaches 0.82. The surface remains single valued. The control loses about one per cent of the wave energy through the numerical scheme.

#pagebreak(weak:true)
*Change only the rule.* Attach the eddy closure adapted from #cite(<Kennedy2000>). Record the first observation with a flag and take the leftmost flagged centre. At the final time check that the proxy flags one connected patch before using its depth extremes.

#example("tut_breaking-3")

#drawing("breaking_criteria",placement:none,width:100%,caption:[Only the crest proxy at 0.44 starts before the gauge at 6 m. The default 0.855 misses the wave. The three middle rows use eddy viscosity. The roller uses the second row’s rule. Losses refer to 2.5 s.]) <fig-breaking_criteria>

The proxy starts at 5.40 m and loses over twice as much energy as the rise test alone. Its final zone number of 1.32 describes a depth contrast across cells. It cannot replace the local threshold of 0.44.

The slope or rise rule adds about 6.5 percentage points of loss over the control. This includes the effect of the changed profile on numerical dissipation.

#pagebreak(weak:true)
*Change only the closure.* Keep the Kazolea–Ricchiuto rule. Replace the eddy viscosity by the roller inspired by #cite(<Kazakova2019>). It mixes momentum only where the flow converges.

#example("tut_breaking-4")

#animation("breaking_surf",placement:none,width:96%,caption:[The pulse passes the gauge at 6 m. The lower panels show the change in elevation from the control in centimetres. Both closures lower the crest. The larger drop is due to eddy viscosity. The online tutorial animates these same profiles.]) <fig-breaking_surf>

Both closures first flag the wave at the same time and place. Read the highest elevation anywhere along the flume at 2.5 s. The smaller peak roller viscosity leaves a higher and steeper crest. A first crossing alone cannot tell us how much energy the wave will lose.

#pagebreak(weak:true)
*Test a missed crossing and halve the spacing.* Restore the default crest threshold of 0.855. The depth average never reaches that fraction of the long-wave speed. The resulting profile agrees with the control even though the front has become steep. Use surface velocities and a measured crest speed to apply the original test. For the grid check the bare eddy constructor selects the same Kazolea–Ricchiuto rule as the middle run.

#example("tut_breaking-5")

With the Kazolea–Ricchiuto rule, doubling the grid from 120 to 240 and then 480 cells reduces the changes in both position and energy loss. The last two positions differ by about a centimetre, but one sampling interval still separates the times. The losses differ by 0.78 percentage points. The fine control loses 0.11 per cent. Halve the interval in `surf_times` too, since stopping at different observation times can change the internal steps.

#drawing("breaking_gauges",placement:none,width:91%,caption:[Each gauge averages its two neighbouring cell levels. The dotted line marks the first sampled slope or rise flag at 1.70 s. The records nearly coincide at 6 m. At 7.25 m the sampled peak falls from 20.7 cm in the control to 19.1 cm with the roller and 18.8 cm with eddy mixing.]) <fig-breaking_gauges>

For a flume experiment compare first visible breaking with the flagged position and compare measured elevations with these traces. A single gauge cannot measure the total energy loss of the flume.

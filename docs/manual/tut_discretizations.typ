// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
== Which spatial discretisation fits my basin? <tutorial-discretizations>

A crest passes the gauge at $x=15$ on its way to the wall at $x=20$. After reflection, should you look for it near $17$ or near $3$? Now exchange the flume for a dry beach. Before trusting the position of the advancing water, see whether the grid can keep a lake still.

Use the reference depth as the unit of length. The unit of time is the time a long wave takes to cross that depth. Gravity and the reference depth then both equal one. Run the five parts in order in one Julia session.

*Bet on four cells per wavelength.* Allow one per cent error in crest speed. Over a journey of 100 cells, a one per cent speed error puts a crest one cell out of place. A wave of wavenumber $k$ advances in phase by $θ=k Δ x$ across each cell. The number of cells per wavelength is $2π\/θ$. Which methods can you trust at four cells?

Linearising the equations of #cite(<Serre1953a>,supplement:[Eq. (22)]) about a unit depth at rest gives $η_t+u_x=0$ and $u_t+η_x-u_(x x t)\/3=0$. Substituting a plane wave gives $ω^2 (1+k^2\/3)=k^2$. The code holds $d\/Δ x=1$ and compares the numerical phase speed $c_h$ with $c=ω\/k$ before time stepping.

#example("tut_discretizations-1")

The rows give $abs(c_h\/c-1)$ at $θ=π\/4$ and $π\/2$. The Fourier symbol is exact. At four cells the sixth-order compact formula of #cite(<Lele1992>,supplement:[Eq. (2.1.7)]) misses by 0.854 per cent, while both cubic Galerkin methods stay far closer. Count storage too. Four cubic elements need twelve independent values per field in continuous Galerkin (CG) and sixteen in discontinuous Galerkin (DG).

#drawing("tut_discretizations",placement:none,width:100%,caption:[The left inset enlarges the speed ratios near one for Fourier and the high-order schemes, while the main curves separate sixth-order compact differences, fourth-order SBP, and CWENO finite volumes. The right inset shows how both computed depths fall below the exact profile of Ritter near the dry tip at $x=1$ and $t=0.5$. The two main panels use different equations.]) <fig-tut_discretizations>

The fourth-order summation-by-parts stencil (SBP) misses by 9.20 per cent at four cells and passes the one-per-cent mark at eight cells (0.980 per cent), while finite volumes with smooth CWENO weights miss by 14.2 per cent at four cells and 1.15 per cent at eight. For scalar advection alone, the optimal quadratic reconstruction of #cite(<Kurganov2000a>,supplement:[§2.1]) gives the face factor $(5+2z-z^(-1))\/6$ with $z=e^(i θ)$, whose modified wavenumber $4/3 sin θ - 1/6 sin(2θ) - i/3 (1-cos θ)^2$ shares the real part of fourth-order SBP and adds fourth-order damping. Inside the dispersive finite-volume solver, coupling those upwinded cell-interface fluxes with the discrete elliptic Serre–Green–Naghdi operator shifts the phase further below SBP; near a front the nonlinear weights change and the smooth symbol ceases to apply.

Element methods have several modes at one phase, as in #cite(<LeRoux2020>,supplement:[§§3.2 and 4.2]) and #cite(<Ainsworth2004>,supplement:[§2.4]). The mode with greatest overlap with the sampled wave can switch branches (@fig-tut_discretizations, left). To study refinement at fixed wavelength, change both $θ$ and `kd_grid`, keeping their product $k d$ fixed.

*Put the wall back.* Start with a small rightward pulse in the coupled BBM system of #cite(<Bona2002>,supplement:[Eq. (1.13)]). The solver projects the pulse onto the wall conditions, including zero velocity at both ends. For comparison, join the ends. Expanding the 24th power of the cosine gives 25 Fourier modes with $k=m π\/10$. In the linear limit $u=η$ for the rightward wave and $(1-∂_x^2\/6)η_t=-η_x$. Each mode therefore travels at $1\/(1+k^2\/6)$.

First test the scaling of #cite(<Olver2013>,supplement:[§4.1]) on $[-1,1]$ with Neumann conditions, $H=1+x^2\/8$ and $γ=1\/3$. Power iteration on $B^T B$ estimates the largest stretch of $B$. The product for $B=A$ and $B=A^(-1)$ estimates $κ_2 (A)$.

The stepper uses the formula of #cite(<Dormand1980>,supplement:[Table 2]) in the method of #cite(<Lawson1967>). Here the linear part supplied to the stepper is zero. The final test uses the model of #cite(<Svard2025a>) and the energy split of #cite(<Lampert2025a>,supplement:[Eq. (34)]). Relaxation adjusts each step to conserve the discrete energy as in #cite(<Ranocha2021>,supplement:[Eq. (3.6)]).

#block(breakable:false)[#example("tut_discretizations-2")]

#drawing("wall_or_ring", placement:none, width:98%, caption:[At time nine the reflected BBM pulse has its highest sample near 17. Joining the ends puts the crest of the linear comparison near 3. Both profiles use the same sampling points.]) <fig-wall_or_ring>

Doubling the reference size from 32 to 64 changes the condition number from 7.17 to 7.23. The $O(1)$ bound for a fixed invertible problem depends on depth, length and end conditions. These two numbers belong to the reference interval.

At time 9 the highest elevation occurs at the node 17.07 and the velocity there is negative. The wave is coming back. The periodic comparison puts the crest at 2.74, still travelling right. The separate SBP run keeps the relative energy drift below $4 × 10^(-15)$ in ten relaxed steps. Energy alone cannot tell which gauge saw the crest.

Keep the pulse and both walls. Now solve the classical Serre equations on six grids. The Fourier run uses 97 points on the doubled interval. The Chebyshev ultraspherical method and compact finite differences (FD) each use 49 points. Finite volumes (FV) use 48 cells and each Galerkin method uses 16 cubic elements. All six use the three stages of #cite(<Shu1988a>) with a maximum step of 0.025.

#animation("six_grids", placement:none, width:98%, caption:[The peak readings range from 1.79 to 1.91 times the initial pulse height. The grey lines mark zero for each row and lie 2.7 pulse heights apart. Steps show cell averages and symbols mark selected samples. (Animated on the online tutorial page.)]) <fig-six_grids>

*Try to move a still lake.* With the bed at $-d$, the wet surface has $η=0$ and the whole lake has $H=max(d,0)$. The depth drops from one to one half at the step. Twenty cells on the island are dry. In the wet cell just upstream, take centred differences of the pressure $H^2\/2$ and the bed separately. With $Δ t\/Δ x=0.2$, the velocity increment is
$ Δ u = 0.2/H_j (H_j (d_(j+1)-d_(j-1))/2 - (H_(j+1)^2-H_(j-1)^2)/4). $
The left and right depths are 1 and 0.5. The two discrete forces fail to cancel.

#example("tut_discretizations-3")

The false velocity is $-0.0125$. Hydrostatic reconstruction cuts both columns at the higher bed and restores the pressure balance (#cite(<Audusse2004>,supplement:[Eqs. (2.13)–(2.16)])). The largest depth and discharge errors remain below $10^(-14)$. Close to dryness the solver regularises velocity following #cite(<Kurganov2007>,supplement:[Eq. (2.17)]) and limits outflow to the available volume following #cite(<Bollermann2013>,supplement:[Eqs. (4.7)–(4.9)]).

*Release the water onto dry ground.* Place a dam at $x=0$ with water at rest to depth $H_0=1$ on the left. Start with a flat, dry bed on the right. This is the case of Ritter in #cite(<Delestre2013b>,supplement:[p. 289]). A wet downstream reach gives the different problem in #cite(<Stoker1958b>,supplement:[§10.8]).

#block(breakable:false)[Inside the spreading fan the invariant and the characteristic speed give $u+2 sqrt(H)=2$ and $u-sqrt(H)=x\/t$ (#cite(<Whitham1974>,supplement:[§13.10, pp. 457–458, (13.82)–(13.84)])). Subtraction gives $3 sqrt(H)=2-x\/t$. Matching the undisturbed water and dry bed gives, for $t>0$,
$ H(x,t) = cases(1\, & quad x\/t lt.eq.slant -1\,, ((2-x\/t)/3)^2\, & quad -1 < x\/t < 2\,, 0\, & quad x\/t gt.eq.slant 2.) $
The depth at the dam is $4 H_0\/9$. The front speed is $2 sqrt(g H_0)=2$.]

Pair linear MUSCL with HLL and the quadratic CWENO reconstruction of #cite(<Levy2000>,supplement:[§3]) with HLLC. The two fluxes have the same mass and normal momentum components here. The contact correction concerns transverse velocity (#cite(<Toro2024>,supplement:[§§11.3–11.4])). Use the three stages of #cite(<Shu1988a>,supplement:[Eq. (2.18)]).

#example("tut_discretizations-4")

At $t=0.5$ the two cells straddling the dam give mean depths 0.4489 and 0.4486. Both solutions have $H gt.eq.slant 0$ and conserve mass to within $10^(-13)$. The sum of absolute depth errors times the cell width is below 0.006 in each run.

Read the right edge of the last cell deeper than $10^(-9)$. Dividing its distance from the dam by the elapsed time gives 1.995 and 1.98. Raising the cutoff to $10^(-6)$ shortens both reaches to 0.9525.

The right inset of @fig-tut_discretizations explains the sensitivity. At $x=0.82875$ the exact depth is about 0.0130, yet the two values are only 0.00153 and 0.00121.

Finally raise the bed by one unit in five to the right of the dam. The horizontal reach at the lower cutoff is 0.795. The flat-bed formula no longer applies. Refine the cells and vary the cutoff before relying on an inundation distance.

*Choose for your own basin.* Return to a smooth periodic wave. The linearised equation of #cite(<Benjamin1972a>,supplement:[Eq. (1.2)]) in these units has phase speed $1\/(1+k^2\/6)$. Thus $sin x$ becomes $sin(x-6t\/7)$. Compare the largest nodal error at time 0.1 on a periodic interval of length $2π$. For continuous elements in dispersive flow see #cite(<Mitsotakis2017c>,supplement:[§2.1]). The hybrid method introduces a trace on each face as in #cite(<Samii2018>,supplement:[§3.4]).

#example("tut_discretizations-5")

Each doubling cuts the error by more than ten. At 32 elements the errors are $9.83 × 10^(-9)$ for CG, $3.56 × 10^(-7)$ for DG spectral elements and $1.02 × 10^(-7)$ for hybrid DG. This smooth wave does not test a positivity limiter such as that of #cite(<Xing2010>,supplement:[§4]).

Choose `FourierSpectral` for smooth periodic seas. For a smooth walled flume choose `ChebyshevUltraspherical`, or `SBPSATFD` when uniform spacing matters. Use `ContinuousGalerkin` or `DiscontinuousGalerkin` for high-order dispersive waves on bounded intervals or over a varying submerged bed. Choose `FiniteVolume` for wetting and drying, steps and breaking bores. Check still water first.

// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#show heading.where(level:1): set text(hyphenate:false)
= Six spatial discretisations and open boundaries <discretizations>

A packet of waves should reach a gauge at the right time and leave the tank with little reflection. Put the gauge ten wavelengths downstream. Even for uniform translation a grid with eight intervals per wavelength can delay the packet by more than four periods.

#figure(kind:table,placement:none,
  table(columns:5,align:(left,right,right,right,right),
    table.header([Intervals per wavelength],[8],[16],[32],[48]),
    [Compact, order four],[0.11845],[0.00678],[0.00042],[0.00008],
    [Summation by parts, order two],[4.14214],[0.82392],[0.19591],[0.08629]),
  caption:[Predicted delay in wave periods for a narrow packet over ten wavelengths. If the numerical group speed is $r$ times the true speed, the delay is $10(1\/r-1)$. The slopes in @bloch-analysis give these values before time stepping.])

We compare six spatial discretisations with Fourier waves, then show how to measure reflection by repeating the experiment in a longer tank. Near a shoreline we first ask whether a cell can give away more water than it holds.

== Chebyshev and ultraspherical spectral methods <chebyshev-ultraspherical>

On a finite interval we can crowd points near both walls. The choice `ChebyshevUltraspherical(N)` uses the $N$ extrema of $T_(N-1)$, with $T_n (cos θ)=cos(n θ)$. The default mapping `:bounded` takes $[-1,1]$ linearly onto `bounds`. For a wave that decays at infinity take the interior roots of $T_N$ and the length $L=$ `scale` in the maps of #cite(<Boyd2001>,supplement:[Eqs. (17.38) and (17.61)]).
$ "TL"_n (x)=T_n ((x-L)/(x+L)), quad "TB"_n (x)=T_n (x/sqrt(x^2+L^2)). $
The first covers the half line (`:semi_infinite`), the second the whole line (`:infinite`). Neither samples infinity.

The call `chebyshev_coefficients` takes values in increasing order of $x$ to coefficients in increasing order of degree. Its inverse is `chebyshev_values`. The rule `clenshaw_curtis_weights` integrates the interpolant using the moments of $T_j$, zero for odd $j$ and $2\/(1-j^2)$ for even $j$. On a mapped line the weights include the Jacobian. Check decay by changing both $L$ and $N$.

#remark[The factors in #cite(<Olver2013>,supplement:[Eq. (2.2) on p. 467]) are interchanged. For the unprimed expansion $f(ξ)=sum_(n gt.eq.slant 0) c_n T_n (ξ)$ the squared cosine norms on $[0,π]$ are $π$ for the constant and $π\/2$ otherwise. Thus
$ c_n=(2-δ_(n 0))/π integral_0^π f(cos θ) cos(n θ) dif θ. $
The printed rule gives $c_0=2$ for $f=1$ and $c_1=1\/2$ for $f=T_1$. Both should be one. For $N$ coefficients the derivative in the same basis starts with $b_N=b_(N-1)=0$. The code runs backwards,
$ b_(j-1)=b_(j+1)+2j c_j, quad j=N-1,…,1, quad "then" quad b_0 <- b_0/2. $
Indeed $T'_j=j sin(j θ)\/sin θ$, and the difference of the sine quotients at $j+1$ and $j-1$ is $2 T_j$. The constant enters only once. Each physical derivative includes its own factor $dif ξ\/dif x$.]

#block(breakable:false)[*Why change basis?* The second derivative of a high Chebyshev mode fills many lower modes. In the ultraspherical basis it occupies just one. For $r gt.eq.slant 1$ and $n gt.eq.slant r$ the matrix `ultraspherical_diff` uses
$ (dif^r T_n)/(dif ξ^r) = 2^(r-1) (r-1)! n C_(n-r)^((r)). $]
The matrix `ultraspherical_convert` raises the parameter by one. With negative indices read as zero, its two diagonals follow from
$ T_n = (C_n^((1))-C_(n-2)^((1)))/2, quad C_n^((λ)) = λ/(n+λ) (C_n^((λ+1))-C_(n-2)^((λ+1))). $
The first identity holds for $n gt.eq.slant 1$, with $T_0=C_0^((1))$. The second holds for $λ>0$. Multiplication by $ξ$ is tridiagonal by the three-term recurrence. Hence `ultraspherical_multiply` for a polynomial of degree $m$ couples indices at most $m$ apart.

For $H u-γ(H^3 u_x)_x$ the call `ultraspherical_elliptic_matrix` puts the interior rows in $C^((2))$. If $H$ has degree $m$, its cube has degree at most $3m$. Only two boundary rows span the matrix. Transpose the matrix and put the two long columns last. Each plane rotation then touches only the band and those two columns. At fixed $m$ this costs a bounded amount per row, hence $O(N)$ for the solve after transformation. The mapped problems use dense collocation. The time solver `ChebyshevDispersiveSolver` accepts `bc=:open` on those lines.

*Conditioning.* Dense second derivative collocation typically has condition number of order $N^4$. Its direct factorisation costs $O(N^3)$. In coefficient space multiply interior row $k-2$ by $k^s$ and column $k$ by $1\/(2 max(1,k)^(s+1))$, with $s=2$ for Neumann data and $s=0$ for Dirichlet data. This cancels the factor $2k$ of the leading derivative. Even the Neumann traces $abs(T'_k (±1))=k^2$ now have square summable tails.

Here is the conditioning argument of #cite(<Olver2013>,supplement:[§4.1]) adapted to the depth multiplier. Fix a positive polynomial depth and $γ>0$. On the interior tail the leading term multiplies by $-a(ξ)=-γ (dif ξ\/dif x)^2 H^3$. In $C^((2))$ the two off-diagonal coefficients of multiplication by $ξ$ are $(j+1)\/(2j+4)$ and $(j+3)\/(2j+4)$ in column $j$. They tend to $1\/2$. The row and column powers left after cancelling $2k$ have ratio tending to one along each fixed diagonal.

Let $J$ be the symmetric tridiagonal matrix with off-diagonals $1\/2$ and zero diagonal. The scaled matrix differs from $I_2 ⊕ (-a(J))$ by a compact operator. Indeed the boundary rows have finite rank and every remaining difference is banded with entries tending to zero, including the lower derivatives. Since $norm(J) lt.eq.slant 1$, the positive block $a(J)$ is bounded below by $min a>0$, also on every finite section.

Assume the infinite scaled problem is invertible. If the smallest singular values tended to zero along a subsequence, corresponding unit vectors extended by zeros would have a weakly convergent subsequence. Testing each fixed row puts its limit in the kernel, so the limit is zero. The compact part then tends to zero in norm, contradicting the lower bound on the block matrix. Thus the condition numbers are $O(1)$ as $N$ grows. The bound depends on the depth profile and the boundary conditions.

#figure(kind:table,placement:none,
  table(columns:5,align:right,
    table.header([Modes $N$],[32],[64],[128],[256]),
    [Condition number],[7.16708],[7.22602],[7.25499],[7.26933]),
  caption:[The Neumann condition numbers lie between 7.16 and 7.27. The entries are ratios of extreme singular values of the scaled matrix on $[-1,1]$ for $H=1+x^2\/8$ and $γ=1\/3$ in double precision.])

== Compact and summation-by-parts finite differences <compact-sbp-fd>

A uniform grid gives the same spacing $h$ at the gauge and at the wall. To find the slopes $v_j$ together, `CompactFD` uses the Padé formulas of #cite(<Lele1992>,supplement:[pp. 17–18]). Write $δ_l u_j=(u_(j+l)-u_(j-l))\/(2l h)$. The interior equations are
$ α v_(j-1)+v_j+α v_(j+1)=a δ_1 u_j+b δ_2 u_j. $
The triples $(α,a,b)$ are $(1\/4,3\/2,0)$ at order four and $(1\/3,14\/9,1\/9)$ at order six. On a rectangle solve along each axis in turn. The wave solver `CompactFDSolver` advances a line.

When boundary work matters, choose `SBPSATFD`. The call `sbp_operators` returns the diagonal quadrature $P$, the first derivative $D_1$ and a second derivative with zero Neumann flux. On a line the endpoint projectors $E_L,E_R$ give summation by parts,
$ P D_1+D_1^T P=E_R-E_L. $
On a periodic line the right side vanishes. On a bounded line the diagonal-norm closures here have half the interior order, respectively one, two and three for orders two, four and six (#cite(<Gustafsson2013>,supplement:[§11.4])). A rectangle uses the product norm.

#proposition[The periodic split flux of #cite(<Ranocha2021>,supplement:[§2.8]) conserves $u^T P u\/2$ in continuous time.]
#proof[Write $D=D_1$ and take products pointwise. For $u_t=-(u D u+D(u^2))\/3$ the diagonal norm gives
$ 1/2 dif/(dif t) (u^T P u) = -1/3 ((u^2)^T P D u + u^T P D (u^2)) = -(u_R^3-u_L^3)/3 $
on a bounded line before penalties. The two terms cancel on a periodic grid.]

The interval solver `SBPSATSolver` adds boundary penalties to control the incoming energy. Time integration can still change it. The variable-bed terms for the equations of Serre follow #cite(<Ranocha2025a>,supplement:[§9]). The periodic model of #cite(<Svard2025a>) uses the split of #cite(<Lampert2025a>,supplement:[Eq. (34)]).

== Well-balanced positivity-preserving finite volumes <finite-volume>

The best test of a bed step is a lake without waves. Put the bed at $z=-d$, the surface at $η$ and the depth at $H=η-z$. On an interval or rectangle `FiniteVolume` stores cell geometry. Give `FiniteVolumeSolver` the still depth and `fv_state` the elevation and velocity. The state stores the cell average of $H$. The elevation is $a$ in wet cells of a resting lake and equals the bed height in dry cells.

The reconstruction supplies face values. Choose a limited linear slope (`:muscl`), the curvature correction of #cite(<Harten1987>,supplement:[Eq. (7.3)]) (`:uno`) or the weighted quadratic of #cite(<Levy2000>,supplement:[§3]) (`:cweno`). Pair any of them with the Rusanov flux `:rusanov` or the two wave speeds of Harten, Lax and van Leer (`:hll`). The contact flux `:hllc` also takes the transverse velocity from the side supplying the mass. See #cite(<Toro2024>,supplement:[§§11.3–11.5]) and #cite(<Fernandez-Nieto2008>,supplement:[p. 797]). Near a dry front both traces revert to cell data. The small-depth velocity uses the regularisation of #cite(<Kurganov2007>,supplement:[Eq. (2.17)]).

#figure(placement:none,
  {
    let step(dry) = box(width:66mm,height:31mm,{
      let y = if dry {3mm} else {17mm}
      let water = if dry {32mm} else {64mm}
      place(top+left,dy:10mm,rect(width:water,height:14mm,fill:sea.lighten(86%),stroke:none))
      place(top+left,dx:32mm,dy:y,rect(width:32mm,height:24mm-y,fill:navy.lighten(77%),stroke:none))
      place(top+left,dy:24mm,line(length:32mm,stroke:1.1pt+navy))
      place(top+left,dx:32mm,dy:y,line(end:(0mm,24mm-y),stroke:1.1pt+navy))
      place(top+left,dx:32mm,dy:y,line(length:32mm,stroke:1.1pt+navy))
      place(top+left,dy:y,line(length:32mm,stroke:(paint:navy,thickness:0.8pt,dash:"dashed")))
      place(top+left,dy:10mm,line(length:water,stroke:1.3pt+sea))
      place(top+left,dx:3mm,dy:5mm,text(size:9pt,fill:sea)[$a=1$])
      place(top+left,dx:5mm,dy:25mm,text(size:9pt)[$z_L=0$])
      place(top+left,dx:38mm,dy:25mm,text(size:9pt,if dry {[$z_R=3\/2$]} else {[$z_R=1\/2$]}))
    })
    grid(columns:2,gutter:7mm,step(false),step(true))
  },
  caption:[Hydrostatic reconstruction at a bed step. The dashed line extends the higher bed across the face. On the left both water columns above the cut have depth $1\/2$. On the right the step rises above the water and both cut depths vanish.])

#proposition[On a fixed bed the Saint-Venant scheme preserves $u=0$, $H=max(0,a-z)$ for any constant level $a$, including steps that stand above the water.]
#proof[Let $h_K$ denote the depth reconstructed on side $K$. At each face cut both columns at the higher bed as in #cite(<Audusse2004>,supplement:[Eqs. (2.9)–(2.16)]),
$ z^* = max(z_L,z_R), quad h_K^* = max(0,η_K-z^*), quad K=L,R. $
Both cut depths equal $max(0,a-z^*)$. Indeed a dry side has $η_K=z_K$, and then neither side reaches above the cut. The common flux has zero mass and normal pressure $g(h_K^*)^2\/2$. Adding $g(h_K^2-(h_K^*)^2)\/2$ on side $K$ restores its own uncut pressure. The bed source cancels its change across the cell.

In the code the face pressure difference factors as $g(r-l)(r+l)\/2$ for the two cut depths $l,r$. The remaining cell term along an axis is $-g(h_-+h_+)(η_+-η_-)\/2$, with signs denoting that cell's two ends. Both expressions vanish, since a wet cell has constant surface and a dry cell has zero depth at both ends. This also proves balance along each axis of a rectangle.]

*How much can leave?* Let $L_i$ be the sum of the outward volume rates over the faces of cell $i$, taking only positive contributions and dividing by cell area. For a step $Δ t$ multiply each transfer by the factor of its donor, following #cite(<Bollermann2013>,supplement:[Eqs. (4.7)–(4.9)]).
$ α_i=min(1,H_i/(Δ t L_i)), quad H_i^("new") gt.eq.slant H_i-Δ t α_i L_i gt.eq.slant 0. $
Take $α_i=1$ for zero loss. The receiving cell gets the same transfer. This proves positivity for forward Euler and for convex combinations of such steps with the bound enforced at every stage. The call `cfl_step` combines wave and draining times with a margin for roundoff. Check the dry front of Ritter (#cite(<Delestre2013b>,supplement:[p. 289])), the bore into wet water of #cite(<Stoker1958b>,supplement:[§10.8]) and the returning shoreline of #cite(<Thacker1981>,supplement:[Eq. (34)]).

*Where does dispersion enter?* For the waves of #cite(<Serre1953a>,supplement:[Eq. (22) on p. 860]) choose `model=:sgn`. The path `:elliptic` recovers velocity from momentum. The path `:pressure` solves for nonhydrostatic pressure with the classical bed terms. Check the sign condition of #cite(<Khakimzyanov2019>,supplement:[Eq. (2.16)]) with `well_posedness_monitor`. The path `:relaxation` advances an extra height and its material derivative explicitly, following #cite(<Favrie2017>,supplement:[Eq. (21)]) for flat-bed dispersion. Increasing `λ` stiffens the restoring force and shortens the step. Other models relax pressure (#cite(<Escalante2020>,supplement:[Eq. (24)])) or project two layers (#cite(<Escalante2019>,supplement:[Eq. (32)])).

*Where does the energy go?* Choose `breaking=false` or `nothing` for the control. With `breaking=true` the original switch retains its inclusive slope and local Froude tests and the constant `eddy_viscosity` in m²/s. A zero threshold flags every wet cell. A supplied `RollerBreaking` or `EddyViscosityBreaking` uses its full rule from @breaking-rules at each stage with zero age, zero reference velocity and the long-wave crest proxy. The call `breaking_onset(p, s)` gives the actual mask and viscosity. The solver suppresses the dispersive correction locally and leaves dry cells inactive.

For the roller set $ν=f H^2 max(-∇⋅u,0)$ on flagged cells. The solver uses instantaneous compression without transporting enstrophy. For eddy mixing use the selected speed in @breaking-rules. Across neighbouring wet cells $i,j$ separated by $δ$ the additional momentum flux into $i$ per unit face length is
$ J_(i j)=max(ν_i,ν_j) min(H_i,H_j) (u_j-u_i)\/δ. $
Exchanging the cells reverses this flux. The pair contributes $-max(ν_i,ν_j) min(H_i,H_j) abs(u_j-u_i)^2\/δ$ to the velocity work per unit face length and density. The water transfer is unchanged. On a uniform mesh the two neighbours along each axis add at most $2ν_max\/h^2$ to the diffusion rate for spacing $h$. The step bound includes this term for every axis. Numerical fluxes also remove energy, so compare with the control on the same grid (@tutorial-breaking).

== Continuous and discontinuous Galerkin finite elements <cg-dg-methods>

Instead of refining the mesh one can raise the degree $p$ within each element. The call `gll_nodes_weights(p)` gives the $p+1$ Legendre–Gauss–Lobatto nodes on $[-1,1]$, weights exact through degree $2p-1$ and the reference derivative `D_ref` (#cite(<Shen2011>,supplement:[Eqs. (3.180) and (3.203)])). The mesh `ContinuousGalerkin` shares the endpoint value between neighbours. Its solver `ContinuousGalerkinSolver` uses continuous trial and test functions, as in the finite element treatment of #cite(<Mitsotakis2017c>).

*Finding the velocity.* Multiply $H u-γ(H^3 u_x)_x=f$ by $v$ and integrate by parts. With periodic data, zero normal flux or homogeneous Dirichlet data the end term vanishes and the Sturm–Liouville problem reads
$ a_H (u,v)=integral (H u v+γ H^3 u_x v_x) dif x=integral f v dif x. $
The form is symmetric. For $H gt.eq.slant h_0>0$ and $γ gt.eq.slant 0$ we have $a_H (v,v) gt.eq.slant h_0 integral v^2 dif x$. Hence the matrix is positive definite. The argument also works with positive quadrature weights if the samples determine the polynomial and the sampled depths stay positive.

The nodal elements of `DiscontinuousGalerkin` keep both face values, as in #cite(<Engsig-Karup2007>). The local method `:ldg` alternates the traces used for the gradient and divergence. The hybrid method `:hdg` on an interval introduces a single unknown $hat(u)$ on each face, adapting #cite(<Samii2018>,supplement:[§3.4]). Its local gradient includes the trace and a positive penalty controls the difference between the endpoint value and the trace.

Let $R_e$ select the two endpoints of element $e$ from the global trace $hat(u)$. Write $A_e u_e+C_e R_e hat(u)=b_e$ for its interior equations. The element contributes $C_e^T u_e+F_e R_e hat(u)$ to the face balance. The positive depth makes $A_e$ positive definite. Eliminate $u_e$ separately in each element and assemble only
$ sum_e R_e^T (F_e-C_e^T A_e^(-1) C_e) R_e hat(u) = -sum_e R_e^T C_e^T A_e^(-1) b_e $
on the trace skeleton. Recover $u_e=A_e^(-1)(b_e-C_e R_e hat(u))$ locally. This is static condensation.

*Energy and dry fronts.* The spectral element choice `:dgsem` has diagonal mass. Its shallow-water split is the nondispersive part of the formula of #cite(<Lampert2025a>,supplement:[Eq. (34)]). For smooth periodic Saint-Venant waves on a fixed bed the central derivative $D$ is skew in this mass norm. With discharge $m=H u$ the entropy-stable split of `DiscontinuousGalerkinSolver` is
$ H_t=-D m, quad m_t=-(D(m u)+m D u+u D m)/2-g H D η. $
Pair the first equation with $g η-u^2\/2$ and the second with $u$. The two terms in $u^2 D m$ cancel. Skew symmetry cancels the remaining pairs, $η D m$ with $m D η$ and $u D(m u)$ with $m u D u$. Thus the quadrature sum of $(g η^2+H u^2)\/2$ is constant in continuous time.

For `model=:sv` on a line the initial scaling towards the element mean follows #cite(<Xing2010>,supplement:[Eq. (3.9)]). A negative mean cannot be repaired conservatively. At steep fronts the solver blends in finite volume fluxes on nodal subcells and uses them fully near dryness. For positive subcell lengths $w_i$ respect $Δ t max_i (abs(u_i)+sqrt(g H_i)) lt.eq.slant min_i w_i\/2$. The smooth energy equality need no longer hold.

== Unified Bloch-wave dispersion analysis <bloch-analysis>

#block(breakable:false)[How many intervals will carry the packet to the gauge within one per cent of its correct group speed? For a uniform mesh write $θ=k h$ with $abs(θ) lt.eq.slant π$. A Bloch wave repeats from cell to cell up to the factor $e^(i θ)$. Here $h$ is one element length for Galerkin methods. The call `bloch_dispersion(disc, model, θ)` uses `kd_grid` for $d\/h$ and measures frequency in units of $sqrt(g d)\/h$. The argument `:advection` gives the simple test $ω=θ$. Here $k$ is the wavenumber and $d$ the still depth. The field `ppw` gives $2π\/abs(θ)$ intervals per wavelength.]

With exact frequency $ω$ and numerical time factor $e^(-i ω_h t)$ the phase speed ratio is $Re ω_h \/ω$, the group speed ratio is $(dif Re ω_h \/ dif θ)\/(dif ω \/ dif θ)$ and the damping rate is $-Im ω_h$. The call returns these as `phase_ratio`, `group_ratio` and `damping` before time stepping. The group speed uses a local numerical slope. At a crossing or a zero reference slope check the branches themselves.

The Fourier grid `FourierSpectral` gives the reference slope one. The fourth-order compact symbol is $3 sin θ\/(2+cos θ)$ and the second-order summation-by-parts symbol is $sin θ$. Differentiation gives group speed ratios $3(1+2 cos θ)\/(2+cos θ)^2$ and $cos θ$, respectively. For the second-order grid the smallest integer $n gt.eq.slant 2$ with $1-cos(2π\/n)<0.01$ is 45. For finite volumes the analysis freezes smooth slopes or optimal polynomial weights as in #cite(<Kurganov2000a>,supplement:[§2.1]). The limiter at a front has no such symbol.

Eliminating the neighbouring elements leaves several frequencies for one $θ$ (#cite(<Ainsworth2004>,supplement:[§2.4]) and #cite(<LeRoux2020>,supplement:[§§3.2 and 4.2])). The physical branch is the one with greatest normalised mass overlap with the sampled plane wave. The other, optical branches describe variation within the element and can have spurious stationary modes. Inspect `branches` and `physical_index`. An element of degree two has two independent values after continuity is imposed and three if the traces are independent.

#remark[The “only if” in Theorem 4.2 of #cite(<LeRoux2020>,supplement:[pp. 1858 and 1861–1862]) fails. Every non-central real trace excludes erratic stationary modes on a periodic mesh. For example take $λ=1\/4$, where $λ$ weights the right value and $1-λ$ the left as in their formula (4.4).]
#proof[For a stationary discrete gradient, testing by one in each element forces all numerical traces to have a common value $c$. Testing by any polynomial $w$ of degree at most $p$ then gives $integral (u_j-c)w' dif x=0$. The derivatives span all polynomials through degree $p-1$. On the reference element $u_j-c=a_j P_p$, where $P_p$ is the Legendre polynomial with $P_p (1)=1$. The trace condition at the next face reads
$ (1-λ)a_j+λ(-1)^p a_(j+1)=0. $
The two terms have equal modulus. Squaring and summing cyclically gives $(1-2λ) sum_j abs(a_j)^2=0$. Any nonzero amplitude therefore requires $λ=1\/2$. At that central trace the amplitudes are constant for odd $p$ and alternate for even $p$. Alternation requires an even number of elements. For odd degree the mode oscillates within each element even at zero phase.]

The call `compare_bloch_dispersion` tests the six non-Fourier spatial constructors (grouping `CompactFD` and `SBPSATFD` together as finite differences to form six spatial families in total) against Fourier. The Chebyshev grid has unequal gaps and no translation symbol. Its `min_ppw` divides a wavelength by the largest gap, giving $16\/π$ at eight mean intervals in the large-grid limit. The compact grid just misses the one per cent target at eight intervals and meets it at sixteen.

#example("six_discretizations")

== Open boundaries, active wavemakers, and external forcing <boundaries-forcing>

A returning crest may be a reflection. The choice `PeriodicBC` joins the ends, so that an outgoing wave reappears at the other end. The choice `ReflectiveWallBC` sets normal velocity to zero. For arrays on a line `apply_boundary!` leaves periodic samples alone and sets both endpoint velocities to zero at walls. Use a two-way equation for reflection.

*Damping a wave before the wall.* A `SpongeLayer` of width $W$ and peak rate $σ_0$ gives $σ=σ_0 (r\/W)^p$ at distance $r$ into the sponge. Over time $Δ t$ the operation `apply_sponge!` multiplies the departure from each target by $e^(-σ Δ t)$. A very short layer can itself reflect a wave.

For `DispersionPML` use a quadratic profile at both ends. For the coordinate stretch see #cite(<Cohen2012>,supplement:[Eqs. (4.11) and (5.2)]) and for the characteristic construction see #cite(<Kazakova2018>,supplement:[§4.3]). With frequency shift $α$ and detuning $φ$, the layer contribution for a field $y$ and its two memories is
$ y_t=-σ(y-α a), quad a_t=y-α a-φ b, quad b_t=φ a-α b. $
Multiply by $y,σ α a,σ α b$ respectively and add. The rotation cancels and
$ 1/2 dif/(dif t) (y^2+σ α (a^2+b^2))=-σ ((y-α a)^2+α^2 b^2). $
When phase and group velocities have opposite signs, $c_p c_g<0$, a crest travels against the energy. Attenuating in the direction of the crest can amplify the outgoing packet. The guard adds $-σ y$ to the field equation, hence another loss $σ y^2$. The time solver guards the whole layer when the resolved band reaches such waves.

For a single frequency `apply_pml!` uses the supplied speeds. At zero shifts its edge factor for $σ Δ t=1$ changes from $e^(-1)$ to $e^(-2)$. This energy estimate concerns the layer alone. Exact matching holds for the ideal linear shallow-water equations at zero shift. Measure reflection for each dispersive band.

*Letting the wave leave.* For a still exterior `TransparentBoundary` approximates the outgoing relation in Laplace frequency $s$. For the linearised Serre equations the load on velocity contains $sqrt(1+d^2 s^2\/(3g d))$ by #cite(<Kazakova2018>,supplement:[Eq. (3.5)]). Quadrature replaces this memory by conjugate pairs of poles. Match depth, gravity and dispersion and pass the condition as `bc` to a Galerkin solver on an interval. The memory belongs to its state. Increase `poles` and compare the returning signal with that from a longer tank before its end can influence the gauge.

*Sending a wave in.* Linearise the incoming characteristics of #cite(<Petcu2013>,supplement:[Eq. (2.5)]) at rest. Write $Z=sqrt(g\/d)$ on the left and $Z=-sqrt(g\/d)$ on the right. For prescribed incident elevation $a$ and velocity $v$ the call `wavemaker_boundary` with `ActiveWavemaker` implements active absorption in the spirit of #cite(<Higuera2013>,supplement:[Eq. (11)]).
$ u_b+Z η_b=v+Z a, quad u_b-Z η_b=u-Z η. $
The paddle supplies the incident characteristic and lets the other pass. The default incident velocity is $Z a$. With $Z=2$ the returning pair $(0.02,-0.04)$ adds to the incident $(0.10,0.20)$ to give $(0.12,0.16)$.

*Forcing the water.* Galerkin solvers accept one boundary condition object in `bc` and either a single forcing or a tuple of distinct forcings in `forcing`. In `FaradayForcing` the relative acceleration $ε$ modulates gravity (#cite(<Chen1997>,supplement:[Eq. (1)])). With zero phase `effective_gravity` gives $g_"eff" (t)=g(1+ε cos(Ω t))$ for angular frequency $Ω$. A moving bed supplied by `TopographyForcing` contributes $-d_t$ to $η_t$ because $H=η+d$ obeys mass conservation (#cite(<Clamond2019>,supplement:[Eq. (2.12)])).

For a vertical field $E$ in an unbounded dielectric of permittivity $ε_e$ over conducting water of density $ρ$, the electric pressure per unit density contributes $-ε_e E^2 abs(k) hat(η)\/ρ$. The liquid of depth $d$ supplies a further factor $abs(k) tanh(abs(k)d)$. Thus `electric_dispersion_shift` for `EHDForcing` returns the full-depth physical reference shift in squared frequency,
$ Δ ω^2=-ε_e E^2/ρ k^2 tanh(abs(k)d). $
The deep limit recovers the electric term of #cite(<Doak2022>,supplement:[Eq. (2.12)]). Inside a discretised long-wave solver (`:wave`, `:sv`, or `:sgn`) the electric pressure enters that model's shallow-water or dispersive momentum operator rather than the full hyperbolic tangent, so the numerical shift tracks the model's own dispersion curve. A negative total squared frequency signals instability. The following checks isolate the paddle, the two edge losses and the two forcing terms. The amplitudes at the edge start at one. The last line gives the instantaneous gravity in m/s² and the change in squared frequency in s⁻² at a wavenumber of one radian per metre.

#example("open_boundaries")

*What comes back?* Record the elevation at the same gauge in both tanks, with the same spacing, step and incident packet. Take the maximum incident amplitude $A$ above rest in absolute value. In a later window $I$ containing the return from the short tank, but ending before a return from the longer tank, estimate the reflected fraction of amplitude by
$ R = (max_(t in I) abs(η_"short" (t)-η_"long" (t)))/A. $
Move the far wall again to check the reference, then refine the mesh and the time step separately. A small edge amplitude in the example alone tells us nothing about $R$.

== Summary of verified literature corrections <errata-index>

Several formulas in the water-wave and numerical-analysis literature contain printing errors that affect implementation or physical interpretation. @errata-table gathers every correction proved and checked in this manual together with its location.

#figure(kind:table,placement:none,{
  set par(justify:false)
  set text(size:9pt)
  table(columns:(1.4fr,1.4fr,2.2fr),align:(left,left,left),
    table.header([*Source*],[*Printed locator*],[*Verified correction and section*]),
    [#cite(<Whitham1974>)],[p. 478, (13.131)],[Subtract extra $c_0$ in square-root flux (@whitham-hierarchy).],
    [#cite(<Mirie1982>); #cite(<Mitsotakis2017c>)],[pp. 476–478 and part 4.2, (17)],[Third-order wall-climb and phase-shift coefficients, equal-wave cubic $3\/4$ (@climb-theorem).],
    [#cite(<Marchant1990>)],[p. 266, (2.6)–(2.7)],[Replace $β η_(x x x)\/3$ by $β η_(x x)\/3$ in $f_x$ (@whitham-hierarchy).],
    [#cite(<Kichenassamy1992>)],[p. 1145, (3.2)],[Correct sign of $p t$ in phase speed $p-36 μ^2\/(169 α)$ (@whitham-hierarchy).],
    [#cite(<Olver2013>)],[p. 467, (2.2)],[Unprimed Chebyshev norm factors $1\/π$ and $2\/π$ (@chebyshev-ultraspherical).],
    [#cite(<Clamond2015c>)],[p. 252, (57), (60)],[Limiting solitary crest angle for improved Serre (@highest-waves).],
    [#cite(<Dutykh2013>); #cite(<Clamond2024>)],[pp. 9771–9773; pp. 59–62],[Restore $d(x)\/d_0$ in steady cubic and $sqrt(1+d_x^2)$ in eigenvectors (@variable-bed-multilayer).],
    [#cite(<Dutykh2017>); #cite(<Clamond2024>)],[after (4.7); p. 103],[Positive-definite Fourier inverse $(I+κ^(-2) bold(k)⊗bold(k))^(-1)$ (@deep-variational).],
    [#cite(<Clamond2018>)],[p. 241, (30) and p. 244, part 4.2],[Negative radicand excludes smooth solitary wave and smooth bore limit (@regularised-section).],
    [#cite(<LeRoux2020>)],[pp. 1858, 1861–1862, Thm. 4.2],[Non-central real traces ($λ≠1\/2$) exclude spurious stationary modes (@bloch-analysis).],
    [#cite(<Clamond2024>)],[p. 24, (4.36)–(4.42)],[Retain $δ=β^2$ throughout and $-3δ h^2 u_x^2\/2$ in $q$-flux (@gsgn-2d).],
    [#cite(<Flamarion2025a>)],[p. 3, (9), (13)–(14)],[Include $u_1$ and align zero- and one-based residual indices (@whitham-hierarchy).])
},caption:[Twelve published formulas verified and corrected across this manual and confirmed in exact symbolic arithmetic.]) <errata-table>

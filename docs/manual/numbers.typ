// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= From the equations to numbers <numbers>

Three approximations enter a run. Truncating the waves limits the sharpness of a crest. Solving for the velocity takes a finite number of passes. The step in time determines how accurately each wave moves. We test them separately.

== A finite number of waves <truncated>

On $n$ points retain indices through $N=floor((n-1)\/2)$. With $k_j=2π j\/L$ write
$ η(x,t)=sum_(j=-N)^N hat(η)_j (t) e^(i k_j x),quad q(x,t)=sum_(j=-N)^N hat(q)_j (t) e^(i k_j x). $ <sums>
These sums form the space $V$ of @integrals, and the computer solves @projected with $Π$ cutting off the shorter waves. The state holds the coefficients with $j⩾0$, since those of $-j$ are their complex conjugates. An even number of points leaves out the wave two points long, which has no direction.

The fluxes and the form $a_H$ contain products of fields. They are computed on a finer set of $M$ points.

#proposition[Let $f$ be a product of at most $r$ sums of the form @sums and let $M⩾r N+1$. Then
$ L/M sum_(l=0)^(M-1) f((l L)/M)=integral_0^L f(x) dif x. $] <products>
#proof[The function $f$ is a sum of waves $e^(i k_j x)$ with $abs(j)⩽r N<M$. For one of them the left side is $L$ times the mean of the numbers $e^(2π i j l\/M)$, $l=0,…,M-1$. It equals $L$ when $M$ divides $j$ and zero otherwise, as the sum of a geometric progression. Among the numbers with $abs(j)<M$ only $j=0$ is divisible by $M$. The integral has the same values.]

How long are the products? The longest one stands in the energy or, equally long, in a flux times a test function. Low waves with products of two fields need $r=3$, the option `:cubic` needs four and $H^3 u_x v_x$ in $a_H$ needs five. The option `:full` and surface tension contain a root, which no finite $r$ covers. The solver takes $r=5$ for them and accepts a small error.

In single and double precision $M$ is the first integer at least $r N+1$ whose prime factors are among 2, 3 and 5, evaluated with FFTW (#cite(<Frigo2005>)). Other types use the next power of two and a complex transform with the negative coefficients filled by conjugation. A forward transform divides the sum by the number of samples. The return sum needs no division. Constants supplied as data go straight to the mean to avoid spurious ripples. By the exactness of the padded quadrature, the Galerkin projection is self-adjoint (#cite(<Gottlieb1977>,supplement:[pp. 17 and 117–118]); see also #cite(<Shen2011>,supplement:[pp. 29–38])), so @constants and @general-constants hold with exact arithmetic, exact velocity solves and continuous time. In a run, rounding, incomplete solves and time steps all contribute to drift.

*Problem 2. Why use a second grid?* Suppose $n=65$. How many points suffice for the products? What can go wrong if the solver uses the original 65 points instead?

*Answer.* The last retained index is $N=32$. Five factors can reach index 160, so 161 points suffice. Even three factors with indices $32,32,1$ make a wave of index 65. Its integral over the box is zero. Yet the 65 samples of $e^(2π i 65x\/L)$ are all one. The computed mean would be one too. The extra grid prevents this error, called aliasing.

The finer grid changes no coefficient of the state. On returning to the original space the solver discards every mode beyond $N$. To resolve a sharper crest increase $n$ itself.

== Finding the velocity <velocity-search>

The equations for low waves advance $q$ itself, or $η$ alone, and one evaluation takes a few transforms. The others of @ladder need more. Each evaluation asks for the $u$ in $V$ with $a_H (u,v)=integral_0^L H q v dif x$ for every $v$ in $V$. It exists and is unique by the bound of @coercive. The library finds it by the method of conjugate gradients of #cite(<Hestenes1952>,supplement:[p. 411, Eqs. (3:1)]), which needs only products with $a_H$.

The method takes many passes when $a_H$ treats long and short waves very differently, and here the factor is $1+γ(k d)^2$. An approximate inverse removes this. On the $M$ points at the distance $h=L\/M$ replace the derivatives in $H u-γ(H^3 u_x)_x$ by differences between neighbours. This couples each point to two others, and the system is solved with a few operations per point. The idea goes back to D’yakonov and Orszag, as #cite(<Boyd2001>,supplement:[p. 294]) reports.

#proposition[Over still water the operator with derivatives is between $1$ and $((π\/5)\/sin(π\/5))^2<1.143$ times the one with differences, for every wave in $V$. The geometric factor in the error bound is less than $1\/30$.] <passes-bound>
#proof[A wave $e^(i k x)$ is multiplied by $d(1+γ d^2 k^2)$ with derivatives and by $d(1+γ d^2 k^2 (sin ϑ\/ϑ)^2)$ with differences, where $ϑ=abs(k) h\/2$ and $sin ϑ\/ϑ=1$ at $ϑ=0$. The ratio lies between $1$ and $(ϑ\/sin ϑ)^2$. For the waves in $V$ we have $ϑ⩽π N\/M<π\/5$, and $sin ϑ\/ϑ$ decreases on $(0,π)$. Thus the eigenvalues of the combined operator lie between $1$ and $μ=((π\/5)\/sin(π\/5))^2$. After $l$ passes the error, measured by $sqrt(a_H (e,e))$, is at most $2((sqrt(μ)-1)\/(sqrt(μ)+1))^l$ times the one at the start, by a theorem in #cite(<Trefethen1997>,supplement:[p. 299, theorem 38.5]). The bracket is $0.03333044…<1\/30=0.03333333…$.]

Over waves the depth varies. The bound need no longer hold. See @passes-table.

#figure(kind:table,placement:none,numbers-table("passes",compact:true),caption:[Passes of the search for the velocity of a solitary wave in a box 60 depths long, with $β=2\/15$. The last column omits the approximate inverse. Here 212 passes exhaust the double precision allowance.]) <passes-table>

*With the exact speed of small waves* the form of @every-power is
$ a_F (u,v)=integral_0^L (H u v+1/3 H^3 (F u_x)(F v_x)) dif x. $
It is positive for the same reason, since the second term is a square for $v=u$. But $F$ joins every point with every other, and no difference between neighbours imitates it. The approximate inverse now asks still water. Divide by $H$ on the $M$ points, multiply each wave by $d\/(1+(k d)^2 F^2\/3)$ and divide by $H$ again. Over water at rest at another level $H_0$ the operator and this inverse together multiply a wave by
$ d/H_0 (1+(k H_0)^2 F^2\/3)/(1+(k d)^2 F^2\/3), $
a number between $d\/H_0$ for long waves and $H_0\/d$ for short ones. The grid does not enter, and @wgn-passes shows that it hardly matters over waves.

#figure(kind:table,placement:none,numbers-table("passes_wgn",compact:true),caption:[Passes for the equations @wgn-equations in the box of @passes-table. The last columns omit the approximate inverse.]) <wgn-passes>

*The factor $F$ for long waves.* The difference $x coth x-1$ in @strain-factor loses its digits for small $x=k d$. The continued fraction of the hyperbolic tangent in #cite(<Abramowitz1964>,supplement:[p. 85, formula 4.5.70]) gives
$ x coth x=1+x^2/(3+display(x^2/(5+display(x^2/(7+…))))),quad "hence" quad F^2=3/(3+display(x^2/(5+display(x^2/(7+…))))). $
Every term is positive, so that nothing cancels. The program evaluates it from the inner end for $x⩽1$.

The search starts at zero. It stops when the residual norm measured with the approximate inverse falls to `eps(T)/4` times the initial norm for number type `T`. This tests the equation. To test the velocity directly set $H=1+cos x\/2$, $u=sin x$ and $β=0$. Then @variable gives $12q=17sin x+5sin(2x)+sin(3x)$. Indeed $H^(-1)(H^3 u_x)_x=-(1+cos x\/2)(1+2cos x)sin x$. Expand with $2sin x cos x=sin(2x)$ and $4sin x cos^2 x=sin x+sin(3x)$. A sine has coefficient $-i\/2$ at its positive frequency, which changes the denominator from 12 to 24. In `w.q` the first entry is the mean. The slice `w.q[2:4]` therefore holds wavenumbers 1, 2 and 3.

#example("search")

== How many points <points>

The number of points decides how sharp a crest the sums can follow. An exact wave measures the error, as in @fig-grid and in the program below it.

#drawing("grid",placement:none,width:99%,caption:[Largest error of the surface on the points after a solitary wave has travelled over $10d sqrt(d\/a)$, divided by its height. It ends at the rounding errors.]) <fig-grid>

#example("grid")

In these runs the error drops rapidly until rounding dominates, reflecting the spectral convergence of Fourier approximations for smooth periodic waves (#cite(<Shen2011>,supplement:[pp. 34–36, Theorems 2.1–2.3])). For $β=0$ and waves up to half the depth, points $0.4d$ apart leave an error below $10^(-9)$ of the height. For $β=2\/15$ the crest is sharper. The same wave needs $0.2d$ for this, and waves near the highest one need much more, since their crest is nearly a corner.

*Without an exact solution* examine the state `w` at the end of the run. Compare the last five coefficients of $η$ with the largest one, leaving out the mean.

```julia
tail_ratio(w) = maximum(abs, w.η[end-4:end]) / maximum(abs, w.η[2:end])
```

Use this ratio, $r_5$ for short, for a nonconstant surface with at least five positive modes. We used $a\/d=0.1,0.3,0.5,0.8,1.2$. The figure shows three of these heights. The errors above $10^(-12)$ of the height were between $0.1r_5$ and $1.11r_5$ for $β=0$ and at most $3.4r_5$ for $β=2\/15$ and $a⩽0.8d$. For $β=2\/15$ at $1.2d$ they reached nearly $13r_5$. These observations give no error bound. A short wave lost from the grid cannot contribute to $r_5$. When $r_5$ is not small, use more points.

*Between two points* the sums are as good as on them. The spacing is $Δ x=L\/n$. A crest lies within $Δ x\/2$ of a point. Taylor expansion there about the crest bounds the missed height by $max abs(η_(x x))Δ x^2\/8$. Ask for the elevation at closer places, as in @bore-section. One place, `surface_elevation(p, w, 12.3)`, is a wave gauge.

For a gauge set $z=exp(2π i x\/L)$. Starting at zero, multiply by $z$ and add the next coefficient, from $N$ down to zero. This gives $sum_(j=0)^N hat(η)_j z^j$. Twice the real part less the mean includes both signs exactly once. The same rule evaluates $u$ after the velocity solve.

For example take a classical solitary wave of height one half on a period of 60 with $g=d=1$. Put the crest halfway between two of 64 nodes. The exact profile $sech^2 (x\/2)\/2$ about its crest has second derivative $f-3 f^2$ for elevation $f$, bounded in modulus by $1\/4$. The missed height on the nodes is #number("miss") against the bound #number("bound"). The interpolant at the crest gives #number("gauge"). Dropping the shortest mode on an even grid can change nodal values too. Here its coefficient vanishes by reflection about the half step.

== How does a step separate the free waves? <steps>

A small ripple can turn many times while a crest travels a short distance. Follow the ripple exactly when it is alone. The pair of coefficients $(hat(η)_k,hat(q)_k)$ has the linear operator
$ L_k=mat(-ν_k,-i k C_q; -i k C_η,-ν_k), quad C_q=d/(1+γ(k d)^2),quad C_η=g(1+(β\/2+τ)(k d)^2). $
These are the coefficients of @settled. They follow from @small-waves with the losses of @noisy. The remaining force is
$ N_(η,k)&=-i k (hat(H u)_k-C_q hat(q)_k),\
 N_(q,k)&=-i k hat(B)_k,quad B=q u-1/2 u^2-(3γ)/2 H^2 u_x^2-(β g)/2 (H H_x^2+(H-d)(H+d)H_(x x)). $
Adding the first row restores the mass flux. In the second, $C_η hat(η)_k$ is the transform of $g η-β g d^2 H_(x x)\/2$. Since $d^2+(H-d)(H+d)=H^2$, adding it restores @second. Factoring the difference avoids subtracting rounded squares. It cannot recover an elevation already lost on adding the depth. Surface tension adds to $B$ the derivative of $(σ\/ρ)(η_x-η_x\/sqrt(1+η_x^2))$. The program computes this difference as $η_x^3\/(1+η_x^2+sqrt(1+η_x^2))$, which keeps the digits of gentle slopes.

*The other equations* are split in the same way. The equations of Whitham, Green and Naghdi (@wgn-equations) have $C_q=d\/(1+(k d)^2 F^2\/3)$, and $F u_x$ stands in place of $u_x$. In a system for low waves $C_q=S P$ and $C_η=S R$ by @kept-table. There remain $-i k S$ times the coefficients of $η q$ in the first row and of $q^2\/2$ in the second. When $b≠d'$ the first row has the factor $1\/(1+b(k d)^2)$ and the second $1\/(1+d'(k d)^2)$. An equation for one direction has the single number $-i k C_m-ν_k$ and the force $-i k S$ times the coefficients of $f(η)$. A free wave of each equation thus moves without any error of the time steps.

In a step from the time $t_0$ the integrating factor $exp(-(t-t_0)L_k)$ cancels the linear term on differentiation. The default `LawsonDP54()` advances the transformed force with a pair of orders five and four. Their difference estimates local error. See #cite(<Lawson1967>,supplement:[p. 374, Eq. (3.3)]) and #cite(<Dormand1980>,supplement:[p. 23, table 2]). The interaction can still limit the step. For noise use a fixed positive step. The two random increments reproduce the free covariance as the #link("https://waterwavelab.org/docs/WaveTimeSteppers/manual.pdf")[time-stepping manual] derives in its section on random increments.

*Which scales enter the test?* A long wave has $abs(hat(q)_k)≈ω_0 abs(hat(η)_k)$ with $ω_0=sqrt(g\/d)$. In fact a single travelling linear mode has ratio $sqrt(C_η\/C_q)$ by the two rows above. For a fresh adaptive run with no `atol` supplied, `evolve!` uses the relative tolerance $r$ (`rtol`, by default $10^(-6)$) and
$ A=max_(k>0) max(abs(hat(η)_k),abs(hat(q)_k)\/ω_0), quad
 a_η=max(r A\/100,ε d), quad a_q=ω_0 a_η, $
where $ε$ is the spacing at one. The absolute tolerances ignore both means. A restart keeps its previous settings. On 65 points in 20 m of length and one metre of depth use $g=9.81$ m/s², $β=2\/15$, $u=0.2$ m/s and $η=0.5+0.001 cos(π x\/10)$ in metres. The two Fourier components of the cosine have modulus $0.0005$. The default gives #number("levelScale") m and #number("flowScale") m/s. For very short waves the ratio can be much larger than $ω_0$. Check the result with tighter tolerances.

#figure(kind:table,placement:none,numbers-table("drift"),caption:[Two waves half a metre high meet within 10 s, for $β=2\/15$ and $d=1$ m. The last columns give the relative change of the energy and the error in metres against a run with `rtol=1e-12`.]) <drift-table>

In @drift-table the energy drift shrinks with the surface error. A small drift alone cannot bound the error.

== Which method? <method-choice>

Begin with `LawsonDP54()` (#cite(<Lawson1967>,supplement:[p. 374, Eq. (3.3)]); #cite(<Dormand1980>,supplement:[p. 23, table 2])). For a very accurate run without damping try `method=LawsonVerner(8)` (#cite(<Verner1978>,supplement:[p. 788, Table 7])) after `using WaveTimeSteppers`. At one part in a thousand million it leads on eight of the nine undamped waves (@methods-table). Some stages go backwards, so damping rules it out.

#figure(kind:table,placement:none,numbers-table("methods",compact:true),caption:[Estimated calls at a relative surface error of $10^(-6)$ in the first four columns of counts and $10^(-9)$ in the last two. Lawson and Verner are the methods above. Unsplit applies the same pair as Lawson to the whole equation without the exponential. The fourth count appears only when another method beats Lawson. The dash marks the excluded run.]) <methods-table>

Measure the largest nodal difference at the end relative to the largest initial elevation in modulus. The reference uses Verner of order eight, or six with damping, at `rtol=1e-12`. A second reference of order nine on the whole equation agrees within $10^(-11)$ on this scale. Interpolate linearly in the logarithms of calls and errors at the last crossing of the target. If all trials meet it, use the first count. The numbers compare work on the same grid.

All these waves obey the equations of Serre. The other equations differ from them in the price of one evaluation (@cost-table), not in the treatment of the free waves.

At $10^(-6)$ the default has the lowest count or ties at the displayed precision on eight waves among all methods tried. The exceptions matter. For the long sea Verner takes #number("longCalls") calls. For the damped sea `GeneralizedLawson(LawsonDP54(), 1)` (#cite(<Krogstad2005>,supplement:[p. 81, Eqs. (58)–(59)])) takes #number("dampedCalls"). It subtracts a slowly varying part of the force before applying the pair.

On one metre of water the bore rises 0.2 m and solitary and train heights are in metres. The train has wavelength 10 m. Two crests of 0.5 m meet. A Gaussian trough starts 0.7 m deep. The ripples, short sea, long sea and damped sea have root mean square elevations 0.005, 0.08, 0.1 and 0.08 m. The spectral scale is 1 rad/m except for the long sea at 0.25 rad/m. Only the damped sea has losses at rate $0.02 k^2$ in SI units.

== Why solve for the input as well? <reverse-search>

A prescribed velocity must survive conversion to the state and back. Define $W v=Π(H v)$ and $A v=Π(H v-γ(H^3 v_x)_x)$. To find the velocity solve $A u=W q$. To start from a velocity solve $W q=A u$. Both are symmetric and positive in the mean product
$ ⟨v,w⟩=2 thin "Re" sum_(j=0)^N overline(hat(v)_j)hat(w)_j-hat(v)_0 hat(w)_0. $
Indeed opposite frequencies give conjugate products and the mean occurs only once. The two quadratic forms are means of $H v^2$ and $H v^2+γ H^3 v_x^2$ on the fine grid. Test either equation with one to see that the means of $H q$ and $H u$ agree. Dividing by $H$ pointwise and cutting off the result need not solve the projected equation.

For the second search divide the residual by the sampled depth and transform back, keeping only the retained modes. Denote this operation by $P$. Division can create arbitrarily high modes, so $P$ uses the discrete mean on $M$ points throughout. For the first search solve the periodic difference equations of @ring instead. Both operations are positive and symmetric, since projection back is adjoint to evaluation for the mean products.

*In the systems for low waves* the flux of water is $S(P q+η q)$ by @kept-table, and the velocity averaged over the depth is this flux divided by $H$. To start from a velocity solve $P q+Π(η q)=S^(-1)Π(H u)$ for $q$. The left side is symmetric. Its quadratic form is the integral of $q P q+η q^2$, which is positive when $P⩾d$, since the depth $H$ is positive. The approximate inverse divides each wave by its number $P$. In the form `:aceves_sanchez` $P=d K$ tends to zero for short waves. Where the surface lies below still water the form can then be negative, the same fault as in @growth, and the program says so instead of returning a state.

#figure(kind:table,placement:none,numbers-table("inverse",compact:true),caption:[Conversion from velocity to $q$ for $d=g=1$, $β=2\/15$ and a solitary wave centred on a period of 60 with 257 points. The depth ratio uses the fine grid. The next columns give the bound and factor of @mass-bound, passes with and without division and maximum nodal velocity error after conversion back.]) <convert-table>

*What counts as a pass?* For either system $B x=b$ start at zero. A zero right side gives zero. Otherwise divide $b$ by the power of two that puts its largest real or imaginary component in modulus in $[1,2)$. This protects small residual products. With $r$ the scaled right side start with $v=P r$ and $ρ=⟨r,v⟩$. Each pass uses
$ α &= ρ\/⟨v,B v⟩, quad x ← x+α v, quad r ← r-α B v,\
 z &= P r, quad ρ' = ⟨r,z⟩, quad v ← z+(ρ'\/ρ)v, quad ρ ← ρ'. $
Before each pass test $ρ⩽(ε\/4)^2 ρ_0$ with $ε$ the spacing at one. Restore the power of two on success. Exhausting four times the precision in bits means failure. The test uses the updated residual. Rounding can make the residual formed afresh larger.

== How does the periodic solve close? <ring>

Number the fine points from 1 to $M$ cyclically. Put $h=L\/M$, $c_j=γ H_j^3$ and $l_j=(c_j+c_(j+1))\/(2h^2)$. Taking a difference of the two neighbouring fluxes gives the equation
$ H_j v_j+l_j (v_j-v_(j+1))+l_(j-1) (v_j-v_(j-1))=f_j. $
Multiplying by $v_j$ and summing gives $sum_j (H_j v_j^2+l_j (v_j-v_(j+1))^2)$ on the left. This is positive for nonzero $v$.

Hold the last value aside. The first $M-1$ equations now have a tridiagonal matrix $T$ and right side $f_(1:M-1)+b v_M$ where $b=l_M e_1+l_(M-1)e_(M-1)$. Elimination gives pivots and ratios
$ d_1=H_1+l_1+l_M, quad d_j=H_j+l_j+l_(j-1) (1-r_(j-1)), quad r_j=l_j\/d_j. $
Indeed adding $r_(j-1)$ times the preceding row removes the lower entry. Apply the same addition to the right side, then work backwards by dividing each new right side by $d_j$ and adding $r_j$ times the next solution value, starting with zero beyond the block.

Solve once for $w=T^(-1)b$. For each new load solve for $y=T^(-1) f_(1:M-1)$. Substitution in the last equation gives
$ v_M=(f_M+b^⊤ y)/(H_M+l_M (1-w_1)+l_(M-1) (1-w_(M-1))),quad v_j=y_j+w_j v_M quad (j<M). $
This takes work proportional to $M$. In exact arithmetic $d_j>l_j$ and $0⩽r_j<1$ by induction. Both sweeps preserve nonnegativity and take strictly positive data to strictly positive results. Thus $w⩾0$, and $T(bold(1)-w)$ equals the vector of the first $M-1$ depths, giving $w<bold(1)$. The last denominator is at least $H_M>0$.

For the box of @convert-table with $a=0.8$ take $f_j=sin(2π j\/M)+0.3 cos(6π j\/M)$. At $M=#number("mesh")$ the largest absolute residual from substituting the double precision answer at 256 bits is #number("ringError").

== Why does division by depth help? <mass-bound>

Let $l,h$ be the least and greatest depths on the fine grid. Every eigenvalue of $P W$ lies between one and $κ=(h+l)^2\/(4h l)$. Consequently the error measured in the $W$ norm after $j$ passes is at most $2((sqrt(κ)-1)\/(sqrt(κ)+1))^j$ times its initial value in exact arithmetic.

#proof[Write $q_C (v)=⟨v,C v⟩$. For nonzero $r$ the quotient $q_P (r)\/q_(W^(-1)) (r)$ gives the eigenvalue when $P r=λ W^(-1)r$. Cauchy–Schwarz on the grid with weights $H$ and $1\/H$ gives $⟨r,v⟩^2⩽q_P (r) q_W (v)$. Take $v=W^(-1)r$ for the lower bound. Ordinary Cauchy–Schwarz applied to $W^(±1\/2)r$ gives $⟨r,r⟩^2⩽q_W (r)q_(W^(-1)) (r)$. Thus the quotient is at most $q_P (r)q_W (r)\/⟨r,r⟩^2$.

The inequality $(h-H)(H-l)⩾0$ gives $H+h l\/H⩽h+l$. Average with weights $r_j^2$ and bound the geometric mean by the arithmetic mean to obtain
$ 2sqrt(h l q_W (r)q_P (r))⩽q_W (r)+h l q_P (r)⩽(h+l)⟨r,r⟩. $
Squaring proves the upper bound, which is Kantorovich's inequality (#cite(<Kantorovich1948>,supplement:[pp. 142–143, Lemma])). The passes above are ordinary conjugate gradients for the symmetric matrix $P^(1\/2) W P^(1\/2)$ in the variable $P^(-1\/2)x$, by substitution. Its energy norm is the original $W$ norm and it is similar to $P W$. Apply the same theorem as in @passes-bound.]

// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Waves that keep their shape <shapes>

To test the program we need waves of known shape and speed. For the equations of Serre a cubic gives both. For the others we search.

== One cubic for every wave <cubic>

Consider a rightward wave of speed $c>0$. Write primes for derivatives in $ξ=x-c t$. Integration of @continuity gives
$ H(c-u)=m, $ <discharge>
where the constant $m$ is the flow that passes below an observer who travels with the wave.

#proposition[Let $H(ξ)>0$ be smooth, let $H'$ vanish only at isolated points and let $u=c-m\/H$ with constants $c$ and $m≠0$. Then $η=H-d$ and $u$ solve the equations of motion if and only if there are constants $b_1$ and $b_2$ with
$ D(H)H'^2=-H^3+b_2 H^2+b_1 H+m^2/g,quad D(H)=(γ m^2)/g-β/2 H^3. $ <profile>] <steady>
#proof[By construction @continuity holds. With $u'=m H'\/H^2$, we obtain from @variable
$ q=u-γ/H (H^3 u')'=u-γ m (H''+H'^2/H). $
Now @second gives $(E-c q)'=0$. With $u-c=-m\/H$ and $u^2=c^2-2c m\/H+m^2\/H^2$,
$ E-c q &=-m/H u+(γ m^2)/H (H''+H'^2/H)+g η-1/2 u^2-(3γ m^2)/(2H^2)H'^2-β/2 g(H^2 H''+H H'^2)\
  &=m^2/(2H^2)-c^2/2+g η+G H''+1/2 G_H H'^2,quad G(H)=(γ m^2)/H-β/2 g H^2, $
since $G_H=-γ m^2\/H^2-β g H$. The equation thus says that
$ G H''+1/2 G_H H'^2=B-g H-m^2/(2H^2) $
with a constant $B$. Multiply by $2H'$. The left side becomes $(G H'^2)'$ and the right side is the derivative of $2B H-g H^2+m^2\/H$. One integration and a multiplication by $H\/g$ give @profile, since $H G\/g=D$. In the other direction multiply @profile by $g\/H$, differentiate, divide by $2H'$ where $H'≠0$ and use continuity at the isolated points where it vanishes.]

For crest $H_1$ and trough $H_2$ write
$ D(H)H'^2=(H_1-H)(H-H_2)(H-H_3),\
  D(H)=γ H_1 H_2 H_3-β/2 H^3,quad m^2=g H_1 H_2 H_3. $ <three-roots>

#proposition[Let $H_1>H_2⩾H_3>0$ and $D(H_1)>0$. Put $a=H_1-H_2$ and $Δ_H=H_2-H_3$.
For $Δ_H>0$ let $2θ'=sqrt((Δ_H+a cos^2 θ)\/D(H))$ with $θ(0)=0$ and $H=H_2+a cos^2 θ$. This is a periodic wave with a crest at $ξ=0$.
For $Δ_H=0$ and $H_2=d$ let $2φ'=sqrt(a\/D(H))$ with $φ(0)=0$ and $H=d+a sech^2 φ$. This is a solitary wave over still water of the depth $d$. Its speed is $c=sqrt(g(d+a))$ for every $β$.] <cubic-wave>
#proof[The function $D$ is nonincreasing, so that $D(H)⩾D(H_1)>0$ for $H⩽H_1$. The right sides are smooth and bounded, and both equations have a smooth solution for all $ξ$. In the first case $H'=-2a cos θ sin θ thin θ'$ and
$ D(H)H'^2=a^2 sin^2 θ cos^2 θ(Δ_H+a cos^2 θ)=(H_1-H)(H-H_2)(H-H_3). $
The rate $θ'$ is bounded below by a positive number. Hence $θ$ grows without limit, and since the right side has the period $π$ in $θ$, the depth $H$ is periodic in $ξ$. In the second case $H'=-2a sech^2 φ tanh φ thin φ'$ and
$ D(H)H'^2=a^3 sech^4 φ tanh^2 φ=(H_1-H)(H-d)^2. $
Again $φ'$ is bounded below, so that $H->d$ on both sides. In both cases $H'$ vanishes only at crests and troughs, or at the one crest, and @steady applies. Still water far away means $u->0$. By @discharge $m=c d$, and $m^2=g(d+a)d^2$ gives the speed.]

== The solitary wave <solitary>

A height is all that a solitary wave needs. The program lets one run and compares it with the exact wave at the new place.

#example("exact")

After 20 m the computed profile lies within a micrometre of the exact wave.

*Without $β$* the function $D=γ d^2 (d+a)$ is constant with $γ=1\/3$, and the wave is the Rayleigh solitary profile of #cite(<Serre1953a>,supplement:[pp. 861–864]) and #cite(<Carter2011>,supplement:[p. 261, Eq. (9)]),
$ η=a sech^2 (κ(x-c t)),quad κ^2=(3a)/(4d^2 (d+a)). $ <classical-solitary>
*With $β$* the angle $φ$ follows from its equation by numerical integration, as in #cite(<Clamond2015c>,supplement:[pp. 250–251, Eqs. (48) and (50)]). The wave keeps its height and its speed. It becomes narrower at the crest, and its tails fall off a little more slowly. Far from the crest $2φ'$ tends to $sqrt(a\/D(d))$ with $D(d)=d^2 (d\/3+γ a)$, so that
$ η≈4a A e^(-abs(x-c t)\/ℓ),quad ℓ=d sqrt((d+3γ a)/(3a)), $ <far>
with a number $A$ that equals one for $β=0$. For $β=0$ put the crest in the middle of a box of length $L=30ℓ$. The ends are then $15ℓ$ away and the tail there is about $4e^(-15)a≈1.2 times 10^(-6)a$. The call #name("solitary_wave") refuses a box in which more than one part in a thousand is left.

To send the wave to the left call #name("reverse_flow!").

== Trains of waves <trains>

A periodic wave needs two numbers, its height from trough to crest and its length.

#example("train")

Two waves, each 12~m long and 0.4~m high, fill a box of 24~m. The crests stand 0.289~m above the mean level and the troughs lie 0.111~m below it. The train travels at 3.145 m/s, a very low wave of this length at 3.000 m/s.

A train has the length and the mean depth (for the classical case in terms of Jacobi's elliptic function, see #cite(<Serre1953a>,supplement:[pp. 861–864]), #cite(<El2006>,supplement:[p. 4, Eqs. (9)–(11)]) and #cite(<Carter2011>,supplement:[pp. 260–261]))
$ λ=2 integral_0^π sqrt(D(H)/(Δ_H+a cos^2 θ)) dif θ,quad
  d=2/λ integral_0^π H sqrt(D(H)/(Δ_H+a cos^2 θ)) dif θ, $ <length-depth>
since $dif ξ=dif θ\/θ'$ and one wave takes the angle $π$. For given $a,λ,d$ the solver searches for $H_2$ and $Δ_H$ that satisfy both conditions. The integrals alone guarantee neither existence nor uniqueness. The flow through a fixed section is $H u=c H-m$, and its mean over a period is $c d-m$. Our trains carry no water on average, which gives them the speed
$ c=m/d=1/d sqrt(g H_1 H_2 H_3). $ <train-speed>

*Low waves.* As $a->0$ the depth becomes constant and $θ'=k\/2$ with $k=2π\/λ$. The equation for $θ'$ gives $Δ_H=k^2 D$ with $D=γ d^2 (d-Δ_H)-β d^3\/2$, and hence $Δ_H\/d=(k d)^2\/(3(1+γ(k d)^2))$. Then $c^2=g d(1-Δ_H\/d)$ is @small-speed again.

See @train-search for the two integrals and the construction of the sampled profiles.

== The highest waves <highest-waves>

#drawing("family",placement:none,width:94%,caption:[Profiles for $β=2\/15$. Labels give the height $a\/d$ in both panels. For length $8d$ the computed limit is about $#number("trainLimit")d$ from trough to crest. The dotted line marks the highest Euler solitary wave.]) <fig-family>

Classical solitary waves have no height limit. For $β>0$ the sufficient condition $D(H_1)>0$ in @cubic-wave becomes
$ (1+a/d)^2<1+2/(3β) quad "or, for" β=2\/15,quad a/d<sqrt(6)-1≈1.4495. $ <limit-height>

#proposition[Let $β>0$, $H_1>H_2⩾H_3>0$ and $D(H_1)=0$. A continuous wave that satisfies @three-roots on both sides of an isolated crest $H_1$ has a corner there. Its two sides have the slopes $±s$ with
$ s^2=(2(H_1-H_2)(H_1-H_3))/(3β H_1^2). $ <corner-slope>
For the highest solitary wave with $β=2\/15$ the two sides enclose the angle $2arctan(1\/s)=#number("corner")°$.] <corner>
#proof[Now $γ H_1 H_2 H_3=β H_1^3\/2$ and $D(H)=β(H_1^3-H^3)\/2=β(H_1-H)(H_1^2+H_1 H+H^2)\/2$. The factor $H_1-H$ cancels in @three-roots, and
$ H'^2=2/β ((H-H_2)(H-H_3))/(H_1^2+H_1 H+H^2). $
Taking $H->H_1$ gives @corner-slope. For $H_2=H_3=d$ and $β=2\/15$, $s=sqrt(5)(1-1\/sqrt(6))$. Each flank makes the angle $arctan(1\/s)$ with the vertical.]

The continuous profile solves @three-roots almost everywhere. We claim no weak solution of the evolution equations at the corner. For the full equations #cite(<Williams1981>,supplement:[pp. 140 and 157, table 5]) gives $0.8332d$ and 120°. Taller profiles test the code.

*The crest angle.* Put $k d=i y$ in the full squared speed divided by $g d$. This gives $tan y\/y$, whose first positive pole is at $y=π\/2$ because the cosine vanishes there. In @small-speed the denominator becomes $1-(1\/3+β\/2)y^2$. It vanishes there for $β=8\/π^2-2\/3$, while the numerator is nonzero. Thus the choice $β=(2\/3)(12\/π^2-1)≈0.1439$ matches the first Euler pole at $k d=i π\/2$ in @small-speed. The same slope appears in #cite(<Clamond2015c>,supplement:[p. 252, Eqs. (57) and (60)]). The printed angles 28.4° and 37.3° equal $π-2s$ for $β=2\/15$ and $0.1439$. The geometry gives 74.2° and 77.5°.

*How high is the last train?* For the right panel of @fig-family measure lengths in depths. Write $h=H_2$, $z=h+a$, $δ=H_2-H_3$. With $β=2\/15$ the condition $D(z)=0$ gives $δ=h-z^2\/(6h)$. Set $x=cos θ$ on the first quarter turn. The factor $z-H=a(1-x^2)$ cancels the square from the differential in @length-depth, leaving
$ vec(8,0)=4 integral_0^1 vec(1,H-1)sqrt((a(z^2+z H+H^2))/(15(δ+a x^2))) dif x,quad H=h+a x^2. $
Solve these regular equations for $h,a$ by Newton iteration. Composite Simpson sums with 512 and 1024 intervals at 256 bits agree to better than $10^(-9)$ in height. The smooth search instead reached #number("reached"). The three profiles use 20, 60 and 99.9 per cent of that last height.

== Steady waves of the other equations <other-steady>

Must every equation of @ladder have its own formula? Two of them share one, and their solitary waves run at the speed $c_0 (1+a\/(2d))$, the beginning of $sqrt(g(d+a))$.

#proposition[Let $μ_1≠0$ and let $a≠0$ have the sign of $μ_1$, with $2d+a>0$. The wave
$ η=a sech^2 (κ(x-c t)),quad c=c_0 (1+a/(2d)) $ <kdv-wave>
solves the equation of Korteweg and de Vries when $κ^2=a\/(8μ_1 d^3)$. For $μ_1>0$ it solves that of Benjamin, Bona and Mahony when $κ^2=a\/(4μ_1 d^2 (2d+a))$.

For $1\/3<τ<(2sqrt(30)-5)\/15≈0.397$ we have $μ_1<0<μ_2$, and Kawahara's equation has the trough
$ η=a sech^4 (κ(x-c t)),quad κ^2=-μ_1/(52μ_2 d^2),quad a=-(70μ_1^2 d)/(169μ_2),quad c=c_0 (1+(18a)/(35d)). $ <kawahara-trough>] <kdv-solitary>
#proof[Let $s=sech^2 (κ ξ)$ with $ξ=x-c t$. Then $s'=-2κ s tanh κ ξ$ and $s'^2=4κ^2 (s^2-s^3)$. One more derivative and a division by $2s'$ give $s''=4κ^2 s-6κ^2 s^2$. For the power $n$ the product rule yields
$ (s^n)''=n s^(n-1)s''+n(n-1)s^(n-2)s'^2=4n^2 κ^2 s^n-2n(2n+1)κ^2 s^(n+1). $ <powers>
A steady wave has $η_t=-c η'$. With still water far away one integration turns @kawahara-equation without $μ_2$, and @bbm-equation, into
$ μ_1 d^2 b_0 η''=(c/c_0-1)η-3/(4d) η^2, $
where $b_0=1$ in the first case and $b_0=c\/c_0$ in the second. Insert $η=a s$ and compare the terms with $s$ and those with $s^2$,
$ 4μ_1 d^2 b_0 κ^2=c/c_0-1,quad 6μ_1 d^2 b_0 κ^2=(3a)/(4d). $
Their quotient gives $c\/c_0=1+a\/(2d)$, and the second gives $κ^2$.

The steady form of @kawahara-equation is $μ_2 d^4 η''''+μ_1 d^2 η''+3η^2\/(4d)=(c\/c_0-1)η$. Insert $η=a s^2$. By @powers $(s^2)''=16κ^2 s^2-20κ^2 s^3$ and $(s^3)''=36κ^2 s^3-42κ^2 s^4$, so that $(s^2)''''=256κ^4 s^2-1040κ^4 s^3+840κ^4 s^4$. The terms with $s^3$, $s^4$ and $s^2$ give in turn
$ 1040μ_2 d^4 κ^4+20μ_1 d^2 κ^2=0,quad 840μ_2 d^4 κ^4=-(3a)/(4d),quad c/c_0-1=256μ_2 d^4 κ^4+16μ_1 d^2 κ^2. $
The first gives $κ^2$, the second $a$, and the third equals $-36μ_1^2\/(169μ_2)=18a\/(35d)$.]

A formula like the last one goes back to Yamamoto and Takizawa, as #cite(<Kichenassamy1992>,supplement:[p. 1145]) tell. It gives one trough for each depth, while the classical solitary wave @kdv-wave of #cite(<Korteweg1895>,supplement:[p. 429, Eq. (17)]) and #cite(<Benjamin1972a>) likewise turns into a depression wave for $τ>1\/3$, as observed on mercury by #cite(<Falcon2002>).

*When there is no formula* the program searches. In the frame of a steady wave each flux less $c$ times its field is constant, and zero when the water far away is still. Put the crest at $x=0$. Every field is then a sum of cosines. Take their coefficients and the speed $c$ as unknowns. There are as many equations, since each coefficient of a flux must be $c$ times that of the field, and the crest must have the given height. For a train the mean level and the mean flow of water vanish instead of two of them, and the height counts from the trough. Newton's method solves these equations.

It needs a good start. The search begins with a low wave of the shape @kdv-wave, or with a sine wave for a train. It then raises the height step by step and starts each time from the last wave. At each height it adds coefficients until the last ones fall below $10^(-7)$ of the wave, and lengthens the period until the tails have died out. At the final height it goes on to the rounding errors. A wave that needs more than 2000 unknowns is refused, and the message tells the height that was reached.

*Which waves exist?* In the equation of Whitham the crests get sharper with the height. The existence of a highest solitary wave with a cusp at its crest is proved in #cite(<Ehrnstrom2023>,supplement:[p. 126]). In our units its height is $2c d\/(3c_0)$. In Kawahara's equation with $τ<1\/3$ every speed above $c_0$ belongs to some free wave as well. The search for a hump fails there, and the message names the wave that keeps pace with the crest. The regularised equations have no smooth steady wave (@regularised-section).

*Is the search right?* For the equations of Serre it meets the integrals of @cubic-wave within $10^(-12)d$. By the theorem of #cite(<Chen1998b>,supplement:[p. 46]), the system @boussinesq-family with $(a,b,c,d')=(0,7\/30,-2\/15,7\/30)$ has the solitary wave
$ η=d/2 sech^2 (sqrt(15/56) (x-c t)/d),quad q=sqrt((6g)/(7d)) η,quad c=sqrt(32/21) c_0. $
The search finds it within $10^(-12)d$ as well.

== How is a long train computed? <train-search>

Near the trough of a long wave, $δ=Δ_H$ may be so small that $H_2-H_3$ loses most of its digits. Keep the logarithm of the gap instead. Use depths as units in this section, so $d=1$. With $Z=δ sinh^2 y\/(a+δ)$ put $cot θ=sqrt(δ\/(a+δ)) sinh y$. Then
$ cot^2 θ=Z, quad cos^2 θ=Z/(1+Z), quad δ+a cos^2 θ=(δ cosh^2 y)/(1+Z). $
Since $dif(cot θ)=-(1+Z)dif θ$, the absolute differential for increasing $y$ is
$ abs(dif θ)=sqrt(δ/(a+δ)) (cosh y)/(1+Z) dif y. $
The factor $cosh y$ cancels the one from the square root in @length-depth. The two ends of the period go to opposite infinities and the trough goes to zero. The length and the excess water over one period give two conditions,
$ vec(λ,0)=2/sqrt(a+δ) integral_(-∞)^∞ vec(1,H-1) sqrt(D(H)/(1+Z)) dif y,quad H=H_2+(a Z)/(1+Z). $ <smooth-length>

*How many terms?* Write $b=ln δ$ and let $ε$ be the spacing at one in the working precision. On the positive half-line take equally spaced points $y_j=j h$ with $h=9\/(-ln ε)$. Count zero with half weight and double the sum by symmetry. Evaluate
$ Z=(exp(b+2y_j)(1-exp(-2y_j))^2)/(4(a+δ)). $
Expanding the square recovers the definition without forming a huge $sinh^2 y_j$. Include the first point with $Z⩾ε^(-2)$, then stop. Beyond this point $sinh(y_j+t)⩾e^t sinh y_j$ for $t⩾0$. Thus $1\/sqrt(1+Z)$ there is at most $ε e^(-t)$. Multiplying by the largest remaining factors bounds the omitted integral. For the omitted sum the same bound holds since $h\/(e^h-1)⩽1$.

The spacing is a practical choice. For a smooth train $D(H)>0$ on the real axis. At both ends $H$ approaches $H_1$ exponentially, uniformly in a narrow complex strip. Compactness of the remaining interval gives a strip where the square root is analytic. On a closed strip of half-width $s$ inside it the integrands decay like $e^(-abs("Re" y))$. The infinite sum therefore has error $O(exp(-2π s\/h))=O(ε^(2π s\/9))$ by #cite(<Trefethen2014>,supplement:[p. 400, theorem 5.1]). The zeros of $1+Z$ nearest the axis have imaginary part $±π\/2$, since $sinh y$ must be purely imaginary with modulus above one. This suggests the exponent $π^2\/9$ in a wide strip. Zeros of $D$ can lie closer. There is no uniform accuracy guarantee near a corner.

*How is the height reached?* Start at $H_2=1$ with the low-wave gap of @trains. Raise the height first by the smaller of that gap and the requested height. At each height use the preceding pair $(H_2,b)$ to start Newton's method on @smooth-length. Reject $H_2⩽δ$ or $D(H_1)⩽0$. For the Jacobian increase each variable separately by $sqrt(ε)$ and divide the residual change by that increment. Subtract the solution of the linear system with the residual on the right. Accept when both corrections have modulus below $ε^(3\/4)$. A singular or nonfinite Jacobian or 30 unsuccessful iterations means failure.

Double the height increment on success, stopping at the requested height. On failure divide the increment by four unless it is already at most one thousandth of the height attained, in which case report the last height. The last height can fall short of the true limit. A small Newton correction also leaves the quadrature error untouched.

*How is the wave drawn?* For either wave in @cubic-wave sort the distances from the nearest crest to the nodes and their midpoints. Integrate the angle once outwards with `LawsonVerner(8)` (#cite(<Verner1978>,supplement:[p. 788, Table 7])), using $max(8ε,10^(-30))$ for both tolerances and at least double precision. For a train cap the angle in the cosine at $π\/2$ so that rounding in a long trough cannot start another crest. Form the state from the nodal values. Multiplication of each elevation coefficient by $exp(i k L\/(2n))$ shifts the samples to the midpoints. Reject the grid if the interpolant at a midpoint or at the crest misses by a tenth of the height or more. A solitary wave also needs some sampled excess depth below $a\/1000$. These are screens for gross error. Repeat the calculation on a finer grid.

*Does the computed train travel unchanged?* A translation of speed $c$ multiplies every Fourier coefficient by $exp(-i k c t)$. Thus the rate of either field $w$ at the start should satisfy $dot(hat(w))_k+i k c hat(w)_k=0$. Compare this test of the whole spatial discretisation with a test of the integrals alone.

#figure(kind:table,placement:none,numbers-table("quadrature",compact:true),caption:[Trains of length 16 with $d=g=1$, $β=2\/15$ and 257 points. The third column is the larger change in the two integrals on replacing the transformed sum by the original angle at 256 bits with 8192 points. The last columns are the largest Fourier residuals of $η_t+c η_x$ and $q_t+c q_x$ for a crest at the centre.]) <train-check>

In @train-check the last train gives the largest residual in the equation for $q$, although its integrals agree almost as well as those of the lower waves. A derivative multiplies an error by the wavenumber. Check short waves and the grid before asking for more digits in the length.

# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Every model reads w_t = −∂ₓ(L w + N(w)) with a linear flux L w, given by `linear_flux(p)`, and the remaining flux
# N(w), written into `rate` by `flux!`. The time stepper follows the linear part exactly.
function (m::Workspace{T})(rate::NamedTuple{<:Any,<:Tuple{Vararg{Vector}}}, w, t) where {T}
    k = m.p.k
    # A trial that dries the bed has no velocity. The time stepper sees it and takes a shorter step.
    flux!(rate, m, w) || return foreach(x -> fill!(x, T(NaN)), rate)
    foreach(x -> (@. x = -im * k * x), rate)
    return nothing
end

# Arrays without host indexing travel to the host and back once in each evaluation.
function (m::Workspace)(rate, w, t)
    a = map(Array, w)
    b = map(similar, a)
    m(b, a, t)
    foreach(copyto!, rate, b)
    return nothing
end

# The fluxes are H u for η and q u + g η − u²/2 − 3γ H² u_x²/2 − (βg/2)(H² H_xx + H H_x²) − (σ/ρ)(η_x/√(1 + η_x²))_x for q,
# with F u_x in place of u_x in the Whitham–Green–Naghdi equations.
function flux!(rate, m::Motion, w)
    p = m.p
    (; k, κ, β, γ) = p
    g, d = p.domain.gravity, p.domain.depth
    find_velocity!(m, w.η, w.q) || return false
    @. m.work = m.H * m.u
    to_waves!(rate.η, m, m.work)
    @. rate.η -= d * w.q / (1 + γ * _square(κ * d))
    @. m.work = (m.q - m.u / 2) * m.u - 3γ / 2 * _square(m.H * m.v)
    β > 0 || p.τ > 0 || return (to_waves!(rate.q, m, m.work); true)
    slope!(m.z, k, w.η)
    to_points!(m.u, m, m.z)
    if β > 0
        @. m.work -= β * g / 2 * m.H * _square(m.u)
        to_points!(m.v, m, slope!(m.z, k, m.z))
        @. m.work -= β * g / 2 * (m.H - d) * (m.H + d) * m.v
    end
    to_waves!(rate.q, m, m.work)
    if p.τ > 0                                                  # η_x − η_x/r = η_x³/(r + r²) with r² = 1 + η_x²
        @. m.work = _cube(m.u) / (sqrt(1 + _square(m.u)) + 1 + _square(m.u))
        to_waves!(m.z, m, m.work)
        @. rate.q += p.τ * g * _square(d) * im * k * m.z
    end
    return true
end
function linear_flux(p::SerreGreenNaghdi)
    g, d = p.domain.gravity, p.domain.depth
    return (@. d / (1 + p.γ * (p.κ * d)^2)), (@. g * (1 + (p.β / 2 + p.τ) * (p.k * d)^2))
end

# When waves run both ways each flux depends on the other field.
function linear_part(p::LongWaves)
    loss = all(iszero, p.damping) ? 0 : .-p.damping
    A, C = linear_flux(p)
    return PairLinear(loss, (@. -im * p.k * A), (@. -im * p.k * C), loss)
end

function problem(p::LongWaves, w; regime_check=:strict, restart=nothing)
    check_state(p, w)
    motion = workspace(p)
    η = host(w).η
    set_depth!(motion, η) || throw(dry(motion))
    model = isnothing(restart) ? initial_model(p, motion, η, regime_check) : resumed_model(p, restart, regime_check)
    noise = all(iszero, p.noise) ? nothing : WhiteNoise(gusts(p)...)
    energy = conservative(p) ? w -> hamiltonian(motion, host(w)) : nothing
    return SemilinearProblem(motion, linear_part(p); noise, energy, model)
end
# The amplitude of the random pressure in the rate of each field.
gusts(p::SerreGreenNaghdi) = (0, p.k .* p.noise)

function TimeStepper(p::LongWaves, w; regime_check=:strict, method=nothing, kwargs...)
    return TimeStepper(problem(p, w; regime_check), w; method=something(method, LawsonDP54()), kwargs...)
end

# The absolute tolerances of η and q for a relative one. Both follow the largest wave of either field, down to the
# rounding errors of the depth. The mean level and the current never change and would hide a low wave, so they are left out.
function tolerance(p::LongWaves{T}, w, rtol) where {T}
    d, ω = p.domain.depth, sqrt(p.domain.gravity / p.domain.depth)          # in a long wave q is about ωη
    units = both_ways(p) ? (one(ω), ω) : (one(ω),)
    largest = maximum(map((a, unit) -> maximum(abs, view(a, 2:length(a))) / unit, values(w), units))
    a = max(T(rtol) / 100 * largest, eps(T) * d)
    return a .* units
end

"""
    evolve!(w, p, duration; start_time = 0, regime_check = :strict, method = nothing,
            rtol = 1e-6, atol = nothing, first_step = nothing, max_step = nothing,
            controller = nothing, saveat = nothing, observe = nothing,
            stop_after = nothing, max_steps = 10^9, rng = Random.default_rng())
    evolve!(w, p, duration; step, start_time = 0, regime_check = :strict, method = nothing,
            saveat = nothing, observe = nothing, stop_after = nothing,
            max_steps = 10^9, rng = Random.default_rng())
    evolve!(w, p, (t₀, t₁); options...)
    evolve!(w, p, restart; until = restart.final.t, options...)

Return an `Evolution` after advancing the state `w` in place by a duration in seconds, over two times or from a restart.
The first call chooses the steps from a tolerance and the second takes equal steps. The other two
accept the same options but `start_time`. A restart keeps those of its run. The library chooses an
option left at `nothing`, and the help of WaveTimeSteppers explains each of them.
The steps keep the estimated error of each below `rtol = 1e-6`
of the wave, or are equal with `step = h`. By default the linear dispersion and
damping are integrated exactly with the integrating-factor pair `LawsonDP54()`
([Lawson (1967)](@cite:Lawson1967), p. 374, Eq. (3.3);
[Dormand and Prince (1980)](@cite:Dormand1980), p. 23, Table 2), while
`LawsonVerner(8)` ([Verner (1978)](@cite:Verner1978), p. 788, Table 7) and
`GeneralizedLawson` ([Krogstad (2005)](@cite:Krogstad2005), p. 81, Eqs. (58)
and (59)) are available for tight undamped tolerances and damped seas. Noise
needs equal steps (matching the linear stationary covariance of Itô calculus;
see [Gardiner (2004)](@cite:Gardiner2004), pp. 106 to 107), and a damped wave
runs forward only. Give `saveat`, a range or a list of times, to keep samples,
and `method` to choose another method. All keywords of `evolve!` in
WaveTimeSteppers apply.

Before a new run compare the speeds of small waves with those of the full
equations. If more than a tenth of the starting elevation variance has a speed
error above 2.5 per cent, the solver warns. For an error above 10 per cent on
more than a tenth, it throws `RegimeValidityError`. Set `regime_check=:warn`
to run with a warning or `:off` to run silently. The same choice applies to
`TimeStepper(p, w; regime_check=:strict)`. Neither option allows a dry bed.

Read the choice and the two shares as `regime_check`, `warn_share` and
`stop_share` in `result.restart.model` or `stepper.problem.model`. A restart
retains all three. A new duration or pair of times checks the present state.
The mean and the velocity do not count. A flat start gives two zeros even
under noise. The check makes no prediction about waves that arise later.

The result holds the `time` reached, the `samples` with their `sample_times`,
and the numbers of steps `accepted` and `rejected` and of `evaluations` of the
equations. The absolute tolerance `atol` is by default one hundredth of `rtol`
times the largest wave, in metres for the elevation and in proportion for `q`.

The run stops with an error when the bed falls dry at one of the dealiased
points where Galerkin products are formed
([Gottlieb and Orszag (1977)](@cite:Gottlieb1977), pp. 17 and 117 to 118),
five for the shortest wave.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = SerreGreenNaghdi(PeriodicBoxDomain(20.0, 65; depth=1, gravity=9.81));

julia> w = coefficients(p, x -> 0.1cospi(x / 10), 0);

julia> before = conserved_quantities(p, w).energy;

julia> result = evolve!(w, p, 10.0);

julia> result.time, result.restart.model.regime_check
(10.0, :strict)

julia> isapprox(conserved_quantities(p, w).energy, before; rtol=1e-6)
true
```
"""
function evolve!(w, p::LongWaves, time; regime_check=starting_check(time), method=nothing, kwargs...)
    if time isa EvolutionRestart
        return evolve!(w, problem(p, w; regime_check, restart=time), time; method, kwargs...)
    end
    time isa Union{Real,Tuple{Real,Real}} || throw(ArgumentError("give a duration, a pair of times or a restart"))
    backwards = time isa Real ? time < 0 : time[2] < time[1]
    backwards && !all(iszero, p.damping) &&
        throw(ArgumentError("a damped wave cannot be followed backwards, run forward or set damping to zero"))
    get(kwargs, :step, nothing) !== nothing || all(iszero, p.noise) ||
        throw(ArgumentError("noise needs equal steps, give a positive step with evolve!"))
    q = problem(p, w; regime_check)
    chosen = get(kwargs, :step, nothing) === get(kwargs, :atol, nothing) === nothing ?
        (; atol=tolerance(p, w, something(get(kwargs, :rtol, nothing), 1e-6))) : (;)
    try
        return evolve!(w, q, time; method=something(method, LawsonDP54()), kwargs..., chosen...)
    catch failure
        # The state is the last good one. When hardly any water is left somewhere, that is the reason.
        failure isa DomainError || rethrow()
        least, j = findmin(p.domain.depth .+ surface_elevation(p, w))
        least < p.domain.depth / 10 || rethrow()
        throw(DomainError(least, "the bed falls dry near x = $(surface_nodes(p)[j]), where the equations end ($(failure.msg))"))
    end
end

"""
    reverse_flow!(w, p)

Return `w` after reversing the velocity everywhere in place, leaving the elevation unchanged.
The same duration then leads back to the start, where the velocity is reversed
once more, exploiting the time-reversal symmetry of the undamped bidirectional
models ([Serre (1953)](@cite:Serre1953a); [Clamond et al. (2017)](@cite:Clamond2015c);
[Bona et al. (2002)](@cite:Bona2002)). The field `q` changes sign. Damping and
noise must be zero. The equations for waves that run one way have no such
state, and a negative duration follows them backwards.

```jldoctest
julia> using DispersiveWaterWaves, WaterWaveBase

julia> p = SerreGreenNaghdi(PeriodicBoxDomain(20.0, 65; depth=1, gravity=9.81));

julia> w = coefficients(p, x -> 0.1cospi(x / 10), 0.2);

julia> velocity(p, reverse_flow!(w, p)) ≈ fill(-0.2, 65)
true
```
"""
function reverse_flow!(w, p::LongWaves)
    check_state(p, w)
    both_ways(p) || throw(ArgumentError("the waves of this equation run one way only, give evolve! a negative duration to go back"))
    closed(p) || throw(ArgumentError("for a reversal set damping and noise to zero"))
    w.q .*= -1
    return w
end

# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The relative error of the speed of a small wave with x = kd, or the name under which WaterWaveBase knows it.
function speed_model(p::LongWaves{T}) where {T}
    if iszero(p.τ)
        p.name === :KortewegDeVries && return :korteweg_de_vries
        p.name === :SerreGreenNaghdi && iszero(p.β) && return :serre
        p.name === :SerreGreenNaghdi && p.β == T(2) / 15 && return :improved_serre
    end
    p.name in (:Whitham, :WhithamBoussinesq, :WhithamGreenNaghdi) && return zero
    return x -> iszero(x) ? zero(x) : speed(p, x) / exact_speed(p, x) - 1
end

function initial_model(p::LongWaves{T}, motion, η, regime_check) where {T}
    # The conjugate at negative k contributes an equal share. Leave out the mean.
    variance = 2 .* abs2.(view(η, 2:length(η)))
    # Apply the rounding floor of the time tolerance to the whole sea, never to individual waves.
    flat = sqrt(sum(variance)) <= eps(T) * p.domain.depth
    flat && fill!(variance, zero(T))
    report = check_regime(speed_model(p), view(p.k, 2:length(p.k)), variance, p.domain.depth; regime_check)
    flat || (report = check_height(p, motion, report))
    return (; equations=p, report...)
end

# A second look at the height of the sea, for the equations that need it. The motion holds its depth on the points.
check_height(p, motion, report) = report

# The speed c₀ + f′(η) of a long wave of the elevation η against that of the shallow water equations. The variance of
# each place counts, and the thresholds are those of the short waves.
function check_height(p::OneWay{T}, motion, report) where {T}
    p.nonlinearity === :full && return report
    rises, d = last(STEEPENING[p.nonlinearity]), p.domain.depth
    ζ = (motion.H .- d) ./ d
    level = sum(ζ) / length(ζ)
    error(ζ) = abs((1 + rises(ζ)) / (1 + last(STEEPENING.full)(ζ)) - 1)
    share(most) = sum(ζ -> error(ζ) > most ? (ζ - level)^2 : zero(ζ), ζ) / sum(ζ -> (ζ - level)^2, ζ)
    warn, stop = share(T(1) / 40), share(T(1) / 10)
    speak(p, report.regime_check, warn > T(1) / 10, stop > T(1) / 10) do
        most = argmax(error, ζ)
        "This $(title(p)) moves $(percent(stop > T(1) / 10 ? stop : warn)) per cent of the variance of the sea at a speed " *
        "wrong by more than $(stop > T(1) / 10 ? 10 : 2.5) per cent because of its height. At the elevation $(round(Float64(d * most); sigdigits=3)) " *
        "a long wave runs $(percent(error(most))) per cent wrong. Take nonlinearity = :full or equations for waves that run both ways."
    end
    return (; report.regime_check, warn_share=max(report.warn_share, warn), stop_share=max(report.stop_share, stop))
end

# Over the constant elevation η the squared speed of small waves is (A + Bη)C, negative for the shortest ones of some
# systems when η < 0. They then grow, the faster the shorter they are.
function check_height(p::TwoWay, motion, report)
    A, η = first(linear_flux(p)), minimum(motion.H) - p.domain.depth
    j = findfirst(<(0), A .+ first(motion.factors) .* η)
    speak(p, report.regime_check, false, j !== nothing) do
        "The surface lies $(round(Float64(-η); sigdigits=3)) below still water. There the waves of these " *
        "$(title(p)) with kd ⩾ $(round(Float64(p.k[j] * p.domain.depth); sigdigits=3)) grow, the faster the shorter they are. " *
        "Take another system, for example WhithamBoussinesq(box, :dinvay)."
    end
    return report
end

percent(x) = round(100Float64(x); sigdigits=3)
function speak(message, p, regime_check, warn, stop)
    regime_check !== :off && (warn || stop) || return nothing
    stop && regime_check === :strict && throw(RegimeValidityError(message() * " Pass regime_check = :warn to run it all the same."))
    @warn message()
    return nothing
end

# The saved shares describe the initial sea, even if noise or the motion itself has since made short waves.
starting_check(time) = time isa EvolutionRestart && hasproperty(time.model, :regime_check) ? time.model.regime_check : :strict

function resumed_model(p, restart, regime_check)
    model = restart.model
    hasproperty(model, :regime_check) && hasproperty(model, :equations) && isequal(model.equations, p) ||
        throw(ArgumentError("the run began with another equation, start a new run with a duration"))
    regime_check === model.regime_check || throw(ArgumentError(
        "the restart keeps regime_check = :$(model.regime_check), give a duration to check the present sea anew"))
    return model
end

# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Test, Random, DispersiveWaterWaves, WaterWaveBase, WaveTimeSteppers, WaterWaveTestSuite
import TOML

const ANSWERS = TOML.parsefile(joinpath(@__DIR__, "answers.toml"))
const X = Vector{Float64}(ANSWERS["x"])

water(L, n; β=0, damping=0, noise=0, d=1.0, g=1.0) =
    SerreGreenNaghdi(PeriodicBoxDomain(L, n; depth=d, gravity=g); β, damping, noise)

# A field and its derivatives at any place, from the coefficients.
at(p, a, x, order=0) = real(a[1]) * (order == 0) + 2sum(real((im * p.k[j])^order * a[j] * cis(p.k[j] * x)) for j in 2:length(a))
# The surface at the nodes of a grid and the greatest difference between two surfaces.
apart(p, v, w) = maximum(abs, surface_elevation(p, v) .- surface_elevation(p, w))
# The whole rate of change of a state, the linear part included.
function rate(p, w)
    # The instantaneous rate also tests formal solutions outside the range of the model.
    P, r = DispersiveWaterWaves.problem(p, w; regime_check=:off), map(similar, w)
    P.nonlinear!(r, w, 0)
    P.linear isa WaveTimeSteppers.DiagonalLinear && return (; η=r.η .+ only(P.linear.rates) .* w.η)
    (; a, b, c, d) = P.linear
    return (; η=(@. r.η + a * w.η + b * w.q), q=(@. r.q + c * w.η + d * w.q))
end
# Coefficients of a rough random field with the given largest value on the nodes.
function rough(p, size, seed; decay=0.3)
    rng, n = Xoshiro(seed), length(p.k)
    a = [exp(-decay * j) * complex(randn(rng), randn(rng)) for j in 0:n-1]
    a[1] = real(a[1])
    return a .* (size / maximum(abs, [at(p, a, x) for x in surface_nodes(p)]))
end

# The memory that a step takes once everything is compiled.
function third_step(w, s, h)
    step!(w, s, h)
    step!(w, s, h)
    return @allocated step!(w, s, h)
end

# Each kind of equations with its options, for the tests that all must pass.
box(L, n; T=Float64, d=1, g=1, ρ=1) = PeriodicBoxDomain(T(L), n; depth=T(d), gravity=T(g), density=T(ρ))
both(p) = DispersiveWaterWaves.both_ways(p)
const LADDER = [KortewegDeVries, BenjaminBonaMahony, Kawahara, Whitham, b -> KortewegDeVries(b; nonlinearity=:cubic),
                b -> Whitham(b; nonlinearity=:full), Boussinesq, (b -> Boussinesq(b, f) for f in (:bbm, :bona_smith, :nwogu, :beji_nadaoka))...,
                WhithamBoussinesq, b -> WhithamBoussinesq(b, :hur_pandey), RegularisedSaintVenant, WhithamGreenNaghdi]

const groups = ["waves", "meetings", "balances", "symmetries", "forcing", "precision", "solver", "regime", "arrays",
                "laws", "ladder", "steady", "guards", "numbers", "manual", "readers",
                "spectral_extended", "deep_and_variable_bed", "discretizations_cheb_fd",
                "discretizations_fv", "discretizations_cg_dg_bc"]
@testset "DispersiveWaterWaves" begin
    for group in (isempty(ARGS) ? groups : ARGS)
        group in groups || error("choose one of $(join(groups, ", "))")
        @testset "$group" begin
            include("$group.jl")
        end
    end
end

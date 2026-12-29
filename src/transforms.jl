# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# A number of points above `least` whose transforms are fast.
enough_points(::Type{T}, least) where {T} = T <: Union{Float32,Float64} ? nextprod((2, 3, 5), least) : nextpow(2, least)

# The transforms of a real field on M points, of which the first half of the spectrum tells everything. Both are
# used as mul!(result, transform, field) and leave out the factor 1/M.
real_transforms(::Type{T}, M) where {T<:Union{Float32,Float64}} =
    plan_rfft(zeros(T, M)), plan_brfft(zeros(Complex{T}, M ÷ 2 + 1), M)

# Other numbers use the complex transforms of GenericFFT.
struct Forward{P,C}
    plan::P
    room::C
end
struct Backward{P,C}
    plan::P
    room::C
end
function real_transforms(::Type{T}, M) where {T}
    room = zeros(Complex{T}, M)
    applicable(plan_fft!, room, 1:1) || throw(ArgumentError("load GenericFFT to work with numbers of the type $T"))
    return Forward(plan_fft!(room), room), Backward(plan_bfft!(room), room)
end
function mul!(half::Vector, F::Forward, x::Vector)
    copyto!(F.room, x)
    F.plan * F.room
    F.room[1] = real(F.room[1])
    return copyto!(half, 1, F.room, 1, length(half))
end
function mul!(x::Vector, B::Backward, half::Vector)
    copyto!(B.room, half)
    for j in 2:length(half)
        B.room[end+2-j] = conj(half[j])
    end
    B.plan * B.room
    return x .= real.(B.room)
end

# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The operator H v − (c v_x)_x by differences between neighbours, on points in a ring at the distance h. Its matrix
# couples each point to two others and is solved at the cost of a few products per point. The last point is set
# aside, the others are eliminated in their order.
struct Ring{T}
    link::Vector{T}                             # between a point and the next one
    ratio::Vector{T}
    inverse::Vector{T}
    column::Vector{T}                           # the answer to a unit value at the last point
    last::Base.RefValue{T}
end
Ring{T}(M::Integer) where {T} = Ring{T}(ntuple(_ -> zeros(T, M), 4)..., Ref(zero(T)))

function factor!(R::Ring, H, c, h)
    (; link, ratio, inverse, column) = R
    M = length(H)
    @inbounds for j in 1:M
        link[j] = (c[j] + c[j == M ? 1 : j + 1]) / (2h^2)
    end
    inverse[1] = 1 / (H[1] + link[1] + link[M])
    ratio[1] = link[1] * inverse[1]
    column[1] = link[M]
    @inbounds for j in 2:M-1
        inverse[j] = 1 / (H[j] + link[j] + link[j-1] * (1 - ratio[j-1]))
        ratio[j] = link[j] * inverse[j]
        column[j] = ratio[j-1] * column[j-1]
    end
    column[M-1] += link[M-1]
    backwards!(column, R)
    R.last[] = 1 / (H[M] + link[M] * (1 - column[1]) + link[M-1] * (1 - column[M-1]))
    return R
end

function backwards!(v, R::Ring)
    M = length(v)
    @inbounds v[M-1] *= R.inverse[M-1]
    @inbounds for j in M-2:-1:1
        v[j] = v[j] * R.inverse[j] + R.ratio[j] * v[j+1]
    end
    return v
end

function solve!(v, R::Ring)
    M = length(v)
    final = v[M]
    @inbounds for j in 2:M-1
        v[j] += R.ratio[j-1] * v[j-1]
    end
    backwards!(v, R)
    final = (final + R.link[M] * v[1] + R.link[M-1] * v[M-1]) * R.last[]
    @inbounds @simd for j in 1:M-1
        v[j] += final * R.column[j]
    end
    v[M] = final
    return v
end

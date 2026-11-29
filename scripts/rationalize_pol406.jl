# Rebuild the exact rational Bloch vectors of the 406-direction local model of
# Designolle, Iommazzo, Besancon, Knebel, Gelss and Pokutta (PRR 5, 043059, 2023).
#
# The function below is a verbatim copy of `pythagorean_approximation` from BellPolytopes.jl
# v0.1.0 (commit 15c68a11967a2a41c92e4eb9c4b9b20062b762b9, MIT License, Copyright (c) 2023
# ZIB AISST and contributors). It maps each float64 unit vector to an exact rational point of
# the unit sphere through rational half-angle tangents of its spherical coordinates.
#
# Usage (Julia 1.9.4, standard library only):
#   julia --startup-file=no scripts/rationalize_pol406.jl \
#       data/grothendieck/pol406.dat data/grothendieck/pol406_dib23_rational.txt
#
# The output reproduces the published squared inradius of the supplement digit for digit
# (checked by `qc_lab.grothendieck_kg3.compute_certificate`).

using Serialization, LinearAlgebra

function _unsafe_acos(x::T) where {T<:Number}
    if x > one(T)
        return 0.0
    elseif x < -one(T)
        return pi
    else
        return acos(x)
    end
end

function pythagorean_approximation(vecfloat::Matrix{T}; epsilon=1e-16) where {T<:Number}
    m = size(vecfloat, 1)
    vecfloat[abs.(vecfloat).<epsilon] .= zero(T) # remove the elements that are almost zero
    res = zeros(Rational{BigInt}, m, 3)
    for i in 1:m
        x, y, z = vecfloat[i, :]
        @assert x^2 + y^2 + z^2 ≈ one(T)
        if norm([x, y, z], 1) == one(T) # avoid a numerical imprecision causing [0, 0, 1] to be match to [1e-16, 1e-16, 1]
            a, b, c = Rational{BigInt}.([x, y, z])
        else
            φ = _unsafe_acos(z)
            θ = (φ == 0.0) ? 0.0 : _unsafe_acos(x / sin(φ))
            tφ2 = Rational{BigInt}(tan(φ / 2))
            tθ2 = Rational{BigInt}(tan(θ / 2))
            a = 2tφ2 / (1 + tφ2^2) * (1 - tθ2^2) / (1 + tθ2^2)
            b = (y < 0 ? -1 : 1) * 2tφ2 / (1 + tφ2^2) * 2tθ2 / (1 + tθ2^2)
            c = (1 - tφ2^2) / (1 + tφ2^2)
        end
        @assert a^2 + b^2 + c^2 == 1
        res[i, :] = [a, b, c]
    end
    return res
end

vec = deserialize(ARGS[1])
size(vec) == (406, 3) || error("expected a 406 x 3 matrix")
R = pythagorean_approximation(copy(vec))
open(ARGS[2], "w") do io
    for i in 1:size(R, 1)
        println(io, join([string(numerator(R[i, k]), "/", denominator(R[i, k])) for k in 1:3], " "))
    end
end

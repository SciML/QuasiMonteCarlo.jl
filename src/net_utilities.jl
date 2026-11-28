"""
    unif2bits(x<:AbstractArray, b::Integer; pad=32)

Return the b-ary decomposition of all element y of an array y = ∑ₖ yₖ/bᵏ a number yₖ∈[0,1[ -> [y₁, ⋯, yₘ]
"""
function unif2bits(x::AbstractArray, b::I; pad = 32) where {I <: Integer}
    bits = zeros(I, pad, size(x)...)
    unif2bits!(bits, x, b)
    return bits
end

function unif2bits!(bits::AbstractArray, x::AbstractArray, b::Integer)
    @assert all([size(bits, d + 1) == size(x, d) for d in ndims(x)]) "Bit array of size $(size(bits)) instead of (pad, $(size(x)))"
    for i in CartesianIndices(x)
        unif2bits!(@view(bits[:, i]), x[i], b)
    end
    return
end

"""
    unif2bits(y<:Real, b::Integer; pad=32)

Return the b-ary decomposition y = ∑ₖ yₖ/bᵏ a number y∈[0,1[ -> [y₁, ⋯, yₘ]
"""
function unif2bits(y::Real, b::I; pad = 32) where {I <: Integer}
    bits = zeros(I, pad)
    unif2bits!(bits, y, b)
    return bits
end

# Inspired by digits!(a::AbstractVector{T}, n::Integer; base) where T<:Integer in Base at intfuncs.jl:926
function unif2bits!(bits::AbstractVector{<:Integer}, y::Real, b::Integer; kwargs...)
    invbase = inv(b)
    for i in eachindex(bits)
        r, y = divrem(y, invbase^i)
        bits[i] = r
    end
    return
end

#? Apparently this is not ideal to explicitly state the Type.
#? See https://github.com/SciML/QuasiMonteCarlo.jl/issues/44#issuecomment-1328156825
#? Not sure how to do otherwise in this case though.
"""
    bits2unif(::Type{T}, bits::AbstractVector{<:Integer},
                   b::Integer)

Convert a vector of pad "bits" in base b into a number y∈[0,1[.

For `T <: Rational` this is the exact value ∑ₖ bitsₖ/bᵏ.
For `T <: AbstractFloat` it is the midpoint of the cell of width `b^-pad` that all the bits give.
`round_into_cell` rounds it to `T`, so it stays in its cell and lies strictly in ]0,1[.
Horner's rule in `promote_type(T, Float64)` has a relative error near `pad` steps of that type.
A cell only a few such steps wide, as for `b^pad` near `2^53` with `Float64`, can thus round into a neighbor.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.bits2unif(Float16, fill(1, 11), 2) # top cell [1 - 2^-11, 1)
Float16(0.9995)
```
"""
function bits2unif(
        ::Type{T}, bits::AbstractVector{<:Integer},
        b::Integer
    ) where {T <: Rational}
    # Turn sequence of bits into a point in [0,1)
    # First bits are highest order
    y = zero(T)
    for j in lastindex(bits):-1:1
        y = (y + bits[j]) // b
    end
    return y
end

function bits2unif(
        ::Type{T}, bits::AbstractVector{<:Integer},
        b::Integer
    ) where {T <: AbstractFloat}
    W = promote_type(T, Float64)
    # First bits are highest order; Horner's rule gives the lower edge of the cell.
    # Dividing the width once per digit underflows gradually, where `b^pad` can overflow.
    lower, width = zero(W), one(W)
    for j in lastindex(bits):-1:firstindex(bits)
        lower = (lower + bits[j]) / b
        width /= b
    end
    return round_into_cell(T, lower, width)
end

"""
    round_into_cell(::Type{T}, lower::W, width::W) where {T <: AbstractFloat, W <: AbstractFloat} -> T

Round the midpoint of the cell `[lower, lower + width)` to `T`, and keep it in the cell where `T` has a value there.
Clamp the result to `[nextfloat(0), prevfloat(1)]`, so it lies strictly inside the unit interval.

Rounding can move the midpoint out of its cell: the top Float16 cell `[1 - 2^-11, 1)` rounds to 1.
A tie at the upper edge does it at any precision.
The result then moves one step back into the cell, if `T` has a value there.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.round_into_cell(Float16, 1 - 2.0^-11, 2.0^-11)
Float16(0.9995)

julia> QuasiMonteCarlo.round_into_cell(Float32, 0.0, 2.0^-200) == nextfloat(0.0f0)
true
```
"""
function round_into_cell(::Type{T}, lower::W, width::W) where {T <: AbstractFloat, W <: AbstractFloat}
    middle = lower + width / 2
    rounded = T(middle)
    upper = lower + width
    if rounded >= upper && prevfloat(rounded) >= lower
        rounded = prevfloat(rounded)
    elseif rounded < lower && nextfloat(rounded) < upper
        rounded = nextfloat(rounded)
    end
    return clamp(rounded, nextfloat(zero(T)), prevfloat(one(T)))
end

function bits2unif(bits::AbstractVector{<:Integer}, b::Integer)
    return bits2unif(Float64, bits::AbstractVector{<:Integer}, b::Integer)
end

#? This seems faster than @evalpoly(b, $bit...)
#?  bi = rand(0:2,32);
#? @btime @evalpoly(3, $bi...)
#?   500.515 ns (1 allocation: 272 bytes)
#? @btime QuasiMonteCarlo.bits2int($bi, 3)
#?   13.113 ns (0 allocations: 0 bytes)
"""
    bits2int(bit::AbstractMatrix{<:Integer}, b::Integer)

Convert a vector of pad "bits" in base b into an integer.
"""
function bits2int(bit::AbstractVector, b::I) where {I <: Integer}
    m = length(bit)
    y = zero(I)
    for k in m:-1:1
        y = y * b + bit[k]
    end
    return y
end

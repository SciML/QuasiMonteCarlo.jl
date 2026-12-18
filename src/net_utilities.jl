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

"""Digits that `bits2unif` decodes into a float: a vector, or a tuple such as the one cell index of `round_into_cell`."""
const DigitSequence = Union{AbstractVector{<:Integer}, Tuple{Vararg{Integer}}}

"""Float types no wider than `Float64`, which `bits2unif` decodes in `Float64` arithmetic."""
const NativeFloat = Union{Float16, Float32, Float64}

#? Apparently this is not ideal to explicitly state the Type.
#? See https://github.com/SciML/QuasiMonteCarlo.jl/issues/44#issuecomment-1328156825
#? Not sure how to do otherwise in this case though.
"""
    bits2unif(::Type{T}, bits::AbstractVector{<:Integer},
                   b::Integer)

Convert a vector of pad "bits" in base b into a number y∈[0,1[.

For `T <: Rational` this is the exact value ∑ₖ bitsₖ/bᵏ.

For `T <: AbstractFloat` the target is the midpoint of the cell of all `pad` digits, `(2 index + 1) / (2 b^pad)`.
The result is the value of `T` nearest the target, among the values in the kept cell and strictly inside ]0, 1[.
A target halfway between two values gives the lower value.

  - The kept cell is the cell of the first `m` digits, with `m` the largest count where `b^m ≤ maxintfloat(T)`.
    Each such cell holds a value of `T`, so the result keeps its first `m` digits.
    Deeper cells near 1 can be narrower than the spacing of `T`, so the result can leave them.
  - A base above `maxintfloat(T)` gives `m = 0`. The result then keeps its first-digit cell when that cell holds a value of `T`.
    Near 1, some first-digit cells hold no value of `T`; their targets round to the nearest value in ]0, 1[.

`Float16`, `Float32` and `Float64` decide the rounding in `Float64` with an error bound.
When the bound cannot decide, and for other float types, `exact_bits2unif` decides in exact rational arithmetic.
A digit outside `0:(b - 1)` throws a `DomainError`.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.bits2unif(Float16, fill(1, 11), 2) # top cell [1 - 2^-11, 1)
Float16(0.9995)

julia> QuasiMonteCarlo.bits2unif(Float32, [0; fill(1, 31)], 2) < 1 // 2 # 0.0111…1 stays below 1/2
true

julia> QuasiMonteCarlo.bits2unif(Float16, [0, 1], 2048) == 3 * 2.0^-23 # the midpoint of [2^-22, 2^-21)
true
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

function bits2unif(::Type{T}, bits::DigitSequence, b::Integer) where {T <: NativeFloat}
    # A larger base has cell counts that Float64 cannot hold exactly.
    b <= maxintfloat(Float64) || return exact_bits2unif(T, bits, b)
    base = Float64(b)
    # The first `depth` digits as an exact cell index; Float64 holds every count up to maxintfloat.
    index, cells, depth = 0.0, 1.0, 0
    kept_index, kept_cells = 0.0, 1.0
    for digit in bits
        cells * base > maxintfloat(Float64) && break
        check_digit(digit, b)
        # Exact: the digit is below the base, and the new count is at most maxintfloat(Float64).
        index, cells, depth = muladd(index, base, Float64(digit)), cells * base, depth + 1
        if cells <= maxintfloat(T) || depth == 1
            kept_index, kept_cells = index, cells
        end
    end
    # The target is (index + position) / cells. Horner's rule adds the later digits to `position`,
    # from the last digit up, one exact chunk of digits per division.
    position, roundings = 0.5, 0
    chunk, scale = 0.0, 1.0
    for k in lastindex(bits):-1:(firstindex(bits) + depth)
        check_digit(bits[k], b)
        if scale * base > maxintfloat(Float64)
            position, roundings = (chunk + position) / scale, roundings + 1
            chunk, scale = 0.0, 1.0
        end
        chunk, scale = muladd(Float64(bits[k]), scale, chunk), scale * base
    end
    scale > 1 && ((position, roundings) = ((chunk + position) / scale, roundings + 1))
    target = TargetPosition(index, cells, position, roundings)
    # Start from the rounded estimate, then step to the value nearest the target.
    rounded = clamp(T((index + position) / cells), nextfloat(zero(T)), prevfloat(one(T)))
    while true
        lower = prevfloat(rounded)
        side = lower > 0 ? side_of_midpoint(target, lower, rounded) : 1
        side == 0 && return exact_bits2unif(T, bits, b)
        if side < 0
            rounded = lower
            continue
        end
        upper = nextfloat(rounded)
        side = upper < 1 ? side_of_midpoint(target, rounded, upper) : -1
        side == 0 && return exact_bits2unif(T, bits, b)
        side < 0 && break
        rounded = upper
    end
    return keep_in_cell(rounded, kept_index, kept_cells)
end

function bits2unif(::Type{T}, bits::DigitSequence, b::Integer) where {T <: AbstractFloat}
    return exact_bits2unif(T, bits, b)
end

"""
    check_digit(digit::Integer, b::Integer) -> Nothing

Throw a `DomainError` if `digit` is not a base-`b` digit.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.check_digit(2, 2)
ERROR: DomainError with 2:
a base-2 digit must lie in 0:1
[...]
```
"""
function check_digit(digit::Integer, b::Integer)
    0 <= digit < b || throw(DomainError(digit, "a base-$b digit must lie in 0:$(b - 1)"))
    return nothing
end

"""
    TargetPosition(index::Float64, cells::Float64, position::Float64, roundings::Int)

The target `(index + position) / cells` of `bits2unif`.
`index` and `cells` are exact. `position` in ]0, 1[ comes from `roundings` steps of Horner's rule.
Each step rounds twice. With no step, `position` is exactly 1/2.
"""
struct TargetPosition
    index::Float64
    cells::Float64
    position::Float64
    roundings::Int
end

"""
    side_of_midpoint(target::TargetPosition, lower::T, upper::T) where {T <: AbstractFloat} -> Int

Return 1 if the target lies above the midpoint of `lower` and `upper`, -1 if it lies below, and 0 if `Float64` cannot tell.

  - An exact target (no Horner step) and a `T` narrower than `Float64` give an exact answer.
    The midpoint and `index + 1/2` are then exact, so one `fma` gives the exact sign. A tie gives -1, which selects the lower value.
  - Otherwise the test compares `position` with `(lower + upper) / 2 * cells - index`.
    Each product `value * cells - index` is one `fma`, with one rounding.
    The margin bounds the rounding error of each term, with a factor of 2 to spare.
    `floatmin(Float64)` covers subnormal terms, whose error is absolute.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> target = QuasiMonteCarlo.TargetPosition(0.0, 4.0, 0.5, 0); # the target 1/8

julia> QuasiMonteCarlo.side_of_midpoint(target, Float16(0.0625), Float16(0.125))
1
```
"""
function side_of_midpoint(target::TargetPosition, lower::T, upper::T) where {T <: AbstractFloat}
    if target.roundings == 0 && precision(T) < precision(Float64) && target.cells <= maxintfloat(Float64) / 2
        midpoint = (Float64(lower) + Float64(upper)) / 2
        return fma(midpoint, target.cells, -(target.index + 0.5)) < 0 ? 1 : -1
    end
    lower_excess = fma(Float64(lower), target.cells, -target.index)
    upper_excess = fma(Float64(upper), target.cells, -target.index)
    gap = target.position - (lower_excess + upper_excess) / 2
    # Each Horner step adds at most 2 roundings to `position`; the midpoint adds 2 more.
    margin = 2eps(Float64) * ((target.roundings + 1) * target.position + abs(lower_excess) + abs(upper_excess)) + floatmin(Float64)
    return gap > margin ? 1 : gap < -margin ? -1 : 0
end

"""
    keep_in_cell(value::T, index::Float64, cells::Float64) where {T <: AbstractFloat} -> T

Move `value` into the cell `[index, index + 1) / cells` if the cell holds a value of `T` in ]0, 1[.

`value` must be the value of `T` in ]0, 1[ nearest a target inside the cell.
If `value` lies outside, its neighbor toward the cell is the only candidate: it lies between the target and `value`.
Each edge test is one `fma`, which rounds once and so keeps the exact sign. `cells` must not exceed `maxintfloat(Float64)`.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.keep_in_cell(one(Float16) / 2, 2047.0, 4096.0) # Float16 holds 2047/4096 = 0.49975…
Float16(0.4998)
```
"""
function keep_in_cell(value::T, index::Float64, cells::Float64) where {T <: AbstractFloat}
    if fma(Float64(value), cells, -(index + 1)) >= 0
        inside = prevfloat(value)
        return inside > 0 && fma(Float64(inside), cells, -index) >= 0 ? inside : value
    elseif fma(Float64(value), cells, -index) < 0
        inside = nextfloat(value)
        return inside < 1 && fma(Float64(inside), cells, -(index + 1)) < 0 ? inside : value
    end
    return value
end

"""
    exact_bits2unif(::Type{T}, bits, b::Integer) where {T <: AbstractFloat} -> T

Decode `bits` as `bits2unif` does, with every comparison in exact rational arithmetic.
It is slow, so `Float16`, `Float32` and `Float64` use it only when the `Float64` error bound cannot decide.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.exact_bits2unif(Float64, zeros(Int, 1024), 2) == 2.0^-1025
true
```
"""
function exact_bits2unif(::Type{T}, bits::DigitSequence, b::Integer) where {T <: AbstractFloat}
    base = big(b)
    index, cells = big(0), big(1)
    kept_index, kept_cells = big(0), big(1)
    for digit in bits
        check_digit(digit, b)
        index, cells = index * base + digit, cells * base
        if cells <= maxintfloat(T) || cells == base
            kept_index, kept_cells = index, cells
        end
    end
    exact(value) = Rational{BigInt}(value)
    target = (2index + 1) // (2cells)
    # A first estimate; the exact comparisons below correct it.
    rounded = clamp(T(BigFloat(numerator(target)) / BigFloat(denominator(target))), nextfloat(zero(T)), prevfloat(one(T)))
    # Step to the value nearest the target; a tie goes to the lower value.
    while prevfloat(rounded) > 0 && 2target <= exact(prevfloat(rounded)) + exact(rounded)
        rounded = prevfloat(rounded)
    end
    while nextfloat(rounded) < 1 && 2target > exact(rounded) + exact(nextfloat(rounded))
        rounded = nextfloat(rounded)
    end
    lower_edge, upper_edge = kept_index // kept_cells, (kept_index + 1) // kept_cells
    if exact(rounded) >= upper_edge
        inside = prevfloat(rounded)
        inside > 0 && exact(inside) >= lower_edge && return inside
    elseif exact(rounded) < lower_edge
        inside = nextfloat(rounded)
        inside < 1 && exact(inside) < upper_edge && return inside
    end
    return rounded
end

"""
    round_into_cell(::Type{T}, index::Integer, cells::Integer) where {T <: AbstractFloat} -> T

Return the value of `T` nearest the center `(2 index + 1) / (2 cells)` of the cell `[index, index + 1) / cells`.
The result lies inside that cell when the cell holds a value of `T`, and always strictly inside ]0, 1[.
This is `bits2unif` with the single digit `index` in base `cells`.
A cell count up to `maxintfloat(T)` puts every cell's value inside its cell.

Rounding can move the center out of its cell: the center of the top Float16 cell `[1 - 2^-11, 1)` rounds to 1.
The result then steps back into the cell.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.round_into_cell(Float16, 2047, 2048)
Float16(0.9995)

julia> QuasiMonteCarlo.round_into_cell(Float16, 0, 2048)
Float16(0.0002441)
```
"""
function round_into_cell(::Type{T}, index::Integer, cells::Integer) where {T <: AbstractFloat}
    0 <= index < cells || throw(DomainError((index, cells), "the cell index must lie in 0:(cells - 1)"))
    return bits2unif(T, (index,), cells)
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

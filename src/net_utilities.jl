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
For `T <: AbstractFloat` it reads the first `m` digits, with `m` the largest count where `b^m ≤ maxintfloat(T)`.
Each cell of width `b^-m` then holds a value of `T`. Near 1, `T` cannot separate the cells of later digits, so they are ignored.
The result is the value of `T` nearest the midpoint of the `m`-digit cell and inside it (see `round_into_cell`).
A base above `maxintfloat(T)` throws a `DomainError`, because some of its one-digit cells hold no value of `T`.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.bits2unif(Float16, fill(1, 11), 2) # top cell [1 - 2^-11, 1)
Float16(0.9995)

julia> QuasiMonteCarlo.bits2unif(Float32, [0; fill(1, 31)], 2) < 1 // 2 # 0.0111…1 stays below 1/2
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

function bits2unif(
        ::Type{T}, bits::AbstractVector{<:Integer},
        b::Integer
    ) where {T <: AbstractFloat}
    I = cell_integer(T)
    most_cells = I(maxintfloat(T))
    b <= most_cells || throw(DomainError(b, "some base-$b digit cells hold no $T value; use a base up to $most_cells"))
    base = I(b)
    limit = most_cells ÷ base
    # First bits are highest order; the cell index is exact in `I`.
    index, cells = zero(I), one(I)
    for digit in bits
        cells > limit && break
        index, cells = index * base + I(digit), cells * base
    end
    return round_into_cell(T, index, cells)
end

"""
    cell_integer(::Type{T}) where {T <: AbstractFloat} -> Type{<:Integer}

Return an integer type that holds every cell count up to `maxintfloat(T)` exactly.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.cell_integer(Float32)
UInt64
```
"""
cell_integer(::Type{<:Union{Float16, Float32, Float64}}) = UInt64
cell_integer(::Type{<:AbstractFloat}) = BigInt

"""
    round_into_cell(::Type{T}, index::Integer, cells::Integer) where {T <: AbstractFloat} -> T

Return the value of `T` nearest the midpoint of the cell `[index, index + 1) / cells`, and inside that cell.
The cell must lie in `[0, 1)` and hold a value of `T`, so `cells ≤ maxintfloat(T)`. The result lies strictly in ]0,1[.

Rounding can move the midpoint out of its cell: the top Float16 cell `[1 - 2^-11, 1)` rounds to 1.
The result then steps back into the cell. Each edge test uses one `fma`, which rounds once and so keeps the exact sign.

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
    0 <= index < cells <= maxintfloat(T) || throw(DomainError((index, cells), "the cell must lie in [0, 1) and hold a $T value"))
    W = promote_type(T, Float64)
    # Exact, as `cells ≤ maxintfloat(T) ≤ maxintfloat(W)`.
    # `W(index) + 1` is exact, where `index + 1` can wrap in the type of `index`.
    lower, upper, scale = W(index), W(index) + one(W), W(cells)
    rounded = T((lower + one(W) / 2) / scale)
    while fma(W(rounded), scale, -upper) >= 0
        rounded = prevfloat(rounded)
    end
    while fma(W(rounded), scale, -lower) < 0
        rounded = nextfloat(rounded)
    end
    return rounded
end

"""
    cell_center(::Type{T}, index::Integer, cells::Integer) -> T

Return the center `(index + 1/2) / cells` of cell `index` of the `cells` equal cells of `[0, 1)`, as a `T`.

  - A float `T` with a value in every cell (`cells ≤ maxintfloat(T)`) gives the value nearest the center inside the cell.
    Distinct cells thus give distinct values.
  - A float `T` too coarse for the cells gives the rounded center, clamped into `(0, 1)`. Neighboring cells can share it.
  - An integer `T` cannot hold a point inside `(0, 1)`, so it throws an `ArgumentError`.
  - Other types, and abstract float types, convert the exact rational center.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.cell_center(Float64, 3, 4)
0.875

julia> QuasiMonteCarlo.cell_center(Float16, 2047, 2048) # the center rounds to 1, so it steps back into the cell
Float16(0.9995)

julia> QuasiMonteCarlo.cell_center(Rational{Int32}, 1, 4)
3//8
```
"""
function cell_center(::Type{T}, index::Integer, cells::Integer) where {T <: Real}
    0 <= index < cells || throw(DomainError((index, cells), "the cell index must lie in 0:(cells - 1)"))
    return _cell_center(T, index, cells)
end

function _cell_center(::Type{T}, index::Integer, cells::Integer) where {T <: AbstractFloat}
    isconcretetype(T) || return T(exact_cell_center(index, cells))
    # With p = precision(T), the quotient errs by at most 2^-(p + 1), inside a half-width of at least 2^-p.
    cells <= maxintfloat(T) / 2 && return (T(index) + one(T) / 2) / T(cells)
    cells <= maxintfloat(T) && return round_into_cell(T, index, cells)
    # Julia 1.10 converts a Rational to Float16 through `Inf / Inf`, so divide in a wider float.
    W = promote_type(T, Float64)
    return clamp(T((W(index) + one(W) / 2) / W(cells)), nextfloat(zero(T)), prevfloat(one(T)))
end
_cell_center(::Type{T}, ::Integer, ::Integer) where {T <: Integer} = throw(ArgumentError("points inside (0, 1) do not fit the integer type $T"))
_cell_center(::Type{T}, index::Integer, cells::Integer) where {T <: Real} = T(exact_cell_center(index, cells))

"""
    exact_cell_center(index::Integer, cells::Integer) -> Rational

Return the exact center `(2 index + 1) / (2 cells)`, in widened integers so that `2 cells` cannot overflow.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.exact_cell_center(Int32(0), Int32(2)^30)
1//2147483648
```
"""
exact_cell_center(index::Integer, cells::Integer) = (2widen(index) + 1) // (2widen(cells))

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

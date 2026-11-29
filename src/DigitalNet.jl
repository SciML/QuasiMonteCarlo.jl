"""
    DigitalNetSample(generating_matrices::AbstractMatrix{<:Unsigned}; R::RandomizationMethod = NoRand(), shift = nothing, pad = nothing) <: DeterministicSamplingAlgorithm
    DigitalNetSample(file; R::RandomizationMethod = NoRand())

A base-2 digital net or sequence defined by its generating matrices, such as a net
constructed by [LatNet Builder](https://github.com/umontreal-simul/latnetbuilder).

Row `j` of `generating_matrices` holds the generating matrix `C_j` of dimension `j`:
entry `[j, k]` is column `k` of `C_j` as a left-aligned integer, whose most significant
bit is the first row of the column. Point `i` (counting from `0`) XORs, in each
dimension, the columns selected by the binary digits of `i`, least significant digit
first. The points come in natural order, so the first `2^m` points form a net whenever
the leading `m` columns do.

`sample(n, d, DigitalNetSample(generating_matrices))` requires
`d ≤ size(generating_matrices, 1)` and `n ≤ 2^size(generating_matrices, 2)`. A float
coordinate is the `T` value nearest the midpoint of the cell of its leading digits, inside
that cell, as `bits2unif` gives it. It thus lies strictly inside `(0, 1)`. The cell keeps
the `pad` digits of a scramble, or else `precision(T)` digits (53 for `Float64`). Where
`T` holds no value at the midpoint, as for a fine cell above `1/2`, the value is a cell edge.
An unsigned `T` returns the digits themselves: each coordinate is a left-aligned word
holding its leading `8 * sizeof(T)` binary digits. `R` may be `NoRand`,
[`OwenScramble`](@ref), [`MatousekScramble`](@ref) or [`DigitalShift`](@ref), each with
`base = 2` and `pad` no larger than the bits of a generating-matrix word. The scrambles
keep `pad` digits and give the cells that `randomize` gives. `MatousekScramble` and
`DigitalShift` are applied to the generating matrices (`L C`, then a digit shift XORed
into every point, `scramble_generators`), from `O(pad²)` work per column rather than per
point. `OwenScramble` is applied to the digits of the points, for any `n` and `pad`. Floats from other
randomizations are `randomize` of the unscrambled floats, and digit words reject them.
A [`DesignMatrix`](@ref) of a scramble gives the matrices of successive `sample` calls.

A `shift` (one left-aligned word per dimension, `R = NoRand()`) is XORed into every point
of the net instead. Give it with the `pad` of its scramble, which sets the float cells.
With the matrices and shifts `scramble_generators` returns, it generates the points of a
scramble from the few kilobytes it is held in, one XOR per coordinate, equal to sampling
with that scramble.

The second form reads the generating matrices from `file`, a path or an `IO`, in the
`dnet` format of [LDData](https://github.com/QMCSoftware/LDData) or in LatNet
Builder's `-O net` output format, which is the same without the base line.

# Fields

- `generating_matrices::AbstractMatrix{<:Unsigned}`: Left-aligned generating-matrix
  columns, one row per dimension and one column per bit of the point index.
- `R::RandomizationMethod = NoRand()`: Randomization applied to the digital net.
  Scrambles must use `base = 2`.
- `shift::Union{Nothing, AbstractVector{<:Unsigned}} = nothing`: Left-aligned digit shift
  XORed into each dimension's points; at least one entry per sampled dimension.
- `pad::Union{Nothing, Int} = nothing`: Number of scrambled digits of a held `shift`.
  Required with `shift`, and only with `shift`.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> generating_matrices = UInt32[0x80000000 0x40000000; 0x80000000 0xc0000000];

julia> points = sample(4, 2, DigitalNetSample(generating_matrices));

julia> round.(points; digits = 6)
2×4 Matrix{Float64}:
 0.0  0.5  0.25  0.75
 0.0  0.5  0.75  0.25

julia> minimum(points) == 2.0^-54
true

julia> sample(4, 2, DigitalNetSample(generating_matrices), UInt32)
2×4 Matrix{UInt32}:
 0x00000000  0x80000000  0x40000000  0xc0000000
 0x00000000  0x80000000  0xc0000000  0x40000000
```

References:
Dick, J., & Pillichshammer, F. (2010). *Digital Nets and Sequences: Discrepancy Theory and Quasi-Monte Carlo Integration.* Cambridge University Press.
L'Ecuyer, P., Marion, P., Godin, M., & Puchhammer, F. (2022). A tool for custom construction of QMC and RQMC point sets. In *Monte Carlo and Quasi-Monte Carlo Methods: MCQMC 2020* (pp. 51-70). Springer.
"""
@concrete struct DigitalNetSample <: DeterministicSamplingAlgorithm
    generating_matrices::AbstractMatrix{<:Unsigned}
    R::RandomizationMethod
    shift::Union{Nothing, AbstractVector{<:Unsigned}}
    pad::Union{Nothing, Int}
end

function DigitalNetSample(
        generating_matrices::AbstractMatrix{<:Unsigned};
        R::RandomizationMethod = NoRand(),
        shift::Union{Nothing, AbstractVector{<:Unsigned}} = nothing,
        pad::Union{Nothing, Integer} = nothing
    )
    if !isnothing(shift) && !(R isa NoRand)
        throw(ArgumentError("a digit shift replaces the randomization: use R = NoRand() with shift, not $(typeof(R))"))
    end
    if isnothing(shift) != isnothing(pad)
        throw(ArgumentError("give a held shift together with the pad of its scramble, and pad only with a shift"))
    end
    width = 8 * sizeof(eltype(generating_matrices))
    if !isnothing(pad) && !(1 <= pad <= width)
        throw(ArgumentError("pad = $pad digits do not fit in a $width-bit word"))
    end
    return DigitalNetSample(generating_matrices, R, shift, isnothing(pad) ? nothing : Int(pad))
end

function DigitalNetSample(file::Union{AbstractString, IO}; R::RandomizationMethod = NoRand())
    lines = collect(eachline(file))
    values = filter(!isempty, [strip(first(split(line, '#'))) for line in lines])
    # LDData `dnet` files state the base before s, k and r; LatNet's `-O net` omits it.
    nonblank = Iterators.filter(line -> !isempty(strip(line)), lines)
    header = 3 + (!isempty(nonblank) && startswith(strip(first(nonblank)), r"#\s*dnet"))
    if header == 4 && parse(Int, first(values)) != 2
        throw(ArgumentError("only base-2 digital nets are supported, but the file has base $(first(values))"))
    end
    s, k, r = parse.(Int, values[(header - 2):header])
    rows = values[(header + 1):end]
    if !(1 <= r <= 64)
        throw(ArgumentError("columns with $r binary digits do not fit in 1 to 64 bits"))
    end
    if length(rows) != s
        throw(ArgumentError("the header gives $s dimensions, but the file has $(length(rows)) generating matrices"))
    end
    columns = stack(row -> parse.(UInt64, split(row)), rows; dims = 1)
    if size(columns, 2) != k
        throw(ArgumentError("the header gives $k columns, but the generating matrices have $(size(columns, 2))"))
    end
    if any(column -> column >> r != 0, columns)
        throw(ArgumentError("a column of the generating matrices has more than r = $r binary digits"))
    end
    return DigitalNetSample(columns .<< (64 - r), R, nothing, nothing)
end

"""The scrambles that `DigitalNetSample` applies to the digit words of its points."""
const DigitScramble = Union{OwenScramble, DigitalMatrixScramble}

function sample(n::Integer, d::Integer, S::DigitalNetSample, T::Type = Float64)
    if !isnothing(S.shift)
        return _digits2unif.(T, _shifted_net_digits(n, d, S), S.pad)
    end
    return _sample_net(n, d, S.generating_matrices, S.R, T)
end

function _sample_net(n::Integer, d::Integer, C::AbstractMatrix{<:Unsigned}, R::RandomizationMethod, ::Type{T}) where {T}
    _check_net_scramble(R, eltype(C))
    return randomize(_digits2unif.(T, _digital_net_digits(n, d, C)), R)
end

"""
    _check_net_scramble(R::RandomizationMethod, U)

Throw an `ArgumentError` unless `R` applies to a base-2 digital net of `U` words: a
scramble must be in base 2, and a `DigitScramble` must fit its `pad` digits in a `U`.
"""
_check_net_scramble(::RandomizationMethod, ::Type{<:Unsigned}) = nothing
_check_net_scramble(R::ScrambleMethod, ::Type{<:Unsigned}) = check_base_two(R)
_check_net_scramble(R::DigitScramble, ::Type{U}) where {U <: Unsigned} = check_word_scramble(R, U)

function _sample_net(n::Integer, d::Integer, C::AbstractMatrix{<:Unsigned}, R::DigitScramble, ::Type{T}) where {T}
    return _digits2unif.(T, _scrambled_net_digits(n, d, C, R), Int(R.pad))
end

function sample(n::Integer, d::Integer, S::DigitalNetSample, ::Type{T}) where {T <: Unsigned}
    if !isnothing(S.shift)
        return _leading_digits.(T, _shifted_net_digits(n, d, S))
    end
    if S.R isa NoRand
        return _leading_digits.(T, _digital_net_digits(n, d, S.generating_matrices))
    end
    if !(S.R isa DigitScramble)
        throw(ArgumentError("digit words support NoRand, OwenScramble, MatousekScramble and DigitalShift, not $(typeof(S.R))"))
    end
    return _leading_digits.(T, _scrambled_net_digits(n, d, S.generating_matrices, S.R))
end

"""
    _shifted_net_digits(n, d, S::DigitalNetSample)

The first `n` points of the leading `d` dimensions of `S`'s net with the held digit shift
`S.shift` XORed into every point, as `_digital_net_digits`.
"""
function _shifted_net_digits(n::Integer, d::Integer, S::DigitalNetSample)
    if length(S.shift) < d
        throw(ArgumentError("requested $d dimensions, but the digit shift has $(length(S.shift)) entries"))
    end
    U = eltype(S.generating_matrices)
    return _digital_net_digits(n, d, S.generating_matrices, _leading_digits.(U, S.shift[1:d]))
end

"""
    _digital_net_digits(n, d, C, shifts = zeros(eltype(C), d))

The first `n` points of the digital net with generating matrices `C` in its leading `d`
dimensions, each XORed with `shifts`, as left-aligned words of `eltype(C)`: a `d × n` matrix.
"""
function _digital_net_digits(n::Integer, d::Integer, C::AbstractMatrix{U}) where {U <: Unsigned}
    # Check `d` before `zeros(U, d)` allocates.
    _check_net_size(n, d, C)
    return _digital_net_digits(n, d, C, zeros(U, d))
end

function _digital_net_digits(
        n::Integer, d::Integer, C::AbstractMatrix{U}, shifts::AbstractVector{U}
    ) where {U <: Unsigned}
    _check_net_size(n, d, C)
    digits = zeros(U, d, n)
    # An unsigned `n - 1` wraps around for `n = 0`.
    iszero(n) && return digits
    @views for i in 0:(n - 1)
        # `i & (i - 1)` clears the lowest set bit of `i`, so that point precedes point `i`.
        if iszero(i)
            digits[:, 1] .= shifts
        else
            digits[:, i + 1] .= digits[:, (i & (i - 1)) + 1] .⊻ C[1:d, trailing_zeros(i) + 1]
        end
    end
    return digits
end

function _check_net_size(n::Integer, d::Integer, C::AbstractMatrix{<:Unsigned})
    if n < 0
        throw(ArgumentError("number of samples must be non-negative"))
    end
    if !(0 <= d <= size(C, 1))
        throw(ArgumentError("requested $d dimensions, but the digital net has $(size(C, 1)) generating matrices"))
    end
    if n > exp2(size(C, 2))
        throw(
            ArgumentError(
                "requested $n points, but generating matrices with $(size(C, 2)) columns " *
                    "define at most 2^$(size(C, 2)) points"
            )
        )
    end
    return
end

"""
    _scrambled_net_digits(n, d, C, R::Union{MatousekScramble, DigitalShift})

The first `n` points of the digital net with generating matrices `C` in its leading `d`
dimensions, scrambled by `R`: the net of the scrambled generating matrices
(`scramble_generators`) shifted by `R`'s digit shift, as `_digital_net_digits`.
"""
function _scrambled_net_digits(
        n::Integer, d::Integer, C::AbstractMatrix{<:Unsigned}, R::DigitalMatrixScramble
    )
    _check_net_size(n, d, C)
    scrambled, shifts = scramble_generators(C, d, R)
    return _digital_net_digits(n, d, scrambled, shifts)
end

"""
    _scrambled_net_digits(n, d, C::AbstractMatrix{U}, R::OwenScramble)

The first `n` points of the digital net with generating matrices `C` in its leading `d`
dimensions, with the leading `R.pad` binary digits of each word scrambled by `R`, and the
digits after them cleared. The digits get the hashed nested permutations of `randomize`,
from the same seed.
"""
function _scrambled_net_digits(
        n::Integer, d::Integer, C::AbstractMatrix{U}, R::OwenScramble
    ) where {U <: Unsigned}
    check_word_scramble(R, U)
    words = _digital_net_digits(n, d, C)
    iszero(n) && return words
    width = 8 * sizeof(U)
    # `bits[:, i, s]` holds the digits of point `i` in dimension `s`, as `randomize!` lays them out.
    bits = [typeof(R.base)((word >> (width - k)) & one(U)) for k in 1:R.pad, word in permutedims(words)]
    random_bits = similar(bits)
    randomize_bits!(random_bits, bits, R)
    return U[digits_to_word(U, @view random_bits[:, i, s]) for s in axes(bits, 3), i in axes(bits, 2)]
end

"""
    _leading_digits(T, x::Unsigned)

The left-aligned word `x` as a left-aligned `T`: its leading `8 * sizeof(T)` digits, padded
with zeros when `T` is the wider type.
"""
function _leading_digits(::Type{T}, x::U) where {T <: Unsigned, U <: Unsigned}
    if sizeof(T) <= sizeof(U)
        return (x >> (8 * (sizeof(U) - sizeof(T)))) % T
    end
    return T(x) << (8 * (sizeof(T) - sizeof(U)))
end

"""
    _digits2unif(T, x::Unsigned, digits = precision(T))

The `T` value nearest the midpoint of the cell of the leading `digits` binary digits of the
left-aligned word `x` and the zeros after it, as `bits2unif` rounds it. A float `T` keeps at most `precision(T)`
digits, so the value lies inside its cell and strictly inside `(0, 1)`; other types use `Float64`.

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo._digits2unif(Float64, 0xc0000000, 2)
0.875
```
"""
function _digits2unif(::Type{T}, x::Unsigned, digits::Integer = precision(T)) where {T <: AbstractFloat}
    I = cell_integer(T)
    width = 8 * sizeof(x)
    kept = min(digits, precision(T))
    # Digits past the end of the word are zeros.
    index = kept <= width ? I(x >> (width - kept)) : I(x) << (kept - width)
    return round_into_cell(T, index, I(2)^kept)
end
_digits2unif(::Type{T}, x::Unsigned, digits::Integer = precision(Float64)) where {T} = T(_digits2unif(Float64, x, digits))

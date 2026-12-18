"""
    DigitalNetSample(generating_matrices::AbstractMatrix{<:Unsigned}; R::RandomizationMethod = NoRand()) <: DeterministicSamplingAlgorithm

A base-2 digital net or sequence defined by its generating matrices, such as a net
constructed by [LatNet Builder](https://github.com/umontreal-simul/latnetbuilder).
Read the matrices from a file with [`read_digital_net`](@ref).

Row `j` of `generating_matrices` holds the generating matrix `C_j` of dimension `j`:
entry `[j, k]` is column `k` of `C_j` as a left-aligned integer, whose most significant
bit is the first row of the column. Point `i` (counting from `0`) XORs, in each
dimension, the columns selected by the binary digits of `i`, least significant digit
first. The points come in natural order, so the first `2^m` points form a net whenever
the leading `m` columns do.

`sample(n, d, DigitalNetSample(generating_matrices))` requires
`d ≤ size(generating_matrices, 1)` and `n ≤ 2^size(generating_matrices, 2)`.
`generating_matrices` must have one-based axes and a concrete unsigned element type, such
as `UInt64`. The width of that type sets the digit positions. Other matrices throw an
`ArgumentError`.

These digit-level randomizations `R` act on the digit words of the points:

  - `NoRand()` keeps every digit.
  - [`MatousekScramble`](@ref) and [`DigitalShift`](@ref) scramble the generating matrices
    once (`scramble_generators`), at `O(pad²)` work per column rather than per point.
  - [`OwenScramble`](@ref) scrambles the digits of each point, for any `n`.
  - [`FixedDigitShift`](@ref) XORs given words into every point.

Each scramble needs `base = 2` and keeps its `pad` leading digits, at most the bits of a
generating-matrix word. A scramble gives the cells that `randomize` gives for the same draws.
Any other `R`, such as [`Shift`](@ref), is `randomize` of the unscrambled floats.

With a digit-level randomization, a float `T` gives the `T` value nearest the midpoint of
the cell of the kept digits, inside that cell, as `bits2unif` rounds it. `T` keeps at most
`precision(T)` digits (53 for `Float64`). Where `T` holds no value at the midpoint, as for a
fine cell above `1/2`, the value is a cell edge. Digit-level randomizations return floating
coordinates strictly inside `(0, 1)`. Other randomizations follow the output contract of
`randomize`. An unsigned `T` gives the left-aligned digit words themselves, cut or padded
to `8 * sizeof(T)` bits. It needs a digit-level randomization.
A [`DesignMatrix`](@ref) of a scramble gives the matrices of successive `sample` calls.

# Fields

- `generating_matrices::AbstractMatrix{<:Unsigned}`: Left-aligned generating-matrix
  columns, one row per dimension and one column per bit of the point index, with one-based
  axes and a concrete element type.
- `R::RandomizationMethod = NoRand()`: Randomization applied to the digital net.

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
struct DigitalNetSample{M <: AbstractMatrix{<:Unsigned}, RM <: RandomizationMethod} <: DeterministicSamplingAlgorithm
    generating_matrices::M
    R::RM
    function DigitalNetSample(generating_matrices::M, R::RM) where {M <: AbstractMatrix{<:Unsigned}, RM <: RandomizationMethod}
        check_digit_words(generating_matrices, "generating matrices")
        check_net_randomization(R, eltype(M))
        return new{M, RM}(generating_matrices, R)
    end
end

function DigitalNetSample(generating_matrices::AbstractMatrix{<:Unsigned}; R::RandomizationMethod = NoRand())
    return DigitalNetSample(generating_matrices, R)
end

"""
    FixedDigitShift(words::AbstractVector{<:Unsigned}, pad::Integer) <: RandomizationMethod

A fixed digit shift of a [`DigitalNetSample`](@ref): `words[s]` is a left-aligned word XORed
into every point of dimension `s`, and each point keeps its `pad` leading digits. It draws
nothing, so every `sample` gives the same points. [`scramble_generators`](@ref) returns a
net with one, which samples the points of a scramble from the few kilobytes it is held in.
`words` must have one-based axes and a concrete unsigned element type, such as `UInt64`.
Other vectors throw an `ArgumentError`.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> net = DigitalNetSample(UInt8[0x80 0x40]; R = FixedDigitShift(UInt8[0x40], 2));

julia> sample(4, 1, net, UInt8)
1×4 Matrix{UInt8}:
 0x40  0xc0  0x00  0x80
```
"""
struct FixedDigitShift{V <: AbstractVector{<:Unsigned}} <: RandomizationMethod
    words::V
    pad::Int
    function FixedDigitShift(words::V, pad::Integer) where {V <: AbstractVector{<:Unsigned}}
        check_digit_words(words, "digit shift words")
        check_pad(pad, eltype(V))
        return new{V}(words, Int(pad))
    end
end

"""
    read_digital_net(file) -> Matrix{UInt64}

Read the generating matrices of a base-2 digital net from `file`, a path or an `IO`, as
left-aligned 64-bit words for [`DigitalNetSample`](@ref). The file is in the `dnet` format of
[LDData](https://github.com/QMCSoftware/LDData), or in LatNet Builder's `-O net` output
format, which is the same without the base line.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> read_digital_net(IOBuffer("# dnet\\n2\\n1\\n1\\n2\\n3\\n"))
1×1 Matrix{UInt64}:
 0xc000000000000000
```
"""
function read_digital_net(file::Union{AbstractString, IO})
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
    return columns .<< (64 - r)
end

"""The scrambles that act on the generating matrices of a base-2 digital net."""
const DigitalMatrixScramble = Union{MatousekScramble, DigitalShift}

"""The scrambles that `DigitalNetSample` applies to digit words."""
const DigitScramble = Union{OwenScramble, DigitalMatrixScramble}

"""The randomizations that `DigitalNetSample` applies to digit words, and so to unsigned output."""
const WordRandomization = Union{NoRand, FixedDigitShift, DigitScramble}

function sample(n::Integer, d::Integer, S::DigitalNetSample, ::Type{T} = Float64) where {T}
    return net_sample(T, n, d, S.generating_matrices, S.R)
end

"""
    net_sample(T, n, d, C, R::RandomizationMethod)

The first `n` points of the leading `d` dimensions of the net with generating matrices `C`,
randomized by `R`, as `T` values. A `WordRandomization` acts on the digit words; any other
`R` randomizes the unscrambled floats, and an unsigned `T` rejects it.
"""
function net_sample(::Type{T}, n::Integer, d::Integer, C::AbstractMatrix{<:Unsigned}, R::WordRandomization) where {T}
    return decode_word.(T, net_words(n, d, C, R), kept_digits(R))
end

function net_sample(::Type{T}, n::Integer, d::Integer, C::AbstractMatrix{<:Unsigned}, R::RandomizationMethod) where {T}
    check_float_randomization(T, R)
    return randomize(net_sample(T, n, d, C, NoRand()), R)
end

"""
    check_float_randomization(T, R::RandomizationMethod)

Throw an `ArgumentError` if `T` is unsigned. `R` is not a `WordRandomization`, so it acts on
floats, and the fractional part of a digit word is zero.
"""
function check_float_randomization(::Type{T}, R::RandomizationMethod) where {T}
    if T <: Unsigned
        throw(ArgumentError("digit words support NoRand, FixedDigitShift, OwenScramble, MatousekScramble and DigitalShift, not $(typeof(R))"))
    end
    return
end

"""
    kept_digits(R::RandomizationMethod) -> Int

The number of leading digits that `R` keeps in each digit word: the `pad` of a scramble
or a fixed shift, and every digit (`typemax(Int)`) otherwise.
"""
kept_digits(::RandomizationMethod) = typemax(Int)
kept_digits(R::Union{FixedDigitShift, DigitScramble}) = Int(R.pad)

"""
    net_words(n, d, C::AbstractMatrix{U}, R::WordRandomization) -> Matrix{U}

The first `n` points of the leading `d` dimensions of the net with generating matrices `C`,
randomized by `R`, as a `d × n` matrix of left-aligned digit words of type `U`.
A scramble or fixed shift clears the digits after its `pad`.
"""
function net_words(n::Integer, d::Integer, C::AbstractMatrix{U}, ::NoRand) where {U <: Unsigned}
    check_net_size(n, d, C)
    return xor_net(n, d, C, zeros(U, d))
end

function net_words(n::Integer, d::Integer, C::AbstractMatrix{U}, R::FixedDigitShift) where {U <: Unsigned}
    check_net_size(n, d, C)
    if length(R.words) < d
        throw(ArgumentError("requested $d dimensions, but the digit shift has $(length(R.words)) entries"))
    end
    mask = typemax(U) << (8 * sizeof(U) - R.pad)
    return xor_net(n, d, C, leading_digits.(U, R.words[1:d])) .& mask
end

function net_words(n::Integer, d::Integer, C::AbstractMatrix{U}, R::DigitalMatrixScramble) where {U <: Unsigned}
    check_net_size(n, d, C)
    return xor_net(n, d, scrambled_columns(C, d, R)...)
end

function net_words(n::Integer, d::Integer, C::AbstractMatrix{U}, R::OwenScramble) where {U <: Unsigned}
    return owen_words(net_words(n, d, C, NoRand()), R)
end

"""
    xor_net(n, d, C::AbstractMatrix{U}, shifts::AbstractVector{U}) -> Matrix{U}

The first `n` points of the leading `d` dimensions of the net with generating matrices `C`,
each XORed with `shifts`. Point `i` XORs the columns that the binary digits of `i` select.
"""
function xor_net(n::Integer, d::Integer, C::AbstractMatrix{U}, shifts::AbstractVector{U}) where {U <: Unsigned}
    points = zeros(U, d, n)
    # An unsigned `n - 1` wraps around for `n = 0`.
    iszero(n) && return points
    @views for i in 0:(n - 1)
        # `i & (i - 1)` clears the lowest set bit of `i`, so that point precedes point `i`.
        if iszero(i)
            points[:, 1] .= shifts
        else
            points[:, i + 1] .= points[:, (i & (i - 1)) + 1] .⊻ C[1:d, trailing_zeros(i) + 1]
        end
    end
    return points
end

"""
    owen_words(words::AbstractMatrix{U}, R::OwenScramble) -> Matrix{U}

The words with their leading `R.pad` digits scrambled by `R`, and the digits after them
cleared. Row `s` holds dimension `s`. The scramble is the one `randomize` gives from the same seed.
"""
function owen_words(words::AbstractMatrix{U}, R::OwenScramble) where {U <: Unsigned}
    seed = rand(R.rng, UInt64)
    base = DigitBase(R.base)
    width = 8 * sizeof(U)
    scrambled = similar(words)
    for dimension in axes(words, 1)
        root = root_node(seed, dimension)
        for point in axes(words, 2)
            node, word, result = root, words[dimension, point], zero(U)
            for k in 1:Int(R.pad)
                digit = UInt64((word >> (width - k)) & one(U))
                result |= U(permute_digit(node, digit, base)) << (width - k)
                node = child_node(node, digit)
            end
            scrambled[dimension, point] = result
        end
    end
    return scrambled
end

"""
    scramble_generators(generating_matrices::AbstractMatrix{<:Unsigned}, d::Integer, R) -> DigitalNetSample

The net of the first `d` dimensions of a base-2 digital net, scrambled by the
`MatousekScramble` or `DigitalShift` `R`, as a [`DigitalNetSample`](@ref) with a
[`FixedDigitShift`](@ref). It samples the points that `R` gives for the same draws, and
holds only the scrambled generating matrices and shifts. See `scrambled_columns`.
`generating_matrices` must have one-based axes and a concrete unsigned element type, as for
`DigitalNetSample`. Other matrices throw an `ArgumentError` before any draw from `R.rng`.

# Examples

```jldoctest
julia> using QuasiMonteCarlo, Random

julia> C = UInt32[0x80000000 0x40000000; 0x80000000 0xc0000000];

julia> scramble() = MatousekScramble(base = 2, pad = 8, rng = Xoshiro(1));

julia> held = QuasiMonteCarlo.scramble_generators(C, 2, scramble());

julia> sample(4, 2, held) == sample(4, 2, DigitalNetSample(C; R = scramble()))
true
```
"""
function scramble_generators(
        generating_matrices::AbstractMatrix{<:Unsigned}, d::Integer, R::DigitalMatrixScramble
    )
    check_digit_words(generating_matrices, "generating matrices")
    columns, shifts = scrambled_columns(generating_matrices, d, R)
    return DigitalNetSample(columns, FixedDigitShift(shifts, R.pad))
end

@public scramble_generators

"""
    scrambled_columns(generating_matrices::AbstractMatrix{U}, d, R::DigitalMatrixScramble) -> (Matrix{U}, Vector{U})

The generating matrices of the first `d` dimensions, scrambled by `R`, and the digit shift
of each dimension. In dimension `s`, with the matrix `L` and the shift `c` that
`randomize_bits!` draws from `R.rng` in dimension order, the columns are `L C` and the
shift is `c`. Only the first `pad` digits of each column and shift are kept. It costs
`O(pad²)` per column, not per point.
"""
function scrambled_columns(
        generating_matrices::AbstractMatrix{U}, d::Integer, R::DigitalMatrixScramble
    ) where {U <: Unsigned}
    check_word_scramble(R, U)
    if !(0 <= d <= size(generating_matrices, 1))
        throw(ArgumentError("requested $d dimensions, but the digital net has $(size(generating_matrices, 1)) generating matrices"))
    end
    # Dimension order, so the first `k` dimensions are the same for every `d ≥ k`.
    draws = [draw_digit_words(R.rng, R, U) for _ in 1:d]
    scrambled = U[multiply_digits(first(draws[s]), generating_matrices[s, k]) for s in 1:d, k in axes(generating_matrices, 2)]
    return scrambled, U[last(draw) for draw in draws]
end

"""
    draw_digit_words(rng, R::DigitalMatrixScramble, U)

One dimension's scramble of `R` as left-aligned words of type `U`: the rows of the
lower-triangular matrix, as bit masks over the digits (row `k` is a mask whose parity with
a word gives digit `k` of the product), and the shift.
"""
function draw_digit_words(rng::AbstractRNG, R::MatousekScramble, ::Type{U}) where {U <: Unsigned}
    return digit_words(U, getmatousek(rng, Int(R.pad), R.base)...)
end

function draw_digit_words(rng::AbstractRNG, R::DigitalShift, ::Type{U}) where {U <: Unsigned}
    shift = rand(rng, 0:(R.base - 1), Int(R.pad))
    identity_masks = [one(U) << (8 * sizeof(U) - digit) for digit in 1:Int(R.pad)]
    return identity_masks, digits_to_word(U, shift)
end

"""
    check_net_randomization(R::RandomizationMethod, U)

Throw an `ArgumentError` unless `R` applies to a base-2 digital net of `U` words: a
scramble must be in base 2, and a scramble or fixed shift must fit its `pad` digits in a `U`.
"""
check_net_randomization(::RandomizationMethod, ::Type{<:Unsigned}) = nothing
check_net_randomization(R::ScrambleMethod, ::Type{<:Unsigned}) = check_base_two(R)
check_net_randomization(R::DigitScramble, ::Type{U}) where {U <: Unsigned} = check_word_scramble(R, U)
check_net_randomization(R::FixedDigitShift, ::Type{U}) where {U <: Unsigned} = check_pad(R.pad, U)

"""
    check_digit_words(words::AbstractArray{<:Unsigned}, name)

Throw an `ArgumentError` unless `words` has one-based axes and a concrete, fixed-width
unsigned element type. The width of that type sets the position of each left-aligned digit,
and the algorithms address rows, columns and shifts by their position.
"""
function check_digit_words(words::AbstractArray{<:Unsigned}, name::AbstractString)
    if !isbitstype(eltype(words))
        throw(ArgumentError("$name need a concrete fixed-width unsigned element type such as UInt64, whose width sets the digit positions, but have element type $(eltype(words))"))
    end
    if Base.has_offset_axes(words)
        throw(ArgumentError("$name need one-based axes, but have axes $(axes(words))"))
    end
    return
end

"""Throw an `ArgumentError` unless the scramble `R` has base 2 and its `pad` digits fit in a `U`."""
function check_word_scramble(R::ScrambleMethod, ::Type{U}) where {U <: Unsigned}
    check_base_two(R)
    return check_pad(R.pad, U)
end

"""Throw an `ArgumentError` unless `pad` digits fit in a word of type `U`, and `pad ≥ 1`."""
function check_pad(pad::Integer, ::Type{U}) where {U <: Unsigned}
    width = 8 * sizeof(U)
    if !(1 <= pad <= width)
        throw(ArgumentError("pad = $pad digits do not fit in a $width-bit word"))
    end
    return
end

"""Throw an `ArgumentError` unless the scramble `R` is in base 2, the base of a digital net."""
function check_base_two(R::ScrambleMethod)
    if R.base != 2
        throw(ArgumentError("digital nets are base 2, but the scramble has base $(R.base)"))
    end
    return
end

"""Throw an `ArgumentError` unless the net with generating matrices `C` has `n` points in `d` dimensions."""
function check_net_size(n::Integer, d::Integer, C::AbstractMatrix{<:Unsigned})
    if n < 0
        throw(ArgumentError("number of samples must be non-negative"))
    end
    if !(0 <= d <= size(C, 1))
        throw(ArgumentError("requested $d dimensions, but the digital net has $(size(C, 1)) generating matrices"))
    end
    if n > exp2(size(C, 2))
        throw(ArgumentError("requested $n points, but generating matrices with $(size(C, 2)) columns define at most 2^$(size(C, 2)) points"))
    end
    return
end

"""
    leading_digits(T, x::Unsigned)

The left-aligned word `x` as a left-aligned `T`: its leading `8 * sizeof(T)` digits, padded
with zeros when `T` is the wider type.
"""
function leading_digits(::Type{T}, x::U) where {T <: Unsigned, U <: Unsigned}
    if sizeof(T) <= sizeof(U)
        return (x >> (8 * (sizeof(U) - sizeof(T)))) % T
    end
    return T(x) << (8 * (sizeof(T) - sizeof(U)))
end

"""
    decode_word(T, x::Unsigned, digits::Integer)

The leading `digits` binary digits of the left-aligned word `x`, and the zeros after it, as a
`T`. A float `T` gives the value nearest the midpoint of their cell, inside it, as `bits2unif`
rounds it, from at most `precision(T)` digits. An unsigned `T` gives the word itself, cut or
padded. Other types convert the `Float64` value.

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.decode_word(Float64, 0xc0000000, 2)
0.875
```
"""
function decode_word(::Type{T}, x::Unsigned, digits::Integer) where {T <: AbstractFloat}
    I = cell_integer(T)
    width = 8 * sizeof(x)
    kept = min(digits, precision(T))
    # Digits past the end of the word are zeros.
    index = kept <= width ? I(x >> (width - kept)) : I(x) << (kept - width)
    return round_into_cell(T, index, I(2)^kept)
end
decode_word(::Type{T}, x::Unsigned, ::Integer) where {T <: Unsigned} = leading_digits(T, x)
decode_word(::Type{T}, x::Unsigned, digits::Integer) where {T} = T(decode_word(Float64, x, digits))

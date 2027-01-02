"""
    SobolSample(R::RandomizationMethod = NoRand()) <: DeterministicSamplingAlgorithm

Samples taken from Sobol's base-2 sequence.

# Fields

- `R::RandomizationMethod = NoRand()`: Randomization applied to the Sobol
  points.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> points = sample(8, 2, SobolSample());

julia> size(points)
(2, 8)
```

`sample(indices, d, SobolSample())` returns the points of a range of sequence indices.
Index 0 is the origin.
"""
Base.@kwdef @concrete struct SobolSample <: DeterministicSamplingAlgorithm
    R::RandomizationMethod = NoRand()
end

function sample(n::Integer, d::Integer, S::SobolSample, T = Float64)
    _check_sequence(n)
    check_scramble(S, d, S.R)

    seq = Matrix{T}(undef, d, n)

    # Use function barrier since `Sobol.SobolSeq(d)` can't be inferred
    return _sample!(seq, Sobol.SobolSeq(d), S.R)
end

function _sample!(seq::AbstractMatrix, s::Sobol.SobolSeq, R::RandomizationMethod)
    n = size(seq, 2)
    skip(s, n)
    for x in eachcol(seq)
        Sobol.next!(s, x)
    end
    # Points just below 1 round up to 1 in a type narrower than the 32 bits of Sobol.jl's points.
    T = eltype(seq)
    if T === Float16 || T === Float32
        below_one = prevfloat(one(T))
        map!(y -> min(y, below_one), seq, seq)
    end
    return randomize(seq, R)
end

"""Largest Sobol index: Sobol.jl stores 32 direction numbers per dimension."""
const LAST_SOBOL_INDEX = typemax(UInt32)

"""
    sample(indices::AbstractUnitRange{<:Integer}, d::Integer, S::SobolSample, T = Float64)

Return the `d`-dimensional Sobol points whose sequence indices are `indices`.
Column `k` of the `d × length(indices)` result holds the point of index `indices[k]`.
Use this method to draw a long sequence in independent batches.

# Index convention

  - Index 0 is the origin.
  - Index `i ≥ 1` is the point that `Sobol.next!` returns on its `i`-th call.
  - Indices must lie in `0:(2^32 - 1)`, because Sobol.jl stores 32 direction numbers per dimension.
  - `sample(n, d, SobolSample())` returns the indices `p:(p + n - 1)`, with `p = prevpow(2, n + 1)`.
    For `n = 2^m` with `m ≥ 1`, these are the indices `n:(2n - 1)`.
  - The indices `(k * 2^m):((k + 1) * 2^m - 1)` give a `(t, m, d)`-net in base 2 for each `k ≥ 0`.

# Cost

The first point is the XOR of one direction number for each set bit of the Gray code of its index.
This costs `O(d log(first(indices)))`.
Each next point flips one direction number, as `Sobol.next!` does, at a cost of `O(d)`.
The method does not compute the points before `first(indices)`.

# Randomization

`S.R` randomizes the points after the method computes them.
Start from the same random-number generator state to get the matching columns of a longer randomized sequence.
`NoRand`, `Shift`, `DigitalShift`, `MatousekScramble` and `OwenScramble` give this match.
Each of them randomizes a point independently of the other points, with draws that do not depend on the number of points.
Another randomization throws an `ArgumentError`, because its points could depend on the range.

# Throws

  - `ArgumentError`: if a nonempty range has an index outside `0:(2^32 - 1)`.
  - `ArgumentError`: if `S.R` is not one of the randomizations above.
  - `ArgumentError`: if `S.R` is a scramble with a base other than 2.

# Examples

```jldoctest
julia> using QuasiMonteCarlo, Random

julia> sample(0:3, 2, SobolSample())
2×4 Matrix{Float64}:
 0.0  0.5  0.75  0.25
 0.0  0.5  0.25  0.75

julia> sample(8, 2, SobolSample()) == sample(8:15, 2, SobolSample())
true

julia> scrambled(seed) = SobolSample(R = OwenScramble(base = 2, rng = Xoshiro(seed)));

julia> sample(4:7, 3, scrambled(1)) == sample(0:15, 3, scrambled(1))[:, 5:8]
true
```
"""
function sample(indices::AbstractUnitRange{<:Integer}, d::Integer, S::SobolSample, T = Float64)
    if !isempty(indices) && (first(indices) < 0 || last(indices) > LAST_SOBOL_INDEX)
        throw(ArgumentError("Sobol indices must lie in 0:$LAST_SOBOL_INDEX, got $indices"))
    end
    if !pointwise_randomization(S.R)
        throw(ArgumentError("$(nameof(typeof(S.R))) does not declare that it randomizes each point independently (QuasiMonteCarlo.pointwise_randomization), so an index range could differ from the longer sequence. Use NoRand, Shift, DigitalShift, MatousekScramble or OwenScramble."))
    end
    check_scramble(S, d, S.R)

    seq = Matrix{T}(undef, d, length(indices))
    isempty(indices) && return seq
    return _sample_indices!(seq, direction_words(Sobol.SobolSeq(d)), UInt32(first(indices)), S.R)
end

"""
    _sample_indices!(points, directions, start::UInt32, R::RandomizationMethod) -> Matrix

Set the columns of `points` to the Sobol points of indices `start`, `start + 1`, … and randomize them with `R`.
`directions` holds the direction numbers from `direction_words`.
The values equal those of `Sobol.next!`: each is a 32-bit binary fraction, exact in `Float64` and then converted to the element type.
"""
function _sample_indices!(
        points::AbstractMatrix, directions::Matrix{UInt32}, start::UInt32, R::RandomizationMethod
    )
    words = sobol_words(directions, start)
    for (offset, column) in enumerate(eachcol(points))
        if offset > 1
            # The step to index `i` flips the direction of the lowest set bit of `i`.
            index = start + UInt32(offset - 1)
            words .= xor.(words, view(directions, :, trailing_zeros(index) + 1))
        end
        column .= ldexp.(Float64.(words), -32)
    end
    return randomize(points, R)
end

"""
    direction_words(s::Sobol.SobolSeq) -> Matrix{UInt32}

Return the direction numbers of `s` as 32-bit binary fractions.
Entry `[i, k + 1]` is direction `k` of dimension `i`, times `2^32`.
Sobol.jl stores direction `k` as an integer `m < 2^(k + 1)` that stands for `m / 2^(k + 1)`.
Its field `m` is internal, so a change in its shape throws an error.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.direction_words(QuasiMonteCarlo.Sobol.SobolSeq(2))[:, 1:3]
2×3 Matrix{UInt32}:
 0x80000000  0x40000000  0x20000000
 0x80000000  0xc0000000  0xa0000000
```
"""
function direction_words(s::Sobol.SobolSeq)
    numbers::Matrix{UInt32} = s.m
    size(numbers, 2) == 32 || error("Sobol.jl stores $(size(numbers, 2)) direction numbers per dimension, but this method needs 32")
    return numbers .<< (31:-1:0)'
end

"""
    sobol_words(directions::AbstractMatrix{UInt32}, index::UInt32) -> Vector{UInt32}

Return the Sobol point of `index` as 32-bit binary fractions, one per dimension.
The point is the XOR of direction `k` for each set bit `k` of the Gray code `index ⊻ (index >> 1)`.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> directions = QuasiMonteCarlo.direction_words(QuasiMonteCarlo.Sobol.SobolSeq(2));

julia> QuasiMonteCarlo.sobol_words(directions, UInt32(2)) ./ 2.0^32
2-element Vector{Float64}:
 0.75
 0.25
```
"""
function sobol_words(directions::AbstractMatrix{UInt32}, index::UInt32)
    words = zeros(UInt32, size(directions, 1))
    gray = index ⊻ (index >> 1)
    while !iszero(gray)
        words .= xor.(words, view(directions, :, trailing_zeros(gray) + 1))
        gray &= gray - one(gray)  # Clear the lowest set bit.
    end
    return words
end

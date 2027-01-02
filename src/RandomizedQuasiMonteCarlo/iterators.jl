"""
    AbstractDesignMatrix

Developer-facing interface for iterators returned by [`DesignMatrix`](@ref).

Concrete subtypes must store a `count` field and implement
`next!(iterator)`, which produces the next point-set matrix. The generic
`Base.length` and `Base.iterate` methods use those two pieces of the contract:
iteration yields exactly `count` matrices, and each call to `next!` may reuse
internal storage but must return a complete matrix before the next iteration
step mutates that storage.

Implementations should also define `Base.eltype(::Type{<:AbstractDesignMatrix})`
to describe the matrix type yielded by iteration. This interface is intended
for package developers extending the design-matrix machinery; application code
should call [`DesignMatrix`](@ref) and iterate over its result.
"""
abstract type AbstractDesignMatrix end
@public AbstractDesignMatrix

# Make an iterator so that we can do "for X in DesignMatrix(...)"
Base.length(s::AbstractDesignMatrix) = s.count
function Base.iterate(s::AbstractDesignMatrix, state = 1)
    return state > s.count ? nothing : (next!(s), state + 1)
end

"""
    ScrambleDesignMat{T<:Real, I<:Integer} <: AbstractDesignMatrix

Create a scrambling iterator for multiple i.i.d. [`OwenScramble`](@ref), [`MatousekScramble`](@ref) or [`DigitalShift`](@ref) randomizations, as the `R` field selects.
One can use the common[`DesignMatrix`](@ref) interface to create the iterator.
"""
mutable struct ScrambleDesignMat{T <: Real, I <: Integer} <: AbstractDesignMatrix
    X::Array{T, 2} #array of size (N, d)
    random_bits::Array{I, 3} #array of size (pad, N, d)
    bits::Array{I, 3} #array of size (pad, N, d)
    R::ScrambleMethod
    count::Int
end

"""
    ShiftDesignMat{T<:Real} <: AbstractDesignMatrix

Create a Shift iterator for doing multiple i.i.d [`Shift`](@ref) randomization.
One can use the common[`DesignMatrix`](@ref) interface to create the iterator.
"""
mutable struct ShiftDesignMat{T <: Real} <: AbstractDesignMatrix
    X::Array{T, 2} #array of size (N, d)
    R::Shift
    count::Int
end

"""
    DistributionDesignMat{T<:Real} <: AbstractDesignMatrix

Create an iterator for multiple distribution randomization. The distribution is chosen with the field `D`.
This is equivalent to using `rand!(D, X)` for some matrix `X`.
One can use the common[`DesignMatrix`](@ref) interface to create the iterator.
"""
mutable struct DistributionDesignMat{T <: Real, T2} <: AbstractDesignMatrix
    X::Array{T, 2} #array of size (N, d)
    D::T2 #::Distributions.Sampleable
    count::Int
end

"""
    RandomDesignMat{T<:Real, R<:AbstractRNG} <: AbstractDesignMatrix

Create an iterator for multiple uniform randomization. This it similar to [`DistributionDesignMat`](@ref) with the field `D = Uniform()`
One can use the common[`DesignMatrix`](@ref) interface to create the iterator.
"""
mutable struct RandomDesignMat{T <: Real, R <: AbstractRNG} <: AbstractDesignMatrix
    X::Array{T, 2} #array of size (N, d)
    rng::R
    count::Int
end

"""
    SamplerDesignMat{T, S <: DeterministicSamplingAlgorithm} <: AbstractDesignMatrix

Create an iterator that samples each matrix from `sampler`, whose randomization draws anew
from its `rng` on every call, so the matrices equal successive calls to `sample`.
One can use the common [`DesignMatrix`](@ref) interface to create the iterator.
"""
struct SamplerDesignMat{T, S <: DeterministicSamplingAlgorithm} <: AbstractDesignMatrix
    n::Int
    d::Int
    sampler::S
    count::Int
end

Base.eltype(::Type{ScrambleDesignMat{T, I}}) where {T, I} = Matrix{T}
Base.eltype(::Type{SamplerDesignMat{T, S}}) where {T, S} = Matrix{T}
Base.eltype(::Type{ShiftDesignMat{T}}) where {T} = Matrix{T}
Base.eltype(::Type{DistributionDesignMat{T}}) where {T} = Matrix{T}
Base.eltype(::Type{<:RandomDesignMat{T}}) where {T} = Matrix{T} # TODO one could create a type for AbstractDistribution to include RandomDesignMat and DistributionDesignMat

"""
    DesignMatrix(n, d, sampler, num_mats, T = Float64)
    DesignMatrix(n, d, sampler, randomization, num_mats, T = Float64)

Create an iterator that produces `num_mats` point-set matrices.

The iterator is useful when a computation needs independent randomized QMC
realizations but allocating all matrices at once is undesirable. For a
deterministic sampler, the five-argument form uses the sampler's `R` field;
the six-argument form selects `randomization` explicitly. `RandomSample` also
has a five-argument form and draws each matrix from the sampler's RNG.

# Arguments

- `n::Integer`: Number of points in each matrix.
- `d::Integer`: Dimension of each point. Each yielded matrix has size `(d, n)`.
- `sampler`: Deterministic or random [`SamplingAlgorithm`](@ref).
- `randomization::RandomizationMethod`: Randomization applied to a
  deterministic sampler.
- `num_mats::Integer`: Number of matrices yielded by the iterator.
- `T::DataType = Float64`: Element type of each matrix.

# Returns

- An [`AbstractDesignMatrix`](@ref) iterator whose elements are matrices of
  size `(d, n)` and element type `T`.

# Throws

- An exception from the selected sampler or randomization method if `n`, `d`,
  the randomization base, or the sampler-specific parameters are invalid.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> iterator = DesignMatrix(4, 2, SobolSample(R = Shift()), 3);

julia> length(iterator)
3

julia> size(first(iterator))
(2, 4)
```

# Extension rules

For a custom deterministic sampler, define the unit-box `sample` method from
[`SamplingAlgorithm`](@ref) and provide an `R::RandomizationMethod` field.
The built-in randomization-specific `initialize` methods are implementation
details; custom extensions should use the public `sample` and `randomize`
contracts unless they are deliberately implementing a compatible iterator.
"""
function DesignMatrix(
        N, d, S::DeterministicSamplingAlgorithm, num_mats::Integer, T::DataType = Float64
    )
    return DesignMatrix(N, d, S, S.R, num_mats, T)
end

function DesignMatrix(
        N,
        d,
        S::DeterministicSamplingAlgorithm,
        R::ScrambleMethod,
        num_mats::Integer,
        T = Float64
    )
    check_scramble(S, d, R)
    X, random_bits, bits = initialize(N, d, S, R, T)
    return ScrambleDesignMat(X, random_bits, bits, R, num_mats)
end

function DesignMatrix(
        N, d, S::DigitalNetSample, R::ScrambleMethod, num_mats::Integer, T::DataType = Float64
    )
    # Each matrix is a direct sample, so it scrambles the digit words as `sample` does.
    sampler = DigitalNetSample(S.generating_matrices, R)
    check_net_size(N, d, sampler.generating_matrices)
    return SamplerDesignMat{T, typeof(sampler)}(N, d, sampler, num_mats)
end

function DesignMatrix(
        N, d, S::DeterministicSamplingAlgorithm, R::FixedDigitShift, num_mats::Integer, T::DataType = Float64
    )
    throw(ArgumentError("a FixedDigitShift draws nothing, so its design matrices would repeat one point set; randomize with a scramble such as DigitalShift(base = 2)"))
end

function DesignMatrix(
        N,
        d,
        S::DeterministicSamplingAlgorithm,
        R::Shift,
        num_mats,
        T::DataType = Float64
    )
    X = initialize(N, d, S, R, T)
    return ShiftDesignMat(X, R, num_mats)
end

function DesignMatrix(N, d, D::RandomSample, num_mats, T::DataType = Float64)
    X = initialize(N, d, D, T)
    return RandomDesignMat(X, D.rng, num_mats)
end

next!(DM::ScrambleDesignMat) = scramble!(DM.X, DM.random_bits, DM.bits, DM.R)
next!(DM::SamplerDesignMat{T}) where {T} = sample(DM.n, DM.d, DM.sampler, T)
"""
    next!(DM::ShiftDesignMat)

Shift the stored points again and return a copy, since `generate_design_matrices` collects the iterator.
"""
next!(DM::ShiftDesignMat) = copy(randomize!(DM.X, DM.R))
next!(DM::DistributionDesignMat) = rand!(DM.D, DM.X)
next!(DM::RandomDesignMat) = rand!(DM.rng, DM.X)

"""
    unrandomized_points(n, d, sampler, T) -> Matrix{T}

Return the `d × n` points of `sampler` without its randomization.
A `VanDerCorputSample` gives a vector, which becomes a `1 × n` matrix.
"""
unrandomized_points(n, d, sampler, T) = reshape(sample(n, d, (@set sampler.R = NoRand()), T), d, n)

## Scramble

function initialize(n, d, sampler, R::ScrambleMethod, T::DataType = Float64)
    points = permutedims(unrandomized_points(n, d, sampler, T))

    b = R.base
    bits = unif2bits(points, b, pad = R.pad)
    random_bits = similar(bits)
    random_points = similar(points)
    return random_points, random_bits, bits
end

function scramble!(
        random_points::AbstractArray{T},
        random_bits,
        bits,
        R::ScrambleMethod
    ) where {T <: Real}
    randomize_bits!(random_bits, bits, R)
    for i in CartesianIndices(random_points)
        random_points[i] = bits2unif(T, @view(random_bits[:, i]), R.base)
    end
    return permutedims(random_points)
end

## Shift
initialize(n, d, sampler, R::Shift, T::DataType = Float64) = unrandomized_points(n, d, sampler, T)

function initialize(n, d, sampler::DigitalNetSample, R::Shift, T::DataType = Float64)
    # A shift of digit words would keep only their zero fractional parts; reject it before any draw.
    check_float_randomization(T, R)
    return unrandomized_points(n, d, sampler, T)
end

## Distribution
function initialize(n, d, D::RandomSample, T::DataType = Float64)
    # Generate unrandomized sequence
    X = zeros(T, d, n)
    return X
end

# generate_design_matrices

## Generic function

"""
    generate_design_matrices(n, d, sampler, num_mats, T = Float64)
    generate_design_matrices(n, lb, ub, sampler, num_mats = 2)

Generate multiple point-set matrices with `sampler`.

# Arguments

  - `n`: Positive number of points in each generated matrix.
  - `d`: Positive dimension of the unit box. This form returns matrices of size
    `(d, n)` with elements in `[0, 1]`.
  - `lb`: Collection of lower bounds. Its length determines the dimension.
  - `ub`: Collection of upper bounds with the same length as `lb`.
  - `sampler`: Concrete [`SamplingAlgorithm`](@ref) used to construct each
    point set.
  - `num_mats`: Number of matrices to generate.

# Optional positional arguments

  - `T = Float64`: Element type of the unit-box matrices.

# Returns

A vector of `num_mats` matrices. Each unit-box matrix has size `(d, n)`. The
bounds form maps every coordinate to its corresponding interval `[lb[i], ub[i]]`.

# Throws

- `DomainError`: If `n` is not positive.
- `ArgumentError`: In the bounds form, if a lower bound exceeds its corresponding upper bound.
- `DimensionMismatch`: In the bounds form, if the bounds have different lengths.
- An exception from the selected sampler if `n`, `d`, or `num_mats` is invalid
  in the unit-box form.

!!! compat "QuasiMonteCarlo 0.6"
    These exception types need QuasiMonteCarlo 0.6. Earlier versions throw
    `AssertionError` for each check in the bounds form.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> matrices = generate_design_matrices(4, 2, RandomSample(), 3);

julia> length(matrices)
3

julia> all(size(matrix) == (2, 4) for matrix in matrices)
true
```

# Developer Notes

This function builds on the public [`sample`](@ref) contract. New sampling
algorithms should extend `sample`; they should not add methods to
`generate_design_matrices`.
"""
function generate_design_matrices(
        n, d, sampler::DeterministicSamplingAlgorithm, num_mats::Integer,
        T::DataType = Float64
    )
    return generate_design_matrices(n, d, sampler, sampler.R, num_mats, T)
end

function generate_design_matrices(
        n, d, sampler::RandomSamplingAlgorithm, num_mats::Integer,
        T::DataType = Float64
    )
    _check_sequence(n)
    return [sample(n, d, sampler, T) for j in 1:num_mats]
end

function generate_design_matrices(
        n, lb, ub, sampler,
        num_mats = 2
    )
    # Check the count before reading the bounds, which may be long or single-pass iterators.
    _check_sequence(n)
    lb, ub = collect(lb), collect(ub)
    _check_sequence(lb, ub, n)
    # Integer bounds give float points, as in the bounds form of `sample`.
    lb, ub = float.(lb), float.(ub)

    # Generate a vector of num_mats independent "randomized" version of the QMC sequence
    out = generate_design_matrices(n, length(lb), sampler, num_mats, eltype(lb))

    # Scaling
    for j in eachindex(out)
        out[j] = (ub .- lb) .* out[j] .+ lb
    end
    return out
end

## NoRand()

"""
    generate_design_matrices(n, d, sampler, R::NoRand, num_mats, T = Float64)

`R = NoRand()` produces `num_mats` matrices each containing a different deterministic point set in `[0, 1)ᵈ`.
Note that this is an ad hoc way to produce i.i.d sequence as it creates a deterministic point in dimension `d × num_mats` and split it in `num_mats` point set of dimension `d`.
This does not have any QMC garantuees.
"""
function generate_design_matrices(
        n, d, sampler, R::NoRand, num_mats::Integer, T::DataType = Float64
    )
    _check_sequence(n)
    out = sample(n, num_mats * d, sampler, T)
    @warn "The `generate_design_matrices(n, d, sampler, R = NoRand(), num_mats)` method does not produces true and independent QMC matrices, see [this doc warning](https://docs.sciml.ai/QuasiMonteCarlo/stable/design_matrix/) for more context.
    Prefer using randomization methods such as `R = Shift()`, `R = MatousekScrambling()`, etc., see [documentation](https://docs.sciml.ai/QuasiMonteCarlo/stable/randomization/)"
    return [out[(j * d + 1):((j + 1) * d), :] for j in 0:(num_mats - 1)]
end

function generate_design_matrices(n, d, sampler::GridSample, R::NoRand, num_mats::Integer, T::DataType = Float64)
    _check_sequence(n)
    throw(ArgumentError("an unrandomized grid is one fixed point set, so its design matrices would repeat it; use GridSample(rng) to shift each copy"))
end

function generate_design_matrices(
        n,
        d,
        sampler,
        R::RandomizationMethod,
        num_mats::Integer,
        T::DataType = Float64
    )
    return collect(DesignMatrix(n, d, sampler, R, num_mats, T))
end

"""
    QuasiMonteCarlo

Generate deterministic and randomized quasi-Monte Carlo point sets.

The primary interface is [`sample`](@ref), which returns points as columns of
a matrix. Deterministic samplers can be combined with [`randomize`](@ref),
[`DesignMatrix`](@ref), or [`generate_design_matrices`](@ref) for randomized
realizations and error estimation. Package developers can extend the generic
sampler contract described on the [Developer API](@ref DeveloperAPI) page.
"""
module QuasiMonteCarlo

using Sobol: Sobol
using LatticeRules: LatticeRules
include("lattice_rules_32bit_patch.jl")
using Primes: isprime, nextprime, nextprimes
using LinearAlgebra: Diagonal, LowerTriangular, UpperTriangular
using Random: Random, AbstractRNG, rand!, shuffle
using ConcreteStructs: @concrete
using Accessors: @set
using SciMLPublic: @public

"""
    SamplingAlgorithm

Abstract supertype for sampling strategies accepted by [`sample`](@ref).

# Extension rules

Define a concrete subtype and implement
`sample(n::Integer, d::Integer, sampler::YourSampler, T = Float64)`.
The method must return a `d`-by-`n` matrix of elements of type `T` whose columns
are points in the unit box `[0, 1]^d`. It must reject invalid sampler-specific
inputs with an informative exception and must preserve the requested number of
points and dimensions. `sample` applies user-supplied bounds itself, so extensions
should implement the unit-box method rather than a separate bounds method.
"""
abstract type SamplingAlgorithm end

"""
    RandomSamplingAlgorithm <: SamplingAlgorithm

Abstract interface for samplers that generate randomized point sets.

Subtypes must implement the unit-box method
`sample(n::Integer, d::Integer, sampler, T = Float64)` described by
[`SamplingAlgorithm`](@ref). The implementation must use the sampler's
randomness, return a `d`-by-`n` matrix with entries in `[0, 1]`, and preserve
the requested element type when `T` is supplied.

The `generate_design_matrices` interface treats each call to `sample` as an
independent realization. A sampler should therefore store its random state in
a field, such as the `rng` field on [`RandomSample`](@ref), and should not
cache a point set between calls unless that behavior is part of its contract.

This type is a developer-facing interface and is not exported. Refer to it as
`QuasiMonteCarlo.RandomSamplingAlgorithm` when defining an extension.
"""
abstract type RandomSamplingAlgorithm <: SamplingAlgorithm end
@public RandomSamplingAlgorithm

"""
    DeterministicSamplingAlgorithm <: SamplingAlgorithm

Abstract interface for deterministic low-discrepancy samplers.

Subtypes must implement the unit-box method
`sample(n::Integer, d::Integer, sampler, T = Float64)` described by
[`SamplingAlgorithm`](@ref). The underlying sequence must be deterministic
for equivalent sampler state; a non-`NoRand` `R` field may intentionally add
randomization to the returned point set. The result must be a `d`-by-`n`
matrix with entries in `[0, 1]` and element type `T` when `T` is supplied.

To use the generic [`DesignMatrix`](@ref) or
[`generate_design_matrices`](@ref) interfaces, a concrete subtype must also
provide an `R::RandomizationMethod` field. That field supplies the default
randomization method. A custom randomization method must follow the
[`RandomizationMethod`](@ref) contract.

This type is a developer-facing interface and is not exported. Refer to it as
`QuasiMonteCarlo.DeterministicSamplingAlgorithm` when defining an extension.
"""
abstract type DeterministicSamplingAlgorithm <: SamplingAlgorithm end
@public DeterministicSamplingAlgorithm

"""
    RandomizationMethod

Abstract interface for methods that randomize deterministic point sets with
[`randomize`](@ref).

An implementation must preserve the shape of its input point matrix and keep
every point in the unit box. It should provide
`randomize(points::AbstractMatrix, method)` and return a new matrix unless the
method is explicitly documented as mutating its input. The randomization must
preserve the low-discrepancy properties promised by the concrete method and
should use an owned or supplied random-number generator for reproducibility.

Deterministic samplers store their default randomization method in an `R`
field. Pass a method explicitly to `randomize` when a different randomization
is needed for an existing point set.
"""
abstract type RandomizationMethod end

const UB_LB_MESSAGE = "Lower bound exceeds upper bound (lb > ub)"
const ZERO_SAMPLES_MESSAGE = "Number of samples must be greater than zero"
const DIM_MISMATCH_MESSAGE = "Dimensionality of lb and ub must match"

"""
    _check_sequence(n::Integer)
    _check_sequence(lb, ub, n::Integer)

Validate the sample count and, when supplied, the bounds of a sampling sequence.

# Arguments

  - `n`: Number of sample points. It must be greater than zero.
  - `lb`: Lower bounds. It must have the same length as `ub`, and every lower
    bound must be less than or equal to the corresponding upper bound.
  - `ub`: Upper bounds. It must have the same length as `lb`.

# Returns

  - `nothing`: Returned when all validations pass.

# Throws

  - `AssertionError`: Thrown when `n` is not positive, when `lb` and `ub` have
    different lengths, or when any lower bound exceeds its corresponding upper
    bound.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo._check_sequence(8)

julia> QuasiMonteCarlo._check_sequence([0.0, -1.0], [1.0, 1.0], 8)

julia> QuasiMonteCarlo._check_sequence([0.0, 2.0], [1.0, 1.0], 8)
ERROR: AssertionError: Lower bound exceeds upper bound (lb > ub)
```
"""
function _check_sequence(lb, ub, n::Integer)
    @assert length(lb) == length(ub) DIM_MISMATCH_MESSAGE
    @assert all(x -> x[1] ≤ x[2], zip(lb, ub)) UB_LB_MESSAGE
    return @assert n > 0 ZERO_SAMPLES_MESSAGE
end

_check_sequence(n::Integer) = @assert n > 0 ZERO_SAMPLES_MESSAGE

@public _check_sequence

"""
    RandomSample(; rng = Random.TaskLocalRNG()) <: RandomSamplingAlgorithm

Plain Monte Carlo sampler that draws independent uniform samples from the unit
box.

# Fields

- `rng::AbstractRNG`: random-number generator used for each call to
  [`sample`](@ref).

# Keywords

- `rng::AbstractRNG = Random.TaskLocalRNG()`: random-number generator used to
  draw the samples. Supply a seeded RNG for reproducible results.

# Examples

```jldoctest
julia> using QuasiMonteCarlo, Random

julia> sampler = RandomSample(MersenneTwister(42));

julia> points = sample(4, 2, sampler);

julia> size(points)
(2, 4)
```
"""
Base.@kwdef @concrete struct RandomSample <: RandomSamplingAlgorithm
    rng::AbstractRNG = Random.TaskLocalRNG()
end

"""
    sample(n::Integer, d::Integer, sampler::SamplingAlgorithm, T = Float64)
    sample(n::Integer, lb, ub, sampler::SamplingAlgorithm)

Generate `n` sample points with `sampler`.

# Arguments

- `n`: Positive number of points to generate.
- `d`: Positive dimension of the unit box. This form returns a `d`-by-`n`
  matrix with values in `[0, 1]`.
- `lb`: Scalar, tuple, or vector of lower bounds. Its length determines the
  dimension when it is not scalar.
- `ub`: Scalar, tuple, or vector of upper bounds with the same shape as `lb`.
  Each lower bound must be less than or equal to its corresponding upper bound.
- `sampler`: Concrete [`SamplingAlgorithm`](@ref) that determines the point
  set construction.

# Arguments with defaults

- `T = Float64`: Element type of the unit-box result. The bounds form infers
  its output element type from `lb`.

# Returns

A matrix whose columns are the generated points. The unit-box form has size
`(d, n)`. The bounds form has size `(length(lb), n)` for collection bounds and
maps every coordinate from `[0, 1]` to its corresponding closed interval
`[lb[i], ub[i]]`.

# Throws

- `AssertionError`: If `n` is not positive, the bounds have different lengths,
  or a lower bound exceeds its corresponding upper bound.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> unit_points = QuasiMonteCarlo.sample(4, 2, SobolSample());

julia> size(unit_points)
(2, 4)

julia> points = QuasiMonteCarlo.sample(4, [0.0, -1.0], [1.0, 1.0], SobolSample());

julia> all([0.0, -1.0] .<= points .<= [1.0, 1.0])
true
```

# Extension rules

To add a sampler, subtype [`SamplingAlgorithm`](@ref) and implement only the
unit-box form `sample(n, d, sampler, T)`. The implementation must return a
`d`-by-`n` matrix with elements in `[0, 1]`; the bounds form is provided by this
package and delegates to that unit-box method. Do not extend this bounds method
for a new sampler.
"""
function sample(n::Integer, d::Integer, S::RandomSample, T = Float64)
    _check_sequence(n)
    return rand(S.rng, T, d, n)
end

function sample(
        n::Integer, lb::T, ub::T,
        S::D
    ) where {
        T <: Union{AbstractVector, Tuple, Number},
        D <: SamplingAlgorithm,
    }
    _check_sequence(lb, ub, n)
    lb = float.(lb)
    ub = float.(ub)
    out = sample(n, length(lb), S, eltype(lb))
    return (ub .- lb) .* out .+ lb
end

# See https://discourse.julialang.org/t/is-there-a-dedicated-function-computing-m-int-log-b-b-m/89776/10
function logi(b::Integer, n::Integer)
    m = round(Int, log(b, n))
    b^m == n || throw(ArgumentError("$n is not a power of $b"))
    return m
end

include("net_utilities.jl")
include("VanDerCorput.jl")
include("Faure.jl")
include("Kronecker.jl")
include("Halton.jl")
include("Sobol.jl")
include("LatinHypercube.jl")
include("RandomizedHalton.jl")
include("Lattices.jl")
include("Section.jl")

"""
    NoRand() <: RandomizationMethod

Identity randomization for deterministic samplers.

`randomize(points, NoRand())` returns `points` unchanged. It is also the
default value of the `R` field on deterministic sampler types.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> points = sample(4, 2, SobolSample(R = NoRand()));

julia> randomize(points, NoRand()) === points
true
```
"""
struct NoRand <: RandomizationMethod end

"""
    randomize(x, R::RandomizationMethod)

Apply the randomization method `R` to a sample matrix `x`.

# Arguments

- `x::AbstractMatrix`: Matrix with one point per column. Its entries must be
  in the unit box expected by the selected randomization method.
- `R::RandomizationMethod`: Randomization strategy to apply.

# Returns

- A matrix with the same size as `x`, with each point randomized according to
  `R`. `NoRand()` returns the original matrix unchanged; other methods return
  a new matrix unless their method documentation says otherwise.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> points = sample(4, 2, SobolSample());

julia> randomized = randomize(points, Shift());

julia> size(randomized) == size(points)
true
```
"""
randomize(x, S::NoRand) = x

"""
    unscrambled_type(::Type{T}, R::RandomizationMethod) -> Type

Return the element type of the points a sampler builds before `R` randomizes them into `T`.
A scramble reads digits beyond the precision of a narrow `T`, so it gets at least `Float64`.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.unscrambled_type(Float16, Shift())
Float16

julia> QuasiMonteCarlo.unscrambled_type(Float16, DigitalShift(base = 2))
Float64
```
"""
unscrambled_type(::Type{T}, R::RandomizationMethod) where {T} = T

"""
    randomize_as(::Type{T}, x, R::RandomizationMethod)

Randomize the points `x`, built in `unscrambled_type(T, R)`, with `R`, and return points of type `T`.

A built-in scramble reads digits from wide points and decodes them into `T`.
Another randomization gets points of type `T` and returns `randomize(x, R)`.
The element type of `x` must then be `T` or a subtype of `T`. For example, `T = Rational` accepts `Rational{Int}` points.
Points of another type throw an `ArgumentError`, because `randomize` would not return points of type `T`.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> eltype(QuasiMonteCarlo.randomize_as(Float16, [0.25 0.75], DigitalShift(base = 2)))
Float16

julia> QuasiMonteCarlo.randomize_as(Rational, [1//4 3//4], NoRand()) == [1//4 3//4]
true
```
"""
function randomize_as(::Type{T}, x, R::RandomizationMethod) where {T}
    eltype(x) <: T || throw(ArgumentError("points of type $(eltype(x)) must have a subtype of $T before $R"))
    return randomize(x, R)
end

include("RandomizedQuasiMonteCarlo/shifting.jl")
include("RandomizedQuasiMonteCarlo/scrambling_base_b.jl")
include("RandomizedQuasiMonteCarlo/iterators.jl")

include("precompile.jl")

export SamplingAlgorithm,
    sample,
    generate_design_matrices,
    GridSample,
    SobolSample,
    LatinHypercubeSample,
    RandomizedHaltonSample,
    LatticeRuleSample,
    RandomSample,
    HaltonSample,
    VanDerCorputSample,
    GoldenSample,
    KroneckerSample,
    FaureSample,
    randomize,
    RandomizationMethod,
    NoRand,
    Shift,
    ScrambleMethod,
    OwenScramble,
    MatousekScramble,
    DigitalShift,
    DesignMatrix
end # module

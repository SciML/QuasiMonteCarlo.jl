"""
    GridSample(R::RandomizationMethod = NoRand()) <: DeterministicSamplingAlgorithm

A simple rectangular grid lattice. It samples from a regular grid in the unit
box and optionally applies `R`.

# Fields

- `R::RandomizationMethod = NoRand()`: Randomization applied to the grid.

In more than 2 dimensions, grids have worse discrepancy than simple Monte Carlo. As a
result, they should almost never be used for multivariate integration; their use is as
a starting point for other algorithms.
"""
Base.@kwdef @concrete struct GridSample <: DeterministicSamplingAlgorithm
    R::RandomizationMethod = NoRand()
end

function sample(n::Integer, d::Integer, S::GridSample, T = Float64)
    _check_sequence(n)
    samples = rand.(range.(zeros(T, d), ones(T, d); length = n + 1), Ref(n))
    return randomize(mapreduce(permutedims, vcat, samples), S.R)
end

"""
    LatticeRuleSample(R::RandomizationMethod = NoRand()) <: DeterministicSamplingAlgorithm

Generate a point set using a rank-1 lattice rule.

The first `n` points of the embedded lattice sequence lie on multiples of `1 / N`, with
`N = nextpow(2, n)`. Each coordinate is the center of its cell of width `1 / N`. With
`R = NoRand()`, the default floating-point samples are strictly inside `(0, 1)`.
Randomization is applied to the centered points.

The output type `T` converts each center as `QuasiMonteCarlo.cell_center` does. Float types
and complex float types work. An integer type, or a rational type whose integer type cannot
hold `2N`, throws an `ArgumentError`, because it cannot hold the centers.

# Fields

- `R::RandomizationMethod = NoRand()`: Randomization applied to the lattice
  points.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> points = sample(8, 2, LatticeRuleSample());

julia> size(points)
(2, 8)
```
"""
Base.@kwdef @concrete struct LatticeRuleSample <: DeterministicSamplingAlgorithm
    R::RandomizationMethod = NoRand()
end

function sample(n::Integer, d::Integer, S::LatticeRuleSample, T = Float64)
    _check_sequence(n)
    generator, max_points = _lattice_generator(d)
    n <= max_points || throw(ArgumentError("LatticeRuleSample holds at most $max_points points in $d dimensions, but $n were requested"))
    # `nextpow` wraps in a narrow type: 65 points need 128 cells, which Int8 cannot hold. `n ≤ 2^32` fits Int64.
    cells = nextpow(2, Int64(n))
    # Point k of LatticeRules.jl is `frac(bitreverse(UInt32(k)) z / 2^32)`: the 32-bit word `bitreverse(k) z`, which wraps mod 2^32.
    # For k < cells, its low `32 - log2(cells)` bits are zero, so the shifted word is the exact cell index.
    unused = 32 - trailing_zeros(cells)
    words = bitreverse.(UInt32.(0:(n - 1)))' .* view(generator, 1:d)
    return randomize(cell_center.(T, words .>> unused, cells), S.R)
end

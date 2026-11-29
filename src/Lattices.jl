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
    samples = rand.(range.(zeros(T, d), ones(T, d); length = n + 1), Ref(n))
    return randomize(mapreduce(permutedims, vcat, samples), S.R)
end

"""
    LatticeRuleSample(R::RandomizationMethod = NoRand()) <: DeterministicSamplingAlgorithm

Generate a point set using a rank-1 lattice rule.

The first `n` points of the embedded lattice sequence lie on multiples of `1 / N`, with
`N = nextpow(2, n)`. Each coordinate is the center of its cell of width `1 / N`, so no
coordinate is 0 or 1. A float type converts the center as `QuasiMonteCarlo.cell_center` does.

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
    lattice = _lattice_rule(d)
    n <= length(lattice) || throw(ArgumentError("LatticeRuleSample holds at most $(length(lattice)) points in $d dimensions, but $n were requested"))
    cells = nextpow(2, n)
    # Point k is the 32-bit word `bitreverse(k) z` over 2^32, whose low bits below `cells` are zero.
    unused = 32 - trailing_zeros(cells)
    words = bitreverse.(UInt32.(0:(n - 1)))' .* lattice.z
    return randomize(cell_center.(T, words .>> unused, cells), S.R)
end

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
    lattice = _lattice_rule(d)
    n <= length(lattice) || throw(ArgumentError("LatticeRuleSample holds at most $(length(lattice)) points in $d dimensions, but $n were requested"))
    cells = nextpow(2, n)
    # `lattice[0:(n - 1)]` calls `getpoint` for each point inside one method compiled for the
    # lattice type. The dimension is a type parameter, so a loop here would dispatch per point.
    coordinates = reduce(hcat, lattice[0:(n - 1)])
    return randomize(cell_center.(T, lattice_cell_index.(coordinates, cells), cells), S.R)
end

"""
    lattice_cell_index(coordinate::Float64, cells::Integer) -> Int64

Return the index of the cell of width `1 / cells` whose lower edge is `coordinate`.

Point `k` of the lattice sequence is `frac(bitreverse(UInt32(k)) z / 2^32)`, so the first `cells` points are multiples of `1 / cells`.
`LatticeRules.getpoint` computes it exactly in `Float64`, as each generating vector entry has at most 19 bits and `19 + 32 ≤ 53`.
A coordinate off that grid throws an `ErrorException`, because the cell index would then be wrong.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.lattice_cell_index(0.75, 8)
6
```
"""
function lattice_cell_index(coordinate::Float64, cells::Integer)
    # `cells` is a power of 2, so the product is exact.
    scaled = coordinate * cells
    isinteger(scaled) || error("LatticeRules.getpoint returned $coordinate, which is not a multiple of 1/$cells; the lattice point is not exact")
    return Int64(scaled)
end

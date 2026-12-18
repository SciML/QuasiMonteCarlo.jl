"""
    GridSample(R::RandomizationMethod = NoRand()) <: DeterministicSamplingAlgorithm
    GridSample(rng::AbstractRNG)

A tensor grid in the unit box. `sample(n, d, GridSample())` needs `n = m^d` points, with an
integer `m`. It splits each axis into `m` equal cells and returns the centers of the `m^d`
cells. With `R = NoRand()`, the default floating-point samples are strictly inside `(0, 1)`.
Randomization is applied to the centered points. The first axis changes fastest: point `j`,
counted from 0, lies in cell `digits(j; base = m)[i]` on axis `i`.

The output type `T` converts each center as `QuasiMonteCarlo.cell_center` does. Float types
and complex float types work. An integer type, or a rational type whose integer type cannot
hold the reduced center denominator (at most `2m`), throws an `ArgumentError`.

`GridSample(rng)` is `GridSample(Shift(rng = rng))`. The shift moves the whole grid by one
uniform vector, with wraparound: a Cranley–Patterson rotation. Each shifted point is uniform
in the unit box, so the mean of `f` over a shifted grid is an unbiased estimate of its
integral. After the shift, a coordinate can be 0.

# Fields

- `R::RandomizationMethod = NoRand()`: Randomization applied to the grid.

In more than 2 dimensions, grids have worse discrepancy than simple Monte Carlo. As a
result, they should almost never be used for multivariate integration; their use is as
a starting point for other algorithms.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> sample(4, 2, GridSample())
2×4 Matrix{Float64}:
 0.25  0.75  0.25  0.75
 0.25  0.25  0.75  0.75

julia> sample(5, 2, GridSample())
ERROR: ArgumentError: GridSample needs n = m^d points: with d = 2, use 4 or 9 points, not 5
[...]
```
"""
Base.@kwdef struct GridSample{RM <: RandomizationMethod} <: DeterministicSamplingAlgorithm
    R::RM = NoRand()
end

GridSample(rng::AbstractRNG) = GridSample(Shift(; rng))

function sample(n::Integer, d::Integer, S::GridSample, T = Float64)
    _check_sequence(n)
    d > 0 || throw(ArgumentError("GridSample needs at least one dimension, got d = $d"))
    cells = grid_cells(n, d)
    centers = [cell_center(T, cell, cells) for cell in 0:(cells - 1)]
    points = Matrix{eltype(centers)}(undef, d, cells^d)
    for axis in 1:d
        # Axis `axis` reads digit `axis` of the point index in base `cells`.
        reshape(view(points, axis, :), cells^(axis - 1), cells, :) .= reshape(centers, 1, :, 1)
    end
    return randomize(points, S.R)
end

"""
    grid_cells(n, d) -> Int

Return the number `m` of cells per axis of a grid of `n = m^d` points.
Throw an `ArgumentError` that names the nearest valid sizes when `n` is not a `d`-th power.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.grid_cells(64, 3)
4
```
"""
function grid_cells(n::Integer, d::Integer)
    # The float root is near `m`; the exact checks correct it.
    cells = max(big(1), round(BigInt, Float64(n)^(1 / d)))
    while cells^d > n
        cells -= 1
    end
    while (cells + 1)^d <= n
        cells += 1
    end
    cells^d == n || throw(ArgumentError("GridSample needs n = m^d points: with d = $d, use $(cells^d) or $((cells + 1)^d) points, not $n"))
    return Int(cells)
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

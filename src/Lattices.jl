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

"""
    _lattice_generator(d::Integer) -> (generator::Vector{UInt32}, max_points::Int64)

Return the exported LatticeRules.jl generating vector for `d` dimensions and the number of points it supports.
`LatticeRuleSample` reads its first `d` entries.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo._lattice_generator(3)[2]
1048576
```
"""
function _lattice_generator(d::Integer)
    d > 0 || throw(ArgumentError("number of dimensions d must be larger than 0"))
    d ≤ 250 && return LatticeRules.CKN_250_20, Int64(2)^20
    d ≤ length(LatticeRules.K_3600_32) || throw(ArgumentError("LatticeRuleSample supports at most $(length(LatticeRules.K_3600_32)) dimensions, but $d were requested"))
    return LatticeRules.K_3600_32, Int64(typemax(UInt32)) + one(Int64)
end

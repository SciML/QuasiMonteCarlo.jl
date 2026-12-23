"""
    LatinSupercubeSample(groups::Pair{<:Integer, <:SamplingAlgorithm}...; rng = Random.TaskLocalRNG()) <: RandomSamplingAlgorithm

Latin supercube sampling (Owen 1998) splits the coordinates into groups and samples each group with its own sampler.

# Arguments

- `groups`: One `dimensions => sampler` pair per group, in coordinate order.
  `dimensions` is the positive number of coordinates of the group.
  `sampler` gives the points of the group, usually a randomized quasi-Monte Carlo sampler.

# Keywords

- `rng::AbstractRNG = Random.TaskLocalRNG()`: Random-number generator for the run order of each group.

# Sampling

`sample(n, d, sampler)` needs `d` equal to the sum of the group dimensions.
For each group in turn, it draws `n` points from the group's sampler.
Then it puts these points in a uniform random order (the run order), drawn from `rng`.
Each group gets an independent run order.
The result stacks the coordinates of the groups in the order of `groups`.

# Properties

The run orders pair the points of different groups at random.
Thus a sum of one function per group has the same estimate as the sum of the estimates of the groups.
Each group keeps the accuracy of its own sampler for its part of such a sum.
The interactions between groups converge at the rate of plain Monte Carlo (Owen 1998).

The estimate is unbiased if each group gives points that are uniform on its unit cube.
A randomized quasi-Monte Carlo sampler, `LatinHypercubeSample` and `RandomSample` give such points.
A deterministic sampler with `R = NoRand()` does not.

# Independent groups

The groups must use independent randomizations.
Give each group its own random-number generator, or let groups share one generator object.
Two generators with the same seed can give the same randomization to two groups.
Then the two groups are dependent, and the estimate is biased.

`rng` draws only the run orders.
Each group sampler draws its points from its own random-number generator.
Seed all of them for a reproducible sample.

# Padding

Owen's padding is a special case: quasi-Monte Carlo on the first coordinates and Latin hypercube or plain Monte Carlo sampling on the others.
A random run order of a Latin hypercube or Monte Carlo sample has the same distribution as the sample itself.

# Throws

- `ArgumentError`: if `groups` is empty or a group has fewer than one dimension.
- `DimensionMismatch`: from `sample`, if `d` differs from the sum of the group dimensions.

# Examples

Four groups of 32 dimensions, each with its own scrambled Sobol sequence:

```jldoctest
julia> using QuasiMonteCarlo, Random

julia> groups = [32 => SobolSample(R = OwenScramble(base = 2, rng = Xoshiro(k))) for k in 1:4];

julia> points = sample(256, 128, LatinSupercubeSample(groups...; rng = Xoshiro(0)));

julia> size(points)
(128, 256)
```

Padding: a scrambled Sobol sequence on 4 dimensions and a Latin hypercube on 96 more.

```jldoctest
julia> using QuasiMonteCarlo, Random

julia> sobol = SobolSample(R = OwenScramble(base = 2, rng = Xoshiro(1)));

julia> padded = LatinSupercubeSample(4 => sobol, 96 => LatinHypercubeSample(Xoshiro(2)); rng = Xoshiro(3));

julia> size(sample(256, 100, padded))
(100, 256)
```

Each group holds the points of its sampler in a new order:

```jldoctest
julia> using QuasiMonteCarlo, Random

julia> points = sample(8, 2, LatinSupercubeSample(1 => SobolSample(), 1 => SobolSample(); rng = Xoshiro(4)));

julia> sort(points[1, :]) == sort(points[2, :]) == sort(vec(sample(8, 1, SobolSample())))
true
```

References: Owen, A. B. (1998). Latin supercube sampling for very high-dimensional simulations. ACM Transactions on Modeling and Computer Simulation, 8(1), 71-102. https://doi.org/10.1145/272991.273010
"""
struct LatinSupercubeSample{G <: Tuple, R <: AbstractRNG} <: RandomSamplingAlgorithm
    groups::G
    rng::R
    function LatinSupercubeSample(
            groups::Pair{<:Integer, <:SamplingAlgorithm}...; rng::AbstractRNG = Random.TaskLocalRNG()
        )
        isempty(groups) && throw(ArgumentError("LatinSupercubeSample needs at least one group"))
        for (dimensions, _) in groups
            dimensions >= 1 || throw(ArgumentError("each group of LatinSupercubeSample needs at least one dimension, got $dimensions"))
        end
        named_groups = map(((dimensions, sampler),) -> (; dimensions = Int(dimensions), sampler), groups)
        return new{typeof(named_groups), typeof(rng)}(named_groups, rng)
    end
end

function sample(n::Integer, d::Integer, S::LatinSupercubeSample, T = Float64)
    _check_sequence(n)
    group_dimensions = sum(group.dimensions for group in S.groups)
    group_dimensions == d || throw(DimensionMismatch("the groups of LatinSupercubeSample have $group_dimensions dimensions in all, but d = $d"))

    points = Matrix{T}(undef, d, n)
    last_row = 0
    for group in S.groups
        rows = (last_row + 1):(last_row + group.dimensions)
        # A van der Corput sampler gives a vector, so read every group as a matrix.
        group_points = reshape(sample(n, group.dimensions, group.sampler, T), group.dimensions, n)
        points[rows, :] = view(group_points, :, randperm(S.rng, n))
        last_row = last(rows)
    end
    return points
end

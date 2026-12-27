"""
    RandomizedHaltonSample(; rng = Random.TaskLocalRNG()) <: RandomSamplingAlgorithm

Create a randomized Halton sequence by independently permuting the radical
inverse digits in each dimension.

# Fields

- `rng::AbstractRNG = Random.TaskLocalRNG()`: Random-number generator used for
  the digit permutations.

# Examples

```jldoctest
julia> using QuasiMonteCarlo, Random

julia> points = sample(8, 2, RandomizedHaltonSample(rng = MersenneTwister(42)));

julia> size(points)
(2, 8)
```

References:
Owen, A. (2017). *A randomized Halton algorithm in R*. https://doi.org/10.48550/arXiv.1706.02808
"""
Base.@kwdef @concrete struct RandomizedHaltonSample <: RandomSamplingAlgorithm
    rng::AbstractRNG = Random.TaskLocalRNG()
end

function sample(n::Integer, d::Integer, S::RandomizedHaltonSample, T = Float64)
    _check_sequence(n)
    bases = nextprimes(one(n), d)
    halton_seq = Matrix{T}(undef, d, n)
    isempty(bases) && return halton_seq

    remaining = Vector{Int}(undef, n)
    sums = Vector{Float64}(undef, n)
    for i in 1:d
        halton_seq[i, :] = randradinv!(sums, remaining, S.rng, bases[i])
    end
    return halton_seq
end

function randradinv!(sums::Vector{Float64}, remaining::Vector{Int}, rng::AbstractRNG, b::Int)
    indices = eachindex(remaining, sums)
    remaining .= indices
    fill!(sums, 0.0)
    b2r = 1 / b

    while (1 - b2r < 1)
        perm = shuffle(rng, 1:b)
        @inbounds for j in indices
            q, digit = divrem(remaining[j], b)
            sums[j] += (perm[digit + 1] - 1) * b2r
            remaining[j] = q
        end
        b2r = b2r / b
    end
    return sums
end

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
"""
Base.@kwdef @concrete struct SobolSample <: DeterministicSamplingAlgorithm
    R::RandomizationMethod = NoRand()
end

function sample(n::Integer, d::Integer, S::SobolSample, T = Float64)
    if n < 0
        throw(ArgumentError("number of samples must be non-negative"))
    end
    check_scramble(S, d, S.R)

    n == 0 && return Matrix{T}(undef, d, 0)
    seq = Matrix{unscrambled_type(T, S.R)}(undef, d, n)

    # Use function barrier since `Sobol.SobolSeq(d)` can't be inferred
    return _sample!(seq, Sobol.SobolSeq(d), S.R, T)
end

function _sample!(seq::AbstractMatrix, s::Sobol.SobolSeq, R::RandomizationMethod, ::Type{T}) where {T}
    n = size(seq, 2)
    skip(s, n)
    for x in eachcol(seq)
        Sobol.next!(s, x)
    end
    return randomize_as(T, seq, R)
end

"""
    HaltonSample(R::RandomizationMethod = NoRand()) <: DeterministicSamplingAlgorithm

Create a Halton sequence using successive prime bases.

# Fields

- `R::RandomizationMethod = NoRand()`: Randomization applied to the sequence.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> points = sample(8, 2, HaltonSample());

julia> size(points)
(2, 8)
```
"""
Base.@kwdef @concrete struct HaltonSample <: DeterministicSamplingAlgorithm
    R::RandomizationMethod = NoRand()
end

@views function sample(n::I, d::I, S::HaltonSample, T::Type = Float64) where {I <: Integer}
    check_scramble(S, d, S.R)
    bases = nextprimes(one(n), d)
    n_digits = I.(_index_digits.(n, bases))
    λ = n .÷ bases .^ n_digits
    W = unscrambled_type(T, S.R)
    halton_seq = Matrix{W}(undef, d, n)
    for i in axes(halton_seq, 1)
        halton_seq[i, :] .= _vdc(λ[i], n_digits[i], bases[i], W; n)
    end
    return randomize_as(T, halton_seq, S.R)
end

# @fastmath @views function vdc(n::I, base::Vector{I}, F=Float64) where I <: Integer
#     n_digits = ceil(Int, log2(n))
#     halton = zeros(F, n, length(base))
#     inv_base = inv.(base)
#     dgs = zeros(I, n_digits)
#     # offset required to place sample in center of interval
#     offset = inv(2n)
#     for sample_idx in eachindex(halton)
#         # increment digit counter by 1
#         _base_sum!(dgs, base)
#         halton[sample_idx, :] .= (evalpoly.(inv_base, dgs) + offset) * inv_base
#     end
#     return halton
# end

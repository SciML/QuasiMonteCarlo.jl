"""
    VanDerCorputSample(base::Integer, R::RandomizationMethod = NoRand()) <: DeterministicSamplingAlgorithm

The van der Corput sequence, also called the radical inverse sequence, is a one-dimensional
low-discrepancy sequence that recursively splits the unit interval into equally-sized
pieces before inserting one sample in each interval.

For example, in base 2, the sequence starts by inserting one point in each half of the unit
interval in the first pass (the first 2 samples); then one sample in each quarter, then each
eighth, and so on. This creates a well-stratified sample, so long as the number of samples
is a multiple of a power of the base.
The one-dimensional result is returned as a vector of length `n`.

# Fields

- `base::Integer`: Base used for the radical-inverse expansion.
- `R::RandomizationMethod = NoRand()`: Randomization applied to the sequence.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> points = sample(8, 1, VanDerCorputSample(base = 2));

julia> size(points)
(8,)
```
"""
Base.@kwdef @concrete struct VanDerCorputSample{I <: Integer} <:
    DeterministicSamplingAlgorithm
    base::I
    R::RandomizationMethod = NoRand()
end

function sample(n::Integer, d::Integer, S::VanDerCorputSample, T::Type = Float64)
    @assert d == 1 "Van der Corput sequence only supports 1D sampling"
    @assert n > 0 ZERO_SAMPLES_MESSAGE
    check_scramble(S, d, S.R)
    base = S.base
    log_n = log(base, n)
    t = floor(Int, log_n)
    n_digits = _index_digits(n, base)
    λ = n ÷ (base^t)
    # Randomize the points as one coordinate of n points, then return them as a vector.
    points = _vdc(promote(λ, n_digits, base)..., unscrambled_type(T, S.R); n)
    return vec(randomize_as(T, reshape(points, 1, n), S.R))
end

"""
    _vdc(λ::Integer, n_digits::Integer, base::Integer, F=Float64)
    _vdc(n::Integer, base::Integer, F=Float64)

Generate a Van der Corput sequence of length `n=λ*base^n_digits` in the given base, where
`λ` is the number of samples per subinterval, and `base^n_digits` is the number of subintervals.

Note that `λ` must be smaller than `base` for the sequence to be well-stratified.
"""
function _vdc(n::I, base::I, F = Float64) where {I <: Integer}
    return _vdc(one(n), I(log(base, n)), base, F; n)
end
@fastmath @views function _vdc(
        λ::I, n_digits::I, base::I, F = Float64;
        n = λ * base^n_digits
    ) where {I <: Integer}
    sequence = zeros(F, n)
    inv_base = convert(F, inv(base))
    dgs = fill(base - 1, n_digits)
    # offset required to place samples in center of interval
    offset = convert(F, inv(2n))
    for sample_idx in eachindex(sequence)
        # increment digit counter by 1
        _base_sum!(dgs, base)
        sequence[sample_idx] = evalpoly(inv_base, dgs) * inv_base + offset
    end
    return sequence
end

"""
    _index_digits(n, base)

The number of base-`base` digits of the largest index `n - 1` of `n ≥ 1` points, at least 1.
Integer arithmetic keeps it exact where `ceil(log(base, n))` rounds, as at `n = 5^3`.

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo._index_digits.((1, 8, 9, 125), (2, 2, 2, 5))
(1, 3, 4, 3)
```
"""
function _index_digits(n::Integer, base::Integer)
    _check_sequence(n)
    return ndigits(n - 1; base)
end

@fastmath @views function _base_sum!(dgs::AbstractVector, base::Integer)
    @label start # for recursion
    dgs[1] = one(eltype(dgs)) + dgs[1]
    if dgs[1] == base
        dgs[1] = zero(eltype(dgs))
        if length(dgs) ≠ 1  # ignore overflows
            dgs = dgs[2:end]
            @goto start  # recursive call
        end
    end
    return parent(dgs)
end

# upper-triangular Pascal matrix--needed to generate Faure points
function pascal_mat(dimension::I, base = Inf) where {I <: Integer}
    pascal = UpperTriangular(ones(I, dimension, dimension))
    @inbounds for i in 2:dimension
        for j in 2:i
            pascal[j, i] = (pascal[j - 1, i - 1] + pascal[j, i - 1]) % base
        end
    end
    return pascal
end

# raise a Pascal matrix to a given power.
@fastmath function pascal_power!(
        result::UpperTriangular, pascal::UpperTriangular,
        power::Integer, base::Integer
    )
    @inbounds @simd for idx in eachindex(pascal)
        i, j = Tuple(idx)
        i ≤ j ? (result[idx] = powermod(power, j - i, base) * pascal[idx]) : result[idx]
    end
    return result
end

"""
    FaureSample(R::RandomizationMethod = NoRand()) <: DeterministicSamplingAlgorithm

A Faure low-discrepancy sequence in the prime base determined by the sample
dimension.

# Fields

- `R::RandomizationMethod = NoRand()`: Randomization applied after the
  deterministic Faure points are generated.

Faure-distributed samples cover all dimensions evenly, using the same set of points for all
variables, up to ordering.

When scrambled, randomized Faure sequences provide worst-case guarantees that variance will
be at most `exp(1) ≈ 2.718` times greater than for a purely Monte Carlo integral. However,
they are much less efficient than the Sobol sequence at integrating functions with low
effective dimension (functions where the first few inputs dominate the evaluation).

The Faure sequence in dimension `s` forms a `(0, s)`-sequence with base `b = nextprime(s)`.
Its first `n` points lie in cells of width `1 / N`, with `N = nextpow(b, n)`. Each coordinate
is the center of its cell. With `R = NoRand()`, the default floating-point samples are
strictly inside `(0, 1)`. Randomization is applied to the centered points.

The output type `T` converts each center as `QuasiMonteCarlo.cell_center` does. Float types
and complex float types work. An integer type, or a rational type whose integer type cannot
hold a reduced center denominator (at most `2N`), throws an `ArgumentError`, because it
cannot hold the centers.

A Faure sequence must have a supported length of `k * base^s` with an integer
`k` satisfying `1 ≤ k < base`.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> points = sample(8, 2, FaureSample());

julia> size(points)
(2, 8)
```

References:
Faure, H. (1982). Discrépance de suites associées à un système de numération (en dimension s). *Acta Arith.*, 41, 337-351.
Owen, A. B. (1997). Monte Carlo variance of scrambled net quadrature. *SIAM Journal on Numerical Analysis*, 34(5), 1884-1910.
"""
Base.@kwdef struct FaureSample <: DeterministicSamplingAlgorithm
    R::RandomizationMethod = NoRand()
end

@fastmath function sample(
        n::Integer, dimension::Integer, S::FaureSample, T = Float64;
        skipchecks = false
    )
    _check_sequence(n)
    check_scramble(S, dimension, S.R)
    base = nextprime(dimension)
    n_digits = _index_digits(n, base)
    power = n_digits - 1

    if !skipchecks && (n % prevpow(base, n) ≠ 0)
        n -= (n % base^power)
        throw(
            ArgumentError(
                "Invalid sample size: Faure sequences must be multiples of `base^power`. " *
                    "Try $n or $(n + base^power) instead."
            )
        )
    end

    return randomize(_faure_samples(n, n_digits, dimension, T), S.R)
end

@views function _faure_samples(
        n_samples::I, n_digits::I, dimension::I,
        ::Type{F} = Float64
    ) where {I <: Integer, F}
    base = nextprime(dimension)
    # A point lies in one of `nextpow(base, n)` cells. One point has index 0 in the single cell [0, 1).
    cells = nextpow(base, n_samples)

    # Upper triangular Pascal matrix
    pascal = pascal_mat(n_digits, base)
    # we multiply by powers of a Pascal matrix to generate it. preallocating:
    permutation = similar(pascal)
    # preallocate space for Faure points and a vector of digits
    faure = zeros(F, dimension, n_samples)
    digit_counter = zeros(I, n_digits)
    dgs = copy(digit_counter)
    for dim_idx in 1:dimension
        digit_counter .= base - 1
        dim_idx == 1 || pascal_power!(permutation, pascal, dim_idx - 1, base)
        # each dimension of a Faure sequence is a permuted van der Corput (vdc) sequence
        vdc = faure[dim_idx, :]
        for sample_idx in eachindex(vdc)
            # increment digit counter by 1
            _base_sum!(digit_counter, base)
            dgs .= digit_counter
            # permute later dimensions using powers of a Pascal matrix
            if dim_idx ≠ 1
                dgs .= (permutation * dgs) .% base
            end
            # `dgs[1]` is the leading digit of the point, so the digits read as its exact cell index.
            index = zero(I)
            for digit in dgs
                index = index * base + digit
            end
            vdc[sample_idx] = cell_center(F, index, cells)
        end
    end
    return faure
end

# @fastmath @views function _base_sum!(dgs::AbstractVector, base::Integer)
#     dgs[1] = one(eltype(dgs)) + dgs[1]
#     if dgs[1] == base
#         dgs[1] = zero(eltype(dgs))
#         if length(dgs) ≠ 1  # ignore overflows
#             _base_sum!(dgs[2:end], base)
#         end
#     end
# end

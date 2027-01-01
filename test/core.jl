using QuasiMonteCarlo
using Test

using Statistics, LinearAlgebra, StatsBase, Random
using Primes, Combinatorics, Distributions, IntervalArithmetic
using HypothesisTests

# struct InertSampler <: Random.AbstractRNG end
# InertSampler(args...; kwargs...) = InertSampler()
# Random.rand(::InertSampler, ::Type{T}) where {T} = zero(T)
# Random.rand(::InertSampler) = 0
# Random.shuffle!(::InertSampler, arg::AbstractArray) = arg

@views function embiggen!(a::Vector{T}, new_len::Integer, pad::T) where {T}
    old_len = length(a)
    @assert new_len ≥ old_len "Can't embiggen something smaller"
    if new_len == old_len
        return a
    elseif new_len == old_len + 1
        push!(a, pad)
        return a
    else
        append!(a, fill(pad, new_len - old_len))
        return a
    end
end

####################
### T, pad, S NETS ###
####################

"""
    istmsnet(net::AbstractMatrix{T}; λ::I, t::I, m::I, d::I, base::I) where {I <: Integer, T <: Real}

Test if a point set `net` (`dim×n`) is a `(λ,t,m,s)`-net in base `b`.

`(λ,t,m,s)`-nets have strict equidistribution properties making them good QMC sequences.
Their definition and properties can be found in the book [Monte Carlo theory, methods, and examples](https://artowen.su.domains/mc/qmcstuff.pdf) by Art B. Owen.
See Definition 15.7 and for properties see Chapter 15 to 17.

The test is exact if the element of `net` are of type `Rational`. Indeed, in that case, one can exactly deal with points at the edge of intervals of the form [a,b)ᵈ.
The conversion `Float` to `Rational` is usually possible with usual nets, e.g., Sobol, Faure (may require `Rational{BigInt}.(net)`).
"""
function istmsnet(
        net::AbstractMatrix{T}; λ::I, t::I, m::I, s::I,
        base::I
    ) where {I <: Integer, T <: Real}
    @assert size(net, 2) == λ * (base^m) "Number of points must be as size(net, 2) = $(size(net, 2)) == λ * (base^m) = $(λ * (base^m))"
    @assert size(net, 1) == s "Dimension must be as size(net, 2) = $(size(net, 2)) == s = $s"
    @assert all(0 .≤ net .< 1) "All points must be in [0,1)"

    # The elementary boxes are products of the 1D pieces of `mince(interval(0, 1), divisions)`, which
    # tile [0,1) as [left end, next left end), so a coordinate lies in the last piece whose left end is
    # ≤ it. Binning each point once costs O(n s log n) per direction instead of O(n × #boxes).
    for stepsize in multiexponents(s, m - t)
        divisions = base .^ stepsize
        left_ends = [inf.(mince(interval(zero(T), one(T)), k)) for k in divisions]
        counts = zeros(Int, prod(divisions))
        for point in eachcol(net)
            box, stride = 1, 1  # column-major linear index of the box holding `point`
            for (ends, x) in zip(left_ends, point)
                box += (searchsortedlast(ends, x; lt = <) - 1) * stride
                stride *= length(ends)
            end
            counts[box] += 1
        end
        if !all(==(λ * base^t), counts)
            println("Errors in direction k = $stepsize")
            return false
        end
    end
    return true
end

rng = MersenneTwister(1776)

#1D
lb = 0.0
ub = 1.0
n = 8
d = 1

for point_constructor in [
        FaureSample(),
        GridSample(),
        HaltonSample(),
        KroneckerSample(),
        LatinHypercubeSample(),
        LatticeRuleSample(),
        RandomSample(),
        SobolSample(),
    ]
    @show point_constructor
    s = QuasiMonteCarlo.sample(n, lb, ub, point_constructor)
    @test all(all(x .<= ub) for x in eachcol(s))
    @test all(all(x .>= lb) for x in eachcol(s))
    @test isa(s, Matrix) == true
    @test size(s) == (d, n)
end

for (sampler, d) in Iterators.product([Cauchy(), Normal(0, 4)], 1:3)
    @show sampler
    s = QuasiMonteCarlo.sample(n, d, sampler)
    @test s isa Matrix
    @test size(s) == (d, n)
end

@testset "1D" begin
    # @testset "SectionSample" begin
    #     constrained_val = 1.0
    #     point_constructor = SectionSample([NaN64], RandomSample())
    #     s = QuasiMonteCarlo.sample(n, lb, ub, point_constructor)
    #     @test s isa Vector{Float64}
    #     @test length(s) == n
    #     @test all(x -> lb ≤ x ≤ ub, s)
    #     @test !all(==(constrained_val), s)
    #     @test QuasiMonteCarlo.free_dimensions(point_constructor) == [1]
    #     @test QuasiMonteCarlo.fixed_dimensions(point_constructor) == Int[]

    #     point_constructor = SectionSample([constrained_val], RandomSample())
    #     s = QuasiMonteCarlo.sample(n, lb, ub, point_constructor)
    #     @test s isa Vector{Float64} && length(s) == n && all(x -> lb ≤ x ≤ ub, s)
    #     @test all(==(constrained_val), s)
    #     @test QuasiMonteCarlo.free_dimensions(point_constructor) == Int[]
    #     @test QuasiMonteCarlo.fixed_dimensions(point_constructor) == [1]

    #     #n = 0
    #     @test_throws QuasiMonteCarlo.ZeroSamplesError QuasiMonteCarlo.sample(0, lb, ub,
    #                                                                          point_constructor)
    # end
end

#ND
@testset "GridSample" begin
    # A full grid holds each cell center once, with the first axis changing fastest.
    for (cells, d) in ((10, 1), (8, 2), (3, 3), (2, 5))
        # Range division interpolates, so it can miss the correctly rounded center by an ulp.
        centers = [(2cell + 1) / 2cells for cell in 0:(cells - 1)]
        expected = [centers[digits(j; base = cells, pad = d)[axis] + 1] for axis in 1:d, j in 0:(cells^d - 1)]
        @test QuasiMonteCarlo.sample(cells^d, d, GridSample()) == expected
    end
    @test QuasiMonteCarlo.sample(1, 3, GridSample()) == fill(0.5, 3, 1)
    @test QuasiMonteCarlo.sample(true, 2, GridSample()) == fill(0.5, 2, 1)
    # Other sizes name the nearest grids.
    @test_throws ArgumentError("GridSample needs n = m^d points: with d = 2, use 4 or 9 points, not 5") QuasiMonteCarlo.sample(5, 2, GridSample())
    @test_throws ArgumentError("GridSample needs n = m^d points: with d = 70, use 1 or $(big(2)^70) points, not 3") QuasiMonteCarlo.sample(3, 70, GridSample())
    @test_throws ArgumentError QuasiMonteCarlo.sample(4, 0, GridSample())
    # The float root misses the exact count at these sizes.
    @test QuasiMonteCarlo.grid_cells(Int64(10)^18, 3) == 10^6
    @test_throws ArgumentError QuasiMonteCarlo.grid_cells(Int64(10)^18 + 1, 3)
    @test QuasiMonteCarlo.grid_cells(Int64(3)^38, 2) == 3^19
    @test_throws ArgumentError QuasiMonteCarlo.grid_cells(Int64(3)^38 - 1, 2)
    # Each float type gets distinct centers inside (0, 1); Rational types get them exactly.
    for T in (Float64, Float32, Float16, BigFloat)
        points = QuasiMonteCarlo.sample(125, 3, GridSample(), T)
        @test eltype(points) == T && all(0 .< points .< 1)
    end
    @test allunique(QuasiMonteCarlo.sample(2048, 1, GridSample(), Float16))
    @test QuasiMonteCarlo.sample(4, 1, GridSample(), Rational{Int32}) == [1 // 8 3 // 8 5 // 8 7 // 8]
    @test_throws ArgumentError QuasiMonteCarlo.sample(4, 1, GridSample(), Int)
    # 64 cells need the denominator 128, which Int8 cannot hold.
    @test_throws ArgumentError QuasiMonteCarlo.sample(64, 1, GridSample(), Rational{Int8})
    # A complex type takes each center in its real type, with a zero imaginary part.
    points = QuasiMonteCarlo.sample(4, 2, GridSample(), ComplexF64)
    @test eltype(points) == ComplexF64
    @test real.(points) == QuasiMonteCarlo.sample(4, 2, GridSample())
    @test all(iszero ∘ imag, points)
    # Scaling a full grid keeps its exact mean and variance.
    lb, ub = [-1.0, 10.0], [3.0, 12.0]
    s = QuasiMonteCarlo.sample(64, lb, ub, GridSample())
    @test vec(mean(s; dims = 2)) ≈ (lb .+ ub) ./ 2
    @test vec(var(s; corrected = false, dims = 2)) ≈ (ub .- lb) .^ 2 .* (1 - 1 / 64) ./ 12
end

"""
    circular_distance(x)

Return the distance from `x` to the nearest integer, so that 1 and 0 agree on the circle.
"""
circular_distance(x) = abs(x - round(x))

@testset "GridSample shifts the whole grid" begin
    grid = QuasiMonteCarlo.sample(9, 2, GridSample())
    shifted = QuasiMonteCarlo.sample(9, 2, GridSample(Xoshiro(1776)))
    @test all(circular_distance.(shifted .- grid .- rand(Xoshiro(1776), 2)) .< 1.0e-12)
    @test GridSample(Xoshiro(1)) isa GridSample{<:Shift}
    @test QuasiMonteCarlo.sample(9, 2, GridSample(Shift(rng = Xoshiro(1776)))) == shifted
    @test QuasiMonteCarlo.sample(9, 2, GridSample(R = Shift(rng = Xoshiro(1776)))) == shifted
    # Each shifted point is uniform, so the shifted-grid mean of x1 * x2^2 estimates 1/6 without bias.
    rng = Xoshiro(7)
    estimates = [mean(prod, eachcol(QuasiMonteCarlo.sample(16, 2, GridSample(rng)) .^ [1, 2])) for _ in 1:4000]
    @test abs(mean(estimates) - 1 / 6) < 4 * std(estimates) / sqrt(length(estimates))
    # Design matrices shift each copy of the grid by its own vector.
    for matrices in (
            collect(DesignMatrix(9, 2, GridSample(), Shift(rng = Xoshiro(3)), 2)),
            QuasiMonteCarlo.generate_design_matrices(9, 2, GridSample(Xoshiro(3)), 2),
        )
        @test length(matrices) == 2 && all(==((2, 9)) ∘ size, matrices)
        @test all(all(circular_distance.(M .- M[:, 1] .- (grid .- grid[:, 1])) .< 1.0e-12) for M in matrices)
        @test matrices[1] != matrices[2]
    end
    @test_throws ArgumentError QuasiMonteCarlo.generate_design_matrices(9, 2, GridSample(), 2)
    # Integer bounds give float design matrices, as they give float samples.
    for sampler in (GridSample(Xoshiro(3)), SobolSample(R = Shift(rng = Xoshiro(3))))
        matrices = QuasiMonteCarlo.generate_design_matrices(16, [0, 0], [1, 1], sampler, 2)
        @test all(M -> M isa Matrix{Float64} && size(M) == (2, 16), matrices)
    end
end

@testset "RandomSample" begin
    lb = [0.0, 0.0]
    ub = [1.0, 1.0]
    n = 20_000
    d = length(lb)

    s = QuasiMonteCarlo.sample(n, lb, ub, RandomSample(rng))
    @test size(s) == (d, n)

    μ = mean(s; dims = 2)
    variance = var(s; dims = 2)
    for i in eachindex(μ)
        @test μ[i] ≈ 0.5 atol = 2 / sqrt(n)
        @test variance[i] ≈ 1 / 12 rtol = 2 / sqrt(n)
    end
    @test pvalue(SignedRankTest(eachrow(s)...)) > 0.0001
end

@testset "LHS" begin
    lb = [0.0, 0.0]
    ub = [1.0, 1.0]
    d = length(lb)
    n = 20_000

    s = QuasiMonteCarlo.sample(n, lb, ub, LatinHypercubeSample(rng))
    @test size(s) == (d, n)

    μ = mean(s; dims = 2)
    variance = var(s; dims = 2)
    for i in eachindex(μ)
        @test μ[i] ≈ 0.5 atol = 2 / sqrt(n)
        @test variance[i] ≈ 1 / 12 rtol = 2 / sqrt(n)
    end
    @test pvalue(SignedRankTest(eachrow(s)...)) > 0.0001

    # A LHS is a scrambled `(λ=1, t=0, m=1, s=d)`-net in base `n`
    # See Cororollary 17.1 of [Monte Carlo theory, methods, and examples](https://artowen.su.domains/mc/qmcstuff.pdf).
    @test istmsnet(s, λ = 1, t = 0, m = 1, s = d, base = n)
end

@testset "Van der Corput Sequence" begin
    lb = 0
    ub = 1
    for base in [2, 3, 4]
        n = base^4
        s = QuasiMonteCarlo.sample(n, lb, ub, VanDerCorputSample(base, NoRand()))
        @test all(diff(sort(s)) .≈ 1 / n)
        @test all(s .≥ lb)
        @test all(s .≤ ub)
        @test 1 - maximum(s) ≈ minimum(s)
        @test minimum(s) ≈ inv(2n)
        @test mean(s) ≈ 0.5
        @test var(s; corrected = false) ≈ 1 / 12 rtol = 2 / sqrt(n)
    end
end

@testset "Van der Corput Sequence with a randomization" begin
    base, n = 3, 27
    plain = QuasiMonteCarlo.sample(n, 1, VanDerCorputSample(; base))
    randomizations = (
        Shift(rng = Xoshiro(1)), DigitalShift(; base, rng = Xoshiro(1)),
        OwenScramble(; base, rng = Xoshiro(1)), MatousekScramble(; base, rng = Xoshiro(1)),
    )
    for R in randomizations
        s = QuasiMonteCarlo.sample(n, 1, VanDerCorputSample(; base, R))
        @test s isa Vector{Float64} && length(s) == n
        # One randomization for all points keeps one point in each cell of width 1/n.
        @test sort(floor.(Int, n .* s)) == 0:(n - 1)
        @test s != plain
        # The iterators give 1 × n matrices with the same property.
        sampler = VanDerCorputSample(; base, R)
        for matrices in (collect(DesignMatrix(n, 1, sampler, 2)), QuasiMonteCarlo.generate_design_matrices(n, 1, sampler, 2))
            @test all(size(matrix) == (1, n) && sort(floor.(Int, n .* vec(matrix))) == 0:(n - 1) for matrix in matrices)
            @test allunique(matrices)
        end
    end
end

@testset "Every sampler rejects fewer than one point with a DomainError" begin
    samplers = (
        SobolSample(), HaltonSample(), FaureSample(), LatticeRuleSample(), GridSample(), RandomSample(),
        LatinHypercubeSample(), KroneckerSample(), GoldenSample(), QuasiMonteCarlo.RandomizedHaltonSample(),
    )
    for n in (0, -1)
        error = DomainError(n, QuasiMonteCarlo.ZERO_SAMPLES_MESSAGE)
        for sampler in samplers
            @test_throws error QuasiMonteCarlo.sample(n, 2, sampler)
            @test_throws error QuasiMonteCarlo.sample(n, [0.0, 0.0], [1.0, 1.0], sampler)
        end
        @test_throws error QuasiMonteCarlo.sample(n, 1, VanDerCorputSample(base = 2))
        @test_throws error DesignMatrix(n, 2, SobolSample(R = Shift()), 1)
        for sampler in (RandomSample(), SobolSample(R = Shift()), SobolSample())
            @test_throws error QuasiMonteCarlo.generate_design_matrices(n, 2, sampler, 0)
        end
    end
end

@testset "SobolSample" begin
    lb = [0.0, 0.0, 0.0]
    ub = [1.0, 1.0, 1.0]
    d = length(lb)
    power = 6
    base = 2
    n = base^power

    s = QuasiMonteCarlo.sample(n, lb, ub, SobolSample())
    @test s isa Matrix
    @test size(s) == (d, n)
    vdc = QuasiMonteCarlo.sample(n, 1, VanDerCorputSample(base, NoRand()))
    sort!(vdc)
    for (i, j) in combinations(1:d, 2)
        @test pvalue(SignedRankTest(s[i, :], s[j, :])) > 0.0001
    end
    @test istmsnet(s; λ = 1, t = power - d, m = power, s = d, base)
    for dim in sort.(eachrow(s))
        # all dimensions should be base-2 van der Corput
        @test dim ≈ vdc
    end
    μ = mean(s; dims = 2)
    variance = var(s; dims = 2)
    for i in eachindex(μ)
        @test μ[i] ≈ 0.5 atol = 2 / n
        @test variance[i] ≈ 1 / 12 rtol = 2 / n
    end
end

"""
    sobol_direction_integers(coefficients, starts) -> Vector{UInt32}

The direction integers `m_1, ..., m_32` of a Sobol dimension. Its primitive polynomial is
`x^s + a_1 x^(s-1) + ... + a_(s-1) x + 1` with `coefficients = [a_1, ..., a_(s-1)]`, and
`starts = [m_1, ..., m_s]`. Sobol's recurrence gives the rest:
`m_k = 2 a_1 m_(k-1) ⊻ 4 a_2 m_(k-2) ⊻ ... ⊻ 2^s m_(k-s) ⊻ m_(k-s)`.
"""
function sobol_direction_integers(coefficients::Vector{Int}, starts::Vector{Int})
    m, s = UInt32.(starts), length(starts)
    for k in (s + 1):32
        next = m[k - s] ⊻ (m[k - s] << s)
        for (i, a) in enumerate(coefficients)
            next ⊻= UInt32(a) * (m[k - i] << i)
        end
        push!(m, next)
    end
    return m
end

"""
    sobol_direction_words(d) -> Matrix{UInt32}

The left-aligned direction words of the first `d ≤ 5` dimensions of the Sobol sequence, as
generating matrices for `DigitalNetSample`. Entry `[j, k]` is `m_k << (32 - k)`, where
`m_k < 2^k` is direction integer `k` of dimension `j`. Dimension 1 has `m_k = 1`. The
polynomials and starting values of dimensions 2 to 5 are those of Joe and Kuo (2008).
"""
function sobol_direction_words(d::Integer)
    polynomials = [
        ([], [1]),  # x + 1
        ([1], [1, 3]),  # x² + x + 1
        ([0, 1], [1, 3, 1]),  # x³ + x + 1
        ([1, 0], [1, 1, 1]),  # x³ + x² + 1
    ]
    integers = [[ones(UInt32, 32)]; [sobol_direction_integers(Int.(a), s) for (a, s) in polynomials]]
    return stack(integers[1:d]; dims = 1) .<< (32 .- (1:32)')
end

@testset "Sobol direction words" begin
    words = sobol_direction_words(5)
    @test size(words) == (5, 32)
    # Dimension 1 is the van der Corput sequence, so its generating matrix is the identity.
    @test words[1, :] == [UInt32(1) << (32 - k) for k in 1:32]
    # Dimension 2 has m_k = (1 + x)^(k - 1) over GF(2), so its generating matrix is Pascal's triangle mod 2.
    @test words[2, :] == [sum(UInt32(1) << (32 - r) for r in 1:k if isodd(binomial(k - 1, r - 1))) for k in 1:32]
    # Each direction integer is odd, so every generating matrix has a unit diagonal.
    @test all(isone((words[j, k] >> (32 - k)) & 1) for j in 1:5, k in 1:32)
    # The testset "DigitalNetSample" checks all five dimensions against the public SobolSample.
end

@testset "DigitalNetSample" begin
    d, m = 5, 8
    n = 2^m
    sobol = sobol_direction_words(d)
    net = QuasiMonteCarlo.sample(2n, d, DigitalNetSample(sobol))
    words = QuasiMonteCarlo.sample(2n, d, DigitalNetSample(sobol), UInt32)
    # SobolSample skips the first n - 1 points and runs in Gray-code order, so its n
    # points are points n, ..., 2n - 1 of the digital sequence, at the Gray-code indices.
    # This checks the direction words of all five dimensions against Sobol.jl.
    @test QuasiMonteCarlo.sample(n, d, SobolSample()) .* 2.0^32 ==
        words[:, [(k ⊻ (k >> 1)) + 1 for k in n:(2n - 1)]]
    # A float is the midpoint of the finest cell Float64 holds around its digits, so none is 0 or 1.
    @test net == words ./ 2.0^32 .+ 2.0^-54
    @test net[:, 1] == fill(2.0^-54, d)
    @test all(0 .< QuasiMonteCarlo.sample(2n, d, DigitalNetSample(sobol), Float32) .< 1)

    function stratified(points)
        # Each coordinate puts exactly one point in each interval [k, k + 1) / n.
        strata = 0:(size(points, 2) - 1)
        return all(sort(floor.(Int, row .* size(points, 2))) == strata for row in eachrow(points))
    end
    @test stratified(net[:, 1:n])
    owen = OwenScramble(base = 2, pad = 32, rng = MersenneTwister(1776))
    scrambled = QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol; R = owen))
    @test stratified(scrambled)
    @test scrambled != net[:, 1:n]

    # Float32 keeps only the bits it can hold, so an all-ones coordinate stays below 1.
    @test QuasiMonteCarlo.sample(2, 1, DigitalNetSample(fill(typemax(UInt64), 1, 1)), Float32) ==
        [2.0f0^-25 prevfloat(1.0f0)]
    @test QuasiMonteCarlo.sample(2, 1, DigitalNetSample(fill(typemax(UInt64), 1, 1))) ==
        [2.0^-54 prevfloat(1.0)]
    # `Int128` keeps `2^53` from wrapping to 0 where `Int` is `Int32`.
    @test QuasiMonteCarlo.sample(2, 1, DigitalNetSample(fill(typemax(UInt64), 1, 1)), Rational{Int128}) ==
        [1 // Int128(2)^54 (Int128(2)^53 - 1) // Int128(2)^53]

    # LatNet Builder `-O net` output for the Joe-Kuo nets, cut to 3 dimensions and 5 columns.
    latnet = """
    # Parameters for a digital net in base 2
    3    # s = 3 dimensions
    5    # k = 5,  n = 2^5 = 32 points
    31   # r = 31 binary output digits
    # Columns of gen. matrices C_1,...,C_s, one matrix per line
    1073741824 536870912 268435456 134217728 67108864
    1073741824 1610612736 1342177280 2013265920 1140850688
    1073741824 1610612736 805306368 1207959552 1946157056
    """
    # The 64-bit words of a file give the same floats as the 32-bit words of the same net.
    @test QuasiMonteCarlo.sample(32, 3, DigitalNetSample(read_digital_net(IOBuffer(latnet)))) == net[1:3, 1:32]
    # LDData's `dnet` format adds the base to the same layout.
    dnet = "# dnet\n2    # base b = 2\n" * latnet
    @test read_digital_net(IOBuffer(dnet)) == read_digital_net(IOBuffer(latnet))
    # Blank lines before the `# dnet` header keep the base out of the dimension count.
    @test size(read_digital_net(IOBuffer("\n  \n# dnet\n2\n1\n1\n1\n1\n"))) == (1, 1)
    # Points that first differ at digit 53 stay distinct in Float64, as `bits2unif` keeps them.
    pair = QuasiMonteCarlo.sample(2, 1, DigitalNetSample(fill(0x0000000000000800, 1, 1); R = DigitalShift(base = 2, pad = 53)))
    @test pair[1, 1] != pair[1, 2]
    for word in (0x0000000000000800, 0xfffffffffffff800, typemax(UInt64), zero(UInt64)), T in (Float16, Float32, Float64, BigFloat), pad in (1, 11, 24, 53, 64)
        @test QuasiMonteCarlo.decode_word(T, word, pad) == QuasiMonteCarlo.bits2unif(T, reverse(digits(word; base = 2, pad = 64))[1:pad], 2)
    end
    # The dimension check runs before an allocation of `d` words.
    @test_throws ArgumentError QuasiMonteCarlo.sample(1, 10^15, DigitalNetSample(zeros(UInt64, 1, 1)))
    @test_throws ArgumentError("only base-2 digital nets are supported, but the file has base 3") read_digital_net(IOBuffer(replace(dnet, "\n2 " => "\n3 ")))
    @test_throws ArgumentError read_digital_net(IOBuffer(replace(latnet, "3    # s" => "4    # s")))
    @test_throws ArgumentError read_digital_net(IOBuffer(replace(latnet, "5    # k" => "6    # k")))
    # A column holds at most r binary digits, and r is 1 to 64.
    @test read_digital_net(IOBuffer("1\n1\n2\n3\n")) == fill(0xc000000000000000, 1, 1)
    @test_throws ArgumentError("a column of the generating matrices has more than r = 2 binary digits") read_digital_net(IOBuffer("1\n1\n2\n4\n"))
    @test read_digital_net(IOBuffer("1\n1\n64\n$(typemax(UInt64))\n")) == fill(typemax(UInt64), 1, 1)
    @test_throws ArgumentError read_digital_net(IOBuffer("1\n1\n0\n0\n"))
    @test_throws ArgumentError read_digital_net(IOBuffer("1\n1\n65\n1\n"))

    @test QuasiMonteCarlo.sample(64, 2, DigitalNetSample(sobol[:, 1:6])) == net[1:2, 1:64]
    @test_throws ArgumentError QuasiMonteCarlo.sample(65, 2, DigitalNetSample(sobol[:, 1:6]))
    @test_throws ArgumentError QuasiMonteCarlo.sample(n, d + 1, DigitalNetSample(sobol))
    @test_throws ArgumentError QuasiMonteCarlo.sample(-1, d, DigitalNetSample(sobol))
end

struct SobolStorageFloat <: AbstractFloat
    value::Float64
end
Base.convert(::Type{SobolStorageFloat}, x::Float64) = SobolStorageFloat(x)
Base.one(::Type{SobolStorageFloat}) = SobolStorageFloat(1.0)

@testset "Sobol' points in a narrow float type stay below 1" begin
    points = QuasiMonteCarlo.sample(4, 1, SobolSample(), SobolStorageFloat)
    @test eltype(points) == SobolStorageFloat
    @test [x.value for x in vec(points)] == [0.375, 0.875, 0.625, 0.125]
    # Sobol' points within 2^-12 of 1 round up to 1 in Float16.
    points = QuasiMonteCarlo.sample(2048, 2, SobolSample(), Float16)
    @test eltype(points) == Float16
    @test all(<(1), points)
    @test all(>=(0), points)
    # Only points that round to 1 change: they become the largest value below 1.
    @test points == min.(Float16.(QuasiMonteCarlo.sample(2048, 2, SobolSample())), prevfloat(one(Float16)))

    # Sobol' points within 2^-25 of 1 round up to 1 in Float32.
    points = QuasiMonteCarlo.sample(2^24, 1, SobolSample(), Float32)
    @test eltype(points) == Float32
    @test all(<(1), points)
    @test all(>=(0), points)
    @test points[1, 5_592_406] == prevfloat(1.0f0)
    for pad in (1, 5, 10)
        points = QuasiMonteCarlo.sample(2048, 2, SobolSample(R = OwenScramble(base = 2, pad = pad, rng = Xoshiro(9))), Float16)
        @test all(x -> 0 <= x < 1, points)
    end
end

@testset "radical-inverse samplers count index digits exactly" begin
    # One point has one index digit, so it is the center of the unit interval.
    @test QuasiMonteCarlo.sample(1, 1, VanDerCorputSample(base = 3)) == [0.5]
    @test QuasiMonteCarlo.sample(1, 3, HaltonSample()) == fill(0.5, 3, 1)
    # Every coordinate of the one Faure point is the same offset, strictly inside the unit interval.
    one_point = only(eachcol(QuasiMonteCarlo.sample(1, 3, FaureSample())))
    @test length(one_point) == 3 && allequal(one_point) && 0 < first(one_point) < 1
    # Float `ceil(log(5, 125))` is 4. The first Faure point is its offset, which one more digit divides by the base.
    @test QuasiMonteCarlo.sample(125, 5, FaureSample())[:, 1] ≈ QuasiMonteCarlo.sample(25, 5, FaureSample())[:, 1] ./ 5
    # Float `ceil(log(5, 125))` is 4, one digit too many. Each of the 125 cells holds one point at its center.
    points = QuasiMonteCarlo.sample(125, 5, FaureSample())
    @test points[:, 1] ≈ fill(1 / 250, 5)
    @test all(sort(row) ≈ ((0:124) .+ 0.5) ./ 125 for row in eachrow(points))
    @test_throws ArgumentError QuasiMonteCarlo.sample(4, 2, VanDerCorputSample(base = 2))
    @test_throws ArgumentError QuasiMonteCarlo.sample(4, [0.0, 1.0], [1.0, 0.5], HaltonSample())
    @test_throws DimensionMismatch QuasiMonteCarlo.sample(4, [0.0], [1.0, 1.0], HaltonSample())
    @test_throws DimensionMismatch QuasiMonteCarlo.sample(4, 3, KroneckerSample([0.5, 0.25], NoRand()))
    @test_throws ArgumentError QuasiMonteCarlo.sample(4, 2, KroneckerSample([0.5, 0.25], NoRand()), Float32)
end

@testset "Faure Sample" begin
    #FaureSample()
    d = 17
    base = nextprime(d)
    power = 2
    n = 17^2
    sampler = FaureSample()
    @test_throws ArgumentError QuasiMonteCarlo.sample(d + 1, d, sampler)
    @test_throws ArgumentError QuasiMonteCarlo.sample(d^2 + 1, d, sampler)
    s = sortslices(QuasiMonteCarlo.sample(n, d, sampler); dims = 2)
    # FaureSample() generates centered boxes, unlike DiceDesign: n = base^power cells of width 1 / n.
    r = sortslices(include("shared/rfaure.jl")'; dims = 2) .+ inv(2base^power)

    @test s isa Matrix
    @test size(s) == (d, n)
    @test mean(abs, s - r) ≤ 2 / n
    @test s ≈ r

    μ = mean(s; dims = 2)
    variance = var(s; dims = 2)
    for i in eachindex(μ)
        @test μ[i] ≈ 0.5 atol = 2 / n
        @test variance[i] ≈ 1 / 12 rtol = 2 / n
    end
    for (i, j) in combinations(1:d, 2)
        @test pvalue(SignedRankTest(s[i, :], s[j, :])) > 0.0001
    end
    # test 5d stratification of first 3 primes
    power = 5
    for d in (2, 3, 5)
        base = nextprime(d)
        n = base^power
        s = QuasiMonteCarlo.sample(n, d, sampler)
        @test istmsnet(s; λ = 1, t = 0, m = power, s = d, base)
    end
    # test 2d stratification of next 3 primes
    power = 2
    for d in (7, 11, 13)
        base = nextprime(d)
        λ = 2
        n = λ * base^power
        s = QuasiMonteCarlo.sample(n, d, sampler)
        @test istmsnet(s; λ, t = 0, m = power, s = d, base)  # test 3d stratification of next 3 primes
    end
end

@testset "Faure nets put each point at the center of its cell" begin
    # Float `log(5, 125)` exceeds 3, but the offset uses exact `nextpow`, so 125 points stay centered.
    for (d, power) in ((1, 3), (3, 3), (5, 2), (5, 3), (7, 2))
        base = nextprime(d)
        n = base^power
        points = QuasiMonteCarlo.sample(n, d, FaureSample())
        # Each coordinate of a full net is a permutation of the n cell centers.
        @test all(sort(row) ≈ ((0:(n - 1)) .+ 0.5) ./ n for row in eachrow(points))
    end
    # With λ < base copies of base^power, the cells have one more digit.
    points = QuasiMonteCarlo.sample(2 * 3^2, 3, FaureSample())
    @test points .* 3^3 .- 0.5 ≈ round.(points .* 3^3 .- 0.5)
    # One point is the center of the single cell [0, 1).
    @test QuasiMonteCarlo.sample(1, 3, FaureSample()) == fill(0.5, 3, 1)
    # Exact cell indices keep a fine Float16 net distinct and inside (0, 1), where float digits round to 1.
    for d in (1, 2)
        points = QuasiMonteCarlo.sample(2048, d, FaureSample(), Float16)
        @test all(allunique, eachrow(points))
        @test all(0 .< points .< 1)
    end
    @test QuasiMonteCarlo.sample(4, 1, FaureSample(), Rational{Int32}) == [1 // 8 5 // 8 3 // 8 7 // 8]
    # A complex type takes each center in its real type, with a zero imaginary part.
    points = QuasiMonteCarlo.sample(4, 2, FaureSample(), ComplexF64)
    @test eltype(points) == ComplexF64
    @test all(iszero ∘ imag, points)
    @test all(sort(real.(row)) == [1, 3, 5, 7] ./ 8 for row in eachrow(points))
    @test_throws ArgumentError QuasiMonteCarlo.sample(4, 2, FaureSample(), Complex{Int})
    # At two bits, the center 7//18 of cell 3 of 9 lies nearer 3//8 than 1//2.
    # Each coordinate must be the two-bit value nearest its exact center.
    setprecision(BigFloat, 2) do
        points = QuasiMonteCarlo.sample(9, 3, FaureSample(), BigFloat)
        centers = QuasiMonteCarlo.sample(9, 3, FaureSample(), Rational{BigInt})
        @test centers[1, 2] == 7 // 18
        @test Rational{BigInt}(points[1, 2]) == 3 // 8
        distance(x, center) = abs(Rational{BigInt}(x) - center)
        nearest(x, center) = distance(x, center) <= min(distance(prevfloat(x), center), distance(nextfloat(x), center))
        # The center 17//18 rounds to 1, which samples exclude, so it takes the largest value below 1.
        @test all(nearest(x, c) || (x == prevfloat(one(x)) && nearest(one(x), c)) for (x, c) in zip(points, centers))
    end
end

@testset "(Randomized) Halton Sequence" begin
    d = 4
    lb = zeros(d)
    ub = ones(d)
    bases = nextprimes(1, d)
    n = prod(bases)^2
    for sample_type in [HaltonSample(), RandomizedHaltonSample()]
        s = QuasiMonteCarlo.sample(n, lb, ub, sample_type)
        @test isa(s, Matrix)
        @test size(s) == (d, n)
        sorted = reduce(vcat, sort.(eachslice(s; dims = 1))')
        each_dim = eachrow(sorted)

        # each 1d sequence should have base b stratification property
        # (property inherited from van der Corput)
        @test all(zip(each_dim, bases)) do (seq, base)
            theoretical_count = n ÷ base
            part = Iterators.partition(seq, theoretical_count)
            all(enumerate(part)) do (i, subseq)
                all(subseq) do x
                    i - 1 ≤ base * x ≤ i
                end
            end
        end
        μ = mean(s; dims = 2)
        variance = var(s; dims = 2)
        for i in eachindex(μ)
            @test μ[i] ≈ 0.5 atol = 1 / sqrt(n)
            @test variance[i] ≈ 1 / 12 rtol = 1 / sqrt(n)
        end
        for (i, j) in combinations(1:d, 2)
            @test pvalue(SignedRankTest(s[i, :], s[j, :])) > 0.0001
        end
    end
end

@testset "Float32 Halton rounding" begin
    n = 4096
    points = QuasiMonteCarlo.sample(n, zeros(Float32, 4), ones(Float32, 4), HaltonSample())
    # In base 7, index 7^3 has radical inverse (1/7)^4 before adding the offset.
    r = 1.0f0 / 7
    @test points[4, 7^3 + 1] === ((r * r) * r) * r + 1.0f0 / (2n)
end

@testset "LatticeRuleSample" begin
    #LatticeRuleSample()
    s = QuasiMonteCarlo.sample(n, lb, ub, LatticeRuleSample())
    @test isa(s, Matrix)
    @test size(s) == (d, n)
    μ = mean(s; dims = 2)
    variance = var(s; dims = 2)
    for i in eachindex(μ)
        @test μ[i] ≈ 0.5 atol = 3 / n
        @test variance[i] ≈ 1 / 12 rtol = 3 / n
    end
end

@testset "deterministic samplers never return 0 or 1" begin
    samplers = [FaureSample(), HaltonSample(), KroneckerSample(), LatticeRuleSample(), SobolSample()]
    for sampler in samplers, T in (Float64, Float32), (count, dims) in ((4, 1), (16, 2), (125, 5))
        points = QuasiMonteCarlo.sample(count, dims, sampler, T)
        @test eltype(points) == T
        @test all(0 .< points .< 1)
    end
end

@testset "LatticeRuleSample puts each point at the center of its cell" begin
    # The first lattice coordinate is the van der Corput sequence, so 8 points are the centers of 8 cells.
    @test QuasiMonteCarlo.sample(8, 1, LatticeRuleSample()) == [1 9 5 13 3 11 7 15] ./ 16
    # 37 points are the `LatticeRules.getpoint` points moved up by half a cell of width 1 / 64, the next power of 2.
    # Dimension 3 reads the 250-dimension table, and dimensions 251 and 3600 read the 3600-dimension table.
    for d in (3, 251, 3600)
        generator, max_points = QuasiMonteCarlo._lattice_generator(d)
        lattice = QuasiMonteCarlo.LatticeRules.LatticeRule32(generator, d, max_points)
        public_points = reduce(hcat, QuasiMonteCarlo.LatticeRules.getpoint.(Ref(lattice), 0:36))
        @test QuasiMonteCarlo.sample(37, d, LatticeRuleSample()) == public_points .+ 1 / 128
    end
    # The first 37 of 64 points are the same, as both lie on multiples of 1 / 64.
    @test QuasiMonteCarlo.sample(37, 3, LatticeRuleSample()) == QuasiMonteCarlo.sample(64, 3, LatticeRuleSample())[:, 1:37]
    @test_throws ArgumentError QuasiMonteCarlo.sample(4, 3601, LatticeRuleSample())
    @test QuasiMonteCarlo.sample(1, 2, LatticeRuleSample()) == fill(0.5, 2, 1)
    # Exact cell indices keep 2048 Float16 points distinct.
    points = QuasiMonteCarlo.sample(2048, 1, LatticeRuleSample(), Float16)
    @test allunique(points)
    @test all(0 .< points .< 1)
    # Types other than floats take the exact center, and integers cannot hold it.
    @test QuasiMonteCarlo.sample(4, 1, LatticeRuleSample(), Rational{Int32}) == [1 // 8 5 // 8 3 // 8 7 // 8]
    @test_throws ArgumentError("points inside (0, 1) do not fit the integer type $Int") QuasiMonteCarlo.sample(1, 1, LatticeRuleSample(), Int)
    # 64 points need the denominator 128, which Int8 cannot hold.
    @test QuasiMonteCarlo.sample(2, 1, LatticeRuleSample(), Rational{Int8}) == [1 // 4 3 // 4]
    @test_throws ArgumentError QuasiMonteCarlo.sample(64, 1, LatticeRuleSample(), Rational{Int8})
    @test QuasiMonteCarlo.sample(4, 1, LatticeRuleSample(), AbstractFloat) == [0.125 0.625 0.375 0.875]
    # A complex type takes each center in its real type, with a zero imaginary part.
    points = QuasiMonteCarlo.sample(4, 2, LatticeRuleSample(), ComplexF64)
    @test eltype(points) == ComplexF64
    @test real.(points) == QuasiMonteCarlo.sample(4, 2, LatticeRuleSample())
    @test all(iszero ∘ imag, points)
    @test all(sort(real.(row)) == [1, 3, 5, 7] ./ 8 for row in eachrow(points))
    # A float beyond the exponent range of Float64 takes the float paths at its own precision.
    setprecision(BigFloat, 2048) do
        @test QuasiMonteCarlo.sample(4, 1, LatticeRuleSample(), BigFloat) == big.([1 5 3 7]) ./ 8
    end
    @test_throws ArgumentError QuasiMonteCarlo.sample(2^20 + 1, 2, LatticeRuleSample())
    # A narrow or Boolean point count gives the points of the same `Int` count. The cell counts 128, 256 and 32768 do not fit the narrow types.
    for n in (true, Int8(65), UInt8(200), Int16(20_000))
        @test QuasiMonteCarlo.sample(n, 2, LatticeRuleSample()) == QuasiMonteCarlo.sample(Int(n), 2, LatticeRuleSample())
    end
end

@testset "cell_center" begin
    exact(x) = Rational{BigInt}(x)
    in_cell(x, index, cells) = big(index) // big(cells) <= exact(x) < (big(index) + 1) // big(cells)
    distance(x, index, cells) = abs(exact(x) - (2big(index) + 1) // 2big(cells))
    # A tie goes to the lower value, so an in-cell neighbor below must be strictly farther.
    function is_nearest_in_cell(x, index, cells)
        farther(y) = !in_cell(y, index, cells) || distance(x, index, cells) < distance(y, index, cells)
        return in_cell(x, index, cells) && farther(prevfloat(x)) && (farther(nextfloat(x)) || distance(x, index, cells) == distance(nextfloat(x), index, cells))
    end
    @test QuasiMonteCarlo.cell_center(Float64, 0, 1) == 0.5
    # Both float paths, and the edge between them at 1024 cells, give the in-cell value nearest each center.
    for cells in (1, 3, 7, 1000, 1023, 1024, 1025, 2047, 2048)
        centers = [QuasiMonteCarlo.cell_center(Float16, index, cells) for index in 0:(cells - 1)]
        @test allunique(centers)
        @test all(is_nearest_in_cell(center, index, cells) for (index, center) in zip(0:(cells - 1), centers))
    end
    # Above 2^52 Float64 cells, `index + 1/2` rounds, so the center must come from exact integers.
    # This cell holds two Float64 values, and the result must be the one nearer the center.
    index, cells = 4519285300427939, 4520128030981847
    center = QuasiMonteCarlo.cell_center(Float64, index, cells)
    @test is_nearest_in_cell(center, index, cells)
    @test count(x -> in_cell(x, index, cells), (prevfloat(center), nextfloat(center))) == 1
    rng = Xoshiro(3)
    random_cells = [(rand(rng, (Int64(2)^52):(cells - 1)), cells) for cells in rand(rng, (Int64(2)^52 + 1):(Int64(2)^53), 1000)]
    @test all(is_nearest_in_cell(QuasiMonteCarlo.cell_center(Float64, index, cells), index, cells) for (index, cells) in random_cells)
    # `bits2unif` reads 33 base-3 digits into Float64 cells of width 3^-33, which is below 2^-52.
    digit_rows = [[2; 2; rand(rng, 0:2, 38)] for _ in 1:1000]
    index_of(digits) = foldl((index, digit) -> 3index + digit, digits[1:33]; init = big(0))
    @test all(is_nearest_in_cell(QuasiMonteCarlo.bits2unif(Float64, digits, 3), index_of(digits), big(3)^33) for digits in digit_rows)
    # 2^2048 cells overflow Float64 operands; the exact quotient gives finite values inside (0, 1).
    cells = big(2)^2048
    @test QuasiMonteCarlo.cell_center(Float64, cells ÷ 2, cells) == 0.5
    @test QuasiMonteCarlo.cell_center(Float64, 0, cells) == nextfloat(0.0)
    @test QuasiMonteCarlo.cell_center(Float64, cells - 1, cells) == prevfloat(1.0)
    @test_throws DomainError QuasiMonteCarlo.nearest_in_cell(Float64, 3, 3)
    # 4096 cells are finer than Float16 above 1/2, so some cells hold no value.
    # The center of cell 2045 ties 2045/4096 and 2046/4096; only the lower one lies in the cell.
    cells = 4096
    @test QuasiMonteCarlo.cell_center(Float16, 2045, cells) == 2045 / 4096
    # Every cell that holds a Float16 value gets its own in-cell value nearest the center.
    float16_values = filter(x -> 0 < x < 1, reinterpret.(Float16, 0x0000:0x3c00))
    holding = unique(floor(Int, Float64(x) * cells) for x in float16_values)
    centers = [QuasiMonteCarlo.cell_center(Float16, index, cells) for index in 0:(cells - 1)]
    @test length(holding) < cells
    @test all(is_nearest_in_cell(centers[index + 1], index, cells) for index in holding)
    @test allunique(centers[index + 1] for index in holding)
    @test all(0 .< centers .< 1)
    # Complex types take the center in their real type. Narrow rationals cannot hold it.
    @test QuasiMonteCarlo.cell_center(ComplexF32, 1, 4) === ComplexF32(0.375)
    @test QuasiMonteCarlo.cell_center(Rational{Int8}, 31, 32) == 63 // 64
    @test_throws ArgumentError QuasiMonteCarlo.cell_center(Rational{Int8}, 63, 64)
    @test QuasiMonteCarlo.cell_center(Rational{BigInt}, 3, 9) == 7 // 18
    @test QuasiMonteCarlo.cell_center(Rational{Int}, 1, 4) == 3 // 8
    # Each of the 2048 cells holds a Float16 value, so the centers stay distinct and inside (0, 1).
    centers = [QuasiMonteCarlo.cell_center(Float16, index, 2048) for index in 0:2047]
    @test allunique(centers)
    @test all(0 .< centers .< 1)
    # Cells finer than Float16 share values, which stay inside (0, 1).
    @test QuasiMonteCarlo.cell_center(Float16, 2048, 2049) == prevfloat(Float16(1))
    @test QuasiMonteCarlo.cell_center(Float16, 0, 2^30) == nextfloat(Float16(0))
    @test QuasiMonteCarlo.cell_center(Float16, 2^29, 2^30) == Float16(0.5)
    @test QuasiMonteCarlo.cell_center(Float32, 3 * Int64(2)^30, Int64(2)^32) == 0.75f0
    # `2 cells` overflows a 32-bit integer here, and `index + 1` wraps a 32-bit word.
    @test QuasiMonteCarlo.cell_center(Float64, Int32(0), Int32(2)^30) == 2.0^-31
    @test QuasiMonteCarlo.cell_center(Float64, typemax(UInt32), Int64(2)^32) == 1 - 2.0^-33
    @test QuasiMonteCarlo.cell_center(Float64, Int64(2)^60 - 1, Int64(2)^60) == prevfloat(1.0)
    @test_throws DomainError QuasiMonteCarlo.cell_center(Float64, 4, 4)
    @test_throws DomainError QuasiMonteCarlo.cell_center(Rational{Int}, -1, 4)
end

@testset "Kronecker" begin
    d = 2
    n = 100
    ρ = 0.7548776662466927
    s = QuasiMonteCarlo.sample(n, d, KroneckerSample([ρ, ρ^2], NoRand()))
    t = QuasiMonteCarlo.sample(n, d, GoldenSample())
    @test isa(s, Matrix{Float64})
    @test size(s) == (d, n)
    @test s ≈ t
    differences = eachcol(mod.(diff(s; dims = 2), 1))
    @test all(x -> x ≈ first(differences), differences)
end

# @testset "Section Sample" begin
#     lb = [0.0, 0.0]
#     ub = [1.0, 1.0]
#     n = 5
#     d = 2
#     constrained_val = 1.0
#     point_constructor = SectionSample([NaN64, constrained_val], RandomSample())
#     s = QuasiMonteCarlo.sample(n, lb, ub, point_constructor)
#     @test all(s[2, :] .== constrained_val)
#     @test isa(s, Matrix{Float64})
#     @test size(s) == (d, n)
#     @test all(lb[1] .≤ s[1, :] .≤ ub[1])
#     @test QuasiMonteCarlo.fixed_dimensions(point_constructor) == [2]
#     @test QuasiMonteCarlo.free_dimensions(point_constructor) == [1]

#     constrained_val = 2.0
#     d = 3
#     point_constructor = SectionSample([NaN64, constrained_val, NaN64], SobolSample())
#     @test QuasiMonteCarlo.free_dimensions(point_constructor) == [1, 3]
#     @test QuasiMonteCarlo.fixed_dimensions(point_constructor) == [2]
#     lb = [-1.0, constrained_val, -1.0]
#     ub = [6.0, constrained_val, 6.0]
#     s = QuasiMonteCarlo.sample(n, lb, ub, point_constructor)

#     @test all(lb[1] .≤ s[1, :] .≤ ub[1])
#     @test all(lb[3] .≤ s[3, :] .≤ ub[3])
#     @test all(s[2, :] .== constrained_val)
#     @test isa(s, Matrix{Float64})
#     @test size(s) == (d, n)

#     #n = 0
#     @test_throws QuasiMonteCarlo.ZeroSamplesError QuasiMonteCarlo.sample(0, lb, ub,
#                                                                          SectionSample([
#                                                                                            NaN64,
#                                                                                            constrained_val,
#                                                                                        ],
#                                                                                        RandomSample()))
# end

@testset "generate_design_matrices" begin
    d = 4
    m = 8
    lb = zeros(d)
    ub = ones(d)
    num_mat = 3
    n = 2^m
    algorithms = [
        RandomSample(),
        LatinHypercubeSample(),
        SobolSample(R = OwenScramble(base = 2, pad = m)),
        SobolSample(),
        LatticeRuleSample(R = Shift()),
        SobolSample(R = MatousekScramble(base = 2, pad = m)),
    ]
    for algorithm in algorithms
        Ms = QuasiMonteCarlo.generate_design_matrices(n, lb, ub, algorithm, num_mat)
        @test length(Ms) == num_mat
        A = Ms[1]
        B = Ms[2]
        @test isa(A, Matrix{typeof(A[1][1])}) == true
        @test size(A) == (d, n)
        @test isa(B, Matrix{typeof(B[1][1])}) == true
        @test size(B) == (d, n)
    end
    # Invalid arguments fail with the messages that `sample` gives.
    @test_throws DomainError(0, QuasiMonteCarlo.ZERO_SAMPLES_MESSAGE) QuasiMonteCarlo.generate_design_matrices(0, lb, ub, SobolSample(), num_mat)
    @test_throws DimensionMismatch(QuasiMonteCarlo.DIM_MISMATCH_MESSAGE) QuasiMonteCarlo.generate_design_matrices(n, lb, ub[1:2], SobolSample(), num_mat)
    @test_throws ArgumentError(QuasiMonteCarlo.UB_LB_MESSAGE) QuasiMonteCarlo.generate_design_matrices(n, ub, lb, SobolSample(), num_mat)
    # A zero count fails before the bounds are read.
    unreadable = Iterators.map(_ -> error("the bounds were read"), 1:2)
    @test_throws DomainError(0, QuasiMonteCarlo.ZERO_SAMPLES_MESSAGE) QuasiMonteCarlo.generate_design_matrices(0, unreadable, unreadable, RandomSample(), 2)
    # Scalar, tuple and single-pass bounds give the matrices of the equal vector bounds.
    for (lower, upper) in (([-2.0], [2.0]), ([-2.0, 0.0], [2.0, 4.0]))
        expected = QuasiMonteCarlo.generate_design_matrices(3, lower, upper, RandomSample(rng = Xoshiro(208)), 2)
        @test all(size(matrix) == (length(lower), 3) for matrix in expected) && length(expected) == 2
        @test QuasiMonteCarlo.generate_design_matrices(3, Iterators.Stateful(lower), Iterators.Stateful(upper), RandomSample(rng = Xoshiro(208)), 2) == expected
        @test QuasiMonteCarlo.generate_design_matrices(3, lower, Iterators.Stateful(upper), RandomSample(rng = Xoshiro(208)), 2) == expected
        @test QuasiMonteCarlo.generate_design_matrices(3, Tuple(lower), Tuple(upper), RandomSample(rng = Xoshiro(208)), 2) == expected
    end
    @test QuasiMonteCarlo.generate_design_matrices(3, -2.0, 2.0, RandomSample(rng = Xoshiro(208)), 2) == QuasiMonteCarlo.generate_design_matrices(3, [-2.0], [2.0], RandomSample(rng = Xoshiro(208)), 2)
end

@testset "RandomSample iterator follows the sampler's RNG" for ambient_seed in (1, 2)
    Random.seed!(ambient_seed)
    sampler = RandomSample(Xoshiro(295))
    reference = RandomSample(Xoshiro(295))
    iterator = DesignMatrix(8, 2, sampler, 4, Float32)
    @test eltype(iterator) == Matrix{Float32}
    @test [copy(X) for X in iterator] == [QuasiMonteCarlo.sample(8, 2, reference, Float32) for _ in 1:4]
    @test rand(sampler.rng) == rand(reference.rng)
end

@testset "iterators" begin
    d = 4
    m = 14
    n = 2^m
    num_mat = 4

    f(x) = prod(x) * 2^length(x) # test function ∫f(x)dᵈx = 1
    estimate(X) = mean(f(c) for c in eachcol(X))

    reference = RandomSample(Xoshiro(295))
    mc = DesignMatrix(n, d, RandomSample(Xoshiro(295)), num_mat)
    @test [estimate(X) for X in mc] == [estimate(QuasiMonteCarlo.sample(n, d, reference)) for _ in 1:num_mat]

    @testset "default RandomSample" begin
        Random.seed!(295)
        expected = [rand(Float64, d, n) for _ in 1:num_mat]
        expected_next = rand()
        Random.seed!(295)
        @test [copy(X) for X in DesignMatrix(n, d, RandomSample(), num_mat)] == expected
        @test rand() == expected_next
    end

    algorithms = [
        Beta(0.2, 0.8),
        # LatticeRuleSample(R = Shift()), # TODO add support for LatticeRule
        SobolSample(R = OwenScramble(base = 2, pad = m)),
        SobolSample(R = MatousekScramble(base = 2, pad = m)),
        SobolSample(R = DigitalShift(base = 2, pad = m)),
    ]
    for algorithm in algorithms
        @show algorithm
        iterator = DesignMatrix(n, d, algorithm, num_mat)
        X = QuasiMonteCarlo.next!(iterator)
        @test isa(X, Matrix{eltype(X)}) == true
        μ = [estimate(X) for X in iterator] # Check that iterator do work!
        if !isa(algorithm, Beta) # The Beta distribution is not Uniform hence we do not expect the μ to be close to 1. We could compute the expected results but it would involve a β function dependency.
            @test μ ≈ ones(num_mat) atol = 5.0e-2 # the results for different randomization should all be close to 1. Arbitrarily we allow 5% error.
        end
    end
end

@testset "Types of output and intermediate arrays" begin
    # Scrambling methods use intermediate array for the bits scrambling. It is in general unnecessary to have this large array stored as Int64.
    #TODO test other randomization methods (here just scrambling) and QMC sequence (here just Sobol)
    #TODO here we test output and constructions of intermediate array, we could test that all operation are type stables
    d = 4
    m = 12
    n = 2^m

    for type in [Float32, Float64]
        for Int_type in [Int32, Int64]
            b, pad = Int_type(2), Int_type(32)
            scramblings = [
                OwenScramble(base = b, pad = pad)
                MatousekScramble(base = b, pad = pad)
                DigitalShift(base = b, pad = pad)
            ]
            for scrambling in scramblings
                output,
                    other_arrays... = QuasiMonteCarlo.initialize(
                    n,
                    d,
                    SobolSample(),
                    scrambling,
                    type
                )
                @test output isa Matrix{type}
                @test all(
                    [
                        other_array isa Array{Int_type, 3}
                            for other_array in other_arrays
                    ]
                )

                iterator = DesignMatrix(n, d, SobolSample(), scrambling, 1, type)
                scrambled_output = QuasiMonteCarlo.next!(iterator)
                @test scrambled_output isa Matrix{type}
            end
        end
    end
end

@testset "Randomized Quasi Monte Carlo: conversion functions" begin
    b = 2
    x = (0 // 16):(1 // 16):(15 // 16)
    bits = QuasiMonteCarlo.unif2bits(x, b)
    y = [QuasiMonteCarlo.bits2unif(s, b) for s in eachcol(bits)]
    # the midpoint of the cell of width 2^-32 given by the 32 bits
    @test y == x .+ 2.0^-33

    b = 3
    x = (0 // 27):(1 // 27):(26 // 27)
    bits = QuasiMonteCarlo.unif2bits(x, b, pad = 8)
    y = [QuasiMonteCarlo.bits2unif(Rational, s, b) for s in eachcol(bits)]
    @test x == y
end

@testset "bits2unif stays strictly inside (0, 1)" begin
    for T in (Float16, Float32, Float64), b in (2, 3, 5, 7), pad in (4, 32, 64)
        # all digits b - 1 summed to 1.0f0 in Float32 before
        @test 0 < QuasiMonteCarlo.bits2unif(T, fill(b - 1, pad), b) < 1
        @test 0 < QuasiMonteCarlo.bits2unif(T, zeros(Int, pad), b) < 1
    end
end

@testset "bits2unif keeps every digit cell that the float type can hold" begin
    # All 2048 cells of an 11-digit binary grid hold a Float16 value in (0, 1).
    grid = reshape(Float16.(0:2047) ./ Float16(2048), 1, :)
    for scramble in (DigitalShift, MatousekScramble, OwenScramble)
        output = randomize(grid, scramble(base = 2, pad = 11, rng = MersenneTwister(197)))
        @test output isa Matrix{Float16} && all(0 .< output .< 1)
        @test sort(floor.(Int, 2048 .* Float64.(vec(output)))) == 0:2047
    end
    # One base-1031 digit is more than Float16 holds exactly, and each cell still holds a value.
    decoded = [QuasiMonteCarlo.bits2unif(Float16, [digit], 1031) for digit in 0:1030]
    @test all(0 .< decoded .< 1)
    @test floor.(Int, 1031 .* Float64.(decoded)) == 0:1030
    @test [QuasiMonteCarlo.round_into_cell(Float16, 2047, 2048), QuasiMonteCarlo.round_into_cell(Float16, 0, 2048)] == Float16[1 - 2.0^-11, 2.0^-12]
    @test_throws DomainError QuasiMonteCarlo.round_into_cell(Float16, 0, 4096)
    @test_throws DomainError QuasiMonteCarlo.round_into_cell(Float16, 3, 3)
    @test_throws DomainError QuasiMonteCarlo.bits2unif(Float16, [1], 2053)
    # The midpoint of [0.5 + 2^-53, 0.5 + 2^-52) ties to its upper edge in Float64.
    @test QuasiMonteCarlo.bits2unif(Float64, [1; zeros(Int, 51); 1], 2) == 0.5 + 2.0^-53
    # Digits past b^m = maxintfloat(T) are ignored, so 1024 zero bits give the 53-digit cell midpoint.
    @test QuasiMonteCarlo.bits2unif(Float64, zeros(Int, 1024), 2) == 2.0^-54
    @test QuasiMonteCarlo.bits2unif(Float32, [0; ones(Int, 31)], 2) == prevfloat(0.5f0)
end

@testset "bits2unif puts each point in its exact leading-digit cell" begin
    # Float64(1/3) < 1/3, so a sum of digit weights puts 0.1000…₃ in the first third.
    thirds = [3 * Rational{BigInt}(QuasiMonteCarlo.bits2unif(Float64, [digit; zeros(Int, 63)], 3)) for digit in 0:2]
    @test all(0:2 .<= thirds .< 1:3)
    rng = Xoshiro(197)
    for T in (Float16, Float32, Float64), base in (2, 3, 5, 10, 1031), trial in 1:400
        pad = rand(rng, 1:70)
        bits = rand(rng, 0:(base - 1), pad)
        # Values near a cell edge: a run of top or bottom digits after a random prefix.
        trial % 2 == 0 && (bits[rand(rng, 1:pad):end] .= rand(rng, (0, base - 1)))
        point = Rational{BigInt}(QuasiMonteCarlo.bits2unif(T, bits, base))
        resolved = count(digits -> big(base)^digits <= maxintfloat(T), 1:pad)
        index = sum(big(bits[j]) * big(base)^(resolved - j) for j in 1:resolved; init = big(0))
        cells = big(base)^resolved
        @test 0 < point < 1 && index <= point * cells < index + 1
    end
end

@testset "Scrambled points stay strictly inside (0, 1)" begin
    # with pad = m, each coordinate has one point in every cell of width b^-m, including
    # [0, b^-m[ and [1 - b^-m, 1[
    d = 5
    cases = [
        (T, sampler, b, m, R)
            for T in (Float32, Float64)
            for (sampler, b, m) in ((SobolSample, 2, 6), (FaureSample, 5, 3))
            for R in (OwenScramble, MatousekScramble, DigitalShift)
    ]
    for (T, sampler, b, m, R) in cases
        x = QuasiMonteCarlo.sample(b^m, d, sampler(R = R(base = b, pad = m)), T)
        @test eltype(x) == T
        @test all(u -> 0 < u < 1, x)
    end
end

@testset "Randomized Quasi Monte Carlo" begin
    m = 6
    d = 5
    b = QuasiMonteCarlo.nextprime(d)
    N = b^m # Number of points
    pad = 2m

    # Unrandomized low discrepancy sequence
    u_faure = QuasiMonteCarlo.sample(N, d, FaureSample())

    # Randomized version
    @test u_faure == randomize(u_faure, NoRand())
    u_nus = randomize(u_faure, OwenScramble(base = b, pad = pad))
    u_lms = randomize(u_faure, MatousekScramble(base = b, pad = pad))
    u_digital_shift = randomize(u_faure, DigitalShift(base = b, pad = pad))
    u_shift = randomize(u_faure, Shift())

    u_nus = QuasiMonteCarlo.sample(N, d, FaureSample(OwenScramble(base = b, pad = pad)))
end

@testset "Randomized Quasi Monte Carlo Rational Scrambling" begin
    m = 5
    d = 2
    b = QuasiMonteCarlo.nextprime(d)
    N = b^m # Number of points
    pad = m

    # Unrandomized low discrepancy sequence
    u_sobol = Rational.(QuasiMonteCarlo.sample(N, d, SobolSample()))
    # Randomized version
    u_nus = randomize(u_sobol, OwenScramble(base = b, pad = pad))
    u_lms = randomize(u_sobol, MatousekScramble(base = b, pad = pad))
    u_digital_shift = randomize(u_sobol, DigitalShift(base = b, pad = pad))
    @test eltype(u_nus) <: Rational
    @test eltype(u_lms) <: Rational
    @test eltype(u_digital_shift) <: Rational
end

@testset "istmsnet rejects point sets that are not nets" begin
    # Stratified along the first coordinate only: of the 2×2 boxes, the lower two hold 2 points each.
    x = (0:3) .// 4
    stratified_in_x = permutedims([x zero(x)])
    @test istmsnet(stratified_in_x[1:1, :]; λ = 1, t = 0, m = 2, s = 1, base = 2)
    @test !istmsnet(stratified_in_x; λ = 1, t = 0, m = 2, s = 2, base = 2)
    @test !istmsnet(stratified_in_x; λ = 1, t = 1, m = 2, s = 2, base = 2)
end

@testset "Sobol' sequence are (tₛ,m,s)-net in base 2 even after scrambling" begin
    #! Note that this is the first 2ᵐ elements of the sequence which are tested
    #! Note that the Sobol' sequence from Sobol.jl is the "controversed" version where the first element have be removed

    # Table of qualitity parameter t with respect to dimension s for Sobol' sequence.
    # See "The algebraic-geometry approach to low-discrepancy sequences" H Niederreiter, C Xing - Monte Carlo and Quasi-Monte Carlo Methods 1996, 1998
    t_sobol = [0, 0, 1, 3, 5, 8, 11, 15, 19, 23, 27, 31, 35, 40, 45, 50, 55, 60, 65, 71]

    m = 12
    base = 2
    n = base^m
    λ = 1
    v = [
        NoRand(),
        OwenScramble(base = base, pad = m),
        MatousekScramble(base = base, pad = m),
        DigitalShift(base = base, pad = m),
    ]
    pass = Array{Bool}(undef, length(v), m)
    for (s, t) in enumerate(t_sobol[1:m])
        net = Rational.(QuasiMonteCarlo.sample(n, s, SobolSample()))
        for j in eachindex(v)
            pass[j, s] = istmsnet(
                randomize(net, v[j]); λ, t, m, s,
                base = base
            )
        end
    end
    @test all(pass)
end

@testset "Faure sequence are (0,m,s)-net even after scrambling" begin
    # Faure sequence are exactly (t=0, s)-sequence in base b=nextprime(s)
    m = 4
    pad = m
    λ = 1
    t = 0

    pass = Array{Bool}(undef, 4, m)
    for s in 1:m
        net = Rational{BigInt}.(QuasiMonteCarlo.sample(nextprime(s)^m, s, FaureSample())) # Convert the sequence in Rational{BigInt} (needed to scramble)
        pass[1, s] = istmsnet(
            randomize(net, NoRand()); λ, t, m, s,
            base = nextprime(s)
        )
        pass[2, s] = istmsnet(
            randomize(net, OwenScramble(base = nextprime(s), pad = m));
            λ, t, m, s, base = nextprime(s)
        )
        pass[3, s] = istmsnet(
            randomize(
                net,
                MatousekScramble(base = nextprime(s), pad = m)
            );
            λ, t, m, s, base = nextprime(s)
        )
        pass[4, s] = istmsnet(
            randomize(net, DigitalShift(base = nextprime(s), pad = m));
            λ, t, m, s, base = nextprime(s)
        )
    end
    @test all(pass)
end

"""The 32 leading digits of each coordinate of `points` scrambled by `Scramble` seeded by `seed`."""
function scrambled_words(Scramble, points, seed)
    scrambled = randomize(points, Scramble(base = 2, pad = 32, rng = Xoshiro(seed)))
    return UInt32.(floor.(scrambled .* 2.0^32))
end

"""The sorted numbers of points in each box of the grid that splits dimension `s` into `2^splits[s]` cells."""
function box_counts(words, splits)
    counts = Dict{Vector{UInt32}, Int}()
    for point in eachcol(words)
        box = UInt32[word >> (32 - split) for (word, split) in zip(point, splits)]
        counts[box] = get(counts, box, 0) + 1
    end
    return sort!(collect(values(counts)))
end

@testset "$Scramble scrambles a digital net into a shifted digital net of all pad digits" for Scramble in (MatousekScramble, DigitalShift)
    d, m = 4, 6
    n = 2^m
    sobol = QuasiMonteCarlo.sample(n, d, SobolSample())
    plain = UInt32.(floor.(sobol .* 2.0^32))
    words = scrambled_words(Scramble, sobol, 3)
    @test words != plain

    # Affine over GF(2): a ⊕ b ⊕ (any point) is again a point, so the points of each
    # dimension are a shifted subspace of dimension m.
    for dimension in axes(words, 1)
        points = Set(words[dimension, :])
        anchor = words[dimension, begin]
        @test length(points) == n
        @test all((a ⊻ b ⊻ anchor) in points for a in points for b in points)
    end

    # A longer sample keeps the points of a shorter one, and a wider one the dimensions of a
    # narrower one: the scramble does not depend on the number of points or dimensions.
    longer = QuasiMonteCarlo.sample(2n, d, SobolSample())
    @test scrambled_words(Scramble, longer, 3)[:, 1:37] == scrambled_words(Scramble, longer[:, 1:37], 3)
    @test scrambled_words(Scramble, sobol, 3)[1:2, :] == scrambled_words(Scramble, sobol[1:2, :], 3)

    # The leading digits of a scrambled point depend on the leading digits alone.
    cells = rand(Xoshiro(1), 0:(2^10 - 1), 1, 200)
    coarse = (cells .+ rand(Xoshiro(2), 0:(2^22 - 1), 1, 200) ./ 2^22) ./ 2^10
    fine = (cells .+ rand(Xoshiro(3), 0:(2^22 - 1), 1, 200) ./ 2^22) ./ 2^10
    @test floor.(Int, randomize(coarse, Scramble(base = 2, pad = 32, rng = Xoshiro(4))) .* 2^10) ==
        floor.(Int, randomize(fine, Scramble(base = 2, pad = 32, rng = Xoshiro(4))) .* 2^10)
    @test randomize(coarse, Scramble(base = 2, pad = 32, rng = Xoshiro(4))) != randomize(fine, Scramble(base = 2, pad = 32, rng = Xoshiro(4)))

    # Box counts are those of the unscrambled net: one point per elementary interval in the
    # first two dimensions, and the same counts as the unscrambled net in all four.
    for first_digits in 0:m
        @test box_counts(words[1:2, :], (first_digits, m - first_digits)) == ones(Int, n)
    end
    for splits in Iterators.product(fill(0:m, d)...)
        sum(splits) == m || continue
        @test box_counts(words, splits) == box_counts(plain, splits)
    end

    # Each scrambled point is uniform: its mean over 4000 seeds is within 4 standard errors of ½.
    draws = [scrambled_words(Scramble, fill(0.3, 1, 1), seed)[1, 1] / 2.0^32 for seed in 1:4000]
    @test abs(mean(draws) - 0.5) < 4 * sqrt(1 / 12 / length(draws))
end

@testset "MatousekScramble and DigitalShift do not depend on the thread" begin
    for Scramble in (MatousekScramble, DigitalShift)
        sobol = QuasiMonteCarlo.sample(64, 4, SobolSample())
        serial = [scrambled_words(Scramble, sobol, seed) for seed in 1:8]
        tasks = [Threads.@spawn(scrambled_words(Scramble, sobol, seed)) for seed in 1:8]
        @test fetch.(tasks) == serial
    end
end

"""The first `dims` dimensions of `count` points of the net with `generating_matrices`, scrambled by `Scramble` seeded by `seed` over `pad` digits, as 32-bit digit words."""
function scrambled_net_words(generating_matrices, Scramble, count, dims, seed, pad)
    R = Scramble(base = 2, pad = pad, rng = Xoshiro(seed))
    return QuasiMonteCarlo.sample(count, dims, DigitalNetSample(generating_matrices; R), UInt32)
end

@testset "$Scramble on a DigitalNetSample scrambles its generating matrices" for Scramble in (MatousekScramble, DigitalShift)
    d, m = 4, 6
    n = 2^m
    sobol = sobol_direction_words(d)
    plain = QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol), UInt32)
    @test plain == UInt32.(floor.(QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol)) .* 2.0^32))
    words = scrambled_net_words(sobol, Scramble, n, d, 3, 32)
    @test words != plain

    # Scrambling the generating matrices is the scramble of the points, for the same draws:
    # the same cells of `pad` digits. Floats are the cell midpoints, and words clear the digits after `pad`.
    for pad in (32, 20, 5)
        scramble() = Scramble(base = 2, pad = pad, rng = Xoshiro(3))
        points = QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol; R = scramble()))
        cells = floor.(randomize(QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol)), scramble()) .* 2.0^pad)
        @test points == (cells .+ 0.5) ./ 2.0^pad
        @test scrambled_net_words(sobol, Scramble, n, d, 3, pad) == UInt32.(cells) .<< (32 - pad)
        # A design matrix samples with the same draws, so it gives the same points.
        @test first(QuasiMonteCarlo.DesignMatrix(n, d, DigitalNetSample(sobol), scramble(), 1)) == points
    end
    @test all(iszero, scrambled_net_words(sobol, Scramble, n, d, 3, 20) .& 0x00000fff)

    # A longer sample keeps the points of a shorter one, and a wider one the dimensions of a narrower one.
    @test scrambled_net_words(sobol, Scramble, 2n, d, 3, 32)[:, 1:37] == scrambled_net_words(sobol, Scramble, 37, d, 3, 32)
    @test scrambled_net_words(sobol, Scramble, n, d, 3, 32)[1:2, :] == scrambled_net_words(sobol, Scramble, n, 2, 3, 32)

    # The points are a shifted digital net: one point per elementary interval in the first two dimensions.
    for first_digits in 0:m
        @test box_counts(words[1:2, :], (first_digits, m - first_digits)) == ones(Int, n)
    end

    # The same draws on other threads give the same points.
    tasks = [Threads.@spawn(scrambled_net_words(sobol, Scramble, n, d, seed, 32)) for seed in 1:8]
    @test fetch.(tasks) == [scrambled_net_words(sobol, Scramble, n, d, seed, 32) for seed in 1:8]

    # 33 digits do not fit the words of the matrices, and a net is base 2.
    @test_throws ArgumentError scrambled_net_words(sobol, Scramble, n, d, 3, 33)
    @test_throws ArgumentError QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol; R = Scramble(base = 3, pad = 20)), UInt32)
end

@testset "digit words of a DigitalNetSample" begin
    d, n = 4, 64
    sobol = sobol_direction_words(d)
    @test QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol), UInt64) == UInt64.(QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol), UInt32)) .<< 32
    @test QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol), UInt16) == UInt16.(QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol), UInt32) .>> 16)
    @test_throws ArgumentError QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol; R = Shift()), UInt32)
end

@testset "Shift on a DigitalNetSample is randomize of the unshifted floats" begin
    d, n = 4, 64
    sobol = sobol_direction_words(d)
    # Shift is not digit-level, so it follows the output contract of `randomize`.
    for T in (Float16, Float32, Float64)
        shifted = QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol; R = Shift(rng = Xoshiro(2))), T)
        unshifted = QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol), T)
        @test shifted != unshifted
        @test shifted ≈ randomize(unshifted, Shift(rng = Xoshiro(2))) atol = eps(T)
    end
end

@testset "DigitalNetSample: concrete fields and inferred samples" begin
    d, n = 4, 64
    sobol = sobol_direction_words(d)
    randomizations = (NoRand(), FixedDigitShift(zeros(UInt32, d), 8), OwenScramble(base = 2, pad = 8), MatousekScramble(base = 2, pad = 8), DigitalShift(base = 2, pad = 8), Shift())
    for R in randomizations
        net = DigitalNetSample(sobol; R)
        @test isconcretetype(typeof(net))
        @test all(isconcretetype, fieldtypes(typeof(net)))
        for T in (Float32, Float64, UInt32)
            R isa Shift && T <: Unsigned && continue
            @test (@inferred QuasiMonteCarlo.sample(n, d, net, T)) isa Matrix{T}
        end
    end
end

@testset "OwenScramble on a DigitalNetSample scrambles the digits of its points" begin
    d, n = 4, 64
    sobol = sobol_direction_words(d)
    for pad in (32, 20, 6)
        owen() = OwenScramble(base = 2, pad = pad, rng = Xoshiro(3))
        # The cells of `randomize` for the same draws: floats are their midpoints, and words clear the digits after `pad`.
        cells = floor.(randomize(QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol)), owen()) .* 2.0^pad)
        @test QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol; R = owen())) == (cells .+ 0.5) ./ 2.0^pad
        @test QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol; R = owen()), UInt32) == UInt32.(cells) .<< (32 - pad)
    end
    # One digit of a two-point net: the scrambled cells are [0, ½) and [½, 1), so the points are their midpoints.
    one_digit = DigitalNetSample(fill(0x80000000, 1, 1); R = OwenScramble(base = 2, pad = 1, rng = Xoshiro(1)))
    @test sort(vec(QuasiMonteCarlo.sample(2, 1, one_digit))) == [0.25, 0.75]
    # Fewer digits than points: the scramble keeps one digit, so two points share each cell.
    two_columns = DigitalNetSample(UInt32[0x80000000 0x40000000]; R = OwenScramble(base = 2, pad = 1, rng = Xoshiro(1)))
    @test sort(vec(QuasiMonteCarlo.sample(4, 1, two_columns))) == [0.25, 0.25, 0.75, 0.75]
    # Any number of points: the first n points of the net are in distinct cells of ⌈log₂ n⌉ digits.
    for count in (1, 3, 5, 37)
        points = QuasiMonteCarlo.sample(count, d, DigitalNetSample(sobol; R = OwenScramble(base = 2, pad = 32, rng = Xoshiro(count))))
        @test size(points) == (d, count)
        @test all(allunique(floor.(row .* 2^ndigits(count - 1; base = 2))) for row in eachrow(points))
    end
    # A single point is uniform: its mean over 4000 seeds is within 4 standard errors of ½.
    draws = [only(QuasiMonteCarlo.sample(1, 1, DigitalNetSample(sobol; R = OwenScramble(base = 2, rng = Xoshiro(seed))))) for seed in 1:4000]
    @test abs(mean(draws) - 0.5) < 4 * sqrt(1 / 12 / length(draws))
    @test all(0 .< QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol; R = OwenScramble(base = 2, pad = 32)), Float16) .< 1)
    @test_throws ArgumentError QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol; R = OwenScramble(base = 2, pad = 33)))
    @test_throws ArgumentError QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol; R = OwenScramble(base = 3, pad = 8)))
end

@testset "A DigitalNetSample design matrix of $Scramble samples as successive direct calls" for Scramble in (OwenScramble, MatousekScramble, DigitalShift)
    d, n = 4, 64
    sobol = sobol_direction_words(d)
    scramble() = Scramble(base = 2, pad = 8, rng = Xoshiro(3))
    for T in (Float16, Float32, Float64, UInt32)
        # Each matrix is the next direct sample from an identically seeded RNG.
        R = scramble()
        direct = [QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol; R), T) for _ in 1:3]
        @test allunique(direct)
        @test collect(DesignMatrix(n, d, DigitalNetSample(sobol), scramble(), 3, T)) == direct
        @test collect(DesignMatrix(n, d, DigitalNetSample(sobol; R = scramble()), 3, T)) == direct
        @test generate_design_matrices(n, d, DigitalNetSample(sobol; R = scramble()), 3, T) == direct
        @test eltype(DesignMatrix(n, d, DigitalNetSample(sobol), scramble(), 3, T)) == Matrix{T}
    end
    R = scramble()
    @test collect(DesignMatrix(3, d, DigitalNetSample(sobol), scramble(), 2)) == [QuasiMonteCarlo.sample(3, d, DigitalNetSample(sobol; R)) for _ in 1:2]
    # The iterator rejects what direct sampling rejects, when it is created.
    for bad in (Scramble(base = 3, pad = 8), Scramble(base = 2, pad = 33))
        @test_throws ArgumentError QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol; R = bad))
        @test_throws ArgumentError DesignMatrix(n, d, DigitalNetSample(sobol), bad, 2)
    end
    @test_throws ArgumentError DesignMatrix(n, d + 1, DigitalNetSample(sobol), scramble(), 2)
end

@testset "A DigitalNetSample design matrix with Shift rejects unsigned words as direct sampling does" begin
    C = UInt8[0x80 0x40; 0x80 0xc0]
    R = Shift(rng = Xoshiro(1))
    shifted = DigitalNetSample(C; R)
    direct_error = try
        QuasiMonteCarlo.sample(4, 2, shifted, UInt8)
    catch error
        error
    end
    @test direct_error isa ArgumentError
    # Each form rejects the unsigned type with the message of direct sampling.
    @test_throws direct_error DesignMatrix(4, 2, DigitalNetSample(C), R, 2, UInt8)
    @test_throws direct_error DesignMatrix(4, 2, shifted, 2, UInt8)
    @test_throws direct_error generate_design_matrices(4, 2, shifted, 2, UInt8)
    # The check runs before the shift draws from its RNG.
    rng = Xoshiro(4)
    @test_throws ArgumentError generate_design_matrices(4, 2, DigitalNetSample(C; R = Shift(; rng)), 2, UInt8)
    @test rand(rng) == rand(Xoshiro(4))
    # The first float design matrix is the direct sample from the same seed.
    for T in (Float16, Float32, Float64)
        direct = QuasiMonteCarlo.sample(4, 2, DigitalNetSample(C; R = Shift(rng = Xoshiro(2))), T)
        @test first(DesignMatrix(4, 2, DigitalNetSample(C), Shift(rng = Xoshiro(2)), 2, T)) ≈ direct atol = eps(T)
        @test first(DesignMatrix(4, 2, DigitalNetSample(C; R = Shift(rng = Xoshiro(2))), 2, T)) ≈ direct atol = eps(T)
        @test first(generate_design_matrices(4, 2, DigitalNetSample(C; R = Shift(rng = Xoshiro(2))), 2, T)) ≈ direct atol = eps(T)
    end
end

@testset "DigitalNetSample: empty requests and invalid dimensions" begin
    d = 4
    sobol = sobol_direction_words(d)
    scrambles = (NoRand(), OwenScramble(base = 2, pad = 8), MatousekScramble(base = 2, pad = 8), DigitalShift(base = 2, pad = 8))
    for R in scrambles, T in (Float64, UInt32)
        @test size(QuasiMonteCarlo.sample(0, 3, DigitalNetSample(sobol; R), T)) == (3, 0)
        @test size(QuasiMonteCarlo.sample(UInt(0), 3, DigitalNetSample(sobol; R), T)) == (3, 0)
        @test size(QuasiMonteCarlo.sample(4, 0, DigitalNetSample(sobol; R), T)) == (0, 4)
    end
    held = QuasiMonteCarlo.scramble_generators(sobol, 0, MatousekScramble(base = 2, pad = 8))
    @test size(held.generating_matrices) == (0, 32)
    @test held.R.words == UInt32[]
    # An invalid dimension is rejected before the scramble draws from its RNG.
    for bad_d in (-1, d + 1)
        rng = Xoshiro(5)
        @test_throws ArgumentError QuasiMonteCarlo.scramble_generators(sobol, bad_d, MatousekScramble(base = 2, pad = 8, rng = rng))
        @test_throws ArgumentError QuasiMonteCarlo.sample(4, bad_d, DigitalNetSample(sobol; R = DigitalShift(base = 2, pad = 8, rng = rng)))
        @test_throws ArgumentError QuasiMonteCarlo.sample(4, bad_d, DigitalNetSample(sobol))
        @test rand(rng) == rand(Xoshiro(5))
    end
end

@testset "scramble_generators of $Scramble samples the points of the scramble" for Scramble in (MatousekScramble, DigitalShift)
    d, n = 4, 64
    sobol = sobol_direction_words(d)
    for pad in (32, 20)
        direct = scrambled_net_words(sobol, Scramble, n, d, 3, pad)
        held = QuasiMonteCarlo.scramble_generators(sobol, d, Scramble(base = 2, pad = pad, rng = Xoshiro(3)))
        @test held.R isa FixedDigitShift
        @test QuasiMonteCarlo.sample(n, d, held, UInt32) == direct
        # A longer sample keeps a shorter one's points, and fewer dimensions the leading ones.
        @test QuasiMonteCarlo.sample(2n, d, held, UInt32)[:, 1:n] == direct
        @test QuasiMonteCarlo.sample(n, 2, held, UInt32) == direct[1:2, :]
        # Floats are the midpoints of the cells of the `pad` leading digits, as the direct scramble gives.
        @test QuasiMonteCarlo.sample(n, d, held, Float64) == (Float64.(direct .>> (32 - pad)) .+ 0.5) ./ 2.0^pad
        @test QuasiMonteCarlo.sample(n, d, held, Float64) ==
            QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol; R = Scramble(base = 2, pad = pad, rng = Xoshiro(3))))
    end
end

@testset "FixedDigitShift on a DigitalNetSample" begin
    d, n = 4, 64
    sobol = sobol_direction_words(d)
    shift = rand(Xoshiro(2), UInt32, d)
    # It XORs the shift into every point and clears the digits after `pad`, the same on each call.
    shifted = DigitalNetSample(sobol; R = FixedDigitShift(shift, 20))
    words = QuasiMonteCarlo.sample(n, d, shifted, UInt32)
    @test words == (QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol), UInt32) .⊻ shift) .& 0xfffff000
    @test QuasiMonteCarlo.sample(n, d, shifted, UInt32) == words
    # Shift words of another width are left-aligned to the width of the matrices.
    narrow = DigitalNetSample(sobol; R = FixedDigitShift(UInt16.(shift .>> 16), 16))
    @test QuasiMonteCarlo.sample(n, d, narrow, UInt32) == (QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol), UInt32) .⊻ shift) .& 0xffff0000
    @test_throws ArgumentError("requested 4 dimensions, but the digit shift has 3 entries") QuasiMonteCarlo.sample(n, d, DigitalNetSample(sobol; R = FixedDigitShift(shift[1:3], 32)), UInt32)
    # The pad must fit both the shift words and the generating-matrix words.
    @test_throws ArgumentError("pad = 33 digits do not fit in a 32-bit word") FixedDigitShift(shift, 33)
    @test_throws ArgumentError FixedDigitShift(shift, 0)
    @test_throws ArgumentError("pad = 40 digits do not fit in a 32-bit word") DigitalNetSample(sobol; R = FixedDigitShift(zeros(UInt64, d), 40))
    # It draws nothing, so design matrices would repeat one point set.
    held = QuasiMonteCarlo.scramble_generators(sobol, d, DigitalShift(base = 2, pad = 8))
    @test_throws ArgumentError DesignMatrix(n, d, held, 2)
    @test_throws ArgumentError generate_design_matrices(n, d, held, 2)
    @test_throws ArgumentError DesignMatrix(n, d, DigitalNetSample(sobol), FixedDigitShift(shift, 8), 2)
end

"""The entries of `parent`, indexed from 0 along every axis."""
struct ZeroBased{T, N, A <: AbstractArray{T, N}} <: AbstractArray{T, N}
    parent::A
end
Base.size(array::ZeroBased) = size(array.parent)
Base.axes(array::ZeroBased) = map(axis -> 0:(length(axis) - 1), axes(array.parent))
Base.getindex(array::ZeroBased{T, N}, indices::Vararg{Int, N}) where {T, N} = array.parent[(indices .+ 1)...]

@testset "DigitalNetSample needs one-based words of a concrete unsigned type" begin
    C = UInt8[0x80 0x40; 0x80 0xc0]
    # Dimension 1 starts 0, 1/2; a Float64 keeps 53 digits, so 0 is the cell midpoint 2^-54.
    @test QuasiMonteCarlo.sample(2, 1, DigitalNetSample(C), UInt8) == [0x00 0x80]
    @test QuasiMonteCarlo.sample(2, 1, DigitalNetSample(C)) == [2.0^-54 0.5]
    @test axes(ZeroBased(C)) == (0:1, 0:1)
    @test ZeroBased(C)[0, 1] == C[1, 2]
    for bad in (ZeroBased(C), Matrix{Unsigned}(C))
        @test_throws ArgumentError DigitalNetSample(bad)
        # The check runs before the pad check, which needs the width of the words.
        @test_throws ArgumentError DigitalNetSample(bad; R = DigitalShift(base = 2, pad = 8))
        # The check runs before the scramble draws from its RNG.
        rng = Xoshiro(6)
        @test_throws ArgumentError QuasiMonteCarlo.scramble_generators(bad, 1, MatousekScramble(base = 2, pad = 8, rng = rng))
        @test rand(rng) == rand(Xoshiro(6))
    end
    @test_throws ArgumentError("generating matrices need one-based axes, but have axes (0:1, 0:1)") DigitalNetSample(ZeroBased(C))
    @test_throws ArgumentError(
        "generating matrices need a concrete fixed-width unsigned element type such as UInt64, whose width sets the digit positions, but have element type Unsigned"
    ) DigitalNetSample(Matrix{Unsigned}(C))
    shift = UInt8[0x40, 0x80]
    @test QuasiMonteCarlo.sample(2, 2, DigitalNetSample(C; R = FixedDigitShift(shift, 8)), UInt8) == [0x40 0xc0; 0x80 0x00]
    for bad in (ZeroBased(shift), Vector{Unsigned}(shift))
        @test_throws ArgumentError FixedDigitShift(bad, 8)
    end
end

"""The digits `(M a + c) mod base` of each column `a` of `digits`, from scalar sums over the entries of `M`."""
function affine_reference(digits, M, c, base)
    return [mod(sum(M[k, l] * digits[l, i] for l in axes(M, 2)) + c[k], base) for k in axes(digits, 1), i in axes(digits, 2)]
end

@testset "MatousekScramble digits equal a scalar affine reference" begin
    n, d = 50, 3
    # Base 2 with at most 64 or at most 128 digits scrambles packed words; other inputs use the modular product.
    for base in (2, 3), pad in (1, 5, 32, 63, 64, 65, 127, 128, 129)
        origin = rand(Xoshiro(pad), 0:(base - 1), pad, n, d)
        random = similar(origin)
        QuasiMonteCarlo.randomize_bits!(random, origin, MatousekScramble(; base, pad, rng = Xoshiro(7)))
        rng = Xoshiro(7)
        @test random == stack(s -> affine_reference(origin[:, :, s], QuasiMonteCarlo.getmatousek(rng, pad, base)..., base), 1:d)
    end
end

"""Bytes that a warm `randomize_bits!` call for `R` allocates on `R.pad × n` random digits in one dimension."""
function scramble_allocations(R, n)
    origin = rand(Xoshiro(1), 0:(R.base - 1), Int(R.pad), n, 1)
    random = similar(origin)
    QuasiMonteCarlo.randomize_bits!(random, origin, R)
    return @allocated QuasiMonteCarlo.randomize_bits!(random, origin, R)
end

@testset "MatousekScramble in base 2 allocates no digit matrix product" begin
    # The modular product of 32 digits of 4096 points allocates a 32 × 4096 matrix of `Int`.
    @test scramble_allocations(MatousekScramble(base = 3, pad = 32, rng = Xoshiro(2)), 4096) >= 32 * 4096 * sizeof(Int)
    # Packed words allocate only the draws: 17760 bytes measured on 64-bit Julia 1.13.
    @test scramble_allocations(MatousekScramble(base = 2, pad = 32, rng = Xoshiro(2)), 4096) <= 2 * 17760
end

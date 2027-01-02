using QuasiMonteCarlo, Random, Test

const Sobol = QuasiMonteCarlo.Sobol

"""Largest Sobol index, as an `Int64` so that the tests also run with 32-bit `Int`."""
const LAST_INDEX = Int64(2)^32 - 1

"""
    first_two_directions() -> Matrix{UInt32}

Return the direction words of Sobol dimensions 1 and 2 from their definitions, with no Sobol.jl table.
Entry `[i, k]` is direction `mₖ / 2^k` of dimension `i`, times `2^32`.
Dimension 1 has `mₖ = 1`.
Dimension 2 has the primitive polynomial `x + 1` and `m₁ = 1`, so `mₖ = mₖ₋₁ ⊻ 2mₖ₋₁`.
"""
function first_two_directions()
    dimension_two = UInt32[]
    m = UInt64(1)
    for k in 1:32
        push!(dimension_two, UInt32(m << (32 - k)))
        m ⊻= m << 1
    end
    dimension_one = [UInt32(1) << (32 - k) for k in 1:32]
    return permutedims(hcat(dimension_one, dimension_two))
end

"""
    gray_code_point(directions, index) -> Vector{Float64}

Return the Sobol point of `index`: the XOR of direction `k + 1` for each set bit `k` of the Gray code of `index`.
"""
function gray_code_point(directions::AbstractMatrix{UInt32}, index::Integer)
    gray = UInt32(index ⊻ (index >> 1))
    word(row) = reduce(⊻, (directions[row, k + 1] for k in 0:31 if isodd(gray >> k)); init = UInt32(0))
    return [word(row) / 2.0^32 for row in axes(directions, 1)]
end

"""
    stepped_sequence(d, count) -> Matrix{Float64}

Return the Sobol points of indices `0:(count - 1)`: the origin, then `count - 1` calls of Sobol.jl's public `next!`.
"""
function stepped_sequence(d::Integer, count::Integer)
    sequence = Sobol.SobolSeq(d)
    return reduce(hcat, [[zeros(d)]; [Sobol.next!(sequence) for _ in 1:(count - 1)]])
end

"""
    same_points(a, b) -> Bool

Return `true` if `a` and `b` have one size and differ by at most `2^-40` in each entry.
A scramble with 32 digits puts distinct points at least `2^-32` apart, so this tolerance separates any two cells.
"""
same_points(a::AbstractMatrix, b::AbstractMatrix) = size(a) == size(b) && maximum(abs.(a .- b); init = 0.0) <= 2.0^-40

"""A randomization that does not declare `pointwise_randomization`."""
struct UndeclaredRandomization <: RandomizationMethod end

@testset "Sobol index ranges: hand-worked points" begin
    # Dimension 1 is the base-2 van der Corput sequence in Gray-code order.
    @test sample(0:7, 1, SobolSample()) == [0 4 6 2 3 7 5 1] ./ 8
    # Dimension 2 has the directions 1/2, 3/4 and 5/8 for its first three bits.
    @test sample(0:7, 2, SobolSample()) == [0 4 6 2 3 7 5 1; 0 4 2 6 3 7 1 5] ./ 8
    @test sample(5:5, 2, SobolSample()) == reshape([7 / 8, 7 / 8], 2, 1)
    @test sample(3:6, 2, SobolSample()) == sample(0:7, 2, SobolSample())[:, 4:7]

    # The Gray code of 2^k sets bits k and k - 1, so dimension 1 has 1/2^(k + 1) + 1/2^k.
    @test sample(1:1, 1, SobolSample()) == [1 / 2;;]
    for k in 1:31
        index = Int64(2)^k
        @test sample(index:index, 1, SobolSample()) == [3 / 2.0^(k + 1);;]
    end
    # The Gray code of 2^32 - 1 sets bit 31 alone.
    @test sample(LAST_INDEX:LAST_INDEX, 1, SobolSample()) == [2.0^-32;;]
end

@testset "Sobol index ranges: direction fixture matches the hand-worked directions" begin
    directions = first_two_directions()
    @test directions[:, 1:3] == UInt32[0x80000000 0x40000000 0x20000000; 0x80000000 0xc0000000 0xa0000000]
    @test reduce(hcat, gray_code_point(directions, index) for index in 0:7) == sample(0:7, 2, SobolSample())
end

@testset "Sobol index ranges equal the columns of the stepped sequence" begin
    d, count = 5, 1100
    reference = stepped_sequence(d, count)
    @test sample(0:(count - 1), d, SobolSample()) == reference
    for range in (0:0, 1:1, 3:17, 63:64, 511:513, 1000:1099, 64:127)
        @test sample(range, d, SobolSample()) == reference[:, range .+ 1]
    end
    rng = Xoshiro(2024)
    for _ in 1:50
        first_index = rand(rng, 0:(count - 1))
        range = first_index:rand(rng, first_index:(count - 1))
        @test sample(range, d, SobolSample()) == reference[:, range .+ 1]
    end
    # Other range types give the same points.
    @test sample(Base.OneTo(8), d, SobolSample()) == reference[:, 2:9]
    @test sample(Int32(3):Int32(9), d, SobolSample()) == reference[:, 4:10]
    @test sample(UInt64(3):UInt64(9), d, SobolSample()) == reference[:, 4:10]
    # Batches put side by side give the long sequence.
    @test reduce(hcat, [sample((128k):(128k + 127), d, SobolSample()) for k in 0:7]) == reference[:, 1:1024]
end

@testset "sample(n) returns the indices that skip selects" begin
    for d in (1, 3)
        for m in 1:10
            n = 2^m
            @test sample(n, d, SobolSample()) == sample(n:(2n - 1), d, SobolSample())
        end
        # Sobol.jl skips 2^floor(log2(n + 1)) - 1 points for any n.
        for n in (1, 3, 5, 6, 7, 100, 1000)
            first_index = prevpow(2, n + 1)
            @test sample(n, d, SobolSample()) == sample(first_index:(first_index + n - 1), d, SobolSample())
        end
    end
    @test sample(16, 2, SobolSample(), Float32) == sample(16:31, 2, SobolSample(), Float32)
    @test sample(0:7, 2, SobolSample(), Float32) isa Matrix{Float32}
    @test sample(0:7, 2, SobolSample(), Float32) == Float32.(sample(0:7, 2, SobolSample()))
end

@testset "Sobol index ranges far out agree with stepping from a nearby start" begin
    directions = first_two_directions()
    for far in ((2^30 - 40):(2^30 + 40), (LAST_INDEX - 70):LAST_INDEX)
        # Dimensions 1 and 2 against the Gray-code formula with the hand-built directions.
        @test sample(far, 2, SobolSample()) == reduce(hcat, gray_code_point(directions, index) for index in far)
        # Dimensions 3 to 8: a start 100 indices earlier steps into the same points.
        nearby = (first(far) - 100):last(far)
        @test sample(far, 8, SobolSample()) == sample(nearby, 8, SobolSample())[:, 101:end]
    end
end

@testset "$name Sobol index range equals the columns of the randomized long sequence" for (name, randomization) in (
        "NoRand" => seed -> NoRand(),
        "Shift" => seed -> Shift(rng = Xoshiro(seed)),
        "DigitalShift" => seed -> DigitalShift(base = 2, rng = Xoshiro(seed)),
        "MatousekScramble" => seed -> MatousekScramble(base = 2, rng = Xoshiro(seed)),
        "OwenScramble" => seed -> OwenScramble(base = 2, rng = Xoshiro(seed)),
    )
    sampler(seed) = SobolSample(R = randomization(seed))
    @test QuasiMonteCarlo.pointwise_randomization(randomization(1))
    d, count = 4, 1024
    for seed in 1:3
        long = sample(0:(count - 1), d, sampler(seed))
        for range in (0:0, 5:5, 3:17, 256:511, 700:1023)
            @test same_points(sample(range, d, sampler(seed)), long[:, range .+ 1])
        end
        # The skip relation holds after randomization too.
        @test same_points(sample(64, d, sampler(seed)), sample(64:127, d, sampler(seed)))
        if name != "NoRand"
            @test !same_points(long, sample(0:(count - 1), d, SobolSample()))
        end
    end
    # A far range: the randomization does not depend on the index.
    far = (2^30 - 8):(2^30 + 8)
    nearby = (first(far) - 16):last(far)
    @test same_points(sample(far, d, sampler(9)), sample(nearby, d, sampler(9))[:, 17:end])
end

@testset "Sobol index ranges reject bad input" begin
    @test_throws ArgumentError("Sobol indices must lie in 0:$LAST_INDEX, got -1:3") sample(-1:3, 2, SobolSample())
    @test_throws ArgumentError sample(0:(LAST_INDEX + 1), 2, SobolSample())
    @test_throws ArgumentError sample((LAST_INDEX + 1):(LAST_INDEX + 1), 2, SobolSample())
    @test !QuasiMonteCarlo.pointwise_randomization(UndeclaredRandomization())
    @test_throws ArgumentError sample(0:3, 2, SobolSample(R = UndeclaredRandomization()))
    @test_throws ArgumentError("OwenScramble has base 3, but the sequence has base 2") sample(0:8, 2, SobolSample(R = OwenScramble(base = 3)))
end

@testset "An empty Sobol index range draws nothing" begin
    @test size(sample(5:4, 3, SobolSample())) == (3, 0)
    rng = Xoshiro(1)
    @test size(sample(5:4, 2, SobolSample(R = Shift(rng = rng)))) == (2, 0)
    @test rand(rng) == rand(Xoshiro(1))
end

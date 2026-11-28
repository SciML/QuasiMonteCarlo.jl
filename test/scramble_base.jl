using QuasiMonteCarlo, Random, Test

"""The `ArgumentError` for a `scramble` of base `scramble_base` on a sequence of base `sequence_base`."""
function mismatch(scramble::Symbol, scramble_base::Integer, sequence_base::Integer)
    return ArgumentError("$scramble has base $scramble_base, but the sequence has base $sequence_base")
end

"""
Whether `points` puts one point in each ninth of the unit interval.
A point on a ninth's lower edge can round to just below it, so a nudge of 1e-12 moves it back.
"""
ninths(points::AbstractArray{<:Real}) = sort(floor.(Int, 9 .* vec(points) .+ 1.0e-12)) == 0:8

@testset "Samplers reject a scramble in another base" begin
    # Nine Sobol points and 27 Faure points are valid sizes, so only the base mismatch can throw.
    @test_throws mismatch(:OwenScramble, 3, 2) QuasiMonteCarlo.sample(9, 2, SobolSample(R = OwenScramble(base = 3)))
    @test_throws mismatch(:OwenScramble, 2, 3) QuasiMonteCarlo.sample(27, 3, FaureSample(R = OwenScramble(base = 2)))
    @test_throws mismatch(:MatousekScramble, 5, 3) QuasiMonteCarlo.sample(27, 3, FaureSample(R = MatousekScramble(base = 5)))
    @test_throws mismatch(:DigitalShift, 2, 3) QuasiMonteCarlo.sample(9, 1, VanDerCorputSample(base = 3, R = DigitalShift(base = 2)))
    @test_throws mismatch(:OwenScramble, 3, 2) DesignMatrix(9, 2, SobolSample(), OwenScramble(base = 3), 2)
    @test_throws mismatch(:MatousekScramble, 3, 2) DesignMatrix(9, 2, SobolSample(R = MatousekScramble(base = 3)), 2)
    @test size(QuasiMonteCarlo.sample(27, 3, FaureSample(R = OwenScramble(base = 3)))) == (3, 27)
end

@testset "A matching-base scramble of a van der Corput sample keeps one point per ninth" begin
    # 1/3 + 2/9 rounds to just below 5/9.
    @test ninths([(0:4) ./ 9; 1 / 3 + 2 / 9; (6:8) ./ 9])
    @test !ninths([0.0, 0.11, 2 / 9, 3 / 9, 4 / 9, 5 / 9, 6 / 9, 7 / 9, 8 / 9])
    for scramble in (OwenScramble, MatousekScramble, DigitalShift), seed in 1:3
        points = QuasiMonteCarlo.sample(9, 1, VanDerCorputSample(base = 3, R = scramble(base = 3, pad = 4, rng = Xoshiro(seed))))
        @test points isa AbstractVector && length(points) == 9 && ninths(points)
        matrices = collect(DesignMatrix(9, 1, VanDerCorputSample(base = 3), scramble(base = 3, pad = 4, rng = Xoshiro(seed)), 2))
        @test length(matrices) == 2 && all(size(matrix) == (1, 9) && ninths(matrix) for matrix in matrices)
    end
end

@testset "HaltonSample rejects a one-base scramble in more than one dimension" begin
    for scramble in (OwenScramble(base = 2), MatousekScramble(base = 2), DigitalShift(base = 2))
        @test_throws ArgumentError QuasiMonteCarlo.sample(16, 2, HaltonSample(R = scramble))
        @test_throws ArgumentError DesignMatrix(16, 2, HaltonSample(R = scramble), 2)
    end
    @test size(QuasiMonteCarlo.sample(16, 2, HaltonSample(R = Shift()))) == (2, 16)
    # One coordinate is a base-2 sequence, so only a base-2 scramble fits.
    @test size(QuasiMonteCarlo.sample(16, 1, HaltonSample(R = OwenScramble(base = 2)))) == (1, 16)
    matrices = collect(DesignMatrix(16, 1, HaltonSample(R = OwenScramble(base = 2)), 2))
    @test length(matrices) == 2 && all(size(matrix) == (1, 16) for matrix in matrices)
    @test_throws ArgumentError QuasiMonteCarlo.sample(16, 1, HaltonSample(R = OwenScramble(base = 3)))
    @test_throws ArgumentError DesignMatrix(16, 1, HaltonSample(R = OwenScramble(base = 3)), 2)
end

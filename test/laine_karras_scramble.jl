using QuasiMonteCarlo, Random, Test
using LinearAlgebra: Symmetric
using OffsetArrays: OffsetArray

struct CustomPointMatrix{T} <: AbstractMatrix{T}
    points::Matrix{T}
end

Base.size(matrix::CustomPointMatrix) = size(matrix.points)
Base.getindex(matrix::CustomPointMatrix, row::Integer, column::Integer) = matrix.points[row, column]
QuasiMonteCarlo.randomize(matrix::CustomPointMatrix, scramble::ScrambleMethod) = randomize(matrix.points, scramble)

"""
    through_digits(points, scramble) -> Matrix

Scramble the `d × n` matrix `points` through the digit arrays, the path that every point type has.
"""
function through_digits(points::AbstractMatrix{T}, scramble::ScrambleMethod) where {T <: Real}
    bits = QuasiMonteCarlo.unif2bits(permutedims(points), scramble.base, pad = scramble.pad)
    random_bits = QuasiMonteCarlo.randomize_bits!(similar(bits), bits, scramble)
    return permutedims([QuasiMonteCarlo.bits2unif(T, view(random_bits, :, i), scramble.base) for i in CartesianIndices(axes(bits)[2:3])])
end

@testset "base-2 packed words match the digit arrays" begin
    for T in (Float16, Float32, Float64), pad in (0, 1, 8, 11, 24, 32, 53, 64)
        edges = T[0 prevfloat(one(T)) eps(T) 1 // 2; nextfloat(zero(T)) prevfloat(T(1 // 2)) 0 1 // 4; 1 // 8 0 prevfloat(one(T)) floatmin(T)]
        points = hcat(edges, rand(Xoshiro(0), T, 3, 100))
        scrambles = pad <= 32 ? (OwenScramble, LaineKarrasScramble) : (OwenScramble,)
        for Scramble in scrambles
            scramble() = Scramble(base = 2, pad = pad, rng = Xoshiro(1))
            @test randomize(points, scramble()) == through_digits(points, scramble())
        end
    end
end

@testset "base-2 packed scrambles accept overlapping views" begin
    for Scramble in (OwenScramble, LaineKarrasScramble)
        buffer = reshape([0.1, 0.2, 0.9, 0.0], :, 1)
        origin = view(buffer, 1:3, :)
        destination = view(buffer, 2:4, :)
        scramble() = Scramble(base = 2, pad = 1, rng = Xoshiro(1))
        expected = permutedims(through_digits(permutedims(origin), scramble()))
        QuasiMonteCarlo.randomize!(destination, origin, scramble())
        @test destination == expected
    end
end

@testset "base-2 scrambles preserve the second digit with BigInt bases" begin
    setprecision(BigFloat, 8) do
        points = [prevfloat(0.5);;]
        @test QuasiMonteCarlo.unif2bits(only(points), big(2), pad = 2) == [0, 0]
        for Scramble in (OwenScramble, LaineKarrasScramble)
            scramble() = Scramble(base = big(2), pad = big(2), rng = Xoshiro(1))
            expected = through_digits(points, scramble())
            @test randomize(points, scramble()) == expected
            destination = similar(points)
            QuasiMonteCarlo.randomize!(destination, points, scramble())
            @test destination == expected
        end
    end
end

@testset "base-2 randomize matches the transposed randomize!" begin
    for T in (Float16, Float32, Float64), Scramble in (OwenScramble, LaineKarrasScramble), pad in (1, 11, 24, 32)
        points = rand(Xoshiro(2), T, 5, 40)
        scramble() = Scramble(base = 2, pad = pad, rng = Xoshiro(1))
        transposed = similar(permutedims(points))
        QuasiMonteCarlo.randomize!(transposed, permutedims(points), scramble())
        result = randomize(points, scramble())
        @test result == permutedims(transposed)
        @test !Base.mightalias(result, points)
        @test randomize(points, Scramble(base = big(2), pad = pad, rng = Xoshiro(1))) == result
    end
end

@testset "base-2 randomize expands symmetric inputs" begin
    points = [0.125 0.25; 0.25 0.5]
    for Scramble in (OwenScramble, LaineKarrasScramble)
        scramble() = Scramble(base = 2, pad = 2, rng = Xoshiro(1))
        @test randomize(Symmetric(points), scramble()) == randomize(points, scramble())
    end
end

@testset "base-2 randomize preserves offset axes" begin
    points = [0.125 0.25 0.75; 0.25 0.5 0.875]
    offset_points = OffsetArray(points, 0:1, -1:1)
    for Scramble in (OwenScramble, LaineKarrasScramble)
        scramble() = Scramble(base = 2, pad = 4, rng = Xoshiro(1))
        result = randomize(offset_points, scramble())
        @test axes(result) == axes(offset_points)
        @test parent(result) == randomize(points, scramble())
    end
end

@testset "base-2 randomize honors custom matrix dispatch" begin
    points = [0.125 0.25 0.75; 0.25 0.5 0.875]
    for Scramble in (OwenScramble, LaineKarrasScramble)
        scramble() = Scramble(base = 2, pad = 4, rng = Xoshiro(1))
        @test randomize(CustomPointMatrix(points), scramble()) == randomize(points, scramble())
    end
end

@testset "base-2 randomize avoids root storage for empty inputs" begin
    points = Matrix{Float64}(undef, 4096, 0)
    for Scramble in (OwenScramble, LaineKarrasScramble)
        scramble = Scramble(base = 2, rng = Xoshiro(1))
        expected_rng = Xoshiro(1)
        rand(expected_rng, UInt64)
        @test size(randomize(points, scramble)) == size(points)
        @test rand(scramble.rng, UInt64) == rand(expected_rng, UInt64)
        @test (@allocated randomize(points, scramble)) < sizeof(UInt64) * size(points, 1)
    end
end

@testset "LaineKarrasScramble: nested bijection of the digit grid" begin
    pad = 10
    grid = reshape(((0:(2^pad - 1)) .+ 0.5) ./ 2^pad, 1, :)
    for seed in 1:20
        scrambled = randomize(grid, LaineKarrasScramble(base = 2, pad = pad, rng = Xoshiro(seed)))
        @test sort(vec(scrambled)) == vec(grid)
        cells = floor.(Int, 2^pad .* vec(scrambled))
        # Two inputs share exactly as many leading digits after the scramble as before.
        shared(a::Integer, b::Integer) = leading_zeros(xor(a, b))
        @test all(shared(i - 1, j - 1) == shared(cells[i], cells[j]) for i in 1:50, j in 1:(2^pad))
    end
end

@testset "LaineKarrasScramble: a net stays a net" begin
    m = 8
    net = sample(2^m, 2, SobolSample())
    truncated = randomize(net, LaineKarrasScramble(base = 2, pad = 0, rng = Xoshiro(1)))
    @test all(==(0.5), truncated)
    for seed in 1:20
        scrambled = randomize(net, LaineKarrasScramble(base = 2, rng = Xoshiro(seed)))
        for a in 0:m
            @test allunique((floor(Int, 2^a * x), floor(Int, 2^(m - a) * y)) for (x, y) in eachcol(scrambled))
        end
    end
end

@testset "LaineKarrasScramble: finite grid average" begin
    pad = UInt8(1)
    midpoints = [
        QuasiMonteCarlo.word_midpoint(Float64, QuasiMonteCarlo.laine_karras_word(0x00000000, root, pad), pad)
            for root in (0x0000000000000000, 0x8000000000000000)
    ]
    @test sort(midpoints) == [1 // 4, 3 // 4]
    @test sum(abs2, midpoints) / length(midpoints) == 5 // 16
end

@testset "LaineKarrasScramble: each shift prefix gives a different marginal cell" begin
    pad = 8
    grid = 0:(2^pad - 1)
    for permutation_seed in (0x00000000, 0x00000007, 0xffffffff), word in (0x00000000, 0x84f1c923)
        cells = map(grid) do shift_prefix::Integer
            root = (UInt64(shift_prefix) << (64 - pad)) | UInt64(permutation_seed)
            return QuasiMonteCarlo.laine_karras_word(word, root, pad) >> (32 - pad)
        end
        @test sort!(cells) == grid
    end
end

@testset "LaineKarrasScramble: interface" begin
    points = sample(32, 4, SobolSample())
    scramble() = LaineKarrasScramble(base = 2, rng = Xoshiro(3))
    @test randomize(points[1:2, 1:5], scramble()) == randomize(points, scramble())[1:2, 1:5]
    @test randomize(points, LaineKarrasScramble(base = 2, rng = Xoshiro(4))) != randomize(points, scramble())
    @test size(sample(16, 3, SobolSample(R = scramble()))) == (3, 16)
    matrices = generate_design_matrices(16, 3, SobolSample(R = scramble()), 2)
    @test length(matrices) == 2 && matrices[1] != matrices[2]
    @test LaineKarrasScramble{Int32}(base = 2, pad = 8).pad isa Int32
    @test LaineKarrasScramble(2, 8, Xoshiro(1)).pad == 8
    @test_throws ArgumentError LaineKarrasScramble(base = 3)
    @test_throws ArgumentError LaineKarrasScramble(base = 2, pad = 33)
    @test_throws DomainError randomize([1.0;;], scramble())
    for invalid_point in (1.0, NaN, -1 // 8), pad in (0, 1)
        invalid_points = [invalid_point;;]
        invalid_scramble = LaineKarrasScramble(base = 2, pad = pad)
        expected = DomainError(invalid_point, "LaineKarrasScramble needs coordinates in [0, 1)")
        @test_throws expected randomize(invalid_points, invalid_scramble)
        @test_throws expected QuasiMonteCarlo.randomize!(similar(invalid_points), invalid_points, invalid_scramble)
    end
    @test_throws DomainError randomize([1.0;;], OwenScramble(base = 2))
    @test_throws DimensionMismatch QuasiMonteCarlo.randomize_bits!(zeros(Int, 33, 1, 1), zeros(Int, 33, 1, 1), scramble())
    one_digit = LaineKarrasScramble(base = 2, pad = 1, rng = Xoshiro(3))
    @test_throws DimensionMismatch QuasiMonteCarlo.randomize_bits!(zeros(Int, 2, 1, 1), zeros(Int, 2, 1, 1), one_digit)
    @test_throws ArgumentError sample(9, 2, FaureSample(R = scramble()))
end

@testset "LaineKarrasScramble: reject mismatched digit buffers before writing" begin
    origin = zeros(Int, 2, 1, 1)
    for destination_pad in (1, 3)
        destination = fill(-1, destination_pad, 1, 1)
        scramble = LaineKarrasScramble(base = 2, pad = 2, rng = Xoshiro(1))
        @test_throws DimensionMismatch QuasiMonteCarlo.randomize_bits!(destination, origin, scramble)
        @test all(==(-1), destination)
        @test rand(scramble.rng, UInt64) == rand(Xoshiro(1), UInt64)
    end
end

using QuasiMonteCarlo, Random, Statistics, Test
using SparseArrays: SparseMatrixCSC, sparse

"""
    shared_digits(x::AbstractVector{<:Integer}, y::AbstractVector{<:Integer}) -> Int

Return the number of leading digits that `x` and `y` share.
"""
shared_digits(x::AbstractVector{<:Integer}, y::AbstractVector{<:Integer}) = something(findfirst(x .!= y), length(x) + 1) - 1

"""
    scramble_digits(digit_columns::AbstractMatrix{<:Integer}, base::Integer, seed::Integer) -> Matrix

Scramble each column of the `pad × n` matrix `digit_columns` with one `OwenScramble` seeded by `seed`.
"""
function scramble_digits(digit_columns::AbstractMatrix{<:Integer}, base::Integer, seed::Integer)
    origin = reshape(digit_columns, size(digit_columns, 1), :, 1)
    scramble = OwenScramble(base = base, pad = oftype(base, size(digit_columns, 1)), rng = Xoshiro(seed))
    return QuasiMonteCarlo.randomize_bits!(similar(origin), origin, scramble)[:, :, 1]
end

@testset "OwenScramble: hash reference values" begin
    # Moremur of γ, 2γ and 1, from a C build of Evensen's reference code.
    @test QuasiMonteCarlo.mix64(0x00) == 0xb70fb2cc55af013f
    @test QuasiMonteCarlo.mix64(QuasiMonteCarlo.GOLDEN_GAMMA) == 0x48351dbe177366f6
    @test QuasiMonteCarlo.mix64(0x01 - QuasiMonteCarlo.GOLDEN_GAMMA) == 0x3c02aa47758292bd
    @test QuasiMonteCarlo.node_shift(UInt64(0), 3) == 0
    @test QuasiMonteCarlo.node_shift(typemax(UInt64), 3) == 2
    @test QuasiMonteCarlo.nested_word(UInt64(0), QuasiMonteCarlo.root_node(UInt64(0), 1), Int32(4)) == 0x7000000000000000
    # The gap between sibling hashes must depend on the parent; a hash linear in its key fails this.
    parents = rand(Xoshiro(1), UInt64, 1000)
    @test allunique(QuasiMonteCarlo.child_node(parent, 1) - QuasiMonteCarlo.child_node(parent, 0) for parent in parents)
end

@testset "OwenScramble: nested bijection of each digit grid" begin
    # Checked on digits, as `unif2bits` does not round-trip every base-3 fraction.
    for (base, pad) in ((2, 10), (3, 6), (5, 4), (4, 4), (6, 3), (10, 2))
        grid = stack(reverse(digits(k; base, pad)) for k in 0:(base^pad - 1)) # sorted columns
        scrambled = scramble_digits(grid, base, 3)
        @test sortslices(scrambled, dims = 2) == grid
        @test all(
            shared_digits(view(grid, :, i), view(grid, :, j)) == shared_digits(view(scrambled, :, i), view(scrambled, :, j))
                for i in 1:100, j in axes(grid, 2)
        )
        # Unlike a digital shift, the last digit's shift varies with the digits above it.
        @test !allequal(mod.(scrambled[end, :] .- grid[end, :], base))
        @test scrambled != scramble_digits(grid, base, 4)
    end
end

@testset "OwenScramble: digit sums do not overflow" begin
    # 126 plus a shift of 2 or more exceeds typemax(Int8).
    top_digits = fill(Int8(126), 4, 50)
    @test all(0 .<= scramble_digits(top_digits, Int8(127), 1) .< 127)
    # Digits whose scaled values straddle `scaled + root shift == base` must keep distinct images.
    # The largest prime below 2^64.
    huge_base = 0xffffffffffffffc5
    root = QuasiMonteCarlo.root_node(rand(Xoshiro(1), UInt64), 1)
    root_shift = QuasiMonteCarlo.node_shift(root, huge_base)
    inverse = invmod(big(QuasiMonteCarlo.node_multiplier(root, QuasiMonteCarlo.DigitBase(huge_base))), huge_base)
    straddle = [UInt64(mod(big(scaled) * inverse, huge_base)) for scaled in (huge_base - root_shift - 1, huge_base - root_shift)]
    @test root_shift >= 2
    @test scramble_digits(permutedims(straddle), huge_base, 1) == [huge_base - 1 0]
    @test QuasiMonteCarlo.add_mod(huge_base - 1, huge_base - 1, huge_base) == huge_base - 2
    @test QuasiMonteCarlo.add_mod(UInt8(3), UInt8(4), UInt8(5)) == 2
    @test QuasiMonteCarlo.add_mod(UInt8(1), UInt8(2), UInt8(5)) == 3
    @test_throws DomainError(UInt64(5), "a base-5 digit must lie in 0:4") QuasiMonteCarlo.permute_digit(UInt64(1), UInt64(5), QuasiMonteCarlo.DigitBase(5))
end

@testset "OwenScramble: the multiplier draw inlines into each digit permutation" begin
    # A call per digit made base-2 `randomize` about 9% slower.
    typed = string(only(code_typed(QuasiMonteCarlo.permute_digit, (UInt64, UInt64, QuasiMonteCarlo.DigitBase))))
    @test !occursin(r"invoke.*node_multiplier", typed)
end

@testset "OwenScramble: constructors keep the requested integer type" begin
    for scramble in (OwenScramble{Int32}(2, 32, Xoshiro(1)), OwenScramble{Int32}(base = 2, pad = 32, rng = Xoshiro(1)))
        inferred = OwenScramble(base = Int32(2), pad = Int32(32), rng = Xoshiro(1))
        @test scramble isa OwenScramble{Int32} && scramble.base === Int32(2) && scramble.pad === Int32(32)
        @test randomize([0.1 0.6; 0.3 0.8], scramble) == randomize([0.1 0.6; 0.3 0.8], inferred)
    end
    @test OwenScramble(base = Int16(2), pad = Int32(8)) isa OwenScramble{Int32}
    @test_throws ArgumentError("OwenScramble needs a base in 2:typemax(UInt64), got 1") OwenScramble(base = 1)
    @test_throws ArgumentError OwenScramble{Int32}(base = 0)
    @test_throws ArgumentError OwenScramble(base = big(2)^64, pad = big(1))
    @test OwenScramble(base = big(typemax(UInt64)), pad = big(1)).base == typemax(UInt64)
end

@testset "OwenScramble: a composite base scrambles each quarter to one quarter" begin
    quarters = randomize(reshape([0.0, 0.25, 0.5, 0.75], 1, :), OwenScramble(base = 4, pad = 3, rng = Xoshiro(1)))
    @test sort(vec(floor.(Int, 4 .* quarters))) == 0:3
    grid = reshape((0:63) ./ 64, 1, :)
    @test sort(vec(floor.(Int, 64 .* randomize(grid, OwenScramble(base = 4, pad = 3, rng = Xoshiro(2)))))) == 0:63
end

@testset "OwenScramble: node permutations are affine with a uniform multiplier" begin
    seeds = 1:6000
    # Base 3 has 3! = 3 · 2 affine maps, so the root permutation must take all six values equally often.
    permutations = [vec(scramble_digits([0 1 2], 3, seed)) for seed in seeds]
    @test all(abs(count(==(permutation), permutations) / length(seeds) - 1 / 6) < 4 * sqrt(5 / 36 / length(seeds)) for permutation in unique(permutations))
    @test length(unique(permutations)) == 6
    # Base 5: the gap between the images of digits 0 and 1 is the multiplier, uniform on 1:4.
    gaps = [mod(-(scramble_digits([0 1], 5, seed)...), 5) for seed in seeds]
    @test all(abs(count(==(gap), gaps) / length(seeds) - 1 / 4) < 4 * sqrt(3 / 16 / length(seeds)) for gap in 1:4)
    # A composite base draws its multiplier only from the units: 1 and 3 for base 4, four of nine for base 10.
    for (base, units) in ((4, 1:2:3), (10, (1, 3, 7, 9)))
        gaps = [mod(-(scramble_digits([0 1], base, seed)...), base) for seed in seeds]
        share = 1 / length(units)
        @test Set(gaps) == Set(units)
        @test all(abs(count(==(gap), gaps) / length(seeds) - share) < 4 * sqrt(share * (1 - share) / length(seeds)) for gap in units)
    end
end

@testset "OwenScramble: sibling nodes draw independent permutations" begin
    # The two points share digit 1 and differ at digit 2, so digit 3 goes through two sibling nodes.
    pair = [0 0; 0 1; 0 0]
    seeds = 1:4000
    for base in (2, 3)
        scrambles = [scramble_digits(pair, base, seed) for seed in seeds]
        @test all(scrambled[1, 1] == scrambled[1, 2] for scrambled in scrambles)
        agreement = mean(scrambled[3, 1] == scrambled[3, 2] for scrambled in scrambles)
        @test abs(agreement - 1 / base) < 4 * sqrt((1 / base) * (1 - 1 / base) / length(seeds))
    end
end

@testset "OwenScramble: a child's permutation is independent of its parent's" begin
    # Digit 1 of these points gives the root's multiplier; digit 2 of point `child` is that child's shift.
    points = [0 1 2; 0 0 0]
    seeds = 1:6000
    scrambles = [scramble_digits(points, 3, seed) for seed in seeds]
    multipliers = [mod(scrambled[1, 2] - scrambled[1, 1], 3) for scrambled in scrambles]
    for child in 1:3
        cells = [(multiplier, scrambled[2, child]) for (multiplier, scrambled) in zip(multipliers, scrambles)]
        @test all(abs(count(==((multiplier, shift)), cells) / length(seeds) - 1 / 6) < 4 * sqrt(5 / 36 / length(seeds)) for multiplier in 1:2, shift in 0:2)
    end
end

@testset "base-2 scrambles of a wide sparse matrix match the dense ones and stay sparse" begin
    # One stored coordinate per point, and three zero coordinates.
    points = sparse(fill(1, 1024), 1:1024, vec(QuasiMonteCarlo.sample(1024, 1, SobolSample())), 4, 1024)
    for Scramble in (OwenScramble, LaineKarrasScramble)
        scramble() = Scramble(base = 2, pad = 16, rng = Xoshiro(19))
        scrambled = randomize(points, scramble())
        @test scrambled isa SparseMatrixCSC
        @test scrambled == randomize(Matrix(points), scramble())
    end
end

@testset "OwenScramble: any point count, and extension keeps drawn points" begin
    points = QuasiMonteCarlo.sample(1000, 3, SobolSample())
    scramble(seed::Integer) = OwenScramble(base = 2, pad = 32, rng = Xoshiro(seed))
    long = randomize(points, scramble(1))
    @test randomize(points[:, 1:37], scramble(1)) == long[:, 1:37]
    @test all(0 .<= long .< 1)
    @test OwenScramble(base = 2).pad == 32
    @test_throws AssertionError QuasiMonteCarlo.randomize!(zeros(3, 10), points, scramble(1))

    # Each scrambled point is uniform: over 4000 seeds, its mean and variance lie within 4 standard errors of ½ and ¹⁄₁₂.
    # The variance check also fails if `randomize` returns its input unchanged.
    draws = [randomize(points[:, 1:3], scramble(seed))[2, 3] for seed in 1:4000]
    @test abs(mean(draws) - 1 / 2) < 4 * sqrt(1 / 12 / length(draws))
    @test abs(var(draws) - 1 / 12) < 4 * sqrt(1 / 180 / length(draws))

    # A design-matrix iterator draws a new seed for each matrix.
    first_matrix, second_matrix = DesignMatrix(1000, 3, SobolSample(R = OwenScramble(base = 2)), 2)
    @test size(first_matrix) == (3, 1000)
    @test first_matrix != second_matrix
end

"""
    digit_array_owen(points::AbstractMatrix{T}, pad::Integer, seed::Integer) where {T <: AbstractFloat} -> Matrix{T}

Scramble the rows of `points` with `OwenScramble(base = 2)` through digit arrays, the path `randomize!` takes for other bases.
"""
function digit_array_owen(points::AbstractMatrix{T}, pad::Integer, seed::Integer) where {T <: AbstractFloat}
    digits = QuasiMonteCarlo.unif2bits(points, 2; pad)
    random_digits = similar(digits)
    QuasiMonteCarlo.randomize_bits!(random_digits, digits, OwenScramble(base = 2, pad = pad, rng = Xoshiro(seed)))
    return [QuasiMonteCarlo.bits2unif(T, @view(random_digits[:, i]), 2) for i in CartesianIndices(points)]
end

@testset "OwenScramble: base-2 floats scramble as the digit arrays do" begin
    for T in (Float16, Float32, Float64), n in (1, 3, 256, 1000), d in (1, 3)
        sobol = permutedims(QuasiMonteCarlo.sample(n, d, SobolSample(), T))
        edges = T[0, nextfloat(zero(T)), prevfloat(one(T))]
        for points in (sobol, rand(Xoshiro(n), T, n, d), repeat(edges, 1, d)), pad in (0, 1, 5, 11, 24, 32, 53, 64, 70), seed in 1:3
            scrambled = similar(points)
            QuasiMonteCarlo.randomize!(scrambled, points, OwenScramble(base = 2, pad = pad, rng = Xoshiro(seed)))
            @test scrambled == digit_array_owen(points, pad, seed)
            @test all(0 .< scrambled .< 1)
        end
    end

    scramble = OwenScramble(base = 2, rng = Xoshiro(1))
    for x in (1.0, -0.25, NaN, Float16(1))
        @test_throws DomainError randomize(fill(x, 1, 2), scramble)
    end

    # Only the seed draw, from the abstractly typed `rng` field, allocates: not one digit array per point.
    allocations = map((16, 4096)) do n
        points = permutedims(QuasiMonteCarlo.sample(n, 4, SobolSample()))
        scrambled = similar(points)
        QuasiMonteCarlo.randomize!(scrambled, points, scramble)
        @allocated QuasiMonteCarlo.randomize!(scrambled, points, scramble)
    end
    @test allocations[1] == allocations[2]
end

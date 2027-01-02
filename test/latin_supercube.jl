using QuasiMonteCarlo, Random, Statistics, Test

"""Rows of the three groups that `group_samplers` builds."""
const GROUP_ROWS = (1:2, 3:5, 6:6)

"""
    group_samplers(seed)

Return three groups with seeded generators: a scrambled Sobol sequence on 2 dimensions, a Latin hypercube on 3 and plain Monte Carlo on 1.
"""
function group_samplers(seed::Integer)
    return (
        2 => SobolSample(R = OwenScramble(base = 2, rng = Xoshiro(seed))),
        3 => LatinHypercubeSample(Xoshiro(seed + 1)),
        1 => RandomSample(Xoshiro(seed + 2)),
    )
end

"""Return the points of each group sampler alone, drawn from fresh copies of its seeded generator."""
group_points(n::Integer, seed::Integer) = Tuple(sample(n, dimensions, sampler) for (dimensions, sampler) in group_samplers(seed))

"""Return `order` with `points == reference[:, order]`, and `nothing` for a column of `points` that `reference` does not hold."""
column_order(points::AbstractMatrix, reference::AbstractMatrix) = [findfirst(==(column), collect(eachcol(reference))) for column in eachcol(points)]

"""
    is_zero_net(points, m) -> Bool

Return `true` if the `2 × 2^m` matrix `points` puts one point in each box `[i/2^a, (i+1)/2^a) × [j/2^(m-a), (j+1)/2^(m-a))`.
"""
function is_zero_net(points::AbstractMatrix, m::Integer)
    return all(0:m) do a
        allunique(zip(floor.(Int, 2^a .* points[1, :]), floor.(Int, 2^(m - a) .* points[2, :])))
    end
end

@testset "LatinSupercubeSample puts each group's points in a run order drawn from rng" begin
    n, seed = 64, 10
    points = sample(n, 6, LatinSupercubeSample(group_samplers(seed)...; rng = Xoshiro(99)))
    @test size(points) == (6, n)
    # `rng` draws one run order per group, in group order.
    run_order_rng = Xoshiro(99)
    for (rows, reference) in zip(GROUP_ROWS, group_points(n, seed))
        order = column_order(points[rows, :], reference)
        @test isperm(something.(order, 0))
        @test order == randperm(run_order_rng, n)
    end
end

@testset "LatinSupercubeSample keeps each group's net and strata" begin
    n = 64
    padded = LatinSupercubeSample(
        2 => SobolSample(R = OwenScramble(base = 2, rng = Xoshiro(6))), 3 => LatinHypercubeSample(Xoshiro(7));
        rng = Xoshiro(8)
    )
    points = sample(n, 5, padded)
    # The first two Sobol coordinates are a (0, 6, 2)-net, in any run order.
    @test is_zero_net(points[1:2, :], 6)
    # Each coordinate has one point in each interval of width 1/n.
    @test all(sort(floor.(Int, n .* row)) == 0:(n - 1) for row in eachrow(points))
end

@testset "For an additive integrand the estimate is the sum of the group estimates" begin
    n = 64
    additive_parts = (x -> x[1] * x[2]^2, x -> sum(sin, x), x -> exp(x[1]))
    integrand(x) = sum(part(x[rows]) for (part, rows) in zip(additive_parts, GROUP_ROWS))
    for seed in 1:5
        points = sample(n, 6, LatinSupercubeSample(group_samplers(seed)...; rng = Xoshiro(seed + 100)))
        group_estimates = [mean(part, eachcol(reference)) for (part, reference) in zip(additive_parts, group_points(n, seed))]
        @test mean(integrand, eachcol(points)) ≈ sum(group_estimates) rtol = 1.0e-12
    end
end

@testset "LatinSupercubeSample is unbiased for an integrand with interactions" begin
    # ∫ x₁x₃ + x₂x₃ + x₁x₂ dx = 3/4 on the unit cube.
    interaction(x) = x[1] * x[3] + x[2] * x[3] + x[1] * x[2]
    sampler = LatinSupercubeSample(
        2 => SobolSample(R = OwenScramble(base = 2, rng = Xoshiro(1))), 1 => LatinHypercubeSample(Xoshiro(2));
        rng = Xoshiro(3)
    )
    estimates = [mean(interaction, eachcol(sample(32, 3, sampler))) for _ in 1:400]
    standard_error = std(estimates) / sqrt(length(estimates))
    @test standard_error > 0
    @test abs(mean(estimates) - 3 / 4) <= 4 * standard_error
end

@testset "Independent run orders pair two fixed groups uniformly" begin
    # Eight unscrambled Sobol points are the midpoints (2k + 1)/16, with mean 1/2.
    @test sort(vec(sample(8, 1, SobolSample()))) == (1:2:15) ./ 16
    # Independent uniform run orders give E[mean(x₁x₂)] = (1/2)² = 1/4.
    # One run order for both groups gives mean(x₁²) = 85/256.
    sampler = LatinSupercubeSample(1 => SobolSample(), 1 => SobolSample(); rng = Xoshiro(5))
    estimates = [mean(prod, eachcol(sample(8, 2, sampler))) for _ in 1:2000]
    standard_error = std(estimates) / sqrt(length(estimates))
    @test abs(mean(estimates) - 1 / 4) <= 4 * standard_error
    @test abs(mean(estimates) - 85 / 256) > 10 * standard_error
end

@testset "LatinSupercubeSample with generate_design_matrices" begin
    sampler = LatinSupercubeSample(1 => SobolSample(), 2 => SobolSample(); rng = Xoshiro(9))
    matrices = generate_design_matrices(16, 3, sampler, 4)
    @test length(matrices) == 4
    @test all(size(matrix) == (3, 16) for matrix in matrices)
    @test allunique(matrices)
    sobol = sample(16, 2, SobolSample())
    for matrix in matrices
        @test sort(matrix[1, :]) == sort(sobol[1, :])
        @test sortslices(matrix[2:3, :]; dims = 2) == sortslices(sobol; dims = 2)
    end
    lower, upper = [0.0, -1.0, 2.0], [1.0, 1.0, 3.0]
    bounded = generate_design_matrices(16, lower, upper, sampler, 2)
    @test all(all(lower .<= matrix .<= upper) for matrix in bounded)
    @test all(matrix isa Matrix{Float32} for matrix in generate_design_matrices(16, 3, sampler, 2, Float32))
end

@testset "LatinSupercubeSample repeats with the same seeds and keeps the element type" begin
    seeded() = LatinSupercubeSample(group_samplers(20)...; rng = Xoshiro(21))
    @test sample(32, 6, seeded()) == sample(32, 6, seeded())
    @test sample(32, 6, seeded(), Float32) isa Matrix{Float32}
    # A van der Corput sampler returns a vector; its group is still one row.
    with_vector = LatinSupercubeSample(1 => VanDerCorputSample(3, NoRand()), 1 => RandomSample(Xoshiro(1)); rng = Xoshiro(2))
    points = sample(9, 2, with_vector)
    @test sort(points[1, :]) == sort(sample(9, 1, VanDerCorputSample(3, NoRand())))
end

@testset "LatinSupercubeSample rejects bad groups" begin
    @test_throws ArgumentError("LatinSupercubeSample needs at least one group") LatinSupercubeSample()
    @test_throws ArgumentError("each group of LatinSupercubeSample needs at least one dimension, got 0") LatinSupercubeSample(0 => RandomSample())
    @test_throws ArgumentError LatinSupercubeSample(2 => RandomSample(), -1 => RandomSample())
    @test_throws MethodError LatinSupercubeSample(2 => 3)
    sampler = LatinSupercubeSample(2 => RandomSample(), 1 => RandomSample())
    @test_throws DimensionMismatch("the groups of LatinSupercubeSample have 3 dimensions in all, but d = 4") sample(8, 4, sampler)
    @test_throws DimensionMismatch sample(8, 2, sampler)
    @test_throws AssertionError sample(0, 3, sampler)
end

using Supposition: Supposition, Data, @check

"""
    property_holds(report::Supposition.SuppositionReport) -> Bool

Return whether the `@check` run behind `report` found no counterexample.

Run each `@check` with `record = false` and assert `@test property_holds(report)`.
Julia 1.10 leaves a nested `SuppositionReport` out of the parent testset's counts, so a counterexample alone does not fail the run there.
"""
property_holds(report::Supposition.SuppositionReport) = something(report.result) isa Supposition.Pass

@testset "OwenScramble: property: property_holds reads a counterexample" begin
    # `broken = true` keeps Supposition from printing the expected counterexample.
    report = @check record = false broken = true db = false function never_holds(digit = Data.Integers(0, 1))
        return false
    end
    @test !property_holds(report)
end

@testset "OwenScramble: property: scramble keeps shared leading digits" begin
    raw_digits = Data.Vectors(Data.Integers{UInt8}(); min_size = 12, max_size = 12)
    report = @check record = false function keeps_shared_digits(
            base = Data.SampledFrom((2, 3, 4, 5, 6, 7, 10)), pad = Data.Integers(1, 12), shared = Data.Integers(0, 12),
            x_raw = raw_digits, y_raw = raw_digits, seed = Data.Integers{UInt32}()
        )
        x = Int.(x_raw[1:pad] .% base)
        y = vcat(x[1:min(shared, pad)], Int.(y_raw[(min(shared, pad) + 1):pad] .% base))
        scrambled = scramble_digits(hcat(x, y), base, seed)
        return all(0 .<= scrambled .< base) && shared_digits(x, y) == shared_digits(scrambled[:, 1], scrambled[:, 2])
    end
    @test property_holds(report)
end

@testset "OwenScramble: property: a prefix of the points scrambles to a prefix" begin
    points = QuasiMonteCarlo.sample(300, 3, SobolSample())
    report = @check record = false function prefix_scrambles_to_prefix(count = Data.Integers(1, 300), seed = Data.Integers{UInt32}())
        scramble() = OwenScramble(base = 2, pad = 32, rng = Xoshiro(seed))
        return randomize(points[:, 1:count], scramble()) == randomize(points, scramble())[:, 1:count]
    end
    @test property_holds(report)
end

# Sampler APIs

## Sample

```@docs
QuasiMonteCarlo.sample
```

## Samplers

Samplers are divided into two subtypes

```@docs
SamplingAlgorithm
```

The extension contracts for `RandomSamplingAlgorithm` and
`DeterministicSamplingAlgorithm` are documented on the [Developer API](@ref
DeveloperAPI) page.

### Deterministic Sampling Algorithm

All `DeterministicSamplingAlgorithm` have `NoRand()` as their default `RandomizationMethod`, see [Randomization methods](@ref Randomization) and [Design Matrices section](@ref DesignMatrices) for more information on randomization.

```@docs
GridSample
```

```@docs
SobolSample
```

!!! warning
    
    The QuasiMonteCarlo.jl package relies on the [Sobol.jl](https://github.com/JuliaMath/Sobol.jl) package to sample Sobol nets. The choice, there is to NOT start the sequence at `0`. This is debatable, see this [issue](https://github.com/JuliaMath/Sobol.jl/issues/31#issuecomment-1528136486) and ref therein for more context.
    To include the origin, give an index range that starts at 0, as below.

`sample(indices, d, SobolSample())` returns the points of a range of Sobol indices.
It does not compute the points before the range, so independent batches of a long sequence can each read their own indices.
With the same random-number generator state, a randomized range equals the matching columns of the randomized long sequence.

```jldoctest
julia> using QuasiMonteCarlo, Random

julia> batches = [sample((1024k):(1024k + 1023), 4, SobolSample()) for k in 0:3];

julia> reduce(hcat, batches) == sample(0:4095, 4, SobolSample())
true

julia> scrambled() = SobolSample(R = OwenScramble(base = 2, rng = Xoshiro(7)));

julia> sample(1024:2047, 4, scrambled()) == sample(0:4095, 4, scrambled())[:, 1025:2048]
true
```

The index convention and the supported randomizations are in the docstring of [`sample`](@ref).

```@docs
DigitalNetSample
read_digital_net
VanDerCorputSample
FaureSample
LatticeRuleSample
HaltonSample
GoldenSample
KroneckerSample
```

### Random Sampling Algorithm

```@docs
RandomSample
LatinHypercubeSample
RandomizedHaltonSample
```

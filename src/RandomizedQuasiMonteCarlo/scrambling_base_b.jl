# * The scrambling codes were first inspired from Owen's `R` implementation that can be found [here](https://artowen.su.domains/code/rsobol.R). * #
#TODO the typing could probably improved, resulting in more type stable (important for QMC computation to be able to use Float32, Float64, Rational, ... for points, and Int64, Int32, Int16 etc for bits etc.)

"""
    ScrambleMethod <: RandomizationMethod

A scramble method randomizes a digital net in an integer base.

# Interface rules

Concrete subtypes must provide the fields `base::Integer`, `pad::Integer`,
and `rng::AbstractRNG`. `base` must match the base of the sequence being
scrambled, and `pad` must be at least `log(base, n)` for a point set with `n`
points. The `randomize` interface preserves the matrix size and keeps points in
the unit box.

The package provides [`DigitalShift`](@ref), [`MatousekScramble`](@ref), and
[`OwenScramble`](@ref). New implementations should add methods to the generic
`randomize`/`randomize!` interface rather than changing sampler methods.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> points = sample(8, 2, FaureSample());

julia> randomized = randomize(points, DigitalShift(base = 2, pad = 4));

julia> size(randomized) == size(points)
true
```

The scramble methods implementer are

  - `DigitalShift`.
  - `OwenScramble`: Nested Uniform Scramble which was introduced in Owen (1995).
  - `MatousekScramble`: Linear Matrix Scramble which was introduced in Matousek (1998).
"""
abstract type ScrambleMethod <: RandomizationMethod end

randomize(points::Any, R::ScrambleMethod) = randomize_scramble(points, R)

"""Randomize points using the transposed in-place interface unless a packed method applies."""
function randomize_scramble(points::Any, R::ScrambleMethod)
    random_points = permutedims(copy(points))
    randomize!(random_points, permutedims(points), R)
    return permutedims(random_points)
end

function randomize!(
        random_points::AbstractMatrix{T},
        points::AbstractMatrix{T}, R::ScrambleMethod
    ) where {T <: Real}
    @assert size(points) == size(random_points)
    b = R.base
    unrandomized_bits = unif2bits(points, b, pad = R.pad)
    random_bits = similar(unrandomized_bits)
    randomize_bits!(random_bits, unrandomized_bits, R)
    for i in CartesianIndices(random_points)
        random_points[i] = bits2unif(T, @view(random_bits[:, i]), b)
    end
    return
end

"""
    check_scramble(sampler::DeterministicSamplingAlgorithm, d::Integer, R::RandomizationMethod) -> Nothing

Throw an `ArgumentError` if `R` cannot scramble the `d`-dimensional sequence of `sampler`.
A scramble must use the base of the sequence, and a Halton sequence has a different base in each coordinate.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.check_scramble(FaureSample(), 3, OwenScramble(base = 2))
ERROR: ArgumentError: OwenScramble has base 2, but the sequence has base 3
[...]
```
"""
check_scramble(::DeterministicSamplingAlgorithm, ::Integer, ::RandomizationMethod) = nothing
check_scramble(::SobolSample, ::Integer, R::ScrambleMethod) = check_base(R, 2)
check_scramble(::FaureSample, d::Integer, R::ScrambleMethod) = check_base(R, nextprime(d))
check_scramble(S::VanDerCorputSample, ::Integer, R::ScrambleMethod) = check_base(R, S.base)
function check_scramble(::HaltonSample, d::Integer, R::ScrambleMethod)
    # One coordinate has the single base 2.
    d == 1 && return check_base(R, 2)
    throw(ArgumentError("$(nameof(typeof(R))) needs one base, but HaltonSample has a base per coordinate. Use RandomizedHaltonSample or Shift."))
end

"""
    check_base(R::ScrambleMethod, base::Integer) -> Nothing

Throw an `ArgumentError` if the base of `R` differs from the sequence `base`.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> isnothing(QuasiMonteCarlo.check_base(DigitalShift(base = 2), 2))
true
```
"""
function check_base(R::ScrambleMethod, base::Integer)
    R.base == base || throw(ArgumentError("$(nameof(typeof(R))) has base $(R.base), but the sequence has base $base"))
    return nothing
end

"""
    OwenScramble(; base::Integer, pad = 32, rng = Random.TaskLocalRNG()) <: ScrambleMethod

Nested Uniform Scramble, also known as Owen's scramble.

# Fields

- `base::Integer`: Base of the digits being scrambled, in `2:typemax(UInt64)`.
- `pad::Integer = 32`: Number of base-`base` digits scrambled in each coordinate.
- `rng::AbstractRNG = Random.TaskLocalRNG()`: Random-number generator from which each
  `randomize` call draws one 64-bit seed.

A nested scramble gives each node of the `base`-ary digit tree a random permutation of `0:(base - 1)`.
Digit `k` of a coordinate goes through the permutation of the node that the `k - 1` digits above it select.
A hash of the seed, the dimension and these digits gives the permutation (Burley 2020), so no table is stored.
The scramble of a point thus depends only on the point and the seed:

  - `randomize` accepts any number of points.
  - The first `n` points of a scrambled sequence are the scrambled first `n` points.
    With the same seed, a longer input matrix keeps the scrambled points of its first columns.
    A sampler can choose a different start for each sample size, so two `sample` calls can differ.

Each node permutation is a random affine map `a ↦ h·a + g mod base`, with `g` uniform on `0:(base - 1)`.
The multiplier `h` is uniform on the numbers in `1:(base - 1)` that share no factor with `base`, so the map is a bijection.
For `base` 2 or 3, this is a uniform random permutation.
For a larger prime `base`, each pair of distinct digits maps to a uniform pair of distinct digits, as under a uniform permutation.
Two scrambled points thus have the same joint law as under Owen's scramble, so estimates have the same variance.
A composite `base` keeps the nested bijection, but this pair law does not hold.
These laws treat the node hashes as independent uniform draws.
One 64-bit seed selects the scramble, so at most `2^64` scrambles occur, as for any 64-bit random generator.
The cost is `O(pad)` hashes per coordinate.
With a built-in fixed-width integer base of 2 and `pad ≤ 64`, `randomize` packs `Float16`, `Float32`, and `Float64` inputs.

References: Owen, A. B. (1995). Randomly permuted (t, m, s)-nets and (t, s)-sequences. In Monte Carlo and Quasi-Monte Carlo Methods in Scientific Computing: Proceedings of a conference at the University of Nevada, Las Vegas, Nevada, USA, June 23–25, 1994 (pp. 299-317). Springer New York.
Burley, B. (2020). Practical Hash-based Owen Scrambling. Journal of Computer Graphics Techniques, 9(4), 1-20.

# Examples

```jldoctest
julia> using QuasiMonteCarlo, Random

julia> points = sample(8, 2, SobolSample());

julia> first_three = randomize(points[:, 1:3], OwenScramble(base = 2, rng = Xoshiro(1)));

julia> randomize(points, OwenScramble(base = 2, rng = Xoshiro(1)))[:, 1:3] == first_three
true

julia> OwenScramble{Int32}(base = 4, pad = 8).pad isa Int32
true
```
"""
Base.@kwdef struct OwenScramble{I <: Integer} <: ScrambleMethod
    base::I
    pad::I = 32
    rng::AbstractRNG = Random.TaskLocalRNG()
    function OwenScramble{I}(base::Integer, pad::Integer, rng::AbstractRNG) where {I <: Integer}
        scramble = new{I}(base, pad, rng)
        # The digit code works in `UInt64`.
        2 <= scramble.base <= typemax(UInt64) || throw(ArgumentError("OwenScramble needs a base in 2:typemax(UInt64), got $base"))
        return scramble
    end
end

function OwenScramble(base::Integer, pad::Integer, rng::AbstractRNG)
    return OwenScramble{promote_type(typeof(base), typeof(pad))}(base, pad, rng)
end

# One seed per call; each point's scramble hashes its own digits.
pointwise_randomization(::OwenScramble) = true

"""Odd 64-bit constant `2^64 / φ`, the SplitMix64 state increment, added before each mix."""
const GOLDEN_GAMMA = 0x9e3779b97f4a7c15

"""
    mix64(word::Unsigned) -> UInt64

Return Pelle Evensen's Moremur mix of `word + GOLDEN_GAMMA`: a bijective avalanche of 64 bits.
Moremur has the shape of the SplitMix64 finalizer, with constants closer to a random permutation.

# Examples

```jldoctest
julia> QuasiMonteCarlo.mix64(0x0)
0xb70fb2cc55af013f
```
"""
function mix64(word::Unsigned)
    mixed = UInt64(word) + GOLDEN_GAMMA
    mixed = (mixed ⊻ (mixed >> 27)) * 0x3c79ac492ba7b653
    mixed = (mixed ⊻ (mixed >> 33)) * 0x1c69b3f74ac4ae35
    return mixed ⊻ (mixed >> 27)
end

"""
    root_node(seed::UInt64, dimension::Integer) -> UInt64

Return the hash of the digit tree's root for coordinate `dimension` under `seed`.

# Examples

```jldoctest
julia> QuasiMonteCarlo.root_node(UInt64(0), 1) != QuasiMonteCarlo.root_node(UInt64(0), 2)
true
```
"""
root_node(seed::UInt64, dimension::Integer) = mix64(seed ⊻ mix64(UInt64(dimension)))

"""
    child_node(node::UInt64, digit::Integer) -> UInt64

Return the hash of the child that `digit` selects below `node` in the digit tree.
Distinct digits give distinct children, as `mix64` is a bijection.

# Examples

```jldoctest
julia> QuasiMonteCarlo.child_node(UInt64(0), 0) != QuasiMonteCarlo.child_node(UInt64(0), 1)
true
```
"""
child_node(node::UInt64, digit::Integer) = mix64(node + (UInt64(digit) + 1) * GOLDEN_GAMMA)

"""
    node_shift(node::UInt64, base::Integer) -> UInt64

Return the shift in `0:(base - 1)` that `node` applies to its digit: the top 64 bits of `node * base`.

# Examples

```jldoctest
julia> QuasiMonteCarlo.node_shift(typemax(UInt64), 3)
0x0000000000000002
```
"""
node_shift(node::UInt64, base::Integer) = (widemul(node, UInt64(base)) >> 64) % UInt64

"""
    DigitBase(base::Integer)

Base of a digit scramble. `prime` is true when the base is known to be prime.
A prime base makes every multiplier in `1:(base - 1)` a bijection, so `node_multiplier` needs no factor check.
Bases above `typemax(Int64)` conservatively retain the factor check.

# Examples

```jldoctest
julia> (QuasiMonteCarlo.DigitBase(5).prime, QuasiMonteCarlo.DigitBase(4).prime)
(true, false)
```
"""
struct DigitBase
    radix::UInt64
    prime::Bool
    function DigitBase(base::Integer)
        radix = UInt64(base)
        return new(radix, radix <= typemax(Int64) && isprime(radix))
    end
end

"""
    node_multiplier(node::UInt64, base::DigitBase) -> UInt64

Return the multiplier that `node` applies to its digit, uniform on the numbers in `1:(base - 1)` coprime to `base`.
Each draw hashes `node` again, and a draw that shares a factor with `base` is rejected.
A prime base accepts the first draw. Base 2 has only the multiplier 1 and skips the hash.

# Examples

```jldoctest
julia> QuasiMonteCarlo.node_multiplier(UInt64(12345), QuasiMonteCarlo.DigitBase(2))
0x0000000000000001

julia> all(isodd(QuasiMonteCarlo.node_multiplier(UInt64(node), QuasiMonteCarlo.DigitBase(4))) for node in 1:100)
true
```
"""
@inline function node_multiplier(node::UInt64, base::DigitBase)
    base.radix == 2 && return one(UInt64)
    while true
        node = mix64(node)
        multiplier = node_shift(node, base.radix - 1) + 1
        (base.prime || isone(gcd(multiplier, base.radix))) && return multiplier
    end
    return
end

"""
    add_mod(digit::T, shift::T, base::T) where {T <: Unsigned} -> T

Return `(digit + shift) mod base` without overflow, for `digit, shift < base`.

# Examples

```jldoctest
julia> QuasiMonteCarlo.add_mod(typemax(UInt64) - 1, typemax(UInt64) - 1, typemax(UInt64))
0xfffffffffffffffd
```
"""
function add_mod(digit::T, shift::T, base::T) where {T <: Unsigned}
    gap = base - digit
    return shift >= gap ? shift - gap : digit + shift
end

"""
    permute_digit(node::UInt64, digit::UInt64, base::DigitBase) -> UInt64

Return `h·digit + g mod base`, with multiplier `h` and shift `g` from the hash `node`.
Throw a `DomainError` if `digit` is not a base-`base` digit.

# Examples

```jldoctest
julia> sort([QuasiMonteCarlo.permute_digit(UInt64(7), UInt64(digit), QuasiMonteCarlo.DigitBase(6)) for digit in 0:5]) == 0:5
true
```
"""
function permute_digit(node::UInt64, digit::UInt64, base::DigitBase)
    radix = base.radix
    digit < radix || throw(DomainError(digit, "a base-$radix digit must lie in 0:$(radix - 1)"))
    multiplier = node_multiplier(node, base)
    # Every base-2 multiplier is 1, so base 2 skips the 128-bit division.
    scaled = isone(multiplier) ? digit : (widemul(multiplier, digit) % radix) % UInt64
    return add_mod(scaled, node_shift(node, radix), radix)
end

function randomize_bits!(
        random_bits::AbstractArray{T, 3},
        origin_bits::AbstractArray{T, 3},
        R::OwenScramble
    ) where {T <: Integer}
    pad, n, d = size(origin_bits)
    seed = rand(R.rng, UInt64)
    base = DigitBase(R.base)
    for dimension in 1:d
        root = root_node(seed, dimension)
        for point in 1:n
            node = root
            for k in 1:pad
                digit = origin_bits[k, point, dimension]
                random_bits[k, point, dimension] = T(permute_digit(node, UInt64(digit), base))
                node = child_node(node, digit)
            end
        end
    end
    return random_bits
end

"""The float types with a packed scramble."""
const MachineFloat = Union{Float16, Float32, Float64}

"""The integer types of a `base` with a packed scramble."""
const MachineInteger = Union{Int8, Int16, Int32, Int64, Int128, UInt8, UInt16, UInt32, UInt64, UInt128}

"""
    nested_word(word::UInt64, root::UInt64, pad::Integer) -> UInt64

Return `OwenScramble`'s base-2 scramble of the leading `pad` digits of the left-aligned `word`.
`root` is the digit tree's root hash for the coordinate. The digits after `pad` are cleared.

# Examples

```jldoctest
julia> QuasiMonteCarlo.nested_word(0x0000000000000000, QuasiMonteCarlo.root_node(UInt64(0), 1), 4)
0x7000000000000000
```
"""
@inline function nested_word(word::UInt64, root::UInt64, pad::Integer)
    node, flips = root, zero(UInt64)
    for k in 1:pad
        flips |= (node >> 63) << (64 - k)
        node = child_node(node, (word >> (64 - k)) & 1)
    end
    return (word ⊻ flips) & ~(typemax(UInt64) >> pad)
end

"""
    word_midpoint(::Type{T}, word::Unsigned, pad::Integer) -> T

Return `bits2unif(T, digits, 2)` for the leading `pad` binary digits of the left-aligned `word`.

# Examples

```jldoctest
julia> QuasiMonteCarlo.word_midpoint(Float64, 0x80000000, 1)
0.75
```
"""
@inline function word_midpoint(::Type{T}, word::U, pad::Integer) where {T <: MachineFloat, U <: Unsigned}
    kept = Int(min(pad, precision(T)))
    index = word >> (8 * sizeof(U) - kept)
    # `T` holds the midpoint of a cell below 1/2. Above, a cell of full precision holds its lower end alone.
    half_cell = ifelse(index < one(UInt64) << (precision(T) - 1), inv(T(2)), zero(T))
    return (T(index) + half_cell) * inv(T(one(UInt64) << kept))
end

"""Pack one binary coordinate, scramble its word, and return the coordinate in its input type."""
@inline function scramble_coordinate(
        coordinate::T, scale::MachineFloat, root::UInt64, pad::Integer,
        ::Type{U}, scramble_word::F
    ) where {T <: MachineFloat, U <: Unsigned, F}
    word = unsafe_trunc(U, coordinate * scale) << (8 * sizeof(U) - pad)
    return word_midpoint(T, scramble_word(word, root, pad), pad)
end

"""Determine whether equally sized matrices occupy disjoint contiguous storage."""
disjoint_storage(::AbstractMatrix, ::AbstractMatrix) = false
function disjoint_storage(a::Matrix, b::Matrix)
    first_a, first_b = UInt(pointer(a)), UInt(pointer(b))
    return max(first_a, first_b) - min(first_a, first_b) >= sizeof(a)
end

"""
    randomize_words!(random_points, points, R::ScrambleMethod, pad, ::Type{U}, scramble_word)

Scramble the base-2 points of `points`, one coordinate per column, as left-aligned words of type `U`.
`scramble_word(word, root, pad)` scrambles one word under the coordinate's `root_node`.
`points` must lie in `[0, 1)`.
"""
function randomize_words!(
        random_points::AbstractMatrix{T}, points::AbstractMatrix{T}, R::ScrambleMethod, pad::Int,
        ::Type{U}, scramble_word::F
    ) where {T <: MachineFloat, U <: Unsigned, F}
    @assert size(points) == size(random_points)
    seed = rand(R.rng, UInt64)
    scale = ldexp(one(promote_type(T, Float32)), pad)
    # The two matrices may overlap.
    source_points = disjoint_storage(points, random_points) ? points : copy(points)
    for (dimension, (column, random_column)) in enumerate(zip(eachcol(source_points), eachcol(random_points)))
        root = root_node(seed, dimension)
        @inbounds @simd for point in eachindex(column, random_column)
            random_column[point] = scramble_coordinate(column[point], scale, root, pad, U, scramble_word)
        end
    end
    return
end

"""
    scramble_columns(points, R::ScrambleMethod, pad, ::Type{U}, scramble_word)

`randomize_words!` for a `d × n` matrix, one point per column, so that `randomize` does not transpose.
A destination that is not strided goes through the transposed interface instead.
Writing a sparse matrix one point at a time moves the column pointers of every later point.
"""
function scramble_columns(
        points::AbstractMatrix{T}, R::ScrambleMethod, pad::Int, ::Type{U}, scramble_word::F
    ) where {T <: MachineFloat, U <: Unsigned, F}
    random_points = similar(points, axes(points))
    random_points isa StridedMatrix || return invoke(randomize_scramble, Tuple{Any, ScrambleMethod}, points, R)
    Base.require_one_based_indexing(random_points, points)
    seed = rand(R.rng, UInt64)
    isempty(points) && return random_points
    scale = ldexp(one(promote_type(T, Float32)), pad)
    roots = [root_node(seed, dimension) for dimension in axes(points, 1)]
    for point in axes(points, 2)
        @inbounds @simd for dimension in axes(points, 1)
            random_points[dimension, point] = scramble_coordinate(points[dimension, point], scale, roots[dimension], pad, U, scramble_word)
        end
    end
    return random_points
end

"""Return whether `point` lies in `[0, 1)`."""
in_unit_interval(point::Real) = 0 <= point < 1

"""Whether `OwenScramble` `R` can scramble `points` as packed words."""
function packs(points::AbstractMatrix{<:MachineFloat}, R::OwenScramble)
    return R.base isa MachineInteger && R.base == 2 && R.pad >= 0 && all(in_unit_interval, points)
end

function randomize_scramble(points::AbstractMatrix{T}, R::OwenScramble) where {T <: MachineFloat}
    if Base.has_offset_axes(points) || !packs(points, R)
        return invoke(randomize_scramble, Tuple{Any, ScrambleMethod}, points, R)
    end
    return scramble_columns(points, R, owen_digits(T, R), UInt64, nested_word)
end

"""Number of leading Owen digits that can affect a floating-point result."""
owen_digits(::Type{T}, R::OwenScramble) where {T <: MachineFloat} = Int(min(R.pad, precision(T)))

"""
    randomize!(random_points, points, R::OwenScramble)

Pack IEEE float points for base-2 scrambles, processing the leading digits up to the precision of the point type.
Use the generic digit conversion for other inputs.
"""
function randomize!(
        random_points::AbstractMatrix{T},
        points::AbstractMatrix{T}, R::OwenScramble
    ) where {T <: MachineFloat}
    if R.base == 2 && R.pad >= 0
        @assert size(points) == size(random_points)
        for point in points
            in_unit_interval(point) || throw(DomainError(point, "a point must lie in [0, 1)"))
        end
        if R.base isa MachineInteger
            return randomize_words!(random_points, points, R, owen_digits(T, R), UInt64, nested_word)
        end
    end
    return invoke(randomize!, Tuple{AbstractMatrix{T}, AbstractMatrix{T}, ScrambleMethod}, random_points, points, R)
end

"""
    LaineKarrasScramble(; base::Integer, pad = 32, rng = Random.TaskLocalRNG()) <: ScrambleMethod

Fast hashed Owen-type scramble of base-2 nets, by the Laine-Karras permutation (Burley 2020).
Pass coordinates in `[0, 1)`.

# Fields

- `base::Integer`: Must be 2.
- `pad::Integer = 32`: Number of binary digits scrambled in each coordinate, in `0:32`.
- `rng::AbstractRNG = Random.TaskLocalRNG()`: Random-number generator from which each
  `randomize` call draws one 64-bit seed.

Each coordinate uses a digital shift and a 32-bit Laine-Karras permutation with Vegdahl's constants.
The permutation preserves common digit prefixes.
It preserves a `(t, m, s)`-net when each output coordinate retains at least `m - t` digits.
The scramble of a point depends only on the point and the seed, as for [`OwenScramble`](@ref).

For a uniform 64-bit seed, each coordinate's retained cell is uniform on its finite grid.
Floating-point output can retain fewer than `pad` digits.
An average over the finite grid can differ from the continuous integral.
The coordinates share one seed, which can limit the joint distribution of a point across dimensions.
The joint distribution of pairs of points and the estimator variance can differ from those of ideal Owen scrambling.
The packed permutation uses a fixed number of operations per coordinate.
Digit conversion for other point types and for design matrices scales with `pad`.

References: Burley, B. (2020). Practical Hash-based Owen Scrambling. Journal of Computer Graphics Techniques, 9(4), 1-20.
Vegdahl, N. (2021). Building an Improved Hash. https://psychopath.io/post/2021_01_30_building_a_better_lk_hash

# Examples

```jldoctest
julia> using QuasiMonteCarlo, Random

julia> points = sample(8, 2, SobolSample());

julia> scrambled = randomize(points, LaineKarrasScramble(base = 2, rng = Xoshiro(1)));

julia> sort(floor.(Int, 8 .* scrambled[1, :])) == 0:7
true
```
"""
Base.@kwdef struct LaineKarrasScramble{I <: Integer} <: ScrambleMethod
    base::I
    pad::I = 32
    rng::AbstractRNG = Random.TaskLocalRNG()
    function LaineKarrasScramble{I}(base::Integer, pad::Integer, rng::AbstractRNG) where {I <: Integer}
        base == 2 || throw(ArgumentError("LaineKarrasScramble scrambles base 2, got base $base"))
        0 <= pad <= 32 || throw(ArgumentError("LaineKarrasScramble scrambles 0 to 32 digits, got pad = $pad"))
        return new{I}(base, pad, rng)
    end
end

function LaineKarrasScramble(base::Integer, pad::Integer, rng::AbstractRNG)
    return LaineKarrasScramble{promote_type(typeof(base), typeof(pad))}(base, pad, rng)
end

"""
    laine_karras_word(word::UInt32, root::UInt64, pad::Integer) -> UInt32

Return the `LaineKarrasScramble` of the left-aligned `word`, with the digits after `pad` cleared.
The high half of `root` is the digit shift and the low half seeds the permutation.

# Examples

```jldoctest
julia> allunique(QuasiMonteCarlo.laine_karras_word(UInt32(k) << 24, UInt64(7), 8) for k in 0:255)
true
```
"""
@inline function laine_karras_word(word::UInt32, root::UInt64, pad::Integer)
    seed, shift = root % UInt32, (root >> 32) % UInt32
    # Reversed, so that products and sums carry from a digit to the digits below it.
    bits = bitreverse(word ⊻ shift)
    bits ⊻= bits * 0x3d20adea
    bits += seed
    bits *= (seed >> 16) | 0x00000001
    bits ⊻= bits * 0x05526c56
    bits ⊻= bits * 0x53a22864
    return bitreverse(bits) & ~(typemax(UInt32) >> pad)
end

"""Throw a `DomainError` when a Laine-Karras input lies outside `[0, 1)`."""
function check_laine_karras_points(points::AbstractMatrix{<:Real})
    invalid_point = findfirst(!in_unit_interval, points)
    isnothing(invalid_point) || throw(DomainError(points[invalid_point], "LaineKarrasScramble needs coordinates in [0, 1)"))
    return nothing
end

function randomize!(
        random_points::AbstractMatrix{T},
        points::AbstractMatrix{T}, R::LaineKarrasScramble
    ) where {T <: Real}
    check_laine_karras_points(points)
    if T <: MachineFloat && R.base isa MachineInteger
        return randomize_words!(random_points, points, R, Int(R.pad), UInt32, laine_karras_word)
    end
    return invoke(randomize!, Tuple{AbstractMatrix{T}, AbstractMatrix{T}, ScrambleMethod}, random_points, points, R)
end

function randomize_scramble(points::AbstractMatrix{T}, R::LaineKarrasScramble) where {T <: MachineFloat}
    if Base.has_offset_axes(points) || !(R.base isa MachineInteger)
        return invoke(randomize_scramble, Tuple{Any, ScrambleMethod}, points, R)
    end
    check_laine_karras_points(points)
    return scramble_columns(points, R, Int(R.pad), UInt32, laine_karras_word)
end

function randomize_bits!(
        random_bits::AbstractArray{T, 3},
        origin_bits::AbstractArray{T, 3},
        R::LaineKarrasScramble
    ) where {T <: Integer}
    size(random_bits) == size(origin_bits) || throw(DimensionMismatch("origin and destination must have the same size"))
    pad, n, d = size(origin_bits)
    pad == R.pad || throw(DimensionMismatch("LaineKarrasScramble needs $(R.pad) digits, got $pad"))
    seed = rand(R.rng, UInt64)
    for dimension in 1:d
        root = root_node(seed, dimension)
        for point in 1:n
            digits = view(origin_bits, :, point, dimension)
            all(digit -> 0 <= digit <= 1, digits) || throw(DomainError(digits, "base-2 digits must be 0 or 1"))
            word = laine_karras_word(digits_to_word(UInt32, digits), root, pad)
            for k in 1:pad
                random_bits[k, point, dimension] = T((word >> (32 - k)) & 0x00000001)
            end
        end
    end
    return random_bits
end

"""
    MatousekScramble(base::Integer; pad = 32, rng = Random.TaskLocalRNG()) <: ScrambleMethod

Linear Matrix Scramble, also known as Matousek's scramble.

# Fields

- `base::Integer`: Base of the digital net being scrambled.
- `pad::Integer = 32`: Number of base-`base` digits retained for each point.
- `rng::AbstractRNG = Random.TaskLocalRNG()`: Random-number generator used by
  the scramble.

`randomize(x, R::MatousekScramble)` returns a scrambled version of `x`.
The scramble method is Linear Matrix Scramble which was introduced in Matousek (1998):
in each dimension the `pad` digits `a` of a point become `M a + c` modulo `base`, where `M`
is a random lower-triangular `pad × pad` matrix with non-zero diagonal and `c` a random
digit vector. The matrix and shift are drawn from `rng` in dimension order, whatever the
number of points, so a longer sample keeps the points of a shorter one and the first `k`
dimensions of a `d`-dimensional sample are the `k`-dimensional sample's. In base 2 the
scrambled points of a digital net are a digital net (with generating matrices `M C`)
shifted by `c`. `pad` is the number of digits used for each point.

References: Matoušek, J. (1998). On thel2-discrepancy for anchored boxes. Journal of Complexity, 14(4), 527-556.
"""
Base.@kwdef struct MatousekScramble{I <: Integer} <: ScrambleMethod
    base::I
    pad::I = 32
    rng::AbstractRNG = Random.TaskLocalRNG()
end

# One matrix and shift per dimension, whatever the number of points.
pointwise_randomization(::MatousekScramble) = true

"""
    randomize_bits!(random_bits::AbstractArray{T, 3}, origin_bits::AbstractArray{T, 3}, R::ScrambleMethod) where {T <: Integer}

In place version of a ScrambleMethod (`MatousekScramble` or `DigitalShift`) for the "bit" array.
This is faster to use this functions for multiple scramble of the same array (use `generate_design_matrices`).
"""
function randomize_bits!(
        random_bits::AbstractArray{T, 3},
        origin_bits::AbstractArray{T, 3},
        R::MatousekScramble
    ) where {T <: Integer}
    # https://statweb.stanford.edu/~owen/mc/ Chapter 17.6 around equation (17.15).
    #
    pad, _, d = size(origin_bits)
    for s in 1:d
        # A pad × pad matrix and shift per dimension, drawn in dimension order.
        matousek_M, matousek_C = getmatousek(R.rng, pad, R.base)
        @views affine_digits!(random_bits[:, :, s], origin_bits[:, :, s], matousek_M, matousek_C, R.base)
    end
    return random_bits
end

"""
    affine_digits!(random_digits, digits, M, c, base)

Set each column of `random_digits` to `(M a + c) mod base`, for the matching column `a` of
`digits`. In base 2 with at most 128 digits, the columns are packed into words
(`packed_affine_digits!`); other inputs use the modular matrix product.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.affine_digits!(zeros(Int, 2, 1), reshape([1, 1], 2, 1), [1 0; 1 1], [0, 1], 2) == reshape([1, 1], 2, 1)
true
```
"""
function affine_digits!(
        random_digits::AbstractMatrix{<:Integer}, digits::AbstractMatrix{<:Integer},
        M::AbstractMatrix{<:Integer}, c::AbstractVector{<:Integer}, base::Integer
    )
    pad = size(digits, 1)
    if base == 2 && pad <= 128
        return packed_affine_digits!(random_digits, digits, digit_words(pad <= 64 ? UInt64 : UInt128, M, c)...)
    end
    # xₖ = (∑ₗ Mₖₗ aₗ + cₖ) mod b, for M (pad × pad) times digits (pad × n) plus c (pad × 1).
    random_digits .= (M * digits .+ c) .% base
    return random_digits
end

"""
    packed_affine_digits!(random_digits, digits, masks::AbstractVector{U}, shift::U)

`affine_digits!` in base 2 on left-aligned words of type `U`: each column of `digits` is
packed into a word, multiplied by the matrix whose rows are `masks` (`multiply_digits`),
XORed with `shift` and unpacked into `random_digits`.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.packed_affine_digits!(zeros(Int, 2, 1), reshape([1, 0], 2, 1), UInt8[0x80, 0xc0], 0x40) == reshape([1, 0], 2, 1)
true
```
"""
function packed_affine_digits!(
        random_digits::AbstractMatrix{<:Integer}, digits::AbstractMatrix{<:Integer},
        masks::AbstractVector{U}, shift::U
    ) where {U <: Unsigned}
    width = 8 * sizeof(U)
    for (random_column, column) in zip(eachcol(random_digits), eachcol(digits))
        word = multiply_digits(masks, digits_to_word(U, column)) ⊻ shift
        for k in eachindex(random_column)
            random_column[k] = (word >> (width - k)) & one(U)
        end
    end
    return random_digits
end

"""
    digit_words(U, matrix, shift)

The rows of the base-2 `matrix` as left-aligned bit masks of type `U`, and `shift` as a word.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.digit_words(UInt8, [1 0; 1 1], [0, 1])
(UInt8[0x80, 0xc0], 0x40)
```
"""
function digit_words(::Type{U}, matrix::AbstractMatrix{<:Integer}, shift::AbstractVector{<:Integer}) where {U <: Unsigned}
    return [digits_to_word(U, row) for row in eachrow(matrix)], digits_to_word(U, shift)
end

"""
    digits_to_word(U, digits)

The left-aligned word of type `U` whose leading binary digits are `digits`.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.digits_to_word(UInt8, [1, 0, 1])
0xa0
```
"""
function digits_to_word(::Type{U}, digits::AbstractVector{<:Integer}) where {U <: Unsigned}
    word = zero(U)
    for (position, digit) in enumerate(digits)
        word |= U(digit) << (8 * sizeof(U) - position)
    end
    return word
end

"""
    multiply_digits(masks, word)

Digit `k` of the product is the parity of `masks[k] & word`: a matrix-vector product over GF(2).

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo.multiply_digits(UInt8[0x80, 0xc0], 0x80)
0xc0
```
"""
function multiply_digits(masks::AbstractVector{U}, word::U) where {U <: Unsigned}
    product = zero(U)
    for (position, mask) in enumerate(masks)
        product |= U(count_ones(mask & word) & 1) << (8 * sizeof(U) - position)
    end
    return product
end

"""
    getmatousek(rng::AbstractRNG, m::Integer, b::Integer)

Generate the Matousek linear scramble in base b for one of the d components
It produces a m x m bit matrix matousek_M and a length m bit vector matousek_C
"""
function getmatousek(rng::AbstractRNG, m::Integer, b::I) where {I <: Integer}
    matousek_M = LowerTriangular(zeros(I, m, m)) + Diagonal(rand(rng, 1:(b - 1), m)) # Mₖₖ ∼ U{1, ⋯, b-1}
    matousek_C = rand(rng, 0:(b - 1), m)
    for i in 2:m
        for j in 1:(i - 1)
            matousek_M[i, j] = rand(rng, 0:(b - 1))
        end
    end
    return matousek_M, matousek_C
end

getmatousek(m::Integer, b::Integer) = getmatousek(Random.TaskLocalRNG(), m, b)

"""
    DigitalShift(base::Integer; pad = 32, rng = Random.TaskLocalRNG()) <: ScrambleMethod

Digital shift.
`randomize(x, R::DigitalShift)` returns a scrambled version of `x`.

# Fields

- `base::Integer`: Base of the digital net being scrambled.
- `pad::Integer = 32`: Number of base-`base` digits retained for each point.
- `rng::AbstractRNG = Random.TaskLocalRNG()`: Random-number generator used by
  the shift.

The scramble method is Digital Shift.
It scrambles each coordinate in base `b` as `yₖ = (xₖ + Uₖ) mod b` where `Uₖ ∼ 𝕌({0:b-1})`
for each of the `pad` digits `k`. `U` is the same for every point `points` but i.i.d. along
every dimension, and drawn from `rng` in dimension order, so a point's scramble depends on
the point and the first draws of `rng` alone: it does not depend on the number of points
and the first `k` dimensions of a `d`-dimensional sample are the `k`-dimensional sample's.
"""
Base.@kwdef struct DigitalShift{I <: Integer} <: ScrambleMethod
    base::I
    pad::I = 32
    rng::AbstractRNG = Random.TaskLocalRNG()
end

# One digit shift per dimension, whatever the number of points.
pointwise_randomization(::DigitalShift) = true

function randomize_bits!(
        random_bits::AbstractArray{T, 3},
        origin_bits::AbstractArray{T, 3},
        R::DigitalShift
    ) where {T <: Integer}
    # https://statweb.stanford.edu/~owen/mc/ Chapter 17.6 around equation (17.15).
    #
    pad, _, d = size(origin_bits)
    for s in 1:d
        # One shift of all `pad` digits per dimension, drawn in dimension order.
        digit_shift = rand(R.rng, 0:(R.base - 1), pad)
        @views random_bits[:, :, s] .= (origin_bits[:, :, s] .+ digit_shift) .% R.base
    end
    return random_bits
end

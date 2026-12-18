# Prefer LatticeRules' 3-arg constructor with an Int64 point bound so we never
# hit LatticeRules 0.0.1's broken `typemax(UInt32) + 1` path on 32-bit Julia
# (Int32 wrap → ArgumentError). Avoids mutating LatticeRules via `eval`, which
# breaks incremental compilation / precompile. Safe once LatticeRules ≥ 0.0.2
# as well (same numeric bound).
function _lattice_rule(d::Integer)
    generator, max_points = _lattice_generator(d)
    return LatticeRules.LatticeRule32(generator, d, max_points)
end

"""
    _lattice_generator(d::Integer) -> (generator::Vector{UInt32}, max_points::Int64)

Return the exported LatticeRules.jl generating vector for `d` dimensions and the number of points it supports.
`LatticeRuleSample` reads its first `d` entries, and `_lattice_rule(d)` builds the same rule as a `LatticeRule32`.

# Examples

```jldoctest
julia> using QuasiMonteCarlo

julia> QuasiMonteCarlo._lattice_generator(3)[2]
1048576
```
"""
function _lattice_generator(d::Integer)
    d > 0 || throw(ArgumentError("number of dimensions d must be larger than 0"))
    d ≤ 250 && return LatticeRules.CKN_250_20, Int64(2)^20
    d ≤ length(LatticeRules.K_3600_32) || throw(ArgumentError("LatticeRuleSample supports at most $(length(LatticeRules.K_3600_32)) dimensions, but $d were requested"))
    return LatticeRules.K_3600_32, Int64(typemax(UInt32)) + one(Int64)
end

"""
    PinnedTrapLossless(pins)
    PinnedTrapLossless(sites::AbstractVector{<:Real}; levels = [:0, :1])

A trap that holds each atom classically at exactly the point we choose, with no loss
and no trap energy (V = 0, so it adds no phase). Meant for `ClassicalBO`: it only
supplies the paths R_m(t) through `minima`.

`pins[(site, level)]` is either a number (static) or a function `t -> x` (moving), so
the |0⟩ and |1⟩ branches of each atom can sit at, or move between, different points.
The second form pins every listed level of site `s` at `sites[s]`.

```julia
# |1⟩ of atom 1 moves next to |0⟩ of atom 2 and back, everything else stays put
d(t) = 0.4 * sin(π * t / T)
PinnedTrapLossless(Dict((1, :0) => 1.0, (1, :1) => t -> 1.0 + d(t), (1, :e) => t -> 1.0 + d(t),
                        (2, :0) => t -> 2.0 - d(t), (2, :1) => 2.0, (2, :e) => 2.0))
```
"""
struct PinnedTrapLossless <: AbstractTrap
    pins::Dict{Tuple{Int,Symbol}, Any}
end

PinnedTrapLossless(pins::AbstractDict) = PinnedTrapLossless(Dict{Tuple{Int,Symbol},Any}(pins))

PinnedTrapLossless(sites::AbstractVector{<:Real}; levels = [Symbol("0"), Symbol("1")]) =
    PinnedTrapLossless(Dict{Tuple{Int,Symbol},Any}((s, m) => float(x)
                                                   for (s, x) in enumerate(sites) for m in levels))

_pin(x::Real, t) = float(x)
_pin(f, t) = float(f(t))

function minima(trap::PinnedTrapLossless, level::Symbol, site::Int, t)
    haskey(trap.pins, (site, level)) ||
        throw(ArgumentError("PinnedTrapLossless has no pin for site $site, level $level"))
    return _pin(trap.pins[(site, level)], t)
end

potential(::PinnedTrapLossless, ::Symbol, R, t) = zero(real(float(eltype(R))))

trap_levels(trap::PinnedTrapLossless) = sort(unique(last.(collect(keys(trap.pins)))))

"""
    HarmonicLatticeTrapLossless(; mass, ω, centers, levels = [:0, :1])

A row of harmonic wells, one per site and internal level, with no loss. Level `m` sees

V_m(R, t) = ½ M ω(t)² min_s (R − c_{s,m}(t))²

i.e. a repeated set of parabolas centred on c_{s,m}(t). The wells can be tightened or
loosened through ω(t), and moved through the centres, so the |0⟩ and |1⟩ branches of
each atom can sit in different wells (spin-dependent trap).

- `mass`: atom mass M (same units as `KineticEnergy`).
- `ω`: trap angular frequency, a number or a function `t -> ω(t)`.
- `centers`: function `(site, level, t) -> c`, or a `Dict((site, level) => x or t -> x)`.

Meant to be used with quantum motion (`QuantumHarmonic`), where R̂ and P̂ are operators
and tightening or moving the wells too fast shows up as motional excitation (leakage
out of the motional ground state). With `ClassicalBO` the atoms sit at the centres and
only the potential at the bottom (zero) enters.
"""
struct HarmonicLatticeTrapLossless{W, C} <: AbstractTrap
    mass::Float64
    ω::W
    centers::C
    levels::Vector{Symbol}
end

function HarmonicLatticeTrapLossless(; mass::Real, ω, centers,
                                     levels = [Symbol("0"), Symbol("1")])
    c = centers isa AbstractDict ? Dict{Tuple{Int,Symbol},Any}(centers) : centers
    return HarmonicLatticeTrapLossless(float(mass), ω, c, collect(Symbol, levels))
end

trap_frequency(trap::HarmonicLatticeTrapLossless, t) = trap.ω isa Real ? float(trap.ω) : float(trap.ω(t))

_center(c::AbstractDict, site, level, t) = _pin(c[(site, level)], t)
_center(c, site, level, t) = float(c(site, level, t))

minima(trap::HarmonicLatticeTrapLossless, level::Symbol, site::Int, t) =
    _center(trap.centers, site, level, t)

trap_levels(trap::HarmonicLatticeTrapLossless) = trap.levels

function _sites(trap::HarmonicLatticeTrapLossless)
    trap.centers isa AbstractDict ? sort(unique(first.(collect(keys(trap.centers))))) : [1, 2]
end

function potential(trap::HarmonicLatticeTrapLossless, level::Symbol, R::Real, t)
    ω = trap_frequency(trap, t)
    d² = minimum((R - minima(trap, level, s, t))^2 for s in _sites(trap))
    return 0.5 * trap.mass * ω^2 * d²
end

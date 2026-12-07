"""
    AbstractLoss <: AbstractPiece

Population loss out of the simulated space, e.g. photon scattering from a trap beam or
spontaneous decay of a short-lived level, treated as an effective non-Hermitian term

Ĥ_loss = −(i/2) Σ_s Σ_m γ_m(R̂_s, t) |m⟩⟨m|_s.

This is exact for a Lindblad model whose jumps go to states that are never counted (the
lost norm is the probability that a jump happened), so the gate map M̂ just loses norm and
`fidelity` and `leakage` count it as an error.

Required:
- `loss_rate(loss, level::Symbol, R, t)`: γ_m(R, t) ≥ 0 (a rate in the protocol's units).
"""
abstract type AbstractLoss <: AbstractPiece end

loss_rate(loss::AbstractLoss, level::Symbol, R, t) = notimplemented(:loss_rate, loss, level, R, t)

"""
    LevelDecay(rates::Dict{Symbol,Float64}) <: AbstractLoss
    LevelDecay(:e0 => Γ, :e1 => Γ, ...)

Constant, position-independent loss rate per level, e.g. spontaneous decay of an excited level.
Levels that the layer does not keep are skipped.
"""
struct LevelDecay <: AbstractLoss
    rates::Dict{Symbol,Float64}
end
LevelDecay(p::Pair...) = LevelDecay(Dict{Symbol,Float64}(k => float(v) for (k, v) in p))
loss_rate(d::LevelDecay, level::Symbol, R, t) = get(d.rates, level, 0.0)

"True if any piece of the protocol is a loss, so Ĥ is not Hermitian."
has_loss(protocol) = any(p -> p isa AbstractLoss, pieces(protocol))

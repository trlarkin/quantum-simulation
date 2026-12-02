"""
    LevelShifts(shifts::Dict{Symbol,Any}) <: AbstractPiece

Single-atom energies (ħ = 1) added to each atom, Σ_s Σ_m δ_m(t) |m⟩⟨m|_s, e.g. Zeeman
shifts in a rotating frame. A value can be a number or a function of t. Levels that the
layer does not keep are skipped, so the same piece works for any `InternalModel`.
"""
struct LevelShifts <: AbstractPiece
    shifts::Dict{Symbol,Any}
end
LevelShifts(p::Pair...) = LevelShifts(Dict{Symbol,Any}(p...))

level_shift(ls::LevelShifts, m::Symbol, t) =
    (v = get(ls.shifts, m, 0.0); v isa Number ? float(v) : float(v(t)))

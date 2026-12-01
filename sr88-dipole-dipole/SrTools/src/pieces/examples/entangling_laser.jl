"""
    EntanglingLaserLossless(; Ω, Δ = 0, φ = 0, k = 0, couplings = [(:1, :e, 1.0)], waist = Inf)

Entangling laser coupling the ground (qubit) manifold to an excited manifold, with no
loss from the excited states (no decay, no scattering). Per atom, ħ = 1:

Ĥ = Σ_(g,e,w) (w/2)[Ω(t) e^{iφ(t)} e^{ikR̂} u(R̂) |e⟩⟨g| + h.c.] − Δ(t) Σ_e |e⟩⟨e|

- `Ω`, `Δ`, `φ`: numbers or functions of `t`.
- `k`: wavevector along the atom axis (recoil, Doppler and position dependence; 0 = none).
- `couplings`: `(lower, upper, weight)` transitions. Several entries let it couple a whole
  ground manifold to an excited manifold, with `weight` e.g. a Clebsch–Gordan factor.
- `waist`: Gaussian beam waist centred at `x0` (default `Inf`, a plane wave),
  u(R) = exp(−(R − x0)²/waist²).

The excited levels must be part of the layer's internal model, e.g.
`InternalLevels([:0, :1, :e])`.
"""
struct EntanglingLaserLossless{O, D, P} <: AbstractLaser
    Ω::O
    Δ::D
    φ::P
    k::Float64
    couplings::Vector{Tuple{Symbol,Symbol,Float64}}
    waist::Float64
    x0::Float64
end

function EntanglingLaserLossless(; Ω, Δ = 0.0, φ = 0.0, k::Real = 0.0,
                                 couplings = [(Symbol("1"), :e, 1.0)],
                                 waist::Real = Inf, x0::Real = 0.0)
    cs = [(Symbol(c[1]), Symbol(c[2]), float(length(c) ≥ 3 ? c[3] : 1.0)) for c in couplings]
    return EntanglingLaserLossless(Ω, Δ, φ, float(k), cs, float(waist), float(x0))
end

_val(x::Real, t) = float(x)
_val(f, t) = float(f(t))

rabi(l::EntanglingLaserLossless, t) = _val(l.Ω, t) * cis(_val(l.φ, t))
detuning(l::EntanglingLaserLossless, t) = _val(l.Δ, t)
couplings(l::EntanglingLaserLossless) = l.couplings
wavevector(l::EntanglingLaserLossless) = l.k
beam_profile(l::EntanglingLaserLossless, R::Real) = isinf(l.waist) ? 1.0 : exp(-(R - l.x0)^2 / l.waist^2)

"""
    ClassicalBO()

Born–Oppenheimer with classical positions. Each internal branch `m` of each site
follows its own prescribed path R_m(t) = `minima(trap, m, site, t)`. The Hilbert space
is internal only: `NLevelBasis(n) ⊗ NLevelBasis(n)` in QuantumOptics, with the
levels of `layer.internal` in order. `KineticEnergy` is ignored.

Caveat: when the laser couples two levels sitting in different potentials, a
classical R misses the motional overlap ⟨χ_m|χ_m′⟩ (Franck–Condon factors, recoil).
Comparing against a quantum rep measures exactly this.

Generic here (no physics): basis, observers, embedding, and the trap and interaction
operators. Propagation is the generic QuantumOptics one in `layers.jl`. Not yet: the
laser operator, because where the laser sees the atom (lower or upper branch path) is
a physics choice still open.
"""
struct ClassicalBO <: MotionalRep end

# ---- basis ----

const _CBOLayer = Layer{<:InternalModel, ClassicalBO}

_atom_basis(layer) = NLevelBasis(nlevels(layer.internal))
_configs(layer) = [(a, b) for a in levels(layer.internal) for b in levels(layer.internal)]
_label(c) = string(c[1], c[2])
const _COMP = ((Symbol("0"), Symbol("0")), (Symbol("0"), Symbol("1")),
               (Symbol("1"), Symbol("0")), (Symbol("1"), Symbol("1")))

function hilbert_space(layer::_CBOLayer, protocol::GateProtocol)
    protocol.nsites == 2 || notimplemented(:hilbert_space_nsites, protocol.nsites)
    b = _atom_basis(layer)
    return b ⊗ b
end

"|m₁ m₂⟩ as a QuantumOptics `Ket`."
function config_ket(layer::_CBOLayer, c::Tuple{Symbol,Symbol})
    b, lv = _atom_basis(layer), levels(layer.internal)
    return nlevelstate(b, findfirst(==(c[1]), lv)) ⊗ nlevelstate(b, findfirst(==(c[2]), lv))
end

computational_embedding(layer::_CBOLayer, protocol::GateProtocol, k::Int) = config_ket(layer, _COMP[k])

# ---- positions: the trap's minima ----

function _trap(protocol)
    i = findfirst(x -> x isa AbstractTrap, pieces(protocol))
    i === nothing && throw(ArgumentError("ClassicalBO needs a trap to define the paths R_m(t)"))
    return pieces(protocol)[i]
end

atom_position(::ClassicalBO, layer, protocol, site::Int, level::Symbol, t) =
    float(minima(_trap(protocol), level, site, t))

# ---- observers ----

_braket(e::Ket, ψ::Ket) = dagger(e) * ψ
_braket(e::Ket, ρ::Operator) = dagger(e) * ρ * e   # population, not an amplitude

internal_populations(::ClassicalBO, layer, protocol, ψ, t) =
    Dict(_label(c) => (ψ isa Ket ? abs2(_braket(config_ket(layer, c), ψ)) :
                                   real(_braket(config_ket(layer, c), ψ)))
         for c in _configs(layer))

amplitude(::ClassicalBO, layer, protocol, ψ, t, k::Int) =
    ComplexF64(_braket(config_ket(layer, _COMP[k]), ψ))

mean_position(rep::ClassicalBO, layer, protocol, ψ, t, site::Int, level::Symbol) =
    atom_position(rep, layer, protocol, site, level, t)

motional_density(::ClassicalBO, layer, protocol, ψ, t, site::Int, level::Symbol, xs) = nothing

# ---- operators (diagonal pieces only) ----

# Σ_c d_c |c⟩⟨c|
_diag_op(layer, d) = sum(d[i] * projector(config_ket(layer, c)) for (i, c) in enumerate(_configs(layer)))

"Trap: diagonal, V_{m₁}(R₁) + V_{m₂}(R₂) evaluated on each branch's own path."
function represent(layer::_CBOLayer, protocol::GateProtocol, trap::AbstractTrap, t)
    rep = layer.motion
    d = [sum(real(potential(trap, m, atom_position(rep, layer, protocol, s, m, t), t))
             for (s, m) in enumerate(c)) for c in _configs(layer)]
    return _diag_op(layer, d)
end

"Interaction: diagonal, V(R₁ − R₂) on the configurations listed by `interacting_levels`."
function represent(layer::_CBOLayer, protocol::GateProtocol, int::AbstractInteraction, t)
    rep = layer.motion
    on = Set(interacting_levels(int))
    d = [c in on ? real(interaction_energy(int, c,
                         atom_position(rep, layer, protocol, 1, c[1], t),
                         atom_position(rep, layer, protocol, 2, c[2], t))) : 0.0
         for c in _configs(layer)]
    return _diag_op(layer, d)
end

represent(layer::_CBOLayer, protocol::GateProtocol, ::KineticEnergy, t) =
    0 * identityoperator(hilbert_space(layer, protocol))

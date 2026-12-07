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
operators, and the laser operator. Propagation is the generic QuantumOptics one in
`layers.jl`.

Laser: where a classical atom "sees" the laser when its lower and upper levels sit at
different points is a modelling choice. Set it with
`Layer(...; options = Dict(AbstractLaser => :lower))` (default), `:upper` or `:mean`.
"""
struct ClassicalBO <: MotionalRep end

# ---- basis ----

const _CBOLayer = Layer{<:InternalModel, ClassicalBO}

_atom_basis(layer) = NLevelBasis(nlevels(layer.internal))
_configs(layer) = [(a, b) for a in levels(layer.internal) for b in levels(layer.internal)]
_label(c) = config_label(c[1], c[2])
const _COMP = ((:g0, :g0), (:g0, :g1),
               (:g1, :g0), (:g1, :g1))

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

# index of configuration (a, b) in the NLevel ⊗ NLevel basis (first factor runs fastest)
_cidx(layer, c) = _level_index(layer, c[1]) + (_level_index(layer, c[2]) - 1) * nlevels(layer.internal)

# Σ_c d_c |c⟩⟨c|, built directly from the matrix (fast for many levels)
function _diag_op(layer, d)
    b = _atom_basis(layer) ⊗ _atom_basis(layer)
    D = zeros(ComplexF64, length(b), length(b))
    for (i, c) in enumerate(_configs(layer))
        D[_cidx(layer, c), _cidx(layer, c)] = d[i]
    end
    return DenseOperator(b, D)
end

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
    H = _diag_op(layer, d)
    kept = Set(levels(layer.internal))
    for (from, to) in interaction_couplings(int)
        all(in(kept), (from..., to...)) || continue
        R = [(atom_position(rep, layer, protocol, s, from[s], t) +
              atom_position(rep, layer, protocol, s, to[s], t)) / 2 for s in 1:2]
        J = coupling_energy(int, from, to, R[1], R[2])
        i, j = _cidx(layer, to), _cidx(layer, from)
        H.data[i, j] += J
        H.data[j, i] += conj(J)
    end
    return H
end

"Loss: diagonal, −(i/2)[γ_{m₁}(R₁) + γ_{m₂}(R₂)] on each branch's own path."
function represent(layer::_CBOLayer, protocol::GateProtocol, loss::AbstractLoss, t)
    rep = layer.motion
    d = [-0.5im * sum(loss_rate(loss, m, atom_position(rep, layer, protocol, s, m, t), t)
                      for (s, m) in enumerate(c)) for c in _configs(layer)]
    return _diag_op(layer, d)
end

"Level shifts: diagonal, δ_{m₁}(t) + δ_{m₂}(t)."
represent(layer::_CBOLayer, protocol::GateProtocol, ls::LevelShifts, t) =
    _diag_op(layer, [level_shift(ls, c[1], t) + level_shift(ls, c[2], t) for c in _configs(layer)])

function _level_index(layer, m)
    i = findfirst(==(m), levels(layer.internal))
    i === nothing && throw(ArgumentError("level $m is not in the layer's internal model " *
        "$(levels(layer.internal)); use e.g. InternalLevels([:g0, :g1, :$m])"))
    return i
end

"Laser: Σ_s Σ_(g,e,w) (w/2)[Ω(R_s, t)|e⟩⟨g|_s + h.c.] − Δ(t) Σ_s Σ_e |e⟩⟨e|_s."
function represent(layer::_CBOLayer, protocol::GateProtocol, laser::AbstractLaser, t)
    rep, b = layer.motion, hilbert_space(layer, protocol)
    ab = _atom_basis(layer)
    where_ = get(layer.options, AbstractLaser, :lower)
    H = 0 * identityoperator(b)
    Δ = detuning(laser, t)
    uppers = unique(c[2] for c in couplings(laser))
    for s in 1:protocol.nsites
        for (g, e, w) in couplings(laser)
            Rg = atom_position(rep, layer, protocol, s, g, t)
            Re = atom_position(rep, layer, protocol, s, e, t)
            R = where_ == :lower ? Rg : where_ == :upper ? Re : (Rg + Re) / 2
            σ = transition(ab, _level_index(layer, e), _level_index(layer, g))   # |e⟩⟨g|
            term = (w / 2) * rabi(laser, R, t) * embed(b, s, σ)
            H += term + dagger(term)
        end
        for e in uppers
            H -= Δ * embed(b, s, transition(ab, _level_index(layer, e), _level_index(layer, e)))
        end
    end
    return H
end

represent(layer::_CBOLayer, protocol::GateProtocol, ::KineticEnergy, t) =
    0 * identityoperator(hilbert_space(layer, protocol))

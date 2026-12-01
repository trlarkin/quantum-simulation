"""
    Layer(internal, motion; env = Closed(), options = Dict(), name)

One level of approximation: a choice of internal levels, motional representation and
environment, plus optional per-piece approximations (`options[PieceType]`).
"""
struct Layer{I<:InternalModel, M<:MotionalRep, E<:Environment}
    internal::I
    motion::M
    env::E
    options::Dict{Type, Any}
    name::Symbol
end

Layer(internal::InternalModel, motion::MotionalRep; env::Environment = Closed(),
      options = Dict{Type,Any}(), name::Symbol = Symbol(nameof(typeof(motion)))) =
    Layer(internal, motion, env, Dict{Type,Any}(options), name)

Base.show(io::IO, l::Layer) =
    print(io, "Layer(", l.name, ": ", nameof(typeof(l.internal)), " × ",
          nameof(typeof(l.motion)), " × ", nameof(typeof(l.env)), ")")

# ---- what each (internal, motion) combination must implement ----

"""
    hilbert_space(layer, protocol) -> QuantumOptics basis

The layer's Hilbert space as a QuantumOptics.jl basis, e.g.
`NLevelBasis(n) ⊗ NLevelBasis(n)` for `ClassicalBO`, with `FockBasis(nmax)` or
`PositionBasis(...)` factors added for the quantum motional reps.
"""
hilbert_space(layer::Layer, protocol::GateProtocol) =
    notimplemented(:hilbert_space, layer.internal, layer.motion, protocol)

"""
    represent(layer, protocol, piece, t) -> Operator

QuantumOptics operator of `piece` at time `t` on `hilbert_space(layer, protocol)`.
Dispatch on `(layer.motion, piece)`; the piece's own functions are evaluated on
`atom_position(layer.motion, ...)`, which is a number or an operator.
"""
represent(layer::Layer, protocol::GateProtocol, piece::AbstractPiece, t) =
    notimplemented(:represent, layer.motion, piece, t)

"""
    hamiltonian(layer, protocol, t) -> Operator

Ĥ(t) = Σ over pieces of `represent(layer, protocol, piece, t)`. All pieces act at the
same time, so they are summed and propagated together.
"""
hamiltonian(layer::Layer, protocol::GateProtocol, t) =
    sum(represent(layer, protocol, p, t) for p in pieces(protocol))

"""
    computational_embedding(layer, protocol, k) -> Ket

State for computational input `k ∈ 1:4` (|00⟩, |01⟩, |10⟩, |11⟩): just |ab⟩ for
`ClassicalBO`, |ab⟩ ⊗ |χ_ab(0)⟩ for the quantum reps.
"""
computational_embedding(layer::Layer, protocol::GateProtocol, k::Int) =
    notimplemented(:computational_embedding, layer.motion, protocol, k)

"""
    jump_operators(layer, protocol, env::Lindblad) -> (rates, J)

Collapse operators Ĵ_i (QuantumOptics operators) and their rates γ_i for this layer,
built from `env.rates`. Needed for `Lindblad` propagation; physics still to be written.
"""
jump_operators(layer::Layer, protocol::GateProtocol, env::Environment) =
    notimplemented(:jump_operators, layer.motion, env)

"""
    propagate(layer, protocol; kwargs...) -> Trajectory

Evolve all four computational inputs through the gate and store them at
`protocol.tsave`, using `QuantumOptics.timeevolution`. Generic for every motional rep:
it only needs `computational_embedding` and `hamiltonian`. `kwargs` (e.g. `reltol`,
`abstol`) go to the solver. A rep may override it (e.g. split-operator on a grid).

- `Closed`: `timeevolution.schroedinger_dynamic`, states are `Ket`s.
- `Lindblad`: `timeevolution.master_dynamic` with `jump_operators`, states are density operators.
"""
function propagate(layer::Layer{<:InternalModel, <:MotionalRep, Closed}, protocol::GateProtocol; kwargs...)
    H(t, ψ) = hamiltonian(layer, protocol, t)
    states = ntuple(4) do k
        _, ψt = timeevolution.schroedinger_dynamic(protocol.tsave,
                    computational_embedding(layer, protocol, k), H; kwargs...)
        ψt
    end
    return Trajectory(layer, protocol, copy(protocol.tsave), states)
end

function propagate(layer::Layer{<:InternalModel, <:MotionalRep, Lindblad}, protocol::GateProtocol; kwargs...)
    rates, J = jump_operators(layer, protocol, layer.env)
    Jd = dagger.(J)
    f(t, ρ) = (hamiltonian(layer, protocol, t), J, Jd)
    states = ntuple(4) do k
        ψ0 = computational_embedding(layer, protocol, k)
        _, ρt = timeevolution.master_dynamic(protocol.tsave, dm(ψ0), f; rates, kwargs...)
        ρt
    end
    return Trajectory(layer, protocol, copy(protocol.tsave), states)
end

propagate(layer::Layer, protocol::GateProtocol; kwargs...) =
    notimplemented(:propagate, layer.motion, layer.env, protocol)

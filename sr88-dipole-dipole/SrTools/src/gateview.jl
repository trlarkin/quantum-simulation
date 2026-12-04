# Gate-level views that work for any layer: the internal density matrix, the phase each
# computational input picks up, and the effective two-level system the laser drives.
# Used by `animate_gate` / `draw_gate` (Makie extension).

"""
    internal_density(rep, layer, protocol, ψ, t) -> Matrix{ComplexF64}

Two-atom internal density matrix ρ_int = Tr_motion |ψ⟩⟨ψ| (n² × n², configuration
(a, b) at index i_a + n(i_b − 1)). For `ClassicalBO` it is |ψ⟩⟨ψ| itself. A quantum
layer gives a mixed ρ_int when the motion is entangled with the internal state.
"""
internal_density(::ClassicalBO, layer, protocol, ψ::Ket, t) = ψ.data * ψ.data'
internal_density(::QuantumHarmonic, layer, protocol, ψ::Ket, t) = Matrix(ptrace(ψ, [3, 4]).data)
function internal_density(::QuantumGrid, layer, protocol, ψ::Ket, t)
    n = nlevels(layer.internal)
    A = reshape(ψ.data, n * n, :)
    return A * A'
end
internal_density(rep::MotionalRep, layer, protocol, ψ, t) = notimplemented(:internal_density, rep)

"""
    reference_trajectory(layer, protocol; kwargs...) -> Trajectory

The same gate with every `AbstractLaser` and `AbstractInteraction` removed: only traps,
motion and level shifts. Its states carry the dynamic (single-atom) phases, so
⟨ψ_ref,k(t)|ψ_k(t)⟩ isolates what the laser and the interaction do. `kwargs` as for
`simulate` (e.g. `method`, `dt`).
"""
reference_trajectory(layer::Layer, protocol::GateProtocol; kwargs...) =
    propagate(layer, without(protocol, AbstractLaser, AbstractInteraction); kwargs...)

"""
    gate_phases(traj, ref) -> (; t, amp, φ, φc)

`amp[k, i] = ⟨ψ_ref,k(tᵢ)|ψ_k(tᵢ)⟩`: the part of input k that is still "where it would
be without laser and interaction" (motion included for quantum layers). `φ[k, :]` is its
unwrapped phase, the phase the gate writes on input k, and
`φc = φ₀₀ − φ₀₁ − φ₁₀ + φ₁₁` is the running conditional phase (π for a CZ).
"""
function gate_phases(traj::Trajectory, ref::Trajectory)
    nt = length(traj.t)
    amp = [ComplexF64(dagger(ref.states[k][i]) * traj.states[k][i]) for k in 1:4, i in 1:nt]
    φ = similar(amp, Float64)
    for k in 1:4
        φ[k, :] = _unwrap(angle.(amp[k, :]))
    end
    φc = φ[1, :] .- φ[2, :] .- φ[3, :] .+ φ[4, :]
    return (; t = traj.t, amp, φ, φc)
end

function _unwrap(x)
    y = copy(x)
    for i in 2:length(y)
        d = y[i] - y[i-1]
        y[i] -= 2π * round(d / 2π)
    end
    return y
end

"""
    two_level_view(layer, protocol, k, t) -> (; E0, Ω, bright, labels, levels)

The effective two-level picture of computational input `k` at time t, from the internal
Hamiltonian with atoms at their trap minima (exact for `ClassicalBO`, the well-centre
value for quantum layers):

- `Ω`: effective Rabi frequency 2‖(1 − |k⟩⟨k|) Ĥ_laser |k⟩‖ (0 when the laser is off).
- `bright`: the state the laser couples |k⟩ to, (1 − |k⟩⟨k|)Ĥ_laser|k⟩ normalised, as a
  vector over `labels` (configurations like "g1f", see `config_label`).
- `levels`: the dressed levels the bright state spreads over once the laser-free
  Ĥ₀ (traps, level shifts, interactions) is diagonalised in the manifold connected to it:
  a vector of `(; Δ, w, main)`, Δ = E_n − E_k (the detuning the laser sees), w the weight
  |⟨n|bright⟩|² (so that level is driven with Rabi frequency √w Ω), and `main` the
  configuration with the largest weight in |n⟩.
- `E0`: ⟨k|Ĥ₀|k⟩.

`bright = nothing` if the laser does not couple |k⟩ at time t; pass `bright` from a time
when it does (`two_level_view(...; bright)`) to follow the same two-level system.
"""
function two_level_view(layer::Layer, protocol::GateProtocol, k::Int, t; bright = nothing, tol = 1e-9)
    Lc = Layer(layer.internal, ClassicalBO(); options = layer.options, name = :view)
    H = Matrix(hamiltonian(Lc, protocol, t).data)
    H0 = Matrix(hamiltonian(Lc, without(protocol, AbstractLaser), t).data)
    HL = H - H0
    n = nlevels(layer.internal)
    labels = [config_label(levels(layer.internal)[mod1(i, n)], levels(layer.internal)[cld(i, n)]) for i in 1:n^2]
    ik = _cidx(Lc, _COMP[k])
    vk = zeros(ComplexF64, n^2); vk[ik] = 1
    v = HL * vk; v[ik] = 0
    Ω = 2norm(v)
    if bright === nothing && Ω > tol
        bright = v / norm(v)
    end
    E0 = real(H0[ik, ik])
    bright === nothing && return (; E0, Ω, bright, labels, levels = NamedTuple[])
    # manifold connected to the bright state's support through Ĥ₀ (excluding |k⟩)
    S = Set(i for i in eachindex(bright) if abs(bright[i]) > 1e-6 && i != ik)
    grow = true
    while grow
        grow = false
        for i in collect(S), j in 1:n^2
            (j == ik || j in S || abs(H0[i, j]) < tol) && continue
            push!(S, j); grow = true
        end
    end
    Sv = sort(collect(S))
    E = eigen(Hermitian(H0[Sv, Sv]))
    bS = bright[Sv]
    lv = [(; Δ = E.values[m] - E0, w = abs2(dot(E.vectors[:, m], bS)),
             main = labels[Sv[argmax(abs2.(E.vectors[:, m]))]]) for m in eachindex(E.values)]
    return (; E0, Ω, bright, labels, levels = lv)
end

"""
    bloch_vector(traj, k, i, bright) -> (x, y, z)

Bloch vector of input k at saved time i in the two-level space {|k⟩, |bright⟩} built from
`internal_density`: z = ρ_kk − ρ_bb, x + iy = 2⟨b|ρ|k⟩, normalised by the population in
the two-level space. |r| < 1 means the motion (or other levels) carries coherence away.
"""
function bloch_vector(traj::Trajectory, k::Int, i::Int, bright::AbstractVector)
    layer, p = traj.layer, traj.protocol
    ρ = internal_density(layer.motion, layer, p, traj.states[k][i], traj.t[i])
    n = nlevels(layer.internal)
    ik = _cidx(layer, _COMP[k])
    ρkk = real(ρ[ik, ik]); ρbb = real(dot(bright, ρ * bright)); ρbk = dot(bright, ρ[:, ik])
    pop = ρkk + ρbb
    pop < 1e-12 && return (0.0, 0.0, 0.0)
    return (2real(ρbk) / pop, 2imag(ρbk) / pop, (ρkk - ρbb) / pop)
end

"""
    animate_gate(traj, ref, filename; fps = 20, every = 1, energy_scale = 1, energy_unit = "",
                 xs = nothing)

Companion movie, one column per computational input: the scene (`draw_scene` panel),
the Bloch sphere of the driven two-level system {|k⟩, bright}, the level diagram with Ω
and the detunings of the dressed levels, and the phase the gate writes on each input with
the running conditional phase φ_c(t). `ref = reference_trajectory(layer, protocol; ...)`.
`ref` can also be the result of `gate_phases(traj, ref)`, so the reference trajectory can
be freed first (useful for large quantum layers). `energy_scale` converts energies for the labels (e.g. `1/2π` with `energy_unit = "MHz"`
when energies are in rad/µs). Needs a Makie backend.
"""
function animate_gate end

"`draw_gate(traj, ref, t; ...)`: one frame of `animate_gate` as a Figure."
function draw_gate end

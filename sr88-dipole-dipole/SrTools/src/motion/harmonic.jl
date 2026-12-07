"""
    QuantumHarmonic(nmax; ω0 = nothing)

Quantum motion in a truncated Fock basis, one oscillator per atom. Hilbert space
(QuantumOptics, ħ = 1):

NLevelBasis(n) ⊗ NLevelBasis(n) ⊗ FockBasis(nmax) ⊗ FockBasis(nmax)
(internal atom 1, internal atom 2, motion atom 1, motion atom 2)

Each atom's motion is expanded about a fixed reference frame set at t = 0: centre R₀ₛ
(mean of that site's well positions over the internal levels) and frequency ω₀
(the trap's `trap_frequency` if it has one, else the curvature at the |0⟩ well, or the
`ω0` given here), so R̂ₛ = R₀ₛ + x₀(â + â†), P̂ₛ = i√(Mω₀/2)(â† − â), x₀ = 1/√(2Mω₀).

Any function of position (trap potential, laser coupling, interaction) is built in the
discrete-variable representation of R̂ (diagonalise R̂, apply f to its eigenvalues), so
pieces only ever need scalar `R`. The trap and laser therefore act on the atom's real
wavepacket, which brings in motional excitation, recoil and Franck–Condon overlaps.

Needs a `KineticEnergy` piece (for the mass) and a trap. Valid while the wells move by
less than about x₀√nmax from R₀ₛ; for large transport use `QuantumGrid`.
"""
struct QuantumHarmonic <: MotionalRep
    nmax::Int
    ω0::Union{Nothing, Float64}
end
QuantumHarmonic(nmax::Int; ω0 = nothing) = QuantumHarmonic(nmax, ω0 === nothing ? nothing : float(ω0))

const _QHLayer = Layer{<:InternalModel, QuantumHarmonic}

# ---- frame and single-site operators ----

function _mass(protocol)
    i = findfirst(x -> x isa KineticEnergy, pieces(protocol))
    i === nothing && throw(ArgumentError("QuantumHarmonic needs a KineticEnergy piece for the mass"))
    return pieces(protocol)[i].mass
end

trap_frequency(trap::AbstractTrap, t) = nothing   # traps may define it; otherwise use curvature

# The frame only depends on t = 0 data, so it is computed once per (layer, protocol, site).
const _FRAME_CACHE = Dict{Tuple{UInt,UInt,Int}, Any}()
_frame(layer::_QHLayer, protocol, s::Int) =
    get!(() -> _compute_frame(layer, protocol, s), _FRAME_CACHE, (objectid(layer), objectid(protocol), s))

function _compute_frame(layer::_QHLayer, protocol, s::Int)
    trap, M = _trap(protocol), _mass(protocol)
    R0 = sum(minima(trap, m, s, 0.0) for m in levels(layer.internal)) / nlevels(layer.internal)
    ω0 = layer.motion.ω0
    if ω0 === nothing
        ω0 = trap_frequency(trap, 0.0)
    end
    if ω0 === nothing
        c = minima(trap, :g0, s, 0.0); h = 1e-4 * max(abs(c), 1.0)
        V(x) = real(potential(trap, :g0, x, 0.0))
        ω0 = sqrt(max((V(c + h) - 2V(c) + V(c - h)) / h^2, eps()) / M)
    end
    x0 = sqrt(1 / (2M * ω0))
    fb = FockBasis(layer.motion.nmax)
    a = dense(destroy(fb)).data
    X = x0 .* (a + a')
    P = im * sqrt(M * ω0 / 2) .* (a' - a)
    F = eigen(Hermitian(X))
    return (; R0, ω0, x0, M, fb, X, P, xs = R0 .+ F.values, W = F.vectors)
end

# f(R̂) for one site, f evaluated on absolute positions
_fop(fr, f) = DenseOperator(fr.fb, fr.W * Diagonal(f.(fr.xs)) * fr.W')

_atom_basis(layer::_QHLayer) = NLevelBasis(nlevels(layer.internal))
_int_ket(layer, c) = nlevelstate(_atom_basis(layer), _level_index(layer, c[1])) ⊗
                     nlevelstate(_atom_basis(layer), _level_index(layer, c[2]))
_proj(layer, m) = transition(_atom_basis(layer), _level_index(layer, m), _level_index(layer, m))

function hilbert_space(layer::_QHLayer, protocol::GateProtocol)
    protocol.nsites == 2 || notimplemented(:hilbert_space_nsites, protocol.nsites)
    ab, fb = _atom_basis(layer), FockBasis(layer.motion.nmax)
    return ab ⊗ ab ⊗ fb ⊗ fb
end

atom_position(::QuantumHarmonic, layer, protocol, site::Int, level::Symbol, t) =
    (fr = _frame(layer, protocol, site); DenseOperator(fr.fb, fr.R0 .* Matrix(I, size(fr.X)...) .+ fr.X))

"Motional ground state χ_{s,m} of site `s` in the level-`m` potential at t = 0."
function motional_ground_state(layer::_QHLayer, protocol, s::Int, m::Symbol)
    fr, trap = _frame(layer, protocol, s), _trap(protocol)
    H = fr.P^2 / (2fr.M) + fr.W * Diagonal([real(potential(trap, m, x, 0.0)) for x in fr.xs]) * fr.W'
    v = eigen(Hermitian(H)).vectors[:, 1]
    v .*= cis(-angle(v[argmax(abs.(v))]))   # fix the arbitrary sign / phase
    return Ket(fr.fb, v)
end

function computational_embedding(layer::_QHLayer, protocol::GateProtocol, k::Int)
    c = _COMP[k]
    return _int_ket(layer, c) ⊗ motional_ground_state(layer, protocol, 1, c[1]) ⊗
           motional_ground_state(layer, protocol, 2, c[2])
end

# ---- operators ----

function represent(layer::_QHLayer, protocol::GateProtocol, trap::AbstractTrap, t)
    B = hilbert_space(layer, protocol)
    H = 0 * identityoperator(B)
    for s in 1:protocol.nsites
        fr = _frame(layer, protocol, s)
        for m in levels(layer.internal)
            H += embed(B, [s, 2 + s], [_proj(layer, m), _fop(fr, x -> real(potential(trap, m, x, t)))])
        end
    end
    return H
end

function represent(layer::_QHLayer, protocol::GateProtocol, ke::KineticEnergy, t)
    B = hilbert_space(layer, protocol)
    return sum(embed(B, 2 + s, (fr = _frame(layer, protocol, s);
                                DenseOperator(fr.fb, fr.P^2 / (2ke.mass)))) for s in 1:protocol.nsites)
end

function represent(layer::_QHLayer, protocol::GateProtocol, int::AbstractInteraction, t)
    B = hilbert_space(layer, protocol)
    f1, f2 = _frame(layer, protocol, 1), _frame(layer, protocol, 2)
    W12 = kron(f2.W, f1.W)                   # QuantumOptics: first factor runs fastest
    H = 0 * identityoperator(B)
    for c in interacting_levels(int)
        Vd = vec([real(interaction_energy(int, c, x1, x2)) for x1 in f1.xs, x2 in f2.xs])
        Vop = DenseOperator(f1.fb ⊗ f2.fb, W12 * Diagonal(Vd) * W12')
        H += embed(B, [1, 2], [_proj(layer, c[1]), _proj(layer, c[2])]) * embed(B, [3, 4], Vop)
    end
    ab, kept = _atom_basis(layer), Set(levels(layer.internal))
    for (from, to) in interaction_couplings(int)
        all(in(kept), (from..., to...)) || continue
        Jd = vec([coupling_energy(int, from, to, x1, x2) for x1 in f1.xs, x2 in f2.xs])
        Jop = DenseOperator(f1.fb ⊗ f2.fb, W12 * Diagonal(Jd) * W12')
        σ1 = transition(ab, _level_index(layer, to[1]), _level_index(layer, from[1]))
        σ2 = transition(ab, _level_index(layer, to[2]), _level_index(layer, from[2]))
        term = embed(B, [1, 2], [σ1, σ2]) * embed(B, [3, 4], Jop)
        H += term + dagger(term)
    end
    return H
end

function represent(layer::_QHLayer, protocol::GateProtocol, loss::AbstractLoss, t)
    B = hilbert_space(layer, protocol)
    H = 0 * identityoperator(B)
    for s in 1:protocol.nsites
        fr = _frame(layer, protocol, s)
        for m in levels(layer.internal)
            H += embed(B, [s, 2 + s], [_proj(layer, m), _fop(fr, x -> -0.5im * loss_rate(loss, m, x, t))])
        end
    end
    return H
end

function represent(layer::_QHLayer, protocol::GateProtocol, ls::LevelShifts, t)
    B = hilbert_space(layer, protocol)
    H = 0 * identityoperator(B)
    for s in 1:protocol.nsites, m in levels(layer.internal)
        δ = level_shift(ls, m, t)
        δ == 0 || (H += δ * embed(B, s, _proj(layer, m)))
    end
    return H
end

function represent(layer::_QHLayer, protocol::GateProtocol, laser::AbstractLaser, t)
    B, ab = hilbert_space(layer, protocol), _atom_basis(layer)
    H = 0 * identityoperator(B)
    Δ = detuning(laser, t)
    for s in 1:protocol.nsites
        fr = _frame(layer, protocol, s)
        Ωop = _fop(fr, x -> rabi(laser, x, t))
        for (g, e, w) in couplings(laser)
            σ = transition(ab, _level_index(layer, e), _level_index(layer, g))   # |e⟩⟨g|
            term = (w / 2) * embed(B, [s, 2 + s], [σ, Ωop])
            H += term + dagger(term)
        end
        for e in unique(c[2] for c in couplings(laser))
            H -= Δ * embed(B, s, _proj(layer, e))
        end
    end
    return H
end

# ---- observers ----

_qh_braket(e::Ket, ψ::Ket) = dagger(e) * ψ
_qh_braket(e::Ket, ρ::Operator) = dagger(e) * ρ * e

function internal_populations(::QuantumHarmonic, layer, protocol, ψ, t)
    ρ = ptrace(ψ, [3, 4])
    cs = [(a, b) for a in levels(layer.internal) for b in levels(layer.internal)]
    return Dict(_label(c) => real(expect(projector(_int_ket(layer, c)), ρ)) for c in cs)
end

amplitude(::QuantumHarmonic, layer, protocol, ψ, t, k::Int) =
    ComplexF64(_qh_braket(computational_embedding(layer, protocol, k), ψ))

# reduced state of one atom (internal ⊗ motion), and its motional block for level m
function _site_block(layer, protocol, ψ, s, m)
    other = s == 1 ? [2, 4] : [1, 3]
    ρs = ptrace(ψ, other)                               # NLevel ⊗ Fock, level index fastest
    n, l = nlevels(layer.internal), _level_index(layer, m)
    return ρs.data[l:n:end, l:n:end]
end

function mean_position(rep::QuantumHarmonic, layer, protocol, ψ, t, site::Int, level::Symbol)
    ρF = _site_block(layer, protocol, ψ, site, level)
    pop = real(tr(ρF))
    pop < 1e-12 && return float(minima(_trap(protocol), level, site, t))
    fr = _frame(layer, protocol, site)
    return fr.R0 + real(tr(ρF * fr.X)) / pop
end

"Harmonic-oscillator eigenfunctions φ₀…φ_nmax at x, length ℓ = √2 x₀, centred at R₀."
function _hermite_functions(fr, x, nmax)
    ℓ = sqrt(2) * fr.x0; ξ = (x - fr.R0) / ℓ
    φ = zeros(nmax + 1)
    φ[1] = π^(-1/4) / sqrt(ℓ) * exp(-ξ^2 / 2)
    nmax ≥ 1 && (φ[2] = sqrt(2) * ξ * φ[1])
    for n in 1:nmax-1
        φ[n+2] = sqrt(2 / (n + 1)) * ξ * φ[n+1] - sqrt(n / (n + 1)) * φ[n]
    end
    return φ
end

function motional_density(rep::QuantumHarmonic, layer, protocol, ψ, t, site::Int, level::Symbol, xs)
    ρF = _site_block(layer, protocol, ψ, site, level)
    pop = real(tr(ρF))
    pop < 1e-12 && return zeros(length(xs))
    fr = _frame(layer, protocol, site)
    return [(φ = _hermite_functions(fr, x, rep.nmax); real(φ' * ρF * φ) / pop) for x in xs]
end

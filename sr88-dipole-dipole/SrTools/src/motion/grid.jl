"""
    QuantumGrid(; dx = nothing, pad = nothing, points_per_x0 = 3, pad_x0 = 8, rmin = nothing)

Real-space grid per atom (1D). R̂ is diagonal on the grid points, P̂²/2M is the sinc-DVR
(spectrally accurate) kinetic matrix. Captures large transport distances, anharmonicity
and the full wavepacket shape. Hilbert space: `NLevel ⊗ NLevel ⊗ grid₁ ⊗ grid₂`, with
QuantumOptics `PositionBasis` factors.

Each atom's grid covers every well its levels visit during the gate (trap `minima`
sampled over [0, T]) plus `pad` on each side. Defaults are set from the trap curvature
at t = 0: x₀ = 1/√(2Mω), `dx = x₀ / points_per_x0`, `pad = pad_x0 · x₀`.
`rmin` (default `dx`) caps 1/|R₁ − R₂|ⁿ interactions where the two grids overlap.

Propagation is its own split-operator method (Strang splitting), because the
Hilbert space is too large for dense or ODE propagation of the full Ĥ:

e^{−iT̂δ/2} e^{−iD̂δ/2} e^{−iL̂δ/2} e^{−iV̂_intδ} e^{−iL̂δ/2} e^{−iD̂δ/2} e^{−iT̂δ/2}

- T̂: `KineticEnergy`, one N×N matrix exponential per atom.
- D̂: traps and `LevelShifts`, diagonal in level and position.
- L̂: lasers, an n×n exponential per atom and grid point.
- V̂_int: interactions (diagonal and exchange), an n²×n² exponential per grid point
  pair, computed once per step size because interactions do not depend on t.

The error is O(δ²) in the commutators. `simulate(layer, p; dt = 0.01)`, and `dt` can be a
function of t, as for `method = :expm`. Pieces are used only through their scalar
interface functions (`potential`, `level_shift`, `rabi`, `couplings`, `detuning`,
`interaction_energy`, `interaction_couplings`, `coupling_energy`).
"""
struct QuantumGrid <: MotionalRep
    dx::Union{Nothing,Float64}
    pad::Union{Nothing,Float64}
    points_per_x0::Float64
    pad_x0::Float64
    rmin::Union{Nothing,Float64}
end
QuantumGrid(; dx = nothing, pad = nothing, points_per_x0 = 3, pad_x0 = 8, rmin = nothing) =
    QuantumGrid(dx === nothing ? nothing : float(dx), pad === nothing ? nothing : float(pad),
                float(points_per_x0), float(pad_x0), rmin === nothing ? nothing : float(rmin))

const _QGLayer = Layer{<:InternalModel, QuantumGrid}

function _mass_of(protocol)
    i = findfirst(x -> x isa KineticEnergy, pieces(protocol))
    i === nothing && throw(ArgumentError("QuantumGrid needs a KineticEnergy piece (the mass)"))
    return pieces(protocol)[i].mass
end

# ---- the grids (one per site), cached per (layer, protocol) ----
const _GRID_CACHE = Dict{Tuple{UInt,UInt,Int}, Any}()
_grid(layer::_QGLayer, protocol, s::Int) =
    get!(() -> _compute_grid(layer, protocol, s), _GRID_CACHE, (objectid(layer), objectid(protocol), s))

function _compute_grid(layer::_QGLayer, protocol, s::Int)
    rep, trap, M = layer.motion, _trap(protocol), _mass_of(protocol)
    lv = levels(layer.internal)
    c = minima(trap, lv[1], s, 0.0); h = 1e-4 * max(abs(c), 1.0)
    V(x) = real(potential(trap, lv[1], x, 0.0))
    ω = sqrt(max((V(c + h) - 2V(c) + V(c - h)) / h^2, eps()) / M)
    x0 = sqrt(1 / (2M * ω))
    dx = something(rep.dx, x0 / rep.points_per_x0)
    pad = something(rep.pad, rep.pad_x0 * x0)
    ts = range(0, protocol.T, length = 401)
    ms = [minima(trap, m, s, t) for m in lv for t in ts]
    lo, hi = minimum(ms) - pad, maximum(ms) + pad
    N = ceil(Int, (hi - lo) / dx)
    b = PositionBasis(lo, lo + N * dx, N)
    xs = collect(samplepoints(b))
    # sinc-DVR kinetic energy, T_ij = (1/2M dx²) [π²/3 (i = j), 2(−1)^{i−j}/(i−j)²]
    K = [i == j ? π^2 / 3 : 2 * (-1.0)^(i - j) / (i - j)^2 for i in 1:N, j in 1:N] ./ (2M * dx^2)
    return (; b, xs, dx, N, K, x0, ω, M)
end

function hilbert_space(layer::_QGLayer, protocol::GateProtocol)
    protocol.nsites == 2 || notimplemented(:hilbert_space_nsites, protocol.nsites)
    ab = _atom_basis(layer)
    return ab ⊗ ab ⊗ _grid(layer, protocol, 1).b ⊗ _grid(layer, protocol, 2).b
end

atom_position(::QuantumGrid, layer, protocol, site::Int, level::Symbol, t) =
    (g = _grid(layer, protocol, site); DenseOperator(g.b, Matrix(Diagonal(complex.(g.xs)))))

"Motional ground state of `site` in the level-`m` potential at t = 0, on the grid (unit 2-norm)."
function motional_ground_state(layer::_QGLayer, protocol, s::Int, m::Symbol)
    g, trap = _grid(layer, protocol, s), _trap(protocol)
    H = Hermitian(g.K + Diagonal([real(potential(trap, m, x, 0.0)) for x in g.xs]))
    v = complex(eigen(H).vectors[:, 1])
    v .*= cis(-angle(v[argmax(abs.(v))]))
    return Ket(g.b, v)
end

_qg_shape(layer, protocol) = (n = nlevels(layer.internal);
    (n, n, _grid(layer, protocol, 1).N, _grid(layer, protocol, 2).N))

function computational_embedding(layer::_QGLayer, protocol::GateProtocol, k::Int)
    c = _COMP[k]
    return _int_ket(layer, c) ⊗ motional_ground_state(layer, protocol, 1, c[1]) ⊗
           motional_ground_state(layer, protocol, 2, c[2])
end

# ---- local (grid-point) pieces of Ĥ ----

"Diagonal energies D[m, x] of one atom: traps + level shifts − (i/2) loss rates, at time t."
function _diag_energies(layer, protocol, s, t)
    g, lv = _grid(layer, protocol, s), levels(layer.internal)
    D = zeros(has_loss(protocol) ? ComplexF64 : Float64, length(lv), g.N)
    for p in pieces(protocol)
        if p isa AbstractTrap
            for (i, m) in enumerate(lv), (j, x) in enumerate(g.xs)
                D[i, j] += real(potential(p, m, x, t))
            end
        elseif p isa LevelShifts
            for (i, m) in enumerate(lv)
                D[i, :] .+= level_shift(p, m, t)
            end
        elseif p isa AbstractLoss
            for (i, m) in enumerate(lv), (j, x) in enumerate(g.xs)
                D[i, j] -= 0.5im * loss_rate(p, m, x, t)
            end
        end
    end
    return D
end

"Laser Hamiltonian of one atom at position x (n × n), summed over lasers, or `nothing` if all Ω = 0."
function _laser_local(layer, protocol, x, t)
    n = nlevels(layer.internal)
    H = zeros(ComplexF64, n, n); any_on = false
    for laser in pieces(protocol)
        laser isa AbstractLaser || continue
        Ω = rabi(laser, x, t)
        for (gl, e, w) in couplings(laser)
            i, j = _level_index(layer, e), _level_index(layer, gl)
            H[i, j] += (w / 2) * Ω; H[j, i] += (w / 2) * conj(Ω)
            any_on |= Ω != 0
        end
        Δ = detuning(laser, t)
        for e in unique(c[2] for c in couplings(laser))
            H[_level_index(layer, e), _level_index(layer, e)] -= Δ
            any_on |= Δ != 0
        end
    end
    return any_on ? H : nothing
end

"Interaction Hamiltonian (n² × n², config index i₁ + n(i₂−1)) at positions x1, x2."
function _int_local(layer, protocol, x1, x2, rmin)
    n = nlevels(layer.internal); kept = Set(levels(layer.internal))
    H = zeros(ComplexF64, n^2, n^2)
    # cap the separation at rmin, keeping the sign
    R = x2 - x1
    abs(R) < rmin && (x2 = x1 + (R >= 0 ? rmin : -rmin))
    for int in pieces(protocol)
        int isa AbstractInteraction || continue
        for c in interacting_levels(int)
            all(in(kept), c) || continue
            i = _cidx(layer, c)
            H[i, i] += real(interaction_energy(int, c, x1, x2))
        end
        for (from, to) in interaction_couplings(int)
            all(in(kept), (from..., to...)) || continue
            J = coupling_energy(int, from, to, x1, x2)
            i, j = _cidx(layer, to), _cidx(layer, from)
            H[i, j] += J; H[j, i] += conj(J)
        end
    end
    return H
end

function _check_pieces(protocol)
    for p in pieces(protocol)
        p isa Union{AbstractTrap, AbstractLaser, AbstractInteraction, KineticEnergy, LevelShifts, AbstractLoss} ||
            notimplemented(:QuantumGrid_piece, p)
    end
end

# ---- split-operator propagation ----

# `store`: element type of the saved intermediate states (the last one is always ComplexF64).
# ComplexF32 halves the memory of a long trajectory, e.g. many frames for an animation.
function propagate(layer::Layer{<:InternalModel, QuantumGrid, Closed}, protocol::GateProtocol;
                   dt = nothing, method = :split, store::Type{<:Complex} = ComplexF64, kwargs...)
    dt === nothing && throw(ArgumentError("QuantumGrid propagation needs a time step, e.g. dt = 0.01"))
    _check_pieces(protocol)
    n, _, N1, N2 = _qg_shape(layer, protocol)
    g1, g2 = _grid(layer, protocol, 1), _grid(layer, protocol, 2)
    rmin = something(layer.motion.rmin, min(g1.dx, g2.dx))
    B = hilbert_space(layer, protocol)
    ts = protocol.tsave
    ψ0 = [computational_embedding(layer, protocol, k) for k in 1:4]
    Ψ = Array{ComplexF64}(undef, n, n, N1, N2, 4)
    for k in 1:4; Ψ[:, :, :, :, k] .= reshape(ψ0[k].data, n, n, N1, N2); end
    states = ntuple(k -> Ket[ψ0[k]], 4)
    Hint = [_int_local(layer, protocol, x1, x2, rmin) for x1 in g1.xs, x2 in g2.xs]
    int_trivial = all(iszero, Hint)
    cache = Dict{Float64, Any}()
    step_ops(δ) = get!(cache, round(δ, sigdigits = 12)) do
        K1 = exp(-im * (δ / 2) * Hermitian(g1.K)); K2 = exp(-im * (δ / 2) * Hermitian(g2.K))
        U = int_trivial ? nothing : [exp(-im * δ * Hermitian(H)) for H in Hint]
        (; K1, K2, U)
    end
    for i in 2:length(ts)
        δt = dt isa Function ? min(dt(ts[i-1]), dt(ts[i])) : dt
        nst = max(1, ceil(Int, (ts[i] - ts[i-1]) / δt - 1e-9))
        δ = (ts[i] - ts[i-1]) / nst
        ops = step_ops(δ)
        for j in 1:nst
            tm = ts[i-1] + (j - 0.5) * δ
            _kinetic!(Ψ, ops.K1, ops.K2)
            P1 = cis.(-(δ / 2) .* _diag_energies(layer, protocol, 1, tm))
            P2 = cis.(-(δ / 2) .* _diag_energies(layer, protocol, 2, tm))
            _diag!(Ψ, P1, P2)
            L1 = [(H = _laser_local(layer, protocol, x, tm); H === nothing ? nothing : exp(-im * (δ / 2) * Hermitian(H))) for x in g1.xs]
            L2 = [(H = _laser_local(layer, protocol, x, tm); H === nothing ? nothing : exp(-im * (δ / 2) * Hermitian(H))) for x in g2.xs]
            _laser!(Ψ, L1, L2)
            ops.U === nothing || _int!(Ψ, ops.U)
            _laser!(Ψ, L1, L2)
            _diag!(Ψ, P1, P2)
            _kinetic!(Ψ, ops.K1, ops.K2)
        end
        T = i == length(ts) ? ComplexF64 : store
        for k in 1:4
            push!(states[k], Ket(B, Vector{T}(vec(Ψ[:, :, :, :, k]))))
        end
    end
    return Trajectory(layer, protocol, copy(ts), states)
end

function _kinetic!(Ψ, K1, K2)
    n, _, N1, N2, nk = size(Ψ)
    # atom 1: act on dimension 3
    A = reshape(permutedims(Ψ, (3, 1, 2, 4, 5)), N1, :)
    Ψ .= permutedims(reshape(K1 * A, N1, n, n, N2, nk), (2, 3, 1, 4, 5))
    # atom 2: act on dimension 4
    Ψr = reshape(Ψ, n * n * N1, N2, nk)                  # shares memory with Ψ
    for k in 1:nk
        Ψr[:, :, k] = Ψr[:, :, k] * transpose(K2)
    end
    return Ψ
end

function _diag!(Ψ, P1, P2)
    n, _, N1, N2, _ = size(Ψ)
    Ψ .*= reshape(P1, n, 1, N1, 1, 1) .* reshape(P2, 1, n, 1, N2, 1)
    return Ψ
end

function _laser!(Ψ, L1, L2)
    n, _, N1, N2, nk = size(Ψ)
    tmp = zeros(ComplexF64, n, n)
    for k in 1:nk, j2 in 1:N2, j1 in 1:N1
        Mv = view(Ψ, :, :, j1, j2, k)                 # M[i1, i2]
        if L1[j1] !== nothing
            mul!(tmp, L1[j1], Mv); Mv .= tmp
        end
        if L2[j2] !== nothing
            mul!(tmp, Mv, transpose(L2[j2])); Mv .= tmp
        end
    end
    return Ψ
end

function _int!(Ψ, U)
    n, _, N1, N2, nk = size(Ψ)
    tmp = zeros(ComplexF64, n * n)
    for k in 1:nk, j2 in 1:N2, j1 in 1:N1
        v = reshape(view(Ψ, :, :, j1, j2, k), n * n)
        mul!(tmp, U[j1, j2], v); v .= tmp
    end
    return Ψ
end

# ---- observers ----

_qg_array(layer, protocol, ψ::Ket) = reshape(ψ.data, _qg_shape(layer, protocol))

function internal_populations(::QuantumGrid, layer, protocol, ψ, t)
    A = _qg_array(layer, protocol, ψ); lv = levels(layer.internal)
    p = dropdims(sum(abs2, A; dims = (3, 4)); dims = (3, 4))
    return Dict(_label((a, b)) => p[i, j] for (i, a) in enumerate(lv) for (j, b) in enumerate(lv))
end

amplitude(::QuantumGrid, layer, protocol, ψ, t, k::Int) =
    ComplexF64(dagger(computational_embedding(layer, protocol, k)) * ψ)

"|χ(x_j)|² of `site` in `level`, summed over the other atom (unnormalised, per grid point)."
function _site_density(layer, protocol, ψ, site, level)
    A = _qg_array(layer, protocol, ψ); l = _level_index(layer, level)
    return site == 1 ? vec(sum(abs2, A[l, :, :, :]; dims = (1, 3))) :
                       vec(sum(abs2, A[:, l, :, :]; dims = (1, 2)))
end

function mean_position(::QuantumGrid, layer, protocol, ψ, t, site::Int, level::Symbol)
    ρ = _site_density(layer, protocol, ψ, site, level); pop = sum(ρ)
    pop < 1e-12 && return float(minima(_trap(protocol), level, site, t))
    return sum(ρ .* _grid(layer, protocol, site).xs) / pop
end

function motional_density(::QuantumGrid, layer, protocol, ψ, t, site::Int, level::Symbol, xs)
    g = _grid(layer, protocol, site)
    ρ = _site_density(layer, protocol, ψ, site, level); pop = sum(ρ)
    pop < 1e-12 && return zeros(length(xs))
    ρ = ρ ./ (pop * g.dx)                                 # normalised density, ∫ρ dx = 1
    return map(xs) do x                                   # linear interpolation, 0 outside
        u = (x - g.xs[1]) / g.dx + 1; j = floor(Int, u)
        (j < 1 || j >= g.N) ? 0.0 : (1 - (u - j)) * ρ[j] + (u - j) * ρ[j+1]
    end
end

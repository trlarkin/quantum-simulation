# Realistic ⁸⁸Sr pieces for the dipole–dipole CZ gate, in physical units.
#
#   qubit        |0⟩ = 5s5p ³P₂ m = −2,  |1⟩ = ³P₂ m = +2
#   trap         spin-dependent lin-θ-lin lattice near the ³P₂ → 5s6s ³S₁ line (707.2 nm)
#   interaction  ³P₂ ↔ 5s4d ³D₃ at 2.923 µm (Γ = 2π × 57 kHz, d = 5.34 D): resonant
#                dipole–dipole exchange, plus the (weak) ³P₂–³P₂ magnetic dipole–dipole
#
# Units: ħ = 1, length in µm, time in µs, so energies are angular frequencies in rad/µs
# (2π × 1 MHz = 2π rad/µs). Quantization axis z = lattice axis = atom axis = B field.
#
# Level labels (single characters, as SrTools' scene helpers expect):
#   ³P₂:  m = −2 :0   −1 :a   0 :b   +1 :c   +2 :1
#   ³D₃:  m = −3 :r   −2 :s   −1 :f   0 :u   +1 :v   +2 :w   +3 :e
using SrTools, LinearAlgebra

# ───────────────────────────── constants ─────────────────────────────
const ħ_SI   = 1.054571817e-34
const h_SI   = 2π * ħ_SI
const amu    = 1.66053906660e-27
const ε0_SI  = 8.8541878128e-12
const μ0_4π  = 1e-7                       # μ₀/4π (SI)
const μB_SI  = 9.2740100783e-24
const Debye  = 3.33564e-30

"ħ = 1 mass of ⁸⁸Sr in µs/µm² (M = m/ħ)."
const M_Sr = 87.9056125 * amu / ħ_SI * 1e-6          # ≈ 1384

const g_P2 = 3 / 2                        # Landé g, ³P₂ (LS coupling)
const g_D3 = 4 / 3                        # Landé g, ³D₃
const λ_3S1 = 0.7072                       # µm, ³P₂ → ³S₁
const λ_DD  = 2.923                        # µm, ³P₂ → ³D₃ (arXiv:2606.02560)
const Γ_D3  = 2π * 0.057                   # rad/µs, ³D₃ linewidth (τ = 2.8 µs)

"μ_B B in rad/µs for B in gauss."
μB(B_G) = 2π * 1.39962449 * B_G

"""
Stretched (|J=2,m=2⟩ ↔ |J'=3,m'=3⟩) dipole C₃ = d²/(4πε₀ħ) in rad/µs·µm³, from Γ and λ:
d² = 3πε₀ħ Γ (λ/2π)³  ⇒  C₃ = (3/4) Γ (λ/2π)³. Gives d = 5.34 D and C₃ = 2π × 4.30 kHz·µm³.
"""
C3_stretched(Γ = Γ_D3, λ = λ_DD) = 0.75 * Γ * (λ / 2π)^3
dipole_debye(Γ = Γ_D3, λ = λ_DD) =
    sqrt(3π * ε0_SI * ħ_SI * Γ * 1e6 * (λ * 1e-6 / 2π)^3) / Debye

"³P₂–³P₂ magnetic C₃ prefactor (μ₀/4π)(g μ_B)²/ħ in rad/µs·µm³ (≈ 2π × 2.9 Hz·µm³ × ...)."
C3_magnetic(g = g_P2) = μ0_4π * (g * μB_SI)^2 / ħ_SI * 1e-6 * 1e18

# ───────────────────────────── angular momentum ─────────────────────────────
const P2_LABELS = Dict(-2 => Symbol("0"), -1 => :a, 0 => :b, 1 => :c, 2 => Symbol("1"))
const D3_LABELS = Dict(-3 => :r, -2 => :s, -1 => :f, 0 => :u, 1 => :v, 2 => :w, 3 => :e)
const ALL_LEVELS = [Symbol("0"), Symbol("1"), :a, :b, :c, :r, :s, :f, :u, :v, :w, :e]

"(J, m) of a level label: J = 2 for ³P₂, 3 for ³D₃."
function quantum_numbers(l::Symbol)
    for (m, s) in P2_LABELS; s == l && return (2, m); end
    for (m, s) in D3_LABELS; s == l && return (3, m); end
    throw(ArgumentError("unknown level $l"))
end
is_D3(l::Symbol) = quantum_numbers(l)[1] == 3

"Clebsch–Gordan ⟨j1 m1; j2 m2 | J M⟩ (integer j), Racah formula (memoised)."
const _CG_CACHE = Dict{NTuple{6,Int},Float64}()
clebsch(j1, m1, j2, m2, J, M) = get!(() -> _clebsch(j1, m1, j2, m2, J, M), _CG_CACHE, (j1, m1, j2, m2, J, M))
function _clebsch(j1, m1, j2, m2, J, M)
    (m1 + m2 == M && abs(m1) <= j1 && abs(m2) <= j2 && abs(M) <= J && abs(j1 - j2) <= J <= j1 + j2) || return 0.0
    f = factorial ∘ big
    pre = sqrt((2J + 1) * f(J + j1 - j2) * f(J - j1 + j2) * f(j1 + j2 - J) / f(j1 + j2 + J + 1)) *
          sqrt(f(J + M) * f(J - M) * f(j1 - m1) * f(j1 + m1) * f(j2 - m2) * f(j2 + m2))
    s = sum((-1)^k / (f(k) * f(j1 + j2 - J - k) * f(j1 - m1 - k) * f(j2 + m2 - k) *
                      f(J - j2 + m1 + k) * f(J - j1 - m2 + k))
            for k in 0:(j1 + j2 + J) if j1 + j2 - J - k >= 0 && j1 - m1 - k >= 0 &&
                j2 + m2 - k >= 0 && J - j2 + m1 + k >= 0 && J - j1 - m2 + k >= 0; init = big(0.0))
    return Float64(pre * s)
end

"""
Single-atom dipole components d_q (q = −1, 0, +1) on ALL_LEVELS, in units of the
stretched matrix element ⟨³D₃ 3|d₊₁|³P₂ 2⟩ = 1. Wigner–Eckart:
⟨3 m'|d_q|2 m⟩ ∝ ⟨2 m; 1 q|3 m'⟩, and ⟨2 m|d_q|3 m'⟩ = (−1)^q ⟨3 m'|d_{−q}|2 m⟩*.
"""
function dipole_components(lv = ALL_LEVELS)
    n = length(lv)
    d = Dict(q => zeros(ComplexF64, n, n) for q in -1:1)
    for (i, a) in enumerate(lv), (j, b) in enumerate(lv)
        (Ja, ma), (Jb, mb) = quantum_numbers(a), quantum_numbers(b)
        for q in -1:1
            if Ja == 3 && Jb == 2
                d[q][i, j] = clebsch(2, mb, 1, q, 3, ma)
            elseif Ja == 2 && Jb == 3
                d[q][i, j] = (-1)^q * clebsch(2, ma, 1, -q, 3, mb)
            end
        end
    end
    return d
end

"""
Two-atom dipole–dipole operator for R along z, in units of C₃/R³:
V̂ = d₁·d₂ − 3 d₁ᶻ d₂ᶻ = −2 d₁⁰d₂⁰ − d₁⁺d₂⁻ − d₁⁻d₂⁺ ... written out in Cartesian
components so the Hermiticity and signs come out of the algebra, not by hand.
Returns a matrix on lv ⊗ lv with index (i₁, i₂) ↦ (i₁ − 1)·n + i₂.
"""
function dd_matrix(lv = ALL_LEVELS)
    d = dipole_components(lv)
    dx = (d[-1] - d[1]) / sqrt(2)
    dy = im * (d[-1] + d[1]) / sqrt(2)
    dz = d[0]
    return kron(dx, dx) + kron(dy, dy) + kron(dz, dz) - 3kron(dz, dz)
end

# ───────────────────────────── pieces ─────────────────────────────
"""
    Sr3S1Lattice(; V0, θ, λ = 0.708)

Lin-θ-lin standing wave along z close to the ³P₂ → ³S₁ line: two σ± standing waves
shifted by ±θ/2. A ³P₂ level m sees σ⁺ with weight w₊(m) = |⟨2 m;1 1|1 m+1⟩|² and σ⁻
with w₋(m) = |⟨2 m;1 −1|1 m−1⟩|², normalised so the stretched states see depth V₀:

V_m(R) = −V₀ [w₊(m) cos²(kR + θ/2) + w₋(m) cos²(kR − θ/2)] / w_max.

m = −2 only sees σ⁺ and m = +2 only σ⁻ (³S₁ has no |m| = 3), so the qubit lattices are
perfectly spin-dependent. The ³D₃ polarisability near 707 nm is not modelled: a ³D₃
level m follows the ³P₂ level m − 1 it is excited from by the σ⁺ laser (so |e⟩ = m=+3
rides with |1⟩). Change `D3_parent` to test other assumptions. Lossless: photon
scattering from the near-resonant light is not included.
"""
struct Sr3S1Lattice{F} <: AbstractTrap
    V0::Float64
    θ::F
    λ::Float64
    D3_parent::Function
end
Sr3S1Lattice(; V0, θ, λ = 0.708, D3_parent = m -> clamp(m - 1, -2, 2)) =
    Sr3S1Lattice(float(V0), θ, float(λ), D3_parent)

lattice_spacing(tr::Sr3S1Lattice) = tr.λ / 2
k_lat(tr::Sr3S1Lattice) = 2π / tr.λ
θ_of(tr::Sr3S1Lattice, t) = tr.θ isa Real ? float(tr.θ) : float(tr.θ(t))

"σ± weights of the ³P₂ level that sets the potential of `l`."
function lattice_weights(tr::Sr3S1Lattice, l::Symbol)
    J, m = quantum_numbers(l)
    J == 3 && (m = tr.D3_parent(m))
    wp, wm = clebsch(2, m, 1, 1, 1, m + 1)^2, clebsch(2, m, 1, -1, 1, m - 1)^2
    wmax = clebsch(2, -2, 1, 1, 1, -1)^2
    return wp / wmax, wm / wmax
end

function SrTools.potential(tr::Sr3S1Lattice, l::Symbol, R, t)
    wp, wm = lattice_weights(tr, l)
    k, θ = k_lat(tr), θ_of(tr, t)
    return -tr.V0 * (wp * cos(k * R + θ / 2)^2 + wm * cos(k * R - θ / 2)^2)
end

# cos²-sum = const + ½Re[e^{2ikR}(w₊e^{iθ} + w₋e^{−iθ})]: maximum at 2kR = −arg(...)
function SrTools.minima(tr::Sr3S1Lattice, l::Symbol, site::Int, t)
    wp, wm = lattice_weights(tr, l)
    θ = θ_of(tr, t)
    shift = -angle(wp * cis(θ) + wm * cis(-θ)) / (2k_lat(tr))
    return site * lattice_spacing(tr) + shift
end
SrTools.trap_levels(::Sr3S1Lattice) = ALL_LEVELS

"Harmonic frequency of the stretched-state wells: ω = 2√(V₀ E_r), E_r = k²/2M."
lattice_ω(V0, λ = 0.708; M = M_Sr) = 2sqrt(V0 * (2π / λ)^2 / (2M))

"""
    zeeman_frame(B_G) -> LevelShifts

Zeeman energies in the frame that removes g_P m μ_B B from every ³P₂ level and makes
the σ⁺ laser resonant on |1⟩ → |e⟩: ³P₂ levels get 0, ³D₃ level m gets
δ_m = (g_D − g_P)(m − 3) μ_B B = (3 − m) μ_B B / 6. Both the laser (ΔM = +1, one
excitation) and the dipole–dipole exchange (ΔM = 0) stay time independent in it.
"""
zeeman_frame(B_G) = LevelShifts(Dict{Symbol,Any}(l => (g_D3 - g_P2) * (quantum_numbers(l)[2] - 3) * μB(B_G)
                                                 for l in values(D3_LABELS)))

"""
    sr_3D3_laser(; Ω, k = 2π/λ_DD, levels = ALL_LEVELS)

σ⁺ beam along z at 2.923 µm, resonant on |1⟩ = ³P₂ m=+2 → |e⟩ = ³D₃ m=+3. It also drives
every other ³P₂ m → ³D₃ m+1 with Clebsch–Gordan weight ⟨2 m;1 1|3 m+1⟩ (1 for the
stretched line, 1/√15 for |0⟩ → |f⟩); their detunings come from `zeeman_frame`.
"""
function sr_3D3_laser(; Ω, k = 2π / λ_DD, levels = ALL_LEVELS)
    w = Dict{Tuple{Symbol,Symbol},Float64}()
    for (m, g) in P2_LABELS
        e = get(D3_LABELS, m + 1, nothing)
        (e === nothing || !(g in levels) || !(e in levels)) && continue
        w[(g, e)] = clebsch(2, m, 1, 1, 3, m + 1)
    end
    ground = unique(first.(collect(keys(w)))); excited = unique(last.(collect(keys(w))))
    return ManifoldLaser(; Ω, k, ground, excited, weights = w)
end

"""
    SrDipoleExchange(; levels = ALL_LEVELS, C3 = C3_stretched())

Resonant ³P₂–³D₃ electric dipole–dipole interaction for two atoms on the z axis,
V̂ = (C₃/R³)[d̂₁·d̂₂ − 3d̂₁ᶻd̂₂ᶻ], with every Clebsch–Gordan factor computed from
`dd_matrix`, in the rotating-wave approximation: only terms that keep the number of
³D₃ excitations (|g e⟩ ↔ |e g⟩) are kept, since |g g⟩ ↔ |e e⟩ is off resonant by 2ω₀
(2 × 103 THz). Only off-diagonal (exchange) terms exist (no permanent dipoles), e.g. |e 0⟩ ↔ |1 f⟩ with |⟨1f|V̂|e0⟩| = (C₃/R³)/√15 and
|e 1⟩ ↔ |1 e⟩ with C₃/R³. Truncating `levels` drops couplings that leave the set.
"""
struct SrDipoleExchange <: AbstractInteraction
    C3::Float64
    coef::Dict{Tuple{Tuple{Symbol,Symbol},Tuple{Symbol,Symbol}}, ComplexF64}
end

function SrDipoleExchange(; levels = ALL_LEVELS, C3 = C3_stretched())
    V, n = dd_matrix(ALL_LEVELS), length(ALL_LEVELS)
    idx(a, b) = (findfirst(==(a), ALL_LEVELS) - 1) * n + findfirst(==(b), ALL_LEVELS)
    cfg = [(a, b) for a in levels for b in levels]
    coef = Dict{Tuple{Tuple{Symbol,Symbol},Tuple{Symbol,Symbol}}, ComplexF64}()
    for (i, c) in enumerate(cfg), (j, c2) in enumerate(cfg)
        j > i || continue
        nexc(c) = count(is_D3, c)
        nexc(c) == nexc(c2) || continue                  # RWA: drop |gg⟩ ↔ |ee⟩ (≈ 2ω₀ off)
        v = V[idx(c2...), idx(c...)]                     # ⟨c2|V|c⟩
        abs(v) > 1e-12 && (coef[(c, c2)] = v)
    end
    @assert all(abs(V[idx(c...), idx(c...)]) < 1e-12 for c in cfg)   # no diagonal part
    return SrDipoleExchange(float(C3), coef)
end

SrTools.interacting_levels(::SrDipoleExchange) = Tuple{Symbol,Symbol}[]
SrTools.interaction_energy(::SrDipoleExchange, c::Tuple{Symbol,Symbol}, R1, R2) = 0.0
SrTools.interaction_couplings(x::SrDipoleExchange) = collect(keys(x.coef))
SrTools.coupling_energy(x::SrDipoleExchange, from, to, R1, R2) =
    x.coef[(from, to)] * x.C3 / abs(R2 - R1)^3

"""
    SrMagneticDipole(; levels)

Diagonal (Ising) part of the ³P₂–³P₂ magnetic dipole–dipole interaction on the z axis,
V = −2 (μ₀/4π)(g μ_B)² m₁ m₂ / R³ (flip-flop terms are left out). Weak: ≈ 2π × 0.1 kHz
at 100 nm for |0⟩|1⟩, but it acts for the whole transport.
"""
struct SrMagneticDipole <: AbstractInteraction
    C::Dict{Tuple{Symbol,Symbol},Float64}
end
function SrMagneticDipole(; levels = ALL_LEVELS)
    P2 = [l for l in levels if !is_D3(l)]
    SrMagneticDipole(Dict((a, b) => -2C3_magnetic() * quantum_numbers(a)[2] * quantum_numbers(b)[2]
                          for a in P2 for b in P2 if quantum_numbers(a)[2] * quantum_numbers(b)[2] != 0))
end
SrTools.interacting_levels(x::SrMagneticDipole) = collect(keys(x.C))
SrTools.interaction_energy(x::SrMagneticDipole, c::Tuple{Symbol,Symbol}, R1, R2) = get(x.C, c, 0.0) / abs(R2 - R1)^3

# ───────────────────────────── the gate ─────────────────────────────
"""
    sr88_gate(; kwargs...) -> (protocol, info)

Defaults (all physical):
- lattice λ = 708 nm (≈ 1 THz red of ³P₂ → ³S₁), a = 354 nm, V₀ = h × 10 MHz
  (≈ 0.5 mK; ω = 2π × 425 kHz, x₀ ≈ 12 nm for the stretched states, so the packets stay
  apart at 50 nm; at h × 1 MHz, x₀ ≈ 21 nm and they overlap, see transport_quantum.jl)
- closest |1⟩₁–|0⟩₂ distance `dmin` = 50 nm: θ_max = π(1 − dmin/a)
- transport: θ(t) ramps up in `Tramp` = 40 µs (sin² profile), holds `Thold` = 1 µs,
  ramps down in 40 µs
- σ⁺ 2.923 µm 2π pulse, sin² envelope of length `τ` = 0.5 µs (peak Ω = 2π × 4 MHz),
  centred in the hold
- B = 5 G along z
"""
function sr88_gate(; V0 = 2π * 10.0, λ = 0.708, dmin = 0.050, Tramp = 40.0, Thold = 1.0,
                   τ = 0.5, B = 5.0, levels = ALL_LEVELS, nsave = 401, magnetic = true)
    a = λ / 2
    θmax = π * (1 - dmin / a)
    T = 2Tramp + Thold
    θ(t) = t < Tramp ? θmax * sin(π * t / (2Tramp))^2 :
           t < Tramp + Thold ? θmax : θmax * sin(π * (T - t) / (2Tramp))^2
    t0 = Tramp + Thold / 2 - τ / 2
    Ω(t) = t0 <= t <= t0 + τ ? (4π / τ) * sin(π * (t - t0) / τ)^2 : 0.0
    trap = Sr3S1Lattice(; V0, θ, λ)
    ps = AbstractPiece[trap, KineticEnergy(M_Sr), zeeman_frame(B), sr_3D3_laser(; Ω, levels),
                       SrDipoleExchange(; levels)]
    magnetic && push!(ps, SrMagneticDipole(; levels))
    tsave = sort(unique(vcat(range(0, T, length = nsave), range(t0, t0 + τ, length = 101))))
    p = GateProtocol(ps; T, tsave)
    return p, (; a, θmax, T, t0, τ, Ω, θ, ω = lattice_ω(V0, λ), x0 = sqrt(1 / (2M_Sr * lattice_ω(V0, λ))))
end

"Time step for `:expm`: fine during the pulse, coarse during the transport."
gate_dt(info; fine = 0.002, coarse = 0.05) =
    t -> (info.t0 - 0.01 <= t <= info.t0 + info.τ + 0.01 ? fine : coarse)

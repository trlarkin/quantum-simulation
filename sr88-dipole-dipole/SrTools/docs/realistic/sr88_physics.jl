# Realistic ⁸⁸Sr pieces for the dipole–dipole CZ gate, in physical units.
#
#   qubit        |g₀⟩ = 5s5p ³P₂ m = −2,  |g₁⟩ = ³P₂ m = +2
#   trap         spin-dependent lin-θ-lin lattice near the ³P₂ → 5s6s ³S₁ line (707.2 nm)
#   interaction  ³P₂ ↔ 5s4d ³D₃ at 2.923 µm (Γ = 2π × 57 kHz, d = 5.34 D): resonant
#                dipole–dipole exchange, plus the (weak) ³P₂–³P₂ magnetic dipole–dipole
#
# Units: ħ = 1, length in µm, time in µs, so energies are angular frequencies in rad/µs
# (2π × 1 MHz = 2π rad/µs). Electromagnetism in Gaussian (CGS) units: 4πε₀ = 1, μ₀/4π = 1,
# so V_dd = (d₁·d₂ − 3 d₁ᶻd₂ᶻ)/R³ and V_mag = (μ₁·μ₂ − 3 μ₁ᶻμ₂ᶻ)/R³; the constants below
# are CGS (erg, cm, s, statC). Quantization axis z = lattice axis = atom axis = B field.
#
# Level labels:
#   ³P₂:  m = −2 :g0   −1 :a   0 :b   +1 :c   +2 :g1
#   ³D₃:  m = −3 :r   −2 :e0  −1 :f   0 :u   +1 :v   +2 :e1  +3 :t
using SrTools, LinearAlgebra

# ───────────────────────────── constants (CGS / Gaussian) ─────────────────────────────
const ħ_cgs  = 1.054571817e-27            # erg·s
const h_cgs  = 2π * ħ_cgs
const amu_g  = 1.66053906660e-24          # g
const μB_cgs = 9.2740100783e-21           # erg/G
const Debye  = 1e-18                      # statC·cm

"ħ = 1 mass of ⁸⁸Sr in µs/µm² (M = m/ħ)."
const M_Sr = 87.9056125 * amu_g / ħ_cgs * 1e-2   # g/(erg·s) = s/cm² → µs/µm² (×10⁶/10⁸); ≈ 1384

const g_P2 = 3 / 2                        # Landé g, ³P₂ (LS coupling)
const g_D3 = 4 / 3                        # Landé g, ³D₃
const λ_3S1 = 0.7072                       # µm, ³P₂ → ³S₁
const λ_DD  = 2.923                        # µm, ³P₂ → ³D₃ (arXiv:2606.02560)
const Γ_D3  = 2π * 0.057                   # rad/µs, ³D₃ linewidth (τ = 2.8 µs)
const τ_3S1 = 0.0141                       # µs, 5s6s ³S₁ lifetime (Porsev et al., arXiv:0807.1381; measured 10.9–15.0 ns)
const Γ_3S1 = 1 / τ_3S1                    # 1/µs, total ³S₁ decay rate (2π × 11.3 MHz)
const c_light = 2.99792458e8               # µm/µs

"Lattice detuning from ³P₂ → ³S₁ in rad/µs (negative = red): Δ_L = 2πc (1/λ − 1/λ₃S₁)."
lattice_detuning(λ) = 2π * c_light * (1 / λ - 1 / λ_3S1)

"μ_B B in rad/µs for B in gauss."
μB(B_G) = 2π * 1.39962449 * B_G

"""
Stretched (|J=2,m=2⟩ ↔ |J'=3,m'=3⟩) dipole C₃ = d²/ħ (Gaussian units) in rad/µs·µm³, from
Γ and λ: Γ = 4ω³d²/(3ħc³) ⇒ d² = (3/4) ħΓ (λ/2π)³ ⇒ C₃ = (3/4) Γ (λ/2π)³.
Gives d = 5.34 D and C₃ = 2π × 4.30 kHz·µm³.
"""
C3_stretched(Γ = Γ_D3, λ = λ_DD) = 0.75 * Γ * (λ / 2π)^3
"d in debye (10⁻¹⁸ statC·cm): d² = (3/4) ħΓ (λ/2π)³ in CGS."
dipole_debye(Γ = Γ_D3, λ = λ_DD) =
    sqrt(0.75 * ħ_cgs * Γ * 1e6 * (λ * 1e-4 / 2π)^3) / Debye

"³P₂–³P₂ magnetic C₃ prefactor (g μ_B)²/ħ (Gaussian units) in rad/µs·µm³ (≈ 2π × 0.029 Hz·µm³)."
C3_magnetic(g = g_P2) = (g * μB_cgs)^2 / ħ_cgs * 1e-6 * 1e12     # erg·cm³/(erg·s) → rad/µs·µm³

# ───────────────────────────── angular momentum ─────────────────────────────
const P2_LABELS = Dict(-2 => :g0, -1 => :a, 0 => :b, 1 => :c, 2 => :g1)
const D3_LABELS = Dict(-3 => :r, -2 => :e0, -1 => :f, 0 => :u, 1 => :v, 2 => :e1, 3 => :t)
const ALL_LEVELS = [:g0, :g1, :a, :b, :c, :r, :e0, :f, :u, :v, :e1, :t]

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
level m follows the ³P₂ level it is excited from: m − q for laser polarization q (the
default `D3_parent` is for π light, q = 0, so |e₀⟩ rides with |g₀⟩ and |e₁⟩ with |g₁⟩). Change `D3_parent` to test other assumptions. Lossless: photon
scattering from the near-resonant light is not included.
"""
struct Sr3S1Lattice{F} <: AbstractTrap
    V0::Float64
    θ::F
    λ::Float64
    D3_parent::Function
    D3_depth::Float64      # ³D₃ well depth / parent ³P₂ well depth (1: rides along, 0: untrapped)
end
Sr3S1Lattice(; V0, θ, λ = 0.708, D3_parent = m -> clamp(m, -2, 2), D3_depth = 1.0) =
    Sr3S1Lattice(float(V0), θ, float(λ), D3_parent, float(D3_depth))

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
    s = is_D3(l) ? tr.D3_depth : 1.0
    return -s * tr.V0 * (wp * cos(k * R + θ / 2)^2 + wm * cos(k * R - θ / 2)^2)
end

# cos²-sum = const + ½Re[e^{2ikR}(w₊e^{iθ} + w₋e^{−iθ})]: maximum at 2kR = −arg(...)
function SrTools.minima(tr::Sr3S1Lattice, l::Symbol, site::Int, t)
    wp, wm = lattice_weights(tr, l)
    θ = θ_of(tr, t)
    shift = -angle(wp * cis(θ) + wm * cis(-θ)) / (2k_lat(tr))
    return site * lattice_spacing(tr) + shift
end
SrTools.trap_levels(::Sr3S1Lattice) = ALL_LEVELS

"""
    Sr3S1Scattering(lattice; ΔL = lattice_detuning(lattice.λ), Γ = Γ_3S1) <: AbstractLoss

Photon scattering from the lattice light through ³S₁, ³S₁ adiabatically eliminated:
a ³P₂ level m at R scatters at γ_m(R) = Γ |V_m(R)| / |Δ_L| (Grimm et al., arXiv:physics/9902072,
eq. 10, with the total ³S₁ decay rate). Every scattered photon counts as a lost atom. ³D₃ has no
E1 line to ³S₁ (ΔJ = 2), so it does not scatter. `ΔL` is a free knob at fixed V₀ (more power),
so only the loss changes. Uses the diagonal V_m; with `Sr3S1Raman` on, the exact scattering
operator also has small off-diagonal parts, which are left out.
"""
struct Sr3S1Scattering{T} <: AbstractLoss
    lattice::T
    ΔL::Float64
    Γ::Float64
end
Sr3S1Scattering(lattice; ΔL = lattice_detuning(lattice.λ), Γ = Γ_3S1) =
    Sr3S1Scattering(lattice, float(ΔL), float(Γ))
SrTools.loss_rate(s::Sr3S1Scattering, l::Symbol, R, t) =
    is_D3(l) ? 0.0 : s.Γ * abs(real(potential(s.lattice, l, R, t))) / abs(s.ΔL)

"""
    Sr3S1Raman(lattice; B = 0.0, levels = ALL_LEVELS) <: AbstractLaser

Off-diagonal part of the ³S₁-eliminated light-shift operator on ³P₂ in the lin-θ-lin lattice:
with σ± standing waves u±(R) = cos(kR ± θ/2), ³P₂ m ↔ m + 2 through ³S₁ m + 1,

⟨m+2|V̂|m⟩ = −(V₀/w_max) ⟨2 m+2; 1 −1|1 m+1⟩⟨2 m; 1 1|1 m+1⟩ u₊(R) u₋(R).

Its diagonal is `Sr3S1Lattice`'s V_m. In the Zeeman frame of `zeeman_frame` (³P₂ levels at zero
energy) the coupling rotates as e^{iω_Z t}, ω_Z = 2 g_P μ_B B. Written as a two-photon "laser"
(lower m, upper m + 2, detuning 0) so every layer handles it; it needs the ³P₂ levels a, b, c.
"""
struct Sr3S1Raman{T} <: AbstractLaser
    lattice::T
    ωZ::Float64
    pairs::Vector{Tuple{Symbol,Symbol,Float64}}
end
function Sr3S1Raman(lattice; B = 0.0, levels = ALL_LEVELS)
    wmax = clebsch(2, -2, 1, 1, 1, -1)^2
    pairs = Tuple{Symbol,Symbol,Float64}[]
    for m in -2:0
        lo, up = P2_LABELS[m], P2_LABELS[m + 2]
        (lo in levels && up in levels) || continue
        push!(pairs, (lo, up, clebsch(2, m + 2, 1, -1, 1, m + 1) * clebsch(2, m, 1, 1, 1, m + 1) / wmax))
    end
    return Sr3S1Raman(lattice, 2g_P2 * μB(B), pairs)
end
SrTools.couplings(r::Sr3S1Raman) = r.pairs
SrTools.detuning(::Sr3S1Raman, t) = 0.0
SrTools.rabi(r::Sr3S1Raman, t) = -2r.lattice.V0 * cis(r.ωZ * t)          # at u₊u₋ = 1
function SrTools.rabi(r::Sr3S1Raman, R::Real, t)
    k, θ = k_lat(r.lattice), θ_of(r.lattice, t)
    return -2r.lattice.V0 * cos(k * R + θ / 2) * cos(k * R - θ / 2) * cis(r.ωZ * t)
end
SrTools.draw!(ax, ::Sr3S1Raman, ctx::SceneContext) = nothing                # part of the lattice

"Harmonic frequency of the stretched-state wells: ω = 2√(V₀ E_r), E_r = k²/2M."
lattice_ω(V0, λ = 0.708; M = M_Sr) = 2sqrt(V0 * (2π / λ)^2 / (2M))

"""
    zeeman_frame(B_G; q = 0) -> LevelShifts

Zeeman energies in the frame that removes g_P m μ_B B from every ³P₂ level and makes a
laser of polarization q (0 = π, +1 = σ⁺) resonant on |g₁⟩ = ³P₂ m=+2 → ³D₃ m=2+q:
³P₂ levels get 0, ³D₃ level m gets δ_m = (g_D − g_P)(m − 2 − q) μ_B B. For π light that
is δ_m = (2 − m) μ_B B / 6, so |g₀⟩ → |e₀⟩ is detuned by (2/3) μ_B B (2π × 4.67 MHz at
5 G). Both the laser (one excitation, ΔM = q) and the dipole–dipole exchange (ΔM = 0)
stay time independent in it.

`P2 = true` keeps the ³P₂ Zeeman energies instead (³P₂ m: g_P (m − 2) μ_B B, ³D₃ m:
g_D (m − 2 − q) μ_B B, same qubit-line detunings): then the lattice Raman coupling
`Sr3S1Raman` m ↔ m ± 2 is time independent too (use it with `B = 0` there).
"""
zeeman_frame(B_G; q = 0, P2 = false) =
    P2 ? LevelShifts(Dict{Symbol,Any}(l => (is_D3(l) ? g_D3 * (quantum_numbers(l)[2] - 2 - q) :
                                                       g_P2 * (quantum_numbers(l)[2] - 2)) * μB(B_G)
                                      for l in ALL_LEVELS)) :
         LevelShifts(Dict{Symbol,Any}(l => (g_D3 - g_P2) * (quantum_numbers(l)[2] - 2 - q) * μB(B_G)
                                      for l in values(D3_LABELS)))

"""
    sr_3D3_laser(; Ω, q = 0, k = q == 0 ? 0.0 : 2π/λ_DD, Δ = 0, levels = ALL_LEVELS)

2.923 µm beam of polarization q (0 = π, the default; +1 = σ⁺), resonant on
|g₁⟩ = ³P₂ m=+2 → ³D₃ m=2+q. It drives every ³P₂ m → ³D₃ m+q with the Clebsch–Gordan
weight ⟨2 m;1 q|3 m+q⟩, normalised so that `Ω` is the Rabi frequency of the |g₁⟩ line.
For π light, |g₀⟩ → |e₀⟩ has the same weight as |g₁⟩ → |e₁⟩ (both 1/√3 before
normalisation), so both qubit states are driven, |g₀⟩ detuned by `zeeman_frame`.
π light travels perpendicular to z, so it gives no kick along the atom axis: k = 0.
A σ⁺ beam travels along z, k = 2π/λ.
"""
function sr_3D3_laser(; Ω, q = 0, k = q == 0 ? 0.0 : 2π / λ_DD, Δ = 0.0, levels = ALL_LEVELS)
    w = Dict{Tuple{Symbol,Symbol},Float64}()
    w1 = clebsch(2, 2, 1, q, 3, 2 + q)
    for (m, g) in P2_LABELS
        e = get(D3_LABELS, m + q, nothing)
        (e === nothing || !(g in levels) || !(e in levels)) && continue
        c = clebsch(2, m, 1, q, 3, m + q) / w1
        abs(c) > 1e-12 && (w[(g, e)] = c)
    end
    ground = unique(first.(collect(keys(w)))); excited = unique(last.(collect(keys(w))))
    return ManifoldLaser(; Ω, Δ, k, ground, excited, weights = w)
end

"""
    SrDipoleExchange(; levels = ALL_LEVELS, C3 = C3_stretched())

Resonant ³P₂–³D₃ electric dipole–dipole interaction for two atoms on the z axis,
V̂ = (C₃/R³)[d̂₁·d̂₂ − 3d̂₁ᶻd̂₂ᶻ], with every Clebsch–Gordan factor computed from
`dd_matrix`, in the rotating-wave approximation: only terms that keep the number of
³D₃ excitations (|g e⟩ ↔ |e g⟩) are kept, since |g g⟩ ↔ |e e⟩ is off resonant by 2ω₀
(2 × 103 THz). Only off-diagonal (exchange) terms exist (no permanent dipoles), e.g.
|e₁g₀⟩ ↔ |g₁e₀⟩ with ⟨g₁e₀|V̂|e₁g₀⟩ = −2 ⟨e₁|d̂ᶻ|g₁⟩⟨g₀|d̂ᶻ|e₀⟩ C₃/R³ = −(2/3) C₃/R³. Truncating `levels` drops couplings that leave the set.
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
V = −2 (g μ_B)² m₁ m₂ / R³ (Gaussian units; flip-flop terms are left out). Weak: ≈ 2π × 0.1 kHz
at 100 nm for |g₀⟩|g₁⟩, but it acts for the whole transport.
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
- lattice λ = 708 nm (2π × 479 GHz red of ³P₂ → ³S₁), a = 354 nm, V₀ = h × 10 MHz
  (≈ 0.5 mK; ω = 2π × 425 kHz, x₀ ≈ 12 nm for the stretched states, so the packets stay
  apart at 50 nm; at h × 1 MHz, x₀ ≈ 21 nm and they overlap, see transport_quantum.jl)
- closest |g₁⟩₁–|g₀⟩₂ distance `dmin` = 50 nm: θ_max = π(1 − dmin/a)
- transport: θ(t) ramps up in `Tramp` = 40 µs (sin² profile), holds `Thold` = 1 µs,
  ramps down in 40 µs
- π-polarized 2.923 µm box pulse (`pulse = :box`): Rabi frequency `Ω0` = 2π × 2 MHz,
  detuning `Δ` = Ω0/√3, length `τ` = π√3/Ω0, centred in the hold, on both qubit lines.
  `pulse = :sin2` gives a resonant sin² 2π pulse; `q` = 1 the old σ⁺ scheme on |g₁⟩ → |t⟩.
- `B` = 0 G (field along z; the two π qubit lines are degenerate only at B = 0)
- `magnetic = true`: ³P₂–³P₂ magnetic dipole–dipole interaction

Loss and lattice options (§10 of the md; all off by default, so the lossless numbers stand):
- `ΔL`: lattice detuning from ³S₁ in rad/µs for `Sr3S1Scattering` (`:auto` = from λ,
  2π × −479 GHz; `nothing` = no scattering). V₀ is kept, so only the loss changes.
- `decay = true`: ³D₃ decay Γ_D as loss (`LevelDecay`).
- `D3_depth`: ³D₃ well depth / parent ³P₂ depth (1 = the old assumption). With
  `compensate_D3 = true` the laser detuning absorbs the resulting line shift (1 − D3_depth)V₀
  at the well bottom.
- `raman = true`: `Sr3S1Raman`, the m ↔ m ± 2 lattice coupling (needs levels a, b, c).
- `two_tone = true`: a second π tone (2/3)μ_B B above the first, so at B ≠ 0 both qubit lines
  get Δ = Ω/√3 (each tone also drives the other line, δ₀ off resonance). Use a fine time step
  during the pulse, δt ≪ 1/δ₀ (`info.δ0`).
"""
function sr88_gate(; V0 = 2π * 10.0, λ = 0.708, dmin = 0.050, Tramp = 40.0, Thold = 1.0,
                   pulse = :box, Ω0 = 2π * 2.0, τ = pulse == :box ? π * sqrt(3) / Ω0 : 0.5,
                   Δ = pulse == :box ? Ω0 / sqrt(3) : 0.0, B = 0.0, q = 0, area = 1.0,
                   levels = ALL_LEVELS, nsave = 401, npulse = 101, magnetic = true,
                   ΔL = nothing, decay = false, D3_depth = 1.0, compensate_D3 = true, raman = false,
                   two_tone = false)
    a = λ / 2
    θmax = π * (1 - dmin / a)
    T = 2Tramp + Thold
    θ(t) = t < Tramp ? θmax * sin(π * t / (2Tramp))^2 :
           t < Tramp + Thold ? θmax : θmax * sin(π * (T - t) / (2Tramp))^2
    t0 = Tramp + Thold / 2 - τ / 2
    Ω(t) = !(t0 <= t <= t0 + τ) ? 0.0 :
           pulse == :box ? area * Ω0 : area * (4π / τ) * sin(π * (t - t0) / τ)^2
    trap = Sr3S1Lattice(; V0, θ, λ, D3_parent = m -> clamp(m - q, -2, 2), D3_depth)
    Δl = Δ + (compensate_D3 ? (1 - D3_depth) * V0 : 0.0)
    # with the Raman coupling, keep the ³P₂ Zeeman energies so that every term is static
    ps = AbstractPiece[trap, KineticEnergy(M_Sr), zeeman_frame(B; q, P2 = raman), sr_3D3_laser(; Ω, q, Δ = Δl, levels),
                       SrDipoleExchange(; levels)]
    magnetic && push!(ps, SrMagneticDipole(; levels))
    # second π tone, δ₀ = (2/3)μ_B B above the first, so |g₀⟩ → |e₀⟩ sees the same detuning as
    # |g₁⟩ → |e₁⟩. Both tones drive every line (cross terms included), rotating at δ₀ in this frame.
    δ0 = (g_D3 - g_P2) * (-4) * μB(B)
    if two_tone && δ0 != 0
        L2 = sr_3D3_laser(; Ω, q, Δ = 0.0, levels)               # Δ: the frame term comes from tone 1
        push!(ps, ManifoldLaser(; Ω, Δ = 0.0, φ = t -> -δ0 * t, k = L2.k, ground = L2.ground,
                                excited = L2.excited, weights = L2.weights))
    end
    ΔL === nothing || push!(ps, Sr3S1Scattering(trap; ΔL = ΔL === :auto ? lattice_detuning(λ) : ΔL))
    decay && push!(ps, LevelDecay(Dict(l => Γ_D3 for l in levels if is_D3(l))))
    if raman
        all(in(levels), (:a, :b, :c)) || @warn "raman = true without ³P₂ levels a, b, c: only couplings inside `levels` are kept"
        push!(ps, Sr3S1Raman(trap; B = 0.0, levels))           # static in the P2 = true frame
    end
    tsave = sort(unique(vcat(range(0, T, length = nsave), range(t0, t0 + τ, length = npulse))))
    p = GateProtocol(ps; T, tsave)
    return p, (; a, θmax, T, t0, τ, Ω, θ, δ0, ω = lattice_ω(V0, λ), x0 = sqrt(1 / (2M_Sr * lattice_ω(V0, λ))))
end

"Time step for `:expm`: fine during the pulse, coarse during the transport."
gate_dt(info; fine = 0.002, coarse = 0.05) =
    t -> (info.t0 - 0.01 <= t <= info.t0 + info.τ + 0.01 ? fine : coarse)

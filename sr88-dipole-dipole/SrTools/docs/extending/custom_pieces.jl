# Three user-defined pieces, written from scratch against the SrTools interfaces.
# This file is the code walked through in `extending_srtools.md` and the Pluto notebook.
#
# Units used in the tutorial (ħ = 1): length in units of the lattice spacing a = λ/2,
# so the lattice wavevector is k_L = π / a. Energies and times are then in matching
# (arbitrary) units; only the dimensionless combinations matter.

using SrTools

const L0, L1, LE = Symbol("0"), Symbol("1"), :e

# ─────────────────────────────────────────────────────────────────────────────
# 1. Spin-dependent sine-wave (lin-θ-lin style) lattice
# ─────────────────────────────────────────────────────────────────────────────
"""
    SpinDependentSineTrap(; V0, a = 1.0, θ, excited_follows = :1)

Two sinusoidal lattices, one per qubit state, that slide in opposite directions as the
polarisation angle θ(t) is turned (lin-θ-lin):

V̂_m(R̂, t) = −V₀ cos²(k_L R̂ − s_m θ(t)/2),  k_L = π/a,  s₀ = −1, s₁ = +1.

So |0⟩ = |m=−2⟩ wells move left and |1⟩ = |m=+2⟩ wells move right, each by θ/(2k_L).
At θ = π the |1⟩ well of site n sits on top of the |0⟩ well of site n + 1.
Atom `s` starts in the well at x = s·a. The excited level(s) are trapped by the lattice
of the state given in `excited_follows` (a modelling choice; change it as needed).
"""
struct SpinDependentSineTrap{F} <: AbstractTrap
    V0::Float64          # lattice depth
    a::Float64           # lattice spacing (λ/2)
    θ::F                 # θ(t), a function of time (or a number)
    excited_follows::Symbol
end

SpinDependentSineTrap(; V0, a = 1.0, θ, excited_follows = L1) =
    SpinDependentSineTrap(float(V0), float(a), θ, Symbol(excited_follows))

# helpers: the lattice wavevector, θ at time t, and which way a level's lattice moves
k_L(trap::SpinDependentSineTrap) = π / trap.a
θ_at(trap::SpinDependentSineTrap, t) = trap.θ isa Real ? float(trap.θ) : float(trap.θ(t))
function lattice_sign(trap::SpinDependentSineTrap, m::Symbol)
    m == L0 && return -1.0
    m == L1 && return +1.0
    return lattice_sign(trap, trap.excited_follows)     # excited levels follow one lattice
end

# REQUIRED 1: the potential seen by level m at position R (R is always a number here;
# the quantum layer builds V̂(R̂) from this scalar function for you).
SrTools.potential(trap::SpinDependentSineTrap, m::Symbol, R, t) =
    -trap.V0 * cos(k_L(trap) * R - lattice_sign(trap, m) * θ_at(trap, t) / 2)^2

# REQUIRED 2: where the well holding `site` is for level m (used for classical paths,
# for the quantum layer's reference frame, and for drawing).
SrTools.minima(trap::SpinDependentSineTrap, m::Symbol, site::Int, t) =
    site * trap.a + lattice_sign(trap, m) * θ_at(trap, t) / (2k_L(trap))

# OPTIONAL: which levels the trap distinguishes (used by drawing and the scene)
SrTools.trap_levels(trap::SpinDependentSineTrap) = [L0, L1, LE]

# OPTIONAL: small-oscillation frequency, so QuantumHarmonic can pick its Fock frame
# exactly instead of estimating the curvature numerically. ω = k_L √(2V₀/M) needs the
# mass, which the trap does not know, so we leave it to the numerical estimate.

# ─────────────────────────────────────────────────────────────────────────────
# 2. Laser coupling the ground (g) and excited (e) manifolds
# ─────────────────────────────────────────────────────────────────────────────
"""
    ManifoldLaser(; Ω, Δ = 0, φ = 0, k = 0, ground, excited, weights)

Couples every ground level g to every excited level e with Rabi frequency
w_{ge} Ω(t) e^{iφ(t)} e^{ikR}, where w_{ge} = `weights[(g, e)]` (e.g. Clebsch–Gordan
factors; a missing pair means no coupling, as for a polarisation selection rule):

Ĥ = Σ_{g,e} (w_{ge}/2)[Ω(t) e^{iφ(t)} e^{ikR̂} |e⟩⟨g| + h.c.] − Δ(t) Σ_e |e⟩⟨e|
"""
struct ManifoldLaser{O, D, P} <: AbstractLaser
    Ω::O
    Δ::D
    φ::P
    k::Float64
    ground::Vector{Symbol}
    excited::Vector{Symbol}
    weights::Dict{Tuple{Symbol,Symbol}, Float64}
end

ManifoldLaser(; Ω, Δ = 0.0, φ = 0.0, k = 0.0, ground = [L0, L1], excited = [LE],
              weights = Dict((L1, LE) => 1.0)) =
    ManifoldLaser(Ω, Δ, φ, float(k), collect(Symbol, ground), collect(Symbol, excited),
                  Dict{Tuple{Symbol,Symbol},Float64}(weights))

laser_value(x::Real, t) = float(x)
laser_value(f, t) = float(f(t))

# REQUIRED: complex Rabi frequency at the beam centre, detuning, and the transitions
SrTools.rabi(l::ManifoldLaser, t) = laser_value(l.Ω, t) * cis(laser_value(l.φ, t))
SrTools.detuning(l::ManifoldLaser, t) = laser_value(l.Δ, t)
SrTools.couplings(l::ManifoldLaser) =
    [(g, e, l.weights[(g, e)]) for g in l.ground for e in l.excited
     if get(l.weights, (g, e), 0.0) != 0]

# OPTIONAL: wavevector (recoil / position dependence). The default `rabi(laser, R, t)`
# then multiplies by e^{ikR} for you; override `beam_profile` for a finite waist.
SrTools.wavevector(l::ManifoldLaser) = l.k

# ─────────────────────────────────────────────────────────────────────────────
# 3. Dipole–dipole interaction C3 / R³
# ─────────────────────────────────────────────────────────────────────────────
"""
    C3Interaction(C3)

V̂_dd = Σ_{(a,b)} C3_{ab} / |R̂₁ − R̂₂|³ |ab⟩⟨ab|, one coefficient per two-atom
configuration. Positive C3 is repulsive.

`magnetic_C3(C; m = Dict(:0 => -2, :1 => +2))` builds C3_{ab} = C m_a m_b / 4, the sign
structure of two magnetic dipoles μ ∝ m along a common quantisation axis
(the geometric factor 1 − 3cos²ϑ is absorbed into C).
"""
struct C3Interaction <: AbstractInteraction
    C3::Dict{Tuple{Symbol,Symbol}, Float64}
end

function magnetic_C3(C; m = Dict(L0 => -2, L1 => +2))
    return C3Interaction(Dict((a, b) => C * m[a] * m[b] / 4 for a in keys(m) for b in keys(m)))
end

# REQUIRED: energy for configuration (a, b) at positions R1, R2 (numbers; the quantum
# layer evaluates this on its position grid and builds V̂(R̂₁, R̂₂) for you)
SrTools.interaction_energy(int::C3Interaction, ab::Tuple{Symbol,Symbol}, R1, R2) =
    get(int.C3, ab, 0.0) / abs(R2 - R1)^3

# REQUIRED: which configurations the interaction acts on
SrTools.interacting_levels(int::C3Interaction) = collect(keys(int.C3))

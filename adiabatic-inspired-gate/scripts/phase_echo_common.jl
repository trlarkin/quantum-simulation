# Shared tools for the phase-accumulation and spin-echo analysis.
#
# Model: perfect blockade (|rr⟩ removed), two atoms, states |00⟩ |01⟩ |10⟩ |11⟩ |0r⟩ |r0⟩ |1r⟩ |r1⟩.
# Same convention as RydbergUtils: Ĥ = Ω/2 (|r⟩⟨1| + h.c.) - Δ |r⟩⟨r| per atom, in rad/μs.
# This is much faster than the 9-level model, which phase_echo_ninelevel.jl uses as the check.
using RydbergUtils
using LinearAlgebra
using DelimitedFiles

# [Ω_max, C_Ω, F_Ω, Δ₀, Δ_min, C_Δ, F_Δ], frequencies in 2π MHz, T = 1 μs
const CURRENT_PULSE = [3.806927933381587, 0.07587876895380835, 0.8708899216559495,
                       3.783943333991161, 0.9496338783098235, 0.1946027878901747, 0.3099871050545291] # τ = 50 μs row of 1us-pulses-decreasing-lifetime.csv
const ROBUST_PULSE  = [3.8069999904537832, 0.667788576387839, 0.467398430537091,
                       10.632723338978591, 0.41452034514112485, -0.21872502420057321, 0.7604733857779995] # from robust_echo_pulse.jl (restarts land on nearly equal pulses; this is one of them)

wrap(x) = mod(x + π, 2π) - π

"""Returns (Ω(t), Δ(t)) in rad/μs."""
function controls(p, T)
    Ω = pulse_generator(0.0, p[1], p[2], p[3], T)
    Δ = pulse_generator(p[4], p[5], p[6], p[7], T)
    return (t -> 2π*Ω(t)), (t -> 2π*Δ(t))
end

"""
One blockaded sector: |g⟩ ↔ |e⟩ with coupling s*Ω (s = 1 for |01⟩, s = √2 for |11⟩).
Piecewise-constant propagation with n midpoint steps. Returns
  a   final amplitude of |g⟩
  Tr  ∫ P_e dt, the Rydberg time
  A   -∫⟨Ĥ_Ω⟩dt, which equals ∂φ/∂lnΩ when the population returns
  D   ∫ Δ P_e dt, which equals ∂φ/∂lnΔ when the population returns
A + D = -∫⟨Ĥ⟩dt is the dynamic phase in the detuning frame, and A alone in the atomic frame.
"""
function sector(Ω, Δ, s, T; n=4000)
    ψg, ψe = 1.0 + 0im, 0.0im
    dt = T/n
    Tr = A = D = 0.0
    φs = zeros(n)
    for k in 1:n
        t = (k - 0.5)*dt
        o, d = s*Ω(t), Δ(t)
        w = sqrt(o^2 + d^2) + 1e-300
        half(g, e, h) = (c = cos(w*h/2); q = sin(w*h/2)/w; cis(d*h/2) .* ((c - im*d*q)*g - im*o*q*e, -im*o*q*g + (c + im*d*q)*e))
        mg, me = half(ψg, ψe, dt/2)
        Tr += dt*abs2(me); D += dt*d*abs2(me); A -= dt*o*real(conj(mg)*me)
        ψg, ψe = half(ψg, ψe, dt)
        φs[k] = angle(ψg)
    end
    return (; a=ψg, leak=abs2(ψe), Tr, A, D, φs)
end

"""Entangling-phase budget of one pulse. Phases in rad."""
function phase_budget(Ω, Δ, T; n=4000)
    r, q = sector(Ω, Δ, 1, T; n), sector(Ω, Δ, √2, T; n)
    A, D = q.A - 2r.A, q.D - 2r.D
    φ = wrap(angle(q.a) - 2angle(r.a))
    return (; φ, dynamic=A + D, geometric=wrap(φ - A - D), dynamic_atomic=A,
            dT=q.Tr - 2r.Tr, T01=r.Tr, T11=q.Tr, leak01=r.leak, leak11=q.leak)
end

# ---- two-atom unitaries -----------------------------------------------------------------
const KETS = [(0,0), (0,1), (1,0), (1,1), (0,2), (2,0), (1,2), (2,1)]
const IDX = Dict(k => i for (i, k) in enumerate(KETS))
const HX = let H = zeros(8, 8)
    for (a, b) in KETS
        for k in ((a, b == 1 ? 2 : -1), (a == 1 ? 2 : -1, b))
            haskey(IDX, k) && (H[IDX[k], IDX[(a, b)]] = H[IDX[(a, b)], IDX[k]] = 0.5)
        end
    end
    H
end
const NR = [count(==(2), k) for k in KETS]
flip(k) = k == 2 ? 2 : 1 - k
const XPI = let X = zeros(8, 8)
    for k in KETS; X[IDX[flip.(k)], IDX[k]] = 1; end
    X
end

"""Smooth pulse, with a relative amplitude error ε and a detuning error δ (rad/μs)."""
function pulse_unitary(Ω, Δ, T, ε, δ; n=600)
    U = Matrix{ComplexF64}(I, 8, 8); dt = T/n
    for k in 1:n
        t = (k - 0.5)*dt
        U = cis(-dt*Symmetric((1 + ε)*Ω(t)*HX - (Δ(t) + δ)*Diagonal(NR)))*U
    end
    return U
end

"""Constant-amplitude, phase-modulated pulse ξ (used for the time-optimal gates). Units of Ω."""
function phase_unitary(ξ, T, ε, δ)
    U = Matrix{ComplexF64}(I, 8, 8)
    u = cis(-T/length(ξ)*Symmetric((1 + ε)*HX - δ*Diagonal(NR)))
    for x in ξ
        p = Diagonal(cis.(-x*NR)); U = p*u*p'*U
    end
    return U
end

echo(U) = XPI*U*XPI*U

"""
Average gate infidelity of U against its own error-free version U0, split into the part from the
single-atom phase, the part from the entangling phase, and the rest (population that does not return).
"""
function error_budget(U0, U)
    M = (U0'*U)[1:4, 1:4]
    total = 1 - (abs2(tr(M)) + real(tr(M*M')))/20
    e = angle.(diag(U)[1:4]./diag(U0)[1:4])
    phase = 0.8*(1 - abs2(sum(cis.(e))/4))
    ent = 0.8*sin((e[1] + e[4] - e[2] - e[3])/4)^2
    return (; total, single=phase - ent, ent, rest=total - phase)
end

# Check of the two-level (perfect blockade) results in the full 9-level RydbergUtils model.
include("phase_echo_common.jl")
using QuantumOptics
const VRR = 1000   # 2π MHz

function ninelevel(p; ε=0.0, δ=0.0, T=1.0)
    Ω, Δ = controls(p, T)
    return nineLevelBlockade(t -> Δ(t) + δ, t -> (1 + ε)*Ω(t), t -> 0.0, T; Vrr=VRR)
end

function report(name, p)
    H = ninelevel(p); ts = range(0, 1, 401); Ht = getH_t(H)
    n_r = sr*sr'; I3 = identityoperator(n_r); N = n_r ⊗ I3 + I3 ⊗ n_r
    trap(y) = step(ts)*(sum(y) - (y[1] + y[end])/2)
    out = map((s01, s11)) do s
        _, ψ = timeevolution.schroedinger_dynamic(ts, s, (t, _) -> Ht(t); reltol=1e-8, abstol=1e-10)
        (a=s'*ψ[end], dyn=-trap([real(expect(Ht(t), x)) for (t, x) in zip(ts, ψ)]), Tr=trap([real(expect(N, x)) for x in ψ]))
    end
    r, q = out
    φ = wrap(angle(q.a) - 2angle(r.a)); dyn = q.dyn - 2r.dyn
    println(name, ": φ_ent/π = ", φ/π, "  dynamic ", dyn/π, "  geometric ", wrap(φ - dyn)/π,
            "\n   returns ", abs2(r.a), " ", abs2(q.a), "  T01 ", r.Tr, "  T11 ", q.Tr, "  T11-2T01 ", q.Tr - 2r.Tr)
end

"""4×4 qubit block of the gate UV-(π)-UV, with instantaneous Raman π pulses."""
function gate(p; ε, δ, echo)
    H = getH_t(ninelevel(p; ε, δ)); basis = (s00, s01, s10, s11)
    x = s0*s1' + s1*s0' + sr*sr'; X = x ⊗ x
    uv(ψ) = timeevolution.schroedinger_dynamic([0.0, 1.0], ψ, (t, _) -> H(t); reltol=1e-8, abstol=1e-10)[2][end]
    outs = [echo ? X*uv(X*uv(s)) : uv(uv(s)) for s in basis]
    return [b'*o for b in basis, o in outs]
end

report("current", CURRENT_PULSE); report("robust", ROBUST_PULSE)
Ωpk = 2π*CURRENT_PULSE[1]
for (name, p, e) in (("current, no echo", CURRENT_PULSE, false), ("current, echo", CURRENT_PULSE, true), ("robust, echo", ROBUST_PULSE, true))
    M0 = gate(p; ε=0, δ=0, echo=e)
    # nominal infidelity to CZ, up to symmetric local Z
    φ = angle.([M0[i, i] for i in 1:4]); z = sum(abs(M0[i, i]) for i in 1:4)
    ϕe = φ[1] + φ[4] - φ[2] - φ[3]
    nominal = 1 - (16*cos(wrap(ϕe - π)/4)^2 + 4)/20
    print(name, ": |φ_ent error| infidelity ", round(nominal, sigdigits=3), ", return ", round(sum(abs2, M0)/4, digits=6), "; ")
    for (l, ε, δ) in (("Ω+1%", 0.01, 0.0), ("Ω+3%", 0.03, 0.0), ("δ=0.01Ω", 0.0, 0.01Ωpk), ("δ=0.03Ω", 0.0, 0.03Ωpk))
        M = M0'*gate(p; ε, δ, echo=e)
        print(l, " ", round(1 - (abs2(tr(M)) + real(tr(M*M')))/20, sigdigits=3), "  ")
    end
    println()
end

# The double-STIRAP pulses of arXiv:2404.11860 (Eqs. 1-4, Table I): how a two-photon detuning error δ
# moves the entangling phase φ₁₁ - 2φ₀₁, compared with the Rydberg-time rule δ(T₁₁ - 2T₀₁).
using LinearAlgebra
wrap(x) = mod(x + π, 2π) - π
const ΩMAX, Δ0, B = 2π*150, 2π*2000, 2π*2000   # rad/μs

function run_gate(t1, t2, w1, w2, Tg, δ; n=40000)
    Ωp(t) = ΩMAX*(exp(-(t + t1)^2/2w1^2) - exp(-(t - t1)^2/2w1^2))
    Ωc(t) = ΩMAX*(exp(-(t + t2)^2/2w2^2) + exp(-(t - t2)^2/2w2^2))
    a = ComplexF64[1, 0, 0]            # |01⟩ sector: 1, p, r
    b = ComplexF64[1, 0, 0, 0, 0, 0]   # |11⟩ sector: 11, (1p+p1)/√2, pp, (1r+r1)/√2, (pr+rp)/√2, rr
    dt = Tg/n; T01 = T11 = 0.0; s = √2
    for k in 1:n
        t = -Tg/2 + (k - 0.5)*dt
        D = t < 0 ? Δ0 : -Δ0; p, c = Ωp(t)/2, Ωc(t)/2
        a = cis(-dt*Symmetric([0 p 0; p -D c; 0 c -δ]))*a
        b = cis(-dt*Symmetric([0 s*p 0 0 0 0; s*p -D s*p c 0 0; 0 s*p -2D 0 s*c 0;
                               0 c 0 -δ p 0; 0 0 s*c p -D-δ s*c; 0 0 0 0 s*c -2δ+B]))*b
        T01 += dt*abs2(a[3]); T11 += dt*(abs2(b[4]) + abs2(b[5]) + 2abs2(b[6]))
    end
    return (; φ=wrap(angle(b[1]) - 2angle(a[1])), P01=abs2(a[1]), P11=abs2(b[1]), T01, T11)
end

for (name, p) in (("TO", (0.4277, 0.6697, 0.1584, 0.1584, 2.2898)), ("DER 0.8 MHz", (0.6664, 0.9259, 0.1666, 0.1665, 2.8509)),
                  ("DER 0.3 MHz", (0.2863, 0.5332, 0.1604, 0.1586, 2.0180)))
    h = 2π*0.02
    r, up, dn = run_gate(p..., 0.0), run_gate(p..., h), run_gate(p..., -h)
    println(name, ": returns ", round.((r.P01, r.P11), digits=5), "  T01 ", round(r.T01, digits=4), "  T11 ", round(r.T11, digits=4),
            "  T11-2T01 ", round(r.T11 - 2r.T01, digits=4), "  dφ/dδ ", round(wrap(up.φ - dn.φ)/2h, digits=4), " μs")
end

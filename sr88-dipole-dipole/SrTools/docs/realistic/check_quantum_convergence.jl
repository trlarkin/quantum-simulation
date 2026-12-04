# Convergence of the QuantumGrid gate: pulse only, at the hold (θ fixed at θ_max), so the
# initial states are the ground states of the displaced wells. Tables in realistic_sr88.md §8.
#   julia --project=<env> docs/realistic/check_quantum_convergence.jl      (≈ 20 min)
using SrTools, QuantumOptics, LinearAlgebra, Printf
include(joinpath(@__DIR__, "..", "extending", "custom_pieces.jl"))
include(joinpath(@__DIR__, "sr88_physics.jl"))
const RED = [:g0, :g1, :e0, :e1]
function hold_protocol(; dmin = 0.05, Ω0 = 2π * 2.0, B = 0.0, V0 = 2π * 10, λ = 0.708)
    τ = π * sqrt(3) / Ω0                      # box pulse, Δ = Ω₀/√3 (as sr88_gate)
    a = λ / 2; θmax = π * (1 - dmin / a); t0 = 0.05; T = τ + 0.1
    Ω(t) = t0 <= t <= t0 + τ ? Ω0 : 0.0
    ps = AbstractPiece[Sr3S1Lattice(; V0, θ = θmax, λ, D3_parent = m -> clamp(m, -2, 2)), KineticEnergy(M_Sr), zeeman_frame(B; q = 0),
                       sr_3D3_laser(; Ω, Δ = Ω0 / sqrt(3), levels = RED), SrDipoleExchange(; levels = RED), SrMagneticDipole(; levels = RED)]
    GateProtocol(ps; T, tsave = range(0, T, length = 7))
end
p = hold_protocol()
rc, _ = simulate(Layer(InternalLevels(RED), ClassicalBO()), p; method = :expm, dt = 0.0005)
@printf("classical hold-only: F = %.5f φc = %.4f kept(10) = %.4f\n", fidelity(rc), conditional_phase(rc), sum(abs2, rc.M[:, 3]))
for (dt, rmin) in ((0.002, 0.010), (0.001, 0.010), (0.0005, 0.010), (0.0005, 0.020))
    q = Layer(InternalLevels(RED), QuantumGrid(; rmin); name = :q)
    t = @elapsed (global r, trj; (r, trj) = simulate(q, p; dt))
    pops = internal_populations(q.motion, q, p, trj.states[3][end], p.T)
    @printf("dt = %.4f rmin = %.0f nm: F = %.5f φc = %.4f  |10⟩ kept %.4f, internal g1g0 = %.4f e1g0 = %.4f g1e0 = %.4f (%.0f s)\n",
            dt, 1e3rmin, fidelity(r), conditional_phase(r), sum(abs2, r.M[:, 3]), pops["g1g0"], pops["e1g0"], pops["g1e0"], t)
end

q5 = Layer(InternalLevels(RED), QuantumGrid(; rmin = 0.010, points_per_x0 = 5); name = :q)
t = @elapsed (global r, trj; (r, trj) = simulate(q5, p; dt = 0.001))
@printf("points_per_x0 = 5: F = %.5f φc = %.4f |10⟩ kept %.4f (%.0f s)\n", fidelity(r), conditional_phase(r), sum(abs2, r.M[:, 3]), t)
# R-resolved: excited fraction vs R = x2 - x1 in the final state of input |10⟩, and the initial P(R)
g1, g2 = SrTools._grid(q5, p, 1), SrTools._grid(q5, p, 2)
A = reshape(trj.states[3][end].data, 4, 4, g1.N, g2.N)
A0 = reshape(trj.states[3][1].data, 4, 4, g1.N, g2.N)
edges = 0.0:0.010:0.110
println("| R (nm) | P(R) initial | fraction left in e1g0+g1e0 |")
for i in 1:length(edges)-1
    num = 0.0; den = 0.0; p0 = 0.0
    for j1 in 1:g1.N, j2 in 1:g2.N
        R = g2.xs[j2] - g1.xs[j1]
        edges[i] <= R < edges[i+1] || continue
        p0 += abs2(A0[2, 1, j1, j2])
        den += sum(abs2, A[:, :, j1, j2]); num += abs2(A[4, 1, j1, j2]) + abs2(A[2, 3, j1, j2])   # e1g0, g1e0
    end
    @printf("| %3.0f–%3.0f | %.3f | %.3f |\n", 1e3edges[i], 1e3edges[i+1], p0, den > 1e-12 ? num / den : 0.0)
end

# The three lossless example pieces, run through classical and quantum layers, with every plot.
# Usage, from the SrTools folder (CairoMakie must be available in the active environment):
#   julia --project=. examples/lossless_pieces.jl
using SrTools, CairoMakie
include(joinpath(@__DIR__, "..", "test", "toy_model.jl"))   # ToyDD: a 1/r³ stand-in interaction

lv = [L0, L1, :e]
T = 2π
# |1⟩ of atom 1 and |0⟩ of atom 2 (and their excited states) move towards each other and back
d(t) = 0.02 * sin(π * t / T)
pins = Dict((1, L0) => 1.0, (1, L1) => t -> 1.0 + d(t), (1, :e) => t -> 1.0 + d(t),
            (2, L0) => t -> 2.0 - d(t), (2, L1) => 2.0, (2, :e) => t -> 2.0 - d(t))
laser = EntanglingLaserLossless(Ω = t -> sin(π * t / T)^2, Δ = 0.2, k = 2.0)
dd = ToyDD(0.05)

classical = GateProtocol([PinnedTrapLossless(pins), laser, dd]; T, tsave = range(0, T, length = 121))
M = 400.0
quantum = GateProtocol([HarmonicLatticeTrapLossless(mass = M, ω = t -> 5.0 * (1 + 0.3sin(π * t / T)^2),
                                                     centers = pins, levels = lv),
                        KineticEnergy(M), laser, dd]; T, tsave = range(0, T, length = 121))

lc = Layer(InternalLevels(lv), ClassicalBO(); name = :classical)
lq = Layer(InternalLevels(lv), QuantumHarmonic(5); name = :quantum)
rc, tc = simulate(lc, classical)
rq, tq = simulate(lq, quantum)
for r in (rc, rq)
    println(r.layer, ": F = ", fidelity(r), "  φ_c = ", conditional_phase(r), "  L = ", leakage(r))
end

out = mkpath(joinpath(@__DIR__, "out"))
save(joinpath(out, "scene_classical.png"), draw_scene(tc, T / 2))
save(joinpath(out, "scene_quantum.png"), draw_scene(tq, T / 2))
save(joinpath(out, "populations.png"), plot_populations([tc, tq]))
save(joinpath(out, "phases.png"), plot_phases([tc, tq]))
save(joinpath(out, "motion_quantum.png"), plot_motion(tq; input = 3))
save(joinpath(out, "map_quantum.png"), plot_map(rq))
println("plots written to ", out)

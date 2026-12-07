# The realistic ⁸⁸Sr gate with quantum motion (QuantumGrid) next to classical positions.
#   julia --project=<env with SrTools, QuantumOptics, CairoMakie> docs/realistic/run_quantum.jl
# 4 internal levels {g0, g1, e0, e1} (π light, box pulse); the 12-level model does not fit on a two-atom grid
# (144 internal states × 126² grid points). Takes ≈ 15–30 min.
using SrTools, QuantumOptics, CairoMakie, Printf, LinearAlgebra
include(joinpath(@__DIR__, "..", "extending", "custom_pieces.jl"))   # ManifoldLaser
include(joinpath(@__DIR__, "sr88_physics.jl"))
img(name) = joinpath(@__DIR__, "img", name)

const RED = [:g0, :g1, :e0, :e1]
p, info = sr88_gate(; levels = RED, nsave = 121)
classical = Layer(InternalLevels(RED), ClassicalBO(); name = :classical)
# rmin = 10 nm: the 1/R³ exchange is capped where the two packets touch (contact region,
# not modelled); the probability there is ≈ 10⁻³ at the default depth.
quantum = Layer(InternalLevels(RED), QuantumGrid(; rmin = 0.010); name = :quantum_grid)

dtc = parse(Float64, get(ENV, "DT_COARSE", "0.025"))
dt = gate_dt(info; fine = 0.002, coarse = dtc)
rc, tc = simulate(classical, p; method = :expm, dt)
tq = @elapsed (global rq, trq; (rq, trq) = simulate(quantum, p; dt))
g1 = SrTools._grid(quantum, p, 1)
@printf("grid: %d × %d points, dx = %.2f nm, x₀ = %.1f nm; quantum run %.0f s (coarse dt = %.3f µs)\n",
        g1.N, SrTools._grid(quantum, p, 2).N, 1e3g1.dx, 1e3g1.x0, tq, dtc)

println("\n| layer | F (lossless) | φ_c (rad) | leakage | populations kept per input |")
println("|---|---|---|---|---|")
for r in (rc, rq)
    @printf("| %s | %.5f | %.4f | %.2e | %s |\n", r.layer, fidelity(r), conditional_phase(r), leakage(r),
            join((@sprintf("%.4f", sum(abs2, r.M[:, k])) for k in 1:4), ", "))
end
println("\nM (quantum), |M_jk|:"); display(round.(abs.(rq.M), digits = 4))
println("\ndiagonal phases classical: ", round.(angle.(diag(rc.M)), digits = 4))
println("diagonal phases quantum:   ", round.(angle.(diag(rq.M)), digits = 4))

# where the quantum infidelity goes: final internal populations and motional excitation
for k in 1:4
    ψ = trq.states[k][end]
    pops = internal_populations(quantum.motion, quantum, p, ψ, p.T)
    top = sort(collect(pops), by = x -> -x[2])[1:3]
    lab = computational_labels()[k]
    @printf("input |%s⟩: internal %s;  |⟨%s, χ₀χ₀|ψ⟩|² = %.5f\n", lab,
            join(("$(a)=$(@sprintf("%.5f", b))" for (a, b) in top), " "), lab, abs2(rq.M[k, k]))
end

# figures
idx = findall(t -> info.t0 - 0.1 <= t <= info.t0 + info.τ + 0.1, tc.t)
zoom(tr) = Trajectory(tr.layer, tr.protocol, tr.t[idx], ntuple(k -> tr.states[k][idx], 4))
save(img("populations_pulse_cq.png"), plot_populations([zoom(tc), zoom(trq)]))
save(img("phases_cq.png"), plot_phases([tc, trq]))
save(img("map_quantum.png"), plot_map(rq))
tmid = info.t0 + info.τ / 2
xs = range(0.10, 0.98, length = 700)
save(img("scene_hold_quantum.png"), draw_scene(trq, tmid; xs))
save(img("motion_10_quantum.png"), plot_motion(trq; input = 3, xs = range(0.10, 0.70, length = 400)))
# slowed 3× on request (was fps 30 / gif fps 10)
animate_scene(trq, img("gate_realistic_quantum.mp4"); fps = 10, xs = range(-0.05, 1.10, length = 600))
animate_scene(trq, img("gate_realistic_quantum.gif"); fps = 3, every = 4, xs = range(-0.05, 1.10, length = 600))
println("figures written")

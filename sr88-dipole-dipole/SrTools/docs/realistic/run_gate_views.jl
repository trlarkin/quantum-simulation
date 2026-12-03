# Gate companion views for the realistic ⁸⁸Sr gate: per input a Bloch sphere of the driven
# two-level system, a level diagram with Ω and detunings, and the phase build-up / φ_c(t),
# next to the scene. Classical and quantum (QuantumGrid) positions.
#   julia --project=<env> docs/realistic/run_gate_views.jl            (≈ 30 min; QUANTUM=false: ≈ 3 min)
using SrTools, QuantumOptics, CairoMakie, Printf, LinearAlgebra
include(joinpath(@__DIR__, "..", "extending", "custom_pieces.jl"))
include(joinpath(@__DIR__, "sr88_physics.jl"))
img(name) = joinpath(@__DIR__, "img", name)
QUANTUM = get(ENV, "QUANTUM", "true") == "true"
CLASSICAL = get(ENV, "CLASSICAL", "true") == "true"

const RED = [Symbol("0"), Symbol("1"), :e, :f]
p, info = sr88_gate(; levels = RED, nsave = 81)
dt = gate_dt(info; fine = 0.002, coarse = 0.025)
view_kw = (energy_scale = 1 / 2π, energy_unit = "MHz", xs = range(0.10, 0.98, length = 500))
tmid = info.t0 + info.τ / 2

layers = Any[]
CLASSICAL && push!(layers, Layer(InternalLevels(RED), ClassicalBO(); name = :classical))
QUANTUM && push!(layers, Layer(InternalLevels(RED), QuantumGrid(; rmin = 0.010); name = :quantum_grid))
for L in layers
    kw = L.motion isa ClassicalBO ? (method = :expm, dt) : (dt = dt,)
    r, traj = simulate(L, p; kw...)
    ref = reference_trajectory(L, p; kw...)
    gp = gate_phases(traj, ref)
    ref = nothing; GC.gc()                     # keep only the phases: quantum states are large
    @printf("%s: final gate phases (rad) %s, φ_c = %.4f, |amp| = %s\n", L.name,
            string(round.(mod.(gp.φ[:, end] .+ π, 2π) .- π, digits = 3)), gp.φc[end],
            string(round.(abs.(gp.amp[:, end]), digits = 4)))
    for k in 1:4
        v = two_level_view(L, p, k, tmid)
        @printf("  |%s⟩ at the pulse peak: Ω/2π = %.3f MHz; dressed levels (Δ/2π MHz, weight): %s\n",
                computational_labels()[k], v.Ω / 2π,
                join(("$(l.main): $(round(l.Δ / 2π, sigdigits = 3)), $(round(l.w, digits = 3))" for l in v.levels if l.w > 0.01), ";  "))
    end
    save(img("gate_view_$(L.name).png"), draw_gate(traj, gp, tmid; view_kw...))
    animate_gate(traj, gp, img("gate_view_$(L.name).mp4"); fps = 15, view_kw...)
    animate_gate(traj, gp, img("gate_view_$(L.name).gif"); fps = 8, every = 3, view_kw...)
    traj = nothing; GC.gc()
end
println("done")

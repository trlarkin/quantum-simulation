# Builds every figure and number used in `extending_srtools.md`.
# Run from the SrTools folder in an environment that has SrTools, QuantumOptics and
# CairoMakie (see the tutorial, "Setup"):
#   julia --project=<env> docs/extending/make_figures.jl
using SrTools, QuantumOptics, CairoMakie, Printf
include(joinpath(@__DIR__, "custom_pieces.jl"))
include(joinpath(@__DIR__, "custom_drawing.jl"))
img(name) = joinpath(@__DIR__, "img", name)
mkpath(joinpath(@__DIR__, "img"))

# ── parameters (ħ = 1, lengths in units of the lattice spacing a) ──
M   = 20.0                     # atom mass
V0  = 101.3                    # lattice depth → ω_trap = k_L √(2V0/M) ≈ 10, x₀ ≈ 0.05 a
T   = 20.0                     # gate time (2 trap periods ≈ 1.3, so transport is slow)
θmax = 0.2π                    # each lattice moves by θ/(2k_L) = 0.1 a
θ(t) = θmax * sin(π * t / T)^2
trap = SpinDependentSineTrap(; V0, θ)
tsave = range(0, T, length = 201)
opts = (method = :expm, dt = 0.02)

# ── Scenario A: transport + dipole–dipole. Tune C so that φ_c = π (classically) ──
protoA(C) = GateProtocol([trap, KineticEnergy(M), magnetic_C3(C)]; T, tsave)
classical = Layer(QubitOnly(), ClassicalBO(); name = :classical)
quantum   = Layer(QubitOnly(), QuantumHarmonic(6); name = :quantum)

r_small, _ = simulate(classical, protoA(1e-3); opts...)
κ = (mod(conditional_phase(r_small) + π, 2π) - π) / 1e-3      # φ_c = κ C (linear, classical)
Cstar = π / κ
@printf("κ = %.4f, C* = π/κ = %.6f\n", κ, Cstar)
pA = protoA(Cstar)

tabA, resA, trajA = compare([classical, quantum], pA; opts...)

# ── Scenario B: add a 2π pulse |1⟩ → |e⟩ with recoil (k ≠ 0) at the start ──
τ = 2.0
Ωpulse(t) = t < τ ? (4π / τ) * sin(π * t / τ)^2 : 0.0         # area 2π
laser = ManifoldLaser(Ω = Ωpulse, k = 4.0)                    # η = k x₀ ≈ 0.2
pB = GateProtocol([trap, KineticEnergy(M), magnetic_C3(Cstar), laser]; T, tsave)
withe = InternalLevels([L0, L1, LE])
classicalB = Layer(withe, ClassicalBO(); name = :classical_e)
quantumB   = Layer(withe, QuantumHarmonic(6); name = :quantum_e)
tabB, resB, trajB = compare([classicalB, quantumB], pB; opts...)

println("\n| scenario | layer | fidelity F | 1 − F | φ_c (rad) | leakage |")
println("|---|---|---|---|---|---|")
for (sc, tab) in (("A: transport + C3/R³", tabA), ("B: A + 2π pulse, k = 4", tabB)), row in tab
    @printf("| %s | %s | %.6f | %.2e | %.4f | %.2e |\n", sc, row.layer, row.fidelity,
            1 - row.fidelity, row.conditional_phase, row.leakage)
end

# ── Figures ──
save(img("scene_classical.png"), draw_scene(trajA[1], T / 2))
save(img("scene_quantum.png"), draw_scene(trajA[2], T / 2))
save(img("scene_laser_classical.png"), draw_scene(trajB[1], τ / 2; input = 4))
save(img("populations_B.png"), plot_populations(trajB))
save(img("phases_A.png"), plot_phases(trajA))
save(img("motion_classical.png"), plot_motion(trajA[1]; input = 3))
save(img("motion_quantum.png"), plot_motion(trajA[2]; input = 3, xs = range(0.5, 2.5, length = 400)))
save(img("map_classical.png"), plot_map(resA[1]))
save(img("map_quantum.png"), plot_map(resA[2]))
save(img("map_quantum_laser.png"), plot_map(resB[2]))

# A sweep: conditional phase vs interaction strength, both layers
Cs = Cstar .* range(0.5, 1.5, length = 5)
sw = sweep([classical, quantum], protoA, Cs; opts...)
fig = Figure(size = (900, 380))
ax1 = Axis(fig[1, 1]; xlabel = "C / C*", ylabel = "φ_c (rad)")
ax2 = Axis(fig[1, 2]; xlabel = "C / C*", ylabel = "1 − F", yscale = log10)
for (i, name) in enumerate((:classical, :quantum))
    rows = sw[name]
    x = [r.value / Cstar for r in rows]
    scatterlines!(ax1, x, [r.conditional_phase for r in rows]; label = string(name))
    scatterlines!(ax2, x, [max(1 - r.fidelity, 1e-12) for r in rows]; label = string(name))
end
hlines!(ax1, [π]; color = :gray, linestyle = :dash)
axislegend(ax1; position = :lt)
save(img("sweep_C3.png"), fig)
println("\nfigures written to ", joinpath(@__DIR__, "img"))

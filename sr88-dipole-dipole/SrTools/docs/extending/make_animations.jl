# Animate the scene (all four inputs) over the whole gate, for the classical and the
# quantum layer of scenario A in the tutorial (transport + C3/R³).
#   julia --project=<env> docs/extending/make_animations.jl
using SrTools, QuantumOptics, CairoMakie
include(joinpath(@__DIR__, "custom_pieces.jl"))
out(name) = joinpath(@__DIR__, "img", name)

M, V0, T = 20.0, 101.3, 20.0
θ(t) = 0.2π * sin(π * t / T)^2
trap = SpinDependentSineTrap(; V0, θ)
protoA(C) = GateProtocol([trap, KineticEnergy(M), magnetic_C3(C)]; T, tsave = range(0, T, length = 161))
opts = (method = :expm, dt = 0.02)
classical = Layer(QubitOnly(), ClassicalBO(); name = :classical)
quantum   = Layer(QubitOnly(), QuantumHarmonic(6); name = :quantum)

r_small, _ = simulate(classical, protoA(1e-3); opts...)
Cstar = π / ((mod(conditional_phase(r_small) + π, 2π) - π) / 1e-3)
p = protoA(Cstar)

for layer in (classical, quantum)
    r, traj = simulate(layer, p; opts...)
    println(layer.name, ": F = ", fidelity(r))
    animate_scene(traj, out("gate_$(layer.name).mp4"); fps = 20)             # all 161 frames
    animate_scene(traj, out("gate_$(layer.name).gif"); fps = 10, every = 2)  # lighter, for the markdown
end

# SrTools

Layered simulation framework for the ⁸⁸Sr dipole–dipole CZ gate. The design is in
[`../DESIGN.md`](../DESIGN.md).

Hilbert spaces, states and operators are QuantumOptics.jl objects, and propagation
uses `QuantumOptics.timeevolution` (Schrödinger for `Closed()`, master equation for
`Lindblad`).

Status: interfaces, metrics, comparison, plotting, three motional layers (`ClassicalBO`,
`QuantumHarmonic`, `QuantumGrid`) and the gate companion views are in place. The realistic
⁸⁸Sr physics (³S₁ lattice, π-light ³P₂ → ³D₃ drive, ³D₃ exchange, Zeeman frame) lives in
`docs/realistic/sr88_physics.jl`. A toy model in `test/toy_model.jl` shows how pieces plug in.
The index of every file is in [`../README.md`](../README.md).

```julia
using SrTools
p     = GateProtocol([trap, laser, dd, KineticEnergy(m)]; T = 1.0)
layer = Layer(QubitOnly(), ClassicalBO(); name = :classical)
r, traj = simulate(layer, p)            # GateResult + Trajectory
fidelity(r), conditional_phase(r), leakage(r)
compare([layerA, layerB], p)            # one row per layer
without(p, AbstractLaser)               # isolate a piece

using CairoMakie                        # loads the plotting extension
draw_scene(traj, 0.5)                   # every piece draws itself
plot_populations(traj); plot_phases(traj); plot_motion(traj); plot_map(r)
```

## Example pieces (`src/pieces/examples/`, no loss)

| piece | what it is | layers |
|---|---|---|
| `PinnedTrapLossless` | atoms held classically at chosen points (static or `t -> x`), per site and level, V = 0 | `ClassicalBO` |
| `HarmonicLatticeTrapLossless` | repeated harmonic wells ½Mω(t)²(R − c_{s,m}(t))², tightenable through ω(t) | `QuantumHarmonic` (or `ClassicalBO`) |
| `EntanglingLaserLossless` | couples ground → excited manifold, `(lower, upper, weight)` list, Ω(t), Δ(t), φ(t), k, waist | both |

`QuantumHarmonic(nmax)` treats R̂ and P̂ as operators in a Fock basis per atom; any
function of position is built in the discrete-variable representation of R̂.
`examples/lossless_pieces.jl` runs all three through classical and quantum layers and
writes every plot.

## Tutorial

[`docs/extending/extending_srtools.md`](docs/extending/extending_srtools.md) walks through
writing your own trap, laser and interaction types and running them in classical and
quantum layers, with plots and fidelities. The same material is a Pluto notebook,
[`docs/extending/extending_srtools_pluto.jl`](docs/extending/extending_srtools_pluto.jl).

[`docs/realistic/realistic_sr88.md`](docs/realistic/realistic_sr88.md) runs the same kind of
gate with physical ⁸⁸Sr values (³P₂ qubit, ³S₁ lattice, ³D₃ dipole–dipole exchange, µm/µs
units), including a full 12-level ³P₂ + ³D₃ model and a quantum check of the transport.

## What to implement for a new piece

| abstract type | required | optional |
|---|---|---|
| `AbstractTrap` | `potential(trap, m, R, t)`, `minima(trap, m, site, t)` | `trap_levels` |
| `AbstractLaser` | `rabi(laser, t)`, `detuning(laser, t)`, `couplings(laser)` | `wavevector`, `beam_profile` |
| `AbstractInteraction` | `interaction_energy(int, (m₁, m₂), R₁, R₂)`, `interacting_levels(int)` | |
| any piece | `represent(layer, protocol, piece, t)` for each motional rep | `draw!(ax, piece, ctx)`, `zorder` |

## What to implement for a new motional representation

`hilbert_space`, `computational_embedding`, `position`, `represent` (per piece),
`propagate`, and the observers `internal_populations`, `amplitude`, `mean_position`,
`motional_density`. `ClassicalBO` (`src/motion/classical_bo.jl`) is the reference.

## Tests

```
julia --project=. -e 'using Pkg; Pkg.test()'
```

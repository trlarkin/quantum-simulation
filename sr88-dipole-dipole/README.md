# Simulating the ⁸⁸Sr CZ gate / cluster-state generator

Everything here is Julia (QuantumOptics.jl) except the level-diagram script (Python, manim).
The main entry points are:

- **[`SrTools/docs/realistic/realistic_sr88.md`](SrTools/docs/realistic/realistic_sr88.md)**:
  the realistic ⁸⁸Sr gate (³P₂ qubit, ³S₁ lattice, π light on ³P₂ → ³D₃, box pulse
  Δ = Ω/√3, τ = π√3/Ω), with classical and quantum motion, level diagrams, animations and
  every number.
- **[`SrTools/docs/extending/extending_srtools.md`](SrTools/docs/extending/extending_srtools.md)**:
  the tutorial (how to write your own pieces), also as a Pluto notebook.
- **[`DESIGN.md`](DESIGN.md)**: the design of the framework.

## Setup

Julia ≥ 1.9. From `SrTools/`, make an environment with SrTools, QuantumOptics and CairoMakie
(CairoMakie loads the plotting extension):

```
julia -e 'using Pkg; Pkg.activate("env"); Pkg.develop(path="."); Pkg.add(["QuantumOptics", "CairoMakie"])'
julia --project=env docs/realistic/run_realistic.jl
```

Tests: `julia --project=env -e 'include("test/runtests.jl")'`.
Level diagrams: `pip install manim` (or `conda install -c conda-forge manim`), then
`cd SrTools/docs/realistic && manim -qh -s level_diagrams.py SingleAtomPi` (also
`PairBlockade`, `AllInputs`); no LaTeX needed.

Units everywhere: ħ = 1, µm, µs, energies in rad/µs (2π × 1 MHz = 2π rad/µs).
Level names: qubit `:g0`, `:g1` (³P₂ m = ∓2); ³D₃ m = −3…+3 is `:r, :e0, :f, :u, :v, :e1, :t`;
³P₂ m = −1, 0, +1 is `:a, :b, :c`. A two-atom configuration is the two names joined, atom 1
first (`"e1g0"`, `config_label`).

## File index

### `SrTools/src/`: the framework (no Sr-specific physics)

| file | what it holds |
|---|---|
| `SrTools.jl` | module, includes and exports |
| `interface.jl` | `NotImplemented` and the "what is missing" error messages |
| `internal.jl` | internal models (`QubitOnly`, `InternalLevels`), `config_label` / `config_levels` |
| `protocol.jl` | `AbstractPiece`, `GateProtocol`, `without` / `only_pieces` to drop or keep pieces |
| `pieces/trap.jl`, `laser.jl`, `interaction.jl`, `kinetic.jl`, `level_shifts.jl`, `loss.jl` | the piece interfaces: potentials and minima, couplings Ω(t)/Δ(t)/k, diagonal and exchange interactions, P̂²/2M, single-atom energy shifts, loss rates −(i/2)γ_m(R) (`AbstractLoss`, `LevelDecay`) |
| `pieces/examples/*.jl` | three lossless example pieces (pinned trap, harmonic lattice trap, entangling laser) |
| `motion/motion.jl` | the `MotionalRep` interface (observers: positions, densities, populations) |
| `motion/classical_bo.jl` | `ClassicalBO`: classical positions, Born–Oppenheimer branches |
| `motion/harmonic.jl` | `QuantumHarmonic`: Fock basis around each site |
| `motion/grid.jl` | `QuantumGrid`: two-atom position grid, sinc-DVR kinetic energy, split-operator propagation |
| `layers.jl` | `Layer(internal, motion, env)`, `hamiltonian`, `propagate` (`:ode` or fixed-step `:expm`) |
| `results.jl` | `GateResult` (the 4×4 computational map M), `Trajectory`, `simulate` |
| `metrics.jl` | `fidelity` (with optimal local Z), `conditional_phase`, `leakage` |
| `compare.jl` | `compare(layers, protocol)`: one summary row per layer |
| `environment.jl` | `Closed()`, `Lindblad` and `ShotAveraged` environments |
| `drawing.jl` | `SceneContext`, `draw_scene` / `animate_scene` / plot function stubs |
| `gateview.jl` | gate companion: `internal_density`, `reference_trajectory`, `gate_phases`, `two_level_view`, `bloch_vector` |

### `SrTools/ext/SrToolsMakieExt.jl`

All plotting (loaded by `using CairoMakie`): scene drawing per piece, `draw_scene`,
`animate_scene`, `plot_populations`, `plot_phases`, `plot_motion`, `plot_map`, and the
companion `draw_gate` / `animate_gate` (Bloch spheres, level diagrams, gate phases).

### `SrTools/docs/realistic/`: the realistic ⁸⁸Sr gate

| file | what it does | run time |
|---|---|---|
| `realistic_sr88.md` | the write-up: constants, levels and level diagrams, pieces, results, quantum motion, companion views | |
| `sr88_physics.jl` | all Sr physics: constants, Clebsch–Gordan, dipole matrices, `Sr3S1Lattice`, `zeeman_frame`, `sr_3D3_laser` (π or σ⁺), `SrDipoleExchange`, `SrMagneticDipole`, `sr88_gate` (all defaults) | included by the scripts |
| `run_realistic.jl` | classical gate (4 and 12 levels), exchange manifolds, d_min × Ω sweep, figures and the scene animation | ≈ 5 min |
| `transport_quantum.jl` | one-atom quantum check of the lattice transport (adiabaticity, packets at the hold) | ≈ 3 min |
| `run_quantum.jl` | the whole gate with `QuantumGrid` next to classical positions, figures and a 30 fps animation (states saved as ComplexF32; ≈ 9 GB RAM) | ≈ 25 min |
| `run_gate_views.jl` | companion views (Bloch spheres, level diagrams, phases) for both layers; `QUANTUM=false` skips the slow one | ≈ 30 min |
| `run_losses.jl` | §10: ³S₁ scattering vs lattice detuning, ³D₃ decay, ³D₃ well depth, lattice Raman coupling vs B (one/two tones), `img/losses.png`; `PART=grid D3_DEPTH=…` for one quantum-motion run | ≈ 20 min (+ ≈ 20 min per grid run) |
| `check_quantum_convergence.jl` | `QuantumGrid` convergence in dt, grid spacing and rmin, R-resolved blockade | ≈ 20 min |
| `level_diagrams.py` | manim level diagrams (single atom with CG-labelled π arrows, the |10⟩ blockade, all inputs) | seconds |
| `img/` | every figure and animation the md uses | |

### `SrTools/docs/extending/`: the tutorial

| file | what it does |
|---|---|
| `extending_srtools.md` | tutorial: writing pieces, layers, drawing, troubleshooting |
| `extending_srtools_pluto.jl` | the same as a Pluto notebook |
| `custom_pieces.jl` | the user-defined pieces of the tutorial (`SpinDependentSineTrap`, `ManifoldLaser`, `C3Interaction`); `ManifoldLaser` is also used by the realistic gate |
| `custom_drawing.jl` | giving a custom piece its own look in `draw_scene` |
| `make_figures.jl`, `make_animations.jl` | build every tutorial figure and animation into `img/` |

### Other

| path | what it is |
|---|---|
| `SrTools/examples/toy_compare.jl`, `lossless_pieces.jl` | run the toy model / example pieces through every layer and plot (output in `examples/out/`) |
| `SrTools/test/runtests.jl`, `toy_model.jl` | the test suite and the toy model it uses |
| `DESIGN.md` | design notes |

A copy of the realistic md, its scripts and its figures is also kept in the project's
shared folder (`srtools-realistic/`).

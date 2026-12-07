"""
    SrTools

Layered simulation framework for the ⁸⁸Sr dipole–dipole CZ gate.

The same gate (a `GateProtocol`, built from physics `AbstractPiece`s) can be simulated
at several levels of approximation (`Layer`s). Every layer returns the same
`Trajectory` / `GateResult`, so metrics, comparisons and plots work for all of them.

Hilbert spaces, states and operators are QuantumOptics.jl objects (bases, `Ket`s,
`Operator`s), and propagation uses `QuantumOptics.timeevolution`. The 4×4 gate map in
`GateResult` is a plain matrix, since it lives on the computational space only.

See `../DESIGN.md` for the full design. Concrete physics (trap potentials, laser,
dipole–dipole) is still to be written.
"""
module SrTools

using LinearAlgebra
using QuantumOptics

include("interface.jl")
include("protocol.jl")
include("pieces/trap.jl")
include("pieces/laser.jl")
include("pieces/interaction.jl")
include("pieces/kinetic.jl")
include("pieces/level_shifts.jl")
include("pieces/loss.jl")
include("pieces/examples/pinned_trap.jl")
include("pieces/examples/harmonic_lattice_trap.jl")
include("pieces/examples/entangling_laser.jl")
include("internal.jl")
include("motion/motion.jl")
include("environment.jl")
include("layers.jl")
include("results.jl")
include("motion/classical_bo.jl")
include("motion/harmonic.jl")
include("motion/grid.jl")
include("metrics.jl")
include("compare.jl")
include("drawing.jl")
include("gateview.jl")

# protocol and pieces
export AbstractPiece, GateProtocol, pieces, without, only_pieces, has_piece
export AbstractTrap, potential, minima, trap_levels
export AbstractLaser, rabi, detuning, wavevector, beam_profile, couplings
export AbstractInteraction, interaction_energy, interacting_levels, interaction_couplings,
       coupling_energy
export KineticEnergy, LevelShifts, level_shift
export AbstractLoss, loss_rate, LevelDecay, has_loss

# example pieces (no loss)
export PinnedTrapLossless, HarmonicLatticeTrapLossless, EntanglingLaserLossless, trap_frequency

# internal levels, motion, environment, layers
export InternalModel, QubitOnly, InternalLevels, levels, nlevels, computational_labels, config_label, config_levels
export MotionalRep, ClassicalBO, QuantumHarmonic, QuantumGrid, motional_ground_state
export atom_position, mean_position, motional_density, internal_populations, amplitude
export Environment, Closed, Lindblad, ShotAveraged
export Layer, hilbert_space, represent, hamiltonian, computational_embedding, propagate,
       jump_operators

# results, metrics, comparison
export Trajectory, GateResult, readout, simulate
export COMPUTATIONAL_INPUTS, CZ, diagonal_phases, conditional_phase, leakage,
       fidelity, optimal_local_z
export compare, sweep

# drawing and plotting (implemented in the Makie extension)
export SceneContext, scene_context, interaction_vref, draw!, zorder, draw_scene, animate_scene
export plot_populations, plot_phases, plot_motion, plot_map
export internal_density, reference_trajectory, gate_phases, two_level_view, bloch_vector,
       animate_gate, draw_gate

end # module SrTools

# Extending SrTools: writing your own trap, laser and interaction

This tutorial shows how to add your own physics to SrTools and run it, unchanged, in a
classical-position layer and a quantum-position layer, then compare plots and gate
fidelities side by side.

> The numbers here are dimensionless toy values chosen to make each step easy to see. For
> the same gate with physical ⁸⁸Sr values (³P₂ qubit, ³S₁ lattice, ³D₃ exchange), see
> [`../realistic/realistic_sr88.md`](../realistic/realistic_sr88.md).

We build three types from scratch:

| type | role | file section |
|---|---|---|
| `SpinDependentSineTrap` | sine-wave (lin-θ-lin style) lattice whose \|0⟩ and \|1⟩ wells slide apart in opposite directions | [§3](#3-a-spin-dependent-sine-wave-trap) |
| `ManifoldLaser` | laser coupling the ground manifold {\|0⟩, \|1⟩} to an excited manifold {\|e⟩, …} | [§4](#4-a-laser-coupling-the-g-and-e-manifolds) |
| `C3Interaction` | dipole–dipole interaction C₃/R³ per two-atom configuration | [§5](#5-a-c3r3-dipoledipole-interaction) |

and then use them in [§6–§10](#6-assembling-a-gate-protocol) to make a CZ gate, plots and
fidelities for both layers.

All the code is in this folder:

- [`custom_pieces.jl`](custom_pieces.jl): the three types (no plotting dependency).
- [`custom_drawing.jl`](custom_drawing.jl): an optional custom drawing for the laser.
- [`make_figures.jl`](make_figures.jl): runs everything below and writes every figure in `img/`.
- [`extending_srtools_pluto.jl`](extending_srtools_pluto.jl): the same tutorial as a Pluto notebook.

> The parameters here are chosen to make the mechanics visible and the runs fast, not
> to model the real ⁸⁸Sr ³P₂ experiment. Swap in physical numbers once they are fixed.

---

## Contents

1. [Setup](#1-setup)
2. [How SrTools is organised (what you plug into)](#2-how-srtools-is-organised)
3. [A spin-dependent sine-wave trap](#3-a-spin-dependent-sine-wave-trap)
4. [A laser coupling the g and e manifolds](#4-a-laser-coupling-the-g-and-e-manifolds)
5. [A C₃/R³ dipole–dipole interaction](#5-a-c3r3-dipoledipole-interaction)
6. [Assembling a gate protocol](#6-assembling-a-gate-protocol)
7. [Layers: classical and quantum position](#7-layers-classical-and-quantum-position)
8. [Running, and tuning the gate to a CZ](#8-running-and-tuning-the-gate-to-a-cz)
9. [Fidelity and the other metrics](#9-fidelity-and-the-other-metrics)
10. [Plots](#10-plots)
11. [Optional: a custom drawing](#11-optional-a-custom-drawing)
12. [Checklist for a new type, and troubleshooting](#12-checklist-for-a-new-type-and-troubleshooting)
13. [References](#13-references)

---

## 1. Setup

SrTools lives in `sr88-dipole-dipole/SrTools`. Its plotting is a package extension that
loads automatically when a Makie backend is loaded next to it, so make one environment
that has SrTools, QuantumOptics and CairoMakie:

```julia
using Pkg
Pkg.activate("srtools-docs"; shared = false)      # any folder you like
Pkg.develop(path = "path/to/sr88-dipole-dipole/SrTools")
Pkg.add(["QuantumOptics", "CairoMakie"])
```

Then:

```julia
using SrTools, QuantumOptics, CairoMakie
include("docs/extending/custom_pieces.jl")     # the three types below
include("docs/extending/custom_drawing.jl")    # optional (§11)
```

To regenerate every figure and number in this tutorial:

```
julia --project=srtools-docs docs/extending/make_figures.jl
```

The whole script runs in a couple of minutes; the quantum runs dominate.

**Units.** ħ = 1 throughout. In this tutorial lengths are in units of the lattice
spacing a = λ/2, so the lattice wavevector is k_L = π/a. Energies and times are in
matching units of your choosing; only dimensionless combinations (e.g. ω T, x₀/a, k x₀)
matter.

---

## 2. How SrTools is organised

Three ideas, each a set of Julia types:

**Pieces** (`AbstractPiece`): the physics. Each piece is one ingredient of the gate and
holds only parameters and time dependence, no numerics:

- `AbstractTrap`: trapping and transport
- `AbstractLaser`: the entangling laser
- `AbstractInteraction`: the two-body interaction
- `KineticEnergy(M)`: P̂²/2M (used only when position is quantum)

All pieces act **at the same time**. The Hamiltonian is always the sum

$$
\hat H(t) = \hat H_{\rm trap}(t) + \hat H_{\rm laser}(t) + \hat H_{\rm int} + \hat P^2/2M .
$$

**Layers** (`Layer`): the approximation. A layer is a choice of

- internal levels: `QubitOnly()` = {\|0⟩, \|1⟩}, or `InternalLevels([:g0, :g1, :e])`;
- motional representation: `ClassicalBO()` (positions are numbers on prescribed paths,
  Born–Oppenheimer) or `QuantumHarmonic(nmax)` (R̂ and P̂ are operators in a Fock basis
  per atom);
- environment: `Closed()` (later `Lindblad`, `ShotAveraged`).

**Outputs**: every layer returns the same two things, so all metrics and plots work for
every layer:

- `Trajectory`: the state of each of the four computational inputs
  \|00⟩, \|01⟩, \|10⟩, \|11⟩ at every saved time;
- `GateResult`: the 4×4 map M̂ = P̂ Û P̂ on the computational space.

**The key design rule for you as a piece author:** write every coefficient as a function
of a *scalar* position `R`. You never touch operators or Hilbert spaces. The layer
decides what `R` means:

| layer | how your scalar function f(R) is used |
|---|---|
| `ClassicalBO` | evaluated at the classical path, f(R_m(t)), a number |
| `QuantumHarmonic` | turned into an operator f(R̂) = Ŵ f(D̂) Ŵ† in the discrete-variable representation (DVR) of R̂ (diagonalise R̂ in the Fock basis, apply f to its eigenvalues) |

That is why the same three types below run in both layers with no extra code.

Each abstract type lists the functions you must define (*required*) and those that have
sensible defaults (*optional*). If you forget a required one, SrTools throws a
`NotImplemented` error naming the missing function and your type.

---

## 3. A spin-dependent sine-wave trap

### Physics

In a lin-θ-lin lattice the two circular polarisation components form two standing
waves that shift in opposite directions as the angle θ between the linear
polarisations is turned. A state with a large σ⁺ (σ⁻) light shift follows one (the other)
lattice. For our qubit |0⟩ = |m = −2⟩ and |1⟩ = |m = +2⟩ we model this as

$$
\hat V_m(\hat R, t) = -V_0 \cos^2\!\big(k_L \hat R - s_m\,\theta(t)/2\big),
\qquad k_L = \pi/a,\quad s_0 = -1,\ s_1 = +1 .
$$

The wells of level m sit at

$$
R_{n,m}(t) = n a + s_m \frac{\theta(t)}{2k_L},
$$

so as θ goes from 0 to π the |0⟩ wells move left by a/2 and the |1⟩ wells right by a/2:
the |1⟩ well of site n lands on the |0⟩ well of site n + 1. That is exactly the
"split the states in the correct directions" motion that brings the |1⟩ of one atom next
to the |0⟩ of its neighbour. Excited levels have to be trapped by something too; here
they follow one of the two lattices (`excited_follows`, default |1⟩), which is a
modelling choice to revisit with real polarisabilities.

### Code

```julia
struct SpinDependentSineTrap{F} <: AbstractTrap
    V0::Float64          # lattice depth
    a::Float64           # lattice spacing (λ/2)
    θ::F                 # θ(t), a function of time (or a number)
    excited_follows::Symbol
end

SpinDependentSineTrap(; V0, a = 1.0, θ, excited_follows = L1) =
    SpinDependentSineTrap(float(V0), float(a), θ, Symbol(excited_follows))

k_L(trap::SpinDependentSineTrap) = π / trap.a
θ_at(trap::SpinDependentSineTrap, t) = trap.θ isa Real ? float(trap.θ) : float(trap.θ(t))
function lattice_sign(trap::SpinDependentSineTrap, m::Symbol)
    m == L0 && return -1.0
    m == L1 && return +1.0
    return lattice_sign(trap, trap.excited_follows)     # excited levels follow one lattice
end

# REQUIRED 1: the potential seen by level m at (scalar) position R
SrTools.potential(trap::SpinDependentSineTrap, m::Symbol, R, t) =
    -trap.V0 * cos(k_L(trap) * R - lattice_sign(trap, m) * θ_at(trap, t) / 2)^2

# REQUIRED 2: where the well holding `site` is, for level m
SrTools.minima(trap::SpinDependentSineTrap, m::Symbol, site::Int, t) =
    site * trap.a + lattice_sign(trap, m) * θ_at(trap, t) / (2k_L(trap))

# OPTIONAL: which levels the trap distinguishes (for drawing)
SrTools.trap_levels(trap::SpinDependentSineTrap) = [L0, L1, LE]
```

(`L0`, `L1`, `LE` are just `:g0`, `:g1` and `:e`.)

### What each function is used for

| function | used by |
|---|---|
| `potential(trap, m, R, t)` | `ClassicalBO`: the energy V_m(R_m(t)) of each branch, which gives a state-dependent phase. `QuantumHarmonic`: the full operator V̂_m(R̂) acting on the wavepacket, so anharmonicity, squeezing and heating during transport are included. Drawing: the curves in the scene. |
| `minima(trap, m, site, t)` | `ClassicalBO`: **the classical path** R_m(t) of each branch. `QuantumHarmonic`: the reference centre of each atom's Fock basis (mean over levels at t = 0). Drawing: the dashed well markers and the trajectory overlay in `plot_motion`. |
| `trap_levels(trap)` | Drawing: which potential curves to draw. |

Some details that are easy to get wrong:

- **`R` is a number.** Write `potential` for scalar `R` only. The quantum layer calls it on
  its DVR grid points.
- **`minima` must track one well continuously.** It defines which well "belongs" to a
  site. Here we start atom `s` in the well at x = s·a.
- **Why a level-dependent trap matters.** The trap's energy at the bottom of the well,
  V_m(R_m) = −V₀ here for every m, gives a single-atom phase that the fidelity removes
  with local Ẑ rotations. A *difference* in depth between |0⟩ and |1⟩ (differential light
  shift) would show up the same way.
- **Optional `trap_frequency(trap, t)`.** If your trap knows its small-oscillation
  frequency, define it and `QuantumHarmonic` uses it for its Fock frame. Otherwise it
  measures the curvature at the |0⟩ well numerically, which is what happens here
  (ω = k_L √(2V₀/M) ≈ 10 for our numbers).

---

## 4. A laser coupling the g and e manifolds

### Physics

Per atom, in the rotating frame (ħ = 1),

$$
\hat H_{\rm laser} = \sum_{g,e} \frac{w_{ge}}{2}\Big[\Omega(t)\,e^{i\varphi(t)}\,e^{ik\hat R}\,|e\rangle\langle g| + {\rm h.c.}\Big] - \Delta(t)\sum_e |e\rangle\langle e| ,
$$

with g running over the ground (qubit) manifold and e over the excited manifold. The
weights w_{ge} carry polarisation selection rules and Clebsch–Gordan factors: a missing
pair means that transition is not driven. The factor e^{ik R̂} is the photon recoil: in the
classical layer it is just a phase at the atom's position, in the quantum layer it
displaces the wavepacket in momentum and couples motional states (Lamb–Dicke
parameter η = k x₀).

### Code

```julia
struct ManifoldLaser{O, D, P} <: AbstractLaser
    Ω::O
    Δ::D
    φ::P
    k::Float64
    ground::Vector{Symbol}
    excited::Vector{Symbol}
    weights::Dict{Tuple{Symbol,Symbol}, Float64}
end

ManifoldLaser(; Ω, Δ = 0.0, φ = 0.0, k = 0.0, ground = [L0, L1], excited = [LE],
              weights = Dict((L1, LE) => 1.0)) =
    ManifoldLaser(Ω, Δ, φ, float(k), collect(Symbol, ground), collect(Symbol, excited),
                  Dict{Tuple{Symbol,Symbol},Float64}(weights))

laser_value(x::Real, t) = float(x)
laser_value(f, t) = float(f(t))

# REQUIRED
SrTools.rabi(l::ManifoldLaser, t) = laser_value(l.Ω, t) * cis(laser_value(l.φ, t))
SrTools.detuning(l::ManifoldLaser, t) = laser_value(l.Δ, t)
SrTools.couplings(l::ManifoldLaser) =
    [(g, e, l.weights[(g, e)]) for g in l.ground for e in l.excited
     if get(l.weights, (g, e), 0.0) != 0]

# OPTIONAL
SrTools.wavevector(l::ManifoldLaser) = l.k
```

`Ω`, `Δ` and `φ` can each be a number or a function of time; `laser_value` handles both.

### What each function is used for

| function | meaning |
|---|---|
| `rabi(laser, t)` | complex Ω(t) e^{iφ(t)} at the beam centre |
| `detuning(laser, t)` | Δ(t), entering as −Δ \|e⟩⟨e\| |
| `couplings(laser)` | list of `(g, e, w)`: every transition driven and its weight |
| `wavevector(laser)` *(optional)* | k along the atom axis; default 0 (no recoil) |
| `beam_profile(laser, R)` *(optional)* | relative amplitude u(R); default 1 (plane wave) |
| `rabi(laser, R, t)` *(optional)* | position-dependent coupling; default is Ω(t)e^{iφ(t)} e^{ikR} u(R) built from the above, so you rarely override it |

Notes:

- **The excited levels must exist in the layer.** Use
  `InternalLevels([:g0, :g1, :e])`; with `QubitOnly()` SrTools throws an `ArgumentError`
  telling you to add `:e`.
- **Where a classical atom sees the laser.** In `ClassicalBO` each internal level has
  its own path, so when \|g⟩ and \|e⟩ sit in different wells the code needs a single
  position for e^{ikR}. The default is the lower level's position; choose with
  `Layer(...; options = Dict(AbstractLaser => :upper))` or `:mean`. The quantum layer has
  no such choice: it uses the actual wavepacket overlap, which is one reason to compare
  the two.
- **Several excited levels or a whole manifold:** list them in `excited` and give
  weights, e.g. `weights = Dict((L1, :e1) => 1.0, (L1, :e2) => sqrt(2/3))`.

---

## 5. A C₃/R³ dipole–dipole interaction

### Physics

For each two-atom internal configuration |ab⟩ (atom 1 in a, atom 2 in b),

$$
\hat V_{\rm dd} = \sum_{(a,b)} \frac{C_3^{ab}}{|\hat R_1 - \hat R_2|^3}\,|ab\rangle\langle ab| .
$$

For two magnetic dipoles μ ∝ m along a common quantisation axis, C₃^{ab} ∝ m_a m_b. With
m = ∓2 for |0⟩/|1⟩ that gives the sign pattern C₃^{00} = C₃^{11} = +C and
C₃^{01} = C₃^{10} = −C (the geometric factor 1 − 3cos²ϑ is absorbed into C).
`magnetic_C3(C)` builds exactly this.

The conditional phase of the gate is

$$
\phi_c = \phi_{00} - \phi_{01} - \phi_{10} + \phi_{11},
$$

and in the classical layer, with no laser, each φ_ab = −∫ V_ab(t) dt (plus single-atom
terms that cancel in φ_c). Transport makes the distances configuration-dependent:
\|1⟩ of atom 1 moves right, \|0⟩ of atom 2 moves left, so |10⟩ gets closer
(d = a − θ/k_L) and |01⟩ further apart (d = a + θ/k_L), while |00⟩ and |11⟩ stay at a.

### Code

```julia
struct C3Interaction <: AbstractInteraction
    C3::Dict{Tuple{Symbol,Symbol}, Float64}
end

magnetic_C3(C; m = Dict(L0 => -2, L1 => +2)) =
    C3Interaction(Dict((a, b) => C * m[a] * m[b] / 4 for a in keys(m) for b in keys(m)))

# REQUIRED: energy of configuration (a, b) at scalar positions R1, R2
SrTools.interaction_energy(int::C3Interaction, ab::Tuple{Symbol,Symbol}, R1, R2) =
    get(int.C3, ab, 0.0) / abs(R2 - R1)^3

# REQUIRED: which configurations it acts on
SrTools.interacting_levels(int::C3Interaction) = collect(keys(int.C3))
```

### How the two layers turn this into an operator

You only wrote a function of two numbers. The layers do the rest:

- **`ClassicalBO`** evaluates `interaction_energy(int, (a, b), R₁, R₂)` at the branch
  positions R₁ = R_{1,a}(t), R₂ = R_{2,b}(t) and puts it on the diagonal:
  V̂ = Σ_{ab} V_ab(t) |ab⟩⟨ab|.
- **`QuantumHarmonic`** diagonalises R̂₁ and R̂₂ in their Fock bases (points x_i, y_j and
  eigenvectors Ŵ₁, Ŵ₂), evaluates V(x_i, y_j) on that grid, and rotates back:
  V̂ = Σ_{ab} |ab⟩⟨ab| ⊗ (Ŵ₁⊗Ŵ₂) diag(V(x_i, y_j)) (Ŵ₁⊗Ŵ₂)†.
  This averages 1/R³ over the actual wavepackets. Since ⟨1/R̂³⟩ ≠ 1/⟨R̂⟩³, the quantum
  phase differs slightly from the classical one (we see this in §8).

Notes:

- Positive C₃ is repulsive (the arrow in the scene points apart).
- **Contact/overlap.** 1/R³ diverges if the wavepackets of the interacting branches
  overlap. Keep the closest approach several x₀ away, or add a short-distance cut-off to
  `interaction_energy`.
- Configurations not listed in `interacting_levels` get zero, so e.g. no interaction for
  the excited level unless you add `(:e, :e)` etc.

---

## 6. Assembling a gate protocol

A `GateProtocol` is the list of pieces, the gate time and the times to save. Everything
in the protocol acts simultaneously.

```julia
M    = 20.0          # atom mass
V0   = 101.3         # depth → ω_trap = k_L √(2V0/M) ≈ 10,  x₀ = 1/√(2Mω) ≈ 0.05 a
T    = 20.0          # gate time
θmax = 0.2π          # each lattice moves by θ/(2k_L) = 0.1 a
θ(t) = θmax * sin(π * t / T)^2          # smooth out-and-back transport
trap = SpinDependentSineTrap(; V0, θ)
tsave = range(0, T, length = 201)

protoA(C) = GateProtocol([trap, KineticEnergy(M), magnetic_C3(C)]; T, tsave)
```

Choices worth explaining:

- θ(t) = θ_max sin²(πt/T) starts and ends at zero with zero velocity, so the atoms return
  to where they started and transport is smooth (low motional excitation).
- With θ_max = 0.2π, |10⟩ approaches to 0.8a and |01⟩ recedes to 1.2a at mid-gate.
  The displacement 0.1a = 2x₀ is small enough for a Fock basis with `nmax = 6`; larger
  transport needs a larger `nmax` (see §12).
- `KineticEnergy(M)` is only used by the quantum layer (and is required there, it supplies
  the mass). The classical layer ignores it.

Useful protocol tools:

```julia
without(pA, AbstractInteraction)        # transport only
only_pieces(pA, AbstractTrap)           # same, written the other way
has_piece(pA, AbstractLaser)            # false
```

---

## 7. Layers: classical and quantum position

```julia
classical = Layer(QubitOnly(), ClassicalBO();        name = :classical)
quantum   = Layer(QubitOnly(), QuantumHarmonic(6);   name = :quantum)
```

| | `ClassicalBO` | `QuantumHarmonic(nmax)` |
|---|---|---|
| Hilbert space | NLevel(n) ⊗ NLevel(n) | NLevel(n) ⊗ NLevel(n) ⊗ Fock(nmax) ⊗ Fock(nmax) |
| position | number on the path `minima(trap, m, site, t)` for each branch | operator R̂ = R₀ + x₀(â + â†) |
| needs | a trap | a trap and `KineticEnergy` |
| initial state of input \|ab⟩ | \|ab⟩ | \|ab⟩ ⊗ \|χ_{1,a}⟩ ⊗ \|χ_{2,b}⟩, χ = motional ground state of that level's well |
| captures | branch-dependent phases | plus motional excitation, wavepacket averaging, recoil, Franck–Condon overlaps |

You can inspect a layer's space directly: it is a QuantumOptics basis.

```julia
hilbert_space(classical, pA)    # [NLevel(N=2) ⊗ NLevel(N=2)]
hilbert_space(quantum, pA)      # [NLevel(N=2) ⊗ NLevel(N=2) ⊗ Fock(cutoff=6) ⊗ Fock(cutoff=6)]
```

---

## 8. Running, and tuning the gate to a CZ

`simulate(layer, protocol; kwargs...)` returns `(GateResult, Trajectory)`.
`compare(layers, protocol; kwargs...)` runs several layers on the same protocol and
returns a summary table, the results and the trajectories.

Two propagators are available:

- `method = :ode` (default): QuantumOptics' adaptive solver; pass `reltol`, `abstol`.
- `method = :expm, dt = …`: piecewise-constant steps exp(−iĤ(t_mid)δt), all four inputs
  together. Much faster when building Ĥ is expensive (quantum motion) or Ĥ contains large
  constant energies (here the −V₀ trap depth). Error O(δt²‖dĤ/dt‖); check by halving `dt`.

We use `:expm` with `dt = 0.02` (halving it changes the quantum fidelity in the 8th digit).

**Tuning C to make a CZ.** Without the laser, the classical φ_c is linear in C, so one
cheap run with a small C gives the slope κ = dφ_c/dC and C* = π/κ:

```julia
opts = (method = :expm, dt = 0.02)
r_small, _ = simulate(classical, protoA(1e-3); opts...)
κ     = (mod(conditional_phase(r_small) + π, 2π) - π) / 1e-3
Cstar = π / κ
pA    = protoA(Cstar)

table, results, trajs = compare([classical, quantum], pA; opts...)
```

The sign of C* depends on the sign conventions (here the |10⟩ approach dominates and
C₃^{10} = −C, which makes κ negative), so do not read physics into it.

**Scenario B** adds the laser: a 2π pulse \|1⟩ → \|e⟩ at the start, with recoil k = 4
(η = k x₀ ≈ 0.2):

```julia
τ = 2.0
Ωpulse(t) = t < τ ? (4π / τ) * sin(π * t / τ)^2 : 0.0      # pulse area 2π
laser = ManifoldLaser(Ω = Ωpulse, k = 4.0)
pB = GateProtocol([trap, KineticEnergy(M), magnetic_C3(Cstar), laser]; T, tsave)

withe = InternalLevels([L0, L1, LE])
tableB, resultsB, trajsB = compare([Layer(withe, ClassicalBO();      name = :classical_e),
                                    Layer(withe, QuantumHarmonic(6); name = :quantum_e)],
                                   pB; opts...)
```

A 2π pulse returns the atom to \|1⟩ with a sign flip, which is a local Ẑ that the
fidelity removes. So classically it should cost (almost) nothing; quantum-mechanically
the recoil kicks the wavepacket and leaves motional excitation behind.

### Results

Output of `make_figures.jl` (κ = −83.88, so C* = π/κ = −0.03745):

| scenario | layer | fidelity F | 1 − F | φ_c (rad) | leakage |
|---|---|---|---|---|---|
| A: transport + C₃/R³ | classical | 1.000000 | 4.6e-14 | 3.1416 | 4.6e-14 |
| A: transport + C₃/R³ | quantum | 0.999370 | 6.3e-04 | 3.2534 | 5.0e-06 |
| B: A + 2π pulse, k = 4 | classical (with \|e⟩) | 0.999746 | 2.5e-04 | 3.0726 | 1.7e-05 |
| B: A + 2π pulse, k = 4 | quantum (with \|e⟩) | 0.978864 | 2.1e-02 | 3.1789 | 2.1e-02 |

Convergence checks done while writing this: halving `dt` to 0.01 changes the quantum
fidelity of scenario A by < 1e-8; going from `nmax = 6` to `nmax = 9` changes it from
0.99937 to 0.99941 (φ_c 3.2534 → 3.2505), so `nmax = 6` is adequate here.

How to read this:

- **Classical, scenario A** is a CZ to numerical precision: that is how C* was tuned.
- **Quantum, scenario A** loses fidelity mainly through a **conditional-phase error**:
  the interaction is averaged over the wavepackets (⟨1/R̂³⟩ > 1/⟨R̂⟩³), so φ_c
  overshoots π slightly. Leakage (motional excitation from transport) is small because the
  transport is slow compared with the trap period. Re-tuning C in the quantum layer would
  remove most of this error; the comparison tells you by how much the classical model
  mis-predicts the needed C.
- **Scenario B, classical**: the pulse costs only 2.5e-4. Most of that is a small
  conditional-phase shift (φ_c = 3.07): while an atom sits in \|e⟩ it does not interact
  (no `(:e, ·)` entries in the C₃ table), so the dipolar phase is briefly switched off.
- **Scenario B, quantum** shows what the classical layer cannot: with recoil
  (η = k x₀ ≈ 0.2) the 2π pulse leaves about 2 % of the population in excited motional
  states, which appears directly as leakage and dominates 1 − F. That is of order
  η² = 0.04, as expected for a pulse that is not slow compared with the trap period.

---

## 9. Fidelity and the other metrics

All metrics act only on a `GateResult`, so they are identical for every layer. With
M̂ the 4×4 projected map, M_{jk} = ⟨j|ψ_k(T)⟩ (in the quantum layer ⟨j| includes the
initial motional ground state, so motional excitation counts as error):

| function | definition |
|---|---|
| `conditional_phase(r)` | φ_c = φ₀₀ − φ₀₁ − φ₁₀ + φ₁₁ with φ_ab = arg M_{ab,ab}; π for CZ, unaffected by local Ẑ |
| `leakage(r)` | L = 1 − Tr(M̂†M̂)/4: population that left the computational space (other internal levels or excited motional states) |
| `fidelity(r)` | F = [Tr(M̂M̂†) + \|Tr(ĈZ† D̂ M̂)\|²] / 20, with D̂ = R̂_z(α) ⊗ R̂_z(β) chosen to maximise it (`optimize_local_z = false` to switch that off) |
| `optimal_local_z(r.M)` | the (α, β) used above and the overlap |
| `diagonal_phases(r)` | the four φ_ab |

```julia
r = results[2]                       # quantum, scenario A
fidelity(r), conditional_phase(r), leakage(r)
fidelity(r; optimize_local_z = false)        # without the free local Ẑ
r.M                                          # the raw 4×4 map
```

The fidelity formula is the average gate fidelity of Pedersen, Møller and Mølmer for a
non-unitary map on a d = 4 space, with the best single-qubit Ẑ rotations applied, since
those are free in practice.

**Sweeps.** `sweep(layers, make_protocol, values; kwargs...)` runs every layer for every
value and returns rows of `(value, fidelity, conditional_phase, leakage)`:

```julia
Cs = Cstar .* range(0.5, 1.5, length = 5)
sw = sweep([classical, quantum], protoA, Cs; opts...)
sw[:quantum]        # vector of NamedTuples
```

![sweep](img/sweep_C3.png)

The quantum φ_c line is slightly steeper than the classical one (wavepacket averaging),
so its fidelity peaks at a slightly smaller C than C*.

---

## 10. Plots

Every plot reads a `Trajectory` through the layer's observer functions only, so the
same call works for any Hamiltonian and either layer. Pass a vector of trajectories to
overlay layers.

### The scene at a given time: `draw_scene(traj, t; input = :all)`

Each piece draws itself (`draw!`): the trap as one potential curve per level (here the
sine lattices for \|0⟩ and \|1⟩ and the excited level), the laser as a beam whose opacity
follows |Ω(t)|, the interaction as arrows between the atoms (apart = repulsive,
together = attractive, fading with the population of that configuration). The atoms are
drawn by the layer: dots for classical positions, wavepackets for quantum positions.

Classical, mid-gate (t = T/2), all four inputs:

![classical scene](img/scene_classical.png)

Quantum, same time; note the wavepackets in place of dots:

![quantum scene](img/scene_quantum.png)

Classical, scenario B during the laser pulse (input \|11⟩), showing the beam and the
custom laser label from §11:

![laser scene](img/scene_laser_classical.png)

### The whole gate: `animate_scene(traj, filename; input = :all, fps, every, xs)`

`animate_scene` writes the same picture as a movie over the saved times (`.mp4` or `.gif`,
from the file extension). `every = 2` keeps every second saved time, and `xs` fixes the
x range (by default the range of the first frame, so the axes do not jump). The script
[`make_animations.jl`](make_animations.jl) renders scenario A over the whole gate,
t = 0 → T, for both layers:

```julia
r, traj = simulate(layer, p; method = :expm, dt = 0.02)
animate_scene(traj, "gate_$(layer.name).mp4"; fps = 20)             # all 161 frames
animate_scene(traj, "gate_$(layer.name).gif"; fps = 10, every = 2)  # lighter
```

Classical (F = 1.0000): the atoms are points that ride the minima of the moving lattices.

![classical gate animation](img/gate_classical.gif)

Quantum, `QuantumHarmonic(6)` (F = 0.99937): the atoms are wavepackets |χ(x)|² that follow
the same wells; the small infidelity is the motion that the transport leaves behind.

![quantum gate animation](img/gate_quantum.gif)

Full-frame-rate versions: [gate_classical.mp4](img/gate_classical.mp4),
[gate_quantum.mp4](img/gate_quantum.mp4). For one input only, pass e.g. `input = 3`.

### Where each input goes: `plot_populations(trajs)`

2×2 panels, one per input, with the population of every internal configuration and the
leakage. Scenario B, classical (solid) and quantum (dashed):

![populations](img/populations_B.png)

The \|01⟩, \|10⟩ and \|11⟩ inputs go up to \|e⟩ and back during the pulse (the solid
black "leakage" spike at t ≈ 1 is just the population sitting in \|e⟩).

The large dashed quantum leakage hump in the middle of the gate is **not** an error that
stays: the leakage curve measures overlap with the *initial* motional ground state, and
mid-gate the wells (and the wavepackets) are displaced by 0.1a = 2x₀, which gives a
coherent-state overlap |⟨α|0⟩|² = e^{−|α|²} per atom with α = 1. It returns to almost zero
when the wells come back. What is left at t = T (about 2 % here, from the recoil kick) is
the real error. The small ripples are the wavepackets sloshing at the trap frequency.

### Phases: `plot_phases(trajs)`

Top: arg⟨ab|ψ_ab(t)⟩ for each input. Bottom: the running conditional phase φ_c(t), with π
dashed. Scenario A:

![phases](img/phases_A.png)

The single-input phases are dominated by the trap depth (−V₀ per atom) and, in the quantum
layer, the zero-point energy; both cancel in φ_c. φ_c(t) builds up fastest around
mid-gate when \|10⟩ is closest.

### Motion: `plot_motion(traj; input = 3)`

Position versus time for input \|10⟩. Classical: the path of each branch. Quantum: a
heatmap of the wavepacket densities, with the trap minima overlaid.

![classical motion](img/motion_classical.png)

![quantum motion](img/motion_quantum.png)

### The final map: `plot_map(result)`

|M_jk|, arg M_jk and the ideal CZ:

![classical map](img/map_classical.png)

![quantum map](img/map_quantum.png)

Quantum, scenario B (the recoil leakage shows as diagonal entries below 1):

![quantum map with laser](img/map_quantum_laser.png)

### Saving

All plot functions return a Makie `Figure`; `save("file.png", fig)` writes it.

---

## 11. Optional: a custom drawing

Pieces you define get a sensible drawing for free from their abstract type. To change
it, define `SrTools.draw!` for your type (after loading a Makie backend). The function
receives the axis and a `SceneContext` with everything known at that time: the time,
the positions of every (site, level), the populations, the wavepacket densities (quantum
layers) and the x-range.

```julia
using SrTools, CairoMakie

function SrTools.draw!(ax, l::ManifoldLaser, ctx::SceneContext)
    # 1. keep the default drawing for any AbstractLaser
    invoke(SrTools.draw!, Tuple{Any, AbstractLaser, SceneContext}, ax, l, ctx)
    # 2. add a label listing the transitions
    abs(rabi(l, ctx.t)) > 1e-3 || return nothing
    txt = join(["$(g)→$(e) (w=$(w))" for (g, e, w) in couplings(l)], ", ")
    text!(ax, ctx.xs[end], 1.02; text = txt, align = (:right, :bottom), fontsize = 10, color = :purple)
end
```

The scene's vertical axis is schematic: trap curves are normalised to [0, 1], atoms sit
near 0.08 and interaction arrows at 1.25. `zorder(piece)` controls drawing order
(lasers behind, interactions in front); define `SrTools.zorder(::MyPiece) = 5` to change it.

---

## 12. Checklist for a new type, and troubleshooting

**Trap** (`<: AbstractTrap`): `potential(trap, m, R, t)`, `minima(trap, m, site, t)`;
optionally `trap_levels`, `trap_frequency`.

**Laser** (`<: AbstractLaser`): `rabi(laser, t)`, `detuning(laser, t)`,
`couplings(laser)`; optionally `wavevector`, `beam_profile`.

**Interaction** (`<: AbstractInteraction`): `interaction_energy(int, (a, b), R1, R2)`,
`interacting_levels(int)`.

**Anything else** (`<: AbstractPiece`): define `represent(layer, protocol, piece, t)` for
each motional representation you want it in, returning a QuantumOptics operator on
`hilbert_space(layer, protocol)`. Optionally `draw!` and `zorder`.

Troubleshooting:

| symptom | cause and fix |
|---|---|
| `SrTools interface 'potential' is not implemented for (MyTrap, …)` | a required function is missing or its signature does not match (e.g. `site::Int`, `m::Symbol`) |
| `ArgumentError: level e is not in the layer's internal model` | the laser drives a level the layer does not keep: use `InternalLevels([:g0, :g1, :e])` |
| `QuantumHarmonic needs a KineticEnergy piece` | add `KineticEnergy(M)` to the protocol |
| quantum results change with `nmax` | the Fock basis is too small for the transport distance; rule of thumb: displacement ≲ x₀√nmax. Check convergence by increasing `nmax` |
| quantum run is slow | use `method = :expm, dt = …`; keep `nmax` modest; fewer `tsave` points do not help `:ode` but do not hurt `:expm` |
| leakage ≈ 1e-6 in a classical run with `:ode` | solver tolerance; tighten `reltol`/`abstol` or use `:expm` |
| level labels in plots look wrong | two-atom configurations are labelled by joining the two level names (`"g1e"`), so no level name may be another one plus a suffix that is also a level (e.g. `:a`, `:ab`, `:bc`, `:c` together: "abc" splits two ways); SrTools throws an `ArgumentError` when that happens |

---

## 13. References

- O. Mandel et al., *Controlled collisions for multi-particle entanglement of optically
  trapped atoms*, Nature 425, 937 (2003), arXiv:quant-ph/0308080. The lin-θ-lin
  spin-dependent transport this trap models.
- D. Jaksch et al., *Entanglement of atoms via cold controlled collisions*, PRL 82, 1975
  (1999), arXiv:quant-ph/9810087. The gate concept: bring the \|1⟩ of one atom next to its
  neighbour and let an interaction write a conditional phase.
- M. Saffman, T. G. Walker, *Analysis of a quantum logic device based on dipole-dipole
  interactions of optically trapped Rydberg atoms*, PRA 72, 022347 (2005),
  arXiv:quant-ph/0502051. Motional effects (recoil, finite wavepackets) in a
  dipole–dipole gate, which is what the classical-versus-quantum comparison measures.
- L. H. Pedersen, N. M. Møller, K. Mølmer, *Fidelity of quantum operations*, Phys. Lett.
  A 367, 47 (2007), arXiv:quant-ph/0701138. The average-fidelity formula in §9.

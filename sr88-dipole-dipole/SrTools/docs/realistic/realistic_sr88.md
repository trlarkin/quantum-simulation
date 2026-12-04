# A realistic ⁸⁸Sr CZ gate: ³P₂ qubit, ³S₁ lattice, ³D₃ dipole–dipole

This is the tutorial gate (see [`../extending/extending_srtools.md`](../extending/extending_srtools.md))
rebuilt with physical ⁸⁸Sr numbers instead of dimensionless toy values. Everything is in
[`sr88_physics.jl`](sr88_physics.jl) (constants and pieces),
[`run_realistic.jl`](run_realistic.jl) (gate, sweeps, figures, animation) and
[`transport_quantum.jl`](transport_quantum.jl) (one-atom check of the transport) and
[`run_quantum.jl`](run_quantum.jl) (the whole gate with two-atom quantum motion).

**Short version.** The gate uses **π light** at 2.923 µm (the ³P₂ → ³D₃ wavelength): it
drives |g₁⟩ → |e₁⟩ and |g₀⟩ → |e₀⟩ (same m, Clebsch–Gordan 1/√3 each). The pulse is a
**box** of Rabi frequency Ω, detuning **Δ = Ω/√3** and length **τ = π√3/Ω**, the same on
both atoms and both qubit lines (B = 0, so the two lines are degenerate). Then
√(Ω² + Δ²) τ = 2π: every atom that is free completes one detuned Rabi cycle and comes back
with a phase i, so a free pair gets i · i = −1. The close |g₁⟩₁|g₀⟩₂ pair (input |10⟩) is
blockaded by the exchange |e₁g₀⟩ ↔ |g₁e₀⟩ (coefficient −2/3) and stays put, so it gets ≈ +1.
That is a CZ: φ_c = π.

> **Numbers are being recomputed for π light.** Sections 4–9 still show some numbers and
> figures from the earlier σ⁺ scheme (|g₁⟩ → |t⟩, blockade |tg₀⟩ ↔ |g₁f⟩); each one is
> marked *(σ⁺, old)* until it is replaced.

- π light travels perpendicular to the atom axis, so it gives no recoil along it, and every
  ³P₂ m goes to ³D₃ with the same m. The two qubit lines have the same strength.
- The blockade coupling is −(2/3) C₃/R³, 2.6 × the 1/√15 of the σ⁺ scheme: 2π × 23 MHz at
  50 nm. The 12-level model no longer has a near-dark state, so it agrees with the 4-level
  model.
- Defaults Ω = 2π × 2 MHz (τ = 0.433 µs, Δ = 2π × 1.155 MHz), d_min = 50 nm: F = 0.984
  (4 levels) and 0.985 (12 levels), lossless, classical positions. The error is a residual
  conditional phase of 0.5 rad: 0.16 rad from the ³P₂–³P₂ magnetic dipole–dipole
  interaction during the transport and the rest from the light shift of the blockaded pair.
- For comparison, a resonant sin² 2π pulse (`pulse = :sin2`) at B = −10 G gives F = 0.9996,
  because there the light shift of the off-resonant |g₀⟩ cancels the blockade phase (§4).

## 1. Units and constants

ħ = 1, lengths in µm, times in µs, so energies are angular frequencies in rad/µs
(2π × 1 MHz = 2π rad/µs). The mass is M = m/ħ = 1384 µs/µm².

| quantity | value | where |
|---|---|---|
| ³P₂ → ³D₃ (5s4d) wavelength | 2.923 µm | arXiv:2606.02560 |
| ³D₃ linewidth Γ | 2π × 57 kHz (τ = 2.8 µs), decays only to ³P₂ | arXiv:2606.02560 |
| stretched dipole d = ⟨³D₃ 3\|d₊₁\|³P₂ 2⟩ | 5.34 D (computed from Γ, λ; matches the paper) | `dipole_debye()` |
| C₃ = d²/4πε₀ (stretched, R ∥ z) | 2π × 4.30 kHz·µm³ | `C3_stretched()` |
| ³P₂ → ³S₁ | 707.2 nm; lattice at λ = 708 nm, a = 354 nm | `Sr3S1Lattice` |
| Landé g | ³P₂: 3/2, ³D₃: 4/3 | `g_P2`, `g_D3` |
| ³P₂–³P₂ magnetic C₃ prefactor (μ₀/4π)(gμ_B)² | 2π × 0.029 Hz·µm³ | `C3_magnetic()` |

So the ³D₃ exchange is about 10⁵ × stronger than the ³P₂ magnetic interaction. C₃ is
defined with the stretched matrix element; a π–π exchange along z carries
−2 × (1/√3)² = −2/3 of it. At 50 nm, |⟨g₁e₀|V̂|e₁g₀⟩| = (2/3) C₃/R³ = 2π × 22.9 MHz. At the
lattice spacing, |⟨g₁e₁|V̂|e₁g₁⟩| = (2/3) C₃/a³ = 2π × 65 kHz.

## 2. Levels

Labels are symbols. In the text the qubit is g₀, g₁ (code `:g0`, `:g1`) and a two-atom
configuration is the two labels side by side, atom 1 first: |tg₀⟩, |e₁a⟩ (code `"tg0"`, `"e1a"`).
A computational input |ab⟩ (|00⟩, |01⟩, |10⟩, |11⟩) means |g_a g_b⟩, so |10⟩ = |g₁g₀⟩.

| ³P₂ m | −2 | −1 | 0 | +1 | +2 |
|---|---|---|---|---|---|
| label | `:g0` (qubit) | `:a` | `:b` | `:c` | `:g1` (qubit) |

| ³D₃ m | −3 | −2 | −1 | 0 | +1 | +2 | +3 |
|---|---|---|---|---|---|---|---|
| label | `:r` | `:e0` | `:f` | `:u` | `:v` | `:e1` | `:t` |

The ³D₃ partners of the qubit states (same m) are e₀ = `:e0` (m = −2) and e₁ = `:e1` (m = +2).
The π laser drives |g₀⟩ → |e₀⟩ and |g₁⟩ → |e₁⟩, both with ⟨2 ±2;1 0|3 ±2⟩ = 1/√3. The
4-level model is {g₀, g₁, e₀, e₁}. (`sr88_gate(; q = 1)` still gives the earlier σ⁺
scheme, |g₁⟩ → |t⟩ and |g₀⟩ → |f⟩.)

The quantization axis z is the lattice axis, which is also the atom axis and the B field.

### Level diagrams

Made with manim from [`level_diagrams.py`](level_diagrams.py)
(`manim -qh -s level_diagrams.py SingleAtomPi`, likewise `PairBlockade` and `AllInputs`).

One atom: π light drives every ³P₂ m → ³D₃ m. The arrows carry ⟨2 m;1 0|3 m⟩. The two qubit
lines have the same 1/√3. At B = 0 they are degenerate, so one detuned box pulse treats
|g₀⟩ and |g₁⟩ the same way. (With B ≠ 0, g₀ → e₀ moves by (2/3) μ_B B relative to g₁ → e₁.)

![single-atom levels, π light](img/levels_single_atom.png)

The close pair, input |10⟩. Left: the exchange is a flip-flop. Atom 1 goes e₁ → g₁ and
atom 2 goes g₀ → e₀, each through d̂ᶻ with 1/√3. With R along z, V̂ = (C₃/R³)(d̂₁·d̂₂ − 3d̂₁ᶻd̂₂ᶻ)
leaves −2d̂₁ᶻd̂₂ᶻ, so J = −(2/3)C₃/R³. Right: the two pair states the laser reaches from
|g₁g₀⟩, and the two states they form once J mixes them. Both are far outside Ω.

![pair levels for |10⟩](img/levels_pair_blockade.png)

All four inputs:

![what the pulse does on each input](img/levels_inputs.png)

## 3. The pieces

**`Sr3S1Lattice`: the spin-dependent lin-θ-lin lattice near ³P₂ → ³S₁.** The light is two
σ± standing waves shifted by ±θ/2. A ³P₂ level m sees each one with Clebsch–Gordan weight
|⟨2 m;1 ±1|1 m±1⟩|². Because ³S₁ has no |m| = 3:

- m = −2 sees **only** σ⁺,
- m = +2 sees **only** σ⁻,

so the qubit lattices are perfectly spin-dependent. The intermediate m see a weighted
mixture. The ³D₃ polarizability near 707 nm is not modelled. By default a ³D₃ level m
follows the ³P₂ level it is excited from, which for π light is the same m, so |e₁⟩ rides
with |g₁⟩ and |e₀⟩ with |g₀⟩; change this with `D3_parent`. arXiv:2606.02560 found that 597 nm is magic for the ±2 → ±3 lines, which may
be a better choice than this assumption. The lattice is lossless here: scattering from the
near-resonant light is left out.

Transport ramps θ from 0 to θ_max = π(1 − d_min/a) in 40 µs with a sin² profile, holds it
for 1 µs, and ramps back. That brings |g₁⟩ of atom 1 to d_min from |g₀⟩ of atom 2.

**`zeeman_frame(B; q = 0)`: a `LevelShifts` piece, new in SrTools.** It works in the frame
that removes g_P m μ_B B from every ³P₂ level and keeps the laser (polarization q) resonant
on |g₁⟩ → ³D₃ m = 2 + q. In that frame all ³P₂ levels have zero energy, and the ³D₃ level m
has δ_m = (g_D − g_P)(m − 2 − q) μ_B B, which for π light is (2 − m) μ_B B / 6. So
|e₀⟩ sits at +(2/3) μ_B B (2π × 4.67 MHz per 5 G). Both the laser and the exchange stay
time-independent in this frame.

**`sr_3D3_laser(; Ω, q = 0, Δ = 0)`.** A π beam at 2.923 µm travelling perpendicular to z,
so there is no recoil along the atom axis (k = 0). It drives every ³P₂ m → ³D₃ m with
weight ⟨2 m;1 0|3 m⟩, normalised so that Ω is the Rabi frequency of |g₁⟩ → |e₁⟩: 1 for both
qubit lines, √(9/5) ≈ 1.34 for m = 0 and √(8/5) ≈ 1.26 for m = ±1. Δ is an optional laser
detuning. The default pulse (`pulse = :box`) is a box of height Ω₀ and length
τ = π√3/Ω₀ with Δ = Ω₀/√3, centred in the hold. `pulse = :sin2` gives a resonant sin² 2π
pulse of length τ instead.

**`SrDipoleExchange`: uses the new off-diagonal interaction interface.** The operator is
V̂ = (C₃/R³)[d̂₁·d̂₂ − 3d̂₁ᶻd̂₂ᶻ]. It is built numerically from Wigner–Eckart dipole matrices on
all 12 levels, so every Clebsch–Gordan factor and sign comes from the algebra rather than
by hand. Two simplifications apply:

- the rotating-wave approximation keeps only terms that conserve the number of ³D₃
  excitations (|gg⟩ ↔ |ee⟩ is 2ω₀ ≈ 2 × 103 THz off resonance);
- there are no permanent dipoles, so every term is off-diagonal.

In the 4-level model it has four couplings, all −(2/3) C₃/R³ (R along z, so only the
−2 d̂₁ᶻd̂₂ᶻ part acts): |e₁g₀⟩ ↔ |g₁e₀⟩ (the blockade of |10⟩), |e₀g₁⟩ ↔ |g₀e₁⟩ (|01⟩, far
apart), and |e₀g₀⟩ ↔ |g₀e₀⟩, |e₁g₁⟩ ↔ |g₁e₁⟩ (|00⟩ and |11⟩, a apart).

**`SrMagneticDipole`.** This is the Ising part of the ³P₂–³P₂ magnetic interaction,
−2(μ₀/4π)(gμ_B)² m₁m₂/R³.

### What SrTools gained for this

- `interaction_couplings(int)` / `coupling_energy(int, from, to, R₁, R₂)`: optional
  off-diagonal two-atom couplings. `ClassicalBO` evaluates them at the mean branch
  positions, and `QuantumHarmonic` evaluates them on R̂₁, R̂₂. The Hermitian conjugate is
  added for you. The scene draws them as purple dashed links labelled |J|.
- `LevelShifts(:f => δ, ...)`: single-atom energies, which can depend on time.
- `propagate(...; method = :expm, dt = t -> ...)`: the time step can be a function, so it
  is fine during the pulse and coarse during the transport.
- `ClassicalBO` builds its diagonal and exchange operators directly from matrix indices. This
  made the 12-level model about 15× faster (≈ 20 s per gate).

## 4. The gate, classical positions, 4 levels

```julia
p, info = sr88_gate(; levels = [:g0, :g1, :e0, :e1])   # all defaults physical
L = Layer(InternalLevels([:g0, :g1, :e0, :e1]), ClassicalBO())
r, traj = simulate(L, p; method = :expm, dt = gate_dt(info))
```

Defaults:

- λ = 708 nm, V₀ = h × 10 MHz, so ω = 2π × 426 kHz and x₀ = 11.6 nm;
- d_min = 50 nm, so θ_max = 0.859π;
- T_ramp = 40 µs, so T = 81 µs;
- box pulse, Ω₀ = 2π × 2 MHz, Δ = Ω₀/√3 = 2π × 1.155 MHz, τ = π√3/Ω₀ = 0.433 µs;
- B = 0.

How it works. One atom driven with Ω and detuning Δ oscillates at √(Ω² + Δ²) = 2Ω/√3, so
after τ = π√3/Ω it has done exactly one cycle and is back in its ground state, with the
phase −e^{±iΔτ/2} = −e^{±iπ/2} = ∓i (the sign is the sign of Δ). Both qubit states are driven
the same way, so every atom that is not blockaded picks up the same i:

| input | what happens | phase |
|---|---|---|
| \|00⟩ | both atoms free (a apart, J = 65 kHz ≪ Ω) | i · i = −1 |
| \|01⟩ | both atoms free (≈ 2a − d_min apart) | −1 |
| \|10⟩ | d_min apart: \|e₁g₀⟩ ↔ \|g₁e₀⟩ (J = −2π × 23 MHz ≫ Ω) blockades the single excitation | ≈ +1 (e^{iφ_b}) |
| \|11⟩ | both atoms free (a apart) | −1 |

So φ_c = φ₀₀ − φ₀₁ − φ₁₀ + φ₁₁ = π − φ_b: a CZ when the residual blockade phase φ_b is
small. φ_b has two parts: the light shift of the blockaded pair, ≈ (Ω²/2J) τ, and the
magnetic Ising phase of the close |g₁g₀⟩ pair during the transport (0.16 rad).

Scan (4 levels, classical positions, `run_realistic.jl` §2; φ₀₀ = φ₁₁ ≈ −3.08, φ₀₁ ≈ −3.13):

| Ω₀/2π (MHz) | τ (µs) | d_min (nm) | F | φ_c | φ₁₀ | leakage |
|---|---|---|---|---|---|---|
| 1 | 0.866 | 40 | 0.98438 | 3.695 | −0.335 | 4.0e-04 |
| 1 | 0.866 | 50 | 0.98678 | 3.636 | −0.277 | 1.1e-03 |
| 2 | 0.433 | 40 | 0.98709 | 3.650 | −0.395 | 6.0e-05 |
| **2** | **0.433** | **50** | **0.98399** | **3.648** | **−0.393** | **3.3e-03** |
| 4 | 0.217 | 40 | 0.98138 | 3.711 | −0.510 | 2.5e-03 |
| 4 | 0.217 | 50 | 0.96920 | 3.825 | −0.624 | 7.8e-03 |

The sign of Δ does not matter (F changes by < 0.001). Without the magnetic interaction the
default gives F = 0.99092, φ_c = 3.482. All 12 levels: F = 0.98492, φ_c = 3.667.

The resonant alternative, `sr88_gate(; pulse = :sin2, τ = 0.5, B = -10)`: the laser sits on
|g₁⟩ → |e₁⟩ and |g₀⟩ → |e₀⟩ is (2/3)μ_B|B| = 9.3 MHz below it, so |g₀⟩ only gets a light shift
φ_L. In |10⟩ the blockade also removes atom 2's light shift, and with B < 0 that cancels most
of φ_b: F = 0.99963, φ_c = 3.1825 (4 levels); 0.99747, 3.1992 (12 levels).

| model | F (lossless) | φ_c (rad) | leakage | Γ∫n_e dt per input (00, 01, 10, 11) |
|---|---|---|---|---|
| *(σ⁺, old)* classical, 4 levels | 0.99689 | 3.3141 | 1.6e-03 | 0.002, 0.051, 0.006, 0.100 |
| *(σ⁺, old)* classical, all 12 levels | 0.60787 | 0.0918 | 1.7e-02 | 0.002, 0.051, 0.059, 0.100 |

Γ∫n_e dt is the expected number of photons scattered from ³D₃ during the pulse, an estimate
of the spontaneous-emission error that the lossless model leaves out. Since |t⟩ decays only
to |g₁⟩ this is not leakage, but the photon still dephases the qubit.

![scene at the hold](img/scene_hold.png)

The populations during the pulse (4-level model) show |01⟩ doing a full 2π, |11⟩ going
through |tg₁⟩ + |g₁t⟩, and |10⟩ staying blockaded:

![populations during the pulse](img/populations_pulse.png)

![phases](img/phases.png)

![map](img/map.png)

The whole gate, all four inputs (4-level model). The frames are dense during the pulse,
so it plays in slow motion there.

![realistic gate](img/gate_realistic_classical.gif)

Full frame rate: [gate_realistic_classical.mp4](img/gate_realistic_classical.mp4).

## 5. How close is close enough? (4 levels) *(σ⁺, old)*

| d_min (nm) | τ (µs) | F (lossless) | φ_c | leakage | mean Γ∫n_e dt |
|---|---|---|---|---|---|
| 30 | 0.25 | 0.92680 | 3.7548 | 5.5e-02 | 0.023 |
| 30 | 0.50 | 0.98398 | 3.6950 | 8.1e-04 | 0.038 |
| 30 | 1.00 | 0.98597 | 3.6477 | 1.3e-03 | 0.076 |
| 40 | 0.25 | 0.92151 | 3.3620 | 7.6e-02 | 0.025 |
| 40 | 0.50 | 0.99622 | 3.3807 | 9.3e-04 | 0.039 |
| 40 | 1.00 | 0.99649 | 3.3516 | 1.3e-03 | 0.076 |
| 50 | 0.25 | 0.86504 | 3.2313 | 1.3e-01 | 0.031 |
| 50 | 0.50 | 0.99689 | 3.3141 | 1.6e-03 | 0.040 |
| 50 | 1.00 | 0.99787 | 3.2702 | 1.3e-03 | 0.076 |
| 70 | 0.25 | 0.51504 | 5.8591 | 2.5e-01 | 0.039 |
| 70 | 0.50 | 0.87317 | 4.3779 | 5.5e-02 | 0.054 |
| 70 | 1.00 | 0.97184 | 3.8168 | 5.7e-03 | 0.083 |
| 100 | 0.25 | 0.55519 | 0.0104 | 7.8e-02 | 0.031 |
| 100 | 0.50 | 0.62655 | 6.0113 | 4.2e-02 | 0.056 |
| 100 | 1.00 | 0.69446 | 5.7518 | 1.5e-02 | 0.104 |
| 150 | 0.25 | 0.56576 | 0.0121 | 6.1e-02 | 0.030 |
| 150 | 0.50 | 0.60338 | 6.2497 | 5.5e-03 | 0.052 |
| 150 | 1.00 | 0.61685 | 6.1918 | 2.3e-03 | 0.102 |

![sweep](img/sweep_dmin.png)

- The blockade needs d_min ≲ 50 nm, which is your "very close" (J ∝ 1/R³ with the weak
  1/√15 Clebsch–Gordan factor of |g₀⟩ → |f⟩).
- A short pulse (0.25 µs) fails because Ω becomes comparable to J. A long pulse pays in
  Γ∫n_e dt, which is about 0.15 × τ/µs per excited atom.
- φ_c is about 0.17 rad off π at the optimum, which tuning the pulse could recover.

## 6. The 12-level model *(σ⁺, old: π light removes the near-dark state)*

The pulse drives |10⟩ → |tg₀⟩. In the full manifolds, the exchange couples |tg₀⟩ to
|g₁f⟩, |e₁a⟩, |cu⟩, |vb⟩, |ae₁⟩, |uc⟩, |bv⟩, |g₀t⟩ and |fg₁⟩: all states with M = 1 and one
³D₃ excitation. Diagonalising this block at R = 50 nm and B = 5 G (`run_realistic.jl`, §1b)
gives the following (eigenvalue/2π and weight of |tg₀⟩):

| E/2π (MHz) | −24.4 | −18.0 | **−0.005** | **0.30** | 23.9 | 30.2 |
|---|---|---|---|---|---|---|
| weight of \|tg₀⟩ | 0.027 | 0.030 | **0.447** | **0.442** | 0.020 | 0.020 |

89 % of |tg₀⟩ sits within 0.3 MHz of zero, far below Ω = 2π × 4 MHz, so the laser drives
it almost as if there were no interaction. The direct coupling |tg₀⟩ ↔ |g₁f⟩ is weak
(1/√15), while |g₁f⟩ couples strongly (Clebsch–Gordan factors of order 1) to the other
non-stretched states. The strong couplings form their own split-off states and leave a
near-dark combination that contains |tg₀⟩. Changing B (5 to 100 G) does not fix it: F stays
between 0.63 and 0.87, and the pair leaks into ³P₂ m = ±1.

By contrast, |tg₁⟩ ↔ |g₁t⟩ (both stretched) is a clean two-state problem: M = 5 has only
those two states.

What this suggests:

- the 4-level picture overestimates the blockade between opposite stretched states;
- a blockade between same-spin (stretched–stretched) atoms is clean, but lin-θ-lin moves
  equal spins together, so they stay a apart (J = 97 kHz);
- the options are a transport that brings |g₁⟩ next to |g₁⟩, a different excitation
  (e.g. σ⁻ from |g₀⟩ to m = −3 as well), or a stronger, non-perturbative blockade.

This is the place to test your own scheme. Pass `levels = ALL_LEVELS` to `sr88_gate` and
the matching `InternalLevels`, as `run_realistic.jl` does.

## 7. Quantum motion

`QuantumHarmonic` (a Fock basis around each site) cannot represent these moves (Section 8 uses `QuantumGrid` for the whole gate). Each branch
moves by (a − d_min)/2 ≈ 150 nm, which is 7 to 13 x₀. A large Fock basis spans the
neighbouring wells and produces spurious low-energy states; we hit this first. So
[`transport_quantum.jl`](transport_quantum.jl) propagates each atom on a 1 nm position grid
(Crank–Nicolson) in its own spin lattice. The two atoms only couple through the
interaction, which acts for about 1 µs at the closest point.

| V₀/h (MHz) | x₀ (nm) | T_ramp (µs) | 1 − P₀ at the hold | ⟨n⟩ at the hold | 1 − P₀ at the end |
|---|---|---|---|---|---|
| 1 | 20.7 | 10 | 1.4e-01 | 0.16 | 4.2e-01 |
| 1 | 20.7 | 20 | 1.6e-03 | 1.6e-03 | 3.8e-03 |
| 1 | 20.7 | 40 | 7.8e-04 | 7.5e-04 | 2.2e-03 |
| 10 | 11.6 | 10 | 1.0e-02 | 1.0e-02 | 2.0e-02 |
| 10 | 11.6 | 20 | 3.0e-04 | 3.0e-04 | 1.3e-04 |
| 10 | 11.6 | 40 | 1.9e-06 | 1.9e-06 | 2.1e-06 |

(The numbers are the same for atom 1 in |g₁⟩ and atom 2 in |g₀⟩, by symmetry.)

At the hold, the relative distance R = x₂ − x₁ of the |g₁⟩₁|g₀⟩₂ pair is a distribution, not
a number:

| V₀/h | ⟨R⟩ | σ_R | P(R < 20 nm) | P(R < 0) | J(⟨R⟩)/2π | ⟨J⟩/2π over the packets (\|R\| > 10 nm) |
|---|---|---|---|---|---|---|
| 1 MHz | 48.7 nm | 29.8 nm | 0.16 | 0.05 | 9.6 MHz | 57 MHz |
| 10 MHz | 50.1 nm | 16.5 nm | 0.03 | 0.001 | 8.9 MHz | 25 MHz |

![packets at the hold](img/packets_hold.png)

- At h × 1 MHz the two packets overlap: 5 % of the pair has crossed. Contact (s-wave)
  collisions between ³P₂ atoms, which are lossy, would then matter, and SrTools does not
  model them. This is why the default depth is h × 10 MHz.
- Because of the 1/R³ tail, the average coupling is several times J(⟨R⟩). The classical
  layer uses J(⟨R⟩), so it underestimates the spread of blockade shifts. Section 8 runs
  the whole gate with two-atom quantum motion.

## 8. The whole gate with quantum motion: `QuantumGrid`

`QuantumHarmonic` cannot hold 150 nm moves, so SrTools now has a working `QuantumGrid`:

- **Grid.** Each atom has its own position grid covering every well its levels visit during
  the gate, plus 8 x₀ of padding. The spacing is dx = x₀/3 by default.
- **Kinetic energy.** P̂²/2M uses the sinc-DVR matrix.
- **Propagation.** A Strang split-operator step: kinetic, then traps and level shifts,
  lasers, the interaction, and back. It uses only the pieces' scalar interface functions,
  so every piece above works unchanged:

```julia
quantum = Layer(InternalLevels([:g0, :g1, :e0, :e1]), QuantumGrid(; rmin = 0.010))
r, traj = simulate(quantum, p; dt = gate_dt(info; fine = 0.002, coarse = 0.025))
```

`rmin` caps the 1/R³ exchange where the two packets touch. Contact physics is not modelled
there, and the probability of being there is ≈ 10⁻³.

Checks: on the toy model it reproduces `QuantumHarmonic` (the conditional phase to 10⁻⁵, the
recoil-limited laser transfer to 10⁻⁴; see the tests).

The realistic grid is 127 × 127 points with 4 × 4 internal levels. The gate takes 10 min.

| layer | F (lossless) | φ_c (rad) | leakage | kept per input (00, 01, 10, 11) |
|---|---|---|---|---|
| *(σ⁺, old)* classical | 0.99689 | 3.3141 | 1.6e-03 | 0.9988, 0.9994, 0.9967, 0.9987 |
| *(σ⁺, old)* quantum (`QuantumGrid`) | 0.89556 | 3.8209 | 7.9e-02 | 0.9986, 0.9992, 0.6867, 0.9983 |

Only |10⟩ (the close pair) suffers. At the end:

- its internal state is 87 % |10⟩, 6 % |tg₀⟩ and 6 % |g₁f⟩, so 12 % is stuck in ³D₃;
- only 69 % is |10⟩ with both atoms in their motional ground states, so the rest of the
  |10⟩ population is motionally excited.

Convergence, from a pulse-only run at the hold (`θ` fixed at θ_max):

| dt (µs) | points per x₀ | rmin (nm) | F | \|10⟩ kept |
|---|---|---|---|---|
| 0.002 | 3 | 10 | 0.9162 | 0.6985 |
| 0.001 | 3 | 10 | 0.9160 | 0.6980 |
| 0.0005 | 3 | 10 | 0.9160 | 0.6979 |
| 0.0005 | 3 | 20 | 0.9153 | 0.6944 |
| 0.001 | 5 | 10 | 0.9022 | 0.6495 |

(The classical layer gives F = 0.998 for the same pulse-only run.) The result has converged
in dt and does not depend on rmin. Refining the grid lowers F by about 0.015, so read the
quantum result as F ≈ 0.90 ± 0.02. Even at the coarsest settings it is well below the
classical 0.997.

Where the excitation sits, for input |10⟩ after the pulse (finer grid), as a function of the
pair distance R:

| R (nm) | P(R) before the pulse | fraction left in \|tg₀⟩ + \|g₁f⟩ |
|---|---|---|
| 10–20 | 0.027 | 0.016 |
| 20–30 | 0.073 | 0.029 |
| 30–40 | 0.143 | 0.036 |
| 40–50 | 0.263 | 0.052 |
| 50–60 | 0.211 | 0.132 |
| 60–70 | 0.152 | 0.587 |
| 70–80 | 0.091 | 0.757 |
| 80–90 | 0.023 | 0.355 |

The close part of the pair is blockaded. Beyond about 65 nm, |J| = C₃/(√15 R³) drops below
2π × 4 MHz, which is the peak Ω, and the laser excites |tg₀⟩. The dressed states feel a force
−∂J/∂R, which pushes the excited part outward and leaves the motion excited. The classical
layer, with every atom sitting at exactly R = 50 nm, cannot see either effect. Ways to
recover the fidelity:

- tighter wells (σ_R ∝ V₀^(−1/4));
- a closer d_min with a slower pulse;
- a pulse shape that is robust to the spread of J.

![populations during the pulse, classical (solid) and quantum (dashed)](img/populations_pulse_cq.png)

The dashed black "leakage" line of the quantum layer sits at 1 during the zoom because
leakage is measured against the motional ground states at the *start* of the gate, and the
packets are 150 nm away at the hold. It returns to near 0 at the end.

![quantum scene at the hold](img/scene_hold_quantum.png)

![x–t picture of input |10⟩, quantum](img/motion_10_quantum.png)

![phases, classical vs quantum](img/phases_cq.png)

The whole gate with quantum motion (4 levels):

![realistic gate, quantum](img/gate_realistic_quantum.gif)

Full frame rate: [gate_realistic_quantum.mp4](img/gate_realistic_quantum.mp4).

## 9. Companion view: Bloch spheres, level diagrams and gate phases

`animate_gate(traj, ref, file)` / `draw_gate(traj, ref, t)` (new, generic: any layer, any
Hamiltonian) draw one column per computational input:

1. **Scene** (as in `draw_scene`).
2. **Bloch sphere of the driven two-level system** {|k⟩, |b_k⟩}. |b_k⟩ =
   (1 − |k⟩⟨k|)Ĥ_laser|k⟩, normalised, is the state the laser couples |k⟩ to. It is taken at
   the time of the largest coupling, so for example |b₁₁⟩ = (|tg₁⟩ + e^{ikΔx}|g₁t⟩)/√2. The
   vector comes from the internal density matrix ρ_int = Tr_motion|ψ⟩⟨ψ|
   (`internal_density`), so for a quantum layer |r| < 1 shows coherence lost to the motion.
   The trail is the path so far.
3. **Level diagram** in the rotating frame at that moment. |k⟩ is at 0, together with the
   laser. On the right are the levels that |b_k⟩ spreads over once the laser-free Ĥ₀ (traps,
   Zeeman shifts, exchange) is diagonalised. Each is labelled with its main configuration,
   its detuning Δ, and its weight w, so that level is driven with Rabi frequency √w Ω. Ω is
   the effective Rabi frequency 2‖(1 − |k⟩⟨k|)Ĥ_laser|k⟩‖. Everything comes from
   `two_level_view` and is evaluated with the atoms at the trap minima. That is exact for the
   classical layer and the well-centre value for the quantum one.
4. **Gate phases.** φ_k(t) = arg⟨ψ_ref,k(t)|ψ_k(t)⟩, where ψ_ref is the same gate with every
   laser and interaction removed (`reference_trajectory`). This divides out the trap,
   Zeeman and motional phases, leaving what the laser and interaction write on each input,
   plus the running φ_c(t) = φ₀₀ − φ₀₁ − φ₁₀ + φ₁₁. The x axis runs over the saved times, so
   the 0.5 µs pulse is stretched.

At the pulse peak (both layers; `run_gate_views.jl` prints this) *(σ⁺, old)*:

| input | Ω/2π | levels the laser sees (Δ/2π, weight) | two-level reading |
|---|---|---|---|
| \|00⟩ | 1.46 MHz | \|fg₀⟩/\|g₀f⟩ at +4.67 MHz (w = 1) | σ⁺ on \|g₀⟩ → \|f⟩ with CG 1/√15, detuned by (2/3)μ_B B: a small light shift |
| \|01⟩ | 4.13 MHz | \|g₀t⟩ at 0 (0.94), \|fg₁⟩ at +4.67 MHz (0.06) | resonant 2π: phase π |
| \|10⟩ | 4.13 MHz | \|tg₀⟩–\|g₁f⟩ split by the exchange: −6.86 MHz (0.38), +11.5 MHz (0.62) | blockade: both dressed levels detuned by more than Ω |
| \|11⟩ | 5.66 MHz = √2 × 4 | \|tg₁⟩ ± \|g₁t⟩ at ±0.097 MHz (0.86 / 0.14) | √2-enhanced 2π, almost unblockaded (J(a) ≪ Ω) |

The 0.86/0.14 split for |11⟩ is the recoil phase e^{ikΔx} between the two atoms (kΔx = 0.76
rad). It puts 14 % of the bright state on the antisymmetric pair state.

Final gate phases (rad) and amplitudes |⟨ψ_ref|ψ⟩| *(σ⁺, old)*:

| layer | φ₀₀ | φ₀₁ | φ₁₀ | φ₁₁ | φ_c | \|amp\| (00, 01, 10, 11) |
|---|---|---|---|---|---|---|
| classical | 0.145 | −3.071 | −0.130 | −0.033 | −2.969 | 0.9994, 0.9997, 0.9983, 0.9994 |
| quantum (`QuantumGrid`) | 0.145 | −3.072 | −0.633 | −0.034 | −2.467 | 0.9994, 0.9996, 0.8274, 0.9992 |

The two layers agree on every input except |10⟩. There the quantum layer picks up an extra
−0.5 rad and loses 17 % of the amplitude, which is the position-spread blockade of §8. Its
Bloch vector shrinks to |r| = 0.83 during the pulse.

Classical, at the pulse peak:

![gate view classical](img/gate_view_classical.png)

Quantum, at the pulse peak:

![gate view quantum](img/gate_view_quantum_grid.png)

Animations over the whole gate:

![gate view classical animation](img/gate_view_classical.gif)

![gate view quantum animation](img/gate_view_quantum_grid.gif)

Full frame rate: [classical](img/gate_view_classical.mp4), [quantum](img/gate_view_quantum_grid.mp4).

```julia
r, traj = simulate(layer, p; kw...)
gp = gate_phases(traj, reference_trajectory(layer, p; kw...))   # or pass the reference itself
animate_gate(traj, gp, "gate_view.mp4"; energy_scale = 1/2π, energy_unit = "MHz")
```

## 10. Reproduce

```
julia --project=<env> docs/realistic/run_realistic.jl        # ≈ 4 min (FULL=false skips the 12-level run)
julia --project=<env> docs/realistic/transport_quantum.jl    # ≈ 3 min
julia --project=<env> docs/realistic/run_quantum.jl          # ≈ 12 min (two-atom quantum gate)
julia --project=<env> docs/realistic/run_gate_views.jl       # ≈ 30 min (companion views, both layers)
```

## References

- K. Holman et al., "A Mid-Infrared Platform Based on Strontium Tweezer Arrays",
  arXiv:2606.02560 (³P₂ → ³D₃ at 2.923 µm, Γ = 2π × 57 kHz, d = 5.34 D, 597 nm magic).
- J. B. Mickelson et al., "Repumping and spectroscopy of laser-cooled Sr atoms using the
  (5s5p)³P₂–(5s4d)³D₂ transition", arXiv:0907.2270.
- D. Jaksch et al., "Entanglement of atoms via cold controlled collisions",
  arXiv:quant-ph/9810087 (spin-dependent lattice transport for conditional phases).
- M. Saffman, T. G. Walker, K. Mølmer, "Quantum information with Rydberg atoms",
  arXiv:0909.4777 (dipole blockade gates and their error budget).

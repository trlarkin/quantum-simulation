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

> All numbers and figures are for the π-light box pulse. Rows marked *(σ⁺, old)* are the
> earlier σ⁺ scheme (|g₁⟩ → |t⟩, blockade |tg₀⟩ ↔ |g₁f⟩), kept for comparison.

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
- **With quantum motion (`QuantumGrid`, 4 levels) F = 0.950** (the σ⁺ scheme gave 0.896).
  The stronger coupling keeps the whole position spread of the close pair (σ_R ≈ 16 nm)
  blockaded; |10⟩ keeps 93 % in the motional ground state (§8).
- **Losses and the lattice Raman coupling (§10)** are not in the numbers above. ³S₁ scattering
  costs 0.24 per gate at 708 nm (10⁻³ needs |Δ_L| ≳ 2π × 100 THz at the same V₀), ³D₃ decay
  0.08 at Ω = 2π × 2 MHz, and the m ↔ m ± 2 Raman coupling of the lattice ruins the gate at B = 0
  (F = 0.22); at B = 20 G with a two-tone pulse it costs ≈ 0.05.
- Electromagnetic formulas are in Gaussian units (4πε₀ = 1).

## 1. Units and constants

ħ = 1, lengths in µm, times in µs, so energies are angular frequencies in rad/µs
(2π × 1 MHz = 2π rad/µs). The mass is M = m/ħ = 1384 µs/µm².

Electromagnetic quantities are in **Gaussian units**: 4πε₀ = 1 and μ₀/4π = 1, so the
dipole–dipole interaction is V̂ = (d̂₁·d̂₂ − 3d̂₁ᶻd̂₂ᶻ)/R³, a dipole moment is in statC·cm
(1 D = 10⁻¹⁸ statC·cm = 0.393 e a₀), and Γ = 4ω³d²/(3ħc³). The numbers are the same in any
unit system; only the formulas lose their 4πε₀ and μ₀/4π.

| quantity | value | where |
|---|---|---|
| ³P₂ → ³D₃ (5s4d) wavelength | 2.923 µm | arXiv:2606.02560 |
| ³D₃ linewidth Γ | 2π × 57 kHz (τ = 2.8 µs), decays only to ³P₂ | arXiv:2606.02560 |
| stretched dipole d = ⟨³D₃ 3\|d₊₁\|³P₂ 2⟩ | 5.34 D (computed from Γ, λ; matches the paper) | `dipole_debye()` |
| C₃ = d² (stretched, Gaussian units) = (3/4) ħΓ(λ/2π)³ | 2π × 4.30 kHz·µm³ | `C3_stretched()` |
| ³P₂ → ³S₁ | 707.2 nm; lattice at λ = 708 nm, a = 354 nm | `Sr3S1Lattice` |
| Landé g | ³P₂: 3/2, ³D₃: 4/3 | `g_P2`, `g_D3` |
| ³P₂–³P₂ magnetic C₃ prefactor (gμ_B)² (Gaussian units) | 2π × 0.029 Hz·µm³ | `C3_magnetic()` |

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
−2(gμ_B)² m₁m₂/R³ (Gaussian units).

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
| classical, 4 levels {g₀, g₁, e₀, e₁} | 0.98399 | 3.6476 | 3.3e-03 | 0.116, 0.116, 0.002, 0.116 |
| classical, all 12 levels | 0.98492 | 3.6666 | 1.4e-03 | 0.116, 0.116, 0.002, 0.116 |
| *(σ⁺, old, for reference)* classical, 4 levels | 0.99689 | 3.3141 | 1.6e-03 | 0.002, 0.051, 0.006, 0.100 |
| *(σ⁺, old, for reference)* classical, all 12 levels | 0.60787 | 0.0918 | 1.7e-02 | 0.002, 0.051, 0.059, 0.100 |

Γ∫n_e dt is the expected number of photons scattered from ³D₃ during the pulse, an estimate
of the spontaneous-emission error that the lossless model leaves out. With the box pulse
every free atom spends a third of the cycle on average in ³D₃, so the three free inputs
cost ≈ 0.058 per atom (0.116 per input); only the blockaded |10⟩ is cheap. |e₁⟩ and |e₀⟩
decay back into ³P₂ (mostly to their own m), so this is mainly dephasing, not leakage.

![scene at the hold](img/scene_hold.png)

The populations during the pulse (4-level model) show each free atom going out to ³D₃ and
back once (|00⟩, |01⟩, |11⟩) and |10⟩ staying blockaded:

![populations during the pulse](img/populations_pulse.png)

![phases](img/phases.png)

![map](img/map.png)

The whole gate, all four inputs (4-level model). The frames are dense during the pulse,
so it plays in slow motion there. The red arrows show the diagonal dipole–dipole energy V_dd. Their length is ∝ |V_dd| (∝ 1/R³), on one scale for the whole movie: full length is the largest |V_dd| reached, the |10⟩ pair at d_min. Arrows pointing apart mean repulsion (V_dd > 0), and arrows pointing together mean attraction. The true force −∂V/∂R goes as 1/R⁴. The purple dashed link is the exchange J.

![realistic gate](img/gate_realistic_classical.gif)

Full frame rate: [gate_realistic_classical.mp4](img/gate_realistic_classical.mp4).

## 5. How close is close enough? (4 levels)

Box pulse, Δ = Ω₀/√3, τ = π√3/Ω₀, B = 0 (`run_realistic.jl` §2). φ₁₀ is the phase of the
blockaded input; ideally 0.

| d_min (nm) | Ω₀/2π (MHz) | τ (µs) | F (lossless) | φ_c | φ₁₀ | leakage | mean Γ∫n_e dt |
|---|---|---|---|---|---|---|---|
| 30 | 1 | 0.866 | 0.96783 | 3.9461 | −0.585 | 2.4e-04 | 0.174 |
| 30 | 2 | 0.433 | 0.97386 | 3.8656 | −0.611 | 2.2e-04 | 0.087 |
| 30 | 4 | 0.217 | 0.97360 | 3.8631 | −0.661 | 6.7e-04 | 0.044 |
| 40 | 1 | 0.866 | 0.98438 | 3.6953 | −0.335 | 4.0e-04 | 0.174 |
| 40 | 2 | 0.433 | 0.98709 | 3.6499 | −0.395 | 6.0e-05 | 0.087 |
| 40 | 4 | 0.217 | 0.98138 | 3.7113 | −0.510 | 2.5e-03 | 0.044 |
| 50 | 1 | 0.866 | 0.98678 | 3.6361 | −0.277 | 1.1e-03 | 0.174 |
| **50** | **2** | **0.433** | **0.98399** | **3.6476** | **−0.393** | **3.3e-03** | **0.088** |
| 50 | 4 | 0.217 | 0.96920 | 3.8254 | −0.624 | 7.8e-03 | 0.044 |
| 70 | 1 | 0.866 | 0.98090 | 3.7494 | −0.391 | 7.9e-04 | 0.175 |
| 70 | 2 | 0.433 | 0.95264 | 3.9231 | −0.670 | 1.8e-02 | 0.090 |
| 70 | 4 | 0.217 | 0.91485 | 4.4024 | −1.201 | 8.9e-03 | 0.048 |
| 100 | 1 | 0.866 | 0.91707 | 4.2131 | −0.858 | 2.8e-02 | 0.185 |
| 100 | 2 | 0.433 | 0.83709 | 4.6943 | −1.442 | 5.3e-02 | 0.101 |
| 100 | 4 | 0.217 | 0.78859 | 5.2500 | −2.050 | 1.1e-02 | 0.055 |
| 150 | 1 | 0.866 | 0.78776 | 5.2207 | −1.872 | 1.8e-02 | 0.214 |
| 150 | 2 | 0.433 | 0.71452 | 5.6911 | −2.442 | 3.0e-03 | 0.113 |
| 150 | 4 | 0.217 | 0.65918 | 5.9834 | −2.785 | 8.4e-04 | 0.058 |

### Closer: reaching F ≥ 0.999

*These distances are below anything a lattice transport is likely to reach cleanly: x₀ =
11.6 nm, so at d_min ≲ 20 nm the two wavepackets overlap and contact (s-wave) collisions
between ³P₂ atoms, which SrTools does not model, would matter. They are here to show what
limits the gate.*

| d_min (nm) | Ω₀/2π (MHz) | F (lossless) | φ_c | φ₁₀ | leakage | note |
|---|---|---|---|---|---|---|
| 20 | 2 | 0.86777 | 4.8160 | −1.561 | 5.7e-05 | magnetic phase −1.55 rad |
| 15 | 2 | 0.63601 | 0.1805 | 3.075 | 5.5e-05 | magnetic phase ≈ −3.2 rad |
| 12.5 | 2 | 0.94389 | 2.0699 | 1.186 | 5.4e-05 | |
| 12 | 2 | 0.98689 | 2.6291 | 0.626 | 5.4e-05 | |
| **11.5** | **2** | **0.99901** | **3.2783** | **−0.023** | **5.4e-05** | magnetic phase ≈ −4π: cancels by accident |
| **11.5** | **4** | **0.99962** | **3.2275** | **−0.026** | **1.4e-05** | same, faster pulse |
| 11 | 2 | 0.96052 | 4.0371 | −0.781 | 5.3e-05 | |
| 10 | 2 | 0.65845 | 5.9897 | −2.734 | 5.3e-05 | |

With the magnetic interaction on, going closer makes the blockade perfect (φ₁₀ from the light
shift → 0) but the ³P₂–³P₂ magnetic Ising phase of the |g₁g₀⟩ pair grows as 1/R³ and wraps
around several times. Three nines appear only where it happens to be a multiple of 2π
(d_min ≈ 11.5 nm), and there a 0.5 nm change in d_min moves φ_c by 0.6 rad.

Without the magnetic interaction (`magnetic = false`, i.e. if it is cancelled, for example by
an echo or a symmetric transport):

| d_min (nm) | F, Ω₀/2π = 1 MHz | F, 2 MHz | F, 4 MHz | φ_c at 4 MHz |
|---|---|---|---|---|
| 50 | 0.99355 | 0.99092 | 0.97891 | 3.6596 |
| 30 | 0.99691 | 0.99853 | 0.99812 | 3.2971 |
| 20 | 0.99735 | 0.99919 | 0.99962 | 3.2256 |
| 15 | 0.99744 | **0.99930** | **0.99975** | 3.2082 |
| 10 | 0.99748 | 0.99935 | 0.99982 | 3.1993 |
| 7 | 0.99749 | 0.99936 | 0.99983 | 3.1968 |
| 5 | 0.99750 | 0.99936 | 0.99984 | 3.1960 |

So three nines need d_min ≲ 20 nm and the magnetic phase cancelled. Below ≈ 15 nm the
blockade is complete (φ₁₀ → 0) and F saturates: what is left is the weak exchange of the
free pairs at R = a (J = 65 kHz in |00⟩ and |11⟩), which costs ∝ J(a)/Ω₀ and is why a faster
pulse (Ω₀ = 2π × 4 MHz) does better.

![sweep](img/sweep_dmin.png)

- With the stronger π coupling (2/3 instead of 1/√15) the blockade holds out to ≈ 70 nm.
- The fidelity is limited by φ_c − π ≈ 0.5 rad everywhere, not by leakage. Going closer
  does not help: the blockade light shift shrinks as 1/R³, but the magnetic Ising phase
  of the |g₁g₀⟩ pair during the transport grows as 1/R³ (at 30 nm it dominates).
- Ways to recover it: an echo or a transport that cancels the magnetic phase (without it,
  F = 0.991 at the default), or a small extra single-atom phase on |10⟩ by a second pulse.
  The resonant sin² pulse at B = −10 G cancels it with the light shift of |g₀⟩ instead
  (F = 0.9996, §4).

## 6. The 12-level model

With π light the |10⟩ excitation sits in a well-behaved manifold. The exchange couples
|e₁g₀⟩ to |g₁e₀⟩, |g₀e₁⟩, |e₀g₁⟩ and the six M = 0 states with one ³D₃ excitation on m = 0, ±1
(|ub⟩, |fc⟩, |va⟩, …). Diagonalised at R = 50 nm, B = 0 (`run_realistic.jl` §1b),
eigenvalue/2π and weight of |e₁g₀⟩:

| E/2π (MHz) | −39.8 | −29.3 | −19.8 | −18.0 | +18.0 | +19.8 | +29.3 | +39.8 |
|---|---|---|---|---|---|---|---|---|
| weight of \|e₁g₀⟩ | 0.039 | 0.091 | 0.211 | 0.153 | 0.153 | 0.211 | 0.091 | 0.039 |

All of it is at least 18 MHz from the laser, ≫ Ω₀ = 2 MHz, so there is no near-dark state
and the 12-level gate (F = 0.98492) agrees with the 4-level one (0.98399). For |11⟩ at R = a
the manifold is {|e₁g₁⟩, |g₁e₁⟩, |tc⟩, |ct⟩} with eigenvalues ±53 and ±118 kHz ≪ Ω₀.

The earlier σ⁺ scheme failed here (F = 0.61): its |tg₀⟩ ↔ |g₁f⟩ coupling was only 1/√15,
and the strong couplings among the non-stretched states left a near-dark combination
containing |tg₀⟩ within 0.3 MHz of resonance.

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

| V₀/h | ⟨R⟩ | σ_R | P(R < 20 nm) | P(R < 0) | \|J(⟨R⟩)\|/2π, J = −(2/3)C₃/R³ | ⟨J⟩/2π over the packets (\|R\| > 10 nm) |
|---|---|---|---|---|---|---|
| 1 MHz | 48.7 nm | 29.8 nm | 0.16 | 0.05 | 24.8 MHz | 146 MHz |
| 10 MHz | 50.1 nm | 16.5 nm | 0.03 | 0.001 | 22.9 MHz | 64 MHz |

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

The realistic grid is 127 × 127 points with 4 × 4 internal levels {g₀, g₁, e₀, e₁}. The gate
takes 16 min.

| layer | F (lossless) | φ_c (rad) | leakage | kept per input (00, 01, 10, 11) |
|---|---|---|---|---|
| classical | 0.98399 | 3.6476 | 3.3e-03 | 0.9999, 1.0000, 0.9869, 0.9999 |
| quantum (`QuantumGrid`) | **0.95014** | 3.9583 | 1.7e-02 | 0.9997, 0.9999, 0.9312, 0.9997 |
| *(σ⁺, old)* classical | 0.99689 | 3.3141 | 1.6e-03 | 0.9988, 0.9994, 0.9967, 0.9987 |
| *(σ⁺, old)* quantum | 0.89556 | 3.8209 | 7.9e-02 | 0.9986, 0.9992, 0.6867, 0.9983 |

Diagonal phases (rad), classical −3.081, −3.134, −0.393, −3.081; quantum −2.950, −3.003,
−0.572, −2.950.

The π scheme is far more robust to the position spread than the σ⁺ one: the 2.6 × stronger
coupling keeps J ≫ Ω over the whole packet. Only |10⟩ (the close pair) loses anything. At
the end its internal state is 97.6 % |10⟩ and 0.9 % each in |e₁g₀⟩ and |g₁e₀⟩, and 93 % is
|10⟩ with both atoms in their motional ground states; the rest is motionally excited by the
exchange force −∂J/∂R. The quantum layer also adds ≈ 0.3 rad to the φ_c error.

Convergence, from a pulse-only run at the hold (`θ` fixed at θ_max, `check_quantum_convergence.jl`):

| dt (µs) | points per x₀ | rmin (nm) | F | \|10⟩ kept |
|---|---|---|---|---|
| 0.002 | 3 | 10 | 0.97505 | 0.9355 |
| 0.001 | 3 | 10 | 0.97515 | 0.9359 |
| 0.0005 | 3 | 10 | 0.97517 | 0.9361 |
| 0.0005 | 3 | 20 | 0.97463 | 0.9327 |
| 0.001 | 5 | 10 | 0.97641 | 0.9411 |

(The classical layer gives F = 0.99073 for the same pulse-only run.) The result has converged
in dt, depends on rmin by < 0.001 and on the grid by ≈ 0.001, so the quantum layer costs
≈ 0.015 in F at the hold. (The σ⁺ scheme lost ≈ 0.08 here.)

Where the excitation sits, for input |10⟩ after the pulse (finer grid), as a function of the
pair distance R:

| R (nm) | P(R) before the pulse | fraction left in \|e₁g₀⟩ + \|g₁e₀⟩ |
|---|---|---|
| 0–10 | 0.008 | 0.000 |
| 10–20 | 0.027 | 0.000 |
| 20–30 | 0.073 | 0.006 |
| 30–40 | 0.143 | 0.006 |
| 40–50 | 0.263 | 0.010 |
| 50–60 | 0.211 | 0.013 |
| 60–70 | 0.152 | 0.021 |
| 70–80 | 0.091 | 0.018 |
| 80–90 | 0.023 | 0.127 |
| 90–100 | 0.006 | 0.300 |
| 100–110 | 0.001 | 0.501 |

The blockade now holds over almost the whole packet: |J| = (2/3)C₃/R³ only falls to the
scale of Ω_eff = √2 Ω₀ = 2π × 2.8 MHz beyond ≈ 100 nm, where there is < 1 % of the pair.
What is left is the dressed-state force −∂J/∂R during the pulse, which leaves ≈ 4 % of
|10⟩ motionally excited, and an R-dependent blockade light shift that adds ≈ 0.3 rad to
φ_c. Ways to recover it:

- tighter wells (σ_R ∝ V₀^(−1/4));
- a shorter pulse at fixed Ω₀/J, so the packets have less time to be pushed;
- cancelling the magnetic transport phase (§5).

![populations during the pulse, classical (solid) and quantum (dashed)](img/populations_pulse_cq.png)

The dashed black "leakage" line of the quantum layer sits at 1 during the zoom because
leakage is measured against the motional ground states at the *start* of the gate, and the
packets are 150 nm away at the hold. It returns to near 0 at the end.

![quantum scene at the hold](img/scene_hold_quantum.png)

![x–t picture of input |10⟩, quantum](img/motion_10_quantum.png)

![phases, classical vs quantum](img/phases_cq.png)

The whole gate with quantum motion (4 levels). The transport is saved 3× more finely than in the first version (361 saved times over the gate, plus 101 in the pulse), so it plays 3× slower at the full frame rate and you can see the wave packets wiggle after they are brought together. The red arrows and the purple J link are drawn as in §4. The pairs that stay at R = a get arrows (50/354)³ ≈ 0.3 % as long as the |10⟩ pair's.

![realistic gate, quantum](img/gate_realistic_quantum.gif)

Full frame rate (30 fps, ≈ 15 s): [gate_realistic_quantum.mp4](img/gate_realistic_quantum.mp4). The GIF above shows every 3rd frame at 10 fps to keep the file small, so watch the MP4 for the wiggles.

## 9. Companion view: Bloch spheres, level diagrams and gate phases

`animate_gate(traj, ref, file)` / `draw_gate(traj, ref, t)` (new, generic: any layer, any
Hamiltonian) draw one column per computational input:

1. **Scene** (as in `draw_scene`).
2. **Bloch sphere of the driven two-level system** {|k⟩, |b_k⟩}. |b_k⟩ =
   (1 − |k⟩⟨k|)Ĥ_laser|k⟩, normalised, is the state the laser couples |k⟩ to. It is taken at
   the time of the largest coupling, so for example |b₁₁⟩ = (|e₁g₁⟩ + |g₁e₁⟩)/√2. The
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

At the pulse peak (both layers; `run_gate_views.jl` prints this). Each input's bright state is
the symmetric single excitation, so Ω_eff = √2 Ω₀ = 2π × 2.83 MHz. The level panel shows the
laser-free levels; the laser itself sits at Δ = Ω₀/√3 = 2π × 1.155 MHz on top of them.

| input | Ω_eff/2π | levels the laser sees (Δ/2π, weight) | two-level reading |
|---|---|---|---|
| \|00⟩ | 2.83 MHz | (\|e₀g₀⟩ + \|g₀e₀⟩)/√2 at −0.065 MHz (w = 1) | free: J(a) ≪ Ω, one detuned cycle per atom, phase i · i |
| \|01⟩ | 2.83 MHz | (\|e₀g₁⟩ + \|g₀e₁⟩)/√2 at −0.010 MHz (1) | free (2a − d_min apart) |
| \|10⟩ | 2.83 MHz | (\|e₁g₀⟩ + \|g₁e₀⟩)/√2 at −23.0 MHz (1) | blockaded: 23 MHz ≫ Ω_eff, stays in \|g₁g₀⟩ |
| \|11⟩ | 2.83 MHz | (\|e₁g₁⟩ + \|g₁e₁⟩)/√2 at −0.065 MHz (1) | free |

With B = 0 and k = 0 each bright state is a single exchange eigenstate (w = 1), so every
input is an exact two-level system {|k⟩, |b_k⟩} with Rabi frequency √2 Ω₀ and detuning
Δ − J(R).

Final gate phases (rad) and amplitudes |⟨ψ_ref|ψ⟩|:

| layer | φ₀₀ | φ₀₁ | φ₁₀ | φ₁₁ | φ_c | \|amp\| (00, 01, 10, 11) |
|---|---|---|---|---|---|---|
| classical | −3.081 | −3.134 | −0.393 | −3.081 | −2.636 | 0.9999, 1.0000, 0.9935, 0.9999 |
| quantum (`QuantumGrid`) | −3.081 | −3.134 | −0.701 | −3.081 | −2.326 | 0.9999, 1.0000, 0.9633, 0.9999 |

The free inputs all end at ≈ −π (i · i) in both layers. |10⟩ ends near 0, which is the
blockade; the residual −0.39 rad (classical) is the light shift of the blockaded pair plus
the magnetic transport phase, and the quantum layer adds another −0.31 rad and loses 3.7 %
of the amplitude to the spread of R (§8).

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

## 10. Losses, ³D₃ wells and lattice Raman coupling

The model so far is lossless and treats the lattice as diagonal in m. This section adds
three things, each a switch on `sr88_gate`, and [`run_losses.jl`](run_losses.jl) sweeps them
(classical positions; the |10⟩ quantum-motion check is at the end). ³S₁ is never an explicit
level: at a lattice detuning Δ_L ≫ Γ, V₀ it is adiabatically eliminated, which gives both an
effective Hamiltonian (the light shifts, including the Raman terms below) and a loss rate.

**³S₁ scattering (`ΔL`).** A ³P₂ level m with light shift V_m(R) scatters lattice photons at

Γ_sc,m(R) = Γ₃S₁ |V_m(R)| / Δ_L,  Γ₃S₁ = 1/τ₃S₁ = 1/(14.1 ns) = 2π × 11.3 MHz

(two-level form of Grimm et al. eq. 10 with the total ³S₁ decay rate; calculated τ from Porsev et al.,
arXiv:0807.1381, measurements 10.9 to 15.0 ns). Every scattered photon is counted as a lost
atom (conservative: Rayleigh scattering back to the same m also costs coherence because the two
qubit states sit in different lattices). It enters Ĥ as −(i/2)Γ_sc,m(R̂) per atom (`Sr3S1Scattering`,
an `AbstractLoss` piece), so the loss follows each atom through its own well; this equals a
Lindblad model with jumps to an uncounted state. ³D₃ has no E1 line to ³S₁ (ΔJ = 2), so it does
not scatter this light. V₀ is held at 2π × 10 MHz while Δ_L changes, so the trap and the gate
are unchanged and only the loss scales as 1/Δ_L (more lattice power). The 708 nm default is
Δ_L = 2π × 479 GHz from 707.2 nm.

**³D₃ decay (`decay = true`).** Every ³D₃ level gets −(i/2)Γ_D (`LevelDecay`, Γ_D = 2π × 57 kHz).
A decay returns the atom to ³P₂, but it is an error for the gate either way, so it is counted as
loss. This replaces the after-the-fact estimate Γ∫n_e dt of §4.

**³D₃ wells (`D3_depth`).** The ³D₃ light shift at 708 nm comes from lines this model does not
have, so its depth is a ratio to the parent ³P₂ level: V_e = D3_depth · V_parent. 1 is the old
assumption (³D₃ rides in the parent's well), 0 is untrapped. When it is not 1 the qubit line
shifts by (1 − D3_depth) V₀ at the well bottom (2π × 10 MHz at depth 0, ≫ Ω), so the laser
detuning is corrected by that amount (`compensate_D3 = true`, what one would do in the lab),
and what is left is the position dependence of the shift and, with quantum motion, the change of
well during the pulse.

**Lattice Raman coupling (`raman = true`).** With σ⁺ and σ⁻ standing waves u±(R) = cos(kR ± θ/2)
both present, the eliminated ³S₁ gives a 5 × 5 light-shift operator on ³P₂, not just the diagonal
V_m:

⟨m′|V̂|m⟩ = −(V₀/w_max) Σ_{m_S} A*_{m_S m′} A_{m_S m},  A_{m_S m} = Σ_q ⟨2 m; 1 q|1 m_S⟩ u_q(R).

Its diagonal is the old V_m. The off-diagonal part couples m ↔ m + 2 through ³S₁ m + 1, for
example |g₀⟩ = m −2 ↔ |b⟩ = m 0, with

⟨m+2|V̂|m⟩ = −(V₀/w_max) ⟨2 m+2; 1 −1|1 m+1⟩⟨2 m; 1 1|1 m+1⟩ u₊u₋

(`Sr3S1Raman`, needs the ³P₂ levels a, b, c, so these runs use all 12 levels). For alkali
spin-dependent lattices this tensor term vanishes because the light is detuned far beyond the
fine structure; here the lattice sits near a single J = 2 → J = 1 line, so it is of order V₀. A
field B along z splits m from m + 2 by 2 g_P μ_B B (2π × 4.2 MHz/G), which detunes the Raman
coupling (in the Zeeman frame it rotates as e^{2i g_P μ_B B t}). But at B ≠ 0 the two π qubit
lines are no longer degenerate: |g₀⟩ → |e₀⟩ is detuned by (2/3) μ_B B (2π × 0.93 MHz/G) from
|g₁⟩ → |e₁⟩, which breaks the symmetric box pulse. The B sweep below shows both errors.

### Results

![losses](img/losses.png)

**³S₁ scattering.** The loss is Ω-independent and follows 2Γ₃S₁V₀T/|Δ_L| (both atoms sit at
their well bottoms for the whole T = 81 µs): **0.24 per gate at 708 nm**, 10⁻³ at
|Δ_L| ≈ 2π × 115 THz (≈ 200 nm from 707 nm, where the lattice needs ≈ 240× the power for the same
V₀, and where other lines start to matter). Classical, 4 levels, everything else lossless:

| Δ_L/2π | F (Ω₀ = 2π × 2 MHz) | loss + leakage | F (Ω₀ = 2π × 4 MHz) | loss + leakage |
|---|---|---|---|---|
| ∞ (no scattering) | 0.98399 | 3.32e-03 | 0.96920 | 7.80e-03 |
| −0.479 THz (708 nm) | 0.77442 | 2.16e-01 | 0.76264 | 2.19e-01 |
| −1 THz | 0.87734 | 1.11e-01 | 0.86408 | 1.15e-01 |
| −3 THz | 0.94707 | 4.07e-02 | 0.93281 | 4.51e-02 |
| −10 THz | 0.97276 | 1.47e-02 | 0.95813 | 1.91e-02 |
| −30 THz | 0.98023 | 7.12e-03 | 0.96550 | 1.16e-02 |
| −100 THz | 0.98286 | 4.46e-03 | 0.96808 | 8.94e-03 |
| −300 THz | 0.98361 | 3.70e-03 | 0.96883 | 8.18e-03 |
| −1000 THz | 0.98387 | 3.43e-03 | 0.96909 | 7.91e-03 |

**³D₃ decay.** Γ_D = 2π × 57 kHz is not small against 1/τ: each free atom spends about a quarter of the
pulse in ³D₃ (time-averaged). The loss scales as τ ∝ 1/Ω, so a faster pulse helps until the blockade (J ≈ 2π × 23 MHz)
stops being ≫ Ω:

| Ω₀/2π | τ (µs) | F lossless | F with ³D₃ decay | decay loss |
|---|---|---|---|---|
| 1 MHz | 0.866 | 0.98678 | 0.83331 | 1.54e-01 |
| 2 MHz | 0.433 | 0.98399 | 0.90265 | 8.20e-02 |
| 4 MHz | 0.217 | 0.96920 | 0.92740 | 4.28e-02 |
| 8 MHz | 0.108 | 0.92230 | 0.90130 | 2.23e-02 |

**³D₃ wells.** With classical positions the depth only shifts the line, and the compensated
laser removes that exactly (F = 0.98399 for D3_depth = 0, 0.5, 1, 1.5). Without the compensation,
depth 0 gives F = 0.81150 (the line is 2π × 10 MHz off). With quantum motion (`QuantumGrid`,
4 levels, compensated) the packet feels a different well while it is in ³D₃:

| D3_depth | F | φ_c | leakage | |M_kk|² for 00, 01, 10, 11 |
|---|---|---|---|---|
| 1 (old assumption) | 0.95022 | 3.9580 | 1.73e-02 | 0.9997, 0.9999, 0.9314, 0.9997 |
| 0.5 | 0.92906 | 4.0591 | 3.08e-02 | 0.9794, 0.9795, 0.9385, 0.9794 |
| 0 (untrapped) | 0.88471 | 4.1475 | 6.92e-02 | 0.9266, 0.9274, 0.9427, 0.9266 |

The free atoms are hit: during 0.43 µs in a flat (or shallower) potential the ³D₃ part of the
packet is no longer in the ground state of its well when it comes back, about 7 % per free pair
at depth 0. The blockaded |10⟩ barely changes, since it stays in ³P₂. A ³D₃ polarizability close
to ³P₂'s at the lattice wavelength (or a shorter pulse) is needed.

**Lattice Raman coupling and finite B.** 12 levels, classical, lossless. "two tones" adds a second
π tone δ₀ = (2/3)μ_B B above the first, so both qubit lines get Δ = Ω/√3:

| B (G) | δ₀/2π (MHz) | one tone | one tone + Raman | two tones | two tones + Raman |
|---|---|---|---|---|---|
| 0 | 0.00 | 0.98492 | **0.22225** | 0.98492 | 0.22225 |
| 1 | 0.93 | 0.85889 | 0.42081 | 0.26935 | 0.24832 |
| 2 | 1.87 | 0.75722 | 0.35896 | 0.35754 | 0.06868 |
| 5 | 4.67 | 0.58912 | 0.56146 | 0.84671 | 0.49936 |
| 10 | 9.33 | 0.70902 | 0.59283 | 0.92515 | 0.75540 |
| 20 | 18.66 | 0.74939 | 0.68924 | **0.95606** | **0.91016** |
| 50 | 46.65 | 0.69773 | 0.66484 | 0.91081 | 0.88892 |

- At B = 0 the Raman coupling destroys the gate (F = 0.22). It is ≈ 0.41 V₀ u₊u₋ for g₀ ↔ b, of
  order 2π × 4 MHz, against a g₀–b light-shift difference of only ≈ 2π × 7–8 MHz, so the qubit
  states are strongly mixed with b during the transport and the pulse.
- The Zeeman splitting 2g_Pμ_B B = 2π × 4.2 MHz/G suppresses it, but a field also splits the two
  qubit lines by δ₀ = 2π × 0.93 MHz/G. With one tone that breaks the symmetric pulse (F ≈ 0.6–0.75
  for B ≥ 2 G). With two tones each line is driven correctly once δ₀ ≫ Ω (at 1–2 G the tones
  overlap and it is worse).
- The best point here is **B ≈ 20 G with two tones: F = 0.956 without and 0.910 with Raman**.
  The Raman term still costs ≈ 0.05 there, more than its static admixture
  (Ω_R/2g_Pμ_B B)² ≈ 0.2 % per atom suggests; I have not yet separated where the rest goes
  (candidates: b → u driven by the pulse, and phases accumulated over the 81 µs). And δ₀ also
  detunes |e₁g₀⟩ from |g₁e₀⟩, which weakens the exchange blockade (δ₀ = 2π × 19 MHz vs
  J = 2π × 23 MHz at 20 G), so larger B is worse again.

**Everything on** (12 levels, classical, Raman, two tones, ³D₃ decay, ³S₁ scattering):

| B (G) | Δ_L/2π | F | φ_c | loss + leakage |
|---|---|---|---|---|
| 10 | −0.479 THz | 0.55031 | 4.1569 | 4.19e-01 |
| 10 | −100 THz | 0.69652 | 4.1557 | 2.65e-01 |
| 20 | −0.479 THz | 0.65781 | 4.0400 | 3.14e-01 |
| 20 | −100 THz | 0.83443 | 4.0399 | 1.30e-01 |
| 50 | −0.479 THz | 0.63768 | 4.2668 | 3.20e-01 |
| 50 | −100 THz | 0.80930 | 4.2668 | 1.37e-01 |

So the error budget at the defaults is, roughly: ³S₁ scattering 0.24 at 708 nm (10⁻³ needs
|Δ_L| ≳ 2π × 100 THz), ³D₃ decay 0.08 at Ω = 2π × 2 MHz, the lattice Raman coupling 0.78 at
B = 0 or ≈ 0.05 at 20 G with two tones, and the ³D₃ well 0.07 if ³D₃ is untrapped. The Raman term
is the one that changes the design: the lin-θ-lin lattice near a single J = 2 → 1 line is not spin
dependent in the |m⟩ basis on its own; it needs a bias field of order 20 G and a two-tone pulse,
or a lattice geometry that cancels the tensor part.


## 11. Reproduce

From `SrTools/`, in an environment with SrTools, QuantumOptics and CairoMakie (see the
README one level up):

```
julia --project=<env> docs/realistic/run_realistic.jl              # ≈ 5 min (FULL=false skips the 12-level run)
julia --project=<env> docs/realistic/transport_quantum.jl          # ≈ 2 min
julia --project=<env> docs/realistic/run_quantum.jl                # ≈ 25 min, ≈ 9 GB RAM (two-atom quantum gate, 460 frames)
julia --project=<env> docs/realistic/run_gate_views.jl             # ≈ 30 min (companion views, both layers)
julia --project=<env> docs/realistic/check_quantum_convergence.jl  # ≈ 20 min
julia --project=<env> docs/realistic/run_losses.jl                 # losses, ³D₃ wells, Raman (§10)
cd docs/realistic && manim -qh -s level_diagrams.py SingleAtomPi   # also PairBlockade, AllInputs
```

Everything (code, this file, figures) is on `main` of the repository under
`sr88-dipole-dipole/`, and a copy of this folder is in the project's shared files
(`srtools-realistic/`).

## References

- K. Holman et al., "A Mid-Infrared Platform Based on Strontium Tweezer Arrays",
  arXiv:2606.02560 (³P₂ → ³D₃ at 2.923 µm, Γ = 2π × 57 kHz, d = 5.34 D, 597 nm magic).
- J. B. Mickelson et al., "Repumping and spectroscopy of laser-cooled Sr atoms using the
  (5s5p)³P₂–(5s4d)³D₂ transition", arXiv:0907.2270.
- D. Jaksch et al., "Entanglement of atoms via cold controlled collisions",
  arXiv:quant-ph/9810087 (spin-dependent lattice transport for conditional phases).
- M. Saffman, T. G. Walker, K. Mølmer, "Quantum information with Rydberg atoms",
  arXiv:0909.4777 (dipole blockade gates and their error budget).

### A Pluto.jl notebook ###
# v0.19.46

using Markdown
using InteractiveUtils

# ╔═╡ 5664dc9b-6f35-4dcc-9226-02ed69e8d99e
md"""
# Extending SrTools: your own trap, laser and interaction

This notebook builds three new SrTools types from scratch and runs them, unchanged, with
**classical positions** (`ClassicalBO`) and **quantum positions** (`QuantumHarmonic`),
then compares plots and CZ fidelities. It mirrors `extending_srtools.md` in the same
folder, which has the longer explanations.

- `SpinDependentSineTrap`: lin-θ-lin style lattice; the |0⟩ wells move left, the |1⟩ wells right.
- `ManifoldLaser`: couples the ground manifold {|0⟩, |1⟩} to an excited manifold {|e⟩}.
- `C3Interaction`: dipole–dipole C₃/R³ per two-atom configuration.

Units: ħ = 1, lengths in units of the lattice spacing a = λ/2 (so k_L = π/a).
The parameters make the mechanics visible and the runs quick; they are not the real experiment.
"""

# ╔═╡ a9908beb-aaf4-4d3d-956c-7060da98341c
md"""
## Setup

This cell makes a temporary environment with SrTools (from this repository), QuantumOptics
and CairoMakie. The first run downloads and precompiles packages and can take several minutes.
"""

# ╔═╡ 258250a4-b6f6-473f-b8be-bd457162c604
begin
	import Pkg
	Pkg.activate(mktempdir())
	Pkg.develop(path = joinpath(@__DIR__, "..", ".."))   # SrTools
	Pkg.add(["QuantumOptics", "CairoMakie"])
	using SrTools, QuantumOptics, CairoMakie
end

# ╔═╡ 64f52784-de5b-435b-987f-186e9b64d32d
begin
	const L0, L1, LE = Symbol("0"), Symbol("1"), :e   # level names (:0 is not a valid literal)
end

# ╔═╡ 54847abf-ab53-41f0-b5ea-04e1c89a96d1
md"""
## 1. Trap: spin-dependent sine-wave lattice

V̂_m(R̂, t) = −V₀ cos²(k_L R̂ − s_m θ(t)/2), with s₀ = −1, s₁ = +1, k_L = π/a.

The wells of level m sit at R = n a + s_m θ(t)/(2k_L): as θ → π the |1⟩ well of site n lands on the |0⟩ well of site n + 1.

Required: `potential(trap, m, R, t)` (R is a **number**; the quantum layer builds V̂(R̂) from it) and `minima(trap, m, site, t)` (the classical path of each branch, the quantum layer's reference frame, and the drawing).
"""

# ╔═╡ 5683d00c-75ac-4caf-bef9-3758cde30138
begin
	struct SpinDependentSineTrap{F} <: AbstractTrap
		V0::Float64          # lattice depth
		a::Float64           # lattice spacing (λ/2)
		θ::F                 # θ(t)
		excited_follows::Symbol
	end
	SpinDependentSineTrap(; V0, a = 1.0, θ, excited_follows = L1) =
		SpinDependentSineTrap(float(V0), float(a), θ, Symbol(excited_follows))

	k_L(trap::SpinDependentSineTrap) = π / trap.a
	θ_at(trap::SpinDependentSineTrap, t) = trap.θ isa Real ? float(trap.θ) : float(trap.θ(t))
	function lattice_sign(trap::SpinDependentSineTrap, m::Symbol)
		m == L0 && return -1.0
		m == L1 && return +1.0
		return lattice_sign(trap, trap.excited_follows)
	end

	# REQUIRED
	SrTools.potential(trap::SpinDependentSineTrap, m::Symbol, R, t) =
		-trap.V0 * cos(k_L(trap) * R - lattice_sign(trap, m) * θ_at(trap, t) / 2)^2
	SrTools.minima(trap::SpinDependentSineTrap, m::Symbol, site::Int, t) =
		site * trap.a + lattice_sign(trap, m) * θ_at(trap, t) / (2k_L(trap))
	# OPTIONAL
	SrTools.trap_levels(trap::SpinDependentSineTrap) = [L0, L1, LE]
end

# ╔═╡ 33273f42-a48d-4a00-97aa-7b200121e618
md"""
## 2. Laser: couples the g and e manifolds

Ĥ = Σ_{g,e} (w_{ge}/2)[Ω(t) e^{iφ(t)} e^{ikR̂} |e⟩⟨g| + h.c.] − Δ(t) Σ_e |e⟩⟨e|

Required: `rabi(laser, t)`, `detuning(laser, t)`, `couplings(laser)` (a list of `(g, e, weight)`). Optional: `wavevector` (recoil) and `beam_profile`.
"""

# ╔═╡ 80ac92ee-c42b-47f7-b25c-b86991310b97
begin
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
end

# ╔═╡ d123c7e0-be24-4101-9802-c85a465bc1c4
md"""
## 3. Interaction: C₃/R³

V̂_dd = Σ_{ab} C₃^{ab} / |R̂₁ − R̂₂|³ |ab⟩⟨ab|. For magnetic dipoles μ ∝ m, C₃^{ab} ∝ m_a m_b, so with m = ∓2: C₃^{00} = C₃^{11} = +C and C₃^{01} = C₃^{10} = −C.

Required: `interaction_energy(int, (a, b), R1, R2)` for **numbers** R1, R2, and `interacting_levels(int)`. The classical layer evaluates it on the branch paths; the quantum layer evaluates it on its position grid and averages over the wavepackets.
"""

# ╔═╡ d0fa78b3-d182-43cb-aefe-8b842c1b2fd0
begin
	struct C3Interaction <: AbstractInteraction
		C3::Dict{Tuple{Symbol,Symbol}, Float64}
	end
	magnetic_C3(C; m = Dict(L0 => -2, L1 => +2)) =
		C3Interaction(Dict((a, b) => C * m[a] * m[b] / 4 for a in keys(m) for b in keys(m)))

	# REQUIRED
	SrTools.interaction_energy(int::C3Interaction, ab::Tuple{Symbol,Symbol}, R1, R2) =
		get(int.C3, ab, 0.0) / abs(R2 - R1)^3
	SrTools.interacting_levels(int::C3Interaction) = collect(keys(int.C3))
end

# ╔═╡ 66a959e1-adb8-4543-91b2-26bc874b805e
md"""
## 4. Optional: a custom drawing for the laser

Keep the default beam (via `invoke`) and add a label with the transitions.
"""

# ╔═╡ f1f9a73f-8d51-47b4-9d0e-d1d73c00c1cd
function SrTools.draw!(ax, l::ManifoldLaser, ctx::SceneContext)
	invoke(SrTools.draw!, Tuple{Any, AbstractLaser, SceneContext}, ax, l, ctx)
	abs(rabi(l, ctx.t)) > 1e-3 || return nothing
	txt = join(["$(g)→$(e) (w=$(w))" for (g, e, w) in couplings(l)], ", ")
	text!(ax, ctx.xs[end], 1.02; text = txt, align = (:right, :bottom), fontsize = 10, color = :purple)
end

# ╔═╡ a904b198-c209-4b52-af04-2f0095f266ac
md"""
## 5. Protocol and layers

θ(t) = θ_max sin²(πt/T) moves the lattices out and back. With θ_max = 0.2π each well moves by 0.1 a, so the |10⟩ pair approaches to 0.8 a and the |01⟩ pair recedes to 1.2 a at mid-gate.
"""

# ╔═╡ 25d3e71d-eb32-4cbe-acd4-38cab26fb932
begin
	M    = 20.0                    # mass → ω_trap = k_L √(2V0/M) ≈ 10, x₀ ≈ 0.05 a
	V0   = 101.3
	T    = 20.0
	θmax = 0.2π
	θ(t) = θmax * sin(π * t / T)^2
	trap = SpinDependentSineTrap(; V0, θ)
	tsave = range(0, T, length = 201)
	protoA(C) = GateProtocol([trap, KineticEnergy(M), magnetic_C3(C)]; T, tsave)

	classical = Layer(QubitOnly(), ClassicalBO(); name = :classical)
	quantum   = Layer(QubitOnly(), QuantumHarmonic(6); name = :quantum)
	opts = (method = :expm, dt = 0.02)        # fast fixed-step propagator
end

# ╔═╡ a54db4bd-ec87-4927-b256-6a780cd6a132
md"""
## 6. Tune the interaction to a CZ (classically)

Without the laser the classical φ_c is linear in C: one small run gives the slope κ and C* = π/κ.
"""

# ╔═╡ dd3bfa69-c892-4e8b-9c84-2e67704c9028
begin
	r_small, _ = simulate(classical, protoA(1e-3); opts...)
	κ = (mod(conditional_phase(r_small) + π, 2π) - π) / 1e-3
	Cstar = π / κ
	pA = protoA(Cstar)
	(κ = κ, Cstar = Cstar)
end

# ╔═╡ f833d35b-6eda-4240-addf-1e7347fb9f88
md"""
## 7. Scenario A: transport + C₃/R³, classical vs quantum
"""

# ╔═╡ f68b61d2-80ee-4630-85cd-35b7d9e87d3b
tableA, resultsA, trajsA = compare([classical, quantum], pA; opts...)

# ╔═╡ f42a9f90-e39d-4fa6-bbe8-927ce967326f
tableA

# ╔═╡ 355175c2-c72a-44d0-b9e5-51617aba2b1a
md"""
## 8. Scenario B: add a 2π pulse |1⟩ → |e⟩ with recoil (k = 4, η = k x₀ ≈ 0.2)

Classically a 2π pulse is just a local sign flip (free). With quantum motion the recoil leaves motional excitation, which shows up as leakage. The quantum run here is the slowest cell (about a minute).
"""

# ╔═╡ 60daafd3-6ba0-4720-9cf1-d9e33b0d2f0f
begin
	τ = 2.0
	Ωpulse(t) = t < τ ? (4π / τ) * sin(π * t / τ)^2 : 0.0
	laser = ManifoldLaser(Ω = Ωpulse, k = 4.0)
	pB = GateProtocol([trap, KineticEnergy(M), magnetic_C3(Cstar), laser]; T, tsave)
	withe = InternalLevels([L0, L1, LE])
	tableB, resultsB, trajsB = compare([Layer(withe, ClassicalBO(); name = :classical_e),
	                                    Layer(withe, QuantumHarmonic(6); name = :quantum_e)],
	                                   pB; opts...)
	tableB
end

# ╔═╡ 3dad33d1-2f9e-48af-8b6e-ff9124189cde
md"""
## 9. Metrics on one result
"""

# ╔═╡ b8707af8-31e0-4561-a727-f5a97829d0f9
let r = resultsA[2]
	(fidelity = fidelity(r),
	 fidelity_no_local_z = fidelity(r; optimize_local_z = false),
	 conditional_phase = conditional_phase(r),
	 leakage = leakage(r),
	 local_z = optimal_local_z(r.M)[1:2])
end

# ╔═╡ d8ef90dc-0208-431a-8057-e9cb058e035a
md"""
## 10. Plots

The scene at mid-gate: the trap draws one sine lattice per level, the interaction draws arrows (apart = repulsive), the atoms are dots (classical) or wavepackets (quantum).
"""

# ╔═╡ 5087d708-30b2-4e60-9086-d99a074b2806
draw_scene(trajsA[1], T / 2)

# ╔═╡ 4fd41aea-6f99-481e-bf3e-4e8ad316741d
draw_scene(trajsA[2], T / 2)

# ╔═╡ d724065f-da23-49b3-afbb-8eb9039f0935
md"""
During the laser pulse (scenario B, classical, input |11⟩), with the custom laser label:
"""

# ╔═╡ 74de154f-15c4-4271-962f-5f3ed0c9bfe7
draw_scene(trajsB[1], τ / 2; input = 4)

# ╔═╡ e7916a5e-7827-46d6-8d24-7b97b51f0ffe
md"""
Where each input goes (scenario B; classical solid, quantum dashed):
"""

# ╔═╡ 75fa851e-4031-4508-a02d-10e1e7976eca
plot_populations(trajsB)

# ╔═╡ 86ea6b06-93a6-4a2a-9a01-3a0629c0c4a8
md"""
Phases and the running conditional phase (scenario A):
"""

# ╔═╡ 201ac3a5-bba7-4f7e-bcf0-ff0913cd3659
plot_phases(trajsA)

# ╔═╡ c80a7f76-33b0-4601-b138-c06a59e93c8b
md"""
Motion of input |10⟩: classical paths, then quantum wavepacket density:
"""

# ╔═╡ e72c91dd-736d-413a-a73c-82bd05b27e6f
plot_motion(trajsA[1]; input = 3)

# ╔═╡ 130d1027-e980-4864-9b60-4d48c61b8d3c
plot_motion(trajsA[2]; input = 3, xs = range(0.5, 2.5, length = 400))

# ╔═╡ ff3ef693-6c34-46f6-86a3-57c9c6b2e262
md"""
Final maps next to the ideal CZ:
"""

# ╔═╡ 321c88ec-ca8c-479d-bc0e-02f2acabe38b
plot_map(resultsA[2])

# ╔═╡ a5a584a5-03d5-4b77-9835-f069d0f2114f
plot_map(resultsB[2])

# ╔═╡ fcb23d33-6176-4c57-876a-2e0dfd8879cc
md"""
## 11. A sweep over the interaction strength
"""

# ╔═╡ b55f78d3-54f4-4976-a94b-41fca9855491
let
	Cs = Cstar .* range(0.5, 1.5, length = 5)
	sw = sweep([classical, quantum], protoA, Cs; opts...)
	fig = Figure(size = (900, 380))
	ax1 = Axis(fig[1, 1]; xlabel = "C / C*", ylabel = "φ_c (rad)")
	ax2 = Axis(fig[1, 2]; xlabel = "C / C*", ylabel = "1 − F", yscale = log10)
	for name in (:classical, :quantum)
		rows = sw[name]
		x = [r.value / Cstar for r in rows]
		scatterlines!(ax1, x, [r.conditional_phase for r in rows]; label = string(name))
		scatterlines!(ax2, x, [max(1 - r.fidelity, 1e-12) for r in rows]; label = string(name))
	end
	hlines!(ax1, [π]; color = :gray, linestyle = :dash)
	axislegend(ax1; position = :lt)
	fig
end

# ╔═╡ 247d160d-2d5d-473a-90cd-85abec910a50
md"""
## References

- O. Mandel et al., Nature 425, 937 (2003), arXiv:quant-ph/0308080 (lin-θ-lin spin-dependent transport).
- D. Jaksch et al., PRL 82, 1975 (1999), arXiv:quant-ph/9810087 (gate by controlled transport and interaction).
- M. Saffman, T. G. Walker, PRA 72, 022347 (2005), arXiv:quant-ph/0502051 (motional effects in a dipole–dipole gate).
- L. H. Pedersen, N. M. Møller, K. Mølmer, Phys. Lett. A 367, 47 (2007), arXiv:quant-ph/0701138 (average gate fidelity).
"""

# ╔═╡ Cell order:
# ╟─5664dc9b-6f35-4dcc-9226-02ed69e8d99e
# ╟─a9908beb-aaf4-4d3d-956c-7060da98341c
# ╠═258250a4-b6f6-473f-b8be-bd457162c604
# ╠═64f52784-de5b-435b-987f-186e9b64d32d
# ╟─54847abf-ab53-41f0-b5ea-04e1c89a96d1
# ╠═5683d00c-75ac-4caf-bef9-3758cde30138
# ╟─33273f42-a48d-4a00-97aa-7b200121e618
# ╠═80ac92ee-c42b-47f7-b25c-b86991310b97
# ╟─d123c7e0-be24-4101-9802-c85a465bc1c4
# ╠═d0fa78b3-d182-43cb-aefe-8b842c1b2fd0
# ╟─66a959e1-adb8-4543-91b2-26bc874b805e
# ╠═f1f9a73f-8d51-47b4-9d0e-d1d73c00c1cd
# ╟─a904b198-c209-4b52-af04-2f0095f266ac
# ╠═25d3e71d-eb32-4cbe-acd4-38cab26fb932
# ╟─a54db4bd-ec87-4927-b256-6a780cd6a132
# ╠═dd3bfa69-c892-4e8b-9c84-2e67704c9028
# ╟─f833d35b-6eda-4240-addf-1e7347fb9f88
# ╠═f68b61d2-80ee-4630-85cd-35b7d9e87d3b
# ╠═f42a9f90-e39d-4fa6-bbe8-927ce967326f
# ╟─355175c2-c72a-44d0-b9e5-51617aba2b1a
# ╠═60daafd3-6ba0-4720-9cf1-d9e33b0d2f0f
# ╟─3dad33d1-2f9e-48af-8b6e-ff9124189cde
# ╠═b8707af8-31e0-4561-a727-f5a97829d0f9
# ╟─d8ef90dc-0208-431a-8057-e9cb058e035a
# ╠═5087d708-30b2-4e60-9086-d99a074b2806
# ╠═4fd41aea-6f99-481e-bf3e-4e8ad316741d
# ╟─d724065f-da23-49b3-afbb-8eb9039f0935
# ╠═74de154f-15c4-4271-962f-5f3ed0c9bfe7
# ╟─e7916a5e-7827-46d6-8d24-7b97b51f0ffe
# ╠═75fa851e-4031-4508-a02d-10e1e7976eca
# ╟─86ea6b06-93a6-4a2a-9a01-3a0629c0c4a8
# ╠═201ac3a5-bba7-4f7e-bcf0-ff0913cd3659
# ╟─c80a7f76-33b0-4601-b138-c06a59e93c8b
# ╠═e72c91dd-736d-413a-a73c-82bd05b27e6f
# ╠═130d1027-e980-4864-9b60-4d48c61b8d3c
# ╟─ff3ef693-6c34-46f6-86a3-57c9c6b2e262
# ╠═321c88ec-ca8c-479d-bc0e-02f2acabe38b
# ╠═a5a584a5-03d5-4b77-9835-f069d0f2114f
# ╟─fcb23d33-6176-4c57-876a-2e0dfd8879cc
# ╠═b55f78d3-54f4-4976-a94b-41fca9855491
# ╟─247d160d-2d5d-473a-90cd-85abec910a50

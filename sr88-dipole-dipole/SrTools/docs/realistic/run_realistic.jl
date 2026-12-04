# Realistic ⁸⁸Sr CZ gate: numbers, figures and animations for `realistic_sr88.md`.
#   julia --project=<env with SrTools, QuantumOptics, CairoMakie> docs/realistic/run_realistic.jl
# Also runs the 12-level (all of ³P₂ and ³D₃) classical model; FULL=false skips it.
using SrTools, QuantumOptics, CairoMakie, Printf, LinearAlgebra
include(joinpath(@__DIR__, "..", "extending", "custom_pieces.jl"))   # ManifoldLaser
include(joinpath(@__DIR__, "sr88_physics.jl"))
img(name) = joinpath(@__DIR__, "img", name)
mkpath(joinpath(@__DIR__, "img"))
FULL = get(ENV, "FULL", "true") == "true"

const RED = [:g0, :g1, :e0, :e1]
classical(lv; name = :classical) = Layer(InternalLevels(lv), ClassicalBO(); name)

"""
Γ ∫ (number of atoms in ³D₃) dt over the pulse, for each input: the estimated
spontaneous-emission error (|e₁⟩ decays to ³P₂ m = 1, 2 and |e₀⟩ to m = −1, −2 (and so on);
the photon also carries away which-path information). Population left in ³D₃ after the pulse shows up as leakage.
"""
function decay_error(traj, info)
    map(1:4) do k
        n = map(eachindex(traj.t)) do i
            pops = internal_populations(traj.layer.motion, traj.layer, traj.protocol,
                                        traj.states[k][i], traj.t[i])
            sum(v * count(is_D3, config_levels(lab, levels(traj.layer.internal))) for (lab, v) in pops)
        end
        Γ_D3 * sum((n[i] + n[i+1]) / 2 * (traj.t[i+1] - traj.t[i]) for i in 1:length(n)-1
                   if info.t0 - 1e-9 <= traj.t[i] && traj.t[i+1] <= info.t0 + info.τ + 1e-9; init = 0.0)
    end
end

# ── 1. default gate, classical positions ──
p, info = sr88_gate(; levels = RED)
@printf("a = %.1f nm, θmax = %.3fπ, ω/2π = %.1f kHz, x₀ = %.1f nm, T = %.1f µs\n",
        1e3info.a, info.θmax / π, 1e3info.ω / 2π, 1e3info.x0, info.T)
@printf("C₃(stretched)/2π = %.3f kHz·µm³, d = %.2f D, |J(e1g0↔g1e0)|/2π at dmin = %.2f MHz, at a: |J(e1g1↔g1e1)|/2π = %.3f MHz\n",
        1e3C3_stretched() / 2π, dipole_debye(), (2/3) * C3_stretched() / 0.05^3 / 2π,
        (2/3) * C3_stretched() / info.a^3 / 2π)
L = classical(RED)
r, traj = simulate(L, p; method = :expm, dt = gate_dt(info))
dec = decay_error(traj, info)
println("\n| model | F (lossless) | φ_c (rad) | leakage | Γ∫n_e dt per input |")
println("|---|---|---|---|---|")
row(name, r, dec) = @printf("| %s | %.5f | %.4f | %.2e | %s |\n", name, fidelity(r),
                            conditional_phase(r), leakage(r), join((@sprintf("%.3f", d) for d in dec), ", "))
row("classical, 4 levels {g0,g1,e0,e1}", r, dec)
if FULL
    pF, infoF = sr88_gate()
    rF, trajF = simulate(classical(ALL_LEVELS; name = :classical_full), pF; method = :expm, dt = gate_dt(infoF))
    row("classical, all 12 levels", rF, decay_error(trajF, infoF))
end

# ── 1b. the exchange manifold of the excited |10⟩ and |11⟩ states, all 12 levels ──
"Eigenvalues (MHz) of the exchange + Zeeman Hamiltonian in the manifold connected to `start`, with weight on it."
function manifold(start; R = 0.05, B = 0.0)
    x, zf = SrDipoleExchange(), zeeman_frame(B)
    comp = Set([start]); grow = true
    while grow
        grow = false
        for (a, b) in keys(x.coef)
            if (a in comp) ⊻ (b in comp); push!(comp, a, b); grow = true; end
        end
    end
    cs = collect(comp)
    H = zeros(ComplexF64, length(cs), length(cs))
    for (i, c) in enumerate(cs); H[i, i] = level_shift(zf, c[1], 0) + level_shift(zf, c[2], 0); end
    for ((a, b), v) in x.coef
        i, j = findfirst(==(a), cs), findfirst(==(b), cs)
        (i === nothing || j === nothing) && continue
        H[j, i] += v * C3_stretched() / R^3; H[i, j] += conj(v) * C3_stretched() / R^3
    end
    E = eigen(Hermitian(H)); k = findfirst(==(start), cs)
    return cs, [(E.values[n] / 2π, abs2(E.vectors[k, n])) for n in eachindex(E.values) if abs2(E.vectors[k, n]) > 0.01]
end
for (lab, st, R) in (("|e1g0⟩ (input |10⟩, d_min = 50 nm)", (:e1, :g0), 0.05),
                     ("|e1g1⟩ (input |11⟩, R = a)", (:e1, :g1), info.a))
    cs, ev = manifold(st; R)
    println("\n$lab couples to ", join(config_label.(first.(cs), last.(cs)), ", "), "; eigenvalues/2π with its weight:")
    for (E, w) in ev; @printf("   %8.3f MHz   %.3f\n", E, w); end
end

# ── 2. sweep the closest distance and the box-pulse Rabi frequency (τ = π√3/Ω₀) ──
println("\n| dmin (nm) | Ω₀/2π (MHz) | τ (µs) | F | φ_c | φ₁₀ | leakage | mean Γ∫n_e dt |")
println("|---|---|---|---|---|---|---|---|")
sweep_rows = []
for dmin in (0.010, 0.0115, 0.012, 0.015, 0.020, 0.030, 0.040, 0.050, 0.070, 0.100, 0.150), ΩMHz in (1.0, 2.0, 4.0)
    ps, inf = sr88_gate(; levels = RED, dmin, Ω0 = 2π * ΩMHz, nsave = 101)
    rs, ts = simulate(L, ps; method = :expm, dt = gate_dt(inf))
    d = sum(decay_error(ts, inf)) / 4
    push!(sweep_rows, (; dmin, ΩMHz, F = fidelity(rs), φ = conditional_phase(rs), d))
    @printf("| %g | %.0f | %.3f | %.5f | %.4f | %.3f | %.1e | %.3f |\n", 1e3dmin, ΩMHz, inf.τ, fidelity(rs),
            conditional_phase(rs), angle(rs.M[3, 3]), leakage(rs), d)
end
# closer still, with the ³P₂ magnetic phase switched off (as if cancelled by an echo):
# where three nines become possible (md §5, "Closer")
println("\n| dmin (nm) | Ω₀/2π (MHz) | F (magnetic off) | φ_c | φ₁₀ | leakage |")
println("|---|---|---|---|---|---|")
nomag_rows = []
for dmin in (0.005, 0.007, 0.010, 0.015, 0.020, 0.030, 0.050), ΩMHz in (1.0, 2.0, 4.0)
    ps, inf = sr88_gate(; levels = RED, dmin, Ω0 = 2π * ΩMHz, magnetic = false, nsave = 101)
    rs, _ = simulate(L, ps; method = :expm, dt = gate_dt(inf))
    push!(nomag_rows, (; dmin, ΩMHz, F = fidelity(rs)))
    @printf("| %.0f | %.0f | %.5f | %.4f | %.3f | %.1e |\n", 1e3dmin, ΩMHz, fidelity(rs),
            conditional_phase(rs), angle(rs.M[3, 3]), leakage(rs))
end
# the resonant sin² alternative and the effect of the magnetic interaction
for (name, kw) in (("sin², B = −10 G", (; pulse = :sin2, τ = 0.5, B = -10.0)), ("box, no magnetic", (; magnetic = false)))
    ps, inf = sr88_gate(; levels = RED, nsave = 101, kw...)
    rs, _ = simulate(L, ps; method = :expm, dt = gate_dt(inf))
    @printf("%s: F = %.5f φ_c = %.4f leakage = %.1e\n", name, fidelity(rs), conditional_phase(rs), leakage(rs))
end
fig = Figure(size = (900, 360))
ax1 = Axis(fig[1, 1]; xlabel = "closest distance d_min (nm)", ylabel = "1 − F (lossless)", yscale = log10, xscale = log10)
ax2 = Axis(fig[1, 2]; xlabel = "closest distance d_min (nm)", ylabel = "1 − F + Γ∫n_e dt (estimate)", yscale = log10, xscale = log10)
for Ωm in (1.0, 2.0, 4.0)
    rs = filter(x -> x.ΩMHz == Ωm, sweep_rows)
    x = [1e3 * s.dmin for s in rs]
    scatterlines!(ax1, x, [max(1 - s.F, 1e-6) for s in rs]; label = "Ω₀/2π = $Ωm MHz")
    rn = filter(x -> x.ΩMHz == Ωm, nomag_rows)
    scatterlines!(ax1, [1e3 * s.dmin for s in rn], [max(1 - s.F, 1e-6) for s in rn];
                  linestyle = :dash, label = "Ω₀/2π = $Ωm MHz, magnetic off")
    scatterlines!(ax2, x, [max(1 - s.F + s.d, 1e-6) for s in rs]; label = "Ω₀/2π = $Ωm MHz")
end
hlines!(ax1, [1e-3]; color = :gray, linestyle = :dot)
axislegend(ax1; position = :lt, labelsize = 9)
save(img("sweep_dmin.png"), fig)

# ── 3. figures ──
tmid = info.t0 + info.τ / 2
save(img("scene_hold.png"), draw_scene(traj, tmid))
save(img("scene_start.png"), draw_scene(traj, 0.0))
# zoom on the pulse for populations / phases
idx = findall(t -> info.t0 - 0.1 <= t <= info.t0 + info.τ + 0.1, traj.t)
zoom = Trajectory(traj.layer, traj.protocol, traj.t[idx], ntuple(k -> traj.states[k][idx], 4))
save(img("populations_pulse.png"), plot_populations(zoom))
save(img("phases.png"), plot_phases(traj))
save(img("map.png"), plot_map(r))
save(img("motion_10.png"), plot_motion(traj; input = 3))

# ── 4. animation over the whole gate ──
animate_scene(traj, img("gate_realistic_classical.mp4"); fps = 30)
animate_scene(traj, img("gate_realistic_classical.gif"); fps = 10, every = 6)
println("\nfigures written to ", joinpath(@__DIR__, "img"))

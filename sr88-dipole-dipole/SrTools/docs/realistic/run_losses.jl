# Losses, ³D₃ wells and the lattice Raman coupling for the realistic ⁸⁸Sr gate (md §10).
#   julia --project=<env> docs/realistic/run_losses.jl                 classical sweeps, ≈ 25 min
#   PART=grid D3_DEPTH=0.5 julia --project=<env> docs/realistic/run_losses.jl
#                                                                     one QuantumGrid run, ≈ 20 min
# Classical positions unless PART=grid. Every option is a keyword of `sr88_gate`:
#   ΔL (³S₁ scattering), decay (³D₃ decay), D3_depth (³D₃ wells), raman (m ↔ m ± 2), two_tone.
using SrTools, QuantumOptics, CairoMakie, Printf, LinearAlgebra
include(joinpath(@__DIR__, "..", "extending", "custom_pieces.jl"))
include(joinpath(@__DIR__, "sr88_physics.jl"))
img(name) = joinpath(@__DIR__, "img", name)

const RED = [:g0, :g1, :e0, :e1]
PART = get(ENV, "PART", "classical")

"Classical expm run; the fine step resolves the second tone (δ₀) when there is one."
function run_c(; levels = RED, Ω0 = 2π * 2.0, kw...)
    p, info = sr88_gate(; levels, Ω0, nsave = 41, kw...)
    fine = min(0.002, 0.3 / (abs(info.δ0) + 1e-9))
    r, _ = simulate(Layer(InternalLevels(levels), ClassicalBO()), p; method = :expm,
                    dt = gate_dt(info; fine, coarse = 0.025))
    return (F = fidelity(r), φc = conditional_phase(r), L = leakage(r))
end
row(label, r) = @printf("| %s | %.5f | %.4f | %.2e |\n", label, r.F, r.φc, r.L)

if PART == "classical"
    # ── 1. ³S₁ scattering against the lattice detuning (V₀ fixed) ──
    println("\n### ³S₁ scattering vs lattice detuning (4 levels, classical)\n")
    println("| Δ_L/2π | Ω₀/2π | F | φ_c | loss + leakage |")
    println("|---|---|---|---|---|")
    THz = 2π * 1e6                                    # rad/µs
    ΔLs = [lattice_detuning(0.708), -1THz, -3THz, -10THz, -30THz, -100THz, -300THz, -1000THz]
    scat = Dict{Float64,Vector{Float64}}()
    for Ωm in (2.0, 4.0)
        scat[Ωm] = Float64[]
        r0 = run_c(; Ω0 = 2π * Ωm)
        @printf("| ∞ (no scattering) | %g MHz | %.5f | %.4f | %.2e |\n", Ωm, r0.F, r0.φc, r0.L)
        for ΔL in ΔLs
            x = run_c(; Ω0 = 2π * Ωm, ΔL)
            push!(scat[Ωm], x.L - r0.L)                 # loss added by the scattering
            @printf("| %s THz | %g MHz | %.5f | %.4f | %.2e |\n",
                    @sprintf("%.3g", ΔL / 2π / 1e6), Ωm, x.F, x.φc, x.L)
        end
    end
    # analytic: lost fraction ≈ Σ_atoms ∫ Γ V₀/|Δ_L| dt (atoms at their well bottoms, V = −V₀)
    p, info = sr88_gate()
    @printf("\nanalytic loss per gate at 708 nm: 2 Γ₃S₁ V₀ T / |Δ_L| = %.3f; Δ_L for 10⁻³: 2π × %.0f THz\n",
            2Γ_3S1 * 2π * 10 * info.T / abs(lattice_detuning(0.708)), 2Γ_3S1 * 2π * 10 * info.T / 1e-3 / 2π / 1e6)

    # ── 2. ³D₃ decay against Ω ──
    println("\n### ³D₃ decay (4 levels, classical)\n")
    println("| Ω₀/2π | τ (µs) | F lossless | F with ³D₃ decay | decay loss |")
    println("|---|---|---|---|---|")
    for Ωm in (1.0, 2.0, 4.0, 8.0)
        a = run_c(; Ω0 = 2π * Ωm); b = run_c(; Ω0 = 2π * Ωm, decay = true)
        @printf("| %g MHz | %.3f | %.5f | %.5f | %.2e |\n", Ωm, π * sqrt(3) / (2π * Ωm), a.F, b.F, b.L - a.L)
    end

    # ── 3. ³D₃ well depth, classical (only the line shift, compensated) ──
    println("\n### ³D₃ well depth (4 levels, classical, laser detuning compensated)\n")
    println("| D3_depth | F | φ_c | leakage |"); println("|---|---|---|---|")
    for d in (0.0, 0.5, 1.0, 1.5)
        row(@sprintf("%g", d), run_c(; D3_depth = d))
    end
    row("0, not compensated", run_c(; D3_depth = 0.0, compensate_D3 = false))

    # ── 4. Raman coupling and finite B (12 levels) ──
    println("\n### Lattice Raman coupling and finite B (12 levels, classical)\n")
    println("| B (G) | δ₀/2π (MHz) | one tone | one tone + Raman | two tones | two tones + Raman |")
    println("|---|---|---|---|---|---|")
    Bs = [0.0, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0]
    res = Dict{Tuple{Bool,Bool},Vector{Float64}}((r, t) => Float64[] for r in (false, true), t in (false, true))
    for B in Bs
        Fs = String[]
        for t in (false, true), r in (false, true)
            x = run_c(; levels = ALL_LEVELS, B, raman = r, two_tone = t)
            push!(res[(r, t)], x.F); push!(Fs, @sprintf("%.5f", x.F))
        end
        @printf("| %g | %.2f | %s |\n", B, (2 / 3) * 1.39962449 * B, join(Fs, " | "))
    end

    # ── 5. everything together at a few B ──
    println("\n### Everything on (12 levels, classical): Raman, two tones, ³D₃ decay, ³S₁ scattering\n")
    println("| B (G) | Δ_L/2π | F | φ_c | loss + leakage |"); println("|---|---|---|---|---|")
    for B in (10.0, 20.0, 50.0), ΔL in (lattice_detuning(0.708), -100THz)
        x = run_c(; levels = ALL_LEVELS, B, raman = true, two_tone = true, decay = true, ΔL)
        @printf("| %g | %.3g THz | %.5f | %.4f | %.2e |\n", B, ΔL / 2π / 1e6, x.F, x.φc, x.L)
    end

    # ── figure ──
    fig = Figure(size = (1100, 420))
    ax1 = Axis(fig[1, 1]; xscale = log10, yscale = log10, xlabel = "|Δ_L|/2π (THz)",
               ylabel = "loss per gate from ³S₁ scattering", title = "³S₁ scattering (V₀ = 2π × 10 MHz fixed)")
    for (Ωm, c) in ((2.0, :steelblue), (4.0, :darkorange))
        scatterlines!(ax1, abs.(ΔLs) ./ 2π ./ 1e6, scat[Ωm]; color = c, label = "Ω₀ = 2π × $(Int(Ωm)) MHz")
    end
    hlines!(ax1, [1e-3]; color = :gray, linestyle = :dash)
    axislegend(ax1; position = :rt)
    ax2 = Axis(fig[1, 2]; xlabel = "B (G)", ylabel = "1 − F", yscale = log10, xscale = Makie.pseudolog10,
               xticks = [0, 1, 2, 5, 10, 20, 50], title = "Raman coupling vs finite B (12 levels)")
    for ((r, t), c, ls) in (((false, false), :black, :solid), ((true, false), :red, :solid),
                            ((false, true), :black, :dash), ((true, true), :red, :dash))
        scatterlines!(ax2, Bs, 1 .- res[(r, t)]; color = c, linestyle = ls,
                      label = (t ? "two tones" : "one tone") * (r ? " + Raman" : ""))
    end
    Legend(fig[1, 3], ax2; framevisible = false)
    save(img("losses.png"), fig)
    println("\nfigure written")

elseif PART == "grid"
    # ── ³D₃ well depth with quantum motion: the packet sees a different well during the pulse ──
    d = parse(Float64, get(ENV, "D3_DEPTH", "1.0"))
    p, info = sr88_gate(; levels = RED, D3_depth = d, nsave = 41, npulse = 21)
    L = Layer(InternalLevels(RED), QuantumGrid(; rmin = 0.010); name = :quantum_grid)
    t = @elapsed (r = simulate(L, p; dt = gate_dt(info; fine = 0.002, coarse = 0.025))[1])
    @printf("| QuantumGrid, D3_depth = %g | %.5f | %.4f | %.2e | %s |  (%.0f s)\n", d, fidelity(r),
            conditional_phase(r), leakage(r), join((@sprintf("%.4f", abs2(r.M[k, k])) for k in 1:4), ", "), t)
end

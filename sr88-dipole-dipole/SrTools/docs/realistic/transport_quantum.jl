# Quantum check of the realistic transport, one atom at a time.
#
# The two-atom `QuantumHarmonic` layer expands each atom in a Fock basis around its
# starting site. Here each branch moves by (a − d_min)/2 ≈ 150 nm ≈ 7 x₀, far outside
# what a small Fock basis around the start can hold, and a big one spans neighbouring
# wells (spurious states). The motion of the two
# atoms only couples through the interaction, which matters for ~1 µs at the closest
# point, so we can check the transport atom by atom:
#   - propagate χ(x, t) of one atom in the |0⟩ (or |1⟩) lattice on a position grid,
#   - report the motional excitation at the hold and at the end (non-adiabaticity),
#   - at the hold, build the |1⟩₁ ⊗ |0⟩₂ relative-coordinate distribution and average the
#     exchange coupling J(R) = C₃/(√15 R³) over it, compared with the classical value.
#   julia --project=<env> docs/realistic/transport_quantum.jl
using SrTools, QuantumOptics, LinearAlgebra, Printf, CairoMakie
include(joinpath(@__DIR__, "..", "extending", "custom_pieces.jl"))
include(joinpath(@__DIR__, "sr88_physics.jl"))
img(name) = joinpath(@__DIR__, "img", name)

# One atom on a position grid (1 nm spacing over ±0.5 µm around its site), second-order
# finite differences and Crank–Nicolson steps. (A Fock basis around the site is not
# usable here: it spans several lattice wells and gives spurious low-energy states.)
struct Grid1D
    xs::Vector{Float64}
    dx::Float64
end
Grid1D(center; half = 0.5, dx = 0.001) = Grid1D(collect(center-half:dx:center+half), dx)

function Hgrid(g::Grid1D, trap, l, t; M = M_Sr)
    k = 1 / (2M * g.dx^2)
    SymTridiagonal([2k + potential(trap, l, x, t) for x in g.xs], fill(-k, length(g.xs) - 1))
end

"Ground state of the well around `xc` (hard walls at xc ± a/2), embedded in the grid."
function well_ground(g::Grid1D, trap, l, t, xc, a)
    sel = findall(x -> abs(x - xc) < a / 2, g.xs)
    H = Hgrid(g, trap, l, t)
    Hs = SymTridiagonal(H.dv[sel], H.ev[sel[1:end-1]])
    E = eigen(Hs)
    ψ = zeros(ComplexF64, length(g.xs)); ψ[sel] .= E.vectors[:, 1] ./ sqrt(g.dx)
    return ψ, E.values[1]
end

"Propagate one atom of `site` in level `l` (Crank–Nicolson); returns ψ at the hold and at T."
function transport(trap, info, site, l; dt = 0.01)
    g = Grid1D(site * info.a)
    ψ, _ = well_ground(g, trap, l, 0.0, minima(trap, l, site, 0.0), info.a)
    thold = info.t0 + info.τ / 2
    ψh = nothing
    n = ceil(Int, info.T / dt); δ = info.T / n
    for j in 1:n
        H = Hgrid(g, trap, l, (j - 0.5) * δ)
        c = im * δ / 2
        Ap = Tridiagonal(c .* H.ev, 1 .+ c .* H.dv, c .* H.ev)
        Am = Tridiagonal(-c .* H.ev, 1 .- c .* H.dv, -c .* H.ev)
        ψ = Ap \ (Am * ψ)
        (ψh === nothing && j * δ >= thold) && (ψh = copy(ψ))
    end
    return ψh, ψ, g, thold
end

"1 − (ground-state population) and ⟨n⟩ ≈ (⟨H⟩ − E₀)/ω in the instantaneous well."
function excitation(g, trap, l, site, t, ψ, info)
    ψg, E0 = well_ground(g, trap, l, t, minima(trap, l, site, t), info.a)
    p0 = abs2(sum(conj.(ψg) .* ψ) * g.dx)
    Ē = real(sum(conj.(ψ) .* (Hgrid(g, trap, l, t) * ψ)) * g.dx)
    return 1 - p0, (Ē - E0) / info.ω
end

println("| V₀/h (MHz) | x₀ (nm) | T_ramp (µs) | branch | 1 − P₀ at hold | ⟨n⟩ at hold | 1 − P₀ at end | ⟨n⟩ at end |")
println("|---|---|---|---|---|---|---|---|")
results = Dict()
for V0MHz in (1.0, 10.0), Tramp in (10.0, 20.0, 40.0)
    p, info = sr88_gate(; V0 = 2π * V0MHz, Tramp, levels = [Symbol("0"), Symbol("1"), :e, :f], nsave = 11)
    trap = pieces(p)[1]
    for (site, l) in ((1, Symbol("1")), (2, Symbol("0")))
        ψh, ψT, g, th = transport(trap, info, site, l)
        eh, nh = excitation(g, trap, l, site, th, ψh, info)
        eT, nT = excitation(g, trap, l, site, info.T, ψT, info)
        @printf("| %.0f | %.1f | %.0f | atom %d in |%s⟩ | %.1e | %.1e | %.1e | %.1e |\n",
                V0MHz, 1e3info.x0, Tramp, site, l, eh, nh, eT, nT)
        results[(V0MHz, Tramp, site)] = (; ψh, g, info)
    end
end

# relative-coordinate distribution of |1⟩₁ ⊗ |0⟩₂ at the hold (T_ramp = 40 µs) and ⟨J⟩
J(R) = C3_stretched() / sqrt(15) / abs(R)^3
dens(r, xs) = (ρ = abs2.(r.ψh); [ρ[clamp(round(Int, (x - r.g.xs[1]) / r.g.dx) + 1, 1, length(ρ))] for x in xs])
fig = Figure(size = (900, 640))
for (row, V0MHz) in enumerate((1.0, 10.0))
    r1, r2 = results[(V0MHz, 40.0, 1)], results[(V0MHz, 40.0, 2)]
    xs = range(0.30, 0.76, length = 461); dx = step(xs)        # 1 nm
    ρ1, ρ2 = dens(r1, xs), dens(r2, xs)
    ρ1 ./= sum(ρ1) * dx; ρ2 ./= sum(ρ2) * dx
    Rs = Float64[]; ws = Float64[]
    for (i, x1) in enumerate(xs), (j, x2) in enumerate(xs)
        w = ρ1[i] * ρ2[j] * dx^2
        w > 1e-14 || continue
        push!(Rs, x2 - x1); push!(ws, w)
    end
    keep = abs.(Rs) .> 0.010                     # exclude |R| < 10 nm (contact region)
    Jmean = sum(ws[keep] .* J.(Rs[keep])) / sum(ws[keep])
    μR = sum(ws .* Rs); σR = sqrt(sum(ws .* (Rs .- μR) .^ 2))
    @printf("\nV₀/h = %.0f MHz (x₀ = %.1f nm), at the hold: ⟨R⟩ = %.1f nm, σ_R = %.1f nm, P(R < 20 nm) = %.3f, P(R < 0) = %.1e\n",
            V0MHz, 1e3r1.info.x0, 1e3μR, 1e3σR, sum(ws[Rs .< 0.02]), sum(ws[Rs .< 0]))
    @printf("  J(⟨R⟩)/2π = %.2f MHz (classical);  ⟨J⟩/2π over the packets (|R| > 10 nm) = %.2f MHz\n",
            J(μR) / 2π, Jmean / 2π)
    ax = Axis(fig[row, 1]; xlabel = "x (µm)", ylabel = "|χ(x)|² at the hold",
              title = "V₀/h = $(Int(V0MHz)) MHz: atom 1 in |1⟩, atom 2 in |0⟩")
    lines!(ax, xs, ρ1; label = "atom 1, |1⟩"); lines!(ax, xs, ρ2; label = "atom 2, |0⟩")
    axislegend(ax; position = :lt)
    ax2 = Axis(fig[row, 2]; xlabel = "R = x₂ − x₁ (nm)", ylabel = "P(R) (1/nm)", title = "relative distance")
    edges = range(-20, 140, length = 81)
    P = zeros(length(edges) - 1)
    for (R, w) in zip(1e3 .* Rs, ws)
        k = searchsortedlast(edges, R); 1 <= k <= length(P) && (P[k] += w)
    end
    barplot!(ax2, (edges[1:end-1] .+ edges[2:end]) ./ 2, P ./ step(edges); gap = 0)
    vlines!(ax2, [50.0]; color = :red, linestyle = :dash)
end
save(img("packets_hold.png"), fig)
println("figure written: packets_hold.png")

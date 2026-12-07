module SrToolsMakieExt

# Plotting for SrTools. Loaded automatically when a Makie backend (CairoMakie, GLMakie,
# WGLMakie) is loaded together with SrTools. Everything here reads a Trajectory through
# the observer interface only, so it works for every layer and every Hamiltonian.

using SrTools
using SrTools: site_population, _scene_levels
using Makie
using LinearAlgebra

const COLORS = Makie.wong_colors()
_color(i) = COLORS[mod1(i, length(COLORS))]

# Scene layout (schematic, arbitrary units on y):
#   y ∈ [0, 1]  trap potentials, normalised
#   y ≈ 0.08    atoms (dots or wavepackets)
#   y ≈ 1.25    interaction arrows
const Y_ATOM = 0.08
const Y_ARROW = 1.25

# ---------------------------------------------------------------- pieces draw themselves

function SrTools.draw!(ax, piece::AbstractPiece, ctx::SceneContext)
    @warn "no draw! method for $(typeof(piece)); it is left out of the scene" maxlog = 1
end

SrTools.draw!(ax, ::KineticEnergy, ctx::SceneContext) = nothing
SrTools.draw!(ax, ::LevelShifts, ctx::SceneContext) = nothing
SrTools.draw!(ax, ::AbstractLoss, ctx::SceneContext) = nothing   # losses are not drawn

"Trap: potential V_m(x, t) for each level as a curve (sinusoidal for lin-θ-lin), minima marked."
function SrTools.draw!(ax, trap::AbstractTrap, ctx::SceneContext)
    xs = ctx.xs
    # only the levels this layer keeps, in the same order (and colours) as the atoms
    shown = Set(last.(collect(keys(ctx.positions))))
    lv = [m for m in trap_levels(trap) if m in shown]
    isempty(lv) && return nothing
    curves = [[real(potential(trap, m, x, ctx.t)) for x in xs] for m in lv]
    lo = minimum(minimum.(curves)); hi = maximum(maximum.(curves))
    scale = hi > lo ? hi - lo : 1.0
    for (i, (m, V)) in enumerate(zip(lv, curves))
        # qubit levels solid; extra levels dashed so a level sharing a lattice stays visible
        lines!(ax, xs, (V .- lo) ./ scale; color = _color(i), linewidth = i <= 2 ? 2.5 : 1.5,
               linestyle = i <= 2 ? :solid : :dash, label = "V_$(m)")
        for s in 1:ctx.protocol.nsites
            x0 = minima(trap, m, s, ctx.t)
            vlines!(ax, [x0]; color = (_color(i), 0.25), linestyle = :dot)
        end
    end
end

"Pinned trap: no potential, so draw a pin (vertical tick) at each atom's chosen point per level."
function SrTools.draw!(ax, trap::PinnedTrapLossless, ctx::SceneContext)
    for (i, m) in enumerate(trap_levels(trap)), s in 1:ctx.protocol.nsites
        haskey(trap.pins, (s, m)) || continue
        x0 = minima(trap, m, s, ctx.t)
        lines!(ax, [x0, x0], [0.0, 0.6]; color = (_color(i), 0.6), linewidth = 2)
        scatter!(ax, [x0], [0.6]; color = _color(i), marker = :dtriangle, markersize = 10)
    end
end

"Laser: a beam across the atoms, opacity ∝ |Ω₀(t)|/max|Ω₀|, arrow along k, Δ in the label."
function SrTools.draw!(ax, laser::AbstractLaser, ctx::SceneContext)
    Ωmax = maximum(abs(rabi(laser, t)) for t in ctx.protocol.tsave)
    a = Ωmax > 0 ? abs(rabi(laser, ctx.t)) / Ωmax : 0.0
    a > 1e-3 || return nothing
    xs = ctx.xs
    band!(ax, xs, fill(0.0, length(xs)), fill(1.0, length(xs)); color = (:purple, 0.25a))
    k = wavevector(laser)
    if k != 0
        x0 = xs[1] + 0.05 * (xs[end] - xs[1]); dx = 0.1 * (xs[end] - xs[1]) * sign(k)
        arrows!(ax, [x0], [0.9], [dx], [0.0]; color = (:purple, max(a, 0.3)))
    end
    text!(ax, xs[1], 1.02; text = "Ω/Ωmax = $(round(a, digits = 2)), Δ = $(round(detuning(laser, ctx.t), sigdigits = 3))",
          fontsize = 10, color = :purple)
end

"""
Interaction: a force arrow on each atom, length ∝ |V| (so ∝ 1/R³ for a dipole), full length
`ARROW_LMAX` at |V| = `ctx.vref` (the largest |V| of the trajectory). Attraction: the arrows
point at each other and end on the atoms; repulsion: they start on the atoms and point apart.
"""
const ARROW_LMAX = 0.2
function SrTools.draw!(ax, int::AbstractInteraction, ctx::SceneContext)
    for (a, b) in interacting_levels(int)
        p = get(ctx.populations, config_label(a, b), 0.0)
        p > 1e-3 || continue
        haskey(ctx.positions, (1, a)) && haskey(ctx.positions, (2, b)) || continue
        R1 = ctx.positions[(1, a)]; R2 = ctx.positions[(2, b)]
        V = real(interaction_energy(int, (a, b), R1, R2))
        dir = sign(R2 - R1 + eps())                # unit vector from atom 1 to atom 2
        ℓ = isnan(ctx.vref) ? 0.15 * abs(R2 - R1) : ARROW_LMAX * min(abs(V) / ctx.vref, 1.5)
        ℓ > 1e-4 || continue
        if V > 0   # repulsive: start on the atoms, point apart
            xs, us = [R1, R2], [-dir * ℓ, dir * ℓ]
        else       # attractive: point at each other, tips on the atoms
            xs, us = [R1 - dir * ℓ, R2 + dir * ℓ], [dir * ℓ, -dir * ℓ]
        end
        arrows!(ax, xs, [Y_ARROW, Y_ARROW], us, [0.0, 0.0];
                color = (:red, p), linewidth = 1 + 3p)
        text!(ax, (R1 + R2) / 2, Y_ARROW + 0.08; text = "V_dd = $(round(V, sigdigits = 3))",
              align = (:center, :bottom), fontsize = 10, color = (:red, max(p, 0.3)))
    end
    # off-diagonal (exchange) terms: a purple link between the two atoms, opacity ∝
    # population of the configurations it connects, labelled with |⟨to|V̂|from⟩|
    for (from, to) in interaction_couplings(int)
        p = get(ctx.populations, config_label(from...), 0.0) + get(ctx.populations, config_label(to...), 0.0)
        p > 1e-3 || continue
        all(haskey(ctx.positions, (s, from[s])) for s in 1:2) || continue
        R1, R2 = ctx.positions[(1, from[1])], ctx.positions[(2, from[2])]
        J = abs(coupling_energy(int, from, to, R1, R2))
        y = Y_ARROW - 0.2
        lines!(ax, [R1, R2], [y, y]; color = (:purple, min(1.0, p)), linewidth = 1 + 3min(1.0, p),
               linestyle = :dash)
        text!(ax, (R1 + R2) / 2, y - 0.03; text = "|J| = $(round(J, sigdigits = 3))",
              align = (:center, :top), fontsize = 9, color = (:purple, max(min(1.0, p), 0.3)))
    end
end

# ---------------------------------------------------------------- atoms (drawn by the rep)

function _draw_atoms!(ax, ctx::SceneContext, lv)
    for (i, m) in enumerate(lv), s in 1:ctx.protocol.nsites
        p = site_population(ctx, s, m)
        p > 1e-3 || continue
        if ctx.densities === nothing
            scatter!(ax, [ctx.positions[(s, m)]], [Y_ATOM]; color = (_color(i), p),
                     markersize = 10 + 14p, strokewidth = 1, strokecolor = _color(i))
        else
            ρ = ctx.densities[(s, m)]
            mx = maximum(ρ); mx > 0 || continue
            band!(ax, ctx.xs, fill(0.0, length(ρ)), 0.3 .* p .* ρ ./ mx; color = (_color(i), 0.5))
        end
    end
end

function _draw_scene!(ax, traj::Trajectory, t, input; xs = nothing, vref = interaction_vref(traj))
    ctx = scene_context(traj, t; input, xs, vref)
    lv = _scene_levels(traj.protocol, traj.layer)
    for pc in sort(pieces(traj.protocol); by = zorder)
        SrTools.draw!(ax, pc, ctx)
    end
    _draw_atoms!(ax, ctx, lv)
    ylims!(ax, -0.1, 1.5)
    xlims!(ax, ctx.xs[1] - 0.05 * (ctx.xs[end] - ctx.xs[1]), ctx.xs[end] + 0.05 * (ctx.xs[end] - ctx.xs[1]))
    ax.title = "|$(COMPUTATIONAL_INPUTS[input])⟩  t = $(round(ctx.t, sigdigits = 4))"
    return ctx
end

_inputs(input) = input === :all ? (1:4) : (input:input)

function SrTools.draw_scene(traj::Trajectory, t::Real; input = :all, xs = nothing)
    ins = _inputs(input)
    fig = Figure(size = length(ins) == 4 ? (1000, 700) : (600, 380))
    for (j, k) in enumerate(ins)
        ax = Axis(fig[fldmod1(j, 2)...]; xlabel = "x", yticksvisible = false,
                  yticklabelsvisible = false)
        _draw_scene!(ax, traj, t, k; xs)
        if j == 1   # legend for the level colours (trap curves carry the labels)
            try
                axislegend(ax; position = :rt, labelsize = 9, framevisible = false)
            catch
            end
        end
    end
    return fig
end

"""
    animate_scene(traj, filename; input = :all, fps = 30, every = 1, xs = nothing)

`draw_scene` over the saved times (every `every`-th one), written to `filename`
(.mp4, .gif, .mkv, .webm). The x-range is fixed from the first frame (or `xs`) so the
picture does not jump between frames.
"""
function SrTools.animate_scene(traj::Trajectory, filename::AbstractString; input = :all, fps = 30,
                               every::Int = 1, xs = nothing)
    ins = _inputs(input)
    vref = interaction_vref(traj)       # one arrow scale for the whole movie
    xs === nothing && (xs = scene_context(traj, traj.t[1]; input = first(ins), vref).xs)
    fig = Figure(size = length(ins) == 4 ? (1000, 720) : (600, 400))
    Label(fig[0, 1:min(2, length(ins))], "layer: $(traj.layer.name)"; fontsize = 16, font = :bold)
    axs = [Axis(fig[fldmod1(j, 2)...]; xlabel = "x", yticksvisible = false,
                yticklabelsvisible = false) for j in eachindex(ins)]
    record(fig, filename, traj.t[1:every:end]; framerate = fps) do t
        for (j, (ax, k)) in enumerate(zip(axs, ins))
            empty!(ax)
            _draw_scene!(ax, traj, t, k; xs, vref)
            if j == 1
                try
                    axislegend(ax; position = :rt, labelsize = 9, framevisible = false)
                catch
                end
            end
        end
    end
    return filename
end

# ---------------------------------------------------------------- time traces

_aslist(x::Trajectory) = [x]
_aslist(x::AbstractVector) = x
const STYLES = [:solid, :dash, :dot, :dashdot]

function SrTools.plot_populations(trajs)
    trajs = _aslist(trajs)
    fig = Figure(size = (1200, 700))
    axs = []
    for k in 1:4
        ax = Axis(fig[fldmod1(k, 2)...]; title = "input |$(COMPUTATIONAL_INPUTS[k])⟩",
                  xlabel = "t", ylabel = "population")
        for (j, tr) in enumerate(trajs)
            rep, layer = tr.layer.motion, tr.layer
            pops = [internal_populations(rep, layer, tr.protocol, ψ, t) for (ψ, t) in zip(tr.states[k], tr.t)]
            labels = sort(unique(vcat(collect.(keys.(pops))...)))
            for (i, lab) in enumerate(labels)
                lines!(ax, tr.t, [get(p, lab, 0.0) for p in pops]; color = _color(i),
                       linestyle = STYLES[mod1(j, 4)], label = "$(lab) ($(layer.name))")
            end
            leak = [1 - sum(abs2(amplitude(rep, layer, tr.protocol, ψ, t, q)) for q in 1:4) for (ψ, t) in zip(tr.states[k], tr.t)]
            lines!(ax, tr.t, leak; color = :black, linestyle = STYLES[mod1(j, 4)],
                   label = "leakage ($(layer.name))")
        end
        push!(axs, ax)
    end
    Legend(fig[1:2, 3], axs[1]; labelsize = 9, framevisible = false)
    return fig
end

function SrTools.plot_phases(trajs)
    trajs = _aslist(trajs)
    fig = Figure(size = (900, 650))
    ax1 = Axis(fig[1, 1]; xlabel = "t", ylabel = "arg⟨ab|ψ_ab(t)⟩")
    ax2 = Axis(fig[2, 1]; xlabel = "t", ylabel = "φ_c(t)")
    for (j, tr) in enumerate(trajs)
        rep, layer = tr.layer.motion, tr.layer
        φ = [_unwrap([angle(amplitude(rep, layer, tr.protocol, ψ, t, k)) for (ψ, t) in zip(tr.states[k], tr.t)]) for k in 1:4]
        for k in 1:4
            lines!(ax1, tr.t, φ[k]; color = _color(k), linestyle = STYLES[mod1(j, 4)],
                   label = "|$(COMPUTATIONAL_INPUTS[k])⟩ ($(layer.name))")
        end
        lines!(ax2, tr.t, φ[1] .- φ[2] .- φ[3] .+ φ[4]; linestyle = STYLES[mod1(j, 4)],
               label = string(layer.name))
    end
    hlines!(ax2, [π]; color = :gray, linestyle = :dash)
    axislegend(ax1; labelsize = 9); axislegend(ax2; labelsize = 9)
    return fig
end

function _unwrap(φ)
    out = copy(φ)
    for i in 2:length(out)
        d = out[i] - out[i-1]
        out[i] -= 2π * round(d / 2π)
    end
    return out
end

function SrTools.plot_motion(tr::Trajectory; input::Int = 1, xs = nothing)
    rep, layer, p = tr.layer.motion, tr.layer, tr.protocol
    lv = _scene_levels(p, layer)
    fig = Figure(size = (800, 450))
    ax = Axis(fig[1, 1]; xlabel = "x", ylabel = "t", title = "motion, input |$(COMPUTATIONAL_INPUTS[input])⟩")
    if rep isa ClassicalBO
        for (i, m) in enumerate(lv), s in 1:p.nsites
            lines!(ax, [mean_position(rep, layer, p, ψ, t, s, m) for (ψ, t) in zip(tr.states[input], tr.t)], tr.t;
                   color = _color(i), label = "site $s, $m")
        end
        axislegend(ax; labelsize = 9)
    else
        ctx0 = scene_context(tr, tr.t[1]; input, xs)
        X = ctx0.xs
        ρ = [sum(motional_density(rep, layer, p, ψ, t, s, m, X) for s in 1:p.nsites for m in lv)
             for (ψ, t) in zip(tr.states[input], tr.t)]
        heatmap!(ax, X, tr.t, reduce(hcat, ρ))
    end
    traps = [x for x in pieces(p) if x isa AbstractTrap]
    for trap in traps, (i, m) in enumerate(trap_levels(trap)), s in 1:p.nsites
        lines!(ax, [minima(trap, m, s, t) for t in tr.t], tr.t; color = (_color(i), 0.4),
               linestyle = :dash)
    end
    return fig
end

function SrTools.plot_map(r::GateResult)
    r.kind == :block || error("plot_map needs a 4×4 block result")
    fig = Figure(size = (1100, 360))
    labs = (1:4, collect(COMPUTATIONAL_INPUTS))
    for (j, (data, title, cr)) in enumerate(((abs.(r.M), "|M_jk|  ($(r.layer))", (0, 1)),
                                             (angle.(r.M), "arg M_jk", (-π, π)),
                                             (angle.(CZ), "arg CZ (ideal)", (-π, π))))
        ax = Axis(fig[1, 2j-1]; title, xticks = labs, yticks = labs, yreversed = true,
                  xlabel = "input", ylabel = "output")
        hm = heatmap!(ax, 1:4, 1:4, permutedims(data); colorrange = cr,
                      colormap = j == 1 ? :viridis : :twilight)
        Colorbar(fig[1, 2j], hm)
    end
    return fig
end

# ---------------------------------------------------------------- gate companion

"Everything `draw_gate` needs that does not change from frame to frame."
function _gate_data(traj, ref)
    gp = ref isa Trajectory ? SrTools.gate_phases(traj, ref) : ref   # or precomputed gate_phases
    layer, p = traj.layer, traj.protocol
    bright = Vector{Any}(nothing, 4); tb = zeros(4)
    for k in 1:4
        best = 0.0
        for (i, t) in enumerate(traj.t)
            v = SrTools.two_level_view(layer, p, k, t)
            if v.Ω > best
                best = v.Ω; bright[k] = v.bright; tb[k] = t
            end
        end
    end
    bl = [bright[k] === nothing ? fill((0.0, 0.0, 1.0), length(traj.t)) :
          [SrTools.bloch_vector(traj, k, i, bright[k]) for i in eachindex(traj.t)] for k in 1:4]
    Ωmax = maximum(SrTools.two_level_view(layer, p, k, tb[k]).Ω for k in 1:4)
    return (; gp, bright, bl, Ωmax)
end

function _bright_label(view, b)
    b === nothing && return "—"
    i = sortperm(abs2.(b); rev = true)
    parts = ["$(round(abs(b[j]), digits = 2))|$(view.labels[j])⟩" for j in i[1:min(2, count(x -> abs2(x) > 0.01, b))]]
    return join(parts, " + ")
end

function _bloch!(ax, bl, i, lab_top, lab_bot)
    θs = range(0, 2π, length = 73)
    for (a, b) in ((cos.(θs), sin.(θs)), )
        lines!(ax, a, b, zeros(length(θs)); color = (:gray, 0.4))
        lines!(ax, a, zeros(length(θs)), b; color = (:gray, 0.4))
        lines!(ax, zeros(length(θs)), a, b; color = (:gray, 0.25))
    end
    for (u, v, w) in (([-1, 1], [0, 0], [0, 0]), ([0, 0], [-1, 1], [0, 0]), ([0, 0], [0, 0], [-1, 1]))
        lines!(ax, u, v, w; color = (:gray, 0.4), linestyle = :dash)
    end
    tr = bl[1:i]
    lines!(ax, first.(tr), getindex.(tr, 2), last.(tr); color = (:purple, 0.6), linewidth = 2)
    x, y, z = bl[i]
    lines!(ax, [0, x], [0, y], [0, z]; color = :black, linewidth = 3)
    scatter!(ax, [x], [y], [z]; color = :black, markersize = 10)
    text!(ax, 0, 0, 1.25; text = lab_top, align = (:center, :bottom), fontsize = 11)
    text!(ax, 0, 0, -1.3; text = lab_bot, align = (:center, :top), fontsize = 10)
    limits!(ax, -1.2, 1.2, -1.2, 1.2, -1.4, 1.4)
    hidedecorations!(ax); hidespines!(ax)
    return sqrt(x^2 + y^2 + z^2)
end

function _levels!(ax, view, Ωmax, es, unit)
    lab = isempty(unit) ? "" : " $unit"
    f(x) = round(x, sigdigits = 3)
    # everything in display units (energy × es); |k⟩ on the left at 0, laser on the right at 0
    lv = [(; Δ = l.Δ * es, l.w, l.main) for l in view.levels if l.w > 0.01]
    span = max(maximum((abs(l.Δ) for l in lv); init = 0.0), Ωmax * es) * 1.3
    # merge levels closer than 3 % of the span (e.g. symmetric / antisymmetric pairs)
    merged = NamedTuple[]
    for l in sort(lv; by = l -> l.Δ)
        if !isempty(merged) && abs(l.Δ - merged[end].Δ) < 0.03span
            m = merged[end]
            merged[end] = (; Δ = (m.Δ * m.w + l.Δ * l.w) / (m.w + l.w), w = m.w + l.w,
                             main = m.w >= l.w ? m.main : l.main, n = m.n + 1)
        else
            push!(merged, (; l..., n = 1))
        end
    end
    lines!(ax, [0.05, 0.4], [0.0, 0.0]; color = :black, linewidth = 3)
    text!(ax, 0.05, 0.0; text = "|$(view.k_label)⟩", align = (:left, :bottom), fontsize = 11)
    lines!(ax, [0.45, 1.0], [0.0, 0.0]; color = (:purple, 0.35), linestyle = :dash)
    text!(ax, 0.98, 0.0; text = "laser", align = (:right, :top), fontsize = 9, color = :purple)
    for l in merged
        lines!(ax, [0.55, 0.95], [l.Δ, l.Δ]; color = (:darkorange, 0.3 + 0.7min(l.w, 1)), linewidth = 1 + 5l.w)
        txt = "|$(l.main)⟩$(l.n > 1 ? " (+$(l.n - 1))" : "")  Δ=$(f(l.Δ))$lab  w=$(round(l.w, digits = 2))"
        text!(ax, 0.55, l.Δ; text = txt, align = (:left, :bottom), fontsize = 8, color = :darkorange)
    end
    view.Ω > 0 && arrows!(ax, [0.4], [0.0], [0.15], [0.0]; color = :purple, linewidth = 1 + 3view.Ω / Ωmax)
    text!(ax, 0.05, -0.92span; text = "Ω = $(f(view.Ω * es))$lab", align = (:left, :bottom), fontsize = 10,
          color = :purple)
    xlims!(ax, 0, 1); ylims!(ax, -span, span)
    ax.ylabel = "E − E_k" * (isempty(unit) ? "" : " ($unit)")
    hidexdecorations!(ax)
end

function _gate_frame!(fig, traj, data, i; es, unit, xs)
    t = traj.t[i]; gp = data.gp
    for k in 1:4
        ax = Axis(fig[1, k]; yticksvisible = false, yticklabelsvisible = false, xlabel = "x")
        _draw_scene!(ax, traj, t, k; xs)
        axb = Axis3(fig[2, k]; aspect = :data, azimuth = 0.3π, elevation = 0.12π, protrusions = 0)
        b = data.bright[k]
        v = SrTools.two_level_view(traj.layer, traj.protocol, k, t; bright = b)
        r = _bloch!(axb, data.bl[k], i, "|$(COMPUTATIONAL_INPUTS[k])⟩", _bright_label(v, b))
        φ = gp.φ[k, i]
        axb.title = "φ = $(round(mod(φ + π, 2π) - π, digits = 2))  |r| = $(round(r, digits = 3))"
        axl = Axis(fig[3, k])
        _levels!(axl, merge(v, (; k_label = COMPUTATIONAL_INPUTS[k])), data.Ωmax, es, unit)
    end
    axp = Axis(fig[4, 1:4]; xlabel = "saved time (pulse stretched): t = $(round(t, sigdigits = 4))",
               ylabel = "phase (rad)")
    idx = eachindex(traj.t)
    for k in 1:4
        lines!(axp, idx, gp.φ[k, :]; color = (_color(k), 0.25))
        lines!(axp, idx[1:i], gp.φ[k, 1:i]; color = _color(k), label = "φ_$(COMPUTATIONAL_INPUTS[k])")
    end
    lines!(axp, idx[1:i], gp.φc[1:i]; color = :black, linewidth = 3, label = "φ_c")
    hlines!(axp, [-π, π]; color = :gray, linestyle = :dash)
    vlines!(axp, [i]; color = :gray)
    nt = length(traj.t)
    ticks = round.(Int, range(1, nt, length = 7))
    axp.xticks = (ticks, [string(round(traj.t[j], sigdigits = 4)) for j in ticks])
    axislegend(axp; position = :lt, nbanks = 5, labelsize = 10, framevisible = false)
    lo, hi = extrema(vcat(vec(gp.φ), gp.φc, [-π, π]))
    ylims!(axp, lo - 0.5, hi + 0.5)
    Label(fig[0, 1:4], "layer: $(traj.layer.name)   (Bloch: |k⟩ ↔ laser-coupled state;  levels: dressed by traps, shifts and interactions)";
          fontsize = 14, font = :bold)
    rowsize!(fig.layout, 1, Relative(0.22)); rowsize!(fig.layout, 2, Relative(0.26))
    rowsize!(fig.layout, 3, Relative(0.26))
    return fig
end

function SrTools.draw_gate(traj::Trajectory, ref, t::Real; energy_scale = 1.0,
                           energy_unit = "", xs = nothing, data = nothing)
    data === nothing && (data = _gate_data(traj, ref))
    i = argmin(abs.(traj.t .- t))
    xs === nothing && (xs = scene_context(traj, traj.t[1]).xs)
    fig = Figure(size = (1600, 1250))
    return _gate_frame!(fig, traj, data, i; es = energy_scale, unit = energy_unit, xs)
end

function SrTools.animate_gate(traj::Trajectory, ref, filename::AbstractString; fps = 20,
                              every::Int = 1, energy_scale = 1.0, energy_unit = "", xs = nothing)
    data = _gate_data(traj, ref)
    xs === nothing && (xs = scene_context(traj, traj.t[1]).xs)
    fig = Figure(size = (1600, 1250))
    record(fig, filename, 1:every:length(traj.t); framerate = fps) do i
        empty!(fig)
        _gate_frame!(fig, traj, data, i; es = energy_scale, unit = energy_unit, xs)
    end
    return filename
end

end # module

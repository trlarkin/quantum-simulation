# Drawing the system at time t. Every piece defines how it is drawn (`draw!`), so
# `draw_scene` never needs to know which pieces exist. The plotting itself lives in the
# Makie extension (`ext/SrToolsMakieExt.jl`), loaded automatically by `using CairoMakie`
# (or GLMakie / WGLMakie) next to `using SrTools`.

"""
    SceneContext

What every piece is told when it draws itself at time `t`, independent of the layer:

- `positions[(site, level)]`: R_m(t) (classical) or ⟨R̂⟩ (quantum).
- `populations`: two-atom internal populations, e.g. `"g0g1" => 0.5` (`config_label`).
- `levels`: the layer's internal levels.
- `densities[(site, level)]`: |χ(x)|² on `xs` for quantum reps, `nothing` for classical.
- `vref`: the interaction energy |V| drawn as a full-length force arrow, so arrow length
  ∝ |V| (∝ 1/R³ for a dipole) on one fixed scale for a whole animation. `NaN`: chosen
  from the trajectory (`interaction_vref`).
"""
struct SceneContext
    t::Float64
    input::Int
    positions::Dict{Tuple{Int,Symbol}, Float64}
    populations::Dict{String, Float64}
    densities::Union{Nothing, Dict{Tuple{Int,Symbol}, Vector{Float64}}}
    xs::Vector{Float64}
    protocol::GateProtocol
    levels::Vector{Symbol}
    vref::Float64
end
SceneContext(t, input, pos, pops, dens, xs, p, lv) = SceneContext(t, input, pos, pops, dens, xs, p, lv, NaN)

# levels to show: those the layer keeps (and, if there is a trap, that it distinguishes)
_scene_levels(p::GateProtocol, layer::Layer) = begin
    traps = [x for x in pieces(p) if x isa AbstractTrap]
    lv = levels(layer.internal)
    isempty(traps) ? lv : [m for m in unique(vcat(trap_levels.(traps)...)) if m in lv]
end

"""
    scene_context(traj, t; input = 1, xs = nothing, npoints = 400, vref = interaction_vref(traj))

Build the `SceneContext` for computational input `input ∈ 1:4` at the saved time
closest to `t`, using only the observer functions of the layer's motional rep.
"""
function scene_context(traj::Trajectory, t::Real; input::Int = 1, xs = nothing, npoints::Int = 400,
                       vref::Real = interaction_vref(traj))
    i = argmin(abs.(traj.t .- t))
    layer, rep, p = traj.layer, traj.layer.motion, traj.protocol
    ψ = traj.states[input][i]
    lv = _scene_levels(p, layer)
    pos = Dict{Tuple{Int,Symbol},Float64}((s, m) => mean_position(rep, layer, p, ψ, traj.t[i], s, m)
                                          for s in 1:p.nsites for m in lv)
    if xs === nothing
        lo, hi = extrema(values(pos))
        pad = max(hi - lo, 1.0) * 0.5
        xs = range(lo - pad, hi + pad, length = npoints)
    end
    xs = collect(Float64, xs)
    dens = rep isa ClassicalBO ? nothing :
        Dict{Tuple{Int,Symbol},Vector{Float64}}((s, m) => motional_density(rep, layer, p, ψ, traj.t[i], s, m, xs)
                                                for s in 1:p.nsites for m in lv)
    pops = internal_populations(rep, layer, p, ψ, traj.t[i])
    return SceneContext(traj.t[i], input, pos, pops, dens, xs, p, levels(layer.internal), Float64(vref))
end

"""
    interaction_vref(traj)

Largest diagonal interaction energy |V(R₁, R₂)| of the protocol over the saved times, with
the atoms at their trap minima: the scale of the force arrows in `draw_scene` /
`animate_scene` (an arrow is full length at |V| = vref). `NaN` without a trap.
"""
function interaction_vref(traj::Trajectory)
    p = traj.protocol
    traps = [x for x in pieces(p) if x isa AbstractTrap]
    isempty(traps) && return NaN
    trap = first(traps)
    tl = trap_levels(trap)
    v = 0.0
    for int in pieces(p), t in traj.t
        int isa AbstractInteraction || continue
        for (a, b) in interacting_levels(int)
            (a in tl && b in tl) || continue
            v = max(v, abs(real(interaction_energy(int, (a, b), minima(trap, a, 1, t), minima(trap, b, 2, t)))))
        end
    end
    return v > 0 ? v : NaN
end

"""
    site_population(ctx, site, level)

Population of `site` being in `level`, summed over the other atom.
"""
function site_population(ctx::SceneContext, site::Int, level::Symbol)
    return sum((v for (k, v) in ctx.populations if config_levels(k, ctx.levels)[site] == level); init = 0.0)
end

"""
    draw!(ax, piece, ctx::SceneContext)

Draw `piece` into a Makie axis. Part of the `AbstractPiece` interface: every new piece
type should define it. Defaults (Makie extension): trap → potential curves per level,
laser → beam with opacity ∝ |Ω(t)|, interaction → force arrows of length ∝ |V| on the
fixed scale `ctx.vref` (pointing apart = repulsive, together = attractive), kinetic energy → nothing. Without a method a warning is shown.
"""
function draw! end

"Stacking order in a scene (lower is drawn first)."
zorder(::AbstractPiece) = 0
zorder(::AbstractLaser) = -10
zorder(::AbstractTrap) = 0
zorder(::AbstractInteraction) = 10

"""
    draw_scene(traj, t; input = :all, xs = nothing) -> Figure

Snapshot of the system at time `t`: the atoms (drawn by the motional rep) plus every
piece's own `draw!`. `input = :all` gives a 2×2 grid over |00⟩, |01⟩, |10⟩, |11⟩.
`xs` fixes the x range (and the points where quantum densities are evaluated).
Needs a Makie backend loaded.
"""
function draw_scene end

"`animate_scene(traj, filename; input = :all, fps = 30)`: `draw_scene` over all saved times."
function animate_scene end

"`plot_populations(traj or [trajs...])`: 2×2 panels, internal populations vs t per input, plus leakage."
function plot_populations end

"`plot_phases(traj or [trajs...])`: arg⟨ab|ψ_ab(t)⟩ per input and the running conditional phase φ_c(t)."
function plot_phases end

"`plot_motion(traj; input = 1)`: x–t picture of each branch (paths for classical, density heatmap for quantum)."
function plot_motion end

"`plot_map(result)`: heatmaps of |M_jk| and arg M_jk next to ideal CZ."
function plot_map end

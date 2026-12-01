# Optional: give a custom piece its own look in `draw_scene`. Load after a Makie backend.
# Here the ManifoldLaser keeps the default beam drawing and adds a label listing the
# transitions it drives.
using SrTools, CairoMakie

function SrTools.draw!(ax, l::ManifoldLaser, ctx::SceneContext)
    # 1. reuse the default drawing for any AbstractLaser (beam, k arrow, Ω and Δ label)
    invoke(SrTools.draw!, Tuple{Any, AbstractLaser, SceneContext}, ax, l, ctx)
    # 2. add our own annotation
    abs(rabi(l, ctx.t)) > 1e-3 || return nothing
    txt = join(["$(g)→$(e) (w=$(w))" for (g, e, w) in couplings(l)], ", ")
    text!(ax, ctx.xs[end], 1.02; text = txt, align = (:right, :bottom), fontsize = 10, color = :purple)
end

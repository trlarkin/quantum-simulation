# Figures and animation for the phase and echo analysis. Reads the CSVs written by speed_limit_grape.jl.
include("phase_echo_common.jl")
using CairoMakie

const OUT = joinpath(@__DIR__, "..", "graphics", "phase_echo")
const BLUE, ORANGE, AQUA, VIOLET = "#257de0", "#f47230", "#00b894", "#6a4ce2"
const INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
set_theme!(Theme(fontsize=16, textcolor=INK, figure_padding=20,
    Axis=(xgridcolor=GRID, ygridcolor=GRID, topspinevisible=false, rightspinevisible=false,
          xticklabelcolor=INK2, yticklabelcolor=INK2, titlealign=:left, titlefont=:regular, titlesize=17),
    Legend=(framevisible=false,), Lines=(linewidth=2,)))
savefig(name, fig) = save(joinpath(OUT, name), fig, px_per_unit=2)

const T = 1.0
const Ω₁, Δ₁ = controls(CURRENT_PULSE, T)
const Ω₂, Δ₂ = controls(ROBUST_PULSE, T)
const ΩPK = 2π*CURRENT_PULSE[1]

function speed_limit_figure()
    d = readdlm(joinpath(OUT, "speed_limit.csv"), ',', Float64; skipstart=1)
    fig = Figure(size=(860, 720))
    ticks = ([0.4, 0.7, 1, 2, 4, 10, 30], string.([0.4, 0.7, 1, 2, 4, 10, 30]))
    ax = Axis(fig[1, 1], xscale=log10, xticks=ticks, ylabel="Minimum CZ time  T Ω", title="The fastest CZ is near V ≈ 1.15 Ω")
    hlines!(ax, 7.612, color=INK2, linestyle=:dash, linewidth=1.5)
    text!(ax, 30, 7.7, text="perfect blockade, 7.61", align=(:right, :bottom), color=INK2, fontsize=14)
    scatterlines!(ax, d[:, 1], d[:, 2], color=BLUE, markersize=9)
    ylims!(ax, 6, 12.5)
    ax2 = Axis(fig[2, 1], xscale=log10, xticks=ticks, xlabel="Blockade strength  V / Ω", ylabel="Share of the entangling phase",
               yticks=(0:0.25:1, ["0", "25%", "50%", "75%", "100%"]), title="Geometric share peaks for V between about 1 and 2 Ω (atomic frame)")
    scatter!(ax2, d[:, 1], abs.(d[:, 4]), color=BLUE, markersize=9)
    ylims!(ax2, 0, 1.02)
    savefig("speed_limit.png", fig)
end

function duration_figure()
    Ts = 0.3:0.01:4.0
    b = map(Ts) do t
        Ω, Δ = controls(CURRENT_PULSE, t); phase_budget(Ω, Δ, t; n=2000)
    end
    g(f) = getproperty.(b, f)
    fig = Figure(size=(860, 720))
    ax = Axis(fig[1, 1], ylabel="Population returned", title="Same pulse shape, stretched in time")
    lines!(ax, Ts, 1 .- g(:leak01), color=BLUE, label="|01⟩"); lines!(ax, Ts, 1 .- g(:leak11), color=ORANGE, label="|11⟩")
    vlines!(ax, 1.0, color=INK2, linestyle=:dash, linewidth=1.5); axislegend(ax, position=:rb, orientation=:horizontal)
    ax2 = Axis(fig[2, 1], xlabel="Pulse length T (μs)", ylabel="Entangling phase per pulse (π)", title="Slower pulses gain dynamic phase only (detuning frame)")
    lines!(ax2, Ts, g(:dynamic)./π, color=BLUE, label="dynamic"); lines!(ax2, Ts, g(:geometric)./π, color=ORANGE, label="geometric")
    vlines!(ax2, 1.0, color=INK2, linestyle=:dash, linewidth=1.5)
    text!(ax2, 1.04, 1.7, text="operating point", color=INK2, fontsize=14); axislegend(ax2, position=:lt)
    savefig("phase_vs_duration.png", fig)
end

to = readdlm(joinpath(OUT, "time_optimal_pulses.csv"), ',', Float64; skipstart=1)
cz(ε, δ) = phase_unitary(to[2:end, 1], to[1, 1], ε, δ)
half(ε, δ) = phase_unitary(to[2:end, 2], to[1, 2], ε, δ)
smooth(Ω, Δ) = (ε, δ) -> pulse_unitary(Ω, Δ, T, ε, δ*ΩPK)
twice(f) = (ε, δ) -> (U = f(ε, δ); U*U)
echoed(f) = (ε, δ) -> echo(f(ε, δ))
const GATES = [("Current pulse, no echo", twice(smooth(Ω₁, Δ₁))), ("Current pulse, echo", echoed(smooth(Ω₁, Δ₁))),
               ("Robust pulse, echo", echoed(smooth(Ω₂, Δ₂))), ("Time-optimal CZ, no echo", cz), ("Time-optimal halves, echo", echoed(half))]

function error_figure()
    fig = Figure(size=(1000, 480)); xs = -0.05:0.0025:0.05
    axs = [Axis(fig[1, 1], yscale=log10, xlabel="Amplitude error  δΩ/Ω (%)", ylabel="Infidelity from the error"),
           Axis(fig[1, 2], yscale=log10, xlabel="Detuning error  δ/Ω (%)")]
    for (k, c, ls) in ((1, ORANGE, :solid), (4, INK2, :dash), (5, VIOLET, :dash), (2, BLUE, :solid), (3, AQUA, :solid))
        name, U = GATES[k]; U0 = U(0.0, 0.0)
        for (ax, f) in zip(axs, (x -> U(x, 0.0), x -> U(0.0, x)))
            lines!(ax, 100xs, [abs(x) < 1e-9 ? NaN : max(error_budget(U0, f(x)).total, 1e-9) for x in xs], color=c, linestyle=ls, label=name, linewidth=2.5)
        end
    end
    linkyaxes!(axs...); ylims!(axs[1], 1e-6, 1e-1)
    Legend(fig[2, 1:2], axs[1], orientation=:horizontal, nbanks=2)
    savefig("error_curves.png", fig)
end

function budget_figure()
    fig = Figure(size=(1000, 460)); names = first.(GATES); parts = (:single, :ent, :rest); colors = (ORANGE, BLUE, AQUA)
    for (j, (title, e)) in enumerate((("1% amplitude error", (0.01, 0.0)), ("Detuning error δ = 0.01 Ω", (0.0, 0.01))))
        ax = Axis(fig[1, j], title=title, xlabel="Infidelity (×10⁻³)", yreversed=true, yticks=(1:5, names), ygridvisible=false)
        j == 2 && hideydecorations!(ax)
        for (i, (_, U)) in enumerate(GATES)
            b = error_budget(U(0.0, 0.0), U(e...)); println(names[i], " ", title, " ", b); x = 0.0
            for (p, c) in zip(parts, colors)
                w = 1e3*max(getproperty(b, p), 0)
                w > 0.004 && poly!(ax, Rect(x, i - 0.3, w, 0.6), color=c, strokecolor=:white, strokewidth=1.5); x += w
            end
            text!(ax, x + 0.04, i, text=string(round(1e3b.total, digits=2)), align=(:left, :center), color=INK2, fontsize=14)
        end
        xlims!(ax, 0, 3.1)
    end
    Legend(fig[2, 1:2], [PolyElement(color=c) for c in colors], ["single-atom phase (the echo removes this)", "entangling phase", "population not returned"], orientation=:horizontal)
    savefig("error_budget.png", fig)
end

function pulse_figure()
    ts = 0:0.002:1; fig = Figure(size=(1000, 400))
    for (j, (f, g, l)) in enumerate(((Ω₁, Ω₂, "Ω/2π (MHz)"), (Δ₁, Δ₂, "Δ/2π (MHz)")))
        ax = Axis(fig[1, j], xlabel="t (μs)", ylabel=l)
        lines!(ax, ts, f.(ts)./2π, color=BLUE, label="current"); lines!(ax, ts, g.(ts)./2π, color=AQUA, label="robust")
        ylims!(ax, 0, nothing); j == 2 && axislegend(ax, position=:ct)
    end
    savefig("pulse_shapes.png", fig)
end

"""Phase error of a set of static amplitude errors through UV - gap - UV, without and with the Raman π pulse in the gap."""
function echo_animation()
    εs = -0.05:0.01:0.05; n = 400; gap = 60
    single, ent = Matrix{Float64}(undef, n, length(εs)), Matrix{Float64}(undef, n, length(εs))
    unwrap(v) = (w = copy(v); for i in 2:length(w); w[i] = w[i-1] + wrap(v[i] - v[i-1]); end; w)
    ph(ε) = (r = unwrap(sector(t -> (1 + ε)*Ω₁(t), Δ₁, 1, T; n).φs), q = unwrap(sector(t -> (1 + ε)*Ω₁(t), Δ₁, √2, T; n).φs))
    r0, q0 = ph(0.0)
    for (j, ε) in enumerate(εs)
        r, q = ph(ε); single[:, j] = (q - q0)/2; ent[:, j] = (q - q0) - 2(r - r0)
    end
    chain(a, s) = vcat(a, repeat(a[end:end, :], gap), s*a[end:end, :] .+ a)
    # coefficient of the single-atom Z rotation changes sign under the π pulse; the entangling phase does not
    data = chain(single, 1), chain(ent, 1), (m = chain(single, -1); m[n+1+gap÷2:n+gap, :] .*= -1; m), chain(ent, 1)
    ts = vcat(range(0, 1, n), range(1, 1.15, gap), range(1.15, 2.15, n)); lim = 1.1maximum(abs, data[1])
    cols = cgrad([ORANGE, "#cccccc", BLUE], length(εs), categorical=true)
    k = Observable(2); fig = Figure(size=(1100, 640))
    for (i, m) in enumerate(data)
        row, col = fldmod1(i, 2)
        ax = Axis(fig[row, col], xlabel=row == 2 ? "t (μs)" : "", ylabel=col == 1 ? "Phase error (rad)" : "",
                  title=(row == 1 ? "No echo: " : "With echo: ")*(col == 1 ? "single-atom phase" : "entangling phase"))
        vspan!(ax, 1, 1.15, color=("#999999", 0.18)); row == 2 && text!(ax, 1.075, lim*0.97, text="π", align=(:center, :top), color=INK2)
        for j in eachindex(εs); lines!(ax, @lift(Point2f.(ts[1:$k], m[1:$k, j])), color=cols[j]); end
        xlims!(ax, 0, 2.15); ylims!(ax, -lim, lim)
        ax3 = Axis(fig[row, col, Right()], width=110, height=110, aspect=DataAspect(), halign=:right); hidedecorations!(ax3); hidespines!(ax3)
        lines!(ax3, cos.(0:0.05:2π+0.05), sin.(0:0.05:2π+0.05), color=GRID, linewidth=1.5)
        for j in eachindex(εs); lines!(ax3, @lift([Point2f(0, 0), Point2f(sin(m[$k, j]), cos(m[$k, j]))]), color=cols[j]); end
        limits!(ax3, -1.05, 1.05, -1.05, 1.05)
    end
    Colorbar(fig[1:2, 3], colormap=cols, limits=(-5.5, 5.5), ticks=-5:5:5, label="Amplitude error (%)")
    frames = vcat(round.(Int, range(2, length(ts), 150)), fill(length(ts), 40))
    record(f -> k[] = f, fig, joinpath(OUT, "echo_phase_error.mp4"), frames; framerate=25)
    savefig("echo_phase_error.png", fig)
end

for f in (speed_limit_figure, duration_figure, error_figure, budget_figure, pulse_figure, echo_animation); f(); end

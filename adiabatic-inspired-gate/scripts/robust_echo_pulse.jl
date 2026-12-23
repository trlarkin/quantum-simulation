# Search for a smooth pulse whose echo gate tolerates static Ω and Δ errors, in the spirit of the
# detuning-error-robust cost of arXiv:2404.11860, but with a phase-sensitive fidelity.
# Peak Ω is capped at that of CURRENT_PULSE and T stays at 1 μs, so the comparison is like for like.
include("phase_echo_common.jl")
using Random

const Ω_CAP = CURRENT_PULSE[1]
const ERROR_SIZE = 0.03

function echo_infidelity(p, ε, δ; n=250)
    Ω, Δ = controls(p, 1.0)
    Ωe, Δe = t -> (1 + ε)*Ω(t), t -> Δ(t) + δ
    a, b = sector(Ωe, Δe, 1, 1.0; n).a, sector(Ωe, Δe, √2, 1.0; n).a
    # The echo gate is diag(b, a², a², b) when leakage paths are neglected. CZ needs arg(b/a²) = ±π/2.
    F(s) = (abs2(2b + 2a^2*cis(s*π/2)) + 2abs2(b) + 2abs2(a)^2)/20
    return 1 - max(F(1), F(-1))
end

function cost(p)
    inside = 1 < p[1] <= Ω_CAP && abs(p[2]) <= 1 && 0.02 < p[3] < 0.98 &&
             0.5 < p[4] < 12 && p[5] > -3 && abs(p[6]) <= 1 && 0.02 < p[7] < 0.98
    inside || return 1.0
    δ = ERROR_SIZE*2π*Ω_CAP
    return echo_infidelity(p, 0, 0) +
           (echo_infidelity(p, ERROR_SIZE, 0) + echo_infidelity(p, -ERROR_SIZE, 0) +
            echo_infidelity(p, 0, δ) + echo_infidelity(p, 0, -δ))/2
end

function nelder_mead(f, x0, step; iterations)
    n = length(x0); S = [copy(x0) for _ in 0:n]
    for i in 1:n; S[i+1][i] += step[i]; end
    F = f.(S)
    for _ in 1:iterations
        o = sortperm(F); S, F = S[o], F[o]
        m = sum(S[1:n])/n; r = 2m - S[end]; fr = f(r)
        if fr < F[1]
            e = 3m - 2S[end]; fe = f(e)
            S[end], F[end] = fe < fr ? (e, fe) : (r, fr)
        elseif fr < F[n]
            S[end], F[end] = r, fr
        else
            c = (m + S[end])/2; fc = f(c)
            if fc < F[end]
                S[end], F[end] = c, fc
            else
                for i in 2:n+1; S[i] = (S[1] + S[i])/2; F[i] = f(S[i]); end
            end
        end
    end
    i = argmin(F); return F[i], S[i]
end

Random.seed!(1)
println("current pulse: cost ", cost(CURRENT_PULSE))
best = (Inf, CURRENT_PULSE)
for trial in 1:14
    x0 = trial == 1 ? copy(CURRENT_PULSE) :
         [3.7, rand() - 0.5, 0.2 + 0.7rand(), 1 + 8rand(), -1.5 + 3rand(), rand() - 0.5, 0.2 + 0.6rand()]
    _, x = nelder_mead(cost, x0, [-0.3, 0.2, -0.1, 0.7, 0.4, 0.2, 0.1]; iterations=700)
    r = nelder_mead(cost, x, [-0.1, 0.1, 0.05, 0.3, 0.2, 0.1, 0.05]; iterations=400)
    global best = r[1] < best[1] ? r : best
end
println("best: cost ", best[1], "\n  [Ω_max, C_Ω, F_Ω, Δ₀, Δ_min, C_Δ, F_Δ] = ", best[2])

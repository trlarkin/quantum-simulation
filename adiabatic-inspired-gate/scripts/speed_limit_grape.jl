# Minimum CZ time against blockade strength, with the dynamic/geometric split of the entangling phase.
# Compare with Fig. 8 of arXiv:2307.16434. Units: Ω = 1, atomic rotating frame, control = laser phase ξ(t).
#   julia --project speed_limit_grape.jl [worker] [number of workers]
# Writes speed_limit_<worker>.csv (merge the workers into graphics/phase_echo/speed_limit.csv) and, from worker 1,
# time_optimal_pulses.csv. Both are read by phase_echo_figures.jl.
using LinearAlgebra, Random, DelimitedFiles
BLAS.set_num_threads(1)

function blocks(V)
    s = √2/2
    h01 = [0 0.5; 0.5 0]
    h11 = isinf(V) ? [0 s; s 0] : [0 s 0; s 0 s; 0 s V]
    return ((h01, [0, 1]), (h11, isinf(V) ? [0, 1] : [0, 1, 2]))
end

"""Average infidelity to a gate with entangling phase Φ, and its exact gradient. x = [ξ...; free single-atom phase]."""
function infidelity(x, V, T, Φ)
    N = length(x) - 1; θ = x[end]
    amps = map(blocks(V)) do (h, n)
        U = cis(-T/N*Symmetric(h)); d = length(n)
        ψ = zeros(ComplexF64, d, N + 1); ψ[1, 1] = 1
        for k in 1:N; p = cis.(-x[k].*n); ψ[:, k+1] = p.*(U*(conj.(p).*ψ[:, k])); end
        g = zeros(ComplexF64, N); χ = zeros(ComplexF64, d); χ[1] = 1
        for k in N:-1:1
            p = cis.(-x[k].*n); χ′ = p.*(U'*(conj.(p).*χ))
            g[k] = -im*(dot(χ, n.*ψ[:, k+1]) - dot(χ′, n.*ψ[:, k])); χ = χ′
        end
        (ψ[1, N+1], g)
    end
    (a, ga), (b, gb) = amps
    u, v = cis(-θ), cis(-2θ - Φ)
    z = 1 + 2a*u + b*v
    S = abs2(z) + 1 + 2abs2(a) + abs2(b)
    dS = 2real.(conj(z).*(2u.*ga .+ v.*gb)) .+ 4real.(conj(a).*ga) .+ 2real.(conj(b).*gb)
    return 1 - S/20, -[dS; 2real(conj(z)*(-2im*a*u - 2im*b*v))]/20
end

function bfgs(x, args...; iterations=350, tol=2e-7)
    n = length(x); H = 5.0*Matrix(I, n, n); F, g = infidelity(x, args...)
    for _ in 1:iterations
        p = -H*g; m = dot(p, g)
        m >= 0 && (H = 5.0*Matrix(I, n, n); p = -H*g; m = dot(p, g))
        t = 1.0; accepted = false; xn, Fn, gn = x, F, g
        for _ in 1:25
            xn = x + t*p; Fn, gn = infidelity(xn, args...)
            Fn < F + 1e-4*t*m && (accepted = true; break)
            t /= 2
        end
        accepted || break
        s, y = xn - x, gn - g; r = dot(s, y)
        if r > 1e-16
            Hy = H*y; H .+= (1 + dot(y, Hy)/r)/r.*(s*s') .- (Hy*s' .+ s*Hy')./r
        end
        x, F, g = xn, Fn, gn
        (F < tol || norm(g) < 1e-9) && break
    end
    return F, x
end

"""Multi-start at a generous T, then shorten T with warm starts until the infidelity exceeds 1e-6."""
function minimum_time(V, Φ, T0; N=60, starts=12, keep=6, seed=3)
    Random.seed!(seed)
    sols = [bfgs([cumsum(randn(N))*0.2; randn()], V, T0, Φ) for _ in 1:starts]
    best = nothing
    for (F, x) in sort(sols, by=first)[1:keep]
        F < 1e-6 || continue
        T, step = T0, 0.4
        while step > 0.004
            F2, x2 = bfgs(x, V, T - step, Φ)
            F2 < 1e-6 ? (T -= step; x = x2) : (step /= 2)
        end
        (best === nothing || T < best[1]) && (best = (T, x))
    end
    return best
end

"""Dynamic part of φ₁₁ - 2φ₀₁, and the Rydberg times, for a solution x."""
function split_phase(x, V, T; M=20)
    N = length(x) - 1
    r, q = map(blocks(V)) do (h, n)
        U = cis(-T/N/M*Symmetric(h)); ψ = zeros(ComplexF64, length(n)); ψ[1] = 1; E = Tr = 0.0
        for k in 1:N
            p = cis.(-x[k].*n); φ = conj.(p).*ψ
            E += real(dot(φ, h*φ))*T/N   # conserved within a step
            for _ in 1:M
                φ′ = U*φ; Tr += T/N/M*sum(n.*(abs2.(φ) .+ abs2.(φ′)))/2; φ = φ′
            end
            ψ = p.*φ
        end
        (a=ψ[1], dyn=-E, Tr)
    end
    dyn = q.dyn - 2r.dyn
    geo = mod(angle(q.a) - 2angle(r.a) - dyn + π, 2π) - π
    return (; dyn, geo, T01=r.Tr, T11=q.Tr)
end

if abspath(PROGRAM_FILE) == @__FILE__
    worker, workers = length(ARGS) == 2 ? parse.(Int, ARGS) : (1, 1)
    Vs = [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.05, 1.1, 1.15, 1.2, 1.25, 1.3, 1.4, 1.5, 1.6, 1.8, 2.0, 2.2, 2.5, 2.8, 3.0, 3.5, 4.0, 5.0, 7.0, 10.0, 15.0, 30.0]
    rows = []
    for V in Vs[worker:workers:end]
        T, x = minimum_time(V, π, V < 0.7 ? 4π/V : 8.6)
        s = split_phase(x, V, T)
        push!(rows, [V T s.dyn/π s.geo/π s.T01 s.T11])
    end
    open("speed_limit_$worker.csv", "w") do io
        println(io, "V/Ω,TΩ,dynamic/π,geometric/π,T01Ω,T11Ω"); writedlm(io, reduce(vcat, rows), ',')
    end
    if worker == 1
        full = minimum_time(Inf, π, 8.6)
        half = argmin(first, filter(!isnothing, [minimum_time(Inf, π/2, T0) for T0 in (6.5, 7.5)]))
        open("time_optimal_pulses.csv", "w") do io
            println(io, "# first row: TΩ of CZ, TΩ of √CZ; then ξ(t) of each"); writedlm(io, [full[1] half[1]; full[2][1:end-1] half[2][1:end-1]], ',')
        end
    end
end

using Test, LinearAlgebra
using QuantumOptics
using SrTools

include("toy_model.jl")

@testset "metrics on known maps" begin
    r = GateResult(CZ)
    @test fidelity(r) ≈ 1
    @test conditional_phase(r) ≈ π
    @test leakage(r) ≈ 0 atol = 1e-14

    # CZ dressed with local Z rotations and a global phase is still a perfect CZ
    D = Diagonal(cis.([0.0, 0.7, -1.1, -0.4])) * cis(0.3)
    r2 = GateResult(D * CZ)
    @test fidelity(r2) ≈ 1
    @test fidelity(r2; optimize_local_z = false) < 0.9
    @test conditional_phase(r2) ≈ π

    # identity vs CZ: best local Z (α = β = π/2) gives |Tr| = 2√2, so F = (4 + 8)/20
    @test fidelity(GateResult(Matrix{ComplexF64}(I, 4, 4))) ≈ 0.6
    r3 = GateResult(Diagonal([1, 1, 1, sqrt(0.5)]) * CZ)
    @test leakage(r3) ≈ 0.125
end

@testset "protocol piece selection" begin
    p = toy_protocol()
    @test length(pieces(without(p, AbstractInteraction))) == 2
    @test length(pieces(only_pieces(p, AbstractTrap))) == 1
    @test has_piece(p, AbstractTrap) && !has_piece(without(p, AbstractTrap), AbstractTrap)
end

@testset "unimplemented interfaces say what is missing" begin
    struct Bare <: AbstractLaser end
    err = try rabi(Bare(), 0.0) catch e e end
    @test err isa SrTools.NotImplemented
    @test occursin("rabi", sprint(showerror, err))
    lay = Layer(QubitOnly(), QuantumGrid(64, 4.0))
    @test_throws SrTools.NotImplemented propagate(lay, toy_protocol())
end

@testset "ClassicalBO toy gate: phase equals ∫V dt" begin
    p = toy_protocol()
    layer = Layer(QubitOnly(), ClassicalBO(); name = :classical)
    tol = (reltol = 1e-10, abstol = 1e-12)
    r, traj = simulate(layer, p; tol...)
    @test hilbert_space(layer, p) == NLevelBasis(2) ⊗ NLevelBasis(2)
    @test traj.states[1][end] isa Ket
    @test leakage(r) ≈ 0 atol = 1e-8   # ODE solver, not exactly norm-preserving
    @test traj.t == p.tsave && length(traj.states[1]) == length(p.tsave)

    # conditional phase from the trap cancels; the |10⟩ interaction gives φ_c = +∫V dt
    dd = pieces(p)[2]; tr = pieces(p)[1]
    ts = range(0, p.T, length = 20001)
    V(t) = interaction_energy(dd, (L1, L0), minima(tr, L1, 1, t), minima(tr, L0, 2, t))
    φ = sum(V.(ts[1:end-1] .+ step(ts) / 2)) * step(ts)
    @test conditional_phase(r) ≈ mod2pi(φ) atol = 1e-6

    # tune C3 so φ_c = π: a perfect CZ up to local Z
    C3 = 0.05 * π / φ
    r_cz, _ = simulate(layer, toy_protocol(; C3); tol...)
    @test fidelity(r_cz) ≈ 1 atol = 1e-8

    # an extra internal level is just a bigger NLevelBasis; nothing else changes
    layer3 = Layer(InternalLevels([L0, L1, :e]), ClassicalBO(); name = :with_e)
    r3, traj3 = simulate(layer3, p; tol...)
    @test hilbert_space(layer3, p) == NLevelBasis(3) ⊗ NLevelBasis(3)
    @test conditional_phase(r3) ≈ conditional_phase(r) atol = 1e-8
    @test length(SrTools.internal_populations(ClassicalBO(), layer3, p, traj3.states[1][1], 0.0)) == 9

    # observers and scene context work without a plotting backend
    ctx = scene_context(traj, p.T / 2; input = 3)
    @test ctx.positions[(1, L1)] ≈ 1.35
    @test ctx.populations["10"] ≈ 1
    @test SrTools.site_population(ctx, 1, L1) ≈ 1

    # comparison table
    table, results, _ = compare([layer], p; tol...)
    @test table[1].layer == :classical
    @test table[1].leakage ≈ 0 atol = 1e-8
    sw = sweep([layer], c -> toy_protocol(; C3 = c), [0.01, 0.02])
    @test length(sw[:classical]) == 2
end

@testset "example pieces (lossless)" begin
    tol = (reltol = 1e-9, abstol = 1e-11)
    lv = [L0, L1, :e]
    withe = InternalLevels(lv)

    @testset "PinnedTrapLossless + EntanglingLaserLossless: classical π pulse" begin
        p = GateProtocol([PinnedTrapLossless([0.0, 5.0]; levels = lv), EntanglingLaserLossless(Ω = 1.0)]; T = π)
        lay = Layer(withe, ClassicalBO())
        _, tr = simulate(lay, p; tol...)
        pop(k) = SrTools.internal_populations(lay.motion, lay, p, tr.states[k][end], p.T)
        @test pop(1)["00"] ≈ 1 atol = 1e-6       # |0⟩ is not driven
        @test pop(2)["0e"] ≈ 1 atol = 1e-6
        @test pop(4)["ee"] ≈ 1 atol = 1e-6       # no interaction piece: independent atoms
        @test_throws ArgumentError simulate(Layer(QubitOnly(), ClassicalBO()), p)  # :e missing
    end

    M, ω = 1.0, 1.0
    statics = Dict((s, m) => float(s == 1 ? 0.0 : 10.0) for s in 1:2 for m in lv)

    @testset "HarmonicLatticeTrapLossless: quantum ground state is stationary" begin
        trap = HarmonicLatticeTrapLossless(mass = M, ω = ω, centers = statics, levels = lv)
        p = GateProtocol([trap, KineticEnergy(M)]; T = 5.0, tsave = range(0, 5, length = 21))
        q = Layer(QubitOnly(), QuantumHarmonic(8); name = :qh)
        r, tr = simulate(q, p; tol...)
        @test leakage(r) ≈ 0 atol = 1e-7
        @test all(diagonal_phases(r) .≈ angle(cis(-ω * p.T)))  # two zero-point energies ω/2
        @test mean_position(q.motion, q, p, tr.states[1][end], p.T, 2, L0) ≈ 10 atol = 1e-8
        ρ = motional_density(q.motion, q, p, tr.states[1][end], p.T, 1, L0, range(-6, 6, length = 2001))
        @test sum(ρ) * 12 / 2000 ≈ 1 atol = 1e-6
    end

    @testset "HarmonicLatticeTrapLossless: tightening fast excites motion, slow does not" begin
        ramp(T) = t -> ω * (1 + sin(π * t / T)^2)       # ω → 2ω → ω
        leak(T) = begin
            trap = HarmonicLatticeTrapLossless(mass = M, ω = ramp(T), centers = statics, levels = lv)
            p = GateProtocol([trap, KineticEnergy(M)]; T, tsave = range(0, T, length = 11))
            leakage(first(simulate(Layer(QubitOnly(), QuantumHarmonic(12)), p; tol...)))
        end
        @test leak(40.0) < 1e-3
        @test leak(1.0) > 1e-2
    end

    @testset "EntanglingLaserLossless with quantum motion: k = 0 matches classical, recoil reduces transfer" begin
        pinned = PinnedTrapLossless([0.0, 10.0]; levels = lv)
        trap = HarmonicLatticeTrapLossless(mass = M, ω = ω, centers = statics, levels = lv)
        excited(lay, p) = (tr = simulate(lay, p; tol...)[2];
                           SrTools.internal_populations(lay.motion, lay, p, tr.states[2][end], p.T)["0e"])
        q = Layer(withe, QuantumHarmonic(8))
        pc = GateProtocol([pinned, EntanglingLaserLossless(Ω = 1.0)]; T = π, tsave = [0.0, π])
        pq(k) = GateProtocol([trap, KineticEnergy(M), EntanglingLaserLossless(Ω = 1.0, k = k)]; T = π,
                             tsave = [0.0, π])
        @test excited(q, pq(0.0)) ≈ excited(Layer(withe, ClassicalBO()), pc) atol = 1e-6
        @test excited(q, pq(1.5)) < 0.9           # Lamb–Dicke η = k x₀ ≈ 1.06
    end

    @testset "dipole–dipole: quantum phase → classical phase for tight wells" begin
        # small state-dependent shifts (≈ x₀) so the Fock basis about each site converges
        pins = Dict((1, L0) => 1.0, (1, L1) => 1.02, (2, L0) => 1.98, (2, L1) => 2.0)
        dd = ToyDD(0.04)
        T = 5.0
        pc = GateProtocol([PinnedTrapLossless(pins), dd]; T, tsave = [0.0, T])
        rc, _ = simulate(Layer(QubitOnly(), ClassicalBO()), pc; tol...)
        @test conditional_phase(rc) ≈ mod2pi(0.04 / 0.96^3 * T) atol = 1e-6
        Mh, ωh = 400.0, 5.0                       # x₀ = 1/√(2Mω) = 0.016
        trap = HarmonicLatticeTrapLossless(mass = Mh, ω = ωh, centers = pins)
        pq = GateProtocol([trap, KineticEnergy(Mh), dd]; T, tsave = [0.0, T])
        rq, _ = simulate(Layer(QubitOnly(), QuantumHarmonic(6)), pq; tol...)
        @test abs(conditional_phase(rq) - conditional_phase(rc)) < 2e-3   # finite-width correction
        @test leakage(rq) < 1e-3
    end
end

@testset "fixed-step propagator (method = :expm) agrees with the ODE solver" begin
    p = toy_protocol()
    layer = Layer(QubitOnly(), ClassicalBO())
    r_ode, _ = simulate(layer, p; reltol = 1e-10, abstol = 1e-12)
    r_exp, tr = simulate(layer, p; method = :expm, dt = 0.01)   # midpoint rule: error O(dt²)
    @test conditional_phase(r_exp) ≈ conditional_phase(r_ode) atol = 1e-6
    @test leakage(r_exp) ≈ 0 atol = 1e-12
    @test length(tr.states[1]) == length(p.tsave)
    @test_throws ArgumentError simulate(layer, p; method = :expm)
end

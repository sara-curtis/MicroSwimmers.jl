@testset "harmonic, straight-tail and helical flagella" begin

    harmonic() = ThreeDimensionalHarmonicFlagellum(
        10.0, 2π,
        [-0.5, 0.36, 0.08, -0.04], [-0.10, 0.0, -0.08, 0.02], [-0.22, 0.18, 0.10, 0.01],
        [[0.12, 0.01, -0.03, 0.02], [-0.01, -0.02, 0.04, -0.03]],
        [[-0.07, -0.02, -0.09, 0.08], [0.09, 0.03, -0.04, -0.03]],
        [-1.3, -0.26, 0.22, 0.14], [-0.13, -0.37, -0.07, 0.20], [0.35, -0.11, -0.12, 0.03],
        [[0.0, 0.19, -0.11, 0.0], [-0.01, -0.09, 0.11, -0.01]],
        [[-0.04, 0.01, -0.01, 0.09], [0.10, 0.0, -0.08, -0.02]])
    straight_tail() = StraightTailFlagellum(20.0, 12.0,
        PlanarStandingWaveFlagellum(12.0, 2π, -0.3, [-0.02, -0.18, 0.09, 0.21], [0.09, -0.14, -0.20, 0.04]))
    helix(; ramp=0.0) = HelicalFlagellum(7.0, 0.2, 2.2, 2π; handedness=-1, ramp=ramp)

    models = (harmonic(), straight_tail(), helix(), helix(ramp=1.0))

    @testset "unit tangents and their time derivatives" begin
        h = 1e-6
        for m in models, s in range(0, 1, 9), t in (0.0, 0.3, 0.71)
            τ, τdot = MicroSwimmers.unit_tangent_and_dt(s, t, m)
            @test norm(τ) ≈ 1 atol=1e-12
            @test τ ≈ MicroSwimmers.unit_tangent(s, t, m)
            fd = (MicroSwimmers.unit_tangent(s, t + h, m) - MicroSwimmers.unit_tangent(s, t - h, m)) / 2h
            @test τdot ≈ fd atol=1e-6
        end
    end

    @testset "one harmonic and no static shape is the standing-wave model" begin
        R_θ, I_θ, Rᵩ, Iᵩ = [0.1, -0.2, 0.05, 0.0], [0.0, 0.1, -0.1, 0.2], [-0.3, 0.1, 0.0, 0.05], [0.2, 0.0, 0.1, -0.1]
        z = zeros(4)
        hm = ThreeDimensionalHarmonicFlagellum(5.0, 2π, z, R_θ, I_θ, Vector{Float64}[], Vector{Float64}[],
                                               z, Rᵩ, Iᵩ, Vector{Float64}[], Vector{Float64}[])
        sw = ThreeDimensionalStandingWaveFlagellum(5.0, 2π, 0.0, R_θ, I_θ, 0.0, Rᵩ, Iᵩ)
        for s in range(0, 1, 7), t in (0.0, 0.4)
            @test all(MicroSwimmers.unit_tangent_and_dt(s, t, hm) .≈ MicroSwimmers.unit_tangent_and_dt(s, t, sw))
        end
    end

    @testset "the tail beyond Lbeat is straight and follows the end of the beat" begin
        m = straight_tail()
        sb = m.Lbeat / m.L
        for t in (0.0, 0.25, 0.6)
            τend = MicroSwimmers.unit_tangent(1.0, t, m.beat)
            for s in range(sb, 1, 5)
                @test MicroSwimmers.unit_tangent(s, t, m) ≈ τend
            end
            @test MicroSwimmers.unit_tangent(sb / 2, t, m) ≈ MicroSwimmers.unit_tangent(0.5, t, m.beat)
        end
    end

    @testset "the helix turns rigidly about x" begin
        for m in (helix(), helix(ramp=1.0))
            n = 201
            c0 = Vector{SVector{3,Float64}}(undef, n); c1 = similar(c0)
            t = 0.37
            MicroSwimmers.integrate_centreline!(c0, m, 0.0; include_endpoints=true)
            MicroSwimmers.integrate_centreline!(c1, m, t; include_endpoints=true)
            Rx = rotation_matrix([1.0, 0.0, 0.0], m.ω * t)
            @test maximum(norm.(c1 .- Ref(Rx) .* c0)) < 1e-10
        end
        # without a ramp the helix is exact: axial length L cos ψ and P per turn
        m = helix()
        Λ = sqrt(m.P^2 + (2π * m.R)^2)
        n = 2001
        c = Vector{SVector{3,Float64}}(undef, n)
        MicroSwimmers.integrate_centreline!(c, m, 0.0; include_endpoints=true)
        @test c[end][1] ≈ m.L * m.P / Λ rtol=1e-4
        yz = [SVector(p[2], p[3]) for p in c]
        centre = sum(yz) / n
        @test maximum(abs.(norm.(yz .- Ref(centre)) .- m.R)) < 0.02
    end

    @testset "an E. coli-like swimmer swims body first and the body counter-rotates" begin
        a = 1.25
        body = Part(EllipsoidBody(a, 0.45, 0.45), 120, 600; eps=0.05)
        fl = Part(helix(ramp=1.0), 41, 201; eps=0.02, location=[a, 0.0, 0.0])
        prob = SwimmingProblem(MicroSwimmer([body, fl]))
        solve_problem!(prob)
        U, Ω = get_U(prob), get_Ω(prob)
        @test U[1] < 0                     # flagellum at +x pushes the body ahead along −x
        @test -fl.model.ω < Ω[1] < 0       # body turns against the motor, slower than it
    end
end

using VortexStepMethod
using VortexStepMethod: attached_cl, calculate_cl, separated_cl, separation_lift,
                        settle_separation!, static_separation
using ForwardDiff
using LinearAlgebra
using Test

"""
    stall_polar()

POLAR_VECTORS data, alpha from -20° to 40°, whose lift rises at 2π up to 12°, drops to
60 % of that by 16°, then rises slowly; constant drag and moment.
"""
function stall_polar()
    alphas = collect(deg2rad.(-20.0:0.5:40.0))
    peak = 2π * deg2rad(12)
    cl = map(alphas) do alpha
        alpha <= deg2rad(12) && return 2π * alpha
        alpha <= deg2rad(16) && return peak * (1 - 0.4 * (alpha - deg2rad(12)) / deg2rad(4))
        return 0.6 * peak + 0.5 * (alpha - deg2rad(16))
    end
    return (alphas, cl, fill(0.05, length(alphas)), fill(-0.02, length(alphas)))
end

"""
    stall_wing(; aero_model=POLAR_VECTORS, polar=stall_polar())

A flat rectangular wing of eight 1 m × 1 m panels carrying `polar`, its body and a
solver for it.
"""
function stall_wing(; aero_model=POLAR_VECTORS, polar=stall_polar())
    wing = Wing(8)
    for y in 4.0:-1.0:-4.0
        add_section!(wing, [0.0, y, 0.0], [1.0, y, 0.0], aero_model, polar)
    end
    refine!(wing)
    body_aero = BodyAerodynamics([wing])
    solver = Solver(wing.n_panels, wing.n_unrefined_sections; rtol=1e-9)
    return body_aero, solver
end

"Wing lift coefficient of the solver's last solution."
wing_cl(sol) = sum(sol.cl_dist .* sol.panel_area_dist) / sum(sol.panel_area_dist)

@testset "Separation" begin
    body_aero, solver = stall_wing()
    panel = body_aero.panels[1]
    alphas = deg2rad.(-25:0.05:45)

    @testset "the static separation gives back the static polar" begin
        rebuilt = [separation_lift(static_separation(panel, alpha),
                                   attached_cl(panel, alpha), separated_cl(panel, alpha))
                   for alpha in alphas]
        @test rebuilt ≈ calculate_cl.(Ref(panel), alphas) atol=1e-12
        @test all(0 .<= static_separation.(Ref(panel), alphas) .<= 1)
    end

    @testset "attached lift is the polar's steepest line through zero lift" begin
        @test panel.zero_lift_alpha ≈ 0 atol=1e-12
        @test panel.lift_slope ≈ 2π
        @test static_separation(panel, deg2rad(5)) ≈ 1
        @test static_separation(panel, deg2rad(30)) < 0.2
    end

    @testset "at any held separation the lift never falls with the angle" begin
        @test issorted(panel.separated_lift)
        for separation in 0:0.1:1
            lift = [separation_lift(separation, attached_cl(panel, alpha),
                                    separated_cl(panel, alpha)) for alpha in alphas]
            @test all(diff(lift) .>= -1e-12)
        end
    end

    @testset "the static separation has a slope at zero lift too" begin
        for alpha in (panel.zero_lift_alpha, deg2rad(5), deg2rad(14))
            slope = ForwardDiff.derivative(a -> static_separation(panel, a), alpha)
            @test isfinite(slope)
        end
    end

    @testset "an undefined angle reads undefined lift and separation" begin
        @test isnan(separated_cl(panel, NaN))
        @test isnan(static_separation(panel, NaN))
    end

    @testset "a rewritten polar is split again" begin
        rewritten = first(stall_wing()[1].panels)
        polar = stall_polar()
        VortexStepMethod.set_polar!(rewritten, polar[1], 0.5 .* polar[2], polar[3], polar[4])
        @test rewritten.lift_slope ≈ π
    end

    @testset "an inviscid panel is always attached" begin
        inviscid, _ = stall_wing(; aero_model=INVISCID, polar=nothing)
        @test static_separation(inviscid.panels[1], deg2rad(30)) == 1
        @test calculate_cl(inviscid.panels[1], 0.3) ≈ 2π * 0.3
    end

    alpha_stall = 17.0
    set_va!(body_aero, 15.0 .* [cosd(alpha_stall), 0.0, sind(alpha_stall)])

    @testset "a held separation gives one solution whatever the circulation seed" begin
        held = fill(0.4, 8)
        cls = map((nothing, fill(0.5, 8), fill(5.0, 8))) do seed
            wing_cl(solve!(solver, body_aero, seed; separation=held, throw_on_fail=true))
        end
        @test maximum(cls) - minimum(cls) < 1e-6
        @test solver.sol.separation_dist == held
        @test_throws DimensionMismatch solve!(solver, body_aero; separation=ones(3))
    end

    @testset "a solve handed no separation reads the static polars again" begin
        static = solve!(solver, body_aero; throw_on_fail=true)
        @test static.cl_dist ≈ calculate_cl.(body_aero.panels, solver.lr.alpha_dist)
        @test static.separation_dist ≈
              static_separation.(body_aero.panels, solver.lr.alpha_dist)
    end

    @testset "a separation start picks the stall branch whatever the circulation seed" begin
        start_cl(start, seed=nothing) = wing_cl(solve!(solver, body_aero, seed;
            separation_start=start, throw_on_fail=true))
        for start in (1, 0)
            cls = [start_cl(start, seed) for seed in (nothing, fill(0.5, 8), fill(5.0, 8))]
            @test maximum(cls) - minimum(cls) < 1e-3
        end
        @test start_cl(1) > start_cl(0) + 0.1
        @test start_cl(ones(8)) ≈ start_cl(1) atol=1e-3
    end

    @testset "one tip can start stalled and the other attached" begin
        tip = solve!(solver, body_aero; separation_start=[zeros(4); ones(4)],
                     throw_on_fail=true).separation_dist
        @test sum(tip[5:8]) > sum(tip[1:4]) + 0.5
    end

    @testset "a separation start leaves nothing behind for a later solve" begin
        fresh_body, fresh = stall_wing()
        set_va!(fresh_body, 15.0 .* [cosd(alpha_stall), 0.0, sind(alpha_stall)])
        seed = fill(0.5, 8)
        expected = wing_cl(solve!(fresh, fresh_body, seed; throw_on_fail=true))
        solve!(solver, body_aero; separation_start=0, throw_on_fail=true)
        @test wing_cl(solve!(solver, body_aero, seed; throw_on_fail=true)) ≈ expected
    end

    @testset "a separation start outside its range or beside a held one is refused" begin
        @test_throws ArgumentError solve!(solver, body_aero; separation_start=1,
                                          separation=ones(8))
        @test_throws ArgumentError solve!(solver, body_aero; separation_start=1.5)
        @test_throws DimensionMismatch solve!(solver, body_aero; separation_start=ones(3))
    end

    @testset "the settled branch is chosen by the separation it starts from" begin
        attached = settle_separation!(solver, body_aero, ones(8))
        cl_attached = wing_cl(solver.sol)
        @test maximum(abs.(static_separation.(body_aero.panels, solver.lr.alpha_dist) .-
                           attached)) < 1e-4
        separated = settle_separation!(solver, body_aero, zeros(8))
        cl_separated = wing_cl(solver.sol)
        @test sum(attached) > sum(separated) + 1
        @test cl_attached > cl_separated + 0.1
        @test settle_separation!(solver, body_aero, ones(8)) ≈ attached atol=1e-3
    end

    @testset "panels sharing a separation settle on their mean static value" begin
        units = [collect(1:4), collect(5:8)]
        shared = settle_separation!(solver, body_aero, ones(2); units)
        @test length(shared) == 2
        for (unit, value) in zip(units, shared)
            @test all(solver.sol.separation_dist[unit] .== value)
            static = sum(static_separation(body_aero.panels[i], solver.lr.alpha_dist[i])
                         for i in unit) / length(unit)
            @test value ≈ static atol=1e-4
        end
        @test_throws DimensionMismatch settle_separation!(solver, body_aero, ones(3);
                                                          units)
    end
end

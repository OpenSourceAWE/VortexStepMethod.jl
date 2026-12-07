using VortexStepMethod
using Test

"""
    stall_polar()

POLAR_VECTORS data with `cl = 2π alpha` up to 12°, falling at 0.3 per degree past it
to 40 % below its peak, with constant `cd` and no `cm`.
"""
function stall_polar()
    alphas = collect(-20.0:0.5:40.0)
    top = 2π * deg2rad(12)
    cl = [a <= 12 ? 2π * deg2rad(a) : max(0.4 * top, top - 0.3 * (a - 12)) for a in alphas]
    return (deg2rad.(alphas), cl, fill(0.02, length(alphas)), zeros(length(alphas)))
end

"""
    stall_wing(aoa)

A flat rectangular wing of span 10 m and chord 1 m in twenty panels with
[`stall_polar`](@ref), in a 15 m/s wind at `aoa` [°].
"""
function stall_wing(aoa)
    wing = Wing(20; spanwise_distribution=UNCHANGED)
    for y in range(5.0, -5.0; length=21)
        add_section!(wing, [0.0, y, 0.0], [1.0, y, 0.0], POLAR_VECTORS, stall_polar())
    end
    refine!(wing)
    body_aero = BodyAerodynamics([wing])
    set_va!(body_aero, 15.0 .* [cosd(aoa), 0.0, sind(aoa)])
    return wing, body_aero
end

"""
    solve_from_starts(aoa; attached_flow)

The circulation and the number of panels past their stall angle of a solve of
[`stall_wing`](@ref) from each of several starting circulations.
"""
function solve_from_starts(aoa; attached_flow)
    wing, body_aero = stall_wing(aoa)
    solver = Solver(wing.n_panels, wing.n_unrefined_sections; rtol=1e-10, attached_flow)
    n = wing.n_panels
    starts = (zeros(n), fill(10.0, n), [isodd(i) ? 1.0 : 20.0 for i in 1:n],
              [i in (10, 11) ? 1.0 : 10.0 for i in 1:n])
    return map(starts) do start
        sol = solve!(solver, body_aero, start)
        @test sol.solver_status == FEASIBLE
        (gamma=copy(sol.gamma_distribution),
         stalled=count(sol.alpha_dist .> body_aero.stall_angle_list))
    end
end

@testset "attached-flow solve" begin
    @testset "a panel stalls at the first maximum of its lift" begin
        _, body_aero = stall_wing(13)
        @test all(isapprox.(rad2deg.(body_aero.stall_angle_list), 12; atol=0.1))
        wing = Wing(1)
        add_section!(wing, [0.0, 1.0, 0.0], [1.0, 1.0, 0.0], INVISCID)
        add_section!(wing, [0.0, -1.0, 0.0], [1.0, -1.0, 0.0], INVISCID)
        refine!(wing)
        @test VortexStepMethod.stall_angle(BodyAerodynamics([wing]).panels[1]) == Inf
    end

    @testset "near stall the plain solve stalls from some starts" begin
        results = solve_from_starts(13; attached_flow=false)
        @test any(result.stalled > 0 for result in results)
    end

    @testset "every start reaches the one attached solution where it exists" begin
        results = solve_from_starts(13; attached_flow=true)
        @test all(result.stalled == 0 for result in results)
        @test all(isapprox(result.gamma, results[1].gamma; rtol=1e-6) for result in results)
    end

    @testset "every start reaches the same solution where none is attached" begin
        results = solve_from_starts(14; attached_flow=true)
        @test all(result.stalled > 0 for result in results)
        @test all(isapprox(result.gamma, results[1].gamma; rtol=1e-6) for result in results)
    end

    @testset "linearize differentiates the attached solution" begin
        wing, body_aero = stall_wing(13)
        solver = Solver(wing.n_panels, wing.n_unrefined_sections; rtol=1e-10,
                        attached_flow=true)
        va_vec = 15.0 .* [cosd(13), 0.0, sind(13)]
        jacobian_by(backend) = first(VortexStepMethod.linearize(solver, body_aero, va_vec;
            theta_idxs=nothing, va_vec_idxs=1:3, aero_coeffs=true, backend,
            fd_absstep=1e-5, fd_relstep=1e-5))
        jac_fwd = jacobian_by(VortexStepMethod.AutoForwardDiff())
        jac_fd = jacobian_by(nothing)
        @test maximum(abs.(jac_fwd .- jac_fd)) / maximum(abs, jac_fwd) < 1e-3
    end
end

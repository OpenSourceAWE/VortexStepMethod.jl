using VortexStepMethod
using VortexStepMethod: relaxation_factor_limit
using VortexStepMethod.AirfoilAero: lei_poly_coeffs
using ForwardDiff
using LinearAlgebra
using Test
if !@isdefined(test_data_path)
    include("../test_data_utils.jl")
end

@testset "Solver Constructor Tests" begin
    @testset "Solver Constructor with VSMSettings" begin
        # Use module-specific test data files
        settings_file = create_temp_wing_settings("solver", "solver_test_wing.yaml";
            alpha=5.0, beta=0.0, va=10.0)

        try
            # Test Solver constructor with VSMSettings
            settings = VSMSettings(settings_file)
            wing = Wing(settings)
            refine!(wing)
            body_aero = BodyAerodynamics([wing])
            solver = Solver(settings)

            # Verify solver properties match settings
            @test solver.aerodynamic_model_type == VSM
            @test solver.density == 1.225
            @test Solver(settings; density=1.0).density == 1.0

            # Test that the solver can solve
            va_vec = [10.0, 0.0, 0.0]
            set_va!(body_aero, va_vec)
            sol = solve!(solver, body_aero)
            @test sol isa VSMSolution

            @testset "body_aero constructors warn and match Solver(settings)" begin
                with_settings = r"`Solver\(body_aero, settings\)` is deprecated"
                solver_from_body = @test_logs((:warn, with_settings),
                    Solver(body_aero, settings))
                @test solver_from_body isa typeof(solver)
                @test solver_from_body.density == solver.density
                @test solve!(solver_from_body, body_aero).force ≈ sol.force

                with_kwargs = r"`Solver\(body_aero; kwargs...\)` is deprecated"
                solver_from_body = @test_logs((:warn, with_kwargs),
                    Solver(body_aero; density=1.0))
                @test solver_from_body isa typeof(solver)
                @test solver_from_body.density == 1.0
            end

            @testset "Solver from panel and section counts" begin
                n_sections = wing.n_unrefined_sections
                solver_from_counts = Solver(wing.n_panels, n_sections)
                @test solver_from_counts isa typeof(solver)
                @test solve!(solver_from_counts, body_aero).force ≈ sol.force
            end

            @testset "solve refuses a body_aero sized for another solver" begin
                n_sections = wing.n_unrefined_sections
                for other in (Solver(wing.n_panels + 1, n_sections),
                              Solver(wing.n_panels, n_sections + 1))
                    @test_throws DimensionMismatch solve!(other, body_aero)
                    @test_throws "Solver built for" solve!(other, body_aero)
                end
            end
        finally
            # Cleanup
            rm(settings_file; force=true)
        end
    end
end

@testset "NONLIN solve! re-runs across calls" begin
    settings_file = create_temp_wing_settings(
        "solver", "solver_test_wing.yaml";
        alpha=5.0, beta=0.0, va=10.0,
    )
    try
        settings = VSMSettings(settings_file)
        wing = Wing(settings)
        refine!(wing)

        body_aero = BodyAerodynamics([wing])
        solver = Solver(
            wing.n_panels, wing.n_unrefined_sections;
            solver_type=NONLIN,
            aerodynamic_model_type=VSM,
            type_initial_gamma_distribution=ELLIPTIC,
        )

        set_va!(body_aero, [10.0, 0.0, 0.0])
        solve!(solver, body_aero)
        gamma_low = copy(solver.sol.gamma_distribution)

        set_va!(body_aero, [10.0, 0.0, 5.0])
        solve!(solver, body_aero)
        gamma_high = copy(solver.sol.gamma_distribution)

        @test !isapprox(gamma_low, gamma_high; atol=1e-6, rtol=1e-4)
        @test norm(gamma_high .- gamma_low) >
              1e-3 * max(norm(gamma_low), norm(gamma_high))
    finally
        rm(settings_file; force=true)
    end
end

@testset "NONLIN converges past stall, where LOOP already did" begin
    settings_file = create_temp_wing_settings(
        "solver", "solver_test_wing.yaml";
        alpha=5.0, beta=0.0, va=10.0,
    )
    try
        settings = VSMSettings(settings_file)
        wing = Wing(settings)
        refine!(wing)
        body_aero = BodyAerodynamics([wing])
        va_vec = [10.0, 0.0, 5.0]   # 26.6 deg angle of attack, past stall
        nonlin = Solver(wing.n_panels, wing.n_unrefined_sections; solver_type=NONLIN,
            aerodynamic_model_type=VSM, type_initial_gamma_distribution=ELLIPTIC)
        loop = Solver(wing.n_panels, wing.n_unrefined_sections; solver_type=LOOP,
            aerodynamic_model_type=VSM, type_initial_gamma_distribution=ELLIPTIC)

        set_va!(body_aero, va_vec)
        sol_nonlin = solve!(nonlin, body_aero)
        gamma_nonlin = copy(sol_nonlin.gamma_distribution)
        set_va!(body_aero, va_vec)
        sol_loop = solve!(loop, body_aero)

        @test sol_nonlin.solver_status == FEASIBLE
        @test sol_loop.solver_status == FEASIBLE
        @test isapprox(gamma_nonlin, sol_loop.gamma_distribution; rtol=1e-3)
    finally
        rm(settings_file; force=true)
    end
end

"""
    unrelaxed_step(body_aero, gamma)

One unrelaxed fixed-point step `F(gamma)` of the LOOP iteration, so that
`F(gamma) - gamma` is the residual of `gamma`.
"""
function unrelaxed_step(body_aero, gamma)
    # An infinite rtol accepts the single step, so solve_base! skips its retry.
    wing = only(body_aero.wings)
    probe = Solver(wing.n_panels, wing.n_unrefined_sections; solver_type=LOOP,
        aerodynamic_model_type=VSM, relaxation_factor=1.0, max_iterations=1, rtol=Inf)
    VortexStepMethod.solve_base!(probe, body_aero, gamma)
    return copy(probe.lr.gamma_new)
end

@testset "LOOP converges on the residual, not on the relaxed step" begin
    settings_file = create_temp_wing_settings(
        "solver", "solver_test_wing.yaml";
        alpha=5.0, beta=0.0, va=10.0,
    )
    try
        settings = VSMSettings(settings_file)
        wing = Wing(settings)
        refine!(wing)
        body_aero = BodyAerodynamics([wing])
        solver = Solver(wing.n_panels, wing.n_unrefined_sections; solver_type=LOOP,
            aerodynamic_model_type=VSM, type_initial_gamma_distribution=ELLIPTIC)

        # 0 deg, and 26.6 deg past stall
        for va_vec in ([10.0, 0.0, 0.0], [10.0, 0.0, 5.0])
            set_va!(body_aero, va_vec)
            gamma = copy(solve!(solver, body_aero).gamma_distribution)
            @test solver.lr.converged
            residual = maximum(abs, unrelaxed_step(body_aero, gamma) .- gamma)
            @test residual < solver.rtol * maximum(abs, gamma)
        end
    finally
        rm(settings_file; force=true)
    end
end

calc_forces_allocs(solver, body_aero) =
    (calc_forces!(solver, body_aero); @allocated calc_forces!(solver, body_aero))

@testset "calc_forces! is zero-alloc" begin
    settings_file = create_temp_wing_settings(
        "solver", "solver_test_wing.yaml";
        alpha=5.0, beta=0.0, va=10.0,
    )
    try
        settings = VSMSettings(settings_file)
        wing = Wing(settings)
        refine!(wing)
        body_aero = BodyAerodynamics([wing])
        solver = Solver(settings)
        set_va!(body_aero, [10.0, 0.0, 0.0])
        solve!(solver, body_aero)

        @test calc_forces_allocs(solver, body_aero) == 0
    finally
        rm(settings_file; force=true)
    end
end

"""
    inviscid_plates_aero(y_ranges; chord=1.0)

`BodyAerodynamics` of one flat inviscid rectangle per `(y_start, y_end)` in `y_ranges`,
with its leading edge on `x = 0`, in a 5° inflow of 12 m/s.
"""
function inviscid_plates_aero(y_ranges; chord=1.0)
    wings = map(y_ranges) do (y_start, y_end)
        wing = Wing(10)
        add_section!(wing, [0.0, y_start, 0.0], [chord, y_start, 0.0], INVISCID)
        add_section!(wing, [0.0, y_end, 0.0], [chord, y_end, 0.0], INVISCID)
        refine!(wing)
        wing
    end
    body_aero = BodyAerodynamics(collect(wings))
    set_va!(body_aero, 12.0 .* [cosd(5), 0.0, sind(5)])
    return body_aero
end

@testset "solve! fills the reference inflow and the centers of pressure" begin
    body_aero = inviscid_plates_aero([(4.0, -4.0)])
    solver = Solver(length(body_aero.panels), 2; is_with_attached_trailed_force=false)
    sol = solve!(solver, body_aero)
    @test sol.va_ref_vec ≈ 12.0 .* [cosd(5), 0.0, sind(5)]
    @test sol.q_ref ≈ 0.5 * solver.density * 12.0^2
    @test sol.rey ≈ solver.density * 12.0 * body_aero.c_ref / solver.mu
    @test sol.alpha_uncorrected == solver.lr.alpha_dist
    # a flat plate carries no section moment, so each load acts at its quarter chord
    @test sol.center_of_pressure ≈ [0.25, 0.0, 0.0] atol = 1e-6
    for (location, panel) in zip(sol.panel_cp_locations, body_aero.panels)
        @test location ≈ panel.aero_center
    end

    # calc_only_f_and_gamma keeps the analysis fields at their last value
    cl, cl_distribution, lift = sol.cl, copy(sol.cl_distribution), sol.lift
    solver.is_only_f_and_gamma_output = true
    set_va!(body_aero, 12.0 .* [cosd(10), 0.0, sind(10)])
    skipped = solve!(solver, body_aero)
    @test skipped.force[3] > 1.5 * lift
    @test skipped.cl == cl
    @test skipped.lift == lift
    @test skipped.cl_distribution == cl_distribution

    # two plates with a gap between them: the line of action runs through the gap
    gapped = inviscid_plates_aero([(6.0, 2.0), (-2.0, -6.0)])
    solver = Solver(length(gapped.panels), 4)
    @test all(isnan, solve!(solver, gapped).center_of_pressure)
end

@testset "the default relaxation follows the stability limit of Li et al. 2026" begin
    body_aero = inviscid_plates_aero([(2.0, -2.0)])
    panels = body_aero.panels
    slope = VortexStepMethod.steepest_lift_slope(first(panels))
    @test slope ≈ 2π rtol = 1e-12
    bound = 2 / (1 + 0.25 * length(panels) / 4.0 * slope)
    @test relaxation_factor_limit(panels, LLT) ≈ bound rtol = 1e-12
    @test relaxation_factor_limit(panels, VSM) ≈ bound / 2 rtol = 1e-12

    n_panels = length(panels)
    default_gamma = copy(solve!(Solver(n_panels, 2), body_aero).gamma_distribution)
    named = Solver(n_panels, 2; relaxation_factor=0.02)
    @test solve!(named, body_aero).gamma_distribution ≈ default_gamma rtol = 1e-4
    one_step(factor) = begin
        solver = Solver(n_panels, 2; relaxation_factor=factor, max_iterations=1)
        copy(solve!(solver, body_aero, nothing).gamma_distribution)
    end
    @test one_step(0.01) ≈ one_step(0.02) ./ 2 rtol = 1e-3
end

@testset "Spanwise Laplacian tip closures" begin
    # Interior three-point stencil plus the Eq. 15 tip closures.
    n = 5
    laplacian = zeros(n, n)
    VortexStepMethod.build_spanwise_laplacian!(laplacian, n)

    @test laplacian[3, :] == [0.0, 1.0, -2.0, 1.0, 0.0]
    @test laplacian[1, :] == [-4.0, 4.0/3.0, 0.0, 0.0, 0.0]
    @test laplacian[end, :] == [0.0, 0.0, 0.0, 4.0/3.0, -4.0]
    @test sum(laplacian[3, :]) == 0.0

    # Degenerate spans stay all-zero (no regularization possible).
    small = zeros(2, 2)
    VortexStepMethod.build_spanwise_laplacian!(small, 2)
    @test all(small .== 0.0)
end

"""
    flat_plate_wing(; n_panels=20, span=20.0, chord=1.0, model=POLY,
                    data=lei_poly_coeffs(0.1, 0.0))

A rectangular wing with a Breukels flat-plate (zero-camber) LEI polar that genuinely
stalls: the local lift slope is positive in attached flow and turns negative past
stall, which is what the artificial-viscosity path keys on. The planar rectangular
planform keeps the stall behaviour predictable across the span, unlike a drooped kite.
"""
function flat_plate_wing(; n_panels=20, span=20.0, chord=1.0, model=POLY,
                         data=lei_poly_coeffs(0.1, 0.0))
    wing = Wing(n_panels; spanwise_distribution=LINEAR)
    add_section!(wing, [0.0,  span/2, 0.0], [chord,  span/2, 0.0], model, data)
    add_section!(wing, [0.0, -span/2, 0.0], [chord, -span/2, 0.0], model, data)
    refine!(wing)
    return wing
end

"""
    breukels_table()

The flat-plate Breukels polar of [`flat_plate_wing`](@ref) sampled every degree from -30°
to 50°, as Python's VSM tabulates it, as `POLAR_VECTORS` data.
"""
function breukels_table()
    cl_coeffs, cd_coeffs, cm_coeffs = lei_poly_coeffs(0.1, 0.0)
    alpha = -30.0:1.0:50.0
    cl = [abs(a) > 20 ? 2cosd(a) * sind(a)^2 : evalpoly(a, cl_coeffs) for a in alpha]
    cd = [abs(a) > 20 ? 2sind(a)^3 : evalpoly(a, cd_coeffs) for a in alpha]
    cm = [evalpoly(a, cm_coeffs) for a in alpha]
    return (collect(deg2rad.(alpha)), cl, cd, cm)
end
poststall_wing = flat_plate_wing()

roughness(v) = sum(abs, @views v[1:end-2] .- 2 .* v[2:end-1] .+ v[3:end])

@testset "apply_artificial_viscosity! smooths post-stall, no-op attached" begin
    body_aero = BodyAerodynamics([poststall_wing])
    panels = body_aero.panels
    n = length(panels)
    buffers = VortexStepMethod.ViscosityBuffers{n, Float64}()
    planform_area = sum(p.width * p.chord for p in panels)
    viscosity!(gamma, alpha) = VortexStepMethod.apply_artificial_viscosity!(gamma, buffers,
        panels, alpha, planform_area, 0.035)

    spiky() = [isodd(i) ? 1.0 : -1.0 for i in 1:n]
    attached = fill(deg2rad(2.0), n)
    post_stall = fill(deg2rad(16.0), n)

    # Attached flow: the local slope is positive everywhere, so mu stays zero,
    # the solve is skipped, and gamma is returned untouched.
    gamma_attached = spiky()
    @test viscosity!(gamma_attached, attached) == 0
    @test gamma_attached == spiky()

    # Post-stall: the solve fires, smooths the sawtooth, and mu, still short of its
    # post-stall value, leaves a residual.
    gamma_stalled = spiky()
    rough_before = roughness(gamma_stalled)
    @test viscosity!(gamma_stalled, post_stall) > 0
    @test roughness(gamma_stalled) < rough_before

    # The attached (hot) path must not allocate.
    gamma_alloc = spiky()
    viscosity!(gamma_alloc, attached)
    @test (@allocated viscosity!(gamma_alloc, attached)) == 0
end

@testset "solve! viscosity: attached no-op, allocation-free; post-stall finite" begin
    body_aero = BodyAerodynamics([poststall_wing])
    solver_off = Solver(poststall_wing.n_panels, poststall_wing.n_unrefined_sections;
        solver_type=LOOP, aerodynamic_model_type=VSM, is_with_artificial_viscosity=false)
    solver_on = Solver(poststall_wing.n_panels, poststall_wing.n_unrefined_sections;
        solver_type=LOOP, aerodynamic_model_type=VSM, is_with_artificial_viscosity=true)

    # Attached flow: viscosity never fires, so results are bit-identical.
    set_va!(body_aero, [10.0, 0.0, 0.0])
    gamma_off = copy(solve!(solver_off, body_aero).gamma_distribution)
    set_va!(body_aero, [10.0, 0.0, 0.0])
    gamma_on = copy(solve!(solver_on, body_aero).gamma_distribution)
    @test gamma_on == gamma_off
    @test (@allocated solve!(solver_on, body_aero)) ==
          (@allocated solve!(solver_off, body_aero))

    # High angle of attack: the viscosity path runs and stays finite.
    set_va!(body_aero, [10.0 * cosd(20), 0.0, 10.0 * sind(20)])
    sol = solve!(solver_on, body_aero)
    @test all(isfinite, sol.gamma_distribution)
end

@testset "a default solve smooths the post-stall sawtooth" begin
    settings = SolverSettings()
    @test settings.is_with_artificial_viscosity
    @test Solver(3, 2).is_with_artificial_viscosity
    @test Solver(3, 2).artificial_viscosity_factor == settings.artificial_viscosity_factor

    body_aero = BodyAerodynamics([poststall_wing])
    set_va!(body_aero, [10.0 * cosd(18), 0.0, 10.0 * sind(18)])
    n_panels, n_sections = poststall_wing.n_panels, poststall_wing.n_unrefined_sections
    start = zeros(n_panels)
    plain = solve!(Solver(n_panels, n_sections; is_with_artificial_viscosity=false),
        body_aero, start)
    rough_plain = roughness(plain.gamma_distribution)
    default = solve!(Solver(n_panels, n_sections), body_aero, start)
    @test default.solver_status == FEASIBLE
    @test roughness(default.gamma_distribution) < 0.1 * rough_plain
end

@testset "post-stall solves converge with the viscosity on, cold and swept down" begin
    wing = flat_plate_wing(; n_panels=12, span=4.0, model=POLAR_VECTORS,
                           data=breukels_table())
    body_aero = BodyAerodynamics([wing])
    new_solver() = Solver(wing.n_panels, wing.n_unrefined_sections;
                          is_with_artificial_viscosity=true)
    set_alpha!(alpha) = set_va!(body_aero, [10cosd(alpha), 0.0, 10sind(alpha)])

    for alpha in 22.5:0.5:25.5
        set_alpha!(alpha)
        @test solve!(new_solver(), body_aero).solver_status == FEASIBLE
    end

    solver = new_solver()
    gamma = nothing
    for alpha in 30.0:-0.5:10.0
        set_alpha!(alpha)
        sol = solve!(solver, body_aero, gamma)
        @test sol.solver_status == FEASIBLE
        gamma = copy(sol.gamma_distribution)
    end
end

@testset "a stalled solve restarted from its own answer returns it" begin
    wing = flat_plate_wing(; n_panels=12, span=4.0, model=POLAR_VECTORS,
                           data=breukels_table())
    body_aero = BodyAerodynamics([wing])
    for alpha in 10.0:0.5:30.0
        solver = Solver(wing.n_panels, wing.n_unrefined_sections; use_gamma_prev=true)
        set_va!(body_aero, [10cosd(alpha), 0.0, 10sind(alpha)])
        converged = copy(solve!(solver, body_aero).gamma_distribution)
        restarted = solve!(solver, body_aero)
        @test restarted.solver_status == FEASIBLE
        @test isapprox(restarted.gamma_distribution, converged; rtol=1e-3)
    end
end

@testset "solve! starts from the circulation it is handed" begin
    body_aero = BodyAerodynamics([poststall_wing])
    set_va!(body_aero, [10.0 * cosd(18), 0.0, 10.0 * sind(18)])
    n_panels, n_sections = poststall_wing.n_panels, poststall_wing.n_unrefined_sections
    cold = Solver(n_panels, n_sections; is_with_artificial_viscosity=false,
        use_gamma_prev=false)

    # Past stall the plain loop has two answers: a sawtooth from zero, a smooth one
    # from a uniform start.
    sawtooth = copy(solve!(cold, body_aero, zeros(n_panels)).gamma_distribution)
    uniform = fill(maximum(sawtooth), n_panels)
    smooth = copy(solve!(cold, body_aero, uniform).gamma_distribution)
    @test maximum(abs, smooth .- sawtooth) > 1

    # Handed a converged answer, the solve stays on it within two iterations.
    short = Solver(n_panels, n_sections; is_with_artificial_viscosity=false,
        use_gamma_prev=false, max_iterations=2)
    for answer in (sawtooth, smooth)
        sol = solve!(short, body_aero, answer)
        @test sol.solver_status == FEASIBLE
        @test isapprox(sol.gamma_distribution, answer; rtol=1e-4)
    end

    # Handed nothing, use_gamma_prev decides between the last answer and a cold start.
    @test isapprox(solve!(cold, body_aero).gamma_distribution, sawtooth; rtol=1e-4)
    warm = Solver(n_panels, n_sections; is_with_artificial_viscosity=false)
    solve!(warm, body_aero, smooth)
    @test isapprox(solve!(warm, body_aero).gamma_distribution, smooth; rtol=1e-4)
end

@testset "solve! reports a solve that missed the tolerances" begin
    body_aero = BodyAerodynamics([poststall_wing])
    solver = Solver(poststall_wing.n_panels, poststall_wing.n_unrefined_sections;
        solver_type=LOOP, aerodynamic_model_type=VSM, max_iterations=1)
    set_va!(body_aero, [10.0, 0.0, 0.0])

    sol = solve!(solver, body_aero)
    @test !solver.lr.converged
    @test sol.solver_status == FAILURE

    @test_throws SolveFailure solve!(solver, body_aero; throw_on_fail=true)
    @test_throws "did not converge in 1 iterations" solve!(solver, body_aero;
        throw_on_fail=true)

    converged = Solver(poststall_wing.n_panels, poststall_wing.n_unrefined_sections;
        solver_type=LOOP, aerodynamic_model_type=VSM)
    @test solve!(converged, body_aero; throw_on_fail=true) isa VSMSolution
end

@testset "a missed solve leaves the last converged circulation to start from" begin
    body_aero = BodyAerodynamics([poststall_wing])
    solver = Solver(poststall_wing.n_panels, poststall_wing.n_unrefined_sections)
    set_alpha!(alpha) = set_va!(body_aero, [10cosd(alpha), 0.0, 10sind(alpha)])
    max_iterations = solver.max_iterations

    set_alpha!(8.0)
    solver.max_iterations = 1
    @test solve!(solver, body_aero).solver_status == FAILURE
    @test isnothing(solver.sol.gamma_converged)

    solver.max_iterations = max_iterations
    converged = copy(solve!(solver, body_aero).gamma_distribution)
    @test solver.sol.gamma_converged == converged

    start = zeros(poststall_wing.n_panels)
    for (missed, relaxation_factor) in (("unconverged", 1e-3), ("diverged to NaN", 10.0))
        @testset "$missed" begin
            solver.max_iterations = missed == "unconverged" ? 1 : max_iterations
            solver.relaxation_factor = relaxation_factor
            @test_throws SolveFailure solve!(solver, body_aero, start; throw_on_fail=true)
            @test solver.sol.solver_status == FAILURE
            @test all(isfinite, solver.sol.gamma_distribution) == (missed == "unconverged")
            @test solver.sol.gamma_converged == converged

            # Two iterations only suffice from the converged answer.
            solver.max_iterations = 2
            solver.relaxation_factor = nothing
            @test solve!(solver, body_aero).solver_status == FEASIBLE
            @test isapprox(solver.sol.gamma_distribution, converged; rtol=1e-4)
            converged .= solver.sol.gamma_converged
        end
    end
end

@testset "finite_full sees a Dual's partials, not just its value" begin
    @test VortexStepMethod.finite_full(1.0)
    @test !VortexStepMethod.finite_full(NaN)
    @test VortexStepMethod.finite_full(ForwardDiff.Dual(1.0, 2.0))
    @test !VortexStepMethod.finite_full(ForwardDiff.Dual(1.0, Inf))
end

@testset "alpha is the crossflow angle on a swept, tapered wing" begin
    polar = (deg2rad.([-20.0, 0.0, 20.0]), [-1.8, 0.2, 2.2], fill(0.02, 3), fill(-0.05, 3))
    wing = Wing(8; spanwise_distribution=LINEAR)
    add_section!(wing, [1.5, 4.0, 0.3], [2.2, 4.0, 0.1], POLAR_VECTORS, polar)
    add_section!(wing, [0.0, 0.0, 0.0], [2.0, 0.0, 0.0], POLAR_VECTORS, polar)
    add_section!(wing, [1.5, -4.0, 0.3], [2.2, -4.0, 0.1], POLAR_VECTORS, polar)
    refine!(wing)
    body_aero = BodyAerodynamics([wing])
    va = [15.0, 1.0, 1.5]
    set_va!(body_aero, va)

    for correct_aoa in (false, true)
        solver = Solver(length(body_aero.panels), 3; correct_aoa)
        sol = solve!(solver, body_aero)
        @test sol.solver_status == FEASIBLE
        gamma = solver.lr.gamma_new
        for (i, panel) in enumerate(body_aero.panels)
            frame = (panel.x_airf, panel.y_airf, panel.z_airf)
            induced = body_aero.AIC[i, :, :]' * gamma
            @test solver.lr.alpha_dist[i] ≈
                  crossflow_alpha(va .+ induced, frame...) atol = 1e-6
            @test sol.alpha_geometric_dist[i] ≈ crossflow_alpha(va, frame...) atol = 1e-10
            correct_aoa || continue
            induced_aero_center = body_aero.AIC_aero_center[i, :, :]' * gamma
            @test sol.alpha_dist[i] ≈
                  crossflow_alpha(va .+ induced_aero_center, frame...) atol = 1e-8
        end
    end
end

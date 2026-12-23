# Time both circulation loops of the Julia solver on the V3 kite, each at its defaults and
# at its fastest settings, from a cold and from a warm start.
# Run from the package root: julia --project=. scripts/clib/julia_loop_times.jl
using VortexStepMethod
using Statistics
include("vsm_clib.jl")

loops = [
    "LOOP, defaults" => (; solver_type=LOOP),
    "LOOP, tuned" => (; solver_type=LOOP, relaxation_factor=0.035),
    "NONLIN, defaults" => (; solver_type=NONLIN),
    "NONLIN, tuned" => (; solver_type=NONLIN, rtol=1e-3,
        type_initial_gamma_distribution=ELLIPTIC),
]
n_solves = 200
alpha = 7.4         # [°] angle of attack of the timed solves
alpha_step = 0.5    # [°] change in angle of attack between two warm solves

function solve_at!(solver, body_aero, alpha)
    set_va!(body_aero, 2.82 .* [cosd(alpha), 0.0, sind(alpha)], zeros(3))
    seconds = @elapsed solve!(solver, body_aero)
    solver.lr.converged || error("no convergence at $alpha degrees")
    return seconds
end

function circulation_error(solver, reference, body_aero, alpha)
    solve_at!(solver, body_aero, alpha)
    solve_at!(reference, body_aero, alpha)
    gamma = reference.lr.gamma_new
    return maximum(abs, solver.lr.gamma_new .- gamma) / maximum(abs, gamma)
end

# The loops take turns solve by solve, so a change in the machine's speed hits all alike.
function median_times(solvers, body_aero, alphas)
    foreach(solver -> solve_at!(solver, body_aero, alphas[end]), solvers)
    seconds = [solve_at!(solver, body_aero, alphas[mod1(i, length(alphas))])
        for solver in solvers, i in 1:n_solves]
    return 1e3 .* vec(median(seconds; dims=2))
end

body_aero, _ = VSMCLib.v3_kite()
new_solver(; kwargs...) = Solver(length(body_aero.panels),
    VortexStepMethod.n_unrefined_sections(body_aero); kwargs...)
cold_solvers = [new_solver(; settings..., use_gamma_prev=false) for (_, settings) in loops]
warm_solvers = [new_solver(; settings..., use_gamma_prev=true) for (_, settings) in loops]
reference = new_solver(; solver_type=NONLIN, rtol=1e-12, atol=0.0, use_gamma_prev=false)

errors = [maximum(circulation_error(solver, reference, body_aero, alpha)
    for alpha in 0:0.5:10) for solver in cold_solvers]
cold = median_times(cold_solvers, body_aero, (alpha,))
warm = median_times(warm_solvers, body_aero, (alpha, alpha + alpha_step))
for (i, (name, _)) in enumerate(loops)
    println("Julia $name: cold $(round(cold[i]; digits=2)) ms, ",
        "warm $(round(warm[i]; digits=2)) ms, ",
        "circulation error at 0-10° $(round(errors[i]; sigdigits=1))")
end

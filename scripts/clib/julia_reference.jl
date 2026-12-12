# Solve the V3 kite from its YAML geometry in Julia and write the inflow, force, moment,
# circulation, Jacobian, median time per solve and the arrays vsm_set_wing takes, a line
# each, to scripts/clib/build/julia_reference.txt.
# Run from the package root: julia --project=. scripts/clib/julia_reference.jl
using VortexStepMethod
using Statistics
include("vsm_clib.jl")

function solve_once!(solver, body_aero, va, omega)
    set_va!(body_aero, va, omega)
    return solve!(solver, body_aero)
end

body_aero, solver = VSMCLib.v3_kite(), VSMCLib.SOLVER
va = Vector(body_aero.va_vec)
omega = zeros(3)
solution = solve_once!(solver, body_aero, va, omega)
seconds = [@elapsed(solve_once!(solver, body_aero, va, omega)) for _ in 1:200]
jacobian, _, _ = linearize(solver, body_aero, [va; omega]; theta_idxs=nothing,
    va_vec_idxs=1:3, omega_idxs=4:6, backend=nothing)

mkpath(joinpath(@__DIR__, "build"))
open(joinpath(@__DIR__, "build", "julia_reference.txt"), "w") do io
    for values in (va, solution.force, solution.moment, solver.lr.gamma_new, jacobian)
        println(io, join(values, " "))
    end
    println(io, median(seconds))
    for values in VSMCLib.wing_arrays(body_aero)
        println(io, join(values, " "))
    end
end
println("Julia: force $(solution.force) N, median solve ",
    round(1e3 * median(seconds); digits=3), " ms")

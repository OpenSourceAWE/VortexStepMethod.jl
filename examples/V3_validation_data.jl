# The TU Delft V3 kite against the wind-tunnel loads of Poland et al. (2026),
# doi:10.5194/wes-11-911-2026, shared by V3_validation.jl and the validation test.
using DelimitedFiles
using LinearAlgebra
using VortexStepMethod
using VortexStepMethod: prescribed_va_directions

const V3_DIR = joinpath(pkgdir(VortexStepMethod), "data", "TUDELFT_V3_KITE")
const V3_TUNNEL_SPEED = 20.0

"""
    tunnel_sweep(name) -> NamedTuple

The wind-tunnel sweep `literature_results/windtunnel_<name>.csv` as columns `alpha`,
`beta` [deg], `CL`, `CD`, `CS`.
"""
function tunnel_sweep(name)
    table, header = readdlm(joinpath(V3_DIR, "literature_results",
                                     "windtunnel_$name.csv"), ','; header=true)
    column(key) = Float64.(table[:, findfirst(==(key), vec(header))])
    return (; alpha=column("alpha"), beta=column("beta"), CL=column("CL"),
            CD=column("CD"), CS=column("CS"))
end

"""
    v3_model(; kwargs...) -> (body_aero, solver, spanwise)

The V3 kite of `vsm_settings.yaml` and its solver, with `kwargs` in place of its settings.
"""
function v3_model(; kwargs...)
    settings = VSMSettings(joinpath(V3_DIR, "vsm_settings.yaml"); data_prefix=false)
    settings.wings[1].geometry_file = joinpath(pkgdir(VortexStepMethod),
                                               settings.wings[1].geometry_file)
    wing = Wing(settings)
    refine!(wing)
    body_aero = BodyAerodynamics([wing])
    VortexStepMethod.reinit!(body_aero)
    solver = Solver(settings; kwargs...)
    return body_aero, solver, collect(wing.spanwise_direction)
end

"""
    wind_axis_coefficients(sol, va, spanwise) -> (CL, CD, CS)

Lift, drag and side force coefficients of `sol` in the axes of the inflow `va`, as the
wind tunnel reports them.
"""
function wind_axis_coefficients(sol, va, spanwise)
    (; dir_lift, dir_side) = prescribed_va_directions(va, spanwise)
    coeffs = sol.force_coeffs
    return dot(coeffs, dir_lift), dot(coeffs, normalize(va)), dot(coeffs, dir_side)
end

"""
    model_sweep(body_aero, solver, spanwise, alphas, betas; separation_start=nothing)
        -> NamedTuple

`CL`, `CD`, `CS`, the mean separation and whether the solve converged, of the model at
each pair of `alphas` and `betas` [deg], in order, each solve settling from
`separation_start` where it is given.
"""
function model_sweep(body_aero, solver, spanwise, alphas, betas; separation_start=nothing)
    CL, CD, CS, separation = (zeros(length(alphas)) for _ in 1:4)
    converged = falses(length(alphas))
    for (i, (alpha, beta)) in enumerate(zip(alphas, betas))
        va = apparent_wind(deg2rad(alpha), deg2rad(beta), V3_TUNNEL_SPEED)
        set_va!(body_aero, va)
        sol = solve!(solver, body_aero; separation_start)
        converged[i] = solver.lr.converged
        CL[i], CD[i], CS[i] = wind_axis_coefficients(sol, va, spanwise)
        separation[i] = sum(sol.separation_dist) / length(sol.separation_dist)
    end
    return (; alpha=collect(alphas), beta=collect(betas), CL, CD, CS, separation,
            converged)
end

"""
    v3_validation() -> NamedTuple

The wind-tunnel sweeps and the model at the same angles: in angle of attack from zero
circulation (`seed`) and settled from `attached` and `stalled` flow, and in sideslip at
7.4° and 12.5°.
"""
function v3_validation()
    tunnel = (alpha=tunnel_sweep("alpha_sweep_beta_00_0_Poland_2025_Rey_5e5"),
              beta_7=tunnel_sweep("beta_sweep_alpha_07_4_Poland_2025_Rey_5e5"),
              beta_12=tunnel_sweep("beta_sweep_alpha_12_5_Poland_2025_Rey_5e5"))
    alphas = tunnel.alpha.alpha
    model = v3_model()
    seed = model_sweep(model..., alphas, zero(alphas))
    attached = model_sweep(model..., alphas, zero(alphas); separation_start=1)
    stalled = model_sweep(model..., alphas, zero(alphas); separation_start=0)
    beta_7 = model_sweep(model..., tunnel.beta_7.alpha, tunnel.beta_7.beta)
    beta_12 = model_sweep(model..., tunnel.beta_12.alpha, tunnel.beta_12.beta)
    return (; tunnel, seed, attached, stalled, beta_7, beta_12)
end

"""
    v3_stall_branches(; alphas=5:0.5:35) -> NamedTuple

Sweeps of the V3 kite over `alphas` [deg] `up` and back `down`, each solve starting from
the last one's circulation, and over `alphas` in both directions with every solve settled
from `attached` flow and from `stalled` flow: `(; up, down)` each, in ascending angle.
"""
function v3_stall_branches(; alphas=5:0.5:35)
    model = v3_model(; use_gamma_prev=true)
    there_and_back = [alphas; reverse(alphas)]
    function both_ways(; kwargs...)
        sweep = model_sweep(model..., there_and_back, zero(there_and_back); kwargs...)
        all(sweep.converged) || error("A solve of the V3 sweep did not converge.")
        n = length(alphas)
        return (; up=sweep.CL[1:n], down=reverse(sweep.CL[(n + 1):end]))
    end
    return (; alphas, seed=both_ways(), attached=both_ways(; separation_start=1),
            stalled=both_ways(; separation_start=0))
end

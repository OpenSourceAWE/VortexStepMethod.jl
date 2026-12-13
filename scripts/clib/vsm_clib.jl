# C entry points to the VSM solve of the TU Delft V3 kite, compiled into a shared library
# by build_clib.jl. The wing is built when the library is built; the library solves it.
module VSMCLib

using VortexStepMethod

"""
    v3_kite() -> (body_aero, solver)

The TU Delft V3 kite at its inflow and its solver, as
`data/TUDELFT_V3_KITE/vsm_settings.yaml` sets them, but at the default tolerance and the
fastest relaxation factor that converges without a retry at 0-10° angle of attack.
"""
function v3_kite()
    package_dir = dirname(dirname(@__DIR__))
    settings = VSMSettings(joinpath(package_dir, "data", "TUDELFT_V3_KITE",
        "vsm_settings.yaml"); data_prefix=false)
    settings.wings[1].geometry_file = joinpath(package_dir,
        settings.wings[1].geometry_file)
    wing = Wing(settings)
    refine!(wing)
    body_aero = BodyAerodynamics([wing])
    set_va!(body_aero, settings)
    solver = Solver(settings; relaxation_factor=0.035, rtol=1e-5,
        reference_point=[0.422646, 0.0, 9.3667])
    return body_aero, solver
end

const BODY_AERO, SOLVER = v3_kite()
const N_PANELS = length(BODY_AERO.panels)
const N_SECTIONS = VortexStepMethod.n_unrefined_sections(BODY_AERO)
const N_RESULTS = 6 + N_SECTIONS

wrap(pointer::Ptr{T}, dims...) where {T} = unsafe_wrap(Array, pointer, dims)

const CONVERGED, NOT_CONVERGED, JULIA_ERROR = Int32(0), Int32(1), Int32(2)

Base.@ccallable vsm_n_panels()::Int64 = N_PANELS
Base.@ccallable vsm_n_sections()::Int64 = N_SECTIONS

"""
    vsm_solve(va, omega, force, moment, gamma) -> Int32

Solve at apparent wind `va` [m/s] and body rates `omega` [rad/s] (3 each), writing the
force [N], the moment [Nm] about the reference point (3 each) and the circulation of each
panel [m²/s]. Returns 0 when converged, 1 when not, and 2 with the outputs unfinished when
Julia threw an error, as it does without wind.
"""
Base.@ccallable function vsm_solve(va::Ptr{Cdouble}, omega::Ptr{Cdouble},
        force::Ptr{Cdouble}, moment::Ptr{Cdouble}, gamma::Ptr{Cdouble})::Int32
    try
        set_va!(BODY_AERO, wrap(va, 3), wrap(omega, 3))
        solution = solve!(SOLVER, BODY_AERO)
        wrap(force, 3) .= solution.force
        wrap(moment, 3) .= solution.moment
        wrap(gamma, N_PANELS) .= SOLVER.lr.gamma_new
        return SOLVER.lr.converged ? CONVERGED : NOT_CONVERGED
    catch
        return JULIA_ERROR
    end
end

"""
    vsm_jacobian(va, omega, jacobian, results) -> Int32

Derivatives of the force, the moment and the moment of each unrefined section (rows)
with respect to `[va; omega]` (6 columns), column-major into `jacobian`, and their values
into `results`, by finite differences. Returns 0 when every solve converged, 1 when not,
and 2 with the outputs unfinished when Julia threw an error.
"""
Base.@ccallable function vsm_jacobian(va::Ptr{Cdouble}, omega::Ptr{Cdouble},
        jacobian::Ptr{Cdouble}, results::Ptr{Cdouble})::Int32
    try
        jac, values, converged = linearize(SOLVER, BODY_AERO,
            [wrap(va, 3); wrap(omega, 3)];
            theta_idxs=nothing, va_vec_idxs=1:3, omega_idxs=4:6, backend=nothing)
        wrap(jacobian, N_RESULTS, 6) .= jac
        wrap(results, N_RESULTS) .= values
        return converged ? CONVERGED : NOT_CONVERGED
    catch
        return JULIA_ERROR
    end
end

end

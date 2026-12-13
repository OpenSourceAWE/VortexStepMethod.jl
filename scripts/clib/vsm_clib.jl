# C entry points to the VSM solve, compiled into a shared library by build_clib.jl. The
# panel count and the solver settings are those of the TU Delft V3 kite, fixed when the
# library is built; the wing itself is passed in as arrays at run time.
module VSMCLib

using VortexStepMethod

const PACKAGE_DIR = dirname(dirname(@__DIR__))

"""
    v3_settings() -> VSMSettings

The settings of the TU Delft V3 kite, `data/TUDELFT_V3_KITE/vsm_settings.yaml`.
"""
function v3_settings()
    settings = VSMSettings(joinpath(PACKAGE_DIR, "data", "TUDELFT_V3_KITE",
        "vsm_settings.yaml"); data_prefix=false)
    settings.wings[1].geometry_file = joinpath(PACKAGE_DIR,
        settings.wings[1].geometry_file)
    return settings
end

const SETTINGS = v3_settings()
const N_PANELS = SETTINGS.wings[1].n_panels

"""
    v3_kite() -> body_aero

The TU Delft V3 kite from its YAML geometry, at the inflow of [`SETTINGS`](@ref).
"""
function v3_kite()
    wing = Wing(SETTINGS)
    body_aero = BodyAerodynamics([wing])
    set_va!(body_aero, SETTINGS)
    return body_aero
end

"""
    wing_arrays(body_aero) -> (le, te, alpha, cl, cd, cm)

The unrefined sections of the first wing of `body_aero` as the arrays
[`wing_from_arrays`](@ref) takes.
"""
function wing_arrays(body_aero)
    sections = body_aero.wings[1].unrefined_sections
    polar(i) = reduce(hcat, [section.aero_data[i] for section in sections])
    return (reduce(hcat, [section.LE_point for section in sections]),
        reduce(hcat, [section.TE_point for section in sections]),
        copy(sections[1].aero_data[1]), polar(2), polar(3), polar(4))
end

"""
    wing_from_arrays(le, te, alpha, cl, cd, cm) -> body_aero

A wing from its leading and trailing edge points `le`, `te` (3 × n sections) [m] and one
polar per section on the shared angles `alpha` [rad], `cl`, `cd`, `cm` (angles × sections),
panelled as [`SETTINGS`](@ref) sets it, at its inflow.
"""
function wing_from_arrays(le::AbstractMatrix{Float64}, te::AbstractMatrix{Float64},
        alpha::AbstractVector{Float64}, cl::AbstractMatrix{Float64},
        cd::AbstractMatrix{Float64}, cm::AbstractMatrix{Float64})
    wing_settings = SETTINGS.wings[1]
    wing = Wing(Val(N_PANELS), Val(POLAR_VECTORS);
        spanwise_distribution=wing_settings.spanwise_panel_distribution,
        spanwise_direction=wing_settings.spanwise_direction,
        remove_nan=wing_settings.remove_nan,
        use_prior_polar=wing_settings.use_prior_polar,
        billowing_percentage=wing_settings.billowing_percentage,
        crease_frac=wing_settings.crease_frac)
    for i in axes(le, 2)
        add_section!(wing, le[:, i], te[:, i], POLAR_VECTORS,
            (Vector(alpha), cl[:, i], cd[:, i], cm[:, i]))
    end
    refine!(wing)
    body_aero = BodyAerodynamics(Val(N_PANELS), [wing])
    set_va!(body_aero, SETTINGS)
    return body_aero
end

const BODY_AERO = Ref(wing_from_arrays(wing_arrays(v3_kite())...))

"""
The solver of [`SETTINGS`](@ref), but at the default tolerance and the fastest relaxation
factor that converges without a retry on the V3 kite at 0-10° angle of attack.
"""
const SOLVER = Solver(SETTINGS; relaxation_factor=0.035, rtol=1e-5,
    reference_point=[0.422646, 0.0, 9.3667])

const N_SECTIONS = VortexStepMethod.n_unrefined_sections(BODY_AERO[])
const N_RESULTS = 6 + N_SECTIONS

wrap(pointer::Ptr{T}, dims...) where {T} = unsafe_wrap(Array, pointer, dims)

const CONVERGED, NOT_CONVERGED, JULIA_ERROR = Int32(0), Int32(1), Int32(2)
const WING_SET, WRONG_N_SECTIONS = Int32(0), Int32(3)

Base.@ccallable vsm_n_panels()::Int64 = N_PANELS
Base.@ccallable vsm_n_sections()::Int64 = N_SECTIONS

"""
    vsm_set_wing(n_sections, le, te, n_alpha, alpha, cl, cd, cm) -> Int32

Replace the wing by one of `n_sections` sections with leading and trailing edge points
`le`, `te` (3 × n_sections, column-major) [m] and polars on the shared angles `alpha`
(`n_alpha`) [rad], `cl`, `cd`, `cm` (n_alpha × n_sections, column-major). Returns 0 when
set. The wing stays as it was on 2, when Julia threw an error, and on 3, when `n_sections`
is not the section count the library was built for.
"""
Base.@ccallable function vsm_set_wing(n_sections::Int64, le::Ptr{Cdouble},
        te::Ptr{Cdouble}, n_alpha::Int64, alpha::Ptr{Cdouble}, cl::Ptr{Cdouble},
        cd::Ptr{Cdouble}, cm::Ptr{Cdouble})::Int32
    n_sections == N_SECTIONS || return WRONG_N_SECTIONS
    try
        BODY_AERO[] = wing_from_arrays(wrap(le, 3, n_sections), wrap(te, 3, n_sections),
            wrap(alpha, n_alpha), wrap(cl, n_alpha, n_sections),
            wrap(cd, n_alpha, n_sections), wrap(cm, n_alpha, n_sections))
        return WING_SET
    catch
        return JULIA_ERROR
    end
end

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
        body_aero = BODY_AERO[]
        set_va!(body_aero, wrap(va, 3), wrap(omega, 3))
        solution = solve!(SOLVER, body_aero)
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
        jac, values, converged = linearize(SOLVER, BODY_AERO[],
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


"""
    VSMSolution

Struct for storing the solution of the [`solve!`](@ref) function. Must contain all info needed by `KiteModels.jl`.

# Naming Convention
- Variables ending in `_dist`: Per-panel distributions (length P, one value per panel)
- Variables ending in `_unrefined_dist`: Per-unrefined-section distributions (length U, averaged values per unrefined section)

# Attributes
- `width_dist`::Vector{Float64}: Width of the panels [m]
- `alpha_dist`::Vector{Float64}: Angle of attack of each panel relative to the apparent wind [rad]
- cl_dist::Vector{Float64}: Lift coefficients of the panels [-]
- cd_dist::Vector{Float64}: Drag coefficients of the panels [-]
- cm_dist::Vector{Float64}: Pitching moment coefficients of the panels [-]
- lift_dist::Vector{Float64}: Lift force per unit span of the panels [N/m]
- drag_dist::Vector{Float64}: Drag force per unit span of the panels [N/m]
- panel_moment_dist::Vector{Float64}: Pitching moment per unit span about y_airf [Nm/m]
- `f_body_3D`::Matrix{Float64}: Matrix of the aerodynamic forces (x, y, z vectors) [N]
- `m_body_3D`::Matrix{Float64}: Matrix of the aerodynamic moments [Nm]
- `f_attached_trailed`::Matrix{Float64}: Part of `f_body_3D` from
    [`attached_trailed_loads!`](@ref) [N]
- `gamma_distribution`::Union{Nothing, Vector{Float64}}: Vector containing the panel circulations.
- `gamma_converged`::Union{Nothing, Vector{Float64}}: `gamma_distribution` of the last solve
    that converged, kept when a solve misses; `nothing` before the first one [m²/s]
- force::MVec3: Aerodynamic force vector in the KA frame [N]
- moment::MVec3: Aerodynamic moments [Mx, My, Mz] around the reference point [Nm]
- force_coeffs::MVec3: Aerodynamic force coefficients [CFx, CFy, CFz] [-]
- `moment_coeffs`::MVec3: Aerodynamic moment coefficients [CMx, CMy, CMz] [-]
- `lift`, `drag`, `side`¹: Total force along the lift, drag and side directions of the
  reference inflow `va_ref_vec` [N]
- `cl`, `cd`, `cs`¹: `lift`, `drag` and `side` divided by `q_ref * projected_area` [-]
- `cl_distribution`, `cd_distribution`, `cs_distribution`¹::Vector{Float64}: Panel force
  along the lift, drag and side directions of the panel's own inflow, divided by its
  dynamic pressure and area [-], `NaN` on a panel without inflow; unlike `cl_dist` and
  `cd_dist`, these include every force term
- `alpha_uncorrected`::Vector{Float64}: Angle of attack of each panel at its evaluation
  point, before the aerodynamic-center correction [rad]
- `va_ref_vec`::MVec3: Area-weighted reference inflow velocity [m/s]
- `q_ref`: Dynamic pressure of `va_ref_vec` [Pa]
- `rey`: Reynolds number of `va_ref_vec` on the reference chord [-]
- `area_all_panels`: Sum of the panel areas [m²]
- `projected_area`: Projected area of the body [m²]
- `wing_span`¹: Span along the first wing's spanwise direction [m]
- `aspect_ratio_projected`¹: `wing_span^2 / projected_area` [-]
- `center_of_pressure`¹::MVec3: Point where the line of action of `force` crosses a
  panel, `NaN` where it crosses none [m]
- `panel_cp_locations`¹::Vector{MVec3}: Center of pressure of each panel [m]
- `moment_dist`::Vector{Float64}: Pitching moments around the spanwise vector of each panel. [Nm]
- `moment_coeff_dist`::Vector{Float64}: Pitching moment coefficient around the spanwise vector of each panel. [-]
- `moment_unrefined_dist`::MVector{U, Float64}: Pitching moment per unrefined section,
  summed over its panels [Nm]
- `cl_unrefined_dist`::MVector{U, Float64}: Area-weighted mean lift coefficient
  per unrefined section [-]
- `cd_unrefined_dist`::MVector{U, Float64}: Area-weighted mean drag coefficient
  per unrefined section [-]
- `cm_unrefined_dist`::MVector{U, Float64}: Area-weighted mean airfoil moment coefficient
  per unrefined section [-]
- `moment_coeff_unrefined_dist`::MVector{U, Float64}: Summed `moment_frac`-referenced pitching-moment coefficient per unrefined section [-]
- `alpha_unrefined_dist`::MVector{U, Float64}: Area-weighted mean angle of attack
  per unrefined section [rad]
- `solver_status`::SolverStatus: enum, see [`SolverStatus`](@ref)

¹ Kept at its last value when the solver's `calc_only_f_and_gamma` is set.
"""
@with_kw mutable struct VSMSolution{P, U, T}
    ### private vectors of solve_base!
    _y_airf_dist::Matrix{T} = zeros(T, P, 3)
    _z_airf_dist::Matrix{T} = zeros(T, P, 3)
    va_vec_dist::Matrix{T} = zeros(T, P, 3)
    _chord_dist::Vector{T} = zeros(T, P)
    ### end of private vectors
    width_dist::Vector{T} = zeros(T, P)
    panel_area_dist::Vector{T} = zeros(T, P)
    alpha_dist::Vector{T} = zeros(T, P)
    alpha_geometric_dist::Vector{T} = zeros(T, P)
    cl_dist::Vector{T} = zeros(T, P)
    cd_dist::Vector{T} = zeros(T, P)
    cm_dist::Vector{T} = zeros(T, P)
    lift_dist::Vector{T} = zeros(T, P)
    drag_dist::Vector{T} = zeros(T, P)
    panel_moment_dist::Vector{T} = zeros(T, P)
    f_body_3D::Matrix{T} = zeros(T, 3, P)
    m_body_3D::Matrix{T} = zeros(T, 3, P)
    f_attached_trailed::Matrix{T} = zeros(T, 3, P)
    gamma_distribution::Union{Nothing, Vector{T}} = nothing
    gamma_converged::Union{Nothing, Vector{T}} = nothing
    force::MVector{3, T} = zeros(MVector{3, T})
    moment::MVector{3, T} = zeros(MVector{3, T})
    force_coeffs::MVector{3, T} = zeros(MVector{3, T})
    moment_coeffs::MVector{3, T} = zeros(MVector{3, T})
    lift::T = zero(T)
    drag::T = zero(T)
    side::T = zero(T)
    cl::T = zero(T)
    cd::T = zero(T)
    cs::T = zero(T)
    cl_distribution::Vector{T} = zeros(T, P)
    cd_distribution::Vector{T} = zeros(T, P)
    cs_distribution::Vector{T} = zeros(T, P)
    alpha_uncorrected::Vector{T} = zeros(T, P)
    va_ref_vec::MVector{3, T} = zeros(MVector{3, T})
    q_ref::T = zero(T)
    rey::T = zero(T)
    area_all_panels::T = zero(T)
    projected_area::T = zero(T)
    wing_span::T = zero(T)
    aspect_ratio_projected::T = zero(T)
    center_of_pressure::MVector{3, T} = zeros(MVector{3, T})
    panel_cp_locations::Vector{MVector{3, T}} = [zeros(MVector{3, T}) for _ in 1:P]
    moment_dist::MVector{P, T} = zeros(MVector{P, T})
    moment_coeff_dist::MVector{P, T} = zeros(MVector{P, T})
    moment_unrefined_dist::MVector{U, T} = zeros(MVector{U, T})
    cl_unrefined_dist::MVector{U, T} = zeros(MVector{U, T})
    cd_unrefined_dist::MVector{U, T} = zeros(MVector{U, T})
    cm_unrefined_dist::MVector{U, T} = zeros(MVector{U, T})
    moment_coeff_unrefined_dist::MVector{U, T} = zeros(MVector{U, T})
    alpha_unrefined_dist::MVector{U, T} = zeros(MVector{U, T})
    x_airf_unrefined_dist::Vector{MVector{3, T}} = [zeros(MVector{3, T}) for _ in 1:U]
    y_airf_unrefined_dist::Vector{MVector{3, T}} = [zeros(MVector{3, T}) for _ in 1:U]
    z_airf_unrefined_dist::Vector{MVector{3, T}} = [zeros(MVector{3, T}) for _ in 1:U]
    va_vec_unrefined_dist::Vector{MVector{3, T}} = [zeros(MVector{3, T}) for _ in 1:U]
    chord_unrefined_dist::MVector{U, T} = zeros(MVector{U, T})
    width_unrefined_dist::MVector{U, T} = zeros(MVector{U, T})
    unrefined_count_dist::Vector{Int} = zeros(Int, U)
    solver_status::SolverStatus = FAILURE
end

# Output of the function gamma_loop!
@with_kw mutable struct LoopResult{P, T}
    converged::Bool                  = false
    gamma_new::MVector{P, T}         = zeros(MVector{P, T})
    alpha_dist::MVector{P, T}        = zeros(MVector{P, T})
    v_rel_dist::MVector{P, T}        = zeros(MVector{P, T})
    v_span_dist::MVector{P, T}       = zeros(MVector{P, T})
end

# Work buffers of the artificial viscosity, sized once per solver.
@with_kw struct ViscosityBuffers{P, T}
    laplacian::Matrix{T}        = build_spanwise_laplacian!(zeros(T, P, P), P)
    viscosity_matrix::Matrix{T} = zeros(T, P, P)
    lift_slope::Vector{T}       = zeros(T, P)
    mu_dist::Vector{T}          = zeros(T, P)
    gamma_target::Vector{T}     = zeros(T, P)
end

@with_kw struct BaseResult{P, T}
    va_dist::MVector{P, T} = zeros(MVector{P, T})
    va_unit_dist::Matrix{T} = zeros(T, P, 3)
end

@inline function check_reference_point(reference_point, ::Type{T}=Float64) where {T}
    msg = "reference_point must be a list/array with 3 numbers."
    reference_point isa AbstractVector || throw(ArgumentError(msg))
    length(reference_point) == 3 || throw(ArgumentError(msg))
    all(x -> x isa Number, reference_point) || throw(ArgumentError(msg))
    try
        return MVector{3, T}(reference_point[1], reference_point[2], reference_point[3])
    catch
        throw(ArgumentError(msg))
    end
end

"""
    Solver

Main solver structure for the Vortex Step Method. See also: [`solve!`](@ref)

# Attributes

## General settings
- `aerodynamic_model_type`::Model = VSM: The model type, see: [`Model`](@ref)
- density::Float64 = 1.225: Air density [kg/m³] 
- `max_iterations`::Int64 = 5000
- `rtol`::Float64 = 1e-5: Relative tolerance on the fixed-point residual
- `tol_reference_error`::Float64 = 0.001
- `relaxation_factor`::Union{Nothing, Float64} = nothing: Relaxation factor for convergence,
    `nothing` for 0.8 of [`relaxation_factor_limit`](@ref)

## Artificial viscosity settings
- `is_with_artificial_viscosity`::Bool = true: Apply the Li/Gaunaa spanwise artificial
    viscosity (TORQUE 2026) to post-stall panels in the LOOP solver
- `artificial_viscosity_factor`::Float64 = 0.035: Coefficient k in the viscosity scaling
    (the conservative envelope from the paper)

Both default to their [`SolverSettings`](@ref) values.

## Additional settings
- `type_initial_gamma_distribution`::InitialGammaDistribution = ZEROS: see: [`InitialGammaDistribution`](@ref)
- `use_gamma_prev`::Bool = true: start a solve handed no circulation from the last
    converged one
- `core_radius_fraction`::Float64 = 0.05: Bound vortex core cut-off, as a fraction of the
    filament length, following Damiani et al. (2019)
- mu::Float64 = 1.81e-5: Dynamic viscosity [N·s/m²]
- `is_only_f_and_gamma_output`::Bool = false: Whether `solve!` skips the fields of
  [`VSMSolution`](@ref) that only analysis reads, see [`SolverSettings`](@ref)
- `flow_curvature`::Bool = false: Add the thin-airfoil pitch-rate moment
    increment `-(π/4) q̂` to each section, see: [`flow_curvature_cm`](@ref)
- `is_with_viscous_drag_correction`::Bool = false: Add the spanwise-flow viscous drag
    and side force to each section, see: [`spanwise_flow_drag`](@ref)
- `is_with_attached_trailed_force`::Bool = true: Add the force on the chordwise trailed
    vortex segments bound to each panel, see: [`attached_trailed_loads!`](@ref)
- `reference_point`::MVec3 = [0.0, 0.0, 0.0]: Moment reference point in body frame

## Solution
sol::VSMSolution = VSMSolution(): The result of calling [`solve!`](@ref) 
"""
@with_kw mutable struct Solver{P, U, T}
    # General settings
    solver_type::SolverType = LOOP
    aerodynamic_model_type::Model = VSM
    density::T = T(1.225)
    max_iterations::Int64 = 5000
    rtol::T = T(1e-5)
    tol_reference_error::T = T(0.001)
    relaxation_factor::Union{Nothing, T} = nothing

    # Nonlin solver fields
    atol::T = T(1e-5)
    nonlin_jac::Matrix{T} = zeros(T, P, P)
    nonlin_residual::MVector{P, T} = zeros(MVector{P, T})
    nonlin_residual_perturbed::MVector{P, T} = zeros(MVector{P, T})
    nonlin_gamma_perturbed::MVector{P, T} = zeros(MVector{P, T})
    nonlin_ipiv::Vector{LinearAlgebra.BlasInt} = zeros(LinearAlgebra.BlasInt, P)

    # Li/Gaunaa spanwise artificial viscosity (TORQUE 2026) settings
    is_with_artificial_viscosity::Bool = SolverSettings().is_with_artificial_viscosity
    artificial_viscosity_factor::T = T(SolverSettings().artificial_viscosity_factor)

    # Additional settings
    type_initial_gamma_distribution::InitialGammaDistribution = ZEROS
    use_gamma_prev::Bool = true
    core_radius_fraction::T = T(0.05)
    mu::T = T(1.81e-5)
    is_only_f_and_gamma_output::Bool = false
    correct_aoa::Bool = true
    flow_curvature::Bool = false
    is_with_viscous_drag_correction::Bool = false
    is_with_attached_trailed_force::Bool = true
    reference_point::MVector{3, T} = zeros(MVector{3, T})

    # Intermediate results
    lr::LoopResult{P, T} = LoopResult{P, T}()
    br::BaseResult{P, T} = BaseResult{P, T}()
    viscosity::ViscosityBuffers{P, T} = ViscosityBuffers{P, T}()
    cache::Vector{PreallocationTools.LazyBufferCache{typeof(identity), typeof(identity)}} = [LazyBufferCache() for _ in 1:6]
    cache_base::Vector{PreallocationTools.LazyBufferCache{typeof(identity), typeof(identity)}}  = [LazyBufferCache()]
    cache_lin::Vector{PreallocationTools.LazyBufferCache{typeof(identity), typeof(identity)}} = [LazyBufferCache() for _ in 1:4]

    # Solution
    sol::VSMSolution{P, U, T} = VSMSolution{P, U, T}()
end

"""
    Solver(n_panels, n_unrefined_sections, T=Float64; reference_point=[0.0, 0.0, 0.0],
           kwargs...)
    Solver(settings::VSMSettings; kwargs...)

Build a [`Solver`](@ref) for `n_panels` panels and `n_unrefined_sections` unrefined
sections of element type `T`, with `kwargs` setting its fields. `settings` supplies the
counts from the `n_panels` and `geometry_file` of its wings, and from its
`solver_settings` the fields `kwargs` leaves unset. [`solve!`](@ref) throws a
`DimensionMismatch` for a body of other counts.

`Solver(body_aero; kwargs...)` and `Solver(body_aero, settings)` are deprecated.
"""
function Solver(n_panels::Integer, n_unrefined_sections::Integer, ::Type{T}=Float64;
        reference_point=[0.0, 0.0, 0.0], kwargs...) where {T}
    reference_point_checked = check_reference_point(reference_point, T)
    return Solver{Int(n_panels), Int(n_unrefined_sections), T}(;
        reference_point=reference_point_checked, kwargs...)
end

function Solver(settings::VSMSettings; kwargs...)
    n_panels = sum(wing.n_panels for wing in settings.wings)
    n_sections = sum(n_unrefined_sections, settings.wings)
    return Solver(n_panels, n_sections; solver_kwargs(settings.solver_settings)...,
        kwargs...)
end

function Solver(body_aero::BodyAerodynamics{P, W, T}; kwargs...) where {P, W, T}
    Base.depwarn("`Solver(body_aero; kwargs...)` is deprecated, use " *
        "`Solver(n_panels, n_unrefined_sections; kwargs...)` or " *
        "`Solver(settings; kwargs...)`.", :Solver; force=true)
    return Solver(P, n_unrefined_sections(body_aero), T; kwargs...)
end

function Solver(body_aero::BodyAerodynamics{P, W, T}, settings::VSMSettings
        ) where {P, W, T}
    Base.depwarn("`Solver(body_aero, settings)` is deprecated, use `Solver(settings)`.",
        :Solver; force=true)
    return Solver(P, n_unrefined_sections(body_aero), T;
        solver_kwargs(settings.solver_settings)...)
end

"""
    n_unrefined_sections(body_aero::BodyAerodynamics) -> Int

Number of unrefined sections summed over the wings of `body_aero`.
"""
n_unrefined_sections(body_aero::BodyAerodynamics) =
    sum(wing -> wing.n_unrefined_sections, body_aero.wings)

"""
    solver_kwargs(solver_settings::SolverSettings) -> NamedTuple

The [`Solver`](@ref) fields that `solver_settings` sets, as keyword arguments.
"""
function solver_kwargs(solver_settings::SolverSettings)
    return (
        solver_type=solver_settings.solver_type == "NONLIN" ? NONLIN : LOOP,
        aerodynamic_model_type=solver_settings.aerodynamic_model_type,
        density=solver_settings.density,
        max_iterations=solver_settings.max_iterations,
        rtol=solver_settings.rtol,
        tol_reference_error=solver_settings.tol_reference_error,
        relaxation_factor=solver_settings.relaxation_factor,
        is_with_artificial_viscosity=solver_settings.is_with_artificial_viscosity,
        artificial_viscosity_factor=solver_settings.artificial_viscosity_factor,
        type_initial_gamma_distribution=solver_settings.type_initial_gamma_distribution,
        use_gamma_prev=solver_settings.use_gamma_prev,
        core_radius_fraction=solver_settings.core_radius_fraction,
        mu=solver_settings.mu,
        is_only_f_and_gamma_output=solver_settings.calc_only_f_and_gamma,
        correct_aoa=solver_settings.correct_aoa,
        flow_curvature=solver_settings.flow_curvature,
        is_with_viscous_drag_correction=solver_settings.is_with_viscous_drag_correction,
        is_with_attached_trailed_force=solver_settings.is_with_attached_trailed_force,
    )
end

"""
    SolveFailure(msg)

Thrown by `solve!(...; throw_on_fail=true)` when the circulation loop missed the
solver's tolerances, or when the coefficients it assembled are not finite.
"""
struct SolveFailure <: Exception
    msg::String
end

Base.showerror(io::IO, failure::SolveFailure) = print(io, failure.msg)

"""
    finite_full(x) -> Bool

`true` if `x` is finite. A `ForwardDiff.Dual` needs every partial finite too, so
a non-finite *derivative* of a solve is caught as well as a non-finite value.
"""
finite_full(x::Real) = isfinite(x)
finite_full(x::ForwardDiff.Dual) =
    isfinite(ForwardDiff.value(x)) && all(isfinite, ForwardDiff.partials(x))

"""
    store_gamma!(stored, gamma)

Copy `gamma` into the vector `stored`, or into a new one where `stored` is `nothing`, and
return it.
"""
store_gamma!(::Nothing, gamma) = Vector(gamma)
store_gamma!(stored, gamma) = copyto!(stored, gamma)

"""
    solve!(solver::Solver, body_aero::BodyAerodynamics, gamma_distribution=nothing; 
          log=false, reference_point=solver.reference_point, moment_frac=0.1,
          throw_on_fail=false)

Main solving routine for the aerodynamic model. Reference point is in the kite aero body
(KA) frame. Fills and returns `solver.sol`.

# Arguments:
- solver::Solver: The solver to use, could be a VSM or LLT solver. See: [`Solver`](@ref)
- body_aero::BodyAerodynamics: The aerodynamic body. See: [`BodyAerodynamics`](@ref)
- gamma_distribution: Initial circulation vector, or `nothing` to start from the last
  converged circulation `solver.sol.gamma_converged` (`solver.use_gamma_prev`) or else the
  configured initial distribution; Length: Number of segments. [m²/s]

# Keyword Arguments:
- log=false: If true, print the number of iterations and other info.
- reference_point=solver.reference_point
- moment_frac=0.1: X-coordinate of normalized panel around which the moment distribution should be calculated.
- throw_on_fail=false: If true, throw a [`SolveFailure`](@ref) instead of returning a
  solution that missed the solver's tolerances or carries a non-finite coefficient.

# Returns
The solution of type [`VSMSolution`](@ref), whose `solver_status` is `FAILURE` when the
circulation loop missed the solver's tolerances. Its `gamma_converged` then still holds the
last converged circulation.
"""
function solve!(solver::Solver{P, U, T}, body_aero::BodyAerodynamics, gamma_distribution=nothing;
        log=false, reference_point=solver.reference_point, moment_frac=0.1,
        throw_on_fail=false) where {P, U, T}

    if isnothing(gamma_distribution) && solver.use_gamma_prev
        gamma_distribution = solver.sol.gamma_converged
    end
    solve_base!(solver, body_aero, gamma_distribution; log)
    gamma_new = solver.lr.gamma_new
    solver.sol.gamma_distribution = store_gamma!(solver.sol.gamma_distribution, gamma_new)
    if solver.lr.converged && all(finite_full, gamma_new)
        solver.sol.gamma_converged = store_gamma!(solver.sol.gamma_converged, gamma_new)
    end

    sol = calc_forces!(solver, body_aero; reference_point, moment_frac)
    throw_on_fail || return sol
    solver.lr.converged || throw(SolveFailure(
        "VSM solve did not converge in $(solver.max_iterations) iterations."))
    all(finite_full, sol.force_coeffs) && all(finite_full, sol.moment_coeffs) ||
        throw(SolveFailure("VSM solve assembled non-finite coefficients."))
    return sol
end

"""
    calc_forces!(solver::Solver, body_aero::BodyAerodynamics;
                 reference_point=solver.reference_point, moment_frac=0.1)

Assemble aerodynamic forces and moments from the circulation already converged
by [`solve_base!`](@ref) and stored in `solver`. Split out of [`solve!`](@ref).
"""
function calc_forces!(solver::Solver{P, U, T}, body_aero::BodyAerodynamics;
        reference_point=solver.reference_point, moment_frac=0.1) where {P, U, T}
    gamma_new = solver.lr.gamma_new

    # Initialize arrays
    cl_dist = solver.sol.cl_dist
    cd_dist = solver.sol.cd_dist
    cm_dist = solver.sol.cm_dist
    converged = solver.lr.converged
    alpha_dist = solver.lr.alpha_dist
    alpha_corrected = solver.sol.alpha_dist
    alpha_geometric_dist = solver.sol.alpha_geometric_dist
    v_rel_dist = solver.lr.v_rel_dist
    panels = body_aero.panels
   
    width_dist = solver.sol.width_dist
    solver.sol.moment_dist .= 0
    solver.sol.moment_coeff_dist .= 0
    moment_dist = solver.sol.moment_dist
    moment_coeff_dist = solver.sol.moment_coeff_dist
    density = solver.density
    aerodynamic_model_type = solver.aerodynamic_model_type

    # Calculate coefficients for each panel
    for (i, panel) in enumerate(panels)                                               # zero bytes
        cl_dist[i] = calculate_cl(panel, alpha_dist[i])
        cd_dist[i], cm_dist[i] = calculate_cd_cm(panel, alpha_dist[i])
        if solver.flow_curvature
            cm_dist[i] += flow_curvature_cm(
                body_aero.pitch_rate_dist[i], solver.sol._chord_dist[i],
                v_rel_dist[i])
        end
        width_dist[i] = panel.width

        va_vec = matrix_row(solver.sol.va_vec_dist, i)
        alpha_geometric_dist[i] = iszero(va_vec) ? NaN : inflow_angle(va_vec,
            matrix_row(solver.sol._y_airf_dist, i), matrix_row(solver.sol._z_airf_dist, i))
    end

    lift = solver.sol.lift_dist
    drag = solver.sol.drag_dist
    panel_moment_dist = solver.sol.panel_moment_dist

    # Calculate alpha corrections based on model type
    if solver.correct_aoa && aerodynamic_model_type == VSM      # 64 bytes
        update_effective_angle_of_attack!(
            alpha_corrected,
            body_aero,
            gamma_new,
            solver.core_radius_fraction,
            solver.sol.va_vec_dist,
            solver.br.va_dist,
            solver.br.va_unit_dist
        )
    else
        alpha_corrected .= alpha_dist
    end

    # Initialize result arrays
    area_all_panels = zero(T)
    panel_areas = solver.sol.panel_area_dist

    projected_area = body_aero.projected_area
    c_ref = body_aero.c_ref

    for (i, panel) in enumerate(panels)
        panel_area = panel.chord * panel.width
        area_all_panels += panel_area
        panel_areas[i] = panel_area

        axes = panel_axes(panel)
        dirs = panel_force_directions(axes, alpha_corrected[i])
        c_span = zero(T)
        if solver.is_with_viscous_drag_correction
            viscous = spanwise_flow_drag(v_rel_dist[i], solver.lr.v_span_dist[i],
                panel.chord, density, solver.mu)
            cd_dist[i] += viscous.delta_cd
            c_span = viscous.c_span
        end
        loads = panel_loads(axes, dirs,
            dynamic_pressure(density, density, v_rel_dist[i]),
            cl_dist[i], cd_dist[i], cm_dist[i]; c_span)
        lift[i] = loads.lift
        drag[i] = loads.drag
        panel_moment_dist[i] = loads.moment

        arm_to_panel = SVector{3, T}(panel.aero_center) - SVector{3, T}(reference_point)
        moment = loads.pitching_moment .* axes.y_airf .+ cross(arm_to_panel, loads.force)
        @inbounds for k in 1:3
            solver.sol.f_body_3D[k, i] = loads.force[k]
            solver.sol.m_body_3D[k, i] = moment[k]
        end

        arm = (moment_frac - 0.25) * panel.chord
        moment_dist[i] = dot(loads.force, axes.z_airf) * arm + loads.pitching_moment
    end
    if solver.is_with_attached_trailed_force
        attached_trailed_loads!(solver.sol.f_attached_trailed, solver.sol.m_body_3D,
            body_aero, gamma_new, density, solver.core_radius_fraction, reference_point)
        solver.sol.f_body_3D .+= solver.sol.f_attached_trailed
    else
        solver.sol.f_attached_trailed .= 0
    end

    # The inflow as handed in, without the turn rate: area-weighted when it is distributed.
    va_ref_vec = solver.sol.va_ref_vec
    if body_aero.has_distributed_va
        va_ref_vec .= _compute_reference_velocity_from_distribution(
            solver.sol.va_vec_dist,
            length(panels),
            panel_areas
        )
    else
        va_ref_vec .= body_aero.va_vec
    end
    va_ref = norm(va_ref_vec)
    va_ref > 0.0 || throw(ArgumentError("Reference freestream magnitude must be positive."))
    q_ref = 0.5 * density * va_ref^2
    solver.sol.q_ref = q_ref
    solver.sol.rey = density * va_ref * c_ref / solver.mu
    moment_coeff_dist .= moment_dist ./ (q_ref * projected_area * c_ref)

    # Only compute unrefined arrays if there are unrefined sections
    if length(solver.sol.moment_unrefined_dist) > 0
        moment_unrefined_dist = solver.sol.moment_unrefined_dist
        cl_unrefined_dist = solver.sol.cl_unrefined_dist
        cd_unrefined_dist = solver.sol.cd_unrefined_dist
        cm_unrefined_dist = solver.sol.cm_unrefined_dist
        moment_coeff_unrefined_dist = solver.sol.moment_coeff_unrefined_dist
        alpha_unrefined_dist = solver.sol.alpha_unrefined_dist
        x_airf_unrefined_dist = solver.sol.x_airf_unrefined_dist
        y_airf_unrefined_dist = solver.sol.y_airf_unrefined_dist
        z_airf_unrefined_dist = solver.sol.z_airf_unrefined_dist
        va_vec_unrefined_dist = solver.sol.va_vec_unrefined_dist
        chord_unrefined_dist = solver.sol.chord_unrefined_dist
        width_unrefined_dist = solver.sol.width_unrefined_dist
        unrefined_count_dist = solver.sol.unrefined_count_dist

        # Zero all unrefined arrays
        moment_unrefined_dist .= 0.0
        cl_unrefined_dist .= 0.0
        cd_unrefined_dist .= 0.0
        cm_unrefined_dist .= 0.0
        moment_coeff_unrefined_dist .= 0.0
        alpha_unrefined_dist .= 0.0
        for i in eachindex(x_airf_unrefined_dist)
            x_airf_unrefined_dist[i] .= 0.0
            y_airf_unrefined_dist[i] .= 0.0
            z_airf_unrefined_dist[i] .= 0.0
            va_vec_unrefined_dist[i] .= 0.0
        end
        chord_unrefined_dist .= 0.0
        width_unrefined_dist .= 0.0
        fill!(unrefined_count_dist, 0)

        for (wing_idx, wing) in enumerate(body_aero.wings)
            if wing.n_unrefined_sections > 0
                section_range = unrefined_section_range(body_aero, wing_idx)
                wing_panels = panel_range(body_aero, wing_idx)
                for (local_panel_idx, panel_idx) in enumerate(wing_panels)
                    panel = body_aero.panels[panel_idx]
                    original_section_idx = wing.refined_panel_mapping[local_panel_idx]
                    target_unrefined_idx = section_range[original_section_idx]

                    area = panel.chord * panel.width

                    # Accumulate coefficients and moments
                    moment_unrefined_dist[target_unrefined_idx] += moment_dist[panel_idx]
                    cl_unrefined_dist[target_unrefined_idx] +=
                        solver.sol.cl_dist[panel_idx] * area
                    cd_unrefined_dist[target_unrefined_idx] +=
                        solver.sol.cd_dist[panel_idx] * area
                    cm_unrefined_dist[target_unrefined_idx] +=
                        solver.sol.cm_dist[panel_idx] * area
                    moment_coeff_unrefined_dist[target_unrefined_idx] += solver.sol.moment_coeff_dist[panel_idx]
                    alpha_unrefined_dist[target_unrefined_idx] +=
                        solver.sol.alpha_dist[panel_idx] * area

                    # Accumulate geometry
                    x_airf_unrefined_dist[target_unrefined_idx] .+= panel.x_airf
                    y_airf_unrefined_dist[target_unrefined_idx] .+= panel.y_airf
                    z_airf_unrefined_dist[target_unrefined_idx] .+= panel.z_airf
                    va_vec_unrefined_dist[target_unrefined_idx] .+= panel.va_vec
                    chord_unrefined_dist[target_unrefined_idx] += area
                    width_unrefined_dist[target_unrefined_idx] += panel.width

                    unrefined_count_dist[target_unrefined_idx] += 1
                end

                for target_unrefined_idx in section_range
                    if unrefined_count_dist[target_unrefined_idx] > 0
                        count = unrefined_count_dist[target_unrefined_idx]
                        area = chord_unrefined_dist[target_unrefined_idx]
                        cl_unrefined_dist[target_unrefined_idx] /= area
                        cd_unrefined_dist[target_unrefined_idx] /= area
                        cm_unrefined_dist[target_unrefined_idx] /= area
                        alpha_unrefined_dist[target_unrefined_idx] /= area
                        x_airf_unrefined_dist[target_unrefined_idx] ./= count
                        y_airf_unrefined_dist[target_unrefined_idx] ./= count
                        z_airf_unrefined_dist[target_unrefined_idx] ./= count
                        va_vec_unrefined_dist[target_unrefined_idx] ./= count
                        chord_unrefined_dist[target_unrefined_idx] =
                            area / width_unrefined_dist[target_unrefined_idx]
                    end
                end
            end
        end
    end

    # update the result struct
    solver.sol.force .= 0.0
    solver.sol.moment .= 0.0
    @inbounds for i in 1:length(panels)
        for k in 1:3
            solver.sol.force[k] += solver.sol.f_body_3D[k, i]
            solver.sol.moment[k] += solver.sol.m_body_3D[k, i]
        end
    end
    solver.sol.force_coeffs .= solver.sol.force ./ (q_ref * projected_area)
    solver.sol.moment_coeffs .= solver.sol.moment ./ (q_ref * projected_area * c_ref)
    solver.sol.alpha_uncorrected .= alpha_dist
    solver.sol.area_all_panels = area_all_panels
    solver.sol.projected_area = projected_area
    solver.is_only_f_and_gamma_output ||
        analysis_fields!(solver.sol, body_aero, density, reference_point)
    if converged
        # TODO: Check if the result if feasible if converged
        solver.sol.solver_status = FEASIBLE
    else
        solver.sol.solver_status = FAILURE
    end

    return solver.sol
end

"""
    analysis_fields!(sol::VSMSolution, body_aero::BodyAerodynamics, density,
                     reference_point)

Fill the fields of `sol` that `calc_only_f_and_gamma` skips: `wing_span`,
`aspect_ratio_projected`, both centers of pressure, and `lift`, `drag`, `side`, `cl`, `cd`,
`cs` and their `_distribution`s, which project the panel forces `sol.f_body_3D` on the
lift, drag and side directions of the reference inflow `sol.va_ref_vec` and of each
panel's own inflow.
"""
function analysis_fields!(sol::VSMSolution, body_aero::BodyAerodynamics, density,
        reference_point)
    reference_spanwise = SVector{3}(body_aero.wings[1].spanwise_direction)
    sol.wing_span = calculate_span(body_aero.wings, reference_spanwise)
    sol.aspect_ratio_projected = sol.wing_span^2 / sol.projected_area
    find_center_of_pressure!(sol.center_of_pressure, body_aero, sol.force, sol.moment,
        reference_point)
    compute_panel_center_of_pressures!(sol.panel_cp_locations, body_aero, sol.f_body_3D,
        sol.m_body_3D, reference_point)
    va_ref = SVector{3}(sol.va_ref_vec)
    va_ref_unit = va_ref / norm(va_ref)
    reference_dirs = prescribed_va_directions(va_ref, reference_spanwise)
    lift = drag = side = zero(sol.q_ref)
    for (wing_idx, wing) in enumerate(body_aero.wings)
        spanwise_unit = SVector{3}(wing.spanwise_direction)
        for i in panel_range(body_aero, wing_idx)
            attached = SVector{3}(sol.f_attached_trailed[1, i],
                sol.f_attached_trailed[2, i], sol.f_attached_trailed[3, i])
            force = SVector{3}(sol.f_body_3D[1, i], sol.f_body_3D[2, i],
                sol.f_body_3D[3, i]) - attached
            panel_va = SVector{3}(sol.va_vec_dist[i, 1], sol.va_vec_dist[i, 2],
                sol.va_vec_dist[i, 3])
            va_panel = norm(panel_va)
            panel_drag = dot(force, panel_va) / va_panel
            wing_dirs = prescribed_va_directions(panel_va, spanwise_unit)
            body_dirs = prescribed_va_directions(panel_va, reference_spanwise)

            lift += dot(force, body_dirs.dir_lift) *
                dot(body_dirs.dir_lift, reference_dirs.dir_lift) +
                dot(attached, reference_dirs.dir_lift)
            drag += panel_drag * dot(panel_va, va_ref_unit) / va_panel +
                dot(attached, va_ref_unit)
            side += dot(force, body_dirs.dir_side) *
                dot(body_dirs.dir_side, reference_dirs.dir_side) +
                dot(attached, reference_dirs.dir_side)

            q_area = dynamic_pressure(density, density, va_panel) * sol.panel_area_dist[i]
            sol.cl_distribution[i] = dot(force, wing_dirs.dir_lift) / q_area
            sol.cd_distribution[i] = panel_drag / q_area
            sol.cs_distribution[i] = dot(force, wing_dirs.dir_side) / q_area
        end
    end
    q_area_ref = sol.q_ref * sol.projected_area
    sol.lift, sol.drag, sol.side = lift, drag, side
    sol.cl, sol.cd, sol.cs = lift / q_area_ref, drag / q_area_ref, side / q_area_ref
    return nothing
end

@inline @inbounds function calc_norm_dist!(va_dist, va_vec_dist)
    for i in axes(va_vec_dist, 1)
        va_dist[i] = sqrt(
            va_vec_dist[i,1]^2 + va_vec_dist[i,2]^2 +
            va_vec_dist[i,3]^2)
    end
end

"""
    check_dimensions(solver::Solver, body_aero::BodyAerodynamics)

Throw a `DimensionMismatch` unless `solver` was built for as many panels and unrefined
sections as `body_aero` has.
"""
function check_dimensions(::Solver{P, U}, body_aero::BodyAerodynamics) where {P, U}
    n_panels = length(body_aero.panels)
    n_sections = n_unrefined_sections(body_aero)
    n_panels == P && n_sections == U || throw(DimensionMismatch(
        "Solver built for $P panels and $U unrefined sections is given a body_aero " *
        "with $n_panels panels and $n_sections unrefined sections"))
    return nothing
end

"""
    solve_base!(solver::Solver, body_aero::BodyAerodynamics, gamma_distribution=nothing;
                log=false)

Converge the circulation distribution and leave it in `solver.lr.gamma_new`, without
turning it into forces. Fills the solver's panel arrays, builds the AIC matrices,
starts from `gamma_distribution` (or an elliptical/zero guess when it is `nothing`) and
iterates; a `LOOP` solver that fails to converge retries once with half the relaxation
factor. The circulation half of [`solve!`](@ref), paired with [`calc_forces!`](@ref).
Returns `nothing`.
"""
function solve_base!(solver::Solver{P, U, T}, body_aero::BodyAerodynamics, gamma_distribution=nothing;
               log=false) where {P, U, T}
    
    # check arguments
    check_dimensions(solver, body_aero)
    isnothing(body_aero.panels[1].va_vec) && throw(ArgumentError(
        "Inflow conditions are not set, use set_va!(body_aero, va_vec)"))
    
    # Initialize variables
    panels = body_aero.panels
    n_panels = length(panels)
    relaxation_factor = isnothing(solver.relaxation_factor) ?
        0.8 * relaxation_factor_limit(panels, solver.aerodynamic_model_type) :
        solver.relaxation_factor
    
    # Clear arrays
    solver.sol._y_airf_dist .= 0
    solver.sol._z_airf_dist .= 0
    solver.sol.va_vec_dist .= 0
    solver.sol._chord_dist .= 0

    # Fill arrays from panels
    for (i, panel) in enumerate(panels)
        @inbounds for k in 1:3
            solver.sol._y_airf_dist[i, k] = panel.y_airf[k]
            solver.sol._z_airf_dist[i, k] = panel.z_airf[k]
            solver.sol.va_vec_dist[i, k] = panel.va_vec[k]
        end
        solver.sol._chord_dist[i] = panel.chord
    end

    # Calculate unit vectors
    calc_norm_dist!(solver.br.va_dist, solver.sol.va_vec_dist)
    @inbounds for i in 1:n_panels
        inv_norm = 1.0 / solver.br.va_dist[i]
        for k in 1:3
            solver.br.va_unit_dist[i, k] =
                solver.sol.va_vec_dist[i, k] * inv_norm
        end
    end

    # Calculate AIC matrices
    calculate_AIC_matrices!(body_aero, solver.aerodynamic_model_type,
        solver.core_radius_fraction, solver.br.va_dist, solver.br.va_unit_dist)

    # Initialize gamma distribution
    gamma_initial = solver.cache_base[1][solver.sol._chord_dist]
    if isnothing(gamma_distribution)
        if solver.type_initial_gamma_distribution == ELLIPTIC
            calculate_circulation_distribution_elliptical_wing(gamma_initial, body_aero)
        else
            gamma_initial .= 0
        end
    else
        length(gamma_distribution) == n_panels || 
            throw(ArgumentError("gamma_distribution length must match number of panels"))
        gamma_initial .= gamma_distribution
    end

    @debug "Initial gamma_new: $gamma_initial"
    solver.lr.gamma_new .= gamma_initial
    # Run main iteration loop
    warm_start = !isnothing(gamma_distribution)
    gamma_loop!(solver, body_aero, panels, relaxation_factor; log, warm_start)
    # Try again with reduced relaxation factor if not converged
    if solver.solver_type == LOOP && !solver.lr.converged && relaxation_factor > 1e-3
        log && @warn "Running again with half the relaxation_factor = $(relaxation_factor/2)"
        solver.lr.gamma_new .= gamma_initial
        gamma_loop!(solver, body_aero, panels, relaxation_factor/2; log, warm_start)
    end

    nothing
end

@inline smooth_sqrt(x) = sqrt(x + 1e-30)

@inline function update_gamma_candidate!(
    gamma_out,
    gamma_in,
    solver::Solver,
    panels::AbstractVector{<:Panel},
    n_panels::Int,
    AIC_x,
    AIC_y,
    AIC_z,
    velocity_view_x,
    velocity_view_y,
    velocity_view_z,
    va_vec_dist,
    induced_velocity_all,
    relative_velocity_dist,
    y_airf_dist,
    relative_velocity_crossz,
    z_airf_dist,
    cl_dist,
    chord_dist,
)
    mul!(velocity_view_x, AIC_x, gamma_in)
    mul!(velocity_view_y, AIC_y, gamma_in)
    mul!(velocity_view_z, AIC_z, gamma_in)

    relative_velocity_dist .= va_vec_dist .+ induced_velocity_all
    @inbounds for i in 1:n_panels
        ax = relative_velocity_dist[i,1]
        ay = relative_velocity_dist[i,2]
        az = relative_velocity_dist[i,3]
        bx = y_airf_dist[i,1]
        by = y_airf_dist[i,2]
        bz = y_airf_dist[i,3]
        relative_velocity_crossz[i,1] = ay*bz - az*by
        relative_velocity_crossz[i,2] = az*bx - ax*bz
        relative_velocity_crossz[i,3] = ax*by - ay*bx
    end

    @inbounds for i in 1:n_panels
        v_rel = matrix_row(relative_velocity_dist, i)
        y_airf = matrix_row(y_airf_dist, i)
        solver.lr.alpha_dist[i] = inflow_angle(v_rel, y_airf, matrix_row(z_airf_dist, i))
        solver.lr.v_span_dist[i] = dot(y_airf, v_rel)
    end

    @inbounds for i in 1:n_panels
        solver.lr.v_rel_dist[i] = smooth_sqrt(
            relative_velocity_crossz[i,1]^2 +
            relative_velocity_crossz[i,2]^2 +
            relative_velocity_crossz[i,3]^2)
    end

    for (i, (panel, alpha)) in enumerate(zip(panels, solver.lr.alpha_dist))
        cl_dist[i] = calculate_cl(panel, alpha)
    end
    gamma_out .= 0.5 .* solver.lr.v_rel_dist .* cl_dist .* chord_dist
    return nothing
end

"""
    relaxation_factor_limit(panels, model::Model)

Largest relaxation factor the `LOOP` solver is stable at in attached flow (Li, Gaunaa,
Pirrung & Lønbæk, TORQUE 2026, Eqs. 10-11), from the steepest positive lift slope and
chord-to-width ratio over `panels`, halved for `VSM` and clipped to `[1e-3, 1]`.
"""
function relaxation_factor_limit(panels, model::Model)
    ratio = zero(first(panels).chord)
    for panel in panels
        ratio = max(ratio, panel.chord / panel.width * steepest_lift_slope(panel))
    end
    limit = 2 / (1 + 0.25 * ratio)
    return clamp(model == VSM ? limit / 2 : limit, 1e-3, 1.0)
end

"""
    steepest_lift_slope(panel)

Steepest positive [`lift_slope`](@ref) of `panel`, sampled at the angles of its table for
`POLAR_VECTORS` and every degree from -40° to 50° for other polars.
"""
function steepest_lift_slope(panel)
    panel.aero_model == POLAR_VECTORS &&
        return steepest_lift_slope(panel, panel.cl_interp.itp.knots[1])
    return steepest_lift_slope(panel, deg2rad(-40.0):deg2rad(1.0):deg2rad(50.0))
end

function steepest_lift_slope(panel, angles)
    steepest = zero(panel.chord)
    for alpha in angles
        slope = lift_slope(panel, alpha)
        isfinite(slope) && (steepest = max(steepest, slope))
    end
    return steepest
end

"""
    build_spanwise_laplacian!(laplacian, n_panels)

Fill the `n_panels × n_panels` matrix `laplacian` with the discrete spanwise
Laplacian used by the Li/Gaunaa post-stall artificial-viscosity regularization.
Interior rows use the three-point stencil `gamma[i-1] - 2 gamma[i] + gamma[i+1]`;
the tip rows use the second-order closures of Li, Gaunaa, Pirrung & Lønbæk
(TORQUE 2026, Eq. 15) that enforce `gamma -> 0` at the wing tips. Panels are
assumed ordered consecutively along the span and approximately uniformly spaced.
Returns the matrix unchanged (all zeros) when `n_panels < 3`.
"""
function build_spanwise_laplacian!(laplacian, n_panels)
    laplacian .= 0
    n_panels < 3 && return laplacian
    @inbounds for i in 2:n_panels-1
        laplacian[i, i-1] = 1.0
        laplacian[i, i]   = -2.0
        laplacian[i, i+1] = 1.0
    end
    laplacian[1, 1] = -4.0
    laplacian[1, 2] = 4.0 / 3.0
    laplacian[n_panels, n_panels]   = -4.0
    laplacian[n_panels, n_panels-1] = 4.0 / 3.0
    return laplacian
end

"""
    local_lift_slope!(slopes, panels, alpha_dist, delta=deg2rad(0.5))

Per-panel local lift-curve slope `dCl/dalpha`, evaluated from each panel's own
2-D polar at its current effective angle of attack by central differences. The
slope turns negative in post-stall, which is what activates the
artificial-viscosity regularization in [`gamma_loop!`](@ref).
"""
function local_lift_slope!(slopes, panels, alpha_dist, delta=deg2rad(0.5))
    @inbounds for i in eachindex(panels)
        slopes[i] = lift_slope(panels[i], alpha_dist[i], delta)
    end
    return slopes
end

"""
    lift_slope(panel, alpha, delta=deg2rad(0.5))

Lift-curve slope `dCl/dalpha` [1/rad] of `panel`'s polar at `alpha`, by central differences
over `delta` [rad].
"""
lift_slope(panel, alpha, delta=deg2rad(0.5)) =
    (calculate_cl(panel, alpha + delta) - calculate_cl(panel, alpha - delta)) / (2delta)

"""
    VISCOSITY_RELAXATION

Fraction of the way the artificial viscosity moves towards the value the panels' angles
call for, per iteration of [`gamma_loop!`](@ref).
"""
const VISCOSITY_RELAXATION = 0.02

"""
    apply_artificial_viscosity!(gamma, buffers::ViscosityBuffers, panels, alpha_dist,
                                planform_area, factor; relaxation=VISCOSITY_RELAXATION)

Apply one implicit Li/Gaunaa artificial-viscosity step to `gamma` in place and return the
viscosity residual `max |(mu*_i - mu_i) (L gamma)_i|` [m²/s]. The viscosity the panels'
angles call for is `mu*_i = max(0, -factor * planform_area * Cl'_i / width_i^2)`, with the
local lift slope `Cl'_i` from [`local_lift_slope!`](@ref) evaluated at `alpha_dist`; the
`mu_dist` of `buffers` moves the fraction `relaxation` towards it. When any `mu_i > 0`,
`gamma` is replaced by the solution of `(I - diag(mu) L) gamma = gamma`, with `L` the
spanwise Laplacian of `buffers` (see [`build_spanwise_laplacian!`](@ref)).
"""
function apply_artificial_viscosity!(gamma, buffers::ViscosityBuffers, panels, alpha_dist,
        planform_area, factor; relaxation=VISCOSITY_RELAXATION)
    (; laplacian, viscosity_matrix, lift_slope, mu_dist, gamma_target) = buffers
    n_panels = length(panels)
    local_lift_slope!(lift_slope, panels, alpha_dist)
    mu_change = lift_slope
    any_stalled = false
    @inbounds for i in 1:n_panels
        mu_target = max(zero(eltype(mu_dist)),
                        -factor * planform_area * lift_slope[i] / panels[i].width^2)
        mu_change[i] = mu_target - mu_dist[i]
        mu_dist[i] += relaxation * mu_change[i]
        mu_dist[i] > 0 && (any_stalled = true)
    end
    any_stalled || return zero(eltype(gamma))
    gamma_target .= gamma
    one_t, zero_t = one(eltype(viscosity_matrix)), zero(eltype(viscosity_matrix))
    @inbounds for col in 1:n_panels, row in 1:n_panels
        viscosity_matrix[row, col] =
            (row == col ? one_t : zero_t) - mu_dist[row] * laplacian[row, col]
    end
    solve_tridiagonal!(gamma, viscosity_matrix, gamma_target)
    mul!(gamma_target, laplacian, gamma)
    return maximum(i -> abs(mu_change[i] * gamma_target[i]), 1:n_panels)
end

"""
    solve_tridiagonal!(x, A, b)

Solve `A x = b` for a diagonally dominant tridiagonal `A`, stored dense, by elimination
without pivoting. `A` and `b` are overwritten.
"""
function solve_tridiagonal!(x, A, b)
    n = length(b)
    @inbounds for i in 2:n
        factor = A[i, i-1] / A[i-1, i-1]
        A[i, i] -= factor * A[i-1, i]
        b[i] -= factor * b[i-1]
    end
    x[n] = b[n] / A[n, n]
    @inbounds for i in n-1:-1:1
        x[i] = (b[i] - A[i, i+1] * x[i+1]) / A[i, i]
    end
    return x
end

"""
    gamma_loop!(solver::Solver, AIC_x::Matrix{Float64},
              AIC_y::Matrix{Float64}, AIC_z::Matrix{Float64},
              panels::AbstractVector{<:Panel}, relaxation_factor::Float64; log=true,
              warm_start=false)

Main iteration loop for calculating circulation distribution.

Both solvers converge on the fixed-point residual `F(gamma) - gamma`, measured
relative to the largest circulation: the LOOP solver takes under-relaxed steps
towards `F(gamma)`, the NONLIN solver a Newton step with a finite-difference
Jacobian, backtracked until it reduces the residual.

When `solver.is_with_artificial_viscosity` is set, the LOOP solver replaces the
explicit target `F(gamma)` with the implicit Li/Gaunaa solution
`(I - diag(mu) L) gamma = F(gamma)` before relaxation, with `mu` relaxed towards its
post-stall value (see [`apply_artificial_viscosity!`](@ref)), and converges only once the
viscosity residual is within the same tolerance. `mu` starts from zero, or with `warm_start`
from the value the angles of the starting circulation call for.
"""
function gamma_loop!(
    solver::Solver{P, U, T},
    body_aero::BodyAerodynamics,
    panels::AbstractVector{<:Panel},
    relaxation_factor;
    log::Bool = true,
    warm_start::Bool = false
) where {P, U, T}
    va_vec_dist = solver.sol.va_vec_dist
    chord_dist = solver.sol._chord_dist
    y_airf_dist = solver.sol._y_airf_dist
    z_airf_dist = solver.sol._z_airf_dist
    solver.lr.converged   = false
    n_panels    = length(body_aero.panels)
    solver.lr.alpha_dist .= body_aero.alpha_dist
    solver.lr.v_rel_dist .= body_aero.v_rel_dist
    
    gamma                    = solver.cache[1][solver.lr.gamma_new]
    abs_gamma_new            = solver.cache[2][solver.lr.gamma_new]
    induced_velocity_all     = solver.cache[3][va_vec_dist]
    relative_velocity_dist   = solver.cache[4][va_vec_dist]
    relative_velocity_crossz = solver.cache[5][va_vec_dist]
    cl_dist                  = solver.cache[6][solver.lr.gamma_new]

    AIC_x = @view body_aero.AIC[:, :, 1]
    AIC_y = @view body_aero.AIC[:, :, 2]
    AIC_z = @view body_aero.AIC[:, :, 3]

    velocity_view_x = @view induced_velocity_all[:, 1]
    velocity_view_y = @view induced_velocity_all[:, 2]
    velocity_view_z = @view induced_velocity_all[:, 3]

    if solver.solver_type == NONLIN
        T <: ForwardDiff.Dual && error(
            "NONLIN solver does not support ForwardDiff in this release. " *
            "Use `solver_type=LOOP` for differentiable solves.")
        gamma_iter = solver.lr.gamma_new
        residual = solver.nonlin_residual
        residual_perturbed = solver.nonlin_residual_perturbed
        gamma_perturbed = solver.nonlin_gamma_perturbed
        jac = solver.nonlin_jac
        ipiv = solver.nonlin_ipiv
        relstep = sqrt(eps(Float64))
        abstep = sqrt(eps(Float64))

        update_gamma_candidate!(
            residual, gamma_iter, solver, panels, n_panels,
            AIC_x, AIC_y, AIC_z,
            velocity_view_x, velocity_view_y, velocity_view_z,
            va_vec_dist, induced_velocity_all, relative_velocity_dist,
            y_airf_dist, relative_velocity_crossz,
            z_airf_dist, cl_dist, chord_dist,
        )
        @inbounds for i in 1:n_panels
            residual[i] -= gamma_iter[i]
        end

        solver.lr.converged = false
        for iter in 1:solver.max_iterations
            @inbounds for j in 1:n_panels
                for i in 1:n_panels
                    gamma_perturbed[i] = gamma_iter[i]
                end
                step = max(abstep, relstep * abs(gamma_iter[j]))
                gamma_perturbed[j] += step
                update_gamma_candidate!(
                    residual_perturbed, gamma_perturbed, solver, panels, n_panels,
                    AIC_x, AIC_y, AIC_z,
                    velocity_view_x, velocity_view_y, velocity_view_z,
                    va_vec_dist, induced_velocity_all, relative_velocity_dist,
                    y_airf_dist, relative_velocity_crossz,
                    z_airf_dist, cl_dist, chord_dist,
                )
                inv_step = 1.0 / step
                for i in 1:n_panels
                    residual_perturbed[i] -= gamma_perturbed[i]
                    jac[i, j] = (residual_perturbed[i] - residual[i]) * inv_step
                end
            end

            _, _, info = LinearAlgebra.LAPACK.getrf!(jac, ipiv; check=false)
            info == 0 || break
            residual_norm = maximum(abs, residual)
            LinearAlgebra.LAPACK.getrs!('N', jac, ipiv, residual)

            # Past stall the full Newton step overshoots into a cycle, so take the
            # largest of 1, 1/2 ... 1/64 of it that brings the residual down.
            step_fraction = 1.0
            for _ in 1:7
                @inbounds for i in 1:n_panels
                    gamma_perturbed[i] = gamma_iter[i] - step_fraction * residual[i]
                end
                update_gamma_candidate!(
                    residual_perturbed, gamma_perturbed, solver, panels, n_panels,
                    AIC_x, AIC_y, AIC_z,
                    velocity_view_x, velocity_view_y, velocity_view_z,
                    va_vec_dist, induced_velocity_all, relative_velocity_dist,
                    y_airf_dist, relative_velocity_crossz,
                    z_airf_dist, cl_dist, chord_dist,
                )
                @inbounds for i in 1:n_panels
                    residual_perturbed[i] -= gamma_perturbed[i]
                end
                maximum(abs, residual_perturbed) < residual_norm && break
                step_fraction /= 2
            end

            max_step = maximum(abs, residual)
            ref = solver.tol_reference_error
            @inbounds for i in 1:n_panels
                gamma_iter[i] = gamma_perturbed[i]
                residual[i] = residual_perturbed[i]
                g = abs(gamma_iter[i])
                g > ref && (ref = g)
            end
            if max_step < solver.atol + solver.rtol * ref
                solver.lr.converged = true
                break
            end
        end

        gamma .= gamma_iter
        return nothing
    end

    if solver.solver_type == LOOP
        planform_area = sum(i -> panels[i].width * chord_dist[i], 1:n_panels)

        function f_loop!(gamma_new, gamma, viscosity_relaxation)
            gamma .= gamma_new
            update_gamma_candidate!(
                gamma_new,
                gamma,
                solver,
                panels,
                n_panels,
                AIC_x,
                AIC_y,
                AIC_z,
                velocity_view_x,
                velocity_view_y,
                velocity_view_z,
                va_vec_dist,
                induced_velocity_all,
                relative_velocity_dist,
                y_airf_dist,
                relative_velocity_crossz,
                z_airf_dist,
                cl_dist,
                chord_dist,
            )
            viscosity_residual = !solver.is_with_artificial_viscosity ? zero(T) :
                apply_artificial_viscosity!(gamma_new, solver.viscosity, panels,
                    solver.lr.alpha_dist, planform_area, solver.artificial_viscosity_factor;
                    relaxation=viscosity_relaxation)

            @. gamma_new = (1 - relaxation_factor) * gamma + relaxation_factor * gamma_new
            return viscosity_residual
        end
        solver.viscosity.mu_dist .= 0
        iters = 0
        for i in 1:solver.max_iterations
            iters += 1

            viscosity_relaxation = warm_start && i == 1 ? 1.0 : VISCOSITY_RELAXATION
            viscosity_residual = f_loop!(solver.lr.gamma_new, gamma, viscosity_relaxation)

            # Check convergence
            abs_gamma_new .= abs.(solver.lr.gamma_new)
            reference_error = maximum(abs_gamma_new)
            reference_error = max(reference_error, solver.tol_reference_error)
            # The relaxed step is `relaxation_factor` times the fixed-point residual.
            abs_gamma_new .= abs.(solver.lr.gamma_new .- gamma)
            residual = max(maximum(abs_gamma_new) / relaxation_factor, viscosity_residual)
            normalized_error = residual / reference_error

            @debug "Iteration: $i, normalized_error: $normalized_error"

            if normalized_error < solver.rtol
                solver.lr.converged = true
                break
            end
        end
    
        if log && solver.lr.converged
            @info "Converged after $iters iterations"
        elseif log
            @warn "NO convergence after $(solver.max_iterations) iterations"
        end
        return nothing
    end
end

function _section_with_eltype(section::Section, ::Type{TD}) where TD
    return Section{TD}(
        MVector{3, TD}(section.LE_point),
        MVector{3, TD}(section.TE_point),
        section.aero_model,
        section.aero_data,
        section.section_aero,
    )
end

function _wing_with_eltype(wing::Wing{P, Float64}, ::Type{TD}) where {P, TD}
    return Wing{P, TD}(
        wing.n_panels,
        wing.n_unrefined_sections,
        wing.spanwise_distribution,
        PanelProperties{P, TD}(),
        MVector{3, TD}(wing.spanwise_direction),
        Section{TD}[_section_with_eltype(section, TD)
                    for section in wing.unrefined_sections],
        Section{TD}[_section_with_eltype(section, TD)
                    for section in wing.refined_sections],
        wing.remove_nan,
        wing.use_prior_polar,
        wing.billowing_percentage,
        TD(wing.crease_frac),
        copy(wing.refined_panel_mapping),
        copy(wing.refined_section_left_idx),
        Vector{TD}(wing.refined_section_weight),
        Section{TD}[_section_with_eltype(section, TD)
                    for section in wing.non_deformed_sections],
        Vector{TD}(wing.theta_dist),
        Vector{TD}(wing.delta_dist),
        TD(wing.mass),
        TD(wing.gamma_tip),
        Matrix{TD}(wing.inertia_tensor),
        MVector{3, TD}(wing.T_cad_body),
        MMatrix{3, 3, TD, 9}(wing.R_cad_body),
        TD(wing.radius),
        wing.le_interp,
        wing.te_interp,
        wing.area_interp,
        [PreallocationTools.LazyBufferCache()],
    )
end

"""
    make_dual_shadow(solver, body_aero, ::Type{TD}) where TD

Build a `BodyAerodynamics`/`Solver` pair whose mutating buffers carry element type
`TD` (typically a `ForwardDiff.Dual`). Wing geometry, polar coefficients and
interpolators are reused from the Float64 originals; circulation/AIC/scratch
buffers are freshly allocated as `TD`-typed.
"""
function make_dual_shadow(solver::Solver{P, U, Float64},
                          body_aero::BodyAerodynamics{P, W, Float64},
                          ::Type{TD}) where {P, U, W, TD}
    wings_d = [_wing_with_eltype(wing, TD) for wing in body_aero.wings]
    body_aero_d = BodyAerodynamics(wings_d)
    set_va!(body_aero_d, MVector{3, TD}(getfield(body_aero, :va_vec)),
            MVector{3, TD}(body_aero.omega); reference_point=body_aero.reference_point)
    solver_d = Solver(P, U, TD;
        solver_type = solver.solver_type,
        aerodynamic_model_type = solver.aerodynamic_model_type,
        density = TD(solver.density),
        max_iterations = solver.max_iterations,
        rtol = TD(solver.rtol),
        tol_reference_error = TD(solver.tol_reference_error),
        relaxation_factor = isnothing(solver.relaxation_factor) ? nothing :
            TD(solver.relaxation_factor),
        atol = TD(solver.atol),
        is_with_artificial_viscosity = solver.is_with_artificial_viscosity,
        artificial_viscosity_factor = TD(solver.artificial_viscosity_factor),
        type_initial_gamma_distribution = solver.type_initial_gamma_distribution,
        use_gamma_prev = false,
        core_radius_fraction = TD(solver.core_radius_fraction),
        mu = TD(solver.mu),
        is_only_f_and_gamma_output = solver.is_only_f_and_gamma_output,
        correct_aoa = solver.correct_aoa,
        flow_curvature = solver.flow_curvature,
        is_with_viscous_drag_correction = solver.is_with_viscous_drag_correction,
        is_with_attached_trailed_force = solver.is_with_attached_trailed_force,
        reference_point = MVector{3, TD}(solver.reference_point),
    )
    return body_aero_d, solver_d
end

"""
    linearize(solver, body_aero, y; theta_idxs=1:4, delta_idxs=nothing,
              va_vec_idxs=nothing, omega_idxs=nothing, aero_coeffs=false,
              backend=AutoForwardDiff(), kwargs...)

Jacobian of aerodynamic outputs w.r.t. control and kinematic inputs at `y`. Each `*_idxs`
selects which entries of `y` map to twist angles and trailing-edge deflections (one per
unrefined section, over all wings in order), apparent wind `(vx, vy, vz)`, and angular rate
`(ωx, ωy, ωz)` respectively.

`backend` accepts any `DifferentiationInterface` backend; `AutoForwardDiff()` (the default)
requires `solver_type=LOOP`. `backend=nothing` builds an `AutoFiniteDiff` from the
`fd_absstep`/`fd_relstep` steps, which no other backend reads.

Returns `(jac, results, converged)` where `results` is `(F, M, moment_unrefined_dist...)` —
or the corresponding coefficients when `aero_coeffs=true` — and `converged` is `false` (with a
warning) if any internal solve missed the solver's tolerances.
"""
function linearize(solver::Solver{<:Any, U}, body_aero::BodyAerodynamics, y::Vector{T};
        theta_idxs=1:4,
        delta_idxs=nothing,
        va_vec_idxs=nothing,
        omega_idxs=nothing,
        aero_coeffs=false,
        backend = AutoForwardDiff(),
        fd_absstep::Float64=1e-8,
        fd_relstep::Float64=1e-8,
        kwargs...) where {U, T}

    for (name, idxs) in (("theta_idxs", theta_idxs), ("delta_idxs", delta_idxs))
        isnothing(idxs) || length(idxs) == U || throw(ArgumentError(
            "Length of $name ($(length(idxs))) must match number of unrefined sections " *
            "($U)"))
    end

    n_failed = Ref(0)
    shadow_ref = Ref{Any}(nothing)

    function calc_results!(results, y_in)
        TI = eltype(y_in)
        if TI === Float64
            body_aero_c = body_aero
            solver_c = solver
        else
            shadow = shadow_ref[]
            if shadow === nothing || eltype(getfield(shadow[1], :va_vec)) !== TI
                shadow_ref[] = make_dual_shadow(solver, body_aero, TI)
            end
            body_aero_c, solver_c = shadow_ref[]
        end

        @views theta_angles = isnothing(theta_idxs) ? nothing : y_in[theta_idxs]
        @views delta_angles = isnothing(delta_idxs) ? nothing : y_in[delta_idxs]

        if !isnothing(theta_angles) || !isnothing(delta_angles)
            unrefined_deform!(body_aero_c, theta_angles, delta_angles)
            reinit!(body_aero_c; init_aero=false)
        end

        va_vec = isnothing(va_vec_idxs) ? MVector{3, TI}(getfield(body_aero_c, :va_vec)) :
            y_in[va_vec_idxs]
        omega = isnothing(omega_idxs) ? MVector{3, TI}(body_aero_c.omega) : y_in[omega_idxs]
        set_va!(body_aero_c, va_vec, omega)

        solve!(solver_c, body_aero_c; kwargs...)
        solver_c.lr.converged || (n_failed[] += 1)
        if !aero_coeffs
            results[1:3] .= solver_c.sol.force
            results[4:6] .= solver_c.sol.moment
            results[7:end] .= solver_c.sol.moment_unrefined_dist
        else
            results[1:3] .= solver_c.sol.force_coeffs
            results[4:6] .= solver_c.sol.moment_coeffs
            results[7:end] .= solver_c.sol.moment_coeff_unrefined_dist
        end
        return nothing
    end

    n_results = 3 + 3 + U
    jac = zeros(n_results, length(y))
    results = zeros(n_results)
    ad_backend = backend === nothing ?
        AutoFiniteDiff(absstep=fd_absstep, relstep=fd_relstep) : backend
    prep = prepare_jacobian(calc_results!, results, ad_backend, y)
    jacobian!(calc_results!, results, jac, prep, ad_backend, y)
    calc_results!(results, y)
    converged = n_failed[] == 0
    if !converged
        @warn "linearize: $(n_failed[]) internal solve(s) did not converge; \
               jacobian columns may be unreliable"
    end
    return jac, results, converged
end

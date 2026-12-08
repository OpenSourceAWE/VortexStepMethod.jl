"""
    @with_kw mutable struct BodyAerodynamics{P,W<:AbstractWing}

Main structure for calculating aerodynamic properties of bodies. Use the constructor to initialize.

# Fields
- panels::Vector{<:Panel}: Vector of refined [`Panel`](@ref) structs
- wings::Vector{W}: A vector of wings of type `W <: AbstractWing`; a body can have multiple wings
- `va_vec::MVec3` = zeros(MVec3): apparent wind vector [m/s], see: [`MVec3`](@ref)
- `omega`::MVec3 = zeros(MVec3): A vector of the turn rates around the KA body axes
- `reference_point`::MVec3 = zeros(MVec3): The point `omega` turns the body about [m]
- `gamma_distribution`=zeros(Float64, P): A vector of the circulation
                        of the velocity field; Length: Number of segments. [m²/s]
- `alpha_uncorrected`=zeros(Float64, P): angles of attack per panel
- `alpha_corrected`=zeros(Float64, P):   corrected angles of attack per panel
- `stall_angle_list`=zeros(Float64, P):  stall angle per panel
- `alpha_dist::MVector{P, Float64}` = zeros(Float64, P)
- `v_rel_dist::MVector{P, Float64}` = zeros(Float64, P): norm of the relative velocity
    crossed with the panel spanwise axis, |v_rel × y_airf| [m/s]
- `pitch_rate_dist::MVector{P, Float64}` = zeros(Float64, P): rotation rate of each
    panel about its own spanwise axis, positive nose-up [rad/s]; set by
    [`set_va!`](@ref) and read when the solver has `flow_curvature` enabled
- `work_vectors`::NTuple{10, MVec3} = ntuple(_ -> zeros(MVec3), 10)
- `AIC::Array{Float64, 3}` = zeros(P, P, 3): control-point influence coefficients, the
                        matrix the circulation is solved against; component last so that
                        each `AIC[:, :, k]` slice is a contiguous BLAS matrix
- `AIC_aero_center::Array{Float64, 3}` = zeros(P, P, 3): aerodynamic-centre (LLT)
                        influence coefficients, used only for the corrected angle of attack
- `induced_velocity_dist::Matrix{Float64}` = zeros(P, 3): velocity induced at each
                        aerodynamic centre, for the corrected angle of attack [m/s]
- `projected_area::Float64` = 1.0: The area projected onto the xy-plane of the KA body frame [m²]
- `c_ref::Float64` = 1.0: Reference chord length (max panel chord) [m]
- `cache::Vector{PreallocationTools.LazyBufferCache{typeof(identity), typeof(identity)}}` = [LazyBufferCache() for _ in 1:12]
"""
@with_kw mutable struct BodyAerodynamics{P, W<:AbstractWing, T, PN<:Panel{T}}
    panels::Vector{PN}
    wings::Vector{W}
    va_vec::MVector{3, T} = zeros(MVector{3, T})
    has_distributed_va::Bool = false
    omega::MVector{3, T} = zeros(MVector{3, T})
    reference_point::MVector{3, T} = zeros(MVector{3, T})
    gamma_distribution::MVector{P, T} = zeros(MVector{P, T})
    alpha_uncorrected::MVector{P, T} = zeros(MVector{P, T})
    alpha_corrected::MVector{P, T} = zeros(MVector{P, T})
    stall_angle_list::MVector{P, T} = zeros(MVector{P, T})
    alpha_dist::MVector{P, T} = zeros(MVector{P, T})
    v_rel_dist::MVector{P, T} = zeros(MVector{P, T})
    pitch_rate_dist::MVector{P, T} = zeros(MVector{P, T})
    work_vectors::NTuple{10, MVector{3, T}} = ntuple(_ -> zeros(MVector{3, T}), 10)
    AIC::Array{T, 3} = zeros(T, P, P, 3)
    AIC_aero_center::Array{T, 3} = zeros(T, P, P, 3)
    induced_velocity_dist::Matrix{T} = zeros(T, P, 3)
    projected_area::T = one(T)
    c_ref::T = one(T)
    cache::Vector{PreallocationTools.LazyBufferCache{typeof(identity), typeof(identity)}} = [LazyBufferCache() for _ in 1:12]
end

"Number of panels of all `wings` together."
n_panels(wings) = sum(Int(wing.n_panels) for wing in wings; init=0)

"""
    BodyAerodynamics(wings::Vector{T}; 
                     kite_body_origin=zeros(MVec3)) where T <: AbstractWing
    BodyAerodynamics(Val(n_panels), wings; kwargs...)

Construct a [`BodyAerodynamics`](@ref) object for aerodynamic calculations. The `Val`
form, with `n_panels` the panels of all `wings` together, infers the result's type where
that count is a compile-time constant.

This constructor handles initialization of panels, coordinate transformations, and
aerodynamic properties, returning a fully initialized structure ready for simulation.

# Arguments
- `wings::Vector{T}`: Vector of wings to analyze, where T is an AbstractWing type

# Keyword Arguments
- `kite_body_origin=zeros(MVec3)`: Origin point of the KA body frame in CAD reference frame
- `va_vec=[15.0, 0.0, 0.0]`: Apparent wind vector [m/s]
- `omega=zeros(3)`: Turn rate about the KA body x, y and z axes

# Returns
- [`BodyAerodynamics`](@ref) object initialized with panels and wings

# Example
```julia
wing = Wing("wing.yaml"; n_panels=40); refine!(wing)
body_aero = BodyAerodynamics([wing], va_vec=[15.0, 0.0, 0.0], omega=zeros(3))
```
"""
function BodyAerodynamics(wings::Vector{<:AbstractWing}; kwargs...)
    return BodyAerodynamics(Val(n_panels(wings)), wings; kwargs...)
end

function BodyAerodynamics(
    ::Val{P},
    wings::Vector{W};
    kite_body_origin=zeros(MVec3),
    va_vec=[15.0, 0.0, 0.0],
    omega=zeros(MVec3)
) where {P, T, W <: AbstractWing{T}}
    # Validate all wings are refined
    for (i, wing) in enumerate(wings)
        if isempty(wing.refined_sections) ||
           length(wing.refined_sections) != wing.n_panels + 1
            throw(ArgumentError(
                "Wing $i has not been refined. " *
                "Call refine!(wing) before creating BodyAerodynamics.\n\n" *
                "Expected workflow:\n" *
                "  wing = Wing(...)\n" *
                "  refine!(wing)\n" *
                "  body_aero = BodyAerodynamics([wing])"
            ))
        end

        if isempty(wing.non_deformed_sections)
            @warn "Wing $i has no non_deformed_sections. " *
                  "Deformation (unrefined_deform!) will not work. " *
                  "This should have been created by refine!." maxlog=1
        end
    end

    P == n_panels(wings) || throw(ArgumentError(
        "Val($P) is not the $(n_panels(wings)) panels of the wings."))

    for wing in wings, section in wing.unrefined_sections
        section.LE_point .-= kite_body_origin
        section.TE_point .-= kite_body_origin
    end
    section = first(first(wings).unrefined_sections)
    return with_extrapolations(first(wings).remove_nan) do flat, line
        new_body_aerodynamics(Val(P), wings,
            polar_interps(section.aero_data, section.aero_data, flat, line), va_vec, omega)
    end
end

"""
    new_body_aerodynamics(Val(P), wings, interps, va_vec, omega) -> BodyAerodynamics

A [`BodyAerodynamics`](@ref) of `P` panels on `wings`, all of the [`panel_type`](@ref) that
holds the polar `interps`, at the inflow `va_vec` and body rates `omega`.
"""
function new_body_aerodynamics(::Val{P}, wings::Vector{W}, interps, va_vec, omega
        ) where {P, T, W <: AbstractWing{T}}
    PN = panel_type(T, interps)
    panels = PN[PN() for _ in 1:P]
    body_aero = BodyAerodynamics{P, W, T, PN}(; panels, wings)
    reinit!(body_aero; va_vec, omega)
    return body_aero
end

"""
    wing_span_flip(wing) -> Int8

`-1` when `wing`'s sections run against its `spanwise_direction`, `+1` otherwise: the
`flip` every panel of the wing is reinitialized with ([`reinit!`](@ref)). One answer per
wing, so neighbouring panels cannot disagree and invert a single normal by 180°.
"""
wing_span_flip(wing) =
    dot(first(wing.refined_sections).LE_point - last(wing.refined_sections).LE_point,
        wing.spanwise_direction) < 0 ? Int8(-1) : Int8(1)

function Base.getproperty(obj::BodyAerodynamics, sym::Symbol)
    if sym === :va_vec && getfield(obj, :has_distributed_va)
        throw(ArgumentError(
            "body_aero.va_vec is undefined after set_va! with distributed inflow. " *
            "Use panel.va_vec or solver.sol.va_vec_dist for per-panel inflow data."
        ))
    end
    return getfield(obj, sym)
end

function Base.setproperty!(obj::BodyAerodynamics, sym::Symbol, val)
    if sym === :va_vec
        set_va!(obj, val)
    elseif sym === :omega
        set_va!(obj, getfield(obj, :va_vec), val)
    elseif sym === :reference_point
        set_va!(obj, getfield(obj, :va_vec), obj.omega; reference_point=val)
    else
        setfield!(obj, sym, val)
    end
end

@inline function _can_skip_panel_aero_reinit(wing::Wing, panels, panel_idx_start::Int)
    wing.use_prior_polar || return false
    wing.n_panels > 0 || return false
    length(wing.refined_sections) == wing.n_panels + 1 || return false

    # Only skip when panel interpolators are already initialized for polar models.
    if isempty(wing.refined_sections)
        return false
    end
    model = aero_model(wing.refined_sections[1])
    if !(model in (POLAR_VECTORS, POLAR_MATRICES))
        return false
    end

    for i in 0:(wing.n_panels - 1)
        panel = panels[panel_idx_start + i]
        if panel.cl_interp === nothing || panel.cd_interp === nothing || panel.cm_interp === nothing
            return false
        end
    end
    return true
end

"""
    calculate_stall_angle_list(panels::Vector{<:Panel};
                             begin_aoa=9.0,
                             end_aoa=22.0,
                             step_aoa=1.0,
                             stall_angle_if_none_detected=50.0,
                             cl_initial=-10.0)

Calculate stall angles for each panel.

Returns:
    Vector{Float64}: Stall angles in radians
"""
function calculate_stall_angle_list(panels::Vector{<:Panel};
                                  begin_aoa=9.0,
                                  end_aoa=22.0,
                                  step_aoa=1.0,
                                  stall_angle_if_none_detected=50.0,
                                  cl_initial=-10.0)
    stall_angles = Vector{Float64}(undef, length(panels))
    calculate_stall_angle_list!(stall_angles, panels;
                                begin_aoa, end_aoa, step_aoa,
                                stall_angle_if_none_detected, cl_initial)
    return stall_angles
end

function calculate_stall_angle_list!(stall_angles::AbstractVector,
                                     panels::Vector{<:Panel};
                                     begin_aoa=9.0,
                                     end_aoa=22.0,
                                     step_aoa=1.0,
                                     stall_angle_if_none_detected=50.0,
                                     cl_initial=-10.0)

    # Pre-compute range values to avoid allocation
    n_steps = Int(floor((end_aoa - begin_aoa) / step_aoa)) + 1

    for (idx, panel) in enumerate(panels)
        # Default stall angle if none found
        panel_stall = stall_angle_if_none_detected

        # A table that stops short of the scan says nothing about a stall in it:
        # past its end it is held flat, which is not a peak.
        if panel.alpha_window > 0 &&
           panel.alpha_ref + panel.alpha_window < deg2rad(begin_aoa)
            stall_angles[idx] = panel_stall
            continue
        end

        # Start with minimum cl
        cl_old = cl_initial

        # Find stall angle
        for i in 0:(n_steps-1)
            aoa = deg2rad(begin_aoa + i * step_aoa)
            cl = calculate_cl(panel, aoa)
            if cl < cl_old
                panel_stall = aoa
                break
            end
            cl_old = cl
        end

        stall_angles[idx] = panel_stall
    end

    return nothing
end

"""
    unrefined_section_range(body_aero::BodyAerodynamics, wing_idx)

Indices of the unrefined sections of wing `wing_idx` in a distribution that runs over the
unrefined sections of all wings in order, such as `moment_unrefined_dist`.
"""
function unrefined_section_range(body_aero::BodyAerodynamics, wing_idx)
    wings = body_aero.wings
    offset = sum(wing.n_unrefined_sections for wing in view(wings, 1:wing_idx-1); init=0)
    return offset .+ (1:wings[wing_idx].n_unrefined_sections)
end

"""
    panel_range(body_aero::BodyAerodynamics, wing_idx)

Indices of the panels of wing `wing_idx` in `body_aero.panels`.
"""
function panel_range(body_aero::BodyAerodynamics, wing_idx)
    wings = body_aero.wings
    offset = sum(wing.n_panels for wing in view(wings, 1:wing_idx-1); init=0)
    return offset .+ (1:wings[wing_idx].n_panels)
end

"""
    unrefined_deform!(body_aero::BodyAerodynamics, theta_angles, delta_angles)

Deform each wing of `body_aero` by its entries of `theta_angles` and `delta_angles` [rad],
which run over the unrefined sections of all wings in order; `nothing` leaves that angle
unchanged. Call [`reinit!`](@ref) afterwards to update the panels.
"""
function unrefined_deform!(body_aero::BodyAerodynamics, theta_angles, delta_angles)
    for (wing_idx, wing) in enumerate(body_aero.wings)
        section_range = unrefined_section_range(body_aero, wing_idx)
        unrefined_deform!(wing,
            isnothing(theta_angles) ? nothing : view(theta_angles, section_range),
            isnothing(delta_angles) ? nothing : view(delta_angles, section_range))
    end
    return nothing
end

"""
    reinit!(body_aero::BodyAerodynamics; init_aero, va_vec, omega)

Initialize a BodyAerodynamics struct in-place by setting up panels and coefficients.

# Arguments
- `body_aero::BodyAerodynamics`: The structure to initialize

# Keyword Arguments
- `init_aero::Bool`: Whether to initialize the aero data or not
- `va_vec=[15.0, 0.0, 0.0]`: Apparent wind vector [m/s]
- `omega=zeros(3)`: Turn rate about the KA body x, y and z axes

# Returns
nothing
"""
function reinit!(body_aero::BodyAerodynamics{P, W, T};
    init_aero=true,
    va_vec=[15.0, 0.0, 0.0],
    omega=zeros(MVector{3, T})
) where {P, W, T}
    idx = 1
    vec = zeros(MVector{3, T})
    for (wing_idx, wing) in enumerate(body_aero.wings)
        reinit!(wing)
        validate_section_aero(wing.refined_sections)
        panel_props = wing.panel_props
        wing_init_aero = init_aero && !_can_skip_panel_aero_reinit(wing, body_aero.panels, idx)
        wing_flip = wing_span_flip(wing) == -1

        # Create panels
        for i in 1:wing.n_panels
            if length(wing.delta_dist) > 0
                # Panel i gets its delta directly from delta_dist[i]
                delta = wing.delta_dist[i]
            else
                delta = zero(T)
            end
            @views reinit!(
                body_aero.panels[idx],
                wing.refined_sections[i],
                wing.refined_sections[i+1],
                panel_props.aero_centers[i, :],
                panel_props.control_points[i, :],
                panel_props.bound_points_1[i, :],
                panel_props.bound_points_2[i, :],
                panel_props.x_airf[i, :],
                panel_props.y_airf[i, :],
                panel_props.z_airf[i, :],
                delta,
                vec;
                init_aero=wing_init_aero,
                flip=wing_flip
            )
            body_aero.panels[idx].crease_frac = wing.crease_frac
            idx += 1
        end
    end

    # Initialize rest of the struct
    body_aero.projected_area = sum(calculate_projected_area, body_aero.wings; init=zero(T))
    isempty(body_aero.panels) && throw(ArgumentError("Cannot compute c_ref: body_aero has no panels."))
    body_aero.c_ref = maximum(panel.chord for panel in body_aero.panels; init=zero(T))
    calculate_stall_angle_list!(body_aero.stall_angle_list, body_aero.panels)
    body_aero.alpha_dist .= 0.0
    body_aero.v_rel_dist .= 0.0
    body_aero.AIC .= 0.0
    set_va!(body_aero, va_vec, omega)
    return nothing
end

"""
    _compute_reference_velocity_from_distribution(va_input, n_panels, panel_areas=nothing)

Return a single reference velocity vector from uniform or distributed inflow.
For distributed inflow, the speed is area-weighted RMS and the direction is
the area-weighted mean direction.
"""
@inline function _compute_reference_velocity_from_distribution(
    va_input::AbstractVector,
    n_panels::Int,
    panel_areas::Union{Nothing, AbstractVector}=nothing
)
    length(va_input) == 3 ||
        throw(ArgumentError("va_vec must be shape (3,) or va_vec_dist ($(n_panels), 3); " *
                            "got length $(length(va_input))"))
    T = eltype(va_input)
    return MVector{3, T}(va_input[1], va_input[2], va_input[3])
end

@inline function _compute_reference_velocity_from_distribution(
    va_input::AbstractMatrix,
    n_panels::Int,
    panel_areas::Union{Nothing, AbstractVector}=nothing
)
    size(va_input) == (n_panels, 3) ||
        throw(ArgumentError("va_vec must be shape (3,) or va_vec_dist ($(n_panels), 3); " *
                            "got $(size(va_input))"))
    if !isnothing(panel_areas)
        length(panel_areas) == n_panels ||
            throw(ArgumentError("panel_areas must be shape ($(n_panels),), got length $(length(panel_areas))"))
    end

    T = promote_type(eltype(va_input),
                     isnothing(panel_areas) ? Float64 : eltype(panel_areas))
    total_area = zero(T)
    weighted_speed_sq = zero(T)
    direction = zeros(MVector{3, T})
    @inbounds for i in 1:n_panels
        area_i = isnothing(panel_areas) ? one(T) : T(panel_areas[i])
        va1 = va_input[i, 1]
        va2 = va_input[i, 2]
        va3 = va_input[i, 3]
        speed_i = sqrt(va1^2 + va2^2 + va3^2)
        total_area += area_i
        weighted_speed_sq += area_i * speed_i^2
        direction[1] += area_i * va1
        direction[2] += area_i * va2
        direction[3] += area_i * va3
    end
    total_area > 0.0 || throw(ArgumentError("Total panel area must be positive."))

    reference_speed = sqrt(weighted_speed_sq / total_area)
    direction_norm = norm(direction)
    if direction_norm <= 0.0
        direction .= (one(T), zero(T), zero(T))
        direction_norm = one(T)
    end

    return direction ./ direction_norm .* reference_speed
end

"""
    calculate_AIC_matrices!(body_aero::BodyAerodynamics, model::Model, core_radius_fraction,
                            va_dist, va_unit_dist, target=body_aero.AIC)

Calculate Aerodynamic Influence Coefficient matrices.

See also: [`BodyAerodynamics`](@ref), [`Model`](@ref)

Returns: nothing
"""
@inline function calculate_AIC_matrices!(body_aero::BodyAerodynamics{P, W, T}, model::Model,
                              core_radius_fraction,
                              va_dist::AbstractVector{T},
                              va_unit_dist::AbstractMatrix{T},
                              target::AbstractArray{T, 3}=body_aero.AIC) where {P, W, T}
    # Determine evaluation point based on model
    evaluation_point = model == VSM ? :control_point : :aero_center
    evaluation_point_on_bound = model == LLT

    # Allocate work vectors for this function (separate from those used by child functions)
    velocity_induced = zeros(MVector{3, T})
    tempvel = zeros(MVector{3, T})
    va_unit = zeros(MVector{3, T})
    U_2D = zeros(MVector{3, T})

    # Python parity: one shared area-weighted wake vector for all panels.
    panel_areas = [panel.chord * panel.width for panel in body_aero.panels]
    va_vec_dist = zeros(T, length(body_aero.panels), 3)
    @inbounds for i in 1:length(body_aero.panels), k in 1:3
        va_vec_dist[i, k] = va_unit_dist[i, k] * va_dist[i]
    end
    wake_velocity = _compute_reference_velocity_from_distribution(
        va_vec_dist,
        length(body_aero.panels),
        panel_areas
    )
    wake_speed = norm(wake_velocity)
    wake_speed > 0.0 || throw(ArgumentError("Wake reference speed must be positive."))
    va_unit .= wake_velocity ./ wake_speed
    va = wake_speed
    
    # Calculate influence coefficients
    for jring in eachindex(body_aero.panels)
        panel_jring = body_aero.panels[jring]
        filaments = panel_jring.filaments
        for icp in eachindex(body_aero.panels)
            panel_icp = body_aero.panels[icp]
            ep = evaluation_point == :control_point ? panel_icp.control_point :
                 panel_icp.aero_center
            calculate_velocity_induced_single_ring_semiinfinite!(
                velocity_induced,
                tempvel,
                filaments,
                ep,
                evaluation_point_on_bound,
                va,
                va_unit,
                one(T),
                core_radius_fraction,
                body_aero.work_vectors
            )
                      
            # Subtract 2D induced velocity for VSM
            if icp == jring && model == VSM
                calculate_velocity_induced_bound_2D!(U_2D, panel_jring, ep, body_aero.work_vectors)
                velocity_induced .-= U_2D
            end
            @inbounds for k in 1:3
                target[icp, jring, k] = velocity_induced[k]
            end
        end
    end
    return nothing
end

"""
    calculate_circulation_distribution_elliptical_wing(gamma_i, body_aero::BodyAerodynamics,
                                                       gamma_0=1.0)

Write into `gamma_i` an elliptic circulation of peak `gamma_0` over each wing, its control
points measured along that wing's `spanwise_direction` from the wing's mid-span.
"""
function calculate_circulation_distribution_elliptical_wing(gamma_i,
        body_aero::BodyAerodynamics, gamma_0=1.0)
    for (wing_idx, wing) in enumerate(body_aero.wings)
        lo, hi = spanwise_extent(wing)
        axis = normalize(wing.spanwise_direction)
        for i in panel_range(body_aero, wing_idx)
            span_position = dot(body_aero.panels[i].control_point, axis) - (lo + hi) / 2
            # Clamped: a control point can lie outside the span of the unrefined sections
            gamma_i[i] = gamma_0 * sqrt(max(0.0, 1 - (2span_position / (hi - lo))^2))
        end
    end
    return nothing
end

"""
    update_effective_angle_of_attack!(alpha_corrected, body_aero::BodyAerodynamics, gamma,
                                      core_radius_fraction, va_vec_dist, va_dist,
                                      va_unit_dist)

Write each panel's [`inflow_angle`](@ref) at its aerodynamic centre into
`alpha_corrected`, the induced velocity taken from `gamma` on the LLT influence matrix.
"""
function update_effective_angle_of_attack!(alpha_corrected,
    body_aero::BodyAerodynamics,
    gamma,
    core_radius_fraction,
    va_vec_dist,
    va_dist,
    va_unit_dist)

    # Its own buffer: `AIC` holds the control-point matrix the circulation was solved
    # against, so overwriting it here would leave post-solve readers on the LLT one.
    calculate_AIC_matrices!(body_aero, LLT, core_radius_fraction, va_dist,
                            va_unit_dist, body_aero.AIC_aero_center)

    induced_velocity = body_aero.induced_velocity_dist
    for k in 1:3
        mul!(view(induced_velocity, :, k), view(body_aero.AIC_aero_center, :, :, k), gamma)
    end

    @inbounds for (i, panel) in enumerate(body_aero.panels)
        v_rel = matrix_row(va_vec_dist, i) .+ matrix_row(induced_velocity, i)
        alpha_corrected[i] = inflow_angle(v_rel, SVector{3}(panel.y_airf),
                                          SVector{3}(panel.z_airf))
    end
    nothing
end

"""
    induced_velocity_at(body_aero::BodyAerodynamics, point, gamma, core_radius_fraction)

Velocity [m/s] induced at `point` by the horseshoe vortices of all panels, panel `j`
carrying circulation `gamma[j]` [m²/s] and its frozen wake.
"""
function induced_velocity_at(body_aero::BodyAerodynamics{P, W, T}, point, gamma,
        core_radius_fraction) where {P, W, T}
    velocity_ring = body_aero.work_vectors[8]
    velocity_filament = body_aero.work_vectors[9]
    velocity = zero(SVector{3, T})
    for (j, panel) in enumerate(body_aero.panels)
        wake = panel.filaments[4]
        calculate_velocity_induced_single_ring_semiinfinite!(velocity_ring,
            velocity_filament, panel.filaments, point, false, wake.va, wake.direction,
            gamma[j], core_radius_fraction, body_aero.work_vectors)
        velocity += SVector{3, T}(velocity_ring)
    end
    return velocity
end

"""
    attached_trailed_loads(body_aero::BodyAerodynamics, i, gamma, density,
                           core_radius_fraction, reference_point)

Kutta–Joukowski force [N] on the two chordwise trailed vortex segments of panel `i`,
from its quarter-chord bound points to its trailing edge, and its moment [N·m] about
`reference_point`, as `(; force, moment)`. Each segment carries `gamma[i]` and sees, at
its three-quarter-chord point, the inflow turned by `body_aero.omega` plus the
[`induced_velocity_at`](@ref) that point.
"""
function attached_trailed_loads(body_aero::BodyAerodynamics{P, W, T}, i, gamma, density,
        core_radius_fraction, reference_point) where {P, W, T}
    panel = body_aero.panels[i]
    three_quarter_chord = (0.75 - 0.25) / (1 - 0.25)
    force = zero(SVector{3, T})
    moment = zero(SVector{3, T})
    segments = ((panel.bound_point_1, panel.TE_point_1, 1),
                (panel.bound_point_2, panel.TE_point_2, -1))
    for (bound_point, te_point, orientation) in segments
        chordwise = SVector{3, T}(te_point) - SVector{3, T}(bound_point)
        point = SVector{3, T}(bound_point) + three_quarter_chord * chordwise
        arm = point - SVector{3, T}(panel.control_point)
        inflow = SVector{3, T}(panel.va_vec) - cross(SVector{3, T}(body_aero.omega), arm)
        velocity = inflow +
            induced_velocity_at(body_aero, point, gamma, core_radius_fraction)
        segment_force = (density * orientation * gamma[i]) * cross(velocity, chordwise)
        force += segment_force
        moment += cross(point - SVector{3, T}(reference_point), segment_force)
    end
    return (; force, moment)
end

"""
    panel_force_moment(body_aero::BodyAerodynamics, i, loads, y_airf, gamma, density,
                       core_radius_fraction, reference_point,
                       is_with_attached_trailed_force)

Force [N] and moment [N·m] about `reference_point` of panel `i`: its section `loads`
from [`panel_loads`](@ref) acting at the aerodynamic centre, plus
[`attached_trailed_loads`](@ref) when `is_with_attached_trailed_force`.
Returns `(; force, moment)`.
"""
function panel_force_moment(body_aero::BodyAerodynamics{P, W, T}, i, loads, y_airf, gamma,
        density, core_radius_fraction, reference_point,
        is_with_attached_trailed_force) where {P, W, T}
    arm = SVector{3, T}(body_aero.panels[i].aero_center) - SVector{3, T}(reference_point)
    force = loads.force
    moment = loads.pitching_moment .* y_airf .+ cross(arm, force)
    is_with_attached_trailed_force || return (; force, moment)
    attached = attached_trailed_loads(body_aero, i, gamma, density, core_radius_fraction,
        reference_point)
    return (; force=force + attached.force, moment=moment + attached.moment)
end

@inline function intersect_line_with_plane(
    x_cp, f_unit, plane_point, plane_normal; tol=1e-6
)
    numerator = plane_normal[1]*(plane_point[1]-x_cp[1]) +
                plane_normal[2]*(plane_point[2]-x_cp[2]) +
                plane_normal[3]*(plane_point[3]-x_cp[3])
    denominator = dot3(plane_normal, f_unit)
    abs(denominator) < tol && return nothing
    λ = numerator / denominator
    return MVec3(x_cp[1] + λ*f_unit[1],
                 x_cp[2] + λ*f_unit[2],
                 x_cp[3] + λ*f_unit[3])
end

@inline function point_in_triangle(pt, v0, v1, v2; tol=1e-8)
    uu = 0.0; uv = 0.0; vv = 0.0; wu = 0.0; wv = 0.0
    @inbounds for k in 1:3
        uk = v1[k] - v0[k]
        vk = v2[k] - v0[k]
        wk = pt[k] - v0[k]
        uu += uk * uk
        uv += uk * vk
        vv += vk * vk
        wu += wk * uk
        wv += wk * vk
    end

    denom = uv * uv - uu * vv
    abs(denom) < 1e-12 && return false

    s = (uv * wv - vv * wu) / denom
    t = (uv * wu - uu * wv) / denom
    return (s >= -tol) && (t >= -tol) && (s + t <= 1 + tol)
end

@inline function point_in_quad(pt, corners)
    return _point_in_triangle_col(pt, corners, 1, 2, 3) ||
           _point_in_triangle_col(pt, corners, 1, 3, 4)
end

@inline function _point_in_triangle_col(
    pt, corners, c0, c1, c2; tol=1e-8
)
    uu = 0.0; uv = 0.0; vv = 0.0; wu = 0.0; wv = 0.0
    @inbounds for k in 1:3
        uk = corners[k, c1] - corners[k, c0]
        vk = corners[k, c2] - corners[k, c0]
        wk = pt[k] - corners[k, c0]
        uu += uk * uk
        uv += uk * vk
        vv += vk * vk
        wu += wk * uk
        wv += wk * vk
    end

    denom = uv * uv - uu * vv
    abs(denom) < 1e-12 && return false

    s = (uv * wv - vv * wu) / denom
    t = (uv * wu - uu * wv) / denom
    return (s >= -tol) && (t >= -tol) && (s + t <= 1 + tol)
end

function find_center_of_pressure(
    body_aero::BodyAerodynamics,
    force,
    moment,
    reference_point;
    force_tol::Float64 = 1e-12
)
    F = force
    M0 = moment
    r0 = reference_point
    F_norm_sq = dot3(F, F)
    # Treat near-zero forces as "CoP undefined"
    if !(isfinite(F_norm_sq)) || F_norm_sq ≤ force_tol^2
        return nothing
    end

    wv = body_aero.work_vectors
    r0_moment = wv[1]
    f_unit = wv[2]
    normal = wv[3]
    cross_tmp = wv[4]

    cross3!(cross_tmp, F, M0)
    F_norm = sqrt(F_norm_sq)
    @inbounds for k in 1:3
        r0_moment[k] = r0[k] + cross_tmp[k] / F_norm_sq
        f_unit[k] = F[k] / F_norm
    end

    for panel in body_aero.panels
        corners = panel.corner_points
        # cross(v1, v2) where v1 = col2-col1, v2 = col3-col1
        v1x = corners[1,2]-corners[1,1]
        v1y = corners[2,2]-corners[2,1]
        v1z = corners[3,2]-corners[3,1]
        v2x = corners[1,3]-corners[1,1]
        v2y = corners[2,3]-corners[2,1]
        v2z = corners[3,3]-corners[3,1]
        normal[1] = v1y*v2z - v1z*v2y
        normal[2] = v1z*v2x - v1x*v2z
        normal[3] = v1x*v2y - v1y*v2x
        normal_norm = norm3(normal)
        if normal_norm != 0
            normal[1] /= normal_norm
            normal[2] /= normal_norm
            normal[3] /= normal_norm
            # Avoid view allocation for plane point
            cross_tmp[1] = corners[1, 1]
            cross_tmp[2] = corners[2, 1]
            cross_tmp[3] = corners[3, 1]
            intersection = intersect_line_with_plane(
                r0_moment, f_unit, cross_tmp, normal)
            if !isnothing(intersection) &&
               point_in_quad(intersection, corners)
                return MVec3(intersection)
            end
        end
    end

    @warn "No intersection found with any panel " *
          "in center-of-pressure calculation."
    return nothing
end

function compute_panel_center_of_pressures(
    body_aero::BodyAerodynamics,
    f_distribution::AbstractMatrix,
    m_distribution::AbstractMatrix,
    reference_point
)
    n = length(body_aero.panels)
    panel_cp_locations = Vector{MVec3}(undef, n)
    for i in 1:n
        panel = body_aero.panels[i]
        @views F = f_distribution[:, i]
        @views M_ref = m_distribution[:, i]
        ac = panel.aero_center
        chord_dir = panel.x_airf
        span_dir = panel.y_airf
        c = panel.chord

        # Guard against non-finite forces and near-zero forces
        if !all(isfinite, F) || dot3(F, F) ≤ 1e-24
            panel_cp_locations[i] = MVec3(ac)
            continue
        end

        # cross(r, F) where r = ac - reference_point
        rx = ac[1]-reference_point[1]
        ry = ac[2]-reference_point[2]
        rz = ac[3]-reference_point[3]
        crx = ry*F[3] - rz*F[2]
        cry = rz*F[1] - rx*F[3]
        crz = rx*F[2] - ry*F[1]

        # m_pitch = dot(M_ref - cross(r,F), span_dir)
        m_pitch = (M_ref[1]-crx)*span_dir[1] +
                  (M_ref[2]-cry)*span_dir[2] +
                  (M_ref[3]-crz)*span_dir[3]

        # F_perp_mag = dot(cross(chord_dir, F), span_dir)
        cx = chord_dir[2]*F[3] - chord_dir[3]*F[2]
        cy = chord_dir[3]*F[1] - chord_dir[1]*F[3]
        cz = chord_dir[1]*F[2] - chord_dir[2]*F[1]
        F_perp_mag = cx*span_dir[1] + cy*span_dir[2] +
                     cz*span_dir[3]

        if abs(F_perp_mag) < 1e-12
            panel_cp_locations[i] = MVec3(ac)
            continue
        end

        lever = clamp(m_pitch / F_perp_mag,
                      -0.25 * c, 0.75 * c)
        panel_cp_locations[i] = MVec3(
            ac[1] + lever*chord_dir[1],
            ac[2] + lever*chord_dir[2],
            ac[3] + lever*chord_dir[3])
    end

    return panel_cp_locations
end

"""
    set_pitch_rate_dist!(body_aero, omega)

Fill `body_aero.pitch_rate_dist` from a rigid-body turn rate by projecting it
onto each panel's own spanwise axis. Panels with different dihedral see
different rates from the same `omega`.
"""
function set_pitch_rate_dist!(body_aero::BodyAerodynamics, omega)
    for (i, panel) in enumerate(body_aero.panels)
        body_aero.pitch_rate_dist[i] = dot3(omega, panel.y_airf)
    end
    return nothing
end

"""
    prescribed_va_directions(va, spanwise)

Lift and side unit vectors, `(; dir_lift, dir_side)`, of inflow `va` on a wing along
`spanwise`: lift normal to both, side normal to lift and `va`.
"""
@inline function prescribed_va_directions(va, spanwise)
    dir_lift = normalize(cross(va, spanwise))
    return (; dir_lift, dir_side=cross(dir_lift, va) / norm(va))
end

"""
    calculate_results(body_aero::BodyAerodynamics, gamma_new, reference_point, density,
                      core_radius_fraction, mu, alpha_dist, v_rel_dist, chord_dist,
                      x_airf_dist, z_airf_dist, va_vec_dist, va_dist, va_unit_dist,
                      panels::Vector{<:Panel}, is_only_f_and_gamma_output::Bool;
                      correct_aoa=false, flow_curvature=false,
                      is_with_viscous_drag_correction=false,
                      is_with_attached_trailed_force=false, v_span_dist=nothing)

Calculate final aerodynamic results. Reference point is in the kite aero body (KA) frame.

`flow_curvature` adds [`flow_curvature_cm`](@ref) to every section moment, read
from `body_aero.omega`. `is_with_viscous_drag_correction` adds
[`spanwise_flow_drag`](@ref) to every section, from the velocity along `y_airf` in
`v_span_dist`. `is_with_attached_trailed_force` adds [`attached_trailed_loads`](@ref).

Returns:
    Dict: Results including forces, coefficients and distributions
"""
function calculate_results(
    body_aero::BodyAerodynamics,
    gamma_new,
    reference_point,
    density,
    core_radius_fraction,
    mu,
    alpha_dist,
    v_rel_dist,
    chord_dist,
    x_airf_dist,
    z_airf_dist,
    va_vec_dist,
    va_dist,
    va_unit_dist,
    panels::Vector{<:Panel},
    is_only_f_and_gamma_output::Bool;
    correct_aoa::Bool=false,
    flow_curvature::Bool=false,
    is_with_viscous_drag_correction::Bool=false,
    is_with_attached_trailed_force::Bool=false,
    v_span_dist=nothing,
)

    n_panels = length(panels)
    if length(body_aero.cache) < 12
        append!(body_aero.cache, [LazyBufferCache() for _ in 1:(12 - length(body_aero.cache))])
    end

    cl_dist = body_aero.cache[2][alpha_dist]
    cd_dist = body_aero.cache[3][alpha_dist]
    cm_dist = body_aero.cache[4][alpha_dist]
    panel_width_dist = body_aero.cache[5][alpha_dist]
    alpha_corrected = body_aero.cache[6][alpha_dist]
    cl_prescribed_va = body_aero.cache[7][alpha_dist]
    cd_prescribed_va = body_aero.cache[8][alpha_dist]
    cs_prescribed_va = body_aero.cache[9][alpha_dist]
    f_body_3D = body_aero.cache[10][alpha_dist, (3, length(alpha_dist))]
    m_body_3D = body_aero.cache[11][alpha_dist, (3, length(alpha_dist))]
    alpha_geometric = body_aero.cache[12][alpha_dist]

    fill!(f_body_3D, 0.0)
    fill!(m_body_3D, 0.0)

    # Calculate coefficients and geometric AoA for each panel
    for (i, panel) in enumerate(panels)
        cl_dist[i] = calculate_cl(panel, alpha_dist[i])
        cd_dist[i], cm_dist[i] = calculate_cd_cm(
            panel, alpha_dist[i])
        if flow_curvature
            cm_dist[i] += flow_curvature_cm(
                body_aero.pitch_rate_dist[i], chord_dist[i], v_rel_dist[i])
        end
        panel_width_dist[i] = panel.width
        alpha_geometric[i] = iszero(va_dist[i]) ? NaN : inflow_angle(panel.va_vec,
            SVector{3}(panel.y_airf), SVector{3}(panel.z_airf))
    end

    # Calculate alpha corrections based on model type
    if correct_aoa
        update_effective_angle_of_attack!(
            alpha_corrected,
            body_aero,
            gamma_new,
            core_radius_fraction,
            va_vec_dist,
            va_dist,
            va_unit_dist
        )
    else
        alpha_corrected .= alpha_dist
    end

    area_all_panels = 0.0
    lift_wing_3D_sum = 0.0
    drag_wing_3D_sum = 0.0
    side_wing_3D_sum = 0.0

    reference_spanwise = SVector{3}(body_aero.wings[1].spanwise_direction)
    va_ref_vec = MVec3(0.0, 0.0, 0.0)
    weighted_speed_sq = 0.0
    total_area = 0.0
    @inbounds for i in 1:n_panels
        area_i = chord_dist[i] * panel_width_dist[i]
        total_area += area_i
        speed_i = va_dist[i]
        weighted_speed_sq += area_i * speed_i^2
        va_ref_vec[1] += area_i * va_vec_dist[i, 1]
        va_ref_vec[2] += area_i * va_vec_dist[i, 2]
        va_ref_vec[3] += area_i * va_vec_dist[i, 3]
    end
    total_area > 0.0 || throw(ArgumentError(
        "Total panel area must be positive."))
    reference_speed = sqrt(weighted_speed_sq / total_area)
    direction_norm = norm3(va_ref_vec)
    if direction_norm <= 0.0
        va_ref_vec .= (1.0, 0.0, 0.0)
        direction_norm = 1.0
    end
    @inbounds for k in 1:3
        va_ref_vec[k] = va_ref_vec[k] / direction_norm *
                        reference_speed
    end
    va_ref = norm3(va_ref_vec)
    va_ref > 0.0 || throw(ArgumentError(
        "Reference freestream magnitude must be positive."))
    va_ref_unit = SVector{3}(va_ref_vec) / va_ref
    reference_dirs = prescribed_va_directions(SVector{3}(va_ref_vec), reference_spanwise)
    all(isfinite, reference_dirs.dir_lift) || throw(ArgumentError(
        "Reference lift direction is undefined because " *
        "reference flow is parallel to spanwise direction."))
    q_ref = 0.5 * density * va_ref^2

    for (wing_idx, wing) in enumerate(body_aero.wings)
        spanwise_unit = SVector{3}(wing.spanwise_direction)
        for i in panel_range(body_aero, wing_idx)
            panel = panels[i]
            panel_area = panel.chord * panel.width
            area_all_panels += panel_area

            axes = panel_axes(panel)
            dirs = panel_force_directions(axes, alpha_corrected[i], spanwise_unit)
            c_span = 0.0
            if is_with_viscous_drag_correction
                viscous = spanwise_flow_drag(v_rel_dist[i], v_span_dist[i], panel.chord,
                    density, mu)
                cd_dist[i] += viscous.delta_cd
                c_span = viscous.c_span
            end
            loads = panel_loads(axes, dirs,
                dynamic_pressure(density, density, v_rel_dist[i]),
                cl_dist[i], cd_dist[i], cm_dist[i]; c_span)
            (; force, moment) = panel_force_moment(body_aero, i, loads, axes.y_airf,
                gamma_new, density, core_radius_fraction, reference_point,
                is_with_attached_trailed_force)

            va_panel = va_dist[i]
            va_panel > 0.0 || throw(ArgumentError(
                "Panel $i has non-positive apparent " *
                "velocity magnitude."))
            q_panel = 0.5 * density * va_panel^2
            panel_va = SVector{3}(panel.va_vec)
            inv_va_panel = 1.0 / va_panel
            drag_prescribed_va = dot(force, panel_va) * inv_va_panel
            wing_dirs = prescribed_va_directions(panel_va, spanwise_unit)
            body_dirs = prescribed_va_directions(panel_va, reference_spanwise)

            lift_wing_3D_sum += dot(force, body_dirs.dir_lift) *
                dot(body_dirs.dir_lift, reference_dirs.dir_lift)
            drag_wing_3D_sum += drag_prescribed_va *
                (dot(panel_va, va_ref_unit) * inv_va_panel)
            side_wing_3D_sum += dot(force, body_dirs.dir_side) *
                dot(body_dirs.dir_side, reference_dirs.dir_side)

            inv_q_area = 1.0 / (q_panel * panel_area)
            cl_prescribed_va[i] = dot(force, wing_dirs.dir_lift) * inv_q_area
            cd_prescribed_va[i] = drag_prescribed_va * inv_q_area
            cs_prescribed_va[i] = dot(force, wing_dirs.dir_side) * inv_q_area

            @inbounds for k in 1:3
                f_body_3D[k, i] = force[k]
                m_body_3D[k, i] = moment[k]
            end
        end
    end

    if is_only_f_and_gamma_output
        return Dict{String,Any}(
            "F_distribution" => copy(f_body_3D),
            "gamma_distribution" => gamma_new
        )
    end

    # Calculate wing geometry properties
    projected_area = body_aero.projected_area
    wing_span = calculate_span(body_aero.wings, reference_spanwise)
    aspect_ratio_projected = wing_span^2 / projected_area

    # Calculate Reynolds number
    c_ref = body_aero.c_ref
    reynolds_number = density * va_ref * c_ref / mu

    force_total = body_aero.work_vectors[9]
    moment_total = body_aero.work_vectors[10]
    force_total .= 0.0
    moment_total .= 0.0
    @inbounds for i in 1:n_panels
        force_total[1] += f_body_3D[1, i]
        force_total[2] += f_body_3D[2, i]
        force_total[3] += f_body_3D[3, i]
        moment_total[1] += m_body_3D[1, i]
        moment_total[2] += m_body_3D[2, i]
        moment_total[3] += m_body_3D[3, i]
    end
    center_of_pressure = try
        find_center_of_pressure(body_aero, force_total, moment_total, reference_point)
    catch err
        @warn "Center-of-pressure calculation failed: $(err)"
        nothing
    end
    panel_cp_locations = compute_panel_center_of_pressures(
        body_aero,
        f_body_3D,
        m_body_3D,
        reference_point
    )

    # Create results dictionary
    results = Dict{String,Any}(
        "Fx" => force_total[1],
        "Fy" => force_total[2],
        "Fz" => force_total[3],
        "Mx" => moment_total[1],
        "My" => moment_total[2],
        "Mz" => moment_total[3],
        "lift" => lift_wing_3D_sum,
        "drag" => drag_wing_3D_sum,
        "side" => side_wing_3D_sum,
        "cl" => lift_wing_3D_sum / (q_ref * projected_area),
        "cd" => drag_wing_3D_sum / (q_ref * projected_area),
        "cs" => side_wing_3D_sum / (q_ref * projected_area),
        "cmx" => moment_total[1] / (q_ref * projected_area * c_ref),
        "cmy" => moment_total[2] / (q_ref * projected_area * c_ref),
        "cmz" => moment_total[3] / (q_ref * projected_area * c_ref),
        "cl_distribution" => copy(cl_prescribed_va),
        "cd_distribution" => copy(cd_prescribed_va),
        "cs_distribution" => copy(cs_prescribed_va),
        "F_distribution" => copy(f_body_3D),
        "M_distribution" => copy(m_body_3D),
        "cfx" => (force_total[1] / (q_ref * projected_area)),
        "cfy" => (force_total[2] / (q_ref * projected_area)),
        "cfz" => (force_total[3] / (q_ref * projected_area)),
        "alpha_at_ac" => copy(alpha_corrected),
        "alpha_uncorrected" => alpha_dist,
        "alpha_geometric" => copy(alpha_geometric),
        "gamma_distribution" => gamma_new,
        "area_all_panels" => area_all_panels,
        "projected_area" => projected_area,
        "wing_span" => wing_span,
        "aspect_ratio_projected" => aspect_ratio_projected,
        "Rey" => reynolds_number,
        "q_ref" => q_ref,
        "va_ref_vec" => va_ref_vec,
        "center_of_pressure" => center_of_pressure,
        "panel_cp_locations" => panel_cp_locations
    )

    @debug "Results summary:" cl=results["cl"] cd=results["cd"] cs=results["cs"]
    @debug "Forces:" lift=lift_wing_3D_sum drag=drag_wing_3D_sum side=side_wing_3D_sum
    @debug "Areas:" total=area_all_panels projected=projected_area
    @debug "Aspect ratio:" ar=aspect_ratio_projected

    return results
end


"""
    set_va!(body_aero::BodyAerodynamics, va_vec::VelVector, omega=zeros(MVec3);
            reference_point=body_aero.reference_point)

Set a uniform apparent wind and a body turn rate, and update the wake filaments. Each
panel sees `va_vec - omega × (control_point - reference_point)`.

# Arguments
- body_aero::BodyAerodynamics: The [`BodyAerodynamics`](@ref) struct to modify
- `va_vec::VelVector`: Velocity vector of the apparent wind speed       [m/s]
- `omega::VelVector`: Turn rate vector around x y and z axis            [rad/s]
- `reference_point`: Point the body turns about, stored on `body_aero`  [m]

`omega` is also projected onto each panel's spanwise axis into
`pitch_rate_dist`, which the solver reads when `flow_curvature` is enabled.
"""
function set_va!(body_aero::BodyAerodynamics{P, W, T}, va_vec::AbstractVector,
                 omega=zeros(MVector{3, T});
                 reference_point=body_aero.reference_point) where {P, W, T}
    body_aero.omega .= omega
    body_aero.reference_point .= reference_point
    set_pitch_rate_dist!(body_aero, omega)

    va_vec_dist = zeros(T, P, 3)
    for (i, panel) in enumerate(body_aero.panels)
        panel.va_vec .= va_vec .-
            omega × (panel.control_point .- body_aero.reference_point)
        va_vec_dist[i, :] .= panel.va_vec
    end

    # Update wake elements
    frozen_wake!(body_aero, va_vec_dist)
    getfield(body_aero, :va_vec) .= va_vec
    body_aero.has_distributed_va = false
    return nothing
end

"""
    set_va!(body_aero::BodyAerodynamics, va_vec_dist::AbstractMatrix;
            pitch_rate_dist=nothing)

Set a per-panel inflow distribution. `pitch_rate_dist` gives each panel's rotation
rate about its own spanwise axis [rad/s], positive nose-up; build it with
[`section_pitch_rate`](@ref) when the structure deforms, since twist and flapping
rates differ per section and no single body rate describes them. It is reset to
zero when omitted, because this method takes no `omega` and a stale one would
silently feed the `flow_curvature` moment.
"""
function set_va!(body_aero::BodyAerodynamics, va_vec_dist::AbstractMatrix;
                 pitch_rate_dist=nothing)
    size(va_vec_dist, 1) != length(body_aero.panels) &&
        throw(ArgumentError(
            "Number of rows in va_vec_dist should be equal to number of panels."))
    if isnothing(pitch_rate_dist)
        body_aero.pitch_rate_dist .= 0
    else
        length(pitch_rate_dist) != length(body_aero.panels) &&
            throw(ArgumentError("Length of pitch rate distribution should be equal to number of panels."))
        body_aero.pitch_rate_dist .= pitch_rate_dist
    end

    for (i, panel) in enumerate(body_aero.panels)
        panel.va_vec .= va_vec_dist[i, :]
    end

    # Update wake elements
    frozen_wake!(body_aero, va_vec_dist)
    getfield(body_aero, :va_vec) .= [mean(va_vec_dist[:,i]) for i in 1:3]
    body_aero.has_distributed_va = true
    return nothing
end

"""
    apparent_wind(alpha, beta, va)

Apparent wind vector in the body frame [m/s] at angle of attack `alpha` [rad], sideslip
`beta` [rad] and apparent wind speed `va` [m/s].
"""
apparent_wind(alpha, beta, va) =
    va .* [cos(alpha) * cos(beta), sin(beta), sin(alpha) * cos(beta)]

"""
    set_va!(body_aero::BodyAerodynamics, settings::VSMSettings)

Set the uniform inflow of `body_aero` to the [`apparent_wind`](@ref) at the `alpha` and
`beta` [°] and apparent wind speed `va` [m/s] of `settings.condition`, turning the body
about `body_aero.reference_point` at its `yaw_rate` [°/s] about Z_b.

# Example
```julia
settings = VSMSettings("path/to/settings.yaml")
body_aero = BodyAerodynamics([wing])
set_va!(body_aero, settings)
```
"""
function set_va!(body_aero::BodyAerodynamics, settings::VSMSettings)
    condition = settings.condition
    va_vec = apparent_wind(deg2rad(condition.alpha), deg2rad(condition.beta),
        condition.va)
    set_va!(body_aero, va_vec, [0.0, 0.0, deg2rad(condition.yaw_rate)])
end

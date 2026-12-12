"Angles [rad] a polar without its own table is split over: -30° to 60° in 0.25° steps."
const SPLIT_ALPHAS = collect(deg2rad.(-30.0:0.25:60.0))

"""
    split_polar!(panel)

Split the panel's lift polar into attached and fully separated flow, read at the table's
own angles (a fixed grid for `POLY`) and the panel's stored `delta`. Attached lift is
linear through the zero-lift angle at the slope `max(cl/(α - α0))`; separated lift is
the Kirchhoff value of Hansen, Gaunaa & Madsen (Risø-R-1354), lowered where needed so it
never falls as the angle grows away from zero lift. A polar that never rises through zero
lift is left unsplit, its `lift_slope` `NaN`.
"""
function split_polar!(panel::Panel)
    panel.aero_model == INVISCID && return unsplit!(panel, 2π, 0.0)
    alphas = split_knots!(panel.split_alphas, panel.cl_interp)
    lift = resize!(panel.separated_lift, length(alphas))
    for i in eachindex(alphas)
        lift[i] = ForwardDiff.value(calculate_cl(panel, alphas[i]))
    end
    alpha_zero = zero_lift_alpha(alphas, lift)
    isnothing(alpha_zero) && return unsplit!(panel, NaN, NaN)
    slope = steepest_lift_slope(alphas, lift, alpha_zero)
    for i in eachindex(alphas)
        lift[i] = kirchhoff_separated_cl(lift[i], slope * (alphas[i] - alpha_zero))
    end
    rising_from_zero_lift!(lift, alphas, alpha_zero)
    panel.lift_slope, panel.zero_lift_alpha = slope, alpha_zero
    return nothing
end

"""
    split_knots!(alphas, cl_interp) -> alphas

Write into `alphas` the angles [rad] a lift polar is split at: its table's own, or
[`SPLIT_ALPHAS`](@ref) for a panel without a table.
"""
split_knots!(alphas, ::Nothing) = copyto!(resize!(alphas, length(SPLIT_ALPHAS)), SPLIT_ALPHAS)
function split_knots!(alphas, cl_interp::Interpolations.Extrapolation)
    knots = cl_interp.itp.knots[1]
    return copyto!(resize!(alphas, length(knots)), knots)
end

"""
    unsplit!(panel, lift_slope, zero_lift_alpha)

Give the panel attached lift of `lift_slope` [1/rad] through `zero_lift_alpha` [rad] and
no separated lift: its table, kept at its length, reads `NaN`.
"""
function unsplit!(panel::Panel, lift_slope, zero_lift_alpha)
    panel.lift_slope, panel.zero_lift_alpha = lift_slope, zero_lift_alpha
    fill!(panel.separated_lift, NaN)
    return nothing
end

"""
    zero_lift_alpha(alphas, cl) -> Union{Float64, Nothing}

The angle [rad] nearest zero at which the lift `cl`, sampled at ascending `alphas`,
rises through zero, interpolated linearly; `nothing` if it never does.
"""
function zero_lift_alpha(alphas, cl)
    nearest = nothing
    for i in 1:(length(alphas) - 1)
        cl[i] <= 0 < cl[i + 1] || continue
        crossing = alphas[i] - cl[i] * (alphas[i + 1] - alphas[i]) / (cl[i + 1] - cl[i])
        (isnothing(nearest) || abs(crossing) < abs(nearest)) && (nearest = crossing)
    end
    return nearest
end

"""
    steepest_lift_slope(alphas, cl, alpha_zero)

The largest `cl/(α - alpha_zero)` over the sampled `alphas` [rad], so attached lift is
never below the polar.
"""
function steepest_lift_slope(alphas, cl, alpha_zero)
    slope = -Inf
    for i in eachindex(alphas)
        alphas[i] == alpha_zero || (slope = max(slope, cl[i] / (alphas[i] - alpha_zero)))
    end
    return slope
end

"""
    kirchhoff_separated_cl(cl, attached)

Fully separated lift where the static lift `cl` and the attached lift `attached` meet
`cl = attached·((1 + √f)/2)²`: `attached·(1 + 3√f)/(4(1 + √f))`, and `cl` itself where
the flow is fully separated.
"""
function kirchhoff_separated_cl(cl, attached)
    iszero(attached) && return zero(cl)
    ratio = cl / attached
    ratio <= 1 / 4 && return cl
    root = 2 * sqrt(min(ratio, 1)) - 1
    return attached * (1 + 3root) / (4 * (1 + root))
end

"""
    rising_from_zero_lift!(lift, alphas, alpha_zero)

Lower `lift` above `alpha_zero` to its least value at any larger angle, and raise it
below to its greatest at any smaller one, so it never falls as `alphas` grow.
"""
function rising_from_zero_lift!(lift, alphas, alpha_zero)
    for i in (length(alphas) - 1):-1:1
        alphas[i] >= alpha_zero && (lift[i] = min(lift[i], lift[i + 1]))
    end
    for i in 2:length(alphas)
        alphas[i] < alpha_zero && (lift[i] = max(lift[i], lift[i - 1]))
    end
    return lift
end

"""
    attached_cl(panel, alpha)

Lift coefficient of fully attached flow at `alpha` [rad], linear in the angle.
"""
attached_cl(panel::Panel, alpha) = panel.lift_slope * (alpha - panel.zero_lift_alpha)

"""
    separated_cl(panel, alpha, delta=panel.delta)

Lift coefficient of fully separated flow at `alpha` [rad], linear between the angles the
polar was split at and held at its ends; `delta` is accepted for symmetry with
[`calculate_cl`](@ref), and the split is the one at the panel's stored deflection.
"""
separated_cl(panel::Panel, alpha) = separated_cl(panel, alpha, panel.delta)
function separated_cl(panel::Panel{Tp}, alpha::Ta, delta) where {Tp, Ta}
    R = promote_type(Tp, Ta)
    alphas, lift = panel.split_alphas, panel.separated_lift
    isempty(alphas) && return R(attached_cl(panel, alpha) / 2)
    alpha <= alphas[1] && return R(lift[1])
    alpha >= alphas[end] && return R(lift[end])
    i = min(searchsortedlast(alphas, alpha), length(alphas) - 1)  # NaN sorts last
    weight = (alpha - alphas[i]) / (alphas[i + 1] - alphas[i])
    return R(lift[i] + weight * (lift[i + 1] - lift[i]))
end

"""
    static_separation(panel, alpha, delta=panel.delta)

The separation `f` at which [`separation_lift`](@ref) gives the static polar at `alpha`
[rad]: 1 for attached flow and 0 for fully separated flow.
"""
static_separation(panel::Panel, alpha) = static_separation(panel, alpha, panel.delta)
static_separation(panel::Panel, alpha, delta) =
    lift_separation(panel, alpha, calculate_cl(panel, alpha, delta))

"""
    lift_separation(panel, alpha, cl)

The separation `f` at which [`separation_lift`](@ref) gives the lift coefficient `cl` at
`alpha` [rad], clamped to between 0 and 1.
"""
function lift_separation(panel::Panel, alpha, cl)
    separated = separated_cl(panel, alpha)
    span = attached_cl(panel, alpha) - separated
    iszero(ForwardDiff.value(span)) && return one(span)
    return clamp((cl - separated) / span, 0, 1)
end

"""
    separation_lift(separation, attached, separated)

Lift coefficient at separation `f`, between the `attached` and `separated` lift.
"""
separation_lift(separation, attached, separated) =
    separation * attached + (1 - separation) * separated

"""
    held_cl(panel, alpha, separation)

Lift coefficient of `panel` at `alpha` [rad] with its flow held at `separation`, see
[`separation_lift`](@ref).
"""
held_cl(panel::Panel, alpha, separation) =
    separation_lift(separation, attached_cl(panel, alpha), separated_cl(panel, alpha))

"""
    settle_separation!(solver, body_aero, separation, gamma_distribution=nothing;
                       units=nothing, relaxation=0.5, tol=1e-4, max_iterations=200,
                       throw_on_fail=true, kwargs...) -> Vector

Solve `body_aero` on the stall branch its panels reach from `separation`, one value per
panel, or per group of panels in `units` (vectors of panel indices sharing one value):
each pass solves the circulation ([`solve!`](@ref) with `kwargs`) with every panel held at
its value, then moves each value by `relaxation` toward the mean
[`static_separation`](@ref) of its panels at the angles the pass found, until every value
is within `tol` of it. Returns the values; `solver.sol` holds the solution at them. Throws
a [`SolveFailure`](@ref) if a solve or the settling misses its tolerance, unless
`throw_on_fail` is false.
"""
function settle_separation!(solver::Solver{P, U, T}, body_aero::BodyAerodynamics,
        separation, gamma_distribution=nothing; units=nothing, relaxation=0.5, tol=1e-4,
        max_iterations=200, throw_on_fail=true, kwargs...) where {P, U, T}
    all(start -> 0 <= start <= 1, separation) ||
        throw(ArgumentError("A separation lies between 0 and 1: got $separation."))
    groups = something(units, [[i] for i in 1:P])
    length(separation) == length(groups) ||
        throw(DimensionMismatch("One separation per unit: got $(length(separation)) " *
            "for $(length(groups)) units."))
    values = T.(separation)
    held = zeros(T, P)
    offset = similar(values)
    for _ in 1:max_iterations
        for (group, value) in zip(groups, values)
            held[group] .= value
        end
        solve!(solver, body_aero, gamma_distribution; separation=held, throw_on_fail,
               kwargs...)
        gamma_distribution = solver.sol.gamma_distribution
        for (k, group) in enumerate(groups)
            offset[k] = mean_static_separation(body_aero.panels, group,
                                               solver.lr.alpha_dist) - values[k]
        end
        maximum(abs, offset) < tol && return values
        values .+= relaxation .* offset
    end
    throw_on_fail && throw(SolveFailure("The separation did not settle in " *
        "$max_iterations passes."))
    return values
end

"""Mean [`static_separation`](@ref) of the panels of `group` at the angles `alphas`
[rad]."""
mean_static_separation(panels, group, alphas) =
    sum(static_separation(panels[i], alphas[i]) for i in group) / length(group)

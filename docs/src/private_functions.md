```@meta
CurrentModule = VortexStepMethod
```

## Private Functions

### Settings
```@docs
airfoil_settings
settings_range
```

### Solver, forces and circulation
```@docs
n_unrefined_sections
solver_kwargs
check_dimensions
calculate_AIC_matrices!
gamma_loop!
accept_root!
build_spanwise_laplacian!
local_lift_slope!
apply_artificial_viscosity!
frozen_wake!
calc_forces!
finite_full
calculate_cl
calculate_cd
calculate_cm
calculate_cd_cm
set_pitch_rate_dist!
coeffs_at_angles
nose_down
bisect_sign_change
calculate_relative_alpha_and_relative_velocity
update_effective_angle_of_attack!
induced_velocity_at
attached_trailed_loads
panel_force_moment
wing_span_flip
spanwise_extent
calculate_circulation_distribution_elliptical_wing
_compute_reference_velocity_from_distribution
smooth_distribution!
make_dual_shadow
matrix_row
```

### Panel aerodynamics
The per-panel aerodynamics, written once as pure, branch-free functions of the
section geometry and the flow. `SymbolicAWEModels` traces the same functions with
symbolic arguments to build its equations, so both packages evaluate one
definition of the physics.
```@docs
SMOOTH_FLOOR
smooth_norm
panel_span_vector
panel_chord_weight
panel_axes
inflow_angle
effective_alpha
panel_inflow
dynamic_pressure
flow_curvature_cm
spanwise_flow_drag
panel_force_directions
prescribed_va_directions
analysis_fields!
fill_skipped_analysis!
find_center_of_pressure!
compute_panel_center_of_pressures!
panel_moment
panel_couple_force
panel_loads
```

### Induced velocities
```@docs
velocity_3D_bound_vortex!
velocity_3D_trailing_vortex!
velocity_3D_vortex_segment!
velocity_3D_trailing_vortex_semiinfinite!
calculate_velocity_induced_bound_2D!
calculate_velocity_induced_single_ring_semiinfinite!
cross3!
```

### Panels, filaments and geometry updates
```@docs
update_panel_properties!
build_interps
panel_interp_types
reinit!(wing::AbstractWing)
reinit!(panel::Panel, section_1::Section, section_2::Section, aero_center, control_point, bound_point_1, bound_point_2, x_airf, y_airf, z_airf, delta, vec)
rotated_te
calculate_filaments_for_plotting
```

### Mesh refinement and billowing
```@docs
unrefined_deform!
unrefined_section_range
panel_range
deform!
compute_refined_panel_mapping!
section_centre_dist2
section_span_position
compute_refined_section_interpolation!
copy_sections
copy_sections_to_refined!
_apply_refined_section_thetas!
_panel_thetas_to_section_thetas!
_interpolate_unrefined_to_refined
span_order_key
normalize_span_order!
can_reuse_prior_refined_surface_tables
refine_mesh_for_linear_cosine_distribution!
refine_mesh_by_splitting_provided_sections!
refine_mesh_with_billowing!
apply_billowing_to_pair!
billowing_arc_length
flip_created_coord_in_pairs_if_needed!
update_non_deformed_sections!
```

### Aerodynamic data and Cp
```@docs
calculate_new_aero_data
set_polar!
split_polar!
split_knots!
unsplit!
zero_lift_alpha
steepest_lift_slope
kirchhoff_separated_cl
rising_from_zero_lift!
mean_static_separation
lift_separation
held_cl
hold_separation!
read_lift!
read_separation!
SPLIT_ALPHAS
settle_separation!
attached_cl
separated_cl
static_separation
separation_lift
refresh_polar!
polar_column!
polar_model
reads_from
same_knots
polar_knots
window_alpha
assemble_polar_matrix
load_polar_data
load_matrix_polar_data
read_aero_matrix
read_dat_coordinates
read_node_table
read_arrow_columns
read_csv_columns
write_node_rows
csv_fields
convert_node_table
delta_suffix
interpolate_matrix_nans!
remove_vector_nans
generate_polar_data
extract_literature_polar_data
parse_literature_column
interpolate_section_aero_to_refined!
validate_section_aero
```

### Examples
```@docs
copy_examples
```

## Airfoil aerodynamics (AirfoilAero)
```@meta
CurrentModule = VortexStepMethod.AirfoilAero
```

### Kulfan CST parametrization
```@docs
deform_kulfan!
chord_residual!
bernstein_basis
class_function
leading_edge_basis
truncated_least_squares
compute_optimal_x_points
normalize_airfoil
get_lower_upper
turn_trailing_edge!
```

### Shrink-wrap rolling ball
```@docs
point_buckets
turn_measure
pivot_step
push_arc!
edge_normal
pivot_contour
cut_loops
largest_linking_gap
densify_contour
enforce_min_spacing!
resample_arc
smoothed_curvature
```

### Section contour checks
```@docs
crossing_panels
segments_cross
extents_overlap
side_of_line
```

### NeuralFoil network
```@docs
load_neuralfoil_model
neuralfoil_section
neuralfoil_fused_output
fused_output
fused_output!
decode_surface_velocity
decode_surface_velocity!
surface_velocity_rows
decode_coefficients
decode_coefficients!
nn_forward
nn_forward!
add_bias!
layer_buffers
case_capacity
prepare_inputs
fill_case_input!
flip_inputs
flip_inputs!
flip_outputs
flipped_row
fuse_flipped!
squared_mahalanobis_distance
mahalanobis_case
penalize_confidence!
swish
sigmoid
```

### Polars and airfoil IO
```@docs
create_2d_polars
lei_poly_coeffs
resolve_airfoil
write_dat
write_polar
write_polar_matrix
write_aero_matrix
write_node_table
flat_plate_cf
neuralfoil_contour_solution
contour_arc
contour_arc!
arc_at_chord
arc_at_chord!
sorted_surface!
sort_pairs!
trailing_edge_speed
velocity_knots
velocity_knots!
contour_pressure
contour_pressure!
fill_node_nans!
live_xfoil_solver
xfoil_ramp
```

## OBJ mesh conversion (ObjAdapter)
```@meta
CurrentModule = VortexStepMethod.ObjAdapter
```
```@docs
read_faces
slice_mesh_at_plane
order_segments_to_contour
station_indices
airfoil_frame
build_section
contour_to_airfoil
plane_contour_to_airfoil
reorder_airfoil_selig
create_interpolations
find_circle_center_and_radius
march_edges
cut_station
tip_station
march_stations
airfoils_from_yaml
write_geometry_yaml
resolve_aero_geometry
table_path_prefix
prefix_table_paths!
plot_airfoil_fit
migrate_node_tables
```

## Makie plotting internals
```@meta
CurrentModule = Base.get_extension(VortexStepMethod, :VortexStepMethodMakieExt)
```
```@docs
display_named
span_axis
create_geometry_plot_makie
plot_line_segment_makie!
set_axes_equal_makie!
polar_style
widen_flat_ylims!
spanwise_curves
map_airfoil_3d
fitted_airfoil_3d
generated_slices
airfoil_skin_geometry
panel_contour
panel_normal
plate_hinge_local
panel_plate_geometry
panel_polar_curves
PLATE_FACES
Makie.plot!(ax, panel::VortexStepMethod.Panel)
Makie.plot!(ax, body::VortexStepMethod.BodyAerodynamics)
Makie.plot!(body::VortexStepMethod.BodyAerodynamics)
```
```@meta
CurrentModule = VortexStepMethod
```

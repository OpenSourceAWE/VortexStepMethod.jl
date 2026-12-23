module FakeMakieNoCurrentBackend end

module FakeMakieCurrentBackendThrows
    current_backend() = error("boom")
end

module FakeMakieReturnsCairoModule
    import CairoMakie
    current_backend() = CairoMakie
end

module FakeMakieReturnsOtherModule
    import Base
    current_backend() = Base
end
using CairoMakie
import GLMakie
using MakieControlPlots
# MakieControlPlots activates GLMakie on load; force CairoMakie so headless
# figure saving uses the software backend.
CairoMakie.activate!()

using VortexStepMethod
using VortexStepMethod.AirfoilAero: lei_poly_coeffs
using Test

const makie_ext = Base.get_extension(VortexStepMethod, :VortexStepMethodMakieExt)

"""
    drawn_titles(fig) -> Vector{String}

Texts of the `Label`s and of the visible `Axis`/`Axis3` titles drawn on `fig`.
"""
function drawn_titles(fig)
    titles = String[]
    for block in fig.content
        if block isa Label
            push!(titles, string(block.text[]))
        elseif block isa Union{Axis, Axis3} && block.titlevisible[]
            push!(titles, string(block.title[]))
        end
    end
    return titles
end

"""
    drawn_lift(fig) -> Vector{Vector{Float64}}

Values of each line on the "CL Distribution" axis of a `plot_combined_analysis` figure.
"""
function drawn_lift(fig)
    ax = only(filter(fig.content) do block
        block isa Axis && startswith(block.title[], "CL Distribution")
    end)
    return [last.(line[1][]) for line in ax.scene.plots if line isa Lines]
end

"""
    va_vec_at(alpha_deg)

Apparent wind of 20 m/s at `alpha_deg` [deg] without sideslip.
"""
va_vec_at(alpha_deg) = 20.0 .* [cosd(alpha_deg), 0.0, sind(alpha_deg)]

global ram_wing = ram_air_matrix_wing(; n_panels=20, n_sections=4,
                          alpha_range=deg2rad.(-1:1.0:1),
                          delta_range=deg2rad.(-1:1.0:1))

function create_body_aero(; aero_model=INVISCID, aero_data=nothing, span=20.0)
    n_panels = 20          # Number of panels
    chord = 1.0            # Chord length [m]
    va = 20.0              # Magnitude of inflow velocity [m/s]
    alpha_deg = 30.0       # Angle of attack [degrees]
    alpha = deg2rad(alpha_deg)

    wing = Wing(n_panels, spanwise_distribution=LINEAR)

    add_section!(wing,
        [0.0, span/2, 0.0],
        [chord, span/2, 0.0],
        aero_model, aero_data)
    add_section!(wing,
        [0.0, -span/2, 0.0],
        [chord, -span/2, 0.0],
        aero_model, aero_data)

    refine!(wing)
    body_aero = BodyAerodynamics([wing])
    va_vec = [cos(alpha), 0.0, sin(alpha)] .* va
    set_va!(body_aero, va_vec)
    body_aero
end

@testset "Plotting (Makie)" begin
    save_dir = mktempdir()
    body_aero = create_body_aero()

    fig = plot_geometry(
        body_aero,
        "Rectangular_wing_geometry";
        data_type=".png",
        save_path=save_dir,
        is_save=true,
        is_show=false)
    @test fig isa Figure

    @test hasmethod(VortexStepMethod.show_plot, Tuple{Figure})
    @test_throws MethodError VortexStepMethod.show_plot(nothing)
    @test_nowarn VortexStepMethod.show_plot(fig)

    for view_name in ("angled", "front", "side", "top")
        @test isfile(joinpath(save_dir,
                              "Rectangular_wing_geometry_$(view_name)_view.png"))
    end

    # Initialize the solvers
    wing = only(body_aero.wings)
    vsm_solver = Solver(wing.n_panels, wing.n_unrefined_sections;
        aerodynamic_model_type=VSM)
    llt_solver = Solver(wing.n_panels, wing.n_unrefined_sections;
        aerodynamic_model_type=LLT)

    # Solve the VSM and LLT
    results_vsm = solve!(vsm_solver, body_aero)
    results_llt = solve!(llt_solver, body_aero)

    # Plot spanwise distributions
    y_coordinates = [panel.aero_center[2]
                     for panel in body_aero.panels]

    fig = plot_distribution(
        [y_coordinates, y_coordinates],
        [results_vsm, results_llt],
        ["VSM", "LLT"],
        title="Spanwise Distributions",
        is_show=false
    )
    @test fig isa Figure

    @testset "loaded together, VortexStepMethod and MakieControlPlots clash in no name" begin
        user = Module()
        Core.eval(user, :(using VortexStepMethod, MakieControlPlots))
        @test all(name -> isdefined(user, name), names(VortexStepMethod))
        @test Core.eval(user, :(plot_polars([$vsm_solver], [$body_aero], ["VSM"];
            angle_range=[0.0, 5.0], is_save=false, is_show=false))) isa Figure
        @test Core.eval(user, :(plot_polars((alpha=[0.0, 4.0], cl=[0.1, 0.5])))) isa
              MakieControlPlots.PlotX
    end

    # Plot polar curves
    va = 20.0
    angle_range = range(0, 20, 20)
    fig = plot_polars(
        [llt_solver, vsm_solver],
        [body_aero, body_aero],
        ["VSM", "LLT"],
        angle_range=angle_range,
        angle_type="angle_of_attack",
        va=va,
        title="Rectangular Wing Polars",
        data_type=".png",
        save_path=save_dir,
        is_save=true,
        is_show=false
    )
    @test fig isa Figure
    @test isfile(joinpath(save_dir, "Rectangular_Wing_Polars.png"))

    # Plot polars with CL vs CD (cl_over_cd=false)
    fig = plot_polars(
        [llt_solver, vsm_solver],
        [body_aero, body_aero],
        ["VSM", "LLT"],
        angle_range=angle_range,
        angle_type="angle_of_attack",
        va=va,
        title="Polars CL vs CD",
        is_save=false,
        is_show=false,
        cl_over_cd=false
    )
    @test fig isa Figure

    # Plot combined analysis with cl_over_cd
    fig = plot_combined_analysis(
        vsm_solver, body_aero, results_vsm;
        angle_range=angle_range,
        angle_type="angle_of_attack",
        angle_of_attack=30.0,
        va=va,
        title="Combined Analysis",
        data_type=".png",
        save_path=save_dir,
        is_save=true,
        is_show=false,
        cl_over_cd=true
    )
    @test fig isa Figure
    @test isfile(joinpath(save_dir, "Combined_Analysis.png"))

    # Plot combined analysis with cl_over_cd=false
    fig = plot_combined_analysis(
        vsm_solver, body_aero, results_vsm;
        angle_range=angle_range,
        angle_type="angle_of_attack",
        angle_of_attack=30.0,
        va=va,
        title="Combined CL vs CD",
        is_save=false,
        is_show=false,
        cl_over_cd=false
    )
    @test fig isa Figure

    @testset "plot_combined_analysis draws the spanwise lift of each solution" begin
        half_body = create_body_aero(; span=10.0)
        shared = Solver(wing.n_panels, wing.n_unrefined_sections)
        lift_of(body) = copy(solve!(shared, body).cl_distribution)
        set_va!(body_aero, va_vec_at(5.0))
        set_va!(half_body, va_vec_at(5.0))
        expected = [lift_of(body_aero), lift_of(half_body)]
        @test !isapprox(expected[1], expected[2]; rtol=0.01)

        combined(solver, bodies, results; kwargs...) = plot_combined_analysis(solver,
            bodies, results; angle_range=[0.0, 5.0], va=20.0, is_show=false, kwargs...)
        fig = combined([shared, shared], [body_aero, half_body], [shared.sol, shared.sol];
            labels=["full", "half"], angle_of_attack_for_spanwise_distribution=5.0)
        @test isapprox(drawn_lift(fig), expected; rtol=1e-3)

        # without an angle, the solution it is given is drawn
        set_va!(body_aero, va_vec_at(8.0))
        given = lift_of(body_aero)
        fig = combined(shared, body_aero, shared.sol;
            angle_of_attack_for_spanwise_distribution=nothing)
        @test isapprox(only(drawn_lift(fig)), given; rtol=1e-6)

        forces_only = Solver(wing.n_panels, wing.n_unrefined_sections;
            is_only_f_and_gamma_output=true)
        for (angle, lift) in ((nothing, given), (5.0, expected[1]))
            set_va!(body_aero, va_vec_at(8.0))
            fig = combined(forces_only, body_aero, solve!(forces_only, body_aero);
                angle_of_attack_for_spanwise_distribution=angle)
            @test isapprox(only(drawn_lift(fig)), lift; rtol=1e-3)
        end
    end

    @testset "show_title=false hides the title but still names the file" begin
        fig = plot_geometry(body_aero, "Hidden geometry"; is_show=false)
        @test "Hidden geometry" in drawn_titles(fig)
        fig = plot_geometry(body_aero, "Hidden geometry"; data_type=".png",
            save_path=save_dir, is_save=true, is_show=false, show_title=false)
        @test isempty(drawn_titles(fig))
        @test isfile(joinpath(save_dir, "Hidden_geometry_top_view.png"))

        distribution_args = ([y_coordinates], [results_vsm], ["VSM"])
        fig = plot_distribution(distribution_args...; title="Hidden distribution",
            is_show=false)
        @test "Hidden distribution" in drawn_titles(fig)
        fig = plot_distribution(distribution_args...; title="Hidden distribution",
            data_type=".png", save_path=save_dir, is_save=true, is_show=false,
            show_title=false)
        @test "Hidden distribution" ∉ drawn_titles(fig)
        @test "CL Distribution" in drawn_titles(fig)
        @test isfile(joinpath(save_dir, "Hidden_distribution.png"))

        combined_kwargs = (angle_range=range(0, 10, 2), va, is_show=false)
        fig = plot_combined_analysis(vsm_solver, body_aero, results_vsm;
            title="Hidden combined", combined_kwargs...)
        @test "Hidden combined" in drawn_titles(fig)
        fig = plot_combined_analysis(vsm_solver, body_aero, results_vsm;
            title="Hidden combined", data_type=".png", save_path=save_dir,
            is_save=true, show_title=false, combined_kwargs...)
        @test "Hidden combined" ∉ drawn_titles(fig)
        @test "Wing Geometry" in drawn_titles(fig)
        @test isfile(joinpath(save_dir, "Hidden_combined.png"))
    end

    @testset "a plot saved under GLMakie can then be shown" begin
        MakieControlPlots.GLMakie.activate!()
        try
            fig = plot_distribution([y_coordinates], [results_vsm], ["VSM"];
                title="Saved then shown", data_type=".png", save_path=save_dir,
                is_save=true, is_show=false)
            @test isfile(joinpath(save_dir, "Saved_then_shown.png"))
            makie_ext.display_named(fig, "Saved then shown")
            @test fig.scene.current_screens == [makie_ext.SCREENS["Saved then shown"]]
        finally
            screen = pop!(makie_ext.SCREENS, "Saved then shown", nothing)
            isnothing(screen) || close(screen)
            CairoMakie.activate!()
        end
    end

    @testset "round-off CS plots flat, a varying CS keeps its autoscale" begin
        fig = Figure()
        ax_noise = Axis(fig[1, 1])
        makie_ext.widen_flat_ylims!(ax_noise, [[1e-16, -1e-16], [0.0, NaN]])
        @test ax_noise.limits[][2] == (-0.05, 0.05)
        ax_wide = Axis(fig[1, 2])
        makie_ext.widen_flat_ylims!(ax_wide, [[0.0, 0.5]])
        @test isnothing(ax_wide.limits[][2])
    end

    # Test polar data plotting
    body_aero = BodyAerodynamics([ram_wing])
    fig = plot_polar_data(body_aero; is_show=false)
    @test fig isa Figure

    fig_rect = plot_polar_data(body_aero;
        alphas=collect(deg2rad.(-5:1.0:15)),
        delta_tes=collect(deg2rad.(-3:1.0:5)),
        is_show=false)
    @test fig_rect isa Figure

    # Edge cases: empty panels and distributed apparent wind
    body_aero_empty = create_body_aero()
    empty!(body_aero_empty.panels)
    @test_throws Exception plot_geometry(
        body_aero_empty,
        "Rectangular_wing_geometry_empty_panels";
        is_save=false,
        is_show=false,
    )

    body_aero_distributed = create_body_aero()
    n_panels = length(body_aero_distributed.panels)
    va_vec_dist = repeat([12.0 0.0 1.0], n_panels, 1)
    set_va!(body_aero_distributed, va_vec_dist)

    @test body_aero_distributed.has_distributed_va
    fig = plot_geometry(
        body_aero_distributed,
        "Rectangular_wing_geometry_distributed_va";
        is_save=false,
        is_show=false,
    )
    @test fig !== nothing

    literature_csv = joinpath(save_dir, "polar_literature_aoa.csv")
    open(literature_csv, "w") do io
        write(io, "AOA,cl,cd,cs\n")
        write(io, "0.0,0.1,0.01,0.0\n")
        write(io, "5.0,0.5,0.02,0.01\n")
        write(io, "10.0,0.9,0.04,0.02\n")
    end

    fig = plot_polars(
        Solver[],
        BodyAerodynamics[],
        ["Literature"],
        literature_path_list=[literature_csv],
        title="Literature AOA Header",
        is_save=false,
        is_show=false,
    )
    @test fig !== nothing

    # Unit tests for shared extract_literature_polar_data
    using DelimitedFiles

    # Tuple parsing branch (e.g. readdlm(...; header=true) shape)
    tuple_table = [0.0 0.10 0.010; 5.0 0.20 0.020]
    tuple_header = [" AoA " "CL" "CD"]
    tuple_result = VortexStepMethod.extract_literature_polar_data(
        (tuple_table, tuple_header), "tuple.csv")
    @test tuple_result.polar_data[1] == tuple_table[:, 1]
    @test tuple_result.polar_data[2] == tuple_table[:, 2]
    @test tuple_result.polar_data[3] == tuple_table[:, 3]
    @test tuple_result.polar_data[4] == zeros(size(tuple_table, 1))
    @test all(isnan, tuple_result.cmx)
    @test all(isnan, tuple_result.cmy)
    @test all(isnan, tuple_result.cmz)

    # Matrix parsing branch (header in first row + explicit CS column)
    matrix_data = Any[
        "alpha" "cl" "cd" "cs";
        0.0 0.11 0.011 0.001;
        4.0 0.21 0.021 0.002
    ]
    matrix_result = VortexStepMethod.extract_literature_polar_data(
        matrix_data, "matrix.csv")
    @test Float64.(matrix_result.polar_data[1]) == [0.0, 4.0]
    @test Float64.(matrix_result.polar_data[2]) == [0.11, 0.21]
    @test Float64.(matrix_result.polar_data[3]) == [0.011, 0.021]
    @test Float64.(matrix_result.polar_data[4]) == [0.001, 0.002]

    # Missing required columns should throw a clear ArgumentError
    bad_data = Any[
        "aoa" "cl" "cs";
        0.0 0.1 0.0
    ]
    @test_throws ArgumentError VortexStepMethod.extract_literature_polar_data(
        bad_data, "bad.csv")

    # CM coefficient extraction from literature data
    cm_csv = joinpath(save_dir, "lit_cm.csv")
    open(cm_csv, "w") do io_cm
        write(io_cm,
            "alpha,cl,cd,cs,cmx,cmy,cmz\n" *
            "0.0,0.1,0.01,0.0,0.001,0.002,0.003\n" *
            "5.0,0.5,0.02,0.01,0.004,0.005,0.006\n")
    end
    cm_result = VortexStepMethod.extract_literature_polar_data(
        readdlm(cm_csv, ','), cm_csv)
    @test cm_result.polar_data[1] == [0.0, 5.0]
    @test Float64.(cm_result.cmx) == [0.001, 0.004]
    @test Float64.(cm_result.cmy) == [0.002, 0.005]
    @test Float64.(cm_result.cmz) == [0.003, 0.006]

    # angle_type="side_slip" literature loading
    beta_csv = joinpath(save_dir, "lit_beta.csv")
    open(beta_csv, "w") do io_beta
        write(io_beta,
            "alpha,beta,cl,cd,cs\n" *
            "7.4,0.0,0.7,0.06,0.0\n" *
            "7.4,5.0,0.68,0.07,0.01\n")
    end
    beta_result = VortexStepMethod.extract_literature_polar_data(
        readdlm(beta_csv, ','), beta_csv;
        angle_type="side_slip")
    @test beta_result.polar_data[1] == [0.0, 5.0]

    # Integration: literature CSV with AoA alias and no CS
    lit_no_cs_path = joinpath(save_dir, "lit_no_cs.csv")
    open(lit_no_cs_path, "w") do io_no_cs
        write(io_no_cs, "aoa,cl,cd\n0.0,0.10,0.010\n5.0,0.20,0.020\n")
    end
    fig_lit_no_cs = plot_polars(
        Solver[],
        BodyAerodynamics[],
        ["Literature no CS"];
        literature_path_list=[lit_no_cs_path],
        is_save=false,
        is_show=false
    )
    @test fig_lit_no_cs !== nothing

    # Integration: missing CD column should fail
    lit_bad_path = joinpath(save_dir, "lit_bad.csv")
    open(lit_bad_path, "w") do io_bad
        write(io_bad, "alpha,cl\n0.0,0.10\n5.0,0.20\n")
    end
    @test_throws ArgumentError plot_polars(
        Solver[],
        BodyAerodynamics[],
        ["Literature bad"];
        literature_path_list=[lit_bad_path],
        is_save=false,
        is_show=false
    )

    # Test show_moments=true with literature data
    cm_lit_path = joinpath(save_dir, "lit_moments.csv")
    open(cm_lit_path, "w") do io_cm_lit
        write(io_cm_lit,
            "alpha,cl,cd,cs,cmx,cmy,cmz\n" *
            "0.0,0.1,0.01,0.0,0.001,0.002,0.003\n" *
            "5.0,0.5,0.02,0.01,0.004,0.005,0.006\n")
    end
    fig_moments = plot_polars(
        Solver[],
        BodyAerodynamics[],
        ["Literature with moments"];
        literature_path_list=[cm_lit_path],
        show_moments=true,
        is_save=false,
        is_show=false
    )
    @test fig_moments !== nothing

    # Test show_moments=false (default)
    no_cm_path = joinpath(save_dir, "lit_no_cm.csv")
    open(no_cm_path, "w") do io_no_cm
        write(io_no_cm,
            "alpha,cl,cd\n" *
            "0.0,0.1,0.01\n5.0,0.5,0.02\n")
    end
    fig_no_moments = plot_polars(
        Solver[],
        BodyAerodynamics[],
        ["Literature no moments"];
        literature_path_list=[no_cm_path],
        show_moments=false,
        is_save=false,
        is_show=false
    )
    @test fig_no_moments !== nothing

    # Tests for save_plot function
    @testset "_active_backend_prefers_vector_output" begin
        @test makie_ext !== nothing

        active_backend_prefers_vector_output =
            getfield(makie_ext, :_active_backend_prefers_vector_output)


        @test active_backend_prefers_vector_output(FakeMakieNoCurrentBackend) == false
        @test active_backend_prefers_vector_output(FakeMakieCurrentBackendThrows) == false

        @test active_backend_prefers_vector_output(FakeMakieReturnsCairoModule) == true
        @test active_backend_prefers_vector_output(FakeMakieReturnsOtherModule) == false
    end

    body_aero = create_body_aero()
    fig = plot_geometry(
        body_aero,
        "save_plot_test";
        is_save=false,
        is_show=false)
    @test fig isa Figure

    active_backend_prefers_vector_output =
        getfield(makie_ext, :_active_backend_prefers_vector_output)

    # Explicit data_type picks the extension.
    VortexStepMethod.save_plot(fig, save_dir, "test_explicit_png", data_type=".png")
    @test isfile(joinpath(save_dir, "test_explicit_png.png"))

    VortexStepMethod.save_plot(fig, save_dir, "test_explicit_pdf", data_type=".pdf")
    @test isfile(joinpath(save_dir, "test_explicit_pdf.pdf"))

    # data_type=nothing picks it from the active backend, and writes only that one.
    VortexStepMethod.save_plot(fig, save_dir, "test_backend_aware", data_type=nothing)
    pdf_path = joinpath(save_dir, "test_backend_aware.pdf")
    png_path = joinpath(save_dir, "test_backend_aware.png")
    expected_ext = active_backend_prefers_vector_output(Makie) ? ".pdf" : ".png"
    @test xor(isfile(pdf_path), isfile(png_path))
    @test isfile(joinpath(save_dir, "test_backend_aware" * expected_ext))

    # Spaces become underscores and percent signs become "pct" in the file name.
    VortexStepMethod.save_plot(fig, save_dir, "test with spaces", data_type=".png")
    @test isfile(joinpath(save_dir, "test_with_spaces.png"))

    VortexStepMethod.save_plot(fig, save_dir, "test%efficiency", data_type=".png")
    @test isfile(joinpath(save_dir, "testpctefficiency.png"))

    VortexStepMethod.save_plot(fig, save_dir, "test %efficiency metric", data_type=".png")
    @test isfile(joinpath(save_dir, "test_pctefficiency_metric.png"))

    # A save_path that does not exist yet is created.
    nested_dir = joinpath(save_dir, "nested_save_plot_dir")
    @test !isdir(nested_dir)
    VortexStepMethod.save_plot(fig, nested_dir, "test_nested_dir", data_type=".png")
    @test isdir(nested_dir)
    @test isfile(joinpath(nested_dir, "test_nested_dir.png"))

    @test_throws ArgumentError VortexStepMethod.save_plot(fig, nothing, "test_title",
                                                          data_type=".png")
end

"""
Build a body whose refined sections carry a [`SectionAero`](@ref) surface table, so
the lofted airfoil-skin plotting path (`plot!(...; airfoils=true)`) has contours.
"""
function create_body_aero_with_skin(; n_panels=4)
    xs = [1.0, 0.75, 0.25, 0.0, 0.25, 0.75, 1.0]
    ys = [0.0, 0.05, 0.05, 0.0, -0.05, -0.05, 0.0]
    n_node = length(xs)
    alpha_range = deg2rad.([-2.0, 0.0, 2.0])
    x = reshape(xs, n_node, 1)
    y = reshape(ys, n_node, 1)
    cp = zeros(n_node, length(alpha_range), 1)
    cf = fill(0.003, n_node, length(alpha_range), 1)
    section_aero = SectionAero(alpha_range, [0.0], x, y, cp, cf)

    # POLAR_VECTORS, so the panels carry the interpolations a live polar rewrites.
    polar = (alpha_range, [0.0, 0.5, 1.0], fill(0.02, 3), fill(-0.05, 3))
    wing = Wing(n_panels, spanwise_distribution=LINEAR)
    add_section!(wing, [0.0, 2.0, 0.0], [1.0, 2.0, 0.0], POLAR_VECTORS, polar, section_aero)
    add_section!(wing, [0.0, -2.0, 0.0], [1.0, -2.0, 0.0], POLAR_VECTORS, polar,
                 section_aero)
    refine!(wing)
    body_aero = BodyAerodynamics([wing])
    set_va!(body_aero, [20.0, 0.0, 1.0])
    return body_aero, n_node
end

"""
The `(cl, cd, cm)` curves `plot_section_polars` drew for its `curve`-th panel.
"""
section_polar_curves(plt, curve) = Tuple(channel[curve] for channel in plt.Y)

@testset "plot_section_polars draws cl, cd and cm per panel for every aero model" begin
    alphas = deg2rad.(-2:1.0:2)
    inviscid = create_body_aero()
    inviscid_plt = plot_section_polars(inviscid; panels=[1, 20], alphas, is_show=false)

    @testset "one curve per chosen panel, all panels by default" begin
        @test inviscid_plt.X ≈ rad2deg.(alphas)
        @test length(inviscid_plt.Y) == 3
        @test all(length(channel) == 2 for channel in inviscid_plt.Y)
        all_panels = plot_section_polars(inviscid; is_show=false)
        @test length(all_panels.Y[1]) == length(inviscid.panels)
    end

    @testset "INVISCID panel is thin-airfoil lift without drag or moment" begin
        cl, cd, cm = section_polar_curves(inviscid_plt, 2)
        @test cl ≈ 2π .* alphas
        @test all(iszero, cd)
        @test all(iszero, cm)
    end

    @testset "POLAR_VECTORS panel follows its polar table" begin
        vectors, _ = create_body_aero_with_skin()
        plt = plot_section_polars(vectors; panels=1, alphas, is_show=false)
        cl, cd, cm = section_polar_curves(plt, 1)
        @test cl ≈ 0.5 .+ 0.25 .* rad2deg.(alphas)
        @test cd ≈ fill(0.02, length(alphas))
        @test cm ≈ fill(-0.05, length(alphas))
    end

    @testset "POLY panel follows its Breukels polynomials" begin
        cl_coeffs, cd_coeffs, cm_coeffs = lei_poly_coeffs(2.0, 0.5)
        poly = create_body_aero(; aero_model=POLY,
                                aero_data=(cl_coeffs, cd_coeffs, cm_coeffs))
        plt = plot_section_polars(poly; panels=2, alphas, is_show=false)
        cl, cd, cm = section_polar_curves(plt, 1)
        @test cl ≈ evalpoly.(rad2deg.(alphas), Ref(cl_coeffs))
        @test cd ≈ evalpoly.(rad2deg.(alphas), Ref(cd_coeffs))
        @test cm ≈ evalpoly.(rad2deg.(alphas), Ref(cm_coeffs))
    end

    @testset "POLAR_MATRICES panel is evaluated at the passed delta" begin
        matrices = BodyAerodynamics([ram_wing])
        panel = matrices.panels[3]
        flap_alphas = deg2rad.(-1:0.5:1)
        delta = deg2rad(1.0)
        deflected = section_polar_curves(plot_section_polars(matrices; panels=3,
            alphas=flap_alphas, delta, is_show=false), 1)
        stored = section_polar_curves(plot_section_polars(matrices; panels=3,
            alphas=flap_alphas, is_show=false), 1)
        @test deflected[1] ≈ panel.cl_interp.(flap_alphas, delta)
        @test deflected[2] ≈ panel.cd_interp.(flap_alphas, delta)
        @test deflected[3] ≈ panel.cm_interp.(flap_alphas, delta)
        @test stored[1] ≈ panel.cl_interp.(flap_alphas, panel.delta)
        # cd is stored to four decimals, which a 1 deg deflection does not reach; cl does.
        @test deflected[1] != stored[1]
    end

    @testset "is_save writes section_polars.png" begin
        # Saving shows the plot first; shown under CairoMakie it waits on an image viewer.
        GLMakie.activate!()
        save_dir = mktempdir()
        try
            plot_section_polars(inviscid; panels=1, alphas, is_show=false, is_save=true,
                                save_path=save_dir)
        finally
            GLMakie.closeall()
            CairoMakie.activate!()
        end
        @test isfile(joinpath(save_dir, "section_polars.png"))
    end
end

@testset "Airfoil skin (Makie)" begin
    airfoil_skin_geometry = getfield(makie_ext, :airfoil_skin_geometry)
    skin_observables = getfield(makie_ext, :AIRFOIL_SKIN_OBSERVABLES)
    skin_observables[] = nothing

    body_aero, n_node = create_body_aero_with_skin(; n_panels=4)
    n_sections = length(body_aero.wings[1].refined_sections)

    vertices, faces, ribs = airfoil_skin_geometry(body_aero)
    @test length(ribs) == n_sections
    @test all(rib -> length(rib) == n_node, ribs)
    @test !isempty(vertices)
    # Each of the (n_sections - 1) lofted strips triangulates (n_node - 1) quads.
    @test length(faces) == 2 * (n_sections - 1) * (n_node - 1)

    # Static airfoil-skin plot.
    fig = Figure()
    ax = Axis3(fig[1, 1])
    plots = Makie.plot!(ax, body_aero; airfoils=true)
    @test !isempty(plots)
    @test plots isa Vector{Makie.AbstractPlot}

    # Observable airfoil-skin plot registers the body for pose updates.
    fig_obs = Figure()
    ax_obs = Axis3(fig_obs[1, 1])
    Makie.plot!(ax_obs, body_aero; airfoils=true, use_observables=true)
    @test !isnothing(skin_observables[])
    @test haskey(skin_observables[], objectid(body_aero))

    # In-place update refreshes the registered skin observables without error.
    @test_nowarn Makie.plot!(body_aero)

    # Live polars: the skin has to draw the panel's stored deformed shape, not the
    # tabulated contour, or a deformation bug is invisible in the picture.
    basis = VortexStepMethod.AirfoilAero.KulfanBasis()
    base = VortexStepMethod.KulfanParameters(fill(0.15, 8), fill(-0.05, 8), 0.0, 0.0)
    cambered = VortexStepMethod.AirfoilAero.deform_kulfan(basis, base,
        @. 0.08 * basis.x * (1 - basis.x))
    for panel in body_aero.panels
        VortexStepMethod.set_polar!(panel, deg2rad.([-4.0, 0.0, 4.0]),
            [0.3, 0.5, 0.7], [0.02, 0.02, 0.03], [-0.05, -0.05, -0.05];
            shape=cambered)
    end
    @test body_aero.panels[1].live_shape === cambered
    v_live, f_live, ribs_live = airfoil_skin_geometry(body_aero)
    live_nodes = length(VortexStepMethod.AirfoilAero.kulfan_to_coordinates(cambered)[1])
    @test live_nodes != n_node                       # the two routes are distinguishable
    @test all(rib -> length(rib) == live_nodes, ribs_live)
    @test length(f_live) == 2 * (n_sections - 1) * (live_nodes - 1)
    @test_nowarn Makie.plot!(Axis3(Figure()[1, 1]), body_aero; airfoils=true)
    for panel in body_aero.panels
        panel.live_shape = nothing
    end
    @test all(rib -> length(rib) == n_node, airfoil_skin_geometry(body_aero)[3])

    # A body without any surface aero yields no skin geometry, but still plots.
    plain_body = create_body_aero()
    v_plain, f_plain, ribs_plain = airfoil_skin_geometry(plain_body)
    @test isempty(v_plain)
    @test isempty(f_plain)
    @test isempty(ribs_plain)

    # Update path is a no-op (no error) when the body was never registered.
    skin_observables[] = nothing
    @test_nowarn Makie.plot!(plain_body)

    # border_linewidth flows through the standard (non-airfoil) panel plot.
    fig_lw = Figure()
    ax_lw = Axis3(fig_lw[1, 1])
    plots_lw = @test_nowarn Makie.plot!(ax_lw, plain_body; border_linewidth=3.0)
    @test plots_lw isa Vector{Makie.AbstractPlot}
    @test length(plots_lw) == 2 * length(plain_body.panels)
end

@testset "border_color colours every panel border" begin
    body = create_body_aero()
    border_colors(plots) = [p.color[] for p in plots if p isa Lines]
    gray = Makie.to_color(:gray)
    for use_observables in (false, true)
        plots = Makie.plot!(Axis3(Figure()[1, 1]), body; use_observables,
            border_color=:gray)
        @test border_colors(plots) == fill(gray, length(body.panels))
    end
    panel_plots = Makie.plot!(Axis3(Figure()[1, 1]), body.panels[1]; border_color=:gray)
    @test border_colors(panel_plots) == [gray]
    for (target, n_borders) in ((body, length(body.panels)), (body.panels[1], 1))
        fig = Makie.plot(target; border_color=:gray)
        @test border_colors(content(fig[1, 1]).scene.plots) == fill(gray, n_borders)
    end
    default_plots = Makie.plot!(Axis3(Figure()[1, 1]), body)
    @test all(==(Makie.to_color(:black)), border_colors(default_plots))
end

@testset "generated_slices reads the deflected .dat under its generated name" begin
    gen_dir, _ = ram_air_matrix_dir(; n_sections=4,
        alpha_range=deg2rad.(-1:1.0:1), delta_range=deg2rad.(-1:1.0:1))
    fit_pts(x, y) = Point2f.(x, y)

    for delta in (-1.0, 1.0)
        slices, _, _ = @test_nowarn makie_ext.generated_slices(gen_dir, delta, fit_pts)
        @test all(s -> !isempty(s.d2.def), slices)
        @test all(s -> s.def3d !== nothing, slices)
    end
end

@testset "show_title=false hides the airfoil and section polar titles" begin
    body_aero, _ = create_body_aero_with_skin()
    @test plot_section_polars(body_aero; is_show=false).title == "Section polars"
    @test plot_section_polars(body_aero; is_show=false, show_title=false).title == ""

    _, geometry_file = ram_air_matrix_dir(; n_sections=4,
        alpha_range=deg2rad.(-1:1.0:1), delta_range=deg2rad.(-1:1.0:1))
    obj_adapter = VortexStepMethod.ObjAdapter
    airfoil = first(obj_adapter.airfoils_from_yaml(geometry_file))
    fig, _ = obj_adapter.plot_airfoil_fit(airfoil.x, airfoil.y; title="Hidden fit",
        is_show=false)
    @test "Hidden fit" in drawn_titles(fig)
    fig, _ = obj_adapter.plot_airfoil_fit(airfoil.x, airfoil.y; title="Hidden fit",
        is_show=false, show_title=false)
    @test drawn_titles(fig) == ["Kulfan Parameters"]

    airfoils_title = "Airfoils: geometry.yaml"
    for overlay in (false, true)
        fig = obj_adapter.plot_airfoils(geometry_file; overlay, is_show=false)
        @test airfoils_title in drawn_titles(fig)
        fig = obj_adapter.plot_airfoils(geometry_file; overlay, is_show=false,
            show_title=false)
        @test airfoils_title ∉ drawn_titles(fig)
    end
end

@testset "Audit slices (Makie)" begin
    # An all-NaN deflected .dat reads as empty; here a header-only file stands in.
    gen_dir, _ = ram_air_matrix_dir(; n_sections=4,
        alpha_range=deg2rad.(-1:1.0:1), delta_range=deg2rad.(-1:1.0:1))
    obj = joinpath(dirname(@__DIR__), "..", "data", "ram_air_kite",
                   "ram_air_kite_body.obj")
    audit_dir = joinpath(mktempdir(), "audit")
    cp(gen_dir, audit_dir)
    rows = YAML.load_file(joinpath(audit_dir, "geometry.yaml"))["wing_sections"]["data"]
    d1 = joinpath(audit_dir, "airfoils", "$(rows[1][1])_d1.dat")
    @test isfile(d1)
    open(d1, "w") do io
        println(io, "deflection")
    end

    slices, _, _ = @test_logs((:warn, r"no finite coordinates"), match_mode=:any,
        makie_ext.generated_slices(audit_dir, 1.0, (x, y) -> Point2f[]))
    skipped = first(slices)
    @test skipped.def3d === nothing
    @test isempty(skipped.d2.def)
    @test isempty(skipped.d2.def_kulfan)
    @test any(s -> s.def3d !== nothing, slices)

    fig = VortexStepMethod.ObjAdapter.plot_slices_3d(
        audit_dir; delta=1.0, obj_path=obj, is_show=false)
    @test fig isa Figure
end
nothing

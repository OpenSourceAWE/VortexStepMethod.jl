using Test
import YAML
using VortexStepMethod
using VortexStepMethod.ObjAdapter: resolve_aero_geometry
using VortexStepMethod.AirfoilAero: MASURE_PARAMETERS, ExtraTreesForest, MasureModel,
                                    load_masure_model, masure_aero, resolve_airfoil,
                                    write_yaml, npzread

fixture_dir = joinpath(@__DIR__, "data", "masure")

@testset "masure regression" begin
    @testset "Extra-Trees evaluation matches sklearn predict, on-split rows too" begin
        reference = npzread(joinpath(fixture_dir, "reference.npz"))
        model = load_masure_model(1e6, fixture_dir)
        for (row, expected) in zip(eachrow(reference["X"]), eachrow(reference["Y"]))
            params = Dict(zip(MASURE_PARAMETERS, row[1:6]))
            cl, cd, cm = masure_aero(model, params, [row[7]])
            @test [cd[1], cl[1], cm[1]] == expected
        end
    end

    @testset "phi feeds the model's 5th input and lambda its 6th, as it was trained" begin
        # One stump per output, splitting the unscaled input `feature` at 0.5.
        stump(feature) = ExtraTreesForest(Int32[1], Int32[2, 0, 0], Int32[3, 0, 0],
                                          Int32[feature, 0, 0], [0.5, 0, 0], [0, 1.0, 2.0])
        params = Dict("t" => 0.08, "eta" => 0.2, "kappa" => 0.09, "delta" => -2.0,
                      "lambda" => 0.3, "phi" => 0.65)
        for (feature, name) in ((5, "phi"), (6, "lambda"))
            model = MasureModel(zeros(7), ones(7), fill(stump(feature), 3))
            cl, _, _ = masure_aero(model, params, [0.0])
            @test cl[1] == (params[name] > 0.5 ? 2.0 : 1.0)
        end
    end

    @testset "load_masure_model gives several tasks at once the same model" begin
        # A directory no other test has loaded, so every task finds the cache cold
        cold = mktempdir()
        cp(joinpath(fixture_dir, "ET_re1e6.npz"), joinpath(cold, "ET_re1e6.npz"))
        tasks = [Threads.@spawn load_masure_model(1e6, cold) for _ in 1:8]
        models = fetch.(tasks)
        @test all(model -> model === models[1], models)
    end

    @testset "load_masure_model rejects an untrained Re and a missing file" begin
        @test_throws "No masure regression model for Re = 3.0e6" load_masure_model(
            3e6, fixture_dir)
        @test_throws "Masure regression model not found" load_masure_model(
            5e6, fixture_dir)
    end

    @testset "resolve_airfoil names the airfoil and the missing parameters" begin
        info = Dict("t" => 0.08, "eta" => 0.2, "kappa" => 0.09, "delta" => -2.0,
                    "lamba" => 0.2, "phi" => 0.6)
        @test_throws "masure_regression airfoil 3 lacks lambda" resolve_airfoil(
            "masure_regression", info, mktempdir(), 3; Re=1e6, alpha_range=[0.0],
            ml_models_dir=fixture_dir)
    end

    @testset "resolve_aero_geometry turns masure_regression into a loadable polar" begin
        dir = mktempdir()
        yaml_in = joinpath(dir, "awesio.yaml")
        params = Dict("t" => 0.08, "eta" => 0.2, "kappa" => 0.09, "delta" => -2.0,
                      "lambda" => 0.2, "phi" => 0.6)
        write_yaml(yaml_in, Dict(
            "wing_sections" => Dict(
                "headers" => ["airfoil_id", "LE_x", "LE_y", "LE_z", "TE_x", "TE_y", "TE_z"],
                "data" => [Any[1, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0],
                           Any[1, 0.0, -1.0, 0.0, 1.0, -1.0, 0.0]]),
            "wing_airfoils" => Dict(
                "alpha_range" => [-4, 4, 2], "reynolds" => 1e6,
                "headers" => ["airfoil_id", "type", "info_dict"],
                "data" => [Any[1, "masure_regression", params]])))
        @test_throws "needs ml_models_dir" resolve_aero_geometry(
            yaml_in, joinpath(dir, "out"); verbose=false)
        yaml_out = resolve_aero_geometry(yaml_in, joinpath(dir, "out");
                                         ml_models_dir=fixture_dir, verbose=false)
        airfoil = YAML.load_file(yaml_out)["wing_airfoils"]["data"][1]
        @test airfoil[2] == "polars"
        section = Wing(yaml_out; n_panels=2).unrefined_sections[1]
        @test section.aero_model == POLAR_VECTORS
        cl, _, _ = masure_aero(load_masure_model(1e6, fixture_dir), params, [2.0])
        @test section.aero_data[1][4] ≈ deg2rad(2.0)
        @test section.aero_data[2][4] ≈ cl[1]
    end
end

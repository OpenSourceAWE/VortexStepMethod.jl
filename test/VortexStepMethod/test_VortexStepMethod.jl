using Test, VortexStepMethod

@testset "loading the package runs no NPZ or SciML code" begin
    script = """
        using VortexStepMethod
        loaded = Set(id.name for id in keys(Base.loaded_modules))
        println(join(sort!(collect(intersect(loaded,
            ["NPZ", "NonlinearSolve", "SciMLBase", "LinearSolve"]))), " "))
        try
            VortexStepMethod.AirfoilAero.load_neuralfoil_model("xxsmall")
        catch err
            print(sprint(showerror, err))
        end
        """
    julia = `$(Base.julia_cmd()) --startup-file=no --project=$(pkgdir(VortexStepMethod))`
    loaded, neuralfoil_error = split(readchomp(`$julia -e $script`), "\n"; limit=2)
    @test loaded == ""
    @test occursin("using NPZ", neuralfoil_error)
end

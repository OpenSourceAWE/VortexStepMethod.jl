# Draws the V3 validation figures of docs/src/validation.md: the model against the
# wind-tunnel loads of Poland et al. (2026), on each stall branch and in sideslip.
using Pkg
if Base.active_project() != joinpath(@__DIR__, "Project.toml")
    Pkg.activate(@__DIR__)
end
using CairoMakie
include("V3_validation_data.jl")

OUTPUT_DIR = joinpath(dirname(@__DIR__), "docs", "src", "assets")

validation = v3_validation()
tunnel = validation.tunnel

alpha_figure = Figure(size=(900, 380))
for (column, key) in enumerate((:CL, :CD))
    axis = Axis(alpha_figure[1, column]; xlabel="angle of attack [°]",
                ylabel=string(key))
    scatter!(axis, tunnel.alpha.alpha, tunnel.alpha[key]; color=:black,
             label="wind tunnel")
    lines!(axis, validation.up.alpha, validation.up[key]; label="seed, sweep up")
    lines!(axis, validation.down.alpha, validation.down[key]; linestyle=:dash,
           label="seed, sweep down")
    lines!(axis, validation.attached.alpha, validation.attached[key]; label="ATTACHED")
    lines!(axis, validation.stalled.alpha, validation.stalled[key]; label="STALLED")
    column == 1 && axislegend(axis; position=:rb)
end
save(joinpath(OUTPUT_DIR, "validation_v3_alpha.png"), alpha_figure)

beta_figure = Figure(size=(900, 380))
for (column, key) in enumerate((:CS, :CL))
    axis = Axis(beta_figure[1, column]; xlabel="sideslip [°]", ylabel=string(key))
    for (color, label, sweep, model) in (
            (Makie.wong_colors()[1], "7.4°", tunnel.beta_7, validation.beta_7),
            (Makie.wong_colors()[2], "12.5°", tunnel.beta_12, validation.beta_12))
        scatter!(axis, sweep.beta, sweep[key]; color, label="wind tunnel, α = $label")
        lines!(axis, model.beta, model[key]; color, label="model, α = $label")
    end
    column == 1 && axislegend(axis; position=:lt)
end
save(joinpath(OUTPUT_DIR, "validation_v3_beta.png"), beta_figure)
nothing

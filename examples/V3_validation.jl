# Draws the V3 figures of the docs: the model against the wind-tunnel loads of Poland et
# al. (2026) in angle of attack and sideslip (validation.md), and the stall branches a
# sweep and a `separation_start` reach (tips_and_tricks.md).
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
    lines!(axis, validation.seed.alpha, validation.seed[key];
           label="from zero circulation")
    lines!(axis, validation.attached.alpha, validation.attached[key]; label="separation_start = 1")
    lines!(axis, validation.stalled.alpha, validation.stalled[key]; label="separation_start = 0")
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

branches = v3_stall_branches()
colors = Makie.wong_colors()
branch_figure = Figure(size=(900, 400))
swept = Axis(branch_figure[1, 1]; xlabel="angle of attack [°]", ylabel="CL",
             title="each solve from the last one's circulation")
settled = Axis(branch_figure[1, 2]; xlabel="angle of attack [°]",
               title="each solve from a separation_start")
lines!(swept, branches.alphas, branches.seed.up; color=colors[1], label="sweep up")
lines!(swept, branches.alphas, branches.seed.down; color=colors[2], label="sweep down")
for (color, start, branch) in ((colors[3], 1, branches.attached),
                               (colors[4], 0, branches.stalled))
    lines!(settled, branches.alphas, branch.up; color,
           label="separation_start = $start, sweep up")
    scatter!(settled, branches.alphas[1:2:end], branch.down[1:2:end]; color, markersize=7,
             label="separation_start = $start, sweep down")
end
linkyaxes!(swept, settled)
axislegend(swept; position=:rb)
axislegend(settled; position=:rb)
save(joinpath(OUTPUT_DIR, "stall_branches_v3.png"), branch_figure)
nothing

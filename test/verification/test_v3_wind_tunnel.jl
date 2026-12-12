using Test
using VortexStepMethod

include(joinpath(pkgdir(VortexStepMethod), "examples", "V3_validation_data.jl"))

"""
    rms_error(model, measured)

Root mean square of `model - measured`.
"""
rms_error(model, measured) = sqrt(sum(abs2, model .- measured) / length(model))

@testset "V3 kite against the wind tunnel" begin
    v = v3_validation()
    tunnel = v.tunnel
    post_stall = tunnel.alpha.alpha .> 14

    @testset "angle of attack sweep" begin
        for sweep in (v.seed, v.attached, v.stalled)
            @test all(sweep.converged)
        end
        @test rms_error(v.seed.CL, tunnel.alpha.CL) ≈ 0.072 atol = 0.005
        @test rms_error(v.seed.CD, tunnel.alpha.CD) ≈ 0.062 atol = 0.005
        @test rms_error(v.seed.CL[post_stall], tunnel.alpha.CL[post_stall]) ≈
              0.047 atol = 0.005
        @test rms_error(v.attached.CL[post_stall], tunnel.alpha.CL[post_stall]) ≈
              0.132 atol = 0.005
        @test rms_error(v.stalled.CL[post_stall], tunnel.alpha.CL[post_stall]) ≈
              0.085 atol = 0.005
        @test all(v.attached.CL .>= v.stalled.CL .- 1e-3)
        @test all(v.attached.separation .>= v.stalled.separation .- 1e-3)
    end

    @testset "a separation start gives one stall branch where a sweep gives two" begin
        branches = v3_stall_branches(; alphas=12:2:30)
        @test maximum(branches.seed.up .- branches.seed.down) > 0.2
        for branch in (branches.attached, branches.stalled)
            @test branch.up ≈ branch.down atol = 2e-3
        end
        @test maximum(branches.attached.up .- branches.stalled.up) > 0.1
    end

    @testset "sideslip sweep at $(sweep.alpha[1])°" for (sweep, model, cl, cd, cs) in (
            (tunnel.beta_7, v.beta_7, 0.048, 0.018, 0.067),
            (tunnel.beta_12, v.beta_12, 0.070, 0.045, 0.074))
        @test all(model.converged)
        @test rms_error(model.CL, sweep.CL) ≈ cl atol = 0.005
        @test rms_error(model.CD, sweep.CD) ≈ cd atol = 0.005
        @test rms_error(model.CS, sweep.CS) ≈ cs atol = 0.005
    end
end

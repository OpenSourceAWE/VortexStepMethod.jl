using Test
using LinearAlgebra
using VortexStepMethod
using VortexStepMethod: Wing, add_section!, refine!

"""
    build_arc_wing(n_panels, dist; billowing_percentage=0.0)

Mirror-symmetric curved wing (LE on a circular arc, chord shrinking towards the
tips) with unevenly spaced sections, ordered from the +y tip to the -y tip.
"""
function build_arc_wing(n_panels, dist; billowing_percentage=0.0)
    wing = Wing(n_panels; spanwise_distribution=dist,
                billowing_percentage=billowing_percentage)
    half = [1.0, 0.93, 0.85, 0.62, 0.45, 0.33, 0.18, 0.08]   # arc angle / max, tip -> centre
    θs = 1.1 .* [half; -reverse(half)]                        # +y tip -> -y tip
    R = 4.0
    for θ in θs
        chord = 1.0 + 1.5 * cos(θ)
        le = [0.0, R * sin(θ), R * cos(θ)]
        te = le .+ [chord, 0.0, 0.0]
        add_section!(wing, le, te, INVISCID)
    end
    refine!(wing)
    return wing
end

qc(s) = s.LE_point .+ 0.25 .* (s.TE_point .- s.LE_point)

"Quarter-chord point of refined section `i` rebuilt from the interpolation weights."
function interpolated_qc(wing, i)
    l = wing.refined_section_left_idx[i]
    w = wing.refined_section_weight[i]
    return w .* qc(wing.unrefined_sections[l]) .+
           (1 - w) .* qc(wing.unrefined_sections[l + 1])
end

@testset "Refined section interpolation" begin
    for (dist, bp) in ((LINEAR, 0.0), (BILLOWING, 5.0))
        @testset "$dist" begin
            wing = build_arc_wing(30, dist; billowing_percentage=bp)
            n = length(wing.refined_sections)
            span = norm(qc(wing.unrefined_sections[1]) .- qc(wing.unrefined_sections[end]))

            # mirror symmetry: the interpolated point of section i mirrors that of n+1-i
            for i in 1:n
                a = interpolated_qc(wing, i)
                b = interpolated_qc(wing, n + 1 - i)
                @test isapprox(a[2], -b[2]; atol=1e-9 * span)
                @test isapprox(a[1], b[1]; atol=1e-9 * span)
                @test isapprox(a[3], b[3]; atol=1e-9 * span)
            end

            # a refined section on an unrefined one is reproduced exactly
            for u in wing.unrefined_sections, i in 1:n
                if norm(qc(wing.refined_sections[i]) .- qc(u)) < 1e-9
                    @test norm(interpolated_qc(wing, i) .- qc(u)) < 1e-9
                end
            end

            # the interpolated point stays close to the refined one (within its bay)
            for i in 1:n
                @test norm(interpolated_qc(wing, i) .- qc(wing.refined_sections[i])) <
                      0.1 * span
            end
        end
    end
end

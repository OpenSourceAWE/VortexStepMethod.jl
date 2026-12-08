# Tips and tricks

## What can this model simulate
The following bodies can be simulated:

- conventional bodies, consisting of one or more wings
- leading edge inflatable (LEI) kites
- RAM-air kites

To build the geometry of a RAM-air kite, a 3D .obj file can be used as input. In addition a `.dat` file is needed.
It should have two columns, one for the `x` and one for the `y` coordinate of the 2D polar that is used.

## Unrefined Section Distribution
When creating a wing, panel forces and moments are automatically computed for each unrefined section. The unrefined sections correspond to the original geometry sections you define, while panels represent the refined mesh used for aerodynamic calculations.

### How It Works
The solver automatically tracks which panels belong to which original unrefined section. After refinement (e.g., splitting each section into multiple panels), the aerodynamic forces and moments are aggregated back to the unrefined section level.

```julia
# Create wing with 4 sections, refined to 40 panels
wing = Wing(40)
add_section!(wing, [0, 5, 0], [1, 5, 0], INVISCID)    # Section 1
add_section!(wing, [0, 2.5, 0], [1, 2.5, 0], INVISCID) # Section 2
add_section!(wing, [0, 0, 0], [1, 0, 0], INVISCID)     # Section 3
add_section!(wing, [0, -5, 0], [1, -5, 0], INVISCID)   # Section 4
```

The 40 panels are distributed across the 3 unrefined panels (sections 1-2, 2-3, 3-4). Forces and moments are computed per panel during the solve, then automatically aggregated to the 3 unrefined panels for output.

This approach is useful for:
- LEI kites where you want loads per rib
- Wings with discrete control surfaces
- Cases where physical structure doesn't align with uniform panel distribution
- Dynamic simulations where you have fewer structural segments than panels needed for accurate VSM aerodynamics. For example, a 6-segment structural model can be combined with 40-panel aerodynamics, with loads automatically mapped back to the 6 structural segments.

## Stall branch
Past stall the circulation can have more than one solution at one inflow: an attached branch, and a stalled one in which some panels are held past their stall angle by the downwash they change on their neighbours. Which one `solve!` returns then depends on the circulation it starts from.

Every polar is split, when its panel is built and whenever its table is rewritten, into attached lift, fully separated lift and the separation `f` at which their blend `f·cl_att + (1 - f)·cl_sep` gives the polar back: [`attached_cl`](@ref), [`separated_cl`](@ref), [`static_separation`](@ref), [`separation_lift`](@ref). This is the split of Hansen, Gaunaa & Madsen (2004), Eqs. 14–19: attached lift is linear through the zero-lift angle at the steepest slope `max cl/(α - α0)` (their Eq. 16), separated lift follows from Kirchhoff's flat-plate relation `cl = cl_att·((1 + √f)/2)²` (their Eq. 14, citing Thwaites 1960) as `cl_att·(1 + 3√f)/(4(1 + √f))`, and `f = (cl - cl_sep)/(cl_att - cl_sep)` (their Eq. 17). Two steps are this package's own: the steepest slope is taken over every angle the polar is sampled at, where they take it over the attached-flow range, and the separated lift is lowered where needed so it never falls as the angle moves away from zero lift. A solve handed a `separation` per panel holds each panel's lift at that blend, which never falls with angle, so it gives one answer from any starting circulation. Nothing is kept between solves: a solve handed none reads the polars again.

The solver's `stall_branch` ([`StallBranch`](@ref), also a key of `solver_settings`) picks the branch a solve handed no separation returns. `SEED`, the default, reads the static polars from the starting circulation as before. `ATTACHED` and `STALLED` settle every panel's separation ([`settle_separation!`](@ref)) from attached or fully separated flow, so the answer no longer depends on the starting circulation, and `sol.separation_dist` says which panels are stalled.

```julia
solver = Solver(settings; stall_branch=ATTACHED)
sol = solve!(solver, body_aero)
stalled_panels = findall(<(0.5), sol.separation_dist)
sol = solve!(solver, body_aero; separation=fill(0.4, length(body_aero.panels)))
```

A time simulation gets the choice from physics instead, by integrating Øye's separation lag `df/dt = (f_st(α) - f)/τ` (Øye 1991, as in OpenFAST's and QBlade's Øye models) for each panel and handing `separation` to each solve.

References:
- Hansen, M. H., Gaunaa, M. & Madsen, H. Aa. (2004). *A Beddoes-Leishman type dynamic stall model in state-space and indicial formulations*. Risø-R-1354(EN). <https://backend.orbit.dtu.dk/ws/portalfiles/portal/7711084/ris_r_1354.pdf>
- Øye, S. (1991). Dynamic stall simulated as time lag of separation. *Proc. 4th IEA Symposium on the Aerodynamics of Wind Turbines*, ETSU-N-118 (not available online).
- OpenFAST, *AeroDyn unsteady aerodynamics theory*. <https://openfast.readthedocs.io/en/main/source/user/aerodyn/theory_ua.html>
- QBlade, *Øye dynamic stall model*. <https://docs.qblade.org/src/theory/aerodynamics/dynamic_stall/OYE_stall.html>
- Thwaites, B. (ed.) (1960). *Incompressible Aerodynamics*. Clarendon Press (cited through Hansen, Gaunaa & Madsen).

## RAM-air kite model
If running the example `ram_air_kite.jl` fails, try to run the `cleanup.jl` script and then try again. Background: this example caches the calculated polars. Reading cached polars can fail after an update.

## Output formats
Currently, the `solve!()` function returns the results as [`VSMSolution`](@ref) struct. The function solve() returns a dictionary with the results. The `solve!()` function is faster, and the `solve()` contains many more entries, therefore the first function is good for integration in dynamic models and the second one better suited for aerodynamic analysis.

## Performance
Calling `reinit!(body_aero; init_aero=false)` is very fast. After calling `unrefined_deform!(wing, theta_angles, delta_angles)`, you have to run `reinit!(body_aero; init_aero=false)` to apply the deformed wing to the body aerodynamics. This is in turn necessary for the linearization from deformation to aerodynamic coefficients for RAM-air kites.

## Contributing
Please, read [CONTRIBUTING.md](https://github.com/OpenSourceAWE/VortexStepMethod.jl/blob/main/CONTRIBUTING.md)

## Building the documentation locally
You can build and serve the documentation locally after checking out the
source code with git:
```bash
julia --project=docs scripts/build_docu.jl
```
A browser window should pop up automatically with live-reloading enabled.
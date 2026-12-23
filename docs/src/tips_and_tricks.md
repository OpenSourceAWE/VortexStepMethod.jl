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
Past stall the circulation can have more than one solution at one inflow: an attached branch, and a stalled one in which some panels are held past their stall angle by the downwash they change on their neighbours. Which one `solve!` returns then depends on the circulation it starts from, so a sweep up in angle of attack and a sweep back down give two curves. `separation_start` starts a solve on a branch directly, with no sweep to get there:

```julia
sol = solve!(solver, body_aero; separation_start=1)     # from attached flow
sol = solve!(solver, body_aero; separation_start=0)     # from stalled flow
tip = [zeros(25); ones(25)]                             # one value per panel: one half stalled
sol = solve!(solver, body_aero; separation_start=tip)
stalled_panels = findall(<(0.5), sol.separation_dist)
```

![The V3 kite swept up and down, and settled from attached and stalled flow](assets/stall_branches_v3.png)

The V3 kite, 50 panels, in steps of 0.5°. Left, each solve starts from the last one's circulation: between 12.5° and 32.5° the two directions differ, by up to 0.30 in `CL`. Right, each solve settles from its `separation_start`: both directions give the same curve. There are more than two solutions in the band, so a settled solve need not be one a sweep passes through. Settled from stalled flow, the kite is back on the attached curve below 15.5°, where the downward sweep still holds some panels stalled down to 12°.

The choice is an argument of one solve and leaves nothing behind. A solve without it starts from `gamma_distribution`, the previous circulation (`use_gamma_prev`) or the initial distribution, and takes the branch that reaches. `sol.separation_dist` reports each panel's separation either way, from 1 for attached to 0 for stalled.

A settled solve works as follows. Every polar is split, when its panel is built and whenever its table is rewritten, into attached lift, fully separated lift and the separation `f` at which their blend `f·cl_att + (1 - f)·cl_sep` gives the polar back. This is the split of Hansen, Gaunaa & Madsen (2004), Eqs. 14–19: attached lift is linear through the zero-lift angle at the steepest slope `max cl/(α - α0)` (their Eq. 16), separated lift follows from Kirchhoff's flat-plate relation `cl = cl_att·((1 + √f)/2)²` (their Eq. 14, citing Thwaites 1960) as `cl_att·(1 + 3√f)/(4(1 + √f))`, and `f = (cl - cl_sep)/(cl_att - cl_sep)` (their Eq. 17). Two steps are this package's own: the steepest slope is taken over every angle the polar is sampled at, where they take it over the attached-flow range, and the separated lift is lowered where needed so it never falls as the angle moves away from zero lift. The lift of a panel held at one `f` then never falls with angle, so the circulation has one solution whatever it starts from. [`VortexStepMethod.settle_separation!`](@ref) solves at the starting `f`, moves each panel's `f` toward the value its polar gives at the angle found, and repeats until they agree. Each pass is a solve, so a settled solve costs several.

`solve!(solver, body_aero; separation=f)` holds each panel at its `f` instead of settling it.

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
The `solve!()` function returns the results as a [`VSMSolution`](@ref) struct, which it overwrites on every call. Keep a result from one solve past the next by solving it with a separate `Solver`.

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
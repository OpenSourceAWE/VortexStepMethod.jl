# Validation

The TU Delft V3 kite of `data/TUDELFT_V3_KITE/vsm_settings.yaml`, solved at the angles of the wind-tunnel sweeps of Poland et al. (2026): a 1:6.5 rigid-scale model in an open jet, at a Reynolds number of 5·10⁵. The model is compared on the lift, drag and side force coefficients in the axes of the inflow, as the tunnel reports them. `examples/V3_validation.jl` draws the figures; `test/verification/test_v3_wind_tunnel.jl` checks every error quoted here to ±0.005, so a change that moves them fails until this page is updated.

## Angle of attack

![CL and CD of the V3 kite against angle of attack](assets/validation_v3_alpha.png)

Up to 10° the lift follows the tunnel within 0.05 except at −11.6°, where the model gives −0.48 against −0.28. From 11° to 16° the model keeps rising to 1.23 while the tunnel flattens at 0.93–1.01; this is where the error sits. The drag is too low from 10° up, by up to 0.10 at 24.5°. Root mean square errors over the 17 angles: 0.10 in `CL`, 0.07 in `CD`.

The sweep from the circulation seed gives the same lift going up and coming back down: on this kite the seed finds no hysteresis. The two stall branches ([`StallBranch`](@ref)) split from 16° on. The attached branch holds the lift high (root mean square error 0.13 against the tunnel above 14°), the stalled branch drops it earlier and lies closer (0.085). Neither reproduces the tunnel's flat plateau from 11° to 16°, which starts before any panel's polar stalls.

## Sideslip

![CS and CL of the V3 kite against sideslip](assets/validation_v3_beta.png)

The side force follows the tunnel up to about 8° of sideslip. Beyond it the model keeps growing linearly while the tunnel's side force levels off, at 7.4° angle of attack, or falls back toward zero, at 12.5°: at 20° the model gives 0.31 against 0.15. The lift falls with sideslip as in the tunnel, about 0.03 low at 7.4° and up to 0.11 high at 12.5°, the offset the angle-of-attack sweep already shows there. Root mean square errors over the 17 angles: 0.075 and 0.096 in `CS`, 0.038 and 0.104 in `CL`, 0.019 and 0.051 in `CD`, at 7.4° and 12.5°. Two solves per sweep stop at the iteration limit without meeting the tolerance, at ±9.9° sideslip at 7.4° and ±8.0° at 12.5°; the figure shows their last iterate, which lies on the trend of its neighbours.

## Reference

- Poland, J. A. W., van Spronsen, J. M., Gaunaa, M. & Schmehl, R. (2026). Wind tunnel load measurements of a leading-edge inflatable kite rigid-scale model. *Wind Energy Science* 11, 911–936. <https://doi.org/10.5194/wes-11-911-2026>

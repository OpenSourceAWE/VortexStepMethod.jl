# Validation

The TU Delft V3 kite of `data/TUDELFT_V3_KITE/vsm_settings.yaml`, solved at the angles of the wind-tunnel sweeps of Poland et al. (2026): a 1:6.5 rigid-scale model in an open jet, at a Reynolds number of 5·10⁵. The model is compared on the lift, drag and side force coefficients in the axes of the inflow, as the tunnel reports them. `examples/V3_validation.jl` draws the figures; `test/verification/test_v3_wind_tunnel.jl` checks every error quoted here to ±0.005, so a change that moves them fails until this page is updated.

## Angle of attack

![CL and CD of the V3 kite against angle of attack](assets/validation_v3_alpha.png)

From −6° to 10° the model's lift lies 0.02–0.09 below the tunnel's; at −11.6° it gives −0.48 against −0.28. From 11° to 13° the model rises to 1.04 while the tunnel lies at 0.93–0.95; above 14° the model's lift falls slowly to 0.95 at 24.5°, while the tunnel's peaks at 1.07 at 18.3°. The drag is too low from 11° up, by up to 0.11 at 23°. Root mean square errors over the 17 angles: 0.072 in `CL`, 0.062 in `CD`.

Past stall the answer depends on where a solve starts. This kite's settings start every solve from zero circulation, which above 12° lands on a spanwise sawtooth: every other panel near the centre is fully separated and its neighbours are nearly attached, and the lift lies below both settled branches (`separation_start` 1 and 0, see [Stall branch](@ref)). Those two split from 16° on. Settled from attached flow the lift stays high (root mean square error 0.13 against the tunnel above 14°), settled from stalled flow it drops (0.085), and the sawtooth lies closest (0.047). None of them reproduces the tunnel's flat plateau from 11° to 16°, which starts before any panel's polar stalls.

## Sideslip

![CS and CL of the V3 kite against sideslip](assets/validation_v3_beta.png)

The side force follows the tunnel up to about 8° of sideslip. Beyond it the model keeps growing linearly while the tunnel's side force levels off, at 7.4° angle of attack, or falls back toward zero, at 12.5°: at 20° the model gives 0.28 against 0.15 at 7.4°, and 0.21 against 0.07 at 12.5°. The lift falls with sideslip as in the tunnel, about 0.03 low at 7.4° and up to 0.08 high at 12.5°, the offset the angle-of-attack sweep already shows there; at ±20° the model's lift has dropped further than the tunnel's, by 0.09–0.17. Root mean square errors over the 17 angles: 0.067 and 0.074 in `CS`, 0.048 and 0.070 in `CL`, 0.018 and 0.045 in `CD`, at 7.4° and 12.5°. Every solve of both sweeps converges.

## Reference

- Poland, J. A. W., van Spronsen, J. M., Gaunaa, M. & Schmehl, R. (2026). Wind tunnel load measurements of a leading-edge inflatable kite rigid-scale model. *Wind Energy Science* 11, 911–936. <https://doi.org/10.5194/wes-11-911-2026>

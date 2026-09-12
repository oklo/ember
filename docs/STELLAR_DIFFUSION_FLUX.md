# Microscopic transport on the saved stellar structure

The [conditional calculation](results/stellar_diffusion_flux_comparison_3890gyr_v1.json)
applies the coupled ion/electron comparison to the actual density, temperature
and composition gradients of the 3.890-trillion-year model. It uses all 512
cached stellar chemical EOS replies and the 844 saved electron layer/screening
calculations. No EOS, scattering source or atmosphere was recalculated.
The selected stellar history and conductivity remain unchanged.

The comparison covers 422 hot layers; the 397 nonconvective layers contain
97.43% of the stellar mass. Hydrogen generally moves outward and helium-4
inward under the stated collision model. The thermal contribution is
substantial where composition, pressure and temperature forces compete.

| Quantity in the hot nonconvective region | Screening by ions and electrons | Screening by electrons |
| --- | ---: | ---: |
| Mean absolute hydrogen velocity, cm/s | 1.000e-9 | 8.535e-10 |
| Mean absolute thermal contribution / mean absolute nonthermal hydrogen velocity | 26.32% | 27.61% |
| Region's mass with thermal contribution above 10% of nonthermal hydrogen velocity | 75.91% | 76.81% |
| Region's mass where thermal force reverses hydrogen drift | 5.530% | 5.530% |
| Mean absolute difference from doubled radial spacing / mean absolute hydrogen velocity | 0.08951% | 0.08585% |
| Mean absolute difference from hydrostatic reconstruction / mean absolute hydrogen velocity | 0.01318% | 0.01292% |

All means in this table are weighted by the mass of the saved layer. Fractions
of the region refer to the 97.43% mass subset, not the entire star. The
screening alternatives do not bracket all physical uncertainty.

At enclosed mass fraction 0.6972, the conditional outward hydrogen velocity
is 1.133e-9–1.335e-9 cm/s. Dividing the local pressure scale height by this
speed gives 12.48–14.70 billion years. Near enclosed mass fraction 0.9738,
this local drift time is 3.562–4.081 billion years. These estimates motivate
an evolution calculation including diffusion. They are neither a remaining
stellar lifetime nor an independently evolved diffusion timescale.

The [implementation](../scripts/stellar_diffusion_flux_comparison.py) uses
local quadratic radial derivatives, with even central reflection. Both
neighboring-point and doubled-spacing derivatives are retained. An alternative
density gradient imposes hydrostatic balance using actual gravity Gm/r²,
total EOS pressure and its composition and temperature responses. The saved
density gradient is retained as the primary comparison; it is not silently
replaced to force equilibrium.

With Phi equal to material free energy divided by temperature, the matched
reduced chemical force is

```text
F' = -[Phi_cc dc/dr + Phi_c,lnrho (dlnrho/dr + delta_material dlnT/dr)].
```

The final force coordinate is e0 d(1/T)/dr, and the corresponding heat flux
coordinate is Q'/e0. The calculation retains the EOS exchange enthalpies and
the identity Q = Q' + h_EOS dot j. The force transformation agrees with the
direct EOS chain rule. The comparison without thermal driving zeros only the
last force coordinate, retaining the same coupled collision operator.

About 19 thousand numerical checks pass, including mass and electric-current
conservation, positive entropy production, force/heat consistency, an
independent quadratic-gradient control and retention of the twelve previously
computed conductivities. The report retains every check and every evaluated
case. The calculation used 1.839 CPU seconds, 1.994 elapsed seconds and
134.3 MB peak memory; the report occupies 10.12 MB. Receipt:
`/tmp/ember-stellar-diffusion-flux-run-v1/receipt.json`.

These are **conditional transport estimates**. The kinetic model has no
electron–electron collisions, uses prescribed common Born screening and
fully stripped stationary metals, and omits additional mixture correlations.
Its ion heat term uses the leading heavy-ion approximation. Matching a kinetic
heat variable to the nonideal EOS partial-enthalpy convention also needs a
physical assessment beyond the verified algebraic transformation. Convection,
moving composition boundaries and conservative time evolution are not solved
here. None of these small numerical errors bounds those missing effects.

The next calculation should add electron–electron scattering to the same
collision problem, retaining reciprocal cross responses and conserved
momentum. A scalar conductivity substituted after the solve would not supply
that coupling. See the [electron collision research note](ELECTRON_COLLISION_RESEARCH.md).

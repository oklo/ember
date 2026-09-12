# Composition forces from the stellar equation of state

The new force calculation uses derivatives of the same material free energy
as the stellar EOS. This includes electron degeneracy and ion interactions
without adding a second electron chemical force. It is an offline prototype;
thermal diffusion and stellar abundance evolution are not yet coupled to it.

The starting thermodynamic force subtracts the temperature derivative of
chemical potential at fixed pressure and composition. Thermal diffusion then
has its own coefficient. This convention is described in equations 2 and 10
of [Beznogov, Potekhin & Yakovlev (2016)](https://doi.org/10.1093/mnras/stw751).
It must be kept consistent with the convention used for the transport
coefficients. [Paxton et al. (2018)](https://arxiv.org/html/1710.08424v2#S3.SS2.SSS2)
discuss the separate limitations of classical Burgers heat equations for
degenerate electrons.

## Independent composition directions

Let c contain independent baryonic mass fractions, each replacing an equal
mass of a reference ion. For Ember's current EOS these directions are H1 and
He3 replacing He4 at fixed metal inventory. With integer baryonic mass number
A and fixed ionic charge Z, define

```text
mu_bar_i = (mu_i + Z_i mu_e) / (A_i m_u)
q_i = mu_bar_i - mu_bar_reference = T Phi_c_i,
Phi = F_material / T.
```

The neutral-matter EOS already includes the electron contribution in q.
Chemical derivatives in unrepresented metal directions cannot be inferred
from the two available directions. Charges are held fixed in this prototype;
changing ionization states require a further treatment.

Writing all spatial derivatives along outward radius, the gradient opposing
diffusion, per unit exchanged mass, is

```text
a_c = dq/dr - (dq/dT)_(P_material,c) dT/dr
    = T [H_Phi dc/dr + Phi_c,lnrho (dlnrho/dr + delta_material dlnT/dr)]

delta_material = P_material,lnT / P_material,lnrho
Phi_c,lnrho = P_material,c / (rho T).
```

The explicit temperature derivative of Phi_c cancels in this expression.
Adding fixed species reference energies or entropies, linear in their mass
fractions, does not change the resulting force. Radiation is excluded from the material
free energy and pressure derivatives here.

The equivalent pressure-coordinate expression is

```text
a_c = T [H_Phi_at_P dc/dr + Phi_c,lnrho (dP_material/dr) / P_material,lnrho]

H_Phi_at_P = H_Phi - (rho T / P_material,lnrho)
                       Phi_c,lnrho outer Phi_c,lnrho.
```

In a stellar application the pressure gradient must be consistent with the
actual gravity and radiative support. This expression does not license
inferring gravity from an ideal-gas pressure.

## Conservation within the momentum solve

The independent unknowns u are velocities of the independently transported
ions. Other ion velocities follow from the imposed constraints:

```text
w_i = u_i
w_reference = -sum_i X_i u_i / X_reference
w_e = sum_i X_i (Z_i/A_i - Z_reference/A_reference) u_i / Y_e
Y_e = sum_all_ions X_i Z_i/A_i.
```

Any fixed metal species has zero velocity. These equations define a matrix
B with w = B u. They impose zero baryonic mass flux and zero electric current
before the solve. They do not correct velocities afterward or introduce an
abundance floor. Absent species must be removed explicitly.

For supplied pair resistances K, the quadratic friction is
sum over i < j of K_ij (w_i - w_j)^2. Calling its matrix L, the reduced
momentum equation is

```text
(B^T L B) u = -rho diag(X_independent) a_c.
```

The code sums pair differences directly and scales the reduced matrix by its
diagonal. It requires positive, determined resistance in the allowed velocity
space. Zero electron resistance is permitted when the ion motions still
determine the constrained solution. The work done by the chemical driving
force equals the nonnegative frictional heating. Heat-flow equations are not
included in this momentum-only prototype.

## Checks and the thermal-convention issue

[The implementation](../scripts/diffusion_composition_forces.py) passes 510
checks in 72 analytic-mixture cases, with eight invalid-input guards. The
tests use ideal ions and a classical-plus-polytropic electron free energy,
with synthetic collision coefficients. Trace mass fractions extend to 1e-16.

Independent finite differences of full chemical potentials, including a
separate constant-pressure temperature path, agree with the force within
2.304e-9 relative error. Changing the finite-difference spacing gives a
maximum difference of 8.085e-9. The projected momentum solve matches the
existing Burgers pressure-force solve within 2.632e-15. Changing the reference
ion gives the same velocities within 9.281e-16. Maximum normalized mass-flux
and current residuals are 7.337e-17 and 3.873e-17. Frictional heating and
driving work agree within 7.502e-16.
[Complete checks](results/diffusion_composition_forces_v1.json).

The two force conventions agree for isothermal material and for the fully
classical ideal mixture. With electron degeneracy and a temperature gradient,
their difference is a thermal term. In the analytic test EOS, with
C = (dP_e/dln n_e)/(n_e kT) and alpha_i = Z_i/A_i - Z_reference/A_reference,
the independently verified difference is

```text
a_chemical - a_Burgers = Rgas T dlnT/dr
    [(delta_material - 1) (1/A_i - 1/A_reference)
     + (delta_material C - 1) alpha_i].
```

This does not show an error in either force convention. It shows why changing
the force while retaining unmatched thermal coefficients changes the physical
model. The transformation passes all 27 degenerate, nonisothermal controls.
The resulting velocity difference can be substantial in these synthetic
cases; it is not an estimate of the effect in Ember's star.

Selected EOS exchange derivatives now pass independent analytic and sampled
physical checks when another species is exactly absent; no abundance floor
is introduced. See [the active-species checks](EOS_COMPOSITION_FORCES.md).
The [thermal-transport notes](DIFFUSION_THERMAL.md) give the measured stellar
temperature gradients and the checked partial-enthalpy and heat-flux
transformation. The latter passes 90 analytic mixture/reference combinations
and six independent physical EOS controls. A reciprocal classical collision
operator also matches the Burgers equations, including full material energy
flux. It does not yet supply degenerate-electron thermal coefficients.

Next work is to match the thermal coefficients and their reciprocal heat
transport to this force definition, evaluate accepted physical EOS and
collision data, and solve conservative abundance and energy fluxes. No stellar
settling velocity or diffusion timescale follows from these checks alone.

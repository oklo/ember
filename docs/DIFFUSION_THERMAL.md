# Thermal diffusion and its associated energy flux

Thermal diffusion cannot be selected from electron degeneracy alone. Its
importance also depends on the actual temperature gradient, the collision
coefficients and possible cancellation among the other diffusion forces.
The present stellar track does not include microscopic diffusion.

## Temperature gradients in the saved star

The [saved-structure calculation](results/diffusion_thermal_gradient_regime_3890gyr_v1.json)
measures

```text
epsilon_T = |H_P dlnT/dr|,
H_P = P/(rho g),  g = Gm/r^2.
```

Here P is the checked EOS total pressure, including radiation, and m and r
come from the saved stellar structure. Gravity is not inferred from an
ideal-gas pressure. Neighboring saved coordinates define each radial interval;
intervals crossing a classification boundary are excluded from that subgroup.
No EOS or external source was recalculated.

Across the hot nonconvective region, the mass-weighted mean epsilon_T is
0.1028, with sampled values from 0.01174 to 0.3394. These intervals cover
97.38% of the stellar mass. Restricting both endpoints to T/T_F below 0.3
gives a mean of 0.02633 and range 0.01174–0.04446, covering 34.34% of the
mass. Thus the more degenerate region changes temperature by about 2.6% per
pressure scale height on average. The full nonconvective region is less nearly
isothermal. This is a scale-height measurement, not a fractional error bound
on omitting thermal diffusion.

Using every second saved coordinate changes the two means by 0.005252% and
0.008958%, respectively. This checks radial sampling of this one structure;
it is not an independently evolved mesh comparison. Six analytic hydrostatic
power-law controls verify the definition and the expected reduction of error
with finer radial sampling. The diagnostic is implemented in
[audit_diffusion_temperature_gradient.py](../scripts/audit_diffusion_temperature_gradient.py).

## Physical transport choices

[Paxton et al. (2018), section 3.2.2](https://arxiv.org/html/1710.08424v2#S3.SS2.SSS2)
separate the electron pressure problem from the classical heat-flow equations.
They motivate an option that omits residual heat flows in nearly isothermal
degenerate interiors and also describe interpolation between treatments with
and without them. The measured gradients above do not justify applying that
omission throughout Ember's nonconvective star. A comparison must retain the
actual gravity and EOS, and test thermal effects on the resulting fluxes and
evolution rather than using degeneracy as the sole switch.

Ion correlations also affect the kinetic thermal force.
[Kagan, Baalrud & Daligault (2017)](https://arxiv.org/abs/1609.00742)
calculate these effects with interactions obtained from the potential of mean
force. Their binary-ion examples show declining thermal diffusion as coupling
becomes strong; their analysis does not supply a universal suppression
threshold for Ember's H/He/metal mixture. Their kinetic calculation also leaves
the nonideal thermodynamic driving terms to a separate calculation. Ember's
current screened-Coulomb collision integrals are a useful comparison model,
but do not establish a complete treatment of correlated mixture transport.

[Shaffer, Baalrud & Daligault (2017)](https://arxiv.org/abs/1610.07970)
compare effective-potential diffusion coefficients with molecular dynamics
and find typical differences around 20%, reaching roughly 40% in their
tested range. Those physical-model differences are distinct from the much
smaller numerical integration errors of a chosen collision model. A bounded
comparison of the relevant H/He mixtures is warranted; neither their quoted
range nor a numerical quadrature tolerance is a stellar lifetime error bar.

## Matching the force definition to heat transport

The [force implementation](DIFFUSION_FORCES.md) uses the convention in
[Beznogov, Potekhin & Yakovlev (2016)](https://doi.org/10.1093/mnras/stw751).
The following thermodynamic derivation relates it to a formulation using the
full diffusive energy flux. Its implementation and independent checks are
described below. It does not determine physical kinetic coefficients.

Let q_i be the chemical-potential difference per exchanged baryonic mass for
independent species i replacing the reference species. Let j_i be its mass
flux and Q the material energy flux relative to the barycentric motion.
Mass and charge constraints have already removed their common gravitational
and electric work. Define theta = grad(1/T). The corresponding contribution
to entropy production is

```text
sigma = sum_i j_i F_i + Q theta,
F_i = -grad(q_i/T).
```

The force convention used in the prototype is

```text
F'_i = -[grad q_i - (dq_i/dT)_(P_material,c) grad T]/T
     = F_i + h_i theta,
h_i = q_i - T (dq_i/dT)_(P_material,c).
```

Thus the conjugate heat flux is Q' = Q - sum_i h_i j_i. The h_i are
partial-enthalpy differences for the represented mass exchanges. With
Phi = F_material/T and delta_material = P_material,lnT/P_material,lnrho,

```text
h_i = T [delta_material Phi_c_i,lnrho - Phi_c_i,lnT]
    = E_c_i + delta_material P_c_i/rho.
```

The second equality follows from the EOS free-energy identities. It can be
tested independently by differentiating the bulk material enthalpy at fixed
T and material pressure, solving for the density as composition changes.
Radiation remains a separate energy-transport channel; it is excluded from
these material derivatives. The nuclear energy convention must also remain
consistent when species reference energies change.

Changing the force definition requires changing the heat flux and transport
coefficients together. For a linear transport matrix L, collect mass and
energy fluxes into J. With

```text
A = [[I, 0], [-h^T, 1]],
J' = A J,  F' = A^(-T) F,  L' = A L A^T.
```

This preserves entropy production and, for a reciprocal nonnegative L,
preserves those properties. It does not determine L: the ion collision
model, degenerate electron heat transport and their couplings still require
physical calculation. Simply changing the momentum force while retaining
unmatched classical heat-flow coefficients is not this transformation.

## Implemented identities and independent comparisons

[diffusion_thermal_transport.py](../scripts/diffusion_thermal_transport.py)
evaluates the material exchange enthalpy and transforms the forces, fluxes
and transport matrix together. A positive specific-energy scale e0 puts
the final flux coordinate at Q/e0 and its force at e0 grad(1/T), so every
matrix coordinate has consistent units. The scale is purely numerical.

The analytic audit passes 1711 checks in 90 mixture/reference combinations,
including ten invalid-input checks. It uses classical ideal ions and a
classical-plus-polytropic electron EOS. Independent differences of bulk
enthalpy at fixed material pressure agree within 1.446e-11 when normalized
by Rgas T plus the largest exchange enthalpy. Differences of chemical
potentials along separate spatial and temperature paths test the force sign
and temperature factors. Their largest normalized discrepancy is 4.063e-8.
Changing species energy and entropy references preserves the reduced forces,
heat flux and kinetic matrix. Reciprocal matrices retain nonnegative entropy
production. The matrices in these tests are synthetic.
[Analytic checks](results/diffusion_thermal_transport_analytic_v1.json).

The native 152-table EOS passes 36 checks at six retained physical controls.
Its exchange enthalpies agree with independent FreeEOS pressure/energy
composition derivatives within 0.0007647%. Independent fixed-material-pressure
differences of bulk enthalpy agree within 4.356e-11, normalized separately in
each direction by Rgas T plus the exchange-enthalpy magnitude. Temperature
differences of chemical potential agree within 2.016e-9. All 120 pressure
solutions have relative residual below 1.777e-15. Radiation is removed from
the material pressure, energy and their derivatives for these comparisons.
The audit reuses 78 native replies and all physical references; it requests
only 312 new nearby native states and no new FreeEOS source calculation.
One family load dominates its 41.40 CPU seconds and 4.149 GB peak memory.
[Physical checks](results/diffusion_thermal_transport_physical_v1.json).

## Coupled classical collision equations

[diffusion_reciprocal_transport.py](../scripts/diffusion_reciprocal_transport.py)
constructs a reciprocal species/heat response from the classical Burgers
collision equations. It is explicitly a Maxwellian model, including its
electron heat variables; it is not selected for degenerate matter. Pair
resistances and the three heat-collision coefficients are supplied by the
caller. The constrained velocity basis fixes zero baryonic flux and current
before solving. Unselected ions remain stationary but can exchange heat.

Let L be the pair-drag matrix, C the coupling of momentum to residual heat
velocities r, and H the heat-relaxation matrix. Dividing each Burgers heat
equation by 5/2 makes the projected collision matrix symmetric:

```text
M = [[B^T L B, -B^T C], [-C^T B, (2/5) H]].
```

Here the unknowns are independent ion velocities u and all heat velocities r;
w = B u. In this convention the residual heat flux is sum_s n_s kT r_s.
If G maps (u,r) to (j,Q'/e0), the reduced transport matrix is
T G M^(-1) G^T. The implementation solves a diagonally scaled positive system
once to obtain its response, then reuses that response for changed forces.
It rejects coefficients that do not produce a determined positive system.

All 237 checks in 18 classical cases pass, including six invalid-input checks.
Independent assembly of the original Burgers equations gives velocities
within 1.997e-15 and residual heat flux within 2.828e-15 relative difference.
Independent full energy flux includes both residual heat and advected ideal
enthalpy; it agrees within 1.783e-15. Maximum normalized mass/current
residuals are 3.348e-17 and 3.657e-17. Entropy production from driving forces
and collisions agrees within 3.915e-16; reciprocity and zero-force equilibrium
also pass. Trace hydrogen extends to 1e-16. Collision coefficients are
synthetic here; no stellar flux or settling velocity is claimed.
[Classical collision checks](results/diffusion_reciprocal_classical_v1.json).

## Remaining physical coupling

The [finite-degeneracy electron calculation](DIFFUSION_ELECTRON_HEAT.md)
now passes independent integration and limiting checks and has been applied
to the saved hot structure. A single heat variable gives only 27.82–81.43%
of the full-energy conductivity for the tested fixed-ion elastic model.
Analytic elimination of the electron energy dependence in a mixture also
passes independent collision-integral and current checks. Electron–electron
collisions, ion heat coupling and interacting-mixture forces still need
assessment before this electron contribution enters stellar transport.
The displaced-Fermi drag alone cannot be relabeled as conductivity.
Retain the classical operator
as a comparison and reuse the checked screened-ion and quantum-scattering
data. The stellar implementation must evolve conservative species and energy
fluxes and allow transport into a cell where a species is initially absent.

The current star already includes conductive heat transport. Adding the
complete heat flux from a new collision calculation on top of that term
would count some heat twice. A useful decomposition of the reduced transport
matrix, with c denoting its composition coordinates and t its scaled thermal
coordinate, is

```text
Q' = e0 L_tc L_cc^(-1) j - kappa_at_j_zero grad T,
kappa_at_j_zero = (e0^2/T^2) [L_tt - L_tc L_cc^(-1) L_ct].
```

This separates heat associated with the represented element fluxes from
conductivity at zero element flux. It follows by eliminating the composition
forces; it is not yet a checked stellar prescription. The full material
energy flux also includes sum_i h_i j_i. When combining with the selected
conductivity, match these definitions and compare the overlapping terms
explicitly instead of adding two independent electron heat fluxes.

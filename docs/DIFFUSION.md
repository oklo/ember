# Element separation during hydrogen exhaustion and cooling

Ember currently transports composition by convection and slow mixing, with
burning solved on the same mass grid. Microscopic element separation is not
implemented. Its importance must be measured as the interior loses convection;
there is no basis yet for assigning its onset to a particular age or surface
temperature.

## Conditions in the calculated star

The saved 3.890-trillion-year structure already requires a diffusion treatment
that includes electron degeneracy. A fully ionized diagnostic of its hot
interior gives a central Fermi temperature of 87.59 MK and a material
temperature of 13.19 MK, so their ratio is 0.1506. The helium Coulomb coupling
parameter is 0.9365. The helium-4 plasma temperature is 0.3874 MK; the material
temperature is 34.04 times larger. Electron degeneracy is therefore relevant
while this ion-frequency diagnostic remains in the classical thermal regime.
[Computed material regimes](results/diffusion_material_regime_3890gyr_v1.json).

The diagnostic includes zones above 2 MK, covering 99.18% of the stellar mass.
It includes all of the 97.43% of the star without convection. Within 34.60%
of the total mass, convection is absent and T/TF is below 0.3. Independent
SI and cgs calculations agree within 6.661e-16, and the pure-helium coupling
definition agrees with the direct ion-sphere expression. These checks concern
particle counts and dimensionless plasma regimes. They provide no diffusion
velocity, settling time, abundance change or justification for omitting
diffusion from an evolutionary calculation.

## Transport calculation

Diffusion requires derivatives of material free energy with respect to
composition, including curvature missing from the selected linear mixture
interpolation. A separate smooth C++ representation uses 152 tables at 38
hydrogen fractions and four helium-3 fractions. It restores ideal mixing
analytically and keeps the metal inventory fixed. All 102 independent chemical
comparisons pass, with maximum curvature-matrix difference 0.1499%; all 7936
retained pressure, energy and thermal comparisons, 348 atmosphere queries and
thermodynamic checks on the 512-zone saved structure pass. The source family
is complete and remains separate from the evolving EOS.
[Free energy and composition forces](EOS_COMPOSITION_FORCES.md).

Selected exchange derivatives also work when an unselected species is exactly
absent, without an abundance floor. All 128 analytic comparisons and five
retained independent FreeEOS hydrogen-curvature comparisons at zero He3 pass;
the maximum physical difference is 0.007181%. Unselected derivatives remain
explicitly unavailable, and all full EOS replies remain byte identical.
Transport into an initially empty cell still requires a conservative flux
with the correct ideal-mixing limit.
[Active-species checks](results/smooth_eos_active_species_v2.json),
[Full-reply comparison](results/smooth_eos_active_regression_v2.json).

An offline implementation now solves the coupled ion momentum and residual
heat-flow equations with the electric field, using gravity supplied by the
caller. It enforces zero baryonic mass flux and electric current within the
linear solve. Electron mass is retained in collision kinematics; the conserved
mass coordinate counts ion baryons. There is no abundance floor or correction
of the velocities after solving.
[Implementation](../scripts/diffusion_burgers.py).

The equation checks pass: 188 checks cover analytic two-ion drift, equilibrium,
trace populations down to a number ratio of 1e-16, force reversal and scaling.
Eight invalid-input checks reject unsupported inputs. Another 96 checks use
three, five and eleven ion species, verify invariance under species ordering,
and separate gravitational, pressure-gradient and heat-flow contributions.
The latter calculations have maximum relative baryon-flux and current
residuals of 1.347e-16 and 1.236e-16. Equilibrium controls recover the
isothermal helium electric-field limits, eE/(m_u g) = 4/3 for classical
electrons and 2 for strong degeneracy.
[Binary and equilibrium checks](results/diffusion_burgers_equations_v1.json),
[Multicomponent checks](results/diffusion_multicomponent_equations_v1.json).

These checks use synthetic collision coefficients and do not calculate
stellar diffusion rates. The implementation exposes both the classical heat
equations and an explicit calculation with residual heat flow suppressed.
Neither is automatically selected for degenerate material. A physical
collision prescription, its treatment of degeneracy and ion correlations,
and the nonideal ion forces still need validation before applying the solver
to a stellar structure. No composition has been evolved with this solver.

The implementation will solve coupled ion momentum and heat-flow equations,
with the electric field determined consistently and zero net diffusive mass
flux and electric current. Thermal diffusion must be retained or bounded by a
comparison; the full multicomponent treatment can differ substantially from
simplified solar formulas. [Thoul, Bahcall & Loeb (1994)](https://arxiv.org/abs/astro-ph/9304005).

Use the actual gravitational acceleration and EOS. Scaling the equations by
an ideal-gas total pressure can give incorrect velocities in degenerate
material. The formulation and equilibrium tests in Section 3 and Appendix C
of Paxton et al. provide a useful independent comparison, including hydrogen
tails in helium backgrounds. The strongly degenerate limit alone does not
describe every layer of the current star. [Paxton et al. (2018)](https://arxiv.org/abs/1710.08424).

## Chemical driving forces

An offline force calculation now obtains composition and pressure driving
terms from the material free energy, including its electron contribution.
A constrained momentum solve enforces zero mass flux and electric current
before solving. It passes 510 checks in 72 analytic-mixture cases, including
trace abundances, an independent chemical-potential calculation, positive
frictional heating and comparison with the existing Burgers solver.
Collision coefficients in these checks are synthetic.
[Force derivation and checks](DIFFUSION_FORCES.md).

The chemical-potential and Burgers formulations agree in their shared
isothermal and classical limits. In degenerate, nonisothermal material they
assign a temperature-gradient term differently between the ordinary force
and thermal diffusion. Their coefficients must be transformed consistently;
using the new chemical force with an unmatched thermal closure is not an
accepted approximation. Physical coefficients and conservative stellar coupling
remain necessary. No stellar velocity is claimed from the analytic tests.

A diagnostic using the actual saved pressures, radii and enclosed masses gives
a mass-weighted mean temperature change per pressure scale height of 0.1028
in the hot nonconvective interior, or 0.02633 where T/T_F is below 0.3.
These interval selections cover 97.38% and 34.34% of the stellar mass. They
do not bound the error from omitting thermal diffusion. The thermal notes
also describe the implemented partial-enthalpy and reciprocal heat-flux
transformation. It passes 1711 checks in 90 analytic combinations and 36 checks
on six physical EOS controls. The largest independent FreeEOS enthalpy
difference is 0.0007647%. A coupled classical collision operator passes
237 checks, matching the Burgers velocities and full material energy flux.
Its Maxwellian electron heat treatment remains a comparison, not the chosen
model for the degenerate interior. Existing conductive heat must be accounted
for when this microscopic energy flux is coupled to evolution.
[Temperature gradients and thermal transport](DIFFUSION_THERMAL.md).

A finite-degeneracy electron drift/heat calculation passes 436 checks, with
independent momentum-space integration and analytic limits. Comparing one
heat variable with the full energy dependence of the same fixed-ion elastic
scattering model gives conductivity ratios of 27.68–100.0% over 40 controls.
An analytic classical constant-logarithm case gives 14.16%. This measures
the energy approximation, not an error in the conductivity on the stellar
track. Electron–electron collisions, recoil, ion heat coupling and interacting
mixture forces still require assessment before coupling to the star.
[Electron heat equations, checks and limits](DIFFUSION_ELECTRON_HEAT.md).
Applied to the 422 saved hot zones, the single-heat-variable/full-energy
conductivity ratio is 0.2782–0.8143 across the two screening choices.
The 23.41-CPU-second calculation recovers all retained prescribed-motion
electron drags within 2.887e-15. The full electron energy dependence can
also be eliminated analytically for the common scattering kernel; 716
independent integral and current checks pass. The complete ion/electron
thermal system and conservative stellar fluxes remain to be assembled.

## Screened ion collisions

A numerical table now supplies the four collision integrals needed for
classical repulsive ions interacting through a screened Coulomb potential.
It uses the dimensionless definitions of Stanton & Murillo and the conversion
to momentum and heat-flow coefficients in Paxton et al., equation 86.
The screening includes the finite electron pressure response and the ion
coupling correction. This is an effective interaction model; accurate
integration alone does not establish its accuracy for every stellar mixture.
[Stanton & Murillo (2016), accepted manuscript](https://www.osti.gov/servlets/purl/1414086),
[Paxton et al. (2015)](https://arxiv.org/abs/1506.03146).

The printed fitting formulas, as implemented, differ from direct scattering
integrals by up to 7.301% in the cross sections and 11.08% in the thermally
averaged integrals at the comparison points. The coefficient table was checked
visually against the manuscript. Independent Cartesian two-body orbits agree
with the direct scattering angles within 1.100e-10 radians; an independent
impact-parameter integration agrees in cross section within 5.597e-12.
The disagreement is retained for investigation, without treating it as a
demonstrated error in the published work. The profile calculation uses the
direct numerical integrals.
[Fit comparison](results/ion_collision_integrals_v1.json),
[Independent orbit and cross-section checks](results/yukawa_orbit_controls_v1.json).

The reusable table has 97 nodes over collision strength 0.0001–100, with all
four integrals at each node. Its 96 independent midpoint comparisons have
maximum relative interpolation error 9.872e-8. Increasing the integration
orders changes the integrals by at most 3.448e-10. Extending the thermal
integration interval makes no detectable difference in those controls.
The table occupies 14.20 kB; construction and its checks used 9.777 CPU s.
Unsupported strengths are rejected. The initial thermal quadrature failure
is preserved in the fit comparison report; the converged table uses a
separately checked integration over thermal speed.
[Table checks](results/yukawa_collision_table_v1.json),
[Table construction](../scripts/build_yukawa_collision_table.py).

Applied to the 422 zones above 2 MK in the saved stellar structure, this
prescription gives a binary hydrogen–helium reference diffusion coefficient
of 0.1355–1.591 cm²/s. This quantity describes the pair resistance; it is not
a full-mixture velocity or a settling time. The H1–He4 collision strengths
span 0.1967–0.4782, within the table. Replacing the approximate electron
screening with the numerical Fermi-gas pressure derivative changes the pair
resistance by at most 0.6669%, and by 0.1854% at the center. Independent
finite differences verify that pressure derivative within 4.480e-9. Over
these particular stellar states, the printed resistance fit and the numerical
table differ by at most 0.1737%; the larger general comparison errors above
do not describe this star's present H1–He4 resistance.
[Saved-structure collision diagnostic](results/stellar_ion_collisions_3890gyr_v1.json).

The maximum ratio of the H1–He4 thermal quantum length to the screening length
is 0.02861 in this diagnostic. It does not test quantum electron scattering.
All included ions are assumed fully stripped, including the GS98 metals;
ionization must be checked before selecting a stellar prescription.
An independent finite-temperature electron–ion drag calculation now passes
48 numerical comparisons, including classical and strongly degenerate limits.
Its Born scattering approximation gives electron-to-ion resistance ratios
up to 1.879% for prescribed hydrogen motion in the nonconvective hot region.
This establishes a useful scale for the correction, not an accepted stellar
diffusion prescription. Direct quantum scattering has now been compared
for all 21 distinct charges at three layers and two screening choices.
All 126 thermal integrations pass their numerical controls. Replacing Born
scattering changes the total resistance in the prescribed H1/He3/He4 motions
by at most 0.08116%, 0.08991% and 0.1918%, respectively. This is not a global
bound on stellar velocities. Ionic correlations, ionization and thermal
diffusion still need assessment; ion chemical forces and composition/energy
coupling also remain required.
[Electron drag derivation, checks and stellar comparison](ELECTRON_ION_DRAG.md).
Published
dense carbon/oxygen transport comparisons do not by themselves validate a
hydrogen–helium mixture.
[Caplan, Bauer & Freeman (2022)](https://academic.oup.com/mnrasl/article/513/1/L52/6555037).

## Implementation and checks

1. Calculate local velocities on saved structures, preserving gravity,
   temperature and abundance gradients separately. Test the electric-field
   balance with the selected EOS, and report the contribution of thermal
   diffusion. Compare transport over the local evolutionary time with the
   actual composition scale before deciding where it changes the track.
2. Solve conservative face fluxes for H1, He3, He4 and the explicitly supported
   metal species. Handle vanishing abundances and very stiff transport without
   clipping or renormalizing away a conservation error. Check zero flux at
   diffusive equilibrium, zero net current, baryon conservation and the trace
   and equal-species limits independently.
3. Couple transport, burning and convective mixing. Account for composition
   energy and gravitational separation in the same energy balance used by the
   structure solver. Verify that a stationary equilibrium produces no spurious
   abundance drift or heating.
4. Recompute atmosphere and opacity requirements from the transported surface
   abundances. The present GS98 metal proxy and fixed warm H/He interval cannot
   represent arbitrary selective metal settling or a pure-hydrogen surface.
   Introduce the needed species and source coverage explicitly.

Diffusion remains required work. The local equation solver and repulsive-ion
collision table have passed their numerical checks. A complete physical
transport prescription, thermodynamic forces and coupling to evolution are
not yet accepted.

# Free energy and the forces that separate elements

The pressure and heat capacity of a mixture do not determine its response
to a composition gradient. Diffusion also needs derivatives of the chemical
potentials. These can be obtained from the same free energy used for the
equation of state, provided its composition dependence is represented correctly.

## What the selected table can provide

`MetalHelmholtzEos` interpolates the material potential, Phi = F/T, linearly
between hydrogen abundances and between its two helium-3 planes. It then adds
an analytic helium-isotope mixing entropy. At helium-3 abundance zero and fixed
temperature and density, the second derivative of Phi with respect to hydrogen
abundance is zero inside each composition interval. Its first derivative can
jump at the interval boundaries.

This is a limitation for chemical forces even when the tabulated pressure,
energy and heat capacity agree closely with their sources. The existing
composition API supplies pressure and energy derivatives; it does not supply
a validated chemical-potential derivative matrix. This finding does not change
the preserved stellar integration or its recorded checks.

Five controls compare this curvature with direct FreeEOS, using the selected
options (3, 223, -2). Temperature and density are taken from three layers of
the saved 3.890 Tyr structure. Hydrogen is placed at the midpoint of its
source interval, helium-3 is set to zero, and hydrogen replaces helium-4 at
fixed Z = 0.02. Two additional compositions use the central temperature and
density. These are controlled mixture comparisons, not five actual evolved
stellar states.

The direct source has positive curvature in all five controls; the selected
linear interpolation has none to the measured precision. Two electron
integration tolerances and two composition spacings agree within 1.139e-9
and 7.320e-10, respectively, after removing the known ideal mixing term before
differencing. [Curvature comparison](results/diffusion_eos_composition_curvature_v2.json).

The initial direct finite difference was too wide near trace hydrogen and
failed its unchanged convergence criterion. All 70 source evaluations are
retained and reused. Subtracting the analytic X ln X contribution before
differencing resolves that measurement error without repeating the source
calculations or changing the criterion. The original script and failed run
receipt remain available in the comparison record.

## Separating the physical contributions

With helium-3 absent, the nonlinear ideal-ion contribution is

```text
Phi_mix = Rgas [X ln X + (Y4/4) ln(Y4/4)],   Y4 = 1 - Z - X
d²Phi_mix/dX² = Rgas [1/X + 1/(4 Y4)].
```

Terms linear in the abundances do not affect this curvature. Restoring only
this term misses as much as 44.71% of the source curvature in these controls.
Ideal degenerate electrons supply most of that difference. At fixed density,
replacing helium-4 with hydrogen increases electron number density by
rho NA/2 per unit X. Their contribution is

```text
d²Phi_e/dX² = [dPe/dln(ne)] / (rho T) × [rho NA/(2 ne)]².
```

The sum of these ideal ion and electron contributions differs from FreeEOS
by at most 0.5710% in the controls. This is a comparison, not an adopted
correction: FreeEOS includes ionization and nonideal interactions, and omits
potassium from its elemental inventory. The electron comparison assumes
fully stripped GS98 matter. These differences have not been fitted away.

## A tested interpolation approach

An offline pilot subtracts Phi_mix from all 36 existing hydrogen planes,
interpolates the remaining potential with a cubic spline whose first and
second derivatives are continuous, then restores Phi_mix analytically.
It uses the usual end condition that joins the first two polynomial intervals
and the last two. No new composition points or physical source calculations
are required for this pilot.

All five independent comparisons pass: the maximum curvature difference is
0.007181%, while relative pressure and energy differences are at most
4.727e-8 and 6.682e-8. The same composition interpolation applies to all
temperature and density derivatives of the shared potential. The pilot makes
108 EOS queries at three distinct material coordinates and reuses all direct
FreeEOS targets. [Spline comparison](results/diffusion_eos_hydrogen_spline_v1.json).

This has not been installed in the evolution code. The next implementation
must cover both hydrogen and helium-3 derivatives, preserve the identities
between pressure, entropy and energy, and handle the actual source masks and
composition boundaries. A fixed GS98 metal mixture still cannot supply forces
for arbitrary selective metal settling. The thermal diffusion treatment and
conservative abundance and energy fluxes also remain required.

For efficient runtime evaluation, composition slopes can be calculated once
from the source planes and stored with the table. The stellar solver should
not reconstruct a spline over every composition plane at every EOS query.
This is an implementation proposal; its accuracy, source coverage and cost
have not yet been measured in the evolving code.

## Hydrogen and helium-3 together

Six additional controls test both composition directions, including their
mixed derivative, at the late central and outer-core conditions and at the
central temperature and density of the track's helium-3 maximum. Hydrogen
again takes a specified source-interval midpoint; helium-3 takes mass fractions
0.03 and 0.09. The comparison uses the matrix of second composition derivatives
of Phi, normalized by the direct-source matrix. This measures the relative
change in the quadratic free-energy response to composition perturbations;
it is not a bound on diffusion velocities.

After restoring the full analytic H1/He3/He4 mixing entropy, the two existing
helium-3 planes still differ by as much as 5.589%. Adding a midpoint at
helium-3 fraction 0.06 reduces the maximum difference to 0.01964%; all six
comparisons pass the 0.5% criterion. The residual potential uses cubic
hydrogen interpolation and quadratic helium-3 interpolation.
[Coupled composition comparison](results/diffusion_eos_two_compositions_v2.json).

The isotope entropy uses atomic translational masses, matching Ember, while
the number of nuclei per baryonic mass uses integer mass numbers. An initial
offline comparison mixed those conventions, producing a false contribution
to the curvature when a third plane was added. Its report is preserved and
superseded; all 312 direct source evaluations and 216 runtime queries were
reused in the correction. No production source or EOS was changed by it.

The same interpolation also passes independent composition-response checks
for pressure and internal energy. The largest relative derivative difference
is 1.626e-5, and the largest value difference is 3.352e-7. These give the
temperature/composition and density/composition responses of the potential:

```text
Phi_(lnrho, composition) = P_composition / (rho T)
Phi_(lnT, composition) = -E_composition / T.
```

All source and runtime queries were reused for this comparison. Full
temperature/density responses, heat-capacity derivatives and boundary
coverage still need checking in the runtime implementation.
[Pressure and energy responses](results/diffusion_eos_composition_responses_v1.json).

## Midpoint source plane

The required midpoint spans about 5.233 million source states across 36
hydrogen abundances, on the declared domain of the accepted dense EOS family.
It retains the existing temperature/density limits, including the hot-only,
hydrogen-poor density extension. A 25-isotherm pilot saved about 11,750 states with
no source convergence or first-law failures. Its maximum first-law defect
is 3.657e-10. The pilot used 34.70 CPU seconds and retained 2.102 MB.
[Source pilot](results/helium3_midpoint_source_pilot_v1.json).

Collection is complete, with every pilot row reused. It took 36.72 elapsed
minutes and 4.796 CPU hours on eight workers, retaining 954.5 MB of source
files. One state at X = 0.1, helium-3 fraction 0.06, T = 91,730 K and
rho = 5.543 g/cm³ did not converge. Its flag and output remain unchanged,
and its full derivative stencil is masked. No converged source failed the
first-law check. [Complete collection](results/helium3_midpoint_source_collection_v1.json).

All 36 new composition planes have been imported, and the combined family
references the 72 existing planes without copying or changing them. Assembly
took 1.754 elapsed minutes and retained 1.787 GB, including the new raw sources
and potential files. Each new plane records its actual source precision;
the existing planes retain their original source identities.

## Native interpolation and numerical checks

`SmoothMetalHelmholtzEos` implements this representation in C++. It calculates
the hydrogen slopes once when loading the table. Each evaluation then combines
the two neighboring hydrogen values and slopes on three or four helium-3 planes,
and evaluates one shared temperature/density interpolation. The existing
`MetalHelmholtzEos` remains the default in the evolution executable.

The new class provides the free-energy composition gradient, its matrix of
second derivatives, and the gradient's temperature and density responses.
The source ideal-ion mixing term is removed before interpolation and the
full H1/He3/He4 mixing term is restored analytically. Radiation is added once.
Absent species have finite thermodynamic values, but their divergent chemical
derivatives are rejected by the strict full-derivative method. The separate
active-species method described below selects only supported finite derivatives.

Slopes use contiguous supported hydrogen segments. A source gap is never
crossed, and a fragment with fewer than four points cannot support the cubic
interpolation. Density inversion uses the same resulting support as direct
evaluation. Missing states retain their original flags.

An independent synthetic-potential audit compares the native implementation
with SciPy composition splines and analytic thermodynamic derivatives.
All 36 comparisons pass, with maximum relative difference 7.370e-7; the
oracle's finite-difference spacing changes its responses by at most 4.941e-11.
All 11 boundary/absent-species checks and four source-mask checks pass. The
isolated supported segment agrees within 6.485e-8. Existing Helmholtz and
metal-mixture EOS tests also pass in the separate build.
[Numerical implementation checks](results/smooth_eos_runtime_v1.json).

The physical family also passes all six retained independent FreeEOS controls.
Its maximum composition-Hessian difference is 0.01964%, and relative heat
capacity difference is 2.485e-5. Thermodynamic identities and response
derivatives pass across all 512 saved stellar zones; the largest first-law
defect is 3.620e-10. No direct source evaluation was repeated.
[Physical comparisons](results/smooth_eos_physical_pilot_v1.json).

An alternating timing comparison uses the same saved profile and the same
three-helium-plane family for both interpolation methods. Repeated smooth
EOS evaluations take about 0.2457 microseconds each, compared with 0.1431 for
linear interpolation. These are repeated EOS queries with cached data, not
full stellar steps or chemical-force evaluations. The smooth table takes
31.51 CPU seconds to load, including slope preparation, and the standalone
physical probe peaks at 2.950 GB of memory.
[Timing and memory](results/smooth_eos_runtime_cost_v1.json).

## Wider checks and composition refinement

All 7936 retained FreeEOS pressure, energy and thermal comparisons now pass:
4736 base-domain states, 2688 dense states and 512 actual stellar zones. The
largest heat-capacity differences in these groups are 0.04605%, 0.1951% and
0.1063%, respectively. No direct source calculation was repeated. The new
EOS also supports all 300 accepted atmosphere nodes and 48 interior points,
with unchanged matching temperatures and gas pressures.
[Retained source comparisons](results/smooth_eos_retained_sources_v1.json),
[Atmosphere support](results/nongrey_warm_smooth_eos_support_v1.json).

Separate chemical-derivative checks use 3468 direct source states in 510
composition groups at eight neutral, ionizing and dense material conditions.
All source calculations converge and pass the first law. Both source
quadratures and both composition spacings pass for all 102 comparisons.
All native curvature matrices meet the 0.5% criterion, with a maximum
difference of 0.1952%. Twelve composition gradients exceed the stricter
absolute limit of 1e-4 Rgas, reaching 3.719e-4 Rgas. Three concern trace
hydrogen in an ionization region; nine concern low helium-3 abundance in
dense matter. These failures remain explicit.
[Chemical comparisons](results/smooth_eos_chemical_domain_v1.json),
[Gradient components](results/smooth_eos_gradient_error_components_v1.json).

A direct-potential pilot tests hydrogen nodes at 0.00025 and 0.00075 and a
fourth helium-3 plane at 0.03. Hydrogen refinement alone resolves the three
hydrogen-gradient failures; helium-3 refinement alone resolves the other nine.
Together they pass all 102 comparisons, with maximum gradient error
2.269e-5 Rgas and curvature difference 0.1499%. The limits are unchanged.
The pilot uses 1084 new source values and reuses every independent derivative
target. It also confirms that temperature/density interpolation does not
explain the gradient failures.
[Refinement pilot](results/smooth_eos_composition_refinement_pilot_v1.json).

The additional 44 composition planes are complete, with about 6.427 million
requested states returned. Assembly references all 108 existing planes and
retains 2.193 GB of added raw/potential data. The physical family has 38 H
fractions and four He3 fractions. Its completed checks are summarized below;
it is not selected for evolution.


The four-plane C++ implementation uses a cubic helium-3 polynomial and a
fixed buffer of at most 16 weighted tables, with no allocation during a query.
All 44 independent analytic comparisons pass, including the composition
Hessian and temperature/density responses; the maximum relative difference
is 1.615e-6 under the unchanged 2e-6 limit. All 11 boundary checks, four
hydrogen-mask checks and four helium-mask checks pass. A missing helium plane
also limits support at source compositions where its value weight vanishes.
The original three-plane audit passes, and every saved response is byte
identical to the original implementation. Existing EOS tests pass in the
separate build. These are numerical checks, not physical acceptance of the
four-plane source family by themselves.
[Four-plane checks](results/smooth_eos_runtime_four_plane_v1.json),
[Three-plane checks](results/smooth_eos_runtime_three_plane_v2.json).

The chemical-comparison helper now reuses all 102 saved independent targets.
Replaying the original native replies reproduces all 90 passes and 12 failures;
metric differences are below 2.868e-15. No EOS or FreeEOS query was repeated
for this helper verification. It is ready to test the assembled refined family
against the same coordinates and criteria.
[Reference replay verification](results/smooth_eos_chemical_replay_verification_v1.json).


Three converged isotherms in the composition addition contain first-law
defects above 1e-7. Recomputing only those isotherms with electron integration
tolerance 1e-13 resolves all three: all 1563 returned states pass, with maximum
first-law defect 6.063e-13. The largest relative change in a compared source
response is 6.755e-6, below the 1e-5 source-accuracy comparison limit. Original
rows and their flags remain preserved; assembly records both the original
and actual source identities. Five separately unconverged new source states
and the affected interpolation regions remain masked.
[First two precision checks](results/smooth_eos_source_precision_v1.json),
[Third precision check](results/smooth_eos_source_precision_v2.json).

## Completed refined physical comparisons

The 152-plane C++ EOS passes all 102 original independent chemical comparisons
without new reference sources or changed criteria. Maximum gradient difference
is 2.269e-5 Rgas, and maximum curvature-matrix difference is 0.1499%.
[Chemical comparison](results/smooth_eos_refined_chemical_domain_v1.json).
All 7936 pressure, energy and thermal comparisons pass. Maximum heat-capacity
errors are 0.04290% in the base domain, 0.1967% in dense material and 0.1062%
at the saved stellar profile's actual compositions.
[Retained sources](results/smooth_eos_refined_retained_sources_v1.json).
Six separate source controls and all 512 profile response checks pass, with
maximum first-law defect 4.194e-10. All 300 accepted warm atmospheres and 48
interior boundary queries have EOS support and unchanged matching values.
[Profile comparisons](results/smooth_eos_refined_physical_profile_v1.json),
[Atmosphere support](results/nongrey_warm_refined_eos_support_v1.json).

An alternating timing comparison with both methods using the same 152-plane
family gives 0.3561 microseconds per smooth query and 0.1469 for linear
interpolation. Smooth loading takes 46.58 CPU seconds. Standalone peak memory
is 4.149 GB; the paired benchmark holds both EOS objects and peaks at 6.220 GB.
These are short, repeated cached thermal-response queries, not chemical-force
or full stellar-step timings. The original three-plane results remain separate.
[Four-plane timing](results/smooth_eos_refined_runtime_cost_v1.json).

These comparisons establish sampled numerical and source agreement. Thermal-diffusion consistency,
physical transport coefficients and conservative stellar coupling remain
required. The selected evolving EOS and saved stellar history are unchanged.
[Collection, assembly and result identities](results/smooth_composition_source_collection_v1.json).

The separate force prototype and its analytic tests are described in
[the diffusion-force derivation](DIFFUSION_FORCES.md). They do not select the
new EOS or provide a stellar diffusion rate.

## Derivatives when a species is absent

The separate C++ `active_composition_potential` method evaluates selected
H1/He4 and He3/He4 exchange derivatives when an unselected species has exactly
zero abundance. The selected species and the He4 reference must remain
positive. Unselected derivatives are marked unavailable rather than assigned
zero; selecting neither direction returns only the material free energy
divided by temperature. Source masks and density limits remain enforced.
No artificial abundance floor is used. The strict full-derivative method is
unchanged, and every retained full reply remains byte identical.
[Implementation](../include/ember/eos_smooth_mixture.hpp),
[Full-reply comparison](results/smooth_eos_active_regression_v2.json).

All 128 independent analytic comparisons pass, along with 24 invalid-input
checks, 15 source-support checks and four trace-to-absence comparisons.
Five retained independent FreeEOS hydrogen-curvature controls at zero He3
agree within 0.007181%. No new FreeEOS calculation was needed. Exact zero-H
He3 derivatives have analytic checks but no independent physical-source
comparison in this audit.
[Active-species checks](results/smooth_eos_active_species_v2.json).

The first audit normalized nearly vanishing derivatives to an arbitrary
1 erg/g/K and failed on residuals below 8.256e-13 Rgas. Its corrected numerical
criterion includes an explicit absolute allowance of 1e-11 Rgas in addition
to the relative limit. The independent physical curvature criterion remains
0.5%. The first failed audit, replies and executable remain preserved.
An initial refactoring also changed the last bits of some full derivatives;
restoring the strict method verbatim resolves that regression under the
unchanged byte-comparison criterion. Both failed reports remain available.

This interface does not set the incoming flux of an absent species to zero.
Its ideal-mixing chemical potential is singular, while mobility times the
driving force can have a finite limit. Conservative transport into an empty
cell still needs implementation and positivity checks. Thermal diffusion and
its associated energy flux must also use consistent force definitions;
[the thermal-transport derivation](DIFFUSION_THERMAL.md) now passes independent
constant-pressure and energy-reference checks. Six retained physical controls
give exchange enthalpies within 0.0007647% of independent FreeEOS derivatives.
These EOS checks do not determine the kinetic transport coefficients.

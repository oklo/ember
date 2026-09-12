# Plasma cutoff and radiative transport

## Cooler source grid on 12 September

The full cooler-grid specification contains 2915 source requests. Of these,
529 are verified, supplying about 12630 source states. Six composition planes
have been integrated at X = 0, 0.025 and 0.05, each at Z = 0.01 and 0.03.
The first two runtime table checks pass, with maximum node and derivative
errors of 1.621e-14 and 1.641e-8. This checks the numerical tables; the full
cooler family has not been assembled or accepted for evolution.
[Source inventory](results/tops_cool_family_source_inventory_v4.json),
[Numerical comparison at Z = 0.01](results/tops_cool_family_x000-z010_runtime_v2.json),
[Numerical comparison at Z = 0.03](results/tops_cool_family_x000-z030_runtime_v2.json).

The group grid uses 32 composition planes, 19 native temperatures and 96
density samples, retaining the planned dense states. Its spectra use 993
boundaries from 1e-8 keV to 800 kT. The grey opacity retains its finer
composition sampling and reuses grey means returned with the group spectra.
Only compositions without those accompanying means require extra grey queries.
The source service interrupted retrieval and also failed on small one-worker
controls. One truncated response was recovered from its existing result
handle without resubmitting the calculation. Other uncertain remote results
remain pending; completed source requests will be reused.

At 20:38 UTC, bounded retrieval through two saved result handles still
returned HTTP 500 after a further 63.0-minute pause. It made no new scientific
submission. The remote calculations' states remain unknown.
The original batch's deadline expired at 11:31 UTC; later allocations have
their own fixed limits. Receipt:
`/tmp/ember-tops-cool-family-response-recovery-run-v11/receipt.json`.

At 20:54 UTC, a one-worker allocation attempted the previously unstarted
planned task 538, after about eleven hours since the last new-source control.
The official submission-form GET returned HTTP 500 before assigning an
identifier. No scientific request was submitted and the source directory is
empty. The 529 verified sources and 12630 source states are unchanged;
2373 tasks remain unstarted and eight stopped during identifier allocation.
The other pending and unconfirmed requests retain their identities.
[Compact source-status update](results/tops_cool_family_source_event_538_v1.json).

A live read-only check at 21:01 UTC returned HTTP 500 for the ordinary
submission form and HTTP 200 for the static FAQ. Both responses have matching
current server dates. This places the observed failure before specification
of any physical mixture or state; the cause and its extent across users are
unknown. Cached search results showing the form do not establish current
availability. [HTTP observation](results/tops_http_availability_sept12_v1.json).
About 653.8 MB of source files remain in the monitored directories, within
the 6 GB data cap. Preserve existing result handles and use a meaningful
backoff before any new bounded retrieval; do not duplicate submission.

## Hot-family checks and the cooler transition

The complete refined hot family contains about 3.298e5 opacity values across
54 composition planes. Native uncut grey means are multiplied by the separately
calculated plasma-refraction ratio. All 2754 new density-refinement requests
completed without failure, retaining the two completed pilots. All original
source values remain available. [Assembly](results/tops_refractive_hot_family_refined_assembly_v1.json).

The assembled family passes its source-row, derivative, isotope-mapping and
coverage checks. All 1490 independent fully hot comparisons agree within
0.2871% in combined radiative and conductive opacity; 141 full spectra agree
within 0.2632%. All 512 zones of the saved stellar structure are supported.
On that fixed structure, the largest combined-opacity change is 3.333%; this
is a material comparison, not a new evolved model.
[Complete runtime comparison](results/tops_refractive_hot_family_refined_runtime_v1.json).

The connection to the cooler atomic tables still fails the unchanged 0.5%
comparison criterion. At the native temperature 0.04 keV inside the transition,
six of 30 comparisons fail; the largest combined-opacity difference is 1.194%.
Those cooler tables retain the source's different plasma-averaging convention.
The new hot component reduces the discrepancy, but blending it with the
uncorrected cooler component does not remove it. Numerical continuity checks
pass at supported points; unsupported higher-density checks are listed
explicitly. Below the transition, the existing opacity is unchanged and its
larger discrepancies are retained separately.
[Temperature-transition comparison](results/tops_refractive_temperature_blend_v2.json).

The cooler frequency calculations now cover 14 additional native temperatures
from 0.002 to 0.02 keV. After incomplete multi-temperature responses, four small
controls returned full spectra of frequency groups and reproduced their common
rows exactly. A revised batch completed 165 requests without failures, retaining
all successful responses and hot calculations. All eleven composition and
control planes have been integrated. [Source controls](results/tops_cool_source_controls_v1.json).

The broad interpolation comparison still fails in the cooler, denser material:
157 of 420 new cold controls exceed 0.5%, with a maximum ratio error of 51.44%.
At densities at most 0.01 g/cm³, all 84 cold controls pass, with a maximum
0.3807% difference. This does not validate the full cooler envelope or define
a sufficient density limit for stellar evolution. Refinement must be guided
by the initial and evolved stellar structures, with unsupported regimes kept
explicit. The independent grey means also allow measurement of the cooler
grey-table interpolation error before requesting more density samples.
No corrected cooler family has been assembled or selected.
[Independent composition and density comparison](results/tops_cool_ratio_hydrogen_comparison_v1.json).

The fixed-composition cold controls isolate the interpolation errors. Refining
log-density spacing to 0.05 reduces the maximum grey-mean difference to 0.6886%,
the refractive-ratio difference to 4.654%, and their product difference to
4.560%. All 420 independent cold states remain in the comparison. The new
frequency calculations also supply uncut grey means, avoiding a second set of
grey-source requests. All original grey values in the common rectangle remain
exact. [Component comparison](results/tops_cool_interpolation_components_v2.json).

The relevant density range changes along the stellar track. At 30000 K, the
10 Gyr structure has density 0.1554 g/cm³, compared with 0.0005345 g/cm³ in
the 3.890 Tyr structure. At 100000 K, the corresponding densities are
1.415 and 0.02650 g/cm³. Passing only the current dilute envelope would not
validate a fresh trajectory. These comparisons use baryonic density; the
opacity source coordinates use atomic mass.

Independent full spectra identify an additional frequency-averaging error.
With 513 photon boundaries spanning 1e-8–200 keV, six of 24 comparisons fail
0.5%, with maximum normalized mean difference 1.705%. Using 993 boundaries
across the same interval leaves one failure at 0.5283%. With 993 boundaries
from 1e-8 keV to 800 kT, all 24 comparisons pass, with maximum difference
0.3678%. Both integrations retain the same 700 kT upper integration limit.
The sources cover X = 0.1/0.3/0.7, Z = 0.02, and selected cold and transition
conditions; this verifies the averaging at those conditions, not a complete
interpolation family. [Wide frequency interval](results/tops_cool_full_spectra_v2.json),
[Finer spacing over the same interval](results/tops_cool_full_spectra_v3.json),
[temperature-scaled comparison](results/tops_cool_full_spectra_v4.json).

The remaining 22 fixed-composition failures are at densities 3.884–926.3
times those of the 10 Gyr structure at the same temperature. Among the
237 reference states at or below that structure's density, the largest
fixed-composition opacity-product error is 0.4269%. These density comparisons
provide context; the reference mixtures differ from the star, and they do not
define an accepted opacity domain.
[Transport and material conditions](results/tops_cool_transport_regime_v1.json).

Applying fully ionized conduction without its temperature switch would reduce
the combined-opacity errors of all 22 failing states below 0.00009923%.
However, their source free-electron counts range from only 8.134% to 98.92%
of the fully ionized values. This is a sensitivity calculation, not an
accepted treatment of partially ionized material. The conductive source
assumes fully ionized electron-ion matter; partial electron degeneracy does
not remove that assumption. The selected conductivity remains unchanged.
[Cassisi et al. (2007), Section 3](https://www.ioffe.ru/astro/Stars/Paper/cascat.pdf).

A separate composition comparison holds temperature and density fixed and
uses the verified frequency spacing. Its 120 source states initially leave
two of 24 independent plasma-correction comparisons above 0.5%, both near
X = 0.3. Adding 32 source states at X = 0.275 and 0.325 retains every
independent comparison and reduces the maximum difference to 0.4130%; all
24 now pass. Source retrieval takes 30.27 s plus 8.730 s with four workers
and retains 16.65 MB in the two source directories. This tests interpolation
of the plasma correction only. The underlying grey opacity still requires
its finer composition grid: using the pilot's sparse grey grid gives errors
up to 11.78%. A complete assembled cooler table has not yet been accepted.
[Initial composition comparison](results/tops_cool_composition_pilot_v2.json),
[refined composition comparison](results/tops_cool_composition_pilot_v3.json).

The failed density refinements remain part of the verification record. The
original spacing gave a maximum 1.674% combined-opacity difference. A first
refinement reduced this to 0.5804%, still above 0.5% at four points. The finer
0.05-dex pilot passed at 0.2871% and set the spacing of the completed hot family.
No independent reference point was inserted into that interpolation grid.
[Direct source controls](results/tops_grey_offgrid_source_controls_v1.json),
[first pilot](results/tops_grey_density_midpoint_pilot_v1.json),
[passing pilot](results/tops_grey_density_quarter_pilot_v1.json).

## Where conduction permits simpler radiative treatment

At 1395 dense, hydrogen-free source states, group-endpoint bounds on the
refractive integral avoid estimating the absorption/scattering split within
each group. The bounds use the specified collisionless electron response and
the selected conduction table. All 24 independent synthetic spectra lie
inside their bounds; doubling the integration order changes the bounds by at
most 6.661e-15.
[Finite-frequency bounds](results/tops_group_transport_bounds_dense_x000_v1.json).

The supplied photons extend to 200 keV, at least 100 times kT in these states.
A separate sensitivity calculation assumes that the opacity above this limit
is bounded below by a power law proportional to photon energy to the minus
fourth power. Its normalization ranges from the last group's opacity down to
one trillionth of that value. This is an explicit assumption about the missing
tail, not a bound inferred from the group mean. Even with the smallest assumed
opacity, the tail changes the combined opacity by less than 5.964e-24.
Independent integration checks include cases whose unscaled integrals would
underflow in floating-point arithmetic.
[Tail calculation](results/tops_transport_tail_sensitivity_dense_x000_v1.json).

Under these assumptions, omitting radiation entirely increases the combined
opacity by less than 0.1% at 979 of the 1395 source states, and by less than
0.01% at 838. This can help concentrate future frequency calculations on
states where radiation matters. The current hot-core conditions still need
radiative opacity. These are source-node results at X=0, Z=0.02; they do not
establish interpolation accuracy or coverage of other mixtures. No stellar
input has been changed.

## Source retrieval and broader composition checks

Small requests now progress through four workers. Two distinct service
behaviors required separate checks: simultaneous form requests can receive
the same calculation identifier, and completed identifiers are later recycled.
Identifier allocation is serialized locally. Reuse requires that the old
scientific source and request have been saved and validated; its allocation
history is retained. A direct reuse control returned the requested 71 states
at a different composition and temperature while the old source remained
unchanged. Failed full-plane requests and rejected collision outputs remain
recorded. [Collision controls](results/tops_official_form_identifier_controls_v1.json),
[completed-identifier reuse](results/tops_completed_identifier_reuse_control_v1.json),
[preceding service failures](results/tops_uncut_service_controls_sept12_v1.json).

All eight frequency planes at X=0, 0.2, 0.5 and 0.75 and Z=0.01 and 0.03
have source coverage. Four low-hydrogen planes pass checks of actual C++
values, derivatives and unsupported-density rejection. Joint metallicity and
density comparisons to saved Z=0.02 ratios pass at 5672 supported states:
maximum differences are 0.1739% at X=0 and 0.1236% at X=0.2. Each includes
1332 points off the compressed density grid. The hydrogen-free comparison
omits 799 states outside conservative support; it does not fill them by
extrapolation. These tests do not measure between-native-temperature errors.
[Hydrogen-free comparison](results/tops_ratio_family_x000_metallicity_v1.json),
[X=0.2 comparison](results/tops_ratio_family_x020_metallicity_v1.json).

The corresponding ratios are defined from 0.025 keV upward. Hot dense
extensions of the four low-hydrogen planes begin at 0.5 keV. This does not
supply cooler dense states or authorize assigning unity to a missing ratio.
The finer native uncut grey grid has been fetched and the hot family assembled.
Its connection to the lower-temperature opacity remains a requirement before
stellar use. The original 0.01% group
to native uncut recovery check remains failed, by up to 0.03868% in the four
new low-hydrogen planes; normalization is not an independent pass.

## Independent hydrogen checks and conduction

The eight candidate frequency planes pass their numerical runtime checks.
A broad independent calculation at X=0.1, Z=0.02 tests 616 supported points,
including 480 off the candidate density grids. Sixteen dense points near the
changing temperature support remain omitted. The largest radiative-ratio
error is 7.056% at 0.025 keV and 10000 g/cm³; the direct ratio there is
2.373e30. This fails the original 0.5% criterion. At temperatures at or above
0.5 keV, the sampled maximum is 0.4155%.
[Hydrogen comparison](results/tops_ratio_family_hydrogen_x010_comparison_v1.json).

For the 33 radiative failures, the existing conduction table reduces the
largest combined-opacity difference to 0.0004775% when used without its
separate temperature activation. The actual stellar prescription suppresses
conduction below 300000 K; with that activation, six points at 290100 K still
fail. This temperature-only switch protects the neutral envelope but cannot
serve as a general treatment of cold, dense matter. Ionization and density
coverage must inform its replacement before that regime is evolved.
[Conduction sensitivity](results/tops_ratio_family_hydrogen_x010_transport_v1.json).

These six points lie below the high-opacity blend that begins at log T=5.6.
The assembled temperature blend and its effect on the fixed stellar structure
still require checks. The conduction calculation neither changes the code
nor validates full ionization at every cold source state. The failed radiative
criterion remains recorded, and no new opacity is selected for evolution.

The completed X=0.3 and X=0.7 controls show the same behavior: global
radiative errors reach 11.62% and 5.932%, while conduction greatly suppresses
their effect on heat transport. All three controls contain 1640 independent
source states and 1624 supported comparisons. Above the end of the high-opacity
blend (log T=5.7), 1498 sampled ratio errors contribute at most 0.4965% to
combined opacity, using the direct native uncut grey means. This is a bound
on the ratio-interpolation contribution; the finer grey interpolation and the
actual temperature blend still need evaluation. All 14 failures with the
selected conduction activation lie below the start of that blend.
[Complete hydrogen controls](results/tops_ratio_hydrogen_family_controls_v1.json).

## Compact frequency groups

The hydrogen-free plane now contains 3915 source states, including 1359 new
states above 10000 g/cm³. The extension reaches 100000 g/cm³ where source
coverage permits; colder rows retain shorter density ranges. Adaptive
quadrature reuses all 2556 lower-density results exactly. Twelve new states
require 64 integration points per group; the other new states converge with
32. This establishes numerical integration accuracy, not the physical
accuracy of the cold, dense opacity.
[Adaptive reduction](results/tops_group_factors_dense_x000_v1.json).

Multiplying native uncut grey opacity by the separately calculated refractive
ratio gives a table that agrees with 97 saved hot full-spectrum means within
0.1857% when queried through Ember. Eighty-seven comparisons lie between
its density nodes. These tests span 1–1.5 keV and 10000–50000 g/cm³ at
X=0, Z=0.02. They do not test interpolation between native temperature rows.
Source values, derivatives and rejection of unsupported densities also pass.
Fifty-six source coordinates near the changing density limit are omitted
from the node comparison because neighboring rows needed for derivatives
have less coverage.
[Runtime and spectrum comparisons](results/tops_group_factor_tables_dense_x000_v1.json).

The X=0.2, Z=0.02 plane contains 2556 states and passes its source-node,
derivative and density-limit checks. Reducing the ratio table from 71 to
34 density nodes changes the ratio by at most 0.002749% at the 1332 omitted
source points. These are omitted-node comparisons, not fresh source
calculations. The native grey means remain on the finer grid.
[Second-plane checks](results/tops_group_factor_tables_base_x020_v1.json).
Neither plane is installed as stellar input. The strict 0.01% uncut-recovery
diagnostic below remains failed in both reductions; normalization does not
turn it into an independent pass.

Separate native uncut grey requests reproduce all 5112 common source means
from the two group rectangles exactly. This checks the change of source-output
format needed to keep the ordinary opacity grid finer than the refractive
ratio grid. Source substitutions in the additional colder rows remain excluded.
[Native-grey comparison](results/tops_native_uncut_grey_group_control_v1.json).

The group calculation has also been compared with 48 full spectra across
eight additional mixtures, at 0.05, 0.5 and 1.25 keV. The maximum difference
is 0.1064%. The mixtures include X=0, 0.025, 0.1, 0.2 and 0.7, with
Z=0.01, 0.02 or 0.03. These are sampled thermal-density pairs, not complete
coverage of every composition. All 258 input hashes match.
[Composition comparisons](results/tops_groups512_compositions_v1.json).

For X=0 and Z=0.02, a full rectangle now contains 2556 source states:
36 native temperatures from 0.025 to 2 keV and 71 densities from
1e-10 to 10000 g/cm³. Recombining the groups recovers the native uncut
grey means within 0.03657%. This fails the separate 0.01% recovery check;
that failure remains in the [reduction report](results/tops_groups512_family_x000_z020_v3.json).

Four dilute controls clarify the numerical issue. Interpolating the logarithm
of opacity between the printed frequency points gives means differing from
the groups by up to 3.688%. Interpolating inverse opacity instead gives
agreement within 0.05561% with the groups and 0.02016% with the native grey
means. This demonstrates sensitivity to the averaging convention; it does
not establish convergence of the underlying atomic frequency grid. The
printed spectra start above the plasma cutoff in these dilute states, so
their unprovided low-frequency values are not used to infer refractive means.
[Frequency integration comparison](results/tops_groups512_dilute_quadrature_choices_v1.json).

### Separate interpolation of the refractive correction

Define F as the opacity calculated with refraction divided by the uncut
opacity calculated from the same groups. A candidate treatment multiplies
the native **uncut** grey mean by F. It retains the source's averaging
convention when the refractive effect vanishes. This normalization is imposed
by construction, not an independent accuracy check. It must not be applied
to the current conditional, plasma-cutoff means.

This ratio varies more smoothly with composition than the absolute opacity.
Twenty-four comparisons interpolate ln F between X=0 and 0.2, or between
Z=0.01 and 0.03. Their largest difference from directly calculated ratios
is 0.2191%. The source-normalized means differ from the 48 hot-spectrum
references by at most 0.1063%.
[Ratio comparisons](results/tops_groups512_factor_composition_v1.json).

A dimensionless ratio table reproduces all 2556 source nodes in Ember's
interpolator within 3.553e-15; 64 derivative comparisons have maximum scaled
error 4.063e-8. These checks validate the table conversion and numerical
interpolation responses, not a complete stellar opacity family.
[Runtime check](results/tops_groups512_factor_runtime_x000_v1.json).

Separating this ratio from the native grey tables may avoid repeating
frequency calculations on the grey tables' finer composition grid. Its
temperature and density sampling, wider composition coverage and combined
opacity accuracy still require checks. No ratio or new opacity family is
installed in stellar evolution.

A 512-group representation has been compared with 97 full spectra at
X=0, Z=0.02, temperatures 1–1.5 keV and densities from 10000 to
50000 g/cm³. Its largest radiative-opacity difference is 0.01633%.
The source replies contain 120 states in 2.273 MB; 23 states have no
full-spectrum comparison. All 148 recorded input hashes match.
See [the comparison](results/tops_groups512_hot_comparison_v1.json).

The calculation uses the source's total Rosseland mean within each group
and integrates the finite-temperature refractive response across that group.
It estimates the scattering fraction from the group's absorption Planck mean
and total Rosseland mean. This is a narrow-group approximation: the service
does not supply a separate group scattering mean. The comparison above tests
that approximation only in the specified hot, hydrogen-free mixture.
Broader composition and thermal coverage must be checked before adoption.
The group results are not installed in stellar evolution.

Withholding the 1.25 keV source row and interpolating absorption and scattering
at fixed photon energy does not improve the temperature comparison. The
largest difference is 1.134%, versus 1.059% for interpolation of the means.
The selected prototype retains that native temperature row; these differences
describe deliberately coarsened tables, not the error of the full table.
See [the temperature comparison](results/tops_contraction_spectral_temperature_v1.json).

The TOPS source averages require an additional check before the dense opacity
tables can be used for stellar evolution. The current stellar calculation
retains its original opacity inputs. No correction described here has been
installed in the evolution code.

## Averaging convention

For a prescribed temperature gradient, the diffusive radiative flux depends on
the integral of the inverse monochromatic opacity. In the convention of
[Colgan et al. (2016), equation 1](https://arxiv.org/abs/1601.01005),

\[
\frac{1}{\kappa_R} =
\frac{\int_0^\infty n_\nu^3\kappa_\nu^{-1}
 (\partial B_\nu/\partial T)\,d\nu}
 {\int_0^\infty (\partial B_\nu/\partial T)\,d\nu}.
\]

Here `n` is the refractive index. Section 2.8 of that paper describes the web
tables as using `n=1` above the plasma frequency and zero below it. The
[TOPS documentation](https://aphysics2.lanl.gov/static/opacdocs/opac-faq.html)
also describes the exclusion of radiation below the plasma frequency.

Independent integration of four returned spectra finds that the web service's
reported Rosseland means instead agree with an average whose numerator and
denominator are both restricted to frequencies above the cutoff. Write
`f_R` for the fraction of the full Rosseland weight above that cutoff. Within
this step approximation, the opacity appropriate to the equation above is
the conditional mean divided by `f_R`.

The cutoff is inferred from the reported Rosseland mean. Using that same
cutoff independently predicts the reported Planck absorption mean to within
0.02867% in the controls below. Switching the service's plasma option leaves
every returned monochromatic value unchanged. Integration with the cutoff
disabled reproduces the reported Rosseland and Planck means to within
0.003386%. These checks distinguish the averaging operation from a change
in the atomic spectra.

## Measured source controls

The core controls use X=0 and Z=0.02 near the final plotted star's central
temperature and density; they are not exact samples of its composition.
The denser controls use X=0.0375 and Z=0.02. Opacities are in cm²/g.

| Control | Temperature (MK) | Density (g/cm³) | Reported conditional Rosseland mean | `f_R` | Rosseland mean with full normalization |
| --- | ---: | ---: | ---: | ---: | ---: |
| Near the core | 11.60 | 3981 | 10.47 | 0.9749 | 10.74 |
| Near the core | 11.60 | 4000 | 10.50 | 0.9747 | 10.77 |
| Dense material | 2.611 | 1.874e5 | 29.07 | 5.084e-13 | 5.718e13 |
| Dense material | 2.611 | 1.875e5 | 28.85 | 4.645e-13 | 6.211e13 |

The very small `f_R` in the dense controls means that almost none of the
thermal radiation can propagate in the step approximation. A small conditional
mean alone would give a misleadingly large radiative heat flux there.

The source cutoff also moves between discrete frequency points. A narrow
density scan resolves jumps up to 0.7637% in the reported conditional mean.
Refining only the density interpolation does not remove this source effect.

## Effect on the plotted star

A fixed-profile estimate bounds the free-electron density by fully ionizing
the actual hydrogen and helium and using Z/A≤1/2 for the GS98 metals. The
classical plasma cutoff then removes at most 2.455% of the Rosseland weight
anywhere in the 3.848-trillion-year structure. Correcting only the normalization
would increase the radiative opacity by at most 2.517%. Including the star's
existing electron conduction reduces the maximum increase in the combined
opacity to 0.7555%.

This is a fixed-structure estimate for a continuous step cutoff. It excludes
source frequency-bin rounding and the effect of a frequency-dependent
refractive index. A separate collisionless-index integration near the core
gives an opacity of 11.50–11.54 cm²/g, showing that the choice of refractive
index also deserves attention. Neither estimate measures a change in stellar
lifetime or replaces a complete dielectric treatment.

## Comparison with the source electron density

The reported mean free-electron count and normalized composition also give an
independent estimate of the classical plasma frequency. Using the standard
helium atomic weight, the inferred cutoff agrees with this estimate within
0.04185% near the core. Across the two dense states, the classical cutoff
changes smoothly from 39.90 to 39.91 in units of photon energy divided by kT,
whereas the cutoff inferred from the reported mean changes from 39.90 to 40.00.
Direct integration at the continuous classical cutoff removes that discrete
frequency jump. This comparison uses rounded source composition and electron
counts; it does not include relativistic or collisional dispersion.

Conduction strongly limits the importance of this ambiguity in the dense
controls. With the selected conduction prescription, removing radiative heat
transport entirely increases their combined opacity by at most 0.0002651%.
Near the core, the step-cutoff normalization changes the combined opacity by
about 0.7421%; the collisionless refractive-index diagnostic changes it by
about 2.700%. These four fixed-state comparisons do not replace the actual
profile calculation or establish a bound for the whole added table domain.
[Core comparison](results/tops_core_classical_cutoff_v1.json),
[dense comparison](results/tops_dense_classical_cutoff_v1.json).

## Interpolation with conduction included

Across the dense opacity source nodes and independent composition/density
queries, the largest combined-opacity interpolation difference is 0.07885%.
For material temperatures from 1 MK to 20 MK it is 0.03639%, compared with a
radiative-only difference of 0.7176%. These comparisons include the selected
conduction prescription at helium-3 fractions 0 and 0.12. Conduction therefore
reduces the effect of the radiative interpolation errors substantially in these
tested states. Further density refinement alone would have limited benefit.

This does not remove the plasma-normalization question. In some of the tested
states, radiative transport still contributes enough that removing it entirely
would change the combined opacity by much more than the interpolation error.
The diagnostic leaves all stellar inputs unchanged.
[Combined transport comparison](results/tops_density_fine_transport_v1.json).

## Absorption, scattering and the refractive index

The powers of the refractive index in published Rosseland expressions depend
on the opacity definition. In [Iglesias & Rose (1996), equations 5 and
14](https://articles.adsabs.harvard.edu/pdf/1996ApJ...466L.115I), free-free
absorption contains an inverse-index factor, while the transport integral
contains the square of the index divided by the physical extinction. For
absorption with that factor, the integrand can therefore be written as either
`n²/(κ_abs/n)` or `n³/κ_abs`. These are the same expression.

[Faussurier, Blancard & Cossé (2015), section II E](https://doi.org/10.1103/PhysRevE.91.053102)
explicitly distinguishes atomic absorption computed at index one from physical
absorption divided by the index. It also gives the corresponding emissivity
and Planck-function factors. This supports the change of convention for
absorption; it does not justify applying the same factor to all scattering.

Scattering requires a separate treatment. Equations 15–16 of Iglesias & Rose
include both refractive factors and an electron structure factor whose momentum
argument depends on the index. Holding that structure factor fixed while
changing the explicit refractive factors is only a diagnostic. ATOMIC also
includes screening, degeneracy and multiple-collision corrections in its atomic
calculation ([Colgan et al. 2016, section 2](https://arxiv.org/abs/1601.01005)).
An added dispersion prescription must account for those existing corrections.

## Controls near the contracting core

Six additional X=0, Z=0.02 spectra sample temperatures of 13.06 and 15.96 MK
and source densities of 10000, 20000 and 50000 g/cm³. The temperature requests
use the native TOPS grid. Each state has 14900 spectral points, with separate
plasma-option requests whose monochromatic values agree exactly. Independent
Planck-mean checks differ by at most 0.02365%.
[Spectral checks](results/tops_contraction_spectral_means_v1.json).

At 13.06 MK and 10000 g/cm³, the reported Rosseland opacity is 11.14 cm²/g.
Continuous integration with full normalization gives 11.91 cm²/g for the
step cutoff and 13.73 cm²/g for the classical collisionless-index diagnostic.
With conduction included, these change the combined opacity by 0.5476% and
1.611%, respectively. The density is the source's atomic-mass density;
the stellar tables convert from baryonic mass density before querying it.
These fixed-state controls approximate the region of the current core, not
its exact composition, and do not measure a change in the evolutionary track.
[Continuous-cutoff comparison](results/tops_contraction_classical_cutoff_v1.json).

The absorption/scattering comparison integrates the components separately.
Across these six states, treating scattering as unchanged or proportional to
`n`, while retaining absorption proportional to `1/n`, changes the combined
opacity by at most 0.008579% relative to applying `1/n` to both components.
The electron structure factor is held fixed in these comparisons. Omitting
scattering entirely changes the combined opacity by up to 0.3330%; this is a
sensitivity test, not an adopted opacity. The small differences between the
tested scattering factors do not establish an error bound for untested
collective or collisional effects.
[Component comparison](results/tops_contraction_refractive_conventions_v1.json).

The quadrature uses the actual frequency intervals, tests two integration
orders, and checks the algebraic equivalence of the absorption conventions.
The same calculation was applied to the
[lower-density controls](results/tops_core_refractive_conventions_v1.json) and
[cooler dense controls](results/tops_dense_refractive_conventions_v1.json).
The existing 0.5% radiative interpolation criterion remains in force.

## Electron dispersion and collision damping

The finite-temperature electron calculation now evaluates the density and
plasma-frequency integrals of
[Braaten & Segel (1993), equations 1, 4 and 11](https://arxiv.org/abs/hep-ph/9302213),
then solves their transverse dispersion equation 18. The controls recover
the zero-temperature Fermi-gas and nonrelativistic limits and compare two
spectral quadrature orders. Electron-positron pairs are negligible in the
restricted temperature range tested here. Atomic absorption and the chosen
scattering convention are held fixed.

Across the six 13.06–15.96 MK controls, this changes the combined opacity by
at most 0.01615% relative to the classical collisionless calculation. The
radiative-only change reaches 2.197%. The lower-density core controls give a
maximum combined change of 0.01163%. In the cooler dense controls the
radiative-only change is much larger, but conduction dominates so strongly
that the combined difference is below the reported floating-point precision.
These results support a small transport effect from electron relativity in
the tested hot region; they do not constrain collision damping.
[Hot controls](results/tops_contraction_electron_dispersion_v1.json),
[lower-density controls](results/tops_core_electron_dispersion_v1.json),
[cooler dense controls](results/tops_dense_electron_dispersion_v1.json).

There is a separate difficulty in reconstructing the dielectric response
directly from the returned absorption. Interpreting the index-one spectrum
as `sigma_1 = c*rho*kappa_abs/(4*pi)`, its integral over the supplied
frequencies contains only 10.99–14.25% of the classical free-electron
conductivity sum. Endpoint power-law extrapolations are recorded as
diagnostics, not as physical estimates of missing response. The absorption
also includes bound-electron transitions. Consequently, the supplied spectrum
alone does not establish a complete conductivity for a Kramers–Kronig
reconstruction. Constant, power-law and Drude controls verify the integration.
[Spectral-weight calculation](results/tops_contraction_conductivity_weight_v1.json).

[Shaffer et al. (2017), sections II B and III A](https://doi.org/10.1016/j.hedp.2017.02.008)
identify a conductivity-sum problem in the ATOMIC free-free model. Their
comparison replaces its frequency-dependent collision parameter with a
constant chosen to satisfy that sum and finds improved agreement with
independent dense-deuterium calculations. This is a useful route to test,
not a correction already validated for Ember's mixture. The parameter must
replace the existing multiple-collision treatment; multiplying the already
corrected spectrum by another suppression factor would count it twice.

The underlying prescription is explicit in
[Iglesias (2010), equations 3.1–3.2](https://doi.org/10.1016/j.hedp.2010.01.004):
the collision frequency is estimated before the stimulated-emission factor is
applied to absorption. Recovering that frequency from a returned spectrum
therefore requires keeping those operations distinct. Pure-helium source
controls can isolate this issue from the mixture's bound transitions before
constructing a corrected dense-opacity table.

## A continuous conductivity model in the hot core regime

A separate calculation replaces the low-frequency absorption by a continuous
Drude form, retaining the measured spectrum above the join and satisfying the
electronic conductivity sum. The real dielectric response follows from its
Kramers–Kronig integral. Moving the join from half the classical plasma
frequency to that frequency tests the dependence on the chosen continuation.
This construction does not recover a unique undamped atomic spectrum, and it
does not apply a second damping factor to the returned absorption.

For six pure-helium states at 13.06–15.96 MK and source densities from
10000 to 50000 g/cm³, the largest radiative-opacity change relative to the
classical collisionless component calculation is 0.1379%. With conduction,
the largest change is 0.003171%. The maximum numerical change under separate
frequency-integration and spectral refinements is 0.0005426%. Contributions
from frequencies with a negative real dielectric constant supply at most
0.003846% of the inverse Rosseland integral in these controls.
[Pure-helium calculation](results/tops_helium_causal_continuation_v2.json).

For the X=0, Z=0.02 mixture at the same six coordinates, the corresponding
maximum changes are 0.1526% in radiative opacity and 0.004016% in combined
opacity; numerical refinements change the result by at most 0.0004545%.
The conductivity sum counts bound and free electrons separately from the
free-electron density used in the collisionless comparison. Bound electrons
comprise at most 0.07172% of the electron count in these states. The conduction
comparison converts composition, density and opacity between the atomic and
baryonic mass conventions explicitly.
[Mixture calculation](results/tops_mixture_causal_continuation_v1.json),
[composition controls](results/conduction_explicit_composition_control_v1.json).

These results support a small collision-treatment sensitivity in the tested
hot region. They do not establish the opacity of cooler, partially ionized
or much denser material. The next calculation constructs continuous spectral
means and checks interpolation across the hot contracting core's density
range. It reuses completed spectra and computes only missing states. The
0.5% radiative interpolation criterion remains unchanged; no new opacity
family has been selected for stellar evolution.

TOPS permits at most six temperature-density states in a monochromatic
request, and requires tabulated temperatures. Its published list includes
1.25 keV. A server error from a request at that temperature is therefore not,
by itself, evidence that the temperature is unsupported.
[Request limits](https://aphysics2.lanl.gov/),
[temperature list](https://aphysics2.lanl.gov/static/opacdocs/opactemps.html).

The first small table contains 15 continuously integrated states, including
nine new source calculations. All requested 1.25 keV states were returned.
Its deliberately coarse two-temperature, three-density log-bilinear
interpolation differs from the independent values by up to 3.459%, compared
with 4.170% for interpolation of the reported conditional means. The six
previous finite-temperature reference values are reproduced exactly. This
does not test Ember's Hermite interpolation; additional bracketing temperatures
and density checks are needed before selecting a table for evolution.
[Small spectral table](results/tops_contraction_spectral_pilot_v2.json).

The runtime calculation now uses separate single-composition tables with
Ember's actual density and temperature interpolation. The table values are
reproduced to floating-point precision, and finite-difference checks of both
derivatives agree to better than 0.000001% in the sampled interior points.
The five-density table gives a maximum independent density error of 0.8823%;
nine densities reduce it to 0.6558%. Adding three densities near the largest
errors gives a twelve-density table whose 33 independent comparisons differ
by at most 0.3766%, passing the unchanged 0.5% density criterion.
[Initial runtime comparison](results/tops_contraction_spectral_runtime_v1.json),
[nine-density comparison](results/tops_contraction_spectral_runtime_fine_v1.json),
[refined comparison](results/tops_contraction_spectral_runtime_adaptive_v1.json).

Temperature sampling remains a separate limitation. Omitting the 1.25 keV
row gives errors up to 1.059% at the refined density points. The full table
contains that row; the omission test doubles the temperature interval there.
It is therefore a test of a coarser table, and does not directly measure the
error between adjacent rows of the full table. Its failure must nevertheless
remain visible when assessing temperature accuracy. The source service lists
no additional temperatures between these adjacent rows. No complete opacity
family has been accepted or used to continue the star. All 97 spectral states
are retained, including independent checks and a few additional density states.

For source retrieval, the density-range input successfully returned the same
two states that failed through specific-density input. A separate temperature
control and a newly submitted repeat of a known calculation also succeeded.
The cause of the server errors is not established. Subsequent source groups
use the verified density-range format, with at most six states per request.
This changes the request representation, not the requested physical states.

## Reproduction and remaining work

`scripts/audit_tops_spectral_means.py` checks the source receipts, integrates
the spectra interval by interval and compares two quadrature orders. Constant
and power-law opacity controls verify its normalization independently.
`scripts/audit_profile_plasma_normalization.py` re-evaluates the saved profile's
opacity and conduction with its selected physical tables.

The records are [dense spectra](results/tops_dense_spectral_means_v1.json),
[core spectra](results/tops_core_spectral_means_v1.json),
[density scan](results/tops_density_structure_v1.json) and
[fixed stellar profile](results/plasma_normalization_profile_3848gyr_v1.json).
Raw requests and spectra remain local with recorded hashes.

Before selecting dense tables, the radiative transport prescription must
consistently combine the monochromatic opacity, plasma dispersion and spectral
normalization. Missing source coverage and substituted densities remain
excluded. The existing conduction calculation remains a separate transport
channel.

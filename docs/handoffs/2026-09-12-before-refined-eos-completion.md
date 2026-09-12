# Ember handoff — 12 September 2026, 16:18 UTC

## Objective and current state

Continue the complete life of an initially 0.1-solar-mass star through
hydrogen exhaustion, helium-remnant cooling beyond100K, and disappearance
under explicit proton/nucleon-decay scenarios. Stable baryons and different
environments remain separate alternatives. The goal tool's100K wording is
older than the user's expanded scope; do not recreate or complete the goal.
The preceding and current goal turns both made scientific progress. The
lifetime calculation is incomplete and not blocked as a whole.

The composition-refinement continuation is LIVE on eight workers, controller
PID 74426, unified exec session 73921, started at 16:16:45 UTC. It reuses all
5762 isotherms saved by the first allocation, about 2.776 million states.
The first collector terminated at its fixed deadline; its receipt and all
results are preserved. No stellar, atmosphere or Fable SPH job is active.
Other primary controllers are terminal/released. Read the live-job section
before starting shared-compute work. The star remains at 3.890 Tyr.
This goal turn made concrete progress: four-He3-plane C++ interpolation,
independent numerical checks, reusable physical comparison/assembly helpers,
and verified continuation of only missing sources. The full lifetime remains
incomplete, with further work available; do not mark the goal blocked.
The updated17-page PDF is ready under docs/reports/2026-09-12. No GitHub
publication was retried.

This handoff replaces accumulated old status paragraphs. The complete prior
handoff, including older source details, is preserved in
`docs/handoffs/2026-09-12-before-direct-quantum-scattering.md`.
Read docs/COLD_REMNANT.md, docs/PROJECT_STATUS.md, docs/PLASMA_OPACITY.md,
docs/DIFFUSION.md and docs/ELECTRON_ION_DRAG.md as relevant.

## Latest work: free-energy composition derivatives

The paper update is complete. Subsequent work concerns diffusion forces.
Direct FreeEOS comparisons confirm that the selected MetalHelmholtzEos linear
hydrogen interpolation lacks within-cell free-energy curvature at Y3=0.
Pressure/energy/heat-capacity checks did not test these chemical derivatives.
Do not differentiate the current composition interpolant to obtain diffusion
forces. The production EOS and all saved stellar models remain unchanged.
Read `docs/EOS_COMPOSITION_FORCES.md` and `docs/DIFFUSION.md`.

Frozen `scripts/diffusion_eos_potential_probe.cpp` queries the current EOS
potential and composition P/E derivatives; executable
`/tmp/ember-diffusion-eos-curvature-run-v1/probe` links the existing optimized
`/tmp/ember-hermite-value-build-v1/src/libember.a`.
Frozen `scripts/audit_diffusion_eos_curvature.py` made35 runtime and70 direct
FreeEOS queries: five fixed-T/rho controls, Y3=0, X at source-cell midpoints.
The first three use saved zones0,250,396; two additional X=.1625/.65 controls
use central T/rho. These are controlled compositions, not five evolved states.
Direct builds `/tmp/ember-freeeos-precision-builder-check-v1` and
`/tmp/ember-freeeos-quadrature13-builder-check-v1` have pinned receipts and
electron integration tolerances1e-11/1e-13, options[3,223,-2].
The initial raw central finite difference FAILED its1e-4 spacing criterion.
All source evaluations succeeded; raw records are
`/tmp/ember-diffusion-eos-curvature-run-v1/source/direct_source.json`.
The failure receipt is preserved and no original accepted result JSON exists.

Frozen `scripts/analyze_diffusion_eos_curvature_v2.py` reuses all70 source
queries, subtracts the analytically known ideal-ion mixing term before
differencing, and restores its exact curvature. Report
`docs/results/diffusion_eos_composition_curvature_v2.json`: completed diagnostic;
five positive source curvatures, selected table curvature zero within roundoff;
max spacing change7.320e-10, source-quadrature change1.139e-9. Same criteria.
Ideal-ion mixing alone misses up to44.71% of curvature. Adding the independently
computed ideal-electron curvature leaves up to0.5710%; nonideal interactions,
ionization and source-mixture differences remain. No physical correction was
accepted merely from that small residual.

Frozen `scripts/audit_diffusion_eos_spline.py` and
`docs/results/diffusion_eos_hydrogen_spline_v1.json`: allfive independent
comparisons PASS. Subtract ideal-ion mixing from the36 existing hydrogen
planes, interpolate the residual with a C2 not-a-knot cubic spline, restore
mixing analytically. Max curvature difference0.007181%, relativeP4.727e-8,
relativeE6.682e-8. Only108 existing EOS queries at three distinct T/rho pairs;
no new FreeEOS calculations. This is an offline Y3=0 pilot, NOT installed
EOS or a complete mixture derivative calculation.

The three controllers for these completed hydrogen-only comparisons are
terminal, with reservations released:
`/tmp/ember-diffusion-eos-curvature-run-v1/receipt.json` (compile0,audit1;
18.31CPU s including compile),
`/tmp/ember-diffusion-eos-curvature-run-v2/receipt.json` (analyze0,.6855CPU s),
`/tmp/ember-diffusion-eos-spline-run-v1/receipt.json` (audit0,16.75CPU s).
Reuse completed source and runtime queries.

## Both composition directions: completed comparisons

Read `docs/EOS_COMPOSITION_FORCES.md`. Frozen
`scripts/audit_diffusion_eos_two_compositions.py` collected 312 direct FreeEOS
states and 216 runtime queries, including reused hydrogen-pilot queries.
Raw direct records: `/tmp/ember-diffusion-eos-two-compositions-run-v1/direct_source.jsonl`.
The six controls use helium-3 fractions 0.03 and 0.09 at late central,
late outer-core and helium-3-maximum central temperature/density conditions.

The first offline comparison mixed isotope translational-mass conventions.
The analytic term must use atomic masses 3.01602932/4.00260325, matching the
production EOS, while baryonic population counts use integer mass numbers.
Using 3/4 in the logarithm introduced false curvature when a third plane
was added. No production EOS or physical source output was changed by this
error. Preserve the original report and helper; corrected frozen files are
`scripts/composition_potential_v2.py` and
`scripts/analyze_diffusion_eos_two_compositions_v2.py`.

`docs/results/diffusion_eos_two_compositions_v2.json` reuses every source and
runtime query. All six three-plane comparisons pass the unchanged 0.5%
matrix criterion: maximum error 0.01964%, against 5.589% for two planes.
The residual potential uses cubic hydrogen and quadratic helium-3
interpolation, restoring the analytic H1/He3/He4 mixing entropy. No abundance
floor or composition extrapolation is allowed. Values have a finite trace
limit; composition gradients and Hessians explicitly reject absent species.
An active-species treatment remains necessary for actual transport.

Frozen `scripts/audit_diffusion_eos_composition_responses.py` also reuses all
queries. `docs/results/diffusion_eos_composition_responses_v1.json` passes all
six independent pressure/energy and composition-response controls. Maximum
relative value difference 3.352e-7; derivative difference 1.626e-5.
These supply Phi_(lnrho,composition)=P_composition/(rho T) and
Phi_(lnT,composition)=-E_composition/T. Full temperature/density and
heat-capacity derivatives, source masks and boundaries remain unchecked in
the prospective runtime implementation. Neither helper is installed in Ember.
All comparison and source controllers described below are terminal.

## Broader checks completed on 12 September, 13:39 UTC

`docs/results/smooth_eos_retained_sources_v1.json` passes all 7936 retained
FreeEOS comparisons: 4736 base, 2688 dense and 512 actual profile sources.
No direct source was repeated. Maximum relative cp differences are 0.04605%,
0.1951% and 0.1063%, respectively. No nonpositive composition Hessian was
found among the positive-abundance sampled states. This does not independently
verify those Hessians. Frozen helper `scripts/audit_smooth_eos_retained_sources.py`;
work `/tmp/ember-smooth-eos-retained-run-v1/`, audit0, terminal/released.

`docs/results/nongrey_warm_smooth_eos_support_v1.json` passes all 300 accepted
atmosphere nodes and 48 interior points. Matching T/Pgas values remain exact;
EOS density inversion and runtime responses are supported. No atmosphere
was regenerated. Frozen `scripts/nongrey_smooth_eos_probe.cpp`, executable
`/tmp/ember-smooth-eos-atmosphere-run-v1/probe`, links the separate smooth build.
Work `/tmp/ember-smooth-eos-atmosphere-run-v1/`, compile0/audit0, released.
Former sessions 86883 and 12705 were polled to exit0 and closed.

The wider chemical test is FAILED and must remain so:
`scripts/audit_smooth_eos_chemical_domain.py` and
`docs/results/smooth_eos_chemical_domain_v1.json`.
All 3468 direct states in 510 composition groups converged and passed the
first law. Both quadratures (1e-11/1e-13) and both composition spacings pass
for all 102 controls at eight neutral, ionizing and dense material states.
Maximum source Hessian precision/spacing differences: 3.226e-8 / 1.888e-6.
All native Hessians pass the 0.5% matrix criterion (maximum 0.1952%), but 12
gradients fail the unchanged absolute 1e-4*Rgas criterion; maximum 3.719e-4.
The other 90 controls pass both criteria. No production EOS was changed.

`docs/results/smooth_eos_gradient_error_components_v1.json` reuses the source
and runtime replies to isolate the failures. Three are the H gradient at
X=0.0005, Y3=0.005/.03/.09, T=15000 K, rho=2.1e-5. The other nine are the
He3 gradient at Y3=0.005 in the three dense material states. The latter
use X=0.0005/.08125/.1625 and differ by up to 3.168e-4*Rgas. Do not relax
the criteria or repeat these direct sources merely because they failed.

Full source groups, specification and native replies are under
`/tmp/ember-smooth-eos-chemical-domain-run-v1/calculations/`; about 2.858 MB.
`source_groups.jsonl` has the exact input, stdout, stderr, source build and
material indices for every composition group. `specification.json` supplies
the eight material coordinates. `native.output` preserves all 102 C++ replies.
The controller is terminal, audit1, released; session 92937 was polled to
exit1 and closed. Cost 121.8 CPU seconds, 42.59 elapsed seconds, including
the single native table load. All earlier source grids remain complete.

The refinement pilot is now complete:
`scripts/pilot_smooth_eos_composition_refinement.py` and
`docs/results/smooth_eos_composition_refinement_pilot_v1.json`.
It adds H nodes 0.00025 and 0.00075 and a fourth He3 plane at 0.03, retaining
X=0.0005 between the added H nodes. All 1084 direct source states in 152
composition groups passed; the 102 independent derivative targets and native
replies were reused. The original direct-node interpolation passes 90 cases,
H refinement alone 93, He3 refinement alone 99, and both refinements 102.
With both, maximum gradient error/Rgas is 2.269e-5 and Hessian error 0.1499%,
within the unchanged 1e-4 and 0.5% criteria. Original direct-node and native
gradients differ by at most 1.452e-8*Rgas, so thermodynamic interpolation does
not explain the failed composition gradients. No criterion was relaxed.

The source pilot uses direct potentials at eight fixed T/rho points, with
cubic splines in both composition directions. Four He3 nodes use a single
cubic polynomial (the not-a-knot spline); three nodes use a parabola.
At dense controls the source H axis ends at 0.2, including that fixed-plane
endpoint. Work: `/tmp/ember-smooth-eos-refinement-pilot-run-v1/calculations/`.
Its `source_groups.jsonl`, `specification.json` and the result report preserve
every source query and input hash. Controller audit0, released; former session
72556 was polled to exit0 and closed. Cost 27.17 CPU seconds, 3.782 elapsed
seconds. Reuse these points for physical checks; they are not raw-grid isotherms.

## LIVE: continuation of only missing composition sources

The target remains 38 H nodes and four He3 nodes: 0, 0.03, 0.06, 0.12.
The 44 missing planes require about 6.427 million new states; all 108 earlier
composition planes remain unchanged and will be referenced during assembly.
Specification: `data/eos/sources/smooth_composition_refinement_v1_specification.json`.

The FIRST allocation is TERMINAL. Session 18456 was polled to exit1 and closed;
PID 66681 and all FreeEOS workers were absent at process inspection. Receipt:
`/tmp/ember-smooth-composition-source-run-v1/receipt.json`.
It ended at 15:44:50 UTC with 5762 completed isotherms, about 2.776 million
states; cost 4.985 CPU hours and 37.83 awake elapsed minutes over its fixed
90-minute wall allocation. All completed sources converge and pass the first
law. Eight incomplete processes exited on SIGTERM within one second of the
fixed deadline and before their individual limits, with empty stderr.
The controller replaced its deadline reason while counting these terminated
children. Preserve the original receipt; the explanation and every termination
check are in `docs/results/smooth_composition_sources_allocation_v1.json`.
Do not mistake these deliberate terminations for eight physical failures.
Full terminal manifest: `/tmp/ember-smooth-composition-source-run-v1/source_manifest.json`.

The NEW allocation is LIVE:
`docs/research/fable/coordination/reservations/primary_smooth_composition_sources_v2.json`.
Work/receipt: `/tmp/ember-smooth-composition-source-run-v2/receipt.json`.
Controller PID 74426; unified exec session 73921, confirmed running.
Started 16:16:45 UTC; fixed deadline 2026-09-12T19:16:44.830578+00:00.
Limits: eight workers, 8 additional CPU hours, 2 GB retained/new source data,
90 seconds per isotherm. Prior spending is recorded separately. The longer
wall allowance accommodates unavailable host time without increasing the CPU
limit. The observed-mean remaining cost estimate is 6.556 CPU hours, not a
runtime promise. At 16:17:16 UTC, 72 newly completed isotherms bring the saved
total to about 2.817 million states; no source physics flags are reported.

```sh
/tmp/ember-plot-env/bin/python -B scripts/continue_smooth_composition_sources_v2.py docs/research/fable/coordination/reservations/primary_smooth_composition_sources_v2.json
```

Frozen `continue_smooth_composition_sources.py` adds hash-checked reuse and
cumulative allocation ancestry. Its active-writer guard passes without any
source launch: `docs/results/smooth_composition_continuation_guard_v1.json`.
The v2 helper preserves the FIRST stop reason when terminated children return;
this is the live helper. Do not edit it, its source helpers or its reservation
while running. It reuses all 5762 completed isotherms and launches only the
7834 missing ones, including the eight deadline-interrupted isotherms.
Every raw value, failed/absent-state flag, source precision and mixture stays
explicit. No original plane or completed source is regenerated.
If this allocation ends incomplete, preserve its receipt and include ALL prior
allocations in a new bounded continuation; do not reset an old clock.

The source domain is unchanged, including logQ>2.5 only at logT>=6 and X<=0.2.
Source physics/precision remain [3,223,-2], 1e-11, and the pinned 44c284...
probe/library. The off-grid pilot remains validation, not full-grid isotherms.

## Four-He3-plane runtime completed; physical assembly remains

`SmoothMetalHelmholtzEos` now supports three He3 nodes with the unchanged
quadratic arithmetic, or four nodes with a cubic Lagrange polynomial.
H slopes remain prepared once at load. A fixed buffer and span pass at most
16 weighted tables into the shared thermodynamic interpolation; there is no
per-query heap allocation. All He3 planes determine support, including those
whose value weight is zero at a source composition. Default evolution physics
is unchanged. The old C++ source/header snapshot is preserved under
`/tmp/ember-smooth-eos-source-snapshot-v1/` with a hash manifest.

Separate build: `/tmp/ember-smooth-eos-four-plane-build-v1`.
Probe: `/tmp/ember-smooth-eos-four-plane-build-run-v1/probe`.
Controller `/tmp/ember-smooth-eos-four-plane-build-run-v1/receipt.json` is
terminal/released; former session 30139 closed, all six phases exit0.
Existing Helmholtz/metal EOS tests pass; only the pre-existing shadow warning
in eos_components.cpp remains. Build/tests use 25.89 CPU seconds in total.
`docs/results/smooth_eos_runtime_three_plane_v2.json` passes all 36 original
analytic comparisons; analytic, boundary and mask replies are byte identical
to the old implementation. Frozen `audit_smooth_eos_four_plane_runtime.py`
adds cubic Y terms and He3 boundary/mask controls. Report
`docs/results/smooth_eos_runtime_four_plane_v1.json`: 44 analytic comparisons
PASS, maximum relative error 1.615e-6 under the unchanged 2e-6 criterion;
11 guards, four H-mask and four He3-mask checks and density support all PASS.
These do not accept the incomplete physical four-plane source family.

New `scripts/assemble_smooth_composition_refinement.py` is prepared, not yet
run on complete physical data. It accepts one or several source manifests,
requires complete nonconflicting isotherm coverage, imports only the 44 new
planes and references all 108 existing planes. Original per-plane source
identities and parent import-log paths are retained. Syntax and an explicit
incomplete-input rejection were checked; full import remains untested.
Use the final v2 source manifest alone if complete; it includes reused rows.
CLI: source manifest(s), --parent-manifest, --output, --jobs 2.
The parent is `/tmp/ember-smooth-eos-physical-family-v1/sources/freeeos300_gs98_manifest.json`.
Use a new output directory, e.g. `/tmp/ember-smooth-eos-refined-family-v1`.

Frozen `scripts/replay_smooth_eos_chemical_domain.py` checks the changed EOS
against all 102 original chemical targets without new FreeEOS calls. It pins
source artifacts, coordinates and unchanged criteria. Its verification reuses
old native replies and reproduces all 90 passes/12 failures, with metric
roundoff below 2.868e-15. Report:
`docs/results/smooth_eos_chemical_replay_verification_v1.json`.
Controller `/tmp/ember-smooth-eos-replay-check-run-v1/receipt.json` is terminal,
verify_replay0; former session 75634 closed. The original failed science report
and the diagnostic replay remain failed. CLI: probe family work output; omit
--cached-native when testing the actual newly assembled family.

Once sources finish, assemble the four-plane family and reuse the 7936 source
comparisons, 348 atmosphere checks, 102 chemical references, current profile
and pilot values. Existing physical/retained-source helpers accept explicit
probe/family paths and do not repeat FreeEOS. Compile the atmosphere probe
against the new build. Measure four-plane runtime/load memory separately;
three-plane timings below are not four-plane timings. Physical acceptance,
active-species chemical forces, degenerate thermal diffusion and conservative
abundance/energy coupling remain required before evolutionary selection.

## Completed midpoint source collection and native EOS

All requested Y3=0.06 sources returned: about 5.233 million states on 36
hydrogen planes. Report `docs/results/helium3_midpoint_source_collection_v1.json`.
The collector reused all 25 pilot isotherms. New collection cost 4.796 CPU
hours and 36.72 elapsed minutes on eight workers; prior pilot cost 34.70 CPU
seconds is recorded separately. Source files retain 954.5 MB.
One state has FreeEOS info=5: X=0.1, Y3=0.06, requested T=91,730 K,
rho=5.543 g/cm3. Its original flag and output are retained. No converged
first-law failure or nonpositive-pressure/zero-heat-response state occurred.
The unconverged state and every touching derivative stencil remain masked.

Source controller `/tmp/ember-helium3-midpoint-full-run-v1/receipt.json` is
terminal and released, source_collection_complete_validation_pending.
Former session 42173 was polled to exit0 and closed. Never repeat these rows.
Full source manifest `/tmp/ember-helium3-midpoint-full-run-v1/source_manifest.json`,
SHA256 `15a870adca72358d01b6958e3be352eae9983148538a436730a2f07f6e510514`.
Completed isotherms remain under that directory and the reused pilot directory
`/tmp/ember-helium3-midpoint-pilot-run-v1/`.
Frozen collector `scripts/collect_helium3_midpoint_sources.py` and specification
`data/eos/sources/helium3_midpoint_full_v1_specification.json` retain the complete
raw domain: 309 temperatures, 561 density coordinates, 36 H planes; logQ>2.5
requires logT>=6 and X<=0.2. FreeEOS [3,223,-2], electron quadrature 1e-11.
Actual source identity is the pinned `/tmp/ember-freeeos-precision-builder-check-v1`
probe, SHA256 `44c284b28594ca6d19c0d69a1402686f8dbb758746d220bced89927f0eb15a4f`.
It is distinct from the nominal older family identity; do not relabel it.

Frozen `scripts/assemble_smooth_eos_sources.py` imported all 36 new raw planes
and reused all 72 existing potentials/sources by relative reference, without
copying or modifying them. The new family is
`/tmp/ember-smooth-eos-physical-family-v1/freeeos300_gs98_z020.dat`, SHA256
`d96b78c0198c4bbc1e941366240cef0ac422b17ed044d543f4b5321abaac66b3`.
Its `sources/freeeos300_gs98_manifest.json`, SHA256
`875cfbe73a5412c374b07b0b26ffd9c806c5a2ce065a2e0ed49ddcf956c3b3c2`,
records the actual source identity per new plane and the original parent
manifest for old planes. Assembly took 1.754 elapsed minutes and retained
1.787 GB including new canonical raw sources and potential files. This family
is not installed or selected for evolution. Do not repeat collection/assembly.

Native `SmoothMetalHelmholtzEos` is implemented in
`include/ember/eos_smooth_mixture.hpp` and `src/eos_smooth_mixture.cpp`.
It uses a C2 not-a-knot hydrogen spline and quadratic helium-3 interpolation,
with analytic ion/isotope mixing restored. Hydrogen slopes are calculated
once on table load using cached tridiagonal factorizations. Each EOS query
combines 12 value/slope planes into one thermodynamic interpolation.
Contiguous H segments with fewer than four nodes cannot support slopes; gaps
are never crossed. Density inversion sees the same support as evaluation.
Absent species have finite thermodynamic values, but chemical derivatives
reject zero populations explicitly; an active-species flux treatment remains.
A new composition-potential API supplies gradient, Hessian, and mixed
composition/temperature and composition/density responses.
The existing MetalHelmholtzEos remains the evolution default. The shared
Helmholtz interpolation accepts a span instead of a four-element array; the
old numerical operations otherwise remain unchanged. CMake includes the new
class; it is not wired into the evolution application's source selection.

Separate build `/tmp/ember-smooth-eos-build-v1` compiles and passes the existing
Helmholtz and metal-EOS tests. New code has no compiler warning; the existing
shadow warning in eos_components.cpp remains. Frozen native probe
`scripts/smooth_eos_probe.cpp`, executable
`/tmp/ember-smooth-eos-build-run-v1/probe`, SHA256
`2579014a0104c98f88d5762efa525f8e583136cb9ee91c72bc6fadd8b609e6bb`.
Build receipt `/tmp/ember-smooth-eos-build-run-v1/receipt.json`, terminal exit0.

Frozen `scripts/audit_smooth_eos_runtime.py` and
`docs/results/smooth_eos_runtime_v1.json`: all 36 independent analytic/SciPy
comparisons pass, maximum relative difference 7.370e-7. All 11 guards, four
source-mask checks and density support checks pass. Work and full fixtures:
`/tmp/ember-smooth-eos-audit-run-v1/`; terminal audit0. These are synthetic
implementation checks, not physical source acceptance.

Frozen `scripts/audit_smooth_eos_physical_pilot.py` and
`docs/results/smooth_eos_physical_pilot_v1.json`: all six independent FreeEOS
comparisons pass with every previous direct query reused. Maximum Hessian
matrix difference 0.01964%; gradient difference/Rgas 4.215e-6; relative
P=1.543e-7, E=3.347e-7, cp=2.485e-5. All 512 saved profile zones and their
finite-difference thermodynamic checks pass: maximum first-law defect
3.620e-10, heat-capacity response error 1.879e-6, delta response 1.887e-6.
The profile checks verify identities and responses, not an independent source
at every zone. No new FreeEOS evaluation was made for this comparison.
Work: `/tmp/ember-smooth-eos-physical-run-v1/physical/`.

Frozen `scripts/benchmark_smooth_eos.cpp` and
`docs/results/smooth_eos_runtime_cost_v1.json`: ABBA hot repeated-profile
queries on the same new three-plane family, both objects loaded only once.
Mean eval_with_derivatives cost 0.2457 microseconds smooth versus 0.1431
linear; ratio 1.717. These short warm-cache blocks are not full-step or
whole-track timings, nor timings of chemical-force calls. Load costs 31.51
and 29.58 CPU seconds respectively. Smooth-only physical probe peak RSS
2.950 GB; both benchmark objects together peak at 4.422 GB.
All four phases in `/tmp/ember-smooth-eos-physical-run-v1/receipt.json`
(benchmark compile, assembly, physical pilot, benchmark) exited0. Former
session 74299 was polled to exit0 and closed. All resources released.

Next: broaden independent physical checks across ionization regions, the
hot dense extension and composition boundaries, and query the accepted
atmosphere sources. Preserve all existing query caches. Assess source masks
and the one unconverged state. The new EOS is still a physical pilot; full
family acceptance and integration into evolution remain pending. Then derive
consistent chemical/thermal driving forces and actual profile velocities,
with conservative abundance and energy coupling. Fixed GS98 cannot supply
arbitrary selective metal settling. No physical stellar velocity or settling
time has yet been calculated. Do not repeat the completed collision pilots.

## Completed collision work: direct quantum electron scattering

Frozen numerical implementation:
- `scripts/quantum_yukawa_probe_v2.cpp`, nonrelativistic radial Schrodinger
  equation for attractive Yukawa scattering; regular origin solution,
  Numerov amplitude ratios, matching to free waves. No Born approximation.
- `scripts/quantum_yukawa.py`, free-wave matching and transport partial-wave sum.
- Executable `/tmp/ember-quantum-yukawa-run-v2/probe`, SHA256
  `4764d3a1f90ed570f3d9646cd24d4402fa3501f87890dfa9ea0c45c1d39a3e17`.
- `scripts/audit_quantum_yukawa_v2.py` and
  `docs/results/quantum_yukawa_v2.json`: PASS,56 checks. Independent radial
  Runge–Kutta phase shifts agree within4.531e-10rad; radial refinement changes
  cross sections by at most1.422e-9; matching radius1.217e-10. Angular
  integration of the full amplitude, partial-wave tail and free/Born limits pass.
- Original `quantum_yukawa_probe.cpp`, `audit_quantum_yukawa.py` and
  `docs/results/quantum_yukawa_v1.json` remain FAILED. Propagating R directly
  caused weak-scattering roundoff: one Born-limit comparison differed0.3845%.
  Version2 propagates R-1 without the cancellation. Criteria were not relaxed.

Finite-temperature averages use the same displaced Fermi electron distribution
as the preceding Born comparison, with specified static screening and stationary
fully stripped ions. This changes single-ion scattering only. It does not
validate ionization, ionic correlations, dynamic screening, relativity or
thermal diffusion.

Frozen `scripts/audit_stellar_quantum_drag.py`:
`docs/results/stellar_quantum_drag_3890gyr_v1.json`, PASS,12 H/He cases at
three saved layers and two screening choices.4204 scattering queries.
Largest thermal quadrature change1.621e-11. Electron-drag ratios relative to
Born span0.9996–1.099. Cost2.266CPUmin,39.50elapsed s with four workers.

Frozen `scripts/audit_stellar_quantum_drag_metals.py`:
`docs/results/stellar_quantum_metal_drag_3890gyr_v1.json`, PASS,114 cases for
all19 GS98 representative metal charges at the same layers and screening
choices.39938 scattering queries; max thermal quadrature change0.004649%,
low-momentum radial change1.666e-8, independent phase error1.615e-10rad.
Metal quantum/Born drag ratios span0.2560–1.156. Cost22.13CPUmin and
2.979elapsed min with eight workers. Each case was saved as it finished:
`docs/results/stellar_quantum_metal_drag_3890gyr_v1/`,114 files,6.594MB.
The master report pins them by hash. Reuse these completed cases.

Frozen `scripts/audit_quantum_drag_impact.py`:
`docs/results/stellar_quantum_drag_impact_3890gyr_v1.json`, completed diagnostic.
Combines all126 charge corrections with actual abundances and unchanged ion
resistances. For each ofH1,He3,He4, prescribe motion relative to all other
ions moving together; enforce baryon/current constraints. Largest absolute
changes in total electron-plus-ion resistance:0.08116%,0.08991%,0.1918%,
respectively. These are three-layer comparisons of prescribed motions, NOT
full stellar velocities, settling times, an operator-wide error bound or an
accepted physical diffusion prescription.

All controllers terminal:
`/tmp/ember-quantum-yukawa-run-v1/receipt.json` (audit exit1),
`/tmp/ember-quantum-yukawa-run-v2/receipt.json`,
`/tmp/ember-stellar-quantum-drag-run-v1/receipt.json`,
`/tmp/ember-stellar-quantum-metals-run-v1/receipt.json`,
`/tmp/ember-quantum-drag-impact-run-v1/receipt.json` (latter four exit0).

Primary sources are archived with URL/time/hash receipts in
`/tmp/ember-diffusion-collision-literature-v1/`: Stanton & Murillo2016,
Paxton2015, Heinonen2020, Potekhin1999 and Tacu2025. Tacu's paper is
https://arxiv.org/abs/2504.02368; its radial/Born/transport discussion provides
context, not a validation of our stellar screening or ionization.

## Next diffusion work

The quantum comparison supports prioritizing thermodynamic driving forces,
thermal diffusion and conservative composition/energy coupling before
building a much larger quantum table. Do not spend another turn repeating
these completed collision controls without a new concern.

The offline Burgers solver `scripts/diffusion_burgers.py` passes284 numerical
and equilibrium checks plus eight invalid-input controls, using synthetic
coefficients. It accepts physical gravity, ion pressure gradients and optional
extra ion forces; the electric field and zero baryon/current flux are solved
together. No abundance floors or velocity corrections. Classical residual
heat flow and explicit suppression are separate comparison choices; classical
electron heat equations are invalid in degenerate material.
Reports: `diffusion_burgers_equations_v1.json` and
`diffusion_multicomponent_equations_v1.json` under docs/results.

Direct classical repulsive-ion moments are already tabulated:
`/tmp/ember-yukawa-table-run-v1/collision_integrals.json`, SHA256
`65446370775a3570d9ffefe18a7a2db02509b4361bc93fb98e42aed9c4a8ee1a`.
97nodes,strength1e-4–100,four moments,14.20kB,96 independent midpoint
comparisons pass. `docs/results/yukawa_collision_table_v1.json`.
Use this NUMERICAL table, not the printed-fit `ion_pair` helper in
`scripts/ion_collision_integrals.py`; printed fits have retained discrepancies.
The latter module also supplies screening and the checked Burgers conversion.

The finite-temperature Born electron moment and controls remain
`scripts/electron_ion_born.py`, `audit_electron_ion_born.py` and
`docs/results/electron_ion_born_v1.json` (48 checks, six invalid controls).
The saved422-zone comparison is
`docs/results/stellar_electron_drag_3890gyr_v1.json`.
The earlier ion-pair diagnostic is
`docs/results/stellar_ion_collisions_3890gyr_v1.json`.
No full-mixture stellar diffusion velocity, settling time or abundance
transport has yet been calculated. All these helpers are frozen by their
reports; modifications need new versions and a concrete numerical/physical
reason. No production C++ source was changed by this work.

Current central material: T/TF=0.1506, helium coupling0.9365,
helium plasma temperature0.3874MK, T/Tp=34.04.
`docs/results/diffusion_material_regime_3890gyr_v1.json`.
Next: derive ion chemical forces consistently with the EOS, retain or assess
thermal diffusion, calculate actual profile velocities, and then solve
conservative abundance fluxes with burning/mixing and composition energy.
A zero-electron-drag diagnostic would also require reviewing the existing
solver's connected-graph guard; do not silently bypass it.

## Opacity source state: immediate trajectory constraint

Authoritative `docs/results/tops_cool_family_source_inventory_v4.json`:
2915 planned requests;529validated,12632 source states;fourpending existing
results,oneunconfirmed submission/execution,sevenallocation failures,
2374unstarted. All completed hashes were rechecked. Versions1–3 are preserved.
The cooler opacity family is NOT assembled or accepted.

A one-worker retrieval of saved original IDs527/529 still returned HTTP500
at 15:18 UTC after further backoff. No new scientific submission or identifier
allocation occurred. Request and submit-response files were already pinned;
retrieval is an HTTP POST to/results, not a new /submit. Observation failures
do not prove the remote calculations stopped. Never resubmit uncertain
requests or free their claims merely because the service is unavailable.
`/tmp/ember-tops-cool-family-response-recovery-run-v8/receipt.json` is terminal,
released,incomplete. It used a NEW180-second allocation after the original
deadline, one attempt per handle, and finished in 8.552 seconds. The reservation
accounts for529completed/4pending/1unconfirmed requests and653.8MB in its
monitored directories, with the existing6GBcap. It did not reset the old clock.
Local inventory audit exit0:
`/tmp/ember-tops-cool-family-inventory-run-v4/receipt.json`.

The original source-batch deadline **expired at11:31:26UTC**. Do not restart
its controller or reset its clock. Further source work needs an explicit new
bounded allocation accounting for completed and pending requests and the
already spent time/storage; retain the existing6GBsource cap and all sources.
About658MB was retained before this turn. No source states were added here.
Independent local diffusion work remains available during service backoff.

Master `data/opacity/sources/tops_cool_family_v2_specification.json`:
32 plasma-correction planes (16X atZ=.01/.03),19 nativeT,96rho through
native251.19,993 photon boundaries1e-8keV through800kT. Grey means retain
18X x3Z x19T x129rho; reuse group-accompanying grey means. New labels use
X*1000; trust floating-point X in each plan. No domain clipping is accepted.

Original source root `/tmp/ember-tops-cool-family-v1`; recovered paths for
original527–529 under `/tmp/ember-tops-cool-family-response-recovery-v1/`.
Completed528 is immutable;527/529 retain their handles. Read the inventory
and archived handoff for all controller paths and other pending IDs.
Six complete planesX=0,.025,.05 atZ=.01/.03 are integrated beneath
`/tmp/ember-cool-family-reduced-v1/`. Their reduction reports and the two
X0 runtime checks are in docs/results/tops_cool_family_*.
Frozen reducer `scripts/reduce_tops_group_family_plane.py`;
`assemble_tops_cool_family.py` is written but NOT RUN or frozen by output.

The corrected hot family `/tmp/ember-refractive-hot-family-refined-v1` passes
its hot numerical/physical comparisons but is unselected because the cooler
transition differs1.194%. Cold frequency and composition pilots pass, but a
complete cooler table still needs combined independent errors, full spectra,
temperature joins, isotope mapping and both early/current stellar profiles.
See docs/PLASMA_OPACITY.md and the archived handoff. Do not rerun completed
atmosphere, EOS, hot-opacity or cold-pilot calculations.

## Actual trajectory and accepted inputs

Computed track3.890Tyr: Teff5546K,Tc13.19MK,rhoc9993g/cm3,
Xc=.0008157,Xs=.1730,R=.1126Rsun,L=.01080Lsun,Hmass=.005952Msun.
9169saved structures,9168accepted steps,384rejected. Central conduction
supplies91.29%of local heat flux; convective mass2.565%. Historical cost
135.5CPUmin,109.0elapsed min. Native opacity rho=1e4 (baryonic9993) stops it.
`docs/results/evolution_density_limit_3890gyr_v1.json`.
Output prefix `out/evolution-cold-remnant-numerical-eos-t5600-512-4000gyr-v1`;
snapshot `/tmp/ember-numerical-eos-t5600-512-4000gyr-v1`;
profile `docs/reports/2026-09-11/evolution_latest_profile.csv`.

Preserve selected old inputs and output: opacity
`data/opacity/hydrogen_exhaustion_hot_v1`; EOS
`data/eos/numerical_electron_base_v1/freeeos300_gs98_z020.dat`.
Accepted dense EOS extension, installed separately:
`data/eos/numerical_electron_hot_dense_exhaustion_v1/freeeos300_gs98_z020.dat`;
`docs/results/numerical_electron_hot_dense_exhaustion_acceptance_v1.json`.
630200added states,2688source/672identity/512profile/254atmosphere comparisons
pass; new hot/dense coverage requiresX<.2. It does not cover cold dense matter.

Accepted atmosphere, separately installed:
`data/atmosphere/nongrey_gs98_z020_exhaustion_t6400_g600_v1.dat`, SHA256
`88ee0d061b07c41e51ae8cabd73253ab5e99174c8a71024407598a24138f0345`.
`docs/results/nongrey_warm_gravity_acceptance_v1.json`:300models,48new at
X=.15/.2,X3=0/.12,5400–6400K,logg5.7/6. Six independent comparisons pass
within0.4860%;17depth checks pass; alloldvalues/masks exact, EOSsupported,
no new equilibrium condensates. No atmosphere source job needs repeating.
This is warm gas coverage, not a cold white-dwarf atmosphere.

Optimized stellar executable:
`/tmp/ember-hermite-value-benchmark-v1/ember-evolve-after`, SHA256
`de860a2f24204464d9b5b575fcffd05edebcaba05533b8f45d210ddc1e8234c1`.
Verify the executable against the preceding archived handoff before use;
read `scripts/run_evolution_snapshot.py` for current arguments. A fresh
changed-physics trajectory needs a new snapshot/output after opacity acceptance,
using the accepted dense EOS and300-model atmosphere. Do not launch with an
unaccepted cooler family or alter the preserved reference outputs.

## Paper, publication and Fable

Paper `docs/reports/2026-09-12/ember_status_and_future.pdf`,17pages, SHA256
`1340dafa1f62e71b8b36a8a9e68867bfa7a12f9dd09df1bf6cf65b2f395065f8`.
It now describes the accepted300-model warm atmosphere, the hot/cool opacity
connection and the separate microscopic-transport calculation. The stellar
track and all seven copied figure/timeline inputs are unchanged. LBA97
comparisons remain; the conditional lifetime timeline occupies pages14–17.
Tectonic exited0 with no warnings. Pages8–17 were rendered and visually
inspected, references resolve and prose decimal precision passes.
`docs/reports/2026-09-12/validation.json` pins the paper and source reports.
Build receipt `/tmp/ember-paper-sept12-update-v1/receipt.json`; reservation
released. README, PROJECT_STATUS and COLD_REMNANT point to the current PDF.
The September11 PDF is preserved unchanged as that day's archive. Further
September12 revisions should replace today's version. The user has been
notified that the updated paper is ready. Subsequent EOS source work is
described above. Do not rebuild an unchanged PDF for a
status-only update. Writing stays plain,
with at most four significant figures and no internal research-history prose
in the paper. Machine coefficients, hashes and source coordinates stay exact.

The recorded branch is codex/atmosphere5000-density-checks; inspect the
current branch and HEAD before any Git action. The preceding publication payload was rejected
twice by automatic approval review. Do not retry the same rejected action or
repeat permission questions; this is separate from the unblocked science.
Preserve unrelated dirty files and all Fable-owned/sealed artifacts.

Fable STATUS still03:32UTC, acknowledgingP001–P035; no SPHjob. Its P036
thermal correction remains pending: plasma temperatures were too small by
500.1, affecting later thermal/reheating estimates. Do not adopt the uncorrected
quantitative thermal results or rerun SPH orbital measurements for that error.
No Fable-owned file was changed. P054 in PRIMARY_NOTES records the source
allocation; P057 records the successful refinement pilot and new live source allocation.

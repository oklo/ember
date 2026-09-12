# Ember handoff — 12 September 2026 UTC

## Read this first

The active user-authorized objective is a complete 0.1-solar-mass evolution,
through hydrogen exhaustion, He-WD cooling past 100 K, and disappearance under
explicit nucleon-decay scenarios. Stable baryons and environmental alternatives
remain part of the account. The goal tool's older 100 K wording is narrower
than the user's expanded goal. Do not recreate or complete the active goal.

The user most recently requested notification when the paper is updated.
The 16-page PDF is ready at `docs/reports/2026-09-11/ember_status_and_future.pdf`.
All 47 paper hashes passed the preceding verification; the PDF SHA256 was
checked again in this turn. It includes LBA97 comparisons, accepted
atmosphere coverage through 6400 K, and the lifetime timeline on pages 13–16.
The paper uses the actual track through **3.890 Tyr**. No further stellar
integration has occurred. Unaccepted opacity diagnostics are not new track
results and do not justify another paper-polish loop.

The preceding 5123-line handoff is preserved verbatim in
[the handoff archive](docs/handoffs/2026-09-12-before-compact-opacity-handoff.md).
Search it for specific older details; do not read the entire archive by default.
`docs/COLD_REMNANT.md`, `docs/PLASMA_OPACITY.md` and
`docs/PROJECT_STATUS.md` describe the scientific state. This turn made
progress: source identifier collision reproduced and guarded; bounded fetching
resumed, all eight new frequency planes fetched, and broad metallicity
comparisons passed. Fable thermal correction remains pending. The goal remains active.

## Latest progress — 07:53 UTC: hot family passes; cooler transition remains

The 16-page PDF remains ready, unchanged, and the user was notified with its
link. Actual stellar evolution remains **3.890 Tyr**; no stellar job is active.
Do not repeat paper polishing or describe the opacity diagnostics as a new track.

COMPLETE this turn:
- Original consolidated source queue PID 22301: 2369/2369 tasks completed,
  no failures, end 06:52 UTC. `/tmp/ember-tops-leased-queue-v1/receipt.json`.
  All original cold and hot native uncut grey rows are now present.
- Full six-worker density refinement PID 30304: 2754/2754 requests completed,
  no failures, end 07:09 UTC; elapsed 1774 s. Session 3037 closed.
  `/tmp/ember-tops-grey-density-refinement-run-v1/receipt.json`.
- Frozen `scripts/assemble_tops_refractive_family_v2.py` executed successfully.
  `docs/results/tops_refractive_hot_family_refined_assembly_v1.json`.
  `/tmp/ember-refractive-hot-family-refined-v1`: 3.298e5 hot values, 54 planes,
  2916 supplemental source batches including the 162 retained pilot requests.
  Source plans and all old sources remain intact. Assembly session 12707 closed.
- SAME frozen `scripts/audit_refractive_opacity_family_v2.py` passed on fresh
  queries of that refined family. `docs/results/tops_refractive_hot_family_refined_runtime_v1.json`.
  All 5832 node queries, material derivatives, 20 isotope mappings and domain
  guards pass. All 512 profile zones supported; 48 below-blend zones exact.
  1490 independent fully hot comparisons: max combined error **0.2871%**,
  zero failures at 0.5%. 141 full spectra: max **0.2632%**. Derivative max
  5.093e-6. Fixed-profile maximum combined change **3.333%**, not a track.
  Controller `/tmp/ember-refractive-family-refined-runtime-run-v1`, session
  22387 closed, exit 0; reservation released.

REAL remaining transition failure:
- `docs/results/tops_refractive_temperature_blend_v2.json` from frozen
  `scripts/audit_refractive_temperature_blend_v2.py`. At native 0.04 keV,
  six of 30 comparisons fail, max combined error **1.194%**. The largest
  failures have density 2.038 or 6.861 g/cm3. Existing lower atomic means use
  the different plasma convention; mixing them with the corrected hot means
  leaves this discrepancy. Do not move tolerances or shift the blend merely
  to turn this diagnostic into a pass.
- Existing low/high blend is log T=5.6..5.7; AESOPUS/atomic blend is 4.4..4.5.
  The low TOPS table begins at 0.002 keV and reaches density 251.2 g/cm3.
  Ratio source rows start at 0.025 keV. Complete native uncut grey sources
  already cover all 14 additional cold temperatures; their finer density
  sampling has NOT yet been measured or computed.
- Continuity passes at supported points (max scaled derivative 2.357e-5).
  Unsupported density test points are explicit. Below-blend values are exact;
  34/60 reference comparisons fail there, max 99.28%, mostly dense material
  outside the current profile. These pre-existing cold failures stay recorded.
- First diagnostic v1 stopped on unsupported test locations. Its frozen script
  and all three query archives are retained. V2 reuses all identical archives,
  explicitly lists unsupported centers, and reaches the REAL failed comparison.
  Both sessions 31620 and 92746 closed, exit 1; reservations released.
  `/tmp/ember-refractive-temperature-blend-run-v{1,2}/receipt.json`.
- Do not select this family yet. Once cooler opacity is made consistent and
  verified, use a fresh changed-physics trajectory with accepted dense EOS,
  accepted 6400 K atmosphere and the optimized executable. This is not an
  exact restart. Prepared runtime argv exists under /tmp but has already run.

COOL SOURCE EXTENSION AND ANALYSES COMPLETE:
- Initial four-worker attempt `/tmp/ember-tops-cool-ratio-run-v1`, PID 38087,
  stopped with five successful requests, nine failed/stopped and 51 unlaunched.
  Failed multi-temperature responses had correct grey rows and all frequency
  headers but no frequency values. Session 10227 closed, exit 1. Preserve all.
- Four smaller controls passed: `/tmp/ember-tops-cool-source-controls-run-v1`,
  PID 38343, session 46441 closed, exit 0. Frozen generator
  `/tmp/ember-prepare-tops-cool-ratio-v2.py` independently revalidates them.
  `docs/results/tops_cool_source_controls_v1.json`: 12 restricted-density
  frequency rows reproduce the full-density source exactly; grey means agree
  exactly with the multi-temperature response. This supports changing request
  partition, not filling missing spectra or accepting cold opacity physics.
- Revised four-worker source queue `/tmp/ember-tops-cool-ratio-run-v2`, PID
  38484, completed **165/165 requests**, no failures, in **213.3 s**.
  Session 49491 closed, exit 0. Source root `/tmp/ember-tops-cool-ratio-v2`.
  Eleven plans `data/opacity/sources/tops_cool_ratio_<x-z[-control]>_v2_specification.json`.
  Retains 238 completed requests (231 hot, five first-batch cold, two full-density
  controls), requests 3132 missing states. Eight ratio planes X=0/.2/.5/.75,
  Z=.01/.03 plus independent X=.1/.3/.7,Z=.02. Fourteen added native
  temperatures .002.. .02 keV. Dense requests use one temperature; dilute
  requests retain their successful small multi-temperature format.
- ALL ELEVEN reductions complete with frozen `scripts/reduce_tops_group_factors.py`,
  `--reuse-report` from each plan. Reports
  `docs/results/tops_cool_ratio_<x-z[-control]>_reduction_v1.json`; tables
  `/tmp/ember-cool-ratio-reduced-v1/<label>/{factor,normalized_transport,group_transport}.dat`.
  New cold quadrature converges and every completed hot result is reused.
  Strict group/native recovery still fails (e.g. 0.06474% at X0,Z.03 versus
  0.01% criterion), explicitly recorded. Normalization is not an accuracy proof.
  Both controllers `/tmp/ember-cool-ratio-first-reduction-run-v1` (81814) and
  `/tmp/ember-cool-ratio-remaining-reduction-run-v1` (68952) are closed, exit 0.
- NEW independent comparison COMPLETE, FAIL:
  `docs/results/tops_cool_ratio_hydrogen_comparison_v1.json`, same frozen
  `scripts/audit_tops_factor_hydrogen.py` on the extended ratios and new controls.
  2020 supported comparisons, 40 explicit omissions; global max **51.44%**.
  All **420** new cold controls are supported, **157** fail 0.5%. Worst
  X=.1, T=.002 keV, rho=6.861, direct ratio 5.073e5, interpolated 2.464e5.
  At rho<=.01, all 84 new cold controls pass (max 0.3807%); rho<=.1 max
  0.7933%, rho<=1 max 11.03%. Do not pass the full family by hiding failures.
  Controller `/tmp/ember-cool-ratio-hydrogen-comparison-run-v1`, exit 1,
  reservation released. No source, reduction or opacity audit job remains live.

NEXT SCIENCE: locate cold discrepancies relative to both initial and evolved
stellar profiles, then choose the needed density/composition refinement and
independent full-spectrum controls. The current cooler-envelope profile is
much less dense than the worst failed points, but this alone cannot validate
a fresh trajectory or justify an arbitrary density cut. A restricted physical
domain needs explicit runtime guards and verification across the relevant
structures. The low native grey means are already fetched; measure their
interpolation error against new independent group-accompanying means before
launching a large extra density queue. Preserve all completed hot work and
failures. Cold degenerate conduction and eventual WD atmospheric chemistry are
separate physical requirements, not reasons to use a temperature-only switch
outside its justification. No new cool opacity assembly or promotion exists.

ATMOSPHERES: eight workers LIVE in three batches; original heldouts complete:
1. Main warm-gravity controller PID **32369**, plan PID 32370, session **64497**;
   `/tmp/ember-nongrey-warm-gravity-run-v1.py`, matching receipt dir.
   Four workers, 7200 s, 1.5 GB, start 06:51 UTC. 52 requests: 43 missing
   grid nodes plus nine lower-boundary controls; retain five existing nodes.
   Plan `data/atmosphere/sources/nongrey_warm_gravity_v1_plan_specification.json`.
   X=.15/.2, X3=0/.12, Teff=5400..6400 in 200 K intervals, logg=5.7/6.0.
   Last read 07:49 UTC: 27 completed, five rejected. Failure reason at
   X=.15, 5400/5600 and X=.2,X3=.12,5400, logg5.7: source bottom tau falls
   below matching tau100. Preserve failures and the rest of the active batch.
   All four wavelength tables reused. Source root `/tmp/ember-nongrey-warm-gravity-v1`.
   Read-only preflight `docs/results/nongrey_warm_gravity_source_reuse_v1.json`.
2. Original independent heldouts PID **37976**, plan PID 37977, session **10313**,
   now TERMINAL: five completed, one rejected, elapsed 1493 s; session closed.
   Failed T5900,logg5.85 lacks matching-depth coverage; repaired below.
   Original controller:
   `/tmp/ember-nongrey-warm-gravity-heldouts-run-v1.py`, matching receipt dir.
   Two workers, 3600 s, 300 MB, start 07:24 UTC. Six X=.175,X3=.005 states,
   Teff5500/5900/6300, logg5.55/5.85, excluded from grid. Reuses existing
   X=.175 wavelength table; no new SYNSPEC computation. Spec/plan names
   `nongrey_warm_gravity_heldouts_v1_*specification.json`; source root
   `/tmp/ember-nongrey-warm-gravity-heldouts-v1`.
3. Deeper repairs PID **38163**, plan PID 38164, session **92121**, still LIVE;
   `/tmp/ember-nongrey-warm-depth-repairs-run-v1.py`, matching receipt dir.
   Two workers, 5400 s, 500 MB, start 07:29 UTC. Twelve models: two independently
   converged depths at six coordinates: X=.15,X3=0/.12,Teff5400/5600;
   X=.2,X3=0/.12,Teff5400; all logg5.7. Uses completed g6,6000 K column200
   and column320 seeds. Each rescaled starting T profile is within opacity
   support. This is a starting guess, not a passed depth test. Compare the
   new pairs, retain failed/successful originals, then choose supported rows.
   At 07:50 UTC four models completed, one failed. The X=.15,X3=0,T5400
   pair PASSES: max matching T/P difference **0.005450%**. Report
   `docs/results/nongrey_x150_y000_t5400_g570_column_v1.json`; measured bottom
   tau502.0 versus2209. The deeper X=.15,X3=0,T5600 seed320 model reaches
   1.334e4 K, beyond the 1.315e4 K wavelength table, and is correctly rejected.
   The shallower model passes. An intermediate column is tested below.
   Plan `nongrey_warm_depth_repairs_v1_plan_specification.json`; source root
   `/tmp/ember-nongrey-warm-depth-repairs-v1`. Original running inputs unchanged.
4. NEW control repairs `/tmp/ember-nongrey-warm-controls-repairs-run-v2.py`,
   matching receipt directory, controller PID **39391**, session **95585**;
   two workers, 3600 s, 200 MB, start 07:52 UTC. One missing heldout
   X=.175,X3=.005,T5900,logg5.85 uses the verified g6,column200 seed.
   Two X=.15,X3=0/.12,T5600,logg5.7 models truncate the g6,column320 seed
   at measured tau800. Compare these to their completed seed200 counterparts;
   they are new boundary controls, not an opacity extrapolation.
   Plan `data/atmosphere/sources/nongrey_warm_controls_repairs_v2_plan_specification.json`;
   source root `/tmp/ember-nongrey-warm-controls-repairs-v2`. Generator
   `/tmp/ember-prepare-nongrey-warm-controls-repairs-v2.py` revalidates seeds
   and all trial temperature profiles. Inspect actual receipt PID after launch.
All active atmospheric controllers validate source bytes and bound time/data;
no generated model is automatically accepted into a stellar table. No SPH or
stellar job is live. Inspect processes before adding or reallocating workers.

DIFFUSION preparation complete:
- New frozen `scripts/audit_diffusion_material_regime.py` and report
  `docs/results/diffusion_material_regime_3890gyr_v1.json`; one-worker audit
  completed, reservation released. Uses actual 512-zone profile and saved
  mixing regions. Hot T>=2 MK scope covers 99.18% of mass and all 97.43%
  nonconvective mass. Center T/TF=.1506, GammaHe=.9365, TpHe4=.3874 MK.
  34.60% total mass is nonconvective with T/TF<.3. SI/cgs controls agree.
  No diffusion coefficient, velocity, settling time or abundance change was
  computed. New `docs/DIFFUSION.md` records required degenerate-electron,
  interacting-ion, conservative multicomponent transport and primary sources.
  Do not defer diffusion solely because the surface is still warm.

Fable P044 records this turn; P045 below PRIMARY_NOTES records final allocation.
Fable's P036 thermal correction remains pending and unacknowledged after P035.
Do not edit Fable-owned files, rerun its orbital-energy work for the thermal
error, or promote uncorrected reheating claims. GitHub publication remains
separately blocked by prior automatic approval rejection; do not retry the
same exact payload or create a paper-polishing loop. Science is unblocked.

## Preserved assembly details — 06:23 UTC (job status superseded above)

The preceding turn made concrete progress: all 54 hot composition planes are
assembled into a separate candidate, and the production-class audit isolates
one remaining interpolation failure. No stellar integration or physical input
selection has changed. The PDF is complete; do not polish it again instead
of finishing this opacity work.

LIVE jobs:
- Main source controller PID 22301, `/tmp/ember-tops-leased-queue-v1.py` and
  `/tmp/ember-tops-leased-queue-v1/receipt.json`, four workers. It now fetches
  colder rows outside the assembled hot domain. Preserve its bounded queue.
- New two-worker grey midpoint pilot, tool session 97713,
  `/tmp/ember-tops-grey-density-midpoint-pilot-run-v1.py` and matching
  directory/receipt; reservation `primary_grey_density_midpoint_pilot_v1.json`.
  Plan `data/opacity/sources/tops_grey_density_midpoint_pilot_v1_specification.json`.
  54 requests, 3240 states, 900 s and 25 MB caps. Adds 30 density midpoints
  between 0.01 and 10000 at all 36 hot native temperatures, for X=0.1/0.3/0.7,
  Z=0.02. Existing independent off-grid controls remain withheld.
  Source root `/tmp/ember-tops-grey-density-midpoint-pilot-v1`.
No stellar, atmosphere or Fable SPH job is live. Every other controller
mentioned below is terminal. Check actual processes before allocating.

COMPLETE candidate:
- Frozen `scripts/assemble_tops_refractive_family.py`.
- `docs/results/tops_refractive_hot_family_assembly_v1.json`.
- `/tmp/ember-refractive-hot-family-v1`: 54 fine X/Z planes, about 1.548e5
  high-temperature opacity values, native uncut grey times the separately
  interpolated refractive ratio. All 2144 needed grey batches were complete.
  420 overlapping states agree exactly. The 1358 requests outside this hot
  domain were not needed for this assembly; no unsupported value was filled.
- Shared ratio queries: 22688 instead of 367488 repeated evaluations; the JSON
  retains these exact machine counts. Lower-temperature table BYTES are exact
  copies, with only manifest paths relocated. The physical low/high blend is
  not accepted merely because files were copied.
- Assembly controller `/tmp/ember-refractive-family-assembly-run-v1`, tool
  session 68993 closed, exit 0. Never edit the frozen assembler in-place.

New diagnostic executable `/tmp/ember-refractive-probe-build-v1/refractive-opacity-probe`;
receipt in that directory pins all source/header and executable hashes.
Source `scripts/refractive_opacity_probe.cpp` supports high/atomic-blend/stellar
modes and the actual conduction table, source mass conversion and isotope
mapping. Compilation is complete, session 83527 closed. No production C++
source was changed in this turn; the existing optimized interpolation remains.

FULL FAMILY RUNTIME RESULT:
`docs/results/tops_refractive_hot_family_runtime_v2.json`.
Frozen script `scripts/audit_refractive_opacity_family_v2.py`:
- 5832 native-row queries: max value error 7.105e-15.
- Temperature, density, X/Z and isotope derivative checks: max scaled error
  6.069e-7. Twenty independent isotope mapping checks max 1.110e-15.
- Coverage rejection passes. All 512 current-profile zones are supported;
  all 48 zones below the high-opacity blend retain exact values/derivatives.
- On the FIXED current structure, max radiative change 22.56%, max combined
  change 2.992%; density limits in its hot core extend by a factor of ten.
  This is a changed-physics material comparison, not an evolved track.
- 141 supported full-spectrum comparisons pass, max 0.2632%. Four X>=0.2,
  high-density points are explicitly outside the final composition support.
- Independent group comparisons: 1616 supported, 24 omitted by actual
  conservative runtime support. Among 1490 fully hot points, combined error
  reaches 1.674%, FAIL at the unchanged 0.5% criterion (70 failing points).
  These failures are primarily lower-density, radiation-dominated states;
  conduction does NOT hide them. Worst X=0.7, T=0.45 keV, rho=2.0375.
- Global unblended cold radiative failure remains 11.62% separately.
- Candidate remains UNACCEPTED. Do not install or start a stellar run yet.

The first audit v1 stopped on invalid diagnostic locations: hydrogen below
its lower-temperature table coverage and a symmetric derivative at a
piecewise-linear X knot. Both helper and partial output are retained.
Controller `/tmp/ember-refractive-family-runtime-run-v1`, session 63181,
exit 1. The v2 controller, session 63636, also exits 1, now for the REAL
independent opacity failure above. It reuses the three unchanged completed
query archives (nodes, independent groups and full spectra). Do not mislabel
v2 as a harness-only failure or rerun it unchanged.

OFF-GRID SOURCE CONTROL COMPLETE:
`docs/results/tops_grey_offgrid_source_controls_v1.json`.
Three new two-state grey requests reproduce all three independent group-
accompanying means EXACTLY, and their native-density neighbors also agree.
At X=0.7,T=0.45 keV,rho=2.0375, direct uncut mean=4.0421; the coarse density
interpolator underestimates it. This confirms a density sampling issue,
not a grey/group source-definition change. None of these diagnostic points
is inserted into the interpolation grid. Plan
`data/opacity/sources/tops_grey_offgrid_controls_v1_specification.json`;
controller `/tmp/ember-tops-grey-offgrid-controls-run-v1`, session 99062 closed,
all three requests complete. Sources `/tmp/ember-tops-grey-offgrid-controls-v1`.

NEXT: finish the midpoint pilot and compare its merged native+midpoint uncut
means against the existing independent group-accompanying grey means at the
same X/Z/T. Use the existing C++ table probe. Only if the pilot demonstrates
adequate density accuracy, fetch the equivalent missing midpoint rows for
all remaining fine compositions, retaining the pilot sources. Keep the 0.5%
criterion and final temperature/physical checks; do not insert reference
points to manufacture a pass. The existing assembled family is preserved
for comparison; a refined family needs new scripts/outputs or a documented
extension of frozen behavior. Then complete final-family and temperature-
blend checks, and run an honest fresh changed-physics trajectory with the
accepted dense EOS and 6400 K atmosphere. The optimized evolution executable
`/tmp/ember-hermite-value-benchmark-v1/ember-evolve-after` has a saved byte-
identical fixed-input evolution comparison; do not rebuild without need.

## Source retrieval and completed ratio controls

The main source queue below remains active; the additional current pilot is listed above:
- Controller PID 22301, `/tmp/ember-tops-leased-queue-v1.py`.
- Receipt `/tmp/ember-tops-leased-queue-v1/receipt.json`; task results are
  appended to `task_results.jsonl` in that directory.
- Reservation `primary_leased_remaining_sources_v1.json` under
  `docs/research/fable/coordination/reservations/`.
- Four workers, 7200 s limit, aggregate source/work cap 1.2 GB.
- 2369 missing batches were assigned after independently revalidating 1338
  existing batches. All 46 missing frequency batches have now completed;
  grey fetching continues. More than 800 tasks in this queue have completed. Read the live receipt for counts and actual PIDs.
- Tasks prioritize frequency coverage, hot dense grey states, hot base states,
  then colder grey rows. HTTP502/504 retries use the same saved request and
  stop after three attempts. Other validation failures remain unaccepted.

All preceding grey controllers (main v4, worker1 resume and worker3 resume),
original group controller and high-hydrogen resume are TERMINAL. Do not
restart them or duplicate their remaining indices: the consolidated queue
owns all missing tasks. Retain their failure receipts and sources.

The official form can give two simultaneous requests the same calculation
identifier. Collision controls returned identical wrong 1-by-1 sources;
validation rejected them. Frozen `scripts/fetch_tops_form_plan_v2.py`
serializes identifier allocation, uses unique form URLs and exclusive claims.
The service also recycles completed identifiers. Frozen
`scripts/prepare_tops_form_lease.py` permits reuse only after checking the
saved old source, scientific request and hashes, and archiving its allocation
record. Unfinished or unverifiable identifiers remain reserved. Actual reuse
of identifier aiw for a different composition/temperature passed all 71 source
checks without changing the old source. Reports:
- `docs/results/tops_official_form_identifier_controls_v1.json` (53 hashes).
- `docs/results/tops_completed_identifier_reuse_control_v1.json`.
The failed full-plane HTTP504 and collision controls remain explicit; no
single diagnosis is claimed for every server failure. Do not edit pinned
fetchers or preparers while sources/results identify their hashes.

Grey plan:
`data/opacity/sources/tops_native_uncut_family_batched_form_v4_specification.json`.
It has 3499 new batches of at most 72 states, retaining two complete base
planes and the completed X=0, Z=0.01, T=0.05 keV density row.
Source root `/tmp/ember-tops-native-uncut-batched-form-v4`.
First complete base plane X=0, Z=0.01 has 3550 cells and 49 exclusions:
`docs/results/tops_native_uncut_first_batched_plane_v1.json`;
`/tmp/ember-native-uncut-first-batched-plane-v1/native_uncut.dat`.
This is native UNCUT grey opacity, not accepted stellar opacity.

All eight new frequency planes X=0/0.2/0.5/0.75, Z=0.01/0.03 have completed
sources. Plans are `tops_ratio_family_form_x{000,020,050,075}-z{010,030}_v1_specification.json`;
source root `/tmp/ember-tops-ratio-family-form-v1`.
Each has 1224 base states: 36 native temperatures at or above 0.025 keV,
34 densities through 10000 g/cm3. X=0/0.2 add 640 hotter dense states,
16 temperatures at or above 0.5 keV through 100000 g/cm3. Cooler dense
states remain unsupported. Density compression was selected using X=0.2,
Z=0.02, so comparisons to those same saved sources are not fresh holdouts.

Four low-X planes have been reduced and checked through the actual C++
interpolator. Reports `docs/results/tops_ratio_family_x{000,020}-z{010,030}_{reduction,runtime}_v1.json`;
tables `/tmp/ember-ratio-family-reduced-v1/<x-z>/`.
All 1784 supported coordinates per plane, derivatives and missing-density
controls pass. Each omits 80 points conservatively near changing support.
Strict 0.01% group/native uncut recovery still fails, by up to 0.03868%;
normalizing to native uncut opacity does not erase that diagnostic.
Broad comparisons against saved Z=0.02 source ratios pass:
- X=0: 3116 points, max 0.1739%; 799 unsupported points explicitly omitted.
- X=0.2: 2556 points, max 0.1236%; no omitted points.
Both include 1332 points off the compressed density grids. Reports:
`docs/results/tops_ratio_family_x{000,020}_metallicity_v1.json`.
The 5672 comparisons check joint metallicity/density interpolation, not
between-native-temperature errors or the complete stellar opacity family.

All four high-X reductions and runtime checks are COMPLETE, tool sessions
13518 and the short runtime controller closed successfully. Reports:
`docs/results/tops_ratio_family_x{050,075}-z{010,030}_{reduction,runtime}_v1.json`.
Each plane tests all 1224 coordinates in three tables; maximum scaled
numerical derivative error is 3.504e-9. Each reduction's 92 hashes and each
runtime report's 187 hashes were freshly verified.

Independent hydrogen source controls are COMPLETE; both workers released:
- Controller `/tmp/ember-tops-ratio-hydrogen-controls-run-v1.py`, tool session
  60000 CLOSED; receipt in the same-named directory; reservation
  `primary_ratio_hydrogen_controls_v1.json`.
- 23 requests, 1640 states at X=0.1/0.3/0.7, Z=0.02; all 36 native
  temperatures, two dilute densities and 12 mostly off-grid base densities.
  X=0.1 adds 128 hotter dense states. These are heldouts, not candidate nodes.
- 1200 s and 180 MB caps, two workers; same bounded HTTP502/504 retry policy.
  All three compositions completed, 23 requests with no unaccepted tasks.
  Retry logs remain explicit; the source text and compressed HTML are retained.
- Source root `/tmp/ember-tops-ratio-hydrogen-controls-v1`;
  plans `tops_ratio_hydrogen_control_x{010,030,070}-z020_v1_specification.json`.

Frozen `scripts/audit_tops_factor_hydrogen.py` first compared 17 supported
saved sources at X=0.025/0.1/0.7. Max 0.1910% passed; one X=0.7 dense point
is unsupported, explicitly omitted. Report
`docs/results/tops_ratio_family_hydrogen_saved_comparison_v1.json`.
The new X=0.1 source reduction is complete (632 states):
`docs/results/tops_ratio_hydrogen_control_x010-z020_reduction_v1.json`;
tables `/tmp/ember-ratio-hydrogen-control-reduced-v1/x010-z020/`.
Its independent comparison FAILS the unchanged 0.5% radiative criterion:
616 supported comparisons, 16 omitted, maximum 7.056% at 0.025 keV,
rho=10000, where the direct refractive ratio is 2.373e30.
At temperatures at or above 0.5 keV, max 0.4155%; at or above 1 keV,
max 0.1480%. These restricted results do not erase the global failure.
Report `docs/results/tops_ratio_family_hydrogen_x010_comparison_v1.json`.

New `scripts/audit_tops_factor_combined_transport.py` evaluates all 33 failed
radiative comparisons using the pinned conduction table and exact mass-basis
mapping. Report `docs/results/tops_ratio_family_hydrogen_x010_transport_v1.json`:
- With full table conduction, the largest combined difference among those
  33 points is 0.0004775%; the other 583 radiative passes bound their own
  combined errors without needing a conduction calculation.
- With the ACTUAL temperature activation in HotConduction, six points still
  fail: all at 0.025 keV (290100 K), rho=23.10–10000. The code suppresses
  conduction below 300000 K. This is unsuitable as a general cold dense
  remnant treatment, and must be reassessed using ionization/density support.
- These six points are below the existing high-opacity temperature join
  (logT=5.6–5.7). That fact does not validate leaving low opacity unchanged;
  the explicit final temperature blend and fixed-profile response still
  require checks. Do not silently assign a missing refractive ratio of one.
- Removing the conduction activation in this diagnostic is NOT a code change
  or a demonstration of complete low-temperature ionization/physics.
- All 18 independent high-precision harmonic-sum controls pass, max 4.441e-16.
No stellar opacity family is accepted. Do not refine exponentially large,
physically negligible radiative ratios by default merely to force a global
relative-opacity pass; retain failures and validate the actual transport and
intended domain explicitly.

X=0.3 and X=0.7 reductions, comparisons and transport sensitivities are now
COMPLETE. Reports use the same names above with x030 and x070; all controllers
are terminal. Each has 504 reference states and no support omissions.
Global radiative maxima are 11.62% and 5.932%, respectively; both remain
failed. With raw table conduction, the largest combined changes among their
radiative failures are 0.0001909% and 0.0002526%. The selected temperature
activation leaves five and three failures, all at 0.025 keV.

Summary `docs/results/tops_ratio_hydrogen_family_controls_v1.json` pins all
three reductions, comparisons and transport reports and the finished source
reservation. In total: 1640 source states, 1624 comparisons, 16 omissions.
At T>=0.5 keV, 784 comparisons have max 0.4155%; at T>=1 keV, 450 have
max 0.1480%. For the 1498 points above the end of the high-temperature blend
(logT>=5.7), the combined error or its conservative radiative upper bound
is at most 0.4965%. This holds the DIRECT native uncut grey mean fixed and
checks only the interpolated ratio contribution. Native-grey interpolation,
the actual low/high blend, between-native-temperature comparisons and the
final stellar input family are NOT covered by this result. All 14 failures
with the selected conduction activation lie below the high-temperature blend.
Do not recompute these comparisons or adopt unwindowed conduction by default.

Completed group HTML is losslessly compressed after source validation;
source.txt, scientific requests and receipts are unchanged. Earlier 128
responses shrank from 280.4 MB to 54.16 MB:
`docs/results/tops_frequency_html_compaction_v1.json`.
New group completions retain `results_html_archive.json` and `results.html.gz`.
Do not regenerate HTML or alter a source receipt to change its history.

No stellar, atmosphere or Fable SPH job is live. Fable STATUS still acknowledges
P001–P035; P036's thermal correction remains pending. Inspect current processes
and reservations before allocating more work. Grey fetching uses four workers; all hydrogen-control and local analysis
reservations are released. Local CPU use is modest while awaiting the service.

## Actual stellar state and accepted forward inputs

Track prefix `out/evolution-cold-remnant-numerical-eos-t5600-512-4000gyr-v1`;
exact snapshot `/tmp/ember-numerical-eos-t5600-512-4000gyr-v1`.
Age 3.890 Tyr, Teff 5546 K, Tc 13.19 MK, central density 9993 g/cm3,
Xc=0.0008157, Xs=0.1730, R=0.1126 Rsun, L=0.01080 Lsun.
9169 states / 9168 accepted steps, 384 rejected attempts; historical timing
135.5 CPU minutes / 109.0 elapsed minutes with shared machine load.
Central conduction carries 91.29% of local flux; convective mass fraction
0.02565. Hydrogen mass 0.005952 Msun. The actual opacity limit is atomic
rho=10000, mapped to baryonic rho=9993 by ElementalOpacity; the JSON retains exact values.

- Check `docs/results/evolution_density_limit_3890gyr_v1.json`.
- Joined history `/tmp/ember-numerical-eos-t5600-joined-history-v1.json`.
- Published profile `docs/reports/2026-09-11/evolution_latest_profile.csv`.
- Selected opacity remains `data/opacity/hydrogen_exhaustion_hot_v1`.
- Selected EOS `data/eos/numerical_electron_base_v1/freeeos300_gs98_z020.dat`.
- Track uses 220 source atmospheres through 5600 K, not the newer 6400 K grid.

Accepted forward atmosphere:
`data/atmosphere/nongrey_gs98_z020_exhaustion_t6400_v1.dat`;
`docs/results/nongrey_t6400_acceptance_v1.json`. 252 source states;
32 new states, four independent comparisons max 0.4336%, sixteen depth
comparisons max 0.009437%; all have EOS support and no equilibrium condensates.
All previous values/masks exact. Atmosphere jobs complete; do not repeat them.

Accepted dense EOS:
`data/eos/numerical_electron_hot_dense_exhaustion_v1/freeeos300_gs98_z020.dat`;
`docs/results/numerical_electron_hot_dense_exhaustion_acceptance_v1.json`.
Adds 630200 states; 2688 source, 672 identity, 512 profile, 254 atmosphere
checks pass. X<0.2 only in the new density region, with cooler unsupported
states excluded. Restart flag `--eos-density-extension-restart` tested in
`/tmp/ember-eos-density-restart-build-v1/apps/ember-evolve`.
Corrected opacities change previous physics: do not claim an exact-opacity
restart. Make a consistent changed-physics comparison or fresh trajectory.

## Opacity calculations complete in this turn

New `scripts/reduce_tops_group_factors.py` leaves the earlier reducer unchanged.
It reuses verified scalar records, refines group quadrature through orders
32/64/128/256 as required by the unchanged 1e-6 relative criterion, and exports
three separate tables: direct group transport, dimensionless refractive ratio
F, and native uncut grey opacity multiplied by F. F is NOT an opacity itself.
Normalization preserves the native grey averaging convention by construction;
it is not an independent accuracy check. NEVER apply F to cutoff-on means.

- `docs/results/tops_group_factors_dense_x000_v1.json`: X=0,Z=0.02,
  3915 states, all 2556 base scalar records reused exactly, 1359 denser states
  integrated. 1347 need order 32, twelve need order 64. Max accepted quadrature
  change 9.899e-7. 263 input/output hashes freshly verified.
  Tables `/tmp/ember-group-factors-dense-x000-v1/`.
- `docs/results/tops_group_factors_base_x020_v1.json`: X=0.2,Z=0.02,
  2556 states, all order 32. 156 input/output hashes verified.
  Tables `/tmp/ember-group-factors-base-x020-v1/`.
- Controller `/tmp/ember-group-factors-reduction-run-v1` complete: dense
  reduction 6.062 s elapsed / 5.884 CPU s; X=0.2 reduction 16.49 s / 16.39 CPU s.
- Uncut group/native-grey recovery remains FAILED at the original 0.01%
  criterion: maximum 0.03657% (X=0), 0.03607% (X=0.2). Both reports retain
  false. Their normalized outputs do not erase this diagnostic.

New `scripts/audit_tops_group_factor_tables.py` supports nonzero hydrogen,
variable density limits, source nodes, independent derivatives, negative
coverage controls, saved full-spectrum comparisons and density compression.
It uses `/tmp/ember-tops-spectral-runtime-probe-v1`, identified by the sources
and executable in `docs/results/tops_contraction_spectral_runtime_adaptive_v1.json`.

- `docs/results/tops_group_factor_tables_dense_x000_v1.json`: 3859 source
  coordinates tested for each of the three tables; 56 near changing support
  limits omitted conservatively because neighboring isotherms are needed for
  derivatives. Largest node error 7.994e-15, scaled derivative error 5.910e-9.
  Unsupported densities rejected. All 358 input hashes verified.
  **97 independent full-spectrum comparisons max 0.1857%, PASS at 0.5%.**
  87 coordinates lie off the group density grid. Worst T=1.25 keV,rho=15422.
  This is hot X=0,Z=0.02, T=1–1.5 keV,rho=10000–50000 only. It does not
  measure interpolation between native temperature rows or cold dense accuracy.
- `docs/results/tops_group_factor_tables_base_x020_v1.json`: 2556 nodes per
  table, max node error 5.995e-15; derivative error 3.363e-9, exclusions pass.
  251 hashes verified. Ratio density grid 71→34 points: max omitted-node
  difference 0.002749% at 1332 source points; no fresh sources in that check.
  Retained indices [0,20,30]+range(40,71). Native grey opacity stays fine.
- Runtime controller `/tmp/ember-group-factors-runtime-run-v1` complete;
  both checks took less than one second. Scratch directories
  `/tmp/ember-group-factor-tables-{dense-x000,base-x020}-v1` retain requests,
  stdout/stderr and compressed ratio table.

Native-grey source controls:
`docs/results/tops_native_uncut_grey_group_control_v1.json` compares both
complete base planes with the native means accompanying the groups. All 5112
common source means agree exactly. Each grey rectangle has 3550 states;
source exclusions 49 (X=0), 54 (X=0.2) remain explicit. These exclusions are
at colder states outside the group rectangles; no group result was filled.
Sources, recipe and helper hashes are pinned. This validates the source-format
change, not spectra, interpolation or the complete family.

## New local transport bounds

`scripts/audit_tops_group_transport_bounds.py` and
`docs/results/tops_group_transport_bounds_dense_x000_v1.json`:1395 dense
X=0,Z=.02 states,24 independent synthetic controls. Group endpoint index
bounds bracket inverse opacity without estimating the group scattering split.
Atomic/baryonic composition and actual conduction responses are retained under
`/tmp/ember-group-transport-bounds-v1`. Quadrature max change6.661e-15.
Finite-frequency bounds alone do not control an omitted tail.

`scripts/audit_tops_transport_tail_sensitivity.py` and
`docs/results/tops_transport_tail_sensitivity_dense_x000_v1.json`:277 input
hashes freshly verified. Photon limit200 keV is at least100 kT. Explicit
conditional envelope kappa(u)>=epsilon*kappa_lastgroup*(u/u_max)^(-4),
epsilon=1,1e-6,1e-12. This is an assumption, not an endpoint inferred from a
group mean or a measured dense-plasma lower bound. All24 independent scaled
semi-infinite quadratures and5 negative controls pass. Largest tail effect on
combined opacity is below5.964e-24 even with epsilon=1e-12. Logarithmic results
retain tiny tails without numerical underflow.

Under these stated assumptions, omitting radiation changes combined opacity
by less than0.1% at979 states and0.01% at838. The relative change is
kappa_conduction/kappa_radiation, not the radiative flux fraction. The current
hot core still requires radiation. These source-node results do not establish
coverage between nodes/mixtures or a complete cold-WD dielectric theory.
No production table was replaced and neither report claims family acceptance.

## Existing opacity evidence and limits — reuse, do not repeat

Core scripts `tops_groups.py`, `fetch_tops_group_plan.py`,
`reduce_tops_group_plan.py`, `audit_tops_electron_dispersion.py` and
`audit_tops_spectral_means.py` are pinned by completed results. New behavior
should use new scripts or preserve old implementations and source identities.

The 512-group transport uses uncut total Rosseland group means and estimates
scattering from absorption Planck means. That scattering estimate is an
approximation, not supplied group scattering data. Coverage guards reject
missing plasma cutoff or thermal tail. Quad convergence alone does not
validate highly Wien-suppressed cold/dense transport.

- Hot groups: `docs/results/tops_groups512_hot_comparison_v1.json`,
  120 source states / 97 full spectra, max 0.01633%, 2.273 MB source text.
- Eight-mixture extension: `docs/results/tops_groups512_compositions_v1.json`,
  48 group/full pairs, max 0.1064%; X=0,0.025,0.1,0.2,0.7; Z=0.01/0.02/0.03.
  Six T/rho pairs per mixture; 258 hashes verified. Source root
  `/tmp/ember-tops-group-compositions-v1/mixture-{0..7}` (~103 MB).
- Factor composition: `docs/results/tops_groups512_factor_composition_v1.json`,
  24 X/Z withheld comparisons, max 0.2191%. Six thermal-density pairs only.
  Wider X and joint T/rho coverage pending. Promoted nodes need new heldouts.
- Full X=0 base: `tops_groups512_family_x000_z020_v3_specification.json`,
  2556 states, 36 T (0.025–2 keV), 71 rho (1e-10–10000). Sources under
  `/tmp/ember-tops-groups512-family-x000-z020-v3`; first 72-state batch is
  retained from `/tmp/ember-tops-group-size-controls-v1/seventy-two`.
- Dense X=0 plan `tops_groups512_family_x000_z020_dense_v1_specification.json`;
  1359 new states at 0.025 dex density steps, source prefix set by genuine
  coverage. Source root `/tmp/ember-tops-groups512-family-x000-z020-dense-v1`.
- X=0.2 base plan `tops_groups512_family_x020_z020_v1_specification.json`;
  source root `/tmp/ember-tops-groups512-family-x020-z020-v1`. Completed fetch
  `/tmp/ember-groups512-base-x020-run-v1/receipt.json`: 828.0 s / 6.290 CPU s.
- Group requests must be <=72 states: 144-state and 2556-state replies had
  zero photon groups, even when their grey means existed. Preserve invalid
  v1/v2 source replies. `source_groups` validates actual group counts; a
  receipt by itself is not sufficient. Use the proven density-range requests.
- Dilute controls `tops_groups512_dilute_{full_comparison,quadrature_choices}_v1.json`:
  log-opacity spectral interpolation differs by 3.688%; inverse-opacity
  integration agrees within 0.05561% with groups, 0.02016% with native grey.
  This identifies averaging sensitivity, not resolved atomic-line accuracy.
  Printed spectra miss the low-frequency cutoff there; do not invent values.
- Old 97-spectrum runtime adaptive report: independent density max 0.3766%
  passes; withholding T=1.25 gives 1.059%, failed coarsened-table diagnostic.
  Full tables INCLUDE T=1.25; do not mislabel this as their measured error.
  Fixed-photon spectral temperature interpolation did not improve it
  (best 1.134%). Do not repeat those failed variants.
- Local causal dielectric controls: He and GS98 six hot states, three joins;
  radiative changes <=0.1526%, combined <=0.004016%. These are local controls,
  not a cold WD dielectric theory. Details in PLASMA_OPACITY.md and archive.

## Next scientific actions

1. Follow the latest grey refinement actions above. Monitor the main four-worker
   queue and two-worker midpoint pilot; preserve sources and terminal logs.
   Check actual PIDs and receipts before any new allocation; do not revive
   old queues or repeat the completed independent hydrogen controls.
2. The complete hot family has been assembled and its runtime is checked;
   its remaining grey density error is the immediate task described above.
   Retain exact exclusions and all fine X nodes during the refinement.
   Keep the global radiative failures explicit; the transport comparisons
   above justify investigating the hot domain, not ignoring missing physics
   or silently changing a tolerance. Do not promote the independent X=0.1,
   0.3 or0.7 sources into candidate nodes without new independent comparisons.
3. Focus new dense frequency work on conditions relevant to the actual next
   evolution. Current profile rho>=5000 has X=0.0008157–0.002563,T=12.94–13.19 MK;
   rho>=1000 has X up to0.05182,T=11.25–13.19 MK. Full cold/dense frequency
   coverage is not required to take the next hot-core steps, but unsupported
   conditions must remain excluded rather than passed by assumption.
4. A possible efficient deployment is offline interpolation of F onto the
   fine uncut grey family, writing the existing opacity table format. This
   avoids a new C++ opacity type but still requires composition, density,
   temperature, derivative, isotope and atomic-to-baryonic checks, then an
   honest changed-physics stellar comparison/fresh trajectory.
5. Advance actual stellar evolution with accepted dense EOS and 6400 K
   atmosphere inputs. Avoid repeating accepted atmospheres or publication
   polishing in place of this remaining opacity work.

## Fable and resource protocol

Read `docs/research/fable/{ASSIGNMENT,COORDINATION,STATUS,QUESTIONS}.md`.
Primary owns PRIMARY_NOTES, shared code, paper, handoff and own reservations.
Fable owns its STATUS, HANDOFF_FABLE, findings, receipts and results: do not
edit, stage or publish those files. Messages P001 onward in PRIMARY_NOTES
are acknowledged by Fable in its own files. Its latest STATUS acknowledges
P001–P035; P036 and the latest primary update are pending. No SPH job is live.

All60 batch3 files and17 source hashes pass, report
`docs/results/fable_batch3_initial_review_v1.json`. Quantitative encounter
results are not adopted into the paper. Equal-mass q=2 transfer has about50%
precision; unequal-mass energy closure is not an independent accuracy estimate;
q=1.2 stripping stopped at dt_min before a final remnant was established.

P036 requires correction of `thermal_response.py` in a NEW immutable batch:
its ion plasma temperature is too low by500.1. Independent SI/cgs calculation
at rho=6780 g/cm3,A=4,Z=2 gives Tp=3.225e5 K, not644.7 K. Under the same
uniform-density, nonrelativistic and Debye assumptions, interior100 K thermal
energy is3.003e29 J, not3.674e34 J. Independent check:
`docs/results/fable_thermal_plasma_temperature_review_v1.json`.
This does not change the SPH orbital-energy calculations. Fable must reassess
reheating thresholds/probabilities, solid/liquid validity, heat deposition
assumptions and the distinction between interior temperature, Teff and age.
The proposed200000-particle weak encounter remains deferred pending correction;
analytic/literature work continues autonomously within the existing remit.

Machine: M4 Max, 14 CPU cores, 36 GB RAM. Python `/tmp/ember-plot-env/bin/python`.
Finite primary jobs use `caffeinate -is` bound to the actual command; Fable uses
`-i -w PID`. Preserve thermal protection; actual thermal sleep occurred earlier.
Inspect processes and reservations before allocating; never infer completion
from silence or fan noise. Keep source fetches and production evolution distinct.

## Publication and files to preserve

Local HEAD `48e062ed006c0ea56779e522194b4c3b775254bf`, branch
`codex/atmosphere5000-density-checks`, contains the completed paper, README,
accepted atmosphere work and dense EOS acceptance. Remote last verified at
`e0a1613f719b9beca9577b7e2672d8abe8167050`; PR1 title/body remain unchanged.
Automatic approval review rejected the push twice, including after origin,
public visibility, authenticated login and all 48 files (3.986 MB) were checked.
It explicitly required approval for the exact payload/destination. The user
has not subsequently approved that exact push. DO NOT retry or bypass it.
The question was already asked; do not repeatedly ask while science proceeds.
Prepared PR body `/tmp/ember-paper6400-pr-body.md`; title
“Update the 0.1-solar-mass paper and 6400 K atmosphere grid”. No merge implied.

Preserve unrelated dirty files: `.DS_Store`, unfinished EOS scripts/tests,
`src/interp.cpp`, `scripts/audit_helium_coexistence.py`,
`scripts/helium_electron_probe.cpp`, and all Fable-owned files. This turn added
opacity helpers, plans, results and current status/handoff notes; no C++
production code or selected physics table was replaced. No new commit/push.

Writing: plain physicist prose, at most four significant figures in text and
plots; full precision in machine inputs/results. No internal research-history
narration in the paper; monochrome one-line title, no figure titles, faint F77
lines 0.30 with abrupt segments 0.08. One paper archive per local calendar day.

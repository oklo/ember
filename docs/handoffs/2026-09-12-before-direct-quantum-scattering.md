# Ember handoff — 12 September 2026, 11:07 UTC

## Latest result: electron drag measured in specified comparison models

This update supersedes job status and next-action statements below. The
preceding handoff is preserved in
`docs/handoffs/2026-09-12-before-electron-ion-drag.md`.
The previous goal turn made progress; this turn also made progress by
implementing and checking a finite-temperature electron collision moment and
applying it to the saved star. The full lifetime goal remains incomplete and
unblocked as a whole. No new stellar trajectory has been calculated.

At11:06UTC there is no active stellar, atmosphere, opacity-source, diffusion
or Fable SPH process. All primary reservations are released. Every controller
and tool session from this work is terminal. The star remains3.890Tyr, and
the16-page PDF remains ready and unchanged. No GitHub publication was retried.

### New electron-ion calculation and numerical checks

Frozen `scripts/electron_ion_born.py` implements nonrelativistic Fermi electrons
scattering elastically from stationary point ions through a specified Yukawa
potential in the first Born approximation. The electron perturbation is a
small displaced Fermi distribution. The code integrates its momentum loss;
it is NOT a full kinetic solution or a general conductivity prescription.
No electron heat perturbation, ionic structure factor or dynamic screening.
The screening length is an external input. Repulsive classical-ion fits are
not used for electrons. Charge dependence scales exactly asZ² in this model.

Derivation and primary references: `docs/ELECTRON_ION_DRAG.md`.
The zero-temperature limit agrees with Potekhin et al.1999 equations7–8,
with nonrelativistic kinematics, S(q)=1 and the same screened potential.
Primary PDF and receipt:
`/tmp/ember-diffusion-collision-literature-v1/potekhin_1999.pdf`, SHA256
`6c87e1bfed6a02010446b9065f3bfe4aa7fd8f6919edfc0a546c81c2f5c60157`.
Public URL: https://www.ioffe.ru/astro/Stars/Paper/pbhy99.pdf .

Frozen `scripts/audit_electron_ion_born.py` produced
`docs/results/electron_ion_born_v1.json`: PASS,48 scientific comparisons plus
six invalid-input controls. Important independent comparisons:
- Direct angular integration of differential cross section: max1.048e-13.
- Finite displaced electron distribution, extrapolated to linear drift:
  max3.431e-14; this does not use the analytic occupation derivative.
- Classical analytic energy integral and Fermi number limits pass.
- Zero-temperature PBHY collision frequency:8.396e-9 atT/TF=1e-4,
  with the expected quadratic temperature correction.
- SI/cgs conversion and thermal-tail extension pass.
These are numerical checks of the stated approximate model, not bounds on
its physical accuracy. Controls used0.2954CPU s.

### Saved-structure drag comparisons

Frozen `scripts/audit_stellar_electron_drag.py` produced
`docs/results/stellar_electron_drag_3890gyr_v1.json`: completed diagnostic,
NOT accepted for stellar evolution.422zones above2MK,99.18%of mass.
For each ofH1,He3,He4, prescribe motion relative to all other ions moving
together. Enforce zero baryonic mass flux and electric current, then compare
electron and ion contributions to dissipated power. These are prescribed
relative motions, NOT stellar velocities, settling times or a general bound
on the full multicomponent operator. Every included ion is fully stripped;
19GS98 representative metal isotopes are retained.

Two electron screening choices are compared: the ion calculation's effective
static length and the electron pressure-response length alone. They are
sensitivities, not an upper/lower physical error bracket. Ion resistances
reuse the directly integrated numerical table recorded below.
- Central H1 electron/ion resistance:0.1243–0.1902%.
- Largest H1 ratio in nonconvective hot zones:1.879%; allhotzones:2.197%.
- Largest nonconvective He3/He4 ratios:1.691%/2.037%.
- Helium characteristic Born parameter:0.07891–0.4851; maximum for a
  metal:6.791. Born accuracy is not established throughout this domain.
- Maximum pF/(me c):0.1725; nonrelativistic kinematics is explicit.
- Complete profile diagnostic used2.343CPU s. One electron moment per
  state and screening choice, reused throughZ² for every charge.

Next diffusion work: assess exact quantum scattering for the H/He states
where the Born parameter is largest, and quantify metal and ion-correlation
contributions. Electron drag is small in these motions but cannot simply be
omitted everywhere at subpercent accuracy. Thermal diffusion, nonideal ion
chemical forces, actual full-mixture velocities and conservative abundance/
energy coupling remain required. No physical diffusion prescription has been
selected for stellar evolution. Do not repeat completed equation, ion-table
or Born-moment controls without a specific new concern.

Terminal receipts, both exit0:
`/tmp/ember-electron-ion-born-run-v1/receipt.json` and
`/tmp/ember-stellar-electron-drag-run-v1/receipt.json`.
The latter also contains the completed source-inventory audit.

### Opacity remains the immediate trajectory constraint

After35minutes of backoff, a one-worker retrieval of saved original IDs527
and529 still returned HTTP500 at10:52UTC. No /submit request was made.
The fetcher uses an HTTP POST to/results to retrieve a saved calculation;
older notes calling this GET were incorrect about the HTTP method. The
scientific distinction is retrieval of existing handles versus submitting
another calculation. Source request and submit-response hashes were pinned,
so the allocation helper returned locally without acquiring another ID.

`/tmp/ember-tops-cool-family-response-recovery-run-v3/receipt.json` is terminal,
released and incomplete. It preserves preceding error observations; the
source directories retain the new errors as additional files. Observation
failure does not show that the remote calculations stopped.

Authoritative inventory is now
`docs/results/tops_cool_family_source_inventory_v3.json`, which rechecks
completed hashes and includes this recovery. Counts unchanged:529validated,
12632source states,fourpending existing results,oneunconfirmed,sevenallocation
failures,2374unstarted. Versions1/2 are preserved. Do not resubmit uncertain
requests or redo the529completed ones. The original source-batch deadline
is about11:31UTC and its6GBcap remains; preserve those limits when resuming
that batch. Independent diffusion work remains available during backoff.

No corrected cooler opacity family has been assembled or accepted. The300-
model warm atmosphere and dense EOS extension are already accepted and must
be reused. Details of the existing source grid, selected old inputs and next
stellar launch remain below.

Fable STATUS remains03:32UTC, acknowledgingP001–P035; P036thermal correction
is pending. No Fable-owned or sealed file was changed. P050 records this
update in PRIMARY_NOTES. No new Fable task or scientific acceptance is implied.


## Most recent completed local work

No stellar, atmosphere, opacity-source, CPU-audit or Fable SPH process was
active at the 10:47 UTC inspection. All primary controllers are terminal and
reservations released. This work made scientific progress; the full lifetime
goal is neither complete nor blocked. The actual star remains at 3.890 Tyr.
The 16-page PDF is unchanged and ready. Do not rebuild an unchanged paper or
repeat completed controls. The preceding handoff is preserved in
`docs/handoffs/2026-09-12-before-physical-ion-collisions.md`.

### Physical ion collisions: numerical checks complete, stellar prescription incomplete

A small reusable numerical table now contains four classical repulsive-ion
collision integrals over strength 1e-4 through 100. Actual two-body scattering
is integrated directly; printed fits are retained for comparison only.
- Frozen `scripts/yukawa_scattering_control.py`: turning-radius quadrature
  with analytic Coulomb subtraction; independently checked by Cartesian orbits.
- Frozen `scripts/audit_yukawa_orbits.py`; report
  `docs/results/yukawa_orbit_controls_v1.json`: PASS, ten orbit controls,
  max angle difference 1.100e-10 radians; independent impact-parameter
  cross-section integration agrees within 5.597e-12.
- Frozen `scripts/yukawa_scattering_control_v2.py`: split thermal-speed
  integration, replacing the insufficiently converged initial global
  Laguerre quadrature. Do not erase the first failure.
- Frozen `scripts/build_yukawa_collision_table.py`; report
  `docs/results/yukawa_collision_table_v1.json`: PASS, 97 nodes and 96
  independent midpoints, maximum interpolation difference 9.872e-8,
  maximum quadrature change 3.448e-10, explicit bounds without extrapolation.
- Table `/tmp/ember-yukawa-table-run-v1/collision_integrals.json`, SHA256
  `65446370775a3570d9ffefe18a7a2db02509b4361bc93fb98e42aed9c4a8ee1a`.
  Size 14.20 kB; construction and controls used 9.777 CPU s. Reuse this table.
  Numerical acceptance does not accept its effective interaction at arbitrary
  plasma coupling or supply electron-ion collisions.

The source is Stanton & Murillo 2016, PRE93,043203, public accepted manuscript
`https://www.osti.gov/servlets/purl/1414086`. Local literature and download
receipts: `/tmp/ember-diffusion-collision-literature-v1/` (also Paxton2015 and
Heinonen2020). The actual PDF coefficient page was visually checked.
Frozen `scripts/ion_collision_integrals.py` implements printed Tables III/IV,
screening equations25,34–35 and Paxton2015 equation86's Burgers conversion:
K_ij = (16/3) n_i n_j mu_ij Omega11;
z = 1 - 0.4 Omega12/Omega11;
zprime = 2.5 - 2 Omega12/Omega11 + 0.4 Omega13/Omega11;
zdoubleprime = Omega22/Omega11 (no additional factor0.4).
Its `ion_pair` helper uses printed fits; the saved-profile calculation below
instead uses the accepted NUMERICAL table. No electron-ion or neutral-pair
extension is implemented. Preserve all source coefficient digits.

`docs/results/ion_collision_integrals_v1.json` is FAILED: printed fits as
implemented differ from direct scattering by up to 7.301%, and thermal
moments by 11.08%. The initial thermal quadrature also fails its convergence
criterion. The table report independently confirms the fit discrepancies
with converged integration. This is not proof of a published error; retain
both results and investigate definitions/printed versions before making such
a claim. At w=1 the undefined y in source equationC16 does not explain the
cross-section disagreement. Do not loosen the failed comparison criteria.

### Saved stellar structure: first physical ion-resistance diagnostic

Frozen `scripts/audit_stellar_ion_collisions.py` produced
`docs/results/stellar_ion_collisions_3890gyr_v1.json`, completed diagnostic,
NOT accepted for stellar evolution. It covers 422 zones above2MK, 99.18%
of mass. Fully stripped H1,He3,He4 and19 representative GS98 metal isotopes.
It compares source approximate electron screening with the finite pressure
response from Ember's numerical Fermi electron EOS.
- H1–He4 collision strength 0.1967–0.4782, all inside the numerical table.
- Binary reference diffusivity 0.1355–1.591 cm2/s; this is NOT a full-mixture
  velocity, settling time or composition evolution.
- Changing electron screening alters pair resistance by at most0.6669%,
  center0.1854%;21 electron derivative controls agree within4.480e-9.
- H1–He4 thermal quantum length/screening length at most0.02861; this says
  nothing about quantum electron-ion scattering.
- Printed-fit resistance differs at most0.1737% on these actual stellar
  states. The larger general fit discrepancies do not describe the present
  star's H1–He4 resistance.
- The metal screening comparison drops metals from the entire screening
  mixture, including electron count. It is a limiting diagnostic, not a
  same-composition correction or accepted ionization prescription.

Frozen `scripts/diffusion_electron_probe.cpp`; executable
`/tmp/ember-ion-collision-integrals-run-v1/electron_probe`, linked to
`/tmp/ember-hermite-value-build-v1/src/libember.a`. The probe uses the existing
numerical electron pressure derivatives. No production C++ source changed.
The saved-profile diagnostic used0.2852 CPU s.

Terminal receipts: `/tmp/ember-ion-collision-integrals-run-v1/receipt.json`
(compile exit0, initial fit audit exit1),
`/tmp/ember-yukawa-orbit-controls-run-v1/receipt.json`,
`/tmp/ember-yukawa-table-run-v1/receipt.json`,
`/tmp/ember-stellar-ion-collisions-run-v1/receipt.json` (latter three exit0).
Every helper that produced these reports is frozen: changes need a new
version and explicit new concern. No tool session remains live.

### Diffusion continuation

The completed offline Burgers linear solver remains
`scripts/diffusion_burgers.py`; 188 binary/equilibrium checks plus96
multicomponent checks and eight invalid-input controls pass. Those equation
checks use synthetic coefficients. Do not reimplement its completed algebra.
Reports: `docs/results/diffusion_burgers_equations_v1.json` and
`docs/results/diffusion_multicomponent_equations_v1.json`.

Next useful work is electron-ion momentum exchange with degeneracy, thermal
transport, and nonideal ion chemical forces, followed by actual profile
velocities and conservative composition/energy coupling. Fully classical
residual heat equations are invalid for degenerate electrons; suppressing
them remains only an explicit comparison. No stellar diffusion velocity,
settling timescale, abundance change or accepted full transport prescription
has been calculated. docs/DIFFUSION.md records the scope and primary sources.
A possible future zero-electron-drag diagnostic would need to review the
solver's connected-collision-graph guard; do not silently bypass it. No such
limit has been implemented or accepted.

### Other continuing work

No opacity-source request was submitted or retrieved during this collision
work. The most recent service observations remain10:16UTC: bounded saved-handle
recovery of original pending IDs527/529 returned HTTP500. Their remote states
remain uncertain. Source inventoryv2 below is still authoritative; do not
resubmit pending requests or rerun the529 verified requests.
All cooler-table assembly and physical acceptance work remains outstanding.
The300-model warm atmosphere is already accepted; no source rerun is needed.

Fable STATUS still03:32UTC, acknowledging onlyP001–P035; the P036 thermal
correction remains pending. Its job list and actual process inspection both
show no SPH job. No Fable-owned or sealed file has been changed. P049 in
PRIMARY_NOTES records this update. GitHub publication was not retried; its
previous approval rejection is separate from the unblocked science.

## Latest work: cooler source grid partly complete

This section supersedes the job and next-action descriptions below. The
previous handoff is preserved in
`docs/handoffs/2026-09-12-before-cool-family-source-build.md`.
No stellar, atmosphere, opacity or SPH process was active at the 10:09 UTC
inspection. All source and CPU controllers from this work are terminal and
their reservations released. The star and PDF are unchanged through 3.890 Tyr.
This work made progress; a source-service interruption does not block the
whole scientific goal. Do not repeat completed source calculations.

The complete cooler source specification is now
`data/opacity/sources/tops_cool_family_v2_specification.json`.
It retains the full planned density domain through native rho = 251.19,
with 32 plasma-correction composition planes, 19 native temperatures and
96 density points. New labels use X*1000; trust numeric composition fields.
Grey opacity retains its finer 18-X, three-Z composition grid. Each spectrum
uses 993 boundaries from 1e-8 keV to 800*kT. Group-accompanying grey means are
reused; only the 23 other missing grey compositions require new grey requests.
The plan contains 2915 requests, of which 2432 are groups and 483 are grey.
`docs/results/tops_cool_family_preflight_v1.json` records reuse and limits.

Authoritative terminal inventory:
`docs/results/tops_cool_family_source_inventory_v3.json`, produced by frozen
`scripts/audit_tops_cool_family_progress.py`. It rechecks all completed hashes:
529 requests validated, 12632 source states; four existing remote results
remain unobservable, one submission/execution is unconfirmed, seven allocation
attempts failed before fetching, and 2374 requests were not started.
Do not interpret an HTTP 500 as proof that a remote calculation stopped.
The original source batch completed 527 requests in 438.0 s before service
failures. A read-only recovery completed one truncated result without another
scientific submission; continuation completed one additional request.
Three later one-worker controls also failed at allocation, including a
two-state request. Stop repeated probes and work locally during backoff.

Controller archives under /tmp, all terminal:
- ember-tops-cool-family-run-v1: original task IDs and task_results.jsonl.
- ember-tops-cool-family-response-recovery-run-v1: original IDs 527–529;
  528 recovered, 527 and 529 remain pending existing results.
- ember-tops-cool-family-continuation-run-v2: only original ID 532 completed.
- ember-tops-cool-family-service-controls-run-v1: original IDs 608–610 failed
  allocation before scientific submission.

Master v2 changes only the archive paths for original IDs 527–529. Original
failed files remain intact. Their response recovery directories are beneath
`/tmp/ember-tops-cool-family-response-recovery-v1/x075-z010/`.
Use the v2 master and its response-v2 temperature/plane plans; do not resume
the original queue blindly. Pending IDs 527 and 529 can retrieve through their
saved handles, without a new /submit POST. Completed ID 528 is immutable.
Incomplete global identifier claims remain reserved; do not free them.
The original 2-hour deadline was about 11:31 UTC and the source cap is 6 GB;
about 658 MB is currently retained. Preserve budgets when resuming that batch.

Six complete planes, X = 0, 0.025, 0.05 at Z = 0.01 and 0.03, are integrated:
`/tmp/ember-cool-family-reduced-v1/x{000,025,050}-z{010,030}/`;
`docs/results/tops_cool_family_x*-z*_reduction_v1.json`.
Each contains 1824 states in three tables. Frozen reducer:
`scripts/reduce_tops_group_family_plane.py`, with arbitrary-X request support.
Quadrature change is at most 6.485e-7. The strict uncut-grey recovery diagnostic
still fails (maximum 0.1745%); normalization is not independent physics proof.
Two X=0 runtime checks pass in
`docs/results/tops_cool_family_x000-z{010,030}_runtime_v2.json`:
node errors at most 1.621e-14, derivative errors 1.641e-8 and correct bounds.
The v1 audit helper assumed 35 temperatures and raised IndexError on 19;
its failed logs are preserved. Frozen `audit_tops_group_factor_tables_v2.py`
checks every temperature interval. This is numerical acceptance only.

`scripts/assemble_tops_cool_family.py` is written but NOT RUN or frozen by
an output artifact. It requires all 32 integrated planes and missing grey
sources, retains original grey nodes, copies accepted hot/AESOPUS data exactly
and demands a complete 54-composition x 19-T x 129-rho grey rectangle.
The family has NOT been assembled or accepted. Remaining acceptance includes
independent combined errors, full spectra, temperature joins, isotope mapping,
and both early and current stellar profiles. No opacity limit was clipped.

During source backoff, microscopic diffusion is independent useful work.
The regime audit in docs/DIFFUSION.md contains no diffusion velocities yet.
Its authoritative helium plasma temperature is **0.3874 MK**, not the
mis-transcribed 4.387 MK in the archived handoff. The source code and JSON
were already correct. Fable P036 remains pending, with no acknowledgment
beyond P035. Do not edit Fable-owned or sealed files.

## Start here

The user-authorized active goal is the complete life of an initially
0.1-solar-mass star through hydrogen exhaustion, helium-remnant cooling past
100 K and disappearance under explicit nucleon-decay scenarios. Stable
baryons and environmental alternatives remain separate cases. The active goal
tool still says 100 K; do not recreate or complete it. This turn made real
progress and is not blocked. Continue the science, not repeated paper polishing.

Read docs/COLD_REMNANT.md, docs/PROJECT_STATUS.md and docs/PLASMA_OPACITY.md.
The previous detailed handoff is preserved in
[the archive](docs/handoffs/2026-09-12-before-warm-gravity-acceptance.md).
Its job statuses are superseded here. Search it for older source details.

The latest user request was notification when the paper is updated. This has
been fulfilled: the 16-page PDF remains ready and was linked again this turn.
`docs/reports/2026-09-11/ember_status_and_future.pdf`, SHA256
`70bde2f09051dd055b98b51b7642e1521daf14602b86647236bb8c9c1162fe56`.
It contains LBA97 comparisons and the conditional lifetime timeline, pages13–16.
The actual computed track still ends at **3.890 Tyr**. No stellar integration
occurred this turn. New source diagnostics are not new evolutionary models.

## Jobs and ownership

At the final inspection, **no stellar, atmosphere, opacity-source, CPU-audit,
or Fable SPH job is active**. All primary reservations are released. Inspect
actual processes and receipts before launching work. No tool session remains
live from this turn. Fable has not acknowledged P036; its STATUS remains
03:32 UTC and acknowledges P001–P035. P047 in PRIMARY_NOTES records this update.
Do not edit Fable-owned STATUS, findings, questions or sealed results.

The main atmosphere monitor PID32369 failed on a temporary-file stat race at
08:17 UTC; its four-worker child plan32370 continued. A replacement monitor
PID40792 attached to the existing plan and retained its original time/disk
limits. The plan finished **44 validated, eight rejected sources**, with all
52 outcomes recorded. Original exit status is unavailable; never claim exit0.
Original receipt remains interrupted; the completed recovery receipt is
`/tmp/ember-nongrey-warm-gravity-monitor-recovery-v1/receipt.json` and the
original reservation records recovery. Source acceptance below independently
checks each selected source; it does not rely on the missing plan exit status.
Future atmosphere launchers copied this monitor with the stat race guarded.

## New accepted atmosphere: use for the next changed-physics trajectory

**COMPLETE and installed:**
- `data/atmosphere/nongrey_gs98_z020_exhaustion_t6400_g600_v1.dat`
- SHA256 `88ee0d061b07c41e51ae8cabd73253ab5e99174c8a71024407598a24138f0345`
- `docs/results/nongrey_warm_gravity_acceptance_v1.json`
- Frozen acceptance helper `scripts/accept_nongrey_warm_gravity_v1.py`.
- Candidate `/tmp/ember-nongrey-warm-gravity-candidate-v1.dat` and matching
  `.manifest.json`; identical installed bytes.
- Assembly specification
  `data/atmosphere/sources/nongrey_warm_gravity_assembly_v1_specification.json`.

300 sources total; 48 new at X=.15/.2, X3=0/.12, Teff5400..6400 K by200 K,
logg5.7/6.0. All252 old values and468 old missing-state flags remain exact.
Six independent X=.175,X3=.005,Teff5500/5900/6300,logg5.55/5.85 atmospheres
agree within **0.4860%**. All300 source states have EOS support. All17 depth
comparisons pass (max **0.009372%**); all48 new condensation profiles have
zero equilibrium condensates. Four wavelength-opacity tables were reused.
Existing cold/other-composition missing cells remain explicit; this is warm
gas contraction coverage, not a cold white-dwarf atmosphere.

Key checks:
- `docs/results/nongrey_warm_gravity_interpolation_v1.json`
- `docs/results/nongrey_warm_gravity_retained_v1.json`
- `docs/results/nongrey_warm_gravity_condensation_g{570,600}_v1.json`
- Depth-report list and all input hashes are in the acceptance report.

Source roots: main `/tmp/ember-nongrey-warm-gravity-v1`; six repaired pairs
`/tmp/ember-nongrey-warm-depth-repairs-v1`; intermediate5600 K columns and
missing5900K heldout `/tmp/ember-nongrey-warm-controls-repairs-v2`.
Two deeper X=.15,5400K,logg6 controls completed under
`/tmp/ember-nongrey-warm-g600-cold-depth-v1`: both pass against original nodes.
Last6400K,logg5.7 control completed under
`/tmp/ember-nongrey-warm-g570-t6400-depth-v1`: seedtau110 versus original;
`docs/results/nongrey_x150_y000_t6400_g570_warm_column_v2.json` passes.
The earlier two6400K depths spanned less than1.5, explicitly failed in
`/tmp/ember-warm-columns-cold-spectra-audit-run-v1/x150_y000_t6400_g570.log`.
Every rejected source is retained. No more atmosphere source jobs are needed
for acceptance of this table; do not restart the completed queues.

## Cold opacity: density and frequency errors are now separated

The corrected hot family remains `/tmp/ember-refractive-hot-family-refined-v1`:
54 planes,3.298e5 values,1490 hot combined comparisons max0.2871%,141 full
spectra max0.2632%; full runtime checks pass. It is **not selected** because
the cooler opacity and temperature transition are still inconsistent.
`docs/results/tops_refractive_hot_family_refined_{assembly,runtime}_v1.json`.
`docs/results/tops_refractive_temperature_blend_v2.json` remains a real failure:
six/30 transition points, max1.194%. Do not move the transition or tolerance.

Completed cold density work:
1. Original X=.1/.3/.7,Z=.02 native uncut grey assemblies:
   `/tmp/ember-cool-grey-base-pilot-v1/x{010,030,070}-z020.dat`,
   `docs/results/tops_cool_grey_base_x{010,030,070}-z020_v1.json`.
2. Fixed-composition cold ratio pilot:14 nativeT=.002.. .02keV,26rho,
   364 states/plane. Plans `tops_cool_density_pilot_x*-z020_v2_specification.json`
   are cold-only. Original48-request batch had two allocation failures;
   only those two were retried successfully. The v1 hot/cold plans are NOT
   suitable for this density-only reduction. All originals remain.
3. New density refinement source:129 requests,2940 new states,all complete
   in97.51s; `/tmp/ember-tops-cool-density-refinement-run-v1/receipt.json`.
   Sources `/tmp/ember-tops-cool-density-refinement-v1`;
   plans `tops_cool_density_refinement_x*-z020_v1_specification.json`.
   Adds0.05-dex dense spacing and four dilute points; preserves48 old requests.
4. Reductions `/tmp/ember-cool-density-refined-reduced-v1/x*-z020` contain
   factor/normalized_transport/group_transport tables:96rho x14T =1344/plane.
   `docs/results/tops_cool_density_refinement_x*-z020_reduction_v1.json`.
   Reuses all364 old integrals/plane with frozen reduce_tops_group_factors.py.
5. Group-accompanying uncut means also refine the grey grid; no second grey
   source queue. Frozen `scripts/assemble_tops_cool_grey_refinement.py` gives
   `/tmp/ember-cool-grey-refined-pilot-v1/x*-z020.dat`,129rho x14T =1806/plane.
   All882 original logs/plane exact,924 new means/plane; overlap max1.110e-15.
   `docs/results/tops_cool_grey_refined_x*-z020_v1.json`.

Fixed-composition comparison:
- `docs/results/tops_cool_interpolation_components_v1.json` (coarse density):
  grey max3.391%,density-only ratio12.90%,product14.56% on420 cold controls.
- `..._v2.json` (refined density): grey **0.6886%**,ratio **4.654%**,
  product **4.560%**,22 product failures at0.5%. All420 controls retained;
  no new reference coordinate was added as a node. These analyses are not passes.
- At rho<=.1, refined product max0.4269%; rho<=1 max0.6830%.
- Original joint X/Z/density interpolation still max51.44%; do not label the
  difference between the coarse joint and fine-density result as composition
  error alone. V2 deliberately names this `coarse_joint_ratio_relative_change`.
- A verified10Gyr profile has baryonicrho0.1554 at30000K and1.415 at100000K;
  the3.890Tyr profile has0.0005345 and0.02650 respectively. Current dilute
  envelope success alone cannot validate a fresh trajectory. Early profile is
  not the exact initial structure. Its pinned benchmark output is
  `/tmp/ember-hermite-value-benchmark-v1/run-1.json`.

## Independent cold full spectra and successful frequency prescription

**24 full-spectrum comparisons at X=.1/.3/.7,Z=.02**:
T=.002keV,rho=.053367/6.8606; T=.0025,rho2.0375/23.101;
T=.008,rho=.053367/6.8606; T=.04,rho=.1797/23.101.
Machine coordinates above are intentionally exact source labels.
Source12requests completed in18.31s,2workers,150MB bound:
`/tmp/ember-tops-cool-full-spectra-run-v1/receipt.json`;
sources `/tmp/ember-tops-cool-full-spectra-v1`.
Preflight checked145 existing full spectra to avoid duplication:
`docs/results/tops_cool_full_spectra_preflight_v1.json`.

One request's rounded density changed a printed electron count by3.266e-5.
The original full/group mixtures were exact; rho2.0375 was a rounded version
of the original requested2.037468528039707. Only that pair was recomputed at
its original group-request densities (other endpoint23.101297000831593):
`/tmp/ember-tops-cool-full-spectra-density-repair-v2/x010-z020/t002500`.
All originals are retained. Comparison planv2 preserves22 original spectra
plus these two replacements; exact electron-count agreement remains required.
The frozen original audit stopped explicitly; v2 handles printed coordinate
precision but does NOT loosen electron matching or accuracy criteria.

Completed comparisons (all use unchanged0.5% criterion):
- `docs/results/tops_cool_full_spectra_v2.json`:513 boundaries,1e-8..200keV;
  six failures, normalized mean max **1.705%**.
- `..._v3.json`:993 boundaries,same range; one failure,max **0.5283%**.
- `..._v4.json`:993 boundaries,1e-8keV..800*kT; **all24 pass**,max **0.3678%**.
  Both independent full and group integrals end at700*kT, unchanged.
  Full/native uncut grey discrepancy max0.01150%. Normalization alone is not
  an accuracy proof; strict native-grey recovery diagnostics are retained.
- Frozen comparison helper `scripts/audit_tops_cool_full_spectra_v2.py`.
- v4 source/comparison specification:
  `data/opacity/sources/tops_cool_full_spectra_comparison_v4_specification.json`.
- Scaled sources `/tmp/ember-tops-cool-frequency-scaled-v1`;12plans
  `tops_cool_frequency_scaled_x*-z020-t*_v1_specification.json` and12
  `docs/results/tops_cool_frequency_scaled_*_reduction_v1.json` reports.
- These sparse controls do not form opacity tables. Frozen
  `scripts/reduce_tops_group_controls.py` integrates scalar controls.
  Initial attempt to use the table-producing reducer correctly rejected the
  nonrectangular control set; all three logs and empty output dirs preserved.
- Both preceding frequency source batches and every reduction are terminal.
  No source jobs remain to poll or rerun.

Source fetch safety: new frozen `prepare_tops_form_lease_v3.py` and
`fetch_tops_form_plan_v3.py` add full-spectrum requests to grey/groups.
Same global serialized identifier allocator. Complete old sources may be
reused only after hash/scientific checks; malformed or incomplete claims stay
reserved and are skipped. v2 first fixed incomplete-group allocation failures;
`docs/results/tops_form_lease_incomplete_source_controls_v2.json` passes.
Full-spectrum preflight verifies v3 eligibility, including completed spectra.
All older fetchers and pinned source scripts remain unchanged.

## New completed work: heat-transport relevance and composition pilot

This turn made new scientific progress; no blocking condition. Do not redo
these analyses or merely polish the paper on continuation.

1. `docs/results/tops_cool_transport_regime_v1.json`, frozen helper
   `scripts/audit_tops_cool_transport_regime.py`: all420 cold comparisons,
   378 bare-conduction queries;42 dilute states explicitly outside conductive
   source density coverage. All22 original fixed-composition failures remain.
   Bare fully-ionized conduction would reduce their combined errors below
   9.923e-7 relative, but source free-electron fractions range8.134–98.92% of
   fully-ionized values. **No conduction change accepted**. Selected switch
   is off at every cold reference temperature. Harmonic-sum controls pass.
   Fermi-temperature diagnostics use source free electrons, not assumedfullYe.
2. Every fixed-composition failure has density3.884–926.3 times that of the
   10Gyr profile at the sameT.237 references at/below early-profile density
   have max producterror0.4269%. At/below3x earlydensity,273 references retain
   the same productmax, but coarsejoint X/Z/density ratioerror reaches2.859%.
   `docs/results/tops_cool_envelope_sampling_v1.json` summarizes the fullreport.
   Different reference/stellar compositions mean these are context, NOT an
   accepted physical domain. Do not silently mask failed controls.
3. Composition-only pilot at four nativeT and two fixedrho each:
   T=.003 and.005keV,rho=.1797/.60509;
   T=.008,rho=.60509/2.0375; T=.0125,rho=2.0375/6.8606.
   CandidateX=.05,.15,.25,.4,.65,.75; Z=.01/.03.
   WithheldcontrolsX=.1/.3/.7,Z=.02; sameT/rho/frequency993bounds1e-8..800kT.
   60requests120states completed30.27s,allpass source validation,
   `/tmp/ember-tops-cool-composition-pilot-run-v2/receipt.json`.
   Sources `/tmp/ember-tops-cool-composition-pilot-v2`,13.85MB.
   60 `docs/results/tops_cool_composition_pilot_*_reduction_v2.json`.
   Initial comparison `docs/results/tops_cool_composition_pilot_v2.json`:
   two24 ratiofailures,max1.065%,bothX=.3; preserved unchanged.
4. Add only X=.275/.325 atbothZ/fourT:16requests32states8.730s,allpass.
   `/tmp/ember-tops-cool-composition-refinement-run-v1/receipt.json`;
   sources `/tmp/ember-tops-cool-composition-refinement-v1`,2.805MB.
   16 `docs/results/tops_cool_composition_refinement_*_reduction_v1.json`.
   `docs/results/tops_cool_composition_pilot_v3.json`: ALL24 withheld ratio
   comparisons PASS,max0.4130%. X=.3 max0.03298%,X=.7 max0.06234%.
   All120previoussources/24controls reused; no reference inserted asnode.
   **PASS IS FOR PLASMA RATIO ONLY**. Sparse pilotgrey max11.78%,product11.64%
   stillfail. Existing grey family's finer18X grid must be retained/refined;
   do not construct grey opacity from the sparse ratio composition grid.
   Pilotcomparison plan `data/opacity/sources/tops_cool_composition_pilot_comparison_v3_specification.json`.
   Frozen comparator `scripts/audit_tops_cool_composition_pilot_v2.py`.

All CPU controllers/source jobs above are terminal, exit0 except initial
explicitfailures. No jobs remain. All generated report inputs were reverified.
Initial v1 request batch selected a one-temperature grey template and failed
local native-T checks before submission. Six failed/stopped allocations and
all60originalplans remain under `/tmp/ember-tops-cool-composition-pilot-run-v1`.
The repair copied existing FULL50T source templates at exact same compositions,
verified requested nativeT explicitly, used freshv2paths; did not loosen checks.
Frozen prepare helpers in scripts: prepare_tops_cool_composition_pilot.py and
prepare_tops_cool_composition_pilot_v2.py. Do not reuse the v1 plans.

New arbitrary-hydrogen source support, needed for .275/.325:
- `scripts/tops_hydrogen_request.py`: replace onlyH/He atsameatomicZ; preserve
  all19GS98metal tokens. Requirefinite/reproducibleatomicX,positiveHe,closed
  verifiedtemplate, elemental atomic mass fractions. No inferredsourcefill.
- Frozen `prepare_tops_form_lease_v4.py` / `fetch_tops_form_plan_v4.py` accept
  optional planfield `hydrogen_atomic_mass_fraction`. Original baseline source
  is checked asitself; expected returned mixture is recorded/validatedseparately.
  All oldv3helperbytes preserved. Sameglobalserializedidentifierpool.
- `reduce_tops_group_controls_v2.py` understands optionalhydrogenfield.
  **Fulltable `reduce_tops_group_factors.py` does not yet understand that field**;
  version it with corresponding verifiedrequestedcomposition before using
  arbitrary-X groupplans to construct rectangularfactor tables.
- `docs/results/tops_cool_composition_refinement_preflight_v1.json`:12controls,
  exactexistingmixturereplay plus savedsource validation, invalidXrejection.
- Preparation `/tmp/ember-prepare-cool-composition-refinement-v1.py` pinned.
- Newpilotlabels use X*1000, unlikeolderX*100 labels; use numericXfromplans!

## Next scientific work

No corrected cooler opacity family is assembled or selected. New tests show
which density range and finerXsampling deserve effort. Build a consistent
cooler family with the checked frequency prescription, adequate source grey
and ratio grids, native-temperature transition overlap, then test real C++
queries and derivatives, independent combined errors, early/evolved profiles
and bounds. Preserve accepted hotfamily, EOS,300atmo and all source failures.

The .05dex fixed-composition grid passes sampled conditions through3xearly
profiledensity; it fails much denser coldstates where ionization/conduction
physics is unsettled. A narrower initial family could support current evolution,
but needs explicit limits, enoughsource coverage for the fourT/twoX stencils,
independent comparisons and runtime guards. Profile cuts alone are not acceptance.
ColdWD states beyond that domain still require separate materialphysics.

For broadsource planning: existing nativegrey covers all50T/all54compositions
at.2dex density. Completed `tops_grey_density_refinement_v1_specification.json`
covers ONLY .025..2keV, not the14coldT. Its coldreuse cannot be assumed. New
frequency queries supply uncutgrey means too; avoid duplicatedgreyrequests.
Grey requires the finer18X/3Z family, plasmafactor may use its own checkedXgrid.
The sparse composition pilot is fourT/eightT-rho conditions, not a table.
Additional X=.075/.125 samples could reduce the0.4130% factorerror if the
full table's combined frequency/density/composition budget requires it; do not
refine automatically before assessing the final comparisons.

## Stellar state and planned changed-physics run

Actual endpoint:3.890Tyr,Teff5546K,Tc13.19MK,rhoc9993g/cm3,
Xc0.0008157,Xs0.1730,R0.1126Rsun,L0.01080Lsun,Hmass0.005952Msun.
9169 structures,9168 accepted steps,384 rejected;135.5CPUmin,109.0elapsedmin.
Center conduction fraction91.29%,convective mass2.565%.
Snapshot `/tmp/ember-numerical-eos-t5600-512-4000gyr-v1`;
output `out/evolution-cold-remnant-numerical-eos-t5600-512-4000gyr-v1`;
`docs/results/evolution_density_limit_3890gyr_v1.json`;
profile `docs/reports/2026-09-11/evolution_latest_profile.csv`.
Native opacity density limit1e4 maps to baryonic9993g/cm3.

Selected old opacity `data/opacity/hydrogen_exhaustion_hot_v1`;
oldEOS `data/eos/numerical_electron_base_v1/freeeos300_gs98_z020.dat`.
Accepted futureEOS:
`data/eos/numerical_electron_hot_dense_exhaustion_v1/freeeos300_gs98_z020.dat`;
`docs/results/numerical_electron_hot_dense_exhaustion_acceptance_v1.json`.
630200 added states,2688 source checks,672 identity points; old masks/values
exact, hot dense support X<.2 only, cold dense extension is not provided.
Use the NEW300-model atmosphere above for the next changed-physics run.

Optimized evolution executable
`/tmp/ember-hermite-value-benchmark-v1/ember-evolve-after`, SHA256
`de860a2f24204464d9b5b575fcffd05edebcaba05533b8f45d210ddc1e8234c1`.
13-step10Gyr ABBA check is byte-identical,CPU26.78vs42.57s.
After opacity acceptance, use a FRESH snapshot/output, not an exact restart:
`scripts/run_evolution_snapshot.py EXE NEW_SNAPSHOT NEW_OUT -- 512 4e12 1e8 2.5 sfii-svh wd nongrey:NEW_ATMO metal:NEW_EOS ledoux-diffusive --opacity-directory NEW_FAMILY --thermal-neutrinos plasma-hrw --step-workers 2 --checkpoint NEW_CHECKPOINT`.
Read the driver before launch. Preserve all existing checkpoint/input identities.

Diffusion groundwork: docs/DIFFUSION.md and
`docs/results/diffusion_material_regime_3890gyr_v1.json`.
Center T/TF=.1506,GammaHe=.9365,TpHe=0.3874MK. HotT>=2MKcovers99.18%mass and
all97.43%nonconvective mass;34.60%totalmass nonconvective withT/TF<.3.
No diffusion coefficient, velocity or settling time computed. Need interacting
ions, degenerate-electron electric field and conservative energy/composition
transport. Grain coupling, dense WD atmosphere and eventual solid/liquid He
thermodynamics remain separate requirements; no accepted grain atmosphere.

## Fable, publication and workspace

Fable P036 remains pending: ion plasma-temperature dimensional correction,
factor500.1, affects thermal response and reheating claims; does not require
rerunning orbital-energy SPH. Correct Tp=7.832e6*(Z/A)*sqrt(rho/1e6) K.
At rho6780g/cm3 helium Tp322500K,not644.7K. No uncorrected quantitative
encounter-heating claim has been adopted in the paper. See prior archive
and docs/DIFFUSION.md; Fable owns its corrected sealed batch.

GitHub publication of the prior exact payload was rejected twice by automatic
approval review. Do not retry that same action or ask for confirmation again;
science is unblocked. HEAD48e062ed006c0ea56779e522194b4c3b775254bf,
branchcodex/atmosphere5000-density-checks; remote and PR1 remain stale.
Prepared PR body `/tmp/ember-paper6400-pr-body.md`. No Git metadata was changed.

Preserve unrelated dirty .DS_Store, EOS scripts/tests, src/interp.cpp,
tests/test_opacity.cpp, run_evolution_snapshot.py, helium coexistence files,
and all Fable files. Frozen scientific helper/report sources must not be
edited after use: use new versions and retain failed outputs.
Use actual process checks and exclusive resource reservations before batches.
The user prefers plain language and at most four significant figures in prose.
Paper: no figure titles, faint F77 overlays, LBA97 as the main comparison,
no research-history narration. Do not rebuild the unchanged track merely to
produce another paper status update.

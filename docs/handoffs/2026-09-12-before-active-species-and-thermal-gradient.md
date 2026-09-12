# Ember handoff — 12 September 2026, 19:13 UTC

## Objective and immediate state

Follow the complete life of an initially 0.1-solar-mass star through hydrogen
exhaustion, helium-remnant cooling past 100 K and disappearance under explicit
proton/nucleon-decay scenarios. Stable baryons and different environments are
separate alternatives. The goal tool's 100 K wording predates the expanded
scope: do not recreate or complete the goal. The current goal turn made
concrete scientific progress, followed by the requested paper update.

The star remains at **3.890 Tyr**. The full 44-plane EOS source addition and
152-plane assembly are COMPLETE. All new physical, chemical-derivative and
atmosphere checks PASS. The source and validation controllers are terminal,
with reservations released. Sessions 7171 and 11570 were polled to exit0 and
closed. No stellar, atmosphere or SPH job was active at the 19:04 UTC process
inspection. Do not relaunch any completed source or reference calculation.
Inspect current receipts and processes before launching new shared work.

The requested paper update is complete: **18 pages**, same daily path
`docs/reports/2026-09-12/ember_status_and_future.pdf`, SHA256
`7e231af2db36729dbee7697bb5e540766ab65e881dcdb600d0094c8ea3daa70f`.
It adds checked composition derivatives, diffusion-force status and measured
EOS costs, retaining the LBA97/observational figures and four-page lifetime
timeline on pages 15–18. Four-significant-figure prose, references and overflow
checks pass. Pages 10–18 were rendered and visually inspected. Build receipt:
`/tmp/ember-paper-sept12-update-v2/receipt.json`. Validation is beside the PDF.
No new stellar track or fully coupled diffusion is claimed. No GitHub
publication was retried; the preceding same-payload auto-review rejection
remains recorded in the preserved handoff. Do not blindly retry it.

The complete previous handoff, source identities and older checks are retained
in `docs/handoffs/2026-09-12-before-refined-eos-completion.md`. Read it for
source builders, old interpolation snapshots and collision-data paths. Read
`docs/COLD_REMNANT.md`, `docs/PROJECT_STATUS.md`, `docs/EOS_COMPOSITION_FORCES.md`,
`docs/DIFFUSION_FORCES.md` and `docs/PLASMA_OPACITY.md` for current science.

## Completed refined EOS

Family: `/tmp/ember-smooth-eos-refined-family-v1/freeeos300_gs98_z020.dat`.
Family SHA256: `7d6bfa0b26264834307dad651852bc5ff693f91f3861b4934e582dee047fd7f5`.
Source manifest: same directory, `sources/freeeos300_gs98_manifest.json`,
SHA256 `2e09a29a0ce95e2105cb16f57f5113bb9a59c1c213d0fafa9c6754f7d67eb141`.
It contains 38 H fractions and four He3 fractions [0, .03, .06, .12].
All 108 old planes are referenced unchanged; only 44 missing planes were
imported. Additional retained raw/potential data: 2.193 GB. Dense coverage
remains restricted to logT >= 6 and X <= .2 above logQ 2.5. Missing states
and affected derivative stencils remain unsupported; no clipping is allowed.
This family is NOT selected for evolution.

Full collection manifest:
`/tmp/ember-smooth-composition-source-run-v2/source_manifest.json`, SHA256
`7248a506650e2cfc1b22be712cc52e7be2838d164539ace0943ecd5fe9ee1ca1`.
All 13596 isotherms returned, containing about 6.427 million requested states.
The v2 collector reused all 5762 saved isotherms from the terminal first
allocation. No source process failures or unstarted tasks remain. Five new
states did not converge and remain masked. The old midpoint plane has one
additional preserved source mask. Terminal receipt:
`/tmp/ember-smooth-composition-source-run-v2/receipt.json`.

Three converged isotherms had first-law defects above 1e-7. Recomputing ONLY
those three at electron-integration tolerance 1e-13 resolves all 1563 states;
maximum defect 6.063e-13, maximum compared source-response change 6.755e-6
under the unchanged 1e-5 limit. Original isotherms and flags remain intact.
Source task IDs 7399, 7637, 12851 have explicit replacements in the new family.
Reports: `docs/results/smooth_eos_source_precision_v1.json` and `_v2.json`.
Frozen helper: `scripts/check_smooth_eos_source_precision.py`.
Frozen assembler: `scripts/assemble_smooth_composition_refinement_v2.py`.
Assembly receipt `/tmp/ember-smooth-eos-refined-assembly-run-v1/receipt.json`
is terminal; do not edit sealed helpers or replace original sources.

The following new reports pass without repeating any independent FreeEOS
reference or atmosphere generation:

- `smooth_eos_refined_chemical_domain_v1.json`: all 102 original independent
  composition comparisons pass. Maximum gradient difference 2.269e-5 Rgas;
  Hessian-matrix difference 0.1499%. Criteria remain 1e-4 Rgas and 0.5%.
- `smooth_eos_refined_retained_sources_v1.json`: all 7936 source comparisons
  pass. Maximum cp differences: base 0.04290%, dense 0.1967%, profile 0.1062%.
- `smooth_eos_refined_physical_profile_v1.json`: six independent controls and
  all 512 saved profile zones pass; maximum first-law defect 4.194e-10.
- `nongrey_warm_refined_eos_support_v1.json`: 300 accepted atmosphere nodes
  and 48 interior boundary queries pass, with unchanged matching values.
- `smooth_eos_refined_runtime_cost_v1.json`: repeated thermal-response queries
  take 0.3561 microseconds smooth versus 0.1469 linear using identical tables.
  Smooth loading takes 46.58 CPU seconds. Standalone peak RSS 4.149 GB; paired
  benchmark holds both EOS objects and peaks at 6.220 GB. Short cached-query
  timing is NOT stellar-step or chemical-force timing.

Paths above are under `docs/results/`. Aggregate completion/source identities:
`docs/results/smooth_composition_source_collection_v1.json`.
Physical work `/tmp/ember-smooth-eos-refined-physical-run-v1/`, support/benchmark
work `/tmp/ember-smooth-eos-refined-support-run-v1/`; both receipts are released,
all phases exit0. Their sources/executables are frozen by input hashes.

Native four-plane build: `/tmp/ember-smooth-eos-four-plane-build-v1`.
Probe: `/tmp/ember-smooth-eos-four-plane-build-run-v1/probe`.
Four-plane analytic implementation report passes 44 comparisons, 11 guards,
four H-mask and four He3-mask cases. Three-plane old replies remain byte
identical. Original failed 90/102 chemical report remains preserved; do not
rewrite its outcome. Old reference/precision/spacing data are reusable.

## Chemical forces and next diffusion work

New frozen helpers `scripts/diffusion_composition_forces.py` and
`scripts/audit_diffusion_composition_forces.py` pass 510 checks in 72 analytic
mixtures, plus eight invalid-input guards. Result
`docs/results/diffusion_composition_forces_v1.json`; derivation and primary
references in `docs/DIFFUSION_FORCES.md`. Source-independent tests cover mass
and current conservation, trace populations, reference-ion invariance,
positive frictional heating and independent finite chemical differences.
They use synthetic resistances, not stellar transport rates.

For Phi=F_material/T, composition directions H1 and He3 replace equal He4 mass
at fixed metals. Neutral-EOS derivatives already include electron chemical
potentials. The nonthermal force convention is
`a = T [H_Phi c' + Phi_c,lnrho (lnrho' + delta_material lnT')]`, where
`delta_material=P_material,lnT/P_material,lnrho` and
`Phi_c,lnrho=P_material,c/(rho T)`.
Equivalent fixed-material-pressure derivatives are documented. Actual stellar
gravity/pressure gradients are required; do not infer them from ideal pressure.
The constrained velocity basis enforces zero baryonic flux and zero current
before solving the projected resistance matrix. Fixed metals have zero velocity
explicitly. Their arbitrary chemical derivatives are unavailable in this EOS.

The analytic checks expose a thermal-convention issue: Beznogov-style chemical
forces and Burgers partial-pressure forces coincide in isothermal or fully
classical ideal mixtures, but assign a thermal term differently when electrons
are degenerate and T has a gradient. All 27 such controls verify the transform.
Do NOT combine the new force with unmatched Burgers thermal coefficients.
No stellar diffusion rate, coupled heat-flow solution or production transport
approximation is accepted by these checks.

Next independent implementation work:
1. Provide EOS derivatives for active species when another fraction is zero.
   Current `composition_potential` requires positive H1, He3 and He4. The
   initial stellar model has He3=0; do not introduce an abundance floor.
   A separate explicitly selected active-direction API can preserve the strict
   old method. Validate endpoint limits independently and retain old replies.
2. Match thermal diffusion and reciprocal heat transport to the force
   convention, including degenerate electrons. Use existing checked collision
   data and source identities; do not regenerate quantum-scattering grids.
3. Apply physical EOS/collision data to the saved profile and verify flux and
   energy conservation before coupling diffusion to an evolutionary run.
   Native snapshots/builds must distinguish changed code from sealed probes.

## Evolution, opacity and atmosphere

Saved star: 3.890 Tyr, Teff 5546 K, Tc 13.19 MK, rhoc 9993 g/cm3,
Xc .0008157, Xs .1730, R .1126 Rsun, L .01080 Lsun; remaining hydrogen
.005952 Msun, central conduction 91.29%, convective mass 2.565%.
9169 structures / 9168 accepted steps / 384 rejected attempts. Measured
135.5 CPU minutes and 109.0 awake elapsed minutes, excluding source generation.
Prefix `out/evolution-cold-remnant-numerical-eos-t5600-512-4000gyr-v1`;
profile `docs/reports/2026-09-11/evolution_latest_profile.csv`.
Keep its executable, checkpoint, tables and complete history unchanged.

Selected track EOS remains `data/eos/numerical_electron_base_v1/` and selected
opacity `data/opacity/hydrogen_exhaustion_hot_v1`. The accepted dense EOS
extension remains separate under `data/eos/numerical_electron_hot_dense_exhaustion_v1/`.
The separately accepted 300-model warm atmosphere extends through 6400 K and
logg 6, at `data/atmosphere/nongrey_gs98_z020_exhaustion_t6400_g600_v1.dat`.
Its independent matching comparison is within 0.4860%; depth checks 0.009372%.
No warm atmosphere source job is needed for the completed EOS support check.

The immediate track constraint remains consistent denser radiative opacity
including the plasma correction across the hot/cool join. Hot-family checks
pass within 0.2871%; the join still differs by up to 1.194% and is unselected.
Cooler source inventory retains 529 verified requests, six integrated planes,
four pending existing results, one unconfirmed request and 2374 unstarted.
Latest retrieval at 17:51 UTC of existing handles 527/529 returned HTTP 500;
no new scientific request was submitted. Controller
`/tmp/ember-tops-cool-family-response-recovery-run-v9/receipt.json` is terminal.
Preserve existing result IDs; use a meaningful backoff and a new bounded
allocation for retrieval, not duplicate submission. Do not interpret HTTP 500
as proof that remote computation terminated. Full cooler-family assembly and
checks remain necessary. Read `docs/PLASMA_OPACITY.md` before further work.

## Actual machine availability and Fable coordination

`docs/results/smooth_composition_source_time_accounting_v1.json` separates
10.94 CPU hours of source work from 83.09 awake elapsed minutes and 244.7
minutes of combined UTC intervals: 161.6 minutes were host suspension.
Mean while awake: 7.901 CPUs. Retained macOS power events include repeated
sleep and brief background wakes, with “Dark Wake Thermal Emergency” labels.
These labels are not direct temperature measurements. Do not bypass thermal
or sleep protections. Do not describe suspended time as slow stellar compute.

Fable's latest read STATUS remains 03:32 UTC with no active jobs and last
acknowledgment P001–P035. Three SPH survey batches are sealed. Do not edit
Fable-owned STATUS/results or rerun those batches. Primary appends P059 with
this completion and released compute. P036's thermal correction remains
pending: the ion plasma temperature coefficient is larger by 500.1 than the
one in Fable's thermal interpretation; the example 100 K Debye energy changes
by a factor 1.224e5. Do not adopt old quantitative WD reheating thresholds.
This needs interpretation correction, not new orbital/SPH simulations.
The external-agent brief and asynchronous protocol remain in docs/research/fable.

Preserve other dirty files and all failed reports. No internal subagent was
spawned. Use `/tmp/ember-plot-env/bin/python -B` for NumPy/SciPy, independent
build/output paths, fixed resource reservations and hash-pinned receipts.

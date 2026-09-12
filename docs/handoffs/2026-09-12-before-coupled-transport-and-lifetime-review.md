# Ember handoff — 12 September 2026, 20:51 UTC

## Objective and immediate state

Follow the complete life of an initially 0.1-solar-mass star through hydrogen
exhaustion, helium-remnant cooling past 100 K and disappearance under explicit
proton/nucleon-decay scenarios. Stable baryons and different environments are
separate alternatives. The goal tool's 100 K wording predates the expanded
scope: do not recreate or complete the goal. This goal turn is PROGRESS:
finite-degeneracy electron heat equations and an independent full-energy
elastic comparison are implemented and checked, and the requested paper
update is complete. The full goal remains active.

The star remains at **3.890 Tyr**. No new evolution or stellar settling flux
is accepted. The 152-plane smooth EOS and material enthalpy/force checks are
complete. Electron heat calculations pass 436 checks after a separate
correction to one under-resolved independent reference. All collision results
were reused; the original failed report is intact. The comparison finds a
substantial limitation of using a single heat variable in classical matter.
See the electron heat section below and `docs/DIFFUSION_ELECTRON_HEAT.md`.

No scientific or PDF process was active at the 20:44 UTC inspection. The later
PDF builds v5 and v6 both finished successfully; session 25052 is polled and
closed. All science, opacity and paper reservations are terminal/released.
Inspect current receipts and processes before launching shared work.

The user's requested paper update is complete at the same daily path:
`docs/reports/2026-09-12/ember_status_and_future.pdf`, **18 pages**, SHA256
`11fe2a2f8ba9a8e39613877df17028a79705b419c124eb98816e8718fd25a282`.
Page 11 gives the electron heat comparison and its physical limits, alongside
the completed chemical-force and energy checks. Stellar plots remain at
3.890 Tyr; LBA97/observational comparisons and the lifetime timeline on
pages 15–18 remain. Changed pages 11–14 were rendered and visually inspected;
all others match the previously inspected daily PDF pixel for pixel.
No missing references, text overflow or excess prose precision was found.
All numerical additions and 19 source-report hashes are verified. Build:
`/tmp/ember-paper-sept12-update-v6/receipt.json`, exit0. Source, README and
validation are beside the PDF. Figures and timeline inputs remain unchanged.
No GitHub publication was attempted; prior same-payload automatic-approval
rejections remain recorded in preserved handoffs. Do not blindly retry them.

Read `docs/COLD_REMNANT.md`, `docs/PROJECT_STATUS.md`,
`docs/DIFFUSION_ELECTRON_HEAT.md`, `docs/DIFFUSION_THERMAL.md`,
`docs/EOS_COMPOSITION_FORCES.md` and `docs/PLASMA_OPACITY.md` for science.
The immediately preceding handoff is preserved at
`docs/handoffs/2026-09-12-before-electron-heat-comparison.md`.
Older source-builder identities and paths remain in
`docs/handoffs/2026-09-12-before-refined-eos-completion.md`.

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

## Active-species API and new gradient diagnostic

New public `active_composition_potential(T,rho,c,active)` in
`include/ember/eos_smooth_mixture.hpp` / `src/eos_smooth_mixture.cpp` selects
H1/He4 and/or He3/He4 mass-exchange derivatives. Selected species and He4 must
be positive; unselected species may be exactly absent. Unselected derivatives
are quiet NaNs, not zero; selecting neither returns finite Phi only. Source
masks and density support remain enforced. No abundance floor is added.
The old strict method is restored verbatim and the both-active path calls it.
The default evolving EOS has not changed.

Frozen build/probes:
`/tmp/ember-smooth-eos-active-build-v2/`,
`/tmp/ember-smooth-eos-active-build-run-v2/probe` and `active_probe`.
Build receipt: `/tmp/ember-smooth-eos-active-build-run-v2/receipt.json`.
All five phases pass, including the existing Helmholtz/metal EOS tests;
no full CTest run is claimed. New probe source:
`scripts/smooth_eos_active_probe.cpp`; stdin rows `X Y3 T rho mask`, where
mask bits select H and He3. Unavailable derivatives are JSON null; the probe
verifies their NaN representation before writing. See the source for ordering.

- `docs/results/smooth_eos_active_species_v2.json`: 128 independent analytic
  comparisons, 24 guards, 15 source-support checks, four trace limits and five
  retained independent FreeEOS H-curvature controls at zero He3 all pass.
  Maximum physical curvature difference 0.007181%, unchanged 0.5% criterion.
  Exact zero-H He3 derivatives have analytic but no physical-source comparison
  in this audit. No new FreeEOS query. Frozen helper
  `scripts/audit_smooth_eos_active_species_v2.py`; receipt
  `/tmp/ember-smooth-eos-active-species-run-v2/receipt.json`.
- `docs/results/smooth_eos_active_regression_v2.json`: all six full-response
  groups remain byte identical. No new FreeEOS query; physical streams share
  one family load. Helper `scripts/replay_smooth_eos_active_regression.py`;
  receipt `/tmp/ember-smooth-eos-active-regression-run-v2/receipt.json`.
- Both first failed audit/regression reports and executables are retained.
  The first audit gave nearly zero derivatives an arbitrary 1 erg/g/K scale;
  its corrected explicit absolute allowance is 1e-11 Rgas, added to the
  relative criterion. Largest original residual was 8.256e-13 Rgas. Do not
  claim all numerical criteria were unchanged. Physical criteria are unchanged.
  The first regression had last-bit changes from refactoring the strict
  method; restoring its exact original body resolves them. Before-change and
  first-attempt source snapshots are `/tmp/ember-smooth-eos-before-active-species-v1/`
  and `/tmp/ember-smooth-eos-active-first-attempt-source-v1/`.

`scripts/audit_diffusion_temperature_gradient.py` and result
`docs/results/diffusion_thermal_gradient_regime_3890gyr_v1.json` reuse the saved
profile, checked EOS pressures and material classifications. No new EOS query.
The diagnostic is epsilon_T=|H_P dlnT/dr|, H_P=P_total/(rho*g), g=Gm/r^2.
Hot nonconvective intervals cover 97.38% of mass, mean 0.1028, range
0.01174–0.3394. The subset T/T_F<0.3 covers 34.34%, mean 0.02633,
range 0.01174–0.04446. Sampling every second saved coordinate changes means by
0.005252% and 0.008958%; this is not stellar-grid convergence. Six independent
analytic controls pass. Receipt
`/tmp/ember-diffusion-temperature-gradient-run-v1/receipt.json` is released.
Those gradients do NOT bound the effect of omitting thermal diffusion.

## Completed thermal and classical collision checks

Frozen implementation `scripts/diffusion_thermal_transport.py` provides
`exchange_enthalpy` and `HeatFluxConvention`. With Phi=F_material/T,
`h_i=T(delta_material Phi_c_i,lnrho-Phi_c_i,lnT)` and
`Q'=Q-sum(h_i*j_i)`. The full force is `-grad(q_i/T)` and the reduced force
adds `h_i grad(1/T)`. A supplied transport matrix transforms with both forces
and fluxes. Specific-energy scale e0 normalizes the heat coordinate as Q/e0
and thermal force as e0 grad(1/T); it does not change physical fluxes.

- `docs/results/diffusion_thermal_transport_analytic_v1.json`: 1711 checks
  in 90 analytic mixture/reference combinations pass, including ten guards.
  Independent bulk enthalpy at fixed material P differs within 1.446e-11
  under the stated Rgas*T-plus-enthalpy normalization; independent radial
  force transform within 4.063e-8. Energy/entropy-reference invariance,
  reciprocal transport and nonnegative entropy all pass with synthetic L.
  Helper `scripts/audit_diffusion_thermal_transport.py`; receipt
  `/tmp/ember-diffusion-thermal-analytic-run-v1/receipt.json`, 0.3182 CPU s.
- `docs/results/diffusion_thermal_transport_physical_v1.json`: 36 checks
  at six physical controls pass. Independent retained FreeEOS derivatives
  give exchange enthalpies within 0.0007647%. Constant-material-pressure bulk
  enthalpy and chemical-temperature differences agree within 4.356e-11 and
  2.016e-9 using per-direction Rgas*T+|h_i| normalization. All 120 pressure
  solves have residual below 1.777e-15. Radiation is removed consistently.
  No new FreeEOS source; 78 native replies reused, 312 new nearby queries,
  one native family load. Helper `scripts/audit_diffusion_thermal_eos.py`;
  receipt `/tmp/ember-diffusion-thermal-eos-run-v1/receipt.json`,
  41.40 CPU s, 4.149 GB peak. Logs in its `calculations` subdirectory.
- `scripts/diffusion_reciprocal_transport.py` implements an explicitly
  Maxwellian collision operator. Dividing Burgers heat equations by 5/2
  gives symmetric `M=[[B^T L B,-B^T C],[-C^T B,(2/5)H]]`.
  Residual heat is sum(n_s*kT*r_s). If G maps unknown velocities/heat variables
  to (j,Q'/e0), the response matrix is `T G M^(-1) G^T`. The diagonal scaling
  preserves trace behavior; a response is prepared once and reused for forces.
  Unselected ions are stationary but retain heat variables. Nonpositive or
  undetermined collision systems are rejected; no degeneracy switch exists.
  `docs/results/diffusion_reciprocal_classical_v1.json` passes 237 checks in
  18 classical cases, six guards. Relative velocity, residual-heat and full
  energy differences against independently assembled Burgers equations are
  below 1.997e-15, 2.828e-15 and 1.783e-15. Mass/current residuals are below
  3.348e-17 and 3.657e-17. Trace H reaches 1e-16; coefficients are synthetic.
  Helper `scripts/audit_diffusion_reciprocal_transport.py`; receipt
  `/tmp/ember-diffusion-reciprocal-run-v1/receipt.json`, 0.2229 CPU s.

All reports say not accepted for stellar evolution. No new source family,
quantum scattering or evolution executable was built. Existing frozen code
and results were not changed. Do not rerun these passed checks without a new
change or unresolved question. Derivations and limitations:
`docs/DIFFUSION_THERMAL.md`, `docs/DIFFUSION_FORCES.md`.

## Completed electron heat comparison and next work

Frozen implementation `scripts/electron_ion_heat.py` supplies `current_basis`,
`collision_response`, `born_response` and `physical_prefactor`. With
x=epsilon/kT, eta=mu/kT and w=x^(3/2)f(1-f), let A0=integral(w),
a=<x-eta>_w, V=<(x-eta-a)^2>_w and p1=(x-eta-a)/V. The heat mode has
zero electron number current and Q'_e=ne*kT*r_e. The Born matrix I integrates
L(Bx)*p_a*p_b*f(1-f), where B=8me*kT*lambda^2/hbar^2. Physical K=C*I,
C=2me^2*Z^2*e^4*ni/(3pi*hbar^3). K00 recovers the saved electron drag.

The exact elastic response for the same fixed-ion model integrates
`x^3/L(Bx)*f(1-f)*outer([1,x-eta-a],[1,x-eta-a])/A0^2`.
Call that L_exact. The trial response is inverse(I). At zero electron drift,
S_exact=L11-L01^2/L00 and S_trial=1/I11;
physical kappa=ne^2*kB^2*T*S/C. "Exact" is restricted to this prescribed
nonrelativistic elastic collision model, not complete stellar transport.

- `docs/results/electron_ion_heat_v1.json`: original failed audit, 426 of
  427 checks pass. Its independent occupation-enthalpy integral at eta=10000
  missed the narrow deficit below the Fermi surface; normalized error
  0.0001732 against 2e-10. The 40 collision comparisons passed.
  Frozen helper `scripts/audit_electron_ion_heat.py`; terminal receipt
  `/tmp/ember-electron-ion-heat-run-v1/receipt.json`, exit1, 0.9183 CPU s.
- `docs/results/electron_ion_heat_v2.json`: PASS 436 checks, 40 retained
  comparisons and six guards. `scripts/check_electron_heat_reference_v2.py`
  corrects ONLY the independent occupation reference, testing subdivisions
  on both sides of the Fermi surface, three integration widths and an
  independent Sommerfeld expansion. No collision calculation or original
  tolerance changed. Both reports and source hashes remain intact.
  `/tmp/ember-electron-heat-reference-run-v2/receipt.json`, exit0,
  0.2184 CPU s. Original sessions are closed; do not rerun the audit.

Across 40 screened-Born comparisons, S_trial/S_exact is 0.2768–1.000.
The analytic classical constant-logarithm Lorentz control gives 0.1416.
At T/TF=0.01, 0.001 and 0.0001 in a fixed-density helium control, the
conductivity deficits are 0.1385%, 0.001387% and 0.00001387%. This measures
the single-heat-variable approximation, not an error in the conductivity
used for the stellar track. No full stellar transport is accepted.

Next independent work:
1. Apply the checked electron comparison to the saved 422 hot zones using
   4–6 workers and compact per-zone results. Reuse eta and screening lengths
   from `docs/results/stellar_electron_drag_3890gyr_v1.json`; normalize each
   basis once and reuse it for both prescribed screens. Sum ni*Zi^2 for the
   mixture's common Born prefactor. Recover retained prescribed-motion drag
   as an independent normalization check. No profile heat script exists yet.
   A classical comparison at the same ne,T,screen requires explicit density
   renormalization; eta=-25 is only a shape reference, not the stellar ne.
2. Assess electron–electron collisions, finite-ion-mass terms, ion heat
   coupling, correlations and EOS/kinetic force matching. Reuse the checked
   ion table and retained quantum samples; inspect heat-weight momentum
   support before generating any new scattering source.
3. Account for electron conduction already in Ember. Adding the full new
   heat flux would double count it. The zero-element-flux conductivity
   decomposition in `docs/DIFFUSION_THERMAL.md` remains to be implemented
   and tested as a stellar prescription.
4. Verify conservative species/energy fluxes, including finite transport
   into empty cells, before evolution coupling. Preserve old track inputs.

A further possible derivation, NOT implemented/tested: for common-shape
Born scattering, alpha_i=ni*Zi^2/sum(nj*Zj^2) and ubar=sum(alpha_i*u_i).
The electron collision cost splits into K00_total*Var_alpha(u_i) plus the
aggregate cost in (u_e-ubar,r_e). Replacing only the aggregate matrix by the
inverse exact elastic response retains the species-velocity variance term.
Replacing each pair independently would lose this term. Charge-dependent
quantum shapes require a separate derivation.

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
Latest retrieval at 20:38 UTC of existing handles 527/529 returned HTTP 500;
no new scientific request was submitted. Controller
`/tmp/ember-tops-cool-family-response-recovery-run-v11/receipt.json` is terminal.
Preserve existing result IDs; use a meaningful backoff and a new bounded
allocation for retrieval, not duplicate submission. Do not interpret HTTP 500
as proof that remote computation terminated. Full cooler-family assembly and
checks remain necessary. Read `docs/PLASMA_OPACITY.md` before further work.
The v11 retrieval followed 63.0 minutes of backoff and finished at 20:38 UTC.
A NEW unique planned source may be worth a bounded single-worker test after
checking when the last new submission actually failed: old saved handles
returning HTTP 500 do not establish the present new-request service state.
This was only investigated; NO new source was launched. First unstarted
inventory task 538 is at `/tmp/ember-tops-cool-family-v1/x075-z030/t002500/density-2`.
Read the master reservation/task plan and verify that no request or submission
already exists before considering a new request. Do not duplicate pending
527/529, unconfirmed 531 or any completed source. Do not reset expired original
allocations. Master inventory: `docs/results/tops_cool_family_source_inventory_v4.json`.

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
Fable-owned STATUS/results or rerun those batches. Primary appends P062 with
these completed checks, the PDF update and released compute. P036's thermal correction remains
pending: the ion plasma temperature coefficient is larger by 500.1 than the
one in Fable's thermal interpretation; the example 100 K Debye energy changes
by a factor 1.224e5. Do not adopt old quantitative WD reheating thresholds.
This needs interpretation correction, not new orbital/SPH simulations.
The external-agent brief and asynchronous protocol remain in docs/research/fable.

Preserve other dirty files and all failed reports. No internal subagent was
spawned. Use `/tmp/ember-plot-env/bin/python -B` for NumPy/SciPy, independent
build/output paths, fixed resource reservations and hash-pinned receipts.

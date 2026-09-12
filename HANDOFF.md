# Ember handoff — 12 September 2026, stellar diffusion and paper update

## Objective and immediate state

The full objective remains a physically supported 0.1-solar-mass lifetime,
through hydrogen exhaustion, helium-remnant cooling past 100 K and conditional
nucleon decay, with stable-baryon and environmental alternatives. Do not
recreate or complete the active goal. Previous publication turn: PROGRESS
(local reviewed commit, tested sources, current documentation). This turn:
PROGRESS (actual saved-gradient transport comparison, live TOPS check,
new primary collision literature, and updated installed PDF).

The selected star remains at 3.890 Tyr. No evolution, EOS, opacity or scattering
source was rerun. Current reservations are terminal/released; the last actual
process inspection preceded the short transport calculation and found no
science jobs. Transport and paper controllers then completed with exit0.
Inspect current jobs before a new allocation; never infer a live job from a
reservation alone. Fable's last visible STATUS is still 21:01, acknowledging
P001–P062. P063 assigns the latent-heat/quantum-helium correction; P065 records
primary transport progress. No Fable-owned result or STATUS was changed.

## New completed stellar diffusion comparison

Frozen `scripts/stellar_diffusion_flux_comparison.py`, report
`docs/results/stellar_diffusion_flux_comparison_3890gyr_v1.json`, outcome
`completed_conditional_comparison`. All 19012 numerical checks pass.
Reuses 512 chemical EOS replies, 844 electron layer/screening results and the
extended ion table; no new EOS or scattering source calls. All 422 hot layers
are evaluated; 397 nonconvective layers cover 97.43% of mass.
Receipt `/tmp/ember-stellar-diffusion-flux-run-v1/receipt.json`, released, exit0,
1.839 CPU s, 1.994 elapsed s, 134.3 MB RSS, report 10.12 MB. Do not rerun it
or modify the executed script/report. It retains 3x3 mobility matrices, EOS
exchange enthalpies, gradients and four conditional solutions per screen.

For H1, mass-weighted |thermal velocity| / mean |nonthermal velocity| is
26.32–27.61%, for total and electron-only screening. Thermal forcing reverses
H drift in 5.530% of hot nonconvective mass. At mass coordinate 0.6972,
outward H drift is 1.133e-9–1.335e-9 cm/s, HP/|w| 12.48–14.70 Gyr;
near coordinate 0.9738 the crossing time is 3.562–4.081 Gyr. These are LOCAL
conditional drift times, not remaining lifetimes. Saved density derivatives
and independent hydrostatic-density reconstruction differ in mass-weighted
H speed by 0.01292–0.01318%; doubled spacing by 0.08585–0.08951%.

Method: local quadratic derivatives, even central reflection; primary saved
rho gradient retained. Hydrostatic comparison uses actual Gm/r² and EOS
pressure/temperature/composition derivatives, including radiation pressure.
Phi=Fmat/T; reduced F'=-[Hphi c'+Phi_c,lnrho(lnrho'+delta_mat lnT')],
thermal coordinate e0 grad(1/T). EOS enthalpy supplies Q=Q'+hEOS dot j.
Numerical conservation, entropy and force-transform tests PASS. BUT physical
matching of kinetic heat to nonideal partial enthalpy still needs assessment;
no e-e collisions/correlation correction/partly ionized metals/conservative
abundance update. This is NOT a selected transport prescription.
Full definitions: `docs/STELLAR_DIFFUSION_FLUX.md`.

## Next scientific action: electron-electron collision brackets

Continue from the existing mixture operator and retained physical gradients.
Do not patch a scalar conductivity into a matrix with unmatched cross terms.
Read the new full Pauli-blocked collision derivation before implementing an
arbitrary degeneracy switch or repeating electron-ion quadratures.

Primary sources found this turn:
- Daligault2016, doi10.1063/1.4944392, sectionIII reciprocal quantum Landau
  operator, null modes and small-angle limitation. Web HTML readable.
- Shaffer/Starrett2020, arXiv2002.00928, qLFP+mean-force scattering, 17-page PDF.
- Babati et al.2026, arXiv2606.02881, 7-page results preprint.
- IMPORTANT companion arXiv2606.02890, 22-page derivation: sectionsV–VI
  variational moments and electronic coefficients, AppendixA reduced brackets,
  AppendixB quantum scattering. This avoids the qLFP small-angle approximation.
  Source abstract/sections located; detailed normalization/brackets still need
  independent derivation/checks, not accepted merely because published.
PDFs/text/source hashes: `/tmp/ember-electron-collision-literature-v1/` and
`sources.json`. The companion PDF's extracted text contains a NUL; use rg -a
or the readable arXiv HTML. Research note: `docs/ELECTRON_COLLISION_RESEARCH.md`.
A useful bounded next implementation compares the classical Spitzer limit,
strong degeneracy, momentum-null modes and reciprocal heat/current responses,
then evaluates the existing physical cases. Preserve existing no-e-e reference.

## Paper and GitHub

Installed daily PDF is now **20 pages**, SHA256
`92378b709c18125b7b7569fa7121251e160385caf2c5a1d7a1251255de7907db`.
Build `/tmp/ember-paper-sept12-update-v9/receipt.json`, exit0, 0.5291 CPU s.
All 20 pages rendered and inspected; first three pixel-identical to v8;
no warnings, overflows or excess decimal precision. Timeline pages 17–20.
Validation verifies25 physical reports plus copied figures and source hashes.
Installer `/tmp/ember-install-paper-sept12-v9.py` completed. It includes
analytic LBA97 fuel/homology and 1997 Chabrier–Baraffe comparison plus provisional stellar fluxes.
Only current daily PDF/source replaced; prior day preserved.

The user renewed the request to push to GitHub after the preceding publication
attempt was rejected by automatic approval review. The publication target is
public https://github.com/oklo/ember.git, branch
`codex/atmosphere5000-density-checks`, with existing pull request #1.
The prepared update includes the current 20-page paper, README, LBA97 analysis,
conditional stellar diffusion and their supporting code and numerical reports.
Generated bulk tables, raw source archives and Fable's active working files
remain local under `docs/DATA_REPRODUCTION.md`.
Use `git status`, `git log` and `git ls-remote` to establish publication state;
the review record is `/tmp/ember-sept12-github-publication-v2.json`.
The preceding review is preserved at `/tmp/ember-sept12-github-publication.json`.

TOPS: after more than one hour, live form GET again returned HTTP 500, static documentation 200.
`docs/results/tops_http_availability_sept12_v3.json`, raw
`/tmp/ember-tops-http-availability-v3/`. No scientific submission or new remote ID.
529 verified requests unchanged; preserve pending IDs and don't duplicate.

Previous detailed handoff preserved at
`docs/handoffs/2026-09-12-before-stellar-diffusion-flux-comparison.md`.

## New completed electron comparisons

`docs/results/stellar_electron_heat_3890gyr_v1.json`: 422 hot layers, 99.18% of
mass, two screens. One-heat-variable/full-energy conductivity 0.2782–0.8143;
central classical/full-Fermi conductivity 0.3327–0.3807 at fixed ne,T,screen.
All 2532 retained prescribed drag comparisons agree within 2.887e-15;
independent density normalization within 3.941e-13. Four workers reused eta
and screens; 23.41 CPU s, 6.047 elapsed s, 4.284 MB artifacts.
Receipt `/tmp/ember-stellar-electron-heat-run-v1/receipt.json`; session 5223
already polled and closed. Frozen `scripts/audit_stellar_electron_heat.py`.

`docs/results/electron_elastic_mixture_v1.json`: 716 checks in twelve cases
pass. `scripts/electron_elastic_mixture.py` retains the scatterer-velocity
variance and eliminates only aggregate electron energy dependence. Independent
momentum integration recovers cost and both imposed currents within 1.443e-14.
Receipt `/tmp/ember-electron-elastic-mixture-run-v1/receipt.json`, exit0,
0.2743 CPU s. Fixed-ion common-kernel Born comparisons, not complete transport.

## Coupled ion/electron prototype: next scientific action

Frozen new modules `scripts/ion_electron_transport.py` and
`scripts/audit_ion_electron_transport.py` combine classical ion heat moments,
the checked elastic electron block, and the leading Brownian ion heat term
(6/5) K_ie r_i². Independent Gaussian integration verifies the factor and
normalizations; finite-mass Burgers matrices approach it as mass ratio shrinks.
The zero-element-flux heat decomposition also reconstructs direct solutions.

`docs/results/ion_electron_transport_v1.json` reports FAILURE/incomplete:
214 checks pass, six of twelve saved-layer/screen cases complete, and six
need ion collision strengths above the existing table's upper limit 100.
Maximum requested strength 187.5. No extrapolation. Six completed physical
cases are preserved; no stellar forcing/settling rate is inferred. Receipt
`/tmp/ember-ion-electron-transport-run-v1/receipt.json`, exit1, 0.2941 CPU s,
87.90 MB. Do not rerun passed rows or edit executed helpers.

COMPLETED at 21:58 UTC: the separate ion table extension adds five nodes
through strength 205.4, covering all 844 saved layer/screening combinations.
All 193 old-range queries are byte identical. Report
`docs/results/ion_collision_table_extension_v1.json` passes; table is
`/tmp/ember-ion-table-extension-run-v1/extended_collision_integrals.json`.
The v2 coupled-transport report passes 412 checks in all twelve cases,
reusing 214 old checks and six old physical cases. No unsupported cases remain.
Receipt `/tmp/ember-ion-electron-transport-run-v2/receipt.json` is released,
exit0. Next scientific work: e-e collisions/higher-order recoil and actual
EOS-driven forces; no complete stellar transport is accepted yet.
See `docs/ION_ELECTRON_TRANSPORT.md` for derivation and limits.

## User's current lifetime and historical comparison

New `docs/LBA97_LIFETIME_SCALE.md` and
`docs/results/lba97_lifetime_scale_v1.json` answer the user's analytic question.
Frozen helper `scripts/compare_lba97_lifetime_scale.py`, receipt
`/tmp/ember-lifetime-comparison-run-v1/receipt.json`, exit0. Use CHECKED
`docs/reports/2026-09-11/evolution_latest.csv`, not the older
`evolution_history.csv` whose initial values differ slightly.

Ember starts at 2766 K, 0.1259 Rsun, 0.0008362 Lsun; LBA97 at 2228 K,
0.0004169 Lsun, inferred radius 0.1370 Rsun. F77 early luminosity minima:
AJR 3218 K and 0.001331 Lsun; Ferguson 3278 K and 0.001405 Lsun. Initial
luminosity ratios 2.006, 3.193, 3.370 relative to LBA. Helium-3 peak-age ratios
1.943, 3.323, 3.632 support the early luminosity/fuel explanation, but peak
abundances differ. Later ratios change; no constant lifetime rescaling accepted.
Homologous ideal-gas pp estimate gives L proportional to Teff^(3.1–3.3),
including radius adjustment; predicts the observed luminosity ratios well.
KH times 3.0–5.5 Gyr rule out a mere initial thermal transient causing Tyr offsets.

Primary source surprise: LBA97 section 3.1 already acknowledges underluminosity
at given mass, poorer mass–luminosity fit than Burrows 1993, and uncertain
bolometric corrections behind a better inferred Hyades HR fit. It cites
Baraffe 1995 and Chabrier/Baraffe/Plez 1996 atmosphere improvements. CB97
Table 2 gives 2811 K, L=0.0008511 Lsun, R=0.1240 Rsun at 0.1 Msun/1 Gyr,
solar metallicity/Y=.275; very close to Ember. CB97 grey Eddington models tend
to be TOO HOT, so generic grey-vs-nongrey is not a proven cause of LBA's cool
model. Need controlled equilibrium atmosphere/opacity/EOS substitutions.
LBA accepted December 1996; CB detailed preprint April 1997.
Sources: sibling `papers/lba97.pdf`; downloaded CB97 PDF at
`/tmp/ember-lba97-lifetime-analytic-v1/chabrier_baraffe_1997.pdf`, SHA
`e393536343ac3ef02be7154f95de974fa0dfd268f67addc57e87ee8ef0562fa1`.
Table2 image visually inspected. Source PDF/text/figures retained locally.

## Fable correction and assigned independent work

F009 received, STATUS21:01 acknowledges P001–P062. Primary P063 acknowledges
and assigns F-THERMAL-PHASE-001: fix latent-heat inversion with a liquid-fraction
state, then compare quantum helium solid/liquid energy/phase predictions using
existing encounter energies. No SPH rerun or proposed weak 200k case needed.
`docs/results/fable_thermal_correction_review_v2.json` independently verifies
all three sealed batch hashes and T_p=3.225e5 K/U100=3.002e29 J (electron
dominated). Finds energy residuals -6.305%, -25.18%, +4.191% when brentq crosses
the latent-energy jump. T_p/T_m=5.202 requires quantum phase/heat comparison;
classical Gamma175 not accepted as helium melting physics. Receipt
`/tmp/ember-fable-thermal-review-run-v2/receipt.json`, exit0. No Fable-owned
results or STATUS were edited. Parallel work may proceed asynchronously.

The previous detailed handoff is preserved in
`docs/handoffs/2026-09-12-before-coupled-transport-and-lifetime-review.md`.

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

The saved-profile and common-kernel mixture tasks are now complete; see the
new sections above. Remaining work is the coupled ion/electron calculation,
conservative species/energy evolution (including initially absent species),
e-e scattering and source/force consistency. Keep existing conduction separate
until the full heat definition is matched. The new decomposition passes the
completed comparison cases; it is not a selected stellar prescription.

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
Cooler source inventory retains 529 verified requests and six integrated
planes. Existing handles 527/529 still returned HTTP500 at 20:38 UTC. Fresh
unique task538 allocation at 20:54 UTC failed on the initial form GET before
identifier assignment or scientific submission. Its work directory was new
and remains EMPTY. Receipt `/tmp/ember-tops-cool-new-source-run-v1/receipt.json`,
exit1. Compact inventory delta `docs/results/tops_cool_family_source_event_538_v1.json`
records 2373 unstarted, eight allocation failures, four pending, one unconfirmed.
Preserve the old full inventory and completed IDs; no duplicate submissions.
At 21:01 UTC the ordinary submission form returned HTTP500 (current Date),
while static documentation returned200. Report
`docs/results/tops_http_availability_sept12_v1.json`. Back off meaningfully;
next check after about22:01 UTC. Do not reset the expired original allocation.

## Actual machine availability and Fable coordination

`docs/results/smooth_composition_source_time_accounting_v1.json` separates
10.94 CPU hours of source work from 83.09 awake elapsed minutes and 244.7
minutes of combined UTC intervals: 161.6 minutes were host suspension.
Mean while awake: 7.901 CPUs. Retained macOS power events include repeated
sleep and brief background wakes, with “Dark Wake Thermal Emergency” labels.
These labels are not direct temperature measurements. Do not bypass thermal
or sleep protections. Do not describe suspended time as slow stellar compute.

Fable coordination is updated in the new section above and P063. All primary
reservations are released; the full evolutionary goal remains active. Preserve
other dirty files and all failed reports. No internal subagent was spawned.
Use `/tmp/ember-plot-env/bin/python -B`, independent build/output paths, bounded
resource reservations, process inspection and hash-pinned receipts.

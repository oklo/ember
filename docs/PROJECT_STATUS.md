# Progress and next work — 12 September 2026 UTC

The goal is the complete life of an initially 0.1-solar-mass star, through
hydrogen exhaustion, helium-remnant cooling past 100 K and disappearance under
explicit nucleon-decay scenarios. Stable baryons and different environments
are alternatives, not uncertainties hidden inside a single predicted track.

## Current results

A coupled ion/electron comparison now passes 412 checks in twelve saved-layer
and screening cases. Five additional ion-collision table nodes cover all 844
hot-layer and screening combinations, preserving all checked original queries
exactly. The saved stellar driving forces have also been evaluated below;
electron–electron collisions remain to be added.
[Coupled transport](ION_ELECTRON_TRANSPORT.md).

The conditional collision model has also been applied to the saved stellar
gradients. Across the hot nonconvective region, the mass-weighted thermal
contribution to hydrogen drift is 26.32–27.61% of its nonthermal value. Local
pressure-scale drift times near enclosed mass fraction 0.6972 are 12.48–14.70
billion years. These provisional estimates require electron–electron collisions
and conservative evolution coupling before selection.
[Stellar diffusion comparison](STELLAR_DIFFUSION_FLUX.md).


The 44 additional EOS composition planes are complete: about **6.427 million
requested states** have returned. The assembled 152-plane family passes the
retained physical, composition-derivative and atmosphere checks. All source
and validation controllers are terminal; no stellar, atmosphere or SPH job is
active at the 21:28 UTC process inspection. The complete evolutionary track
remains unfinished, with diffusion and opacity work available.
The full
cooler-opacity source plan now has **529 verified requests** and about
**12630 source states**. Six composition planes are integrated; the first two
numerical table checks pass. The source service interrupted retrieval and
also failed on small one-worker controls. Existing uncertain results remain
pending, and all completed requests are preserved. The complete cooler family
has not been assembled or accepted.
[Source inventory](results/tops_cool_family_source_inventory_v4.json).
At 20:38 UTC, another bounded retrieval of two saved result handles still
returned server errors after a further pause. No duplicate scientific
calculation was submitted; the remote results remain uncertain.
A fresh attempt for an unstarted planned source at 20:54 UTC also failed
before scientific submission. The latest read-only check, at 23:26 UTC,
again returned HTTP 500 for the submission form while static documentation
loaded successfully. Completed data remain intact.
[Live HTTP check](results/tops_http_availability_sept12_v3.json).

- **Evolution:** computed through **3.890 trillion years**, with surface
  temperature **5546 K**, central hydrogen **X = 0.0008157** and central density
  **9993 g/cm³**. All 9169 structures pass the complete-chain and endpoint checks. Central
  hydrogen crosses **X = 0.001** near **3.884 trillion years**.
- **EOS composition derivatives:** the assembled family uses 38 hydrogen
  fractions and four helium-3 fractions, reusing all 108 completed planes.
  All 102 independent chemical comparisons pass, with maximum gradient
  difference **2.269e-5 Rgas** and curvature difference **0.1499%**. All 7936
  retained pressure, energy and thermal comparisons pass, as do 348 atmosphere
  queries and thermodynamic checks across the 512 saved stellar zones.
  The maximum heat-capacity difference is **0.1967%**, or **0.1062%** on the
  actual profile. Three flagged isotherms pass explicit tighter-precision
  replacement; five new unconverged states remain masked. A repeated-query
  comparison gives **0.3561 microseconds** per smooth EOS evaluation and
  **4.149 GB** standalone peak memory. This is not a stellar-step timing.
  Selected derivatives now support an exactly absent unselected species.
  All 128 analytic comparisons and five retained zero-He3 physical comparisons
  pass; maximum physical curvature difference is **0.007181%**. Full replies
  remain byte identical. Conservative transport into an empty cell, consistent
  thermal diffusion and stellar coupling remain required; the family is not
  selected for evolution.
  [Completed collection and checks](results/smooth_composition_source_collection_v1.json),
  [Implementation and results](EOS_COMPOSITION_FORCES.md).
- **Immediate constraint:** a consistent plasma-opacity treatment across the
  hot and cooler atomic tables. The dense EOS extension is accepted and
  installed separately, retaining its original values and masks.
- **Opacity progress:** the refined hot family contains about **329800 values**.
  All numerical and isotope-mapping checks pass; **1490** independent hot
  comparisons agree within **0.2871%** in combined transport, and **141** full
  spectra agree within **0.2632%**. The cooler-table transition still has a
  **1.194%** discrepancy, so the family is not yet selected for evolution.
  Cooler opacity checks now separate density, composition and frequency errors.
  A finer density pilot reduces the largest fixed-composition opacity-product
  difference to **4.560%**, still above the criterion. Independent full spectra
  show that temperature-scaled frequency bands reduce their largest averaging
  difference to **0.3678%**. A separate refined composition pilot now passes
  all 24 independent plasma-correction comparisons within **0.4130%**.
  The remaining large fixed-composition failures are at least **3.884** times
  denser than the early stellar envelope. Combining the checked frequency,
  density and composition sampling into a cooler table remains necessary;
  no corrected cooler family has been selected. The fixed current structure changes
  by up to **3.333%** in combined opacity with the hot correction; an explicit
  changed-physics evolution remains necessary. Cold dense material also needs
  conduction appropriate to its ionization and degeneracy.
- **Atmospheres:** a **300-model gas table through 6400 K and log g = 6**
  is accepted and installed separately. The 48 added structures cover
  **X = 0.15–0.2**, helium-3 fractions **0–0.12**, and **5400–6400 K**.
  All 252 previous values and 468 missing-state flags remain exact.
  Six independent matching-state comparisons differ by at most **0.4860%**;
  all 17 depth comparisons pass, with maximum difference **0.009372%**.
  All 300 sources have EOS support, and none of the 48 new profiles develops
  equilibrium condensates. No atmosphere source job remains active.
  [Acceptance](results/nongrey_warm_gravity_acceptance_v1.json).
- **Diffusion:** a material-regime audit finds central **T/T_F = 0.1506** and
  helium coupling **Gamma = 0.9365**. The diffusion treatment must include
  electron degeneracy and ion interactions. An offline equation solver now
  passes **284 checks**, including equilibrium, trace populations, heat-flow
  coupling, and mass and charge conservation with several ion species.
  Those equation tests use synthetic coefficients. A separate numerical
  table of screened ion collisions now passes independent orbit and
  interpolation checks. Applied to 422 hot zones of the saved structure,
  it gives a binary H–He reference diffusivity of **0.1355–1.591 cm²/s**.
  Electron screening choices change the pair resistance by at most **0.6669%**.
  The table occupies **14.20 kB** and can be reused during evolution.
  A finite-temperature quantum electron-drag comparison also passes 48
  numerical checks. In prescribed hydrogen motion through the nonconvective
  hot region, electron resistance is at most **1.879%** of ion resistance
  across the two screening choices. Direct quantum scattering now passes
  56 numerical checks, and all 126 thermal averages pass for the assumed
  H/He/metal charges at three layers. Including those quantum corrections
  changes total resistance in the prescribed H1, He3 and He4 motions by at
  most **0.08116%**, **0.08991%** and **0.1918%**, respectively. These are
  sampled comparisons, not global bounds on diffusion velocities. Ionic
  correlations, thermal diffusion, nonideal forces and abundance/energy
  coupling remain required. Conditional stellar velocities are reported above;
  abundance evolution remains uncomputed.
  [Electron-drag comparison](ELECTRON_ION_DRAG.md).
  [Diffusion implementation and remaining physics](DIFFUSION.md).
  An EOS-based force prototype now passes 510 checks in 72 analytic-mixture
  cases, including conserved mass/current and positive frictional heating.
  Matching its thermal-diffusion convention and applying accepted physical
  data remain required; these tests do not give stellar settling rates.
  [Chemical forces](DIFFUSION_FORCES.md).
  The saved hot nonconvective interior changes temperature by **0.1028** per
  pressure scale height on average, or **0.02633** where **T/T_F < 0.3**.
  These measurements require assessing thermal diffusion explicitly; they do
  not bound its effect on stellar fluxes. The associated enthalpy/heat-flux
  transformation now passes independent analytic and physical checks, with
  exchange enthalpies agreeing within **0.0007647%** of six FreeEOS controls.
  A coupled classical collision operator also passes its comparisons with
  the Burgers equations, including full energy flux. Its electron heat
  treatment is not selected for degenerate matter. The microscopic energy
  flux must be combined consistently with existing conductive heat transport.
  [Thermal transport](DIFFUSION_THERMAL.md).
  A finite-degeneracy electron heat calculation passes 436 independent
  integration, analytic and limiting checks. Comparing one heat variable
  with the full energy dependence of the same fixed-ion elastic collision
  model gives conductivity ratios of **27.68–100.0%** across 40 controls.
  The underestimation can be substantial in the classical regime. These are
  controlled model comparisons, not a measured error in the conductivity
  used on the track; the full stellar mixture still requires further work.
  [Electron heat comparison](DIFFUSION_ELECTRON_HEAT.md).
  Applied to 422 saved hot layers, the single-variable/full-energy conductivity
  ratio is **0.2782–0.8143**. Four workers complete the comparison in
  **6.047 elapsed seconds**, using **23.41 CPU seconds** and **4.284 MB**
  of artifacts. A small mixture matrix retains the full energy dependence
  for the assumed common collision kernel and passes 716 independent integral
  and current checks. The coupled ion/electron comparison is complete for the
  stated collision model; electron–electron collisions remain required.
  A direct EOS comparison also finds missing hydrogen-composition free-energy
  curvature in the selected linear interpolation. A smooth interpolation
  with analytic mixing restored agrees within **0.007181%** in five controls;
  it is not yet installed in the evolving code.
  [Thermodynamic-force comparison](EOS_COMPOSITION_FORCES.md).
  A coupled hydrogen/helium-3 comparison supports one additional helium-3
  plane: maximum derivative-matrix difference **0.01964%** in six controls.
  Pressure and energy composition derivatives also pass. The full source
  addition is complete and the assembled physical family passes these six
  controls in C++, with all completed pilot rows reused.
- **Paper:** the [20-page PDF](reports/2026-09-12/ember_status_and_future.pdf)
  includes the accepted 300-model atmosphere grid, dense-opacity comparisons
  and the element-separation calculation, including checked zero-abundance
  composition derivatives, measured stellar temperature gradients and the
  electron heat-transport comparison with its physical limits. It also includes
  the analytic LBA97 lifetime comparison, contemporary low-mass models and
  provisional diffusion velocities on the saved stellar structure.
  It ends with a four-page lifetime
  timeline. Stellar plots show the
  checked **3.890-trillion-year** track. Later events and decay curves are
  explicitly conditional, with reproducible reference calculations.
- **Parallel research:** Fable has completed three WD encounter batches; no
  SPH job is active. Its corrected ion plasma temperature and thermal content
  agree with an independent calculation: the illustrative 100 K interior holds
  **3.002e29 J**, dominated by electrons. Review identified a further inversion
  defect inside the latent-heat interval, with energy residuals up to **25.18%**
  in three controls. Fable is assigned a phase-fraction correction and a
  quantum-helium melting/heat-capacity comparison using the existing encounter
  energies. No orbital rerun is needed. These are conditional thermal models,
  not a computed cooling age or an evolved Ember remnant.
  [Thermal review](results/fable_thermal_correction_review_v2.json).
  The [coordination protocol](research/fable/COORDINATION.md) supports
  asynchronous work and reviews. P063 acknowledges F009 and gives the next task.

## New comparisons

The coupled ion/electron prototype retains ion heat flow and the leading
Brownian heat-relaxation term. The ion collision table extends through strength
205.4, covering all 844 saved layer/screen combinations without extrapolation.
All 412 checks pass in twelve cases, and every checked original table query is
preserved exactly. [Coupled transport](ION_ELECTRON_TRANSPORT.md).

A fuel-budget comparison finds that the initial luminosity ratios relative to
LBA97 explain the scale of the early evolution-time differences. Contemporary
Chabrier–Baraffe models were already close to Ember's starting temperature and
luminosity. This does not establish the individual effect of opacity or the
atmosphere. [Analytic and historical comparison](LBA97_LIFETIME_SCALE.md).

## Priorities

1. Resolve the dense-opacity prescription and continue
   hydrogen exhaustion and the cooling turn.
2. Extend atmosphere coverage as the track requires, and introduce diffusion
   and coupled grain physics before they control the cooling structure.
3. Follow residual burning, crystallization and thermal evolution through
   1000, 500 and 100 K, then use reduced models where comparisons justify them.
4. In parallel, measure or bound unbound encounter heating with Fable's adaptive
   survey and literature review; connect it to uncertain environmental histories.
5. Evaluate competing nuclear, accretion and dark-matter scenarios, then the
   loss of the remnant under explicit nucleon-decay assumptions.

Use idle compute for useful independent calculations while giving the stellar
trajectory priority. Choose resolution by measured cost and sensitivity, retain
compact results, and match model detail to the
[approximation remit](APPROXIMATION_REMIT.md). The [handoff](../HANDOFF.md)
and Fable's local STATUS.md contain changing job information.

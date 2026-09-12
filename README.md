# ember

A stellar evolution code for the lowest-mass stars — the ones that burn
hydrogen for trillions of years, turn blue instead of red when their fuel runs
out, and end as helium white dwarfs that outlive everything else in the galaxy.

`ember` is a C++23 development of the FORTRAN stellar-evolution line
reconstructed in [oklo/Henyey](https://github.com/oklo/Henyey), based on
Laughlin, Bodenheimer & Adams (1997). It is an active research code: numerical
checks, comparisons with the earlier model, and physical limitations are
reported alongside each result.

## Status — September 12, 2026

The **0.1 solar-mass model has reached 3.890 trillion years**, with surface
temperature **5546 K**, central hydrogen **X = 0.0008157** and central density
**9993 g/cm³**. The complete chain of 9169 structures passes checkpoint,
input, final-profile EOS and mixing checks. Central hydrogen crosses
**X = 0.001** near **3.884 trillion years**. Dense interior opacity coverage
is the immediate constraint.
[History, endpoint and transport checks](docs/results/evolution_density_limit_3890gyr_v1.json).

The paper and its figures show this calculated trajectory. The core carries
heat by radiation and conduction, with a convective envelope. Separate work
for microscopic diffusion has produced a **152-table equation of state**;
all **102 chemical-derivative comparisons**, **7936 thermal/source comparisons**
and **348 atmosphere queries** pass. Selected composition derivatives also
pass checks when another species is exactly absent. A force calculation
passes analytic mixture checks. The measured stellar temperature gradients
require an explicit assessment of thermal diffusion. Electron heat comparisons
show where a single heat variable underestimates transport in a controlled
collision model. Conservative coupling to stellar evolution remains required,
alongside consistent higher-density opacity.
[Progress and next work](docs/PROJECT_STATUS.md).

An [analytic comparison with LBA97](docs/LBA97_LIFETIME_SCALE.md) relates
the shorter early evolution to the higher equilibrium luminosity. Ember's
initial temperature and radius also agree closely with the independent
Chabrier–Baraffe model published in 1997. The coupled ion/electron transport
comparison passes **412 checks** in twelve layer and screening cases;
electron–electron collisions and stellar coupling remain to be added.
[Transport comparison](docs/ION_ELECTRON_TRANSPORT.md).

The conditional collision model has also been applied to the saved stellar
gradients. Across the hot nonconvective region, the mass-weighted thermal
contribution to hydrogen drift is 26.32–27.61% of its nonthermal value. Local
pressure-scale drift times near enclosed mass fraction 0.6972 are 12.48–14.70
billion years. These provisional estimates require electron–electron collisions
and conservative evolution coupling before selection.
[Stellar diffusion comparison](docs/STELLAR_DIFFUSION_FLUX.md).

| State plotted in the paper at 3.890 trillion years | Value |
|---|---:|
| Initial composition | XH = 0.7, He3 = 0, Z = 0.02; GS98 metals |
| Mass mesh | 512 points; fixed baryonic mass of 0.1 Msun |
| Central hydrogen mass fraction | X = 0.0008157 |
| Surface hydrogen mass fraction | X = 0.1730 |
| Radius | 0.1126 Rsun |
| Luminosity | 0.01080 Lsun |
| Effective temperature | 5546 K |
| Central temperature | 13.19 million K |
| Central density | 9993 g/cm³ |
| Convective mass fraction | 0.02565 |

[History, endpoint and transport checks](docs/results/evolution_density_limit_3890gyr_v1.json).

The goal is to follow this initially 0.1-solar-mass star through hydrogen
exhaustion, helium-remnant cooling past **100 K**, and disappearance under
explicit proton/nucleon-decay scenarios. Decay lifetimes, channels and future
environments are assumptions to vary; stable baryons provide an alternative
case. The [development plan](docs/COLD_REMNANT.md) and
[very-long-term physics investigations](docs/ULTRACOLD_PHYSICS.md) describe the
required physics. The [approximation remit](docs/APPROXIMATION_REMIT.md) matches
model detail to the physical question and uncertainty; the [handoff](HANDOFF.md)
records calculations and inputs.

The [working paper](docs/reports/2026-09-12/ember_status_and_future.pdf)
([source and figures](docs/reports/2026-09-12/README.md)) presents the
track through **3.890 trillion years**. All its Ember curves refer to that
calculation. It compares Ember
primarily with Laughlin, Bodenheimer and Adams (1997), using stated values and
approximate curves read from their figures. The reconstructed F77 results are
a separate, faint supplementary comparison.
The photospheric figure compares the LBA97 and Ember opacity maps on identical
axes and a shared approximate opacity scale, with both 0.1-solar-mass tracks.
It marks the grains missing from Ember's gas-only background.
The final four pages give a timeline from formation through conditional
nucleon decay and disappearance, including environmental alternatives and a
reproducible analytic reference for the last surviving baryons.

The ATOMIC opacity family for the hot interior extends to **zero hydrogen**. Twelve independent
composition checks differ by at most **0.05257%** on tested hot-profile states;
this is an opacity interpolation check, not a stellar lifetime error bound.
All previous hot data and the cool opacity inputs remain unchanged. The plotted
calculation uses a **72-table numerical-electron EOS** and gas atmospheres
through **5600 K**. Conduction supplies **91.29% of the local central heat
flux** in the final model. See the
[endpoint and transport calculation](docs/results/evolution_density_limit_3890gyr_v1.json)
and [EOS data notes](data/eos/README.md).

The **196-model gas-atmosphere table through 5000 K** passes its source,
interpolation, depth, condensation and EOS/runtime checks. Its three independent
matching-temperature differences are below **0.05226%**, and gas-pressure
differences are below **0.5377%**. All twelve depth comparisons pass; the
24 added structures contain no condensates. All 172 existing source states
and their missing-state masks remain exact.
[Acceptance record](docs/results/nongrey_t5000_acceptance_v1.json).

The accepted atmosphere extension through **5600 K** contains 220 source
models and was used for the 3.890-trillion-year continuation.
[Acceptance record](docs/results/nongrey_t5600_acceptance_v1.json).
A separately accepted **300-model grid through 6400 K and log g = 6** passes
source, interpolation, depth, chemistry and EOS checks. Six independent
matching-state comparisons differ by at most **0.4860%**; all 252 previous
source values and missing-state flags remain exact. The 48 added structures
provide warm contraction coverage for **X = 0.15–0.2**.
[Atmosphere acceptance](docs/results/nongrey_warm_gravity_acceptance_v1.json).

The **numerical-electron EOS** evaluates electron integrals directly.
All 4736 independent source comparisons, 2240 thermodynamic identities and
227 atmosphere queries pass. The largest heat-capacity difference in the
general comparison is **0.2952%**; all 512 zones of the final star pass, with
a maximum heat-capacity difference of **0.06584%**. One inconsistent source
state and every interpolation stencil touching it are explicitly excluded.
[EOS acceptance](docs/results/numerical_electron_base_acceptance_v1.json),
[final profile comparison](docs/results/numerical_electron_profile_3875gyr_v1.json),
[EOS data notes](data/eos/README.md#numerical-electron-integration).

A separate hot dense EOS source calculation passes checks on 949.6 thousand states.
Its restricted hydrogen-poor addition also passes the general, profile,
atmosphere and retained-data checks and is accepted and installed separately.
The plotted track uses the base EOS.
[Dense EOS acceptance](docs/results/numerical_electron_hot_dense_exhaustion_acceptance_v1.json).

The dense opacity extension includes the plasma's effect on photon propagation.
Independent hot-interior comparisons agree within **0.2871%**, and the combined
radiative and conductive opacity changes by at most **3.333%** on the saved
3.890-trillion-year structure. The connection to cooler tables still differs
by as much as **1.194%**, so the extension is not yet selected for evolution.
The required cooler source grid has **529 verified requests**; completed
calculations are retained while source-service failures interrupt retrieval.
[Calculation and limitations](docs/PLASMA_OPACITY.md).

An independent microscopic-diffusion calculation now includes numerically
integrated ion collisions and finite-temperature electron scattering.
Direct quantum scattering changes the total resistance in the tested
hydrogen and helium motions by at most **0.1918%**. These are comparisons at
three stellar layers. Forces consistent with the equation of state, thermal
diffusion and coupling to abundance and energy evolution remain required;
no stellar settling velocity has yet been calculated.
[Element separation](docs/DIFFUSION.md).

Numerical controls through 3.600 trillion years find central-hydrogen changes
of 0.1849% with a fourfold tighter time control and 1.683% with twice as many
mass points. These measurements apply to that age and those fixed inputs.
[Accuracy comparison](docs/results/evolution_accuracy_3600gyr_v1.json).

**Production timing:** the plotted trajectory through 3.890 trillion years
used **135.5 CPU minutes** and **109.0 elapsed minutes**, with 9168 accepted
steps and 384 rejected attempts, including those at the source-table limits.
Other source calculations ran concurrently. Atmosphere generation is separate,
reusable work. The complete cooling-track cost remains unmeasured.
Reuse of complete nuclear calculations reduced CPU time
by **42.21% in a short benchmark**. The completed longer comparison through
3.757 trillion years used **37.31% less CPU time**, with identical entire output
files: **162.4 versus 101.8 CPU minutes**. Background load varied; this is one
long pair, not a timing guarantee. Sharing the electron calculation within each nuclear response
saves a further **14.97%** in a short comparison. Both changes are installed;
the plotted stellar calculation includes them. See
[the timing notes](docs/COMPUTATIONAL_COST.md) and
[the latest history and checks](docs/reports/2026-09-11/evolution_latest_provenance.json).

New [grain-opacity calculations](docs/GRAINS.md) provide separate absorption
and scattering over wavelength, checked against an independent program and
small-particle analytic limits. A first fixed-atmosphere control combines them
with the computed alumina abundance. Coupling to the atmosphere, material
coverage, grain phase and size, settling and condensate heat transport remain
under development; the evolving star still uses gas-only atmospheres.

The [LBA97 comparison notes](docs/F77_LBA97_COMPARISON.md) distinguish the
published model from the current F77 reconstruction. The latter reaches its
central transition at a substantially different hydrogen abundance. The
[timing notes](docs/COMPUTATIONAL_COST.md) explain the computational costs.

**Verification:** 34 CTest suites pass with installed local inputs. Earlier
same-physics convergence checks at two trillion years found luminosity changes
of +0.06163% when doubling the mesh and −0.00361% with fourfold tighter time
tolerances. Those checks do not establish convergence at the later structural
transition or of a complete lifetime. [Native restarts](docs/RESTART.md) enforce
identical executable bytes, tables and physical selections.

Outstanding work includes zero-hydrogen and condensate-consistent atmospheres,
microscopic diffusion and settling, shell resolution, near-exhaustion nuclear
branches, full thermal-neutrino losses, and dense helium liquid/solid
thermodynamics and cooling boundaries. The [cold-electron and dense-EOS
audits](docs/DENSE_EOS.md) are preparation for those stages. No extrapolated
cooling law is counted as an evolved remnant.

Earlier controls and numerical comparisons are documented in
[FORWARD_EVOLUTION.md](docs/FORWARD_EVOLUTION.md),
[EXTENDED_EVOLUTION.md](docs/EXTENDED_EVOLUTION.md), and
[NONGREY.md](docs/NONGREY.md). The wider mass–composition survey is described in
[LIFETIME_SURVEY.md](docs/LIFETIME_SURVEY.md).

## Design

**Analytic derivatives throughout zone assembly.** Physics modules provide
their own partials, and the structure equations propagate them by the chain
rule. Assembly uses one EOS response per endpoint; finite differences remain
an independent check. An EOS without the required response derivatives must
report that explicitly.

**Logarithmic variables.** The solver works in `(ln r, ln rho, ln T, L)`.
Density spans eighteen decades between a giant's photosphere and a white
dwarf's core; linear variables cannot be conditioned across that.

**Physics behind interfaces.** `Eos`, `Opacity`, `Nuclear`, `Atmosphere` are
abstract. Swapping a table is a constructor argument, and two implementations
can be run against each other on the same track — which is how you find out
whether a result is physics or an artifact of one table.

**Tests that are physics statements.** Each equation-of-state test names a
limit where the answer is known independently of this code: the ideal gas, the
radiation-dominated limit, the Chandrasekhar constant, the Maxwell relation
behind `grad_ad`. A regression then reads as a broken law, not a changed
number.

## Building

```
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
```

Requires a C++23 compiler. On Apple silicon the build tunes for the host core
and links Accelerate for LAPACK; it is not otherwise platform-specific.

New bulk physics tables and raw archives are generated locally and excluded from
Git. The repository includes their generators, source patches, configurations and
small provenance records; see [the reproduction guide](docs/DATA_REPRODUCTION.md).
A fresh clone must generate or separately restore the new input families before
running the forward stellar model or its table-dependent tests. The documented
full-suite checks use the development machine's installed inputs.

`-ffast-math` is deliberately *not* used: it licenses the compiler to assume no
NaN or infinity, and a stellar model legitimately probes states where a table
returns one. Those should surface, not be optimised away.

## Physics sources

| Ingredient | Source |
|---|---|
| Composition | GS98 elemental inventory for forward evolution; legacy AAG21 carrier abundances retained |
| Low-T opacity | AESOPUS 2.1 gas (Marigo et al. 2024), nine X planes at Z=.01/.02/.03, log R to 6; Ferguson (2005) also available with grains |
| High-T opacity | LANL TOPS ATOMIC with refined hydrogen-poor composition planes, Z=.01/.02/.03; source-domain masks and smooth blends |
| Equation of state | FreeEOS 3.0 EOS1 represented by one C2 Helmholtz potential; 72-plane GS98 H/He3 family with numerical electron integrals through XH=0 within its checked thermal domain; isotope corrections and masked invalid states |
| Conduction | Ioffe pure-ion tables; Cassisi et al. (2007, 2021), Blouin et al. (2020); approximate mixture resistivities |
| Convection | Böhm–Vitense MLT; Schwarzschild or full-EOS Ledoux buoyancy; semiconvective and thermohaline composition transport |
| Nuclear rates | Reduced pp network with SFII or optional SFIII rates, finite-degeneracy SVH screening and atomic mass-defect heating; the plotted track uses SFII |
| Atmosphere | TLUSTY208/SYNSPEC54 non-grey gas grid at tau=100; 220 nodes selected through 5600 K; separate 300-node extension accepted through 6400 K and log g=6; AMES-COND/grey default control retained |
| Thermal neutrinos | Optional HRW plasma-decay sink with analytic derivatives; other thermal channels remain to be supplied |

## Licence

MIT. The opacity, equation-of-state and conductivity data are redistributed under their
own terms; see `data/*/README.md`.

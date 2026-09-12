# Electron momentum and heat transport at finite degeneracy

The implemented electron calculation includes mean drift and one heat variable,
and compares their response with a solution retaining the full electron energy
dependence for the same fixed-ion elastic collision model. It passes 436
checks, including independent momentum-space integration, saved drag values,
classical coefficient identities and the strongly degenerate conductivity
limit. The single heat variable can substantially underestimate conductivity
in the classical regime. Neither treatment is an accepted stellar transport
prescription: electron–electron collisions, moving-ion heat coupling and
interacting-mixture effects remain outside this calculation.
[Implementation](../scripts/electron_ion_heat.py),
[checked results](results/electron_ion_heat_v2.json).

## A drift and heat basis

Use the same nonrelativistic electron number equation and prescribed screened
potential as [the electron-drag calculation](ELECTRON_ION_DRAG.md). Define
x = epsilon/(kT), eta = mu/(kT) and f = 1/[exp(x-eta)+1]. The weight for
electron number current is w(x) = x^(3/2) f(1-f). Define centered moments

```text
a = <x-eta>_w,
V = <(x-eta-a)^2>_w,
p_1(x) = (x-eta-a)/V.
```

Centering on eta avoids subtracting two large electron energies at strong
degeneracy. The mean electron enthalpy in this ideal kinetic EOS is
h_e = kT(eta+a). A linear perturbation can be written

```text
delta f = -(partial f/partial epsilon) p_vector dot [u_e + p_1(x) r_e].
```

The heat mode has zero electron number current because <p_1>_w=0. Its
normalization gives residual heat flux Q'_e = n_e kT r_e, while u_e is the
electron mean drift. These statements follow from the number-current and
energy-current moments and pass independent momentum-space integration.
The same r normalization appears in the classical Burgers solver.

## Elastic electron-ion collision moments

For ions of species i moving at a small velocity u_i, the stationary-scatterer
approximation gives a positive collision contribution of the form

```text
T sigma_i = K00_i (u_e-u_i)^2
          + 2 K01_i (u_e-u_i) r_e + K11_i r_e^2.
```

For the first Born screened potential already tested in Ember, write
L(b)=ln(1+b)-b/(1+b), B=8 m_e kT lambda^2/hbar^2 and
C_i=2 m_e^2 Z_i^2 e^4 n_i/(3 pi hbar^3). Then

```text
K_ab_i = C_i integral_0^infinity L(Bx) p_a(x) p_b(x) f(1-f) dx,
p_0 = 1,  a,b in {0,1}.
```

The K00 integral is exactly the existing displaced-Fermi drag moment and
reproduces its saved results. This matrix is an integral of positive
outer products. Its symmetry and nonnegative quadratic form therefore follow
from the collision model, rather than from repairing a numerical matrix.
The same basis can later use retained quantum cross sections where their
momentum coverage supports all three moments. Do not regenerate scattering
grids before checking whether the saved samples suffice for the heat weights.

In the Maxwellian limit, a tends to 5/2-eta and V tends to 5/2. If the
normalized collision-weighted moments are <x> and <x^2>, then

```text
K01/K00 = (2/5)<x> - 1 = -z,
K11/K00 = 1 - (4/5)<x> + (4/25)<x^2> = (2/5) zprime.
```

These are the electron blocks of the classical Burgers collision matrix in
the infinite-ion-mass limit. They provide an independent comparison with
the kinetic coefficient definitions, not just a comparison of two solutions
assembled from the same matrix.
[Classical equations](https://arxiv.org/html/1710.08424v2#S3.SS1).

At strong degeneracy, V tends to pi^2/3 and the two moments sample the Fermi
surface. K01/K00 tends to zero and K11/K00 tends to 3/pi^2. At zero electron
drift, these give kappa = pi^2 n_e k_B^2 T/(3 m_e nu), with
K00 = n_e m_e nu. This is the expected nonrelativistic degenerate elastic
scattering limit. Its numerical approach passes comparisons with shrinking
T/T_F and independent Fermi-surface evaluation of the chosen cross section.
[Degenerate electron transport](https://www.ioffe.ru/astro/Stars/Paper/pbhy99.pdf).

## Full energy dependence of elastic scattering

Let A0 = integral w(x) dx and s = x-eta-a. Write I = K/C for the
dimensionless two-variable resistance and let g(x) be the common scattering
kernel; the Born calculation uses g(x)=L(Bx). The corresponding dimensionless
response retaining the full energy dependence is

```text
L_exact = (1/A0^2) integral [x^3/g(x)] f(1-f)
                           [[1, s], [s, s^2]] dx.
L_two = inverse(I).
S_exact = L_exact[1,1] - L_exact[0,1]^2/L_exact[0,0].
S_two = 1/I[1,1].
kappa_at_zero_electron_current = n_e^2 k_B^2 T S/C.
```

The inverse collision frequency appears because electrons of different
energies relax at different rates. Constraining the perturbation to one drift
and one heat variable limits that relaxation. Thus a correct displaced-Fermi
drag moment alone does not determine the relaxed conductivity. Here "exact"
means exact for the stated nonrelativistic fixed-ion elastic collision model.
It does not describe the complete stellar plasma.

Across 40 comparisons, eta spans -25 to 10000 and B spans 0.05 to 100.
The ratio S_two/S_exact ranges from 0.2768 to 1.000. The classical
constant-Coulomb-logarithm control has the independent analytic matrices

```text
I = exp(eta) [[1, -3/5], [-3/5, 13/25]],
L_exact = exp(-eta)/Gamma(5/2)^2 [[6, 9], [9, 75/2]].
```

They give S_two/S_exact = 0.1416. This is an approximation error, rather than
a failed numerical integration. In fixed-density helium controls at
T/T_F = 0.01, 0.001 and 0.0001, the heat-conductivity deficit falls to
0.1385%, 0.001387% and 0.00001387%, respectively. The full solution approaches
the stated degenerate limit. These controls do not measure an error in the
conductivity used for the plotted stellar track.

## Numerical checks and retained correction

The 436 passing checks include current and heat normalization, independent
momentum-space integration at two resolutions, constant collision frequency,
classical coefficient identities, analytic Lorentz response, degenerate
limits and six invalid-input guards. For constant collision frequency,
K01=0 and K11=K00/V at any degeneracy. All saved drag controls are reused.

The [original audit](results/electron_ion_heat_v1.json) retains one failed
independent occupation-enthalpy reference at eta=10000. That reference lacked
integration subdivisions just below the Fermi surface and missed the narrow
occupation deficit. Its normalized discrepancy was 0.0001732 against an
unchanged 2e-10 limit. A [separate correction](../scripts/check_electron_heat_reference_v2.py)
resolves both sides of the Fermi surface, varies the integration interval and
compares an independent Sommerfeld expansion. The corrected reference passes.
All original 40 collision comparisons and the other 426 checks are reused;
no collision calculation or numerical criterion was changed. Both reports
and their source hashes are retained.

The first audit used 0.9183 CPU seconds; the reference correction used 0.2184
CPU seconds. Their terminal receipts are
`/tmp/ember-electron-ion-heat-run-v1/receipt.json` and
`/tmp/ember-electron-heat-reference-run-v2/receipt.json`. These are numerical
control costs, not a stellar transport timing.

## Comparison on the saved stellar structure

The [saved-profile comparison](results/stellar_electron_heat_3890gyr_v1.json)
applies both heat treatments to 422 hot zones containing 99.18% of the star's
mass. The single-variable conductivity is 27.82–81.43% of the full-energy
result across two prescribed screening choices. At the center, the ratios
are 81.43% with electron-plus-ion screening and 76.74% with electron-only
screening. Replacing Fermi statistics by a classical distribution at the
same density, temperature and screening length gives 38.07% and 33.27% of
the respective central full-energy conductivities. The classical shape is
evaluated at eta=-25 and explicitly renormalized to the actual electron
density; its occupation-weight correction is bounded by 2.778e-11.

The 397 hot nonconvective zones contain 97.43% of the mass. The mass-weighted
single-variable/full-energy ratios there are 0.5665 and 0.5118. These are
ratios of local model coefficients, not ratios of an integrated stellar heat
flux. The zone-mass selection differs from the radial-interval selection in
the temperature-gradient diagnostic. The independent current normalization
recovers saved electron densities within 3.942e-13 fractionally; all 2532
prescribed-motion drag comparisons recover their retained values within
2.887e-15. No EOS query or scattering grid was repeated.

This comparison used four workers, 23.41 CPU seconds and 6.047 elapsed
seconds; compact per-zone results and the combined report occupy 4.284 MB.
Receipt: `/tmp/ember-stellar-electron-heat-run-v1/receipt.json`.
[Frozen profile helper](../scripts/audit_stellar_electron_heat.py).

## Eliminating electron energy dependence in a mixture

For a shared screened Born kernel, let
alpha_i = n_i Z_i^2 / sum_j(n_j Z_j^2) and ubar = sum_i(alpha_i u_i).
The collision integral separates exactly into the spread of ion velocities
and the response relative to this weighted ion velocity:

```text
T sigma_e = K00_total sum_i alpha_i (u_i-ubar)^2
          + C_total [u_e-ubar, r_e] R [u_e-ubar, r_e]^T,
R = I                    for the single heat variable,
R = inverse(L_exact)     for the full energy dependence.
```

The first term must remain when eliminating the electron energy dependence.
Replacing each ion–electron pair separately by a relaxed response would
change that term and give a different mixture model. The implementation
forms the velocity-spread contribution as a sum of positive outer products,
retaining trace-species precision. The caller supplies a velocity map
enforcing mass and current constraints; the result can then be combined with
the ion-only collision matrix. It contains one electron heat coordinate and
requires no discretized electron-energy solve at each stellar step.
[Implementation](../scripts/electron_elastic_mixture.py).

An [independent audit](results/electron_elastic_mixture_v1.json) passes 716
checks in 12 retained physical cases, including six invalid-input guards.
Momentum-space quadrature at two resolutions integrates the full sum of
ion–electron collision costs and verifies the prescribed particle and heat
currents. The largest fractional cost difference is 1.443e-14. Direct pair
assembly recovers the single-variable matrix, and full relaxation cannot
increase the dissipation at fixed currents. Ion-order changes, common
velocity shifts, density scaling and the one-ion limit also pass. This audit
used 0.2743 CPU seconds and no new scattering calculation; its receipt is
`/tmp/ember-electron-elastic-mixture-run-v1/receipt.json`.

This elimination assumes identical energy dependence for all ion cross
sections. Charge-dependent quantum cross sections require a separate
treatment. The complete ion/electron heat system and stellar fluxes have not
yet been assembled from this contribution.

## Remaining physical limits

Moving-ion recoil, coupling to ion heat variables, electron-electron
collisions, relativity, nonideal mean forces and ion correlations remain
separate issues. The actual center has T/T_F=0.1506 and the entire
nonconvective interior is not isothermal. Compare finite-ion-mass classical
terms and alternative electron heat treatments on the saved mixture before
accepting an omission. A small electron contribution to prescribed momentum
drag is not automatically a bound on its thermal force or on a stellar flux.

Finally, map this kinetic heat definition to the interacting material EOS
and account for the conductivity already in the stellar energy equation.
The [force/heat transformations and zero-element-flux conductivity](DIFFUSION_THERMAL.md)
specify the required energy accounting. The checked collision model and its
positive response do not establish the complete stellar transport treatment.

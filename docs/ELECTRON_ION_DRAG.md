# Electron–ion momentum exchange

This calculation tests a specific approximation for the electron contribution
to microscopic diffusion. Electrons have a nonrelativistic Fermi distribution,
ions are stationary point scatterers, and their interaction is a prescribed
screened Coulomb potential. Scattering is evaluated in the first Born
approximation. The calculation does not select the screening, describe ion
correlations, solve electron heat transport or evolve stellar abundances.

For potential V(r) = −Z e² exp(−r/λ)/r, the momentum-transfer cross section is

σₜ(p) = (2π mₑ² Z² e⁴/p⁴) [ln(1+b) − b/(1+b)],

where b = (2pλ/ℏ)². The implementation retains the finite limit at zero
momentum rather than subtracting nearly equal floating-point numbers.

The finite-temperature drag moment follows by displacing the electron
distribution through a small velocity u. To first order,
δf = −(p·u) ∂f/∂ε. Angular averaging of the momentum lost by elastic
scattering then gives an equal and opposite force on electrons and ions,
Fₑ = −Kₑᵢ(uₑ−uᵢ), with

Kₑᵢ = nᵢ/(3π²ℏ³) ∫₀^∞ p⁴ v σₜ(p) (−∂f/∂ε) dp.

The phase-space normalization includes both electron spin states. Substituting
ε = p²/(2mₑ), x = ε/(kT) and η = μ/(kT) gives

Kₑᵢ = [2mₑ² Z²e⁴ nᵢ/(3πℏ³)]
∫₀^∞ [ln(1+B x) − B x/(1+B x)] f(x)[1−f(x)] dx,

where B = 8mₑ kT λ²/ℏ² and f(x) = 1/[exp(x−η)+1]. The chemical potential
is obtained from the number-density integral at the specified temperature.
This is a displaced-distribution momentum moment, not a complete solution
of the electron kinetic equation or a general conductivity formula.

As T tends to zero, the occupation derivative selects the Fermi surface.
The result reduces to equations 7–8 of Potekhin et al. with nonrelativistic
kinematics, unit ion structure factor and the same screened potential.
Their treatment also identifies the ionic correlations, relativity and
crystalline effects omitted here.
[Potekhin et al. (1999)](https://www.ioffe.ru/astro/Stars/Paper/pbhy99.pdf).

In the Maxwellian limit, the dimensionless integral divided by exp(η) is
(1+1/B) exp(1/B) E₁(1/B) − 1. These two analytic limits, a direct angular
integration of the differential cross section and direct integration of a
finite displaced distribution provide independent checks.
[Implementation](../scripts/electron_ion_born.py),
[Checks](../scripts/audit_electron_ion_born.py).

Electron resistance often contributes less than ion resistance to stellar
diffusion, but its size must be measured for this structure. Paxton et al.
retain approximate electron coefficients and discuss their degeneracy error;
that argument alone does not establish an error bound for Ember's evolving
hydrogen–helium mixture.
[Paxton et al. (2018), section 3.3](https://arxiv.org/html/1710.08424v2#S3.SS3).

## Numerical checks and the saved stellar structure

All 48 numerical comparisons pass, along with six invalid-input controls.
Direct integration of the differential cross section agrees within
1.048e-13. Integrating a finite displaced distribution, then taking its
linear limit, agrees with the analytic drag moment within 3.431e-14.
The strongly degenerate comparison agrees within 8.396e-9 at T/T_F = 0.0001,
with the expected quadratic temperature correction. These are checks of the
stated kinetic model, not estimates of its physical accuracy.
[Numerical results](results/electron_ion_born_v1.json).

The saved 3.890 Tyr structure supplies 422 zones above 2 MK. At each zone,
three comparisons prescribe the motion of H1, He3 or He4 relative to all
other ions moving together. A common translation enforces zero baryonic
mass flux; the electron velocity enforces zero electric current. The
electron and ion contributions to dissipated power can then be compared
without assuming gravitational settling velocities or thermal diffusion.

Two electron screening lengths are tested: the effective static screening
used for the ion calculation, and screening by the electron pressure response
alone. These choices are sensitivities, not upper and lower error bounds.
For hydrogen, electron drag is 0.1243–0.1902% of ion drag at the center.
Across the nonconvective hot region, the largest ratio is 1.879%; including
the convective hot zones gives 2.197%. The corresponding largest ratios
for He3 and He4 in nonconvective material are 1.691% and 2.037%.
[Stellar comparisons](results/stellar_electron_drag_3890gyr_v1.json).

This calculation supports treating electron drag as a correction to the
dominant ion resistance in the tested motions. It does not justify omitting
that correction throughout the star. The characteristic Born parameter for
helium spans 0.07891–0.4851, while the largest metal value is 6.791; the
approximation therefore warrants the direct quantum-scattering comparisons
below, especially outside the center and for metals. The largest p_F/(mₑc) is
0.1725. Relativity, ionic correlations, ionization and electron heat transport
remain explicit limitations. No full stellar diffusion velocity or abundance
evolution is inferred from these prescribed motions.

The numerical checks used 0.2954 CPU s and the complete stellar diagnostic
used 2.343 CPU s. Each electron state and screening length is integrated once;
the charge dependence is reused through the exact Z² scaling of this Born
model. All physical inputs and source hashes are retained in the reports.

## Direct quantum scattering

The radial Schrödinger equation is also solved directly for the same screened
potential, using the regular solution at the origin and matching it to free
waves outside the potential. The resulting phase shifts give

σₜ = (4π/k²) Σℓ (ℓ+1) sin²(δℓ₊₁−δℓ).

This removes the Born approximation to single-ion scattering while retaining
the same assumptions about the potential, ionization and electron distribution.
Tacu et al. discuss both direct phase-shift and Born calculations in the
context of plasma transport.
[Tacu et al. (2025)](https://arxiv.org/html/2504.02368v1).

The solver passes 56 checks. An independent Runge–Kutta integration agrees
in phase shift within 4.531e-10 radians. Refining the radial grid changes the
cross section by at most 1.422e-9; moving the matching radius changes it by
at most 1.217e-10. Angular integration of the full scattering amplitude
agrees with the transport sum within 2.949e-11. Weak-scattering and
free-particle controls also pass. The initial recurrence's roundoff failure
is retained in the verification record; the accepted numerical recurrence
propagates the amplitude ratio's departure from unity.
[Scattering checks](results/quantum_yukawa_v2.json),
[Preserved initial failure](results/quantum_yukawa_v1.json),
[Numerical probe](../scripts/quantum_yukawa_probe_v2.cpp).

Finite-temperature integrations cover the center, the outermost nonconvective
hot layer and the outermost layer above 2 MK. Each is evaluated with both
screening choices and all 21 distinct charges in the assumed fully ionized
H/He/GS98 mixture. All 126 comparisons pass their thermal-integration and
low-momentum scattering controls. The largest thermal quadrature change is
0.004649%; these convergence measures do not quantify the physical accuracy
of the screening model. Quantum-to-Born ratios for hydrogen and helium are:

| Layer | Hydrogen drag ratio | Helium drag ratio |
| --- | --- | --- |
| Center | 1.015–1.024 | 1.028–1.046 |
| Outer nonconvective hot layer | 1.056–1.081 | 1.023–1.065 |
| Outermost layer above 2 MK | 1.065–1.099 | 0.9996–1.043 |

The ranges span the two screening choices. For the metal charges, the ratios
range from 0.2560 to 1.156. Thus the Born approximation can substantially
overestimate an individual metal's electron resistance even when its effect
on bulk H/He separation is small.
[Hydrogen and helium averages](results/stellar_quantum_drag_3890gyr_v1.json),
[Metal averages](results/stellar_quantum_metal_drag_3890gyr_v1.json).

Combining all charge corrections with the actual abundances changes the total
electron-plus-ion resistance in the prescribed motions by at most 0.08116%
for H1, 0.08991% for He3 and 0.1918% for He4. These are comparisons at three
layers, not global error bounds on the multicomponent diffusion solution.
They support prioritizing the thermodynamic driving forces, thermal diffusion
and conservative abundance/energy coupling before building a much larger
quantum-scattering table. Screening, ionic correlations and ionization still
need assessment. No stellar diffusion velocity or abundance change has been
calculated with these results.
[Combined resistance comparison](results/stellar_quantum_drag_impact_3890gyr_v1.json).

The H/He batch used 2.266 CPU minutes and 39.50 elapsed seconds with four
workers. The metal batch used 22.13 CPU minutes and 2.979 elapsed minutes
with eight workers. Each metal result was saved on completion, with compact
cross-section samples and source hashes; completed cases can be reused.

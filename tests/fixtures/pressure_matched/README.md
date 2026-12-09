# Pressure-matched atmosphere fixtures

Derived from Morley et al. (2024), Sonora Diamondback v2,
[doi:10.5281/zenodo.12735103](https://doi.org/10.5281/zenodo.12735103),
licensed CC BY 4.0. Source archive: `pressure-temperature_profiles.zip`,
SHA-256 `c022b04f267873c7ca1fa49f8cc0437b421311c35d90abcd2852da2d522f75c9`.

These modified tables contain 900–2400 K, log g 3.500–5.500, solar-metallicity
profiles at a gas pressure of 100 bar. `nc` is cloud-free; `f2` has cloud
sedimentation parameter 2. The sources use Lodders abundances and rainout;
X=0.7, Z=0.02 denotes the declared Ember composition approximation.

Where a published profile ends above 100 bar, its temperature is continued
adiabatically using Ember's CMS19/DirEOS2021-fit H/He envelope EOS with neutral
metals. Withholding a factor of 1.2 in pressure from each source profile gives
a maximum temperature recovery error of 0.04861%; this is a local continuation
check, not an error bound over the full extension. Depth is integrated from
the source layer where T equals effective temperature, using the published
molecular abundances and constant surface gravity. Continued sections use
a power-law adiabat. This photosphere convention need not equal tau=2/3.

The fixtures test interpolation, derivatives and domain refusal. They do not
establish cloud-model accuracy or select a production stellar boundary.

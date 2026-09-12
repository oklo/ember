# Starting luminosity and the LBA97 evolutionary timescale

The lower main-sequence luminosity in LBA97 can explain much of the slower
hydrogen consumption at the level of a fuel-budget estimate. It does not yet
identify which atmospheric, opacity or EOS prescription caused that luminosity.
An arbitrary cooler initial guess would relax on a thermal timescale; the
relevant difference is the equilibrium sequence maintained by the physics.

The [reproducible numerical comparison](results/lba97_lifetime_scale_v1.json)
uses the checked `evolution_latest.csv` and F77 histories. It does not use the
separate, older `evolution_history.csv`. The original LBA97 PDF and the
Chabrier–Baraffe table are hash-pinned; the latter's Table 2 was visually checked.
No stellar model was rerun for this comparison.

## Main-sequence starting states

| Model | Surface temperature (K) | Radius (solar) | Luminosity (solar) | Luminosity / LBA97 |
| --- | ---: | ---: | ---: | ---: |
| LBA97 | 2228 | 0.1370 | 0.0004169 | 1 |
| Ember | 2766 | 0.1259 | 0.0008362 | 2.006 |
| F77, AJR opacity | 3218 | 0.1175 | 0.001331 | 3.193 |
| F77, Ferguson opacity | 3278 | 0.1163 | 0.001405 | 3.370 |
| Chabrier & Baraffe (1997), 1 Gyr | 2811 | 0.1240 | 0.0008511 | 2.042 |

LBA97 defines main-sequence arrival by nuclear luminosity supplying all surface
luminosity. Ember starts from a static hydrogen-burning structure. The F77
rows use the early luminosity minimum as a nearby comparison, not precisely
the same arrival condition. Its actual age-zero contracting models have much
larger radii and are unsuitable for this comparison. LBA97's radius above is
inferred from its stated luminosity and temperature using Stefan–Boltzmann.
The Chabrier–Baraffe model has solar metallicity and Y = 0.275, slightly
different from Ember's Y = 0.28.
[LBA97, sections 2 and 3](https://doi.org/10.1086/304125),
[Chabrier & Baraffe (1997), Table 2](https://arxiv.org/pdf/astro-ph/9704118).

## Fuel and thermal timescales

A 0.1-solar-mass star with X = 0.7 initially contains 0.07 solar masses of
hydrogen. Using roughly 6e18 erg of deposited energy per gram of hydrogen gives
about 8e50 erg of available nuclear energy. Thus

```text
hydrogen-burning time ~ available nuclear energy / mean nuclear luminosity.
```

The mean is over composition changes, not simply the starting luminosity.
During full convection one can equivalently integrate
`dt ~ -M q_eff dX / L_nuclear(X)`. The effective energy per consumed hydrogen
must account for energy temporarily stored in helium-3 and neutrino losses.
After a radiative core forms, total hydrogen mass replaces central X in this
fuel accounting. Surface luminosity also includes structural energy changes.

The nominal thermal time GM²/(RL) is about 5.5 Gyr for LBA97 and 3.0 Gyr for
Ember's initial model. The gravitational energy scale, about 3e47 erg, is
roughly three thousand times smaller than the nuclear fuel budget. Formation
or an initial thermal mismatch cannot directly supply a multi-trillion-year
clock offset. A persistent different equilibrium luminosity can.

The early clocks have the expected scale. LBA97 reaches its helium-3 maximum
at 1.38 Tyr; Ember at 0.7103 Tyr, a factor 1.943 earlier, close to their
starting luminosity ratio 2.006. The F77 AJR and Ferguson ages are 0.4153 and
0.3799 Tyr, giving factors 3.323 and 3.632, also near their luminosity ratios.
The F77 helium-3 maxima are smaller, so these are approximate stage comparisons.

A constant rescaling does not describe the entire evolution. At X = 0.2034,
the published figure gives roughly 5.6 Tyr, whereas Ember reaches 3.400 Tyr,
F77 AJR 2.507 Tyr and F77 Ferguson 2.124 Tyr. At lower hydrogen abundance,
mixing, opacity, radius and nuclear structure differ further. Ember's complete
nuclear lifetime remains uncomputed.

## A simple structural estimate

For homologous, approximately ideal-gas interiors at fixed mass and composition,
take `rho_c proportional to R^-3`, `T_c proportional to R^-1`, and
`epsilon_pp proportional to rho T^nu`, with nu roughly 4–6. Thermal equilibrium
with `L = 4 pi R² sigma Teff^4` gives

```text
L_nuclear proportional to R^[-(nu+3)]
R proportional to Teff^[-4/(nu+5)]
L proportional to Teff^[4(nu+3)/(nu+5)] ~ Teff^(3.1–3.3).
```

Allowing the radius to adjust therefore moderates the fixed-radius fourth
power. Ember's temperature ratio predicts 1.959–2.029 times LBA97's luminosity;
the measured ratio is 2.006. F77 AJR gives 3.139–3.331, compared with 3.193.
Partial degeneracy, nonideal thermodynamics, screening and non-equilibrium
helium-3 limit this homology argument. Its useful conclusion is the scale and
sign: a modest difference in radius and surface temperature can accompany a
factor of two or three difference in nuclear luminosity without requiring
equally large changes in the nuclear cross sections.

## What was known in the 1990s

LBA97 section 3.1 explicitly acknowledges being underluminous at a given mass
and matching the observed mass–luminosity relation less well than Burrows et al.
(1993). It also reports a better fit to an inferred Hyades HR diagram using
Leggett, Harris & Dahn's (1994) comparison, while emphasizing uncertain
bolometric corrections and temperatures. Agreement with that HR diagram was
not equivalent to agreement with dynamical masses and luminosities. The paper
prioritized the future evolutionary sequence and cited the improved atmosphere
work of Baraffe et al. (1995) and Chabrier, Baraffe & Plez (1996).
[LBA97, section 3.1](https://doi.org/10.1086/304125).

The model used the modern-for-its-time SCVH equation of state, with grey
atmospheres, older molecular/grain opacities, and approximate changes of opacity
as hydrogen was depleted. Its own Table 1 shows cooler and fainter models than
Burrows et al. at several masses. These are known model differences rather
than evidence that every contemporary calculation predicted such a cool
0.1-solar-mass star. LBA97 was accepted in December 1996; the detailed
Chabrier–Baraffe calculation appeared as a preprint in April 1997.

Chabrier & Baraffe's solar-metallicity table predicts 2811–2814 K at 1–10 Gyr,
already close to Ember. Their paper demonstrates the limitations of grey
boundary conditions, but common Eddington approximations generally make
low-mass models hotter. Consequently the word "grey" alone does not explain
LBA97's unusually low temperature. The particular atmosphere/EOS/opacity
combination must be compared with controlled changes.
[Chabrier & Baraffe (1997), sections 2.5 and 4, Table 2](https://arxiv.org/pdf/astro-ph/9704118).

Modern observations strengthen the concern: TRAPPIST-1 is assigned a lower
mass, 0.0898 solar masses, yet has 2566 K and luminosity 0.000553 solar.
Its mass uses an empirical mass–luminosity relation. The nearly 0.1-solar-mass
eclipsing companion EBLM J2114–39 B has radius 0.1250 solar, close to Ember;
that study does not measure its temperature. Metallicity, activity and age
must still be considered when using individual stars.
[Agol et al. (2021), Table 7](https://arxiv.org/pdf/2010.01074),
[Davis et al. (2024)](https://arxiv.org/abs/2312.09156).

The discriminating next comparison is L and R at common composition while
changing one atmosphere/opacity/EOS ingredient at a time. Matching Teff by
hand would conceal the physical cause. A full repeated evolutionary run is
not required to begin those controlled equilibrium comparisons.

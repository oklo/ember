# Electron collisions needed for stellar diffusion

The current coupled comparison contains electron–ion scattering but no
electron–electron scattering. Its use of the full electron energy response
within that collision model does not remove this omission. Both chemical
drift and heat transport must be recalculated when the collision model changes.

[Daligault (2016)](https://doi.org/10.1063/1.4944392), section III, gives the
linearized quantum Landau operator, its reciprocal collision brackets and
conservation properties. Its local shifted Fermi distribution must be a null
mode. This provides useful independent checks for an implementation, but the
small-angle approximation needs attention at strong degeneracy.

[Shaffer and Starrett (2020)](https://arxiv.org/abs/2002.00928) combine that
approach with scattering in an effective interaction potential. Their results
show that electron–electron collisions matter in low-charge plasmas, including
temperatures below the Fermi temperature. They also identify a limitation of
the small-angle treatment of strongly degenerate heat transport.
[Blouin et al. (2020)](https://arxiv.org/abs/2006.16390) apply this work to
hydrogen and helium white-dwarf envelopes. These references support testing
the missing collision physics rather than dropping it based on degeneracy
alone; they do not provide all H/He diffusion cross coefficients directly.

Two 2026 preprints are especially relevant:

- [Babati et al., transport results](https://arxiv.org/abs/2606.02881) compare
  a complete quantum collision treatment with electron–ion-only results over
  classical and degenerate conditions. The method includes electrical,
  thermal and cross responses and is intended for reusable tables.
- [Babati et al., kinetic derivation](https://arxiv.org/abs/2606.02890) supplies
  the companion Chapman–Enskog treatment of the Uehling–Uhlenbeck equation.
  Its abstract and source identity are verified; the detailed collision
  brackets still need to be read and independently checked before use.

These preprints offer a route to testing the small-angle approximation against
the full Pauli-blocked collision integral. They do not by themselves validate
Ember's partly degenerate H/He mixture or its nonideal thermodynamic forces.
The implementation should first recover the existing electron–ion-only
results, then the classical Spitzer limit and a strongly degenerate limit,
while checking momentum conservation and nonnegative entropy production.
The drift and heat coefficients should come from the same calculation.

Primary PDFs and source hashes are retained in
`/tmp/ember-electron-collision-literature-v1/sources.json`. No author contact,
external calculation or large simulation was requested.

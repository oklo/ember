# Coupled ion and electron heat comparison

The prototype in [ion_electron_transport.py](../scripts/ion_electron_transport.py)
combines classical ion collision moments with the checked elastic electron
mixture response. It retains independent ion heat variables and zero baryonic
mass flux and electron current. Metals are stationary but exchange heat.
No stellar abundance evolution or selected conductivity is changed.

For equilibrium electrons at the ion temperature, the leading Brownian
ion operator has constant velocity drag and diffusion related by thermal
equilibrium. With dimensionless velocity c = sqrt(m_i/kT) v, the drift
polynomial is c_z and the residual-heat polynomial is c_z(c²-5)/5. Gaussian
averages give unit drift normalization, zero number current for the heat
polynomial, and unit reduced-heat normalization. The quadratic gradient cost
of the heat polynomial is 6/5 that of drift, with zero cross cost.
Consequently its contribution is (6/5) K_ie r_i², where K_ie is the
unrelaxed displaced-electron resistance. It is not obtained from conductivity
or from relaxing each electron-ion pair independently.

This is the leading heavy-ion, equilibrium-bath approximation. Electron–electron
collisions, higher-order recoil, and additional interacting-mixture corrections
remain absent. The electron part uses prescribed common-screening Born
scattering. Neither this approximation nor fully stripped metal charges are
accepted for general stellar evolution.

The [first audit](results/ion_electron_transport_v1.json) retains 214 passing
checks but is **incomplete and reports failure**: six of twelve physical
layer/screening cases require ion collision strengths beyond the retained
table's upper limit of 100. The largest requested strength is 187.5. No
extrapolation or fitted substitute was used. All six completed physical cases
and their source hashes are retained for reuse.

Independent velocity-space Gaussian integration verifies the Brownian heat
term. Finite-mass classical Burgers matrices approach the new expression as
the electron/ion mass ratio shrinks, including a trace-hydrogen control.
The completed physical cases test heat and element responses, mass/current
constraints, positive entropy production, reciprocity, numerical energy-scale
independence, and the variational effect of retaining full electron energy
dependence. The small quadrature errors do not bound missing physical effects.

The prototype also implements the identity

```text
Q' = h_transport dot j - kappa_at_zero_element_flux grad T,
Q = Q' + h_EOS dot j.
```

The zero-element-flux conductivity is computed from a Cholesky pivot of the
normalized response rather than subtracting nearly equal heat terms. Its
reconstruction agrees with the direct collision solution in all completed
cases. This separates conductive and element-associated heat; it does not
authorize adding another full heat flux to the conduction already in Ember.

A [separate table extension](results/ion_collision_table_extension_v1.json)
adds five nodes, covering collision strengths through 205.4. All 193 tested
queries in the original range remain byte identical. The extension covers
all 844 saved layer and screening combinations; independent interpolation
comparisons differ by at most 1.532e-7.

The [completed audit](results/ion_electron_transport_v2.json) passes all
412 checks in twelve physical cases. It reuses the 214 passing checks and
six completed cases, calculating only the six missing cases. The first
report and original collision table remain intact.

Electron–electron collisions, higher-order recoil and actual EOS-driven
stellar fluxes remain to be assessed. These results do not yet select a
conductivity or evolve stellar abundances.

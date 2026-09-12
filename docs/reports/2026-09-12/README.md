# Ember: the long life of a 0.1-solar-mass star

[Working paper PDF](ember_status_and_future.pdf),
[LaTeX source](ember_status_and_future.tex), and
[build and source record](validation.json).

The 20-page paper describes the calculated track through **3.890 trillion
years**, compares it with LBA97 and observed low-mass stars, and ends with a
four-page timeline through conditional nucleon decay. The atmosphere discussion
includes the accepted **300-model** warm grid. The added opacity and element
separation discussions describe the remaining physics needed for further
evolution. The diffusion discussion includes the assembled 152-table EOS,
102 independent chemical-derivative comparisons, the checked force
calculation and selected derivatives when another species is exactly absent.
The saved stellar temperature gradients show why thermal diffusion needs
explicit assessment. Independent enthalpy and coupled classical collision
checks verify the associated energy transport. Electron heat calculations
compare a single heat variable with the full energy dependence of elastic
scattering from fixed ions. Applied to 422 saved hot layers, the single-variable
conductivity is 27.82–81.43% of the full-energy value. A checked reduction to
a small matrix retains the energy dependence for this collision model;
a complete mixture transport prescription remains required. These are not
error estimates for the conduction used on the plotted track.
The computing section gives measured
EOS query and loading costs.
The luminosity discussion adds the analytic fuel-budget comparison with LBA97
and the independent Chabrier–Baraffe model published in 1997. Applying the
conditional transport model to the saved stellar gradients gives provisional
H/He drift estimates and a 26.32–27.61% mass-weighted thermal contribution to
hydrogen velocity relative to its nonthermal value. Electron–electron
collisions and conservative stellar coupling remain required.
These separate calculations have not extended the plotted track.

The figures and lifetime calculations retain their verified inputs. Their
[data, plotting scripts and checks](../2026-09-11/README.md) remain in the
September 11 archive; this directory contains copies of only the figure and
LaTeX files needed to compile the paper. The validation record identifies
those copies and the source reports by SHA256. The pale F77 comparison is
available among the supplementary figures in that archive.

From this directory, rebuild the PDF with:

```sh
tectonic ember_status_and_future.tex
```

The PDF has been checked for missing references, text overflow and excessive
numeric precision in the prose. All 20 pages were rendered and inspected. Pages 1–3 match the preceding
verified PDF pixel for pixel; the added discussion changes pagination
thereafter. The timeline occupies pages 17–20.
The figures retain their common opacity scale, radius-scaled
track points and captions without plot titles. The September 11 PDF remains
the archive for that day; revisions on September 12 replace this day's files.

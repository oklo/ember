#!/usr/bin/env python3
"""Carry a cold native endpoint to its first downward crossing of 1 K with the reduced cold model.

    python3 -B scripts/solar_grid_v2/tail.py CAMPAIGN MASS_HUNDREDTHS

Generalizes out/cold-depletion-nov15/prepare.py and out/opus-cold-validation-nov15/extension/prepare.py,
which were tied to the Z = 0.02, 0.10 Msun run. Every star-specific number comes from the track's
last native checkpoint and history row. The reduced model is out/solar-1k-grid-nov17/m0100-cold
(cold_tail); its approximations are in that directory's docs/APPROXIMATIONS.md.
"""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import time

from track import Track, last_row, save


def export_anchor(checkpoint, row, initial_Z, dst):
    lines = Path(checkpoint).read_text().splitlines()
    o = 9 + int(lines[8])
    h = lines[o].split()
    n, mass, age, env = int(h[0]), float(h[1]), float(h[2]) / 31557600, float(h[6])
    rows = [list(map(float, l.split())) for l in lines[o + 1:o + 1 + n]]
    w = [((r[0] - rows[i - 1][0]) / 2 if i else r[0]) + ((rows[i + 1][0] - r[0]) / 2 if i + 1 < n else env)
         for i, r in enumerate(rows)]
    assert abs(sum(w) / mass - 1) < 1e-12
    # Sommerfeld electron and Debye ion heat-capacity coefficients on the same shells.
    k, mc2, lam, amu = 1.380649e-16, 8.18710565e-7, 3.8615927e-11, 1.66053906660e-24
    gamma = debye = 0.
    for i, (r, dm) in enumerate(zip(rows, w)):
        x, x3, x4 = r[7:10]
        z = sum(r[10:15])
        rho = math.exp(r[2])
        ne = rho * (x + 2 * x3 / 3 + x4 / 2 + z / 2) / amu
        pf = lam * (3 * math.pi ** 2 * ne) ** (1 / 3)
        gamma += math.pi ** 2 * k * k / mc2 * math.sqrt(1 + pf * pf) / (pf * pf) * ne / rho * (dm + (.56 * env if i == n - 1 else 0))
        for share, a, q in [(x, 1, 1), (x3, 3, 2), (x4, 4, 2), (z, 16, 8)]:
            debye += dm * 233.8 * 8.314462618e7 * share / a / (.45 * 7.83e6 * q / a * math.sqrt(rho / 1e6)) ** 3
    area_sigma = row['luminosity_Lsun'] * 3.828e33 / row['Teff_K'] ** 4
    with open(dst, 'w') as f:
        f.write(' '.join(map(repr, [n, age, mass, env, math.exp(rows[-1][1]), area_sigma, initial_Z * mass, gamma, debye,
                                    row['central_T_K'] / row['Teff_K']])) + '\n')
        for r, dm in zip(rows, w):
            f.write(' '.join(map(repr, [r[0] / mass, dm, r[0], math.exp(r[1]), math.exp(r[2])] + r[7:19])) + '\n')
    return age


def main(root, mass):
    t = Track(root, mass)
    g = t.grid
    checkpoint, row = t.checkpoint()
    out = t.dir / 'tail'
    out.mkdir(exist_ok=True)
    age = export_anchor(checkpoint, row, g['initial_Z'], out / 'anchor.dat')
    begun = time.time()
    with (out / 'run.log').open('w') as log:
        subprocess.run([g['cold_tail_binary'], 'prefix=tail', 'anchor=anchor.dat', 'eos=phys', 'burn=mixed',
                        'target_teff=1.0', 'overshoot=0.95', 'profiles=1'], cwd=out, stdout=log, stderr=subprocess.STDOUT, check=True)
    with (out / 'tail.csv').open() as f:
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
    i = next(i for i, r in enumerate(rows) if r['Teff_K'] <= 1)
    a, b = rows[i - 1], rows[i]
    wgt = -math.log(a['Teff_K']) / math.log(b['Teff_K'] / a['Teff_K'])
    crossing = a['age_yr'] * math.exp(wgt * math.log(b['age_yr'] / a['age_yr']))
    result = dict(mass_Msun=mass / 100, native_endpoint_age_yr=age, native_endpoint_Teff_K=row['Teff_K'],
                  first_tail_Teff_K=rows[0]['Teff_K'], crossing_1K_age_yr=crossing, wall_seconds=time.time() - begun,
                  checkpoint=str(checkpoint), qualification='Reduced cold-structure model below the native endpoint; provisional.')
    save(out / 'result.json', result)
    print(json.dumps(result, indent=1))


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]))

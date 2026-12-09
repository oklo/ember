# Solar grid control plane, version 2

One driver, one configuration, one table set for every mass. Started 2026-12-07 to replace
`scripts/solar_grid/`, whose per-checkpoint atmosphere fits left the 0.10 M☉ track waiting for
88% of its wall time.

## Run a track

    python3 -B scripts/solar_grid_v2/track.py out/solar-grid-v2-dec07 10     # 0.10 M☉

The driver is restartable: run the same command again and it continues from the last accepted
checkpoint. Create `STOP` in the campaign or track directory to pause after the current model.

Each track directory (`tracks/mNN/`) holds:

- `status.json`: live state, including stellar years per elapsed hour (idle time included).
- `progress.csv`: one row per solver segment.
- `events.jsonl`: failures, remedies and stage changes.
- `segments/NNNN/`: the solver's own output, the exact configuration used and `completion.json`.

## Settings: `grid.json` in the campaign directory

- `base_config` plus `overrides`: the configuration every mass shares.
- `birth`: starting radius and effective temperature per mass.
- `stages`: ordered configuration changes, each with the condition that ends it.
- `remedies`: configuration changes applied once when a stop reason matches a pattern.
- `approximations`: plain statements of what is being approximated. Keep this current.

## Policy

1. A budget stop continues from the last accepted model.
2. A failed stop retries from the last accepted model with a recent healthy step (the largest of the
   last ten accepted), then 0.1, 0.01 and 0.001 of it. The solver's own next step is not trusted
   after a failure because it may have collapsed against a table edge.
3. If a listed remedy matches the stop reason it is applied once.
4. Otherwise the track is marked `needs attention` and the driver exits.

The driver never builds tables. If a star leaves table coverage, extend the shared table for all
masses, as a function of (Teff, log g, X, Z) only.

## Solver

`out/solar-grid-v2-dec07/source` is a copy of `out/opus-cold-continuation-nov06/source` with two
changes, both marked `v2` in the source:

- `atmosphere_fixed_metal.hpp`: the fixed-metallicity lookup allowance is raised from 1% to 25% of
  the table metallicity, and where a table does not cover the surface hydrogen abundance, a value
  up to 0.01 above a table hydrogen node is looked up at that node. This lets the archived Z = 0.02 atmosphere family serve a
  Z = 0.0165 star.
- `evolution_checkpoint.hpp`: `EMBER_ADOPT_CHECKPOINT=1` carries a physical state across a
  deliberate configuration change. The driver sets it only for the first segment after a stage
  change or remedy.

# M4-47 The slow mode of Earth's coupled loop with the Ekman overturning

- Status: draft
- Milestone: M4
- Depends on: M4-49
- Crates: kuniumi-sim (stages/climate: coupling, energy_balance)
- Design: 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

Earth's coupled loop with the Ekman overturning settles in about as many
years as it did without it, so that the Climate stage costs about what it
did before it took the overturning (ticket M4-49).

## Scope

Found in M4-43's refinement (the owner's decision, 2026-11-30; M4-43's
"The refinement" gives the prototype's numbers): with the overturning in
the stage, Earth's coupled loop, never relaxed, takes 56 years on 40,000
cells and 46 on 10,000 (19 and 16 without the overturning, ticket M4-38),
its slowest mode falling by about 0.87 a year (from 10⁻³ K to 10⁻⁵ K in 32
years on 40,000 cells, against 6 without it), so the stage takes about
2.5–3 times as long; M4-43's implementation, which M4-49 takes, raised
the tests' bounds to 70 years.

In:
- Why the mode is slow (the deep ocean's heat returned by area, the
  upwelling's feedback on the circulation, the frozen seas' partial
  years).
- An acceleration of the loop that is never relaxed: for example
  Anderson's acceleration of M4-44 from the start, or an extrapolation of
  its slow mode as the extrapolation of the year's change of M4-29; its
  fixed points the loop's, Earth's state within the loop's tolerance of
  M4-49's, every planet of the bounds tests still settling at seeds 1 to 3.
- The bounds of M4-49 (Earth's loop within 70 years) brought back towards
  those before it, where they hold.

Out:
- Earth's loop on finer grids, which does not settle (M4-48).
- The hot water worlds on finer grids (M4-46).
- The warm pool (M4-41).

## Implementation notes

To be refined from M4-43's and M4-49's Results: the yearly changes and
residuals of Earth's loop on 1,000, 10,000 and 40,000 cells, and the
planets of the bounds tests whose loops are slow with the overturning.
M4-43's traces: `out/M4-43/branch/logs/trace_earth40k.txt`.

## Acceptance criteria

- [ ] Earth's coupled loop with the overturning settles within 30 years on
      10,000 and 40,000 cells (seed 1), within 10⁻³ K of the loop run on to
      10⁻⁵ K, its calibration of M4-49 kept within its targets.
- [ ] Every planet of the bounds tests settles at seeds 1 to 3, every value
      finite.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim coupling
```

## Result

_(filled in when the ticket is implemented)_

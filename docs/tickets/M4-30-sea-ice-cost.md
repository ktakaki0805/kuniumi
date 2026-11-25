# M4-30 The cost of the sea ice

- Status: draft
- Milestone: M4
- Depends on: M4-29
- Crates: kuniumi-sim (stages/climate: energy_balance, sea_surface; multigrid, sparse), kuniumi-cli (tests: golden values)
- Design: 気候モデル / 計算の流れ; 実装ロードマップ / 計算コストの目安
- Decisions: D-08, D-22

## Goal

The Climate stage takes at most 3 times as long as in M4-10 again, its
periodic states unchanged within the solvers' tolerance.

## Scope

In (split from M4-29 with the owner, 2026-11-25; the prototype of M4-29,
patch and logs in the git-ignored `out/M4-29/prototype/`):
- The cost on `main` before M4-29 (10,000 cells, Earth, seed 1, release):
  the Climate stage 81.4 s (M4-10: 8.6 s), the energy balance 22.9 s (20
  years), the coupled loop 57.8 s (22 years), the moisture 0.7 s. The
  energy balance takes 2.70 Newton iterations a sub-step, each building a
  matrix with the winter inversion's shares and its coarse levels (11.2 s
  in all) and solving it (10.5 s, 7.3 conjugate-gradient iterations a
  solve); the coupled sea surface 2.72, the builds 11.5 s, the return's
  `z` 24.4 s (3,139 solves to 10⁻¹², 8.3 iterations each), the solves
  15.4 s. On 40,000 cells 326 s (M4-10: 40 s).
- B1 (both models): under ice or the winter inversion, the hierarchy of
  the first iteration of a month that needs one is kept for the month's
  iterations and sub-steps, each iteration's own matrix on the finest
  level (as the sea surface's twelve months share one hierarchy, M4-05).
- B2 (sea surface): under ice the return is solved inside BiCGSTAB, whose
  operator is `A − s uᵀ` (a matrix–vector product and a dot product), with
  the multigrid of `A` as the preconditioner, instead of Sherman–Morrison
  with a new `z = A⁻¹ s` (another solve) in each iteration; the open-water
  path keeps its `z`, bit for bit.
- B3 (both models): the Newton iteration of sub-step `s` starts from the
  pieces of `T + (T_{s+1} − T_s)` of the year before (read from the
  balance step's record of the sub-steps' starts before it is
  overwritten, no new memory), where the year before was recorded; the
  month's extrapolation as now otherwise (the first year, a year's last
  sub-step, runs without the step).
- B4 (sea surface): each month's open-water `z` is computed the first
  time that month's plain path is taken, not in `SeaSurfaceModel::new`
  (on Earth some cell is under ice in every month, so the 12 `z` of each
  year's model, about 2 s on 10,000 cells, are never used).

Out:
- The periodic-state solver (M4-29) and the 8-hour planets (M4-31).

## Implementation notes

To be refined. The prototype of M4-29 measured (10,000 cells; the
extrapolation of M4-29, A + F, with the hold by memory in two rows):

| | EB | coupled loop | stage |
| --- | --- | --- | --- |
| `main` | 22.9 s (20 years) | 57.8 s (22 years) | 81.4 s |
| B1 | 16.4 s | 58.0 s | 75.1 s |
| B1 + B2 | 16.4 s | 27.4 s | 44.5 s |
| B1 + B2 + B3 | 10.0 s | 18.1 s | 28.8 s |
| B1–B3 + A + the hold by memory (θ = 0.5) | 7.4 s (14 years) | 15.0 s (17 years) | 23.1 s |
| B1–B3 + A + F | 7.4 s (15 years) | 14.7 s (19 years) | 22.8 s |

On 40,000 cells B1–B3 with A + F 95.6 s (EB 30.4 s, 13 years; coupled
61.4 s, 18 years; moisture 3.8 s): 2.65 times M4-10 on 10,000 cells and
2.4 times on 40,000. B3 cuts the Newton iterations from 2.70 to 1.76 a
sub-step (EB) and 2.72 to 1.75 (coupled), B1 the builds from 2,594 to
240 (EB, 20 years) at 24 % more conjugate-gradient iterations, B2 the `z`
solves from 3,139 to the 265 of the months' open-water systems at 7 % more
BiCGSTAB iterations.

- With A and B1–B3 the sea surface's run to 10⁻⁷ K took 233 years, its
  changes near 10⁻⁶ K for most of them (the solves' tolerance of 10⁻¹⁰
  with starts that depend on the year before): the tests' reference runs
  to 10⁻⁶ K, under a percent of their bounds, or a tighter tolerance for
  the iced solves, to be decided in the refinement.
- Tests: B2 against Sherman–Morrison on a hand system and on Earth's
  sub-steps (within the solver's tolerance); a sub-step with B1 and B3 the
  same step as without them (within the tolerance, its budget closing to
  10⁻⁵ W/m², settled); the golden values again (world-breaking, within
  the tolerance).

## Acceptance criteria

- [ ] The Climate stage (Earth, seed 1, release, this machine) at most 3
      times as long as in M4-10 on 10,000 and 40,000 cells (8.6 s and
      40 s: at most 26 s and 120 s), measured also on 160,000 (215 s in
      M4-10).
- [ ] Every periodic state of the climate tests the same as before within
      the solvers' tolerance, every sub-step's budget closing as now.
- [ ] `mise run ci` passes.

## Verification

Timing of `stages::climate::climate` alone (a scratch test, one run at a
time) at 10,000, 40,000 and 160,000 cells against `main`.

## Result

_(filled in when the ticket is implemented)_

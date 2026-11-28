# M4-38 The frozen seas of the mixed layer on thin, fast and cold planets

- Status: draft
- Milestone: M4
- Depends on: M4-37
- Crates: kuniumi-sim (stages/climate: sea_surface, coupling)
- Design: 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

The periodic states of the two layers reach their tolerance on the thin,
fast and cold planets about as soon as the single layer's with its partial
years (M4-32 to M4-34).

## Scope

Found in M4-35's prototype (its "Findings", 5):
- The two layers run no partial years (M4-12: with the other cells held, a
  frozen sea's surface coupled to its air only through `γ` is bistable on
  the sea's ramp, whose ice–albedo feedback of about 70 W/m² over 1.8 K
  exceeds `γ + B` = 25.5 W m⁻² K⁻¹, so Earth's partial years did not
  settle).
- Without them: 8-hour days at 0.1 bar and obliquity 60° (10,000 cells,
  seed 1), the sea surface alone from its warm start 91 years (the single
  layer with partial years 33), the coupled loop 55; corner 96 of the bounds
  tests (1,500 km, 8-hour days, a 90-day year, 400 W/m², all ocean,
  10 bar) 99, 100 and 100 years at seeds 3, 1 and 2 (10 with the single
  layer's partial years), at the edge of `MAX_YEARS`.

In:
- An acceleration of the retreat of the two layers' ice edge (a variant of
  the partial years that does not lock the edge, or another), its periodic
  state unchanged; measured on those planets, Earth and the bounds tests.

Out:
- The ice's thickness and motion.

## Implementation notes

To be refined after M4-37, with its measured years.

## Acceptance criteria

- [ ] The 60° planet's sea surface (10,000 cells) periodic within 40 years
      with the two layers; corner 96 well within `MAX_YEARS`.
- [ ] Earth's periodic states unchanged within their tolerance.
- [ ] `mise run ci` passes.

## Verification

The tests of the slow sea surfaces and the bounds tests.

## Result

_(filled in when the ticket is implemented)_

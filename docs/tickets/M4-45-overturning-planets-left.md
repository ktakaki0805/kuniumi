# M4-45 The Ekman overturning on the hot, fast water worlds: the planets left

- Status: draft
- Milestone: M4
- Depends on: M4-44
- Crates: kuniumi-sim (stages/climate: sea_surface, sea_surface/two_layer, energy_balance (the balance step), coupling)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

With the Ekman overturning of M4-36, the deep water of M4-44 and its
acceleration of the coupled loop, the coupled loop of every planet of the
bounds tests settles, so that the Climate stage can take the overturning
(M4-43).

## Scope

Split from M4-44 by the owner (2026-11-30; M4-44's "The refinement" gives
the prototype's numbers, its "The owner's decision" the split): M4-44
lands the deep water `T_d` (the coldest annual-mean water, at least `T_fz`
and at most 647.096 K) and the guarded Anderson acceleration of the relaxed
loop with the overturning; this ticket the planets those leave unsettled.

In:
- **The hot water worlds of 10 bar and 8-hour days**, corners 112–115 of
  the bounds tests, which settle at seed 3 but not at every seed (M4-44's
  prototype at the fit: corners 112, 113, 114 at seed 1 and 112 at seed 2;
  at the stage: 112, 113, 115 and 122 at seed 1 and 112 at seed 2). Held at
  its own fixed point the deep water settles corner 112 (M4-44, "The
  reference's slow mode"): `T_d` solved with the year (for example in the
  balance step, whose annual operator would take the coldest cell's shift
  as a rank-one column) and a more robust accelerator are the directions
  M4-44 left open.
- **The slow monotone mode of corners 57 and 59 at seed 1** (13,000 km,
  a 10-year orbit, 0.1 bar, frozen seas): never relaxed, their change
  falls by about 4 % a year; the acceleration started late settles them
  there but costs them seed 3 (M4-44, A3).
- The guards of M4-44's acceleration that its review left (`coupling`,
  "Relaxation"): a step bounded from above (a refusal above a multiple of
  the largest value of the iterate and its image; none of the 3,482 steps
  of the review's scans came near 2×), and the deep water's own residual
  in the loop's stopping test once accelerated.
- The coupled loops of the bounds planets measured with the stage's `A`
  and `D` and with those of M4-40's fit (203.0 W/m², 0.400 W m⁻² K⁻¹).

Out:
- The Climate stage with the overturning, `A` and `D` fitted again: M4-43.
- The warm pool and the east–west structure of the cold tongue: M4-41.

## Implementation notes

To be refined from M4-44's prototype (`out/M4-44/proto/`, its `README.txt`
and hooks) and its Result. The stage keeps the overturning off until M4-43,
so its worlds are unchanged unless a fix also touches the path without the
option (to be stated, with its golden values, if so).

## Acceptance criteria

- [ ] Every planet of the bounds tests (Earth, the 128 corners and the 6
      orbit planets; 1,000 cells, seeds 1 to 3) settles in the coupled loop
      with the overturning, every value finite (a scan recorded in the
      Result; a committed test on the worst planets).
- [ ] Earth's coupled loop with the overturning keeps M4-36's criteria;
      golden values unchanged or recorded again as stated.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim sea_surface
cargo test --release -p kuniumi-sim coupling
```

## Result

_(filled in when the ticket is implemented)_

# M4-40 The Climate stage with the Ekman overturning

- Status: draft
- Milestone: M4
- Depends on: M4-36
- Crates: kuniumi-sim (stages/climate), kuniumi-cli (tests: golden values)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ; 気候モデル / 較正：地球を正解として使う
- Decisions: D-08, D-22

## Goal

The Climate stage runs the sea surface with the Ekman overturning of M4-36,
so that generated worlds have its tropical ocean heat transport and cold
equatorial band, with `A` and `D` fitted again on its coupled state.

## Scope

Split from M4-36 by the owner (2026-11-29).

In:
- `SeaSurfaceParams::earth()` with `ekman_overturning` on.
- `A` and `D` of the model with currents fitted again on the coupled state
  of the Earth-parameter world (40,000 cells, seed 1) to M4-17's targets
  (M4-36's probes: `A` about 203.0 W/m², `D⊕` about 0.40 W m⁻² K⁻¹, the
  ocean now carrying part of the heat `D` stood for); the precipitation and
  the gust speed checked as in M4-37.
- The bounds tests (the coupled loop of Earth slows from 19 to about 45
  years in M4-36's probes), the golden values of the sea surface, the
  moisture, the stage and the CLI's world (world-breaking), the timing of
  the stage at 10,000, 40,000 and 160,000 cells and the memory of the
  months' transports at 650,000 cells, the design document's rows 海流,
  海面水温 and 較正, the maps in `out/M4-40/`.

Out:
- The warm pool and the east–west structure of the cold tongue (M4-41).

## Implementation notes

To be refined from M4-36's Result.

## Acceptance criteria

- [ ] Earth's coupled state with the overturning meets M4-17's targets
      with `A` and `D` fitted again; M4-36's criteria (the cold equatorial
      band, the tropical heat transport) hold in the stage.
- [ ] Every planet of the bounds tests finite and settled or listed with
      its warning.
- [ ] Golden values recorded again; timing recorded; maps viewed.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim climate
cargo test --release -p kuniumi-sim bounds
```

## Result

_(filled in when the ticket is implemented)_

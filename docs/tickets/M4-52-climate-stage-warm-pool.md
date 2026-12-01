# M4-52 The Climate stage with the warm pool

- Status: draft
- Milestone: M4
- Depends on: M4-41
- Crates: kuniumi-sim (stages/climate: circulation, sea_surface, coupling, the stage's documentation and tests; the bounds tests' documentation in lib.rs), kuniumi-cli (tests: golden values)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ; 気候モデル / 較正：地球を正解として使う
- Decisions: D-08, D-22

## Goal

The Climate stage runs with the trades' equatorial easterly and the
thermocline of M4-41, so that generated worlds have a warm pool in the west
of their large oceans and a cold tongue in the east, with `A` and `D`
fitted again on the coupled state.

## Scope

Split from M4-41 by the owner (2026-12-01; M4-41's "The owner's
decision"). M4-41 builds the two as options, off in the stage, and measures
them in the coupled loop of the calibration world (the Earth-parameter
world of seed 1, 40,000 cells): in its prototype the large ocean's equator
29.49 °C in its western third and 23.41 °C in its eastern, the coupled
state at 287.70 K with a `P₂` coefficient of −30.17 K and its worst band
6.30 K from the targets (M4-41's "Findings").

In:
- `CirculationParams::for_planet` with the equatorial easterly and
  `SeaSurfaceParams::earth()` with the thermocline (the Climate stage's
  models; the single layer and the coastal upwelling without them).
- `A` and `D` (and `U_g` if the precipitation leaves its target) fitted
  again on the coupled state (M4-17's targets: 288.0 ± 0.3 K, `P₂`
  −28.0 ± 0.5 K, every 10° band within 5 K, 1.0 ± 0.1 m/yr, 25 ± 3 kg/m²);
  M4-41's warm pool and M4-36's criteria measured again in the stage.
- The bounds tests (Earth, the 128 corners, the 6 orbit planets; 1,000
  cells, seeds 1 to 3) and M4-38's off-box scan with the options; the
  tests whose bounds change, each with its measured value; the
  thermocline's limitations found in M4-41's review (finding R1-3) measured
  on them: its depth is unbounded (−216 m to +362 m on a planet under
  2,500 W/m² with 10 bar, −26 m on the smallest planet; `κ(h)` saturates),
  and its water warms a mixed layer colder than it.
- The golden values (world-breaking), the stage's timing on 10,000, 40,000
  and 160,000 cells against `main`, the maps against `main`.
- The design document's rows 地上風, 海流, 海面水温 and the sections
  計算の流れ and 較正.

Out:
- Interannual variability (ENSO): the model is periodic.
- The Ekman overturning's strength on other worlds (M4-50).

## Implementation notes

To be refined when M4-41 has landed: M4-41's Result gives the options'
API, their measured coupled states and the prototype's numbers.

## Acceptance criteria

- [ ] Earth's coupled state in the stage (40,000 cells, seed 1, release)
      meets M4-17's targets with the refitted `A` and `D`, and M4-41's warm
      pool criterion (bound to be set from M4-41's Result).
- [ ] Every planet of the bounds tests finite and settled or listed with
      its warning, at seeds 1 to 3 (release and debug at seed 3).
- [ ] Golden values recorded again after the tests and the maps; the
      design document's rows updated.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim climate
cargo test --release -p kuniumi-sim bounds
cargo test --release -p kuniumi-cli generate
```

## Result

_(filled in when the ticket is implemented)_

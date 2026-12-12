# M4-69 The top-of-atmosphere budget of the polar caps

- Status: draft
- Milestone: M4
- Depends on: M4-68
- Crates: kuniumi-sim (stages/climate: energy_balance, sea_surface)
- Design: 気候モデル / 構成要素; 気候モデル / 較正：地球を正解として使う
- Decisions: none

## Goal

The polar caps' outgoing longwave radiation and the heat they take from
the transport are closer to the observed on Earth's relief, so that their
temperatures are right for the right reason.

## Scope

Found by M4-68 (its Result gives the numbers and the charts), on 40,000
cells against the NCEP/NCAR Reanalysis 1 (whose planet reflects too much,
D-16, so the absorbed sunlight is compared by its shape):

- Antarctica: since M4-62 the plateau's absorbed sunlight is within
  1.2 W/m² of the reanalysis at 72.5–82.5° S, but the caps emit 13–21 W/m²
  more poleward of 70° S in the annual mean (17–28 W/m² in July, in the
  dark), and take 12–30 W/m² more from the transport. The reported
  surface matches through the surface inversion (M4-62), which lowers
  only the 2 m air: the column that emits `A + B (T − T₀)` stays about
  10 K warmer than the reanalysis's emission implies.
- The Arctic: in July poleward of 72.5° N the model absorbs 29–83 W/m²
  more than the reanalysis (the global offset is about 17 W/m²), in
  January it emits 25–30 W/m² less; with M4-63 (the northern winter).

In:
- The cause on Earth's relief and a documented change (for example the
  emission of a cold column under an inversion, or the transport into the
  caps), with its source; the budget and the temperature scores of
  `kuniumi calibrate` before and after, every threshold of M4-60 met.

Out:
- The northern continents' winter (M4-63), unless the cause is shared.

## Implementation notes

To be refined.

## Acceptance criteria

- [ ] The caps' outgoing longwave radiation and transport closer to the
      reanalysis by an amount agreed with the owner, on 40,000 cells;
      every threshold of M4-60 met.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo run --release -p kuniumi-cli -- calibrate --data data/earth --out out/M4-69/40k
```

## Result

_(filled in when the ticket is implemented)_

# M4-62 The cold of the Antarctic plateau

- Status: draft
- Milestone: M4
- Depends on: M4-61
- Crates: kuniumi-sim (stages/climate: energy_balance)
- Design: 気候モデル / 構成要素; 気候モデル / 較正：地球を正解として使う
- Decisions: none

## Goal

The surface of a high ice sheet is as cold as observed: the Antarctic
plateau's annual mean within a few kelvin of the reanalysis on Earth's
relief, instead of about 10 K too warm.

## Scope

Found by M4-60 (its Result gives the numbers): after the tuning within
published ranges, the zonal means from 67.5° S to 87.5° S remain the
largest temperature errors on Earth's relief, about +4 to +12 K in the
annual mean and more in the southern winter, and they alone keep the
annual temperature RMS near its threshold. No parameter within its range
removes them: the model's surface is its sea-level temperature less 6.5
K/km, under a zonal-mean planetary albedo of snow and ice (0.55–0.6),
while the plateau has a surface albedo near 0.8 and a strong surface
inversion, most of the year in the dark.

In:
- The cause on Earth's relief (the plateau's energy budget in the model
  against the observed: absorbed sunlight, outgoing longwave radiation, the
  transport into it) and a documented change (for example the albedo of
  permanent ice on high land, or the inversion's lapse rate over it), with
  its source.
- The scores of `kuniumi calibrate` before and after, every threshold of
  M4-60 still met.

Out:
- The sea ice around Antarctica, unless the cause lies there.

## Implementation notes

To be refined.

## Acceptance criteria

- [ ] The Antarctic bands' annual and July errors reduced, by an amount
      agreed with the owner, on 40,000 cells; every threshold of M4-60 met.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo run --release -p kuniumi-cli -- calibrate --data data/earth --out out/M4-62/40k
```

## Result

_(filled in when the ticket is implemented)_

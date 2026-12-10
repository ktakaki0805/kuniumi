# M4-66 The warm pool and the dry subtropical land under the Earth-tuned climate

- Status: draft
- Milestone: M4
- Depends on: M4-61
- Crates: kuniumi-sim (stages/climate: energy_balance, sea_surface, moisture), kuniumi-cli (calibrate)
- Design: 気候モデル / 構成要素; 気候モデル / 較正：地球を正解として使う; 検証方法
- Decisions: D-16

## Goal

The Earth-tuned climate keeps a warm pool in the west of the large oceans
and a cold tongue in their east as strong as observed, and dry land at
15–35°, measured on Earth's relief against observations and on the
generated worlds.

## Scope

Found by M4-61 (its "Exploration" gives the numbers; the owner's decision
of 2026-12-10, option 1): with the values tuned on Earth's relief by M4-60
as the defaults, on the Earth-parameter world of seed 1 (40,000 cells)
the large ocean's equator is 2.77 K warmer in its western third than in
its eastern third (5.72 K before; observed about 29–30 °C against
24–25 °C in the Pacific), its eastern third at 25.37 °C, and the land of
15–35° N receives 1.112 times the land's mean precipitation (0.36
before), against the design's dry belts at 15–35° (検証方法, 乾燥帯の分布).
Neither the air–sea exchange `γ` nor the loop's start causes it: with `γ`
at 23.4 the contrast is +2.71 K, with the energy balance without currents
tuned too +2.82 K; it is the coupled state's tuned energy balance (`A`,
`D`, the albedos, `g`). M4-61 lowered the tests' bounds to what the world
measures with a margin (regression bounds).

In:
- The warm pool and the cold tongue on Earth's relief: the equatorial
  Pacific's western and eastern annual sea-surface temperatures of
  `kuniumi calibrate` against the observed (a score of the harness), and
  the cause of the weaker contrast with the tuned values.
- The dryness of the subtropical land: the share of the land's
  precipitation at 15–35° on Earth's relief against GPCP and on generated
  worlds, and the cause on the generated world of seed 1.
- A documented change with its source, every threshold of M4-60 still met,
  and the regression bounds of M4-61 raised again towards the
  observations.

Out:
- The tropical ocean's heat transport and the cold equator's depth
  (M4-55).
- The equatorial rain band and the storm tracks (M4-64), the monsoon
  (M4-65).

## Implementation notes

To be refined after M4-61, from its Exploration and Result.

## Acceptance criteria

- [ ] To be set in the refinement (for example: on Earth's relief the
      equatorial Pacific's west–east contrast within 1.5 K of the
      observed; the generated world's land at 15–35° drier than the land's
      mean).
- [ ] `mise run ci` passes.

## Verification

```sh
cargo run --release -p kuniumi-cli -- calibrate --data data/earth --out out/M4-66/40k
```

## Result

_(filled in when the ticket is implemented)_

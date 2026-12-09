# M4-60 Climate calibrated on Earth's topography

- Status: draft
- Milestone: M4
- Depends on: M4-08
- Crates: kuniumi-sim (stages/climate), kuniumi-cli
- Design: 気候モデル / 較正：地球を正解として使う; 検証方法 / 実施方法
- Decisions: D-16

## Goal

The climate model's parameters are tuned on Earth's real topography with
the harness of M4-08, so that its zonal-mean temperature and precipitation
broadly match the observations: the M4 exit criterion.

## Scope

In:
- Split from M4-08 with the owner's approval: M4-08 builds the harness
  (`kuniumi calibrate`) and records the baseline scores; this ticket tunes.
- The thresholds of "broadly match" for the zonal-mean scores of M4-08,
  set with the owner from M4-08's baseline.
- Parameter overrides in the harness for the tuning (`A`, `D`, the gust
  speed `U_g` and whatever the baseline shows to be off), the tuning
  recorded (scores before and after).
- The new defaults: a world-breaking change, with the golden values and the
  generated-world calibration tests of tickets M4-02 to M4-52 revised, the
  design's 較正 section updated, `CHANGELOG.md` (World-breaking).
- `docs/roadmap.md`: M4 marked as met.

Out:
- The Köppen–Geiger agreement (M5-04).

## Implementation notes

To be refined after M4-08: which parameters, the thresholds, how the
calibration tests on the generated world change when the targets come from
Earth's topography (the data stay outside the repository, D-16).

## Acceptance criteria

- [ ] Scores before and after the tuning recorded in the Result; zonal
      means within the thresholds agreed with the owner (the M4 exit
      criterion).
- [ ] The world-breaking change recorded in the commit and `CHANGELOG.md`.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo run --release -p kuniumi-cli -- calibrate --data data/earth --out out/M4-60/40k
```

## Result

_(filled in when the ticket is implemented)_

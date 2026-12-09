# M4-61 The Earth-tuned climate as the default

- Status: draft
- Milestone: M4
- Depends on: M4-60
- Crates: kuniumi-sim (stages/climate), kuniumi-cli
- Design: 気候モデル / 較正：地球を正解として使う; 検証方法 / 実施方法
- Decisions: D-16

## Goal

The climate parameters tuned on Earth's real topography by M4-60 become the
defaults, so that `kuniumi calibrate` without overrides meets the
thresholds of "broadly match" agreed with the owner, and M4's exit
criterion is met.

## Scope

In:
- Split from M4-60 with the owner's choice (M4-60, "Chosen with the
  owner", option 1): M4-60 tunes and shows the thresholds met through
  `kuniumi calibrate --set`; this ticket changes the defaults.
- The tuned values of M4-60's Result as the constants of the coupled
  climate's models: the coupled state's energy balance
  (`SeaSurfaceParams::energy_balance`; its own Earth constants for each
  tuned parameter of `EnergyBalanceParams`, beside the energy balance
  without currents, which keeps North & Coakley's calibration and only
  starts the coupled loop), the sea surface and the moisture (the
  circulation's thermal depth never moved); each constant's documentation
  citing its range and its source (published, or approved with M4-60's
  plan) and M4-60's tuning.
- World-breaking: the golden values; the generated-world calibration tests
  of tickets M4-02 to M4-52 (their targets become the measured values of
  the Earth-tuned climate on the generated world, with the owner where a
  bound changes meaning); the bounds tests of `kuniumi-sim` (every corner
  still settles, or the owner decides); the module documentation's
  "Calibration" sections; the design's 較正 section; `CHANGELOG.md`
  (World-breaking).
- `kuniumi calibrate` without overrides on 40,000 cells (seed 1) meets
  every threshold of M4-60's table; `docs/roadmap.md` marks M4 met.

Out:
- The structural errors left after the tuning (M4-60's follow-ups).
- The Köppen–Geiger agreement (M5-04).

## Implementation notes

To be refined from M4-60's Result: the list of constants and their new
values, the tests whose bounds change, the bounds tests' corners.

## Acceptance criteria

- [ ] The tuned values are the defaults; `kuniumi calibrate --data
      data/earth --out out/M4-61/40k` (no `--set`) meets every threshold of
      M4-60's table, the scores recorded in the Result.
- [ ] The world-breaking change recorded in the commit and `CHANGELOG.md`;
      the design's 較正 section updated; M4 marked met in
      `docs/roadmap.md`.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo run --release -p kuniumi-cli -- calibrate --data data/earth --out out/M4-61/40k
```

## Result

_(filled in when the ticket is implemented)_

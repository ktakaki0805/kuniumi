# M4-61 The Earth-tuned climate as the default

- Status: done
- Milestone: M4
- Depends on: M4-60
- Crates: kuniumi-sim (stages/climate), kuniumi-cli (tests)
- Design: 気候モデル / 構成要素; 気候モデル / 較正：地球を正解として使う; 検証方法 / 実施方法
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
- The structural errors left after the tuning (M4-60's follow-ups M4-62
  to M4-65).
- The Köppen–Geiger agreement (M5-04).
- Changing the tuned values (M4-60's search) or any model.

## Exploration (before the owner's answer)

The eleven tuned values put into the constants in the working tree (the
patch `out/M4-61/explore.patch`; nothing committed), then reverted:

- `kuniumi calibrate --data data/earth --out out/M4-61/40k-explore` (no
  `--set`) gives M4-60's tuned report (`out/M4-60/40k-tuned`) line for line
  but the run time and the `overrides`/`set` lines, and its 13 images byte
  for byte: every threshold met (ratios 0.995, 0.908, 0.971, 0.900, 0.182,
  0.737, 0.657, 0.789, 0.917, 0.175; 155 s).
- `kuniumi-sim` tests: 40 of 781 fail in release, 32 of 787 in debug (2 of
  them only in debug); `kuniumi-cli`: 3 (two goldens and the warnings
  planet, which now settles). The bounds tests (Earth and the 128 corners
  at seed 3, 1,000 cells, and the six orbits) pass in release and debug.
- The failures fall into five groups:
  1. **The parameters' own tests** (3): the new values.
  2. **Golden values of the stage's models** (4 in `kuniumi-sim`: the
     coupled mixed layer, the sea surface, the moisture, the stage's 30
     fields; 2 in the CLI).
  3. **Tests of the machinery measured on the stage's models** (23, five
     of them goldens or hashes: the coupled loop's relaxation,
     acceleration, stall, extrapolation and slow modes on Earth and on
     off-box planets, the hottest orbit and the freezing point, tickets
     M4-20 to M4-57; the hand calculations of the two layers with `γ` =
     23.4 and the overturning's Newton guess; the moisture's hand-solved
     rows, sweeps and pieces, still ocean, calm and dry planets and M4-06's
     months, with `r_c` = 0.85, `U_g` = 0.5 m/s, `β` = 0.6, `δ` = 0.5):
     their scenarios change with the models
     (for example Earth's loop no longer stalls: 20 years, never relaxed,
     against 26 relaxed from year 22; a dry planet accelerated from year 7
     instead of 6; the moisture's test pieces no longer all occur).
  4. **The generated world's provisional calibration** (the targets of
     tickets M4-02 to M4-52 on the Earth-parameter world of seed 1): the
     coupled state is 1.3 K colder than North & Coakley's fit, which the
     Earth-tuned values no longer aim at (the energy balance without
     currents keeps it); the rest is within its targets.
  5. **Observational criteria on the generated world that the Earth-tuned
     climate no longer meets** (the table below), and one hot water world
     on 10,000 cells that no longer settles.
- Measured on the Earth-parameter world of seed 1 (40,000 cells in
  release, 10,000 in debug builds), before (the stage of M4-60, the test
  comments' latest values) and with the tuned defaults:

  | Test (criterion) | Bound | Before | Tuned |
  | --- | --- | --- | --- |
  | coupled mean surface temperature (M4-05) | 288.0 ± 0.3 K | 288.136 | 286.708 |
  | coupled `P₂` (M4-05) | −28.0 ± 0.5 K | −27.531 | −28.507 |
  | coupled worst 10° band from North & Coakley | ≤ 5 K | 4.70 | 2.82 |
  | coupled precipitation, vapour (M4-06) | 0.9–1.1 m/yr, 22–28 kg/m² | 0.971, 23.65 | 0.930, 26.45 |
  | 10,000 cells: coupled mean within 0.5 K of the energy balance alone | 0.5 K | 288.357 / 288.332 | 287.283 / 288.332 |
  | sea surface alone, mean (M4-43) | 288.0 ± 1 K | 287.868 | 286.662 |
  | 10,000 cells: sea surface alone within 1 K of the energy balance alone | 1 K | 288.196 / 288.332 | 287.268 / 288.332 |
  | ocean heat transport at 10, 15, 20° N, coupled (M4-36, M4-52) | ≥ 1.2 PW | 1.29, 1.33, 1.29 | 0.89, 0.97, 0.97 |
  | the same at 10–20° S | ≤ −1.2 PW | −1.37, −1.44, −1.42 | −0.91, −1.01, −1.04 |
  | the same on 10,000 cells | ≥ 1.0 PW | 1.09, 1.16, 1.12 | 0.77, 0.85, 0.87 |
  | other worlds (seeds 7, 14, 18), 10–20° N and S (M4-50) | 0.8–2.9 PW | seed 7 at 10° S 1.14 | seed 7 at 10° S 0.77 |
  | cold equator below 5–10° N and S (M4-36) | ≥ 2 K | 3.12, 3.38 | 1.58, 1.29 |
  | warm pool: west third, east third, contrast (M4-41) | ≥ 28 °C, ≤ 25 °C, ≥ 4 K | 29.72, 24.00, 5.72 | 28.13, 25.37, 2.77 |
  | rain 10° S–10° N over the global mean (M4-06) | > 3 | 4.07 | 2.48 |
  | rain 20–30° N and S over the global mean (M4-06) | < 0.25 | 0.033, 0.020 | 0.586, 0.505 |
  | land rain 15–35° N and S over the land's mean (M4-06) | < 0.5 | 0.360, 0.213 | 1.107, 0.715 |
  | 10,000 cells: frozen Arctic Ocean's warmest month (M4-28) | ≤ +1 °C | +0.76 | +1.04 |
  | 10,000 cells: Earth's moisture periodic (M4-23) | ≤ 3 years | 3 | 4 |
  | corner 114 at seed 2 on 10,000 cells settles (M4-54, M4-58) | ≤ 60 years | 24 | not after 100 (0.21 K) |

  On Earth's relief GPCP gives 1.68 times the global mean at 10° S–10° N
  and 0.68 and 0.75 at 20–30° N and S (the zonal table of
  `out/M4-61/40k-explore/report.txt`): the tuned rain is closer to Earth
  than M4-06's bounds, which described that model's narrow band. The
  tropical ocean's heat transport, the cold equator and the warm pool are
  weaker; observed are 1.5–2 PW at 10–20° N (Trenberth & Caron 2001),
  about 29–30 °C in the western equatorial Pacific and 24–25 °C in its
  east. Not the air–sea exchange: with `γ` back at 23.4 and the others
  tuned the warm pool is +2.71 K and the transport 0.91–0.99 PW (and
  `kuniumi calibrate` misses the annual temperature threshold by 0.005 K,
  ratio 1.002); not the loop's start either: with the energy balance
  without currents also tuned (so that the thermocline's water follows
  it) +2.82 K and 0.97–1.04 PW. It is the coupled state's tuned energy
  balance (`A`, `D`, the albedos, `g`) itself; the drafts M4-55 (the
  tropical transport) and M4-64 (the rain bands) cover part of it.

## Chosen with the owner (refinement)

The owner approved the plan below with option 1 (2026-12-10); the
others are kept for the record. After the scans of the implementation the
owner also accepted the loops newly unsettled off the bounds tests' box
(2026-12-10; "Deviations" and "Evidence" 3 below), widening M4-67 to
them. Groups 1 to 3 follow the rules (new parameter values; goldens recorded
again; machinery tests on the models they were measured on, as M4-52 did
with M4-49's). Group 4 is the case the Scope already decides (the targets
become the measured values). Group 5 changes what the bounds mean:

1. **Chosen.** The observational criteria that the tuned climate
   misses on the generated world become regression bounds at the measured
   values with a margin, each test's comment recording the observation,
   the value before and the value now; the misses become follow-ups: the
   tropical transport and the cold equator in M4-55 (its scope extended),
   the warm pool and the subtropical land's dryness on the generated
   worlds in one new draft (measured against observations on Earth's
   relief with `kuniumi calibrate`). The rain bounds of M4-06 take
   Earth's GPCP ratios with a margin (the tuned values meet them). Corner
   114 at seed 2 on 10,000 cells: the test takes a hot water world that
   settles among corners 112–114 at seeds 1 to 12 (M4-59's scan, run again
   and recorded), the remainder recorded as M4-59's was.
2. Keep the warm pool, cold equator and transport bounds: M4-61 stops, and
   M4-60's search is run again with them as constraints (M4-60 reopened;
   the zonal thresholds may then not be met).
3. Land M4-55 first (the tropical transport and the cold tongue), then
   M4-61 with the bounds as they are then; M4 stays unmet until then.

## Implementation notes

The plan of option 1, approved by the owner.

### Constants (kuniumi-sim)

- `SeaSurfaceParams::EARTH_OLR_AT_FREEZING_W_M2` 203.2 → 209.5 W/m²
  (202–212, Budyko 1969 to Cess 1976; North & Coakley's 203.3),
  `EARTH_DIFFUSION_W_M2_K` 0.455 → 0.475 W m⁻² K⁻¹ (0.38–0.65, North et
  al. 1981, Williams & Kasting 1997), and new
  `EARTH_OCEAN_ALBEDO` = 0.283 (0.22–0.30, ERBE top-of-atmosphere albedos
  with their clouds), `EARTH_LAND_ALBEDO` = 0.28 (0.25–0.40, the same),
  `EARTH_ICE_ALBEDO` = 0.55 (0.50–0.65, approved with M4-60's plan around
  NCC81's 0.62 and the model's 0.6) and `EARTH_INVERSION_TRANSPORT_FACTOR`
  = 0.7 (0.3–1, approved with M4-60's plan; M4-28 fitted 0.5).
  `SeaSurfaceParams::energy_balance(params)` is
  `EnergyBalanceParams::for_planet_with(params, A, D⊕)` with these four
  fields; `EnergyBalanceParams`' own constants (the energy balance without
  currents, North & Coakley's calibration) are unchanged.
- `SeaSurfaceParams::AIR_SEA_COUPLING_W_M2_K` 23.4 → 27.4 W m⁻² K⁻¹
  (15–35, approved with M4-60's plan around Barsugli & Battisti's 23.4,
  whose derivation the documentation keeps).
- `MoistureParams::PRECIPITATION_THRESHOLD` 0.85 → 0.7 (0.7–0.9, Frierson
  2007, Molteni 2003), `GUST_SPEED_M_S` 0.5 → 3.75 m/s (0–4, approved),
  `RECYCLING_FRACTION` 0.6 → 0.59 (0.59 Oki & Kanae 2006 to 0.65 Trenberth
  et al. 2007), `DIVERGENT_FRACTION` 0.5 → 0.15 (0.15–1, approved; the
  trades' 0.5 of M4-06 the model's own estimate).
- Each constant's documentation: the value, its range and source, M4-60's
  tuning (`kuniumi calibrate`, the thresholds) and the values before.
- `moisture::monthly_moisture` and `evaporation_energy_w_m2` take the
  albedo of `SeaSurfaceParams::energy_balance` (the coupled state's, as
  the Climate stage), so that `climate` stays the composition of the
  models' plain functions (`stage_tests::the_stage_composes_the_models`
  fails otherwise: they took `EnergyBalanceParams::for_planet`'s, equal
  to the coupled state's until now).

### Tests (kuniumi-sim, kuniumi-cli)

Test-first: the parameters' tests with the new values fail before the
constants change.

- **Machinery on M4-60's models**: `test_worlds` gets the models of the
  stage before this ticket (`m4_60_balance(params)`: `for_planet_with` of
  203.2 and 0.455 and `EnergyBalanceParams`' albedos and `g`;
  `m4_60_sea()`: `SeaSurfaceParams::earth()` with `γ` = 23.4); the
  coupled loop's machinery tests (relaxation, oscillation, extrapolation,
  stall, acceleration, slow modes, the hottest orbit, the relaxed corner,
  the stall without the overturning, the freezing point; tickets M4-20 to
  M4-57) and `unmixed`, `coastal` and `overturning` run on them, their
  values and goldens unchanged. The moisture's hand-solved tests (rows,
  sweeps, pieces, the still ocean, the calm planet, the limited ocean,
  the seasonal dry planet, the months of M4-06) take the parameters they
  were designed with (`r_c` 0.85, `U_g` 0.5 m/s, `β` 0.6, `δ` 0.5,
  written out in the test). The two layers' hand calculations take `γ`
  of the parameters they build.
- **The stage's climate on the generated world** (group 4 and option 1's
  group 5): the bounds become the measured values with a margin (about
  10–20 % or the previous margin, whichever the test used), the comments
  appended with "Since the Earth-tuned parameters of ticket M4-61: …";
  Earth's coupled loop never relaxed (`relaxed_from_year` `None`).
- **Goldens** recorded again only after every other test passes and the
  images below are viewed: the coupled mixed layer, the sea surface, the
  moisture, the climate stage's 30 fields, the CLI's 30 climate fields.
- **The CLI's warnings planet**: a planet of corners 112–127 at seeds 1 to
  10 (1,000 cells) whose coupled loop is not periodic after 100 years with
  the tuned defaults (scratch scan), as the test did before.
- **Bounds**: the bounds tests at seed 3 (release and debug); a scratch
  scan of the stage's models on the 135 planets at seeds 1 to 3 and on
  M4-38's 864 planets, recorded in `lib.rs` as before; any planet that no
  longer settles goes to the owner.

### Documents

- The module documentation's "Calibration" sections (`sea_surface`,
  `moisture`), `climate.rs` (the stage's loop: years, cost),
  `energy_balance`'s "The winter inversion" (`g` 0.5 the energy balance
  without currents', 0.7 the coupled state's), `coupling`'s
  "Convergence".
- The design: the 較正 section (the tuned values as the defaults, the
  generated world's measured values), the rows of 気温 (`γ` 27.4, `g` 0.7 in
  the coupled state) and 水蒸気/降水 where they give values.
- `CHANGELOG.md`: Changed and World-breaking; `docs/roadmap.md`: M4 met.
- `tools/calibrate_search.json`: its description says `default` is the
  model's value before M4-61 (the search's pruning reproduces M4-60).
- The follow-up draft (option 1) in `docs/tickets/README.md`.

### Size

About 1,000–1,300 changed lines, most of them test comments and bounds and
this ticket's record. One commit: the defaults, their goldens and the
tests they move cannot land apart without a commit whose tests fail (the
split was made in M4-60 with the owner).

## Acceptance criteria

- [x] The tuned values are the defaults (the parameters' tests);
      `kuniumi calibrate --data data/earth --out out/M4-61/40k` (no
      `--set`) gives M4-60's tuned report but the `overrides`/`set` lines
      and run time, and meets every threshold of M4-60's table, the scores
      recorded in the Result; its images viewed.
- [x] The tests of group 3 run on the models they were measured on, their
      values unchanged; the tests of groups 4 and 5 follow the owner's
      answer, each with its values before and now in its comment; the
      goldens recorded again after the other tests pass and the generated
      world's maps (`out/M4-61/world/`) are viewed.
- [x] The bounds tests pass at seed 3 in release and debug builds; the
      scratch scans' results in `lib.rs`; every planet that no longer
      settles is listed and accepted by the owner.
- [x] The world-breaking change recorded in the commit and `CHANGELOG.md`;
      the design's 較正 section updated; M4 marked met in
      `docs/roadmap.md`.
- [x] `mise run ci` passes.

## Verification

```sh
cargo run --release -p kuniumi-cli -- calibrate --data data/earth --out out/M4-61/40k
mise exec -- python tools/calibrate_search.py --config tools/calibrate_search.json \
    --score out/M4-61/40k/report.txt
cargo run --release -p kuniumi-cli -- generate --seed 1 --cells 40000 --out out/M4-61/world
```

## Result

### What was done

- The tuned values of M4-60 as the constants of the coupled climate:
  `SeaSurfaceParams::EARTH_OLR_AT_FREEZING_W_M2` 209.5 W/m²,
  `EARTH_DIFFUSION_W_M2_K` 0.475 W m⁻² K⁻¹ and the new
  `EARTH_OCEAN_ALBEDO` 0.283, `EARTH_LAND_ALBEDO` 0.28,
  `EARTH_ICE_ALBEDO` 0.55 and `EARTH_INVERSION_TRANSPORT_FACTOR` 0.7, which
  `SeaSurfaceParams::energy_balance` puts into the coupled state's energy
  balance; `AIR_SEA_COUPLING_W_M2_K` 27.4 W m⁻² K⁻¹; `MoistureParams`'
  `PRECIPITATION_THRESHOLD` 0.7, `GUST_SPEED_M_S` 3.75 m/s,
  `RECYCLING_FRACTION` 0.59 and `DIVERGENT_FRACTION` 0.15. Each constant's
  documentation gives its range and source (published, or approved with
  M4-60's plan), M4-60's tuning and the value before. The energy balance
  without currents (`EnergyBalanceParams`' constants) is unchanged.
- `moisture::monthly_moisture` and `evaporation_energy_w_m2` limit the
  evaporation with the albedo of `SeaSurfaceParams::energy_balance`, so
  that `climate` stays the composition of the models' plain functions.
- Tests (test-first: the parameters' tests failed before the constants
  changed, the sea surface's by not compiling):
  - the machinery tests keep the models they were measured on:
    `test_worlds::coastal` and `overturning` keep `γ` = 23.4
    (`M4_60_AIR_SEA_COUPLING_W_M2_K`), and the new `m4_60_sea`,
    `m4_60_balance` and `m4_60_coupled_run` give the stage's models of
    M4-60 to the accelerated loops and the slow land mode of M4-56 and
    M4-57 (`unmixed`, `unmixed_run_on`); the moisture's hand-solved tests
    take `designed()`, the parameters of M4-06 to M4-60; their values and
    golden values unchanged;
  - the generated world's tests follow option 1 (below, Evidence 2);
  - `earth_s_loop_is_accelerated_from_its_stall` takes its name of before
    M4-49 again, `earth_s_loop_is_never_relaxed`: Earth's loop no longer
    stalls;
  - `the_hot_water_worlds_settle_on_finer_grids` takes corner 112 at seed
    4 and corner 113 at seed 7 in place of corner 114 at seed 2; the CLI's
    warnings test takes corner 112 at seed 6 in place of seed 8;
  - golden values recorded again: the coupled mixed layer, the sea
    surface, the moisture, the stage's 30 fields, the CLI's 30 climate
    fields; `the_months_without_the_limit_are_those_of_ticket_m4_06` keeps
    M4-06's fingerprint on the inputs of before (`designed()` and the sea
    surface of `m4_60_sea` with `m4_60_balance`; review round 1, R1-1).
- Documents: the module documentation (`sea_surface` and `moisture`,
  "Calibration"; `energy_balance`, "The winter inversion" and "Earth
  calibration"; the stage's in `climate.rs`), the design (気温 row, the
  loop's paragraph, 較正), `CHANGELOG.md` (Changed, World-breaking),
  `docs/roadmap.md` (M4 met), `tools/README.md` and
  `tools/calibrate_search.json` (its `default` is the value before M4-61),
  the bounds tests' record in `lib.rs`.
- Follow-ups: M4-55 widened (the transport and the cold equator), new
  drafts M4-66 (the warm pool and the dry subtropical land) and M4-67 (the
  coupled loops newly unsettled: the hot water worlds on 10,000 cells and
  the 1,000-cell planets off the box).

### Deviations from the plan

- `coastal` keeps `γ` = 23.4 as well as `overturning` (the two layers'
  hand calculations and the machinery of `SeaSurfaceModel::new` run on
  it), and `thermocline::a_flat_thermocline_is_the_model_without_it`
  compares the stage's sea surface of M4-60 (`m4_60_sea`) with
  `overturning`, so that the two have the same `γ`.
- `the_newton_step_settles_a_seasonal_dry_planet` stays on the stage's
  climate (corner 21's coupled moisture): the Newton–Krylov step still
  takes 5 years, the balance step alone 8 instead of 9.
- `tools/calibrate_search.py` prints every parameter in its `--set`
  arguments, so that they reproduce the tuned run with the new defaults
  (review round 1, R1-3; M4-60's search replayed from its cache gives the
  same log but for that line, `out/M4-61/search-replay.log`).
- The hot water worlds on 10,000 cells settle far less often (23 of 36
  loops not periodic, 9 before): recorded, as the owner decided, with the
  new follow-up M4-67.
- Off the bounds tests' box seven more of M4-38's 864 planets and three
  more of corners 112–127 at seeds 4–10 do not settle (Evidence 3): asked
  of the owner, who accepted them (2026-12-10) and widened M4-67 to the
  1,000-cell planets of corners 48 and 16 at obliquity 0°.

### Evidence

1. The defaults and the Earth calibration: the parameters' tests
   (`sea_surface::tests::the_parameters`,
   `two_layer::tests::the_parameters_of_the_mixed_layer`,
   `moisture::tests::the_parameters`; they failed before the constants
   changed). `kuniumi calibrate --data data/earth --out out/M4-61/40k`
   without `--set` gives M4-60's tuned report (`out/M4-60/40k-tuned`) line
   for line but the run time and the `overrides`/`set` lines
   (`overrides = 0`, `warnings = 0`), and its 13 images byte for byte; the
   climate converges (energy balance 13 years, coupled loop 20, moisture
   4); 152.8 s (M4-60: 157.2 s with the defaults before, 158.8 s with the
   overrides). `tools/calibrate_search.py --score out/M4-61/40k/report.txt`:

   | Score (RMS of the zonal-mean errors, 5° bands) | Tuned default | Before (M4-60's baseline) | Threshold | Ratio |
   | --- | --- | --- | --- | --- |
   | temperature annual, all (K) | 2.487 | 4.513 | 2.5 | 0.995 |
   | temperature January, all (K) | 2.270 | 3.693 | 2.5 | 0.908 |
   | temperature July, all (K) | 2.913 | 5.837 | 3.0 | 0.971 |
   | temperature annual, land (K) | 4.502 | 6.417 | 5.0 | 0.900 |
   | global mean temperature error (K) | +0.091 | +1.934 | 0.5 | 0.182 |
   | precipitation annual, all (mm/day) | 1.106 | 2.506 | 1.5 | 0.737 |
   | precipitation January, all (mm/day) | 0.985 | 2.942 | 1.5 | 0.657 |
   | precipitation July, all (mm/day) | 1.183 | 3.239 | 1.5 | 0.789 |
   | precipitation annual, land (mm/day) | 1.101 | 1.805 | 1.2 | 0.917 |
   | global mean precipitation error | −1.7 % | +2.7 % | 10 % | 0.175 |

   Images viewed (`out/M4-61/40k/`, identical to M4-60's): the zonal
   annual temperature on the observation from 60° S to 60° N, the
   Antarctic 8–12 K above it, the northern land below it from 15° N to
   45° N; the zonal annual precipitation with its equatorial peak above
   GPCP's and on the equator, the storm tracks too dry, the southern land
   at 45–55° S about twice the observed; the annual temperature difference
   (the oceans within about ±3 K, Siberia and central Asia more than 10 K
   too cold, Antarctica more than 10 K too warm); the annual precipitation
   difference (the equatorial Pacific and Atlantic too wet, the western
   Pacific warm pool, India and Southeast Asia and the storm tracks too
   dry, the windward coasts and ranges too wet), as M4-60 described them.
2. The tests: the machinery tests on their models of before, their values
   and golden values unchanged (they pass with their assertions as they
   were). The generated world (seed 1; 40,000 cells in release builds,
   10,000 in debug), the bounds of option 1:

   | Test | Before → now (40,000 cells; 10,000) | New bound |
   | --- | --- | --- |
   | `earth_is_calibrated_with_its_coupled_climate` | mean 288.136 → 286.708 K (288.357 → 287.283), `P₂` −27.531 → −28.507 K, worst band 4.70 → 2.82 K, 0.971 → 0.937 m/yr (0.833 → 0.872), 23.65 → 26.46 kg/m² (22.18 → 25.54) | 286.7 ± 0.3 K, −28.5 ± 0.5 K (287.3 ± 0.5 K); the rest as before |
   | `sea_surface::tests::earth_stays_calibrated` | 287.868 → 286.662 K (288.196 → 287.268) | 286.7 ± 1 K (287.3 ± 1 K) |
   | `earth_s_ocean_carries_heat_through_the_tropics` | at 10–20° N and S coupled 1.29–1.44 → 0.89–1.04 PW (1.09–1.45 → 0.77–1.13), with the energy balance's winds 0.87–1.09 → 0.76–0.98 (0.85–1.25 → 0.76–1.17) | 0.8 and 0.7 PW (0.7 and 0.6) |
   | `the_overturning_carries_heat_on_other_worlds` | seeds 7, 14, 18: 0.98–2.55 → 0.77–1.87 PW | 0.6–2.9 PW |
   | `earth_s_equator_is_cold_in_the_coupled_loop` | 3.11, 3.38 → 1.58, 1.29 K (1.90, 4.22 → 1.95, 1.73) | 1 K (1.5 K, as before) |
   | `earth_has_a_warm_pool` | 29.72 / 24.00 °C, 5.72 K → 28.13 / 25.37 °C, 2.77 K; transport 1.29–1.44 → 0.89–1.04 PW | ≥ 27.5 °C, ≤ 26 °C, ≥ 2 K (M4-49's models < 2 K: −0.40 K), equator 1 K, 0.8 PW |
   | `earth_is_wet_at_the_equator_and_dry_in_the_subtropics` | 4.07 → 2.47 (3.89 → 2.35); 0.033, 0.020 → 0.585, 0.503 (0.054, 0.037 → 0.564, 0.548); land 0.360, 0.213 → 1.112, 0.718 (0.107, 0.226 → 0.548, 0.770) | > 1.5 and < 0.9 (GPCP 1.68, 0.68, 0.75 on Earth's relief); land < 1.3 and < 0.9 |
   | `the_frozen_polar_ocean_swings_as_observed` | 34.00 → 35.46 K, +0.89 → +1.11 °C (30.43 → 32.02 K, +0.76 → +1.04 °C) | the warmest month ≤ +1.5 °C on 10,000 cells too (+1 °C before) |
   | `moisture::tests::earth_converges_to_a_periodic_state` | 3 → 3 years (3 → 4) | ≤ 4 years |
   | `earth_s_loop_is_never_relaxed`, `earth_s_coupled_loop_on_the_mixed_layer` | 26 years, accelerated from 22 → 20, never relaxed (24 → 20, never) | never relaxed |
   | `the_hot_water_worlds_settle_on_finer_grids` | corner 114 at seed 2: 24 → not after 100 years | corners 112 at seed 4 (38 years) and 113 at seed 7 (36) in its place |
   | `the_newton_step_settles_a_seasonal_dry_planet` | the balance step alone 9 → 8 years | 8 |

   The golden values recorded again only after every other test passed in
   release and debug builds and the maps of `out/M4-61/world` were viewed:
   `out/M4-61/impl-release-2.log` (776 of 781 passed, the five goldens
   failing; four since the unlimited months run on the inputs of before,
   review round 1) and `impl-debug-1.log` (787 of 787 with the goldens recorded,
   the same values in both builds). The generated world's maps
   (`kuniumi generate --seed 1 --cells 40000 --out out/M4-61/world`, 3 min
   7 s, no warning; against `out/M4-18/world_40k_branch`, the stage
   before): `temperature_annual.png` the same pattern, the tropical land a
   little warmer and the cold band along the large ocean's equator fainter;
   `precipitation_annual.png` the oceans' subtropical belts, rainless
   before (dark bands at 20–30° in both hemispheres), now rain, the
   equatorial rain band broad over the oceans, the continents' interiors
   and lee sides dry and their windward coasts wet; `wind_east.png` the
   trades, westerlies and polar easterlies as before.
3. The bounds: the bounds tests pass at seed 3 in release and debug
   builds (in the runs above). The scratch scan
   (`out/M4-61/m4_61_scan.rs`, an example of `kuniumi-sim` run and then
   removed; the climate of the stage's models on the relief of the Crust
   stage, as `climate`; with `M4_60=1` the models of before, which gives
   M4-58's recorded sums and unsettled loop):
   - Earth, the 128 corners and the 6 orbits at seeds 1 to 3 (1,000
     cells, `scan-bounds.tsv`): every energy balance and moisture settles,
     every value finite; every coupled loop but corner 112's at seed 1
     (0.69 K in its 100th year; 1.74 K before), as before; 1,431, 1,310
     and 1,266 years summed (1,427, 1,312, 1,292); Earth 14, 14, 14 years
     (16, 15, 19).
   - Corners 112–127 at seeds 4 to 10 (1,000 cells, `scan-cli.tsv`): 4
     loops not periodic after 100 years (2 before): corner 112 at seed 6
     (0.120 K, the CLI's warnings planet now) and corner 114 at seeds 6, 8
     and 9; corner 112 at seed 8, the CLI's planet before, settles.
   - M4-38's 864 off-box planets (`scan-offbox.tsv`): 18 loops not
     periodic after 100 years (11 before, all still): newly corner 48 at
     obliquity 0° at seeds 2 and 6 (e = 0.0167) and 2, 5 and 6 (e = 0.3),
     and corner 16 at obliquity 0° at seed 8 with e = 0.3 (58 K in its last
     year) and at seed 3 with e = 0.6 (1.07 K); every value finite. The
     owner accepted these and those of the line above (2026-12-10;
     follow-up M4-67, widened to them).
   - Corners 112–114 at seeds 1 to 12 on 10,000 cells
     (`scan-hot10k.tsv`, 21 min): 23 of 36 not periodic after 100 years
     (9 before, M4-59), recorded as the owner decided (follow-up M4-67).
4. Documents: the design's 較正 section and rows, the modules'
   "Calibration" sections, `CHANGELOG.md` (Changed, World-breaking),
   `docs/roadmap.md` (M4: M4-01 … M4-61, met).
5. `mise run ci` passed on the implementation (efe1b3b; exit 0, 34 min
   44 s with `RUST_TEST_THREADS=12` for the machine's memory;
   `out/M4-61/ci1.log`), after the round-1 fixes (edb6128; 36 min 14 s,
   `ci2.log`) and on the final tree after the round-2 nits (e3d9070;
   34 min 50 s, `ci3.log`): fmt, clippy, rustdoc, the browser build's lints, 2,655 tests
   in debug and release, MSRV 1.85.0, cargo-deny (advisories, bans,
   licences, sources ok).

### Review

- Round 1 (CHANGES_REQUESTED): R1-1 major,
  `the_months_without_the_limit_are_those_of_ticket_m4_06` had been
  recorded again with the new inputs, so it no longer checked M4-06's
  months: it runs on the inputs of before (`designed()`, the sea surface of
  `m4_60_sea` with `m4_60_balance`) and keeps 0x0CE1_FB93_C4D8_1E6B bit for
  bit. R1-2 minor, module documentation contradicting the new constants
  (`γ`, `δ`, `β`, `r_c`) and coupling's "Convergence" without M4-61:
  brought up to date with the values before. R1-3 minor, the search's
  printed `--set` arguments left out parameters at their old `default`:
  it prints every parameter (M4-60's search replayed from its cache, the
  same log but for that line). R1-4 nit, the exploration's rain ratios in
  three places: the measured ones. R1-5 nit, `coastal`'s mixed `γ`:
  documented.
- Round 2 (APPROVE; the reviewer re-ran `mise run ci`, `kuniumi calibrate`
  and the world, both byte for byte as here): R2-1 nit, two examples in
  `sea_surface`'s "The mixed layer" still computed with 23.4: given for
  both values. R2-2 nit, Evidence 5 cited only the first CI run: every run
  cited.

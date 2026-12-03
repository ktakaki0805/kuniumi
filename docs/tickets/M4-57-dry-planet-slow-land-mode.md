# M4-57 The energy balance's slow land mode on the dry planet

- Status: done
- Milestone: M4
- Depends on: M4-56
- Crates: kuniumi-sim (stages/climate: energy_balance (the extrapolation's slow mode) and its tests, coupling's tests; the documentation of energy_balance, coupling and sea_surface, the bounds tests' documentation in lib.rs), kuniumi-cli (tests: the warnings test's planet)
- Design: 気候モデル / 計算の流れ
- Decisions: D-08, D-22

## Goal

The energy balance of corner 16 at seed 2, obliquity 90°, e = 0.3 (with the
sea surface's `A` and `D`, the coupled loop's), and so its coupled loop,
settle within their 100 years.

## Scope

Found in M4-56's refinement (its "The eighth corner 16 loop is its energy
balance's"; the probe `out/M4-56/probe/`, 1,000 cells): corner 16 of the
bounds tests (1,500 km, the gravity of the smallest bulk density, 8-hour
days, a 90-day year, 2,500 W/m², no water, 0.1 bar) at obliquity 90°,
e = 0.3, seed 2 is the one loop of M4-38's 864 planets left unsettled
after M4-56 (5.5 × 10⁻² K after 100 years, with M4-56's released
damping). Its energy balance with the sea
surface's `A` and `D` alone is not periodic after 100 years either
(3.98 × 10⁻³ K, one of M4-51's two), its year's change falling by a factor
of about 0.97 a year at cell 458, a highland of 5,652 m at 6.7° N, the
same cell as the coupled loop's without relaxation (3.0 × 10⁻³ K). The
ratio lies above the extrapolation's `EXTRAPOLATION_RATIO` (0.9), which
the energy balance's extrapolation of the year's change never takes.
Accelerated with the land's state and without the step's damping (one of
M4-56's mutants) the coupled loop settles in 67 years.

In (refined, below; approved by the owner on 2026-12-03, "The owner's
decision"):
- Why the land of that highland converges so slowly (below, "The
  refinement"): the model's own year has a slow mode there, a cluster of
  highland cells whose surface crosses the snow's ramp under a high sun,
  held by the diffusion; the step, without the land's snow since M4-51,
  cannot see it.
- The remedy found: the extrapolation of the year's change also takes a
  slow mode that the years show cleanly (a second tier: the changes
  parallel to within a cosine of 0.9999, their ratio in `(0.9, 0.98]` and
  steady to within `0.05 (1 − λ)`), in every run that extrapolates (the
  energy balance's and the sea surface's periodic states, the coupled
  loop); measured on the 864 planets, the bounds planets at seeds 1 to 3,
  the hot water worlds on 10,000 cells and Earth.
- The tests, the documents, the CLI's warnings test on a planet that still
  warns.

Out:
- The other loops (M4-53, M4-54).
- The final extrapolation and its retry (`worth_another_try`), unchanged
  (ratio at most 0.9).

## Implementation notes

### The refinement (2026-12-03): a prototype

A scratch probe outside the repository (`out/M4-57/probe/`): `sync.sh`
builds `main` with the probes of `extra/` (M4-56's `proto_stage.rs` and
`proto_models.rs`, with state dumps; `proto_cell.rs`, one cell's year, its
sub-steps, the year map's derivative by finite differences and its
Jacobian on the cell's rings; `render57.rs`, maps) and the env hooks of
`hooks.py` (`PROTO_EBTRACE`, `PROTO_CELL`, `PROTO_TRACE`, the loop's
controls), and with `PROP=prop_env.py` the variants below (`bin/env`);
`mscan.sh` and `mscan_models.sh` scan the stage and the energy balance
alone (its own and the sea surface's `A` and `D`) over `lists_warn.txt`
(M4-38's 864) and `lists_bounds.txt` (the 135 bounds planets at seeds 1 to
3), `lists_hot10k.txt` the 11 hot water worlds on 10,000 cells; `cmp.sh`,
`cmpm.sh`, `dist.py` (the largest monthly difference of two dumped
states) and `eig.py` compare; `suite.sh` runs the release suite with
`proposal.py`. Release, this machine. `main`'s stage scans reproduce
M4-56's branch scans line for line (864 of 864, 405 of 405, 33 of 33).

**On `main`.** Of the 864 planets' energy balances, the stage's all
settle (7,413 years summed); with the sea surface's `A` and `D` two do not,
corner 16 at seed 2, 90°, e = 0.3 (3.98 × 10⁻³ K after 100 years) and at
seed 1, 60°, e = 0.0167 (2.96 × 10⁻³ K); every energy balance of the
bounds planets settles. The first lies 0.133 K (cell 458, month 3) from its
periodic state run to 10⁻⁷ K (462 years), the second 0.075 K (cell 711,
month 11; 368 years) (`dump/ref`). In both the changes of the year's start
run along one direction (cosine 0.9999 from year 28 and year 25, then
0.99999999 and closer) and fall by 0.953 → 0.971 and 0.959 → 0.962 a year:
a clean slow mode that the extrapolation's ratio bound of 0.9 refuses.
The map `out/M4-57/maps/corner16_s2_o90_e0.3_main_eb_sea_less_ref.png`
(0–0.15 K): `main`'s state after 100 years differs from the periodic state
only at cell 458 (6.7° N, 20.8° W, 0.133 K) and a few cells about it.

**The slow mode is the year's own.** Cell 458 is land (`C` =
7.98 × 10⁶ J m⁻² K⁻¹, the air column, so `z = B P / C` = 2.04 and
`e^{−z}` = 0.13). At its periodic state its surface (sea level less
36.7 K) lies in the snow's ramp (263.15–273.15 K) in 16 of the year's 48
sub-steps, in months 1–3, 8 and 12, under 251 to 1,086 W/m², where the
snow's feedback on a change of the sub-step's start,
`F = Q (α_ice − α_free) / (T_m − T_f)`, is 3.5 to 29.7 W m⁻² K⁻¹ against
`B` = 2.09 (`logs/cell458.log`): alone the cell would amplify a change of
its start 3.05 times over its year (the product of the sub-steps'
`(C/Δt + F) / (C/Δt + B)`; 0.136 without the snow). The diffusion (`D` =
5.0 × 10⁻³ W m⁻² K⁻¹; on the cell's row of the annual operator 0.88 times
its `B a`, to its six neighbours) holds it: by finite
differences of the year (±10⁻³ to ±10⁻¹ K) the cell keeps 0.852 of a
change of its start and passes 0.29 to its neighbour 424, and the year
map's Jacobian on the cell and its two rings (19 land cells, 4.4–9.6 km)
has its largest eigenvalue at 0.973 (three rings: 0.974), its mode on the
highland (458 1.0, 424 0.37, 513 0.25, 492 0.24, 437 0.20, 403 0.15;
`logs/cluster458*.log`). Cell 711 (6,996 m at 25.7° S): 11 sub-steps in
the ramp (months 8–10), 2.20 alone, 0.863 on its own (the diffusion 0.54 of its
`B a`), 0.981 on its rings, the mode on
the highland and the two seas at its foot (0.09 and 0.05). So the model's
own years converge by about 0.97 a year there. The balance step, whose
land keeps the snow of its own sub-steps since M4-51 (a shift neither adds
nor takes snow), treats the cell as forgetting all but `e^{−z}` of its
start and shifts it by about a tenth of its drift (0.097 in the trace), so
the mode stays at about `(0.973 − 0.13) / (1 − 0.13)` ≈ 0.97, the ratio of
the run. The air column's memory is not the cause (13 %), nor the damping
(the cell's factor 1 from year 3), nor the partial years (no sea under
ice: the 55 seas at −8,000 m stay above 351 K).
The coupled loop has the same mode: without relaxation 3.0 × 10⁻³ K after
100 years at cell 458, 9.85 × 10⁻² K from the loop without relaxation run
to 10⁻⁶ K (369 years); accelerated from year 7 its residual jumps with the
acceleration's restarts (5.5 × 10⁻² K in its last year) over the same slow
change.

**Remedies measured** (`prop_env.py`; the energy balance alone with its
own `A` and `D` / with the sea surface's, and the stage's coupled loops;
runs not periodic after 100 years, years summed, runs that differ from
`main`):

| Variant | 864: EB (own) | 864: EB (sea's `A`, `D`) | Bounds: EB, both | 864: loops | Bounds: loops |
| --- | --- | --- | --- | --- | --- |
| `main` | 0, 7,413 | 2, 7,507 | 0 and 0 | 1, 15,176 | 2 (corner 112 s1, 123 s2), 4,279 |
| **S1: a slow tier, cosine ≥ 0.9999, ratio in (0.9, 0.98], steady within 0.05 (1 − λ)** | **0, 7,333; 16 differ** | **0, 7,381; 11 differ** | **405 and 405 the same** | **0, 15,092; 19 differ** | **2 (the same), 4,276; 2 differ** |
| S1 with the ratio up to 0.99 | the same as S1 | the same as S1 | the same | | |
| S2: cosine ≥ 0.999, steady within 0.1 (1 − λ) | 0, 7,199; 60 differ | 0, 7,324; 43 differ | 405 and 405 | | |
| R98: the ordinary tier's ratio bound 0.98 (steadiness 0.05) | 0, 7,261; 67 differ (corner 16 s4 90° e = 0.0167: 33 → 65 years) | 0, 7,337; 44 differ | 405 and 404 (corner 16 s3: 21 → 32) | 0, 15,053; 99 differ | 2, 4,266; 6 differ |

S1 (the recommendation):
- the energy balances of the 864: every one settles; the two with the sea
  surface's `A` and `D` in 38 and 45 years, 2.7 × 10⁻³ and 3.7 × 10⁻⁴ K
  from their states run to 10⁻⁷ K (0.133 and 0.075 K on `main`;
  `maps/corner16_s2_o90_e0.3_S1_eb_sea_less_ref.png`: only about cell
  458); the stage's energy balance changes only for corner 96 (1,500 km,
  8-hour days, a 90-day year, 400 W/m², the most water, 10 bar) at 45°,
  e = 0.3 and at 60°, e = 0.6 at its 8 seeds (18 → 16 and 21 → 13
  years), closer to its periodic state (seed 8, 60°: 2.06 × 10⁻² →
  3.1 × 10⁻³ K; seed 1, 45°: 1.46 × 10⁻² → 2.4 × 10⁻³ K), with the sea
  surface's `A` and `D` for corner 96 at 90°, e = 0.6 (17 → 18 years at 7
  seeds; seed 1: 2.1 × 10⁻² → 1.6 × 10⁻³ K) and corner 16 at seed 3, 0°,
  e = 0.3 (48 → 32);
- the coupled loops of the 864: every one settles (`main` 1 not); corner
  16 at seed 2, 90°, e = 0.3 in 50 years, relaxed from year 7 as on
  `main`, 3.1 × 10⁻⁴ K from the loop without relaxation run to 10⁻⁶ K;
  corner 16 at seed 1, 0°, e = 0.3 in 36 (69); corner 96's 17 runs within
  −2 to +1 years of `main` (14 to 21), its starts from the changed energy
  balances; every other run the same line as `main`'s (845 of 864); every
  value finite;
- the bounds planets: every energy balance the same bit for bit (405 of
  405, both `A` and `D`); the coupled loops the same but corners 84 and 86
  at seed 1 (31 → 30 and 32 → 30 years), the same two not periodic;
  1,477, 1,416 and 1,383 years summed at seeds 1 to 3 (1,480, 1,416,
  1,383);
- the 11 hot water worlds on 10,000 cells at seeds 1 to 3: the same 33
  lines as `main` (27 loops settle);
- Earth's world of seed 1: the energy balance (both `A` and `D`) on
  10,000 and 40,000 cells and the stage on 10,000 cells the same bit for
  bit;
- the release suite of kuniumi-sim (`logs/suite_prop.log`): 743 passed, 1
  failed, `the_extrapolation_refuses_what_is_not_geometric`, whose
  geometric sequence of ratio 0.95 the slow tier now takes (its
  expectation changes, below); every golden value and every bound the
  same. kuniumi-cli (`logs/suite_prop_cli.log`): 15 passed, 1 failed, the
  warnings test, whose planet settles (below); the CLI's golden climate
  fields the same.

S2 changes 3 to 4 times as many runs, some slower (corner 96 10 → 14
years); R98, the ordinary tier with the steadiness 0.05 at ratios up to
0.98, takes modes whose ratio is not steady enough (a step of 0.05 at
λ = 0.95 is the whole of `1 − λ`), and corner 16 at seed 4 takes 65 years
instead of 33.

### The question to the owner

The remedy adds three constants that neither the design nor
`docs/decisions.md` gives, and extends the cited method (Aitken's Δ²
process, the minimal polynomial extrapolation of one term) to ratios above
0.9. Options (the recommended first):

1. **S1, the slow tier** (the plan below): cosine ≥ 0.9999, ratio in
   `(0.9, 0.98]`, steady within `0.05 (1 − λ)`; of the 864 no energy
   balance or loop left unsettled, the bounds planets', the hot water
   worlds' and Earth's runs unchanged but corners 84 and 86 at seed 1 (a
   year or two sooner); world-breaking for the planets it changes (corner
   16, corner 96, corners 84 and 86 at seed 1), no golden value of the
   tests changes.
2. The same with the ratio up to 0.99 (the same on every scan measured;
   the second cell's mode is 0.981 at its periodic state).
3. R98: the ordinary tier's ratio bound raised to 0.98 (simplest; 99 of
   the 864 loops and 6 of the bounds planets' change, some slower).
4. No change: the loop and the two energy balances of the sea surface's
   `A` and `D` accepted as they are (documented).

### The owner's decision (2026-12-03)

"S1 遅いモードの段 (Recommended)": the slow tier, a cosine of at least
0.9999, a ratio in `(0.9, 0.98]`, steady within `0.05 (1 − λ)`; the plan
below approved as written.

### The plan

1. **The slow tier** (`energy_balance.rs`): constants
   `SLOW_EXTRAPOLATION_COSINE` (0.9999), `SLOW_EXTRAPOLATION_RATIO` (0.98)
   and `SLOW_EXTRAPOLATION_STEADINESS` (0.05); in `Extrapolation::apply`,
   besides the ordinary tier (unchanged), a change whose cosine with the
   one before is at least `SLOW_EXTRAPOLATION_COSINE`, whose ratio `λ` lies
   in `(EXTRAPOLATION_RATIO, SLOW_EXTRAPOLATION_RATIO]` and within
   `SLOW_EXTRAPOLATION_STEADINESS × (1 − λ)` of the ratio the year before,
   no wait left, is extrapolated the same way, `next + Δ λ / (1 − λ)`, and
   waits as any extrapolation. A ratio of at most 0.9 takes the ordinary
   tier's tests, bit for bit; `finish` and `worth_another_try` unchanged.
   The energy balance, the sea surface and the coupled loop all use it.
2. **Documentation**: `energy_balance` ("The extrapolation": the slow tier
   with this diagnosis and its measurements; the constants' doc comments),
   `coupling` ("Convergence" where it names corner 16 at seed 2, 90°,
   e = 0.3 as unsettled) and `lib.rs` (the bounds' lists: this ticket's
   scan); `docs/design-ja.md` (計算の流れ, the extrapolation: the slow tier
   and the reason); `CHANGELOG.md` (Changed, World-breaking).
3. **Tests** (written first; reference values from the probe's scans of
   `main`, by hand, or the run itself to a tighter tolerance):
   - `the_extrapolation_takes_a_slow_steady_mode` (`energy_balance/
     tests.rs`): a geometric sequence of ratio 0.96 along one direction is
     extrapolated at its third change to its limit (within rounding, by
     hand as `the_extrapolation_finds_the_limit_of_a_geometric_sequence`);
     the same with a ratio of 0.99, with ratios drifting by 0.01 a year
     (steady within 0.05 but not within 0.05 (1 − λ)) and with a cosine of
     0.9995 is not.
   - `the_extrapolation_refuses_what_is_not_geometric`: its "ratio 0.95"
     sequence, which the slow tier now takes, becomes a ratio of 0.99
     (above `SLOW_EXTRAPOLATION_RATIO`).
   - `a_dry_planet_s_slow_land_mode_settles` (`energy_balance/tests.rs`):
     the energy balance with the sea surface's `A` and `D` of corner 16 at
     seed 2, 90°, e = 0.3 and at seed 1, 60°, e = 0.0167 (1,000 cells)
     settles within a bound set from the measured years (38 and 45) and
     lies within 5 × 10⁻³ K of the same run to 10⁻⁷ K; release builds only
     (a few seconds).
   - `a_dry_planet_s_slow_land_mode_settles_in_the_loop` (`coupling/
     tests.rs`): the stage's coupled loop of corner 16 at seed 2, 90°,
     e = 0.3 settles within a bound set from the measured 50 years, within
     10⁻³ K of the loop without relaxation run to 10⁻⁶ K (3.1 × 10⁻⁴ K);
     release builds only.
   - The CLI's `generate_prints_the_warnings_of_the_stages`: its planet
     settles; the test takes corner 123 at seed 2 (13,000 km, the largest
     gravity, 40 m/s², 8-hour days, a 10-year orbit,
     2,500 W/m², the most water, 10 bar; 0.214 K in its 100th year, the
     same on `main` and with S1), one of the two bounds planets that still
     warn (corner 112 at seed 1 changes by 3.9 × 10⁻³ K, near the
     tolerance), its comment updated.
   - The comments of the tests that quote numbers this changes checked
     against the branch.
4. **Evidence**: the probe's scans with the branch (the 864, the bounds
   planets, the hot water worlds on 10,000 cells), Earth's energy balance
   and stage, the distances from the states run to 10⁻⁷ K; images in
   `out/M4-57/maps/` (corner 16 at seed 2, 90°, e = 0.3: the height, `main`'s
   last change and its distance from the periodic state, the branch's
   distance), viewed.

## Acceptance criteria

- [x] The energy balance of corner 16 at seed 2, 90°, e = 0.3 with the sea
      surface's `A` and `D` settles within 100 years, within 5 × 10⁻³ K of
      its state run to 10⁻⁷ K, and so does corner 16 at seed 1, 60°,
      e = 0.0167 (`main`'s other unsettled one); the coupled loop of
      corner 16 at seed 2, 90°, e = 0.3 settles within 100 years, within
      10⁻³ K of its loop without relaxation run to 10⁻⁶ K (the new tests).
- [x] Every energy balance (the stage's and with the sea surface's `A` and
      `D`) and every coupled loop of M4-38's 864 planets and of the bounds
      planets at seeds 1 to 3 that settles on `main` still settles, every
      value finite; the bounds tests pass with their lists unchanged;
      measured with the probe on the branch.
- [x] The 11 hot water worlds on 10,000 cells at seeds 1 to 3: every loop
      that `main` settles settles (27 of 33).
- [x] Earth's energy balance (10,000 and 40,000 cells) and stage (10,000
      cells) the same bit for bit as `main`; Earth's calibration and loop
      tests pass with their bounds.
- [x] The new tests fail on `main` and pass on the branch; the runs that
      change stated as world-breaking in `CHANGELOG.md`.
- [x] Images of corner 16 (`out/M4-57/maps/`) viewed and described.
- [x] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim extrapolation
cargo test --release -p kuniumi-sim slow_land_mode
cargo test --release -p kuniumi-cli warnings
```

The probe's scans (`out/M4-57/probe/mscan.sh` and `mscan_models.sh` with
`lists_warn.txt`, `lists_bounds.txt` and `lists_hot10k.txt`) on the branch.

## Result

What was done:
- `energy_balance.rs`: `SLOW_EXTRAPOLATION_COSINE` (0.9999),
  `SLOW_EXTRAPOLATION_RATIO` (0.98) and `SLOW_EXTRAPOLATION_STEADINESS`
  (0.05); `Extrapolation::apply` also extrapolates a slow mode
  (`slow_mode_of_the_years`: a cosine of at least 0.9999, a ratio in
  `(0.9, 0.98]` within `0.05 (1 − λ)` of the ratio the year before, no wait
  left) by `λ / (1 − λ)`, as the ordinary tier, which is unchanged, as are
  `finish` and `worth_another_try`. The energy balance's and the sea
  surface's periodic states and the coupled loop take it.
- Tests: `the_extrapolation_takes_a_slow_steady_mode` (by hand),
  `a_dry_planet_s_slow_land_mode_settles` and
  `a_dry_planet_s_slow_land_mode_settles_in_the_loop` (release builds);
  `the_extrapolation_refuses_what_is_not_geometric` refuses a ratio of 0.99
  instead of 0.95; the CLI's `generate_prints_the_warnings_of_the_stages` on
  corner 123 at seed 2; the comment of `a_dry_planet_s_coupled_loop_settles`.
- Documents: `energy_balance` ("The extrapolation", "A slow mode", with the
  diagnosis and the measurements; the constants), `coupling`
  ("Convergence"), `sea_surface` ("Limitations"), `lib.rs` (the bounds'
  lists; corner 123's gravity described as the largest, 40 m/s², not that of
  the largest bulk density), `docs/design-ja.md` (計算の流れ), `CHANGELOG.md`
  (Changed, World-breaking).

Deviations from the plan:
- The loop's test compares with the loop without relaxation run to 10⁻⁶ K
  with the branch's code (58 years; 3.4 × 10⁻⁴ K), the plan's 3.1 × 10⁻⁴ K
  being against `main`'s run (369 years); both within the bound of 10⁻³ K.
- `sea_surface` ("Limitations") cites the follow-up too and was updated,
  though the plan did not name it.

Evidence (release, this machine; the probe `out/M4-57/probe/` built from
the branch, `bin/branch` (`sync.sh`), scans `scan/w_br`, `scan/b_br`,
`scan/h_br`, `scanm/wm_br`, `scanm/bm_br`, state dumps `dump/w_br`,
`dump/b_br`; every line the same as the prototype's S1, `scan/w_S1`,
`scan/b_S1`, `scanm/wm_S1`, `scanm/bm_S1`: 864 of 864, 405 of 405, and
864 × 2 and 405 × 2 energy balances):

1. Criterion 1: `a_dry_planet_s_slow_land_mode_settles`: corner 16 at seed
   2, 90°, e = 0.3 with the sea surface's `A` and `D` periodic in 38 years
   (change 5.03 × 10⁻⁴ K), 2.75 × 10⁻³ K from the same run to 10⁻⁷ K (62
   years); at seed 1, 60°, e = 0.0167 in 45 years, 3.72 × 10⁻⁴ K (64
   years); `a_dry_planet_s_slow_land_mode_settles_in_the_loop`: the loop in
   50 years, relaxed from year 7, 3.42 × 10⁻⁴ K from the loop without
   relaxation run to 10⁻⁶ K (58 years); 3.1 × 10⁻⁴ K from `main`'s (369
   years; `dump/cmain_plain_tight`).
2. Criterion 2 (the 864 and the bounds planets): every energy balance
   settles with both `A` and `D` (`main`: 2 with the sea surface's not), in
   7,333 and 7,381 years summed (7,413 and 7,507); the bounds planets'
   energy balances the same bit for bit (405 of 405, both); every coupled
   loop of the 864 settles (`main` 1 not), 15,092 years summed (15,176), 845
   lines as `main`'s; the bounds planets' loops as `main`'s but corners 84
   and 86 at seed 1 (31 → 30, 32 → 30 years), the same two not periodic
   (corner 112 at seed 1, corner 123 at seed 2), 1,477, 1,416 and 1,383
   years summed; every value finite, no panic; no run lost (`cmp.sh`,
   `cmpm.sh`). The states that move (`dist.py`, `dump/w_main` against
   `dump/w_br`): corner 16 at seed 2, 90°, e = 0.3 by 0.098 K (now settled),
   at seed 1, 0°, e = 0.3 by 2.5 × 10⁻³ K, corner 96's 17 loops by
   7.6 × 10⁻⁵ to 1.25 × 10⁻³ K (their energy balances by up to
   2.0 × 10⁻² K, towards their periodic states), corners 84 and 86 at seed
   1 by 1.1 × 10⁻⁵ and 2.5 × 10⁻⁵ K. The bounds tests pass with their lists
   unchanged (`mise run ci`, criterion 7).
3. Criterion 3 (the hot water worlds on 10,000 cells): the same 33 lines
   as `main`'s (`scan/h_br` against `scan/h_main`), 27 of the 33 loops
   settled (not: corners 112 s1, s2, 113 s1, 114 s1–s3, as on `main`),
   every value finite (corner 48 at seed 2's energy balance not periodic on
   10,000 cells, as on `main`).
4. Criterion 4 (Earth, the world of seed 1): its energy balance with both
   `A` and `D` on 10,000 and 40,000 cells the same hashes as `main`'s
   (13 and 14, 13 and 12 years), its stage on 10,000 cells the same bit for
   bit (`dump/earth10k_main` against `dump/earth10k_branch`: 0 K; 13 and 20
   years); Earth's calibration and loop tests pass with their bounds in the
   release suite of `mise run ci`.
5. Criterion 5: the three new tests fail on `main`'s code (the branch at
   dd183dd, the tests and the constants alone: the energy balance not
   periodic after 100 years, 3.98 × 10⁻³ K, 0.133 K from its state run to
   10⁻⁷ K (462 years); the loop 5.49 × 10⁻² K after 100 years, relaxed from
   year 7; the slow sequence not extrapolated) and pass on the branch; the
   changed runs stated under World-breaking in `CHANGELOG.md`; no golden
   value of the tests changes (the release suite with the prototype,
   `logs/suite_prop.log`, `logs/suite_prop_cli.log`: only the refusal test
   with its 0.95 and the CLI's warnings test failed).
6. Criterion 6 (images, `out/M4-57/maps/`, viewed):
   `corner16_s2_o90_e0.3_height_km.png` (0–14 km): the highest massif,
   13.6 km, on the equator at 59° E, plateaus of about 4–8 km elsewhere,
   among them that of cell 458 at 20.8° W, the small seas at −8,000 m dark
   blue; `…_main_eb_sea_last_change.png` (0–5 × 10⁻³ K):
   `main`'s last year of the energy balance with the sea surface's `A` and
   `D` changes only at cell 458 (6.7° N, 20.8° W, 3.98 × 10⁻³ K) and a halo
   of its neighbours, the slow mode; `…_main_eb_sea_less_ref.png`
   (0–0.15 K): the same place, 0.133 K from the periodic state;
   `…_branch_eb_sea_less_ref.png` (0–5 × 10⁻³ K): the branch's settled
   state 2.7 × 10⁻³ K from it at the same cell, the halo fainter, nothing
   elsewhere; `…_w_br_annual_sea_level.png` (250–450 K; 278–474 K): the
   branch's coupled state, warm poles (obliquity 90°), a cooler tropical
   band, its coldest patches on the equatorial highlands;
   `…_branch_less_main_coupled.png` (0–0.1 K): the coupled state moved only
   about cell 458 (0.098 K); `…_branch_coupled_less_plain_ref.png`
   (0–10⁻³ K): 3.1 × 10⁻⁴ K at cell 458, faint patches on other highlands
   and seas. As expected: the slow mode and its remedy confined to the
   highland.
7. Criterion 7: `mise run ci` passes on the branch at 2733c5f
   (`out/M4-57/ci1.log`, 32 min 57 s, with the probe's scans running
   beside it): fmt, clippy `-D warnings`, rustdoc, the browser build's
   lints, the tests in debug (kuniumi-sim 753 passed) and release (747),
   2,499 passed in all, 0 failed, MSRV 1.85.0, cargo-deny (advisories,
   bans, licences and sources ok). The CLI's warnings test on corner 123
   takes 14 s in release and 188 s in debug (alone), the CLI's debug test
   binary 535 s (391 s in M4-56's run). Again after the review's round 1
   at a168b5e (`out/M4-57/ci2.log`, 30 min 32 s): the same, debug 753 and
   release 747 passed, 2,499 in all, 0 failed, MSRV and cargo-deny ok.

Review: round 1 (APPROVE; the reviewer re-ran `mise run ci` at ea65cba,
exit 0, 2,499 passed, `out/review/M4-57/ci.log`; built `main` and dd183dd
for the references and the failing tests, scanned the 864, the bounds
planets, the hot water worlds and Earth with a hook on the slow tier,
which fires in exactly the runs that change, and regenerated the maps,
`out/review/M4-57/`): R1-1 (minor) the slow tier's upper bound was tested
only at 0.99, so a bound raised within `[0.98, 0.99)` or `≤` made `<` would
pass: `the_extrapolation_takes_a_slow_steady_mode` now takes a steady
sequence of 0.975 and refuses 0.985, and checks the rule at 0.98 and
0.9999 exactly and at the next doubles beyond (each of those mutants and
the cosine's now fails the test, checked on the branch); R1-2 (nit) the
`Crates:` line did not name the sea surface's documentation: added.
`mise run ci` again after the fixes (criterion 7).

Follow-ups: none.

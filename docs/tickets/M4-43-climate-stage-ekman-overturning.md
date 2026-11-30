# M4-43 The Climate stage with the Ekman overturning: the implementation's findings

- Status: done
- Milestone: M4
- Depends on: M4-45
- Crates: kuniumi-sim (the documentation comments of stages/climate/sea_surface.rs and coupling.rs only); documents (tickets M4-41, M4-43 and M4-46 to M4-49, docs/tickets/README.md, docs/design-ja.md, CHANGELOG.md)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ; 気候モデル / 較正：地球を正解として使う
- Decisions: D-20, D-22

## Goal

The measurements of the Climate stage with the Ekman overturning of M4-36,
stabilised by M4-42, M4-44 and M4-45 and implemented on a branch, are
recorded: its fit of `A` and `D`, the tests and bounds it changes, its
cost, and the finding that Earth's coupled loop with it is not periodic on
160,000 cells. The work they call for is in tickets M4-48 (Earth's loop
with the overturning on finer grids) and M4-49 (the Climate stage with the
overturning, this ticket's scope before the split, whose implementation is
kept on a local branch).

## Scope

The scope of M4-40 before the owner split it (2026-11-29) was this
ticket's: the Climate stage takes the overturning. Its refinement and
implementation (below) took it to the last checks, where the stage's
timing found Earth's loop unsettled on 160,000 cells; the owner decided
(2026-11-30, below) to hold the integration until Earth's loop settles on
finer grids, and, within the orchestrator's rules, to split this ticket as
M4-40 was.

In:
- The refinement's prototype and the implementation's measurements (the
  git-ignored `out/M4-43/`): the fit, the suites, the bounds planets, the
  scenario tests and their mutants, the golden values the implementation
  recorded, the maps, the timing and the memory, the finding on finer
  grids and its trace.
- The owner's decisions (the bounds, the hold, the split).
- The follow-ups as drafts in `docs/tickets/README.md`: M4-48 (Earth's
  loop with the overturning on finer grids; depends on M4-45), M4-49 (the
  Climate stage with the overturning; depends on M4-48; this ticket's scope,
  criteria and plan before the split, its implementation on the local
  branch `ticket/M4-49-climate-stage-ekman-overturning`), M4-47 (Earth's
  slow loop with the overturning, the owner's decision; depends on M4-49),
  M4-41 depending on M4-49; the order M4-48 → M4-49 → M4-41.
- The documents that name M4-43 as the ticket in which the stage takes the
  overturning name M4-49 (`sea_surface`, `coupling`, the design document,
  the M4-36 and M4-44 entries of `CHANGELOG.md`, M4-46); `sea_surface`'s
  and `coupling`'s documentation record Earth's loop on 160,000 cells.

Out:
- Any change of behaviour: no code but documentation comments, no golden
  value (not world-breaking).
- M4-48's and M4-49's work.

## Implementation notes

### The refinement (2026-11-30): a prototype

A patched copy of `main` at d5e21ad under the git-ignored
`out/M4-43/proto/` (`sync.sh`: `git archive` with the planned parameters,
`earth()` with the overturning, `A` = 203.0 W/m², `D⊕` = 0.400
W m⁻² K⁻¹, `single_layer()` without the overturning, and the hooks
`PROTO_EKMAN`, `PROTO_A`, `PROTO_D`; the probes `proto_fit` and
`proto_loop` of M4-40 and M4-44 and `proto_stage` and `proto_fixed`,
`extra/proto_m4_43.rs`; binaries in `bin/`, logs in `logs/`, scans in
`scan/`; release, this machine). Without the hooks its loops are the
landed code's with those parameters.

**The fit holds.** The release suite's
`earth_is_calibrated_with_its_coupled_climate` on the stage's loop (40,000
cells, seed 1): 288.030 K, `P₂` −27.984 K, the worst 10° band 4.70 K,
1.0604 m/yr and 24.92 kg/m² (targets 288.0 ± 0.3 K, −28.0 ± 0.5 K, 5 K,
1.0 ± 0.1 m/yr, 25 ± 3 kg/m²), the loop 56 years, never relaxed, `T_d` =
`T_fz`: M4-40's numbers to the digits printed (M4-44 found that state bit
for bit; the friction of the grid is `r_E` there, M4-45). `U_g` stays
1.5 m/s. In that state: the frozen ocean north of 70° N 35.47 K, coldest
month −34.93 °C, warmest +0.53 °C (bounds 30–36 K, −28 °C, +1.5 °C), land
38.73 K, the south 24.82 K; the large ocean (55–160° E) at 24.29 °C on the
equator, 5.44 and 6.33 K colder than its 5–10° N and S (M4-36's criterion:
2 K); the ocean's northward transport 1.90, 1.86, 1.73 PW at 10, 15, 20° N
and −2.15, −2.14, −2.01 PW at 10–20° S (criterion 1.3 PW), with the
energy balance's winds 1.02, 1.25, 1.16 and −1.04, −1.34, −1.29 (0.8 PW).
On the 10,000 cells of debug builds (another world): 46 years, 288.074 K
and −26.269 K against the energy balance's 288.332 K and −26.182 K,
0.893 m/yr, 23.4 kg/m²; the frozen ocean 33.29 K, −33.05 °C, +0.24 °C; the
fronts −2.03, −3.04, +3.09 and +8.82 K; the
equator (165° E–135° W) 18.38 °C, 4.77 and 7.93 K colder; 1.49, 1.52,
1.42 and −1.87, −1.89, −1.84 PW coupled, 0.88, 1.09, 1.04 with the energy
balance's winds (debug bounds 0.6 and 1.0 PW).

**The suites** (`logs/release_suite.log`, `logs/debug_suite.log`):
release 671 passed and 47 failed, debug 680 and 44, every value of the
stage the same in both (its golden values). With `single_layer()` without
the overturning (`bin/p2`), 10 of the 27 failures of the machinery tests
remain. The failures, in groups:

1. Golden values: the sea surface (M4-05's and the overturning's of M4-36,
   now the same run, 0xA37A_311A_A87C_E451 both), the moisture, the coupled
   mixed layer (46 years on 10,000 cells), the relaxed loop, the hottest
   orbit, Earth's 1,000-cell loop with the overturning (M4-45's hash), the
   stage's 30 fields and the CLI's 30 climate fields (the other 16 fields of
   the CLI's world, its sea level and its erosion unchanged).
2. The machinery that builds `SeaSurfaceModel::new` from `earth()`, which
   refuses the option: seven hand tests of the two layers, the panics of
   `the_overturning_needs_its_option`, the comparisons of
   `without_the_option_the_model_is_m4_05_s` and
   `with_the_freezing_point_as_its_deep_water_the_model_is_bit_for_bit`;
   `the_parameters`.
3. M4-36's comparisons with the model without the overturning, now the
   same run (`earth_s_ocean_carries_heat_through_the_tropics`,
   `earth_s_equator_is_cold_in_the_coupled_loop`,
   `the_heat_convergence_sums_to_zero`); the sea surface's
   `extreme_planets_stay_finite`, whose water world has no upwelling only
   with the coastal upwelling (M4-36's
   `extreme_planets_stay_finite_with_the_overturning` runs the same
   planets with the overturning).
4. Scenario tests whose planet changed: corner 27 (the relaxed loop) now
   settles in 11 years, never relaxed; of the planets relaxed at seed 3,
   corners 121 and 123 (13,000 km, 8-hour days, a 10-year orbit, 2,500
   W/m², the most water, 10 bar) still swing for 100 years without the
   relaxation (13.2 and 5.5 K) and settle relaxed (22 years from year 8, 28
   from year 5; corners 16, 49, 56, 58, 80, 82 and orbit 4 settle either
   way); the hottest orbit settles in 24 years relaxed from year 12 (51 from
   6); the moisture's dry planet (corner 21) in 6 years with the
   Newton–Krylov step (5); M4-44's hot water worlds (`ekman_layer_spacings`
   0) settle, corner 112 in 75 years (bound 70).
5. The bounds that no longer hold (below, "The question to the owner").

Passing, with their numbers to be recorded again: the fronts of M4-12 on
the sea surface with the energy balance's winds (40,000 cells −2.65,
−3.73, +2.02, +4.72 K; bounds 1.5, 2.5, 1, 1 K) and in the coupled state
(`proto_fit`: −2.20, −3.17, +2.42, +5.62 K, M4-40's; 109.2 Sv upwelling
within 5° of the equator), the frozen ocean (above), the sea
surface alone in 17 years (18 on 10,000 cells), M4-45's planets left (42,
28, 38, 15, 10 and 30 years), corners 85, 89, 96 and orbit 1, corner 112's
column step, corner 48 at 0° (45 years, relaxed from 8), Earth's loop
never relaxed at 1,000, 10,000 and 40,000 cells, M4-42's fallback tests
(finite; whether their fallbacks still act at the new `A` and `D` is
checked in the implementation by their mutants), the stage's own tests but
its golden values, and the bounds tests at seed 3 in release and debug
builds.

**The bounds planets through the stage** (`proto_stage`: `climate()` on the
world of the Crust stage, as the bounds tests; `scan/bounds.all`): all 405
runs of the 135 planets at seeds 1 to 3 settle every model, no warning, no
panic, every value finite; the coupled loops 1,591, 1,458 and 1,433 years
summed (M4-45's scan at the fit, `br1_fit`, the same sums), the slowest
corner 48 (71, 75, 79 years) and corner 50 at seed 2 (76); every moisture
within 7 years; Earth on 1,000 cells 16, 17 and 18 years. So every list of
`lib.rs` stays empty.

**The CLI's warnings planet** (corner 48 at obliquity 90°, seed 7) now
settles (26 years). A scan as M4-38's (`scan/warn.all`: corners 16, 17,
19, 48, 49, 51, 64, 96 and orbit 0 at obliquities 0, 45, 60 and 90° and
eccentricities 0.0167, 0.3 and 0.6, seeds 1 to 8, 1,000 cells): 41 of the
864 warn (51 on `main`, M4-39), 33 of them corner 16's (no water; its
energy balance), the others corners 48 and orbit 0 at 0° and 45°. Corner
48 at obliquity 0° at seed 7 (the same planet file with `obliquity_rad` 0)
warns of the coupled sea surface alone: its loop changes by 81.9 K in its
100th year, never relaxed (without the overturning it settles relaxed in 46
years), its energy balance (5 years) and moisture (4) settle; 3.6 s.

**Earth's loop run on to 10⁻⁵ K** (`proto_fixed`): on 40,000 cells 88
years, converged, its trigger firing in year 87 at the solves' floor, so
that its last year is relaxed (`relaxed_from_year` = 88); the state of the
stage's 10⁻³ K 5.9 × 10⁻⁴ K from it, the air 2.6 × 10⁻⁴ K (bounds
10⁻³ K); on 10,000 cells 70 years, never relaxed, 7.0 × 10⁻⁴ K and
2.5 × 10⁻⁴ K.

**Cost.** Earth's loop takes 56 years on 40,000 cells (19 on `main`),
272 s in the probe; the release suite of kuniumi-sim took 17 minutes and
the debug suite 21 (with the scans running; `mise run ci` on `main` about
25 minutes in all). Measured one run at a time in the implementation.

### The question to the owner

Five bounds of the tests do not hold with the overturning in the stage
(the prototype; the ticket asks that none is loosened silently):

| Test | Bound | Measured |
| --- | --- | --- |
| `earth_reaches_its_coupled_periodic_state` | 25 years | 56 (40,000 cells), 46 (10,000) |
| `earth_s_coupled_loop_on_the_mixed_layer` | 40 years | 56, 46 |
| `the_coupled_state_is_within_the_tolerance_of_its_fixed_point` | the loop to 10⁻⁵ K never relaxed | relaxed in its last year, 88 (its distance 5.9 × 10⁻⁴ K within 10⁻³ K) |
| `earth_stays_calibrated` (the sea surface with the energy balance's winds) | `P₂` −28 ± 1 K, worst band 5 K; debug within 2 K and 0.5 K of the energy balance alone | −31.51 K, 7.26 K (mean 287.50 K, within its 1 K); debug 2.44 K and 0.62 K |
| `slow_sea_surfaces_reach_a_stable_periodic_state` | 40 years | 41 (8 h, 0.1 bar, 60° on 10,000 cells; 19 on `main`) |

(and M4-44's scenario bound of 70 years, corner 112 now 75, group 4
above.) The sea surface alone with the energy balance's winds cannot be
calibrated as it was: those winds have no equatorial divergence, so the
overturning sinks water at the equator (M4-36), and without the
overturning, with the fitted `A` and `D`, it is further off (286.56 K,
−36.04 K, 11.44 K). Earth's loop is slower because its slowest mode decays
more slowly: from 10⁻³ K to 10⁻⁵ K in 32 years on 40,000 cells (about 0.87
a year; on `main` in 6, M4-38: about 0.46). Options (the recommended
first):

1. **Raise each bound to what it measures, with a margin**, stated in the
   test's comment and the Result: Earth's loop within 70 years in both
   tests; the loop to 10⁻⁵ K relaxed at most in the year it settles; the
   sea surface alone within 1 K of the mean, 4 K of `P₂` and 8 K in every
   band (debug: 3 K and 1 K of the energy balance alone); the slow sea
   surfaces within 50 years; M4-44's hot water worlds within 80. A new
   draft ticket (M4-47, depending on this one) for the slow mode of Earth's
   loop with the overturning (an acceleration of the loop that is never
   relaxed, or an extrapolation of its slow mode), which nothing else
   waits for.
2. As 1, without the follow-up ticket (the stage's cost accepted).
3. Run `earth_stays_calibrated` and `slow_sea_surfaces_reach_a_stable_periodic_state`
   on the sea surface without the overturning instead: the slow sea
   surfaces hold their 40 years there (31), but the calibration does not
   (above), so its bounds are raised anyway; Earth's loop as in 1.
4. Something else: for example, the acceleration of Earth's loop in this
   ticket (a change of the loop beyond the ticket's scope).

**Size.** About 60 lines of code and documentation comments in the model
and the loop, about 600 of tests (most the switch to `coastal()`, the
merges, the planets and numbers measured again), about 120 of golden
values, about 350 of documents (the module documentation, the design
document, the changelog) and the ticket: more than 800 lines, as M4-37,
which the owner took as one ticket. The parameters cannot land without the
tests and the golden values they change, so no split is proposed.

### The owner's decision (2026-11-30)

**Option 1**, and with it the plan below: each of the five bounds raised
to what it measures with a margin, the measured values in the tests'
comments and the Result (Earth's loop within 70 years in both tests; the
loop to 10⁻⁵ K relaxed only in the year it settles, if at all; the sea
surface alone within 1 K of the mean, 4 K of `P₂` and 8 K in every band,
debug within 3 K and 1 K of the energy balance alone; the slow sea surfaces
within 50 years; M4-44's hot water worlds within 80); a new draft M4-47
(depends on M4-43) for the slow mode of Earth's coupled loop with the
overturning, listed in `docs/tickets/README.md`.

### The finding on finer grids (2026-11-30, the implementation)

The timing of the stage (release, this machine, one run at a time, the
branch's code against `main`'s, `out/M4-43/branch/logs/timing.log`): on
10,000 cells 55.4 s (46 years) against 28.1 s (16), on 40,000 cells
314.8 s (56) against 164.9 s (19), but on 160,000 cells 5,853.8 s and the
coupled loop **not periodic after its 100 years** (the stage's warning),
against 993.7 s and 19 years. A trace of the same loop (M4-45's probe with
its hooks, `logs/trace_earth160k.txt`; its final state's hash
e085e6b052654703): its largest change stays at 15–26 K a year and its
residual at 7–12 K from year 3 to year 100 (23.9 K and 10.2 K in the last),
the residual never reversing after year 2, so the loop is never relaxed or
accelerated, while its upwelling rises from 169 Sv in year 1 to 456–524 Sv
in years 3 to 100 (on 40,000 cells from 108 to 182 Sv, the residual
falling overall, with single-year rises, to 0.11 K in year 19,
`logs/trace_earth40k.txt`): the behaviour of corners 57
and 59 on 10,000 cells (M4-46), now on Earth. The default grid of
`kuniumi generate` is 650,000 cells, unmeasured (its 100 years would take
about 6–7 hours). Memory at 650,000 cells (`logs/memory.log`, a scratch
test): the months' Ekman fluxes 12 × 3,899,988 = 46.8 million values,
374.4 MB; building the model with the overturning raises the resident
memory by 1.25 GB (peak 2.40 GB with the world and its energy balance);
the acceleration's history 6 iterates and residuals of 8.9 million values,
+835 MB.

### The owner's decisions (2026-11-30, the implementation)

- **Hold this ticket and do the finer grids first** (the recommended of
  four: the others were to split it as M4-40, to land it with the finding
  as a limitation, or to widen its scope): this ticket stays unmerged on
  its branch, a new draft M4-48 (Earth's coupled loop with the overturning
  on finer grids; depends on M4-45) comes before it, and this ticket then
  depends on M4-48. How M4-48 reaches `main` under the orchestrator's rules
  is a question of its own (the report of the implementation).
- **The two bounds this implementation set itself are accepted**: the
  frozen sub-step's precision bound 3 × 10⁻⁶ K (`FROZEN_STEP_BOUND_K`) and
  the 95 years of M4-44's hot water worlds (Result, "Deviations from the
  plan").

### The owner's decision on the mechanics (2026-11-30)

**The split, as M4-40** (option 1 of three: the others were the owner's
own `docs:` commit on `main` with M4-48 and this ticket blocked, or such a
commit by the implementer as an exception): under the orchestrator's rules
(every new commit on `main` a landed ticket it can verify; M4-48's
implementer starts from `main`; no history rewritten) this ticket is
narrowed to the record of its findings and lands with the drafts M4-48 and
M4-49; the implementation is kept on the local branch
`ticket/M4-49-climate-stage-ekman-overturning` (the branch of this ticket
at f092514), which M4-49 resumes after M4-48, rebased onto `main`.

### The plan (the record)

- This ticket: the findings above (from the logs, scans and traces under
  `out/M4-43/`) and the implementation's evidence in the Result; the
  implementation's plan below, kept as the plan M4-49 takes.
- The tickets M4-48 and M4-49 (from `TEMPLATE.md`; M4-49 takes this
  ticket's goal, scope, criteria and plan before the split, the owner's
  decisions and the implementation's branch), M4-47's `Depends on: M4-49`,
  M4-41's `Depends on: M4-49`, the rows of `docs/tickets/README.md` (M4-43
  renamed, M4-48 and M4-49 after it, before M4-41; M4-47 after M4-46).
- The documents that name M4-43 for the stage's overturning name M4-49:
  `sea_surface` ("The Ekman overturning" twice, the field's
  documentation), `coupling` ("Relaxation", "Convergence"), the design
  document (計算の流れ), the M4-36 and M4-44 entries of `CHANGELOG.md`, and
  M4-46's scope; `sea_surface`'s "Limitations" and `coupling`'s
  "Convergence" gain Earth's loop on 160,000 cells (follow-up M4-48). No
  entry of its own in `CHANGELOG.md`: no behaviour changes.

### The plan of the implementation (now M4-49's)

The principle of M4-37: the stage's model, `earth()`, wherever a test
checks Earth's climate, the stage or a planet as the stage runs it; an
explicit model where a test checks another's machinery or compares with
the model without the overturning. The bounds as option 1 (the owner's
decision).

**1. Parameters** (`sea_surface.rs`):
- `SeaSurfaceParams::earth()`: `ekman_overturning: true`.
- `single_layer()`: `γ = ∞` and `ekman_overturning: false`, the single
  layer of tickets M4-05 to M4-34 with the coastal upwelling.
- `EARTH_OLR_AT_FREEZING_W_M2` 203.4 → 203.0, `EARTH_DIFFUSION_W_M2_K`
  0.561 → 0.400: one pair for every sea surface with currents.
- `monthly_sea_surface_temperature` and the coupled loop take `earth()`, so
  the stage's sea surface is the overturning's with the deep water, the
  acceleration and the friction of the grid; nothing else changes in the
  model or the loop.

**2. Tests**:
- `test_worlds`: `earth_sea_*` and `earth_coupled_*` are the stage's, with
  the overturning; `overturning()`, `earth_overturning_sea_10k`,
  `earth_overturning_sea_reference` and
  `earth_overturning_coupled_reference` removed; new `coastal()`
  (`earth()` without the overturning: the stage's sea surface of tickets
  M4-37 to M4-45), `earth_coastal_sea_10k`, `earth_coastal_sea_reference`
  and `earth_coastal_coupled_reference` for the comparisons (computed only
  by the tests that take them).
- `sea_surface/tests.rs`: `the_parameters` (203.0, 0.400, the option on in
  `earth()`, off in `single_layer()`); `earth_stays_calibrated` with the
  bounds of option 1 and the model without the overturning printed;
  `slow_sea_surfaces_reach_a_stable_periodic_state` within 50 years;
  `extreme_planets_stay_finite` merged with M4-36's
  `extreme_planets_stay_finite_with_the_overturning` (the stage's model,
  the latter's planets and checks, the year's budget; the coastal
  upwelling's zero on the water world dropped); the golden fingerprint of
  the sea surface recorded again and the overturning's
  (`golden_fingerprint_of_earth_overturning_sea_surface`) removed; the Earth
  tests' numbers measured again.
- `sea_surface/overturning/tests.rs`: the comparisons with the model
  without the overturning on `coastal()` and its shared runs; the panics on
  `coastal()`; `earth_s_ocean_carries_heat_through_the_tropics`,
  `earth_s_equator_is_cold_in_the_coupled_loop` and
  `earth_with_the_overturning_converges` on the stage's runs.
- `sea_surface/two_layer/tests.rs`: the hand tests that build
  `SeaSurfaceModel::new` take `coastal()`.
- `coupling/tests.rs`: `earth_reaches_its_coupled_periodic_state` and
  `earth_s_coupled_loop_on_the_mixed_layer` within 70 years;
  `the_coupled_state_is_within_the_tolerance_of_its_fixed_point` makes the
  upwelling again with the overturning (the model of `from_stress` with
  the returned deep water: its `upwelling_m3_s`) and lets the loop to
  10⁻⁵ K be relaxed in its last year only; the relaxed loop's tests and
  golden value on corner 121 at seed 3 (corner 27's loop no longer
  relaxes), checked by its mutant (the loop without the relaxation swings);
  the hottest orbit's numbers and golden value; Earth's 1,000-cell hashes
  with the overturning (with the friction of the grid and without it);
  M4-44's hot water worlds within 80 years; M4-42's fallback tests run as
  before (`Control::stabilised` off, `ekman_layer_spacings` 0), each
  checked by its mutant (the fallback removed panics), on another planet or
  seed where it no longer acts (M4-40's fit: corner 120 lost a coarse
  level's diagonal in year 3 at seed 1 and stopped unconverged in year 3
  at seed 2); every other scenario test (corners 70, 85, 89, 96 and 112,
  corner 48 at 0°, orbit 1, Earth on 1,000 cells) measured again and
  checked by its mutant, another planet where its scenario no longer
  shows.
- `moisture/tests.rs`: the dry planet's years (6) and the golden value.
- `stage_tests.rs`: the golden values.
- Debug builds (10,000 cells): every debug bound measured again (above:
  all hold but the two of option 1).
- `lib.rs`: the lists stay empty; their documentation from the bounds tests
  at seed 3 in release and debug builds and the scan of `proto_stage` at
  seeds 1 to 3 (above), run again on the branch.
- `kuniumi-cli` (`tests/cli.rs`): the 30 climate fields' golden values;
  `generate_prints_the_warnings_of_the_stages` on corner 48 at obliquity
  0° at seed 7 (above).

**3. Golden values** (world-breaking), recorded again after the other tests
passed and the maps were viewed: group 1 above.

**4. Documents**: `sea_surface` (the module: the stage's sea surface is the
overturning's; "The Ekman overturning" measured in the stage; "The deep
water" and "The friction of the grid" as the stage's; "Calibration": the
fit; "Limitations": the planets that do not settle, the slower loop, the
sea surface alone off its calibration), `SeaSurfaceParams` (fields,
`earth`, `single_layer`, the constants), `coupling` ("The loop",
"Relaxation": the acceleration of the stage's relaxed loops,
"Convergence", "Cost"), `climate.rs` (the stage, its cost), `lib.rs` (the
bounds' lists), `docs/design-ja.md` (構成要素: rows 海流 and 海面水温;
計算の流れ: the stage with the overturning; 較正: the fit),
`CHANGELOG.md` (Changed: `earth()`, `single_layer()`, `A` and `D`;
World-breaking), M4-47 (draft, option 1) in `docs/tickets/README.md`.

**5. Maps, timing and memory**: a scratch renderer in a copy of the
branch (as M4-36's) into `out/M4-43/` on 40,000 cells, the stage's coupled
state against `main`'s: the annual sea-surface temperature, its departure
from its 2° zonal mean and the difference; the annual vertical velocity of
the surface layer; the annual temperature and precipitation and their
differences. The Climate stage's time (release, one run at a time) on
10,000, 40,000 and 160,000 cells against `main`. At 650,000 cells: the
months' Ekman fluxes (`12 × 6n` values: their size from the grid's CSR
entries) and the peak resident memory of building the model (a scratch
test); the acceleration's history (Earth's loop is never relaxed, and a
relaxed planet's loop there would take hours) from the lengths of its
vectors and the peak resident memory of a scratch test that feeds
`Anderson` six iterates of those lengths.

## Acceptance criteria

- [x] The refinement's and the implementation's measurements recorded
      (above and in the Result): the fit, the suites, the bounds planets,
      the scenario tests and their mutants, the golden values, the maps,
      the timing and the memory, each as in its log under `out/M4-43/`.
- [x] The finding on finer grids recorded: Earth's loop on 160,000 cells
      not periodic after its 100 years, with its trace and the timing.
- [x] M4-48 (depends on M4-45) and M4-49 (depends on M4-48) exist as
      drafts and are listed in `docs/tickets/README.md` after M4-43 and
      before M4-41; M4-41 and M4-47 depend on M4-49; the implementation is
      kept on the local branch `ticket/M4-49-climate-stage-ekman-overturning`;
      the documents that named M4-43 for the stage's overturning name M4-49.
- [x] No behaviour changes: no code but documentation comments, every
      golden value unchanged.
- [x] `mise run ci` passes.

The criteria of the implementation, before the split (now M4-49's):

- Earth's coupled state (the stage's loop, 40,000 cells, seed 1,
  release) with `A` = 203.0 W/m², `D⊕` = 0.400 W m⁻² K⁻¹ and `U_g` =
  1.5 m/s meets M4-17's targets: 288.0 ± 0.3 K, `P₂` −28.0 ± 0.5 K,
  every 10° band within 5 K, 1.0 ± 0.1 m/yr, 25 ± 3 kg/m²
  (`earth_is_calibrated_with_its_coupled_climate`; prototype 288.030 K,
  −27.984 K, 4.70 K, 1.060 m/yr, 24.9 kg/m²); it settles within the
  years of option 1, never relaxed, within 10⁻³ K of the loop run on
  to 10⁻⁵ K; M4-12's fronts and the frozen ocean's bounds of M4-37 hold
  in it.
- M4-36's criteria hold in the stage: the large ocean's equator at
  least 2 K colder than its 5–10° N and S, the ocean's northward
  transport at least 1.3 PW at 10°, 15°, 20° N and as large southwards
  at 10–20° S (0.8 PW with the energy balance's winds), on 40,000 cells
  (debug: 10,000 cells, 1.0 and 0.6 PW), against the sea surface
  without the overturning.
- Every planet of the bounds tests (Earth, the 128 corners, the 6 orbit
  planets; 1,000 cells) finite and settled or listed with its warning:
  the bounds tests at seed 3 in release and debug builds, a scan of the
  stage at seeds 1 to 3 recorded in the Result.
- The machinery tests on `coastal()` or `single_layer()`; `earth()`
  has the overturning and `single_layer()` not; the duplicates merged;
  every scenario test checked by its mutant; the bounds that change
  those the owner decided, each with its measured value in its comment.
- Golden values recorded again (plan step 3) after the tests and the
  maps, the others unchanged; the stage's timing on 10,000, 40,000 and
  160,000 cells and the memory at 650,000 cells recorded; the maps in
  `out/M4-43/` viewed and described; the design document's rows,
  計算の流れ and 較正 updated.
- `mise run ci` passes.

## Verification

```sh
git diff main -- crates   # documentation comments only
git log --oneline main..ticket/M4-49-climate-stage-ekman-overturning
```

The prototype's and the implementation's logs, scans, traces and maps in
`out/M4-43/` (`proto/`, `branch/`, `mutants/`, `maps/`).

## Result

What was done (the record, this ticket's commit):
- The findings recorded above: the refinement's prototype, the owner's
  decisions, the implementation's finding on finer grids, and below the
  implementation's evidence.
- The split the owner decided: this ticket renamed and narrowed; new
  drafts M4-48 (Earth's coupled loop with the Ekman overturning on finer
  grids; depends on M4-45) and M4-49 (the Climate stage with the Ekman
  overturning: this ticket's goal, scope, criteria and plan before the
  split, the owner's decisions and the implementation's branch; depends on
  M4-48), listed in `docs/tickets/README.md` after M4-43 and before M4-41,
  which depends on M4-49; M4-47 (the owner's decision in the
  implementation) depends on M4-49 and is listed after M4-46.
- Documentation only (`git diff main -- crates`: comments): `sea_surface`
  ("The Ekman overturning" and the field `ekman_overturning` name M4-49,
  after M4-48, for the stage's overturning; "Limitations" records Earth's
  loop on 160,000 cells), `coupling` ("Relaxation" and "Convergence" name
  M4-49; "Convergence" records the finding); `docs/design-ja.md` (計算の流れ:
  M4-49, after M4-48); `CHANGELOG.md` (the M4-36 and M4-44 entries name
  M4-49; no entry of its own: no behaviour changes); M4-46's scope (M4-49;
  Earth on finer grids is M4-48's).

The implementation, kept on the local branch
`ticket/M4-49-climate-stage-ekman-overturning` (f092514; its commits from
0257078 "tests first" to f092514), for M4-49:
- `sea_surface.rs`: `SeaSurfaceParams::earth()` with `ekman_overturning`
  on (the Climate stage's sea surface: the overturning with the deep water,
  the acceleration and the friction of the grid of M4-44 and M4-45);
  `single_layer()` with it off (the single layer and the coastal upwelling
  of M4-05 to M4-34); `EARTH_OLR_AT_FREEZING_W_M2` 203.4 → 203.0 W/m² and
  `EARTH_DIFFUSION_W_M2_K` 0.561 → 0.400 W m⁻² K⁻¹ (M4-40's fit). No other
  code changes: the model and the loop are M4-45's.
- Tests: `test_worlds` (`coastal()`, `earth_coastal_sea_10k`,
  `earth_coastal_sea_reference`, `earth_coastal_coupled_reference`; the
  overturning's duplicates removed); the machinery of
  `SeaSurfaceModel::new` and the comparisons with the single layer on
  `coastal()` (`two_layer`'s `mixed()`), M4-36's comparisons against the
  coastal runs; the duplicates merged (the overturning's golden sea surface
  into `golden_fingerprint_of_earth_sea_surface`, its extreme planets into
  `extreme_planets_stay_finite`); the owner's bounds; the scenario tests
  measured again and moved where their scenario no longer shows; the
  golden values; the CLI's warnings planet.
- Documents: `sea_surface` (the module's first paragraph, "The Ekman
  overturning" with the stage's numbers, "Calibration", "Limitations", the
  parameters' and constants' documentation,
  `monthly_sea_surface_temperature`), `coupling` ("The loop", "Relaxation",
  "Convergence", "Cost", `coupled_sea_surface`, `coupled_run`),
  `climate.rs` (the models, the stage, `Climate::sea_surface`, "Cost"),
  `lib.rs` (the bounds' lists, the debug corners), `docs/design-ja.md`
  (構成要素 rows 海流 and 海面水温; 計算の流れ: the deep water, the
  acceleration, the stage's loop; 較正: the fit), `CHANGELOG.md` (Changed,
  World-breaking), M4-47 (draft, the owner's decision).

Deviations from the plan:
- The split (the owner's decision on the mechanics, above): the
  implementation does not land here; it is M4-49's, after M4-48. Its
  `mise run ci` was not run (its suites were, below), and the review loop
  reviewed this record. The kept branch's name matches `ticket/<ID>-*`
  (the owner's decision), so until M4-48 lands an `implement-all-tickets`
  run resumes it first or stops at its preflight (M4-49's notes).
- In the implementation, accepted by the owner (2026-11-30): M4-44's hot
  water worlds (`the_hot_water_worlds_settle_with_their_deep_water`) are
  bounded at 95 years, not the 80 of the question: the prototype had
  stopped at corner 112's 75 years, and the whole test measures corner
  113 at 87 (48, 50, 112–115, 120, 122: 57, 55, 75, 87, 45, 43, 20, 17;
  orbit 0 at seed 2 32), so the owner's rule (what it measures, with a
  margin) gives 95. Corner 120 now relaxes (from year 12), so the planet
  settled by its deep water alone is orbit 0 at seed 2 (never relaxed,
  32 years).
  `FROZEN_STEP_BOUND_K` of the sea surface's frozen sub-step tests 2 → 3 ×
  10⁻⁶ K, a bound outside the five of the question: the single layer's
  first set is 2.35 × 10⁻⁶ K from the whole sub-step with the new `A` and
  `D`, 2.4 × 10⁻⁸ K with both solves to 10⁻¹² (a scratch build), so the
  solves' tolerance sets it, as in M4-37, which raised it from 10⁻⁶.
- In the implementation: scenario tests moved (each checked by its
  mutant, below): the digest pause to corner 22 (corner 70 no longer relaxes without it), the air
  temperature's drive to corners 112 and 114 (corners 85, 89 and orbit 1
  settle with the sea surface's drive too), the coarse levels' fallback to
  corner 120 at seed 1 (corner 122 at seed 1 meets no such level), besides
  the relaxed loop's corner 121 of the plan.
- In the implementation:
  `the_coupled_state_is_within_the_tolerance_of_its_fixed_point` makes the
  upwelling again from the remade currents and the returned deep water
  (`from_stress_with_deep_water`'s `upwelling_m3_s`).

Evidence of the record:
- Criteria 1 and 2: the sections above and the implementation's evidence
  below, each number from its log: `out/M4-43/proto/logs/` (the
  prototype's suites, `fixed_*.log`, `fit_*.log`, `coastal_checks.log`),
  `proto/scan/` (`bounds.all`, `warn.all`), `branch/logs/` (`rel1.log` and
  `dbg1.log`: the suites of 65385e1; `timing.log`, `memory.log`,
  `trace_earth160k.txt`, `trace_earth40k.txt`, `trace_c121.txt`,
  `trace_orbit0.txt`, `hot_water_full.log`, `dump_*.log`), `mutants/logs/`
  and `mutants/scan/`, the maps in `out/M4-43/maps/`.
- Criterion 3: `docs/tickets/M4-48-overturning-earth-fine-grids.md` and
  `docs/tickets/M4-49-climate-stage-ekman-overturning.md` (drafts,
  depending on M4-45 and M4-48), their rows in `docs/tickets/README.md`
  after M4-43 and before M4-41, M4-41's and M4-47's `Depends on: M4-49`;
  `git branch` lists `ticket/M4-49-climate-stage-ekman-overturning` at
  f092514; outside the done tickets' own history no document names M4-43
  as the ticket of the stage's overturning (`git grep M4-43`).
- Criterion 4: `git diff main -- crates`: documentation comments of
  `sea_surface.rs` and `coupling.rs` only; every golden value passes
  unchanged in `mise run ci`.
- Criterion 5: `mise run ci` passes on the record's final tree (28 min
  55 s, `out/M4-43/ci2.log`, after the review's fixes; before them 25 min
  10 s, `ci1.log`): fmt, clippy `-D warnings`, rustdoc, the browser
  build's lints, 2,441 tests summed over debug and release (kuniumi-sim
  724 in debug, 652 s, and 718 in release, 341 s), MSRV 1.85.0, cargo-deny
  (advisories, bans, licences and sources ok): the same tests and golden
  values as `main`.

Evidence of the implementation (the branch; release, this machine, unless
said; the scratch tools under the git-ignored `out/M4-43/`: `branch/` (`sync.sh`: `git archive` of the
branch with the renderer, the timing and memory probes and the hook
`PROTO_MAIN` for `main`'s sea surface), `mutants/` (env-controlled mutants
of the branch, `sync.sh`), `proto/` (the refinement's prototype)):

1. Criterion 1 (Earth's fit). `earth_is_calibrated_with_its_coupled_climate`:
   288.030 K, `P₂` −27.984 K, the worst band 4.70 K, 1.0604 m/yr,
   24.92 kg/m² (targets 288.0 ± 0.3 K, −28.0 ± 0.5 K, 5 K, 1.0 ± 0.1,
   25 ± 3; M4-40's numbers to every printed digit); debug (10,000 cells)
   288.074 K and −26.269 K against the energy balance's 288.332 K and
   −26.182 K, 0.893 m/yr, 23.4 kg/m². `earth_reaches_its_coupled_periodic_state`
   and `earth_s_coupled_loop_on_the_mixed_layer`: 56 years on 40,000 cells,
   46 on 10,000 (bound 70, the owner's), `earth_s_loop_is_never_relaxed`:
   neither relaxed. `the_coupled_state_is_within_the_tolerance_of_its_fixed_point`:
   the loop to 10⁻⁵ K takes 88 years, relaxed in that year only, the stage's
   state 5.9 × 10⁻⁴ K from it (the air 2.6 × 10⁻⁴ K; bound 10⁻³), the winds
   of its air 1.6 × 10⁻⁴ m/s from the returned ones (2 × 10⁻³), the currents
   and the overturning's upwelling made again 3.6 × 10⁻⁸ and 3.1 × 10⁻⁷ of
   their largest from the returned (10⁻⁵). M4-12's fronts in the coupled
   state: −2.20, −3.17, +2.42, +5.62 K (bounds −1.5, −2.5, +1, +1), on
   10,000 cells −2.03, −3.04, +3.09, +8.82 K. `the_frozen_polar_ocean_swings_as_observed`:
   35.47 K, −34.93 °C, +0.53 °C, land 38.73 K, the south 24.82 K (bounds
   30–36 K, −28 °C, +1.5 °C, 0.8 × land, 14 K); debug 33.29 K, −33.05 °C,
   +0.24 °C.
2. Criterion 2 (M4-36's criteria in the stage).
   `earth_s_equator_is_cold_in_the_coupled_loop`: the large ocean 55–160° E,
   its equator 24.29 °C, 5.44 and 6.33 K colder than 5–10° N and S (bound
   2 K); without the overturning (`coastal()`, the same `A` and `D`) 35.35 °C,
   0.85 and 0.94 K warmer; debug 165° E–135° W, 18.38 °C, 4.77 and 7.93 K
   colder (33.44 °C, 1.13 and 0.71 K warmer).
   `earth_s_ocean_carries_heat_through_the_tropics`: coupled 1.90, 1.86,
   1.73 PW at 10, 15, 20° N and −2.15, −2.14, −2.01 at 10–20° S (bound 1.3;
   without 0.19, 0.30, 0.39), with the energy balance's winds 1.02, 1.25,
   1.16 and −1.04, −1.34, −1.29 (0.8); debug coupled 1.49, 1.52, 1.42 and
   −1.87, −1.89, −1.84 (1.0), the energy balance's winds 0.88, 1.09, 1.04
   and −1.11, −1.35, −1.34 (0.6).
3. Criterion 3 (the bounds planets). The bounds tests (`lib.rs`, seed 3)
   pass in release and debug builds with every list empty (the suites of
   65385e1, `rel1.log` and `dbg1.log`). The stage's models of the 135
   planets at seeds 1 to 3 (`proto_stage` on the prototype's tree, whose
   loops are the branch's: `mutants/scan/base`, `proto_loop` on the
   branch's code, all 405 settled in the same years): all 405 runs settle
   every model with no warning and every value finite, the coupled loops in
   1,591, 1,458 and 1,433 years summed, the slowest corner 48 in 71, 75 and
   79 years, every moisture within 7 years; Earth in 16, 17 and 18.
4. Criterion 4 (the tests). `the_parameters`,
   `the_parameters_of_the_mixed_layer` and
   `without_the_option_the_model_is_m4_05_s` check `earth()` with the
   overturning and `single_layer()`/`coastal()` without; they and
   `extreme_planets_stay_finite` (the water world upwells with the
   overturning) failed before the implementation (the tests-first commit).
   The owner's bounds, each with its measured value in its comment:
   Earth's loop 56 and 46 years (70); the loop to 10⁻⁵ K relaxed only in
   year 88, its last; the sea surface alone 287.499 K, −31.512 K, 7.26 K
   (1 K, 4 K, 8 K; debug 2.44 K and 0.62 K from the energy balance alone,
   bounds 3 K and 1 K); the slow sea surfaces 41 years (50); M4-44's hot
   water worlds 87 years at most (95, above). Every scenario test fails
   against its mutant in a scratch copy of the branch (`mutants/`,
   env-controlled): the relaxed loop (corner 121, 22 years from year 8)
   without the relaxation swings for 100 years, 13.2 K (in the test);
   without the kept settled year corner 70 cut at 5 years returns year 5,
   unsettled (3.4 × 10⁻³ K); without the digest pause corner 22 relaxes
   from year 10; without the partial years of the two layers corner 96
   takes 88 years (bound 20); without the swing's drop corner 48 at 0° with
   one layer does not settle (57.8 K); with the step on the cell's capacity
   corner 112 does not settle (0.37 K); with the sea surface's drive
   corners 112 and 114 do not settle (2.7 × 10⁻³ and 3.2 × 10⁻² K); without
   the circulation's bound the hottest orbit takes 43 years under winds of
   10,987 m/s; without the solves solved again corner 120 at seed 2 panics
   in the circulation; without the coarse levels' fallback corner 120 at
   seed 1 panics in year 3 (row 62 at −0.2769, as M4-40 found); without the
   deep water and the acceleration corner 48 does not settle (12.3 K);
   without the friction of the grid corner 112 at seed 1 does not settle
   (0.61 K). The moisture's dry planet takes 6 years with the Newton–Krylov
   step, 9 with the balance step alone. Earth's 1,000-cell hashes with the
   overturning are M4-45's scans' at this fit (0xBD08_53F9_C7E5_6CC6, 18
   years; without the friction 0x94B4_21C6_50AB_244A, 27 years).
5. Criterion 5 (golden values, timing, memory, maps, design). The golden
   values recorded again after the tests above passed and the maps were
   viewed: the sea surface 0xA37A_311A_A87C_E451 (18 years; the same value
   the prototype's tree and the branch's give, and M4-36's overturning
   golden merged into it), the moisture 0x02F2_D049_F646_5E7A, the coupled
   loop 0xCB76_094D_8497_78BA (46 years), the relaxed loop (corner 121)
   0xD1BA_1D01_12F2_325A (22 years), the hottest orbit
   0x7C45_71E4_4FEB_2964 (24 years), the stage's 30 fields
   (`temperature_annual` 0x2845_A0B1_D047_7252), the CLI's 30 climate
   fields (`temperature_annual` 0x0A00_C15E_0FEE_3FFB; the prototype's tree gives the same); each the same in debug and release; the other
   golden values unchanged. The stage's time (`branch/logs/timing.log`,
   release, one run at a time, the branch against `main`): 55.4 s (46
   years) against 28.1 s (16) on 10,000 cells, 314.8 s (56) against
   164.9 s (19) on 40,000, and on 160,000 5,853.8 s, the coupled loop not
   periodic after its 100 years, against 993.7 s (19): the finding above.
   Memory at 650,000 cells (`memory.log`): the months' Ekman fluxes
   374.4 MB (12 × 3,899,988 values), building the model +1.25 GB (peak
   2.40 GB), the acceleration's history +835 MB (8.9 million values an
   iterate). Maps (`out/M4-43/maps/`, 40,000
   cells, the stage's climate against `main`'s, viewed):
   `sst_annual.png` (268–306 K): a cold band along the equator of the large
   ocean and of the narrow ocean west of it, between warm bands at about
   5–15° N and S, the polar seas at freezing; `sst_less_main.png` (±10 K;
   −16.3 to +8.0 K): the equator 10–16 K colder, the subtropics and the
   southern ocean 1–3 K warmer, the high latitudes unchanged or slightly
   colder; `sst_zonal_anomaly.png` against `sst_zonal_anomaly_main.png`
   (±6 K): the same coastal pattern (cold subtropical west coasts, warm
   western boundary currents), the large ocean's broad warm equatorial
   anomaly of `main` narrowed to a warm line in its east and the narrow
   ocean's equator colder than its zonal mean; `vertical_m_yr.png`
   (±100 m/yr; −801 to +771 m/yr at single cells): upwelling just north
   of the equator over the east of the large ocean and just south of it
   in the west, a line of sinking water between, the coasts by their
   orientation, weak sinking at 20–35° and rising at 45–60° (M4-36's
   pattern); `temperature_annual_less_main.png` (±6 K): the
   equatorial oceans colder (10° band means about −5 K over the ocean),
   the subtropical oceans 1–2 K warmer, the land poleward of 50° N 2–4 K
   colder (band means −2.3, −3.3, −4.0 and −4.0 K), the southern ocean
   0.5–1.3 K warmer; `precipitation_annual.png` and its difference (±1 m/yr):
   the rain leaves the equatorial oceans (−2.1 and −2.3 m/yr in their 10°
   bands) for two bands at 10–20° N and S (+1.0 to +1.25 m/yr), a double
   ITCZ; `wind_east.png` and its difference (±3 m/s): trades, westerlies
   and polar easterlies as before, weak equatorial westerlies over the
   west of the large ocean and of the narrow one, and within 10° of the
   equator changes of up to about 2 m/s, more westerly at 5–10° N and S
   over the large ocean, more easterly over two patches of the narrow
   ocean's equator. The
   design document's rows 海流 and 海面水温, 計算の流れ and 較正 updated.
6. Criterion 6. `mise run ci` not run on the implementation (the split).
   The suites cited above, `rel1.log` and `dbg1.log`, are those of its
   first implementation commit, 65385e1, with the 12 and 11 failures that
   its later commits fixed (the golden values and the scenario tests); on
   its last commit, f092514 (a `git archive`): the release suites pass
   (the review's run, `out/review/M4-43/f092514_release.log`: kuniumi-sim
   716, kuniumi-cli 13 and 16), and the debug suites too (`out/M4-43/f092514/debug.log`, 31 min: 1,153
   tests, kuniumi-sim 722, kuniumi-cli 13 and 16, 0 failed);
   `cargo clippy` (`-D warnings`) and `cargo fmt --check` passed on
   a86f3b6.

Review: 1 round, approved, with six minor findings and two nits, all
fixed: R1-1 (on 40,000 cells the residual falls overall, with single-year
rises, not every year; here and in M4-48), R1-2 (the implementation's
suites cited were those of 65385e1, with their 12 and 11 failures; the
suites of f092514 now cited: release in the review's run, debug in this
ticket's), R1-3 (the kept branch's name matches `ticket/<ID>-*`, so until
M4-48 lands an `implement-all-tickets` run resumes it first or stops at
its preflight: noted in M4-49 and above), R1-4 (the branch's about 100
references to M4-43 as the stage's ticket become M4-49 when it resumes:
noted in M4-49), R1-5 (Follow-ups lists M4-48 and M4-49), R1-6 (M4-48's
criteria keep M4-36's criteria in the coupled state with its remedy),
R1-7 (`coupling` "Convergence": from the third year; 456–524 Sv), R1-8
(the sentences on M4-48 given their verb and rewrapped). The reviewer
re-ran `mise run ci` (24 min 22 s, 2,441 tests), the release suites of
f092514 from `git archive`, and recomputed every number of the record from
its log (the fit, the suites, the scans, the mutants, the timing, the
memory, the 160,000-cell trace) and viewed four maps. After the fixes
`mise run ci` again: passes (28 min 55 s, `out/M4-43/ci2.log`, 2,441 tests,
kuniumi-sim 724 and 718, 0 failed; MSRV 1.85.0; cargo-deny ok).

Follow-ups: M4-48 and M4-49 (drafts, the owner's split); M4-47 (draft; the
owner's decision in the implementation).

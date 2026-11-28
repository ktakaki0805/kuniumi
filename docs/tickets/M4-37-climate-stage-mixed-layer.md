# M4-37 The Climate stage on the mixed layer

- Status: done
- Milestone: M4
- Depends on: M4-35
- Crates: kuniumi-sim (stages/climate: sea_surface, sea_surface/two_layer, coupling, moisture, the stage's documentation, test_worlds and the tests of sea_surface, two_layer, coupling, moisture and the stage; the bounds tests of lib.rs), kuniumi-cli (tests: golden values, the warnings test's planet); tools (moisture_step_reference.py: a comment)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ; 気候モデル / 較正：地球を正解として使う
- Decisions: D-08, D-22

## Goal

The Climate stage runs the sea surface with the mixed layer of M4-12 in
the coupled loop of M4-35, so that generated worlds have its sharp
sea-surface fronts, with `A` and `D` (and the gust speed `U_g`) fitted
again on its coupled state.

## Scope

Split from M4-35 while refining it (approved by the owner on 2026-11-28;
M4-35's "Findings" give the prototype's numbers).

In:
- `SeaSurfaceParams::earth()` takes `γ` = 23.4 W m⁻² K⁻¹
  (`AIR_SEA_COUPLING_W_M2_K`); `single_layer()` gives the limit `γ = ∞`;
  `with_mixed_layer` removed (`CHANGELOG.md`, Removed).
- **The frozen ocean's inversion, decided by the owner (option (c))**:
  the winter inversion's shares `g_i` of M4-28 are 1 at the ocean cells in
  the two layers' diffusion (the edge between an ocean cell and dark snow on
  land takes the harmonic mean of 1 and the land's share): over the sea the
  separation of the ice's surface from the transport is the air–sea
  coupling `1/γ`, over land the share of M4-28, each counted once.
  M4-35's prototype, `A` and `D` fitted: the frozen ocean north of 70° N
  swings by 32.91 K, coldest month −31.98 °C, warmest +0.93 °C (the single
  layer 32.76 K, −32.61 °C, +0.16 °C; observed about 33–34 K).
- `A` and `D` of the model with currents fitted again on the coupled state
  of the Earth-parameter world (40,000 cells, seed 1) to M4-17's targets:
  mean surface temperature 288.0 ± 0.3 K, `P₂` −28.0 ± 0.5 K, every 10°
  band within 5 K, precipitation 1.0 ± 0.1 m/yr (M4-35's prototype:
  203.3 W/m² and 0.550 W m⁻² K⁻¹ give 288.010 K and −28.245 K; the final
  fit lands near 203.4 and 0.557; this ticket's prototype, below: 203.4
  and 0.561).
- **The gust speed, decided by the owner**: `U_g` 2 → 1.5 m/s
  (`MoistureParams::GUST_SPEED_M_S`) if the fitted coupled state's
  precipitation stays above 1.1 m/yr (the prototype: 1.111 m/yr at 2 m/s,
  1.085 at 1.5; this ticket's prototype 1.104 and 1.079).
- **Limits accepted by the owner** (until M4-38): M4-28's bound of the
  frozen ocean's warmest month raised from +0.5 °C to +1.5 °C (about
  +0.9 °C with the two layers); the test of the slow sea surfaces
  (`slow_sea_surfaces_reach_a_stable_periodic_state`, M4-33's partial
  years) run on the single layer, the two layers' years recorded (8-hour
  days at 0.1 bar and 60° on 10,000 cells: 91 years from the warm start in
  M4-35's prototype, 61 in this ticket's); corner 96's coupled loop at the
  edge of `MAX_YEARS` (99–100 years at seeds 1–3), warned where it misses.
- The tests of the single layer's machinery (partial years, the open
  water's Sherman–Morrison returns, the frozen sub-step, the Jacobi
  comparison, the periodic state's tolerance) on an explicit single layer;
  the Earth tests of the sea surface on the two layers with their bounds.
- The bounds tests (lists of unsettled planets measured again), the golden
  values of the sea surface, the moisture, the stage and the CLI's world
  (world-breaking, `CHANGELOG.md`), the timing of the stage (10,000,
  40,000 and 160,000 cells), the design document's rows 気温 and 海面水温
  and 較正, and the maps of the stage in `out/M4-37/`.

Out:
- An acceleration of the two layers' frozen seas (M4-38).
- The cold tongue (M4-36).
- A field of the sea-level air temperature over the ocean: the stage's
  temperature fields keep the cells' means, over the ocean the surface
  node (the sea surface, or the ice's surface under full ice), as M4-12
  decided.

## Implementation notes

The ticket was `draft` ("To be refined from M4-35's Findings and its
Result"). Refined from them and from a prototype on the ticket's branch
(environment hooks for `γ`, `A`, `D`, `U_g` and the inversion's shares at
sea, not committed: the patch, its `README.txt` and the logs in the
git-ignored `out/M4-37/probe/`; release, this machine, several runs at a
time).

### The prototype's numbers

**The fit** (the coupled state of the Climate stage on the
Earth-parameter world of seed 1, 40,000 cells, two layers, option (c);
`A` in W/m², `D⊕` in W m⁻² K⁻¹; the targets of M4-17; the precipitation at
`U_g` = 2 m/s unless stated):

| `A` | `D⊕` | mean | `P₂` | worst band | precipitation |
| --- | --- | --- | --- | --- | --- |
| 203.3 | 0.557 | 288.037 K | −28.113 K | 4.17 K | 1.110 m/yr |
| 203.4 | 0.556 | 287.956 | −28.193 | 4.04 | 1.106 |
| 203.4 | 0.557 | 287.963 | −28.156 | 4.07 | 1.105 |
| 203.5 | 0.558 | 287.896 | −28.163 | 3.99 | 1.101 |
| 203.4 | 0.560 | 287.985 | −28.047 | 4.14 | 1.079 at 1.5 m/s |
| **203.4** | **0.561** | **287.993** | **−28.011** | **4.16** | **1.104; 1.079 at 1.5 m/s** (24.6 kg/m²) |
| 203.4 | 0.562 | 288.000 | −27.975 | 4.19 | 1.079 at 1.5 m/s |
| 203.3 | 0.561 | 288.066 | −27.969 | 4.26 | 1.083 at 1.5 m/s |

The sensitivities: `∂T̄/∂A` −0.74 K per W/m², `∂P₂/∂D` +0.37 K per 0.01,
`∂P₂/∂A` −0.43 K per W/m², `∂T̄/∂D` +0.07 K per 0.01; the Newton step from
203.4 and 0.557 lands at `D⊕` = 0.5612, rounded to 0.001 as in M4-05 to
M4-28: **`A` = 203.4 W/m², `D⊕` = 0.561 W m⁻² K⁻¹**. (M4-35's projection,
0.557, came from its prototype, whose loop was not quite the landed one.)
At `U_g` = 2 m/s the fitted state rains 1.104 m/yr, above 1.1, so by the
owner's decision **`U_g` = 1.5 m/s**: 1.079 m/yr and 24.6 kg/m² of
precipitable water (targets 1.0 ± 0.1 and 25 ± 3). The moisture does not
feed back on the temperatures, so `U_g` leaves the fit unchanged.

**The frozen ocean** north of 70° N (972 ocean cells under full ice in
their coldest month), fitted: range 32.62 K, coldest month −31.65 °C,
warmest +0.97 °C; land poleward of 70° N 33.96 K, the frozen ocean south of
70° S 25.28 K (M4-28's other bounds: at least 0.8 times the land's, at
least 14 K).

**The release suite of kuniumi-sim** with these values (651 tests): 606
pass, the bounds tests among them (Earth, the 128 corners and the 6 orbit
planets on 1,000 cells at seed 3 all settle, none warns), Earth's coupled
loop on 40,000 cells settles in 23 years, never relaxed, 7.4 × 10⁻⁵ K from
the loop run on to 10⁻⁵ K (31 years). 45 fail, in five groups:

1. Golden values (7): the sea surface (M4-05's and M4-12's, now the same
   model), the moisture, the coupled mixed layer, the relaxed loop, the
   hottest orbit, the stage's 30 (and the CLI's 30, not run).
2. The single layer's machinery run on `earth()`, which now has two
   layers (state lengths, the single layer's hand values, the
   comparisons): 17 tests of `sea_surface/tests.rs` (the closed and frozen
   basins, the frozen cell's upwelling, the currents under ice, upwelling
   by area, the budget, the Sherman–Morrison returns, the return under
   ice, the months' prediction and record, the Jacobi comparison, M4-05
   without ice, without currents, the frozen sub-step and the partial
   years, the periodic state's tolerance, the slow sea surfaces, the
   extreme planets' budget helper, the parameters); 5 of
   `two_layer/tests.rs` (the parameters, the strong coupling, the months'
   air of one layer, no partial years against one layer, the fronts
   against one layer); `coupling::the_single_layer_s_air_is_its_sea_surface`.
   With the two layers the periodic state's tolerance test does not reach
   10⁻⁶ K in 400 years (the two layers' floor of about 10⁻⁶ K, M4-12) and
   the 60° planet's sea surface takes 61 years (bound 40).
3. The moisture's hand tests that write `C_E U_g` out as `1.2e-3 × 2.0`
   (5) and two of its recorded numbers (the slow ocean's last change, the
   dry planet's years with the balance step alone, 10 → 9).
4. The coupling's scenario tests on the stage's loop: corner 83 relaxes
   from year 11 and settles in 21 years (from 4, in 46, with one layer);
   the hottest orbit relaxes from year 6 and settles in 51 (from 11, in
   38); Earth on 1,000 cells (seed 3) settles in 20 years, never relaxed
   (13); corner 97's loop no longer settles, loses and regains its state
   around its final extrapolation (the test of M4-29).
5. The bounds: the frozen ocean's warmest month (+0.97 °C, bound +0.5 °C),
   and the fixed-point test of M4-17, whose winds and currents are made
   again from the sea-surface temperature instead of the air temperature
   that drives the loop since M4-35 (3.97 m/s and 1.2 × 10⁻² from the
   returned ones).

### The plan

**1. Parameters** (`sea_surface.rs`):
- `SeaSurfaceParams::earth()`: `air_sea_coupling_w_m2_k` =
  `AIR_SEA_COUPLING_W_M2_K` (23.4); new `pub fn single_layer() -> Self`,
  `earth()` with `γ = f64::INFINITY` (the limit of tickets M4-05 to M4-34,
  for tests and comparisons); `with_mixed_layer` removed; `has_mixed_layer`
  kept.
- `EARTH_OLR_AT_FREEZING_W_M2` 203.0 → 203.4, `EARTH_DIFFUSION_W_M2_K`
  0.549 → 0.561: one calibration of the model with currents, which
  `SeaSurfaceParams::energy_balance` gives both layers (the single layer is
  a limit, no longer calibrated). The energy balance alone keeps its own
  (`EnergyBalanceParams::earth`, 202.8 and 0.612).
- `MoistureParams::GUST_SPEED_M_S` 2.0 → 1.5.

**2. The inversion at sea** (`sea_surface/two_layer.rs`,
`step_two_layer`): the shares of `balance.inversion_factors` set to 1 at
the ocean cells before the two layers' operator takes their harmonic means
(`2 g_i g_j / (g_i + g_j)`: 1 between two ocean cells, `2g/(1 + g)` between
an ocean cell and land of share `g`), and none where every share is then 1
(the operator of open water, as without the inversion). The single layer
keeps M4-28's shares at every cell.

**3. Tests** (the principle: the stage's model, `earth()`, wherever a test
checks Earth's climate, the stage or a planet as the stage runs it; the
explicit `single_layer()` where a test checks the single layer's machinery
or a scenario found on it):
- `test_worlds`: `sea_model`, `earth_sea_10k` and `earth_sea_reference`
  on `earth()` (two layers); new `earth_single_sea_10k` and
  `earth_single_sea_reference` (one layer, the machinery tests and the
  comparisons); `earth_coupled_*` the two layers' loop, so
  `earth_two_coupled_*` are removed.
- `sea_surface/tests.rs`: the machinery tests of group 2 on
  `single_layer()` or the single-layer runs, unchanged otherwise (their
  hand values do not depend on `A` and `D`, or take them from the
  parameters); `the_parameters` with the new `A` and `D`;
  `slow_sea_surfaces_reach_a_stable_periodic_state` and
  `earth_stays_within_the_tolerance_of_its_periodic_state` on the single
  layer (the owner's limit; the two layers' years in the comments). The
  Earth tests on the two layers, merged with their duplicates of M4-12:
  `earth_west_coasts_are_colder_and_eastern_high_latitudes_warmer` takes
  M4-12's bounds (at least 1.5 and 2.5 K colder west coasts, 1 and 1 K
  warmer eastern sides, on 40,000 and 10,000 cells) and the comparison
  with the single layer (`earth_fronts_with_a_mixed_layer` removed);
  `earth_stays_calibrated` and `earth_converges_to_a_periodic_state` print
  the single layer too (`earth_with_a_mixed_layer_stays_calibrated` and
  `_converges` removed); `extreme_planets_stay_finite` on the two layers
  with its year's budget (`extreme_planets_stay_finite_with_a_mixed_layer`
  removed); `golden_fingerprint_of_earth_sea_surface` the two layers' (M4-12's
  `golden_fingerprint_of_earth_two_layer_sea_surface` removed);
  `the_frozen_polar_ocean_swings_as_observed` with the warmest month at
  most +1.5 °C (the debug bounds on 10,000 cells measured again).
- `two_layer/tests.rs`: the hand tests unchanged; `the_parameters_of_the_
  mixed_layer` checks `earth()` (23.4) and `single_layer()` (∞); the
  comparisons with one layer (`a_strong_coupling_is_the_single_layer`,
  `the_months_give_the_air_temperature`, `the_two_layers_run_no_partial_
  years`) take `single_layer()`; `earth_with_a_mixed_layer_swings_with_the_
  seasons` and `the_two_layers_close_their_budget_in_every_substep` on the
  shared run `earth_sea_*`.
- `coupling/tests.rs`: the Earth tests on the two layers (the stage's);
  `the_coupled_state_is_within_the_tolerance_of_its_fixed_point` makes the
  winds, currents and upwelling again from the returned air temperatures
  (the drive of M4-35) and absorbs M4-35's
  `the_coupled_mixed_layer_is_within_the_tolerance_of_its_fixed_point`;
  `earth_s_coupled_loop_on_the_mixed_layer` (M4-12's fronts in the stage's
  coupled state, at least 1.5, 2.5, 1 and 1 K; the air temperature) on
  `earth_coupled_*`; `the_single_layer_s_air_is_its_sea_surface` on a
  single-layer loop of 1,000 cells; the scenario tests keep a planet that
  shows their scenario, each checked by its mutant in a scratch copy (the
  loop without the relaxation, the digest pause or the kept settled year
  fails it): corner 83 (relaxed loop and its golden) and the hottest orbit
  (bounded circulation and its golden) on the two layers, with their
  numbers measured again; corner 97 (the year kept after its final
  extrapolation) and Earth on 1,000 cells (an extrapolation not taken for
  an oscillation) on the single layer where they were found, re-measured,
  or another planet where the scenario no longer shows.
- `moisture/tests.rs`: the hand tests take `C_E U_g` from
  `MoistureParams::DALTON_NUMBER` and `GUST_SPEED_M_S`; `the_parameters`
  1.5 m/s; the two recorded numbers measured again; the Earth tests on the
  two layers' sea surface (`earth_sea_*`) with their bounds.
- `stage_tests.rs`: unchanged but the golden values (its composition by
  hand reuses `earth_coupled_10k`, now the two layers').
- Debug builds (10,000 cells): every bound of a debug branch measured again
  and kept where it holds; a debug-only bound that no longer holds is
  reported, not loosened silently.

**4. The bounds tests** (`lib.rs`): the lists stay empty if the release
and debug runs at seed 3 settle (the prototype: all 135 in release); their
documentation measured again by the bounds tests at seed 3 and a scratch
scan (M4-35's tool) at seeds 1 and 2, the unsettled planets listed in the
Result. A planet that misses at seed 3 (corner 96 at the edge of
`MAX_YEARS`) joins its list with the reason, so that its warning is
checked.

**5. Golden values** (world-breaking), recorded again after the other
tests passed and the maps were viewed: the sea surface (10,000 cells, the
two layers), the moisture, the coupled mixed layer, the relaxed loop, the
hottest orbit, the stage's 30 fields and the CLI's 30 climate fields.
Unchanged: the energy balance's, the circulation's of its temperatures,
the currents', the 16 other fields of the CLI's world, its sea level and
the erosion's.

**6. Documents**: `sea_surface` (the module: the stage's model is the two
layers; "The mixed layer": the inversion at sea, option (c), and the
measured numbers of the stage's loop; "Calibration": the fit; the
limitations), `coupling` ("The drive", "Convergence", "Cost"), `climate.rs`
(the stage, its cost), `moisture` ("Calibration": `U_g`), `lib.rs` (the
bounds' lists), `docs/design-ja.md` (構成要素: rows 気温 — the two layers,
`γ` and the inversion on land only — and 海面水温 — the fronts; 計算の流れ:
the stage on the two layers; 較正: the fit of M4-37 and `U_g`),
`CHANGELOG.md` (Added `single_layer`; Changed `earth()`, `A`, `D`, `U_g`,
the inversion at sea; Removed `with_mixed_layer`; World-breaking).

**7. Maps and timing**: a scratch renderer (M4-35's, through `kuniumi-io`
in a copy of the branch, not committed) into `out/M4-37/` on 40,000 cells:
the annual sea-surface temperature's departure from its 2° zonal mean of
the stage's coupled state against `main`'s (±6 K), their difference, the
frozen ocean's seasonal range, the annual temperature and precipitation and
their differences from `main`'s. Timing of the Climate stage (release, one
run at a time) on 10,000, 40,000 and 160,000 cells, against `main`.

Size: the code about 60 lines, the tests about 450 (most of them the
switch to `single_layer()`, the merges and the re-measured numbers), the
golden values about 120, the documents about 300: about 900 lines, the
size the owner approved for this ticket in M4-35.

## Acceptance criteria

- [ ] Earth's coupled state (the Climate stage's loop, 40,000 cells, seed
      1, release) with `A` = 203.4 W/m², `D⊕` = 0.561 W m⁻² K⁻¹ and
      `U_g` = 1.5 m/s meets M4-17's targets: mean surface temperature
      288.0 ± 0.3 K, `P₂` −28.0 ± 0.5 K, every 10° band within 5 K,
      precipitation 1.0 ± 0.1 m/yr, precipitable water 25 ± 3 kg/m²
      (`earth_is_calibrated_with_its_coupled_climate`; prototype 287.993 K,
      −28.011 K, 4.16 K, 1.079 m/yr, 24.6 kg/m²; at `U_g` = 2 m/s
      1.104 m/yr, recorded); it settles within 40 years, never relaxed,
      within 10⁻³ K of the loop run on to 10⁻⁵ K, the winds of its air
      temperatures within 2 × 10⁻³ m/s of its winds; M4-12's fronts hold in
      it (west coasts colder by at least 1.5 K in 15–30° N and 2.5 K in
      15–30° S, eastern sides warmer by at least 1 K in 45–65° N and S, on
      40,000 and 10,000 cells).
- [ ] The frozen ocean north of 70° N in that state: range within
      30–36 K, coldest month at most −28 °C, warmest at most +1.5 °C, at
      least 0.8 times the land's range, the south's at least 14 K
      (`the_frozen_polar_ocean_swings_as_observed`; prototype 32.62 K,
      −31.65 °C, +0.97 °C).
- [ ] Every planet of the bounds tests (Earth, the 128 corners, the 6 orbit
      planets; 1,000 cells, seed 3) finite and settled or listed with its
      warning; a scan at seeds 1 and 2 recorded in the Result.
- [ ] The single layer's machinery tests pass on `single_layer()`;
      `earth()` has `γ` = 23.4 W m⁻² K⁻¹ and `with_mixed_layer` is gone.
- [ ] Golden values recorded again (the list of plan step 5) after the
      tests and the maps, the others unchanged; the stage's timing on
      10,000, 40,000 and 160,000 cells recorded; the maps in `out/M4-37/`
      viewed and described; the design document's rows and 較正 updated.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim climate
cargo test --release -p kuniumi-sim bounds
cargo test --release -p kuniumi-cli generate_golden_fingerprints
```

The maps in `out/M4-37/`; the prototype's logs in `out/M4-37/probe/`.

## Result

What was done:
- `sea_surface`: `SeaSurfaceParams::earth()` has the mixed layer (`γ` =
  23.4 W m⁻² K⁻¹), new `single_layer()` (`γ = ∞`), `with_mixed_layer`
  removed; `EARTH_OLR_AT_FREEZING_W_M2` 203.0 → 203.4 and
  `EARTH_DIFFUSION_W_M2_K` 0.549 → 0.561 (one pair for both layers).
  Documentation: "The winter inversion at sea", the stage's measured
  numbers, "Calibration", the limitations.
- `sea_surface/two_layer`: `land_shares`, the winter inversion's shares
  set to 1 at the ocean cells before the two layers' operator (none where
  every share is then 1); the sub-step takes them.
- `moisture`: `GUST_SPEED_M_S` 2.0 → 1.5 ("Calibration").
- Tests: `test_worlds` (`earth_sea_*` the mixed layer, new
  `earth_single_sea_*`, `sea_model_of`, `earth_two_coupled_*` removed);
  the single layer's machinery tests on `single_layer()`; the Earth tests
  of M4-05 and M4-12 merged (`earth_west_coasts_are_colder_and_eastern_
  high_latitudes_warmer` with M4-12's bounds and the comparison with one
  layer; `earth_stays_calibrated`, `earth_converges_to_a_periodic_state`,
  `extreme_planets_stay_finite`, `golden_fingerprint_of_earth_sea_surface`
  on the mixed layer; M4-12's five duplicates removed); new
  `the_winter_inversion_separates_only_the_land_from_its_air`; the
  coupling's fixed-point test on the air drive (M4-35's merged into it);
  the relaxed loop on corner 27 and the final extrapolation on corner 70;
  the moisture's hand tests with `U_g` = 1.5 m/s (the script-referenced
  slow ocean keeps 2 m/s, `tools/moisture_step_reference.py` notes it).
- Documents: `coupling`, `climate.rs`, `lib.rs` (the bounds' lists),
  `docs/design-ja.md` (rows 気温 and 海面水温, 計算の流れ, 較正),
  `CHANGELOG.md` (Added, Changed, Removed, World-breaking).

Deviations from the plan:
- `a_strong_coupling_is_the_single_layer` runs both models without the
  winter inversion: with the shares on land only the limit `γ → ∞` of the
  two layers is the single layer without the inversion at sea (8.1 K apart
  at the frozen seas with it; 5.5 × 10⁻³ K without, bound 0.02 K);
  `test_worlds::sea_model_of` builds them.
- The frozen sub-step's bound (`check_frozen_substep`) 10⁻⁶ → 2 × 10⁻⁶ K:
  with the new `A` and `D` the single layer's frozen sub-step lies
  1.14 × 10⁻⁶ K from the whole sub-step, 1.3 × 10⁻⁹ K with both solves to
  10⁻¹² (a scratch run), so the solves' precision sets it.
- The scenario tests: Earth on 1,000 cells (the extrapolation not taken for
  an oscillation) and the hottest orbit keep their planets on the mixed
  layer; corner 83 no longer needs the relaxation with the mixed layer (19
  years without it) and corner 97 no longer loses its settled year, so the
  tests take corner 27 and corner 70, found by a scratch scan of the
  bounds planets' traces (each scenario checked by its mutant in a scratch
  copy: without the digest pause Earth's loop relaxes from year 14 and
  takes 22 years; corner 70's loop cut at 4 years returns year 4,
  unsettled, without the kept settled year; corner 27's loop without the
  relaxation swings for its 100 years, as the test checks). No scenario
  test stays on the single layer.
- The fixed-point test of M4-17 runs in release builds only (as M4-35's,
  which it absorbs): the closer loop of the two layers to 10⁻⁵ K takes 31
  years.
- `kuniumi-cli`'s `generate_prints_the_warnings_of_the_stages` needs a
  planet whose coupled loop does not settle: with the mixed layer every
  corner's loop settles at seeds 1 to 8 (corner 80 at seed 7, the planet
  before, in 19 years), so it takes corner 96 on an orbit of e = 0.6
  without obliquity at seed 7 (not periodic after 100 years, 1.1 × 10⁻³ K;
  its energy balance and moisture settle), found by a scratch scan of six
  slow corners over obliquities and eccentricities.

Evidence (release, this machine, 40,000 cells, the Earth-parameter world
of seed 1, unless said):

1. Criterion 1. `earth_is_calibrated_with_its_coupled_climate`: 287.993 K,
   `P₂` −28.011 K, worst band 4.16 K, 1.079 m/yr, 24.6 kg/m² (the
   prototype's fit: at `U_g` = 2 m/s 1.104 m/yr). `earth_reaches_its_
   coupled_periodic_state`, `earth_s_loop_is_never_relaxed`: 23 years on
   40,000 cells, 22 on 10,000 (debug), never relaxed.
   `the_coupled_state_is_within_the_tolerance_of_its_fixed_point`: to
   10⁻⁵ K in 31 years, 7.4 × 10⁻⁵ K away, the air 8.8 × 10⁻⁶ K, the winds
   of the air temperatures 4.3 × 10⁻⁶ m/s from the returned winds, the
   transports 1.2 × 10⁻⁸ of their largest. `earth_s_coupled_loop_on_the_
   mixed_layer` (the stage's fronts): −2.20, −3.33, +2.47 and +5.11 K
   (bounds 1.5, 2.5, 1, 1 K); debug, 10,000 cells: −2.06, −3.39, +2.87 and
   +7.41 K. The sea surface alone (`earth_west_coasts_...`): −2.20, −3.34,
   +2.40, +4.88 K against the single layer's −0.74, −1.29, +0.66, +2.51 K
   (10,000 cells −2.04, −3.44, +2.86, +6.70 against −0.53, −1.75, +2.33,
   +4.04 K).
2. Criterion 2. `the_frozen_polar_ocean_swings_as_observed`: 32.62 K,
   −31.65 °C, +0.97 °C (bounds 30–36 K, −28 °C, +1.5 °C), land 33.96 K,
   the south 25.28 K; debug, 10,000 cells: 29.36 K, −28.51 °C, +0.85 °C
   (its bounds unchanged: 26 K, −26 °C, +1 °C).
3. Criterion 3. The bounds tests pass in release and debug builds at seed
   3 (every list empty). Scratch scan of the coupled loops of the 135
   planets (the branch's `coupled_run`, `out/M4-37/probe/scan_two_s*`):
   all settle at seeds 1, 2 and 3, every value finite, 1,686, 1,333 and
   1,679 years summed, 12, 7 and 17 relaxed; the slowest corner 96 in 90,
   90 and 89 years, then corners 16 (77 at seed 1), 19 (71 at seed 3), 64
   (67, 49, 61) and orbit 0 (59, 58, 51); Earth in 22, 20 and 20.
4. Criterion 4. `the_parameters_of_the_mixed_layer`: `earth()` 23.4,
   `single_layer()` ∞; the single layer's machinery tests pass on it
   (release and debug).
5. Criterion 5. Maps (`out/M4-37/40k/`, the CLI's worlds of seed 1 on
   40,000 cells without erosion, the branch against `main`, a scratch
   renderer, viewed): `sst_zonal_anomaly.png` against
   `sst_zonal_anomaly_main.png` (the annual water temperature's departure
   from its 2° zonal mean, ±6 K): with the mixed layer cold bands one or
   two cells wide hug the west coasts of the continents at 10–35° in both
   hemispheres (down to −15.9 K), the western boundary currents leave the
   east coasts as dark-red tongues at 35–50° with dark-blue water just
   poleward of them, and the open ocean keeps `main`'s broad pattern
   (−6.3 to +3.4 K there). `sst_less_main.png` (−12.3 to +8.3 K): the
   coastal bands and the separated currents, about +0.5 to +1 K over the
   subtropical gyres. `seasonal_range.png` and `seasonal_range_less_main.png`
   (−7.1 to +14.3 K): the frozen seas of 60–75° N and the southern ice edge
   swing a few kelvin more, the central Arctic a little less; along the
   tropical west coasts single cells of monsoonal upwelling swing by up to
   17.0 K (63 ocean cells within 30° of the equator above 8 K; `main` 9.3 K,
   30 cells; observed off Somalia about 8–10 K: recorded as a limitation,
   `κ` is M4-08's). `temperature_annual.png` (240–307 K): zonal bands, the
   cold mountain belts; `temperature_annual_less_main.png`: land within
   4.9 K of `main` (1.0 K RMS), the coastal bands and the currents as
   above; global means 287.993 K (`main` 287.983 K). Band means of the
   changes from `main` (10° bands, land and sea apart, the scratch
   renderer; review round 1, R1-2): the land poleward of 70° N 3.1 K
   (70–80°) and 4.5 K (80–90°) warmer over the year, 60–70° N and S
   1.7 K; the tropics' land 0.8 K colder in every band of 40° S–40° N and
   their sea 0.4 to 0.7 K warmer; the seasonal range of the continents
   2.8 to 3.7 K larger in 30–60° N and S (`seasonal_range_less_main.png`'s
   orange continents), that of the land poleward of 80° N 3.7 K smaller.
   Land now diffuses with the air above the sea, whose column holds little
   heat, instead of with the mixed layer, and a land–sea edge in the polar
   night takes `2g/(1 + g)` rather than `g` (option (c)); recorded in
   `sea_surface`'s "In the Climate stage" and `CHANGELOG.md`. `precipitation_annual.png` (0–3 m/yr): the
   equatorial belt, the dry subtropics, the wet west coasts of 40–60°;
   `precipitation_annual_less_main.png` (±1 m/yr): the belt's edges and the
   coasts shift (−2.5 to +3.9 m/yr at single cells), the global mean 1.079
   against 1.083 m/yr. `wind_east.png` against `wind_east_main.png`: the
   same trades, westerlies and polar easterlies, smooth (−4.3 to +6.2 m/s
   against −4.8 to +6.5 m/s). The frozen ocean from the CLI's world: 32.62
   K, −31.65 °C, +0.97 °C (`main` 33.01 K, −32.90 °C, +0.11 °C). Timing
   (`climate::climate` on the Earth-parameter world of seed 1 through the
   Crust stage, a scratch test, release, one run at a time, against `main`
   at d729dfa): 10,000 cells 29.9 s (the coupled loop 22 years) against
   22.1 s (15), 40,000 cells 161.6 s (23) against 105.7 s (16), 160,000
   cells 936.9 s (23) against 523.0 s (18): 1.35, 1.53 and 1.79 times; the
   energy balance 13 and the moisture 3 years in both. Golden values (recorded after
   the tests above passed in release and debug and the maps were viewed,
   the same bits in both builds): the sea surface `0x2026_03CF_9952_5146`
   (18 years), the moisture `0xDE41_3D3B_6D3A_D350`, the coupled mixed
   layer `0xDBCC_74AA_99D7_A3E5` (22 years), the relaxed loop (corner 27)
   `0x0FB2_1CE6_D9E7_D64E` (49 years), the hottest orbit
   `0xD2F1_73B3_56A7_E6B9` (51 years), the stage's 30 fields
   (`temperature_annual` `0x7958_D7DA_2161_DB18`) and the CLI's 30 climate
   fields (`temperature_annual` `0xAE63_45DA_1843_7315`); the energy balance's, the circulation's, the
   currents', the CLI's other 16 fields, its sea level and the erosion's
   unchanged. The design document's rows 気温 and 海面水温 and 較正
   updated.
6. Criterion 6. `mise run ci` passes (22 min 29 s): fmt, clippy
   `-D warnings`, rustdoc, the browser build's lints, 2,297 tests summed
   over debug and release (kuniumi-sim 652 in debug, 570 s, and 646 in
   release, 312 s), MSRV 1.85.0, cargo-deny (advisories, bans, licences and
   sources ok).

Review: 1 round, approved. The reviewer re-ran `mise run ci` (22 min 50 s,
2,297 tests), the criteria's tests in release, the CLI's worlds of seed 1
on 40,000 cells of the branch and of `main` with its own probe (the
fronts, the frozen ocean, the calibration, the 16 other fields and the sea
level bit for bit), its own maps (`out/review/M4-37/`, viewed; every
number of the Result's map description reproduced), the scan's totals from
the logs, the 40,000-cell timing, and a mutant keeping the shares at sea
(caught by `the_winter_inversion_separates_only_the_land_from_its_air` and
the sea surface's golden value). Findings, all fixed before landing: R1-1
minor, the changelog gave 15 years for the loop before (16 on 40,000
cells; corrected); R1-2 minor, the Result understated the largest
widespread changes (the polar land 3.1–4.5 K warmer, the continents'
seasonal range about 3 K larger in 30–60°, the tropics' land 0.8 K colder
and their sea warmer): measured again with band means and added to the
Result, `sea_surface` ("In the Climate stage") and `CHANGELOG.md`; R1-3
minor, the stage's slowdown grows with the grid (1.35, 1.53, 1.79 times)
and 650,000 cells were not measured: recorded in M4-38 as its baseline;
R1-4 nit, the `Crates:` line now names the CLI's warnings test and the
script's comment; R1-5 nit, "the single layer" of the stage before this
ticket named as such (it had M4-28's `A` and `D`) in `sea_surface`, the
changelog and the design document. `mise run ci` again after the fixes
(documents only): passes (22 min 44 s, 2,297 tests).

Follow-ups: none new (M4-38, whose Scope now records this ticket's years
and cost as its baseline, and M4-36 exist; the seasonal swing of the
monsoonal upwelling coasts is recorded as a limitation, `κ` being
M4-08's).

# M4-13 Latent heat: evaporation paid by the energy balance

- Status: done
- Milestone: M4
- Depends on: M4-06
- Crates: kuniumi-sim (stages/climate: moisture and its tests, the documentation of the stage and its golden values), kuniumi-cli (tests: the climate's golden values)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08, D-12, D-22

## Goal

Evaporation takes its latent heat from the surface's energy balance, and
condensation gives it back to the atmosphere, so that the hydrological cycle
of a hot planet is bounded by the energy it receives.

## Scope

In:
- The moisture model of M4-06 evaporates by the bulk formula and recycles a
  fixed share of the land's precipitation without any energy cost. Measured
  again on `main` at e5be665 (a scratch prototype outside the repository,
  `<scratchpad>/m4_13_proto`, the real API; `L E` with `L_v`, the absorbed
  sunlight `Q (1 − α)` of the energy balance's albedo at each month's mean
  surface temperature and zenith angle):
  - Earth's calibration world (40,000 cells, the Climate stage): `L E`
    87.0 W/m² (3.00 mm/day; Earth about 80–88 W/m²) against 239.0 W/m²
    absorbed; 10,000 cells 72.0 against 239.3.
  - The 2,500 W/m² planet of M4-06's `extreme_planets_stay_finite` (1 bar,
    2,000 cells, the energy balance's temperatures as in that test):
    110 mm/day, 3,189 W/m² against 447 W/m² absorbed (the stage's climate:
    111 mm/day, 3,223 W/m²); one ocean cell at 40° evaporates 26 times its
    sunlight.
  - The hottest corner (2,500 W/m², e = 0.99, obliquity 90°, 8 h, 0.1 bar;
    monthly means up to 14,317 K): 47 mm/day, 1,351 W/m² against
    3,185 W/m² (the stage: 58 mm/day, 1,680 W/m²), below its sunlight in the
    global mean since the changes after M4-06 (which measured 930 mm/day),
    but 21–25 times it in equatorial cells.
  - The 8 h, 0.1 bar planet: 6.9 mm/day, 199 W/m² against 218 W/m² (the
    stage 189 against 224), equatorial cells 8–9 times their sunlight.
  - The bounds planets (the stage's climate, 1,000 cells, seed 3): 36 of the
    129 evaporate more than they absorb, all at 2,500 W/m²: the 0.1 bar
    water worlds (corners 48–62, 1.9–2.2 times), the 10 bar planets without
    ocean volume, whose lowest cells hold a sea (80–94, 1.6–4.3 times), and
    the 10 bar water worlds (112–127, 3.5–66 times: up to 30,800 W/m²,
    about 1,060 mm/day).
- The latent heat `L E` as a sink of the surface in the energy balance of
  M4-02 and M4-05, and `L P` released where it rains (or carried with the
  vapour), with the energy and water budgets both conserved; or, if the
  coupling is too large a change, an energy limit on evaporation (for
  example the Priestley–Taylor or equilibrium evaporation of the absorbed
  energy). The refinement below proposed the limit (option 1, which the
  owner chose).
- The effect on Earth's calibration (`A`, `D` of M4-05, `U_g` of M4-06): the
  energy balance's diffusion `D` already carries the moist heat transport.

Out:
- Soil water and evapotranspiration of land (M5-01).
- Latent heat in the energy balance's equations (option 4 below), if not
  chosen.
- Snow versus rain, ice sheets.

## Implementation notes

### The choice (the owner chose option 1, 2026-12-06)

The energy balance already holds the latent heat implicitly: its outgoing
longwave `A + B T` is fitted to Earth (its water vapour included), its
diffusion `D` to the observed temperatures, so it carries the moist heat
transport (M4-02, M4-05), and the air–sea coupling `γ` = 23.4 W m⁻² K⁻¹ of
the mixed layer is Barsugli & Battisti's linearised sensible *and latent*
flux plus the longwave exchange (M4-12). The moisture is computed after the
coupled loop from its temperatures and winds and feeds nothing back.

1. **(Chosen) An energy limit on evaporation, in the moisture model.** A
   cell evaporates no more than its absorbed sunlight pays for: the ocean
   at most its annual-mean absorbed sunlight (its mixed layer stores the
   season's heat), the land at most the month's (its heat capacity is the
   air column's, which forgets within weeks, M4-51). The energy balance and
   the coupled loop are untouched: Earth's temperatures, `A`, `D` and every
   convergence of the bounds tests stay bit for bit; only the precipitation
   changes. By construction every planet's annual latent heat flux is at
   most its absorbed sunlight. On Earth's calibration world (first order,
   without solving again) the limit binds on 0.2 % of the ocean's
   evaporation (worst cell 1.06 times its sunlight; 1.0 % on 10,000 cells)
   and on 37 % of the land's (29 % on 10,000 cells): the wet windward slopes
   and coasts, which rain up to 73 mm/day (M4-06) and re-evaporate the
   share `β` of it, far more than their sunlight (M4-06's limitation "very wet coasts
   re-evaporate more than their energy allows"). The land's evaporation
   (3.1 mm/day on that world, against Earth's about 1.2–1.3) and the global
   precipitation (1.097 m/yr) fall; M4-06's criteria are checked again.
2. **The same limit on the ocean only**, the recycling unchanged: Earth's
   precipitation hardly changes (0.2 % of the ocean's evaporation), but the
   land's recycling is not bounded by construction, so the hot planets'
   global bound must be measured instead of guaranteed (on the 1 bar
   2,500 W/m² planet the land evaporates 17–20 % of the total).
3. **A global limit**: where a planet's annual `L E` exceeds its absorbed
   sunlight, its evaporation is scaled by one factor until they are equal
   (R. T. Pierrehumbert's 2002 bound is global). Earth is unchanged bit for
   bit, but the bulk formula's pattern stays (cells at 3–20 times their
   sunlight), and the factor needs an outer iteration over periodic states
   of the moisture.
4. **The latent heat in the energy balance** (`L E` taken from the sea
   surface's and the land's node, `L P` given to the air): it double counts
   what `A`, `B`, `D` and `γ` already carry unless they are derived again
   (a moist energy balance), it moves the moisture and its sets of raining
   cells inside the coupled loop, whose map it makes steeper (evaporation
   grows about 6 % a kelvin), it needs `A`, `D`, `γ` and `U_g` calibrated
   again, and every convergence measure of M4-11 to M4-59 on the bounds
   planets taken again. Several tickets; a follow-up if chosen.

The criteria and plan below are those of option 1; option 2 drops the
land's limit; options 3 and 4 need the ticket refined again.

### The limit (option 1)

The global surface energy budget: the sunlight absorbed at the surface pays
for the net longwave loss, the sensible and the latent heat flux, all
non-negative in the mean, so a planet cannot evaporate more than the
sunlight its surface absorbs (R. T. Pierrehumbert 2002, "The hydrologic
cycle in deep-time climate problems", Nature 419, 191–198; P. A. O'Gorman,
R. P. Allan, M. P. Byrne & M. Previdi 2012, "Energetic constraints on
precipitation under climate change", Surv. Geophys. 33, 585–608). Applied
per cell with the energy balance's absorbed sunlight, which is that at the
top of the atmosphere (Earth: 239 W/m², of which the surface absorbs 161,
K. E. Trenberth, J. T. Fasullo & J. Kiehl 2009, "Earth's global energy
budget", BAMS 90, 311–323), so the limit is generous: it neglects the net
longwave and sensible fluxes, and allows nothing for the ocean's heat
convergence (on Earth of the order of 100 W/m² over the western boundary
currents), where it binds only if the bulk formula already exceeds the
cell's own sunlight.

- The energy of cell `i` in month `k` (W/m²):
  `S_{k,i} = Q_{k,i} (1 − α(ocean_i, μ̄_{k,i}, T_{k,i}))`, with `Q` the
  month's mean insolation (M4-01), `μ̄` its insolation-weighted cosine of
  the zenith angle (M4-10), `α` the energy balance's albedo
  (`EnergyBalanceParams::albedo`, its ice fraction at the month's mean
  surface temperature `T` of the climate rather than at each sub-step's;
  documented). The limit's energy `G_{k,i}` is `(1/12) Σ_k S_{k,i}` on the
  ocean and `S_{k,i}` on land.
- The evaporation limit `E_max = G / L(T_s)` (kg m⁻² s⁻¹), with the latent
  heat of the saturation (`L_v` at and above the triple point, `L_s`
  below), held over the month's sub-steps as the winds and temperatures are.
- Ocean: `E = min(C_E U (ρ_vs − W/H_w), E_max)`. Land:
  `E = min(β P, E_max)`. Dew (negative bulk evaporation) is unchanged.
- The rows stay a continuous, surjective M-function: the ocean's
  `−E(W) = max(C_E U (W/H_w − ρ_vs), −E_max)` and the land's
  `P − min(β P, E_max) = max((1 − β) P, P − E_max)` are isotone in the
  cell's own vapour, so Rheinboldt's nonlinear Gauss–Seidel and the active
  set method (a semi-smooth Newton method) apply as before.

### Solver

- `SubstepRows`: each row's four pieces (below or above the threshold,
  limited or not), their diagonals and right-hand sides, the threshold
  and the limit. The limited ocean row loses `a C_E U / H_w` from its
  diagonal and gains `a E_max` instead of `a C_E U ρ_vs`; the limited land
  row keeps all its precipitation (`keep` = 1 in the lift and the excess)
  and gains `a E_max`.
- Nonlinear sweeps: each cell solves its own monotone piecewise-linear
  equation by its pieces in order.
- The active set method: two sets (raining; limited, decided from the
  solution: the bulk formula or `β P` above `E_max`), until both repeat, at
  most `MAX_ACTIVE_SET_ITERATIONS`.
- The balance step's year operator: the year's sum of each cell's
  correction in its limited sub-steps (the ocean's `−Δt a C_E U / H_w` of
  the month; the land's `Δt a β (lift + 1/τ_c where raining)`), as the
  raining counts are added now; the Newton–Krylov step's linearised year:
  each sub-step's diagonal of both its sets. A periodic state is still
  that of the model's own years.
- Each sub-step's precipitation and evaporation from `W'` with the pieces
  of its last solve, so the water budget closes as before.

### API

```rust
/// The energy that limits each cell's evaporation in each month (W/m²):
/// the ocean's annual-mean absorbed sunlight, the land's month's.
pub fn evaporation_energy_w_m2(params: &PlanetParams, grid: &SphereGrid,
    heights_m: &[f64], sea_level_m: f64, temperature: &Temperature)
    -> [Vec<f64>; MONTHS];
impl MoistureModel {
    /// As `month`, with the evaporation limited by `energy_w_m2` (W/m²,
    /// one per cell, finite and non-negative). `month` stays unlimited.
    pub fn month_limited(&self, wind_east_m_s: &[f64], wind_north_m_s: &[f64],
        surface_k: &[f64], energy_w_m2: &[f64]) -> MoistureMonth;
}
pub struct MoistureStep { /* … */ pub limited: Vec<bool> }
```

`monthly_moisture` (and so the Climate stage) uses the limit. Everything
sequential in index order or the month's downwind order as now; no new
parameter beyond the energy balance's albedo and the latent heats.

### Tests

Reference values are hand calculations in the test comments.

- `a_limited_ocean_cell_evaporates_its_sunlight`: one still ocean cell
  whose bulk evaporation exceeds `E_max`: `E = E_max` exactly and the
  steady vapour of `(W − r_c W_s)/τ_c = E_max` by hand; with a large
  `E_max` the unlimited closed form of `a_still_ocean_relaxes_to_its_balance`
  bit for bit.
- `a_limited_land_cell_keeps_its_rain`: a land cell with lift and
  `β P > E_max`: `E = E_max`, `P` by hand.
- `evaporation_stays_within_its_energy` (criterion 1): Earth (10,000 cells)
  and the 2,500 W/m² planet, every sub-step of a year: every cell's
  `L(T_s) E ≤ G (1 + 10⁻¹²)`, equal where limited, and every unlimited
  cell's bulk or recycling value at most `E_max` (the sets consistent).
- `the_budget_closes_in_every_substep`, `the_year_budget_closes`
  (criterion 1): as M4-06 (within 10⁻⁹ of the precipitation), on Earth and
  on the 2,500 W/m² planet where the limit binds.
- `hot_planets_rain_within_their_sunlight` (criterion 2): the 2,500 W/m²
  planet, the hottest corner, the 8 h 0.1 bar planet and three hot bounds
  corners (48, 80, 112) on 1,000–2,000 cells with their energy balance's
  temperatures and winds: the global annual `L E` (with `L(T_s)`) at most
  the global annual absorbed sunlight.
- M4-06's Earth tests (`earth_is_wet_at_the_equator_and_dry_in_the_subtropics`,
  `earth_west_coasts_are_wet_in_the_westerlies`,
  `earth_mountains_cast_rain_shadows`, `earth_hydrological_cycle_is_calibrated`,
  `earth_converges_to_a_periodic_state`) with their thresholds; the
  temperatures' golden values unchanged.
- `extreme_planets_stay_finite`, the bounds tests (every moisture periodic,
  no new warnings), and the golden values of the moisture, the stage and
  the CLI recorded again after the tests and the images.

### Images and timing

`out/M4-13/`: Earth's (40,000 cells) annual precipitation, evaporation and
`L E / G` with and without the limit, and the 2,500 W/m² planet's annual
precipitation and `L E` against its sunlight, before and after; the
moisture's periodic state timed on 10,000 and 40,000 cells before and
after (release).

### Design document and changelog

`気候モデル / 構成要素`, row 水蒸気: the evaporation (the sea's bulk formula
and the land's recycling) at most what the cell's absorbed sunlight pays
for (the sea's annual mean, the land's month's; M4-13), and the
limitation of the module documentation replaced. `CHANGELOG.md`: Changed,
and World-breaking (the precipitation of every planet where the limit
binds, Earth's included; the temperatures, winds and currents unchanged).

### Size

About 700–800 lines: the solver's pieces and their documentation about 350,
tests about 300, documents the rest.

## Acceptance criteria

- [x] Water conserved per sub-step and over the periodic year as in M4-06
      (within 10⁻⁹ of the precipitation), also where the limit binds; every
      cell's latent heat flux within its limit in every sub-step
      (`evaporation_stays_within_its_energy`).
- [x] The global annual latent heat flux of the 2,500 W/m² planet and of
      the hottest corner below their absorbed sunlight
      (`hot_planets_rain_within_their_sunlight`), and of every bounds planet
      at seeds 1 to 3 (measured with the stage's climate on 1,000 cells,
      recorded in the Result); Earth's criteria of M4-02 and M4-05 still met
      (the temperatures unchanged bit for bit) and those of M4-06 still met
      (its Earth tests, global precipitation 1.0 ± 0.1 m/yr and
      precipitable water 25 ± 3 kg/m² on the 40,000-cell world with the
      calibrated `U_g`; if they are not, the owner decides).
- [x] Every moisture of the bounds tests periodic and settled (no new
      warnings); maps in `out/M4-13/` viewed and described; timing recorded.
- [x] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim moisture
cargo test -p kuniumi-sim moisture
```

Precipitation and temperature maps of Earth and of the hot planet rendered to
`out/M4-13/`.

## Result

The owner chose option 1 (2026-12-06: "海と陸の蒸発に上限").

What was done:
- `kuniumi-sim::stages::climate::moisture`: the module section "The energy
  limit" (the bound, its sources, the energy `G`, the limit
  `E_max = G / L(T_s)`, why the energy balance is left alone, why the
  rows stay an M-function), `evaporation_energy_w_m2`,
  `MoistureModel::month_limited` (`month` stays unlimited; both build
  through a private `build_month`), `MoistureMonth::evaporation_limit_kg_m2_s`,
  `MoistureStep::limited`; the sub-step's rows with four pieces
  (`SubstepRows`, `piece`, `SubstepRows::is_limited`, `SubstepRows::solve`,
  which takes the pieces in increasing order of the vapour), the active
  set method with the raining and the limited sets; `YearSets` and
  `SubstepSets`, the year's record for the balance step (the limited
  sub-steps' change of the diagonal of `Y`) and the Newton–Krylov step
  (each sub-step's two sets); `monthly_moisture` limited. The
  documentation of the time stepping, the periodic state, the calibration
  and the limitations updated.
- Tests (`moisture/tests.rs`): `the_sweeps_solve_a_limited_cell_exactly`,
  `a_limited_ocean_rains_its_sunlight`, `evaporation_stays_within_its_energy`,
  `hot_planets_rain_within_their_sunlight`,
  `the_months_without_the_limit_are_those_of_ticket_m4_06`,
  `a_limited_month_needs_one_energy_per_cell`,
  `a_limited_month_needs_finite_non_negative_energies`; the Earth fixture's
  months limited (so M4-06's Earth tests run the limited model); the tests
  of the balance and Newton–Krylov steps on `YearSets`;
  `a_substep_matches_the_jacobi_solver` on unlimited months (M4-06's
  solver has no limit). Measured comments of the Earth tests, of
  `coupling::tests::earth_is_calibrated_with_its_coupled_climate` and of
  `stage_tests::the_climate_is_earth_like`.
- Golden values recorded again after the other tests passed and the maps
  were viewed: the moisture's (`0x25D9_7530_5C05_086F`, was
  `0x0CE1_FB93_C4D8_1E6B`), the Climate stage's thirteen precipitation
  fields and the CLI's (the temperatures, winds and currents unchanged).
- `stages/climate.rs` documentation; `docs/design-ja.md` (気候モデル /
  構成要素, row 水蒸気); `CHANGELOG.md` (Changed, World-breaking).

Deviations from the plan:
- The planned `a_limited_ocean_cell_evaporates_its_sunlight` is
  `a_limited_ocean_rains_its_sunlight` (the steady still ocean
  `W = r_c W_s + τ_c E_max`, and the unlimited periodic state bit for bit
  under a high energy); the planned `a_limited_land_cell_keeps_its_rain`
  became part of `the_sweeps_solve_a_limited_cell_exactly`, which checks
  every piece of both surfaces by hand in one sub-step.
- Added in review round 1: `the_rows_solve_a_lifted_cell_exactly`, the
  sets' check in `check_energy_of_a_year`, the limited case of the
  linearised-year test and the hand balance step of the limited ocean; in
  review round 2: `the_energy_is_the_absorbed_sunlight` and
  `the_balance_step_takes_the_limited_land`.
- Added: `the_months_without_the_limit_are_those_of_ticket_m4_06` (the
  unlimited months reproduce main's recorded fingerprint, so the new rows,
  sweeps and active set method change nothing where the limit does not
  bind), two panic tests, the 8 h 0.1 bar planet in
  `hot_planets_rain_within_their_sunlight`.
- `balance_step`, `newton_step` and `linearised_year` take `YearSets` (or
  its sub-steps) instead of the raining counts and sets.
- Size: 1,560 changed lines in the crates (the solver and its
  documentation about 620, the tests about 900, most of the tests' growth
  from the review rounds), against the plan's 700–800; one piece, since
  every criterion needs the limit in the sub-steps, the periodic state's
  steps and the stage together.

Evidence:

1. Criterion 1. `evaporation_stays_within_its_energy`: Earth's world
   (10,000 cells, a year from its periodic December) every cell's
   `L(T_s) E` at most its `G` within 10⁻¹², the limited cells' evaporation
   `E_max` bit for bit, 5,884 ocean and 11,945 land cells' sub-steps
   limited, the largest water imbalance 9.3 × 10⁻¹⁵ of the precipitation;
   the 2,500 W/m² planet (2,000 cells) all 69,792 ocean and 4,900 of the
   26,208 land cells' sub-steps limited, imbalance 3.6 × 10⁻¹⁵.
   `the_budget_closes_in_every_substep` and `the_year_budget_closes` pass
   on the limited months (40,000 cells: residual 2.5 × 10⁻¹⁶ of the
   year's precipitation). `the_sweeps_solve_a_limited_cell_exactly`: one
   sweep and the sub-step within 10⁻¹² of the hand values, one solve;
   land dry free, dry limited, raining free, raining limited, then the
   ocean's: 1,622, 0, 1,323, 389, 2,230, 1,064, 3,066, 306 cells.
   `a_limited_ocean_rains_its_sunlight`: `G` = 1.4346 W/m², `W` =
   27.046292 kg/m² (unlimited 27.054552), `P = E` = 0.049560 mm/day, every
   cell limited and raining; the balance step of that year (limited and
   raining in every sub-step) within 10⁻⁹ of its hand value
   `u (1 + Δt/τ_c + μ/48)^(−24)`, `u = c/(48 Δt/τ_c + μ)`; at 1,000 W/m²
   the unlimited state bit for bit. Added in review round 1 (R1-1, R1-2):
   `check_energy_of_a_year` also asserts that every cell's set agrees with
   its unlimited evaporation recomputed from the month's fields (the bulk
   formula or `β P` at least `E_max` where limited, at most where not,
   within 10⁻⁹; on Earth 11,717 of the 11,945 limited land sub-steps have
   lift); `the_rows_solve_a_lifted_cell_exactly` (Earth's July, random
   vapour and energies on both sides of the breakpoints, each row's solve
   within 10⁻¹² of the hand solution with lift and transport, the rows'
   breakpoint agreeing; land with lift dry free, dry limited, raining
   free, raining limited, then the ocean's: 491, 268, 12, 736, 1,192,
   2,686, 1,454, 1,757 cells); the linearised-year test's third case
   (β = 0.6, the energy 2 W/m² on the ocean and 0.05 on land: 135,217
   raining and 396,048 limited cells' sub-steps, the same for `x` and
   `x + v`, `M v` within 3.0 × 10⁻¹⁰ of the two years' difference of up to
   2.1 × 10⁻⁴ kg/m²). The reviewer's mutations (the land's breakpoint
   halved, the linearised year without the limited set) and a third (the
   ocean's correction of `Y` dropped) each fail them. Added in review round
   2 (R2-1, R2-2): `the_energy_is_the_absorbed_sunlight` (Earth's world,
   `G` against `Q (1 − α)` with the albedo written out from the energy
   balance's parameters: every ocean cell's twelve values its annual mean,
   every land cell's its month's, within 10⁻¹²; 3,660 ocean cells whose
   months differ from their mean by more than half of it and 2,571 land
   cells whose January and July differ by more than a tenth) and
   `the_balance_step_takes_the_limited_land` (each cell's correction of `Y`
   from one sub-step of Earth's July against `Δt a β (lift + r/τ_c)` on
   land and `−Δt a C_E U/H_w` on the ocean, within 10⁻¹⁴; the balance step
   of a still land planet raining all year, limited and free, within 10⁻⁹
   of its hand value). The reviewer's mutations (the ocean limited by the
   month's sunlight, `G` halved, the land's correction without its raining
   term) each fail one of them.
2. Criterion 2. `hot_planets_rain_within_their_sunlight` (the energy
   balance's temperatures and winds; latent heat flux against absorbed
   sunlight, precipitation, without the limit in parentheses): the
   2,500 W/m² planet 362.7 against 447.3 W/m² (0.811), 12.53 mm/day
   (110.2); the hottest corner 714.2 against 3,184.7 (0.224), 24.67 mm/day
   (46.7); the 8 h 0.1 bar planet 98.7 against 217.8 (0.453), 3.40 mm/day
   (6.86); corners 48, 80 and 112 (1,000 cells) 0.901, 0.147 and 1.000
   (every cell at its limit all year); each periodic in 3–5 years, settled.
   The bounds planets with the stage's climate (a scratch probe,
   `<scratchpad>/m4_13_proto`, 1,000 cells, seeds 1 to 3, the latent heat
   flux with `L(T_s)` against `Q (1 − α)`): no planet above its sunlight;
   the 64 hot ones at most 1 within 5 × 10⁻¹³ (10 a seed at their bound),
   without the limit 36 of 129 at seed 3 above it, up to 66 times. Every
   moisture periodic (at most 7, 8 and 8 years), no unsettled sub-step, no
   failed solve; the only warning is the coupled loop of corner 112 at
   seed 1, known since M4-58. 95 of the 129 planets' precipitation changes
   at seed 3 (all but the cold water worlds, corners 32–47, 53, 55,
   96–111). Earth: the temperatures unchanged bit for bit (the stage's
   temperature, wind and current fingerprints unchanged; the calibration
   world 288.136 K, `P₂` −27.531 K, worst band 4.70 K, as before), so the
   criteria of M4-02 and M4-05 hold as before. M4-06's (40,000 cells,
   release; 10,000 cells, debug): wet equator 4.07 (3.89) times the global
   mean; 20–30° N and S 0.033 and 0.020 (0.054 and 0.037); the land of
   15–35° N and S 0.360 and 0.213 (0.107 and 0.226) of the land's mean;
   west coasts N 10.8 and 7.0 times, S 5.9 and 11.6 (N 10.0 and 3.0, S 2.7
   and 6.9); rain shadows 8.8 (12.9); its fixture 1.003 m/yr and
   23.61 kg/m² (0.869 and 21.86), periodic in 3 years. The Climate stage's
   coupled state (`earth_is_calibrated_with_its_coupled_climate`): 0.9705
   m/yr and 23.65 kg/m² on 40,000 cells (was 1.097 and 23.8), 0.833 and
   22.18 on 10,000; the targets 1.0 ± 0.1 m/yr and 25 ± 3 kg/m² met with
   `U_g` unchanged. Its land evaporates 1.89 mm/day instead of 3.12 (Earth
   about 1.2–1.3), its ocean 2.96 as before; its wettest cell 49 mm/day
   instead of 84.
3. Criterion 3. The bounds tests (lib.rs) pass in `mise run ci`. Maps in
   `out/M4-13/` from a scratch tool (`<scratchpad>/m4_13_tool`, the real
   API, the stage's climate, Earth 40,000 cells and the 2,500 W/m² planet
   10,000 cells), viewed:
   - `earth_precipitation_annual.png` and `…_unlimited.png` (√(mm/day),
     0–16 mm/day): the same pattern (the equatorial band, dry subtropical
     belts, storm tracks, wet windward coasts); with the limit the windward
     coasts of the westerlies and the trade-wind (east) coasts of the
     equatorial continents less saturated, the ocean unchanged.
   - `earth_precipitation_change.png` (±5 mm/day): only decreases, on land
     (the windward coasts, the equatorial continents' east coasts and the
     interiors downstream of them) and faintly over the ocean just
     downwind of the equatorial continents; nothing increases.
   - `earth_evaporation_annual.png` and `…_unlimited.png`: the saturated
     coastal bands of land narrowed, still near the top of the scale along
     the windward coasts, where the land evaporates its whole month's
     sunlight (review round 1, R1-4); over the ocean the same (highest over
     the trade-wind oceans, low over the polar seas).
   - `earth_latent_over_sunlight.png` and `…_unlimited.png` (`L E / G`,
     0–2, white at 1): without the limit red (above 1, up to 2 and more)
     along the windward coasts; with it nothing above 1, white along the
     same coasts, the oceans 0.2–0.6.
   - `earth_temperature_annual.png`: unchanged by the ticket.
   - `hot_latent_over_sunlight_unlimited.png`: every ocean far above 1;
     `hot_latent_over_sunlight.png`: every ocean exactly 1, land below 1.
   - `hot_precipitation_annual_unlimited.png` (0–64 mm/day): saturated
     over most of the planet (42.4 m/yr, 116 mm/day; its wettest cell
     1,200 mm/day); `hot_precipitation_annual.png`: 4.50 m/yr
     (12.3 mm/day) with structure, an equatorial band and storm tracks at
     40–60° of 20–60 mm/day, dry subtropical belts and dry poles, its
     wettest cell 105 mm/day. `hot_evaporation_annual.png`: the ocean's
     evaporation follows its annual sunlight (highest in the tropics), the
     continents' interiors lowest. `hot_temperature_annual.png` (40–150 °C):
     unchanged by the ticket.
   Timing (release, this machine, three runs each, the stage's inputs):
   the moisture's periodic state on Earth 4.36 s on main against 5.23 s
   (unlimited months on the branch 4.75 s) on 40,000 cells, 0.87 against
   1.04 s (0.89) on 10,000; the 2,500 W/m² planet on 10,000 cells 0.93 s
   (3 years) against 1.53 s (4 years). The stage takes 225 s on 40,000
   cells.
4. `mise run ci` passes on 992bbc9, run alone (`out/M4-13/ci_round2.log`):
   fmt, clippy `-D warnings`, rustdoc, 2,561 tests summed over debug and
   release, MSRV 1.85.0, cargo-deny (advisories, bans, licences and sources
   ok). An earlier run collided with the reviewer's in the CLI tests' fixed
   scratch directory (review round 1, R1-5).

Review:
- Round 1 (CHANGES_REQUESTED; the reviewer ran `mise run ci`, regenerated
  the maps and the stage's numbers with its own tool, and mutated a copy).
  R1-1 major: no test independent of the code checked the land's limit
  where lift > 0, and the energy check caught too little limiting but not
  too much (halving the land's breakpoint passed every test but the
  golden): `check_energy_of_a_year` now checks each cell's set against
  its unlimited evaporation, and `the_rows_solve_a_lifted_cell_exactly`
  solves rows with lift and transport by hand. R1-2 minor: nothing tested
  the linearisation of the limited sub-steps: a limited case in the
  linearised-year test and a hand balance step of the limited ocean. R1-3
  minor: the module's years and cost updated (8 years for corners 85 and
  87; about 20 % longer). R1-4 nit: "gone" became "narrowed". R1-5 nit: my
  second CI run had collided with the reviewer's in the CLI tests' fixed
  scratch directory: run again alone and cited.
- Round 2 (CHANGES_REQUESTED). R2-1 major: the energy `G` itself had no
  independent test (the ocean limited by the month's sunlight, or `G`
  halved, passed every test but the golden and the calibration):
  `the_energy_is_the_absorbed_sunlight`. R2-2 minor: the land's correction
  of the balance step was untested (its raining term dropped passed every
  test): `the_balance_step_takes_the_limited_land`. Two clippy findings in
  the new tests fixed before the gate.
- Round 3 (APPROVE, no findings; the reviewer's mutations of the albedo's
  month, zenith angle and surface type and of the land's correction each
  fail the new tests; its `mise run ci` on 74ade41 passed).

Follow-ups: none.

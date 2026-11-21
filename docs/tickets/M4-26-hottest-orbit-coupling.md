# M4-26 The coupled climate of the hottest orbit of the bounds tests

- Status: done
- Milestone: M4
- Depends on: M4-10
- Crates: kuniumi-sim (stages/climate: circulation, coupling and their tests; the bounds tests of lib.rs), kuniumi-cli (tests: the warnings test)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08, D-12, D-22

## Goal

The coupled sea surface of the thin, fast planet at obliquity 90° and
e = 0.99 under 2,500 W/m² (orbit planet 0 of the bounds tests) settles
again, or its climate is bounded so that the loop can settle, and it
leaves `UNSETTLED_ORBITS`.

## Scope

In:
- Found in M4-10 (1,000 cells, seed 3). Orbit planet 0 of
  `the_orbits_at_their_bounds_generate_finite_worlds` (obliquity 90°,
  e = 0.99, 2,500 W/m², 8-hour days, 0.1 bar): with the zenith angle law
  of the albedo its summer pole at periapsis is darker, its monthly means
  reach 14,000 K (11,800 K with the `P₂` form) and its winds 12,000 m/s
  (13,600 m/s), far beyond the range of validity of the linear emission
  `A + BT` (M4-02, "Limitations") and of the circulation (M4-03). Its
  energy balance and moisture settle, but the coupled loop, relaxed from
  year 4 (M4-20), still changes by 65–101 K a year after 100 to 400 years;
  with the `P₂` form it settled relaxed in 80 years. Earth at e = 0.99
  (orbit planet 3, winds of about 700 m/s) has not settled since M4-17.
- Diagnose what keeps the loop moving (below, "Diagnosis") and decide,
  with the owner, between a bound on the climate's extremes and a change
  of the loop (below, "Options").
- The plan (below), if the owner approves it: the circulation takes the
  sea-level temperatures bounded above at the critical temperature of
  water.

Out:
- The albedo law (M4-10).
- The corners that do not settle at seed 1 (16, 64, 66, 74; the
  thermal equator of 64 and 66 held at −1°, M4-21): unchanged by the plan.
- An emission that grows faster than linearly (option 4 below): a change
  of every sub-step, warm start and balance step of the energy balance and
  of the sea surface; a ticket of its own if the owner wants it.

## Diagnosis

A scratch probe (not committed): a copy of `coupling::coupled_run` that
prints each year's largest change, residual (where: cell, month, latitude),
`λ_y = ⟨R_y, R_{y−1}⟩ / ⟨R_{y−1}, R_{y−1}⟩` (M4-20's notation), the
strongest wind, coastal upwelling and current, the heat the upwelling takes
and returns, and the thermal equator of each month, with switches for the
experiments below; and a sweep of the 135 planets of the bounds tests
through the public `stages::climate::climate` (the years, flags and largest
wind and temperature of each, and a hash of its monthly temperatures, winds
and precipitation). Release builds; 1,000 cells and seed 3 unless said.

Orbit planet 0 on `main`: the energy balance without currents is periodic
in 8 years; month 3 (periapsis) brings up to 67,643 W/m² and monthly means
of 1,402–14,406 K, the other months 189–2,152 K (in a year whose
global-mean sunlight is `S / (4 √(1 − e²))` = 4,430 W/m²). The coupled
loop is relaxed from year 4 and runs in two phases:

- Years 4–73, a drift, not an oscillation: `λ` rises from +0.43 (year 4)
  to 0.96 (year 20), stays at 0.96–1.04 to year 52 and at 1.00–1.13 from
  year 56 to 68 (1.2–1.3 in years 69–71), so the relaxed loop's residual
  stays near 68 K (years 22–34, an open-ocean cell at 44° N), grows to
  127 K (year 52) and, at a cell at 35° N, from 94 to 508 K (year 68),
  790 K at most (year 73). A relaxed `λ` above 1 means a mode of the
  unrelaxed loop with a gain above 1, which no relaxation settles. The
  largest residual sits at open-ocean cells at 20–66° N (and the south
  polar sea), nearly the same in all twelve months: the mixed layer's
  annual mean. Meanwhile the
  strongest monthly wind (month 3, 2–7° from the equator) grows from 8,600
  to 13,000 m/s and the strongest coastal upwelling from 1.0 × 10⁹ to
  3.0 × 10⁹ m³/s (Earth: of order 10⁶). The heat upwelling takes from the
  coasts and returns evenly to the ocean is about 4,000 W/m² of ocean
  every year (Earth: 2.4 W/m² of the planet, M4-05), as much as the
  sunlight.
- From year 74, irregular: the residual 50–130 K, `λ` between −0.5 and
  +0.8, the thermal equator of month 3 jumping between −60° and 23–52° N
  from one year to the next. After 400 years 74 K (the change 105 K).

What drives it (each a variant of the loop, the years to settle or the last
change after the years run):

| Variant | Orbit planet 0 | Orbit planet 3 |
| --- | --- | --- |
| `main` (`β` = 1/3 once it oscillates) | 100 years: 96.6 K; 400: 105 K | 100: 154 K |
| no relaxation | 150: 1,375 K | |
| `β` = 0.1 from year 2 | 300: 42.7 K | |
| the circulation, currents and upwelling frozen after year 100 | 131 | 130 |
| the currents of year 1 kept | 38 | 150: 85 K |
| the upwelling of year 1 kept | 68 | 150: 49 K |
| no upwelling (`κ` = 0) | 35 (seeds 1, 2: 14, 40) | 100: 73 K |
| winds capped at 100 m/s | 47 (seed 1: 65; seed 2: 100, 0.032 K; 10,000 cells: 100, 0.040 K) | 100: 171 K |
| winds capped at 340 m/s | 61 (seed 1: 0.25 K; seed 2: 90; 10,000: 0.029 K) | 100: 331 K |
| winds capped at the speed of sound `√(γ R_d T)` | 82 (seed 1: 295 K; seed 2: 74; 10,000: 0.57 K) | 100: 141 K |
| thermal equator's band `ΔT` = 100 K instead of 2 K | 111 | 150: 310 K |
| the circulation's temperatures bounded at 647 K | **18** (seeds 1, 2: 59, 64; 10,000 cells: 78) | **11** (10, 11; 10,000: 11), not relaxed |
| the same at 500 K | 16 (83, 28; 10,000: 100, 2.4 × 10⁻³ K) | |
| the same at 400 K (changes the hot corners) | 12 (42, 18) | |
| only the thermal anomaly's temperatures bounded at 647 K | 17 (56; seed 2: 150, 44 K; 10,000: 100, 564 K) | 13 |
| only the zonal fit's (the thermal equator) | 40 | 150: 238 K |
| only the air density's | 56 | 150: 225 K |
| the circulation's and the wind stress's bounded at 647 K | 14 (66, 49) | 11 (10, 10) |
| the same at 1,000 K | 19 (81, 65) | 150: 330 K |

So the sea surface alone settles under any fixed winds; the loop is moved
by the coupling, and neither the relaxation's factor nor the winds'
magnitude alone is what keeps it moving (no `β` settles it, and the caps
settle it at some seeds and grids only). Orbit planet 0's loop goes
through the upwelling (without it, or with the currents fixed, it
settles); orbit planet 3's (350–2,150 K, winds of 700 m/s, its thermal
equator swinging between −60° and 44° N) does not, and neither the
currents, the upwelling, the band of its thermal equator nor a cap on its
winds settles it. (The prototype's bounds were 647 K; the
implementation's 647.096 K gives the same years but on 10,000 cells, 79
instead of 78.) Both are moved by the circulation's response to
temperatures of thousands of kelvin: the hydrostatic thermal anomaly
`x = h (T̄/T − 1)` (M4-03, "Thermal lows and highs") of a month spanning
485 to 14,000 K makes pressures of tens of times the belts', whose
gradients make the winds of thousands of m/s. Bounding the temperatures
the circulation sees settles both (the anomaly is the part that matters
most, the whole circulation the most robust).

The other 133 planets of the bounds tests stay at or below 476 K (seeds 2,
3) and 491 K (seed 1) in every month of their final climates, and 53.5 m/s
(review round 1 found the warmest month that any of them gives the
circulation during its loop: 572 K, corner 80 at seed 1): with the bound at
647.096 K their climates are bit for bit those of `main` at seeds 1, 2 and
3 (the sweep's hashes), Earth's among them; only orbit planets 0 and 3
change, and every planet of the bounds tests then settles at seeds 2 and
3 (at seed 1 corners 16, 64, 66 and 74 still do not, as on `main`).

## Options

1. **(Recommended)** The circulation takes the sea-level temperatures
   bounded above at the critical temperature of water, 647.096 K (the
   plan, below). Settles orbit planets 0 and 3 at seeds 1–3 and on 10,000
   cells; changes no other planet of the bounds tests; small (the
   circulation and the documents). A bound of the model's range, not
   physics: above that temperature no surface holds liquid water at any
   pressure, the ocean whose currents and upwelling the winds drive
   cannot exist, and the circulation, a parameterisation of an Earth-like
   atmosphere (D-12), is far outside its range. Orbit planet 0 takes up
   to 78 years (10,000 cells), so a finer grid may still warn.
2. No change: record the diagnosis, keep `UNSETTLED_ORBITS = [0, 3]` and
   the warnings (the acceptance criterion's "a documented reason").
3. A cap on the surface wind (100 m/s, 340 m/s or the speed of sound):
   changes only orbit planets 0 and 3, but settles 0 only at some seeds and
   not on 10,000 cells, and never 3.
4. An emission that grows faster than linearly above Earth's range (for
   example `A + B (T − T₀)` continued above about 320 K by a term in
   `σ T⁴`, matched in value and slope): would hold orbit planet 0's months
   near 1,300 K instead of 14,000 K, but changes every planet hotter than
   the threshold (the 2,500 W/m² corners reach 400–490 K), every sub-step,
   warm start and balance step of the energy balance and the sea surface,
   and is not clearly more realistic: a moist atmosphere's emission
   saturates (the runaway greenhouse) rather than growing. Not prototyped;
   a ticket of its own.

## Implementation notes (the plan, option 1)

- `circulation`: `pub const MAX_SEA_LEVEL_TEMPERATURE_K: f64 = 647.096`,
  `T_c` of water (W. Wagner & A. Pruß 2002, "The IAPWS formulation 1995
  for the thermodynamic properties of ordinary water substance for general
  and scientific use", J. Phys. Chem. Ref. Data 31, 387–535). In
  `CirculationModel::month`, after the existing checks on the input (the
  ratio of 1,000 still on the temperatures given), the temperatures used
  for the zonal fit and the thermal equator, the thermal anomaly
  `h (T̄/T − 1)` (`T̄` clamped to the bounded month's range) and the air
  density `p / (R_d T)` are `min(T, T_c)`, compared explicitly so that a
  month at or below `T_c` uses its own values bit for bit (no copy is made
  then). The wind stress (`ocean::monthly_wind_stress`) keeps the
  temperatures given for its air density, as measured above. Module
  documentation: a section "The temperature bound" (why, the source, what
  it gives orbit planets 0 and 3, that no other planet of the bounds tests
  reaches it), and "Limitations".
- `coupling`: "Convergence" (orbit planets 0 and 3 settle: years at seeds
  1–3 and on 10,000 cells), "Cost".
- `lib.rs`: `UNSETTLED_ORBITS` = [] with the history and this diagnosis in
  its documentation; the comments of the orbits test.
- `climate.rs`: the module documentation's count of unsettled planets.
- `kuniumi-cli` `generate_prints_the_warnings_of_the_stages` uses orbit
  planet 3 as the planet that warns: it takes another planet that does not
  settle (measured during the implementation; for example corner 64 at
  seed 1, its thermal equator held at −1°, last change 2.0 K).
- Tests (`circulation/tests.rs`): `the_circulation_bounds_its_temperatures`
  (a month of the 1,000-cell orbit planet 0 with cells above `T_c`: the
  same circulation, bit for bit, as from the month clamped at `T_c` by the
  test; an Earth month unchanged bit for bit; a month entirely above `T_c`
  gives the belts' pressure and winds alone); the constant's value.
  `coupling/tests.rs`: `golden_fingerprint_of_the_hottest_orbit` (orbit
  planet 0's coupled state on 1,000 cells, seed 3: its years exactly, and
  the FNV-1a of its temperatures, winds, transports and upwelling as
  corner 72's), recorded after the other tests pass and the maps are
  viewed.
- Documents: `docs/design-ja.md` (構成要素, row 気圧帯; 計算の流れ: the
  planets that warn), `CHANGELOG.md` (Changed; World-breaking: planets
  whose monthly sea-level temperatures exceed 647 K, among them orbit
  planets 0 and 3; no golden value changes).
- Every golden value stays: they are Earth's and corner 72's, below
  `T_c`.

## Acceptance criteria

- [x] Orbit planet 0 settles within `MAX_YEARS` on 1,000 cells (seed 3) and
      does not warn: `the_orbits_at_their_bounds_generate_finite_worlds`
      with `UNSETTLED_ORBITS` empty, in debug and release builds; its
      years at seeds 1 and 2 and on 10,000 cells measured and recorded.
- [x] Orbit planet 3 settles too; the CLI's warnings test uses a planet
      that warns.
- [x] Earth and every other planet of the bounds tests unchanged bit for
      bit at seeds 1, 2 and 3 (the sweep's hashes); every existing golden
      value unchanged.
- [x] `the_circulation_bounds_its_temperatures` and
      `golden_fingerprint_of_the_hottest_orbit` pass; the documents named
      above updated.
- [x] Maps of orbit planet 0's coupled state before and after (monthly
      temperature of month 3, annual wind) rendered to `out/M4-26/` and
      looked at.
- [x] `mise run ci` passes.

## Verification

The bounds tests in release and debug; the scratch probe that prints the
coupled loop's residual year by year and the sweep of the bounds planets
at seeds 1–3; the maps in `out/M4-26/`.

## Result

The owner chose option 1 ("647 K で頭打ち (Recommended)"); the plan was
implemented as written, with the deviations below.

What was done:
- `circulation`: `MAX_SEA_LEVEL_TEMPERATURE_K` = 647.096 K; in
  `CirculationModel::month`, after the checks on the temperatures given,
  a month whose warmest cell exceeds it is replaced by a copy bounded
  cell by cell (an explicit comparison), with its warmest and coldest
  bounded too, and every later use (the zonal fit and the thermal
  equator, the thermal anomaly and the zonal value's clamp, the air
  density) takes it; a month at or below the bound is used as given. The
  module documentation's new section "The temperature bound", "Thermal
  lows and highs" and "Limitations".
- Tests: `the_bound_is_the_critical_temperature_of_water`,
  `the_circulation_bounds_its_temperatures`,
  `a_month_beyond_the_bound_has_the_belts_winds` (circulation);
  `the_hottest_orbit_settles_with_the_bounded_circulation`,
  `golden_fingerprint_of_the_hottest_orbit` (coupling). `lib.rs`:
  `UNSETTLED_ORBITS` = [] and its documentation, the orbits test's comment.
  `kuniumi-cli`: `generate_prints_the_warnings_of_the_stages` takes corner
  64 at seed 1.
- Documents: `coupling` ("Convergence"), `climate.rs` (the unsettled
  planets), `docs/design-ja.md` (構成要素 row 気圧帯, 計算の流れ),
  `CHANGELOG.md` (Changed, Fixed, World-breaking).

Deviations from the plan:
- The month entirely above the bound has its own test,
  `a_month_beyond_the_bound_has_the_belts_winds`, against the closed form
  of the belts' winds at 647.096 K (`check_belt_winds`), instead of a part
  of `the_circulation_bounds_its_temperatures`; that test compares three
  months with cells above the bound (orbit planet 0's month 3 profile,
  random 150–14,000 K, an Earth-like month with a hot patch) with the
  months bounded by the test, for the hottest orbit's and Earth's
  parameters. That a month below the bound is unchanged is checked by the
  existing golden values, all Earth's or corner 72's, which pass unchanged.
- The exact years of orbit planet 0 (18, not relaxed) are asserted in
  `the_hottest_orbit_settles_with_the_bounded_circulation`, the golden
  test asserts the fingerprint only.
- The coupling's "Cost" gained one sentence on the bound's cost (review
  round 1); nothing else in it changed.

Evidence:

1. Orbit planet 0 (1,000 cells, seed 3):
   `the_orbits_at_their_bounds_generate_finite_worlds` passes with
   `UNSETTLED_ORBITS` empty in debug and release builds (no warning for any
   of the 6 orbit planets); `the_hottest_orbit_settles_with_the_bounded_circulation`:
   18 years, not relaxed, last change 5.064 × 10⁻⁴ K, warmest month mean
   14,523 K, strongest monthly wind 497.6 m/s (on `main`: 100 years,
   96.6 K, 13,027 m/s). The scratch tools (the probe and the sweep of the
   Diagnosis, rebuilt on the branch without their switches): 59 years at
   seed 1 (relaxed from year 4), 64 at seed 2 (from year 9), 79 on 10,000
   cells at seed 3 (from year 10; its strongest wind 744 m/s).
2. Orbit planet 3: 11 years at seed 3, 10 at seed 1, 11 at seed 2, 11 on
   10,000 cells, never relaxed (on `main`: 100 years, 154 K at seed 3);
   strongest monthly wind 14.0 m/s (680 m/s on `main`). The CLI's warnings
   test passes with corner 64 at seed 1 (one warning, the coupled sea
   surface, 1.997 K after 100 years; checked by hand with the release
   binary first: `out/M4-26/corner64.toml`).
3. The sweep of the 135 planets of the bounds tests (Earth, the 128
   corners, the 6 orbit planets; 1,000 cells) on the branch against
   `main`, by the hash of each planet's 12 monthly sea-level temperatures,
   12 monthly eastward winds and 12 monthly precipitations: at seeds 1, 2
   and 3 only orbit planets 0 and 3 differ. Every planet settles at seeds
   2 and 3; at seed 1 corners 16, 64, 66 and 74 do not, as on `main`
   (1.672 × 10⁻³, 1.997, 0.6023 and 2.314 × 10⁻³ K, the same bits). Every
   existing golden value passes unchanged (`mise run ci`).
4. The new tests pass in debug and release; they failed before the
   implementation (the constant alone: `the_circulation_bounds_its_temperatures`
   and `a_month_beyond_the_bound_has_the_belts_winds` failed on the first
   pressure, the coupling test with 100 years, the bounds test with orbit
   planet 0's warning). `golden_fingerprint_of_the_hottest_orbit`:
   `0x1E27_B0E4_F580_3F1D` in debug and release, recorded after the tests
   above passed and the maps below were viewed.
5. Maps (`out/M4-26/`; worlds by `kuniumi generate --seed 3 --cells 10000`
   with `orbit0.toml` and `orbit3.toml`, `main`'s binary for `before_*`,
   the branch's for `after_*`; drawn on shared scales by a scratch tool,
   `<scratchpad>/m4_26_tool`, a Cargo package with path dependencies on
   `kuniumi-io`):
   - `maps_o0/before_temperature_annual.png`, `after_…` (0–4,000 K): the
     poles of obliquity 90° the warmest (about 3,000 K), the equatorial
     band and its continents the coolest (400–1,000 K) in both; before, a
     warm tongue over the northern ocean at 50–65° N and banded mid-latitude
     seas, after a smoother field with a warmer far south; the global mean
     1,684.04 against 1,683.80 K. `diff_temperature_annual.png` (±300 K):
     the northern mid-latitude oceans cooler, the southern high latitudes
     and some mid-latitude tongues warmer, by up to about 1,200 K locally:
     the ocean's annual means, where the residual of the unsettled loop sat
     (Diagnosis). `diff_temperature_m03.png`: the same pattern in the month
     of periapsis (−860 to +1,730 K, the mean +2.8 K; its hottest land
     14,221 K before, 14,336 K after).
   - `maps_o0/before_wind_speed.png`, `after_…` (annual-mean wind speed,
     0–1,000 m/s): before, coastal jets beyond 1,000 m/s along the
     continents near the equator and in mid-latitudes (largest 1,315 m/s,
     mean 174 m/s); after, weak everywhere (largest 535, mean 39 m/s), a few
     coastal patches.
   - `maps_o3/before_temperature_annual.png`, `after_…` (0–1,500 K):
     before, poles warmer than the equator (about 1,650 against 340 K over
     the equatorial continents) with irregular patches, the last year of a
     wandering loop; after, a smooth zonal field, warmest at the equator
     (1,152 K) and coolest at the poles (757 K), as an orbit of obliquity 0
     gives. `before_wind_speed.png`, `after_…` (0–300 m/s): before, jets
     of up to 490 m/s in arcs beside the continents; after, only the zonal
     bands of the belts (Earth's three cells a hemisphere), at most 14 m/s.
6. `mise run ci` passes: fmt, clippy `-D warnings`, rustdoc, the browser
   build's lints, 2,139 tests summed over debug and release (10 ignored,
   as before), MSRV 1.85.0, cargo-deny (advisories, bans, licences and
   sources ok); 7 min 45 s, and again after the fixes of review round 1
   (7 min 35 s, the same counts).

Review:
- Round 1 (APPROVE; the reviewer re-ran `mise run ci`, wrote its own sweep
  inside `lib.rs`'s tests on archived copies of `main` and the branch with
  a wider hash (temperatures, pressure, winds, transports, upwelling,
  precipitation, vapour, years and change) at seeds 1–3, counted in every
  call of `CirculationModel::month` the warmest temperature given, built
  five mutants of the bound (each failed at least two of the new tests),
  regenerated and drew the maps, and checked corner 64's gravity bit for
  bit). R1-1 minor: the documents gave 491 K, the warmest final climate of
  the other planets, as the margin; the circulation sees up to 572 K during
  a loop (corner 80, seed 1), still below the bound: the circulation's
  "The temperature bound", `lib.rs`, `CHANGELOG.md`, `docs/design-ja.md`
  and this ticket now say so. R1-2 nit: the corners' strongest wind is
  53.5 m/s at seed 1 (corner 88), not 50: corrected. R1-3 nit: the
  coupling's "Cost" was not updated as planned, and a test comment quoted
  the prototype's 497.5 m/s: a sentence added to "Cost" (and to the
  deviations), the comment says 497.6 m/s.

Follow-ups: none.

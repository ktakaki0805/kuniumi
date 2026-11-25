# M4-29 The balance step on sea-ice cells

- Status: done
- Milestone: M4
- Depends on: M4-11, M4-28
- Crates: kuniumi-sim (stages/climate: energy_balance, sea_surface, coupling; the bounds tests of lib.rs), kuniumi-cli (tests: golden values, the warnings test)
- Design: 気候モデル / 計算の流れ; 実装ロードマップ / 計算コストの目安
- Decisions: D-08, D-22

## Goal

The periodic state of a planet with sea ice is returned as close to its
fixed point as before the sea ice, in fewer years: Earth's within
3 × 10⁻⁴ K again, and the 12-hour and 24-hour slow planets of M4-15 within
their bounds from before M4-11.

## Scope

In:
- Found in M4-11 (accepted by the owner as limits there). The balance step
  of M4-15 shifts each cell's seasonal cycle; under sea ice the cycle
  depends on the temperature (the heat capacity of each piece of the
  enthalpy), and stepping freezing cells made thin, fast planets of short
  years swing by 5–99 K a year. M4-11 holds the ocean cells whose sea
  freezes over in the year (below `T_f`) out of the step. Measured there:
  - Earth's periodic state lies 6.2 × 10⁻⁴ K (energy balance) and
    6.8 × 10⁻⁴ K (sea surface) from its state converged to 10⁻⁷ K
    (3 × 10⁻⁴ K before, the bound of M4-15), the coupled loop 1.18 ×
    10⁻³ K (1 × 10⁻³ K, M4-17); the tests' bounds were raised to 10⁻³ and
    1.5 × 10⁻³ K.
  - The slow planets of M4-15 (10,000 cells) take longer: 8 h, 0.1 bar,
    45°: 80 years (40 before); 24 h, 0.5 atm, 90°, 1,370 W/m²: 48 (30);
    corner 16: 44 (20); and 8 h, 0.1 bar, 60° does not settle within 100
    years (its own years take 309; about 18 before the sea ice): its
    equatorial sea dips into the ramp of the ice in some years and not in
    others, and the step swings it by up to 9 K.
  - Tried in M4-11 without success: the drift weighed by the year's
    energy, a hold from `T_m` or from 3 or 6 K below it, the held cells'
    own clamped or energy-extrapolated steps, Aitken's extrapolation of the
    held cells, a hold that stays once set.
- (Moved to M4-30 with the split, but for the years:) the cost: the
  Climate stage takes about 6 times as long as before the sea ice (10,000
  cells 8.6 → 54 s, 40,000 cells 40 → 237 s): more years, 2.65 Newton
  iterations a sub-step, and under ice a new matrix, its coarse levels and
  the return's `z` (another solve) in each.
- Found in M4-28 (accepted by the owner as limits there): with the sea's
  ice ramp from its freezing point (1.8 K instead of 10 K) and the winter
  inversion's decoupled diffusion, Earth's periodic states lie up to
  9.1 × 10⁻⁴ K (energy balance) and 1.09 × 10⁻³ K (sea surface) from their
  states run to 10⁻⁷ K on 40,000 cells, 1.19 × 10⁻³ and 1.50 × 10⁻³ K on
  10,000 (the tests' bound raised from 10⁻³ to 2 × 10⁻³ K); 12 h at 0.3 bar
  and 60° takes 57 years on 10,000 cells (its bound raised from 40 to 60;
  its own years without the step 91 instead of 62); Earth's energy balance
  takes 20 years and the coupled loop 22 (40,000 cells), and the Climate
  stage 1.35 to 1.59 times as long again (40,000 cells 242 → 326 s). The
  balance step still holds the cells below `T_f` (263.15 K): holding those
  below the sea's new full-ice point made the thin, fast planets slower
  (M4-28, Result). Rebuilding each sub-step's decoupled matrix and its
  coarse levels is part of the cost.

Split with the owner after the prototype (below, "Decision"):

Out:
- The cost of the sea ice (the sub-steps' Newton iterations, hierarchies
  and return): M4-30, with the prototype's measurements.
- The three planets of 8-hour days and 0.1 bar (45°, 60°, 90°), which
  keep their present bounds: M4-31.
- The physics of the sea ice (M4-11, M4-28).

## Implementation notes

The ticket was `draft`. A scratch test module inside `stages/climate` (not
committed; release, this machine; kept as a patch with its logs in the
git-ignored `out/M4-29/prototype/`) measured, on the Earth-parameter world
of seed 1 (10,000 cells unless stated), the energy balance alone (EB), the
sea surface with the winds and currents of its EB (SS), the coupled loop
and the Climate stage's cost; the slow planets of M4-15 (10,000 cells:
8 h at 0.1 bar and 45°, 60°, 90°; 12 h at 0.3 bar and 60°; 24 h at
0.5 atm and 90° under 1,370 and 1,375 W/m², seed 2; Earth at 1,282 W/m²);
and the corners of the bounds tests whose seas freeze in M4-11 (16–19 and
48–51; 1,000 cells, seed 3). A distance is the largest difference of a
monthly mean from the same model run on to 10⁻⁷ K (EB, SS) or 10⁻⁶ K (the
coupled loop).

### Diagnosis

- **Earth.** The last changes of the years are those of the held cells
  (the ocean below `T_f` in the year; 833 of 10,000 cells): the largest
  change falls by a factor of 0.60 a year (1.37 × 10⁻³ K in year 19,
  8.1 × 10⁻⁴ K in year 20), the largest drift of a start being that of a
  held cell (cell 366, 266.4 K at the year's end): the coupled mode of the
  frozen seas and the open sea around them, which the step cannot speed
  up, as it solves the open cells with the held ones fixed. Stopping at a
  change of 10⁻³ K leaves about 1.5 times the change: 1.19 × 10⁻³ K (EB)
  and 1.50 × 10⁻³ K (SS). In the SS and the coupled loop the largest
  differences lie in the winter of the southern frozen sea (cells
  9,570–9,824, June to September; 2 × 10⁻⁴ K in their open months,
  10⁻³ K under full ice, where the small heat capacity of the air turns a
  small difference of heat into a larger one of temperature).
- **The 24-hour and 12-hour planets** end in the same way: held cells
  falling by 0.71 a year (24 h, 1,370 W/m², years 20–33) and 0.86 a year
  (12 h, years 39–57).
- **8 h, 0.1 bar, 60°** does not settle: a sea (cell 7,188) frozen for
  5 weeks a year above `T_f`, and so not held, cycles with a period of 3
  to 4 years, its start by ±0.02 K and its September mean by
  0.12–0.21 K. Its freeze-up week moves from year to
  year, and the step, weighing its drift by the memory of open water
  (`φ` = 0.90), overshoots; the damping does not catch the cycle, which has
  one reversal and one year of the same sign in each. Under 0.1 bar the air
  over the ice (`C_air` = 1.02 × 10⁶ J m⁻² K⁻¹) forgets 57 % of a
  perturbation in each sub-step (Earth's air 12 %), so the cell forgets
  its start in its frozen weeks.
- **8 h, 0.1 bar, 45° and 90°.** From the warm start (the warmest
  annual-mean state) the ice retreats over decades: at 45° the held cells
  fall from 3,330 (year 4) to 1,134 (year 59), a few tens a year, with
  monthly changes of 20–35 K as each sea's freeze-up week moves. A cell
  frozen on 1 January carries almost no heat in its start (`C_air` per
  kelvin), so no shift of its start can speed up its retreat: the step
  moves only the cells open at the start of the year.
- **Cost** (10,000 cells, `main`): the Climate stage 81.4 s, the EB
  22.9 s (20 years), the coupled loop 57.8 s (22 years), the moisture
  0.7 s. The EB takes 2.70 Newton iterations a sub-step, each building a
  matrix with the inversion's shares and its coarse levels (11.2 s in all)
  and solving it (10.5 s, 7.3 conjugate-gradient iterations a solve); the
  coupled sea surface 2.72, the builds 11.5 s, the return's `z` 24.4 s
  (3,139 solves to 10⁻¹², 8.3 iterations each), the solves 15.4 s; the
  circulation, currents and models 4.7 s.

### Variants measured

Years (and the distance, for Earth); "—" did not settle within 100 years
(its last change):

| Variant | Earth EB | Earth SS | Earth coupled | 8 h 45° | 8 h 60° | 8 h 90° | 12 h | 24 h 1,370 / 1,375 | corners |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `main` | 20, 1.19 × 10⁻³ | 21, 1.50 × 10⁻³ | 22, 1.05 × 10⁻³ | 71 | — (0.14 K) | 45 | 57 | 33 / 31 | 7–12 |
| held cells free, drift 0, their albedo feedback kept | swings | | | | | | | | 8–112 K swings |
| the same without their feedback | 24 | | | | | | | | 16, 18, 19: 10–12; 17: 3-year cycle; 48–51: 28–42 |
| drift weighed by each cell's own memory along its year (no hold) | | | | | | | | | 10–113 K swings |
| that weight for the held cells only, freed, no feedback | 22, 8.4 × 10⁻⁴ | | | — (108 K) | — (0.68 K) | 46 | 35 | 18 / 17 | 17: —; 48–51: 23–36 |
| damping halving on any reversal | 21, 1.03 × 10⁻³ | | | 70 | — | — | 36 | 21 / 23 | 8–14 |
| damping doubling back after two years | 15, 2.2 × 10⁻⁵ | | | 72 | — | — | 37 | 18 / 20 | 7–14 |
| damping of cells whose pieces change | 15, 8.4 × 10⁻⁵ | | | 97 | — | — | 38 | 22 / 22 | 9–13 |
| per-cell Aitken extrapolation | 18, 1.08 × 10⁻³ | | | 73 | — | 36 | 51 | 30 / 29 | 7–13 |
| **vector extrapolation (A, below)** | **15, 3.6 × 10⁻⁵** | **15, 2.92 × 10⁻⁴** | **17, 1.40 × 10⁻³** | **71** | **— (0.14 K)** | **45** | **35** | **18 / 20** | **7–12** |
| A + hold by memory, θ = 0.5 of open water's | 14, 1.8 × 10⁻⁴ | 14, 1.45 × 10⁻³ | | 81 | 53 | 33 | 37 | 22 / 22 | 7–12 |
| **A + hold where the air forgets 90 % (C, below)** | **15, 1.8 × 10⁻⁵** | **15, 1.41 × 10⁻³** | **17, 1.40 × 10⁻³** | **97** | **53** | **35** | **36** | **19 / 22** | **7–12** |
| A + the same at 75 % | 15, 4.4 × 10⁻⁵ | 16, 3.2 × 10⁻⁴ | 17, 9.0 × 10⁻⁴ | 84 | 54 | 35 | 37 | 22 / 23 | 7–12 |
| A + the hold at 75 % only for cells whose drift reversed | 15, 3.6 × 10⁻⁵ | | | 67 | — (1.2 K) | 60 | 35 | 18 / 20 | 7–12 |
| A with two terms (MPE-2) | as A | as A | as A | 71 | — | 45 | 37 | 18 / 21 | 7–12 |
| **A + F, the final extrapolation (below)** | **15, 3.6 × 10⁻⁵** | **15, 2.92 × 10⁻⁴** | **19, 6.8 × 10⁻⁵** | **71** | **— (0.14 K)** | **45** | **37** | **20 / 22** | **8–13** |

On 40,000 cells (the criteria's runs in release):

| Variant | Earth EB | Earth SS | Earth coupled |
| --- | --- | --- | --- |
| `main` | 20, 9.14 × 10⁻⁴ | 21, 1.09 × 10⁻³ | 22, 9.51 × 10⁻⁴ |
| A | 12, 8.63 × 10⁻⁴ | 14, 1.23 × 10⁻³ | 17, 9.22 × 10⁻⁴ |
| A + F | 13, 1.83 × 10⁻⁴ | 16, 1.06 × 10⁻⁴ | 18, 9.5 × 10⁻⁵ |

Earth at 1,282 W/m² settles in 4 years on `main`, with A and with A and
the hold by memory, in 5 with A + F; corner 16 in 11 to 14 years in every
variant that settles the corners. All 128 corners of the bounds tests
(1,000 cells, seed 3) settle on `main` (739 years summed) and with A + F
(752).

- Freeing the held cells, or stepping them by their own memory, makes the
  short-year corners swing, as in M4-11: the hold stays.
- No damping or hold criterion speeds up the retreat of the 45° planet:
  every extra hold slows it (its 'f' cells, frozen above `T_f`, were being
  stepped across the ramp).
- **A** removes Earth's slow mode in the EB and the SS. In the coupled
  loop it extrapolates once, early (ratio 0.61); after it the year's
  changes are no longer parallel (cosines 0.65–0.92, the winds' changes
  among them), and the loop stops 1.40 × 10⁻³ K from its fixed point (the
  same southern frozen sea).
- The distance depends on the year in which the last extrapolation falls
  (the EB and SS of C, or of the hold at 75 %; A alone on 40,000 cells,
  whose last extrapolation came years before the end), so these numbers
  move by a factor of a few with any change of the step. F extrapolates
  once more where the run would stop, when its last two changes allow
  it: on Earth's EB and SS of 40,000 cells (cosines 0.97 and 0.98, ratios
  0.44 and 0.52) and its coupled loop of 10,000 (0.95, 0.59); not where A
  had just extrapolated (the EB of 10,000 cells, already 3.6 × 10⁻⁵ K
  away) or the changes were not parallel (the SS of 10,000 cells, 0.80,
  which stays 2.92 × 10⁻⁴ K away).

### Cost measured

Moved to M4-30 with B1–B4, the prototype's changes of the sub-steps'
solves. With A and F alone the years fall (Earth's EB 20 → 15 on 10,000
cells and 13 on 40,000, its coupled loop 22 → 19 and 18), and with them
the Climate stage's time.

### Plan

**A. Extrapolation of the year's change** (`energy_balance::periodic_run`
and `coupling::coupled_run`, after the step and its damping). With `x_k`
the start of year `k` (K, sea level, one value per cell), `x_{k+1}` the
start that year `k`'s step and damping give, `Δ_k = x_{k+1} − x_k`, and
the inner product `⟨u, v⟩ = Σ u_i v_i` (cells in order): when the cosine
of `Δ_k` and `Δ_{k−1}` is at least 0.99, their ratio
`λ_k = ⟨Δ_k, Δ_{k−1}⟩ / ⟨Δ_{k−1}, Δ_{k−1}⟩` lies in `(0, 0.9]` and within
0.05 of `λ_{k−1}`, the start of year `k + 1` becomes
`x_{k+1} + Δ_k λ_k / (1 − λ_k)`; after it, the change of the next year is
not compared, and three more are gathered before another. This is the limit of a sequence that
converges geometrically along one direction (A. C. Aitken 1926, "On
Bernoulli's numerical solution of algebraic equations", Proc. R. Soc.
Edinburgh 46, 289–305, the Δ² process; for vectors, the minimal
polynomial extrapolation of one term, S. Cabay & L. W. Jackson 1976, "A
polynomial extrapolation method for finding limits and antilimits of
vector sequences", SIAM J. Numer. Anal. 13, 734–752). It only follows a
convergence the years show (a ratio below 0.9, parallel and steady), so it
does not land on an unstable state as the root-finders of M4-15 did; at a
periodic state `Δ = 0` and nothing moves.

**F. The final extrapolation** (both drivers): the year whose change first
reaches the tolerance is followed, once a run, by its step and damping and
by the extrapolation of A with a looser cosine (at least 0.9) and no
steadiness asked, when the last two changes of the start allow it; one
more year then runs, and the run stops on the first year after it whose
change reaches the tolerance (the year's change is that year's, as now).
Stopping at a change of 10⁻³ K otherwise leaves the slowest mode's
`λ / (1 − λ)` times the change, 1.5 times for Earth's `λ` of 0.6; it costs
a year. The new constants (0.99, 0.9, 0.05, three changes; 0.9 for F) are
numerical and set by the prototype.

C, the hold of seas whose air forgets (an ocean cell held also where its
air column under full ice forgets 90 % of its start within the year,
`Π (C_air / (C_air + B Δt)) < 0.1` over the sub-steps that end below
`T_fz`), is not part of the plan (the owner's decision, below): M4-31
takes it up with the 8-hour planets.

**Where.** `energy_balance.rs` gets `Extrapolation` (pub(crate)): the
last change of the start, the ratio of the last two, and the years to
wait after an extrapolation; `apply(start, next) -> bool` (A) and
`finish(start, next) -> bool` (F). `periodic_run` and `coupled_run` call
`apply` after the step and its damping, and at a year whose change reaches
the tolerance (and, in the coupled loop, whose residual does) make the
year's step, its damping and `finish`; where `finish` extrapolates the
year-end bookkeeping goes on as for any year (the coupled loop's residual
and relaxation) and one more year runs, otherwise the run returns that
year as now. Runs without the balance step (`step` false) have neither.
The inner products are the plain ones over the cells in index order (the
prototype's; the grid's cells have nearly equal areas). With A after a
year whose change is the extrapolation's jump, the next year's change is
not compared (the wait of two years: after an extrapolation in year `E`
the next can come at the end of year `E + 4`, on the changes of years
`E + 2` to `E + 4`), as in the prototype whose numbers are above.

**Tests** (reference values by hand or from the closed form):

- `the_extrapolation_finds_the_limit_of_a_geometric_sequence`: starts
  `x_k = x* + c λᵏ v` (a vector `v` of three cells, `λ` = 0.6): after the
  third change the next start is `x*` within 10⁻¹²; with two modes of
  the same `λ` too (any combination of eigenvectors of one eigenvalue).
- `the_extrapolation_refuses_what_is_not_geometric`: changes not parallel
  (cosine below 0.99), a ratio above 0.9 (0.95), negative (an alternating
  sequence), unsteady (0.5 then 0.6), a zero change; none moves a start.
- `the_extrapolation_waits_after_one`: the years at which a long geometric
  sequence is extrapolated (3, 7, 11, … by hand).
- `the_final_extrapolation_takes_a_looser_cosine`: `finish` extrapolates
  at a cosine of 0.95 with an unsteady ratio, refuses 0.85, and without a
  last change.
- The drivers: `the_balance_step_keeps_the_fixed_point` (2,000 cells, the
  same periodic state with and without the step within 10⁻⁵ K) and
  `a_planet_leaves_an_unstable_periodic_state` as they are; Earth's
  energy balance periodic in fewer years than on `main`
  (`earth_converges_to_a_periodic_state`, bound 40 kept, measured).
- The criteria's tests with their bounds again:
  `earth_stays_within_the_tolerance_of_its_periodic_state` of both models
  (3 × 10⁻⁴ K, the reference to 10⁻⁷ K as now),
  `the_coupled_state_is_within_the_tolerance_of_its_fixed_point`
  (10⁻³ K, the reference to 10⁻⁵ K as now), the slow-planet tests and
  corner 16 (`a_mountain_in_the_snow_ramp_settles`), in release and debug
  builds; the bounds tests and the CLI's warnings test (a planet whose
  coupled loop does not settle) measured again.
- The golden values of every climate model, the relaxed loop, the
  hottest orbit, the Climate stage and the CLI world recorded again after
  them (world-breaking: every planet whose step extrapolates, Earth among
  them, ends in another year).

**Documents**: `docs/design-ja.md` (計算の流れ: the extrapolation and the
final one; 計算コストの目安: the cost follow-up is M4-30), the modules'
"The periodic state" and convergence sections and their measured
numbers, `CHANGELOG.md` (Changed, World-breaking).

**Size**: about 600 lines (the code about 150, its tests about 200, the
bounds, golden values, measured numbers and documents the rest).

### Decision (the owner)

No variant met every criterion of the draft. A + F meets criterion 1
(Earth within 3 × 10⁻⁴ K in both models on 10,000 and 40,000 cells, the
sea surface on 10,000 at 2.92 × 10⁻⁴ K with little margin, the last
extrapolation not parallel there and F refusing it; the coupled loop
within 10⁻⁴ K) and the 12-hour and 24-hour planets of criterion 2, but
not the three 8-hour planets (45° 71 years, 90° 45, 60° unsettled, against
40); with B the cost is 2.4–2.7 times M4-10's (criterion 3 asked about
twice; 3.4–3.6 times less than now). C settles the 60° planet (53 years)
but slows the 45° one to 97, near `MAX_YEARS`, and with A it put Earth's
sea surface 1.41 × 10⁻³ K from its state.

The owner chose (2026-11-25) A, F and B without C, in two tickets: this
one A and F with criteria 1 and 2 (the 8-hour planets at their present
bounds, to M4-31), M4-30 B with the cost criterion changed to at most 3
times M4-10's.

## Acceptance criteria

- [ ] Earth's periodic state within 3 × 10⁻⁴ K of the same model run to
      10⁻⁷ K, the energy balance and the sea surface
      (`earth_stays_within_the_tolerance_of_its_periodic_state` of both;
      the shared runs: 40,000 cells in release, 10,000 in debug), and the
      coupled loop within 10⁻³ K of the loop run to 10⁻⁵ K
      (`the_coupled_state_is_within_the_tolerance_of_its_fixed_point`).
- [ ] The slow planets of M4-15 within their bounds from before M4-11:
      12 h at 0.3 bar and 60° within 40 years (57 now on 10,000 cells),
      24 h at 0.5 atm and 90° at 1,370 and 1,375 W/m² within 30 (33 and
      31 now), corner 16 within 20 (12 now), Earth at 1,282 W/m² within
      25, in release (10,000 cells) and debug (2,000) builds; the 8-hour
      planets at 0.1 bar within their present bounds (45° 80 years, 90°
      50, 60° recorded as not settling on 10,000 cells; follow-up M4-31).
- [ ] The bounds tests pass, every planet finite, and their lists of
      planets that do not settle recorded (empty unless explained).
- [ ] The Climate stage's time (Earth, seed 1, release) measured on
      10,000 and 40,000 cells against `main` (fewer years; the cost itself
      is M4-30).
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim energy_balance
cargo test --release -p kuniumi-sim sea_surface
cargo test --release -p kuniumi-sim coupling
```

The slow-planet and bounds tests; timing of `stages::climate::climate`
alone (a scratch test, one run at a time) at 10,000 and 40,000 cells
against `main`.

## Result

Implemented as planned (A and F, the owner's split; `Extrapolation` in
`energy_balance.rs`, called by `periodic_run` and `coupled_run`), with
these deviations:

- **The coupled loop's oscillation test pauses after an extrapolation.**
  A scratch tool running Earth and the 128 corners at seeds 1 to 3 found
  Earth's loop at seed 3 on 1,000 cells relaxed from year 12 (never on
  `main`): after an extrapolation in year 8 its change fell to
  8.0 × 10⁻³ K and grew to 8.7 × 10⁻³ K in year 11, reversing, which the
  test of M4-20 took for an oscillation. The residuals of the
  `EXTRAPOLATION_WAIT_YEARS + 1` years after an extrapolation (its jump,
  then the winds' answer) and that of a year extrapolated by F are not
  compared; the loop then settles in 12 years unrelaxed (`coupling`,
  "Relaxation"; `an_extrapolation_is_not_taken_for_an_oscillation`, which
  fails without the pause: relaxed from year 12, 18 years).
- The inner products are the plain ones over the cells (the prototype's,
  whose numbers the plan quoted), not area-weighted as the first draft of
  the plan said.
- The CLI's warnings test takes corner 80 at seed 7 (10 bar; its coupled
  loop changes by 2.0 × 10⁻³ K after 100 years, as on `main`): corner 16 at
  seed 1 now settles, in 99 years, and every planet of the bounds tests
  settles at seeds 1 to 3; at seeds 4 to 8 only corners 80 and 82 at seed
  7 (coupled) and corner 16 at seed 8 (energy balance) do not, on `main`
  as here.
- Recorded values of other tests: corner 83's relaxed loop (M4-20) settles
  in 46 years instead of 45, its reported change recorded again.
- From review round 1: after the final extrapolation the next year's change
  is not compared and the wait passes, as after any extrapolation
  (`the_final_extrapolation_waits_as_the_others`); and a run, or a coupled
  loop, that settled before its final extrapolation and does not settle
  again within its years returns the year that settled
  (`a_run_that_settled_is_not_undone_by_its_final_extrapolation`: corner 64
  at seed 3 settles in year 35, changes by 5.5 × 10⁻³ K in year 36 after
  its final extrapolation, settles again in 38; cut at 36 it returns year
  35, which fails without the change; and from review round 2 the
  coupled loop's
  `a_loop_that_settled_is_not_undone_by_its_final_extrapolation`: corner
  64's loop settles in year 59 and again in 62, cut at 60 it returns year
  59). Neither changes a golden value or the corners' years.

Evidence:

- Criterion 1 (release, 40,000 cells): `earth_stays_within_the_tolerance_of_its_periodic_state`
  of the energy balance 1.83 × 10⁻⁴ K (13 years; `main` 9.14 × 10⁻⁴ K,
  20 years) and of the sea surface 1.06 × 10⁻⁴ K (16 years; 1.09 × 10⁻³ K,
  21), bounds 3 × 10⁻⁴ K again;
  `the_coupled_state_is_within_the_tolerance_of_its_fixed_point`
  8.90 × 10⁻⁵ K (18 years; bound 10⁻³ K again; the winds 1.1 × 10⁻⁴ m/s
  from those of the returned temperatures). On 10,000 cells (the debug
  builds' runs, measured in release by a scratch test; the same numbers in
  every build) 3.58 × 10⁻⁵ K (15 years), 2.92 × 10⁻⁴ K (15) and
  6.67 × 10⁻⁵ K (19). `earth_s_loop_is_never_relaxed` passes (10,000 and
  40,000 cells); Earth on 1,000 cells at seeds 1 to 3 settles unrelaxed in
  19, 15 and 12 years (25, 18 and 15 on `main`).
- Criterion 2: `slow_planets_reach_a_stable_periodic_state_at_twelve_hours`
  37 years on 10,000 cells, 26 on 2,000 (bound 40 in both builds again);
  `…_near_a_bifurcation` 20 and 22 years on 10,000 cells, 25 and 20 on
  2,000 (bound 30 again), Earth at 1,282 W/m² 5; `a_mountain_in_the_snow_ramp_settles`
  12 (bound 20 again); `…_with_little_heat_transport` 71 and 45 years on
  10,000 cells (bounds 80 and 50 kept), 60° not settling (0.14 K), 23, 12
  and 22 on 2,000; every slow planet stable under 30 years without the
  step (moved at most 1.4 × 10⁻³ K). Unit tests with hand values:
  `the_extrapolation_finds_the_limit_of_a_geometric_sequence` (the limit
  within 10⁻¹², and beside a fast mode within 2 × 10⁻⁵ K of the hand
  value), `the_extrapolation_refuses_what_is_not_geometric`,
  `the_extrapolation_waits_after_one` (years 3, 7, 11),
  `the_final_extrapolation_takes_a_looser_cosine` (and refuses a ratio of
  0.95), the refusal of a steady ratio at a cosine of 0.95 by `apply`;
  `the_balance_step_keeps_the_fixed_point` and
  `a_planet_leaves_an_unstable_periodic_state` pass.
- Criterion 3: the bounds tests pass, every list empty; the scratch tool
  (seed 3) every energy balance within 50 years (corner 96), every coupled
  loop within 98, 18 relaxed, 764 and 1,531 years summed (752 and 1,521 on
  `main`); seed 1 1,513 (1,516, corner 16 unsettled), seed 2 1,158
  (1,151).
- Criterion 4 (release, this machine, `stages::climate::climate` alone,
  one run at a time): 10,000 cells 79.4 s on `main` → 66.4 s (EB 20 → 15
  years, coupled 22 → 19); 40,000 cells 333.9 s → 255.2 s (EB 20 → 13, coupled 22 → 18): 0.84
  and 0.76 times.
- Images (`out/M4-29/maps`, the CLI's Earth of 10,000 cells, seed 1, on
  `main` and here): the July and January surface temperatures unchanged to
  the eye; their differences smooth, mostly warmer here (9,868 of the
  10,000 cells in July, 9,840 in January), at most
  1.1 × 10⁻³ K in July over the southern frozen sea and 6.5 × 10⁻⁴ K in
  January over the northern one, about 10⁻⁴ K elsewhere: the slow mode that
  `main` stopped short of. The 16 fields of the other stages are the same
  bit for bit. Golden values recorded again (world-breaking).
- Criterion 5: `mise run ci` passes (fmt, clippy, doc, web-check, the
  tests in debug and release, MSRV, cargo-deny).

Review: 2 rounds, both approved.

- Round 1 (approved, minor findings fixed before round 2): a run that
  settled could be reported unsettled when its final extrapolation came
  close to `MAX_YEARS` (both drivers now keep the settled year); `finish`
  did not reset the comparisons as `apply` does (it does now); the unit
  tests did not pin `apply`'s cosine between 0.9 and 0.99 nor `finish`'s
  ratio bound (cases added); nits on three numbers' wording (aligned).
- Round 2 (approved): the coupled loop's kept year had no test (added,
  `a_loop_that_settled_is_not_undone_by_its_final_extrapolation`, which
  fails without it); a nit on the docs of the returned year
  (`Temperature::years`, `periodic_run`, `Coupled::sea_surface`, fixed).

Follow-ups: M4-30 (the cost) and M4-31 (the 8-hour planets), added with
the split.

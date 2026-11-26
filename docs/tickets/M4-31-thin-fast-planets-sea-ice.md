# M4-31 The thin, fast planets under sea ice

- Status: done
- Milestone: M4
- Depends on: M4-29
- Crates: kuniumi-sim (stages/climate: energy_balance; the tests of energy_balance and sea_surface; golden values in the tests of circulation, moisture, ocean, sea_surface and the Climate stage), kuniumi-cli (tests: golden values)
- Design: 気候モデル / 計算の流れ
- Decisions: D-22

## Goal

The planets of 8-hour days and 0.1 bar among the slow planets of M4-15
settle sooner, the one at obliquity 60° included, by a balance step that no
longer adds the sea ice that its shift would bring (the owner's decision
after the refinement: criterion 1 as below; the edge's retreat to M4-32).

## Scope

In (split from M4-29 with the owner, 2026-11-25; the prototype of M4-29,
patch and logs in the git-ignored `out/M4-29/prototype/`):
- On 10,000 cells (seed 1) with the extrapolation of M4-29: 45° 71 years
  (bound 80), 90° 45 (bound 50), 60° not settling within 100 years (its
  last change 0.14 K); before the sea ice of M4-11 11, 18 and 15 years
  in the prototype of M4-15, the bound 40.
- Diagnosis (M4-29): at 60° a sea frozen for 5 weeks a year above `T_f`,
  and so not held by the balance step, cycles with a period of 3 to 4
  years (its September mean by 0.12–0.21 K): its freeze-up week moves,
  and the step, weighing its drift by the memory of open water
  (`φ` = 0.90), overshoots, in a cycle the damping does not catch. Under
  0.1 bar the air over the ice (`C_air` = 1.02 × 10⁶ J m⁻² K⁻¹) forgets
  57 % of a perturbation in each sub-step. At 45° and 90° the ice retreats
  over decades from the warm start (at 45° the held cells fall from 3,330
  in year 4 to 1,134 in year 59), and a cell frozen on 1 January carries
  almost no heat in its start, so no shift of it speeds up the retreat.
- Measured in M4-29 without success: freeing the held cells or stepping
  them by their own memory (the short-year corners swing), dampings
  (halving on any reversal, doubling back after two years, halving where
  the pieces change), a per-cell Aitken extrapolation, a two-term vector
  extrapolation; holds by memory relative to open water (60° in 53 years,
  45° 81), where the air forgets 90 % (60° 53, 45° 97, Earth's sea
  surface 1.41 × 10⁻³ K from its state) or 75 % (60° 54, 45° 84), and
  those only for cells whose drift reversed (60° unsettled).

Out:
- The cost (M4-30).
- The retreat of the ice edge itself, a cell every two to three years
  (below, "Diagnosis"): M4-32 (the partial years).

## Implementation notes

The ticket was `draft`. A scratch test module inside `stages/climate` (not
committed; release, this machine; the patch, the probe and the logs in the
git-ignored `out/M4-31/probe/`) traced the three planets year by year, each
ocean cell in one of four classes by the coldest start of its sub-steps in
the year (open all year; in the ramp of the ice, `T_fz` to `T_m`; under
full ice but above `T_f`; held, below `T_f`), with maps of the classes
(`out/M4-31/probe/*/classes-*.png`), and measured variants of the balance
step and the warm start: the energy balance alone on 10,000 cells, seed 1
unless stated, `main` after M4-30.

### Diagnosis

- **The ice edge retreats from the warm start, a cell every two to three
  years, in the model's own years as with the step.** The warm start, the
  warmest annual-mean balance, gives each sea below freezing the albedo of
  ice the year round; in the seasonal model a sea that freezes in winter
  melts and lies open for about half the year (cell 7,185 at 90°: 26 of its
  48 sub-steps open) and absorbs much more. So the warm start puts the edge
  far towards the warm side: at 45° from about 25° of latitude to the poles
  (4,066 held seas in the first year), where the periodic state has it at
  about 55° (1,134 held); at 60° and 90° the frozen equatorial band is
  wider than its periodic state (4,219 and 3,371 held seas against 2,643
  and 2,737). The model's own years without the step take 163, 107 and
  73 years from the warm start (to the same held seas as the step's); the
  step 71, unsettled and 45.
- **A held sea opens only when its open neighbours have warmed, and the
  step cannot move it.** Under full ice a sea forgets its start (the air
  forgets 57 % in a sub-step), so its year is its neighbours'. Along a
  meridian (150° W; with A, below) the southern edge retreats from 34° S
  to 62° S in 31 years; each sea there warms for years before it opens
  (cell 8,840: its winter minimum 223, 226, 229, 235, 247 K in years 4 to
  8, 265 K in year 9, open from year 10), while the newly opened seas next
  to it approach their balance by a factor of only about 0.5 a year (cell
  8,840: 277.8, 280.5, 283.4, 284.7, 285.5 … 287.7 K at the start of years
  10 to 25), the step solving them with the held seas fixed. Near the final
  edge the opening slows down (cell 636 of the 45° planet, with A: its
  winter minimum stays near 214 K for 18 years and then creeps up to
  268 K over 30). The step's shift of a sea's whole cycle does not describe
  a sea that freezes over: its sunlit sub-steps in the ramp leave the ice
  under a shift of a fraction of a kelvin, the latent heat of their melt
  coming free, so that freeing the held seas (variants below) opened whole
  caps in one step, which the years then froze again.
- **The step adds ice that the years do not.** In the step's sunlight
  `S(T + δ)` a shift down moves an open sea's sub-steps into the ramp, as
  if the sea kept its small seasonal cycle of open water; a sea that
  freezes swings like land and melts in its summer. From an ice-free start
  the first step put 4,078 seas back under the ice (45°). At 60° the sea of
  M4-29 that freezes for a few weeks cycles because the step shifts it into
  and out of the ice; at 90° a sea briefly under full ice in March (cell
  2,608) alternates by ±0.003 K at its start, its March mean by 6 × 10⁻²
  falling to 6 × 10⁻⁴ K over 12 years.

### Variants measured

Years (the energy balance, 10,000 cells, seed 1; "—" not periodic within
100 years); seeds 2 and 3 for the three planets where measured:

| Variant | 45° | 60° | 90° | seeds 2, 3 (45°, 60°, 90°) |
| --- | --- | --- | --- | --- |
| `main` | 71 | — (0.14 K) | 45 | —, 50, 31; 95, 44, 58 |
| model's own years (no step) | 163 | 107 | 73 | |
| **A: the step adds no sea ice (below)** | **65** | **51** | **33** | **72, 49, 29; 86, 45, 28** |
| A + held seas following their neighbours in the step's operator, without their feedback, not shifted | 56 | 48 | 25 | corner 64 (10 bar, all seas frozen) diverges at every seed |
| A + those seas with their feedback | — (swings) | — | — | |
| held seas free, shifted in their warmest month (with or without A) | — (50–170 K swings) | — | — | |
| A + the hold from 255, 250, 245, 240, 230 K instead of `T_f` | 57, 50, **40**, 52, — | 50, 52, **39**, —, — | 35, 31, **32**, —, — | 245 K: 57, 43, —; 44, —, 27 |
| A + each sea's drift weighed by its own memory along its pieces | 67 | 53 | 30 | |
| no sea-ice feedback in the step at all (both ways) | 81 | 54 | 33 | 45°: 79; 74 |
| A + "partial years" (below), 3 a year | 40 (107 partial) | 26 (71) | 20 (47) | |
| the same, with variants of the above | 36–46 | 26 to — | 17–54 | |
| warm start ice-free | 73 | — | 46 | with A: —, —, 41 |
| warm start with the sea's ice from 5 K below its ramp (A, held seas following) | 47 | — | 25 | the 60° planet ends with 340 held seas instead of 2,643 |

- The warm start decides which of several stable periodic states a planet
  reaches: with less ice at the start the 60° planet ends without most of
  its frozen equatorial band, and from an ice-free start the 45° planet's
  ice advances as slowly as it retreats from the warm start and ends with
  less ice. A warm start closer to the seasonal state's ice would change
  the planets' climates, not only their years: rejected.
- Every variant that lets the step move the held seas, by their feedback
  or a lower threshold, swings or cycles somewhere; the threshold of
  245 K settles the three planets of seed 1 within 40 years but not 90° at
  seed 2 nor 60° at seed 3.
- **Partial years** (variant "A + partial years"): after each year's step,
  up to three years in which only the seas held in the year are solved, the
  other cells reset after each sub-step to their stepped cycles (the
  year's record plus the step's shift), each followed by the open cells'
  answer to the held seas' new annual means through the step's operator.
  They run the held seas' own years between the counted years, so the
  counted years fall, but the model still runs about as many years of the
  held seas (at 45° 40 counted and 107 partial years, the own years 163);
  in the prototype each partial year was a whole year (the run 2.4 times
  as long as `main`'s). An implementation that solves only the held seas
  needs a masked sub-step in both models (the sea surface's with its
  advection and the return of its upwelling) and would be a ticket of its
  own; at 45° the counted years still scatter around 40.
- **A** is the only change found that helps every slow planet measured
  and keeps every planet of the bounds tests settling (some of their
  short-year corners later, below): it settles 60° and brings 90° within
  40, but leaves 45° far from 40, the edge's retreat being the model's
  own.

### Plan (recommended; the owner's decision below)

**A. The step's sunlight adds no sea ice** (`EnergyBalance::
annual_absorbed_w_m2`, used by `balance_step` of both models). In
`S_i(T + δ)` the ice fraction of an ocean cell at sub-step `s` becomes
`min(f(T̄_is + δ_i), f(T̄_is))`, its fraction at the shifted mean
temperature but no more than at the year's own: a shift may melt the
sea's ice but not add to it, which the years do themselves. Land keeps its
snow both ways (its seasonal cycle has the same capacity at every
temperature, so its shift is its next year). `S` stays non-decreasing in
`δ` (constant for `δ ≤ 0` at an ocean cell, rising as the ice goes for
`δ > 0`), so the iteration stays the monotone one of Sattinger (1972), and
at a periodic state (`δ = 0`) nothing changes. No new constant.

**Tests** (reference values by hand):

- `the_step_adds_no_sea_ice`: `annual_absorbed_w_m2` on a hand world (an
  ocean cell and a land cell, the sub-steps' temperatures by hand): a
  shift down leaves the ocean cell's sunlight as unshifted and lowers the
  land cell's by the hand value; a shift up raises both by the hand
  values; `S` non-decreasing over a range of shifts.
- `slow_planets_reach_a_stable_periodic_state_with_little_heat_transport`:
  on 10,000 cells 45° within 80 years (65 measured), 60° within 60 (51;
  `assert_unsettled` no longer used), 90° within 40 (33), each stable
  under 30 years without the step; on the 2,000 cells of debug builds
  within 40 (23, 12, 24 measured).
- `slow_sea_surfaces_reach_a_stable_periodic_state`: the energy balance
  of 60° on 10,000 cells now settles, so the sea surface's own run is
  made: from its own warm start it takes 93 years (`main` 100, unsettled;
  its held seas fall from 4,709 to 2,249 over about 85 years): checked to
  settle within `MAX_YEARS` and stay stable, or left out with that reason
  (the owner's decision: left out, as 93 is near 100).
  Its other planets as now (Earth at 1,282 W/m² 5 years, 60° on 2,000
  cells 15).
- The other slow planets, Earth and the bounds tests as now:
  `…_at_twelve_hours` (37 years on 10,000 cells, 26 on 2,000),
  `…_near_a_bifurcation` (20 and 22; 25 and 20; Earth at 1,282 W/m² 5),
  `a_mountain_in_the_snow_ramp_settles` (corner 16 on the probe's
  worlds: 14, 17 and 12 years at seeds 1 to 3 on `main` and with A),
  `earth_stays_within_the_tolerance_of_its_periodic_state` (both models),
  `the_coupled_state_is_within_the_tolerance_of_its_fixed_point`
  (measured: Earth's energy balance of 10,000 cells 15 years, 3.7 ×
  10⁻⁵ K from its state to 10⁻⁶ K, `main` 3.5 × 10⁻⁵; 40,000 cells:
  the energy balance 13 years and 1.77 × 10⁻⁴ K, the sea surface 16
  and 1.05 × 10⁻⁴ K, the coupled loop 18 and 9.28 × 10⁻⁵ K from the loop
  to 10⁻⁵ K; M4-30: the same years, 1.82 × 10⁻⁴, 1.05 × 10⁻⁴ and
  8.98 × 10⁻⁵ K), the bounds tests and the CLI's warnings test. Earth and the
  128 corners (1,000 cells, seeds 1 to 3): every energy balance and
  coupled loop settles, as on `main`; the years summed 2,287 and 4,285
  (`main` 2,247 and 4,204), the most at corners 48–51 (90-day years,
  8 h, 0.1 bar: corner 48's energy balance 14 → 24 years at seed 1, the
  coupled loops of 49 and 51 relaxed, 14 → 32).
- The golden values recorded again after the maps are viewed
  (world-breaking: every planet whose step would add sea ice, Earth among
  them, within the solvers' tolerance of its periodic state).

**Documents**: `energy_balance`'s "The periodic state" (a paragraph on the
step's sea ice, the diagnosis of the edge's retreat, the limit that
remains with the measured years), the slow-planet tests' comments,
`docs/design-ja.md` (計算の流れ: the step adds no sea ice; the 8-hour
planets' years), `CHANGELOG.md` (Changed, World-breaking).

**Size**: about 300 lines (code about 20, tests about 80, measured
numbers and documents the rest).

### Decision (the owner)

No variant met criterion 1 of the draft (every planet within 40 years).
The owner chose (2026-11-26) the recommended plan: A alone, with criterion
1 changed to 45° within 80 years, 60° within 60 and 90° within 40 on
10,000 cells; the sea surface's own run of 60° on 10,000 cells (93 years
from its own warm start) left out of its test with that reason; and a new
draft ticket for the edge's retreat, M4-32 (the partial years). The
alternatives were A and the partial years in this ticket (split, about
800 lines in both models), and closing the ticket with the diagnosis and
the present limits.

## Acceptance criteria

- [x] 8 h at 0.1 bar on 10,000 cells, seed 1: 45° within 80 years, 60°
      within 60 and 90° within 40, each stable under 30 years without
      the step; within 40 on the 2,000 cells of debug builds.
- [x] The balance step adds no sea ice by its shift
      (`the_step_adds_no_sea_ice`, hand values), its sunlight
      non-decreasing in the shift.
- [x] Earth's periodic states and the other slow planets within the bounds
      of M4-29 (Earth's energy balance and sea surface within 3 × 10⁻⁴ K,
      the coupled loop within 10⁻³ K; 12 h within 40 years, 24 h within
      30, corner 16 within 20, Earth at 1,282 W/m² within 25); the bounds
      tests pass, every list of planets that do not settle as on `main`.
- [x] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim energy_balance
cargo test --release -p kuniumi-sim sea_surface
cargo test --release -p kuniumi-sim coupling
```

The slow-planet and bounds tests; the maps of the three planets' classes
(`out/M4-31/`) and of the CLI's Earth (10,000 cells, seed 1) on `main` and
here.

## Result

Implemented as planned (A, the owner's decision): in
`EnergyBalance::annual_absorbed_w_m2` the ice fraction of an ocean cell at
each sub-step is `min(f(T̄ + δ), f(T̄))`; the module documentation's "The
step's sea ice" and the limit of the 8-hour planets; the slow-planet tests'
bounds; the sea surface's own run of 60° on 10,000 cells left out of its
test; `docs/design-ja.md` (計算の流れ); follow-up M4-32 (the partial years).
The code is the prototype's variant A (`out/M4-31/probe/m4_31_proto.patch`,
`P_FEEDBACK=1`), whose measurements below therefore hold for it.
Deviations: none in the code; `assert_unsettled`, no longer used, removed.

Evidence (release, this machine, unless stated; logs in the git-ignored
`out/M4-31/`):

- Criterion 1: `slow_planets_reach_a_stable_periodic_state_with_little_heat_transport`
  on 10,000 cells 45° 65 years (bound 80), 60° 51 (bound 60; not periodic
  within 100 on `main`), 90° 33 (bound 40); 30 years without the step move
  them by 8.9 × 10⁻⁴, 8.9 × 10⁻⁵ and 4.2 × 10⁻⁵ K, the last change
  2.3 × 10⁻⁷, 7.6 × 10⁻⁹ and 1.6 × 10⁻⁸ K. On the 2,000 cells of debug
  builds 23, 12 and 24 years (bound 40).
- Criterion 2: `the_step_adds_no_sea_ice` (hand values on the octahedron:
  a land cell and seas open, in the ramp and under full ice, shifted both
  ways; `S` non-decreasing over shifts from −3 to +3 K) passes; before the
  change it failed on the open sea shifted down (257.36 W/m² against the
  hand value 294.80). `the_step_takes_its_sunlight_at_the_sub_steps_mean_temperatures`
  (a positive shift) unchanged.
- Criterion 3: Earth on 40,000 cells (release):
  `earth_stays_within_the_tolerance_of_its_periodic_state` of the energy
  balance 1.77 × 10⁻⁴ K (13 years; `main` 1.82 × 10⁻⁴ K) and of the sea
  surface 1.05 × 10⁻⁴ K (16 years; `main` the same), bound 3 × 10⁻⁴ K;
  `the_coupled_state_is_within_the_tolerance_of_its_fixed_point`
  9.28 × 10⁻⁵ K (18 years; `main` 8.98 × 10⁻⁵ K), bound 10⁻³ K. On 10,000
  cells (debug builds) 3.72 × 10⁻⁵ K (15 years; `main` 3.47 × 10⁻⁵ K),
  2.82 × 10⁻⁴ K (15 years; `main` 2.94 × 10⁻⁴ K) and 6.67 × 10⁻⁵ K (19
  years; `main` 6.87 × 10⁻⁵ K). The other slow planets (10,000 cells):
  12 h at 0.3 bar and 60° 37 years (bound 40), 24 h at 0.5 atm and 90° 20
  and 22 (bound 30), Earth at 1,282 W/m² 5 (bound 25), corner 16 12
  (bound 20), as on `main`; on 2,000 cells (debug builds) 26, 25 and 20, Earth at
  1,282 W/m² 5, corner 16 12. The sea
  surface's slow test: Earth at 1,282 W/m² 5 years, 60° on 2,000 cells
  15; the 10,000-cell 60° energy balance settles (51 years) and its sea
  surface's own run (93 years in the prototype) is left out. The bounds
  tests pass (every list of planets that do not settle as on `main`) and
  the CLI's warnings test passes. Earth and the 128 corners at seeds 1 to 3
  (1,000 cells; the prototype's tool, the same code): every energy balance
  and coupled loop settles, as on `main`, in 2,287 and 4,285 years summed
  (`main` 2,247 and 4,204), the most at corners 48–51 (corner 48's energy
  balance 14, 10 and 12 → 24, 22 and 22 years at seeds 1 to 3; the coupled
  loops of 49 and 51, never relaxed on `main`, relaxed from year 5 at
  seeds 1 and 3: 14 and 13 → 32 and 38, 13 and 13 → 32 and 32; at seed 3,
  the bounds tests', the bounds tests still pass). The coupled loop of the
  60° planet on 10,000 cells (the Climate stage's; from the sea surface's
  warm start under the circulation of the energy balance's state): 61
  years, unrelaxed (measured in review).
- Images: the classes of the seas in the periodic states of the three
  planets on `main` and here (`out/M4-31/maps/{main,branch}-{45,60,90}-classes.png`):
  the same caps at 45° (poleward of about 55°) and frozen equatorial bands
  at 60° and 90°, the same counts at 45° (5,896 seas open all year, 3 in
  the ramp, 56 under full ice above `T_f`, 1,134 held) and 60° (4,424, 1,
  21, 2,643); at 90° 4,328 open and 24 under full ice where `main` had
  4,329 and 23, the state of the model's own years: sea 7,241 (27° S) is
  briefly frozen here, its annual mean 2.1 K lower, 174 cells lower by
  more than 0.01 K; the annual means at 45° within 1.4 × 10⁻⁴ K of
  `main`'s and at 60° (unsettled on `main`) within 0.018 K. The CLI's
  Earth (10,000 cells, seed 1; `out/M4-31/maps/temperature_*`): the July
  and January surface temperatures the same to the eye; their differences
  smooth, at most 7.3 × 10⁻⁶ K (July, cooler over the southern frozen
  sea), a dipole of ±3.5 × 10⁻⁶ K over the northern frozen sea in January;
  precipitation within 8 × 10⁻⁷ relative, winds within 1.1 × 10⁻⁶ m/s,
  currents within 4 × 10⁻⁹ m/s; the 16 fields of the other stages bit for
  bit. Golden values recorded again (world-breaking).
- Criterion 4: `mise run ci` passes (fmt, clippy, doc, web-check, the
  tests in debug and release, MSRV 1.85.0, cargo-deny).

Review: 1 round, approved. The reviewer ran `mise run ci` and the
evidence again (the slow planets, Earth's distances, the hand values of
`the_step_adds_no_sea_ice` against `main`'s code and four mutations of the
cap, the CLI's Earth on `main` and here). Its findings, all fixed before
landing: the documentation said that the Climate stage starts the sea
surface from the energy balance's state, while the coupled loop starts it
from its warm start (corrected, with the reviewer's measurement of the 60°
planet's coupled loop, 61 years unrelaxed; minor); "harms none" overstated
A, some short-year corners settling later (the corners 48–51 at seeds 1 to
3 recorded in the module documentation, the CHANGELOG and here; minor); in
`docs/design-ja.md` "first" for "first since the sea ice" and the coupled
loop's 9.3 × 10⁻⁵ K (nit); the ticket's Crates line (nit).

Follow-ups: M4-32 (the retreat of the ice edge: partial years of the
frozen seas), added with the owner's decision.

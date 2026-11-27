# M4-34 The cost of the partial years where the frozen seas are strongly coupled

- Status: done
- Milestone: M4
- Depends on: M4-32, M4-33
- Crates: kuniumi-sim (stages/climate: energy_balance, coupling; the documentation of sea_surface and the Climate stage; the tests of energy_balance; golden values in the tests of energy_balance, circulation, ocean, sea_surface, moisture and the Climate stage), kuniumi-cli (tests: golden values)
- Design: 気候モデル / 計算の流れ
- Decisions: D-22

## Goal

The partial years of M4-32 and M4-33 stop once their changes have become a
slow mode along one direction (the frozen seas and the open sea around them
answering each other), taking the partial years left along it at once, and
a refused final extrapolation is tried again only where it could still move
the state by the tolerance: Earth's energy balance and coupled loop run
about half the partial years in the same years, snowball planets about a
third, and the thin, fast planets keep their years.

## Scope

In (found in M4-32, review round 1; the cost left by M4-33):
- Where the frozen seas are strongly coupled to the cells around them
  (Earth's polar seas, a snowball), a partial year's change falls by only
  0.93 to 0.99 from the one before, so most counted years run all
  `PARTIAL_YEARS`. Measured in M4-32 (release, this machine): Earth's
  energy balance on 40,000 cells 32.1 → 46.0 s in the same 13 years, on
  10,000 7.7 → 8.9 s in 13 instead of 15; Earth at 1,282 W/m² (a snowball,
  7,089 frozen seas of 10,000) 2.2 → 12.4 s, 7 years instead of 5. In M4-33
  (the Climate stage, the coupled loop in brackets): Earth on 40,000 cells
  110.5 → 127.0 s (58.4 → 76.3 s, 18 → 15 years), on 10,000 23.0 → 24.4 s
  (13.3 → 14.7 s, 19 → 14 years); 8-hour days at 0.1 bar and 60° on 10,000
  cells 57.1 → 74.8 s (42.2 → 59.9 s, 62 → 59 years); Earth at 1,282 W/m²
  16.6 → 28.2 s (3.2 → 14.8 s, 5 → 7 years) (the owner's decision in
  M4-33: the added cost left to this ticket).
- This ticket (refined below): the slow mode's stop and the step along it
  in `run_partial_years` (both models), the second try of the final
  extrapolation only above `tolerance × (1 − EXTRAPOLATION_RATIO) /
  EXTRAPOLATION_RATIO` (both drivers), documents.

Out:
- The coupled loop's own slowness on the thin, fast planets (M4-32, "The
  coupled loop"; M4-33).
- Fewer counted years for Earth: its slow mode in the counted years (the
  frozen seas and the open sea around them, 0.5–0.6 a year) is the
  extrapolation's (M4-29), not the partial years'.
- A cheaper partial year (the profile below, "Cost of a partial year").

## Implementation notes

The ticket was `draft`. A prototype (release, this machine; not
committed: the patch, the probe module, the scripts and the logs in the
git-ignored `out/M4-34/probe/`, `README.txt` there says how to apply them)
put test-only switches into `run_partial_years`, `periodic_run`,
`coupled_run` and the sea surface's `Seasons::partial_years`, on `main`
after M4-33. "main" below is `main` (M4-33); "before M4-32" is the same
tree with no partial years and one try of the final extrapolation (`main`
before M4-32 bit for bit, M4-32's Result); "before M4-33" with the sea
surface's partial years off.

### What the partial years do where the frozen seas are strongly coupled

Traced per partial year (the largest change of a frozen sea's annual mean,
the ratio `λ = ⟨Δ_p, Δ_{p−1}⟩ / ⟨Δ_{p−1}, Δ_{p−1}⟩` and the cosine of two
successive changes over the frozen seas):

- **Two phases.** Earth (10,000 cells, the first counted year, 1,600
  frozen seas): 2.47, 0.47, 0.43, 0.39, 0.36 … 0.27 K; ratios 0.15, 1.08,
  0.94, 0.96 … 0.96; cosines 0.887, 0.991, 0.9995 … 0.9999. One to three
  partial years in which the frozen seas forget their start under their
  stepped boundary (ratio 0.1–0.4), then a slow mode, parallel to within
  10⁻⁴ and falling by 0.94–0.99: the frozen seas and the open sea around
  them answering each other across a diffusion much stronger than the
  emission. The same on 40,000 cells (ratios 0.95–0.986) and on the
  snowball (0.92–0.93, cosine 0.9995). On the thin planets the changes move
  the ice edge: 4–8 K a partial year in the first counted years, cosines
  0.36–0.98, rarely above 0.999.
- **The slow mode's limit is not the periodic state.** Run towards it (up
  to 150 partial years a counted year, falling by 0.96–0.999 each), Earth's
  partial years move the frozen seas so far from the model's own years that
  each counted year moves them back: the counted years change by 25–26 K
  for five years and still by 5.3 K after forty, and do not settle in 59
  (10,000 cells; `main` 13 years). The others' answer
  through the annual operator `B a + D L` leaves out their seasons and
  their ice–albedo feedback, and the near-singular coupling amplifies that
  error into the limit. The cap of 10 had kept the damage small. So
  converging the rounds faster is no answer:
  - Aitken's extrapolation to the limit within the partial years (cosine
    ≥ 0.99, ratio ≤ 0.99, steady within 0.05): Earth's energy balance on
    10,000 cells 13 → 22 years.
  - An overlap of the open cells next to the frozen seas (the draft's
    overlapping Schwarz): 3, 6 and 10 rings of neighbours (the first
    counted year's 1,600 frozen seas becoming 2,638, 3,644 and 4,939 cells,
    a partial year's cost growing with them) take the slow ratio from
    0.97–0.98 to 0.946–0.949 (6 rings); Earth 14, 14 and 11 years (`main`
    13) in 72, 65 and 52 partial years (61): the diffusion length `√(D/B)`
    is about 15 cells on 10,000 cells and 30 on 40,000.
- **Stopping the rounds** (the draft's other candidate): on the largest
  change's ratio (stop where it exceeds 0.5, 0.8, 0.9 of the one before)
  the thin planets lose most of their gain (45°, 60°, 90°: 36, 28, 17 years
  at 0.5; 31, 19, 14 at 0.9; `main` 20, 17, 16), their edge's changes
  falling slowly too but not along one direction; at a fraction of the
  counted year's change (0.1–0.3) 21–25, 23–24, 17–19. Stopping at the slow
  mode alone (cosine ≥ 0.99, ratio ≥ 0.9; "D" below) keeps the thin planets
  and halves Earth's partial years, but on 40,000 cells Earth's energy
  balance goes back to its years before M4-32 (seeds 1–3: 15, 15, 14 years;
  before M4-32 13, 16, 14; `main` 13, 13, 11): on 40,000 cells the slow
  mode's first steps do help the counted years, before its limit matters.
- **Cost of a partial year** (Earth, 40,000 cells, `main`, its 72 partial
  years): 16.4 s of the energy balance's 45.9 s, 0.23 s each: the 48
  frozen sub-steps 13.8 s (1.62 Newton iterations a sub-step), the others'
  answers 2.6 s (36 ms each), the frozen hierarchy and `without_held`
  0.07 s. A partial year costs about 9 % of a counted year (2.4 s before
  M4-32) for 14–17 % of the cells.

### The plan

1. **The slow mode** (`run_partial_years`, both models). After partial
   year `p ≥ 2` of a counted year, with `Δ_p` the change of the frozen
   seas' annual means (one per frozen sea, in their order, as now) and
   `Δ_{p−1}` the one before: the cosine `c = ⟨Δ_p, Δ_{p−1}⟩ / (‖Δ_p‖
   ‖Δ_{p−1}‖)` and the ratio `λ = ⟨Δ_p, Δ_{p−1}⟩ / ⟨Δ_{p−1}, Δ_{p−1}⟩` (the
   plain inner product over the frozen seas in order, as the
   extrapolation's `compare`; none where a change is 0). Where the largest
   `|Δ_p|` is above `PERIODIC_TOLERANCE_K` (else the rounds stop at the
   tolerance, as now), `c ≥ PARTIAL_YEARS_COSINE` = 0.999 and `λ ≥
   PARTIAL_YEARS_RATIO` = 0.9:
   - the `K = PARTIAL_YEARS − p` partial years left are taken at once
     along `Δ_p`, as if each changed the state by `min(λ, 1)` times the one
     before: the frozen seas' cycle (each of its 49 values) moves on by
     `F (cycle_p − cycle_{p−1})` and the others' shift by `F a_p`, with
     `a_p` the partial year's answer and `F = Σ_{k=1}^{K} min(λ, 1)^k`
     (0 where `K` = 0);
   - the partial years stop.
   The answer stays linear in the change (`a_p = G Δ_p`), so the others'
   whole shift still closes their balance against the frozen seas' whole
   change (the test of M4-32); at a periodic state the first partial year's
   change is within the tolerance and nothing changes (`partial_years_keep_a_periodic_state`).
   `PARTIAL_YEARS_COSINE` and `PARTIAL_YEARS_RATIO` are `pub` constants of
   `energy_balance`. Why 0.999: at 0.99 the step along the mode took the
   thin planets' own sea surface (8 h, 0.1 bar, 60°, 10,000 cells, from its
   warm start) from 33 to 81 years, their edge's changes being parallel to
   within 0.99 at times; at 0.999 only the strongly coupled linear mode
   qualifies (Earth's cosines 0.9995–0.9999), and the thin planets run as
   on `main`.
2. **The final extrapolation's second try** (`periodic_run`,
   `coupled_run`): a refused final extrapolation is tried again (M4-32)
   only where the year's change exceeds `tolerance_k × (1 −
   EXTRAPOLATION_RATIO) / EXTRAPOLATION_RATIO` (the tolerance / 9): an
   extrapolation the run accepts (a ratio of at most `EXTRAPOLATION_RATIO`)
   moves the start by at most 9 times the start's change, about the year's
   change near the periodic state, so it could hardly move a monthly mean
   by more than the tolerance, and the refused year is returned, as with
   one try.
   The snowball's runs settle at changes of 10⁻⁴ K or less, below it (with
   Dr below: its fifth year at 1.03 × 10⁻⁴ K, returned, where the second
   try ran a sixth).

No new parameter of the planet, no change to the sub-steps or the step.
World-breaking: every world whose partial years reach the slow mode (Earth
among them) or whose refused final extrapolation was retried below the
tolerance / 9.

### Measured (the prototype)

Release, this machine. Years and partial years from runs in parallel
(deterministic); times one run at a time, seed 1. "Jc" is the plan; "D" the
slow mode's stop alone (cosine ≥ 0.99, no step along it), "Dr" with the
retry rule; "before M4-32" and "before M4-33" as above. The times of Jc
were measured with the step along the mode at a cosine of 0.99, whose runs
of these two planets are Jc's (the same years, partial years and changes,
energy balance and coupled loop).

The energy balance, years (partial years) at seeds 1, 2, 3:

| Planet | before M4-32 | `main` | Dr | **Jc** |
| --- | --- | --- | --- | --- |
| Earth, 10,000 cells | 15, 17, 16 | 13, 14, 12 (61, 71, 59) | 13, 14, 13 (33, 35, 33) | **13, 14, 13 (31, 36, 36)** |
| Earth, 40,000 cells | 13, 16, 14 | 13, 13, 11 (72, 72, 74) | 15, 15, 14 (40, 37, 33) | **13, 14, 11 (36, 36, 32)** |
| Earth at 1,282 W/m², 10,000 cells | 5, 5, 5 | 7, 7, 7 (34 each) | 5, 5, 5 (9 each) | **7, 6, 6 (13, 12, 12)** |
| 8 h, 0.1 bar, 45°, 10,000 cells | 65, 72, 86 | 20, 17, 23 | 19, 17, 24 | **20, 17, 23** |
| the same, 60° | 51, 49, 45 | 17, 15, 23 | 17, 15, 23 | **17, 15, 23** |
| the same, 90° | 33, 29, 28 | 16, 12, 17 | 14, 12, 17 | **16, 12, 17** |

The sea surface of 8 h, 0.1 bar and 60° (10,000 cells, its own warm start;
`slow_sea_surfaces_reach_a_stable_periodic_state`): `main` 33, 19, 28
years; Dr 23, 19, 29; **Jc 35, 19, 28**; the step along the mode at a
cosine of 0.99 81 (seed 1). The coupled loop (the Climate stage's, from
each variant's energy balance), years at seeds 1, 2, 3:

| Planet | before M4-33 | `main` | Dr | **Jc** |
| --- | --- | --- | --- | --- |
| Earth, 10,000 cells | 19, 19, 21 | 14, 18, 22 (relaxed from 11) | 17, 17, 18 | **15, 18, 22 (relaxed from 11)** |
| Earth, 40,000 cells | 18, 20, 17 | 15, 17, 16 (89, 87, 85) | 17, 18, 17 (43, 45, 42) | **16, 16, 15 (43, 45, 42)** |
| Earth at 1,282 W/m², 10,000 cells | 5 | 7 (34) | 6 (10) | **7 (13)** |

Times (one run at a time, seed 1; s):

| | before M4-32 | before M4-33 | `main` | Dr | **Jc** |
| --- | --- | --- | --- | --- | --- |
| Energy balance, Earth, 40,000 cells | 31.7 (13 years) | 46.1 | 46.1 (13) | 43.1 (15) | **37.6 (13)** |
| Energy balance, Earth at 1,282 W/m², 10,000 cells | 2.2 (5) | 12.6 | 12.6 (7) | 4.6 (5) | **6.6 (7)** |
| Climate stage, Earth, 40,000 cells | 93.5 | 107.5 | 126.6 | 114.2 | **105.6** |
| Climate stage, Earth at 1,282 W/m², 10,000 cells | 6.3 | 16.5 | 29.7 | 12.2 | **15.8** |

Earth's periodic states with Jc (seed 1): the energy balance 5.13 × 10⁻⁵ K
from its state run to 10⁻⁶ K on 40,000 cells (`main` 3.16 × 10⁻⁵ K) and
2.77 × 10⁻⁵ K on 10,000 (1.25 × 10⁻⁵ K), bound 3 × 10⁻⁴ K; its sea surface
4.10 × 10⁻⁵ K on 40,000 cells (3.39 × 10⁻⁵ K), bound 3 × 10⁻⁴ K; its
coupled loop 2.28 × 10⁻⁴ K from the loop run on to 10⁻⁵ K (5.81 × 10⁻⁴ K),
bound 10⁻³ K. The thin planets' energy balances with Jc run as on `main`
(the same years, partial years and last changes) at every seed but 45° at
seed 3 (23 years both, 172 partial years instead of 175); the sea surface
of 60°, 35 years, stable (30 years without the step move it by
9.2 × 10⁻⁵ K, the last change 7.9 × 10⁻⁸ K). The bounds tests of `lib.rs`
pass with Jc (both, 1,000 cells, every list as on `main`).

**The draft's criteria.** Its first criterion (Earth's energy balance on
40,000 cells and the snowball's within their times before M4-32, 31.7 and
2.2 s) is not reachable while the partial years run there at all: on Earth
of 40,000 cells, seed 1, they save no counted year (13 before M4-32, 13 on
`main`, 13 with Jc) and each costs 9 % of one; on the snowball each costs
about two thirds of a counted year and they save none (5 years before
M4-32).
No rule measured that keeps the thin planets turns them off there (the
first partial year's change against the counted year's is 0.12–0.43 on
Earth, 0.03–0.08 on the snowball and 0.23–3 on the thin planets; the
coupling number `√(D/B)` in cells depends on the grid). The criteria below
are the plan's, measured above; the question to the owner is at the end.

### Tests (reference values independent of the code under test)

- `partial_years_run_the_frozen_seas_and_the_others_answer` (energy
  balance; M4-32): its hand loop (Earth's 2,000 cells, a year from the warm
  start) with the slow mode by hand: the cosine and ratio of each two
  changes from their own sums, the stop and `F` from `λ` and the partial
  years left; `run_partial_years`' next start bit for bit, the others'
  balance closed against the frozen seas' whole change as before, and the
  slow mode reached before `PARTIAL_YEARS` (in the prototype: the fifth
  partial year, cosine 0.9990, ratio 0.977, `F` = 4.7).
- `the_slow_mode_takes_the_partial_years_left` (new, a unit test of the
  helper that returns `F`): parallel changes at ratios 0.95 and 1.05 give
  `Σ_{k=1}^{K} λ^k` and `K` by hand; a cosine of 0.998, a ratio of 0.85 or
  a zero change give none.
- `a_small_refused_change_is_not_tried_again` (new): the turning model of
  `the_final_extrapolation_is_tried_again` with a factor of 0.01 a year
  (its first settled year's change below the tolerance / 9, by hand) returns
  that year; `the_final_extrapolation_is_tried_again` (factor 0.5) as it is.
- The sea surface's own partial years by hand
  (`the_months_record_the_starts_of_their_sub_steps`) and its other tests as
  they are; `without_currents_it_is_the_energy_balance` within its bound.
- The slow-planet tests, Earth's tests and the bounds tests within their
  bounds as they are (every list of the bounds tests as on `main`).
- The golden values recorded again after the maps are viewed (the CLI's
  Earth, 10,000 cells, seed 1, on `main` and here).

**Documents**: `energy_balance` ("The partial years": the slow mode, its
limit and the step along it; "The extrapolation": the second try's
threshold; "Limitations": the cost), `sea_surface` ("The periodic state":
the measurements), `coupling` ("The loop", step 4), the Climate stage's
"Cost", `docs/design-ja.md` (計算の流れ), `CHANGELOG.md` (Changed,
World-breaking).

**Size**: code about 80 lines (the slow mode and its helper 50, the
threshold of the second try 10 in each driver), tests about 150, documents
and measured numbers about 150.

### Question to the owner

The draft's criteria 1 and 2 ask for the times before M4-32 and M4-33; the
plan (Jc) meets those of the Climate stage (Earth on 40,000 cells 105.6 s
against 107.5 s before M4-33, the snowball 15.8 against 16.5 s) but not
those of the energy balance (37.6 s against 31.7 s before M4-32; 6.6 s
against 2.2 s), and Earth's coupled loop at seed 1 takes 16 years instead
of 15 (at seeds 1–3 47 instead of 48). Options:

1. **The plan (Jc)** with the criteria below (recommended).
2. **The stop alone (Dr)**: no step along the mode; simpler, the snowball
   at its years before M4-32 (energy balance 4.6 s, Climate stage
   12.2 s), but Earth on 40,000 cells back at its years before M4-32 and
   the Climate stage 114.2 s (above 107.5 s).
3. Leave the partial years as they are and close the ticket with these
   findings.

### Decision (the owner)

The owner approved the plan Jc with the criteria below (2026-11-27): the
slow mode's stop and the step along it (`PARTIAL_YEARS_COSINE` = 0.999,
`PARTIAL_YEARS_RATIO` = 0.9), the second try of the final extrapolation
only above `tolerance × (1 − EXTRAPOLATION_RATIO) / EXTRAPOLATION_RATIO`,
world-breaking.

## Acceptance criteria

- [x] The slow mode: `partial_years_run_the_frozen_seas_and_the_others_answer`
      (its hand loop with the slow mode, bit for bit, reached before
      `PARTIAL_YEARS`) and `the_slow_mode_takes_the_partial_years_left`
      pass; `partial_years_keep_a_periodic_state` and the sea surface's
      tests of its partial years pass as they are.
- [x] The second try: `a_small_refused_change_is_not_tried_again` and
      `the_final_extrapolation_is_tried_again` pass.
- [x] The thin planets: 8 h at 0.1 bar, 45°, 60° and 90° on 10,000 cells
      within 40 years in the energy balance (seed 1; at seeds 1–3 in no
      more years summed than on `main`: 60, 55 and 45), and the sea surface
      of 60° within 40, each stable as its test asks; Earth's periodic
      states (the energy balance and the sea surface within 3 × 10⁻⁴ K, the
      coupled loop within 10⁻³ K) and the bounds tests (every list as on
      `main`) within their bounds.
- [x] The cost (release, this machine, one run at a time, seed 1): Earth's
      energy balance on 40,000 cells in no more years than on `main` (13)
      and at most 0.85 of its time (46.1 s); Earth at 1,282 W/m² on 10,000
      cells in no more years than on `main` (7) and at most 0.6 of its time
      (12.6 s); the Climate stage of both within its time before M4-33
      (107.5 and 16.5 s, measured again with this ticket); the partial
      years of Earth's energy balance at seeds 1–3 at most 0.6 of `main`'s
      (on 10,000 cells 191, on 40,000 218), in at most one more year summed
      (39 and 37).
- [x] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim energy_balance
cargo test --release -p kuniumi-sim sea_surface
cargo test --release -p kuniumi-sim coupling
cargo test --release -p kuniumi-sim tests::the_bounds
```

Timing of the energy balance and of `stages::climate::climate` (one run at
a time) on `main` and here; the years and partial years at seeds 1–3 (the
probe of `out/M4-34/probe/`); the maps of the CLI's Earth (10,000 cells,
seed 1) on `main` and here.

## Result

Implemented as planned and approved: `slow_mode` (the cosine and ratio of
two successive changes of the frozen seas' annual means, through the
extrapolation's `compare`, and the factor `F`), its use in
`run_partial_years` (both models: the frozen seas' cycle moved on by `F`
times its change, the others' shift by `F` times the answer, the partial
years stopped), the constants `PARTIAL_YEARS_COSINE` = 0.999 and
`PARTIAL_YEARS_RATIO` = 0.9, and `worth_another_try` (the second try of a
refused final extrapolation only above `tolerance × (1 −
EXTRAPOLATION_RATIO) / EXTRAPOLATION_RATIO`) in `periodic_run` and
`coupled_run`. Where no slow mode is found the partial years run as on
`main` bit for bit (the others' shift `+= 1 × a`). No deviation from the
plan: the implementation's runs are the prototype's (the same years,
partial years and last changes at every planet and seed below; the
reference runs to 10⁻⁶ K moved by a year or two, the prototype's retry
threshold having been 1.1 × 10⁻⁴ K instead of 1.11 × 10⁻⁴ K). Documents:
`energy_balance` ("The slow mode", the threshold of the second try in "The
extrapolation", "Limitations"), `sea_surface` ("The periodic state"),
`coupling` ("The loop", step 4; "Convergence"), the Climate stage's
"Cost", `docs/design-ja.md` (計算の流れ), `CHANGELOG.md` (Changed,
World-breaking).

Tests: `partial_years_run_the_frozen_seas_and_the_others_answer` (its hand
loop with the slow mode by hand), `the_slow_mode_takes_the_partial_years_left`
and `a_small_refused_change_is_not_tried_again` (new), and
`a_refused_final_extrapolation_is_worth_another_try_above_a_ninth` (new in
review round 1: the threshold at its boundary). The coupled loop takes the
threshold through the same helper, `worth_another_try`; no test of the
coupled loop refuses a final extrapolation below a ninth of the tolerance
(review round 1). Test first: against
a stub of `slow_mode` that found no slow mode and the second try as on
`main`, the three failed (10 partial years where the hand stops at 5;
year 5 returned where the hand returns 4; the unit test), and pass with
the implementation (`out/M4-34/testfirst.log`, `testafter.log`).

Evidence (release, this machine, unless stated; logs in the git-ignored
`out/M4-34/`; the years at seeds 1–3 from runs in parallel, which are
deterministic, the times one run at a time):

- Criterion 1 (the slow mode):
  `partial_years_run_the_frozen_seas_and_the_others_answer` (Earth's 2,000
  cells, a year from the warm start: 330 frozen seas, 5 partial years
  whose largest changes are 1.82, 0.55, 0.57, 0.55 and 0.55 K, the slow
  mode at the fifth, cosine 0.99903, ratio 0.977, `F` = 4.67; the frozen
  seas moved by up to 9.42 K; the next start the hand's bit for bit; the
  others' balance closed within 4.4 × 10⁻⁷ of the frozen seas' whole
  change), `the_slow_mode_takes_the_partial_years_left` (`F` at ratios
  0.95 and 1.05 by hand, none at a cosine of 0.998, a ratio of 0.85 or a
  zero change), `partial_years_keep_a_periodic_state` and the sea
  surface's tests of its partial years pass (debug and release, `mise run
  ci`).
- Criterion 2 (the second try): `a_refused_final_extrapolation_is_worth_another_try_above_a_ninth`
  (a ninth of the tolerance not above it, the next float up above it, a
  change of 0 never), `a_small_refused_change_is_not_tried_again`
  (the turning model at 0.01 a year: its first settled year 4 at
  8.56 × 10⁻⁵ K, below 1.11 × 10⁻⁴ K, returned; `main` returned year 5)
  and `the_final_extrapolation_is_tried_again` (first settled year 12 at
  6.02 × 10⁻⁴ K, year 13 returned, as on `main`) pass.
- Criterion 3 (the thin planets and the bounds): 8 h at 0.1 bar, 45°, 60°
  and 90° on 10,000 cells in 20, 17 and 16 years at seed 1, each stable
  (30 years without the step move them by 2.40 × 10⁻⁴, 5.30 × 10⁻⁵ and
  4.01 × 10⁻⁵ K, the last change 1.9 × 10⁻⁸, 1.8 × 10⁻⁹ and 2.7 × 10⁻⁹ K),
  at seeds 1–3 in 60, 55 and 45 years summed, as on `main`; the sea
  surface of 60° in 35 years (seeds 2 and 3: 19 and 28; `main` 33, 19 and
  28), stable (9.21 × 10⁻⁵ K, the last change 7.9 × 10⁻⁸ K). Earth's
  periodic states: the energy balance 5.17 × 10⁻⁵ K from its state run to
  10⁻⁶ K on 40,000 cells and 2.89 × 10⁻⁵ K on 10,000, its sea surface
  4.11 × 10⁻⁵ K on 40,000 cells (bound 3 × 10⁻⁴ K), its coupled loop
  2.28 × 10⁻⁴ K from the loop run on to 10⁻⁵ K (bound 10⁻³ K). The bounds
  tests of `lib.rs` pass, every list as on `main` (`mise run ci`).
- Criterion 4 (the cost), one run at a time, alternating with `main`:
  Earth's energy balance on 40,000 cells 37.63 and 37.66 s against 46.01
  and 45.94 s (0.82 of `main`'s, 13 years both); Earth at 1,282 W/m² on
  10,000 cells 6.71 and 6.63 s against 12.51 and 12.50 s (0.53, 7 years
  both); the Climate stage of Earth on 40,000 cells, five rounds against
  the stage before M4-33 (the sea surface's partial years off): 105.8,
  109.5, 107.3, 106.6 and 105.6 s (mean 107.0 s) against 106.5, 108.7,
  106.4, 110.2 and 109.9 s (mean 108.3 s), below it in four rounds of five
  (round 2 0.8 s above, within the machine's spread of about 2 %); of the
  snowball 15.7 and 15.4 s against 16.7 and 16.4 s; the coupled loops 16
  and 7 years (`main` 15 and 7; 47 years summed at seeds 1–3 on 40,000
  cells against 48). The partial years of Earth's energy balance at
  seeds 1–3: on 10,000 cells 31, 36 and 36 (103 against `main`'s 191, 0.54)
  in 13, 14 and 13 years (40 against 39), on 40,000 cells 36, 36 and 32
  (104 against 218, 0.48) in 13, 14 and 11 years (38 against 37).
- Images: the CLI's Earth (10,000 cells, seed 1; `out/M4-34/cli-main/`,
  `cli-branch/`): the July temperature maps the same (the warm band north
  of the equator, the cold southern winter and the cold mountain spots);
  the monthly temperatures within 1.3 × 10⁻⁴ K of `main`'s, the winds
  3.0 × 10⁻⁵ m/s, the currents 1.1 × 10⁻⁷ m/s and the monthly
  precipitation 1.7 × 10⁻⁵ relative (`out/M4-34/cli-diff.txt`), the 16
  other fields bit for bit. Golden values recorded again after these
  checks (world-breaking: the energy balance, the circulation smoothed and
  not, the currents, the sea surface, the moisture, the Climate stage's 30
  fields, the CLI's 30 climate fields).
- Criterion 5: `mise run ci` passes.

Review: 1 round, approved. The reviewer ran `mise run ci` and the evidence
again from its own builds of `main` and the branch (the thin planets, the
sea surface of 60°, Earth's distances, the coupled loops at seeds 1–3, the
times alternating with `main`: the energy balance on 40,000 cells 0.80 of
`main`'s, the snowball's 0.53, the Climate stage of Earth on 40,000 cells
106.1 s median against 107.5 s before M4-33, within the machine's noise of
the 107.5 s of the criterion; the CLI's world byte for byte the
implementer's). Its findings, one minor and two nits, fixed before landing:
no test failed with the coupled loop's threshold put back to `main`'s (a
unit test of `worth_another_try` at its boundary added, and the coupled
loop's coverage through that helper noted above); the bound "at most 9
times the change" stated as exact where the change of the start is only
about the year's change of its monthly means (the documents now say so);
and the `Crates:` line (fixed).

Follow-ups: none.

# M4-32 The retreat of the ice edge: partial years of the frozen seas

- Status: done
- Milestone: M4
- Depends on: M4-31
- Crates: kuniumi-sim (operators; stages/climate: energy_balance, coupling; the tests of energy_balance, sea_surface and coupling; golden values in the tests of circulation, moisture, ocean, sea_surface and the Climate stage), kuniumi-cli (tests: golden values)
- Design: 気候モデル / 計算の流れ
- Decisions: D-22

## Goal

The planets of 8-hour days and 0.1 bar of M4-15 (45°, 60° and 90°, 10,000
cells, seed 1) reach their periodic state within 40 years in the energy
balance, by running the frozen seas' own years between the counted years
at a fraction of a year's cost (the owner's split after the refinement:
the sea surface's partial years, M4-33).

## Scope

In (split from M4-31 with the owner, 2026-11-26; the prototype of M4-31,
patch, probe and logs in the git-ignored `out/M4-31/probe/`):
- Diagnosis (M4-31): from the warm start the ice edge of these planets
  retreats a cell every two to three years, in the model's own years too
  (163, 107 and 73 years without the step). A sea frozen over in winter
  forgets its start and opens only when its open neighbours have warmed;
  the balance step cannot move it (its shift of a whole cycle does not
  describe a sea that freezes over), and near the final edge the opening
  slows down. With M4-31 (the step adds no sea ice) 65, 51 and 33 years;
  the sea surface's own run of 60° on 10,000 cells 93 years from its own
  warm start (left out of its test).
- The prototype's "partial years": after each year's step, up to three
  years in which only the seas held in the year are solved, the other
  cells reset after each sub-step to their stepped cycles (the year's
  record plus the step's shift), each followed by the open cells' answer
  to the held seas' new annual means through the step's operator: 40, 26
  and 20 counted years (107, 71 and 47 partial years; with variants 36–46,
  26 to unsettled, 17–54). In the prototype each partial year was a whole
  year; the model still runs about as many years of the held seas as its
  own years.
- This ticket (refined below; narrowed with the owner, "Decision"): the
  energy balance's held sub-step (only the held seas solved, the other
  cells as Dirichlet values), the partial years in both drivers
  (`periodic_run`, `coupled_run`; a model without a held sub-step, the sea
  surface until M4-33, runs none), and the final extrapolation tried a
  second time where it is refused, which Earth's periodic states need with
  the partial years (below, "Earth").

Out:
- The sea surface's held sub-step, its partial years in its periodic state
  and in the coupled loop, and its 60° planet on 10,000 cells (M4-33).
- A warm start closer to the seasonal state's ice: it changes which
  periodic state the planets reach (M4-31, "Variants measured").
- Faster rounds where the held seas are strongly coupled to the open sea
  (Earth's polar seas, a snowball): their rounds fall by only 0.93–0.99 a
  partial year (below, "Cost").

## Implementation notes

The ticket was `draft`. A prototype (release, this machine; not committed:
the patch, the probe modules and the logs in the git-ignored
`out/M4-32/probe/`, `README.txt` there says how to apply them) implemented
the held sub-step of both models, the partial years in a copy of
`periodic_run` and, behind test-only switches, in `periodic_run` and
`coupled_run` themselves; `main` after M4-31.

### The partial years (the plan)

(Implemented with one deviation, the set of seas that run the partial
years and their start: Result, "Deviation: the frozen seas instead of the
held seas".)

After a year from `x` to `y` (K, sea level; its sub-steps' starts
`T_s`, `s` = 0…47, and `T_48 = y`), its balance step and the step's
damping, which give the next start `y + δ` (the held seas `H` of
`held_by_ice` at `δ = 0`), and before the extrapolation:

1. If no cell is held, nothing. Otherwise the other cells' **stepped
   cycle** is `c_j(s) = T_js + δ_j` (`s` = 0…48, the year's record shifted
   by the step).
2. A **partial year**: the 48 sub-steps of the year for the held seas
   alone, from their end of the year (or of the partial year before), the
   other cells at their stepped cycle. Each sub-step is the model's own
   backward-Euler step restricted to the held seas' rows (the **held
   sub-step**): the other cells' values at the sub-step's end, `c_j(s+1)`,
   enter as Dirichlet values (the diffusion `D w_ij h_ij c_j(s+1)` on the
   right-hand side, `h_ij` from the shares at the sub-step's start, the
   other cell's at `c_j(s)`), the Newton iteration on the pieces of the
   held seas as in `EnergyBalance::substep_from`, its guess the held seas'
   cycle of the partial year before (`x + (T'_{s+1} − T'_s)`, as
   `year_before`). The compact system of the `m` held seas is solved by
   the conjugate gradient method (energy balance) or BiCGSTAB (sea
   surface), preconditioned by a hierarchy of the held seas' rows of the
   sub-step's open matrix (`Multigrid::new` of the compact rows, once per
   counted year), each month's first matrix of its own on its aggregates
   (`Multigrid::with_prolongators_of`, as the months do since M4-30). The
   sea surface's held sub-step adds, as its sub-step does: the advection
   (the inflow from a non-held neighbour at its water temperature
   `θ(c_j(s+1))` on the right-hand side, the held seas' own inflow and
   outflow in the matrix, the frozen seas' water at `T_fz`), the upwelling
   and its return (`s_i Σ_k u_k (θ(T'_k) − T_fz)`: the other cells' part
   known, the held seas' part the rank-one term of
   `multigrid::bicgstab_rank_one`). With the other cells at the values the
   whole sub-step gives them, the held sub-step is the whole sub-step's
   system restricted to the held seas, so its solution is the whole
   sub-step's there (test below).
3. The held seas' change of annual mean `Δh_i` (the trapezoid of the 48
   sub-steps, the new cycle less the cycle before) and **the answer of the
   other cells**: `K_oo δ' = −K_oh Δh`, the annual operator of the model
   (`B a + D L`, the sea surface's `B a + D L + q + ū`) with the held seas
   held (`without_held`, the balance step's matrix), the steady response of
   the other cells' annual means to the held seas' new ones; `δ += δ'`, so
   that the next partial year sees the shifted cycle. Solved as the
   balance step's solves (CG or BiCGSTAB, preconditioned by the annual
   multigrid, to `BALANCE_SOLVER_TOLERANCE`).
4. Up to **`PARTIAL_YEARS` = 10** partial years, stopping after the first
   whose largest `|Δh|` is at most `PERIODIC_TOLERANCE_K`.
5. The next start: the held seas at the end of their last partial year,
   the others at `y + δ`.

At a periodic state the held seas' partial year is their year (`Δh` = 0
within the solves' tolerance) and the answer 0: the fixed point is kept.
A planet without held seas is run as before, bit for bit, but for the
final extrapolation's second try (below).

**The final extrapolation tried again.** Where the year that first settles
is refused its final extrapolation (the cosine of its change and the one
before below `FINAL_EXTRAPOLATION_COSINE`), the run no longer stops: the
year is kept as the settled year, its start is extrapolated as any other
year's (`Extrapolation::apply`), and the run goes on; the next year that
settles is tried again and returned whether or not it is extrapolated
(`FINAL_EXTRAPOLATION_TRIES` = 2); a run that does not settle again
returns the kept year (as after a final extrapolation). Both drivers.

**API sketch** (all `pub(crate)` but the constants):

- `energy_balance`: `pub const PARTIAL_YEARS: u32 = 10`,
  `pub const FINAL_EXTRAPOLATION_TRIES: u32 = 2`; `struct HeldSeas
  { cells: Vec<u32>, local: Vec<u32> }` (the compact numbering);
  `EnergyBalance::held_hierarchy(&HeldSeas) -> Multigrid`,
  `EnergyBalance::held_substep(month, &HeldSeas, &Multigrid, &mut
  Option<Multigrid>, values, (around_start, around_end), guess,
  insolation)`; `fn partial_years<S: Seasons>(model, annual, substeps,
  end, next, insolation) -> u32` (the partial years run);
  `Seasons` gains `held_hierarchy`, `held_substep` and `answer`
  (CG or BiCGSTAB).
- `sea_surface`: `SeaSurfaceModel::held_substep` and its `Seasons` methods.
- `operators`: `Laplacian::neighbors(i)` (the neighbours in the order of
  its weights).
- `periodic_run`, `coupled_run`: the partial years after the damping, the
  final extrapolation's second try.

### Measured (the prototype)

The energy balance, 10,000 cells, release; years at seeds 1, 2, 3 ("—" not
periodic within 100 years); Earth (seed 1) the distance of its periodic
state from the same model run to 10⁻⁶ K by `main`'s driver, in brackets
its years:

| Variant | 45° | 60° | 90° | Earth, 10,000 cells | Earth, 40,000 cells |
| --- | --- | --- | --- | --- | --- |
| `main` | 65, 72, 86 | 51, 49, 45 | 33, 29, 28 | 3.7 × 10⁻⁵ K (15) | 1.77 × 10⁻⁴ K (13) |
| ≤ 3 partial years | 38, 41, 45 | 29, 21, 27 | 21, 18, 19 | 1.22 × 10⁻³ K (11) | 4.78 × 10⁻⁴ K (11) |
| ≤ 5 | 38, 37, 36 | 24 | 17 | 8.8 × 10⁻⁴ K (12) | 3.42 × 10⁻⁴ K (11) |
| ≤ 10 | 34, 33, 33 | 22 | 17 | 1.8 × 10⁻⁵ K (12) | 8.28 × 10⁻⁴ K (12) |
| ≤ 3, the final extrapolation tried again | | | | 3.6 × 10⁻⁵ K (13) | 2.78 × 10⁻⁴ K (12) |
| ≤ 5, tried again | | | | 3.2 × 10⁻⁵ K (14) | 1.96 × 10⁻⁴ K (12) |
| **≤ 10, tried again (the plan)** | **35, 33, 34** | **22, 23, 23** | **18, 18, 23** | **9.7 × 10⁻⁶ K (13)** | **2.18 × 10⁻⁵ K (14)** |
| the plan, the rounds stopped where `|Δh|` falls by less than ×0.5 / 0.8 / 0.95 / 0.99 | 47, 42, 50 / 42, 41, 41 / 41, 37, 37 / 39, 38, 42 | 32, 25, 25 / 28, 24, 22 / 26, 24, 22 / —, 21, 24 | 20, 19, 21 / 23, 17, 17 / 23, 20, 16 / 23, 19, 16 | 4.3, 3.6 × 10⁻⁵ K (13; 0.5, 0.8) | 2.78, 2.78, 2.34, 1.92 × 10⁻⁴ K (12) |
| no answer of the other cells (≤ 3 / ≤ 10) | 56 / 55 | 42 / 37 | 25 / 25 | 2.5 × 10⁻⁵ K (15) | |
| the answer with the held seas following in the operator | diverges | | | diverges | |
| always 3 / 10 partial years | 38 / 36 | 27 / — | 24 / 21 | 8.0 × 10⁻⁴ / 1.0 × 10⁻⁵ K | |

- **The answer of the other cells is what makes the partial years work**:
  without it the held seas reach their periodic state under the year's
  stepped boundary but the edge does not move (55 years at 45°). With the
  held seas following in the operator too (the Schur complement of the
  held block of `B a + D L`) the open cells answer twice, and the partial
  years diverged on every planet.
- **Earth**: the end of a run is set by the final extrapolation of M4-29.
  With the partial years the run converges faster at first (10,000 cells:
  4.2 × 10⁻² K from its state in year 6 against 1.7 K), then at the same
  ratio of about 0.55–0.6 a year as `main` (its polar seas and the open sea
  around them); but its last two changes are less often parallel
  (cosine 0.85 at 10,000 cells with ≤ 3), the final extrapolation is
  refused, and the run stops at a change of 9.3 × 10⁻⁴ K 1.2 × 10⁻³ K from
  its state (the tests' bound 3 × 10⁻⁴ K). Tried a second time, a year
  later, it is accepted in every case measured. On `main` the second try
  changes Earth of 10,000 cells (16 years instead of 15, 2.2 × 10⁻⁵ K
  instead of 3.7 × 10⁻⁵ K) and leaves 40,000 cells as they are.
- **Stopping the rounds when they slow** (the ratio rows) leaves the thin
  planets of 45° above 40 years, and at 0.99 the 60° planet does not
  settle; always running the cap (no stop at the tolerance) leaves the
  60° planet unsettled at 10. Neither is planned.
- **The plan elsewhere** (≤ 10, tried again; energy balance): on 2,000
  cells 45°, 60° and 90° 19, 13 and 14 years (`main` 23, 12, 24); 12 h at
  0.3 bar and 60° 20 (37); 24 h at 0.5 atm and 90°, seed 2, 13 and 15 at
  1,370 and 1,375 W/m² (20, 22); Earth at 1,282 W/m² 7 (5); corner 16
  (1,000 cells, seed 3) 12 (12); each stable under 30 years without the
  step (moved by at most 6.8 × 10⁻⁴ K, the last change at most
  1.4 × 10⁻⁷ K). Earth and the 128 corners of the bounds tests (1,000
  cells, seeds 1 to 3): every energy balance settles, 763, 784 and 780
  years summed (`main` 751, 759, 777; the partial years alone, without the
  second try, 645, 672, 663: the second try adds about a year to a run
  whose final extrapolation is refused).
- **The sea surface** (the plan, the winds and currents of its energy
  balance run with the plan): 60° on 10,000 cells, from its own warm
  start, 35 years (`main` 93; seeds 2 and 3 24 and 30), stable (30 years
  without the step move it by 1.3 × 10⁻⁴ K); 45° 47 and 90° 19; 60° on
  2,000 cells 10 (15); Earth at 1,282 W/m² 7 (5); Earth on 10,000 cells
  14 years, 1.7 × 10⁻⁵ K from its state (`main` 15 and 2.8 × 10⁻⁴ K).
- **The coupled loop** (the plan in `coupled_run`): Earth on 40,000 cells
  15 years, 4.2 × 10⁻⁴ K from the loop run on to 10⁻⁵ K (`main` 18 and
  9.3 × 10⁻⁵ K; the test's bound 10⁻³ K); the bounds tests of `lib.rs`
  pass with the plan in both drivers (every list of planets that do not
  settle as on `main`); `sea_surface`'s
  `the_months_record_the_starts_of_their_sub_steps`, which repeats a run's
  years by hand, does not (it is to follow the partial years). The 60° planet's loop (10,000 cells) 54 years
  instead of 61: its held seas fall from 4,709 to 2,583 in three years
  (`main` 3,519), but its changes stay at 40–70 K for 15 years (`main`
  20–36 K), the winds of each year's temperatures moving the edge, and the
  loop is relaxed from year 15 (`main` never).
- **Cost.** A partial year of the held seas alone costs about their share
  of a year: on the thin planets 5–15 % of a counted year (1,100 to 3,000
  held seas of 10,000). The Climate stage (`stages::climate::climate`,
  release, one run at a time): Earth on 10,000 cells 21.7 → 20.8 s (the
  energy balance 15 → 13 years, the coupled loop 19 → 14), on 40,000 cells
  94.2 → 114.8 s (13 → 14 and 18 → 15 years; its 4,334 held seas run 70
  partial years, most of them in rounds that fall by only 0.99 a partial
  year, the held seas and the open sea around them answering each other
  across the strong diffusion), the 60° planet 64.6 → 71.8 s (the energy
  balance 20.8 → 17.3 s, the coupled loop 42.9 → 53.7 s). A snowball
  (Earth at 1,282 W/m², 7,089 held seas of 10,000, rounds falling by 0.93)
  runs 33 partial years, each nearly a whole year: its energy balance about
  4 times as long (3 to 12 s).

### Tests (reference values independent of the code under test)

- `a_frozen_sub_step_is_the_whole_sub_step_on_the_frozen_seas` (energy
  balance): a world of 2,000 cells in a month with sea ice and the winter
  inversion, the held seas of its year; a whole sub-step from a state, then
  the held sub-step from the same state with the other cells at the whole
  sub-step's start and end: the held seas' values equal the whole
  sub-step's within 10⁻⁶ K (the solves to 10⁻¹⁰), their pieces the same.
  The reference is the model's own whole sub-step.
- `the_final_extrapolation_is_tried_again`: a model of two cells whose
  year rotates and shrinks its state (the cosine of two changes 0.87, so
  that every final extrapolation is refused) returns the year after the
  first that settles, settled; its years by hand.
- (M4-33) `a_held_sub_step_of_the_sea_surface_is_its_whole_sub_step`: the
  same with currents, upwelling and the return.
- `the_other_cells_answer_the_frozen_seas`: after partial years from a
  hand-made `Δh`, `K_oo δ' + K_oh Δh` is 0 within the solve's tolerance.
- `partial_years_keep_a_periodic_state`: from Earth's state run to
  10⁻⁶ K (10,000 cells), the partial years move no cell by more than
  10⁻⁵ K and stop after one.
- `slow_planets_reach_a_stable_periodic_state_with_little_heat_transport`:
  within 40 years on 10,000 cells (measured 35, 22, 18) and on the 2,000
  of debug builds (19, 13, 14).
- (M4-33) `slow_sea_surfaces_reach_a_stable_periodic_state`: 60° on
  10,000 cells back in the test, within 40 years (35).
- The other slow planets, Earth and the bounds tests with the bounds of
  M4-29 and M4-31: 12 h within 40, 24 h within 30, Earth at 1,282 W/m²
  within 25, corner 16 within 20; Earth's energy balance and sea surface
  within 3 × 10⁻⁴ K, its coupled loop within 10⁻³ K; every list of the
  bounds tests as on `main`.
- The golden values recorded again after the maps are viewed
  (world-breaking: every planet with held seas, Earth among them, and
  every planet whose final extrapolation was refused).

**Documents**: `energy_balance` ("The periodic state": the partial years,
the final extrapolation's second try, the limit of the 8-hour planets
replaced by what remains; "Limitations": the cost), `coupling` ("The
loop", step 4), the Climate stage's "Cost", `docs/design-ja.md`
(計算の流れ), `CHANGELOG.md` (Changed, World-breaking); `sea_surface`'s
held sub-step in M4-33.

**Size**: about 1,100 lines for both models (code about 500: the two held
sub-steps 300, the partial years and the drivers 150, the trait 50; tests
about 300; documents and measured numbers the rest); split below.

### Decision (the owner)

The owner approved the plan (2026-11-26): at most `PARTIAL_YEARS` = 10
partial years a counted year, the other cells' answer after each, the
final extrapolation tried a second time (`FINAL_EXTRAPOLATION_TRIES` = 2),
world-breaking for Earth and every planet with held seas; and split it in
two. This ticket: the energy balance's held sub-step, the partial years in
both drivers through a method of `Seasons` that the sea surface does not
implement yet (none run there), and the final extrapolation's second try
in both drivers, about 650 lines. M4-33 (draft, depends on this ticket):
the sea surface's held sub-step, so that its periodic state and the
coupled loop run partial years, and its 60° planet on 10,000 cells back in
its test, about 450 lines. The tests below for the sea surface's held
sub-step and its 60° planet, and the sea surface's and the coupled loop's
measurements with partial years, belong to M4-33; here the sea surface and
the coupled loop change only by the final extrapolation's second try (and
by the energy balance's winds where a test takes them from it).

## Acceptance criteria

- [ ] 8 h at 0.1 bar on 10,000 cells, seed 1: 45°, 60° and 90° within 40
      years in the energy balance (`slow_planets_reach_a_stable_periodic_state_with_little_heat_transport`,
      each stable under 30 years without the step; within 40 on 2,000 cells
      in debug builds).
- [ ] The energy balance's sub-step of the frozen seas alone is its whole
      sub-step on them (within 10⁻⁶ K; `a_frozen_sub_step_is_the_whole_sub_step_on_the_frozen_seas`),
      the other cells' answer closes their annual balance
      (`the_other_cells_answer_the_frozen_seas`), the partial years are the
      frozen seas' own years and the others' answers away from a periodic
      state (`partial_years_run_the_frozen_seas_and_the_others_answer`) and
      keep a periodic state (`partial_years_keep_a_periodic_state`), and the final
      extrapolation is tried a second time
      (`the_final_extrapolation_is_tried_again`).
- [ ] Earth's periodic states (the energy balance and the sea surface
      within 3 × 10⁻⁴ K, the coupled loop within 10⁻³ K), the other slow
      planets (12 h within 40, 24 h within 30, Earth at 1,282 W/m² within
      25, corner 16 within 20) and the bounds tests (every list as on
      `main`) within their bounds; the Climate stage's cost measured (Earth
      on 10,000 and 40,000 cells, the 60° planet on 10,000).
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim energy_balance
cargo test --release -p kuniumi-sim sea_surface
cargo test --release -p kuniumi-sim coupling
cargo test --release -p kuniumi-sim tests::the_bounds
```

The slow-planet tests of `energy_balance`; timing of
`stages::climate::climate` (one run at a time) on `main` and here; the
maps of the CLI's Earth (10,000 cells, seed 1) and of the three planets'
classes of seas on `main` and here.

## Result

Implemented as planned and narrowed with the owner, with one deviation
(below): `EnergyBalance::frozen_seas`, `frozen_hierarchy` and
`frozen_substep` (the sub-step of the frozen seas alone, the other cells
as Dirichlet values; `Laplacian::neighbors` for its rows), `FrozenSeas`
(their numbering and rows), the trait `FrozenSeasons`, `frozen_answer`
(the other cells' answer) and `run_partial_years`, called through the new
`Seasons::partial_years` (none by default: the sea surface until M4-33)
after the damping in `periodic_run` and `coupled_run`; the final
extrapolation tried a second time in both drivers
(`FINAL_EXTRAPOLATION_TRIES` = 2), not where the year repeats the one
before; `PARTIAL_YEARS` = 10. Documents: `energy_balance` ("The partial
years", the second try in "The extrapolation", the limit that remained,
"Limitations"), `coupling` ("The loop", step 4), the Climate stage's
"Cost", `docs/design-ja.md` (計算の流れ), `CHANGELOG.md` (Changed,
World-breaking).

**Deviation: the frozen seas instead of the held seas.** The plan ran the
seas the step holds (below `T_f`) from their end of the year. Implemented
so, it passed criterion 1 (35, 22 and 18 years) but not criterion 3:
Earth with a year of 90 days of `extreme_planets_stay_finite_and_report_convergence`
(2,000 cells, bound 40, `main` 27 years) took 41, and 39 with the partial
years alone. Traced in the prototype (`out/M4-32/probe/y90*`), its largest
changes were at seas under full ice for part of the year but above `T_f`
(their winter minimum 264–270 K), which the step and the answer shift
with their whole cycle: their freeze-up moved, a month's mean by up to
3 K from one year to the next. So the partial years run every sea under
full ice at some point of the year (below `T_fz`, the held seas among
them; `EnergyBalance::frozen_seas`) from their stepped start, their change
of annual mean taken from their stepped cycle (so that the answer does not
answer the step's shift again). Measured on the same planets (the
prototype's probe, `out/M4-32/probe/s1-*`, then the implementation):
the 90-day planet 17 years (27 on `main`), the thin planets 20, 17 and 16,
every other planet as or faster than with the held seas, Earth within its
bound. The approved constants and the rest of the plan are unchanged.
The tests' names follow it (`a_frozen_sub_step_is_the_whole_sub_step_on_the_frozen_seas`,
`the_other_cells_answer_the_frozen_seas`).

Other changes to the tests: `the_final_extrapolation_is_tried_again` (new);
`a_run_that_settled_is_not_undone_by_its_final_extrapolation` on a
two-cell model turning 15° a year (corner 64 now settles in 11 years
without the final extrapolation unsettling it; the model's first settled
year by hand is 28, cut at 29 the run returns it); the hand run of
`an_unfinished_run_reports_its_last_year` with the partial years;
`sea_surface`'s `without_currents_it_is_the_energy_balance` against the
energy balance without the partial years (until M4-33); the years of
`coupling`'s `an_extrapolation_is_not_taken_for_an_oscillation` (12 → 13,
the second try: its year 12 settles at 9.9 × 10⁻⁴ K and its final
extrapolation is refused) and the recorded change of
`an_oscillating_loop_settles_relaxed` (moved by 1.4 × 10⁻¹⁰ K by the
second try).

Evidence (release, this machine, unless stated; logs in the git-ignored
`out/M4-32/`):

- Criterion 1: `slow_planets_reach_a_stable_periodic_state_with_little_heat_transport`
  on 10,000 cells 45° 20 years, 60° 17, 90° 16 (bound 40; `main` 65, 51,
  33), each stable under 30 years without the step (moved by 2.4 × 10⁻⁴,
  5.3 × 10⁻⁵ and 4.0 × 10⁻⁵ K, the last change 1.9 × 10⁻⁸, 1.8 × 10⁻⁹ and
  2.7 × 10⁻⁹ K); at seeds 2 and 3 17, 15, 12 and 23, 23, 17 (the probe of
  the implementation, `out/M4-32/probe/f1-*`); on the 2,000 cells of debug
  builds 14, 13 and 13 (`main` 23, 12, 24).
- Criterion 2 (debug and release): `a_frozen_sub_step_is_the_whole_sub_step_on_the_frozen_seas`
  (260 seas under the ramp or full ice, 254 under the inversion, 8 changing
  their piece, moved by up to 6.2 K: within 1.04 × 10⁻⁷ K of the whole
  sub-step from the start's pieces, the exact guess and a guess 3 K low, in
  2, 1 and 4 Newton iterations); `the_other_cells_answer_the_frozen_seas`
  (330 frozen seas, 258 held, those of `frozen_seas` by hand: relative
  residual 8.7 × 10⁻⁷, the answer ≥ 0, at least 0.74 K next to them);
  `partial_years_keep_a_periodic_state` (Earth's 2,000 cells run to
  10⁻⁶ K: one partial year, the next start within 3.1 × 10⁻⁷ K of the
  year's end); `partial_years_run_the_frozen_seas_and_the_others_answer`
  (added in review round 1: a year from the warm start on Earth's 2,000
  cells, 330 frozen seas, 10 partial years whose changes fall from 1.82 K
  to 0.41 K, the frozen seas moved by up to 7.27 K; the next start the
  partial years by hand bit for bit, and the others' shift beyond the
  step closes their balance against the frozen seas' whole change within
  4.3 × 10⁻⁷ of it; it fails with the frozen seas' next start taken from
  the start of their last partial year); `the_final_extrapolation_is_tried_again` (the turning model
  of 30°: first settled year 12, returned 13; before the change it failed,
  returning 12); `the_frozen_seas_take_their_own_rows` (by hand).
- Criterion 3: Earth's energy balance 3.16 × 10⁻⁵ K from its state on
  40,000 cells (13 years; `main` 1.77 × 10⁻⁴ K, 13) and 1.25 × 10⁻⁵ K on
  10,000 (13; 3.7 × 10⁻⁵ K, 15), bound 3 × 10⁻⁴ K; its sea surface
  1.05 × 10⁻⁴ K (16 years, as on `main`); the coupled loop 9.49 × 10⁻⁵ K on
  40,000 cells (18 years; `main` 9.28 × 10⁻⁵ K) and 6.98 × 10⁻⁵ K on
  10,000 (19), bound 10⁻³ K. The other slow planets (10,000 cells; 2,000
  in debug builds): 12 h at 0.3 bar and 60° 19 years (`main` 37; 14 on
  2,000), 24 h at 0.5 atm and 90° 16 and 15 (20, 22; 14 and 14), Earth at
  1,282 W/m² 7 (5; 7), corner 16 12 (12), the 90-day planet 17 (27), every
  planet of `extreme_planets_stay_finite_and_report_convergence` and
  `test_planets_away_from_the_ice_edge_converge_within_forty_years` within
  its bound; the bounds tests of `lib.rs` pass (every list of planets that
  do not settle as on `main`) and the CLI's warnings test passes. The
  Climate stage (`stages::climate::climate`, one run at a time, `main` and
  here built from the same tree with `PARTIAL_YEARS` 0 and one try, which
  is `main` bit for bit): Earth on 10,000 cells 21.4 → 22.5 s (the energy
  balance 7.7 → 8.9 s, 15 → 13 years), on 40,000 94.3 → 107.0 s (32.1 →
  46.0 s, 13 years both), the 60° planet on 10,000 65.1 → 55.6 s (21.6 →
  13.5 s, 51 → 17 years; its coupled loop 61 and 62 years); the energy
  balance of Earth at 1,282 W/m², a snowball, 2.2 → 12.4 s (5 → 7 years).
- Images: the classes of the seas in the periodic states of the three
  planets (`out/M4-32/maps/{main,branch}-{45,60,90}-classes.png`) and the
  differences of their annual means (`out/M4-32/maps/diff-*.png`): the same
  caps at 45° and frozen equatorial bands at 60° and 90°; the branch's
  states lie a few seas off `main`'s at the ice edge, all warmer (60°: four
  seas fewer held at the northern edge of the band near the eastern
  continent, 4,434 open, 1 in the ramp, 15 under full ice above `T_f`,
  2,639 held against 4,424, 1, 21 and 2,643, 98 cells more than 1 K
  warmer, up to 7.2 K, the global mean 0.034 K; 45°: a patch at the
  northern continent's coast near 55° N, 20 cells more than 1 K, 0.007 K;
  90°: two spots, 14 cells, 0.007 K): the several stable periodic states of
  these planets (`energy_balance`, "Two limits"). **The branch's states are
  not those of the model's own years**: run without the step from the warm
  start (163, 107 and 73 years) the three planets reach `main`'s states
  within 10⁻³ K (the reviewer's measurement, round 1), while the partial
  years stop on states with a few seas fewer under ice at the edge (the
  cells and kelvins above), each stable under 30 years without the step:
  the first of the limits the owner accepted for the step in M4-15 (an
  accelerated run may stop on a stable state with less ice than the years
  one after another reach), new for these planets with this ticket
  (`energy_balance`, "The partial years"; `docs/design-ja.md`, 計算の流れ). The CLI's Earth (10,000
  cells, seed 1; `out/M4-32/cli-{main,branch}/`): the July temperature map
  the same; every climate field within 1.0 × 10⁻¹¹ K, 1.7 × 10⁻¹² m/s,
  6 × 10⁻¹⁵ m/s and 8 × 10⁻¹³ relative of `main`'s, the 16 others bit for
  bit. Golden values recorded again after these checks (world-breaking).
- Criterion 4: `mise run ci` passes.

Review: 1 round, approved. The reviewer ran `mise run ci` and the
evidence again (the slow planets at seeds 1 to 3 and on 2,000 cells,
Earth's distances, the cited tests, the maps, the CLI's world against
`main`, the Climate stage's timing on 10,000 cells), read the frozen
sub-step against the whole one, and ran the three planets without the step
from the warm start. Its findings, all minor or nits, fixed before
landing: the partial years stop on stable states with less ice than the
model's own years reach, which `main` reached (now said plainly in the
module documentation, `docs/design-ja.md` and here); the deviation from
the approved plan (a pointer from the plan to this Result; to be confirmed
by the owner at landing); no test of the partial years away from a
periodic state (`partial_years_run_the_frozen_seas_and_the_others_answer`
added); the cost of the partial years where the frozen seas are strongly
coupled left without a ticket (follow-up M4-34); the M4-33 draft's held
seas (now the frozen seas, `FrozenSeasons`, `Seasons::partial_years`); and
a comment of the coupled loop on the refused year (nit).

Follow-ups: M4-33 (the sea surface's partial years, with the owner's
split); M4-34 (the cost of the partial years where the frozen seas are
strongly coupled to the open sea: Earth's polar seas, snowballs).

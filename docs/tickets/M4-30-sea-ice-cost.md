# M4-30 The cost of the sea ice

- Status: done
- Milestone: M4
- Depends on: M4-29
- Crates: kuniumi-sim (sparse, multigrid; stages/climate: energy_balance, sea_surface, the tests of the climate models and the Climate stage), kuniumi-cli (tests: golden values)
- Design: 気候モデル / 計算の流れ; 実装ロードマップ / 計算コストの目安
- Decisions: D-08, D-22

## Goal

The Climate stage takes at most 3 times as long as in M4-10 again, its
periodic states unchanged within the solvers' tolerance.

## Scope

In (split from M4-29 with the owner, 2026-11-25; the prototype of M4-29,
patch and logs in the git-ignored `out/M4-29/prototype/`):
- The cost on `main` before M4-29 (10,000 cells, Earth, seed 1, release):
  the Climate stage 81.4 s (M4-10: 8.6 s), the energy balance 22.9 s (20
  years), the coupled loop 57.8 s (22 years), the moisture 0.7 s. The
  energy balance takes 2.70 Newton iterations a sub-step, each building a
  matrix with the winter inversion's shares and its coarse levels (11.2 s
  in all) and solving it (10.5 s, 7.3 conjugate-gradient iterations a
  solve); the coupled sea surface 2.72, the builds 11.5 s, the return's
  `z` 24.4 s (3,139 solves to 10⁻¹², 8.3 iterations each), the solves
  15.4 s. On 40,000 cells 326 s (M4-10: 40 s).
- B1 (both models): under ice or the winter inversion, the hierarchy of
  the first iteration of a month that needs one is kept for the month's
  iterations and sub-steps, each iteration's own matrix on the finest
  level (as the sea surface's twelve months share one hierarchy, M4-05).
- B2 (sea surface): under ice the return is solved inside BiCGSTAB, whose
  operator is `A − s uᵀ` (a matrix–vector product and a dot product), with
  the multigrid of `A` as the preconditioner, instead of Sherman–Morrison
  with a new `z = A⁻¹ s` (another solve) in each iteration; the open-water
  path keeps its `z`, bit for bit.
- B3 (both models): the Newton iteration of sub-step `s` starts from the
  pieces of `T + (T_{s+1} − T_s)` of the year before (read from the
  balance step's record of the sub-steps' starts before it is
  overwritten, no new memory), where the year before was recorded; the
  month's extrapolation as now otherwise (the first year, a year's last
  sub-step, runs without the step).
- B4 (sea surface): each month's open-water `z` is computed the first
  time that month's plain path is taken, not in `SeaSurfaceModel::new`
  (on Earth some cell is under ice in every month, so the 12 `z` of each
  year's model, about 2 s on 10,000 cells, are never used).
- The references of the tests that run Earth to 10⁻⁷ K with the balance
  step, which B3 keeps from settling below a few 10⁻⁷ K (below,
  "Measured"; decided with the owner: 10⁻⁶ K).

Out:
- The periodic-state solver (M4-29) and the 8-hour planets (M4-31).

## Implementation notes

The ticket was `draft`. The plan below was settled with a prototype on the
branch (not committed; patch, scratch probe and logs in the git-ignored
`out/M4-30/prototype/`), on `main` after M4-29 (A and F landed), release,
this machine, one run at a time.

### Measured (the prototype of B1–B4)

| Earth, seed 1 | 10,000 cells | 40,000 cells |
| --- | --- | --- |
| Climate stage, `main` | 66.0 s (EB 15 years, coupled 19) | 254.0 s (13, 18) |
| Climate stage, B1–B4 | 21.2 s (15, 19) | 93.1 s (13, 18) |
| times M4-10 (8.6 s, 40 s) | 2.47 | 2.33 |
| EB, its distance from the reference | 3.584 × 10⁻⁵ K (`main` 3.58 × 10⁻⁵) | 1.829 × 10⁻⁴ K (1.83 × 10⁻⁴) |
| SS, its distance | 2.930 × 10⁻⁴ K (2.92 × 10⁻⁴) | 1.065 × 10⁻⁴ K (1.06 × 10⁻⁴) |
| coupled loop, its distance from the loop to 10⁻⁵ K | 6.87 × 10⁻⁵ K (6.67 × 10⁻⁵) | 8.98 × 10⁻⁵ K (8.90 × 10⁻⁵) |

On 160,000 cells the Climate stage took 500.5 s with B1–B4 (EB 16 years,
coupled 18; 2.33 times M4-10's 215 s; measured while other runs shared the
machine, `main` to be measured with the implementation).

The years of every Earth run are those of `main`, and the distances agree
with `main`'s to the digits recorded in M4-29. The Climate stage's monthly
sea-level temperatures lie within 1.0 × 10⁻⁶ K (energy balance) and
6.2 × 10⁻⁶ K (coupled sea surface) of `main`'s on 2,000 cells, within
8.6 × 10⁻⁷ and 1.5 × 10⁻⁶ K on 10,000. Along the months' path of the
second year of Earth's sea surface (10,000 cells, from the warm start), each
sub-step lies within 1.9 × 10⁻⁶ K of the same sub-step solved afresh, its
budget closing to 1.1 × 10⁻⁶ W/m², in 149 Newton iterations against 156.
The slow planets of the tests (release) settle in the years of `main`:
corner 16 12, Earth at 1,282 W/m² 5 (energy balance and sea surface),
8 h at 0.1 bar 45° 71 and 90° 45 (60° unsettled on 10,000 cells, 15 years
on 2,000), 12 h at 0.3 bar 60° 37, 24 h at 0.5 atm 90° 20 and 22; their
last changes agree with `main`'s to two or three digits. Earth and the 128
corners of the bounds tests (1,000 cells, seeds 1 to 3): every energy
balance and coupled loop settles, as on `main`; 19 of the 387 runs end a
year earlier or later (the years summed over the corners, energy balance
and coupled loop, 739 and 1,510 at seed 1, 746 and 1,160 at seed 2, 762 and
1,534 at seed 3; on `main` 738 and 1,513, 744 and 1,158, 764 and 1,531),
the same corners relaxed (17, 8 and 18); none of their 318,436 sub-step
solves fails to converge with the kept hierarchies.

**The references of the tests.** With B3 (and B1) a sub-step's solution
depends, within the solvers' tolerance, on the year before's record, so the
years' changes no longer fall below a floor of a few 10⁻⁷ K: from about
year 22 on they scatter between 2 × 10⁻⁷ and 3 × 10⁻⁶ K (presumably the
solves' relative residual of 10⁻¹⁰ of a right-hand side dominated by the
ocean's `C T / Δt`, which under full ice falls on the small `C_air / Δt`;
not analysed further). Run to
10⁻⁷ K, Earth's energy balance took 46 years (10,000 cells) and 73 (40,000),
its sea surface 158 on 40,000 cells and did not settle within 400 on 10,000
(the debug builds' reference), and the 2,000 cells of
`the_balance_step_keeps_the_fixed_point` 540 years with the step (84
without; the two states 8.1 × 10⁻⁷ K apart). Run to 10⁻⁶ K the same runs
of Earth would have stopped in 21 to 24 years (the first year under the
floor in each trace), within about 10⁻⁶ K of the fixed point: under 1 % of
the bounds of 3 × 10⁻⁴ K. A tighter tolerance for the solves under ice would
lower the floor, at the cost of more iterations in every solve (not
measured; the solves are most of the sub-steps' time).
Recommended, and asked of the owner: the references with the balance step
run to 10⁻⁶ K (`earth_stays_within_the_tolerance_of_its_periodic_state` of
both models, and the run with the step of
`the_balance_step_keeps_the_fixed_point`, measured 19 years on its 2,000
cells); a run without the step records nothing and keeps 10⁻⁷ K (84
years); the coupled loop's reference stays at 10⁻⁵ K.

### Plan

**B2's solver** (`sparse.rs`, `multigrid.rs`). `sparse::bicgstab_with`
takes the operator as a closure (`&mut dyn FnMut(&[f64], &mut [f64])`)
instead of a matrix; its three callers pass the matrix's product, the same
operations bit for bit. New
`pub fn multigrid::bicgstab_rank_one(matrix, multigrid, (s, u), rhs,
tolerance, max_iterations, values) -> Solve`: BiCGSTAB for
`(A − s uᵀ) x = b`, each product `A x − s (u · x)` (the dot product in
index order), right-preconditioned by one cycle of `multigrid` with the
finest sweeps on `A`. With `M⁻¹ ≈ A⁻¹` the preconditioned operator is
`I − M⁻¹ s uᵀ`, the identity but for a rank one, which a Krylov method
resolves in about one more iteration (the prototype of M4-29: 7 % more
BiCGSTAB iterations). Panics as `bicgstab`, and on `s` or `u` not of one finite
value per row.

**B1, the month's hierarchy** (`energy_balance.rs`: `IcedHierarchy`, a
struct of the pieces, whether decoupled and the `Multigrid`;
`sea_surface.rs`: `IcedSystem` without its masses and `z`). In a month's
first Newton iteration whose matrix is not the open one (a cell under ice,
or the winter inversion's shares), the hierarchy of that matrix is made
(`Multigrid::with_prolongators_of` with the energy balance's open
hierarchy, as now) and kept for the month's later iterations and sub-steps.
Each later iteration solves its own matrix (energy balance:
`with_diagonal(diagonal_in(pieces))`, or `matrix_with_factors` under the
inversion; sea surface: `operator_with(frozen, factors)` with the masses
and couplings on its diagonal, as now) with the kept hierarchy's coarse
levels; where its pieces (and frozen water) are those the hierarchy was
made for and neither is decoupled, its matrix is the hierarchy's own and
is not built. Iterations of open water keep the open hierarchy, bit for
bit. The cycle stays symmetric for the conjugate gradient method (the
symmetric sweeps on the iteration's symmetric matrix, the coarse levels of a
symmetric matrix); the method stops where `r·z` is not positive, and every
solve's convergence is asserted along the months' path in the tests.

**B2 in the sea surface.** Under ice the step solves
`(A − s uᵀ) T' = b − s Σ_k u_k T_fz` with `bicgstab_rank_one` (the
iteration's couplings `u`, zero under ice; plain `bicgstab` where nothing
upwells or there is no ocean) to `SOLVER_TOLERANCE`; no `z`, no second
solve. The open-water path keeps Sherman–Morrison with the month's `z`, bit
for bit.

**B3, the year before's prediction** (`energy_balance::year_before`, used
by both models' `month_recording`). `month_substeps` hands a month the
record from its first sub-step to the year's last (`check_starts`: none, or
a multiple of `SUBSTEPS_PER_MONTH` up to `YEAR_SUBSTEPS`); before it
overwrites the start `T'_s` of sub-step `s` it reads `T'_s` and `T'_{s+1}`
of the year before and starts the Newton iteration from the pieces of
`T + (T'_{s+1} − T'_s)`, at that prediction where its pieces differ from
the start's (as the month's extrapolation does now). Where the year before
did not record both (the first year; the year's last sub-step, whose end
is not recorded; runs without the balance step, which record nothing) the
month's extrapolation `T + (T − T_before)` as now. No new memory.

**B4** (`sea_surface.rs`). `returns: [OnceLock<Vec<f64>>; MONTHS]`
(std), each month's open-water `z` computed the first time that month's
plain path takes it (`open_return`), with the same solve as now, bit for
bit; `SeaSurfaceModel::new` solves none.

**The references** (the owner's decision, below): 10⁻⁶ K instead of
10⁻⁷ K in `earth_stays_within_the_tolerance_of_its_periodic_state` of both
models and for the run with the step of
`the_balance_step_keeps_the_fixed_point`.

**Tests** (reference values independent of the code under test):

- `multigrid`: `bicgstab_rank_one_matches_a_dense_solution` (random
  non-symmetric M-matrices of 50 and 900 rows with advection, the
  prolongators of their symmetric parts, a share `s` over a random half of
  the rows summing to 1 and non-negative couplings `u`: against Gaussian
  elimination of the dense `A − s uᵀ` done in the test, and against
  Sherman–Morrison with `z = A⁻¹ s`, within 10⁻⁹ of the largest value);
  `bicgstab_rank_one_without_its_term_is_bicgstab` (`s` = 0: bit for bit);
  the panics (sizes, a non-finite `s` or `u`).
- `sparse`: the existing tests of `bicgstab` and `bicgstab_gauss_seidel`
  unchanged (the refactor is bit for bit, as the golden values of the
  ocean and the moisture, which use them, confirm).
- `energy_balance`: `the_year_before_predicts_the_sub_step` (`year_before`
  on a 3-cell record by hand; none for the year's last sub-step, an empty
  record and a missing next start);
  `the_months_take_the_year_before_s_prediction` (Earth's world of 10,000
  cells: a year recorded, then each sub-step of the next along the months'
  path, the kept hierarchy and the year before's prediction, against the
  same sub-step solved afresh with `substep`: within 10⁻⁵ K, every one
  converged and settled, its budget closing to 10⁻⁵ W/m²; the Newton
  iterations of both recorded).
- `sea_surface`: the same for the sea surface;
  `the_return_under_ice_is_solved_inside_bicgstab` (an Earth winter
  sub-step's system under ice
  and the winter inversion, 10,000 cells: `bicgstab_rank_one` against
  Sherman–Morrison with `z` solved by hand to 10⁻¹², within 10⁻⁵ K, and
  the true residual of `(A − s uᵀ) x = b` of both under 10⁻⁹ relative);
  `the_open_water_returns_are_made_when_first_taken` (none after `new`;
  none after a year of Earth, every month of which has ice; each month's
  after the first sub-step of the ice-free closed basin, bit for bit the
  solve of M4-05 by hand); `without_ice_it_is_m4_05` as it is.
- The tests that run the months by hand
  (`the_months_record_the_starts_of_their_sub_steps`,
  `an_unfinished_run_reports_its_last_year`) follow the months' new path
  (the record from the month on, the year before's prediction), still bit
  for bit against the drivers.
- The criteria's tests: Earth's periodic states within their bounds (3 ×
  10⁻⁴ K, 10⁻³ K for the coupled loop) in the same years as on `main`, the
  slow planets and corner 16 within their bounds, the bounds tests and the
  CLI's warnings test as on `main` (their years measured on both).
- The golden values recorded again after the other tests pass and the
  maps are viewed (world-breaking: every planet with sea ice or the winter
  inversion; Earth's fields move within the solvers' tolerance): the
  energy balance, circulation (both), currents, sea surface, moisture,
  relaxed loop, hottest orbit, Climate stage, the CLI's world.

**Documents**: the modules' "Time stepping" and cost paragraphs
(`energy_balance`, `sea_surface`, `multigrid`, `sparse`), the Climate
stage's "Cost", `docs/design-ja.md` (計算コストの目安: the cost after
M4-30), `CHANGELOG.md` (Changed, World-breaking).

**Size**: about 650 lines (code about 200, tests about 300, documents the
rest).

### Decision (the owner)

The owner approved the plan (2026-11-26) and chose the recommended
references: the runs with the balance step to 10⁻⁶ K (Earth's energy
balance and sea surface, and the run with the step of
`the_balance_step_keeps_the_fixed_point`); the run without the step stays
at 10⁻⁷ K and the coupled loop's reference at 10⁻⁵ K. The alternatives
were a tighter tolerance for the solves under ice, and references run
without the year before's prediction behind a switch for the tests.

## Acceptance criteria

- [x] The Climate stage (Earth, seed 1, release, this machine;
      `stages::climate::climate` alone in a scratch test, one run at a
      time) at most 3 times as long as in M4-10 on 10,000 and 40,000 cells
      (8.6 s and 40 s: at most 26 s and 120 s), measured also on 160,000
      (215 s in M4-10), each against `main`.
- [x] Every periodic state of the climate tests the same as before within
      the solvers' tolerance, every sub-step's budget closing as now:
      - along the months' path (the month's hierarchy, the year before's
        prediction, the return inside BiCGSTAB) each sub-step of Earth's
        second year (10,000 cells) within 10⁻⁵ K of the same sub-step
        solved afresh, converged and settled, its budget closing to
        10⁻⁵ W/m², in both models; the return inside BiCGSTAB within
        10⁻⁵ K of Sherman–Morrison on an Earth sub-step under ice, and
        within 10⁻⁹ of a dense solution on hand systems;
      - Earth's energy balance, sea surface and coupled loop periodic in
        the same years as on `main` (15, 15, 19 on 10,000 cells; 13, 16, 18
        on 40,000) and within their bounds of their fixed points (3 × 10⁻⁴,
        3 × 10⁻⁴ and 10⁻³ K; the references with the balance step to
        10⁻⁶ K, the coupled loop's to 10⁻⁵ K),
        and the Climate stage's monthly temperatures of Earth within
        10⁻⁵ K of `main`'s on 2,000, 10,000 and 40,000 cells;
      - the slow planets (`slow_planets_reach_a_stable_periodic_state_*`,
        `slow_sea_surfaces_reach_a_stable_periodic_state`), corner 16
        and the bounds tests within their bounds, their lists of planets
        that do not settle as on `main`, their years recorded against
        `main`'s.
- [x] `mise run ci` passes.

## Verification

Timing of `stages::climate::climate` alone (a scratch test, one run at a
time) at 10,000, 40,000 and 160,000 cells against `main`;

```sh
cargo test --release -p kuniumi-sim multigrid
cargo test --release -p kuniumi-sim energy_balance
cargo test --release -p kuniumi-sim sea_surface
cargo test --release -p kuniumi-sim coupling
```

the bounds tests, the slow-planet tests and the CLI's tests; the maps of
the CLI's Earth (10,000 cells, seed 1) on `main` and here, and their
differences.

## Result

Implemented as planned (B1–B4, the references to 10⁻⁶ K as the owner
decided): `multigrid::bicgstab_rank_one` over `sparse::bicgstab_with`,
which takes the operator as a closure; `energy_balance::IcedHierarchy`
and the sea surface's `IcedSystem` as the month's hierarchy;
`energy_balance::year_before`, with `month_substeps` handing each month
the record from its first sub-step on; the sea surface's `solve_iced`;
its `returns` made on first use (`OnceLock`). The code is the prototype's
(patch in `out/M4-30/prototype/`), without its probes. Deviations:

- `the_balance_step_keeps_the_fixed_point`: its two states lie 4.5 ×
  10⁻⁶ K apart (8.1 × 10⁻⁷ K with both runs to 10⁻⁷ K in the prototype),
  within its bound of 10⁻⁵ K, the run with the step in 19 years and the
  one without in 84. Only the run with the step predicts its sub-steps
  from the year before, so their periodic states agree only within the
  solvers' tolerance, which the ocean's memory of several years carries
  from year to year: of the order of the 1 to 6 × 10⁻⁶ K by which Earth's
  states move from `main`'s (below).
- Recorded values of other tests: corner 83's relaxed loop (M4-20) ends
  in the same 46 years with a reported change 3 × 10⁻¹² K away
  (`an_oscillating_loop_settles_relaxed`, recorded again).

Evidence (release, this machine, unless stated; the scratch tests and
logs in the git-ignored `out/M4-30/measure/`):

- Criterion 1: the Climate stage (`stages::climate::climate` alone, a
  scratch test, one run at a time; its binary counts the solves, a few
  atomic additions a sub-step) on 10,000 cells 65.8 s on `main` → 21.3 s
  (2.48 times M4-10's 8.6 s; bound 26 s), on 40,000 cells 253.5 → 93.1 s
  (2.33 times 40 s; bound 120 s), on 160,000 1,339.8 →
  505.0 s (2.35 times 215 s). The same years as on `main`
  (energy balance 15, 13 and 16; coupled loop 19, 18 and 18; moisture 3).
  On 10,000 cells the energy balance builds 180 hierarchies instead of
  1,950, in 1.88 Newton iterations a sub-step instead of 2.71 and 7.43
  conjugate-gradient iterations a solve instead of 7.29 (10,049 in all
  instead of 14,220); the coupled loop 1.79 Newton iterations instead of
  2.72, 4.40 BiCGSTAB iterations a solve instead of 5.22 and one `z`
  (the warm start's) instead of 2,714; no solve fails to converge.
- Criterion 2:
  - Along the months' path: `the_months_take_the_year_before_s_prediction`
    of the energy balance (47 of the 48 sub-steps predicted by the year
    before; within 7.1 × 10⁻⁷ K of the sub-steps solved afresh, budgets
    within 2.6 × 10⁻⁷ W/m², 142 Newton iterations against 152) and of the
    sea surface (within 1.9 × 10⁻⁶ K, 1.1 × 10⁻⁶ W/m², 149 against 156),
    each sub-step converged and settled, `month_recording` the same bit for
    bit; `the_return_under_ice_is_solved_inside_bicgstab` (450 frozen
    cells, 283 upwelling, the inversion: within 4.4 × 10⁻⁷ K of
    Sherman–Morrison, true residuals 7.1 × 10⁻¹¹ and 3.6 × 10⁻¹¹; 5
    BiCGSTAB iterations against 6 + 9); `bicgstab_rank_one_matches_a_dense_
    solution` (50 and 900 rows: within 2.6 × 10⁻¹⁴ and 8.5 × 10⁻¹⁴ of
    Sherman–Morrison and of the dense solution, 2 and 10 iterations),
    `bicgstab_rank_one_without_its_term_is_bicgstab` (bit for bit), the
    panics; `the_year_before_predicts_the_sub_step` (by hand);
    `the_open_water_returns_are_made_when_first_taken` (each month's `z`
    the solve of M4-05 bit for bit; Earth's model never makes one);
    `without_ice_it_is_m4_05`, `energy_is_conserved_in_every_substep`,
    `the_budget_closes_in_every_substep` and the tests that run the months
    by hand (`the_months_record_the_starts_of_their_sub_steps`,
    `an_unfinished_run_reports_its_last_year`) pass.
  - Earth: `earth_stays_within_the_tolerance_of_its_periodic_state` of the
    energy balance 1.82 × 10⁻⁴ K on 40,000 cells (13 years; `main`
    1.83 × 10⁻⁴ K) and of the sea surface 1.05 × 10⁻⁴ K (16 years;
    1.06 × 10⁻⁴ K), bounds 3 × 10⁻⁴ K, the references to 10⁻⁶ K in 21 and
    24 years; on 10,000 cells (the debug builds' runs) 3.47 × 10⁻⁵ K
    (`main` 3.58 × 10⁻⁵ K) and 2.94 × 10⁻⁴ K (`main` 2.92 × 10⁻⁴ K, the
    margin to the bound as thin as there), the references in 22 and 21
    years. `the_coupled_state_is_within_the_tolerance_of_its_fixed_point`
    8.98 × 10⁻⁵ K on 40,000 cells (18 years; `main` 8.90 × 10⁻⁵ K) and
    6.87 × 10⁻⁵ K on 10,000 (19 years; 6.67 × 10⁻⁵ K), bound 10⁻³ K, the
    loop to 10⁻⁵ K in 23 years. The Climate stage's monthly sea-level
    temperatures within 1.05 × 10⁻⁶ K (energy balance) and 6.24 × 10⁻⁶ K
    (coupled sea surface) of `main`'s on 2,000 cells, 8.6 × 10⁻⁷ and
    1.5 × 10⁻⁶ K on 10,000, 9.2 × 10⁻⁷ and 3.4 × 10⁻⁶ K on 40,000 (bound
    10⁻⁵ K), in the same years.
  - The slow planets and corner 16 in the years of `main`
    (`slow_planets_reach_a_stable_periodic_state_*`,
    `slow_sea_surfaces_reach_a_stable_periodic_state`,
    `a_mountain_in_the_snow_ramp_settles`: corner 16 12, Earth at 1,282 W/m² 5, 8 h at 0.1 bar
    45° 71 and 90° 45, 60° unsettled on 10,000 cells and 15 years on 2,000,
    12 h 37, 24 h 20 and 22); the bounds tests pass, every list of
    unsettled planets empty; Earth and the 128 corners at seeds 1 to 3
    (1,000 cells; a scratch tool of the prototype, whose code is the
    branch's but for its probes) all settle, as on `main`, 19 of the 387 runs a year
    earlier or later (the years summed, energy balance and coupled loop,
    739 and 1,510, 746 and 1,160, 762 and 1,534 at seeds 1, 2 and 3;
    `main` 738 and 1,513, 744 and 1,158, 764 and 1,531), the same corners
    relaxed; the CLI's warnings test passes.
- Images (`out/M4-30/maps`, the CLI's Earth of 10,000 cells, seed 1, on
  `main` and here): the July and January surface temperatures the same to
  the eye; their differences at most 1.5 × 10⁻⁶ K (September), largest
  over the southern frozen sea near the pole and in January over the
  northern one, a few single cells elsewhere (scattered ±8 × 10⁻⁷ K), the
  rest under 10⁻⁷ K: the solvers' tolerance on the small heat capacity
  of the air over full ice. The 16 fields of the other stages are the
  same bit for bit; precipitation within 5 × 10⁻⁸ relative, winds within
  7 × 10⁻⁸ m/s. Golden values recorded again (world-breaking).
- Criterion 3: `mise run ci` passes (fmt, clippy, doc, web-check, the tests in debug and release, MSRV 1.85.0, cargo-deny).

Review: 1 round, approved. The reviewer ran `mise run ci` and the
evidence again, with its own timing probe built from `main` and the
branch (10,000 cells 66.0 → 21.1 s, 40,000 252.5 → 92.3 s,
160,000 491.7 s), its own maps and dumps (the same differences), and a
mutation of the month's hierarchy (without its guard against decoupled
matrices seven tests fail). Its findings, all fixed before landing: the
sea surface's `month_recording` documented as before (now as the energy
balance's: the record from the month on, the year before's prediction;
minor); comments that still spoke of the month's last system (nit);
`open_return` building the month's own matrix inside its cache, so that
no caller's matrix can decide it (nit; the same `z`, bit for bit); the
first sentence of `the_balance_step_keeps_the_fixed_point` (nit).

Follow-ups: none.

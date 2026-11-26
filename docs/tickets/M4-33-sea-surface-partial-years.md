# M4-33 Partial years of the sea surface's frozen seas

- Status: done
- Milestone: M4
- Depends on: M4-32
- Crates: kuniumi-sim (stages/climate: sea_surface, the documentation of energy_balance, coupling and the Climate stage; the tests of sea_surface and coupling; golden values in the tests of moisture, sea_surface and the Climate stage), kuniumi-cli (tests: golden values)
- Design: 気候モデル / 計算の流れ
- Decisions: D-22

## Goal

The sea surface runs the partial years of M4-32 too: its periodic state
and the coupled loop of the Climate stage solve the frozen seas' own years
(the seas under full ice at some point of the year, below `T_fz`, from
their stepped start) between the counted years, and the sea surface of 8
hours and 0.1 bar at 60° on 10,000 cells (seed 1) reaches its periodic
state from its own warm start within 40 years.

## Scope

In (split from M4-32 with the owner, 2026-11-26; the plan, the prototype
and its measurements in M4-32, "Implementation notes"; the prototype's
sea-surface probe in the git-ignored `out/M4-32/probe/sea_probe.rs`, which
ran the held seas only; M4-32 runs the frozen seas, its Result,
"Deviation"):
- `SeaSurfaceModel`'s frozen sub-step (`FrozenSeasons::frozen_substep`,
  with `frozen_hierarchy` and `solve_annual`): its sub-step restricted to
  the frozen seas' rows, the other cells as Dirichlet values: the
  diffusion with the winter inversion's shares, the advection (the inflow
  from a non-frozen neighbour at its water temperature `θ(c_j(s+1))` on
  the right-hand side,
  the frozen seas' own inflow and outflow in the matrix, the water of
  those under full ice at `T_fz`), the upwelling and its return (the other
  cells' part known, the frozen seas' part the rank-one term of
  `multigrid::bicgstab_rank_one`); the other cells' answer through the sea
  surface's annual operator `B a + D L + q + ū` (BiCGSTAB).
- The sea surface's `Seasons::partial_years` (`run_partial_years` of
  M4-32), so that `periodic_run` and `coupled_run` run them for the sea
  surface; `sea_surface`'s `without_currents_it_is_the_energy_balance`
  back against the energy balance with its partial years.
- `slow_sea_surfaces_reach_a_stable_periodic_state`: 60° on 10,000 cells
  back in the test.

Out:
- Faster partial years where the frozen seas are strongly coupled to the
  open sea (Earth's polar seas, a snowball; M4-34).
- The coupled loop's own slowness on the thin, fast planets (the winds of
  each year's temperatures moving the edge; M4-32, "The coupled loop").

## Implementation notes

The ticket was `draft`. A prototype (release, this machine; not
committed: the patch, the probe module and the logs in the git-ignored
`out/M4-33/probe/`, `README.txt` there says how to apply them) implemented
the plan below on `main` after M4-32; the numbers are its measurements.

### The plan

No new constant, parameter or method: the sea surface takes M4-32's
partial years as they are (`PARTIAL_YEARS` = 10, the frozen seas of
`EnergyBalance::frozen_seas`, the answer of the other cells after each
partial year, `run_partial_years`), with a frozen sub-step of its own.

1. **`SeaSurfaceModel::frozen_substep(&self, frozen: &FrozenSeas,
   (hierarchy, system): (&Multigrid, &mut Option<Multigrid>), step:
   FrozenStep<'_>, values: &mut [f64]) -> (u32, bool)`** (`pub(crate)`):
   the sea surface's sub-step (`SeaSurfaceModel::step`, module
   documentation, "Time stepping") restricted to the rows of the `m` frozen
   seas `Φ`, the other cells `j ∉ Φ` at the record shifted by the step and
   the answers (`around_k`: `c_j(s)` at the sub-step's start, `c_j(s+1)` at
   its end) as Dirichlet values, as `EnergyBalance::frozen_substep`. In
   each Newton iteration, with the frozen seas' pieces of the enthalpy and
   the states of their water (`ι_l`: under full ice, `T*_l < T_fz`) at the
   iterate, the row of frozen sea `l` (cell `i`, units of the rows,
   W m⁻² sr per K):
   - diagonal `a_i (c_l/Δt + B) + Σ_j D w_ij h_ij + Σ_{e out, q_e > 0, not
     ι_l} q_e + u_l`, with `u_l` the month's upwelling coupling, 0 where
     `ι_l` (the energy balance's mass, the diffusion with the shares `h_ij`
     at the start, the outflow at the sea's own water temperature, the
     upwelling);
   - off the diagonal towards a frozen neighbour `k`: `−D w_ik h_ik`, plus
     `q_e` (< 0, the inflow) where `k`'s water is not at `T_fz`;
   - right-hand side `a_i (s_l/Δt + Q_i (1 − α_i) − A + B T₀) + u_l T_fz
     + Σ_{j ∉ Φ} [D w_ij h_ij c_j(s+1) − min(q_e, 0) θ(c_j(s+1))]
     − Σ_{q_e > 0, ι_l} q_e T_fz − Σ_{k ∈ Φ, q_e < 0, ι_k} q_e T_fz
     + s_i [Σ_{j ∉ Φ} u_j (θ(c_j(s+1)) − T_fz) − T_fz Σ_{k ∈ Φ} u_k]`;
   - the return of the frozen seas' own upwelled heat, `s_i Σ_{k ∈ Φ} u_k
     T'_k`, as the rank-one term `−s_Φ u_Φᵀ` of
     `multigrid::bicgstab_rank_one` (BiCGSTAB alone where no frozen sea
     upwells or the month returns no heat, as the sub-step's `solve_iced`);
   - the albedo and the shares of the frozen seas at their start, of the
     others at `c_j(s)` (`EnergyBalance::cell_sunlight`, `cell_share`).
   The Newton iteration stops where no frozen sea changed its piece or the
   state of its water, or after `ENTHALPY_ITERATIONS`; it starts from the
   pieces and states of `step.guess` where they differ from the start's.
   Each solve to the sea surface's `SOLVER_TOLERANCE` (10⁻¹⁰) within its
   `SOLVER_MAX_ITERATIONS`, preconditioned by the month's hierarchy made
   from the month's first matrix on the aggregates of `hierarchy`
   (`Multigrid::with_prolongators_of`). With the other cells at the values
   of the whole sub-step the system is the whole sub-step's restricted to
   `Φ`, so its solution is the whole sub-step's there.
2. **`impl FrozenSeasons for SeaSurfaceModel`**: `energy_balance` its
   balance; `frozen_hierarchy` the energy balance's
   (`EnergyBalance::frozen_hierarchy`, the frozen seas' rows of the
   symmetric `a (C/Δt + B) + D L`: `Multigrid::new` needs a symmetric
   matrix, and the months' matrices with the currents take its aggregates,
   as the sea surface's whole months take the energy balance's);
   `frozen_substep` the above; `solve_annual` BiCGSTAB to
   `BALANCE_SOLVER_TOLERANCE` (10⁻⁶) preconditioned by the annual multigrid
   of `B a + D L + q + ū`, as the sea surface's balance step solves.
3. **`Seasons::partial_years` for `SeaSurfaceModel`**: `run_partial_years`,
   so that `periodic_run` (the sea surface's own periodic state) and
   `coupled_run` (the Climate stage's coupled loop, with each year's model)
   run them after the balance step and its damping. The trait's default
   (none) stays for the tests' own models.
4. **Documents**: `sea_surface` ("The periodic state": the partial years,
   the measurements; the frozen sub-step), `energy_balance` ("The partial
   years" and the limits: the sea surface now runs them, the 60° planet's
   sea surface), `coupling` ("The loop", step 4; "Convergence": the bounds
   tests' years), the Climate stage's "Cost", `docs/design-ja.md`
   (計算の流れ: 海面水温の部分年), `CHANGELOG.md` (Changed, World-breaking).

### Measured (the prototype)

Release, this machine; the sea surface with the winds and currents of its
energy balance's periodic state (`test_worlds::sea_model`), from its own
warm start; "main" is the same tree with the sea surface's partial years
off (the energy balance's of M4-32 on):

| Planet (seed 1 unless stated) | main | the plan | 30 years without the step move it by |
| --- | --- | --- | --- |
| 8 h, 0.1 bar, 60°, 10,000 cells | 84 | **33** | 9.2 × 10⁻⁵ K (last change 7.9 × 10⁻⁸ K) |
| the same, seeds 2 and 3 | | 19, 28 | 1.9 × 10⁻⁴, 2.6 × 10⁻⁴ K |
| 8 h, 0.1 bar, 45° and 90°, 10,000 cells | | 28, 17 | 1.3 × 10⁻³ (last 2.0 × 10⁻⁵), 8.8 × 10⁻⁵ K |
| 8 h, 0.1 bar, 60°, 2,000 cells | 16 | 10 | 4.4 × 10⁻⁵ K |
| Earth at 1,282 W/m², 10,000 and 2,000 cells | 5, 5 | 7, 7 | 1.4 × 10⁻⁷, 3.5 × 10⁻⁸ K |

- **The 60° planet's state**: the same classes of seas as main's (4,823
  open all year, 4 in the ramp, 8 under full ice above `T_f`, 2,254 held,
  against 4,823, 3, 9 and 2,254), 4 cells' annual means more than 1 K
  warmer, at most 1.45 K (one spot at the northern edge of the frozen band
  near 26° N, 110° E), the global annual mean 0.0033 K warmer
  (`out/M4-33/maps/{main,branch}-s60-10000-classes.png`,
  `branch-s60-10000-diff-main.png`): the partial years stop on a state a
  little warmer at the edge, as the energy balance's (M4-32, "Two limits"
  of `energy_balance`).
- **The frozen sub-step** (the test below, Earth's sea surface on 2,000
  cells, the first sub-step of April): 285 cells solved, 213 under full
  ice, 51 open, 8 upwelling, 229 under the inversion, 10 changing their
  piece; 1,456 currents among them, 60 into them from the others, 1,258
  from or into ice; within 2.6 × 10⁻⁷ K of the whole sub-step from the
  start's pieces (2 Newton iterations), 0 from the exact end (1), 1.9 ×
  10⁻⁷ K from a guess 3 K low (4), the same pieces and states of the water.
- **Earth** (release: 40,000 cells): the sea surface 15 years, 3.39 ×
  10⁻⁵ K from its state run to 10⁻⁶ K (main 16 and 1.05 × 10⁻⁴ K; bound
  3 × 10⁻⁴ K); the coupled loop 15 years, 5.81 × 10⁻⁴ K from the loop run
  on to 10⁻⁵ K (23 years; main 18 and 9.49 × 10⁻⁵ K; bound 10⁻³ K), never
  relaxed; `without_currents_it_is_the_energy_balance` 9 and 9 years,
  1.7 × 10⁻⁶ K apart (bound 10⁻⁴ K). On 10,000 cells (the debug builds'
  Earth): the sea surface 14 years, 3.62 × 10⁻⁵ K (main 15 and
  2.92 × 10⁻⁴ K, M4-29); the coupled loop 14 years, 1.63 × 10⁻⁴ K from the
  loop run on to 10⁻⁵ K (main 19 and 6.98 × 10⁻⁵ K, M4-32).
- **The bounds tests** pass (every list as on main). The coupled loops of
  Earth and the 128 corners (1,000 cells; a scan in the probe) all settle
  at seeds 1, 2 and 3, in 1,461, 1,116 and 1,473 years summed (main 1,641,
  1,248 and 1,671), 18, 8 and 18 of them relaxed (19, 8 and 20; corners 49
  and 51 no longer relaxed at seed 3, 49 at seed 1); corner 96 in 10 years
  instead of 99 at each seed, corner 64 in 15, 13 and 13 instead of 66, 49
  and 62; most corners of 400 W/m² without water (0–15, 70–79: no ocean
  but the cells at the sea level, under ice) a year or two more each (4–6
  → 5–7), as Earth at 1,282 W/m² in the energy balance (M4-32).
- **The 60° planet's coupled loop** (10,000 cells): 59 years, relaxed from
  year 12 (main 62, never relaxed): the winds of each year's temperatures
  still move its edge (out of scope, above).
- **The Climate stage** (`stages::climate::climate`, one run at a time;
  main → the plan, the coupled loop's share in brackets):

  | Planet | Climate stage (s) | coupled loop (s) | its years |
  | --- | --- | --- | --- |
  | Earth, 10,000 cells | 23.0 → 24.4 | 13.3 → 14.7 | 19 → 14 |
  | Earth, 40,000 cells | 110.5 → 127.0 | 58.4 → 76.3 | 18 → 15 |
  | 8 h, 0.1 bar, 60°, 10,000 cells | 57.1 → 74.8 | 42.2 → 59.9 | 62 → 59 |
  | Earth at 1,282 W/m² (a snowball), 10,000 cells | 16.6 → 28.2 | 3.2 → 14.8 | 5 → 7 |
  | the bounds tests (129 planets, 1,000 cells, the whole pipeline, one thread) | 77.9 → 81.2 | | |

  Each counted year of the coupled loop now runs the partial years of its
  frozen seas, and where they are strongly coupled to the open sea
  (Earth's polar seas, a snowball) most counted years run all ten: the
  cost that M4-34 is to take down. In M4-32's prototype (the held seas)
  the same stage was estimated at 94.2 → 114.8 s for Earth on 40,000
  cells with both models' partial years; measured, M4-32 alone took it to
  107.0 s, and this plan to 127.0 s.

### Tests (reference values independent of the code under test)

- `a_frozen_sub_step_of_the_sea_surface_is_its_whole_sub_step` (new;
  criterion 2): above; the reference is the model's own whole sub-step;
  the counts asserted so that ice, open water, upwelling, the inversion,
  currents among the solved cells and from the others, and a change of
  piece are all present.
- `slow_sea_surfaces_reach_a_stable_periodic_state` (criterion 1): 60° on
  10,000 cells back in the test (release), within 40 years and stable as
  the others (30 years without the step move no monthly mean by more than
  10⁻² K, the last change at most 10⁻³ K).
- `without_currents_it_is_the_energy_balance`: against the energy balance
  with its partial years (`WithoutPartialYears` removed); the same years,
  within 10⁻⁴ K.
- `the_months_record_the_starts_of_their_sub_steps`: the hand's second
  year after the partial years (`run_partial_years` on the hand's starts,
  after the damping), bit for bit with the driver's.
- `coupling`'s `a_loop_that_settled_is_not_undone_by_its_final_extrapolation`:
  corner 64 (seed 3) now settles in year 12 and again in 13 after its final
  extrapolation, so it no longer tests the kept year; corner 97 (13,000
  km, 1 m/s² made 10.9, 8-hour days, a 90-day year, 400 W/m², the most
  water, 10 bar) settles in year 4, does not in year 5 after its final
  extrapolation and settles in 6 (the scan): cut at 5 it returns year 4,
  settled, as cut at 4.
- Earth's tests within their bounds as they are
  (`earth_stays_within_the_tolerance_of_its_periodic_state` 3 × 10⁻⁴ K,
  `the_coupled_state_is_within_the_tolerance_of_its_fixed_point` 10⁻³ K);
  the bounds tests' lists as they are.
- The golden values recorded again after the maps are viewed
  (world-breaking: every world with a sea under full ice in its sea
  surface's year): in the prototype the sea surface, the moisture and the
  Climate stage change; the energy balance, the circulation, the currents,
  the relaxed loop and the hottest orbit do not (their worlds' sea surfaces
  have no frozen sea, or the golden is the energy balance's); and the
  CLI's world's climate fields.

**Size**: about 300 lines of code (the frozen sub-step 250, the trait
50), 200 of tests, documents and numbers the rest.

### Decision (the owner)

The owner approved the plan as written (2026-11-27): the partial years in
both drivers (the sea surface's periodic state and the Climate stage's
coupled loop), world-breaking for every world with a sea under full ice in
its sea surface's year, Earth among them, the added cost left to M4-34.
The question as it was put:

The plan as M4-32 split it (both drivers) meets the criteria in the
prototype, but the Climate stage costs more than M4-32's prototype
estimated (above, "The Climate stage"): in the pipeline the sea surface
runs only in the coupled loop, whose counted years fall (Earth 18 → 15 on
40,000 cells, corner 96 99 → 10, corner 64 62 → 13) while each costs the
partial years of its frozen seas (Earth on 40,000 cells +15 % for the
stage, the 60° planet +31 %, a snowball +70 %; the bounds tests +4 %), and
Earth's coupled state lies further from its fixed point (5.8 × 10⁻⁴
against 9.5 × 10⁻⁵ K, bound 10⁻³ K). Asked: approve the plan as it is,
the cost left to M4-34; or the sea surface's own periodic state only (the
coupled loop and the Climate stage unchanged, not world-breaking for the
pipeline; the Goal narrowed); or M4-34 first.

## Acceptance criteria

- [ ] 8 h at 0.1 bar, 60°, on 10,000 cells, seed 1: the sea surface from
      its own warm start within 40 years, stable under 30 years without the
      step (`slow_sea_surfaces_reach_a_stable_periodic_state`, release; the
      other planets of the test within their bounds).
- [ ] The sea surface's frozen sub-step is its whole sub-step on the
      frozen seas (within 10⁻⁶ K, the same pieces and states of the water),
      with currents, upwelling and the return
      (`a_frozen_sub_step_of_the_sea_surface_is_its_whole_sub_step`, debug
      and release).
- [ ] Earth's sea surface within 3 × 10⁻⁴ K
      (`earth_stays_within_the_tolerance_of_its_periodic_state`) and its
      coupled loop within 10⁻³ K
      (`the_coupled_state_is_within_the_tolerance_of_its_fixed_point`) of
      their states, `without_currents_it_is_the_energy_balance` and the
      bounds tests (every list as on `main`) within their bounds; the
      Climate stage's cost measured (Earth on 10,000 and 40,000 cells, the
      60° planet and Earth at 1,282 W/m² on 10,000, `main` and here).
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim sea_surface
cargo test --release -p kuniumi-sim coupling
cargo test --release -p kuniumi-sim tests::the_bounds
```

The maps of the 60° planet's classes of seas and of the difference of its
annual means from `main`'s; the CLI's Earth (10,000 cells, seed 1) on
`main` and here; timing of `stages::climate::climate` (one run at a time).

## Result

Implemented as planned and approved: `SeaSurfaceModel::frozen_substep`
(the sea surface's sub-step restricted to the frozen seas' rows, the other
cells as Dirichlet values in the diffusion, in the water their currents
bring in and in the return of their upwelled heat; the frozen seas' own
currents and upwelling in the matrix, the return of their own heat the
rank-one term of `multigrid::bicgstab_rank_one`), `impl FrozenSeasons for
SeaSurfaceModel` (the energy balance's frozen hierarchy, BiCGSTAB for the
other cells' answer through `B a + D L + q + ū`) and the sea surface's
`Seasons::partial_years` (`run_partial_years`), so that its periodic state
and the coupled loop of the Climate stage run them. No deviation from the
plan. Documents: `sea_surface` ("The periodic state": the partial years),
`energy_balance` ("The partial years", the limit that remains,
"Limitations"), `coupling` ("The loop", step 4; "Convergence"), the
Climate stage's "Cost", `docs/design-ja.md` (計算の流れ), `CHANGELOG.md`
(Changed, World-breaking).

Tests: `a_frozen_sub_step_of_the_sea_surface_is_its_whole_sub_step` (new;
two sets of cells since review round 1); `the_other_cells_answer_the_sea_surface_s_frozen_seas`
and `partial_years_keep_the_sea_surface_s_periodic_state` (new, review
round 1);
`slow_sea_surfaces_reach_a_stable_periodic_state` with 60° on 10,000 cells
back; `without_currents_it_is_the_energy_balance` against the energy
balance with its partial years (`WithoutPartialYears` removed);
`the_months_record_the_starts_of_their_sub_steps` with the hand's partial
years; `coupling`'s `a_loop_that_settled_is_not_undone_by_its_final_extrapolation`
on corner 97 instead of corner 64 (which now settles in year 12 and again
in 13). Test first: with the sea surface's partial years switched off (its
`partial_years` returning 0) the four behavioural tests failed (60° on
10,000 cells 84 years; corner 97 cut at 5 unsettled at year 5; without
currents 9 against 16 years; the months' second year not bit for bit), and
the new test did not compile before `frozen_substep` existed; all pass with
them on (`out/M4-33/testfirst.log`, `testafter.log`).

Evidence (release, this machine, unless stated; logs in the git-ignored
`out/M4-33/`):

- Criterion 1: `slow_sea_surfaces_reach_a_stable_periodic_state` (release):
  8 h, 0.1 bar, 60° on 10,000 cells 33 years (main 84), 30 years without
  the step move it by 9.23 × 10⁻⁵ K, the last change 7.85 × 10⁻⁸ K; on
  2,000 cells 10 years (16); Earth at 1,282 W/m² 7 years (5). Seeds 2 and 3
  19 and 28 years, 45° and 90° 28 and 17 (the probe).
- Criterion 2: `a_frozen_sub_step_of_the_sea_surface_is_its_whole_sub_step`
  (debug and release): 285 cells solved, 213 under full ice, 51 open, 8
  upwelling, 229 under the inversion, 10 changing their piece, 1,456
  currents among them, 60 into them from the others, 1,258 from or into
  ice; 2.59 × 10⁻⁷ K from the whole sub-step from the start's pieces (2
  Newton iterations), 0 from the exact end (1), 1.85 × 10⁻⁷ K from a guess
  3 K low (4); the same pieces and states of the water. A second set
  (review round 1), the 45 ocean cells at or above `T_fz` next to a sea
  below it without the ice: 37 currents into them from cells under full
  ice, 33 other cells under full ice upwelling; within 9.21 × 10⁻⁸, 0 and
  3.53 × 10⁻⁷ K (2, 1 and 3 Newton iterations). With the water
  temperature `θ` of the other cells left out of the inflow or of the
  return (each in turn), the test fails.
- The answer and the fixed point (review round 1):
  `the_other_cells_answer_the_sea_surface_s_frozen_seas` (296 frozen seas,
  the sea surface's annual matrix not symmetric, a Z-matrix with positive
  row sums: relative residual 8.34 × 10⁻⁷, the answer ≥ 0 and at least
  0.713 K next to them); `partial_years_keep_the_sea_surface_s_periodic_state`
  (Earth's sea surface of 2,000 cells run to 10⁻⁶ K in 18 years: 232 frozen
  seas, one partial year, the next start within 2.97 × 10⁻⁷ K of the year's
  end).
- Criterion 3: `earth_stays_within_the_tolerance_of_its_periodic_state`
  (40,000 cells) 15 years, 3.39 × 10⁻⁵ K (bound 3 × 10⁻⁴ K; main 16 years,
  1.05 × 10⁻⁴ K); on 10,000 cells 14 years, 3.62 × 10⁻⁵ K;
  `the_coupled_state_is_within_the_tolerance_of_its_fixed_point` (40,000
  cells) 15 years, 5.81 × 10⁻⁴ K (bound 10⁻³ K; main 18, 9.49 × 10⁻⁵ K); on
  10,000 cells 14 years, 1.63 × 10⁻⁴ K (19, 6.98 × 10⁻⁵ K); Earth's loop
  never relaxed; `without_currents_it_is_the_energy_balance` 9 and 9 years,
  1.70 × 10⁻⁶ K (bound 10⁻⁴ K); the bounds tests pass, every list as on
  `main` (the scan of Earth and the 128 corners at seeds 1 to 3 above). The
  Climate stage's cost: the table above ("Measured"), `main` the same tree
  with the sea surface's partial years off.
- Images: the 60° planet's classes of seas and the difference of its
  annual means from `main`'s (`out/M4-33/maps/main-s60-10000-classes.png`,
  `branch-s60-10000-classes.png`, `branch-s60-10000-diff-main.png`): the
  frozen equatorial band and the open seas the same, one warm spot at the
  band's northern edge near 26° N, 110° E (4 cells more than 1 K, up to
  1.45 K). The CLI's Earth (10,000 cells, seed 1; `out/M4-33/cli-branch/`
  against M4-32's `out/M4-32/cli-branch/`): the July temperature map the
  same (the warm band just north of the equator, the dark winter south and
  the cold mountains); the monthly temperatures within 2.2 × 10⁻⁴ K, the
  winds 3.7 × 10⁻⁵ m/s, the currents 1.1 × 10⁻⁷ m/s and the monthly
  precipitation 2 × 10⁻⁵ relative of `main`'s, the 16 other fields bit for
  bit. Golden values recorded again after these checks (world-breaking:
  the sea surface, the moisture, the Climate stage's 30 fields, the CLI's
  30 climate fields).
- Criterion 4: `mise run ci` passes.

Review: 1 round, approved. The reviewer ran `mise run ci` and the
evidence again (the slow planets, the frozen sub-step, Earth's distances,
the maps and the CLI's world rebuilt from `main` and the branch, a timing
of the CLI's pipeline), checked the frozen sub-step row by row against the
whole sub-step and ran 11 mutations of it. Its findings, all minor or
nits: M4-34 did not cover the sea surface's cost that this ticket leaves
to it (M4-34 extended: the sea surface's partial years in its scope, a
criterion on the Climate stage's time, `Depends on` M4-33); the test of the
frozen sub-step never had another cell under full ice, so the water
temperature `θ` of the inflow and of the return went untested (a second
set of cells added; both mutations now fail it); no direct test of the
other cells' answer through the non-symmetric annual operator nor of the
fixed point (two tests added); the rows of each Newton iteration rebuilt
in full, where the energy balance's frozen sub-step builds its pattern
once (a nit, not changed: the reviewer found the cost acceptable at the
measured sizes, and the frozen seas' cost belongs to M4-34); and the
Crates line (fixed).

Follow-ups: none new (the cost: M4-34).

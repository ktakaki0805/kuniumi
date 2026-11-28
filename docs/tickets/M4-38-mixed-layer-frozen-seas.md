# M4-38 The frozen seas of the mixed layer on thin, fast and cold planets

- Status: done
- Milestone: M4
- Depends on: M4-37
- Crates: kuniumi-sim (stages/climate: energy_balance (the partial years' driver), sea_surface, sea_surface/two_layer, coupling and climate.rs (documentation), the tests of sea_surface, two_layer, coupling, moisture and the stage; the bounds tests' documentation in lib.rs), kuniumi-cli (tests: golden values, the warnings test's planet)
- Design: 気候モデル / 計算の流れ
- Decisions: D-08, D-22

## Goal

The periodic states of the two layers reach their tolerance on the thin,
fast and cold planets about as soon as the single layer's with its partial
years (M4-32 to M4-34).

## Scope

Found in M4-35's prototype (its "Findings", 5):
- The two layers run no partial years (M4-12: with the other cells held, a
  frozen sea's surface coupled to its air only through `γ` is bistable on
  the sea's ramp, whose ice–albedo feedback of about 70 W/m² over 1.8 K
  exceeds `γ + B` = 25.5 W m⁻² K⁻¹, so Earth's partial years did not
  settle).
- Without them: 8-hour days at 0.1 bar and obliquity 60° (10,000 cells,
  seed 1), the sea surface alone from its warm start 91 years (the single
  layer with partial years 33), the coupled loop 55; corner 96 of the bounds
  tests (1,500 km, 8-hour days, a 90-day year, 400 W/m², all ocean,
  10 bar) 99, 100 and 100 years at seeds 3, 1 and 2 (10 with the single
  layer's partial years), at the edge of `MAX_YEARS`.
- Measured again in M4-37 (the Climate stage on the two layers, the winter
  inversion on land only, `A` and `D` fitted again; its Result): the 60°
  planet's sea surface 61 years from its warm start (10,000 cells); corner
  96's coupled loop 89 to 91 years at seeds 1 to 60 on 1,000 cells, and
  corner 96 on an orbit of e = 0.6 without obliquity not periodic after
  100 years at seed 7 (the planet of `kuniumi-cli`'s warnings test).
  Earth's coupled loop runs 22, 23 and 23 years on 10,000, 40,000 and
  160,000 cells (15, 16 and 18 with the single layer), and the Climate
  stage takes 1.35, 1.53 and 1.79 times as long as before (29.9, 161.6 and
  936.9 s against 22.1, 105.7 and 523.0 s): the slowdown grows with the
  grid, and 650,000 cells, not measured, may take over an hour (review of
  M4-37, R1-3). These are the baseline of this ticket.

In:
- **The partial years of the two layers** (below, "The plan"): the frozen
  seas' surface and air nodes run partial years together, the other nodes
  held on their stepped cycle; after each the other cells answer the change
  of the frozen seas' air through the single layer's annual operator, and
  each ocean cell's air node is shifted with its cell, as the balance step
  shifts it. The single layer and the energy balance run their partial
  years bit for bit as before.
- Tests of the two layers' frozen sub-step, answer and periodic state; the
  test of the slow sea surfaces back on the two layers; the bounds tests
  (their lists and documentation measured again); the CLI's warnings test
  on a planet that still warns; the golden values of the two layers
  (world-breaking); the timing of the Climate stage; the documents.

Out:
- The ice's thickness and motion.
- The answer of the others through the two layers' own annual operator
  (prototype variant 1, below): measured, not taken.
- Making the Climate stage faster than the partial years make it (the
  growth of its cost with the grid, review of M4-37, R1-3): a follow-up
  if the timing of this ticket still shows it.

## Implementation notes

The ticket was `draft` ("To be refined after M4-37, with its measured
years"). Refined from a prototype on the ticket's branch (an environment
hook `PROTO_PY=<variant>` selecting the partial years of the two layers,
probe tests; not committed: the patch, its `README.txt` and the logs in the
git-ignored `out/M4-38/probe/`; release, this machine, several runs at a
time unless said).

### Why M4-12's partial years did not settle

The prototype reproduces M4-12's attempt (variant 3): the frozen seas'
surface and air nodes run their partial years with the other nodes held,
and the other cells answer the change of the frozen seas' **surface**
nodes through the single layer's annual operator `K = B a + D L + q + ū`
(the limit `γ → ∞`), their air nodes shifted with them. Earth's sea surface
(10,000 cells) is then not periodic after 100 years (last change 17.2 K),
its frozen seas 1,064 to 1,205 from one counted year to the next after the
third and each partial year changing them by 0.5 to 2.5 K, all ten run in
every counted year, as M4-12 found. Through `K` a
change of a frozen sea's surface acts on its neighbours as if its air
changed by as much; but under full ice the surface is joined to its air
only by `γ` (the ice's surface about 5 K under its air in the polar night),
and the air, which carries the transport, moves by much less. The answer
then cools (or warms) the open seas around the edge as much as the ice
surface itself, pushes them into the ice (or out of it), and the edge moves
a cell a partial year. Taking the change of the frozen seas' **air** nodes
instead (variant 2), whose change is what the atmosphere's diffusion
carries to the neighbours, settles every planet measured (below). The
bistability that M4-12 named is the model's own (the sea's ramp under its
air, which the neighbours' diffusion pins); the frozen sub-step with the
neighbours held follows it as the whole year does.

### The prototype's variants and numbers

Variants: 0, no partial years (`main`); 1, the answer through the two
layers' own annual operator `K₂` (`a B` at the surface nodes and on land,
`a γ` between the layers, the diffusion between the air nodes and land, the
advection and the annual-mean upwelling), the frozen nodes held, each node
shifted by its own answer; 2, the answer of the single layer's operator `K`
to the change of the frozen seas' air nodes, each air node shifted with its
cell (**the plan**); 3, as 2 on the change of the surface nodes (M4-12's);
4, the surface nodes alone, their air held, `K₂`; 5, no answer.

**The sea surface alone** from its warm start (years; the obliquities are
those of the planets of 8-hour days at 0.1 bar; the winds and currents of
the energy balance's state; "30 bare": the largest change of a monthly mean
over 30 more years without the step from the start of the last year):

| planet (10,000 cells) | 0 | 1 | 2 | 5 | 30 bare (2) |
| --- | --- | --- | --- | --- | --- |
| 60°, seed 1 | 61 | 24 | **19** | 43 | 2.0 × 10⁻⁴ K |
| 60°, seed 2 | 57 | 23 | **20** | | 6.3 × 10⁻⁵ K |
| 60°, seed 3 | 63 | 32 | **19** | | 4.2 × 10⁻⁵ K |
| 45°, seed 1 | 64 | 19 | **18** | | 9.4 × 10⁻⁵ K |
| 90°, seed 1 | 40 | 19 | **17** | | 1.9 × 10⁻⁴ K |
| 60° on 2,000 cells | 23 | 10 | **10** | | 1.1 × 10⁻⁴ K |
| Earth at 1,282 W/m² (snowball) | 5 | | **6** | | 2.7 × 10⁻⁸ K |
| Earth | 18 | 14 | **15** | 16 | |
| Earth on 40,000 cells | 19 | 16 | **17** | | |

(the single layer with its partial years, M4-37: 60° 25 years, on 2,000
cells 11, Earth at 1,282 W/m² 7). Variant 3 on Earth: not periodic after 100
years (above); variant 4 does not help corner 96 (below). Each variant-2
state is stable under the bare years. As the single layer's partial years
(the energy balance's "two limits", M4-15 and M4-32), they may stop on
another stable periodic state with less ice at the edge than the years
without them: 45° the same state (its months within 1.9 × 10⁻⁴ K of the
run without them); 90° two cells' annual means more than 1 K apart (up to
1.99 K); 60° at seeds 1, 2 and 3 154, 23 and 87 cells (up to 12.1, 4.0 and
7.5 K warmer; 15, 4 and 6 more seas open all year, of about 7,000; global
means +0.069, +0.013 and +0.034 K). Earth's state is the same: on 10,000
cells within 3.3 × 10⁻⁵ K of the run without partial years taken on to
10⁻⁵ K, on 40,000 cells within 7.3 × 10⁻⁵ K of that run to 10⁻³ K, the
seas' classes (open all year, frozen for a part, all year) identical.

**The coupled loop** (`coupling::coupled_run` on the two layers):

| planet | 0 | 1 | 2 |
| --- | --- | --- | --- |
| Earth, 40,000 cells | 23 | 19 | **19** (5.0 × 10⁻⁵ K from the loop on to 10⁻⁵ K without partial years) |
| corner 96, 1,000 cells, seeds 1, 2, 3 | 90, 90, 89 | 8, 10, 8 | **8, 10, 8** |
| the CLI's planet (corner 96, e = 0.6, 0°, seed 7) | 100, unsettled | 17 | **17** |

Corner 96 freezes over entirely (all 1,000 cells under ice all year): its
heat lies in the column of air of 10 bar (`C_air = p c_p / g` ≈ 8.0 ×
10⁸ J m⁻² K⁻¹) over a surface of ice that holds none, which settles over
many of its 90-day years; the balance step holds its seas (below `T_f`),
and the slow mode of the partial years (M4-34) takes the partial years left
at once (17 partial years in its 8 counted years at seed 1); with variant
4, which holds the air, 92 years.

**The bounds planets** (Earth, the 128 corners and the 6 orbit planets on
1,000 cells; a scan of the coupled loops; variant 0 reproduces M4-37's
scan exactly):

| | seed 1 | seed 2 | seed 3 |
| --- | --- | --- | --- |
| 0: years summed, relaxed | 1,686, 12 | 1,333, 7 | 1,679, 17 |
| 1 | 1,476, 12 | 1,238, 10 | 1,495, 16 |
| **2** | **1,479, 11** | **1,239, 10** | **1,493, 16** |
| 2: slowest | corner 16 in 77 | orbit 0 in 58 | corner 19 in 71 |

Every loop settles with every value finite. Variant 2 against 0: corner 96
8, 10 and 8 years (90, 90, 89), corner 64 15, 13 and 13 (67, 49, 61),
corner 51 15, 43 and 16 (35, 25, 47), Earth 15, 14 and 16 (22, 20, 20); at
seed 2 corners 49 and 51 and orbit 2 (Earth with obliquity 180°) relax and
take 33, 43 and 27 years (17, 25 and 13). Variant 1 relaxed Earth's loop at
seed 1 (17 years), which never relaxes; variant 2 does not.

**Cost.** The frozen sub-step assembles the frozen nodes' rows only, as
the single layer's (checked against the whole sub-step's system restricted
to them: within 1.2 × 10⁻⁵ K on Earth's 10,000 cells and 9.8 × 10⁻⁶ K on
the 60° planet's 2,000, the precision of the solves at the air nodes,
M4-12). One run at a time: the 60° planet's sea surface (10,000 cells)
95.8 s for 19 years and 142 partial years against 118.6 s for 61 years (a
partial year about a fifth of a year there); Earth's coupled loop on 40,000
cells 123.4 s for 19 years and 58 partial years against 117.9 s for 23
years (a partial year about a tenth of a coupled year): on Earth the
partial years cost about as much as the years they save, so the Climate
stage stays about as slow as after M4-37 (its growth with the grid is not
this ticket's; Out).

### The plan

**1. The driver** (`energy_balance.rs`, `run_partial_years`, "The partial
years"): generalised from cells to the model's nodes, the energy balance
and the single layer unchanged bit for bit (one node per cell):
- `FrozenSeasons` gains `frozen_nodes(&self, frozen: &[bool]) -> Vec<bool>`
  (the nodes that run the partial years, given the frozen seas; default the
  seas themselves) and `answer(&self, (others, annual), frozen, change) ->
  Vec<f64>` (the other nodes' shift for a change of the frozen nodes'
  annual means; default `frozen_answer`, as now).
- `run_partial_years` takes the state as nodes (`n` cells, then any more):
  the cycle, the shift, the frozen sub-steps' values and the change are of
  the frozen nodes (`FrozenSeas` over the nodes); the largest change for the
  stop is that of the frozen seas (the nodes that are cells); the slow mode
  (M4-34) compares the changes of all the frozen nodes.
- `FrozenStep::around_k` holds every node's values.

**2. The two layers' partial years** (`sea_surface/two_layer.rs`;
`SeaSurfaceModel` dispatches its `FrozenSeasons` and `partial_years` to
them with the mixed layer):
- `frozen_nodes`: each frozen sea and its air node.
- The frozen sub-step: the two layers' sub-step (`step_two_layer`)
  restricted to the frozen nodes' rows, assembled on them alone: the surface
  row `a (c_o/Δt + B + γ) + outflow + u` with `−a γ` towards its air and the
  upwind inflow from frozen seas in the matrix, the water from the other
  cells at `θ(T_j)` of their ends, the return of the other cells' upwelled
  heat, `s_i Σ_j u_j (θ(T_j) − T_fz)`, on the right-hand side and that of
  the frozen seas' own as the rank-one term; the air row `a (C_air/Δt + γ) +
  Σ_j D w_ij h_ij` with `−a γ` towards its surface, `−D w h` towards the air
  of frozen neighbours, and the other neighbours' diffusing nodes at their
  ends on the right-hand side (`h_ij` 1 between ocean cells, `2g/(1 + g)`
  towards land of share `g` at its start; M4-37); Newton's method on the
  surface nodes' pieces and the states of their water, from those of the
  guess; preconditioned by the hierarchy of the frozen nodes' rows of the
  two layers' symmetric sub-step matrix of open water, each month's levels
  made on its aggregates. With the other nodes at the whole sub-step's
  values it is the whole sub-step on the frozen nodes.
- `answer`: the single layer's `frozen_answer` (`K` with the frozen seas
  held) to the change of each frozen sea's air node (its diffusing node),
  and each other ocean cell's air node shifted with its cell, as the
  balance step shifts it (the parent module's "The mixed layer"); in the
  limit `γ → ∞` the single layer's partial years.
- At a periodic state the frozen nodes' partial year is their year, the
  answer 0, the fixed point kept.

**3. Tests** (`two_layer/tests.rs` unless said):
- `a_frozen_sub_step_of_two_layers_is_its_whole_sub_step` (as M4-33's, on
  Earth's two layers on 2,000 cells: the two sets of seas, from the start's
  pieces, the exact end and a guess 3 K low): within 2 × 10⁻⁵ K of the
  whole sub-step (the air nodes' solves, M4-12), the same pieces and states
  of the water.
- `the_other_cells_answer_the_two_layers_frozen_seas`: a change of 1 K of
  the frozen seas' air nodes and 0 at their surfaces: the cells' answer
  closes `K_oo δ' = −K_oh Δa` (residual within 10⁻⁵), every other ocean
  cell's air node shifted with its cell; a change of the surfaces alone
  moves no other node.
- `partial_years_keep_the_two_layers_periodic_state`: Earth's two layers on
  2,000 cells run to 10⁻⁵ K: one partial year, the next start within
  10⁻⁴ K of the year's end (the two layers' floor of about 10⁻⁶ K a year,
  M4-12; measured in the implementation).
- `the_two_layers_run_partial_years` replaces
  `the_two_layers_run_no_partial_years`: the same year of Earth's 2,000
  cells runs partial years and moves the frozen nodes; the energy
  balance's and the single layer's partial years unchanged (their golden
  values and tests).
- `sea_surface/tests.rs`: `slow_sea_surfaces_reach_a_stable_periodic_state`
  back on the two layers (`sea_model`; 40 years, 30 bare years within
  10⁻² K, as before; prototype: Earth at 1,282 W/m² 6 years, the 60° planet
  19 on 10,000 cells and 10 on 2,000), its comment and M4-37's limit
  removed; the comments of the tests that name the two layers' missing
  partial years.
- `coupling/tests.rs`: Earth's loop (40,000 cells, the stage's) settles
  within 40 years, never relaxed, within 10⁻³ K of the loop run on to
  10⁻⁵ K (`the_coupled_state_is_within_the_tolerance_of_its_fixed_point`,
  `earth_reaches_its_coupled_periodic_state`, `earth_s_loop_is_never_
  relaxed`); the scenario tests (the relaxed loop of corner 27, the final
  extrapolation of corner 70, the digest pause on Earth's 1,000 cells, the
  hottest orbit) keep a planet that shows their scenario, each checked by
  its mutant as in M4-37, re-found by a scratch scan of the bounds planets'
  traces where a scenario no longer shows.
- Every other test of the stage, the coupling, the moisture and the sea
  surface on the two layers measured again; the calibration
  (`earth_is_calibrated_with_its_coupled_climate`) and the frozen ocean
  (`the_frozen_polar_ocean_swings_as_observed`) within their bounds.
- Debug builds: every bound of a debug branch measured again; a debug-only
  bound that no longer holds is reported, not loosened silently.

**4. The bounds tests** (`lib.rs`): the lists stay empty if every planet
settles at seed 3 in release and debug builds (the prototype: all 135); the
documentation of the lists measured again (the scan at seeds 1 to 3 in the
Result).

**5. The CLI's warnings test** (`kuniumi-cli/tests/cli.rs`): its planet now
settles (17 years); a scratch scan for a planet of the v1 range whose
coupled loop does not settle within 100 years on 1,000 cells, all else
settling (the bounds planets at seeds 4 to 8, then the slow corners over
obliquities and eccentricities, as M4-37); if none, a planet with another
single warning, the test's expected warning changed with it.

**6. Golden values** (world-breaking: the two layers' iterates move with the
partial years, their fixed points stay), recorded again after the other
tests passed and the maps were viewed: the sea surface (10,000 cells, the
two layers), the moisture, the coupled mixed layer, the relaxed loop, the
hottest orbit, the stage's 30 fields and the CLI's 30 climate fields.
Unchanged: the energy balance's, the single layer's sea surfaces, the
circulation's of its temperatures, the currents', the CLI's other 16
fields, its sea level and the erosion's.

**7. Documents**: `energy_balance` ("The partial years": the nodes),
`sea_surface` ("The mixed layer": the partial years of the two layers, why
M4-12's did not settle, the measured years, the limitation removed),
`two_layer` (module), `coupling` ("The drive" and "Convergence": the scan's
numbers, "Cost"), `climate.rs` (the stage's cost), `lib.rs` (the bounds'
lists), the CLI's test, `docs/design-ja.md` (計算の流れ, item 3 and the
stage's paragraph: the two layers' partial years, corner 96), `CHANGELOG.md`
(Changed; World-breaking).

**8. Maps and timing**: the maps of M4-37's scratch renderer on the CLI's
worlds of seed 1 (40,000 cells) against `main` (the annual temperature and
its difference, the frozen ocean's seasonal range), to confirm that Earth's
climate is unchanged within the tolerance; the timing of the Climate stage
(release, one run at a time) on 10,000, 40,000 and 160,000 cells against
`main`; the 60° planet's sea surface and Earth's coupled loop against
`main`.

Size: the code about 350 lines (the driver 60, the frozen sub-step 200,
the answer and the dispatch 60, the hierarchy 30), the tests about 300, the
golden values about 120, the documents about 250: about 1,000 lines, more
than one ticket's usual 800, but one change that cannot land in parts (the
generalised driver has no use without the two layers' sub-step, and the
golden values change once).

## Acceptance criteria

- [x] The 60° planet's sea surface (8 h, 0.1 bar, 60°, 10,000 cells, seed
      1, release) with the two layers periodic within 40 years from its
      warm start and 30 more years without the step moving it by at most
      10⁻² K (`slow_sea_surfaces_reach_a_stable_periodic_state`; prototype
      19 years, 2.0 × 10⁻⁴ K); corner 96's coupled loop (1,000 cells) within
      20 years at seeds 1 to 3 (prototype 8, 10 and 8).
- [x] Earth's periodic states unchanged within their tolerance: the stage's
      coupled state (40,000 cells, seed 1) within 10⁻³ K of the loop run on
      to 10⁻⁵ K, never relaxed, within 40 years
      (`the_coupled_state_is_within_the_tolerance_of_its_fixed_point`;
      prototype 19 years, 5.0 × 10⁻⁵ K); M4-37's calibration and frozen
      ocean within their bounds.
- [x] The two layers' frozen sub-step within 2 × 10⁻⁵ K of the whole
      sub-step, their answer closing the others' balance, a periodic state
      kept (the tests of plan step 3); the energy balance's and the single
      layer's partial years unchanged bit for bit (their golden values).
- [x] Every planet of the bounds tests (1,000 cells, seed 3) finite and
      settled or listed with its warning; a scan at seeds 1 to 3 recorded
      in the Result; the CLI's warnings test on a planet that warns.
- [x] Golden values recorded again (the list of plan step 6) after the
      tests and the maps, the others unchanged; the Climate stage's timing
      on 10,000, 40,000 and 160,000 cells recorded against `main`; the
      design document's 計算の流れ updated.
- [x] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim climate
cargo test --release -p kuniumi-sim bounds
cargo test --release -p kuniumi-cli generate
```

The prototype's logs in `out/M4-38/probe/`; the maps in `out/M4-38/`.

## Result

What was done:
- `energy_balance`: `run_partial_years` runs on the nodes of a model's
  state; `FrozenSeasons` gains `frozen_nodes` (default the frozen seas) and
  `answer` (default `frozen_answer`); the stop compares the frozen seas'
  own nodes, the slow mode every frozen node. The energy balance and the
  single layer run as before, bit for bit (their tests and the energy
  balance's golden value unchanged).
- `sea_surface/two_layer`: `frozen_nodes_two_layer` (each frozen sea and
  its air node), `frozen_hierarchy_two_layer` (the frozen nodes' rows of
  the symmetric sub-step matrix of open water), `frozen_substep_two_layer`
  (the two layers' sub-step assembled on the frozen nodes' rows alone) and
  `answer_two_layer` (the single layer's `frozen_answer` to the change of
  the frozen seas' air nodes, each air node shifted with its cell);
  `sea_surface` dispatches its `frozen_substep`, `frozen_hierarchy`,
  `FrozenSeasons` and `partial_years` to them with the mixed layer.
- Tests: `two_layer/tests.rs` `a_frozen_sub_step_of_two_layers_is_its_
  whole_sub_step`, `the_other_cells_answer_the_change_of_the_frozen_seas_
  air`, `the_two_layers_run_partial_years` (replacing `the_two_layers_run_
  no_partial_years`) and `partial_years_keep_the_two_layers_periodic_state`;
  `slow_sea_surfaces_reach_a_stable_periodic_state` back on the two layers;
  `coupling/tests.rs` `a_frozen_thick_planet_settles_with_the_partial_years`
  (corner 96 within 20 years, review R1-2); the coupling's scenario tests
  measured again (below); the golden values; the CLI's warnings test on a
  new planet.
- Documents: `sea_surface` ("The periodic state", "The mixed layer": the
  partial years of the two layers and why M4-12's did not settle;
  "Limitations": corner 48 at obliquity 0°), `two_layer`, `energy_balance`
  ("The partial years"), `coupling` (the loop, "The drive", "Convergence",
  "Cost"), `climate.rs`, `lib.rs` (the bounds' lists), `docs/design-ja.md`
  (計算の流れ), `CHANGELOG.md` (Changed, World-breaking), the follow-up
  M4-39.

Deviations from the plan:
- **A regression off the bounds tests, accepted with the owner.** A scratch
  scan of 864 planets (corners 16, 17, 19, 48, 49, 51, 64 and 96 and orbit
  0 at obliquities of 0, 45, 60 and 90° and e = 0.0167, 0.3 and 0.6, seeds
  1 to 8, 1,000 cells; `out/M4-38/probe/cli_scan/`), made to find the CLI's
  new warnings planet, found 17 coupled loops that settled on `main`
  (relaxed, in 37 to 69 years) and no longer settle within 100 years, all
  corner 48 (1,500 km, 8-hour days, a 90-day year, 2,500 W/m², the most
  water, 0.1 bar) at obliquity 0° (2, 8 and 7 of 8 seeds at e = 0.0167,
  0.3 and 0.6; last changes 0.08 to 68 K): every counted year runs all ten
  partial years without their changes falling, the frozen seas between 39
  and 86 cells from one counted year to the next. The single layer's own
  partial years fail on it too (18 of the 24), so the weakness is the
  method's; at most one partial year a counted year settles seeds 1 and 7,
  at most two leaves 9 of 24 unsettled. 8 loops settle that did not
  (corner 96 at obliquity 0° and e = 0.6, every seed), 51 settle neither
  before nor after, and the years summed fall from 32,353 to 22,611. The
  owner accepted it as a limitation (recorded in `sea_surface`'s
  "Limitations", `CHANGELOG.md` and the design document) with the
  follow-up M4-39.
- The CLI's warnings test takes corner 48 at obliquity 90° (Earth's
  eccentricity) at seed 7, the owner's choice: no sea under ice, so its
  world is the same on `main` bit for bit (every field compared), its loop
  unsettled after 100 years (2.1 K) in both; its energy balance (4 years)
  and moisture settle, one warning.
- The coupling's scenario tests (each checked by its mutant in a scratch
  copy with trace hooks, `out/M4-38/scen/`): Earth on 1,000 cells no
  longer shows the digest pause's scenario (16 years unrelaxed with the
  pause and without), and of the bounds planets at seeds 1 to 3 only corner
  70 at seed 3 does: `an_extrapolation_is_not_taken_for_an_oscillation`
  takes it (6 years unrelaxed; without the pause relaxed from year 6, 10
  years). Corner 70 now settles in year 4, so `a_loop_that_settled_is_not_
  undone_by_its_final_extrapolation` cuts it at 5 years (it returns year 4;
  without the kept year, year 5 unsettled). Corner 27's relaxed loop keeps
  its years (relaxed from 5, 49 years; without the relaxation unsettled
  after 100, 3.4 × 10⁻² K), its last change moved by 1.1 × 10⁻⁸ K.
- The tests' bounds were set from the measurements, tighter than planned:
  the frozen sub-step within 10⁻⁵ K (planned 2 × 10⁻⁵), the periodic state
  within 10⁻⁵ K (planned 10⁻⁴); the answer is checked bit for bit against
  the single layer's `frozen_answer` instead of by its residual.
- Size: about 1,300 changed lines without the ticket files (the plan said
  about 1,000): the code with its documentation about 650, the tests about
  520, the golden values about 130.
- The hottest orbit's golden value is unchanged (no sea freezes there);
  `test_worlds` needed no change.

Evidence (release, this machine, unless said):

1. Criterion 1. `slow_sea_surfaces_reach_a_stable_periodic_state`: the 60°
   planet on 10,000 cells periodic in 19 years from its warm start, 30
   years without the step moving it by 2.02 × 10⁻⁴ K, the last by
   4.2 × 10⁻⁸ K; on 2,000 cells 10 years; Earth at 1,282 W/m² 6 years;
   debug (2,000 cells): 6 and 10. Corner 96's coupled loop on 1,000 cells
   in 8, 10 and 8 years at seeds 1 to 3 (the scan of the implementation,
   `out/M4-38/probe/traces_s*`; 90, 90 and 89 on `main`);
   `a_frozen_thick_planet_settles_with_the_partial_years`: 8 years at seed
   3, never relaxed, in release and debug (bound 20).
2. Criterion 2. `the_coupled_state_is_within_the_tolerance_of_its_fixed_
   point`: 19 years to 10⁻³ K, never relaxed, 4.3 × 10⁻⁵ K from the loop
   run on to 10⁻⁵ K (25 years), the air 6.1 × 10⁻⁶ K, the winds
   1.3 × 10⁻⁵ m/s. `earth_is_calibrated_with_its_coupled_climate`: 287.993
   K, `P₂` −28.011 K, worst band 4.16 K, 1.079 m/yr, 24.64 kg/m² (M4-37's to
   the printed digits); `the_frozen_polar_ocean_swings_as_observed`: 32.62
   K, −31.65 °C, +0.97 °C; `earth_s_coupled_loop_on_the_mixed_layer`: the
   fronts −2.20, −3.33, +2.47 and +5.11 K. The CLI's Earth world of seed 1
   on 40,000 cells (no erosion) against `main`'s: monthly temperatures within
   3.8 × 10⁻⁵ K, winds 5.5 × 10⁻⁶ m/s, currents 5.1 × 10⁻⁸ m/s, monthly
   precipitation 2.5 × 10⁻⁶ of the month's largest, the global means the
   same (287.9926 K, 1.0789 m/yr). Earth's sea surface alone in 16 years on
   40,000 cells (21 on `main`), within 3.3 × 10⁻⁵ K of the run without
   partial years taken on to 10⁻⁵ K on 10,000 cells (prototype).
3. Criterion 3. `a_frozen_sub_step_of_two_layers_is_its_whole_sub_step`:
   5.7 × 10⁻⁷ K (294 seas: 210 under full ice, 55 open, 7 upwelling, 8
   crossing a piece, 71 next to land of share below 1, 48 fed by others'
   currents) and 1.1 × 10⁻⁶ K (the edge, 45 seas), the same pieces and
   states of the water from each guess; `the_other_cells_answer_the_change_
   of_the_frozen_seas_air`: bit for bit the single layer's answer, up to
   0.988 K, every air node its cell's, the surfaces' change moving nothing;
   `partial_years_keep_the_two_layers_periodic_state`: one partial year,
   1.0 × 10⁻⁶ K; `the_two_layers_run_partial_years`: 7 partial years, 294
   seas and their air moved, 1,706 other cells answered (up to 2.89 K). The
   single layer's partial-year tests and the energy balance's golden value
   pass unchanged.
4. Criterion 4. The bounds tests pass at seed 3 in release and debug
   builds; the scan of the implementation at seeds 1 to 3: every loop settles,
   every value finite, 1,479, 1,239 and 1,492 years summed (1,686, 1,333
   and 1,679 on `main`), 11, 10 and 16 relaxed (12, 7 and 17); the slowest
   corner 16 in 77 (seed 1), orbit 0 in 58 (seed 2), corner 19 in 71 (seed
   3); at seed 2 corners 49 and 51 and orbit 2 relax and take 33, 43 and 27
   years (17, 25 and 13). The CLI's warnings test passes on its new planet.
5. Criterion 5. Golden values recorded after the tests above passed and
   the maps were viewed: the sea surface `0xC7D4_A244_64E6_D59D` (16 years),
   the moisture `0x93DC_0DA0_6005_9447`, the coupled mixed layer
   `0x59F5_9DA0_437B_7264` (16 years), the relaxed loop
   `0x6126_59CF_912A_370E` (49 years), the stage's 30 fields
   (`temperature_annual` `0x5394_E4A1_D8A0_CC09`) and the CLI's 30 climate
   fields (`temperature_annual` `0x04B9_AC6F_95E4_F7C4`); the energy
   balance's, the circulation's, the currents', the hottest orbit's, the
   erosion's, the CLI's 16 other fields and its sea level unchanged. Maps
   (`out/M4-38/40k/`, the CLI's worlds of seed 1 on 40,000 cells without
   erosion, branch against `main`, a scratch renderer; viewed):
   `temperature_annual.png` (240–307 K) zonal bands and the cold mountain
   belts as M4-37's; `temperature_annual_less_main.png` a smooth pattern of
   ±1 × 10⁻⁵ K with one spot of −3.3 × 10⁻⁵ K at a southern subtropical
   west coast; `seasonal_range.png` the frozen northern seas and the
   continental interiors swinging most, as M4-37's;
   `seasonal_range_less_main.png` within ±2.6 × 10⁻⁵ K, its largest values
   along the ice edges of 60–75° N and S and a few upwelling coasts, where
   the partial years act; `precipitation_annual_less_main.png` within
   1.5 × 10⁻⁵ m/yr. Timing of the Climate stage (`climate::climate` on the
   Earth-parameter world of seed 1 through the Crust stage, a scratch test,
   release, one run at a time, against `main` at 111fa79,
   `out/M4-38/probe/logs/timing_stage.log`): 10,000 cells 28.6 s (the
   coupled loop 16 years) against 29.8 s (22), 40,000 cells 163.9 s (19)
   against 160.4 s (23), 160,000 cells 957.1 s (19) against 927.6 s (23):
   0.96, 1.02 and 1.03 times, the energy balance 13 and the moisture 3
   years in both. On Earth the partial years cost about the years they
   save; the stage's growth with the grid (review of M4-37, R1-3) is
   unchanged (Out). The design document's 計算の流れ updated.
6. Criterion 6. `mise run ci` passes (22 min 48 s, after the review's
   fixes): fmt, clippy `-D warnings`, rustdoc, the browser build's lints,
   2,305 tests summed over debug and release (kuniumi-sim 656 in debug,
   577 s, and 650 in release, 319 s), MSRV 1.85.0, cargo-deny (advisories,
   bans, licences and sources ok).

Review: 1 round, approved. The reviewer re-ran `mise run ci` (24 min 7 s),
the criteria's tests, its own CLI worlds of seed 1 on 40,000 cells of the
branch and of `main` (every non-climate field the same bits, the climate
within the numbers above) and its own maps (`out/review/M4-38/`, viewed),
the CLI's warnings planet with both binaries (the same world), the
regression on corner 48 at obliquity 0°, four mutants of the two layers'
frozen sub-step (each caught by its test) and the scenario tests' mutants,
and a hash of the single layer's coupled loops (Earth, corners 96, 48 and
64, the 60° planet) equal to `main`'s. Findings, all fixed before landing:
R1-1 minor, `answer_two_layer`'s documentation did not say that the cells'
operator's advection carries the air's change downstream as the water's
(an approximation that leaves the periodic state unchanged; documented);
R1-2 minor, no committed test held corner 96 within 20 years (added
`a_frozen_thick_planet_settles_with_the_partial_years`); R1-3 nit, the CLI
test's comment named the planet before as "the planet below" (reworded);
R1-4 nit, a changelog line not wrapped (re-wrapped). `mise run ci` again
after the fixes: passes (22 min 48 s, 2,305 tests).

Follow-ups: M4-39 (partial years that do not settle; draft).

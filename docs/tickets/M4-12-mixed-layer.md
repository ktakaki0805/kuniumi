# M4-12 Sea-surface fronts: a mixed layer under the atmosphere

- Status: done
- Milestone: M4
- Depends on: M4-05
- Crates: kuniumi-sim (stages/climate)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

The sea surface keeps the sharp patterns of its currents and upwelling: cold
coastal bands along the eastern shores of the oceans and warm boundary
currents, with subtropical east–west contrasts of several kelvin as on Earth.

## Scope

In:
- M4-05 adds the heat of the currents and of coastal upwelling to the
  single-layer energy balance of M4-02, whose diffusion (the atmosphere's
  eddies) acts on the sea surface at the grid's scale: the anomalies spread
  over the diffusion length (about 3,000 km), so the subtropical west coasts
  of the Earth-parameter world are only 0.8–1.3 K colder than the east coasts
  (observed 4–8 K), and the cooling of a coastal cell shows as broad cool
  water (M4-05, Limitations).
- Found in M4-11 (accepted by the owner as a limit there): with the sea ice
  the water under ice stays at its freezing point (271.35 K) and the
  summers of the frozen seas are warmer, so in 45–65° N on the 40,000
  cells of the Earth-parameter world the eastern sides of the oceans are
  only 0.53 K warmer than the western sides (1.83 K before M4-11, when the
  western sides' water cooled below its freezing point; 45–65° S 2.47 K);
  M4-05's bound of 1 K there was lowered to 0.5 K. A mixed layer with
  sharp fronts may restore the contrast of the subpolar gyres.
- A mixed-layer temperature of its own under the atmosphere's, coupled by an
  air–sea heat flux, advected by the currents and cooled by upwelling, with
  the atmosphere diffusing only its own temperature; energy conserved.
- In this ticket (the split below, approved by the owner): the
  two-layer sea surface as an option of `SeaSurfaceModel` (a finite
  air–sea coupling `γ`), with its sub-step and its periodic state (warm
  start, balance step; the frozen sub-step and the partial years of the
  plan were dropped, Result), measured on M4-05's setup (the winds and
  currents of the energy balance alone).

Out:
- Sea ice itself (M4-11): kept as it is, its enthalpy split between the two
  nodes.
- The Climate stage and its coupled loop on the two layers, the
  recalibration of `A` and `D` on the coupled state, the golden values of
  the stage (world-breaking), the design document's rows: follow-up
  M4-35 (draft, below).
- The Ekman overturning's heat transport and equatorial upwelling (the cold
  tongue), which the barotropic currents of M4-04 lack: follow-up M4-36
  (draft).
- An air–sea coupling from the bulk formulas (wind- and
  temperature-dependent): not chosen by the owner (below).

## Implementation notes

Gaps found while refining (the ticket was `draft`): the structure of the two
layers (where the sunlight, the emission, the diffusion and the heat
capacities go), the air–sea coupling and its source, the heat capacities,
the sea ice and the winter inversion under two layers, the periodic-state
machinery of M4-15 to M4-34 (warm start, balance step, partial years) for a
state with more nodes than cells, the recalibration, the seasonal cycle,
the cost, the size.

A prototype outside the repository (`<scratchpad>/proto`, a copy of `main`
with a test-only module in `sea_surface`, not committed) measured the
numbers below on the Earth-parameter world of seed 1 (40,000 and 10,000
cells), with the winds and currents of the energy balance alone (M4-05's
setup), from the single layer's periodic state, by plain years (no balance
step) to 10⁻³ K.

### The model (design: 海面水温; 気温)

Each ocean cell has two nodes; land keeps one:

- the **surface** `T_o` (the mixed layer; under full ice the ice surface):
  the sunlight `Q (1 − α)`, the emission `A + B (T_o − T₀)` (Budyko's law is
  a fit to the surface temperature, NCC81), the enthalpy of M4-11/M4-28 less
  the column of air, the advection and the upwelling of M4-05;
- the **air** `T_a` above it: the column of air `C_air = p c_p / g` and the
  atmosphere's diffusion, with the shares of the winter inversion (M4-28) of
  its cell;
- coupled by the air–sea flux `γ (T_o − T_a)` (W/m²).

```text
a_i dH_o(T_o,i)/dt = a_i [Q_i (1 − α_i) − A − B (T_o,i − T₀) − γ (T_o,i − T_a,i)]
                     − advection − upwelling + return            (M4-05, on T_o only)
a_i C_air dT_a,i/dt = a_i γ (T_o,i − T_a,i) + D Σ_j w_ij h_ij (X_j − T_a,i)
a_i C_air dT_i/dt   = a_i [Q_i (1 − α_i) − A − B (T_i − T₀)] + D Σ_j w_ij h_ij (X_j − T_i)   (land)
```

with `X_j` the air node of an ocean neighbour and the node of a land one.
`H_o(T) = H(T) − C_air (T − T_m)`: the slopes `C_ocean − C_air` (the mixed
layer, `ρ_w c_w h` = 3.07 × 10⁸ J m⁻² K⁻¹ on Earth) in open water,
`L_ice / (T_m − T_fz)` (2.11 × 10⁸) on the sea's ramp and 0 under full ice
(the ice surface holds no heat; its row keeps `B + γ` on the diagonal). The
two nodes together hold exactly the cell's heat capacity of today, so as
`γ → ∞` the model is that of M4-05/M4-11/M4-28 (prototype, `γ` = 10⁵
W m⁻² K⁻¹: within 0.01 K of it on 10,000 cells). In a uniform state
`T_a = T_o`: the two layers only differ where transport acts, so the mean
state and its calibration move little (below).

Rejected: the emission from the air node (the two-layer form of J. J.
Barsugli & D. S. Battisti 1998), which in the mean state needs
`T_o − T_a = (Q (1 − α) + ocean heat) / γ`, about 8 K for 200 W/m²; and the
winter inversion on `γ` instead of the diffusion (the inversion separates
the surface from the air above, but land has no second node, and the
shares of M4-28 were fitted on the diffusion).

Over scales larger than `R √(D/γ)` (about 1,000 km on Earth) the air
follows the sea and the large-scale transport is that of today; below it a
sea-surface anomaly is damped by `γ + B` (W m⁻² K⁻¹) instead of by the
diffusion at the grid's scale (thousands of W m⁻² K⁻¹ per cell on 40,000
cells), so fronts and coastal bands stay sharp.

### The air–sea coupling `γ` (decided with the owner)

**`γ` = 23.4 W m⁻² K⁻¹** (the owner's choice, of the options below), the coefficient of the ocean's
equation in the coupled energy-balance model of J. J. Barsugli & D. S.
Battisti (1998, "The basic effects of atmosphere–ocean thermal coupling on
midlatitude variability", J. Atmos. Sci. 55, 477–493, Table 1 and Appendix
A): `λ_so = λ + 4 ε_a σ T̄_a³` with `λ` = 20 W m⁻² K⁻¹, the linearised
sensible and latent heat flux per kelvin of air–sea difference ("a
representative midlatitude value"), and the longwave exchange with
`ε_a` = 0.76 and `T̄_a` = 270 K (their `γ_a` = 10⁷ J m⁻² K⁻¹ for the column
of air is this model's `C_air`, 1.037 × 10⁷). The same for every planet
(as `κ` and `r_E`), a limitation for planets of other pressures (the
sensible part scales with the air's density) and of other temperatures (the
latent part grows by about 6 % a kelvin).

Alternatives: a larger, Haney-type coefficient (the linearised bulk
fluxes against a fixed air temperature, R. L. Haney 1971, "Surface thermal
boundary condition for ocean circulation models", J. Phys. Oceanogr. 1,
241–248; reanalysis fits of about 65–80 W m⁻² K⁻¹ at middle and high
latitudes, P. C. Chu et al. 1998, "On Haney-type surface thermal boundary
conditions for ocean circulation models", J. Phys. Oceanogr.), which
weakens the fronts (prototype, `γ` = 50, below); a smaller one, which
sharpens them but strains the calibration and the solver (`γ` = 10); or
`γ` from the bulk formulas of M4-06 (sensible `ρ_a c_p C_H U`, latent
`L C_E U dρ_sat/dT`, longwave), per cell and month from the winds and the
temperature: more physical (smaller over cold seas, larger over warm ones),
but the energy balance would then depend on the winds within the year and
its matrix on the temperature.

### The prototype's numbers (40,000 cells unless stated)

The block system below, Newton's method on the pieces and the return as
planned, a hierarchy per month (no prediction from the year before), plain
years from the single layer's periodic state until no monthly mean of any
node changes by more than 10⁻³ K. The west coasts' contrast is M4-05's
criterion 1 (annual-mean water temperature `max(T, T_fz)` of the
eastern-boundary less the western-boundary ocean cells), the calibration
M4-05's (mean surface temperature, `P₂`, worst 10° band against North &
Coakley), the seasonal ratio M4-02's criterion 2 (interior land against
open ocean, 30–60°), the frozen ocean's range that of M4-28 (ocean north of
70° N, warmest less coldest month).

| | single layer | `γ` = 50 | `γ` = 23.4 | `γ` = 10 |
| --- | --- | --- | --- | --- |
| 15–30° N, west − east coasts | −0.76 K | −1.73 K | −2.20 K | −2.85 K |
| 15–30° S | −1.33 K | −2.72 K | −3.36 K | −4.29 K |
| 45–65° N, east − west sides | +0.69 K | +2.07 K | +2.50 K | +2.78 K |
| 45–65° S | +2.58 K | +4.42 K | +5.10 K | +5.81 K |
| mean surface temperature | 287.90 K | 288.23 K | 288.27 K | 288.10 K |
| `P₂` coefficient | −28.37 K | −28.25 K | −28.81 K | −30.64 K |
| worst 10° band | 4.14 K | 4.44 K | 4.54 K | 6.77 K |
| interior / open-ocean range | 3.5–4.8 | 3.8–5.1 | 4.1–5.4 | 4.8–6.1 |
| frozen ocean north of 70° N, range | 33.5 K | 34.7 K | 37.1 K | 42.7 K |
| annual `T_o − T_a` | — | −7.7 to +6.8 K | −11.3 to +8.6 K | −15.6 to +10.9 K |
| years (plain) / s per year | 15 (stepped) / 4.4 | 33 / 7.7 | 35 / 8.4 | 41 / 13.2 |
| largest budget error of a sub-step | — | 1.2 × 10⁻⁶ W/m² | 2.4 × 10⁻⁷ W/m² | 0.15 W/m² (7 sub-steps unsettled after 50 Newton iterations) |

On 10,000 cells (another world) with `γ` = 23.4: −2.08, −3.47, +2.97 and
+6.97 K (single layer −0.56, −1.80, +2.38, +4.15), 288.43 K and −26.45 K
(288.31 K and −25.50 K; the energy balance alone 288.28 K and −26.41 K),
35 plain years at 1.47 s each (0.92 s single), budget within 5.9 × 10⁻⁷
W/m²; `γ` = 10⁵ reproduces the single layer within 0.01 K.

Maps (`out/M4-12/proto/40k/`, viewed): with one layer the anomalies are
broad, thousands of kilometres across (`sst_zonal_anomaly_single.png`);
with `γ` = 23.4 (`sst_zonal_anomaly_gamma23.4.png`) cold bands one or two
cells wide hug the west coasts of the continents at 10–35°, the western
boundary currents leave the east coasts as warm tongues at 35–45° N and
40–50° S with cold subpolar water just poleward of them (sharp fronts), and
the open ocean keeps its broad pattern. `air_sea_difference_gamma23.4.png`:
the sea is 1–3 K warmer than the air over the tropical and subtropical
oceans (the atmosphere carries their heat polewards), colder over the frozen
seas (2–3 K: the ice surface radiates under the air, a surface inversion of
its own), much colder along the upwelling coasts and much warmer over the
separated boundary currents. `sst_difference_gamma23.4.png`: up to 11.7 K
colder at the upwelling coasts, up to 8.7 K warmer at the boundary
currents, about 1 K warmer over the subtropical gyres.

The observed 4–8 K are not reached by any `γ`: the gyres of M4-04 are weak
(about 13 Sv), there is no cold tongue or Ekman transport (M4-36), `κ` is
provisional, and the criterion averages every coastal cell of a 15° band.
`γ` = 10 deepens the contrast by a further 0.6–0.9 K but moves `P₂` by
2.3 K and leaves sub-steps unsettled (the ice surface without heat
capacity alternates between pieces); `γ` = 23.4 keeps M4-05's calibration
bounds without fitting `A` and `D` again (the stronger `P₂` because the
atmosphere now needs an air–sea difference to take up the tropical heat).

### Discretisation

One block system per sub-step (backward Euler, the albedo and the shares at
the start of the sub-step), no splitting: unknowns `n + m` (`m` ocean cells,
the air nodes after the cells, in index order). The rows: the surface node
`a (c_o/Δt + B + γ) + outflow + u` on the diagonal, `−a γ` to its air node,
the upwind inflow; the air node `a (C_air/Δt + γ) + Σ D w h` on the
diagonal, `−a γ` to its surface node, `−D w h` to its neighbours' diffusing
nodes; land as today with its ocean neighbours' air nodes. Newton's method
on the surface nodes' pieces and frozen water exactly as M4-11 (the storage
term less `C_air T`); the return of the upwelled heat as the rank-one term of
`multigrid::bicgstab_rank_one` (M4-30). Preconditioner: the smoothed
aggregation of the symmetric block matrix of open water (no advection,
annual-mean upwelling; the air nodes and land aggregate, the surface nodes
are dominated by their masses and left to the smoother), the months' and the
iterations' matrices through `Multigrid::with_prolongators_of`, the
month's first hierarchy under ice or the inversion kept for the month as
M4-30. The global budget of a sub-step: absorbed − emitted − stored, the
stored heat `Σ a (H_o(T_o') − H_o(T_o)) + Σ a C_air (T_a' − T_a)` +
land's.

The monthly mean of a cell is that of its surface node (the SST, or the ice
surface under full ice; on land its node): `Temperature`, the circulation,
the moisture and the outputs keep their meaning and form. The air nodes are
internal state.

### The periodic state

The machinery of M4-15 to M4-34 stays per cell, the air nodes following
their cells (the step only accelerates the years: "a periodic state gives
`δ = 0` exactly ... whatever the step's approximations", M4-15):

- the warm start: the single layer's (`B a + D L + q + ū`, annual mean),
  each air node at its cell's temperature;
- the balance step: the single layer's (the `γ → ∞` limit of the block
  operator) on the surface nodes' drift, and each air node shifted by its
  cell's `δ`; held cells as today;
- the partial years: the frozen seas' surface and air nodes together, the
  other nodes Dirichlet values (the restricted block system); the others'
  answer per cell as today, their air nodes shifted with them (not kept:
  the two layers run no partial years, Result);
- the extrapolations act on the whole state vector (length-agnostic).

`Seasons`: the state is `n + m` long; the months' means, the year's record
of sub-step starts and the result's `Temperature` take the first `n`
entries where they are per cell. The single layer (`γ = ∞`) keeps its code
path and every golden value, bit for bit.

### API

`SeaSurfaceParams` gains `air_sea_coupling_w_m2_k: f64` (`γ`; `f64::INFINITY`
is the single layer, `earth()` keeps it until M4-35) and the constant
`AIR_SEA_COUPLING_W_M2_K = 23.4`. `SeaSurfaceModel` keeps its API; with a
finite `γ` its state vectors (`warm_start`, `substep`, `month`) hold `n + m`
values, with `SeaSurfaceModel::state_len()` and `cells_of(state) -> &[f64]`;
`SeaSurfaceBudget` gains `exchanged_w_m2` (the global air–sea flux).

### Tests (`sea_surface/tests.rs` or a new `sea_surface/two_layer_tests.rs`)

- `a_strong_coupling_is_the_single_layer`: `γ` = 10⁵ on 2,000 cells: the
  periodic state within 0.02 K of the single layer's (prototype 0.01 K on
  10,000).
- `the_air_and_the_sea_exchange_heat_by_hand`: a water world with `D` = 0,
  no currents, uniform insolation: one sub-step of open water, of the ramp
  and of full ice (zero capacity) against the closed form of the 2 × 2
  backward-Euler system of each cell.
- `currents_and_upwelling_act_on_the_mixed_layer`: one coastal cell with
  1 Sv (as `upwelling_cools_its_cell_and_returns_the_heat_by_area`): hand
  values of the block system on 2,000 cells without radiation.
- `the_two_layers_close_their_budget_in_every_substep` (criterion 3): Earth,
  10,000 cells, a year from the warm start, within 10⁻⁵ W/m² (prototype
  6 × 10⁻⁷).
- `a_frozen_sub_step_of_two_layers_is_its_whole_sub_step` and
  `partial_years_keep_the_two_layers_periodic_state` (as M4-33's; dropped
  with the partial years, replaced by `the_two_layers_run_no_partial_years`
  and `the_balance_step_shifts_each_air_node_with_its_cell`, Result).
- `earth_fronts_with_a_mixed_layer` (criterion 1), `earth_with_a_mixed_layer_
  stays_calibrated_and_seasonal` (criterion 2: M4-05's calibration bounds,
  M4-02's seasonal ranges), `earth_with_a_mixed_layer_converges`
  (criterion 2: within 40 years on 40,000 cells), on one shared run
  (`OnceLock`, 40,000 cells in release, 10,000 in debug).
- `extreme_planets_stay_finite_with_a_mixed_layer` (8 h at 0.1 bar, 240 h at
  10 bar, a water world, no ocean; 2,000 cells): finite, the budget closed.
- Panics on `γ` not positive (NaN included);
  `golden_fingerprint_of_earth_two_layer_sea_surface` (10,000 cells, seed
  1), recorded after the tests above and the images.
- Every existing test and golden value unchanged (the single layer).

### Images and timing

A scratch tool (outside the repository) renders into `out/M4-12/`
(40,000 cells): the departure of the annual SST from its 2° zonal mean for
the single layer and the two layers (±6 K, as `out/M4-05/`), their
difference, the annual air–sea difference `T_o − T_a`. Timing per model
year and of the periodic state at 10,000 and 40,000 cells (release).

### Size and the split (approved by the owner)

The whole of M4-12 as drafted (the model, its periodic state, the Climate
stage on it with `A` and `D` refitted and its golden values) is about 2,300
lines: the block sub-step, frozen sub-step and their documentation about
900, the periodic-state plumbing about 200, the tests about 800, the
coupled loop and stage about 150, documents the rest. Split, as the owner
approved:

- **M4-12** (this ticket): the two-layer sea surface as an option, its
  periodic state, its tests and the criteria on M4-05's setup; not
  world-breaking (the Climate stage unchanged); about 1,500 lines, over the
  guideline because the criteria need the model and its periodic state
  together (as M4-05's 2,200).
- **M4-35** (draft, depends on M4-12): the Climate stage and its coupled
  loop on the two layers (`SeaSurfaceParams::earth()` takes `γ`), `A` and
  `D` fitted again on the coupled state to M4-17's targets, the bounds
  tests, the golden values (world-breaking), the timing, the design
  document (rows 気温 and 海面水温, 較正).
- **M4-36** (draft, depends on M4-35): the Ekman overturning's heat
  transport and equatorial upwelling (the cold tongue).

### Limitations (documented in the module)

- `γ` is constant: one midlatitude value for every sea and planet.
- The air node has no radiation of its own; the emission stays a function
  of the surface temperature (Budyko's fit).
- The winter inversion stays on the diffusion; with two layers the surface
  is already separated from the transport by `1/γ`, so over the frozen sea
  the two may count the inversion twice (the prototype's frozen ocean north
  of 70° N swings by 37.1 K against 33.5 K with one layer, observed about
  33–34 K): left to M4-35, which fits the Climate stage again.

## Acceptance criteria

- [ ] Earth (the Earth-parameter world of seed 1, 40,000 cells in release,
      10,000 in debug; the winds and currents of the energy balance alone):
      with `γ` = 23.4 W m⁻² K⁻¹ the subtropical west coasts are colder than
      the east coasts by at least 1.5 K in 15–30° N and 2.5 K in 15–30° S,
      on 40,000 and on 10,000 cells (prototype: 2.20 and 3.36 K; 2.08 and
      3.47 K; the single layer, printed for comparison, 0.76 and 1.33 K),
      and the eastern sides of the oceans warmer than the western ones by
      at least 1 K in 45–65° N and in 45–65° S (2.50 and 5.10 K; 2.97 and
      6.97 K) (`earth_fronts_with_a_mixed_layer`).
- [ ] The criteria of M4-02 and M4-05 still met by the two layers: every
      10° band within 5 K of North & Coakley's fit, the `P₂` coefficient
      within 1 K of −28.0 K and the mean surface temperature within 1 K of
      288.0 K (40,000 cells; on 10,000 within 2 K and 0.5 K of the energy
      balance alone), continental interiors swinging at least twice as much
      as open oceans in every qualifying band, periodic within 40 years on
      40,000 cells, the extreme planets finite.
- [ ] Energy conserved per sub-step: the global budget closes to 10⁻⁵ W/m²
      in every sub-step of a year (Earth, 10,000 cells); the exchange by
      hand; the strong coupling within 0.02 K of the single layer.
- [ ] Maps in `out/M4-12/` viewed and described against `out/M4-05/`'s;
      timing recorded; golden fingerprint of the two layers recorded; every
      existing golden value unchanged.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim sea_surface
cargo test -p kuniumi-sim sea_surface
```

Sea-surface temperature maps rendered to `out/M4-12/` and compared with those
of `out/M4-05/`.

## Result

What was done:
- `kuniumi-sim::stages::climate::sea_surface`: `SeaSurfaceParams::
  air_sea_coupling_w_m2_k` (`γ`; `f64::INFINITY`, the single layer, in
  `earth()`), `AIR_SEA_COUPLING_W_M2_K` (23.4 W m⁻² K⁻¹, Barsugli &
  Battisti 1998), `with_mixed_layer`, `has_mixed_layer`;
  `SeaSurfaceModel::state_len`, `air_node`, `state_of`;
  `SeaSurfaceBudget::exchanged_w_m2`; the module documentation's "The
  mixed layer" (the model, `γ` and its source, the time stepping, the
  periodic state, the measured numbers) and two new limitations. With a
  finite `γ`, `substep`, `month`, `warm_start` and the periodic state work
  on the state of the two layers; the single layer keeps its code path,
  bit for bit.
- New `sea_surface/two_layer.rs` (crate-internal): the air nodes, the
  operator of the two layers (diffusion between the diffusing nodes, the
  coupling `a γ`, the advection between the surface nodes, the masks of
  frozen water and the shares of the winter inversion), the sub-step
  (Newton's method on the surface nodes' pieces, the return inside
  BiCGSTAB), the month with the year before's prediction, the start and
  the balance step; 16 tests in `sea_surface/two_layer/tests.rs`.
- `test_worlds::sea_model_with`; `stages/climate.rs` says what exists;
  `CHANGELOG.md` (Added); follow-ups M4-35 and M4-36 (drafts) in
  `docs/tickets/README.md`.

Deviations from the plan:
- **No partial years with the mixed layer.** Run as planned (the frozen
  seas' surface and air nodes in their own years, the other nodes held,
  through a generalisation of `energy_balance::run_partial_years`), the
  frozen sub-step matched the whole sub-step within 10⁻⁷ K and kept a
  periodic state, but on Earth's 10,000 cells the partial years never
  settled: each moved the ice edge by a cell, ten a counted year, and the
  counted years changed by about 20 K for 100 years (traced in a scratch
  copy; plain years and the balance step alone settle). The surface of a
  sea, coupled to the air only through `γ`, freezes or melts with its own
  ice–albedo feedback (full ice takes about 70 W/m² of sunlight, more than
  `(γ + B)` times the sea's ramp of 1.8 K) once its neighbours are held.
  So `Seasons::partial_years` returns 0 with the mixed layer, the
  generalisation and the frozen sub-step of the two layers were removed
  (the energy balance is unchanged), and the tests
  `a_frozen_sub_step_of_two_layers_is_its_whole_sub_step` and
  `partial_years_keep_the_two_layers_periodic_state` became
  `the_two_layers_run_no_partial_years`. Earth settles in 18 years on
  40,000 and on 10,000 cells; 8 h at 0.1 bar on 2,000 cells in 21 years
  (12 with the partial years). Recorded in M4-35's scope.
- The by-hand tests compare within 10⁻⁵ K, not 10⁻⁹: BiCGSTAB stops at a
  residual of 10⁻¹⁰ of right-hand sides of about `C T/Δt` ≈ 10⁵ W/m² a
  row, which leaves an air node (diagonal `C_air/Δt + γ` ≈ 39 W m⁻² K⁻¹)
  up to about 10⁻⁵ K off (measured 2.9 × 10⁻⁷ and 1.2 × 10⁻⁶ K). For the
  same reason the years' changes stop falling at about 10⁻⁶ K (two-layer
  reference runs to 10⁻⁵ K).
- The return of the upwelled heat is the rank-one term of
  `bicgstab_rank_one` in every sub-step of the two layers (no
  Sherman–Morrison vectors).
- API: `with_mixed_layer`, `has_mixed_layer`, `air_node` and `state_of`
  instead of `cells_of`; the tests' names as listed below, with
  `the_balance_step_shifts_each_air_node_with_its_cell` added.

Evidence:

1. Criterion 1 (`earth_fronts_with_a_mixed_layer`), annual water
   temperature of the eastern-boundary less the western-boundary ocean
   cells, release, 40,000 cells: 15–30° N 296.74 against 298.95 K
   (−2.20 K; single layer −0.76 K), 15–30° S 296.60 against 299.96 K
   (−3.36 K; −1.33 K), 45–65° N 278.22 against 275.72 K (+2.50 K;
   +0.69 K), 45–65° S 279.95 against 274.86 K (+5.10 K; +2.58 K). Debug,
   10,000 cells (another world): −2.08 K (single layer −0.56 K), −3.47 K
   (−1.80 K), +2.97 K (+2.38 K), +6.97 K (+4.15 K).
2. Criterion 2. `earth_with_a_mixed_layer_stays_calibrated` (release,
   40,000 cells): mean surface 288.267 K, `P₂` −28.813 K, worst band
   4.54 K (single layer 287.899 K, −28.374 K, 4.14 K; energy balance alone
   288.014 K, −28.003 K, 3.66 K); debug, 10,000 cells: 288.427 K and
   −26.454 K against the energy balance alone's 288.332 K and −26.182 K
   (within 0.10 K and 0.27 K; bounds 0.5 K and 2 K), worst band 5.62 K
   (single layer 5.61 K; the 10,000-cell world is not the calibration's).
   `earth_with_a_mixed_layer_swings_with_the_seasons`: interior land
   against open ocean, ratios 4.34, 4.13, 5.41, 5.29 and 5.27 in the five
   qualifying bands (60–50° S, 50–40° S, 30–40° N, 40–50° N, 50–60° N;
   10,000 cells: 5.41 and 4.93 in two); the frozen ocean north of 70° N
   swings by 37.12 K (single layer 33.51 K; 10,000 cells 33.81 against
   28.86 K). `earth_with_a_mixed_layer_converges`: 18 years, last change
   8.0 × 10⁻⁴ K (10,000 cells: 18 years, 8.4 × 10⁻⁵ K). `extreme_planets_stay_finite_
   with_a_mixed_layer` (2,000 cells): 8 h at 0.1 bar 21 years, surface
   169.3–330.2 K, a year's budget within 1.5 × 10⁻⁶ W/m²; 240 h at 10 bar
   8 years, 251.0–296.3 K, 4.6 × 10⁻⁷; a water world 17 years,
   247.0–310.5 K, 8.2 × 10⁻⁷; no ocean 4 years, 192.3–253.3 K, 7.4 × 10⁻⁹;
   all converged.
3. Criterion 3. `a_cell_and_its_air_exchange_heat_by_hand`: open, ramp and
   full-ice cells within 2.9 × 10⁻⁷ K of Cramer's rule, the exchange
   4.560632 against 4.560630 W/m², the budget within 10⁻⁵ W/m².
   `upwelling_cools_the_mixed_layer_and_returns_the_heat_by_area`: cell c
   289.847723874 K against 289.847723823 K, its air 289.909051218 against
   289.909050026 K, every other node within 10⁻⁵ K of its share, the
   planet's heat within 6.8 × 10⁻⁵ of the heat moved.
   `the_advection_of_the_mixed_layer_conserves_heat_in_a_closed_basin`: a
   year of advection and exchange, heat drift 2.6 × 10⁻¹¹ while moving
   temperatures by 14.27 K, every node within the start's range.
   `the_two_layers_close_their_budget_in_every_substep` (Earth, 10,000
   cells, a year): largest imbalance 7.9 × 10⁻⁷ W/m², upwelling up to
   1.66 W/m², exchange up to 6.25 W/m², at most 7 Newton iterations.
   `a_strong_coupling_is_the_single_layer` (`γ` = 10⁵, 2,000 cells):
   5.4 × 10⁻³ K (10 and 14 years). Besides,
   `the_balance_step_shifts_each_air_node_with_its_cell` (bit for bit, 1,730
   of 2,000 cells shifted, by up to 1.85 K) and
   `the_two_layers_run_no_partial_years` (290 frozen seas, 0 partial
   years, the single layer runs them). Mutants (a scratch copy): the
   surface node with the cell's whole heat capacity fails the by-hand,
   basin and step tests; air nodes not shifted by the step fails the
   step's test; the exchange without the cell's area fails both by-hand
   tests.
4. Criterion 4. Maps in `out/M4-12/40k/` from a scratch copy of the
   branch with a test-only renderer (the real API; RdBu, land grey),
   viewed: `sst_zonal_anomaly.png` against `sst_zonal_anomaly_single.png`
   (departure of the annual water temperature from its 2° zonal mean,
   ±6 K; the single layer's as `out/M4-05/`): with the mixed layer cold
   bands one or two cells wide hug the west coasts of the continents from
   about 10° to 35° in both hemispheres, the western boundary currents
   leave the east coasts as dark-red tongues at 35–50° with dark-blue
   subpolar water just poleward of them (sharp fronts), and the open ocean
   keeps the broad pattern of the single layer, whose anomalies spread over
   thousands of kilometres. `difference_from_single.png`: −11.7 K at the
   upwelling coasts, +8.7 K at the separated boundary currents, about +1 K
   over the subtropical gyres. `air_sea_difference.png` (annual
   `T_o − T_a`, −11.3 to +8.6 K): the sea 1–3 K warmer than its air over
   the tropical and subtropical oceans, 2–3 K colder over the frozen seas
   poleward of about 60°, much colder along the upwelling coasts and much
   warmer over the boundary currents. `sst_annual.png`, `sst_m01.png`,
   `sst_m07.png` (268–306 K): zonal bands with the warmest water in the
   middle of the large ocean, the thin cold strip along its eastern shore,
   the southern subtropics warmer in January and the northern in July.
   The prototype's maps (`out/M4-12/proto/40k/`) are the same. Timing
   (release, this machine): 10,000 cells, a year from the warm start
   1.15 s (single layer 1.04 s), the periodic state in 18 years 16.8 s
   (14 years, 10.3 s); 40,000 cells 7.20 s (4.69 s), 18 years 92.9 s
   (15 years, 52.8 s): 1.6 to 1.8 times the single layer.
   `golden_fingerprint_of_earth_two_layer_sea_surface`:
   `0xB189_DAF5_FD7F_022F` (10,000 cells, 18 years), recorded after the
   tests above passed and the maps were viewed, the same in debug and
   release; every existing golden value unchanged (`mise run ci`).
5. `mise run ci` passes (18 min 46 s): fmt, clippy `-D warnings`,
   rustdoc, the browser build's lints, 2,291 tests summed over debug and
   release (kuniumi-sim 649 in each), MSRV 1.85.0, cargo-deny (advisories,
   bans, licences and sources ok); every existing golden value unchanged.

Review: 1 round, approved. The reviewer re-ran `mise run ci` (19 min 11 s,
2,291 tests), the criteria's tests in release, every number of criteria 1
and 2 with its own renderer and coast classification through the public
API at 40,000 and 10,000 cells, rendered and viewed the maps
(`out/review/M4-12/`), re-derived the 2 × 2 and upwelling closed forms, and
checked a mutant without the inversion's shares (caught by
`a_strong_coupling_is_the_single_layer` and the golden test). Findings, all
fixed before landing: R1-1 minor, the Scope and the plan's test list still
named the frozen sub-step and the partial years (amended to point to the
Result; the deviation is also reported to the owner); R1-2 nit, the step's
damping acts per node, so an air node's shift may be damped apart from its
cell's (documented); R1-3 nit, `coupling` renamed `coupling_w_m2_k`; R1-4
nit, a long comment line rewrapped and `h_ij` defined in the module's
formula.

Follow-ups: M4-35 (the Climate stage on the mixed layer, with `A`, `D`,
the inversion's share and the partial years of the thin, fast planets),
M4-36 (the cold tongue).

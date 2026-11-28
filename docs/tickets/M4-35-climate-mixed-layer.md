# M4-35 The coupled loop on the mixed layer

- Status: done
- Milestone: M4
- Depends on: M4-12
- Crates: kuniumi-sim (stages/climate: sea_surface, coupling, energy_balance)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

The coupled loop of the sea surface, the winds and the currents (M4-17)
runs on the two layers of M4-12 and settles on every planet of the bounds
tests: the balance step of the two layers closes the column's energy, and
the circulation is made from the sea-level air temperature. The Climate
stage keeps the single layer until M4-37.

## Scope

Drafted as "The Climate stage on the mixed layer"; split while refining
(the plan below, approved by the owner on 2026-11-28), after the
prototype found that M4-12's balance step of the two layers diverges on
thick atmospheres and that, with the sea-surface temperature driving the
circulation, the coupled loop of 12 hot, thick corners and an orbit planet
does not settle (below, "Findings").

In:
- The balance step of the two layers on the drift of the column's energy
  (finding 1).
- The monthly sea-level air temperature of the two layers (the air node
  over the ocean, the cell on land).
- The coupled loop on the two layers: the sea surface's parameters as an
  argument of the crate-internal loop, the step's damping sized by the
  model's state, the circulation, the currents' stress and the upwelling
  made from the sea-level air temperature (finding 2); `Coupled` keeps
  that temperature.
- Tests, maps and timing of Earth's coupled loop on the two layers; a
  scratch scan of the bounds planets with them; the two layers' golden
  values; the documents of these changes.

Out:
- The Climate stage on the two layers: `SeaSurfaceParams::earth()` taking
  `γ`, the frozen ocean's inversion, `A`, `D` and `U_g` fitted again, the
  bounds tests, the stage's golden values (world-breaking): M4-37 (draft,
  with the owner's decisions).
- An acceleration of the two layers' frozen seas on thin, fast and cold
  planets (the partial years of M4-32 to M4-34 do not run with two
  layers): M4-38 (draft).
- The cold tongue and the Ekman overturning (M4-36).

## Implementation notes

The ticket was `draft` ("To be refined after M4-12, with its measured cost
and convergence"). A prototype (a copy of `main` at a6110e9 with
environment hooks and probe tests, not committed: the patch, its
`README.txt` and the logs in the git-ignored `out/M4-35/probe/`) measured
the numbers below: release, this machine, several runs at a time (the
times are rough), the Earth-parameter world of seed 1 through the Crust
stage, `γ` = 23.4 W m⁻² K⁻¹ in `SeaSurfaceParams::earth()`, and the step's
damping of the coupled loop sized by the model's state (`n + m`; with
`StepDamping::new(n)` the two layers index out of range).

### Findings

**1. The balance step of the two layers on thick atmospheres.** The bounds
tests' planets (Earth, the 128 corners and the 6 orbit planets; 1,000
cells, seed 3) with the two layers: the coupled loop of corner 112
(1,500 km, gravity 1.26 m/s², 8-hour days, a 90-day year, 2,500 W/m², all
ocean, 10 bar) runs away from year 2 (changes of 6, 6, 10, 17, 28, … K) and
panics in the circulation ("the circulation needs finite positive
temperatures"; monthly means above 2,000 K by year 26, below 0 K in year
29). Without the balance step its plain years settle in 29
years; without the relaxation or the extrapolation it still runs away; the
single layer settles in 15. The cause: M4-12's step shifts each cell by
the single layer's annual operator from the drift of its surface node
weighed by the cell's whole heat capacity `C = (C_ocean − C_air) + C_air`
(`EnergyBalance::drift`), as if the air node drifted with it. On corner
112 `C_air = p c_p / g` = 10⁶ × 1004 / 1.26 = 8.0 × 10⁸ J m⁻² K⁻¹ is 2.6
times the mixed layer's 3.07 × 10⁸ and the air node follows its sea in
`C_air / γ` ≈ 1.1 years, longer than the 90-day year: the step takes the
surface's drift for 3.6 times the column's energy and overshoots. With the
drift of the column's energy instead,

```text
drift_i = a_i φ(z_i) [(C_i − C_air)(y_o,i − x_o,i) + C_air (y_a,i − x_a,i)] / P
```

(`x`, `y` the year's start and end, `o` the surface node and `a` the air
node, `φ` and `z_i = B P / C_i` the single layer's memory weight; on land
and with one layer the single layer's drift, bit for bit; 0 at a periodic
state, so the fixed points stay), corner 112 settles in 14 years, never
relaxed, and no planet runs away. Earth's 40,000 cells are unchanged to
the printed digits (`C_air` is 3 % of the column).

**2. The circulation of the sea surface on hot, thick planets.** With the
column's drift, 12 corners and an orbit planet still do not settle within
the 100 years (last change 0.12 to 90 K): 81, 83, 85, 87, 89, 91, 93 and 95
(13,000 km, 2,500 W/m², 10 bar, without water: their seas are the cells
at the sea level), 116, 118, 124 and 126 (1,500 km, 240-hour days,
2,500 W/m², all ocean, 10 bar) and orbit 1 (obliquity 90°, e = 0.99,
400 W/m², 240-hour days, 10 bar); every one settles with the single layer
(corner 85 in 4 years). On corner 85 (240-hour days: `D` = 1,000 `D⊕`,
an almost isothermal atmosphere) the single layer's monthly means span
369.6–370.2 K; with the two layers its seas' surfaces spread over the
years to 297–383 K, held to their air only by `γ` = 23.4, and the
circulation, made from the cells' sea-level temperatures (the sea
surface's, M4-12), turns those contrasts into thermal highs and lows whose
winds move the upwelling, the feedback of M4-17, which the smoothing of
the thermal anomaly no longer damps at these contrasts. Without the step
the loop still changes by 8.7 K after 100 years; `γ` = 1,000 settles
corner 85 in 5 years, `γ` × `p / p⊕` (234 at 10 bar) settles 81, 83, 85, 116 and 124 but not 89 and 91 (0.20 and
1.9 K). With the **circulation made from the sea-level air temperature**
(the monthly mean of the air node over the ocean, of the cell on land; the
design's "海面気温" of the row 気圧帯) every planet settles:

| 1,000 cells | seed 3 | seed 1 | seed 2 |
| --- | --- | --- | --- |
| settled (of 135) | 135 | 135 | 135 |
| coupled years summed | 2,053 | 2,049 | 1,747 |
| slowest | corner 96 in 99, 19 in 69, 64 in 62 | 96 in 100, 16 in 77, 64 in 69 | 96 in 100, orbit 0 in 58, 64 in 49 |

(the single layer: Earth and the 128 corners 1,461, 1,116 and 1,473 years
summed at seeds 1–3 in M4-33, corner 96 in 10 years); the 14 planets of findings 1 and 2 in 5 to 36 years at seed 3,
Earth in 19, 21 and 19. With one layer the air temperature is the cell's,
so the single layer's loop is unchanged (the prototype's single layer
gives the same numbers on Earth's 40,000 cells).

**3. Earth (40,000 cells), its coupled state** (A and D in W/m² and
W m⁻² K⁻¹; "air" the circulation from the air temperature and the column's
drift; the fronts are M4-05's criterion 1 as in M4-12: west less east
coasts in 15–30° N and S, east less west sides in 45–65° N and S):

| | years | mean | `P₂` | worst band | precipitation | fronts |
| --- | --- | --- | --- | --- | --- | --- |
| single layer (`main`) | 15 | 288.013 K | −27.848 K | 4.18 K | 1.082 m/yr | −0.80, −1.36, +0.83, +3.00 K |
| two layers, `g` = 0.5, 203.0 / 0.549 | 28 | 288.340 | −28.189 | 4.72 | 1.138 | −2.07, −3.07, +2.66, +5.71 |
| no shares at sea (below), air, 203.0 / 0.549 | 22 | 288.224 | −28.153 | 4.35 | 1.124 | −2.23, −3.37, +2.53, +5.21 |
| no shares at sea, air, 203.3 / 0.550 | 21 | 288.010 | −28.245 | 4.08 | 1.111 | −2.22, −3.37, +2.48, +5.13 |
| the same, `U_g` = 1.5 m/s | 21 | 288.010 | −28.245 | 4.08 | 1.085 | (the same) |
| `g` = 0.7, air, 203.4 / 0.551 | 23 | 287.998 | −28.238 | 4.27 | 1.113 | −2.19, −3.34, +2.45, +5.16 |
| `g` = 0.5, air, 203.6 / 0.562 | 22 | 287.990 | −28.213 | 4.48 | 1.112 | −2.17, −3.32, +2.54, +5.20 |

The fits of `A` and `D` are one step from the sensitivities measured
without the air drive (`∂T̄/∂A` −0.74 K per W/m², `∂P₂/∂D` +0.36 K per
0.01, `∂P₂/∂A` −0.42 K, `∂T̄/∂D` +0.07 K); the air drive moved `P₂` by
−0.24 K, so the final fit (M4-37) lands near 203.4 and 0.557. M4-12's fronts
hold in the coupled state. The precipitation rises with the sea surface,
1–3 K warmer than its air over the tropical oceans, from which the bulk
formula evaporates: 1.11 m/yr after the fit of `A` and `D`, just out of
1.0 ± 0.1; the moisture's gust speed `U_g` (M4-06, 2 m/s) at 1.5 m/s gives
1.085. On the 10,000 cells of debug builds (another world, no shares at
sea, air, 203.3 / 0.550, `U_g` 1.5): 21 years, 288.19 K, −25.99 K,
0.927 m/yr (the single layer 14 years, 288.41 K, −25.01 K, 0.927).

**4. The frozen polar ocean** (north of 70° N, the 972 ocean cells under
full ice in their coldest month; coldest and warmest month area-weighted;
M4-28's test bounds in release: 30–36 K, coldest at most −28 °C, warmest
at most +0.5 °C; observed at NP-7 and NP-8 about 33–34 K, −32 to −34 °C,
about 0 °C):

| | range | coldest | warmest | south of 70° S |
| --- | --- | --- | --- | --- |
| single layer (`main`) | 32.76 K | −32.61 °C | +0.16 °C | 25.27 K |
| (a) `g` = 0.5 kept, fitted | 36.52 | −35.52 | +1.01 | 30.10 |
| (b) `g` = 0.7, fitted | 33.70 | −32.77 | +0.93 | 27.76 |
| (c) no shares at the ocean's air nodes, fitted | 32.91 | −31.98 | +0.93 | 25.55 |

(c) sets the shares `g_i` of the ocean cells to 1 in the two layers'
diffusion (the edge between an ocean cell and dark snow on land takes the
harmonic mean of 1 and the land's share): over the sea the separation of
the ice's surface from the transport is the air–sea coupling `1/γ` (the ice
surface about `E/(γ + B)` ≈ 5 K under its air in the polar night), over
land the share of M4-28, each counted once. The warmest month is about
+0.9 °C with every option (open water at the margin of the summer ice;
"within a degree of freezing" in the Arctic Basin, M4-28's observations),
above M4-28's bound of +0.5 °C.

**5. The thin, fast and cold planets.** Without partial years the two
layers are slower where the frozen seas' edge retreats: 8-hour days at
0.1 bar and 60° (10,000 cells), the sea surface alone from its warm start
91 years (the single layer with its partial years 33; the test
`slow_sea_surfaces_reach_a_stable_periodic_state` bounds it by 40), the
coupled loop 55 years with the air drive (82 without; the single layer
59 in M4-33); corner 96 (1,500 km, 8-hour days, a 90-day year, 400 W/m², all
ocean, 10 bar) 99, 100 and 100 years at seeds 3, 1 and 2 (10 with the
single layer's partial years), at the edge of `MAX_YEARS`. Earth at
1,282 W/m² and the 60° planet on 2,000 cells settle in 5 and 14 years.
Restoring the partial years for the two layers failed in M4-12 (the sea's
ramp under a held neighbourhood is bistable: its ice–albedo feedback,
about 70 W/m² over 1.8 K, exceeds `γ + B` = 25.5 W m⁻² K⁻¹).

**6. Cost.** Earth's coupled loop on 10,000 cells 13.4 → 21.5 s (14 → 21
years), on 40,000 about 84 → 168 s (15 → 21–23 years), so the stage on
40,000 cells about 1.7 times as long; the bounds planets' years summed 1.4
to 1.6 times.

**7. Size.** The whole ticket (the two fixes above, the switch of
`earth()`, the inversion's option, the fits, about 30 tests of the single
layer's machinery switched to an explicit single layer, the bounds tests,
the golden values, the documents) is about 1,500 changed lines.

### The plan: a split (approved by the owner on 2026-11-28)

**M4-35** (this ticket, narrowed and retitled "The coupled loop on the
mixed layer"; not world-breaking: the stage keeps the single layer, every
golden value unchanged but the two-layer sea surface's of M4-12, which no
world uses):

1. **The step of the two layers on the column's energy** (finding 1):
   `energy_balance::balance_step` split into the drift and
   `balance_step_from_drift(balance, annual, drift, temperature_k,
   substeps, insolation)` (crate-internal; the energy balance and the
   single layer call it with `EnergyBalance::drift`, bit for bit), and
   `SeaSurfaceModel::balance_two_layer` passing the column's drift above.
2. **The monthly sea-level air temperature** of the two layers:
   `SeaSurfaceModel::month_with_air(month, state, insolation, starts) ->
   (Vec<f64>, Vec<f64>)` (crate-internal): the month's means of the cells
   (as `month_recording`) and of the diffusing nodes (the air node over the
   ocean, the cell on land), trapezoidal as the cells'; with one layer the
   second is a copy of the first.
3. **The coupled loop on the two layers**: `coupling::coupled_run` takes
   the sea surface's parameters (`coupled_sea_surface` passes
   `SeaSurfaceParams::earth()`, still the single layer), sizes the step's
   damping by `SeaSurfaceModel::state_len`, and drives the circulation,
   the currents' stress and the upwelling by the year's sea-level air
   temperatures (finding 2): the drive `D_{y+1}` of the relaxation is the
   air temperature `A_y` (the residual `A_y − D_y`, the oscillation test on
   it), the convergence the cells' change and that residual, both within
   the tolerance. `Coupled` gains `air_temperature_k: [Vec<f64>; MONTHS]`,
   the last year's monthly sea-level air temperature (the sea surface's
   with one layer). The module documentation says why (finding 2) and
   what the design's "海面気温" is with two layers.
4. Documents: `sea_surface` ("The mixed layer": the step's drift, the air
   temperature; "Limitations"), `coupling` ("The loop": the drive),
   `CHANGELOG.md` (Changed; the two-layer golden value), `docs/design-ja.md`
   (構成要素 気圧帯: 海面気温 is the air above the sea; 計算の流れ: the
   loop's drive), follow-ups M4-37 and M4-38 (drafts) in
   `docs/tickets/README.md`; the references to "M4-35" in the code and
   documents point to M4-37.

Tests (new unless said; `sea_surface/two_layer/tests.rs`,
`coupling/tests.rs`):
- `the_two_layers_step_on_the_column_s_energy`: a two-cell planet (one
  ocean, one land) by hand: the drift passed to the step is
  `a φ [(C − C_air) Δx_o + C_air Δx_a] / P` (Cramer's rule of the 2 × 2
  step), and with `γ` = 10⁵ the shift of M4-12's step within 10⁻⁶ K.
- `a_thick_atmosphere_steps_on_its_column` (release, 1,000 cells, seed 3):
  corner 112's coupled loop with the two layers settles (measured 14
  years), every value finite; the sea surface alone too.
- `the_months_give_the_air_temperature`: the air means are the trapezoid
  of the air nodes' sub-step ends, the land's the cells', and with one
  layer the cells' bit for bit.
- `earth_s_coupled_loop_on_the_mixed_layer` (one shared run,
  `OnceLock`: 40,000 cells in release, 10,000 in debug): converged within
  40 years (measured 22 and 21), the fixed point (the loop run on to
  10⁻⁵ K within 2 × 10⁻³ K; the winds of the returned air temperatures
  within 2 × 10⁻³ m/s of the returned winds), M4-12's fronts in the
  coupled state (at least 1.5, 2.5, 1 and 1 K), its calibration printed
  (the stage's targets are M4-37's).
- `hot_thick_planets_settle_with_the_air_temperature` (release, 1,000
  cells, seed 3): corners 85 and 89 and orbit 1 with the two layers settle
  (measured 10, 13 and 9 years; 100 years unsettled with the sea surface's
  temperature).
- Changed: the coupled loop's tests take the parameters; every existing
  golden value unchanged (the single layer bit for bit: the stage, the
  CLI's world, the relaxed loop, the hottest orbit); M4-12's
  `golden_fingerprint_of_earth_two_layer_sea_surface` recorded again (the
  column's drift), and the two layers' coupled loop gets a golden
  fingerprint (10,000 cells), both after the tests above and the maps.
- A scratch scan (as in finding 2) of the 135 planets at seeds 1–3 with
  the two layers, recorded in the Result.

Images: the annual SST's departure from its 2° zonal mean of the two
layers' coupled state against the single layer's (±6 K, as `out/M4-12/`),
the annual `T_o − T_a`, the coupled winds' difference (`out/M4-35/`).
Timing: Earth's coupled loop on 10,000 and 40,000 cells, both layers.
About 600 changed lines.

**M4-37** (new, draft, depends on M4-35): "The Climate stage on the mixed
layer": `SeaSurfaceParams::earth()` takes `γ` (`single_layer()` for the
limit; `with_mixed_layer` removed), the frozen ocean's inversion (finding
4: option (c), the owner's decision below), `A` and `D` fitted again to
M4-17's targets (finding 3) and `U_g` = 1.5 m/s if the precipitation stays
above 1.1 m/yr, M4-28's bound of the warmest month raised to +1.5 °C, the
tests of the single layer's machinery (partial years, Sherman–Morrison
returns, the frozen sub-step, the Jacobi comparison, the periodic state's
tolerance, the slow sea surfaces) on an explicit single layer, the bounds
tests, the golden values (world-breaking), the timing, the design
document's rows 気温 and 海面水温 and 較正. About 900 lines.

**M4-38** (new, draft, depends on M4-37): "The frozen seas of the mixed
layer on thin, fast and cold planets": an acceleration of the retreat of
the two layers' ice edge (finding 5: the 60° planet's sea surface 91
years, corner 96's loop 99–100), as M4-32/M4-33 for one layer.

### Decisions (the owner, 2026-11-28: "分割・逆転層 (c)", the recommended option)

The questions put to the owner, each answered by the recommended choice:

1. **The split** above (M4-35 narrowed to the machinery, M4-37 the stage,
   M4-38 the acceleration), or one ticket of about 1,500 lines.
2. **The circulation from the sea-level air temperature** (finding 2; a
   change of M4-12's plan, under which the circulation took the sea
   surface's temperature): recommended, as the only remedy measured that
   settles every bounds planet and as what the design's 海面気温 means
   with two layers; the alternatives are to keep the sea surface's
   temperature and report the 13 planets as unsettled (warnings), or to
   scale `γ` with the planet (the sensible part with the air's density,
   the latent part with the temperature: a new law without a source in the
   design; `γ` × `p/p⊕` left 2 corners unsettled).
3. **The frozen ocean's inversion** (finding 4, for M4-37): (c) no shares
   at the ocean's air nodes (recommended: 32.9 K, no new fitted value, each
   separation counted once), (b) `g` fitted again on the same target
   (about 0.7: 33.7 K), or (a) `g` = 0.5 kept (36.5 K, −35.5 °C: M4-28's
   bounds raised).
4. **The precipitation** (finding 3, for M4-37): `U_g` 2 → 1.5 m/s if the
   fitted state stays above 1.1 m/yr (recommended: the least change into
   the target), or the 1.11 m/yr accepted as a limit.
5. **The limits** (for M4-37, until M4-38): the warmest month of the
   frozen ocean about +0.9 °C (bound +0.5 → +1.5 °C); the slow sea surface
   test on the single layer, the two layers' 91 years recorded; corner 96
   at the edge of the 100 years (warned at a seed where it misses).

## Acceptance criteria

- [ ] The step of the two layers on the column's energy: by hand on two
      cells (`the_two_layers_step_on_the_column_s_energy`), the strong
      coupling's step within 10⁻⁶ K of M4-12's; corner 112 (1,000 cells,
      seed 3) settles with the two layers, every value finite
      (`a_thick_atmosphere_steps_on_its_column`).
- [ ] The coupled loop with the two layers driven by the sea-level air
      temperature: Earth converged within 40 years on 40,000 and 10,000
      cells, within 2 × 10⁻³ K of the loop run on to 10⁻⁵ K, the winds of
      its air temperatures within 2 × 10⁻³ m/s of its winds, M4-12's fronts
      (at least 1.5, 2.5, 1 and 1 K) in the coupled state; corners 85 and
      89 and orbit 1 settle (`hot_thick_planets_settle_with_the_air_temperature`);
      a scratch scan of the 135 bounds planets at seeds 1–3 with the two
      layers: every one finite, the unsettled ones listed in the Result.
- [ ] The single layer unchanged bit for bit: every golden value of the
      stage, the CLI, the relaxed loop and the hottest orbit unchanged;
      `the_months_give_the_air_temperature` (one layer: the cells' means).
- [ ] Maps in `out/M4-35/` viewed and described; timing recorded; the two
      layers' golden fingerprints (the sea surface of M4-12 again, the
      coupled loop new) recorded after the tests and the maps.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim climate::coupling
cargo test --release -p kuniumi-sim sea_surface::two_layer
```

The prototype's probes (`out/M4-35/probe/README.txt`) for the scan of the
bounds planets; the maps in `out/M4-35/`.

## Result

What was done:
- `energy_balance`: `balance_step` split into the drift and the
  crate-internal `balance_step_from_drift`, which the single layers call
  with `EnergyBalance::drift` as before; `EnergyBalance::heat_drift_weight`
  (`a φ(z) / P`).
- `sea_surface::two_layer`: `SeaSurfaceModel::column_drift`, the drift of
  each ocean cell's column `a φ(z) [(C − C_air)(y_o − x_o) + C_air (y_a −
  x_a)] / P`, which the two layers' balance step now takes (finding 1);
  their months also give the sea-level air temperature (the air node over
  the ocean, the cell on land), through the crate-internal
  `SeaSurfaceModel::month_with_air`.
- `coupling`: `coupled_run` takes the sea surface's parameters
  (`coupled_sea_surface` passes `SeaSurfaceParams::earth()`, the single
  layer); the step's damping sized by `state_len`; the circulation, the
  currents' stress and the upwelling made from the year's sea-level air
  temperature, the residual and the relaxation on it (finding 2);
  `Coupled::air_temperature_k`. The module documentation's new "The drive",
  "Convergence" and "Cost".
- Documents: `sea_surface` ("The mixed layer": the column's drift, the air
  temperature; the limitations point to M4-37 and M4-38), `climate`,
  `docs/design-ja.md` (構成要素, row 気圧帯: the 海面気温 of the two
  layers is the air node's, added in review round 1, R1-1; 計算の流れ: the
  two layers' drive and step),
  `CHANGELOG.md` (Added, Changed); M4-36 depends on M4-37 (refine commit).
- Tests: `the_two_layers_step_on_the_column_s_energy`,
  `the_months_give_the_air_temperature` and the rewritten
  `the_balance_step_shifts_each_air_node_with_its_cell` (two layers);
  `a_thick_atmosphere_steps_on_its_column`,
  `hot_thick_planets_settle_with_the_air_temperature`,
  `the_single_layer_s_air_is_its_sea_surface`,
  `earth_s_coupled_loop_on_the_mixed_layer`,
  `the_coupled_mixed_layer_is_within_the_tolerance_of_its_fixed_point`,
  `golden_fingerprint_of_the_coupled_mixed_layer` (coupling); the shared
  runs `test_worlds::earth_two_coupled_10k` and `_reference`, and the
  fronts' helpers `coast_means` and `water` moved there from M4-12's tests.

Deviations from the plan:
- `month_with_air` returns `(Vec<f64>, Option<Vec<f64>>)`, none with a
  single layer (no copy); the loop takes the cells' means then.
- `the_two_layers_step_on_the_column_s_energy` runs on a planet of 2,000
  cells without diffusion (every cell its own hand case: seas whose air
  lags, seas whose air drifts with them, land) rather than on two cells,
  and checks the strong coupling's limit as the cells whose air drifts with
  its sea (their column's drift the single layer's within 10⁻¹² relative)
  rather than a run at `γ` = 10⁵ (review round 1, R1-2).
- The fixed-point test runs on 10,000 cells in release builds only (a
  minute; the loop run on to 10⁻⁵ K), with M4-17's bound of 10⁻³ K.
- The images are in `out/M4-35/40k/` (a scratch copy of the branch with a
  test-only renderer through `kuniumi-io`, not committed).

Evidence (release, this machine, unless said):

1. Criterion 1. `the_two_layers_step_on_the_column_s_energy`: every node
   within 2.1 × 10⁻¹⁴ K of the hand values (bound 10⁻⁹ K): a sea whose air
   warmed by 0.2 K for its 1 K shifted by 4.211914 K, one whose air warmed
   with it by 4.325106 K, land by 0.001736 K; with M4-12's drift it fails.
   `a_thick_atmosphere_steps_on_its_column`: corner 112 with the two layers
   settles in 17 years, never relaxed, every temperature finite and
   positive; its sea surface alone in 11; with M4-12's step it panics in
   the circulation ("finite positive temperatures"), as in the prototype.
2. Criterion 2. `earth_s_coupled_loop_on_the_mixed_layer` (40,000 cells):
   21 years, never relaxed, last change 6.8 × 10⁻⁴ K; the air up to 18.8 K
   from its sea in a month (bit for bit the land's on land); the winds of
   the returned air temperatures 2.6 × 10⁻⁵ m/s from the returned winds;
   the fronts −2.21, −3.38, +2.60, +5.32 K (single layer −0.80, −1.37,
   +0.82, +3.00 K; bounds 1.5, 2.5, 1, 1 K); with the single layer's `A`
   and `D` 288.310 K, `P₂` −28.544 K, worst band 4.67 K (printed; M4-37
   fits them). Debug, 10,000 cells: 21 years, passes.
   `the_coupled_mixed_layer_is_within_the_tolerance_of_its_fixed_point`
   (10,000 cells): to 10⁻⁵ K in 27 years, 8.2 × 10⁻⁵ K away, the air
   2.1 × 10⁻⁵ K (bound 10⁻³ K). `hot_thick_planets_settle_with_the_air_temperature`:
   corners 85 and 89 and orbit 1 in 10, 13 and 9 years, never relaxed;
   with the sea surface's temperature driving the circulation corner 85
   still changes by 4.0 K after 100 years (relaxed from year 18), as in the
   prototype. Scratch scan (`out/M4-35/probe/render_m4_35.rs` on a copy
   of the branch, the real `coupled_run` with `with_mixed_layer`; Earth,
   the 128 corners and the 6 orbit planets on 1,000 cells): at seeds 1, 2 and 3 all 135
   settle, every value finite and positive, 1,658, 1,362 and 1,639 years
   summed, 11, 9 and 16 relaxed; the slowest corner 96 (100, 100 and 99
   years; M4-38), corners 64 (69, 49, 62), 16 (77 at seed 1), 19 (69 at
   seed 3), orbit 0 (58 at seed 2); Earth 19 years at seed 3.
3. Criterion 3. `the_single_layer_s_air_is_its_sea_surface`: the single
   layer's air temperature equals its sea-level temperature, bit for bit;
   `the_months_give_the_air_temperature`: the months of both layers equal
   four `substep`s and `month_recording`, bit for bit, the air the
   trapezoid of the air nodes, the land's its cells', a single layer none.
   Every golden value of the stage, the CLI, the relaxed loop, the hottest
   orbit and the single-layer models unchanged (`mise run ci`).
4. Criterion 4. Maps (`out/M4-35/40k/`, 40,000 cells, viewed):
   `sst_zonal_anomaly_two.png` against `sst_zonal_anomaly_single.png`
   (the annual water temperature's departure from its 2° zonal mean,
   ±6 K, the coupled states): with the two layers cold bands one or two
   cells wide hug the west coasts of the continents at 10–35° in both
   hemispheres, the western boundary currents leave the east coasts as
   dark-red tongues at 35–50° with dark-blue water just poleward of them,
   and the open ocean keeps the single layer's broad pattern, whose
   anomalies spread over thousands of kilometres (as M4-12's maps with the
   winds of the energy balance alone). `sst_two_less_single.png` (−12.4 to
   +8.8 K): the coastal bands and the separated currents, about +1 K over
   the subtropical gyres. `air_sea_difference.png` (annual `T_o − T_a`,
   −11.8 to +8.6 K): the sea 1–3 K warmer than its air over the tropical
   and subtropical oceans, colder poleward of about 60°, much colder at the
   upwelling coasts and much warmer at the separated currents.
   `air_annual_two.png` (the air temperature that drives the circulation):
   smooth zonal bands without the coastal bands of the sea.
   `wind_east_two_less_single.png`, `wind_north_two_less_single.png` (the
   annual winds, two layers less one; −0.43 to +0.66 and −0.53 to
   +0.40 m/s, RMS 0.20 and 0.17 m/s): smooth, at the scale of the
   continents, no cell-scale spots. Timing (one run at a time, from the
   energy balance's state): Earth's coupled loop on 10,000 cells 21 years
   in 21.0 s against the single layer's 15 in 14.1 s, on 40,000 cells 21
   in 113.6 s against 16 in 63.9 s. The debug tests of the two layers'
   coupled loop take about 4 minutes in parallel with the others.
   Golden values (recorded after the tests above and the maps):
   `golden_fingerprint_of_the_coupled_mixed_layer` `0x698F_EC19_B6C0_720D`
   (10,000 cells, 21 years; the same in debug and release), M4-12's
   `golden_fingerprint_of_earth_two_layer_sea_surface` again
   `0x5B95_BF81_9CD4_D872` (18 years; was `0xB189_DAF5_FD7F_022F`). M4-12's
   other numbers unchanged but 8 h at 0.1 bar and the water world on 2,000
   cells, 20 and 16 years (21 and 17).
5. Criterion 5. `mise run ci` passes (19 min 7 s): fmt, clippy
   `-D warnings`, rustdoc, the browser build's lints, 2,307 tests summed
   over debug and release (kuniumi-sim 657 in debug, 506 s, and 651 in
   release), MSRV 1.85.0, cargo-deny (advisories, bans, licences and
   sources ok); every existing golden value unchanged but M4-12's. Again
   after the review's fixes (documents only): passes (19 min 20 s,
   2,307 tests).

Review: 1 round, approved. The reviewer re-ran `mise run ci` (20 min 5 s,
2,307 tests), the criteria's tests in release, its own renderer of the
maps (`out/review/M4-35/`, viewed), its own coast classification (fronts
−2.21, −3.38, +2.56, +5.21 K), its own scan of the 135 bounds planets
(the same lines at seeds 1–3), the timing on an idle machine (14.2, 20.8,
63.2 and 112.8 s), the hand values of the column's step, and two mutants in
a copy (M4-12's drift: the hand test off by 0.113 K and corner 112's panic;
the sea surface's temperature driving the loop: corner 85 unsettled after
100 years). Findings, all fixed before landing: R1-1 minor, the plan's
clause on the row 気圧帯 of the design document was missing (added: with
two layers 海面気温 is the air node's); R1-2 nit, the hand test's planet of
2,000 cells instead of two cells not listed among the deviations (added);
R1-3 nit, three documentation paragraphs left ragged (reflowed).

Follow-ups: M4-37 (the Climate stage on the mixed layer, with the owner's
decisions) and M4-38 (the frozen seas of the mixed layer), drafts added in
the refine commit.

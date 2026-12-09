# M4-60 Climate calibrated on Earth's topography

- Status: done
- Milestone: M4
- Depends on: M4-08
- Crates: kuniumi-sim (stages/climate), kuniumi-cli, `tools/` (Python)
- Design: 気候モデル / 較正：地球を正解として使う; 検証方法 / 実施方法
- Decisions: D-11, D-16

## Goal

The climate model's parameters are tuned on Earth's real topography with
the harness of M4-08, so that its zonal-mean temperature and precipitation
broadly match the observations within thresholds agreed with the owner,
shown through parameter overrides of the harness; ticket M4-61 makes the
tuned values the defaults and marks M4 met.

## Chosen with the owner (refinement)

The draft left to the owner the thresholds of "broadly match" and which
parameters the tuning may move; the work as drafted was also larger than
one commit. Before asking, an exploration on this branch measured what
tuning can reach (below, "Exploration"; it changes no world). The owner
chose option 1 (2026-12-09); the others are kept for the record.

1. **Chosen.** Tune the parameters of the coupled climate and of the
   moisture within published ranges (below, "Parameters"); the energy
   balance without currents, which only starts the coupled loop, keeps its
   own constants (as its `A` and `D` already differ from the coupled
   state's). Thresholds on the 40,000-cell grid (seed 1), with a margin over
   what the exploration reached:

   | Score (zonal-mean RMS, 5° bands) | Threshold | Baseline (M4-08) | Explored |
   | --- | --- | --- | --- |
   | temperature, annual, all cells | ≤ 2.5 K | 4.513 | 2.345 |
   | temperature, January, all cells | ≤ 2.5 K | 3.693 | 2.149 |
   | temperature, July, all cells | ≤ 3.0 K | 5.837 | 2.775 |
   | temperature, annual, land | ≤ 5.0 K | 6.417 | 4.439 |
   | temperature, global annual mean | within 0.5 K | +1.934 | −0.153 |
   | precipitation, annual, all cells | ≤ 1.5 mm/day | 2.506 | 1.257 |
   | precipitation, January, all cells | ≤ 1.5 mm/day | 2.942 | 1.164 |
   | precipitation, July, all cells | ≤ 1.5 mm/day | 3.239 | 1.307 |
   | precipitation, annual, land | ≤ 1.2 mm/day | 1.805 | 0.919 |
   | precipitation, global annual mean | within 10 % | +2.7 % | −12.7 % (−5 % with `U_g` = 4 m/s, 10,000 cells) |

   The largest band errors are recorded, not bounded: they are structural
   (the Antarctic plateau about +10 K, Siberia's annual mean more than
   10 K too cold, the equatorial rain about 3 mm/day too heavy, the
   storm tracks and the subtropical oceans too dry); each becomes a new
   draft ticket. **Split** (the whole is about 1,000 to 1,300 lines, most of
   it the world-breaking test revisions): this ticket builds the overrides
   and the search, tunes, and shows the thresholds met through `--set`
   (nothing world-breaking); a new **M4-61 "The Earth-tuned climate as the
   default"** makes the tuned values the defaults (world-breaking: golden
   values, the generated-world calibration tests of M4-02 to M4-52, the
   bounds tests), updates the design's 較正 section and marks M4 met.
2. As 1, without the split: one world-breaking commit.
3. Tune only `A`, `D`, `U_g` and the moisture's divergent fraction `δ`.
   Explored on 10,000 cells: temperature 3.84 / 3.08 / 5.08 K (annual,
   January, July), land 6.94 K (worse than the baseline's 6.18), the
   largest +14.3 K; precipitation 1.48 to 1.54 mm/day, but the global mean
   29 to 36 % low. Thresholds would be about 4.0 / 3.5 / 5.5 K and 1.6
   mm/day: little closer to Earth than the baseline.
4. Stricter thresholds that tuning cannot reach (for example every
   temperature RMS ≤ 1.5 K and every band within 5 K, precipitation RMS
   ≤ 1.0 mm/day): structural tickets first (the Antarctic plateau, the
   continental winter, the equatorial rain, the extratropical rain), this
   ticket blocked on them, M4 not met until then.

## Exploration (before the owner's answer)

Runs of `kuniumi calibrate` with `--set` (below) on Earth's relief, seed 1:
one-at-a-time sensitivities on 10,000 cells (40 s a run), then parallel
pattern searches (each round tries every parameter one step up and down,
takes the best move or the combination of the improving ones, halves the
steps when none improves; scratch scripts), and the result confirmed on
40,000 cells.

- **One parameter at a time** (10,000 cells; annual temperature RMS
  4.36 K, precipitation 2.69 mm/day at the baseline): `A` ± 2 W/m² 3.96 /
  5.09 K; `D` 0.35 / 0.55: 4.63 / 4.62 K; `B` 2.4: 3.70 K; ice albedo 0.7:
  a snowball (223 K); the moisture's parameters leave the temperature
  unchanged (the moisture does not feed back), its divergent fraction
  `δ` = 0.2 takes the precipitation to 1.51 mm/day (global mean −29 %),
  the others (threshold, condensation time, recycling, orographic and
  convergence efficiencies, gust speed) move it by less than 0.2 mm/day.
- **The comparison of air and sea**: the model's air above the mixed
  layer against the observed air at 2 m instead of the sea surface moves
  the annual RMS by −0.01 K at the baseline and +0.16 K after tuning:
  M4-08's comparison is kept.
- **A search over everything, unbounded**, drifts to values outside the
  literature (`B` 2.69, the moisture's recycling 1.0 and `δ` 0.05) and
  a precipitation map that only the zonal means could like (uniform
  oceans, heavy rain on every coast): the searches below are bounded and
  count the land cells too.
- **Bounded searches** (temperature: annual RMS plus half of January's
  and July's squares; then precipitation, all cells and land, with the
  global mean): `A` 203.2 → 206.2 W/m², `D⊕` 0.455 → 0.435 W m⁻² K⁻¹, `B`
  2.09 → 2.3 (its bound), `Γ` 6.5 → 7.5 K/km (bound), the winter inversion
  `g` 0.5 → 0.8, `α_ice` 0.6 → 0.54, `α_land` 0.363 → 0.28 (bound),
  `α_ocean` 0.263 → 0.283, `γ` 23.4 → 27.4 W m⁻² K⁻¹, the circulation's
  thermal depth 0.36 → 0.175; the moisture's `U_g` 0.5 → 3.0 m/s (bound),
  `δ` 0.5 → 0.2, `ε_c` 1.0 → 1.5 (bound), `r_c` 0.85 → 0.70 (bound), `β`
  0.6 → 0.4, `ε_o` 0.75 → 1.0 (bound). Several are not needed: `B` 2.09
  with `A` unchanged 2.90 K (the mean 1.9 K warm, so `A` would follow),
  `Γ` 6.5 K/km 2.37 K, `ε_c` 1.0 1.30 mm/day (all on 10,000 cells).
- **On 40,000 cells** (the table of option 1): the zonal temperature
  errors within ±1.5 K from 62.5° S to 17.5° N, −1.8 to −3.6 K from
  22.5° N to 72.5° N, +3.9 to +9.9 K over Antarctica (67.5° S to 87.5° S);
  the precipitation's equatorial bands 6.6–6.8 against 4.0–4.6 mm/day, the
  storm tracks at 50–60° S and N 1.3 to 2.0 mm/day too dry; the map (10,000 cells)
  has its rain band on the equator, dry subtropics on the eastern sides of
  the oceans (the Sahara, the Namib, the Atacama, Baja California, western
  Australia), orographic rain on the west coasts of the westerlies, no
  Asian monsoon. The climate converges (energy balance 13 years, coupled
  loop 17, moisture 3).

## Scope

In:
- Split from M4-08 with the owner's approval: M4-08 builds the harness
  (`kuniumi calibrate`) and records the baseline scores; this ticket tunes.
- Split again with the owner's choice (option 1 above): this ticket builds
  the overrides and the search, tunes, and shows the thresholds met
  through `--set`, with no world change; **M4-61 "The Earth-tuned climate
  as the default"** (draft, depends on M4-60) makes the tuned values the
  defaults (world-breaking), revises the golden values and the
  generated-world calibration tests of tickets M4-02 to M4-52, updates the
  design's 較正 section and marks M4 met in `docs/roadmap.md`.
- The thresholds of "broadly match" (option 1's table).
- Parameter overrides of the climate's models in the harness
  (`kuniumi calibrate --set`), and the API in `kuniumi-sim` they need.
- The search (`tools/calibrate_search.py`) with its configuration: the
  parameters, their published ranges and the thresholds.
- The tuning: the tuned values, every one within its range, and the scores
  before and after on 10,000 and 40,000 cells, recorded in the Result.
- The structural errors left after the tuning, each as a new draft ticket.

Out:
- Changing any default, golden value or world: M4-61.
- The Köppen–Geiger agreement (M5-04).

## Implementation notes

### Overrides (kuniumi-sim, kuniumi-cli; no world changes)

```rust
// kuniumi_sim::stages::climate
pub struct ClimateParams {
    pub energy_balance: EnergyBalanceParams,      // without currents: the loop's start
    pub sea_surface_balance: EnergyBalanceParams, // the coupled state's (A, D, …)
    pub sea_surface: SeaSurfaceParams,
    pub circulation: CirculationParams,
    pub moisture: MoistureParams,
}
impl ClimateParams { pub fn for_planet(params: &PlanetParams) -> Self; }
pub fn climate_with(params, models: &ClimateParams, grid, heights_m, sea_level_m, progress) -> Climate;
// climate() is climate_with(ClimateParams::for_planet(params)), bit for bit.
energy_balance::monthly_temperature_with(params, balance, grid, heights_m, sea_level_m)
coupling::coupled_sea_surface_with(params, grid, heights_m, sea_level_m, start, (sea, circulation, balance))
moisture::monthly_moisture_with(params, (moisture, balance), grid, heights_m, sea_level_m, circulation, temperature)
moisture::evaporation_energy_with(params, balance, grid, heights_m, sea_level_m, temperature)
```

The moisture's energy limit takes the albedo of the coupled state's
energy balance (today the same as `EnergyBalanceParams::for_planet`'s).
`kuniumi calibrate --set KEY=VALUE` (repeatable): `KEY` is
`<model>.<field>` of `ClimateParams` (39 scalar parameters, listed in an
unknown key's error), `VALUE` SI and finite; a bad override exits with code
2 before anything runs. The report records `overrides = n` and a
`set = KEY = VALUE` line for each.

### The search (`tools/calibrate_search.py`, standard library, D-11)

The scratch search made reproducible. `tools/calibrate_search.json` holds
each parameter (its `--set` key, default, start, bounds, step and source)
and the thresholds; the script runs `kuniumi calibrate --cells 10000 --set
…` in parallel (at most `--jobs` at a time, cached under `--out` by their
parameters), and each round tries every parameter one step up and down,
takes the best move or the combination of the improving ones if better,
and halves the steps when none improves. The objective is the sum of the
squared ratios of each thresholded score to its threshold (the table of
option 1: the RMS rows and the global means' errors), so that the
thresholds are met where every ratio is at most 1. A last pass sets back
to its default every parameter whose default raises the objective by at
most 2 % (with the others tuned), so that only the parameters that matter
move. The result is confirmed on 40,000 cells. `tools/README.md` documents
it. Python's standard library only (D-11).

### Parameters and their ranges

Fourteen parameters move, each within its range in
`tools/calibrate_search.json`, with its source. Published ranges: the
coupled state's `A` 202–212 W/m² (Budyko 1969 to Cess 1976), `D⊕`
0.38–0.65 W m⁻² K⁻¹ (North et al. 1981, Williams & Kasting 1997; the
coupled state's own fits 0.400–0.561 lie within), the albedos of
snow-free land 0.25–0.40 and of the ice-free ocean 0.22–0.30
(top-of-atmosphere albedos with their clouds, ERBE), the circulation's thermal depth 0.12–0.36 scale heights
(heat lows 1–3 km deep; 0.36 is 3 km at 288 K), the moisture's threshold
`r_c` 0.7–0.9 (Frierson 2007, Molteni 2003), recycling `β` 0.59–0.65 (Oki &
Kanae 2006, Trenberth et al. 2007), convergence and orographic
efficiencies `ε_c` 0.5–1 (Kuo 1974) and `ε_o` 0.5–1 (Smith & Barstad
2004). Without a published range, the ranges approved with this plan
around the published or model value: the albedo of snow and ice 0.50–0.65
(0.62 in North et al. 1981, 0.6 in the model), the winter inversion's share
`g` 0.3–1 (no published value; M4-28 fitted 0.5), the air–sea exchange
`γ` 15–35 W m⁻² K⁻¹ (Barsugli & Battisti 1998's 23.4), the gust speed `U_g`
0–4 m/s (convective gusts of about 1 m/s, Godfrey & Beljaars 1991, and the
sub-monthly winds that a monthly-mean wind leaves out) and the divergent
fraction `δ` 0.15–1 (the model's own estimate, 0.5 in the trades, M4-06).
`B` (2.09, North & Coakley 1979, the upper end of the published 1.45–2.09)
and `Γ` (6.5 K/km) stay: the exploration's `B` 2.3 lies above the
published values, and `Γ` 7.5 K/km gained 0.07 K. The search starts from
the exploration's values, clipped to these ranges, with `A` 208.5 W/m² for
`B`'s 2.09 (`∂T̄/∂A` ≈ −0.8 K per W/m²). The pruning sets back the
parameters that do not matter.

### Tests

- `kuniumi-sim`: `climate_with` of `ClimateParams::for_planet` is the stage's
  climate bit for bit (the stage's composition test); an override reaches
  its model (the moisture with another gust speed equals
  `monthly_moisture_with` composed by hand, and the temperatures are
  unchanged); `evaporation_energy_with` with another ice albedo changes
  only the cells under ice.
- `kuniumi-cli`: every key reaches its own parameter, overrides change only
  the named parameters, bad overrides are rejected (written); the CLI test
  on synthetic data with `--set` (the report's lines) and a bad key (exit 2).
- No golden value changes in this ticket; M4-61 revises them.

### M4-61 (the split; draft, depends on M4-60)

The tuned values as the defaults: `SeaSurfaceParams`' Earth constants for
the coupled state's energy balance (`A`, `D⊕` and the others tuned, beside
the energy balance alone's, which keep North & Coakley's calibration),
`CirculationParams::THERMAL_DEPTH`, `MoistureParams`' constants;
world-breaking: golden values, the generated-world calibration tests of
M4-02 to M4-52 (their targets become the values of the Earth-tuned
climate on the generated world, measured), the bounds tests (every corner
still settles, or the owner decides), the module documentation's
"Calibration" sections, the design's 較正 section, `CHANGELOG.md`
(World-breaking), and `docs/roadmap.md` (M4 met) once `kuniumi calibrate`
without overrides meets the thresholds.

## Acceptance criteria

- [x] `ClimateParams` and `climate_with` (with `monthly_temperature_with`,
      `coupled_sea_surface_with`, `monthly_moisture_with`,
      `evaporation_energy_with`): `climate` unchanged bit for bit (every
      golden value unchanged), an override reaches its model (tests above).
- [x] `kuniumi calibrate --set KEY=VALUE`: the 39 keys, the overrides in
      `report.txt`, a bad override exits with code 2 before anything runs
      (unit and CLI tests).
- [x] `tools/calibrate_search.py` with `tools/calibrate_search.json`
      reproduces the tuning; `tools/README.md` documents it.
- [x] The tuned values, each within its range (published where a source
      gives one, otherwise approved with the plan; cited), and the
      scores before and after on 10,000 and 40,000 cells (seed 1) recorded
      in the Result; on 40,000 cells every threshold of option 1's table
      met through `--set`; the maps and charts in `out/M4-60/` viewed and
      described.
- [x] M4-61 and the structural errors' tickets added as drafts to
      `docs/tickets/README.md`; M4-19 depends on M4-61, which makes the
      calibrated moisture the default.
- [x] `CHANGELOG.md` (Added); nothing world-breaking.
- [x] `mise run ci` passes.

## Verification

```sh
cargo build --release -p kuniumi-cli
mise exec -- python tools/calibrate_search.py --config tools/calibrate_search.json \
    --data data/earth --out out/M4-60/search-cited --step-scale 0.5 --margin 0.95 \
    --rounds 6 --jobs 8
target/release/kuniumi calibrate --data data/earth --out out/M4-60/40k-tuned \
    --set sea_surface_balance.olr_at_freezing_w_m2=209.5 \
    --set sea_surface_balance.diffusion_w_m2_k=0.475 \
    --set sea_surface_balance.land_albedo=0.28 --set sea_surface_balance.ocean_albedo=0.283 \
    --set sea_surface_balance.ice_albedo=0.55 \
    --set sea_surface_balance.inversion_transport_factor=0.7 \
    --set sea_surface.air_sea_coupling_w_m2_k=27.4 \
    --set moisture.gust_speed_m_s=3.75 --set moisture.divergent_fraction=0.15 \
    --set moisture.precipitation_threshold=0.7 --set moisture.recycling_fraction=0.59
mise exec -- python tools/calibrate_search.py --config tools/calibrate_search.json \
    --score out/M4-60/40k-tuned/report.txt
target/release/kuniumi calibrate --data data/earth --out out/M4-60/40k-baseline
```

The configuration's start values are the result of the earlier searches
(below, "Deviations"), so that this one command reproduces the last search
and the tuned values.

## Result

### What was done

- `kuniumi_sim::stages::climate::ClimateParams` (the energy balance without
  currents, the coupled state's energy balance, the sea surface, the
  circulation, the moisture), `climate_with` and
  `ClimateParams::out_of_range` (the first model whose parameters its
  model does not accept: `EnergyBalanceParams`' new check, and the sea
  surface's, the circulation's and the moisture's own, now crate-visible);
  below them `energy_balance::monthly_temperature_with`,
  `coupling::coupled_sea_surface_with`, `moisture::monthly_moisture_with`
  and `moisture::evaporation_energy_with`. `climate` is `climate_with` of
  `ClimateParams::for_planet`; the moisture's energy limit takes the
  coupled state's albedo, the same as before (only `A` and `D` differ).
- `kuniumi calibrate --set KEY=VALUE` (repeatable; exactly the 39 keys of
  `OVERRIDE_KEYS`, `<model>.<field>`), checked before the data are read,
  with the resulting parameters checked for range; on an error nothing is
  changed and the run exits with code 2. `report.txt` records
  `overrides = n` and a `set = KEY = VALUE` line each, the run prints
  `[set]` lines.
- `tools/calibrate_search.py` and `tools/calibrate_search.json` (the 14
  parameters with their defaults, starts, ranges, steps and sources, and
  the 10 thresholds); `--score` scores any report against the thresholds;
  `tools/README.md`; D-11 extended to the search (the owner approved it
  with the plan).
- The tuning (below), the thresholds in the design's 較正 section, the
  follow-up tickets M4-61 to M4-65, M4-19 now depending on M4-61;
  CHANGELOG (Added).

### Deviations from the plan

- The search ran in three steps, each reproducible from the tool: from the
  configuration's start (10 rounds, 254 runs on 10,000 cells,
  `out/M4-60/search.log`), whose result met every threshold on 10,000
  cells but not on 40,000 (the annual temperature 2.555 K against 2.5);
  from that result with `--margin 0.95 --step-scale 0.5` (6 rounds, 162
  runs, `search-margin.log`), whose result met them on 40,000 cells but
  with the thermal depth at 0.4 and `β` at 0.5, outside the ranges their
  sources give (review round 1, R1-1); and, the ranges set to their
  sources (the thermal depth 0.12–0.36, `β` 0.59–0.65, `U_g` back to the
  plan's 0–4), from that result again with the same options (6 rounds,
  `search-cited.log`): the tuned values below. The configuration's start
  values are now that step's start, so that the documented command
  reproduces it (replayed: the same log, `search-cited-rerun.log`).
  `--start`, `--step-scale`
  and `--margin` were added for it, and the pruning keeps every ratio at
  most 1. A refinement on 40,000 cells, several runs at a time, was set
  aside for the machine's memory.
- The exploration's comparison of the model's air over the ocean with the
  observed 2 m air (not the plan; dropped): M4-08's comparison stays.
- `B` and `Γ` are not tuned (above, "Parameters"); `ε_c` and `ε_o` at most
  1. The albedo of snow and ice, `g`, `γ`, `U_g` and `δ` have no published
  range: their ranges are those the owner approved with the plan, labelled
  so in the configuration.

### The tuned values

| Parameter (`--set` key) | Default | Tuned | Range |
| --- | --- | --- | --- |
| `A`, `sea_surface_balance.olr_at_freezing_w_m2` (W/m²) | 203.2 | 209.5 | 202–212 |
| `D⊕`, `sea_surface_balance.diffusion_w_m2_k` (W m⁻² K⁻¹) | 0.455 | 0.475 | 0.38–0.65 |
| `α_land`, `sea_surface_balance.land_albedo` | 0.363 | 0.28 | 0.25–0.40 |
| `α_ocean`, `sea_surface_balance.ocean_albedo` | 0.263 | 0.283 | 0.22–0.30 |
| `α_ice`, `sea_surface_balance.ice_albedo` | 0.6 | 0.55 | 0.50–0.65 (plan) |
| `g`, `sea_surface_balance.inversion_transport_factor` | 0.5 | 0.7 | 0.3–1 (plan) |
| `γ`, `sea_surface.air_sea_coupling_w_m2_k` (W m⁻² K⁻¹) | 23.4 | 27.4 | 15–35 (plan) |
| `U_g`, `moisture.gust_speed_m_s` (m/s) | 0.5 | 3.75 | 0–4 (plan) |
| `δ`, `moisture.divergent_fraction` | 0.5 | 0.15 (bound) | 0.15–1 (plan) |
| `r_c`, `moisture.precipitation_threshold` | 0.85 | 0.7 (bound) | 0.7–0.9 |
| `β`, `moisture.recycling_fraction` | 0.6 | 0.59 (bound) | 0.59–0.65 |
| `h`, `circulation.thermal_depth`; `ε_c`, `ε_o` | 0.36; 1, 0.75 | unchanged (`h` never moved from its start, its default and upper bound; `ε_c`, `ε_o` pruned) | 0.12–0.36; 0.5–1 |

`out/M4-60/tuned_set.txt` holds the eleven `--set` arguments. Three sit at
the ends of their ranges, all of the moisture: its rain as spread out as
its parameters allow (`δ`, `r_c`) and its land recycling as small as
observed (`β`), the zonal profile of the rain asking for more than the
parameters can give (M4-64).

### Evidence

1. `ClimateParams`, `climate_with`: every golden value unchanged (`mise run
   ci`); `kuniumi calibrate` without overrides gives M4-08's 40,000-cell
   report line for line (but the run time and the new `overrides = 0`)
   and the same 13 images byte for byte (`out/M4-60/40k-baseline`);
   `stage_tests::overrides_reach_their_models` (1,000 cells: the moisture
   with `U_g` = 2 m/s is `monthly_moisture_with` by hand, the models before
   it bit for bit; `A` − 5 W/m² warms the coupled state from 287.031 to
   290.722 K and leaves the energy balance without currents bit for bit;
   `γ` = 15 changes the coupled sea surface, the thermal depth 0.2 the
   circulation, each with that energy balance bit for bit; a brighter ice
   of the coupled state's energy balance reaches the moisture's energy
   limit and not the energy balance without currents' ice; that energy
   balance's own `A` − 5 W/m² gives `monthly_temperature_with` of it);
   `stage_tests::parameters_out_of_range_are_named`;
   `moisture::tests::the_energy_takes_the_albedo_it_is_given`
   (`evaporation_energy_with` of `for_planet` bit for bit the old one; a
   brighter ice changes exactly the cell-months under snow or ice).
2. `--set`: `calibrate::tests::every_override_key_names_its_own_parameter`
   (each key sets the field of its name in its model and nothing else;
   keys outside the list, `energy_balance.land_albedo` among them, are
   unknown), `overrides_change_only_the_named_parameters`,
   `bad_overrides_are_rejected` (malformed, unknown, non-finite and
   out-of-range overrides, the models unchanged, the model named); CLI
   tests `calibrate_applies_its_overrides` (two runs on synthetic data:
   `A` = 215 cools the climate by more than 1 K, the precipitation changes,
   the observations do not) and
   `calibrate_rejects_a_bad_override_before_running` (exit 2, no output
   directory, the keys listed); `calibrate_writes_the_report_and_its_images`
   checks `overrides = 0`; the help and parse tests list `--set`.
3. The search: the three logs under `out/M4-60/` (commands above); runs
   cached under `out/M4-60/search*/`. Running the tuned values with only
   their eleven overrides gives the search's report but for the `set`
   lines.
4. Scores, seed 1 (RMS of the zonal-mean errors in 5° bands; the ratios to
   the thresholds of `--score` in brackets):

   | Score | 10,000 baseline | 10,000 tuned | 40,000 baseline | 40,000 tuned | Threshold |
   | --- | --- | --- | --- | --- | --- |
   | temperature annual, all (K) | 4.359 | 2.412 | 4.513 | 2.487 (0.995) | 2.5 |
   | temperature January, all (K) | 3.704 | 2.378 | 3.693 | 2.270 (0.908) | 2.5 |
   | temperature July, all (K) | 5.604 | 2.763 | 5.837 | 2.913 (0.971) | 3.0 |
   | temperature annual, land (K) | 6.177 | 4.322 | 6.417 | 4.502 (0.900) | 5.0 |
   | global mean temperature error (K) | +1.932 | +0.099 | +1.934 | +0.091 (0.182) | 0.5 |
   | precipitation annual, all (mm/day) | 2.686 | 1.163 | 2.506 | 1.106 (0.737) | 1.5 |
   | precipitation January, all (mm/day) | 3.045 | 1.038 | 2.942 | 0.985 (0.657) | 1.5 |
   | precipitation July, all (mm/day) | 3.370 | 1.209 | 3.239 | 1.183 (0.789) | 1.5 |
   | precipitation annual, land (mm/day) | 1.949 | 1.158 | 1.805 | 1.101 (0.917) | 1.2 |
   | global mean precipitation error | +1.5 % | −1.9 % | +2.7 % | −1.7 % (0.175) | 10 % |
   | largest annual temperature error (K) | +14.465 at 77.5° S | +11.768 at 82.5° S | +14.955 at 77.5° S | +11.770 at 82.5° S | — |
   | largest annual precipitation error (mm/day) | +7.007 at 2.5° S | +2.656 at 2.5° S | +6.365 at 7.5° S | +2.313 at 2.5° S | — |

   Every threshold is met on 40,000 cells, the annual temperature with
   little to spare (ratio 0.995); on another 40,000-cell grid (seed 2) too
   (0.994, 0.899, 0.975, 0.898, 0.196, 0.738, 0.656, 0.788, 0.923, 0.171;
   `out/M4-60/40k-tuned-seed2`). The climate converges without warnings:
   energy balance 13 years, coupled loop 22 → 20, moisture 3 → 4 (40,000
   cells); 159 s against 157 s.
5. Images (`out/M4-60/40k-tuned/`, against `40k-baseline/`):
   - `temperature_annual_difference.png`: the oceans within about ±3 K
     (the eastern subtropical oceans and the Southern Ocean 2–4 K warm, the
     North Atlantic 2–4 K cold), Siberia, Mongolia and northern China still
     more than 10 K too cold, Arabia and India 3–8 K, western North
     America 3–6 K too cold and its east 2–5 K too warm, Japan and
     eastern China 5–10 K too warm, Antarctica more than 10 K too warm
     (baseline: every ocean 2–6 K warm and Eurasia and Africa 5–10 K cold).
   - `zonal_temperature_{annual,january,july}.png`: the model (red) on the
     observation (black) from 60° S to 60° N within 1–2 K, the Antarctic
     8–12 K above it in every month, the northern land (light red) below
     the observation (grey) from 15° N to 45° N.
   - `precipitation_annual_model.png` and `_difference.png`: one rain band
     along the equator across the Pacific and the Atlantic, too wet there
     and too dry at the western Pacific warm pool and over India and
     Southeast Asia (no monsoon); dry subtropics on the eastern sides of
     the oceans (Baja California, the Sahara's coast, the Namib, the
     Atacama, western Australia) and dry interiors (Sahara, Arabia,
     central Asia, Australia); heavy rain on the windward coasts and
     ranges (the Pacific Northwest, southern Chile, Norway, the Andes and
     East Africa) beyond the observed; the storm tracks of the North
     Pacific, the North Atlantic and the Southern Ocean 1–2 mm/day too dry.
   - `zonal_precipitation_{annual,january,july}.png`: the model's
     equatorial peak a little above the observed and on the equator
     (observed at 5–10° N in July), the subtropical minima, the storm-track
     maxima lower than observed; the tropical land a little wetter than
     observed, the southern land (Patagonia, New Zealand) about twice the
     observation.
   - The design's checks: the subtropical west-coast deserts are dry and
     the westerlies' west coasts wet (too wet); the monsoons are missing
     (M4-65).
6. Follow-ups M4-61 to M4-65 in `docs/tickets/README.md`.
7. `mise run ci` passed after the round-2 fixes (exit 0, 39 min 7 s with
   `RUST_TEST_THREADS=12` for the machine's memory; `out/M4-60/ci3.log`;
   before them `ci.log` and `ci2.log`): fmt, clippy, rustdoc, the browser
   build's lints, 2,655 tests in debug and release, MSRV 1.85.0,
   cargo-deny (advisories, bans, licences, sources ok); every golden value
   unchanged.

### Review

- Round 1 (CHANGES_REQUESTED): R1-1 blocker, the tuned thermal depth
  (0.4) and recycling (0.5) lay outside the ranges their sources give,
  `U_g`'s range had been widened after the approval, and the ranges of
  `γ`, `δ` and the ice albedo cited single values: the ranges set to
  their sources (thermal depth 0.12–0.36, `β` 0.59–0.65), `U_g` back to
  0–4, the others labelled as approved with the plan, and the search rerun
  within them (the tuned values above). R1-2 minor, keys outside
  `OVERRIDE_KEYS` were accepted: rejected now. R1-3 minor, out-of-range
  values ran (a panic later, or a meaningless climate):
  `ClimateParams::out_of_range` checks them before the run. R1-4 minor,
  the sea surface's and the circulation's overrides and the moisture's
  albedo were not tested through `climate_with`, nor the keys' fields by
  name: tested. R1-5 nit: D-11 extended, the docstring's commands.
- Round 2 (APPROVE): R2-1 minor, four places still called every range
  published, and `A`'s and `D`'s bounds were wider than their sources'
  numbers: reworded, `A` 202–212 and `D` 0.38–0.65 (the search's log
  replayed from the cache unchanged, `search-cited-rerun2.log`). R2-2
  minor, no test of an `energy_balance` override: added. R2-3 nit,
  parameters in range can still leave no physical climate (`A` = 1,000):
  documented. R2-4 nit, `h` was not pruned but never moved: corrected.
- Round 3 (APPROVE): the round-2 findings resolved (the reviewer replayed
  the search from the cache with the narrowed bounds, reran the tuned set
  on 40,000 cells, byte for byte the same images, and `mise run ci`).
  R3-1 nit, M4-61 still said the thermal depth was pruned: corrected.
  R3-2 nit, two lines not rewrapped: rewrapped.

### Follow-ups

- M4-61 (draft): the tuned values as the defaults (world-breaking), M4
  met.
- M4-62 to M4-65 (drafts): the Antarctic plateau, the northern
  continents' winter, the rain bands and storm tracks, the Asian monsoon.

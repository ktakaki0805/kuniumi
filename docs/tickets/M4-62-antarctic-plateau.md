# M4-62 The cold of the Antarctic plateau

- Status: done
- Milestone: M4
- Depends on: M4-61
- Crates: kuniumi-sim (stages/climate: energy_balance, sea_surface, coupling, moisture), kuniumi-cli (calibrate), `tools/` (calibrate_search.py, calibrate_search.json, README.md)
- Design: 気候モデル / 構成要素; 気候モデル / 較正：地球を正解として使う
- Decisions: none

## Goal

The surface of a high ice sheet is as cold as observed: the Antarctic
plateau's annual mean within a few kelvin of the reanalysis on Earth's
relief, instead of about 10 K too warm.

## Chosen with the owner (refinement)

The draft left to the owner the amount by which the Antarctic bands must
improve, and the change itself needs parameters that neither the design
nor `docs/decisions.md` gives. Before asking, an exploration on this
branch measured the cause and what each candidate change reaches (below,
"Exploration"; it changes no world). The owner chose option 1
(2026-12-11), with its ranges, its target and its split; the others are
kept for the record.

1. **Chosen.** Ice sheets in the coupled state's energy balance: a
   land cell is an ice sheet by the snow cover of its warmest month of the
   year before (all of it where that month stayed at or below `T_f` =
   −10 °C, NCC81's edge of permanent ice), with
   (a) the top-of-atmosphere albedo of an ice sheet `α_sheet` in place of
   `α_ice` (range to approve 0.65–0.75: top-of-atmosphere albedos of about
   0.64–0.72 over the East Antarctic plateau at solar zenith angles of
   55–85°, modelled and from CERES, A. Radkevich & S. Kato, NASA
   20160007460; `α_ice` = 0.55 is the zonal snow and sea ice of M4-60's
   tuning), and (b) the surface
   inversion of an ice sheet in the dark, `k z` below the column's
   temperature at the height `z`, weighted by the share of the dark as
   the winter inversion's transport is (range to approve 0–7.5 K/km: the
   winter inversion exceeds 20 K over the plateau and weakens towards the
   coast, Phillpot & Zillman 1970; above 25 K in the interior, Connolley
   1996); both tuned with M4-60's search, `A` with them if the global mean
   drifts. Target on 40,000 cells (seed 1): each of the five Antarctic
   bands (67.5° S to 87.5° S) within ±6 K in the annual mean and in July
   (now up to +11.8 and +12.1 K), every threshold of M4-60 met.
   Explored (a mask of the perennial cells fixed from the default run,
   `α_sheet` 0.70, `k` 5 K/km): the bands +0.3 to +4.8 K (annual), −3.3 to
   +3.4 K (July); the scores 1.79 / 2.17 / 2.23 / 3.36 K (annual,
   January, July, land; now 2.487 / 2.270 / 2.913 / 4.502). World-breaking
   (the coupled state wherever land keeps its snow all year). Greenland,
   already 3–4 K too cold (6–8 K in January above 1 km), cools further; it
   shares the northern cold of M4-63. **Split:** the comparison of the
   plateau's budget with an observed one (a new dataset, the NCEP/NCAR
   Reanalysis 1 top-of-atmosphere fluxes of the same PSL server, licence
   as the 2 m temperature's, recorded in D-16; and a zonal budget section
   in `kuniumi calibrate`'s report) becomes a new draft ticket M4-68; this
   ticket records the model's budget (Exploration) only. Together they are
   about 900 lines.
2. The inversion only, as (b) (the surface temperature that the model
   reports; the energy balance unchanged): the winter part goes, the
   summer's +6–8 K stays. Explored (`k` 5 K/km): the bands +3.8 to +7.7 K
   (annual), −1.6 to +5.1 K (July); 2.07 / 2.34 / 2.41 / 3.65 K. Target
   ±8 K.
3. The ice sheet's albedo only, as (a): the summer part goes, the winter
   stays. Explored (0.70): the bands +2.9 to +9.7 K (annual), +2.3 to
   +10.4 K (July); 2.19 / 2.15 / 2.64 / 4.13 K. Target ±10 K.
4. First the design's 氷床 component (ice accumulated where the year's
   snowfall exceeds the melt, its albedo and height), as a new ticket; this
   one blocked on it and then adding the inversion.

In the review (round 1, R1-1) the inversion `k z` proved unbounded: on
the 13.6 km mountains of the cold corners of the bounds tests (corner 8 at
seed 3, 1,000 cells) the default 4.5 K/km left a 61 K inversion and a
surface of 24 K, and 6.5–7.5 K/km, inside the approved range, a surface
below 0 K, on which the moisture panicked. The owner chose (2026-12-11) to
cap it at `ΔT_max` = 25 K, `min(k z, 25 K) s f w` (Connolley 1996:
above 25 K in the interior; Phillpot & Zillman 1970: generally above
20 K), `k`'s range unchanged; on Earth's relief of 40,000 cells the
largest inversion is about 18 K (Antarctica) and the largest `k z` of
land with an ice sheet 24.5 K (a cell of the Karakoram, a share of 0.28;
review round 2, R2-1), under the cap. The other options were a cap by height,
`k min(z, 4 km)`, and `k` narrowed to 0–6 K/km with the few-kelvin
surfaces recorded.

## Exploration (before the owner's answer)

`kuniumi calibrate --data data/earth` (seed 1) with a scratch patch
(`out/M4-62/explore.patch`, reverted): a dump of every cell's monthly
sea-level and surface temperature, albedo, insolation and observed
temperature (`out/M4-62/dump-base-40k.txt`; the scripts
`out/M4-62/*.py` give the report's scores from it to the third decimal),
and environment switches for the candidates. 40,000 cells unless stated.

- **If the Antarctic land were perfect** (its cells set to the
  observation): 1.697 / 2.000 / 2.279 / 3.062 K (annual, January, July,
  land; now 2.487 / 2.270 / 2.913 / 4.502): Antarctica is more than half of
  the annual mean square error.
- **The model's budget** (annual zonal means, W/m²; the band's mean height
  over its cells): 87.5° S (2,623 m) absorbs 78.6, emits 181.4 and takes
  102.8 from the transport, at a planetary albedo of 0.55; 82.5° S
  (1,899 m) 86.6, 183.8, 97.2; 77.5° S 90.1, 187.5, 97.4; 72.5° S 97.9,
  192.1, 94.2; 67.5° S 113.3, 197.4, 84.1. In July (dark) the 87.5° S band
  emits 155.0 W/m², in January it absorbs 230.8 and emits 220.2. Had the
  column the observed surface temperature with 6.5 K/km, it would emit
  about 205 W/m² in January and 125–131 W/m² in July above 3 km (the
  model 219 and 158–163).
- **The error by height** (Antarctic land, annual / January / July, K):
  0–0.5 km (mostly the ice shelves) +10.1 / +6.8 / +11.0; 0.5–1 km +6.6 /
  +5.6 / +5.8; 1–1.5 km +6.4 / +5.1 / +5.3; 1.5–2 km +7.5 / +5.5 / +6.2;
  2–2.5 km +10.7 / +6.8 / +10.2; 2.5–3 km +12.1 / +6.5 / +12.4; 3–3.5 km
  +14.3 / +6.7 / +15.3; 3.5–4 km +15.0 / +6.4 / +16.3. Two parts: a summer
  error of +5–7 K at every height, and a winter error that grows with the
  height. The model's January sea-level temperature is 277.7 K at every
  height (the observation with 6.5 K/km: 270–272 K); the ice shelves melt
  out in the model's summer (+3.4 °C, the land's dark albedo).
- **The transport does not cause the summer part**: the land's diffusion
  scaled by `e^{−z/H}` (the column's mass, as `D ∝ p` of WK97): `H` = 8 km
  takes the largest band from 11.77 to 10.66 K (10,000 cells), and even
  `H` = 1 km (a third of the transport at 1 km) leaves January +3.6 to
  +7.5 K at every height while the high plateau's July turns 13–22 K too
  cold; the January score rises (2.38 → 2.68 at 8 km, 4.85 at 1 km) as
  Greenland and the northern high land cool.
- **Brighter snow everywhere hurts the north**: `α_ice` 0.65 for all land
  snow: the largest band 8.7 K but the planet 1.45 K colder and 3.18 /
  3.57 / 3.26 / 5.47 K (10,000 cells); 0.70 above 1 km: 1.05 K colder;
  snow brighter as it cools below `T_f` (0.65–0.75 reached at −30 or
  −40 °C): 1.3–2.1 K off the largest band, 0.5–0.8 K colder, January
  2.6–2.8 K.
- **An inversion on all snow-covered land hurts the north**: `k z f w`
  (`f` the snow cover, `w` the dark share of the winter inversion) on
  every land cell, 5 K/km: 2.09 / 2.63 / 2.30 / 3.81 K, January above its
  threshold (Greenland, Tibet and the northern land in the dark are
  already too cold); a uniform 10 K: 2.34 / 3.61 / 2.29 / 4.27 K.
- **On the land under snow all year only** (1.4 % of the sphere: most of
  the Antarctic ice sheet above the coast, and Greenland): the inversion
  (5 K/km) 2.07 / 2.34 / 2.41 / 3.65 K; the albedo (as a fixed mask) 0.65,
  0.70, 0.75: 2.28 / 2.18 / 2.72 / 4.25, 2.19 / 2.15 / 2.64 / 4.13, 2.11 /
  2.15 / 2.59 / 4.02 K, the planet 0.22–0.43 K colder, the precipitation
  scores within 0.015 mm/day of before; both (0.70,
  5 K/km) 1.79 / 2.17 / 2.23 / 3.36 K, the planet 0.39 K colder than
  observed (the threshold 0.5 K), the bands as in option 1; with 3 K/km
  1.92 / 2.16 / 2.34 / 3.59 K and the bands +2.8 to +6.7 K.

## Scope

Found by M4-60 (its Result gives the numbers): after the tuning within
published ranges, the zonal means from 67.5° S to 87.5° S remain the
largest temperature errors on Earth's relief, about +4 to +12 K in the
annual mean and more in the southern winter, and they alone keep the
annual temperature RMS near its threshold. No parameter within its range
removes them: the model's surface is its sea-level temperature less 6.5
K/km, under a zonal-mean planetary albedo of snow and ice (0.55–0.6),
while the plateau has a surface albedo near 0.8 and a strong surface
inversion, most of the year in the dark.

In:
- The cause on Earth's relief: the model's budget and its errors by height
  and season (Exploration), recorded in the Result.
- Ice sheets in the coupled state's energy balance: their albedo and their
  surface inversion (Implementation notes), with their sources and the
  ranges the owner approves.
- Their two parameters as `kuniumi calibrate --set` keys and in
  `tools/calibrate_search.json`; the tuning; the scores of `kuniumi
  calibrate` before and after, every threshold of M4-60 still met.
- World-breaking: golden values and the generated-world tests that move,
  the design's 気温 row and 較正 section, `CHANGELOG.md`.
- M4-68 (draft): the observed top-of-atmosphere budget in the Earth
  calibration.

Out:
- The sea ice around Antarctica, unless the cause lies there.
- The observed budget (M4-68); the design's 氷床 component (ice that
  accumulates, its thickness and height).
- Greenland's and the northern continents' cold (M4-63).

## Implementation notes

### Ice sheets (kuniumi-sim, energy_balance)

- `EnergyBalanceParams` gains `ice_sheet_albedo` (`α_sheet`) and
  `ice_sheet_inversion_k_m` (`k`, K/m). The energy balance without
  currents takes `α_sheet = α_ice` and `k = 0`, so that it is bit for bit
  as before; the coupled state's (`SeaSurfaceParams::energy_balance`)
  takes the tuned Earth values, as M4-61's constants.
- The ice-sheet share `s_i` of a land cell (0 at sea) is the snow cover
  `f(T_w)` of its warmest monthly-mean surface temperature `T_w` of the
  year before: 1 where that month stays at or below `T_f`, 0 at and above
  `T_m`, linear between (continuous, so that a cell near the edge does not
  jump between years; the exploration's fixed mask was the cells with
  `s = 1`). The first year takes the shares
  of the start (the warm start's annual-mean state or the starting
  climate's monthly temperatures); each year's end updates them from the
  year just run, before the balance step, which keeps them; at a periodic
  state they are those of its own year.
- Albedo under snow: `α = (1 − f) α_free + f (α_ice + s (α_sheet − α_ice))`
  in every place that forms it (`albedos`, `cell_sunlight`, the step's
  `annual_absorbed_w_m2`, the warm start's annual sunlight, the moisture's
  energy limit). The albedo still does not rise with the temperature, so
  the balance step stays monotone.
- The surface temperature that the model reports on land:
  `T_s = T − Γ z − min(k z, ΔT_max) s f w` (the cap of 25 K chosen with the
  owner in the review, below), with `f` the snow cover and `w` the dark
  share of the winter inversion (`EnergyBalanceParams::inversion_factor`'s
  `w`) of each sub-step, averaged over the month like the temperature.
  The inversion only lowers the 2 m air below the column: the snow cover,
  the shares and the energy balance use `T − Γ z`.

### Earth calibration (kuniumi-cli, tools)

- `OVERRIDE_KEYS` gains `sea_surface_balance.ice_sheet_albedo` and
  `sea_surface_balance.ice_sheet_inversion_k_m` (41 keys); their tests.
- `tools/calibrate_search.json` gains both with the approved ranges; the
  search tunes them (and `A` if the global mean drifts) on 10,000 cells
  and the result is confirmed on 40,000 cells.

### Tests

- Unit: the share's ramp; the albedo with and without a share; a planet
  without perennial land snow bit for bit as before; the inversion only in
  the reported surface temperature (`k` changes no sea-level temperature);
  the energy balance's budget closes with ice sheets.
- The Antarctic bands of the 40,000-cell calibration (the criterion) in the
  Result; golden values recorded again only after the other tests pass and
  the maps are viewed.

## Acceptance criteria

- [x] The Antarctic bands (67.5° S to 87.5° S) each within ±6 K of the
      reanalysis in the annual mean and in July on 40,000 cells (seed 1,
      `kuniumi calibrate` without overrides); every threshold of M4-60
      met; the maps and charts in `out/M4-62/` viewed and described.
- [x] The cause recorded: the model's budget and errors by height and
      season before and after.
- [x] The parameters within the approved ranges, cited; `--set` keys and
      the search's configuration; unit tests above.
- [x] M4-68 added as a draft; `CHANGELOG.md` (Changed, World-breaking);
      the design's 気温 row and 較正 section.
- [x] `mise run ci` passes.

## Verification

```sh
cargo run --release -p kuniumi-cli -- calibrate --data data/earth --out out/M4-62/40k
mise exec -- python tools/calibrate_search.py --config tools/calibrate_search.json \
    --score out/M4-62/40k/report.txt
```

## Result

### What was done

- Ice sheets in the coupled state's energy balance (`energy_balance`,
  module documentation "Ice sheets"): `EnergyBalanceParams` gains
  `ice_sheet_albedo` (`α_sheet`) and `ice_sheet_inversion_k_m` (`k`), with
  `ice_sheet_share`, `snow_albedo`, `albedo_with_ice_sheet` and
  `ice_sheet_inversion_k`; `EnergyBalance` keeps each cell's share
  (`ice_sheets`, `set_ice_sheets`, `ice_sheet_shares`) and its albedo under
  snow in every place that forms the albedo (`albedos`, `cell_sunlight`,
  the warm start's annual sunlight, the step's `annual_absorbed_w_m2`), and
  reports the monthly surface temperature with the inversion
  (`month_surface_temperature_k`, which `Seasons::surface_k` now takes with
  the month and its insolation). The coupled loop sets the ice sheets of
  the year before's monthly means (of its start in the first year); the sea
  surface alone those of its input temperature, so that the loop's first
  year is still its first year bit for bit; the energy balance alone has
  none (`for_planet`: `α_sheet = α_ice`, `k = 0`). The moisture's energy
  limit takes the ice sheets' albedo, and the moisture the column's surface
  `T − Γ z` (its shares, snow, vapour and latent heat; without the
  inversion, which lowers only the reported 2 m air; review round 1).
- The tuned constants: `SeaSurfaceParams::EARTH_ICE_SHEET_ALBEDO` 0.72,
  `EARTH_ICE_SHEET_INVERSION_K_M` 4.5 × 10⁻³ K/m and
  `EARTH_OLR_AT_FREEZING_W_M2` 208.25 W/m² (209.5), each documented with
  its range and source.
- `kuniumi calibrate`: the keys `sea_surface_balance.ice_sheet_albedo` and
  `sea_surface_balance.ice_sheet_inversion_k_m` (41), and the January and
  July zonal means in `report.txt` (`zonal_january`, `zonal_july`), which
  the criterion needs; `tools/calibrate_search.py --keys` and the two
  parameters in `tools/calibrate_search.json`; `tools/README.md`.
- Documents: the modules' documentation (energy balance "Ice sheets" and
  "Limitations", the coupled loop's step 3, the moisture's energy limit,
  the sea surface's constants and "Calibration"), the design's 気温 row and
  較正 section, `CHANGELOG.md` (Changed, World-breaking), M4-68, notes in
  M4-63 (Greenland) and M4-67 (the loops), the bounds tests' record in
  `lib.rs`.
- Tests (written first: they failed to compile before the API existed):
  `energy_balance::tests::an_ice_sheet_is_the_snow_cover_of_its_warmest_month`,
  `an_ice_sheet_brightens_its_snow_only`, `an_ice_sheet_needs_land`,
  `an_ice_sheet_needs_a_share_in_the_unit_interval`,
  `an_ice_sheet_s_inversion_lowers_only_its_reported_surface` (hand
  values), `without_an_ice_sheet_the_balance_is_as_before` (bit for bit),
  `energy_is_conserved_under_ice_sheets`;
  `stage_tests::ice_sheets_cool_the_coupled_state_s_plateau` (a plateau of
  3,000 m poleward of 70° S on 1,000 cells: an ice sheet, colder, its dark
  reported surface `k z` below the column, the energy balance without
  currents bit for bit); the moisture's energy tests with the ice sheets'
  albedo; the CLI's report test reads the January and July zonal lines.

### Deviations from the plan

- `A` is 208.25 W/m², not the search's 208.5: on 40,000 cells the two
  score the same (the objective 4.316 against 4.308; every ratio within
  0.03), but 208.5 leaves two hot water worlds of the bounds tests
  unsettled on 1,000 cells, corner 112 at seed 3 (the bounds test fails)
  and corner 114 at seed 2, a knife edge (208.0, 208.25, 208.75, 209.0
  and 209.25 settle corner 112 at seed 3; 208.75 leaves corner 114 at
  seed 1); 208.25 keeps the bounds tests' planets at seeds 1 to 3 as they
  were (only corner 112 at seed 1 unsettled, as since ticket M4-52).
- The inversion of the reported surface takes the month's means (its snow
  cover, sunlight and emission), not each sub-step's: the reported
  temperature is the monthly mean's diagnostic, which the energy balance
  never reads.
- The sea surface alone (`monthly_sea_surface_temperature`, and the tests'
  models that mirror it) takes the ice sheets of its input temperature, so
  that the coupled loop's first year stays its first year bit for bit.
- The inversion is capped at 25 K (the owner's choice in the review,
  above), and the moisture takes the column's surface `T − Γ z`, as the
  plan said of the snow and the shares (review round 1, R1-2; the
  implementation had given it the reported surface).
- `kuniumi calibrate` reports the January and July zonal means
  (`zonal_january`, `zonal_july`), which the criterion reads, and
  `tools/calibrate_search.py` gained `--keys` to tune only the three
  parameters.

### Evidence

1. The Antarctic bands and the thresholds (40,000 cells, seed 1,
   `kuniumi calibrate --data data/earth --out out/M4-62/40k` without
   overrides; 156 s; energy balance 13 years, coupled loop 21, moisture 4,
   no warning; run again after review round 1, whose cap and column
   surface leave every temperature of the report the same and move the
   precipitation's scores by at most 0.003 mm/day, `out/M4-62/40k-r0`
   before). Errors of the zonal means (model − reanalysis, K):

   | Band | Annual before → after | July before → after | January before → after |
   | --- | --- | --- | --- |
   | 87.5° S | +10.9 → −0.97 | +9.6 → −3.44 | +8.5 → −1.69 |
   | 82.5° S | +11.8 → +2.87 | +10.9 → +1.50 | +8.5 → +0.13 |
   | 77.5° S | +11.7 → +3.56 | +12.1 → +3.10 | +6.2 → −0.71 |
   | 72.5° S | +8.3 → +2.64 | +8.6 → +2.18 | +4.0 → −0.63 |
   | 67.5° S | +4.4 → +2.22 | +4.1 → +1.72 | +2.2 → +0.56 |

   Every band within ±6 K in the annual mean and in July. The scores
   (`tools/calibrate_search.py --score`; before is M4-61's
   `out/M4-61/40k`):

   | Score | Before | After | Threshold | Ratio |
   | --- | --- | --- | --- | --- |
   | temperature annual, all (K) | 2.487 | 1.525 | 2.5 | 0.610 |
   | temperature January, all (K) | 2.270 | 1.839 | 2.5 | 0.736 |
   | temperature July, all (K) | 2.913 | 2.118 | 3.0 | 0.706 |
   | temperature annual, land (K) | 4.502 | 2.775 | 5.0 | 0.555 |
   | global mean temperature error (K) | +0.091 | +0.118 | 0.5 | 0.236 |
   | precipitation annual, all (mm/day) | 1.106 | 1.125 | 1.5 | 0.750 |
   | precipitation January, all (mm/day) | 0.985 | 1.018 | 1.5 | 0.679 |
   | precipitation July, all (mm/day) | 1.183 | 1.179 | 1.5 | 0.786 |
   | precipitation annual, land (mm/day) | 1.101 | 1.140 | 1.2 | 0.950 |
   | global mean precipitation error | −1.7 % | 0.0 % | 10 % | 0.000 |

   The largest annual error is now +3.56 K at 77.5° S (11.77 K at 82.5° S
   before); January's −9.32 K at 77.5° N and July's −3.72 K at 37.5° N
   (the northern land, M4-63). The images (`out/M4-62/40k/`, viewed):
   `temperature_annual_difference.png` shows the Antarctic plateau white to
   light blue (within a few kelvin) where it was dark red, the Ross and
   Filchner–Ronne ice shelves and parts of the coast still dark red,
   Greenland now deep blue, Siberia and central Asia unchanged (more than
   10 K too cold); `zonal_temperature_{annual,january,july}.png` the model
   on the observation south of 65° S in every month (8–12 K above it
   before); `precipitation_annual_difference.png` as M4-61's.
2. The cause (the scratch dump of `out/M4-62/explore.patch`'s
   `calibrate.rs` part, `out/M4-62/dump.patch`, before and after;
   `out/M4-62/budget2.py`): before, the summer error was 5–7 K at every
   height of the Antarctic land, insensitive to the transport, and the
   winter error grew with the height, 5 K at 1–1.5 km to 16 K at 3.5–4 km
   (Exploration). After, by height (annual / January / July, K):
   0–0.5 km (the ice shelves, which melt out and are no ice sheets)
   +7.9 / +3.1 / +9.7; 0.5–1 km +3.7 / +1.9 / +3.0; 1–1.5 km +1.5 / +0.7 /
   −0.2; 1.5–2 km −0.5 / −1.5 / −2.9; 2–2.5 km +0.7 / −1.7 / −1.4;
   2.5–3 km +0.3 / −3.3 / −1.3; 3–3.5 km +0.7 / −4.1 / −0.6; 3.5–4 km
   −0.4 / −5.5 / −1.6. The budget of the bands (annual, W/m²; absorbed,
   emitted, taken from the transport, before → after):

   | Band | Absorbed | Emitted | Transport |
   | --- | --- | --- | --- |
   | 87.5° S | 78.6 → 48.9 | 181.4 → 173.8 | 102.8 → 125.0 |
   | 82.5° S | 86.6 → 61.8 | 183.8 → 176.6 | 97.2 → 114.8 |
   | 77.5° S | 90.1 → 67.4 | 187.5 → 181.1 | 97.4 → 113.6 |
   | 72.5° S | 97.9 → 80.4 | 192.1 → 186.7 | 94.2 → 106.3 |
   | 67.5° S | 113.3 → 105.8 | 197.4 → 193.1 | 84.1 → 87.3 |

   The brighter summer takes 23–30 W/m² of sunlight poleward of 75° S, the
   column cools (at 87.5° S by 3.05 K at sea level, 259.73 → 256.68 K; the
   emission falls by 7.6 W/m² with `A` 1.25 W/m² lower), and the colder cap
   draws more heat from the transport; the surface is 11.9 K colder in the
   annual mean, 3.05 K of it the column and 8.8 K the inversion in the
   dark (review round 1, R1-4). Greenland, by height (annual /
   January / July, K): 1.5–2 km −3.6 / −8.0 / −4.8 → −7.2 / −12.7 / −6.3;
   2–2.5 km −3.0 / −6.4 / −5.4 → −10.1 / −15.2 / −10.1; 2.5–3 km
   −3.7 / −6.8 / −6.8 → −12.6 / −17.9 / −12.8; 3–3.5 km −3.4 / −5.8 /
   −7.6 → −13.5 / −18.5 / −14.3 (recorded in M4-63).
3. The parameters and their sources: `α_sheet` 0.72 within 0.65–0.75,
   `k` 4.5 K/km within 0–7.5 K/km (both the ranges approved with the plan,
   cited in their constants' documentation, `tools/calibrate_search.json`
   and the design), `A` 208.25 W/m² within its published 202–212. The
   search (`out/M4-62/search.log`, 35 runs on 10,000 cells; command in
   `tools/README.md`): start 18.50 (the global mean 0.66 K too cold), tuned
   4.717 at `A` 208.5, `α_sheet` 0.72, `k` 4.5 K/km; on 40,000 cells
   4.308, with `A` 208.25 4.316 (`out/M4-62/40k-tuned`, `40k-a208.25`).
   The `--set` keys: `calibrate::tests::every_override_key_names_its_own_parameter`
   covers the two new keys.
4. M4-68 in `docs/tickets/README.md`; `CHANGELOG.md` (Changed,
   World-breaking); the design's 気温 row and 較正 section.
5. The tests of the world-breaking change (release and debug,
   `out/M4-62/impl-release-2.log`, `impl-debug-1.log`, then CI): the
   generated world's calibration (`earth_is_calibrated_with_its_coupled_climate`;
   40,000 cells 286.708 → 287.185 K, `P₂` −28.507 → −28.295 K, worst band
   2.82 → 2.61 K, 0.937 → 0.965 m/yr, 26.46 → 27.39 kg/m²; 10,000 cells
   287.283 → 288.033 K; the bounds 287.2 ± 0.3 K, −28.3 ± 0.5 K and
   288.0 ± 0.5 K, the margins of M4-61); the other generated-world tests
   pass with their bounds (the tropical transport 0.92–1.00 PW at 10–20° N,
   the warm pool +2.81 K, the cold equator 1.65 and 1.45 K, the rain 2.47,
   0.583 and 0.505 times the mean, the frozen Arctic Ocean 34.35 K with its
   warmest month +1.13 °C, Earth's loop never relaxed in 20 years);
   `the_hot_water_worlds_settle_on_finer_grids` takes corner 113 at seed 4
   (33 years) in place of seed 7 (64 years now), and the CLI's warnings
   test corner 112 at seed 8 (1.09 K in its 100th year) in place of seed 6,
   which settles. The bounds (`out/M4-62/scan-*.tsv`, the scratch scan
   `out/M4-62/m4_62_scan.rs`, run as an example of `kuniumi-sim` and
   removed): the 135 planets at seeds 1 to 3 as before (only corner 112 at
   seed 1 unsettled; 1,434, 1,348 and 1,269 years summed against 1,431,
   1,310 and 1,266); corners 112–127 at seeds 1 to 10 two unsettled loops
   (five before); M4-38's 864 planets 18 (18 before; corner 16 at 0° and
   e = 0.0167 at seeds 5 and 8 newly, two others newly settled; follow-up
   M4-67, noted there); corners 112–114 at seeds 1 to 12 on 10,000 cells
   23 of 36 (23 before; 26 minutes). Every value finite.
6. The golden values recorded again only after every other test passed in
   both builds and the generated world's maps were viewed
   (`kuniumi generate --seed 1 --cells 40000 --out out/M4-62/world`, 3 min
   8 s, no warning; `temperature_annual.png` against `out/M4-61/world`:
   the same pattern, a little warmer everywhere with the lower `A`, its
   high ranges in the north and south as dark as before; generated again
   after review round 1, the same to the eye as before it,
   `out/M4-62/world-r0`), and recorded once more after the review's cap
   and column surface, which change the generated worlds' high ice sheets
   and their moisture: the coupled mixed layer 0xBF3F_7FBA_72B3_8C8F
   (20 years), the sea surface 0x8EF6_4FC9_7799_141A (14), the moisture
   0xF146_73B9_65F0_D16E (4), the stage's 30 fields and the CLI's 30
   climate fields (its 16 others unchanged); the same in both builds.
7. `mise run ci` passed (exit 0, 36 min 20 s with `RUST_TEST_THREADS=12`
   for the machine's memory; `out/M4-62/ci1.log`): fmt, clippy, rustdoc,
   the browser build's lints, 2,671 tests in debug and release, MSRV
   1.85.0, cargo-deny (advisories, bans, licences, sources ok); and on the
   tree after review round 1 (295e1ac; exit 0, 36 min 34 s,
   `out/M4-62/ci2.log`, 2,677 tests).

### Review

- Round 1 (CHANGES_REQUESTED; the reviewer re-ran `mise run ci`, the
  40,000-cell calibration and the world, the same as here): R1-1 major,
  the inversion `k z` was unbounded, a surface of 24 K on the 13.6 km
  mountains of a cold corner of the bounds tests at the default `k` and a
  panic in the moisture at 6.5–7.5 K/km: asked of the owner, who chose a
  cap of 25 K (`EnergyBalanceParams::ICE_SHEET_INVERSION_MAX_K`; "Chosen
  with the owner"); `a_cold_planet_s_ice_sheets_stay_within_the_inversion_s_cap`
  (corner 8 at seed 3 at 7.5 K/km: the deepest inversion 25.00 K, the
  coldest surface 60.22 K) and
  `an_ice_sheet_s_inversion_is_at_most_25_k`; Earth's calibration
  unchanged. R1-2 minor, the moisture took its shares, snow, vapour and
  latent heat from the reported surface: it takes the column's `T − Γ z`
  (the precipitation's scores move by at most 0.003 mm/day). R1-3 minor,
  the module documentation said the sea surface alone had no ice sheets:
  corrected. R1-4 minor, the split of the plateau's cooling ignored the
  change of `A`, and the budget after was given for one band: 3.05 K of
  the column and 8.8 K of the inversion, the five bands' budgets
  (Evidence 2). R1-5 minor, the `Crates:` line: completed. R1-6 minor,
  paths caught only by golden values: the stage test checks the column's
  cooling (5.05 K on its plateau), a run at `k` = 0 with the same
  sea-level temperatures bit for bit, and the yearly ice sheets from a
  start 60 K warmer (within 5.8 × 10⁻⁵ K; set once instead, 5.6 K away),
  and `the_step_s_sunlight_takes_the_ice_sheets_albedo` the step's
  sunlight.
- Round 2 (APPROVE; the reviewer re-ran `mise run ci`, the 40,000-cell
  calibration and the world, byte for byte as here, and the bounds scan at
  seeds 1 to 3 and the cold corners at 7.5 K/km: the inversion at most
  25.0 K, the coldest surface 60.2 K): R2-1 minor, "Earth's largest `k z`
  is about 18.5 K" was the largest inversion applied; the largest `k z` of
  land with an ice sheet is 24.5 K, a cell of the Karakoram with a share
  of 0.28, under the cap: reworded. R2-2 minor, the documentation of
  `Temperature::surface_k`, `monthly_moisture` and the climate's step 3
  still spoke of the reported surface, and `evaporation_energy_with`
  checked the surface it no longer reads: updated, the check on the
  column's surface (the golden values unchanged).

### Follow-ups

- M4-68 (draft): the observed top-of-atmosphere budget in the Earth
  calibration (split off with the owner).
- Recorded in existing drafts: Greenland's colder ice sheet in M4-63, the
  changed unsettled loops in M4-67.

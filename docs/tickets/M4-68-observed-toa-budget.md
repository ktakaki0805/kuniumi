# M4-68 The observed top-of-atmosphere budget in the Earth calibration

- Status: done
- Milestone: M4
- Depends on: M4-62
- Crates: kuniumi-cli (calibrate), `tools/` (earth_data.py, README.md)
- Design: 気候モデル / 較正：地球を正解として使う; 検証方法 / 実施方法
- Decisions: D-11, D-16

## Goal

`kuniumi calibrate` reports the zonal top-of-atmosphere energy budget of
the model (absorbed sunlight, outgoing longwave radiation, and the
transport as their difference) beside an observed one, so that a
structural error of the temperature can be traced to its budget on
Earth's relief.

## Scope

Split from M4-62 with the owner's choice (M4-62, "Chosen with the owner",
option 1): M4-62 measured the model's budget of the Antarctic plateau with
a scratch dump (its Exploration) and changed the model; this ticket makes
the comparison reproducible.

In:
- An observed top-of-atmosphere budget: the NCEP/NCAR Reanalysis 1 monthly
  long-term means 1991–2020 of the downward and upward shortwave and the
  upward longwave fluxes at the nominal top of the atmosphere (PSL,
  `ncep.reanalysis.derived/other_gauss`), the provider and licence of the
  2 m temperature already in D-16, or another dataset the owner prefers
  (CERES EBAF), recorded in D-16 before use; downloaded and converted by
  `tools/earth_data.py`.
- The model's budget of the coupled state at every cell and month, and a
  report section with the zonal means of both (annual, January, July) in
  the 5° bands of the scores.
- The Antarctic plateau's budget before and after M4-62, as the first use.
- The documents: D-16's table, the design's 較正 section (the dataset
  and the report's budget, replacing "M4-68 で行います"),
  `tools/README.md`, `CHANGELOG.md` (Added; Changed: two more data files).

Out:
- Changes to the model (no world changes; golden values unchanged).
- The planetary albedo and the implied meridional heat transport (PW) as
  report lines; the budget's maps.

## For the owner (refinement)

The dataset is the owner's choice of M4-62 (option 1, "the NCEP/NCAR
Reanalysis 1 top-of-atmosphere fluxes of the same PSL server"); the draft
left CERES EBAF open. Measured on 2026-12-11 for this refinement:

- The three PSL files exist (`dswrf.ntat`, `uswrf.ntat`, `ulwrf.ntat`,
  `.mon.ltm.1991-2020.nc`, 857,223, 1,054,510 and 1,027,591 bytes, the T62
  Gaussian grid 192 × 94 of the 2 m temperature, W/m², no missing values;
  the downward shortwave down to −0.16 W/m² in the polar night).
- Their global annual means (rows weighted by area, as `summary`): the
  insolation 341.90, the reflected 117.04, the outgoing longwave 237.74,
  so the absorbed sunlight 224.87 and the net −12.87 W/m², a planetary
  albedo of 0.342. Earth's is about 0.29 (G. L. Stephens et al. 2015,
  "The albedo of Earth", Rev. Geophys. 53, 141–163, from CERES), and its
  net under 1 W/m² (the heat the ocean takes up): the reanalysis's
  radiation is that of its own model and clouds, and its planet reflects
  about 17 W/m² too much (30 years in every value, none missing). The
  model on Earth's relief (M4-62's dump, `out/M4-62/dump-final-40k.txt`)
  absorbs 241.94 and emits 241.70 W/m² (net +0.24). So the observed
  absorbed sunlight is biased low everywhere the sun shines; its zonal
  shape and the longwave are what the comparison can use.
- The reanalysis at the Antarctic bands (annual, W/m²; absorbed, emitted,
  OLR − ASR): 87.5° S 58.2, 153.3, 95.1; 82.5° S 62.0, 160.1, 98.1;
  77.5° S 67.4, 163.2, 95.8; 72.5° S 79.2, 173.9, 94.7; 67.5° S 97.7,
  187.2, 89.4. The model after M4-62 (its Result): 48.9, 173.8, 125.0 at
  87.5° S.
- CERES EBAF Ed4.2 (satellite observation, the reference for the
  top-of-atmosphere budget) is not downloadable without an account: its
  servers (`opendap.larc.nasa.gov`, `asdc.larc.nasa.gov`) redirect to
  NASA Earthdata, which needs a login, as ERA5 needed a Copernicus account
  (D-16: not chosen in M4-08 for that reason).

The plan below is for the NCEP/NCAR Reanalysis 1 fluxes; the owner
approves it or chooses another dataset.

## Implementation notes

### The data (tools/earth_data.py, D-16)

- `SOURCES` gains the three files of
  `https://downloads.psl.noaa.gov/Datasets/ncep.reanalysis.derived/other_gauss/`,
  each with its size and SHA-256 (taken from the files downloaded on
  2026-12-11) and the citation and acknowledgement of the 2 m temperature
  (Kalnay et al. 1996; "NCEP Reanalysis data provided by the NOAA PSL").
- `convert` writes two `.kraster` files in the layout of the 2 m
  temperature (twelve layers, January first, rows north first, columns
  from −180°), unit `W/m2`:
  - `toa_absorbed.kraster`: `dswrf − uswrf`, the absorbed sunlight (ASR);
  - `toa_outgoing.kraster`: `ulwrf`, the outgoing longwave radiation (OLR).
  Values as in the files (the polar night's few −0.1 W/m² kept).
- `summary` also prints, from the source grids (rows constant between
  their midway edges, as for the temperature): the global means of both
  and of `OLR − ASR` for the year, January and July
  (`absorbed_annual_all_observed_mean_w_m2 = …`, the report's keys), and
  the annual zonal means of the 36 bands (`budget_zonal = lat ASR OLR
  OLR−ASR`), the independent reference for the import.
- D-16's table gains the row (dataset, "observed top-of-atmosphere
  budget", licence and citation as the 2 m temperature's, M4-68), with
  the note of its global imbalance (above) and why not CERES EBAF.

### The model's budget (kuniumi-cli, calibrate)

The coupled state's top-of-atmosphere budget of each cell and month,
from its monthly-mean temperatures and the energy balance of the coupled
state (`ClimateParams::sea_surface_balance`, the overrides included), the
same diagnostic as the moisture's energy limit
(`moisture::evaporation_energy_with`) and M4-62's Exploration:

```rust
/// The top-of-atmosphere budget of each cell in each month (W/m²,
/// January first).
pub struct Budget {
    pub absorbed_w_m2: Vec<Vec<f64>>,
    pub outgoing_w_m2: Vec<Vec<f64>>,
}

pub fn model_budget(
    params: &PlanetParams,
    balance: &EnergyBalanceParams,
    grid: &SphereGrid,
    heights_m: &[f64],          // sea level 0 m
    sea_level_k: &[Vec<f64>; MONTHS],
) -> Budget
```

- `ASR = Q (1 − α)`: `Q` the month's mean insolation
  (`insolation::monthly_insolation`), `α` =
  `EnergyBalanceParams::albedo_with_ice_sheet(ocean, μ̄, T − Γ z, s)` with
  `μ̄` the month's insolation-weighted zenith cosine
  (`monthly_zenith_cosine`), `T` the month's mean sea-level temperature,
  `z` the land's height (0 at sea), and `s` the cell's ice-sheet share
  (`ice_sheet_share` of its warmest month's `T − Γ z`), as the coupled
  loop sets it at its periodic state.
- `OLR = A + B (T − T₀)` (`T₀` = 273.15 K), Budyko's law of the energy
  balance, at the sea surface's node at sea (the coupled state's
  `sea_level_k` there).
- `OLR − ASR`: the heat the column takes from the transport (the
  atmosphere's diffusion, the currents, upwelling), plus, in a month, what
  it gives up from storage; in the annual mean the transport's
  convergence alone. For the observation the same difference.
- Accuracy: the model's sub-steps take their albedo at each sub-step's
  start and emit at its end, the monthly means are trapezoidal; the
  annual OLR from the annual mean is exact, the albedo and the months are
  approximations. Their measure is the closure of the global annual mean,
  `ASR − OLR` = 0 for a periodic state whose transport conserves heat:
  +0.24 W/m² on M4-62's dump (above).

### The report and the charts

- `DATA_FILES` gains `TOA_ABSORBED_FILE` and `TOA_OUTGOING_FILE` (7);
  both are checked as twelve months in `W/m2` and sampled bilinearly at
  the cells' centres, as the 2 m temperature (`Raster::on_grid`).
- Scores (the existing `score`) for three new quantities, `absorbed`,
  `outgoing` and `transport` (`OLR − ASR`), each annual, January and July,
  over all cells and land: `absorbed_annual_all_rms_w_m2`, `…_largest_w_m2`,
  `…_largest_band_deg`, `…_model_mean_w_m2`, `…_observed_mean_w_m2`
  (90 lines). No threshold: they are a diagnostic, not part of the
  calibration's objective (`tools/calibrate_search.json` unchanged).
- Zonal means over all cells, 36 lines each: `budget_zonal`,
  `budget_zonal_january`, `budget_zonal_july` =
  `lat ASR_model ASR_observed OLR_model OLR_observed transport_model
  transport_observed` (W/m², three decimals).
- Charts `zonal_budget_{annual,january,july}.png` (1040 × 540): latitude
  −90° to 90°, 0 to 400 W/m² (every 50); the absorbed sunlight of the
  model red and of the observation black, the outgoing longwave of the
  model light red and of the observation grey (the existing colours: red
  the model, black the observation; the darker line the absorbed). 16
  images.
- The report's header names the new dataset; a comment block explains
  the budget, its signs and the observation's global imbalance.

### Tests (written first)

- Unit (`calibrate/tests.rs`): `model_budget` by hand on 1,000 cells with
  set monthly temperatures: an ice-free ocean (`α_ocean + b (μ_r − μ̄)`),
  land under snow all year on a sheet (`α_sheet`), land with a share of
  0.5 in a month at full snow (`α_ice + 0.5 (α_sheet − α_ice)`) and in an
  ice-free month (`α_land + b (μ_r − μ̄)`), and `A + B (T − T₀)`, each
  within 10⁻¹² relative of the hand formula on the model's own `Q` and
  `μ̄`; the observed rasters' checks (months, unit).
- CLI (`tests/cli.rs`): the synthetic data gains `toa_absorbed` =
  `340 cos²φ` and `toa_outgoing` = `250 − 30 sin²φ` W/m², global means
  680/3 and 240: the report's observed means within 0.5 W/m² (the
  sampling of 1,000 cells); the model's global annual `ASR − OLR` within
  1 W/m² of 0; every new score line finite; 36 lines in each budget block;
  the three charts; 17 files. A missing budget file is named in the error.

### The first use (the Antarctic plateau)

On 40,000 cells, seed 1: `kuniumi calibrate` without overrides (after
M4-62) and with `--set sea_surface_balance.ice_sheet_albedo=0.55 --set
sea_surface_balance.ice_sheet_inversion_k_m=0 --set
sea_surface_balance.olr_at_freezing_w_m2=209.5` (M4-61's coupled state:
`α_sheet = α_ice` and `k` = 0 leave the energy balance as before, bit for
bit, M4-62's test); the five Antarctic bands' absorbed, emitted and
`OLR − ASR` of the model before and after and of the reanalysis, annual,
January and July, in the Result, with which term carries the remaining
temperature error.

## Acceptance criteria

- [x] D-16 records the dataset (licence, citation, M4-68) before use;
      `tools/earth_data.py download` fetches the three files (size and
      SHA-256 checked), `convert` writes `toa_absorbed.kraster` and
      `toa_outgoing.kraster` (twelve layers, `W/m2`), `summary` prints
      their global and annual zonal means from the source grids.
- [x] `kuniumi calibrate` reads the two files and `report.txt` holds the
      budget's 90 score lines and three blocks of 36 zonal lines, with the
      three charts; the unit and CLI tests above pass.
- [x] The import checked against `summary` at 40,000 cells: the observed
      global means (absorbed, outgoing; annual, January, July) within
      0.5 W/m², and every observed annual zonal mean within 2 W/m², of
      `summary`'s.
- [x] The model's budget closes on Earth's relief: the global annual
      `ASR − OLR` of the model within 1 W/m² of 0 at 40,000 cells; the
      model's Antarctic bands (annual) within 0.2 W/m² of M4-62's recorded
      budget before and after (Result, Evidence 2: computed from its dump
      by `out/M4-62/budget2.py`, independently of this code).
- [x] The first use: the Antarctic plateau's budget before and after
      M4-62 against the reanalysis in the Result; the charts in
      `out/M4-68/` viewed and described.
- [x] The scores of temperature and precipitation unchanged from M4-62's
      (`out/M4-62/40k/report.txt`) and no golden value changed;
      D-16, the design's 較正 section, `tools/README.md` and `CHANGELOG.md`
      updated.
- [x] `mise run ci` passes.

## Verification

```sh
tools/.venv/bin/python tools/earth_data.py download data/earth
tools/.venv/bin/python tools/earth_data.py convert data/earth
tools/.venv/bin/python tools/earth_data.py summary data/earth
cargo run --release -p kuniumi-cli -- calibrate --data data/earth --out out/M4-68/40k
cargo run --release -p kuniumi-cli -- calibrate --data data/earth --out out/M4-68/40k-before \
    --set sea_surface_balance.ice_sheet_albedo=0.55 \
    --set sea_surface_balance.ice_sheet_inversion_k_m=0 \
    --set sea_surface_balance.olr_at_freezing_w_m2=209.5
```

Look at `out/M4-68/40k/zonal_budget_{annual,january,july}.png`.

## Result

The owner approved the plan with the NCEP/NCAR Reanalysis 1 fluxes
(2026-12-12, option 1 of the refinement's question: its bias stated in
D-16 and in the report, with the global means beside the model's, the
comparison resting on the zonal shape and the outgoing longwave).

### What was done

- `tools/earth_data.py`: the three files in `SOURCES` (sizes and SHA-256
  of 2026-12-11, the citation of the 2 m temperature); `toa_budget` reads
  them (units checked, the three on one grid) and `convert` writes
  `toa_absorbed.kraster` (`dswrf − uswrf`) and `toa_outgoing.kraster`
  (`ulwrf`), twelve layers in `W/m2`; `summary` prints their global means
  (`absorbed_*`, `outgoing_*`, `transport_*_all_observed_mean_w_m2`, the
  report's keys) and the annual zonal means (`budget_zonal = lat ASR OLR
  OLR−ASR`), its zonal means of all observations now through `band_means`.
- `kuniumi calibrate` (`crates/kuniumi-cli/src/calibrate.rs`, module
  documentation "The top-of-atmosphere budget"): `TOA_ABSORBED_FILE`,
  `TOA_OUTGOING_FILE`, `FLUX_UNIT`, `DATA_FILES` (7); `Budget` and
  `model_budget`; the quantities `Quantity::{Absorbed, Outgoing,
  Transport}` (`Quantity::BUDGET`), scored as the temperature over all
  cells and land (90 lines); the zonal means `budget_zonal`,
  `budget_zonal_january`, `budget_zonal_july` (36 lines each: the band,
  then model and observation of ASR, OLR and OLR − ASR); the charts
  `zonal_budget_{annual,january,july}.png` (`BUDGET_AXES`; 16 images);
  a comment block in `report.txt` with the signs and the reanalysis's
  bias. The score and chart code shared through `write_scores`,
  `zonal_cell` and `write_chart`.
- Documents: D-16 (the row and the note on the bias and on CERES EBAF),
  the design's 較正 section, `tools/README.md`, `CHANGELOG.md` (Added;
  Changed: two more data files), M4-69 (draft) in `docs/tickets/README.md`,
  a note in M4-63 (the Arctic's budget).
- Tests (written first: the unit test failed to compile without
  `model_budget`, the CLI tests failed on the missing lines and files):
  `calibrate::tests::the_model_budget_is_that_of_the_energy_balance_by_hand`
  (four kinds of cell, their temperatures set from the parameters' ramps:
  open and frozen sea, an ice sheet of share 1, a share of 0.5 under full
  and half snow, land without a sheet ice-free and under half snow; every
  cell and month within 10⁻⁹ W/m² of the hand formulas on the model's own
  `Q` and `μ̄`),
  `the_model_budget_needs_one_value_per_cell`; in `tests/cli.rs`
  `calibrate_writes_the_report_and_its_images` (synthetic fluxes
  `340 cos²φ` and `250 − 30 sin²φ + (m − 5.5)`: observed means within
  0.5 and 0.2 W/m² of 680/3 and 240, January 5.5 W/m² below the year, the
  transport their difference, the model's global annual `ASR − OLR`
  within 1 W/m² of 0, every budget score finite, 36 lines of seven numbers
  in each block whose transports are the differences, the observation the
  second of each pair (its absorbed sunlight the same in every month, its
  outgoing radiation and transport 5.5 W/m² below the year's in January
  and 0.5 above in July in every band, the model's absorbed sunlight
  seasonal; review round 1, R1-1: a swap of the pairs now fails), the
  three charts, 17 files) and `calibrate_names_a_missing_data_file` (a missing
  `toa_absorbed.kraster`, and a `toa_outgoing.kraster` in `K`, named in
  the error before the climate runs).

### Deviations from the plan

- The shared `write_scores`, `zonal_cell` and `write_chart`, and
  `summary`'s `band_means`, are refactorings of the code the budget
  reuses; the existing report lines, the 13 images and `summary`'s 43
  lines are the same byte for byte (Evidence 2, 6).
- The CLI test's outgoing longwave is checked within 0.2 W/m² (the plan
  said 0.5 for both; its amplitude is 30 W/m²), as measured: 226.587
  against 226.667 and 239.993 against 240.000; the model's synthetic
  planet closes within 0.195 W/m².
- The note in M4-63 (not planned): its scope names "the interiors' winter
  energy budget in the model against the observed", which the report now
  gives.

### Evidence

1. The dataset (D-16 row of M4-68, before use). `tools/.venv/bin/python
   tools/earth_data.py download data/earth` (`out/M4-68/download.log`):
   the three files downloaded with the generic User-Agent, 857,223,
   1,054,510 and 1,027,591 bytes, SHA-256 checked, the other three
   present and checked. `convert` (`out/M4-68/convert.log`, 6.6 s,
   0.73 GB): `toa_absorbed.kraster` and `toa_outgoing.kraster`, 94 × 192
   × 12; the five earlier rasters the same byte for byte
   (`sha256sum -c out/M4-68/kraster-before.sha256`). `summary`
   (`out/M4-68/summary.txt`): its first 43 lines the same as `main`'s
   script's (`summary-main.txt`), then the budget's 9 global means and 36
   zonal lines (absorbed 224.865, outgoing 237.735, transport 12.870 W/m²
   in the annual mean).
2. The report (`cargo run --release -p kuniumi-cli -- calibrate --data
   data/earth --out out/M4-68/40k`; 157 s, energy balance 13 years,
   coupled loop 21, moisture 4, no warning): 90 budget score lines, three
   blocks of 36 zonal lines, 16 images and the report (17 files). The unit
   and CLI tests above pass (CI, Evidence 7). Run again after review round
   1 (`out/M4-68/40k-final`): every value line the same, the 16 images the
   same files byte for byte (only the report's comments changed).
3. The import against `summary` at 40,000 cells
   (`out/M4-68/compare_40k.txt`): the nine observed global means within
   0.010 W/m² (absorbed 224.857 / 228.094 / 220.983 against 224.865 /
   228.104 / 220.986, annual / January / July; outgoing 237.732 /
   234.909 / 241.531 against 237.735 / 234.911 / 241.536); every annual
   zonal mean within 0.357 W/m² (absorbed), 0.646 (outgoing, at 87.5° S,
   the plateau's steep edge) and 0.550 (transport).
4. The model's budget closes: the global annual ASR 241.941 and OLR
   241.704 W/m² (`transport_annual_all_model_mean_w_m2` −0.237: a net of
   +0.237 W/m², as M4-62's dump gave, +0.2365); before M4-62 242.745 and
   242.508 (+0.237). The Antarctic bands against M4-62's recorded budget
   (its Evidence 2, from its dump by `out/M4-62/budget2.py`): after,
   48.874 / 173.829 / 124.955 at 87.5° S (48.9 / 173.8 / 125.0), 61.785 /
   176.576 / 114.791 (61.8 / 176.6 / 114.8), 67.435 / 181.069 / 113.634
   (67.4 / 181.1 / 113.6), 80.406 / 186.687 / 106.281 (80.4 / 186.7 /
   106.3), 105.763 / 193.085 / 87.323 (105.8 / 193.1 / 87.3); before,
   78.629 / 181.445 / 102.817 (78.6 / 181.4 / 102.8), 86.593 / 183.773 /
   97.181 (86.6 / 183.8 / 97.2), 90.083 / 187.505 / 97.422 (90.1 / 187.5 /
   97.4), 97.887 / 192.092 / 94.205 (97.9 / 192.1 / 94.2), 113.294 /
   197.380 / 84.086 (113.3 / 197.4 / 84.1): every value within the
   rounding of M4-62's one decimal (0.05 W/m²).
5. The first use: the Antarctic plateau before and after M4-62. "Before"
   is `--set sea_surface_balance.ice_sheet_albedo=0.55 --set
   sea_surface_balance.ice_sheet_inversion_k_m=0 --set
   sea_surface_balance.olr_at_freezing_w_m2=209.5`
   (`out/M4-68/40k-before`, 152 s): its temperature and precipitation
   scores and annual zonal lines are those of M4-61's
   `out/M4-61/40k/report.txt` byte for byte, M4-61's coupled state. Errors
   of the model against the reanalysis (W/m², model − reanalysis, before →
   after; the reanalysis's value in brackets):

   | Band | ASR annual | OLR annual | OLR − ASR annual | OLR July |
   | --- | --- | --- | --- | --- |
   | 87.5° S | +20.5 → −9.2 (58.1) | +28.8 → +21.1 (152.7) | +8.2 → +30.4 (94.6) | +31.3 → +27.5 (123.7) |
   | 82.5° S | +24.5 → −0.3 (62.1) | +23.7 → +16.5 (160.1) | −0.8 → +16.8 (98.0) | +26.9 → +23.1 (131.5) |
   | 77.5° S | +22.6 → −0.0 (67.5) | +24.2 → +17.8 (163.3) | +1.6 → +17.8 (95.8) | +28.6 → +24.7 (135.2) |
   | 72.5° S | +18.6 → +1.1 (79.3) | +18.1 → +12.7 (174.0) | −0.5 → +11.6 (94.7) | +21.2 → +17.3 (148.9) |
   | 67.5° S | +15.4 → +7.9 (97.9) | +10.2 → +5.9 (187.2) | −5.2 → −2.0 (89.3) | +11.8 → +7.8 (164.8) |

   In January (the summer) the absorbed sunlight was 62–86 W/m² above the
   reanalysis and is now −24.4 W/m² at 87.5° S and +15 to +24 W/m² at
   72.5–82.5° S (+47.8 at 67.5° S), the outgoing longwave within
   −3.6 to +3.2 W/m² (+0.5 to +17.9 before). So M4-62's ice sheet brought
   the plateau's absorbed sunlight onto the reanalysis's (within 1.2 W/m²
   in the annual mean at 72.5–82.5° S; the reanalysis's own planet is too
   bright, so this is no proof of the albedo), but its outgoing longwave
   stays 13–21 W/m² too high poleward of 70° S in the annual mean and
   17–28 W/m² in the dark: the column, which emits `A + B (T − T₀)` of its
   sea-level temperature, is warmer than the reanalysis's emission implies
   by up to about 10 K (21 W/m² / 2.09 W m⁻² K⁻¹), while the reported
   surface matches through the inversion that lowers only the 2 m air
   (M4-62: 8.8 K of the plateau's 11.9 K of cooling). With less sunlight
   and the same emission the caps now take 12–30 W/m² more from the
   transport than the reanalysis (−0.8 to +8.2 W/m² before): the remaining
   structural error of the plateau is its emission and the heat carried
   into it, not its surface temperature (follow-up M4-69). Elsewhere: the
   model absorbs 6–31 W/m² more than the reanalysis in every band of the
   annual mean equatorward of 60° (the reanalysis's bright planet, 17 W/m²
   globally) and its tropical outgoing longwave lacks the reanalysis's dip
   under the rain band (+25 W/m² at 7.5° N); the Arctic absorbs 29–83 W/m²
   more in July and emits 25–30 W/m² less in January poleward of 72.5° N
   (noted in M4-63 and M4-69). The charts (viewed): `zonal_budget_annual.png`
   shows the model's absorbed sunlight (red) above the reanalysis's
   (black) through the tropics and on it at high latitudes, crossing below
   it at the south pole; the model's outgoing longwave (light red) smooth
   and flat in the tropics where the reanalysis's (grey) dips at the
   equator, and above the grey line south of 60° S, below it north of
   65° N; `40k-before/zonal_budget_annual.png` the red line well above the
   black at the south pole instead; `zonal_budget_january.png` the summer
   peak of absorbed sunlight in the south higher in the model, the
   northern night's lines on zero together, the model's Arctic emission
   below the reanalysis's; `zonal_budget_july.png` the model's Arctic
   summer absorption rising to about 290 W/m² where the reanalysis falls
   to about 210, and the Antarctic night's emission above the
   reanalysis's.
6. Nothing else changed: `kuniumi-sim` untouched, so no golden value
   changes (the golden tests pass, Evidence 7); the 40,000-cell report's
   temperature and precipitation lines (scores and zonal means) are those
   of `out/M4-62/40k/report.txt` line for line, and its 13 earlier images
   the same files byte for byte (`cmp`). D-16, the design's 較正 section,
   `tools/README.md` and `CHANGELOG.md` updated.
7. `mise run ci` passed (exit 0, 35 min 31 s with `RUST_TEST_THREADS=12`
   for the machine's memory; `out/M4-68/ci2.log`): fmt, clippy, rustdoc,
   the browser build's lints, 2,681 tests in debug and release (0
   failed), MSRV 1.85.0, cargo-deny (advisories, bans, licences, sources
   ok). The first run (`ci1.log`) stopped at clippy's `float_cmp` in the
   new unit test (months compared as `f64`), fixed before `ci2`; the unit
   test's temperatures were then derived from the parameters' ramps
   instead of written in kelvin (the same cases), run alone and with
   clippy. After review round 1 (0ece1ca): exit 0, 35 min 43 s, 2,681
   tests, 0 failed (`out/M4-68/ci3.log`).

### Review

- Round 1 (APPROVE; the reviewer re-ran `mise run ci` on 075eef3, exit 0,
  2,681 tests; `download` and `convert` into a fresh directory, byte for
  byte the same rasters; `summary`; the 40,000-cell runs after and
  before, the same report and images; the 36 bands of all three periods
  recomputed from M4-62's dumps with its own script, the report's model
  columns equal to all three decimals): R1-1 minor, nothing tested the
  order of the `budget_zonal*` columns (a swap of model and observation
  passed): the CLI test checks the observation's months in every band
  (above), and fails with the pairs swapped (checked by mutating
  `write_report`, then restored). R1-2 nit, `Quantity::factor` ended in a
  wildcard: the variants listed. R1-3 nit, `lapse` held `Γ z`: renamed
  `lowering_k`. R1-4 nit, the design said the caps' transport stayed
  12–30 W/m² too high, though it was within about 8 W/m² before M4-62:
  「多くなりました」, with the range before (round 2's R2-1 gives it
  exactly). R1-5 nit, about 1 W/m² of
  the global gap in absorbed sunlight is the reanalysis's insolation
  (341.9 W/m², a solar constant of 1,367.6, against the model's 340.3):
  said in D-16, the report's comment and the module documentation.
- Round 2 (APPROVE; the reviewer re-ran `mise run ci` on 0ba67bc, exit 0,
  35 min 21 s, 2,681 tests; `convert` into a fresh directory, the
  40,000-cell runs after and before, byte for byte as here; R1-1 checked
  by its own mutation, the swapped pairs failing at the new assertions;
  the global insolation recomputed, 341.909 against 340.297 W/m², 1.06
  W/m² of it absorbed): R2-1 nit, the transport before M4-62 was not
  within ±8 W/m² at 87.5° S (+8.224): the design and the Result give
  −0.8 to +8.2 W/m². R2-2 nit, D-16's paragraph rewrapped. Both are
  Markdown outside the crates, after which CI was not run again (the code
  is 0ba67bc's).

### Follow-ups

- M4-69 (draft): the top-of-atmosphere budget of the polar caps.

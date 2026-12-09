# M4-08 Earth calibration harness

- Status: done
- Milestone: M4
- Depends on: M4-07
- Crates: kuniumi-io, kuniumi-cli, `tools/` (Python)
- Design: 気候モデル / 較正：地球を正解として使う; 検証方法 / 実施方法
- Decisions: D-10, D-11, D-16

## Goal

One command runs the climate model on Earth's real topography and scores it
against observed climate, so that parameters can be tuned against reality
rather than by eye. The scores before any tuning (the baseline) are
recorded.

## Chosen with the owner (refinement)

The ticket asked the owner before adding any download, and the work as
drafted was larger than one commit. The owner approved the four
recommendations below (2026-12-09); the alternatives are kept for the
record.

1. **Observed datasets.** Recommended: the 1991–2020 monthly climatologies
   that NOAA PSL distributes as single small files, without an account:
   - temperature: NCEP/NCAR Reanalysis 1, 2 m air temperature,
     `air.2m.mon.ltm.1991-2020.nc` (T62 Gaussian grid, 192 × 94, 0.96 MB);
     Kalnay et al. (1996); PSL states no restrictions and asks for an
     acknowledgement;
   - precipitation: GPCP v2.3 monthly, `precip.mon.ltm.1991-2020.nc`
     (2.5°, 144 × 72, 0.68 MB, satellite and gauges, land and sea); Adler
     et al. (2018); non-proprietary, no restrictions (NCEI's CDR use
     agreement, PSL).

   Alternative: ERA5 monthly means of 2 m temperature and precipitation
   (Hersbach et al. 2020, 0.25°, better than Reanalysis 1 over the poles
   and high ground), under the Copernicus licence (free, attribution
   required), but its download needs a CDS account and API key of the
   owner and the `cdsapi` package. Excluded: Berkeley Earth (CC BY-NC,
   non-commercial), WorldClim (non-commercial), CRU and GPCC (land only).
2. **Python packages (D-11).** `numpy==2.5.5` (BSD-3-Clause) and
   `h5py==3.16.0` (BSD-3-Clause; the three files are NetCDF-4, i.e.
   HDF5), both with wheels for the pinned Python 3.14, in
   `tools/requirements.txt`. The alternative `netCDF4` pulls `cftime`,
   `certifi` and `packaging` as well.
3. **Split.** The draft's scope (datasets, conversion, import, scores,
   report, *and* tuning the parameters with M4 marked met) is about
   2,500 lines and its tuning is world-breaking: every climate golden
   value and the generated-world calibration tests of tickets M4-02 to
   M4-52 change. Recommended: this ticket builds the harness and records
   the baseline (about 1,500 lines with tests and documentation, nothing
   world-breaking); a new ticket **M4-60 "Climate calibrated on Earth's
   topography"** (draft, depends on M4-08) tunes the parameters with it,
   sets the "broadly match" thresholds with the owner from this baseline,
   changes the defaults (world-breaking) and marks M4 met in
   `docs/roadmap.md`. M4-19's "rain on the dry land from the calibration"
   then depends on M4-60 instead of M4-08.
4. **Köppen–Geiger maps (Beck et al. 2018).** Their score is M5-04's, so
   their download, conversion (GeoTIFF) and D-16 record move to M5-04
   (added to its scope), keeping this ticket to what it uses.

The rest of this plan follows them.

## Scope

In:
- **Data** (`tools/earth_data.py`, Python, D-11; packages pinned in
  `tools/requirements.txt`): `download DIR` fetches the three source files
  into `DIR` (default `data/earth/`, git-ignored as `/data`), checks each
  against a SHA-256 written in the script, and prints their citations;
  `convert DIR` writes the `.kraster` files below; `summary DIR` prints,
  from the source files on their own grids, the observations' area-weighted
  global means (annual, January, July), their annual 5° zonal means and
  ETOPO's land fraction: the independent reference for the import. A
  zonal mean is the area-weighted mean over the band of the rows taken as
  constant between their edges (midway between the centres; GPCP's are its
  boxes' edges), each row's area in the band `sin(min(φ_n, top)) −
  sin(max(φ_s, bottom))` (refined in the implementation, Result).
  Downloads resume after an error or an early end (the ETOPO server
  answered 503 and closed a transfer early).
  - ETOPO 2022, 60″ ice-surface elevation, NetCDF
    (`ETOPO_2022_v1_60s_N90W180_surface.nc`, 478 MB, CC0-1.0, NOAA NCEI
    2022, doi:10.25921/fd45-gt74; heights on EGM2008, taken as the sea
    level).
  - The two observed climatologies of decision 1.
- **Format** `.kraster` (`kuniumi_io::raster`): a rectilinear
  latitude–longitude grid of one quantity with one or more layers (below).
  Reader and writer, the cell under each pixel, the bilinear value at
  each cell's centre and the area mean over each cell on a `SphereGrid`.
- **Import** (`kuniumi-cli`, `calibrate` module): Earth's relief on the grid
  (majority land or sea, the mean height of the majority, below); the
  observations at the cells (the temperature bilinear, the precipitation
  as area means of its boxes; below).
- **Scores**: zonal-mean temperature and precipitation errors in 5° bands,
  all cells and land cells, for the annual mean, January and July (below).
- **Report**: `kuniumi calibrate --data DIR --out DIR [--cells N]
  [--seed N]` builds the grid of the Grid stage, imports the relief, runs
  `kuniumi_sim::stages::climate::climate` for `PlanetParams::earth()` with
  the sea level at 0 m, and writes `report.txt` and the images below; the
  climate's warnings are printed and listed in the report.
- **Line charts** for the zonal means (`kuniumi_io::chart::lines`).
- Baseline scores at 10,000 and 40,000 cells (seed 1), the images viewed,
  the run time, recorded in the Result; D-16 records the licences and
  citations; the design's 較正 section names the harness and the datasets;
  `tools/README.md` documents the commands.

Out:
- Tuning the parameters, changing their defaults, the thresholds of "broadly
  match" and marking M4 met: M4-60 (decision 3).
- The Köppen–Geiger maps and score: M5-04 (decision 4).
- Correcting the observations to the model's heights (lapse rate between
  the reanalysis orography and the cells' heights), sea-surface temperature
  datasets, ExoPlaSim comparisons.
- A world directory of Earth for the viewer.

## Implementation notes

### `.kraster` (kuniumi-io, `raster` module)

Little-endian, as `.kfield` (`binary::Reader`, the same errors):

| Bytes | Content |
| --- | --- |
| 8 | magic `b"KUNIRST\0"` |
| 4 | format version (`u32`, 1) |
| 4 + n | name: length (`u32`) + UTF-8 |
| 4 + n | SI unit: length (`u32`) + UTF-8 |
| 4 | rows `R` (`u32`, ≥ 1) |
| 4 | columns `C` (`u32`, ≥ 1) |
| 4 | layers `L` (`u32`, ≥ 1) |
| 8 R | latitude of each row's centre (rad), strictly decreasing (north first), within [−π/2, π/2] |
| 8 C | longitude of each column's centre (rad), strictly increasing, last − first < 2π; the columns wrap around the globe |
| 8 R C L | values (`f64`), layer by layer, row by row, west to east; all finite |

```rust
pub struct Raster { pub name: String, pub unit: String,
    pub latitudes_rad: Vec<f64>, pub longitudes_rad: Vec<f64>,
    pub layers: Vec<Vec<f64>> }
pub fn write_raster(w: impl Write, raster: &Raster) -> io::Result<()>;
pub fn read_raster(r: impl Read) -> io::Result<Raster>;   // validates as the table
impl Raster {
    /// Edges: midway between neighbouring centres; the first and last rows
    /// reach the poles, the columns wrap.
    pub fn pixel_area_sr(&self, row: usize, column: usize) -> f64; // Δλ (sin φ_n − sin φ_s)
    pub fn pixel_cells(&self, grid: &SphereGrid) -> Vec<u32>;      // nearest cell of each pixel centre (Locator)
    pub fn bilinear(&self, layer: usize, lat_rad: f64, lon_rad: f64) -> f64;
    pub fn on_grid(&self, layer: usize, grid: &SphereGrid) -> Vec<f64>; // bilinear at each cell centre
    pub fn area_means(&self, grid: &SphereGrid, subdivisions: usize) -> AreaMeans; // over each cell
}
```

Bilinear: in longitude between the two columns around `λ` (periodic, `λ`
taken into `[λ₀, λ₀ + 2π)`), in latitude between the two rows around `φ`;
beyond the first or last row, that row's value (constant). Exact for a
field bilinear in `(φ, λ)` between the centres (test).

### Earth's relief on the grid

`convert` reduces the 21,600 × 10,800 ETOPO pixels to 3,600 × 1,800 pixels
of 0.1° (6 × 6 blocks, area weights `cos φ`), three rasters: the land
fraction `f` (pixels above 0 m are land), the mean height of the land part
`h_l` and of the sea part `h_o` (m; 0 where there is none). The data
directory holds about 160 MB of them.

`calibrate::earth_relief(grid, f, h_l, h_o) -> Relief { heights_m,
land_fraction }`: each 0.1° pixel goes to the cell nearest its centre
(`pixel_cells`); with `A_p` its area, a cell's land and sea areas are
`L = Σ A_p f_p`, `O = Σ A_p (1 − f_p)`; it is land iff `L > O`, with the
height `Σ A_p f_p h_l,p / L` (> 0), otherwise sea with `Σ A_p (1 − f_p)
h_o,p / O` (≤ 0); a cell that receives no pixel centre (none expected at
up to about 650,000 cells) takes the pixel under its own centre. Inland
water below 0 m (the Caspian Sea at −28 m) becomes sea, as the climate
treats every cell at or below the sea level. Sums in pixel order.

### The observations on the grid

`convert` writes `temperature.kraster` (12 layers, January first, K) and
`precipitation.kraster` (12 layers, m/s of liquid water: mm/day ÷ 86,400,000),
rows north first, columns rotated to start at the first longitude ≥ −180°.
`calibrate` samples each month of the temperature, the reanalysis's
values at the points of its grid, at the cells with `Raster::on_grid`
(bilinear). The precipitation is GPCP's mean over each 2.5° box (Adler et
al. 2003), so each cell takes the area-weighted mean of the boxes over it,
`Raster::area_means` with each box cut into 25 × 25 sub-pixels of 0.1°
that go to the cell nearest their centre (changed in the review, Result):
the boxes' means over the bands they cover are kept, which bilinear
sampling did not (0.154 mm/day low at the ITCZ's 5–10° N). The
observed temperature is the air at 2 m at the reanalysis's own orography;
the model's temperature field is the sea surface over the ocean and the
air at the cell's height over land: noted in the report, not corrected
(Out).

### Scores (`calibrate::Scores`)

Bands `b = 0 … 35` of 5° by the cell centre's latitude, from the south
(90° N in the last). For a quantity `x` (model or observation) and a set
of cells (all, or land), with `a_i` the cell areas:

- zonal mean `Z_b = Σ_{i∈b} a_i x_i / Σ_{i∈b} a_i` (bands without cells of
  the set are left out);
- error `e_b = Z_b(model) − Z_b(observed)`;
- `rms = √(Σ_b W_b e_b² / Σ_b W_b)`, `W_b = Σ_{i∈b} a_i`;
- the largest `|e_b|`, signed, with its band;
- the global means `Σ a_i x_i / Σ a_i` of model and observation.

For the temperature (K) and the precipitation (reported in mm/day), each
for the annual mean (the mean of the twelve months), January and July, for
all cells and for land cells: 24 score rows.

### `kuniumi calibrate`

```
kuniumi calibrate --data DIR --out DIR [--cells N] [--seed N]
```

`--cells` 1,000 to 715,827,884, default 40,000 (the calibrations' grid);
`--seed` default 1 (it only jitters the grid). Steps: read the five
`.kraster` files (an error names the file and says to run `tools/earth_data.py`),
build the grid, import the relief, run the climate (progress lines as
`generate`), sample the observations, score, write:

- `report.txt` (`key = value` lines with `#` comments, as `metrics.txt`):
  generator version, cells, seed, run time, the climate's years and
  convergence, its warnings, the land fraction of the cells (Earth about
  0.29), the 24 score rows (`temperature_annual_all_rms_k = …`), and the
  annual zonal means of every band (model and observed, temperature and
  precipitation), with the colours and axes of the charts;
- maps, equirectangular 2,048 × 1,024 (`render::equirect`): `relief.png`
  (elevation colour map), `temperature_annual_{model,observed}.png` on one
  shared viridis range, `temperature_annual_difference.png` (diverging,
  ±10 K), and the same three for the precipitation (square-root viridis,
  shared range; difference ±5 mm/day);
- zonal-mean charts, 1,040 × 540 (`chart::lines`, latitude −90° to 90° with
  grid lines every 30°): `zonal_temperature_{annual,january,july}.png`
  (200 to 310 K, every 10 K) and `zonal_precipitation_{annual,january,july}.png`
  (0 to 12 mm/day, every 1 mm/day); model red, observation black.

### `chart::lines` (kuniumi-io)

```rust
pub struct LineAxes { pub x_min: f64, pub x_max: f64, pub x_step: f64,
                      pub y_min: f64, pub y_max: f64, pub y_step: f64 }
pub struct Line<'a> { pub points: &'a [(f64, f64)], pub colour: Rgb8 }
pub fn lines(width: u32, height: u32, axes: &LineAxes, lines: &[Line<'_>]) -> Vec<Rgb8>;
```

The layout of the histogram charts (margin, grid, axes), the y axis from
`y_min`; consecutive points joined by straight segments two pixels thick,
clipped to the plot; later lines drawn over earlier ones. Only
`+ − × ÷`, comparisons and rounding (the same pixels on every platform).

### Python (`tools/earth_data.py`)

Standard library for the download (`urllib`, `hashlib`); `h5py` and
`numpy` for reading the NetCDF-4 files (scale factors, offsets and fill
values applied explicitly) and for the 0.1° reduction, in blocks of rows
so that the 60″ grid (0.9 GB as `float32`) is never held at once. The
writer of `.kraster` mirrors the table above.

### Tests

- `raster`: bit-exact round trip; wrong magic, version, truncation,
  non-monotonic or out-of-range coordinates, non-finite values rejected;
  pixel areas summing to 4π; `bilinear` exact on bilinear fields, periodic
  across the antimeridian, constant beyond the outer rows; `pixel_cells`
  equal to `SphereGrid::nearest`.
- `calibrate`: relief of hand-made rasters (all land, all sea, a land
  hemisphere): land area conserved (`Σ L` over cells equals `Σ A_p f_p`
  over pixels within 10⁻¹² relative), land cells above 0 m and sea cells at
  most 0 m, majority rule at `L = O`; zonal means and scores against
  hand calculations (fields constant in each band, two bands with known
  errors); band of 90° N.
- `chart::lines`: pixels of a horizontal, a vertical and a diagonal segment,
  clipping, drawing order.
- CLI: `kuniumi calibrate` on a synthetic data directory written by the
  test (a continent and analytic observations) at 1,000 cells: the files
  and image sizes, the report's keys, the observed global means equal to
  the analytic ones within the sampling error; a missing data file exits
  with code 2 naming the file; the help lists the options.

No golden fingerprint: the report is not world output and depends on data
outside the repository. Nothing in the generator changes.

## Acceptance criteria

- [ ] `tools/earth_data.py download` fetches the three files into
      `data/earth/` and checks their SHA-256; `convert` writes the five
      `.kraster` files; `summary` prints the observations' global and zonal
      means and ETOPO's land fraction from the source files.
- [ ] One command, `kuniumi calibrate --data data/earth --out <DIR>`,
      produces `report.txt` and the 13 images from the converted data
      (CLI test on synthetic data; run on Earth's data at 10,000 and
      40,000 cells).
- [ ] Unit tests of the format, the bilinear sampling, the relief's
      conservation and signs, the scores and the line charts pass (above).
- [ ] The import checked against `summary` at 40,000 cells: the land
      fraction of the cells within 0.01 of ETOPO's; the observed global
      means within 0.1 K and 0.02 mm/day, and every observed annual zonal
      mean within 0.5 K and 0.1 mm/day, of `summary`'s.
- [ ] Baseline scores (the 24 rows) at 10,000 and 40,000 cells, seed 1,
      the run time and the climate's convergence recorded in the Result;
      every image viewed and described (relief in place; the zonal
      profiles; the subtropical west-coast deserts, the monsoons and the
      rain of the westerlies on west coasts, as the design asks).
- [ ] No data file committed (`/data` git-ignored); D-16 records each
      dataset's licence and citation; `tools/README.md` documents the
      commands.
- [ ] No golden value changes (nothing world-breaking).
- [ ] `mise run ci` passes.

## Verification

```sh
mise exec -- python -m venv tools/.venv
tools/.venv/bin/pip install -r tools/requirements.txt
tools/.venv/bin/python tools/earth_data.py download data/earth
tools/.venv/bin/python tools/earth_data.py convert data/earth
tools/.venv/bin/python tools/earth_data.py summary data/earth
cargo run --release -p kuniumi-cli -- calibrate --data data/earth --out out/M4-08/40k
```

View `out/M4-08/40k/*.png` and read `report.txt`.

## Result

### What was done

- `tools/earth_data.py` (`download`, `convert`, `summary`) with `numpy`
  2.5.5 and `h5py` 3.16.0 pinned in `tools/requirements.txt`; the data in
  the git-ignored `data/earth/` (`/data` in `.gitignore`).
- `kuniumi_io::raster`: the `.kraster` format (reader, writer, checks), pixel
  areas, the cell nearest each pixel centre, the pixel under a point,
  bilinear sampling at the cells and area means over the cells. `kuniumi_io::chart::lines`: line charts.
- `kuniumi calibrate` (`crates/kuniumi-cli/src/calibrate.rs`): Earth's
  relief on the grid, the climate of `PlanetParams::earth()` on it with the
  parameters unchanged, the observations at the cells, the 24 score rows,
  `report.txt`, 7 maps and 6 zonal-mean charts.
- D-16 records the three datasets (licences, citations, the alternatives
  set aside); the design's 較正 section describes the harness; the tools
  README documents the commands; CHANGELOG (Added).

### Deviations from the plan

- `summary`'s zonal means (refined in the implementation): the first
  version assigned each row of an observation wholly to the band of its
  centre. A T62 row's area reaches across the band's edge (the row at
  84.75° S spans 85.7° S to 83.8° S), and on the plateau's steep gradient
  that put the report 0.94 K (40,000 cells) off at 87.5° S. `summary` now
  takes each row as constant between its edges and weights it by its area
  within the band, exactly; still from the source grids alone.
- The observed precipitation as area means (changed in the review, R1-1):
  the plan sampled both observations bilinearly. GPCP's values are means
  over its 2.5° boxes, and bilinear sampling does not keep them: the boxes
  at 6.25° and 8.75° N cover the band 5–10° N exactly, with a mean of
  5.733 mm/day, and the cells' bilinear values gave 5.579, 0.154 mm/day
  low (the criterion's tolerance is 0.1). An interim version changed
  `summary` to the zonal means of the bilinear field instead, which the
  round-1 review rejected as checking the import against itself. Now each
  cell takes the area-weighted mean of the boxes over it
  (`Raster::area_means`, sub-pixels of 0.1°): 5.668 at 7.5° N, 0.065 off,
  and every band within 0.065 mm/day of the boxes' own means at 40,000
  cells. The temperature, the reanalysis's values at its grid points, stays
  bilinear. Earth's precipitation scores changed by at most 0.1 mm/day
  (the July land cells' largest error, 8.123 to 8.028 mm/day).
- The download resumes with range requests (5 attempts): the ETOPO server
  answered 503 twice and once closed the transfer at 322.9 of 478.3 MB.
  The resumed file's bytes around the join equal the server's (a range
  request of 2 MB across it, the same SHA-256), and every value of `z`
  decompresses and is finite (−10,752 to 8,157 m).
- `convert` reads ETOPO 270 rows at a time with a 256 MB chunk cache (its
  chunks are 1,350 × 2,700), so that each chunk is decompressed once: 12 s,
  0.72 GB resident.
- The report also gives `coast_cells` (cells with both land and sea); the
  charts also draw the land cells' zonal means (light red and grey, under
  the lines of all cells).
- D-16 and the script also cite Adler et al. (2003), the GPCP file's own
  citation.

### Evidence

1. Data: `out/M4-08/download.txt` (`download` after deleting the two
   climatologies: both fetched by the script and checked, ETOPO "present,
   SHA-256 checked"); `out/M4-08/convert.txt` (the five files: temperature
   94 × 192 × 12, precipitation 72 × 144 × 12, the relief 1,800 × 3,600 ×
   1 each; 12 s); `out/M4-08/summary.txt`. SHA-256: ETOPO
   `74bbc5c2…b197b6`, air `c86a3c57…ca9be9`, precip `e72475e6…ca6281c`
   (in the script). Units read from the files: `degK`, `mm/day`; no
   missing values.
2. One command: `target/release/kuniumi calibrate --data data/earth --out
   out/M4-08/{10k,40k} --cells {10000,40000}` wrote `report.txt` and the 13
   images (`out/M4-08/10k.log`, `40k.log`). CLI tests
   `calibrate_writes_the_report_and_its_images` (synthetic data, 1,000
   cells: files, sizes, keys, the analytic global means 286.667 K and
   3.333 mm/day within 0.1 K and 0.02 mm/day) and
   `calibrate_names_a_missing_data_file`.
3. Unit tests: `raster::tests` (16: round trip, layout, rejected files and
   rasters, pixel areas by hand and summing to 4π, bilinear exact on
   bilinear fields, wrap, outer rows, `pixel_cells` against brute force,
   `pixel_at`, area means keeping the integral within 10⁻¹² relative and
   the constants, a cell inside one pixel, fallback cells), `chart::tests` (6 line-chart tests by hand),
   `calibrate::tests` (10: all land and all sea, the land hemisphere's area
   within 10⁻¹² relative and the signs, half-land cells, fallback cells,
   rejected rasters, bands, zonal means and scores by hand, masks, ties,
   annual means and runs), the CLI's command tests.
4. Import at 40,000 cells: land fraction of the cells 0.289449 against
   ETOPO's 0.290859 (the pixels' 0.290859); observed global means 287.348 /
   285.632 / 289.104 K against 287.351 / 285.634 / 289.106 K and 2.691 /
   2.725 / 2.713 mm/day against 2.691 / 2.725 / 2.713 (annual, January,
   July); every annual zonal mean within 0.401 K (87.5° S) and 0.065 mm/day
   (7.5° N) of `summary`'s (`out/M4-08/compare_40k.txt`). At 10,000 cells:
   land 0.288674, zonal within 0.425 K (87.5° S, about 19 cells in the
   cap) and 0.107 mm/day (7.5° N; `compare_10k.txt`). No cell took a
   fallback at either size (relief and precipitation).
5. Baseline below; images described below.
6. `git status` clean with the data in `data/earth/` (ignored); D-16 table;
   `tools/README.md`.
7. No golden value changed: nothing in the generator changed (`mise run
   ci`, all golden tests pass).
8. `mise run ci` passed (exit 0, 32 min 31 s after round 1; `out/M4-08/ci.log`): fmt,
   clippy, rustdoc, the browser build's lints, tests in debug and release
   (the `kuniumi-cli` integration tests 406 s in debug, 43 s in release),
   MSRV 1.85.0, cargo-deny (advisories, bans, licences, sources ok).

### Baseline (seed 1)

Each cell: RMS of the zonal-mean errors / the largest error at its band /
the model's mean against the observation's (K for the temperature, mm/day
for the precipitation).

| Score | 10,000 cells | 40,000 cells |
| --- | --- | --- |
| temperature annual all | 4.359 / 14.465 at −77.5° / 289.280 vs 287.348 | 4.513 / 14.955 at −77.5° / 289.282 vs 287.348 |
| temperature annual land | 6.177 / 14.626 at −77.5° / 279.282 vs 281.366 | 6.417 / 15.290 at −77.5° / 279.248 vs 281.437 |
| temperature january all | 3.704 / −11.342 at 77.5° / 287.187 vs 285.631 | 3.693 / −10.435 at 77.5° / 287.213 vs 285.632 |
| temperature january land | 5.105 / 9.072 at −82.5° / 273.333 vs 276.073 | 5.240 / 9.291 at −82.5° / 273.357 vs 276.188 |
| temperature july all | 5.604 / 17.272 at −77.5° / 291.352 vs 289.105 | 5.837 / 18.046 at −77.5° / 291.335 vs 289.104 |
| temperature july land | 6.575 / 17.444 at −77.5° / 285.732 vs 287.009 | 6.888 / 18.476 at −77.5° / 285.635 vs 287.039 |
| precipitation annual all | 2.686 / 7.007 at −2.5° / 2.732 vs 2.691 | 2.506 / 6.365 at −7.5° / 2.763 vs 2.691 |
| precipitation annual land | 1.949 / 8.712 at −52.5° / 2.508 vs 2.150 | 1.805 / 8.566 at −52.5° / 2.598 vs 2.163 |
| precipitation january all | 3.045 / 8.824 at −12.5° / 2.728 vs 2.725 | 2.942 / 8.237 at −12.5° / 2.754 vs 2.725 |
| precipitation january land | 2.240 / 9.407 at −52.5° / 2.693 vs 2.108 | 2.071 / 10.067 at −52.5° / 2.747 vs 2.116 |
| precipitation july all | 3.370 / 10.450 at 2.5° / 2.673 vs 2.713 | 3.239 / 9.345 at 2.5° / 2.728 vs 2.713 |
| precipitation july land | 2.378 / 8.319 at −47.5° / 1.966 vs 2.435 | 2.245 / 8.028 at −42.5° / 2.132 vs 2.451 |

The climate converged with no warning: energy balance 12 and 13 years,
coupled loop 19 and 22, moisture 3 and 3 (10,000 and 40,000 cells). Run
time 27 s and 152 s (release, this machine; 0.24 and 0.41 GB resident).

Annual zonal-mean errors at 40,000 cells (model minus observation): the
tropics within 1 K (−0.84 to +0.80 K from 12.5° S to 17.5° N), the
northern mid and high latitudes 2 to 3.5 K too cold (27.5° N to 77.5° N),
the southern extratropics 4 to 7 K too warm (22.5° S to 62.5° S) and the
Antarctic 9.5 to 15 K too warm (67.5° S to 87.5° S). Precipitation: an
equatorial band from 17.5° S to 2.5° N up to 6.4 mm/day too wet (10.2
against 3.8 mm/day at 7.5° S), the subtropics 1.6 to 2.4 mm/day too dry
(0.16 to 0.36 mm/day against 2.1 to 2.8 at 27.5° S to 37.5° S, 0.10 to
1.6 against 1.7 to 3.4 at 12.5° N to 27.5° N), the northern mid-latitudes
close (−0.04 to −0.27 mm/day at 37.5° N to 52.5° N).

### Images (40,000 cells; the 10,000-cell ones alike)

- `relief.png`: the continents in place with longitude 0 in the middle;
  Tibet, the Andes, the Rockies, the Greenland and Antarctic ice sheets,
  the Caspian Sea as an inland sea, Hawaii as a single cell.
- `temperature_annual_{model,observed}.png`: the same zonal structure,
  Tibet, the Andes and Greenland cold in both; the model's Antarctic
  plateau and Southern Ocean warmer, the Sahara, Arabia and India cooler
  than observed. `temperature_annual_difference.png`: Eurasia and northern
  Africa 5 to more than 10 K too cold, North America's west 0 to 5 K too
  cold, the oceans and Antarctica 3 to more than 10 K too warm, the
  equatorial Pacific close.
- `precipitation_annual_{model,observed}.png`: the model has one broad
  equatorial rain band (about 15° S to 5° N, too far south and twice too
  wet), dry subtropical belts right across the oceans on both coasts, and
  heavy orographic rain on the west coasts of the westerlies (Pacific
  Northwest, southern Chile, Norway and Scotland, New Zealand). Observed
  (in GPCP's 2.5° boxes, the area means over the cells):
  a narrow ITCZ north of the equator, the South Pacific convergence zone,
  the Asian monsoon and Maritime Continent rains, storm tracks off the
  east coasts. `precipitation_annual_difference.png`: red in the
  equatorial band and on the west coasts, blue over the monsoon Asia and
  the western Pacific warm pool, the storm tracks and the eastern sides of
  the subtropical oceans.
- The design's checks: the subtropical deserts are dry (Sahara, Arabia,
  Australia, the Atacama and the Namib) but the model's dryness is zonal,
  not confined to the west coasts and the cold currents; the monsoons are
  missing (India and Southeast Asia dry in the annual mean, the July
  rains over land at 10 to 30° N below the observation); the rain of the
  westerlies on west coasts is present and too strong.
- `zonal_temperature_{annual,january,july}.png`: the model (red) over the
  observation (black) in the tropics; the northern land (light red) below
  the observation (grey) in both seasons; the Antarctic far above in July.
  `zonal_precipitation_{annual,january,july}.png`: the model's equatorial
  peak twice the observation and south of it, the subtropical minima near
  zero, the southern land (Patagonia, New Zealand) above the chart's
  12 mm/day in January.

Tuning these is ticket M4-60.

### Review

- Round 1 (CHANGES_REQUESTED): R1-1 major, `summary`'s zonal means had
  been changed to those of the bilinear field that the import samples
  after the check against the rows had failed, and bilinear sampling does
  not keep GPCP's box means (0.154 mm/day low at 5–10° N): `summary` now
  integrates the source rows exactly over each band (from the source grids
  alone) and the observed precipitation is the area mean of its boxes over
  each cell (`Raster::area_means`), 0.065 mm/day at worst (Deviations).
  R1-2 minor, ETOPO's `_FillValue` (−99,999) was not checked: `convert` and
  `summary` now stop at a fill value (the pinned file has none). R1-3
  minor, no test fixed July's month: the CLI test checks the synthetic July
  at the annual mean + 0.5 K. R1-4 nit, `.kraster` added to the design's
  formats written in-house (技術スタック); D-10's list left as it is.
- Round 2 (APPROVE): the round-1 findings resolved (the reviewer's own
  band integral from the source grids matches `summary` within the printed
  rounding; the area means' tests catch the mutations tried). R2-1 nit, a
  test comment still said "bilinear" for both observations: corrected (a
  comment only; fmt and clippy rechecked). The reviewer asked that the
  owner be told that the observed precipitation is now the area mean of
  GPCP's boxes rather than the bilinear sample of the approved plan.

### Follow-ups

- M4-60 (draft): tuning the climate on Earth's topography with this
  harness, the thresholds of "broadly match" from this baseline, M4 met.

# Development tools

Python scripts for development only (D-11): computing independent reference
values for tests and converting reference data (D-16). They are never part of
the build, and the Rust code never runs them.

Python is pinned in `mise.toml` and the packages in `requirements.txt`. Set up
a virtual environment once, from the repository root:

```sh
mise install
mise exec -- python -m venv tools/.venv
tools/.venv/bin/pip install -r tools/requirements.txt
```

## Scripts

| Script | Output | Ticket |
| --- | --- | --- |
| `det_reference.py` | `crates/kuniumi-math/src/det/golden.rs`: correctly rounded values of the `det` functions (mpmath) | M1-01 |
| `det_error.py` | Table of the error of the `det` functions against the exact value (mpmath), quoted in the `det` documentation | M1-01 |
| `crust_reference.py` | The age at which the two depth curves of Parsons & Sclater (1977) meet, depths at a few ages and heights by Airy isostasy (mpmath), quoted in the tests of `kuniumi_sim::stages::crust` | M2-05 |
| `hypsometry_reference.py` | The numbers of `metrics.txt` of a world directory (land fraction, means, extremes, percentiles, modes and valley of the elevation histogram) with exact rational arithmetic, quoted in the tests of `crates/kuniumi-cli/tests/cli.rs`; standard library only | M2-06 |
| `colormap_tables.py` | The viridis, RdBu and Paired tables of `kuniumi_io::colormap` from their sources (downloaded at pinned commits, SHA-256 checked), the viridis reference colours of its tests and the smallest colour difference in Paired; standard library only | M1-08 |
| `insolation_reference.py` | Daily, monthly and annual means of the insolation for Earth and an eccentric orbit, and the dates of Earth's perihelion, equinoxes and solstices, by integration in time with Kepler's equation and over the hour angle (mpmath), quoted in the tests of `kuniumi_sim::stages::climate::insolation` | M4-01 |
| `thermal_equator_reference.py` | The warm centre of the thermal equator (the centre of the latitudes within 2 K of the warmest, ±60°) of zonally symmetric temperatures: single peaks and two competing peaks, with the largest step of the centre (mpmath), quoted in the tests of `kuniumi_sim::stages::climate::circulation` | M4-21 |
| `moisture_step_reference.py` | The periodic state of a still ocean planet whose cells never rain (each alone and linear) by the recurrence of the moisture's sub-steps and its balance step, with the years, the last change and the monthly vapour, and the factor by which a year and its step leave an error of a cell alone (mpmath), quoted in the tests and the documentation of `kuniumi_sim::stages::climate::moisture` | M4-22 |
| `zenith_albedo_reference.py` | The insolation-weighted cosine of the zenith angle by day (quadrature over the hour angle) and by month (time integrals with Kepler's equation, the orbit of `insolation_reference.py`), the constants `b` and `μ_r` of the zenith angle law of the albedo from the moments of North & Coakley's `P₂` form on Earth's obliquity, the bands of both and the values at obliquity 90° (mpmath), quoted in the tests and the documentation of `kuniumi_sim::stages::climate::insolation` and `energy_balance` | M4-10 |
| `font8x8_table.py` | The glyph tables of the viewer's bitmap font (`crates/kuniumi-viewer/src/font.rs`) from font8x8 (downloaded at a pinned commit, SHA-256 checked), and the hash of the whole table that its test quotes; standard library only | MV-06 |
| `earth_data.py` | Downloads Earth's reference data (ETOPO 2022, the NCEP/NCAR Reanalysis 1 2 m air temperature and top-of-atmosphere fluxes and the GPCP v2.3 precipitation, D-16) into `data/earth/` (git-ignored, SHA-256 checked), converts it into the `.kraster` files of `kuniumi calibrate` and prints the observations' global and zonal means and ETOPO's land fraction from the source files (h5py, numpy) | M4-08, M4-68 |
| `calibrate_search.py` | Tunes the climate's parameters on Earth's relief: a pattern search over the `--set` overrides of `kuniumi calibrate`, each parameter within its range in `calibrate_search.json` (published where a source gives one, otherwise approved by the owner with the plan of M4-60 or M4-62), towards the thresholds of "broadly match" agreed with the owner (the same file), over all of them or those of `--keys`; prints the tuned values, their scores against the thresholds and the `--set` arguments; standard library only | M4-60, M4-62 |

Regenerate and compare with the committed file:

```sh
tools/.venv/bin/python tools/det_reference.py | diff - crates/kuniumi-math/src/det/golden.rs
```

Measure the error of `det` against the exact value (10⁶ inputs per function
take about three minutes; `det_error.py` runs cargo, so call it through mise):

```sh
mise exec -- tools/.venv/bin/python tools/det_error.py 1000000
```

Print the colour tables of `kuniumi_io::colormap` from their sources (needs
network access; the standard library is enough) and compare them with
`crates/kuniumi-io/src/colormap.rs` and its tests:

```sh
mise exec -- python tools/colormap_tables.py
```

Print the tables of the viewer's bitmap font from their source (needs
network access) and compare them with `font.rs`:

```sh
mise exec -- python tools/font8x8_table.py | head -n 98 | diff - <(sed -n '/^const BASIC/,/^const DEGREE/p' crates/kuniumi-viewer/src/font.rs | grep -v '^$\|^///')
```

Print the reference values of the Crust stage's tests:

```sh
tools/.venv/bin/python tools/crust_reference.py
```

Print the reference values of the insolation's tests (about 15 s):

```sh
tools/.venv/bin/python tools/insolation_reference.py
```

Print the reference values of the thermal equator's tests (about 5 s):

```sh
tools/.venv/bin/python tools/thermal_equator_reference.py
```

Print the reference values and the constants of the zenith angle law of the
albedo (one to three minutes):

```sh
tools/.venv/bin/python tools/zenith_albedo_reference.py
```

Print the reference metrics of the golden world and compare them with its
`metrics.txt` (the standard library is enough):

```sh
cargo run --release -p kuniumi-cli -- generate --seed 1 --cells 10000 --out out/M2-06/10k
mise exec -- python tools/hypsometry_reference.py out/M2-06/10k
```

Download Earth's reference data (about 483 MB, mostly ETOPO 2022; an
interrupted download resumes), convert it (about 160 MB more; about 12 s and
0.7 GB of memory) and run the calibration report (`kuniumi calibrate`, ticket
M4-08, with the top-of-atmosphere budget since ticket M4-68; about 30 s at
10,000 cells and 2.5 minutes at 40,000). A data directory converted before
ticket M4-68 lacks the budget's two files: run `download` and `convert`
again:

```sh
tools/.venv/bin/python tools/earth_data.py download data/earth
tools/.venv/bin/python tools/earth_data.py convert data/earth
cargo run --release -p kuniumi-cli -- calibrate --data data/earth --out out/calibrate/40k
```

Print the observations' reference means and ETOPO's land fraction, computed
from the source files on their own grids, and compare them with the
`*_observed_mean_*`, `zonal`, `budget_zonal` (the observed columns) and
`land_fraction_*` lines of `report.txt` (the zonal means take each row as
constant between its edges, weighted by its area within the band):

```sh
tools/.venv/bin/python tools/earth_data.py summary data/earth
```

Tune the climate's parameters on Earth's relief (ticket M4-60; the data of
`earth_data.py` and a release build): from the start values of
`calibrate_search.json` (the result of the ticket's earlier searches), with
smaller steps and a margin for the 40,000-cell scores, as the ticket's last
search ran (about 35 minutes for six rounds of up to 28 runs on 10,000
cells, eight at a time, 0.3 GB each). Runs are cached under `--out`, so an
interrupted search resumes. Every run sets all the parameters, so the
search reproduces ticket M4-60's whatever the defaults; since ticket M4-61
the tuned values are the defaults, and each parameter's `default` in the
configuration is its value before (towards which the pruning sets
parameters back); the printed `--set` arguments, and `best.json`'s
`set`, give every parameter, so that they reproduce the tuned run with
any defaults (ticket M4-61; before, only those that differed from their
`default`). Then score any report against the thresholds, such as that of
`kuniumi calibrate` without overrides:

```sh
cargo build --release -p kuniumi-cli
mise exec -- python tools/calibrate_search.py --config tools/calibrate_search.json \
    --data data/earth --out out/M4-60/search-cited --step-scale 0.5 --margin 0.95 \
    --rounds 6 --jobs 8
mise exec -- python tools/calibrate_search.py --config tools/calibrate_search.json \
    --score out/M4-60/40k-tuned/report.txt
```

Ticket M4-62 added the ice sheets' albedo and inversion to the model and
to the configuration, and tuned them with `A` alone: `--keys` restricts the
search to those parameters, the others not set and so at the model's
defaults (about 15 minutes for 35 runs on 10,000 cells, six at a time;
its `A` of 208.5 W/m² became 208.25 in the defaults, which scores the same
on 40,000 cells and keeps the bounds tests' hot water worlds settled, as
the ticket's Result records). Ticket M4-60's search above ran on the model before the
ice sheets, and reproduces that ticket's result at its commit; on the
model since, its runs have the ice sheets.

```sh
mise exec -- python tools/calibrate_search.py --config tools/calibrate_search.json \
    --data data/earth --out out/M4-62/search --margin 0.95 --rounds 6 --jobs 6 \
    --keys sea_surface_balance.olr_at_freezing_w_m2,sea_surface_balance.ice_sheet_albedo,sea_surface_balance.ice_sheet_inversion_k_m
```

Ticket M4-69 made the ice sheets emit Budyko's law at the surface they
report. The same search (`--keys` as above) on 10,000 cells ended at
`α_sheet` 0.655 and `k` 7.5 K/km, whose darker sheet absorbs 10–13 W/m²
more than the reanalysis on the Antarctic plateau on 40,000 cells and
scores worse there, so that ticket tuned `k` and `A` on 40,000 cells
instead, by `kuniumi calibrate --set` runs scored with `--score` among
those that meet its targets for the polar budget (the runs in its
Result).

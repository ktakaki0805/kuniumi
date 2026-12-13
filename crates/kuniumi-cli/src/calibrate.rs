//! `kuniumi calibrate`: the climate model on Earth's real topography,
//! scored against observed climate (ticket M4-08; design, 気候モデル /
//! 較正：地球を正解として使う).
//!
//! The data come from `tools/earth_data.py` (D-11, D-16), which downloads
//! ETOPO 2022 (the 60″ ice-surface relief), the NCEP/NCAR Reanalysis 1
//! monthly 2 m air temperature and the GPCP v2.3 monthly precipitation
//! (both 1991–2020 climatologies), and the reanalysis's fluxes at the top
//! of the atmosphere (ticket M4-68; "The top-of-atmosphere budget", below),
//! and converts them into the `.kraster` files of [`DATA_FILES`]
//! ([`kuniumi_io::raster`]).
//!
//! # Steps
//!
//! 1. Read the seven rasters; build the grid of the Grid stage for `--cells`
//!    and `--seed` (the seed only jitters the grid).
//! 2. Earth's relief on the grid ([`earth_relief`]).
//! 3. The climate of [`PlanetParams::earth`] on that relief with the sea
//!    level at 0 m ([`kuniumi_sim::stages::climate::climate_with`]), with
//!    the models' parameters of [`ClimateParams::for_planet`] and the
//!    overrides of `--set` ([`apply_overrides`], [`OVERRIDE_KEYS`]; ticket
//!    M4-60, which tunes them with `tools/calibrate_search.py`; ticket
//!    M4-08 recorded the baseline without overrides).
//! 4. The observations at the cells: the temperature, the reanalysis's
//!    values at the points of its grid, bilinear at each cell's centre
//!    ([`kuniumi_io::raster::Raster::on_grid`]); the precipitation, GPCP's
//!    means over its 2.5° boxes (Adler et al. 2003), as the area-weighted
//!    mean of the boxes over each cell, in sub-pixels of 0.1°
//!    ([`kuniumi_io::raster::Raster::area_means`],
//!    [`PRECIPITATION_SUBDIVISIONS`]), which keeps the boxes' means over the
//!    bands that they cover (ticket M4-08, review).
//! 5. The top-of-atmosphere budget of the model ([`model_budget`]) and of
//!    the observation (bilinear at each cell's centre, as the
//!    temperature), ticket M4-68.
//! 6. The scores ([`score`]) and the report ([`write_report`]).
//!
//! # Scores
//!
//! The cells fall into [`BANDS`] bands of 5° by the latitude of their
//! centre, from the south ([`band_of`]). For a quantity `x` of the model or
//! the observation and a set of cells (all cells, or the land cells), with
//! `a_i` the cell areas:
//!
//! - the zonal mean of band `b`, `Z_b = Σ_{i∈b} a_i x_i / Σ_{i∈b} a_i`,
//!   over the bands that hold cells of the set;
//! - its error `e_b = Z_b(model) − Z_b(observed)`;
//! - the root mean square error `√(Σ_b W_b e_b² / Σ_b W_b)`, with
//!   `W_b = Σ_{i∈b} a_i` the area of the set in the band;
//! - the largest error `e_b` by magnitude (the first band on a tie) and the
//!   band's centre latitude;
//! - the global means `Σ a_i x_i / Σ a_i` of model and observation.
//!
//! For the temperature (K) and the precipitation (m/s, reported in mm/day),
//! each for the annual mean (the mean of the twelve months), January and
//! July, for all cells and for the land cells: 24 rows of scores.
//!
//! The observed temperature is the air at 2 m over the reanalysis's own
//! orography; the model's temperature field is the sea surface over the
//! ocean and the air at the cell's height over land. Neither is corrected
//! to the other (ticket M4-08, Out).
//!
//! # The top-of-atmosphere budget
//!
//! (Ticket M4-68.) The sunlight absorbed at the top of the atmosphere
//! (`absorbed`, ASR), the outgoing longwave radiation (`outgoing`, OLR) and
//! their difference `OLR − ASR` (`transport`), W/m², each cell and month;
//! scored as the temperature (above), and their zonal means over all cells
//! in the report and its charts. `OLR − ASR` is the heat that a column takes
//! from the transport (the atmosphere's and the ocean's), with, in a month,
//! the heat it gives up from storage; in the annual mean of a periodic
//! state the transport's convergence alone, whose global mean is 0.
//!
//! - **The model** ([`model_budget`]): the coupled state's energy balance
//!   (the climate's `sea_surface_balance`, overrides included) at its
//!   monthly-mean temperatures, as the moisture's energy limit takes its
//!   sunlight: `Q (1 − α)` with the month's insolation and the albedo of
//!   the month's zenith angle, of the column's surface temperature `T − Γ z`
//!   and of the cell's ice sheet (the energy balance's "Ice sheets"), and
//!   Budyko's law at the surface the model reports, `A + B (T − I − T₀)`
//!   of the sea-level temperature `T` less an ice sheet's surface inversion
//!   `I` (the reported surface's depth below the column's `T − Γ z`, 0
//!   elsewhere; ticket M4-69; at sea the sea surface's node, which absorbs
//!   and emits). The model's sub-steps take the albedo and the inversion at
//!   their start and emit at their end, while the monthly means are
//!   trapezoidal: the monthly values, the annual absorbed sunlight and the
//!   inversion's share of the emission are approximations, and the rest
//!   of the annual outgoing radiation is exact up to the periodic state's
//!   tolerance (the trapezoidal means of a periodic year average the ends
//!   of its sub-steps). Their measure is the global annual `ASR − OLR`, 0
//!   for the model's periodic state, whose transport conserves heat: on
//!   Earth's relief +0.24 W/m² (ticket M4-68).
//! - **The observation**: the NCEP/NCAR Reanalysis 1's monthly fluxes at
//!   its nominal top of the atmosphere, 1991–2020 (D-16): the downward less
//!   the upward shortwave, and the upward longwave, the values at the
//!   points of its T62 grid, bilinear at each cell's centre. They are the
//!   reanalysis model's own radiation and clouds, and its planet reflects
//!   too much: globally it absorbs 224.9 and emits 237.7 W/m² (a planetary
//!   albedo of 0.342, Earth's about 0.29; D-16), so its absorbed sunlight
//!   is low wherever the sun shines; the comparison rests on the zonal
//!   shape and on the outgoing longwave. Its insolation, 341.9 W/m²
//!   globally (a solar constant of 1,367.6 W/m²), exceeds the model's
//!   340.3 (1,361 W/m², `PlanetParams::earth`) by about 1.6 W/m², about
//!   1 W/m² of the absorbed sunlight.
//!
//! Every sum runs in index order, so the scores of the same data, grid and
//! generator version are the same on every platform; the report also holds
//! the run time, which is not.

use core::f64::consts::{FRAC_PI_2, PI};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::Args;
use kuniumi_io::chart::{self, Line, LineAxes};
use kuniumi_io::colormap::{Colormap, Range, Rgb8};
use kuniumi_io::raster::{Raster, read_raster};
use kuniumi_io::{png, render};
use kuniumi_math::units::{SECONDS_PER_DAY, ZERO_CELSIUS_K};
use kuniumi_sim::stages::climate::energy_balance::EnergyBalanceParams;
use kuniumi_sim::stages::climate::insolation::{MONTHS, monthly_insolation, monthly_zenith_cosine};
use kuniumi_sim::stages::climate::{self, Climate, ClimateParams};
use kuniumi_sphere::SphereGrid;
use kuniumi_sphere::coords;
use kuniumi_world::{GENERATOR_VERSION, PlanetParams, Settings};

/// The options of `kuniumi calibrate`.
#[derive(Debug, Args)]
pub struct CalibrateArgs {
    /// Directory of the converted data: the .kraster files that
    /// `tools/earth_data.py convert` writes
    #[arg(long, value_name = "DIR")]
    pub data: PathBuf,
    /// Output directory for report.txt, the maps and the zonal-mean charts
    /// (created if missing)
    #[arg(long, value_name = "DIR")]
    pub out: PathBuf,
    /// Number of grid cells, 1000 to 715827884
    #[arg(long, value_name = "N", default_value_t = DEFAULT_CELLS,
          value_parser = crate::cells_parser())]
    pub cells: u32,
    /// Random seed of the grid (it only jitters the cells)
    #[arg(long, value_name = "N", default_value_t = 1)]
    pub seed: u64,
    /// Override a parameter of the climate's models for this run, SI
    /// (repeatable), such as sea_surface_balance.olr_at_freezing_w_m2=203.0
    /// or moisture.gust_speed_m_s=1.0; the keys are listed in the error of
    /// an unknown key
    #[arg(long = "set", value_name = "KEY=VALUE")]
    pub overrides: Vec<String>,
}

/// The parameters of the climate's models that `--set` overrides: the
/// model (a field of [`ClimateParams`]) and the parameter's field, each
/// with an SI value. Each key sets its one field: the coupled state's lapse
/// rate (`sea_surface_balance.lapse_rate_k_m`) leaves the moisture's own
/// (`MoistureParams::lapse_rate_k_m`, not a key) and the energy balance
/// without currents' as they are.
pub const OVERRIDE_KEYS: [&str; 42] = [
    "energy_balance.olr_at_freezing_w_m2",
    "energy_balance.diffusion_w_m2_k",
    "sea_surface_balance.olr_at_freezing_w_m2",
    "sea_surface_balance.olr_slope_w_m2_k",
    "sea_surface_balance.diffusion_w_m2_k",
    "sea_surface_balance.land_heat_capacity_j_m2_k",
    "sea_surface_balance.ocean_heat_capacity_j_m2_k",
    "sea_surface_balance.ocean_albedo",
    "sea_surface_balance.land_albedo",
    "sea_surface_balance.albedo_zenith_slope",
    "sea_surface_balance.reference_zenith_cosine",
    "sea_surface_balance.ice_albedo",
    "sea_surface_balance.frozen_temperature_k",
    "sea_surface_balance.lapse_rate_k_m",
    "sea_surface_balance.inversion_transport_factor",
    "sea_surface_balance.ice_sheet_albedo",
    "sea_surface_balance.ice_sheet_inversion_k_m",
    "sea_surface.upwelling_contrast",
    "sea_surface.ekman_friction_rate_per_s",
    "sea_surface.air_sea_coupling_w_m2_k",
    "sea_surface.thermocline_depth_m",
    "sea_surface.thermocline_water_fraction",
    "sea_surface.lateral_mixing_m2_s",
    "sea_surface.sea_ice_conductivity_w_m_k",
    "circulation.hadley_edge_rad",
    "circulation.cell_width_rad",
    "circulation.equatorial_low_pa",
    "circulation.subtropical_high_pa",
    "circulation.subpolar_low_pa",
    "circulation.polar_high_pa",
    "circulation.thermal_depth",
    "circulation.friction_rate_per_s",
    "circulation.smoothing_length_m",
    "circulation.equatorial_easterly_width_rad",
    "moisture.precipitation_threshold",
    "moisture.condensation_time_s",
    "moisture.dalton_number",
    "moisture.gust_speed_m_s",
    "moisture.recycling_fraction",
    "moisture.convergence_efficiency",
    "moisture.orographic_efficiency",
    "moisture.divergent_fraction",
];

/// The parameter of `models` that the key `key` names ([`OVERRIDE_KEYS`]).
fn parameter<'a>(models: &'a mut ClimateParams, key: &str) -> Option<&'a mut f64> {
    if !OVERRIDE_KEYS.contains(&key) {
        return None;
    }
    let (model, name) = key.split_once('.')?;
    match model {
        "energy_balance" | "sea_surface_balance" => {
            let b = if model == "energy_balance" {
                &mut models.energy_balance
            } else {
                &mut models.sea_surface_balance
            };
            Some(match name {
                "olr_at_freezing_w_m2" => &mut b.olr_at_freezing_w_m2,
                "olr_slope_w_m2_k" => &mut b.olr_slope_w_m2_k,
                "diffusion_w_m2_k" => &mut b.diffusion_w_m2_k,
                "land_heat_capacity_j_m2_k" => &mut b.land_heat_capacity_j_m2_k,
                "ocean_heat_capacity_j_m2_k" => &mut b.ocean_heat_capacity_j_m2_k,
                "ocean_albedo" => &mut b.ocean_albedo,
                "land_albedo" => &mut b.land_albedo,
                "albedo_zenith_slope" => &mut b.albedo_zenith_slope,
                "reference_zenith_cosine" => &mut b.reference_zenith_cosine,
                "ice_albedo" => &mut b.ice_albedo,
                "frozen_temperature_k" => &mut b.frozen_temperature_k,
                "lapse_rate_k_m" => &mut b.lapse_rate_k_m,
                "inversion_transport_factor" => &mut b.inversion_transport_factor,
                "ice_sheet_albedo" => &mut b.ice_sheet_albedo,
                "ice_sheet_inversion_k_m" => &mut b.ice_sheet_inversion_k_m,
                _ => return None,
            })
        }
        "sea_surface" => {
            let s = &mut models.sea_surface;
            Some(match name {
                "upwelling_contrast" => &mut s.upwelling_contrast,
                "ekman_friction_rate_per_s" => &mut s.ekman_friction_rate_per_s,
                "air_sea_coupling_w_m2_k" => &mut s.air_sea_coupling_w_m2_k,
                "thermocline_depth_m" => &mut s.thermocline_depth_m,
                "thermocline_water_fraction" => &mut s.thermocline_water_fraction,
                "lateral_mixing_m2_s" => &mut s.lateral_mixing_m2_s,
                "sea_ice_conductivity_w_m_k" => &mut s.sea_ice_conductivity_w_m_k,
                _ => return None,
            })
        }
        "circulation" => {
            let c = &mut models.circulation;
            Some(match name {
                "hadley_edge_rad" => &mut c.hadley_edge_rad,
                "cell_width_rad" => &mut c.cell_width_rad,
                "equatorial_low_pa" => &mut c.equatorial_low_pa,
                "subtropical_high_pa" => &mut c.subtropical_high_pa,
                "subpolar_low_pa" => &mut c.subpolar_low_pa,
                "polar_high_pa" => &mut c.polar_high_pa,
                "thermal_depth" => &mut c.thermal_depth,
                "friction_rate_per_s" => &mut c.friction_rate_per_s,
                "smoothing_length_m" => &mut c.smoothing_length_m,
                "equatorial_easterly_width_rad" => &mut c.equatorial_easterly_width_rad,
                _ => return None,
            })
        }
        "moisture" => {
            let m = &mut models.moisture;
            Some(match name {
                "precipitation_threshold" => &mut m.precipitation_threshold,
                "condensation_time_s" => &mut m.condensation_time_s,
                "dalton_number" => &mut m.dalton_number,
                "gust_speed_m_s" => &mut m.gust_speed_m_s,
                "recycling_fraction" => &mut m.recycling_fraction,
                "convergence_efficiency" => &mut m.convergence_efficiency,
                "orographic_efficiency" => &mut m.orographic_efficiency,
                "divergent_fraction" => &mut m.divergent_fraction,
                _ => return None,
            })
        }
        _ => None,
    }
}

/// `models` with the overrides `KEY=VALUE` of `--set` applied in order (a
/// repeated key's last value wins), and the overrides as `(key, value)`;
/// `models` unchanged on an error.
///
/// # Errors
///
/// An override that is not `KEY=VALUE`, whose key is not one of
/// [`OVERRIDE_KEYS`] (the message lists the keys), or whose value is not a
/// finite number; or overrides that leave a model's parameters out of the
/// range it accepts ([`ClimateParams::out_of_range`]; the message names the
/// model and every override). Overrides in range may still leave the planet
/// no physical climate, which panics in a model when the run gets there
/// ([`climate::climate_with`]).
pub fn apply_overrides(
    models: &mut ClimateParams,
    overrides: &[String],
) -> Result<Vec<(String, f64)>, String> {
    let mut trial = *models;
    let mut applied = Vec::with_capacity(overrides.len());
    for o in overrides {
        let (key, value) = o
            .split_once('=')
            .ok_or_else(|| format!("--set {o}: expected KEY=VALUE"))?;
        let (key, value) = (key.trim(), value.trim());
        let value: f64 = value
            .parse()
            .ok()
            .filter(|v: &f64| v.is_finite())
            .ok_or_else(|| format!("--set {o}: the value is not a finite number"))?;
        let slot = parameter(&mut trial, key).ok_or_else(|| {
            format!(
                "--set {o}: unknown key; the keys are: {}",
                OVERRIDE_KEYS.join(", ")
            )
        })?;
        *slot = value;
        applied.push((key.to_owned(), value));
    }
    if let Some(model) = trial.out_of_range() {
        return Err(format!(
            "--set {}: the parameters of `{model}` are out of the range its model accepts",
            overrides.join(" --set ")
        ));
    }
    *models = trial;
    Ok(applied)
}

/// The default `--cells`: 40,000, the grid of the climate's calibrations.
pub const DEFAULT_CELLS: u32 = 40_000;

/// The land fraction of each 0.1° pixel of ETOPO 2022 (1).
pub const LAND_FRACTION_FILE: &str = "relief_land_fraction.kraster";
/// The mean height of the land part of each pixel (m, above 0 m; 0 where
/// there is none).
pub const LAND_HEIGHT_FILE: &str = "relief_land_height.kraster";
/// The mean height of the sea part of each pixel (m, at most 0 m; 0 where
/// there is none).
pub const OCEAN_HEIGHT_FILE: &str = "relief_ocean_height.kraster";
/// The observed monthly-mean 2 m air temperature (K, January first).
pub const TEMPERATURE_FILE: &str = "temperature.kraster";
/// The observed monthly-mean precipitation (m/s of liquid water, January
/// first).
pub const PRECIPITATION_FILE: &str = "precipitation.kraster";
/// The observed monthly-mean sunlight absorbed at the top of the
/// atmosphere (W/m², January first; ticket M4-68).
pub const TOA_ABSORBED_FILE: &str = "toa_absorbed.kraster";
/// The observed monthly-mean outgoing longwave radiation at the top of the
/// atmosphere (W/m², January first; ticket M4-68).
pub const TOA_OUTGOING_FILE: &str = "toa_outgoing.kraster";
/// The unit of the top-of-atmosphere fluxes' rasters.
pub const FLUX_UNIT: &str = "W/m2";

/// The files `kuniumi calibrate` reads from `--data`.
pub const DATA_FILES: [&str; 7] = [
    LAND_FRACTION_FILE,
    LAND_HEIGHT_FILE,
    OCEAN_HEIGHT_FILE,
    TEMPERATURE_FILE,
    PRECIPITATION_FILE,
    TOA_ABSORBED_FILE,
    TOA_OUTGOING_FILE,
];

/// The report.
pub const REPORT_FILE: &str = "report.txt";

/// The sub-pixels of each pixel of the observed precipitation along each
/// axis in its area means ([`Raster::area_means`]): 25, so that GPCP's 2.5°
/// boxes fall into sub-pixels of 0.1°, the size of the relief's pixels.
pub const PRECIPITATION_SUBDIVISIONS: usize = 25;

/// The images, in the order they are written: the maps, then the charts.
pub const IMAGE_FILES: [&str; 16] = [
    "relief.png",
    "temperature_annual_model.png",
    "temperature_annual_observed.png",
    "temperature_annual_difference.png",
    "precipitation_annual_model.png",
    "precipitation_annual_observed.png",
    "precipitation_annual_difference.png",
    "zonal_temperature_annual.png",
    "zonal_temperature_january.png",
    "zonal_temperature_july.png",
    "zonal_precipitation_annual.png",
    "zonal_precipitation_january.png",
    "zonal_precipitation_july.png",
    "zonal_budget_annual.png",
    "zonal_budget_january.png",
    "zonal_budget_july.png",
];

/// The number of latitude bands of the scores: 36 of 5°.
pub const BANDS: usize = 36;

/// Metres of water per second to millimetres per day.
const MM_DAY_PER_M_S: f64 = 1_000.0 * SECONDS_PER_DAY;

/// The width of the maps (pixels; height half of it).
pub const MAP_WIDTH_PX: u32 = 2_048;
/// The size of the charts (pixels), as the hypsometry chart.
pub const CHART_WIDTH_PX: u32 = 1_040;
/// The height of the charts (pixels).
pub const CHART_HEIGHT_PX: u32 = 540;

/// The range of the temperature maps (K): 220 to 310.
pub const TEMPERATURE_MAP_K: (f64, f64) = (220.0, 310.0);
/// The half-width of the temperature difference map (K): 10.
pub const TEMPERATURE_DIFFERENCE_K: f64 = 10.0;
/// The range of the precipitation maps (mm/day, square-root scale): 0 to 10.
pub const PRECIPITATION_MAP_MM_DAY: (f64, f64) = (0.0, 10.0);
/// The half-width of the precipitation difference map (mm/day): 5.
pub const PRECIPITATION_DIFFERENCE_MM_DAY: f64 = 5.0;

/// The axes of the temperature charts: latitude −90° to 90° (grid every
/// 30°), 200 to 310 K (every 10 K).
pub const TEMPERATURE_AXES: LineAxes = LineAxes {
    x_min: -90.0,
    x_max: 90.0,
    x_step: 30.0,
    y_min: 200.0,
    y_max: 310.0,
    y_step: 10.0,
};

/// The axes of the precipitation charts: latitude −90° to 90° (every 30°),
/// 0 to 12 mm/day (every 1 mm/day).
pub const PRECIPITATION_AXES: LineAxes = LineAxes {
    x_min: -90.0,
    x_max: 90.0,
    x_step: 30.0,
    y_min: 0.0,
    y_max: 12.0,
    y_step: 1.0,
};

/// The axes of the top-of-atmosphere budget's charts (ticket M4-68):
/// latitude −90° to 90° (every 30°), 0 to 400 W/m² (every 50 W/m²).
pub const BUDGET_AXES: LineAxes = LineAxes {
    x_min: -90.0,
    x_max: 90.0,
    x_step: 30.0,
    y_min: 0.0,
    y_max: 400.0,
    y_step: 50.0,
};

/// The colours of the chart lines: the model over all cells (red), the
/// observation over all cells (black), the model over land (light red) and
/// the observation over land (grey). The land lines are drawn first. The
/// budget's charts take them for the absorbed sunlight over all cells
/// (model red, observation black) and the outgoing longwave radiation over
/// all cells (model light red, observation grey), drawn first.
pub const MODEL_COLOUR: Rgb8 = [200, 0, 0];
/// The observation over all cells.
pub const OBSERVED_COLOUR: Rgb8 = [0, 0, 0];
/// The model over land.
pub const MODEL_LAND_COLOUR: Rgb8 = [240, 150, 150];
/// The observation over land.
pub const OBSERVED_LAND_COLOUR: Rgb8 = [150, 150, 150];

/// Earth's relief on a grid ([`earth_relief`]).
#[derive(Clone, Debug, PartialEq)]
pub struct Relief {
    /// The height of each cell (m, on the sea level 0 m): above 0 m on land,
    /// at most 0 m at sea.
    pub heights_m: Vec<f64>,
    /// The land fraction of each cell's area (1).
    pub land_fraction: Vec<f64>,
    /// The area of land summed over the cells (sr): `Σ L` of [`earth_relief`].
    pub land_area_sr: f64,
    /// The area of the pixels summed over the cells (sr).
    pub area_sr: f64,
    /// The cells that took the pixel under their centre, having received no
    /// pixel centre.
    pub fallback_cells: u32,
}

/// Earth's relief on `grid` from the rasters of the land fraction `f`, the
/// land part's mean height `h_l` and the sea part's mean height `h_o` (one
/// layer each, the same pixels):
///
/// each pixel goes to the cell nearest its centre
/// ([`Raster::pixel_cells`]); with `A_p` its area, a cell's land and sea
/// areas are `L = Σ A_p f_p` and `O = Σ A_p (1 − f_p)`. The cell is land if
/// `L > O`, with the height `Σ A_p f_p h_l,p / L`, otherwise sea with
/// `Σ A_p (1 − f_p) h_o,p / O`; its land fraction is `L / (L + O)`. A cell
/// that receives no pixel centre takes the pixel under its own centre
/// ([`Raster::pixel_at`]): land if its `f > 1/2`. Sums in pixel order.
///
/// # Errors
///
/// If the rasters do not have one layer each and the same rows and columns,
/// or a land fraction lies outside [0, 1], a land height where `f > 0` is not
/// above 0 m, or a sea height where `f < 1` is above 0 m: the message names
/// the raster and the pixel.
pub fn earth_relief(
    grid: &SphereGrid,
    land_fraction: &Raster,
    land_height: &Raster,
    ocean_height: &Raster,
) -> Result<Relief, String> {
    for raster in [land_fraction, land_height, ocean_height] {
        if raster.layers.len() != 1 {
            return Err(format!(
                "the relief raster `{}` has {} layers, not 1",
                raster.name,
                raster.layers.len()
            ));
        }
        let same = |a: &[f64], b: &[f64]| {
            a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
        };
        if !same(&raster.latitudes_rad, &land_fraction.latitudes_rad)
            || !same(&raster.longitudes_rad, &land_fraction.longitudes_rad)
        {
            return Err(format!(
                "the relief raster `{}` does not have the pixels of `{}`",
                raster.name, land_fraction.name
            ));
        }
    }
    let (f, hl, ho) = (
        &land_fraction.layers[0],
        &land_height.layers[0],
        &ocean_height.layers[0],
    );
    for (i, ((&fi, &hli), &hoi)) in f.iter().zip(hl).zip(ho).enumerate() {
        if !(0.0..=1.0).contains(&fi) {
            return Err(format!(
                "the land fraction of pixel {i}, {fi}, is outside [0, 1]"
            ));
        }
        if fi > 0.0 && hli <= 0.0 {
            return Err(format!(
                "pixel {i} has land but its land height, {hli} m, is not above 0 m"
            ));
        }
        if fi < 1.0 && hoi > 0.0 {
            return Err(format!(
                "pixel {i} has sea but its sea height, {hoi} m, is above 0 m"
            ));
        }
    }

    let n = grid.len();
    let (mut land, mut sea) = (vec![0.0; n], vec![0.0; n]);
    let (mut land_sum, mut sea_sum) = (vec![0.0; n], vec![0.0; n]);
    let cells = land_fraction.pixel_cells(grid);
    let areas = land_fraction.pixel_areas_sr();
    for (i, &cell) in cells.iter().enumerate() {
        let cell = cell as usize;
        let (a_land, a_sea) = (areas[i] * f[i], areas[i] * (1.0 - f[i]));
        land[cell] += a_land;
        sea[cell] += a_sea;
        land_sum[cell] += a_land * hl[i];
        sea_sum[cell] += a_sea * ho[i];
    }

    let mut relief = Relief {
        heights_m: Vec::with_capacity(n),
        land_fraction: Vec::with_capacity(n),
        land_area_sr: 0.0,
        area_sr: 0.0,
        fallback_cells: 0,
    };
    for cell in 0..n {
        let (l, o) = (land[cell], sea[cell]);
        relief.land_area_sr += l;
        relief.area_sr += l + o;
        if l + o > 0.0 {
            relief.land_fraction.push(l / (l + o));
            relief.heights_m.push(if l > o {
                land_sum[cell] / l
            } else {
                sea_sum[cell] / o
            });
        } else {
            let (lat, lon) = coords::lat_lon(grid.position(cell as u32));
            let (r, c) = land_fraction.pixel_at(lat, lon);
            let i = r * land_fraction.columns() + c;
            relief.fallback_cells += 1;
            relief.land_fraction.push(f[i]);
            relief
                .heights_m
                .push(if f[i] > 0.5 { hl[i] } else { ho[i] });
        }
    }
    Ok(relief)
}

/// The band of the latitude `lat_rad` (rad): `⌊(φ + π/2) / 5°⌋`, from 0 at
/// the south pole to `BANDS − 1`, which holds the north pole.
pub fn band_of(lat_rad: f64) -> usize {
    let band = ((lat_rad + FRAC_PI_2) / (PI / BANDS as f64)).floor();
    if band < 0.0 {
        0
    } else if band < BANDS as f64 {
        band as usize
    } else {
        BANDS - 1
    }
}

/// The centre latitude of `band` (degrees): −87.5 for band 0.
pub fn band_centre_deg(band: usize) -> f64 {
    -87.5 + 5.0 * band as f64
}

/// The zonal mean of a band and the area it is taken over.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ZonalMean {
    /// `Z_b` (the unit of the quantity).
    pub mean: f64,
    /// `W_b` (sr).
    pub area_sr: f64,
}

/// The zonal means of `values` over the cells of `grid` where `mask` holds
/// (module documentation, "Scores"), the band of each cell given by
/// `bands`; none for a band without such cells.
///
/// # Panics
///
/// If `values`, `bands` or `mask` do not hold one entry per cell.
pub fn zonal_means(
    grid: &SphereGrid,
    bands: &[usize],
    values: &[f64],
    mask: &[bool],
) -> [Option<ZonalMean>; BANDS] {
    assert!(
        values.len() == grid.len() && bands.len() == grid.len() && mask.len() == grid.len(),
        "zonal means need one value, band and mask entry per cell"
    );
    let (mut sum, mut area) = ([0.0; BANDS], [0.0; BANDS]);
    for i in (0..grid.len()).filter(|&i| mask[i]) {
        let a = grid.area_sr(i as u32);
        sum[bands[i]] += a * values[i];
        area[bands[i]] += a;
    }
    core::array::from_fn(|b| {
        (area[b] > 0.0).then(|| ZonalMean {
            mean: sum[b] / area[b],
            area_sr: area[b],
        })
    })
}

/// The scores of a model field against an observed one (module
/// documentation, "Scores").
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Score {
    /// The area-weighted root mean square of the zonal-mean errors.
    pub rms: f64,
    /// The largest zonal-mean error by magnitude, signed (model minus
    /// observation).
    pub largest: f64,
    /// The band of `largest`.
    pub largest_band: usize,
    /// The model's mean over the cells.
    pub model_mean: f64,
    /// The observation's mean over the cells.
    pub observed_mean: f64,
}

/// The scores of `model` against `observed` over the cells of `grid` where
/// `mask` holds (module documentation, "Scores"); none without such cells.
///
/// # Panics
///
/// As [`zonal_means`].
pub fn score(
    grid: &SphereGrid,
    bands: &[usize],
    model: &[f64],
    observed: &[f64],
    mask: &[bool],
) -> Option<Score> {
    let zm = zonal_means(grid, bands, model, mask);
    let zo = zonal_means(grid, bands, observed, mask);
    let (mut squares, mut weight) = (0.0, 0.0);
    let mut largest: Option<(f64, usize)> = None;
    for b in 0..BANDS {
        if let (Some(m), Some(o)) = (zm[b], zo[b]) {
            let e = m.mean - o.mean;
            squares += m.area_sr * e * e;
            weight += m.area_sr;
            if largest.is_none_or(|(l, _)| e.abs() > l.abs()) {
                largest = Some((e, b));
            }
        }
    }
    let (largest, largest_band) = largest?;
    let mean = |values: &[f64]| {
        let (mut sum, mut area) = (0.0, 0.0);
        for i in (0..grid.len()).filter(|&i| mask[i]) {
            let a = grid.area_sr(i as u32);
            sum += a * values[i];
            area += a;
        }
        sum / area
    };
    Some(Score {
        rms: (squares / weight).sqrt(),
        largest,
        largest_band,
        model_mean: mean(model),
        observed_mean: mean(observed),
    })
}

/// The annual mean of twelve monthly values per cell: the sum of the months
/// in month order, divided by 12 (as the Climate stage's annual fields).
pub fn annual_mean(months: &[Vec<f64>]) -> Vec<f64> {
    (0..months[0].len())
        .map(|i| {
            let mut sum = 0.0;
            for month in months {
                sum += month[i];
            }
            sum / months.len() as f64
        })
        .collect()
}

/// The top-of-atmosphere budget of each cell in each month (module
/// documentation, "The top-of-atmosphere budget"; ticket M4-68).
#[derive(Clone, Debug, PartialEq)]
pub struct Budget {
    /// The sunlight absorbed (W/m²), months January first, cells in index
    /// order.
    pub absorbed_w_m2: Vec<Vec<f64>>,
    /// The outgoing longwave radiation (W/m²), as `absorbed_w_m2`.
    pub outgoing_w_m2: Vec<Vec<f64>>,
}

/// The top-of-atmosphere budget of the climate whose monthly-mean
/// sea-level and reported surface temperatures are `sea_level_k` and
/// `surface_k` (K; at sea the sea surface's, the coupled state's
/// `sea_surface.temperature`), on the surface
/// `heights_m` (m, one per cell of `grid`, on the sea level 0 m: ocean where
/// at most 0 m) of the planet `params`, with the energy balance `balance`
/// (the coupled state's, [`ClimateParams::sea_surface_balance`]); module
/// documentation, "The top-of-atmosphere budget":
///
/// - absorbed `Q (1 − α)`, with `Q` the month's mean insolation
///   ([`monthly_insolation`]) and `α`
///   [`EnergyBalanceParams::albedo_with_ice_sheet`] at the month's
///   insolation-weighted cosine of the zenith angle
///   ([`monthly_zenith_cosine`]) and the column's surface temperature
///   `T − Γ z` (`z` the height of land, 0 at sea), with the cell's share of
///   an ice sheet, [`EnergyBalanceParams::ice_sheet_share`] of its warmest
///   month's `T − Γ z`, as the coupled loop sets it at its periodic state
///   (`EnergyBalance::ice_sheet_shares`);
/// - outgoing `A + B (T − r I − T₀)`, `T₀` = 273.15 K (Budyko 1969; North,
///   Cahalan & Coakley 1981, eq. 7: the energy balance's law) at the
///   surface the model reports, `I = (T − Γ z) − T_s` the surface inversion
///   of an ice sheet by which the reported surface `T_s` lies below the
///   column's (0 bit for bit where nothing is inverted, the expression of
///   the energy balance's `surface_temperature_k`; ticket M4-69) and `r`
///   its share within the law's range
///   ([`EnergyBalanceParams::ice_sheet_emission_share`] of `T`): the
///   energy balance's emission, whose inversion is that of each sub-step's
///   start, of the month's means.
///
/// # Panics
///
/// If `heights_m` or a month of `sea_level_k` or `surface_k` does not hold
/// one value per cell.
pub fn model_budget(
    params: &PlanetParams,
    balance: &EnergyBalanceParams,
    grid: &SphereGrid,
    heights_m: &[f64],
    (sea_level_k, surface_k): (&[Vec<f64>; MONTHS], &[Vec<f64>; MONTHS]),
) -> Budget {
    let n = grid.len();
    assert!(
        heights_m.len() == n
            && sea_level_k.iter().all(|t| t.len() == n)
            && surface_k.iter().all(|t| t.len() == n),
        "the top-of-atmosphere budget needs one height and one temperature per cell"
    );
    let p = balance;
    let insolation = monthly_insolation(params, grid);
    let zenith = monthly_zenith_cosine(params, grid);
    let ocean: Vec<bool> = heights_m.iter().map(|&h| h <= 0.0).collect();
    // The column's surface below its sea level, `Γ z` (K), with `z` the
    // height of land above the sea, 0 at sea, as the energy balance's.
    let lowering_k: Vec<f64> = heights_m
        .iter()
        .zip(&ocean)
        .map(|(&h, &o)| if o { 0.0 } else { p.lapse_rate_k_m * h })
        .collect();
    // The share of an ice sheet of each cell: that of its warmest month,
    // as `EnergyBalance::ice_sheet_shares` takes it.
    let shares: Vec<f64> = (0..n)
        .map(|i| {
            let mut warmest = sea_level_k[0][i];
            for month in &sea_level_k[1..] {
                if month[i] > warmest {
                    warmest = month[i];
                }
            }
            p.ice_sheet_share(ocean[i], warmest - lowering_k[i])
        })
        .collect();
    let (mut absorbed_w_m2, mut outgoing_w_m2) =
        (Vec::with_capacity(MONTHS), Vec::with_capacity(MONTHS));
    for k in 0..MONTHS {
        absorbed_w_m2.push(
            (0..n)
                .map(|i| {
                    // The column's surface, as the energy balance's albedo.
                    let column_k = sea_level_k[k][i] - lowering_k[i];
                    let albedo =
                        p.albedo_with_ice_sheet(ocean[i], zenith[k][i], column_k, shares[i]);
                    insolation[k][i] * (1.0 - albedo)
                })
                .collect(),
        );
        outgoing_w_m2.push(
            (0..n)
                .map(|i| {
                    let t = sea_level_k[k][i];
                    let inversion = (t - lowering_k[i]) - surface_k[k][i];
                    let within = EnergyBalanceParams::ice_sheet_emission_share(t);
                    p.olr_at_freezing_w_m2 + p.olr_slope_w_m2_k * (t - ZERO_CELSIUS_K)
                        - within * p.olr_slope_w_m2_k * inversion
                })
                .collect(),
        );
    }
    Budget {
        absorbed_w_m2,
        outgoing_w_m2,
    }
}

/// A period of the scores.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Period {
    /// The annual mean.
    Annual,
    /// January (month index 0).
    January,
    /// July (month index 6).
    July,
}

impl Period {
    /// The periods, in the order of the report.
    pub const ALL: [Period; 3] = [Period::Annual, Period::January, Period::July];

    /// The name in keys and file names.
    pub fn name(self) -> &'static str {
        match self {
            Period::Annual => "annual",
            Period::January => "january",
            Period::July => "july",
        }
    }

    /// The values of the period: the annual mean of `months`, or a month.
    fn of(self, months: &[Vec<f64>], annual: &[f64]) -> Vec<f64> {
        match self {
            Period::Annual => annual.to_vec(),
            Period::January => months[0].clone(),
            Period::July => months[6].clone(),
        }
    }
}

/// A quantity of the scores, with its unit in the report.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Quantity {
    /// Temperature, K.
    Temperature,
    /// Precipitation, m/s, reported in mm/day.
    Precipitation,
    /// The sunlight absorbed at the top of the atmosphere, W/m² (ticket
    /// M4-68).
    Absorbed,
    /// The outgoing longwave radiation at the top of the atmosphere, W/m².
    Outgoing,
    /// The outgoing longwave radiation less the absorbed sunlight, W/m²:
    /// the heat a column takes from the transport (and, in a month, from
    /// storage).
    Transport,
}

impl Quantity {
    /// The quantities of the top-of-atmosphere budget, in the order of the
    /// report.
    pub const BUDGET: [Quantity; 3] = [Quantity::Absorbed, Quantity::Outgoing, Quantity::Transport];

    /// The name in keys and file names.
    pub fn name(self) -> &'static str {
        match self {
            Quantity::Temperature => "temperature",
            Quantity::Precipitation => "precipitation",
            Quantity::Absorbed => "absorbed",
            Quantity::Outgoing => "outgoing",
            Quantity::Transport => "transport",
        }
    }

    /// The unit suffix of the report's keys.
    fn suffix(self) -> &'static str {
        match self {
            Quantity::Temperature => "k",
            Quantity::Precipitation => "mm_day",
            Quantity::Absorbed | Quantity::Outgoing | Quantity::Transport => "w_m2",
        }
    }

    /// The factor from SI to the report's unit.
    fn factor(self) -> f64 {
        match self {
            Quantity::Precipitation => MM_DAY_PER_M_S,
            Quantity::Temperature
            | Quantity::Absorbed
            | Quantity::Outgoing
            | Quantity::Transport => 1.0,
        }
    }
}

/// The model and the observation of a quantity at the cells: monthly
/// (January first) and annual.
struct Pair {
    model_months: Vec<Vec<f64>>,
    observed_months: Vec<Vec<f64>>,
    model_annual: Vec<f64>,
    observed_annual: Vec<f64>,
}

impl Pair {
    fn new(model_months: Vec<Vec<f64>>, observed_months: Vec<Vec<f64>>) -> Self {
        let model_annual = annual_mean(&model_months);
        let observed_annual = annual_mean(&observed_months);
        Self {
            model_months,
            observed_months,
            model_annual,
            observed_annual,
        }
    }

    fn model(&self, period: Period) -> Vec<f64> {
        period.of(&self.model_months, &self.model_annual)
    }

    fn observed(&self, period: Period) -> Vec<f64> {
        period.of(&self.observed_months, &self.observed_annual)
    }
}

/// Reads the `.kraster` file `name` of the data directory `dir`.
fn read_data(dir: &Path, name: &str) -> Result<Raster, String> {
    let path = dir.join(name);
    let bytes = std::fs::read(&path).map_err(|e| {
        format!(
            "{}: {e} (download and convert the data with tools/earth_data.py, \
             tools/README.md)",
            path.display()
        )
    })?;
    read_raster(bytes.as_slice()).map_err(|e| format!("{}: {e}", path.display()))
}

/// Checks that an observed raster has the unit `unit` and twelve layers.
fn check_monthly(raster: &Raster, name: &str, unit: &str) -> Result<(), String> {
    if raster.unit != unit || raster.layers.len() != MONTHS {
        return Err(format!(
            "{name} holds {} layers in `{}`, not {MONTHS} months in `{unit}`",
            raster.layers.len(),
            raster.unit
        ));
    }
    Ok(())
}

/// `kuniumi calibrate` (module documentation, "Steps").
pub fn run(args: &CalibrateArgs) -> Result<(), String> {
    let start = Instant::now();
    let params = PlanetParams::earth();
    let mut models = ClimateParams::for_planet(&params);
    let overrides = apply_overrides(&mut models, &args.overrides)?;
    let rasters = DATA_FILES
        .iter()
        .map(|name| read_data(&args.data, name))
        .collect::<Result<Vec<_>, _>>()?;
    let [
        land_fraction,
        land_height,
        ocean_height,
        temperature,
        precipitation,
        toa_absorbed,
        toa_outgoing,
    ] = <[Raster; 7]>::try_from(rasters).expect("seven files");
    check_monthly(&temperature, TEMPERATURE_FILE, "K")?;
    check_monthly(&precipitation, PRECIPITATION_FILE, "m/s")?;
    check_monthly(&toa_absorbed, TOA_ABSORBED_FILE, FLUX_UNIT)?;
    check_monthly(&toa_outgoing, TOA_OUTGOING_FILE, FLUX_UNIT)?;

    let settings = Settings {
        cells: args.cells,
        ..Settings::default()
    };
    settings.validate().map_err(|e| e.to_string())?;
    let grid = kuniumi_sim::stages::grid::run(&settings, args.seed)
        .map_err(|e| format!("cannot build the grid: {e}"))?;
    eprintln!("[grid] {} cells", grid.len());
    let relief = earth_relief(&grid, &land_fraction, &land_height, &ocean_height)?;
    drop((land_fraction, land_height, ocean_height));
    eprintln!(
        "[relief] land {:.4} of the cells",
        land_share(&grid, &relief.heights_m)
    );

    for (key, value) in &overrides {
        eprintln!("[set] {key} = {value}");
    }
    let mut last = String::new();
    let climate =
        climate::climate_with(&params, &models, &grid, &relief.heights_m, 0.0, &mut |p| {
            let line = format!("[climate] {:.0}%", p * 100.0);
            if line != last {
                eprintln!("{line}");
                last = line;
            }
        });
    eprintln!("[climate] 100%");
    let warnings = climate.warnings();
    for warning in &warnings {
        eprintln!("warning: climate: {warning}");
    }

    let temperature = Pair::new(
        climate.sea_surface.temperature.surface_k.to_vec(),
        (0..MONTHS).map(|m| temperature.on_grid(m, &grid)).collect(),
    );
    let precipitation_means = precipitation.area_means(&grid, PRECIPITATION_SUBDIVISIONS);
    let precipitation_fallback_cells = precipitation_means.fallback_cells;
    let precipitation = Pair::new(
        climate.moisture.precipitation_m_s.to_vec(),
        precipitation_means.layers,
    );
    let budget = model_budget(
        &params,
        &models.sea_surface_balance,
        &grid,
        &relief.heights_m,
        (
            &climate.sea_surface.temperature.sea_level_k,
            &climate.sea_surface.temperature.surface_k,
        ),
    );
    let on_grid = |raster: &Raster| -> Vec<Vec<f64>> {
        (0..MONTHS).map(|m| raster.on_grid(m, &grid)).collect()
    };
    let (observed_absorbed, observed_outgoing) = (on_grid(&toa_absorbed), on_grid(&toa_outgoing));
    let transport = Pair::new(
        difference(&budget.outgoing_w_m2, &budget.absorbed_w_m2),
        difference(&observed_outgoing, &observed_absorbed),
    );
    let absorbed = Pair::new(budget.absorbed_w_m2, observed_absorbed);
    let outgoing = Pair::new(budget.outgoing_w_m2, observed_outgoing);
    let run_time_s = start.elapsed().as_secs_f64();

    let out = &args.out;
    std::fs::create_dir_all(out).map_err(|e| format!("{}: {e}", out.display()))?;
    let report = Report {
        args,
        grid: &grid,
        relief: &relief,
        climate: &climate,
        warnings: &warnings,
        temperature: &temperature,
        precipitation: &precipitation,
        absorbed: &absorbed,
        outgoing: &outgoing,
        transport: &transport,
        overrides: &overrides,
        precipitation_fallback_cells,
        run_time_s,
    };
    let path = out.join(REPORT_FILE);
    std::fs::write(&path, write_report(&report)).map_err(|e| format!("{}: {e}", path.display()))?;
    println!("wrote {}", path.display());
    write_images(&report)
}

/// `a − b`, month by month and cell by cell.
fn difference(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    a.iter()
        .zip(b)
        .map(|(a, b)| a.iter().zip(b).map(|(x, y)| x - y).collect())
        .collect()
}

/// The land share of the cells' area: cells above the sea level 0 m.
fn land_share(grid: &SphereGrid, heights_m: &[f64]) -> f64 {
    let (mut land, mut total) = (0.0, 0.0);
    for (i, &h) in heights_m.iter().enumerate() {
        let a = grid.area_sr(i as u32);
        total += a;
        if h > 0.0 {
            land += a;
        }
    }
    land / total
}

/// What the report and the images are made of.
struct Report<'a> {
    args: &'a CalibrateArgs,
    grid: &'a SphereGrid,
    relief: &'a Relief,
    climate: &'a Climate,
    warnings: &'a [String],
    temperature: &'a Pair,
    precipitation: &'a Pair,
    absorbed: &'a Pair,
    outgoing: &'a Pair,
    transport: &'a Pair,
    overrides: &'a [(String, f64)],
    precipitation_fallback_cells: u32,
    run_time_s: f64,
}

impl Report<'_> {
    fn pair(&self, quantity: Quantity) -> &Pair {
        match quantity {
            Quantity::Temperature => self.temperature,
            Quantity::Precipitation => self.precipitation,
            Quantity::Absorbed => self.absorbed,
            Quantity::Outgoing => self.outgoing,
            Quantity::Transport => self.transport,
        }
    }

    /// The land mask: cells above the sea level 0 m.
    fn land(&self) -> Vec<bool> {
        self.relief.heights_m.iter().map(|&h| h > 0.0).collect()
    }

    fn bands(&self) -> Vec<usize> {
        self.grid
            .positions()
            .iter()
            .map(|&p| band_of(coords::lat_lon(p).0))
            .collect()
    }
}

/// The text of `report.txt`: `key = value` lines with `#` comments, as
/// `metrics.txt`.
fn write_report(report: &Report<'_>) -> String {
    let Report {
        args,
        grid,
        relief,
        climate,
        warnings,
        run_time_s,
        ..
    } = *report;
    let mut t = String::new();
    let _ = writeln!(
        t,
        "# kuniumi Earth calibration (ticket M4-08): the climate model on Earth's\n\
         # relief (ETOPO 2022), scored against observed climate (NCEP/NCAR\n\
         # Reanalysis 1 2 m air temperature and GPCP v2.3 precipitation,\n\
         # 1991-2020 monthly climatologies; docs/decisions.md, D-16), with the\n\
         # top-of-atmosphere budget beside the reanalysis's (ticket M4-68)."
    );
    let _ = writeln!(t, "generator_version = {GENERATOR_VERSION}");
    let _ = writeln!(t, "cells = {}", grid.len());
    let _ = writeln!(t, "seed = {}", args.seed);
    let _ = writeln!(t, "data = {}", args.data.display());
    let _ = writeln!(t, "run_time_s = {run_time_s:.1}");
    let _ = writeln!(
        t,
        "\n# The parameters of the climate's models overridden with --set (SI)."
    );
    let _ = writeln!(t, "overrides = {}", report.overrides.len());
    for (key, value) in report.overrides {
        let _ = writeln!(t, "set = {key} = {value}");
    }

    let _ = writeln!(
        t,
        "\n# Relief: each 0.1 degree pixel to the cell nearest its centre; a cell is\n\
         # land where land covers more than half of it (Earth: about 0.29 of the\n\
         # surface is land). land_fraction_pixels is the land area of the pixels;\n\
         # coast_cells hold both land and sea; fallback_cells took the pixel under\n\
         # their centre, as did precipitation_fallback_cells for the observed\n\
         # precipitation (the area mean of its boxes over each cell)."
    );
    let land = report.land();
    let _ = writeln!(
        t,
        "land_fraction_cells = {:.6}",
        land_share(grid, &relief.heights_m)
    );
    let _ = writeln!(
        t,
        "land_fraction_pixels = {:.6}",
        relief.land_area_sr / relief.area_sr
    );
    let coast = relief
        .land_fraction
        .iter()
        .filter(|&&f| f > 0.0 && f < 1.0)
        .count();
    let _ = writeln!(t, "coast_cells = {coast}");
    let _ = writeln!(t, "fallback_cells = {}", relief.fallback_cells);
    let _ = writeln!(
        t,
        "precipitation_fallback_cells = {}",
        report.precipitation_fallback_cells
    );
    let (highest, lowest) = relief
        .heights_m
        .iter()
        .fold((f64::NEG_INFINITY, f64::INFINITY), |(hi, lo), &h| {
            (if h > hi { h } else { hi }, if h < lo { h } else { lo })
        });
    let _ = writeln!(t, "highest_m = {highest:.1}");
    let _ = writeln!(t, "lowest_m = {lowest:.1}");

    let _ = writeln!(
        t,
        "\n# Climate: years to the periodic state of each model, and whether it\n\
         # was reached; the warnings follow, one per line."
    );
    let eb = &climate.energy_balance;
    let ss = &climate.sea_surface.temperature;
    let _ = writeln!(t, "energy_balance_years = {}", eb.years);
    let _ = writeln!(t, "energy_balance_converged = {}", yes_no(eb.converged));
    let _ = writeln!(t, "coupled_years = {}", ss.years);
    let _ = writeln!(t, "coupled_converged = {}", yes_no(ss.converged));
    let _ = writeln!(t, "moisture_years = {}", climate.moisture.years);
    let _ = writeln!(
        t,
        "moisture_converged = {}",
        yes_no(climate.moisture.converged)
    );
    let _ = writeln!(t, "warnings = {}", warnings.len());
    for w in warnings {
        let _ = writeln!(t, "warning = {w}");
    }

    let _ = writeln!(
        t,
        "\n# Scores (src/calibrate.rs, \"Scores\"): zonal means in 36 bands of 5\n\
         # degrees, area-weighted; rms is the root mean square of the zonal-mean\n\
         # errors (model minus observation) weighted by the bands' areas, largest\n\
         # the largest error by magnitude at the band centred on largest_band_deg,\n\
         # and model_mean and observed_mean the area-weighted means. `all` is every\n\
         # cell, `land` the cells above 0 m. The model's temperature is the sea\n\
         # surface over the ocean and the air at the cell's height over land; the\n\
         # observation the air at 2 m over the reanalysis orography, bilinear at\n\
         # the cell's centre. The observed precipitation is the area mean of\n\
         # GPCP's 2.5 degree boxes over each cell."
    );
    let bands = report.bands();
    let all = vec![true; grid.len()];
    for quantity in [Quantity::Temperature, Quantity::Precipitation] {
        write_scores(&mut t, report, quantity, &bands, &all, &land);
    }

    let zone = |values: &[f64]| zonal_means(grid, &bands, values, &all);
    for period in Period::ALL {
        if period == Period::Annual {
            let _ = writeln!(
                t,
                "\n# Annual zonal means over all cells, from the south: the band's centre\n\
                 # (degrees), the temperature of the model and the observation (K), the\n\
                 # precipitation of the model and the observation (mm/day)."
            );
        } else {
            let _ = writeln!(
                t,
                "\n# The zonal means of {} (ticket M4-62), as the annual ones above.",
                if period == Period::January {
                    "January"
                } else {
                    "July"
                }
            );
        }
        let key = match period {
            Period::Annual => "zonal".to_owned(),
            _ => format!("zonal_{}", period.name()),
        };
        let (tm, to) = (
            zone(&report.temperature.model(period)),
            zone(&report.temperature.observed(period)),
        );
        let (pm, po) = (
            zone(&report.precipitation.model(period)),
            zone(&report.precipitation.observed(period)),
        );
        for b in 0..BANDS {
            let _ = writeln!(
                t,
                "{key} = {:.1} {} {} {} {}",
                band_centre_deg(b),
                zonal_cell(tm[b], 1.0),
                zonal_cell(to[b], 1.0),
                zonal_cell(pm[b], MM_DAY_PER_M_S),
                zonal_cell(po[b], MM_DAY_PER_M_S)
            );
        }
    }

    let _ = writeln!(
        t,
        "\n# The top-of-atmosphere budget (ticket M4-68; src/calibrate.rs, \"The\n\
         # top-of-atmosphere budget\"), W/m2: `absorbed` the sunlight absorbed (ASR),\n\
         # `outgoing` the outgoing longwave radiation (OLR) and `transport` their\n\
         # difference OLR - ASR, the heat a column takes from the transport (in a\n\
         # month with what it gives up from storage; its global annual mean is 0 in\n\
         # a periodic state, so the model's absorbed and outgoing global means show\n\
         # how closely its budget is diagnosed). Scores as above. The model: Q (1 -\n\
         # albedo) and A + B (T - r I - 273.15 K) of the coupled state's monthly\n\
         # means, I the surface inversion of an ice sheet below its column and r its\n\
         # share, 1 from a column of 240 K at sea level, 0 at 230 K (ticket M4-69). The\n\
         # observation: the NCEP/NCAR Reanalysis 1 at its nominal top of the\n\
         # atmosphere (docs/decisions.md, D-16), bilinear at the cell's centre; it\n\
         # is the reanalysis model's own radiation, whose planet reflects too much\n\
         # (globally it absorbs about 225 and emits 238 W/m2, a planetary albedo of\n\
         # 0.34 where Earth's is about 0.29), so its absorbed sunlight is low\n\
         # wherever the sun shines: compare the zonal shape and the outgoing\n\
         # longwave radiation. Its insolation, 341.9 W/m2 globally, exceeds the\n\
         # model's 340.3 (a solar constant of 1,367.6 W/m2 against 1,361): about\n\
         # 1 W/m2 of the absorbed sunlight."
    );
    for quantity in Quantity::BUDGET {
        write_scores(&mut t, report, quantity, &bands, &all, &land);
    }
    for period in Period::ALL {
        if period == Period::Annual {
            let _ = writeln!(
                t,
                "\n# Annual zonal means of the budget over all cells, from the south: the\n\
                 # band's centre (degrees); the absorbed sunlight of the model and the\n\
                 # observation, the outgoing longwave radiation of the model and the\n\
                 # observation, and their difference (OLR - ASR) of the model and the\n\
                 # observation (W/m2)."
            );
        } else {
            let _ = writeln!(
                t,
                "\n# The budget's zonal means of {}, as the annual ones above.",
                if period == Period::January {
                    "January"
                } else {
                    "July"
                }
            );
        }
        let key = match period {
            Period::Annual => "budget_zonal".to_owned(),
            _ => format!("budget_zonal_{}", period.name()),
        };
        let means: Vec<[Option<ZonalMean>; BANDS]> = Quantity::BUDGET
            .iter()
            .flat_map(|&q| {
                let pair = report.pair(q);
                [zone(&pair.model(period)), zone(&pair.observed(period))]
            })
            .collect();
        for b in 0..BANDS {
            let _ = write!(t, "{key} = {:.1}", band_centre_deg(b));
            for m in &means {
                let _ = write!(t, " {}", zonal_cell(m[b], 1.0));
            }
            t.push('\n');
        }
    }

    let _ = writeln!(
        t,
        "\n# Images. Maps: equirectangular, {MAP_WIDTH_PX} x {} pixels, longitude -180\n\
         # to 180 degrees, north up. relief.png: elevation colours, blue below 0 m.\n\
         # Annual temperature: viridis from {} to {} K for model and observation,\n\
         # the difference blue-white-red over +-{} K. Annual precipitation:\n\
         # viridis on a square-root scale from {} to {} mm/day, the difference\n\
         # over +-{} mm/day.\n\
         # Charts: {CHART_WIDTH_PX} x {CHART_HEIGHT_PX} pixels, latitude -90 to 90 degrees\n\
         # (grid every 30); temperature {} to {} K (every {} K), precipitation {}\n\
         # to {} mm/day (every {} mm/day). Model red, observation black, over all\n\
         # cells; model light red and observation grey over land. The budget\n\
         # (zonal_budget_*): {} to {} W/m2 (every {} W/m2), over all cells; the\n\
         # absorbed sunlight of the model red and of the observation black, the\n\
         # outgoing longwave radiation of the model light red and of the\n\
         # observation grey.",
        MAP_WIDTH_PX / 2,
        TEMPERATURE_MAP_K.0,
        TEMPERATURE_MAP_K.1,
        TEMPERATURE_DIFFERENCE_K,
        PRECIPITATION_MAP_MM_DAY.0,
        PRECIPITATION_MAP_MM_DAY.1,
        PRECIPITATION_DIFFERENCE_MM_DAY,
        TEMPERATURE_AXES.y_min,
        TEMPERATURE_AXES.y_max,
        TEMPERATURE_AXES.y_step,
        PRECIPITATION_AXES.y_min,
        PRECIPITATION_AXES.y_max,
        PRECIPITATION_AXES.y_step,
        BUDGET_AXES.y_min,
        BUDGET_AXES.y_max,
        BUDGET_AXES.y_step,
    );
    for name in IMAGE_FILES {
        let _ = writeln!(t, "image = {name}");
    }
    t
}

/// The score lines of `quantity` (module documentation, "Scores"): each
/// period over all cells (`all`) and over land (`land`).
fn write_scores(
    t: &mut String,
    report: &Report<'_>,
    quantity: Quantity,
    bands: &[usize],
    all: &[bool],
    land: &[bool],
) {
    let grid = report.grid;
    let pair = report.pair(quantity);
    let (k, unit) = (quantity.factor(), quantity.suffix());
    for period in Period::ALL {
        let (model, observed) = (pair.model(period), pair.observed(period));
        for (domain, mask) in [("all", all), ("land", land)] {
            let key = format!("{}_{}_{domain}", quantity.name(), period.name());
            match score(grid, bands, &model, &observed, mask) {
                Some(s) => {
                    let _ = writeln!(t, "{key}_rms_{unit} = {:.3}", k * s.rms);
                    let _ = writeln!(t, "{key}_largest_{unit} = {:.3}", k * s.largest);
                    let _ = writeln!(
                        t,
                        "{key}_largest_band_deg = {:.1}",
                        band_centre_deg(s.largest_band)
                    );
                    let _ = writeln!(t, "{key}_model_mean_{unit} = {:.3}", k * s.model_mean);
                    let _ = writeln!(t, "{key}_observed_mean_{unit} = {:.3}", k * s.observed_mean);
                }
                None => {
                    let _ = writeln!(t, "{key} = none");
                }
            }
        }
    }
}

/// A zonal mean in the report: `k` times the mean to three decimals, or
/// `none`.
fn zonal_cell(z: Option<ZonalMean>, k: f64) -> String {
    match z {
        Some(z) => format!("{:.3}", k * z.mean),
        None => "none".into(),
    }
}

fn yes_no(b: bool) -> &'static str {
    if b { "yes" } else { "no" }
}

/// Writes the images of [`IMAGE_FILES`] into the output directory.
fn write_images(report: &Report<'_>) -> Result<(), String> {
    let out = &report.args.out;
    let grid = report.grid;
    let (w, h) = (MAP_WIDTH_PX, MAP_WIDTH_PX / 2);
    let map = |values: &[f64], colormap: Colormap, range: Range| -> Vec<Rgb8> {
        render::equirect(grid, values, colormap, range, MAP_WIDTH_PX)
    };
    write_png(
        &out.join(IMAGE_FILES[0]),
        w,
        h,
        &map(
            &report.relief.heights_m,
            Colormap::Elevation { sea_level: 0.0 },
            Range::Auto,
        ),
    )?;
    let mut next = 1;
    for (quantity, (lo, hi), half, colormap) in [
        (
            Quantity::Temperature,
            TEMPERATURE_MAP_K,
            TEMPERATURE_DIFFERENCE_K,
            Colormap::Viridis,
        ),
        (
            Quantity::Precipitation,
            PRECIPITATION_MAP_MM_DAY,
            PRECIPITATION_DIFFERENCE_MM_DAY,
            Colormap::ViridisSqrt,
        ),
    ] {
        let pair = report.pair(quantity);
        let k = quantity.factor();
        let scaled = |v: &[f64]| v.iter().map(|x| k * x).collect::<Vec<_>>();
        let (model, observed) = (scaled(&pair.model_annual), scaled(&pair.observed_annual));
        let difference: Vec<f64> = model.iter().zip(&observed).map(|(m, o)| m - o).collect();
        let range = Range::Fixed { min: lo, max: hi };
        for (values, colormap, range) in [
            (&model, colormap, range),
            (&observed, colormap, range),
            (
                &difference,
                Colormap::Diverging { centre: 0.0 },
                Range::Fixed {
                    min: -half,
                    max: half,
                },
            ),
        ] {
            write_png(
                &out.join(IMAGE_FILES[next]),
                w,
                h,
                &map(values, colormap, range),
            )?;
            next += 1;
        }
    }

    let bands = report.bands();
    let all = vec![true; grid.len()];
    let land = report.land();
    for (quantity, axes) in [
        (Quantity::Temperature, TEMPERATURE_AXES),
        (Quantity::Precipitation, PRECIPITATION_AXES),
    ] {
        let pair = report.pair(quantity);
        let k = quantity.factor();
        for period in Period::ALL {
            let name = format!("zonal_{}_{}.png", quantity.name(), period.name());
            write_chart(
                &out.join(&name),
                &axes,
                &[
                    (
                        zonal_means(grid, &bands, &pair.model(period), &land),
                        k,
                        MODEL_LAND_COLOUR,
                    ),
                    (
                        zonal_means(grid, &bands, &pair.observed(period), &land),
                        k,
                        OBSERVED_LAND_COLOUR,
                    ),
                    (
                        zonal_means(grid, &bands, &pair.model(period), &all),
                        k,
                        MODEL_COLOUR,
                    ),
                    (
                        zonal_means(grid, &bands, &pair.observed(period), &all),
                        k,
                        OBSERVED_COLOUR,
                    ),
                ],
            )?;
        }
    }
    // The top-of-atmosphere budget (ticket M4-68), over all cells: the
    // outgoing longwave radiation first, then the absorbed sunlight.
    for period in Period::ALL {
        let zone = |pair: &Pair, model: bool| {
            let values = if model {
                pair.model(period)
            } else {
                pair.observed(period)
            };
            zonal_means(grid, &bands, &values, &all)
        };
        let name = format!("zonal_budget_{}.png", period.name());
        write_chart(
            &out.join(&name),
            &BUDGET_AXES,
            &[
                (zone(report.outgoing, true), 1.0, MODEL_LAND_COLOUR),
                (zone(report.outgoing, false), 1.0, OBSERVED_LAND_COLOUR),
                (zone(report.absorbed, true), 1.0, MODEL_COLOUR),
                (zone(report.absorbed, false), 1.0, OBSERVED_COLOUR),
            ],
        )?;
    }
    Ok(())
}

/// Writes a chart of zonal means to `path` (one of [`IMAGE_FILES`]): each
/// series `(zonal means, factor, colour)` as the lines of its runs of bands
/// ([`runs`]), drawn in order.
fn write_chart(
    path: &Path,
    axes: &LineAxes,
    series: &[([Option<ZonalMean>; BANDS], f64, Rgb8)],
) -> Result<(), String> {
    debug_assert!(
        path.file_name()
            .and_then(|f| f.to_str())
            .is_some_and(|f| IMAGE_FILES.contains(&f))
    );
    let points: Vec<(Vec<(f64, f64)>, Rgb8)> = series
        .iter()
        .flat_map(|(zonal, k, colour)| runs(zonal, *k).into_iter().map(move |r| (r, *colour)))
        .collect();
    let lines: Vec<Line<'_>> = points
        .iter()
        .map(|(points, colour)| Line {
            points,
            colour: *colour,
        })
        .collect();
    let pixels = chart::lines(CHART_WIDTH_PX, CHART_HEIGHT_PX, axes, &lines);
    write_png(path, CHART_WIDTH_PX, CHART_HEIGHT_PX, &pixels)
}

/// The runs of consecutive bands that have a zonal mean, as points
/// `(band centre in degrees, k · mean)`.
fn runs(zonal: &[Option<ZonalMean>; BANDS], k: f64) -> Vec<Vec<(f64, f64)>> {
    let mut runs = Vec::new();
    let mut current = Vec::new();
    for (b, z) in zonal.iter().enumerate() {
        match z {
            Some(z) => current.push((band_centre_deg(b), k * z.mean)),
            None => {
                if !current.is_empty() {
                    runs.push(std::mem::take(&mut current));
                }
            }
        }
    }
    if !current.is_empty() {
        runs.push(current);
    }
    runs
}

/// Encodes `pixels` as a PNG and writes it to `path`.
fn write_png(path: &Path, width: u32, height: u32, pixels: &[Rgb8]) -> Result<(), String> {
    std::fs::write(path, png::encode_rgb8(width, height, pixels))
        .map_err(|e| format!("{}: {e}", path.display()))?;
    println!("wrote {} ({width}x{height})", path.display());
    Ok(())
}

#[cfg(test)]
mod tests;

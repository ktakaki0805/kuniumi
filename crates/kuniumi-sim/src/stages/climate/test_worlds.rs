//! The Earth runs shared by the climate tests (tickets M4-02 to M4-06 and
//! M4-17): the Earth-parameter world of seed 1 through the Crust stage, the
//! periodic state of its energy balance, the periodic state of its sea
//! surface with currents and upwelling, and the coupled state of its sea
//! surface, winds and currents, each computed once per test process, so
//! that the tests of the energy balance, the circulation, the sea surface,
//! the coupling, the moisture and the stage use the same runs. On 40,000
//! cells, the world of the calibration of ticket M4-02, in release builds
//! (about 10 s for the energy balance, 11 s more for the sea surface, 7
//! years each, ticket M4-15; about 40 s for the coupled state, 12 years,
//! ticket M4-17); on 10,000 cells in debug builds, where the world differs.
//! The sea surface and the coupled state are those of the Climate stage,
//! with the mixed layer of ticket M4-12 since ticket M4-37 and the Ekman
//! overturning of ticket M4-36 since ticket M4-49 (the coupled state on
//! 40,000 cells about 230 s, 28 years); the sea surface with the single
//! layer of tickets M4-05 to M4-34 is shared too, for the tests of its
//! machinery and the comparisons, and so are the sea surface and the coupled
//! loop without the overturning ([`coastal`]) and the coupled loop with the
//! equatorial easterly and the thermocline of ticket M4-41 ([`warm_pool`]),
//! with the helpers that find the large ocean along the equator.

use std::sync::OnceLock;

use kuniumi_sphere::{SphereGrid, coords};
use kuniumi_world::{PlanetParams, Settings, World};

use super::circulation::{CirculationParams, monthly_circulation};
use super::coupling::{
    Control, Coupled, RELAXATION, coupled_run, coupled_run_with, coupled_sea_surface,
};
use super::energy_balance::{
    EnergyBalance, EnergyBalanceParams, MAX_YEARS, PERIODIC_TOLERANCE_K, Temperature,
};
use super::insolation::{MONTHS, monthly_insolation, monthly_zenith_cosine};
use super::ocean::{OceanParams, monthly_wind_stress, ocean_currents};
use super::sea_surface::{SeaSurfaceModel, SeaSurfaceParams};
use crate::stages::crust::SURFACE_HEIGHT;

/// A world and the periodic state of its energy balance.
pub(crate) struct Run {
    /// The world through the Crust stage.
    pub(crate) world: World,
    /// Its energy balance with Earth's parameters.
    pub(crate) model: EnergyBalance,
    /// The periodic state of `model`.
    pub(crate) temperature: Temperature,
}

/// The Earth-parameter world of seed 1 on `cells` cells through the Crust
/// stage, and its periodic state with Earth's parameters.
pub(crate) fn earth_run(cells: u32) -> Run {
    let params = PlanetParams::earth();
    let settings = Settings {
        cells,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 1).expect("a partial world");
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let model = EnergyBalance::new(
        &EnergyBalanceParams::earth(),
        &world.grid,
        heights,
        world.sea_level_m,
        params.orbital_period_s,
        &monthly_zenith_cosine(&params, &world.grid),
    );
    let temperature = model.periodic_state(&monthly_insolation(&params, &world.grid));
    Run {
        world,
        model,
        temperature,
    }
}

/// The run on 10,000 cells, once.
pub(crate) fn earth_10k() -> &'static Run {
    static RUN: OnceLock<Run> = OnceLock::new();
    RUN.get_or_init(|| earth_run(10_000))
}

/// The run of the criteria: 40,000 cells in release builds, the 10,000
/// cells of [`earth_10k`] in debug builds.
pub(crate) fn earth_reference() -> &'static Run {
    static RUN: OnceLock<Run> = OnceLock::new();
    if cfg!(debug_assertions) {
        earth_10k()
    } else {
        RUN.get_or_init(|| earth_run(40_000))
    }
}

/// Earth's sea surface on a run of this module (ticket M4-05): the model
/// and its periodic state.
pub(crate) struct EarthSea {
    /// The energy balance with currents and upwelling.
    pub(crate) model: SeaSurfaceModel,
    /// Its periodic state.
    pub(crate) temperature: Temperature,
}

/// The sea surface of a planet as
/// [`super::sea_surface::monthly_sea_surface_temperature`] builds it,
/// before its periodic state: its energy balance with currents, the
/// currents of the circulation of `temperature`, and the monthly upwelling,
/// with the mixed layer and the Ekman overturning of
/// [`SeaSurfaceParams::earth`].
pub(crate) fn sea_model(
    params: &PlanetParams,
    grid: &SphereGrid,
    heights: &[f64],
    sea_level: f64,
    temperature: &Temperature,
) -> SeaSurfaceModel {
    sea_model_with(
        params,
        grid,
        (heights, sea_level),
        temperature,
        &SeaSurfaceParams::earth(),
    )
}

/// [`sea_model`] with the sea surface's parameters `sea` (the single layer
/// of tickets M4-05 to M4-34, [`SeaSurfaceParams::single_layer`], or the
/// model without the overturning, [`coastal`]).
pub(crate) fn sea_model_with(
    params: &PlanetParams,
    grid: &SphereGrid,
    (heights, sea_level): (&[f64], f64),
    temperature: &Temperature,
    sea: &SeaSurfaceParams,
) -> SeaSurfaceModel {
    let balance = SeaSurfaceParams::energy_balance(params);
    sea_model_of(
        params,
        grid,
        (heights, sea_level),
        temperature,
        (sea, &balance),
    )
}

/// [`sea_model_with`] with the energy balance's parameters `balance` in
/// place of [`SeaSurfaceParams::energy_balance`] of the planet.
pub(crate) fn sea_model_of(
    params: &PlanetParams,
    grid: &SphereGrid,
    (heights, sea_level): (&[f64], f64),
    temperature: &Temperature,
    (sea, balance): (&SeaSurfaceParams, &EnergyBalanceParams),
) -> SeaSurfaceModel {
    let circulation = monthly_circulation(params, grid, temperature);
    let currents = ocean_currents(params, grid, heights, sea_level, &circulation, temperature);
    let balance = EnergyBalance::new(
        balance,
        grid,
        heights,
        sea_level,
        params.orbital_period_s,
        &monthly_zenith_cosine(params, grid),
    );
    let ocean_params = OceanParams::for_planet(params);
    let stress = monthly_wind_stress(&ocean_params, &circulation, &temperature.sea_level_k);
    SeaSurfaceModel::from_stress(
        balance,
        sea,
        &ocean_params,
        grid,
        &currents.transport_m3_s,
        &stress,
    )
}

/// [`sea_model_with`] with the deep water at `deep_water_k` (K;
/// [`SeaSurfaceModel::from_stress_with_deep_water`], ticket M4-44).
pub(crate) fn sea_model_deep(
    params: &PlanetParams,
    grid: &SphereGrid,
    (heights, sea_level): (&[f64], f64),
    temperature: &Temperature,
    sea: &SeaSurfaceParams,
    deep_water_k: f64,
) -> SeaSurfaceModel {
    let circulation = monthly_circulation(params, grid, temperature);
    let currents = ocean_currents(params, grid, heights, sea_level, &circulation, temperature);
    let balance = EnergyBalance::new(
        &SeaSurfaceParams::energy_balance(params),
        grid,
        heights,
        sea_level,
        params.orbital_period_s,
        &monthly_zenith_cosine(params, grid),
    );
    let ocean_params = OceanParams::for_planet(params);
    let stress = monthly_wind_stress(&ocean_params, &circulation, &temperature.sea_level_k);
    SeaSurfaceModel::from_stress_with_deep_water(
        balance,
        sea,
        &ocean_params,
        grid,
        &currents.transport_m3_s,
        &stress,
        deep_water_k,
    )
}

/// The sea surface with the parameters `sea` of the run `run` with Earth's
/// parameters.
fn earth_sea(run: &Run, sea: &SeaSurfaceParams) -> EarthSea {
    let params = PlanetParams::earth();
    let grid = &run.world.grid;
    let heights = &run.world.field(SURFACE_HEIGHT).expect("heights").values;
    let model = sea_model_with(
        &params,
        grid,
        (heights, run.world.sea_level_m),
        &run.temperature,
        sea,
    );
    let temperature = model.periodic_state(&monthly_insolation(&params, grid));
    EarthSea { model, temperature }
}

/// The sea surface of the 10,000-cell run (the Climate stage's, with the
/// mixed layer and the overturning), once.
pub(crate) fn earth_sea_10k() -> &'static EarthSea {
    static SEA: OnceLock<EarthSea> = OnceLock::new();
    SEA.get_or_init(|| earth_sea(earth_10k(), &SeaSurfaceParams::earth()))
}

/// The sea surface of the run of the criteria: 40,000 cells in release
/// builds, the 10,000 cells of [`earth_sea_10k`] in debug builds.
pub(crate) fn earth_sea_reference() -> &'static EarthSea {
    static SEA: OnceLock<EarthSea> = OnceLock::new();
    if cfg!(debug_assertions) {
        earth_sea_10k()
    } else {
        SEA.get_or_init(|| earth_sea(earth_reference(), &SeaSurfaceParams::earth()))
    }
}

/// The sea surface of the 10,000-cell run with the single layer
/// ([`SeaSurfaceParams::single_layer`]), once.
pub(crate) fn earth_single_sea_10k() -> &'static EarthSea {
    static SEA: OnceLock<EarthSea> = OnceLock::new();
    SEA.get_or_init(|| earth_sea(earth_10k(), &SeaSurfaceParams::single_layer()))
}

/// The sea surface with the single layer of the run of the criteria:
/// 40,000 cells in release builds, the 10,000 cells of
/// [`earth_single_sea_10k`] in debug builds.
pub(crate) fn earth_single_sea_reference() -> &'static EarthSea {
    static SEA: OnceLock<EarthSea> = OnceLock::new();
    if cfg!(debug_assertions) {
        earth_single_sea_10k()
    } else {
        SEA.get_or_init(|| earth_sea(earth_reference(), &SeaSurfaceParams::single_layer()))
    }
}

/// The coupled state of the sea surface, the winds and the currents of the
/// run `run` with Earth's parameters (ticket M4-17): the Climate stage's,
/// with the mixed layer since ticket M4-37 and the Ekman overturning since
/// ticket M4-49.
fn earth_coupled(run: &Run) -> Coupled {
    let heights = &run.world.field(SURFACE_HEIGHT).expect("heights").values;
    coupled_sea_surface(
        &PlanetParams::earth(),
        &run.world.grid,
        heights,
        run.world.sea_level_m,
        &run.temperature,
    )
}

/// The coupled state of the 10,000-cell run, once.
pub(crate) fn earth_coupled_10k() -> &'static Coupled {
    static COUPLED: OnceLock<Coupled> = OnceLock::new();
    COUPLED.get_or_init(|| earth_coupled(earth_10k()))
}

/// The coupled state of the run of the criteria: 40,000 cells in release
/// builds, the 10,000 cells of [`earth_coupled_10k`] in debug builds.
pub(crate) fn earth_coupled_reference() -> &'static Coupled {
    static COUPLED: OnceLock<Coupled> = OnceLock::new();
    if cfg!(debug_assertions) {
        earth_coupled_10k()
    } else {
        COUPLED.get_or_init(|| earth_coupled(earth_reference()))
    }
}

/// The sea surface's parameters of the Climate stage without the Ekman
/// overturning: [`SeaSurfaceParams::earth`] with the coastal upwelling of
/// ticket M4-05, the stage's sea surface of tickets M4-37 to M4-48 (ticket
/// M4-49), for the comparisons with the model without the overturning and
/// the tests of the machinery of [`SeaSurfaceModel::new`].
pub(crate) fn coastal() -> SeaSurfaceParams {
    SeaSurfaceParams {
        ekman_overturning: false,
        ..SeaSurfaceParams::earth()
    }
}

/// The sea surface of the 10,000-cell run without the overturning
/// ([`coastal`], the winds and currents of the energy balance alone), once.
pub(crate) fn earth_coastal_sea_10k() -> &'static EarthSea {
    static SEA: OnceLock<EarthSea> = OnceLock::new();
    SEA.get_or_init(|| earth_sea(earth_10k(), &coastal()))
}

/// The sea surface without the overturning of the run of the criteria:
/// 40,000 cells in release builds, the 10,000 cells of
/// [`earth_coastal_sea_10k`] in debug builds.
pub(crate) fn earth_coastal_sea_reference() -> &'static EarthSea {
    static SEA: OnceLock<EarthSea> = OnceLock::new();
    if cfg!(debug_assertions) {
        earth_coastal_sea_10k()
    } else {
        SEA.get_or_init(|| earth_sea(earth_reference(), &coastal()))
    }
}

/// The coupled loop without the overturning ([`coastal`]) of the run `run`,
/// with the controls of [`coupled_sea_surface`].
fn earth_coastal_coupled(run: &Run) -> Coupled {
    let heights = &run.world.field(SURFACE_HEIGHT).expect("heights").values;
    coupled_run(
        &PlanetParams::earth(),
        &run.world.grid,
        heights,
        run.world.sea_level_m,
        &run.temperature,
        Control {
            tolerance_k: PERIODIC_TOLERANCE_K,
            max_years: MAX_YEARS,
            relaxation: RELAXATION,
            stabilised: true,
        },
        &coastal(),
    )
}

/// The coupled loop without the overturning of the run of the criteria:
/// 40,000 cells in release builds, 10,000 in debug builds; once.
pub(crate) fn earth_coastal_coupled_reference() -> &'static Coupled {
    static COUPLED: OnceLock<Coupled> = OnceLock::new();
    COUPLED.get_or_init(|| earth_coastal_coupled(earth_reference()))
}

/// The sea surface's parameters of the warm pool of ticket M4-41: those of
/// the Climate stage ([`SeaSurfaceParams::earth`]) with the thermocline
/// (`sea_surface`, "The thermocline"), with the circulation of
/// [`warm_pool_circulation`].
pub(crate) fn warm_pool() -> SeaSurfaceParams {
    SeaSurfaceParams {
        thermocline: true,
        ..SeaSurfaceParams::earth()
    }
}

/// The circulation's parameters of the warm pool of ticket M4-41: Earth's
/// with the equatorial easterly (`circulation`, "The equatorial
/// easterly").
pub(crate) fn warm_pool_circulation() -> CirculationParams {
    CirculationParams::for_planet(&PlanetParams::earth()).with_equatorial_easterly()
}

/// The coupled loop of the run `run` with the warm pool's parameters
/// ([`warm_pool`], [`warm_pool_circulation`]), with the controls of
/// [`coupled_sea_surface`].
fn earth_warm_pool_coupled(run: &Run) -> Coupled {
    let heights = &run.world.field(SURFACE_HEIGHT).expect("heights").values;
    coupled_run_with(
        &PlanetParams::earth(),
        &run.world.grid,
        heights,
        run.world.sea_level_m,
        &run.temperature,
        Control {
            tolerance_k: PERIODIC_TOLERANCE_K,
            max_years: MAX_YEARS,
            relaxation: RELAXATION,
            stabilised: true,
        },
        (&warm_pool(), &warm_pool_circulation()),
    )
}

/// The coupled loop with the warm pool's parameters of the run of the
/// criteria: 40,000 cells in release builds, 10,000 in debug builds; once.
pub(crate) fn earth_warm_pool_coupled_reference() -> &'static Coupled {
    static COUPLED: OnceLock<Coupled> = OnceLock::new();
    COUPLED.get_or_init(|| earth_warm_pool_coupled(earth_reference()))
}

/// The latitude and longitude of cell `i` (degrees).
fn lat_lon_deg(grid: &SphereGrid, i: usize) -> (f64, f64) {
    let (lat, lon) = coords::lat_lon(grid.position(i as u32));
    (
        lat * 180.0 / core::f64::consts::PI,
        lon * 180.0 / core::f64::consts::PI,
    )
}

/// The large ocean of `grid` along the equator: the longest stretch of 5°
/// bins of longitude (degrees, from −180°) whose cells within 3° of the
/// equator are all ocean, as its first and last bin's western edges
/// (ticket M4-36).
pub(crate) fn large_ocean(grid: &SphereGrid, ocean: &[bool]) -> (f64, f64) {
    let mut wet = [true; 72];
    let mut seen = [false; 72];
    for (i, &sea) in ocean.iter().enumerate() {
        let (lat, lon) = lat_lon_deg(grid, i);
        if lat.abs() < 3.0 {
            let b = (((lon + 180.0) / 5.0) as usize).min(71);
            seen[b] = true;
            wet[b] &= sea;
        }
    }
    let wet: Vec<bool> = wet.iter().zip(&seen).map(|(w, s)| *w && *s).collect();
    // The longest circular run.
    let (mut best, mut best_start) = (0, 0);
    for start in 0..72 {
        if wet[start] && !wet[(start + 71) % 72] {
            let mut len = 0;
            while len < 72 && wet[(start + len) % 72] {
                len += 1;
            }
            if len > best {
                best = len;
                best_start = start;
            }
        }
    }
    assert!(best > 0 && best < 72, "an ocean between coasts");
    let lo = best_start as f64 * 5.0 - 180.0;
    (lo, lo + (best - 1) as f64 * 5.0)
}

/// Whether longitude `lon` (degrees) lies in the bins from `lo` to `hi`
/// (their western edges), going east, across 180° if need be.
pub(crate) fn within(lon: f64, (lo, hi): (f64, f64)) -> bool {
    let east = |x: f64| (x - lo).rem_euclid(360.0);
    east(lon) < east(hi) + 5.0
}

/// The area-weighted annual-mean water temperature (K) of the ocean cells
/// between the latitudes `lat0` and `lat1` (degrees) within the longitudes
/// `stretch` (as [`within`]).
pub(crate) fn band_mean(
    grid: &SphereGrid,
    ocean: &[bool],
    water_k: &[f64],
    (lat0, lat1): (f64, f64),
    stretch: (f64, f64),
) -> f64 {
    let (mut area, mut sum) = (0.0, 0.0);
    for i in 0..grid.len() {
        let (lat, lon) = lat_lon_deg(grid, i);
        if ocean[i] && lat >= lat0 && lat < lat1 && within(lon, stretch) {
            let a = grid.area_sr(i as u32);
            area += a;
            sum += a * water_k[i];
        }
    }
    sum / area
}

/// Whether ocean cell `i` has a land neighbour within 60° of due west
/// (`west`) and within 60° of due east (`east`), in its local frame (as in
/// the tests of tickets M4-04 and M4-05).
fn coast_sides(grid: &SphereGrid, ocean: &[bool], i: usize) -> (bool, bool) {
    let p = grid.position(i as u32);
    let e = coords::east(p);
    let (mut west, mut east) = (false, false);
    for &j in grid.neighbors(i as u32) {
        if ocean[j as usize] {
            continue;
        }
        let d = grid.position(j) - p;
        let c = d.dot(e) / d.length();
        west |= c < -0.5;
        east |= c > 0.5;
    }
    (west, east)
}

/// The area-weighted mean of `values` over the ocean cells of the latitudes
/// `[lo, hi)` (degrees): of the eastern-boundary cells (land within 60° of
/// due east, none within 60° of due west: the west coasts of continents)
/// and of the western-boundary cells (the reverse), as ticket M4-05's
/// criterion 1 (moved here from the tests of ticket M4-12 by ticket M4-35).
pub(crate) fn coast_means(
    grid: &SphereGrid,
    ocean: &[bool],
    values: &[f64],
    lo: f64,
    hi: f64,
) -> (f64, f64) {
    let mut sums = [[0.0; 2]; 2];
    for i in 0..grid.len() {
        let lat = coords::lat_lon(grid.position(i as u32)).0 / (core::f64::consts::PI / 180.0);
        if !ocean[i] || lat < lo || lat >= hi {
            continue;
        }
        let (west, east) = coast_sides(grid, ocean, i);
        let kind = if east && !west {
            0
        } else if west && !east {
            1
        } else {
            continue;
        };
        let a = grid.area_sr(i as u32);
        sums[kind][0] += a;
        sums[kind][1] += a * values[i];
    }
    (sums[0][1] / sums[0][0], sums[1][1] / sums[1][0])
}

/// The annual-mean water temperature `max(T, T_fz)` of each cell of the
/// monthly sea-level temperatures `months` (K) with the freezing point
/// `t_fz` (K).
pub(crate) fn water(months: &[Vec<f64>; MONTHS], t_fz: f64) -> Vec<f64> {
    let n = months[0].len();
    (0..n)
        .map(|i| {
            months
                .iter()
                .map(|m| if m[i] < t_fz { t_fz } else { m[i] })
                .sum::<f64>()
                / MONTHS as f64
        })
        .collect()
}

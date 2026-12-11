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
//! with the mixed layer of ticket M4-12 since ticket M4-37, the Ekman
//! overturning of ticket M4-36 since ticket M4-49 and the circulation's
//! equatorial easterly and the thermocline of ticket M4-41 since ticket
//! M4-52 (the coupled state on 40,000 cells about 230 s, 25 years), and
//! the coupled state's energy balance and `γ` tuned on Earth's relief since
//! ticket M4-61 (20 years); the models of the stage before that ticket,
//! on which the tests of the loop's machinery were measured, are kept
//! ([`m4_60_coupled_run`], [`M4_60_AIR_SEA_COUPLING_W_M2_K`]); the sea
//! surface with the single layer of tickets M4-05 to M4-34 is shared too,
//! for the tests of its machinery and the comparisons, and so are the sea
//! surface and the coupled loop without the overturning ([`coastal`]) and
//! the coupled loop with the overturning but without the easterly and the
//! thermocline ([`overturning`], [`without_easterly`]: the Climate stage's
//! models of ticket M4-49), with the helpers that find the large ocean along
//! the equator.

use std::sync::OnceLock;

use kuniumi_sphere::{SphereGrid, coords};
use kuniumi_world::{PlanetParams, Settings, World};

use super::circulation::{CirculationModel, CirculationParams, monthly_circulation};
use super::coupling::{
    Control, Coupled, RELAXATION, coupled_run, coupled_run_with, coupled_sea_surface,
};
use super::energy_balance::{
    EnergyBalance, EnergyBalanceParams, MAX_YEARS, PERIODIC_TOLERANCE_K, Temperature,
};
use super::insolation::{MONTHS, monthly_insolation, monthly_zenith_cosine};
use super::ocean::{OceanParams, monthly_wind_stress, ocean_currents};
use super::sea_surface::{
    SeaSurfaceModel, SeaSurfaceParams, standalone_waters_k, thermocline_water_temperature_k,
    warmest_water_temperature_k,
};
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
    earth_run_of(cells, 1)
}

/// The Earth-parameter world of seed `seed` on `cells` cells through the
/// Crust stage, and its periodic state with Earth's parameters: the worlds
/// of other seeds of ticket M4-50.
pub(crate) fn earth_run_of(cells: u32, seed: u64) -> Run {
    let params = PlanetParams::earth();
    let settings = Settings {
        cells,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, seed).expect("a partial world");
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
/// with the mixed layer, the Ekman overturning and the thermocline of
/// [`SeaSurfaceParams::earth`] (the thermocline's water of `temperature`,
/// [`standalone_waters_k`]).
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
    let mut balance = EnergyBalance::new(
        balance,
        grid,
        heights,
        sea_level,
        params.orbital_period_s,
        &monthly_zenith_cosine(params, grid),
    );
    // The ice sheets of `temperature`, as the sea surface alone and the
    // coupled loop's first year take them (ticket M4-62).
    balance.set_ice_sheets(balance.ice_sheet_shares(&temperature.sea_level_k));
    let ocean_params = OceanParams::for_planet(params);
    let stress = monthly_wind_stress(&ocean_params, &circulation, &temperature.sea_level_k);
    let waters = standalone_waters_k(sea, balance.ocean(), &temperature.sea_level_k);
    SeaSurfaceModel::from_stress_with_waters(
        balance,
        sea,
        &ocean_params,
        grid,
        &currents.transport_m3_s,
        &stress,
        waters,
    )
}

/// The sea surface alone of the models of ticket M4-49 ([`sea_model`] with
/// [`overturning`], the circulation [`without_easterly`] and the `A` and `D`
/// of that ticket, [`M4_49_OLR_AT_FREEZING_W_M2`] and
/// [`M4_49_DIFFUSION_W_M2_K`]): the sea surface of the machinery tests of
/// the coupled loop, bit for bit that of ticket M4-49 (ticket M4-52).
pub(crate) fn m4_49_sea_model(
    params: &PlanetParams,
    grid: &SphereGrid,
    (heights, sea_level): (&[f64], f64),
    temperature: &Temperature,
) -> SeaSurfaceModel {
    let circulation =
        CirculationModel::new(&without_easterly(params), grid).monthly(&temperature.sea_level_k);
    let currents = ocean_currents(params, grid, heights, sea_level, &circulation, temperature);
    let balance = EnergyBalance::new(
        &EnergyBalanceParams::for_planet_with(
            params,
            M4_49_OLR_AT_FREEZING_W_M2,
            M4_49_DIFFUSION_W_M2_K,
        ),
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
        &overturning(),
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
    let mut balance = EnergyBalance::new(
        &SeaSurfaceParams::energy_balance(params),
        grid,
        heights,
        sea_level,
        params.orbital_period_s,
        &monthly_zenith_cosine(params, grid),
    );
    balance.set_ice_sheets(balance.ice_sheet_shares(&temperature.sea_level_k));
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

/// [`sea_model_with`] with the waters `(T_d, T_th)` (K;
/// [`SeaSurfaceModel::from_stress_with_waters`], tickets M4-41 and M4-52):
/// the deep water and, where `sea` asks for the thermocline, its water.
pub(crate) fn sea_model_waters(
    params: &PlanetParams,
    grid: &SphereGrid,
    (heights, sea_level): (&[f64], f64),
    temperature: &Temperature,
    sea: &SeaSurfaceParams,
    waters_k: (f64, f64),
) -> SeaSurfaceModel {
    let circulation = monthly_circulation(params, grid, temperature);
    let currents = ocean_currents(params, grid, heights, sea_level, &circulation, temperature);
    let mut balance = EnergyBalance::new(
        &SeaSurfaceParams::energy_balance(params),
        grid,
        heights,
        sea_level,
        params.orbital_period_s,
        &monthly_zenith_cosine(params, grid),
    );
    balance.set_ice_sheets(balance.ice_sheet_shares(&temperature.sea_level_k));
    let ocean_params = OceanParams::for_planet(params);
    let stress = monthly_wind_stress(&ocean_params, &circulation, &temperature.sea_level_k);
    SeaSurfaceModel::from_stress_with_waters(
        balance,
        sea,
        &ocean_params,
        grid,
        &currents.transport_m3_s,
        &stress,
        waters_k,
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
/// with the mixed layer since ticket M4-37, the Ekman overturning since
/// ticket M4-49 and the equatorial easterly and the thermocline since
/// ticket M4-52; also of the worlds of other seeds ([`earth_run_of`],
/// ticket M4-50).
pub(crate) fn earth_coupled(run: &Run) -> Coupled {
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
/// the tests of the machinery of [`SeaSurfaceModel::new`]; without the
/// lateral mixing of ticket M4-54 and the stable column of ticket M4-58, and
/// with the `γ` of those tickets ([`M4_60_AIR_SEA_COUPLING_W_M2_K`], ticket
/// M4-61), so that those stay bit for bit. The comparisons that run it with
/// the stage's energy balance ([`earth_coastal_sea_reference`],
/// [`earth_coastal_coupled_reference`]) differ from the stage's sea surface
/// in `γ` too since ticket M4-61 (23.4 against 27.4 W m⁻² K⁻¹).
pub(crate) fn coastal() -> SeaSurfaceParams {
    SeaSurfaceParams {
        air_sea_coupling_w_m2_k: M4_60_AIR_SEA_COUPLING_W_M2_K,
        ekman_overturning: false,
        thermocline: false,
        lateral_mixing_m2_s: 0.0,
        stable_column: false,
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

/// The sea surface's parameters of the Climate stage of ticket M4-49:
/// [`SeaSurfaceParams::earth`] with the Ekman overturning but without the
/// thermocline of ticket M4-41 (ticket M4-52), with the circulation of
/// [`without_easterly`]: the models of the tests of the coupled loop's and
/// the overturning's machinery (tickets M4-20 to M4-48), whose scenarios were
/// measured on them, and of the comparisons with the stage's warm pool;
/// without the lateral mixing of ticket M4-54 and the stable column of
/// ticket M4-58, and with the `γ` of that ticket
/// ([`M4_60_AIR_SEA_COUPLING_W_M2_K`], ticket M4-61), so that those stay bit
/// for bit.
pub(crate) fn overturning() -> SeaSurfaceParams {
    SeaSurfaceParams {
        air_sea_coupling_w_m2_k: M4_60_AIR_SEA_COUPLING_W_M2_K,
        thermocline: false,
        lateral_mixing_m2_s: 0.0,
        stable_column: false,
        ..SeaSurfaceParams::earth()
    }
}

/// `γ` (W m⁻² K⁻¹) of the Climate stage's sea surface of tickets M4-37 to
/// M4-60: 23.4, Barsugli & Battisti's, before ticket M4-61 made the value
/// tuned on Earth's relief the default (27.4,
/// [`SeaSurfaceParams::AIR_SEA_COUPLING_W_M2_K`]). The sea surfaces of the
/// machinery tests ([`coastal`], [`overturning`], [`m4_60_sea`]) keep it.
pub(crate) const M4_60_AIR_SEA_COUPLING_W_M2_K: f64 = 23.4;

/// `A` (W/m²) of the coupled state's energy balance of tickets M4-52 to
/// M4-60, fitted on the Earth-parameter world with the equatorial easterly
/// and the thermocline (ticket M4-52), before ticket M4-61 made the value
/// tuned on Earth's relief the default.
pub(crate) const M4_60_OLR_AT_FREEZING_W_M2: f64 = 203.2;

/// `D⊕` (W m⁻² K⁻¹) of the coupled state's energy balance of tickets M4-52
/// to M4-60 (as [`M4_60_OLR_AT_FREEZING_W_M2`]).
pub(crate) const M4_60_DIFFUSION_W_M2_K: f64 = 0.455;

/// The sea surface's parameters of the Climate stage of tickets M4-58 to
/// M4-60: [`SeaSurfaceParams::earth`] with [`M4_60_AIR_SEA_COUPLING_W_M2_K`]
/// (ticket M4-61), for the tests of the loop's machinery measured on it.
pub(crate) fn m4_60_sea() -> SeaSurfaceParams {
    SeaSurfaceParams {
        air_sea_coupling_w_m2_k: M4_60_AIR_SEA_COUPLING_W_M2_K,
        ..SeaSurfaceParams::earth()
    }
}

/// The coupled state's energy balance of the planet `params` of tickets
/// M4-52 to M4-60: [`EnergyBalanceParams::for_planet_with`] of
/// [`M4_60_OLR_AT_FREEZING_W_M2`] and [`M4_60_DIFFUSION_W_M2_K`], with the
/// albedos and the winter inversion's share of the energy balance alone,
/// before ticket M4-61 made the values tuned on Earth's relief the defaults
/// ([`SeaSurfaceParams::energy_balance`]).
pub(crate) fn m4_60_balance(params: &PlanetParams) -> EnergyBalanceParams {
    EnergyBalanceParams::for_planet_with(params, M4_60_OLR_AT_FREEZING_W_M2, M4_60_DIFFUSION_W_M2_K)
}

/// The coupled loop of the planet `params` on `grid` (the surface
/// `heights_m` and `sea_level_m`, from `start`, with `control`) with the
/// sea surface's parameters `sea` (the stage's of ticket M4-60,
/// [`m4_60_sea`], or the models without its mixing of the tests of tickets
/// M4-56 and M4-57), the circulation of [`CirculationParams::for_planet`]
/// and the energy balance of [`m4_60_balance`]: the Climate stage's loop of
/// tickets M4-58 to M4-60 for `m4_60_sea`, bit for bit, on which the tests
/// of the loop's machinery of tickets M4-51 to M4-58 were measured (ticket
/// M4-61).
pub(crate) fn m4_60_coupled_run(
    params: &PlanetParams,
    grid: &SphereGrid,
    (heights_m, sea_level_m): (&[f64], f64),
    start: &Temperature,
    control: Control,
    sea: &SeaSurfaceParams,
) -> Coupled {
    coupled_run_with(
        params,
        grid,
        heights_m,
        sea_level_m,
        start,
        control,
        (
            sea,
            &CirculationParams::for_planet(params),
            &m4_60_balance(params),
        ),
    )
}

/// The circulation's parameters of the planet `params` without the
/// equatorial easterly of ticket M4-41 ([`CirculationParams::for_planet`]
/// with `equatorial_easterly_width_rad` 0): the circulation of tickets
/// M4-21 to M4-49, with [`overturning`] (ticket M4-52).
pub(crate) fn without_easterly(params: &PlanetParams) -> CirculationParams {
    CirculationParams {
        equatorial_easterly_width_rad: 0.0,
        ..CirculationParams::for_planet(params)
    }
}

/// `A` (W/m²) of the models of ticket M4-49: the sea surface's, fitted with
/// the Ekman overturning (ticket M4-40), before ticket M4-52 fitted it again
/// with the equatorial easterly and the thermocline.
pub(crate) const M4_49_OLR_AT_FREEZING_W_M2: f64 = 203.0;

/// `D⊕` (W m⁻² K⁻¹) of the models of ticket M4-49 (as
/// [`M4_49_OLR_AT_FREEZING_W_M2`]).
pub(crate) const M4_49_DIFFUSION_W_M2_K: f64 = 0.400;

/// The coupled loop of the planet `params` on `grid` (the surface
/// `heights_m` and `sea_level_m`, from `start`, with `control`) with the
/// models of ticket M4-49: the sea surface's parameters `sea` (with the
/// overturning, [`overturning`]), the circulation [`without_easterly`] and
/// the energy balance with currents of that ticket's `A` and `D`
/// ([`M4_49_OLR_AT_FREEZING_W_M2`], [`M4_49_DIFFUSION_W_M2_K`]): the loop of
/// the tests of the coupled loop's and the overturning's machinery (tickets
/// M4-20 to M4-48), bit for bit that of ticket M4-49 for the same `sea`
/// (ticket M4-52).
pub(crate) fn m4_49_coupled_run(
    params: &PlanetParams,
    grid: &SphereGrid,
    (heights_m, sea_level_m): (&[f64], f64),
    start: &Temperature,
    control: Control,
    sea: &SeaSurfaceParams,
) -> Coupled {
    coupled_run_with(
        params,
        grid,
        heights_m,
        sea_level_m,
        start,
        control,
        (
            sea,
            &without_easterly(params),
            &EnergyBalanceParams::for_planet_with(
                params,
                M4_49_OLR_AT_FREEZING_W_M2,
                M4_49_DIFFUSION_W_M2_K,
            ),
        ),
    )
}

/// The coupled loop of the run `run` with the models of ticket M4-49
/// ([`overturning`], [`without_easterly`]) and the stage's `A` and `D`, with
/// the controls of [`coupled_sea_surface`].
fn earth_overturning_coupled(run: &Run) -> Coupled {
    let heights = &run.world.field(SURFACE_HEIGHT).expect("heights").values;
    let params = PlanetParams::earth();
    coupled_run_with(
        &params,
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
        (
            &overturning(),
            &without_easterly(&params),
            &SeaSurfaceParams::energy_balance(&params),
        ),
    )
}

/// The coupled loop with the models of ticket M4-49 and the stage's `A` and
/// `D` of the run of the criteria: 40,000 cells in release builds, 10,000 in debug builds; once.
pub(crate) fn earth_overturning_coupled_reference() -> &'static Coupled {
    static COUPLED: OnceLock<Coupled> = OnceLock::new();
    COUPLED.get_or_init(|| earth_overturning_coupled(earth_reference()))
}

/// The ocean's heat convergence (W per cell; [`SeaSurfaceModel::ocean_heat_convergence_w`])
/// of the coupled state `coupled` of the run `run` with the sea surface's
/// parameters `sea`: the year's model made again from the state's
/// circulation over its air temperatures, its currents, its deep water and,
/// with the thermocline, the thermocline's water of that deep water and of
/// the warmest water of the run's energy balance, as the loop made it
/// ([`super::coupling`], "The loop"), at the state's monthly means.
pub(crate) fn coupled_heat_convergence(
    run: &Run,
    coupled: &Coupled,
    sea: &SeaSurfaceParams,
) -> Vec<f64> {
    let params = PlanetParams::earth();
    let grid = &run.world.grid;
    let heights = &run.world.field(SURFACE_HEIGHT).expect("heights").values;
    let mut balance = EnergyBalance::new(
        &SeaSurfaceParams::energy_balance(&params),
        grid,
        heights,
        run.world.sea_level_m,
        params.orbital_period_s,
        &monthly_zenith_cosine(&params, grid),
    );
    // The ice sheets of the state's monthly means (ticket M4-62).
    balance.set_ice_sheets(balance.ice_sheet_shares(&coupled.sea_surface.temperature.sea_level_k));
    let deep = coupled.deep_water_k;
    let thermocline_water = if sea.thermocline {
        let warmest =
            warmest_water_temperature_k(sea, balance.ocean(), &run.temperature.sea_level_k);
        thermocline_water_temperature_k(sea, deep, warmest)
    } else {
        deep
    };
    let ocean_params = OceanParams::for_planet(&params);
    let stress = monthly_wind_stress(
        &ocean_params,
        &coupled.circulation,
        &coupled.air_temperature_k,
    );
    let model = SeaSurfaceModel::from_stress_with_waters(
        balance,
        sea,
        &ocean_params,
        grid,
        &coupled.currents.transport_m3_s,
        &stress,
        (deep, thermocline_water),
    );
    model.ocean_heat_convergence_w(&coupled.sea_surface.temperature.sea_level_k)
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

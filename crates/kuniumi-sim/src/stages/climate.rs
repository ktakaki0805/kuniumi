//! Climate (design: "気候モデル"; milestone 4).
//!
//! Intermediate-complexity, monthly (12 steps per year) model run to a
//! periodic steady state: analytic insolation from obliquity and orbit; a 2D
//! energy-balance model with land/ocean heat capacity and ice albedo; pressure
//! belts whose number scales with rotation rate (not fixed at three cells);
//! surface winds from geostrophy with friction; wind-driven ocean gyres from a
//! Stommel model per basin; SST with upwelling; moisture advection,
//! evaporation, precipitation, orographic lift and rain shadows; ice sheets.
//!
//! Calibrated by running on Earth's real topography and comparing with
//! observed climatology (see docs/roadmap.md, milestone 4).
//!
//! The models: the monthly-mean insolation at the top of the atmosphere of
//! every cell, [`insolation::monthly_insolation`], with the calendar of the
//! model (twelve equal months, the northern spring equinox at 79.5/365 of
//! the year; ticket M4-01); and the monthly sea-level and surface
//! temperature from the seasonal energy balance run to a periodic state,
//! [`energy_balance::monthly_temperature`] (ticket M4-02), its ice-free
//! albedo rising with the insolation-weighted zenith angle of the sun of
//! each month ([`insolation::monthly_zenith_cosine`], ticket M4-10); and
//! the monthly sea-level pressure and surface winds of the pressure belts,
//! whose cells follow the rotation rate, and of the thermal lows and highs
//! of the land–sea contrast, [`circulation::monthly_circulation`] (ticket M4-03);
//! and the wind-driven ocean currents of the annual-mean wind stress, a
//! Stommel model per ocean basin with the island constants of its land
//! masses, [`ocean::ocean_currents`] (ticket M4-04); and the monthly
//! sea-surface temperature, the energy balance with the heat carried by
//! those currents and taken by coastal upwelling under the monthly wind
//! stress, [`sea_surface::monthly_sea_surface_temperature`] (ticket
//! M4-05), whose sea has a mixed layer of its own under the air, so that
//! the fronts of the currents and of upwelling stay sharp
//! ([`sea_surface::SeaSurfaceParams::earth`], ticket M4-12; in the coupled
//! loop since ticket M4-35 and in the stage since ticket M4-37; the single
//! layer before them is [`sea_surface::SeaSurfaceParams::single_layer`];
//! and whose surface layer carries the Ekman overturning, with equatorial,
//! open-ocean and coastal upwelling, an option of the sea surface since
//! ticket M4-36, [`sea_surface::SeaSurfaceParams::ekman_overturning`], the
//! stage's since ticket M4-49, in place of the coastal upwelling alone,
//! its upwelled water rising in the equatorial band from a thermocline
//! that follows the zonal stress along the equator, under the circulation's
//! equatorial easterly, [`sea_surface::SeaSurfaceParams::thermocline`] and
//! [`circulation::CirculationParams::equatorial_easterly_width_rad`], the
//! stage's since ticket M4-52, which make a warm pool in the west of the
//! large oceans and a cold tongue in their east, the thermocline within the
//! wind-driven layer and the easterly's band at least a mean spacing of the
//! grid wide since ticket M4-53; its mixed layer mixing laterally with its
//! neighbours, [`sea_surface::SeaSurfaceParams::lateral_mixing_m2_s`], since
//! ticket M4-54; its upwelled water never warmer than the mixed layer it
//! rises into, [`sea_surface::SeaSurfaceParams::stable_column`], since
//! ticket M4-58);
//! and the monthly precipitation, evaporation and column water
//! vapour, the vapour carried by the surface winds, evaporated from the sea
//! and recycled over land, raining where the column exceeds its share of
//! saturation, where the wind converges and where it rises on slopes,
//! [`moisture::monthly_moisture`] (ticket M4-06), each cell evaporating no
//! more than its absorbed sunlight pays for, the ocean's annual mean and
//! the land's month's ([`moisture`], "The energy limit"; ticket M4-13).
//! The diffusion of the
//! energy balance, the sea surface and the moisture's potential are solved
//! with the multigrid of [`crate::multigrid`], whose iterations do not grow
//! with the grid (ticket M4-09); the moisture's upwind advection by
//! nonlinear Gauss–Seidel sweeps and BiCGSTAB in a downwind order of the
//! cells ([`crate::sparse::downwind_order`], ticket M4-14).
//!
//! # The Climate stage
//!
//! [`run`] (ticket M4-07) runs after the Crust stage, on its relief
//! (`surface_height`) and sea level, and before the Erosion stage. It runs
//! the design's loop (気候モデル / 計算の流れ; ticket M4-17), [`climate`]:
//!
//! 1. the energy balance without currents to its periodic state,
//!    [`energy_balance::monthly_temperature`] (to
//!    [`energy_balance::PERIODIC_TOLERANCE_K`], at most
//!    [`energy_balance::MAX_YEARS`] years): the temperatures of the first
//!    year's winds;
//! 2. the coupled periodic state of the sea surface, the winds and the
//!    currents, [`coupling::coupled_sea_surface`]: year after year the sea
//!    surface (its mixed layer under the air since ticket M4-37, its Ekman
//!    overturning since ticket M4-49, its thermocline since ticket M4-52)
//!    with the currents and the monthly
//!    upwelling and subduction of the winds of the year before, the winds
//!    ([`circulation::CirculationModel::monthly`]) and the
//!    currents of their annual-mean stress ([`ocean::OceanModel::currents`])
//!    made again from each year's sea-level air temperatures (ticket M4-35),
//!    until no monthly mean changes by more than the same tolerance from the
//!    year before, nor differs by more than it from the temperatures that
//!    drove the year's winds (at most the same years); once the loop
//!    oscillates, the temperatures that drive the winds are relaxed towards
//!    each year's ([`coupling`], "Relaxation"; ticket M4-20), which Earth's
//!    loop never does, and with the Ekman overturning also once it stalls,
//!    which Earth's loop does (ticket M4-48), the relaxed loop then
//!    accelerated (ticket M4-44); until then the two differences are the
//!    same;
//! 3. the moisture of the coupled winds over the coupled sea surface's
//!    surface temperatures of the column (without the ice sheets' surface
//!    inversion, ticket M4-62), its evaporation limited by the sunlight that
//!    the coupled state absorbs (ticket M4-13),
//!    [`moisture::monthly_moisture`] (from no vapour,
//!    each year followed by a Newton–Krylov step of the year map, ticket
//!    M4-23, preconditioned by the balance step of its water budget of
//!    ticket M4-22, to [`moisture::PERIODIC_TOLERANCE_KG_M2`], at most
//!    [`moisture::MAX_YEARS`] years).
//!
//! The models take their parameters from the planet
//! ([`ClimateParams::for_planet`]); [`climate_with`] runs the same loop with
//! the parameters of any [`ClimateParams`], with which the Earth
//! calibration (`kuniumi calibrate --set`) tunes them on Earth's relief
//! (ticket M4-60), whose tuned values are the defaults since ticket M4-61:
//! without overrides the climate of Earth's relief broadly matches the
//! observed zonal means within the owner's thresholds.
//!
//! So the climate's winds and currents follow its own temperatures. Ticket
//! M4-07 composed the models once instead (the winds and currents of the
//! energy balance without currents, the sea surface with them), because
//! the coupled loop, iterated as a fixed point, did not settle: the coastal
//! upwelling and the thermal highs and lows near the equator drove each
//! other at the scale of the cells. With the circulation's thermal anomaly
//! smoothed over 1,000 km ([`circulation`], "The smoothing") Earth's
//! coupled state settles in 11 or 12 years on 10,000 to 650,000 cells and
//! keeps the calibrations of tickets M4-05 and M4-06 with their parameters
//! ([`coupling`], "Convergence"); since the sea ice of ticket M4-11 in 16
//! years on 10,000 cells and 17 on 40,000, since the sea's ramp from its
//! freezing point and the winter inversion of ticket M4-28 in 22 on
//! 40,000, since the extrapolation of the year's change of ticket M4-29 in
//! 18 ([`energy_balance`], "The extrapolation"), since the partial years of
//! the sea surface's frozen seas of ticket M4-33 in 15, and since the mixed
//! layer of ticket M4-37, which ran no partial years, in 23 (22 on 10,000
//! cells), with `A` and `D` fitted again and the gust speed of the moisture
//! lowered to 1.5 m/s ([`sea_surface`], "Calibration"; [`moisture`],
//! "Calibration"), and since the partial years of its frozen seas of ticket
//! M4-38 ([`sea_surface`], "The mixed layer") in 19 (16 on 10,000 cells),
//! the climate the same within the loop's tolerance, and since the Ekman
//! overturning of ticket M4-49, with `A` and `D` fitted again
//! ([`sea_surface`], "Calibration"), in 28 (22 on 10,000 cells), its loop
//! accelerated once it stalls ([`coupling`], "Relaxation"; ticket M4-48),
//! with the tropical ocean's heat transport and the cold equatorial band of
//! the overturning ([`sea_surface`], "The Ekman overturning"), and since the
//! equatorial easterly and the thermocline of ticket M4-52, with `A`, `D`
//! and the gust speed fitted again ([`sea_surface`], "Calibration";
//! [`moisture`], "Calibration"), in 25 (20 on 10,000 cells), with a warm
//! pool in the west of the large ocean (29.2 °C, against 23.4 °C in its
//! east; [`sea_surface`], "The thermocline"). Since ticket M4-61 the
//! coupled state's energy balance, the sea surface's `γ` and the moisture
//! take the values tuned on Earth's real relief by the Earth calibration
//! in ticket M4-60 ([`sea_surface`] and [`moisture`], "Calibration"; the
//! energy balance without currents keeps its own): Earth's loop settles in
//! 20 years on 40,000 and on 10,000 cells, never relaxed, with a weaker
//! warm pool (28.1 °C against 25.4 °C) and a tropical ocean carrying about
//! 0.9 PW at 10–20° N (follow-ups M4-55 and M4-66).
//!
//! A model that does not reach its periodic state keeps the months of its
//! last year, which may be those of a climate in transition (an ice front
//! still advancing on a planet with little heat transport;
//! [`energy_balance`], "The periodic state") or of a coupling still
//! changing, and the stage reports it as a warning of the world (below,
//! "Warnings"). Of the 128 corners of the v1 range on 1,000 cells (seed 3),
//! every energy balance is periodic within 10 years since the balance step
//! of ticket M4-15 (and those of the 6 planets at the bounds of the orbit;
//! corner 16 was not from ticket M4-10 until the step took its sunlight at
//! the sub-steps' mean temperatures, ticket M4-24), within 15 years but
//! corner 16's 44 since the sea ice of ticket M4-11 (the balance step
//! holding the ocean cells that freeze over; [`energy_balance`], "The
//! periodic state"), within 19 years but corners 64's and 96's 35 and 50
//! (1,500 km, 8-hour days, 400 W/m², 10 bar, without and with water)
//! since the sea's ramp and the
//! winter inversion of ticket M4-28 (corner 16 in 12; with the
//! extrapolation of ticket M4-29 within 13 years but 64's 38 and 96's
//! 50; corner 16 in 19 since the balance step's sunlight takes no snow
//! feedback on land, ticket M4-51), every coupled sea
//! surface within its 100 years since the thermal equator is continuous
//! (tickets M4-17, M4-20, M4-21, [`coupling`]; and those of the 6 planets
//! at the bounds of the orbit since the circulation takes the sea-level
//! temperatures bounded at the critical temperature of water, ticket
//! M4-26: Earth at e = 0.99 was not periodic from ticket M4-17, the thin,
//! fast one at obliquity 90° and e = 0.99 under 2,500 W/m² from ticket
//! M4-10; with the mixed layer of ticket M4-37 within 90 years at seeds 1 to
//! 3, the slowest corner 96, which the single layer's partial years settled
//! in 10, and since the mixed layer's partial years of ticket M4-38 within
//! 77, corner 96 in 8 to 10; [`coupling`], "The drive"), and every moisture
//! within 7 years (8 on 10,000 cells)
//! since its Newton–Krylov step (ticket M4-23; 16 planets without water
//! were not after their 10 years until ticket M4-22), within 8 since its
//! energy limit (ticket M4-13: corners 85 and 87). The temperatures
//! have no fixed bound at the corners (monthly means from about 95 K to
//! about 14,000 K, tickets M4-02 and M4-10); only the circulation takes
//! them bounded ([`circulation`], "The temperature bound").
//!
//! The climate is that of the relief of the Crust stage: the Erosion stage
//! that follows changes the land but not the climate (the alternation of
//! climate and erosion is ticket M7-01), and its rivers still follow a
//! uniform 1 m/yr ([`crate::stages::erosion::PLACEHOLDER_PRECIPITATION_M_S`]):
//! the climate's precipitation is exactly 0 on 13 to 35 % of the land of
//! the Earth-parameter worlds, where uplift would never erode (ticket
//! M4-19).
//!
//! # Fields
//!
//! [`run`] adds, in this order (months January to December, as liquid
//! water for the precipitation):
//!
//! | Field | Unit | Values |
//! | --- | --- | --- |
//! | [`TEMPERATURE_ANNUAL`] | K | the mean of the twelve months |
//! | [`TEMPERATURE_MONTHS`] | K | the coupled sea surface's monthly-mean surface temperature, at the cell's height |
//! | [`PRECIPITATION_ANNUAL`] | m/s | the mean of the twelve months |
//! | [`PRECIPITATION_MONTHS`] | m/s | the moisture's monthly-mean precipitation |
//! | [`WIND_EAST`], [`WIND_NORTH`] | m/s | the mean of the twelve monthly surface winds of the coupled state |
//! | [`CURRENT_EAST`], [`CURRENT_NORTH`] | m/s | the coupled state's currents, 0 on land |
//!
//! The annual mean of a cell is the sum of its months in month order
//! divided by 12: the months are equal twelfths of the orbital period
//! (ticket M4-01). There is no field of the sea-surface temperature of its
//! own: an ocean cell (at most the sea level) has no height above the sea,
//! so its surface temperature is its sea-level temperature, that of the
//! mixed layer, bit for bit (ticket M4-05). The winds are written as their
//! annual mean (the monsoons show in the monthly precipitation); the
//! currents are annual by construction. At 650,000 cells the 30 fields take
//! 156 MB.
//!
//! # Warnings
//!
//! [`Climate::warnings`] (ticket M4-16) gives a message for each of these,
//! in the order the models ran, and [`run`] adds them to
//! [`World::warnings`] in the stage's name (`climate`), so that they are
//! kept in `world.json` and printed by `kuniumi generate`:
//!
//! 1. the energy balance without currents did not reach its periodic state
//!    ([`Temperature::converged`]), with its years and last change;
//! 2. the solve of the currents of a basin did not reach its tolerance
//!    ([`OceanCurrents::solves`]), with the number of such basins and their
//!    largest relative residual;
//! 3. the sea surface coupled with its winds and currents did not reach
//!    its periodic state, as 1 (also when the coupling does not settle);
//!    its last change is the larger of the last year's change from the
//!    year before and its difference from the temperatures that drove its
//!    winds ([`coupling::Coupled::sea_surface`]), the same number unless
//!    the loop was relaxed (ticket M4-20);
//! 4. the moisture did not reach its periodic state
//!    ([`Moisture::converged`]), with its years and last change;
//! 5. sub-steps of the moisture did not settle their active set
//!    ([`Moisture::unsettled_steps`]);
//! 6. monthly potentials, sub-steps and steps after its years of the
//!    moisture (the Newton–Krylov steps and the balance steps that
//!    precondition them, ticket M4-23) had a solve that did not reach its
//!    tolerance ([`Moisture::failed_solves`]); the message names them its
//!    balance steps.
//!
//! Each message is one line of ASCII: the change of a temperature in kelvin
//! with 3 decimals (above the 10⁻³ K of
//! [`energy_balance::PERIODIC_TOLERANCE_K`] where it applies), that of the
//! vapour and a residual with 4 significant digits in exponent notation
//! (the vapour's last change spans 10⁻⁶ to 55 kg/m² at the corners), in
//! core's exact decimal formatting, so the same on every platform.
//!
//! # Cost
//!
//! About 10 s on 10,000 cells (release) and 19.7 minutes on 650,000 (Earth,
//! seed 1, release) before the sea ice of ticket M4-11, which makes the
//! stage about 6 times as long (8.6 → 54 s on 10,000 cells, 40 → 237 s on
//! 40,000 and 215 → 1,124 s on 160,000; more years, 2.65 Newton iterations
//! a sub-step and under ice a matrix, its coarse levels and the return's
//! `z` in each; follow-up M4-29). The winter inversion of ticket M4-28
//! builds a matrix and its coarse levels in each Newton iteration of most
//! sub-steps, and Earth takes more years: 55 → 79 s on 10,000 cells, 242 →
//! 326 s on 40,000 and 1,124 → 1,785 s on 160,000 (1.4 to 1.6 times;
//! release, this machine). The extrapolation of the year's change of ticket
//! M4-29 takes Earth to its periodic states in fewer years (the energy
//! balance 20 → 15 and 13, the coupled loop 22 → 19 and 18): 79 → 66 s on
//! 10,000 cells and 334 → 255 s on 40,000. The month's hierarchy under ice,
//! the year before's prediction of each sub-step and the sea surface's
//! return inside BiCGSTAB of ticket M4-30 ([`energy_balance`] and
//! [`sea_surface`], "Time stepping") take the cost of a year under ice back
//! down, in the same years: 65.8 → 21.3 s on 10,000 cells, 253.5 → 93.1 s
//! on 40,000 and 1,339.8 → 505.0 s on 160,000, 2.48, 2.33 and 2.35 times
//! the stage's time before the sea ice (release, this machine). The partial
//! years of the frozen seas of ticket M4-32 ([`energy_balance`], "The
//! partial years") take the thin, fast planets to the energy balance's
//! periodic state in fewer years and cost Earth's polar seas, which are
//! strongly coupled to the open sea around them, about their share of a
//! year in each partial year: 21.4 → 22.5 s on 10,000 cells (the energy
//! balance 7.7 → 8.9 s, 15 → 13 years) and 94.3 → 107.0 s on 40,000 (32.1 →
//! 46.0 s, 13 years both), the coupled loop the same; 8-hour days at
//! 0.1 bar and 60° on 10,000 cells 65.1 → 55.6 s (the energy balance 21.6 →
//! 13.5 s, 51 → 17 years; the coupled loop, whose sea surface runs no
//! partial years until ticket M4-33, 61 and 62 years) (release, this
//! machine, one run at a time). The sea surface's partial years of ticket
//! M4-33 ([`sea_surface`], "The periodic state") run in each counted year
//! of the coupled loop, which takes fewer years but more time where the
//! frozen seas are strongly coupled to the open sea: Earth on 10,000 cells
//! 23.0 → 24.4 s (the loop 13.3 → 14.7 s, 19 → 14 years) and on 40,000
//! 110.5 → 127.0 s (58.4 → 76.3 s, 18 → 15 years); 8-hour days at 0.1 bar
//! and 60° on 10,000 cells 57.1 → 74.8 s (42.2 → 59.9 s, 62 → 59 years);
//! Earth at 1,282 W/m², a snowball, 16.6 → 28.2 s (3.2 → 14.8 s, 5 → 7
//! years); the 129 planets of the bounds tests on 1,000 cells, the whole
//! pipeline, 77.9 → 81.2 s (release, this machine, one run at a time;
//! follow-up M4-34). The partial years' slow mode of ticket M4-34
//! ([`energy_balance`], "The slow mode") halves Earth's partial years and
//! takes the stage back to its time before the sea surface's partial years:
//! Earth on 40,000 cells 107.0 s in five runs alternating with the stage
//! before ticket M4-33, which took 108.3 s (126.6 s with them; the energy
//! balance 46.0 → 37.6 s in the same 13 years with 36 partial years instead
//! of 72, the coupled loop 16 years with 43 instead of 15 with 89), the
//! snowball of Earth at 1,282 W/m² 15.6 s against 16.6 s before ticket
//! M4-33 (29.7 s with it; its energy balance 12.5 → 6.7 s, 7 years both)
//! (release, this machine, one run at a time). Before the
//! sea ice: the energy balance 184 s (7 years), the coupled sea surface,
//! winds and currents 926 s (11 years), the moisture 75 s (3 years) (ticket
//! M4-17; 9.0 minutes with the models composed once, tickets M4-07 and
//! M4-15; the models' own costs in tickets M4-09 and M4-14). The moisture's
//! two balance steps (ticket M4-22) add about 90 % to its periodic state on
//! 160,000 cells (from 8.3 to 15.7 s) and 74 % on 650,000 (from 61.5 to
//! 106.8 s), and the Newton–Krylov steps they precondition (ticket M4-23) a
//! linearised year each, 26 to 38 % more on 10,000 to 650,000 cells (on
//! 650,000 from 103.5 to 141.9 s). The mixed layer of the sea surface
//! (ticket M4-37) makes Earth's coupled loop run more years (22, 23 and 23
//! instead of 15, 16 and 18) at more cost a year (two nodes a sea, no partial
//! years): the stage on 10,000 cells 22.1 → 29.9 s, on 40,000 105.7 →
//! 161.6 s and on 160,000 523.0 → 936.9 s, 1.35, 1.53 and 1.79 times
//! (release, this machine, one run at a time). The partial years of its
//! frozen seas (ticket M4-38; [`sea_surface`], "The mixed layer") take the
//! loop to 16, 19 and 19 years and cost about what they save: 29.8 → 28.6 s,
//! 160.4 → 163.9 s and 927.6 → 957.1 s (release, this machine, one run at a
//! time, against the stage before them). The Ekman overturning (ticket
//! M4-49) makes the loop run 22, 28 and 39 years, accelerated from its
//! stall ([`coupling`], "Relaxation"; ticket M4-48), at more cost a year:
//! the stage takes 28.1 → 40.4 s, 165.2 → 232.9 s and 966.3 → 1,455.2 s,
//! 1.44, 1.41 and 1.51 times (release, this machine, one run at a time,
//! against the stage before it; without the stall, ticket M4-43's
//! implementation, 55.4 s and 314.8 s, and on 160,000 cells 5,853.8 s, not
//! periodic). At 650,000 cells the months' Ekman fluxes hold 12 × 3.9
//! million values (374 MB), building the model with the overturning takes
//! 1.25 GB more, at most 2.40 GB with the world and its energy balance,
//! and the acceleration's history 0.83 GB (a scratch measurement of ticket
//! M4-49). The equatorial easterly and the thermocline (ticket M4-52) make
//! the loop run 20, 25 and 27 years: the stage takes 40.9 → 35.3 s, 232.5 → 205.7 s
//! and 1,441.9 → 1,179.8 s, 0.86, 0.88 and 0.82 times
//! (release, this machine, one run at a time, against the stage before
//! them).
//! [`climate`] reports the progress [`PROGRESS`] after each model.

pub mod circulation;
pub mod coupling;
pub mod energy_balance;
pub mod insolation;
pub mod moisture;
pub mod ocean;
pub mod sea_surface;

use kuniumi_sphere::SphereGrid;
use kuniumi_world::{FieldError, PlanetParams, Warning, World};

use self::circulation::{Circulation, CirculationParams};
use self::coupling::{Coupled, coupled_sea_surface_with};
use self::energy_balance::{
    EnergyBalanceParams, SUBSTEPS_PER_MONTH, Temperature, monthly_temperature_with,
};
use self::insolation::MONTHS;
use self::moisture::{MAX_ACTIVE_SET_ITERATIONS, Moisture, MoistureParams, monthly_moisture_with};
use self::ocean::OceanCurrents;
use self::sea_surface::{SeaSurface, SeaSurfaceParams};
use crate::stages::crust::SURFACE_HEIGHT;
use crate::{SimError, StageId};

/// The field of the annual-mean surface temperature (K): the mean of the
/// twelve [`TEMPERATURE_MONTHS`].
pub const TEMPERATURE_ANNUAL: &str = "temperature_annual";

/// The fields of the monthly-mean surface temperature (K), January to
/// December: the coupled periodic state of the sea surface with its winds
/// and currents ([`Climate::sea_surface`]) at the height of each cell in the Crust
/// stage's relief (before erosion); over the ocean the sea-surface
/// temperature.
pub const TEMPERATURE_MONTHS: [&str; MONTHS] = [
    "temperature_m01",
    "temperature_m02",
    "temperature_m03",
    "temperature_m04",
    "temperature_m05",
    "temperature_m06",
    "temperature_m07",
    "temperature_m08",
    "temperature_m09",
    "temperature_m10",
    "temperature_m11",
    "temperature_m12",
];

/// The field of the annual-mean precipitation (m/s, as liquid water): the
/// mean of the twelve [`PRECIPITATION_MONTHS`]. The Erosion stage does not
/// use it yet (module documentation, "The Climate stage"; ticket M4-19).
pub const PRECIPITATION_ANNUAL: &str = "precipitation_annual";

/// The fields of the monthly-mean precipitation (m/s, as liquid water),
/// January to December ([`Climate::moisture`]).
pub const PRECIPITATION_MONTHS: [&str; MONTHS] = [
    "precipitation_m01",
    "precipitation_m02",
    "precipitation_m03",
    "precipitation_m04",
    "precipitation_m05",
    "precipitation_m06",
    "precipitation_m07",
    "precipitation_m08",
    "precipitation_m09",
    "precipitation_m10",
    "precipitation_m11",
    "precipitation_m12",
];

/// The field of the annual-mean surface wind towards the east (m/s): the
/// mean of the monthly winds of [`Climate::circulation`].
pub const WIND_EAST: &str = "wind_east";

/// The field of the annual-mean surface wind towards the north (m/s).
pub const WIND_NORTH: &str = "wind_north";

/// The field of the ocean current towards the east (m/s, 0 on the land of
/// the Crust stage's relief): the currents of the annual-mean wind stress
/// ([`Climate::currents`]).
pub const CURRENT_EAST: &str = "current_east";

/// The field of the ocean current towards the north (m/s, 0 on the land of
/// the Crust stage's relief).
pub const CURRENT_NORTH: &str = "current_north";

/// The progress that [`climate`] reports after the energy balance without
/// currents and after the coupled sea surface: the shares of the time at
/// 650,000 cells that end there (184 and 1,109 of 1,185 s, ticket M4-17).
pub const PROGRESS: [f64; 2] = [0.16, 0.94];

/// The climate of a planet: the models of the climate in the design's loop
/// (module documentation, "The Climate stage"), each in its periodic state.
#[derive(Clone, Debug, PartialEq)]
pub struct Climate {
    /// The periodic state of the energy balance without currents (ticket
    /// M4-02): the temperatures of the first year's winds of the coupled
    /// loop.
    pub energy_balance: Temperature,
    /// The monthly pressure and surface winds of the coupled state (tickets
    /// M4-03, M4-17): those of the last year of `sea_surface`, made from
    /// the temperatures that drove it, the year before's or, once the loop
    /// is relaxed, their relaxation (ticket M4-20).
    pub circulation: Circulation,
    /// The currents of the annual-mean wind stress of `circulation` (tickets
    /// M4-04, M4-17).
    pub currents: OceanCurrents,
    /// The sea surface with the heat of `currents` and the monthly Ekman
    /// overturning of `circulation` (its coastal upwelling before ticket
    /// M4-49) with its equatorial thermocline (since ticket M4-52), coupled
    /// with them (tickets M4-05, M4-17, M4-36): the
    /// climate's temperatures. Its `years`, `change_k` and `converged` are
    /// those of the coupled loop.
    pub sea_surface: SeaSurface,
    /// The moisture of the winds of `circulation` over the surface
    /// temperatures of `sea_surface` (ticket M4-06): the climate's
    /// precipitation.
    pub moisture: Moisture,
}

/// The climate of the surface `heights_m` (m, one height per cell of
/// `grid`, on the datum of `sea_level_m`) of the planet `params` (valid):
/// the design's loop (module documentation, "The Climate stage").
/// `progress` receives the fractions of [`PROGRESS`] after the energy
/// balance and after the coupled sea surface.
///
/// # Panics
///
/// As the models: if `heights_m` does not hold one height per cell, or a
/// height or the sea level is not finite.
pub fn climate(
    params: &PlanetParams,
    grid: &SphereGrid,
    heights_m: &[f64],
    sea_level_m: f64,
    progress: &mut dyn FnMut(f64),
) -> Climate {
    climate_with(
        params,
        &ClimateParams::for_planet(params),
        grid,
        heights_m,
        sea_level_m,
        progress,
    )
}

/// The parameters of the models of the climate (ticket M4-60), which
/// [`climate`] takes from the planet ([`ClimateParams::for_planet`]) and
/// the Earth calibration (`kuniumi calibrate --set`) may override.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ClimateParams {
    /// The energy balance without currents, whose periodic state starts the
    /// coupled loop ([`energy_balance::monthly_temperature_with`]):
    /// [`EnergyBalanceParams::for_planet`].
    pub energy_balance: EnergyBalanceParams,
    /// The energy balance of the coupled sea surface, whose albedo also
    /// limits the moisture's evaporation
    /// ([`coupling::coupled_sea_surface_with`],
    /// [`moisture::monthly_moisture_with`]):
    /// [`SeaSurfaceParams::energy_balance`].
    pub sea_surface_balance: EnergyBalanceParams,
    /// The sea surface of the coupled loop: [`SeaSurfaceParams::earth`].
    pub sea_surface: SeaSurfaceParams,
    /// The circulation of the coupled loop:
    /// [`CirculationParams::for_planet`].
    pub circulation: CirculationParams,
    /// The moisture: [`MoistureParams::for_planet`].
    pub moisture: MoistureParams,
}

impl ClimateParams {
    /// The parameters of the planet `params` (valid) with which [`climate`]
    /// runs the models.
    pub fn for_planet(params: &PlanetParams) -> Self {
        Self {
            energy_balance: EnergyBalanceParams::for_planet(params),
            sea_surface_balance: SeaSurfaceParams::energy_balance(params),
            sea_surface: SeaSurfaceParams::earth(),
            circulation: CirculationParams::for_planet(params),
            moisture: MoistureParams::for_planet(params),
        }
    }

    /// The first model, by the name of its field (`"energy_balance"`,
    /// `"sea_surface_balance"`, `"sea_surface"`, `"circulation"`,
    /// `"moisture"`), whose parameters are out of the range its model
    /// accepts; none where every model's are in range (ticket M4-60: the
    /// Earth calibration checks its overrides with it before it runs).
    /// [`ClimateParams::for_planet`] of a valid planet is in range.
    pub fn out_of_range(&self) -> Option<&'static str> {
        [
            ("energy_balance", self.energy_balance.is_valid()),
            ("sea_surface_balance", self.sea_surface_balance.is_valid()),
            ("sea_surface", self.sea_surface.is_valid()),
            ("circulation", self.circulation.is_valid()),
            ("moisture", self.moisture.is_valid()),
        ]
        .into_iter()
        .find(|&(_, valid)| !valid)
        .map(|(model, _)| model)
    }
}

/// [`climate`] with the models' parameters `models` (ticket M4-60): the
/// same loop, and with [`ClimateParams::for_planet`] the same climate, bit
/// for bit. The Earth calibration runs it with its overrides
/// (`kuniumi calibrate --set`).
///
/// # Panics
///
/// As [`climate`]. The models' parameters must be in range
/// ([`ClimateParams::out_of_range`] none): the models' constructors check
/// only some of them, and with others out of range a model may panic later
/// or return a meaningless climate. Parameters in range may still leave no
/// physical climate (an `A` of 1,000 W/m² cools the planet towards 0 K),
/// which panics in a model.
pub fn climate_with(
    params: &PlanetParams,
    models: &ClimateParams,
    grid: &SphereGrid,
    heights_m: &[f64],
    sea_level_m: f64,
    progress: &mut dyn FnMut(f64),
) -> Climate {
    let energy_balance =
        monthly_temperature_with(params, &models.energy_balance, grid, heights_m, sea_level_m);
    progress(PROGRESS[0]);
    let Coupled {
        circulation,
        currents,
        sea_surface,
        ..
    } = coupled_sea_surface_with(
        params,
        grid,
        heights_m,
        sea_level_m,
        &energy_balance,
        (
            &models.sea_surface,
            &models.circulation,
            &models.sea_surface_balance,
        ),
    );
    progress(PROGRESS[1]);
    let moisture = monthly_moisture_with(
        params,
        (&models.moisture, &models.sea_surface_balance),
        grid,
        heights_m,
        sea_level_m,
        &circulation,
        &sea_surface.temperature,
    );
    Climate {
        energy_balance,
        circulation,
        currents,
        sea_surface,
        moisture,
    }
}

impl Climate {
    /// The warnings of the climate (module documentation, "Warnings"): a
    /// message for each model that did not reach its periodic state and for
    /// each kind of solve that did not reach its tolerance, in the order the
    /// models ran; none for a climate whose models all settled. The Climate
    /// stage adds them to the world; the Earth calibration (ticket M4-08),
    /// which runs [`climate`] outside the pipeline, can report them too.
    pub fn warnings(&self) -> Vec<String> {
        let mut warnings = Vec::new();
        warnings.extend(periodic_temperature_warning(
            "the energy balance without currents",
            &self.energy_balance,
            "whose temperatures are kept as the start of the coupled sea surface",
            TRANSITIONS,
        ));
        warnings.extend(currents_warning(&self.currents));
        warnings.extend(periodic_temperature_warning(
            "the sea surface coupled with its winds and currents",
            &self.sea_surface.temperature,
            "whose temperatures, winds and currents are kept as the climate's, with the moisture \
             made from them",
            COUPLED_TRANSITIONS,
        ));
        warnings.extend(moisture_warnings(&self.moisture));
        warnings
    }

    /// The fields of the Climate stage, in the order [`run`] adds them,
    /// with their units: [`TEMPERATURE_ANNUAL`], [`TEMPERATURE_MONTHS`],
    /// [`PRECIPITATION_ANNUAL`], [`PRECIPITATION_MONTHS`], [`WIND_EAST`],
    /// [`WIND_NORTH`], [`CURRENT_EAST`] and [`CURRENT_NORTH`] (module
    /// documentation, "Fields").
    fn fields(self) -> Vec<(&'static str, &'static str, Vec<f64>)> {
        let Self {
            circulation,
            currents,
            sea_surface,
            moisture,
            ..
        } = self;
        let temperature = sea_surface.temperature.surface_k;
        let precipitation = moisture.precipitation_m_s;
        let mut fields = Vec::with_capacity(FIELDS.len());
        fields.push((TEMPERATURE_ANNUAL, "K", annual_mean(&temperature)));
        fields.extend(
            TEMPERATURE_MONTHS
                .into_iter()
                .zip(temperature)
                .map(|(n, v)| (n, "K", v)),
        );
        fields.push((PRECIPITATION_ANNUAL, "m/s", annual_mean(&precipitation)));
        fields.extend(
            PRECIPITATION_MONTHS
                .into_iter()
                .zip(precipitation)
                .map(|(n, v)| (n, "m/s", v)),
        );
        fields.push((WIND_EAST, "m/s", annual_mean(&circulation.wind_east_m_s)));
        fields.push((WIND_NORTH, "m/s", annual_mean(&circulation.wind_north_m_s)));
        fields.push((CURRENT_EAST, "m/s", currents.current_east_m_s));
        fields.push((CURRENT_NORTH, "m/s", currents.current_north_m_s));
        fields
    }
}

/// The transitions in which an energy balance's last year may lie (the
/// end of its warning).
const TRANSITIONS: &str = "an ice front still advancing on a planet with little heat \
                           transport, or a planet near an ice-albedo bifurcation";

/// The transitions in which the coupled sea surface's last year may lie:
/// those of [`TRANSITIONS`], and a coupling that does not settle (ticket
/// M4-17).
const COUPLED_TRANSITIONS: &str = "an ice front still advancing on a planet with little heat \
                                   transport, a planet near an ice-albedo bifurcation, or winds, \
                                   upwelling and currents that keep changing each other";

/// The warning of the energy balance `model` (its name in the message)
/// whose periodic state is `temperature`, if it did not converge; `kept`
/// says what is kept of its last year, `transitions` in what it may lie.
fn periodic_temperature_warning(
    model: &str,
    temperature: &Temperature,
    kept: &str,
    transitions: &str,
) -> Option<String> {
    (!temperature.converged).then(|| {
        format!(
            "{model} did not reach its periodic state in {} years: a monthly-mean sea-level \
             temperature changed by {:.3} K in the last year, {kept}; they may be those of a \
             climate in transition ({transitions})",
            temperature.years, temperature.change_k
        )
    })
}

/// The warning of `currents` if the solve of a basin did not converge: how
/// many of the basins, and the largest relative residual among them.
fn currents_warning(currents: &OceanCurrents) -> Option<String> {
    let failed: Vec<f64> = currents
        .solves
        .iter()
        .filter(|s| !s.converged())
        .map(|s| s.relative_residual)
        .collect();
    let largest = failed.iter().fold(None, |max: Option<f64>, &r| match max {
        Some(m) if m >= r => Some(m),
        _ => Some(r),
    })?;
    Some(format!(
        "the currents of {} of the {} ocean basins did not reach the solver's tolerance (the \
         largest relative residual {largest:.3e}): those currents, and the sea surface and \
         moisture made with them, may be inaccurate",
        failed.len(),
        currents.solves.len()
    ))
}

/// The warnings of `moisture`: its periodic state, its sub-steps whose
/// active set did not settle and its solves that did not converge, in this
/// order, each if it applies.
fn moisture_warnings(moisture: &Moisture) -> Vec<String> {
    let mut warnings = Vec::new();
    if !moisture.converged {
        warnings.push(format!(
            "the moisture did not reach its periodic state in {} years: a monthly-mean column \
             water vapour changed by {:.3e} kg/m^2 in the last year, whose precipitation is kept \
             as the climate's; it may be that of an atmosphere still filling or drying",
            moisture.years, moisture.change_kg_m2
        ));
    }
    if moisture.unsettled_steps > 0 {
        // Every year runs `SUBSTEPS_PER_MONTH` sub-steps a month.
        let substeps = u64::from(moisture.years) * (MONTHS * SUBSTEPS_PER_MONTH) as u64;
        warnings.push(format!(
            "{} of the moisture's {substeps} sub-steps did not settle the active set within \
             {MAX_ACTIVE_SET_ITERATIONS} solves: each kept the set of its last solve, in which a \
             cell below the threshold rains a negative excess",
            moisture.unsettled_steps
        ));
    }
    if moisture.failed_solves > 0 {
        warnings.push(format!(
            "{} of the moisture's monthly potentials, sub-steps and balance steps had a solve \
             that did not reach its tolerance: its precipitation may be inaccurate",
            moisture.failed_solves
        ));
    }
    warnings
}

/// The names of the fields of the Climate stage, in their order.
const FIELDS: [&str; 30] = [
    TEMPERATURE_ANNUAL,
    TEMPERATURE_MONTHS[0],
    TEMPERATURE_MONTHS[1],
    TEMPERATURE_MONTHS[2],
    TEMPERATURE_MONTHS[3],
    TEMPERATURE_MONTHS[4],
    TEMPERATURE_MONTHS[5],
    TEMPERATURE_MONTHS[6],
    TEMPERATURE_MONTHS[7],
    TEMPERATURE_MONTHS[8],
    TEMPERATURE_MONTHS[9],
    TEMPERATURE_MONTHS[10],
    TEMPERATURE_MONTHS[11],
    PRECIPITATION_ANNUAL,
    PRECIPITATION_MONTHS[0],
    PRECIPITATION_MONTHS[1],
    PRECIPITATION_MONTHS[2],
    PRECIPITATION_MONTHS[3],
    PRECIPITATION_MONTHS[4],
    PRECIPITATION_MONTHS[5],
    PRECIPITATION_MONTHS[6],
    PRECIPITATION_MONTHS[7],
    PRECIPITATION_MONTHS[8],
    PRECIPITATION_MONTHS[9],
    PRECIPITATION_MONTHS[10],
    PRECIPITATION_MONTHS[11],
    WIND_EAST,
    WIND_NORTH,
    CURRENT_EAST,
    CURRENT_NORTH,
];

/// The annual mean of twelve monthly values per cell: for each cell the sum
/// of its months in month order, divided by 12. The months are equal
/// twelfths of the orbital period (ticket M4-01), so this is the mean over
/// the year.
fn annual_mean(months: &[Vec<f64>; MONTHS]) -> Vec<f64> {
    (0..months[0].len())
        .map(|i| {
            let mut sum = 0.0;
            for month in months {
                sum += month[i];
            }
            sum / MONTHS as f64
        })
        .collect()
}

/// Runs the Climate stage on `world` (a
/// [`StageFn`](crate::pipeline::StageFn); module documentation, "The
/// Climate stage"): adds its fields, then its warnings
/// ([`Climate::warnings`]) in the stage's name.
///
/// # Errors
///
/// [`SimError::Field`] if the world already has one of the fields; the
/// world (its warnings too) is then unchanged and no progress is reported.
///
/// # Panics
///
/// If the world lacks [`SURFACE_HEIGHT`], which the Crust stage always
/// adds, and as [`climate`].
pub fn run(world: &mut World, progress: &mut dyn FnMut(f64)) -> Result<(), SimError> {
    for name in FIELDS {
        if world.field(name).is_some() {
            return Err(FieldError::Duplicate { name: name.into() }.into());
        }
    }
    let heights_m = match world.field(SURFACE_HEIGHT) {
        Some(field) => &field.values,
        None => panic!("the Climate stage needs the field `{SURFACE_HEIGHT}` of the Crust stage"),
    };
    let climate = climate(
        &world.params,
        &world.grid,
        heights_m,
        world.sea_level_m,
        progress,
    );
    let warnings = climate.warnings();
    for (name, unit, values) in climate.fields() {
        world.add_field(name, unit, values)?;
    }
    world
        .warnings
        .extend(warnings.into_iter().map(|message| Warning {
            stage: StageId::Climate.name().into(),
            message,
        }));
    Ok(())
}

#[cfg(test)]
mod stage_tests;
#[cfg(test)]
mod test_worlds;

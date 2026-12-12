//! Tests of the Climate stage (tickets M4-07 and M4-17):
//!
//! - `the_field_names_are_the_ticket_s`;
//! - `the_stage_composes_the_models`: every field bit for bit against the
//!   models of tickets M4-02 to M4-06 and M4-17 composed by hand, the annual means
//!   recomputed from the months, the names, units, kinds and order;
//! - `the_climate_is_earth_like`: finite, positive temperatures,
//!   non-negative precipitation, still water on land, Earth's global means
//!   and seasons;
//! - `overrides_reach_their_models`: the models' parameters of
//!   `climate_with` (ticket M4-60), on 1,000 cells, and
//!   `parameters_out_of_range_are_named`;
//! - `ice_sheets_cool_the_coupled_state_s_plateau` (ticket M4-62);
//! - `climate_reports_its_progress`, `existing_outputs_leave_the_world_unchanged`,
//!   `the_stage_needs_the_heights`;
//! - `a_climate_that_settles_has_no_warnings` and
//!   `warnings_name_each_model_that_did_not_settle` (ticket M4-16; the
//!   warnings of the planets that do not settle are checked by the bounds
//!   tests of `lib.rs`);
//! - `golden_fingerprints_of_the_climate_stage`.
//!
//! The stage runs once per test process on the Earth-parameter world of
//! seed 1 on 10,000 cells through the Crust stage ([`earth_10k`]), in debug
//! and release builds alike; the composition by hand reuses the runs of
//! [`earth_10k`] and [`earth_coupled_10k`] that the models' own tests share.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;
use std::sync::OnceLock;

use kuniumi_math::rng::fnv1a64;
use kuniumi_math::units::{SECONDS_PER_YEAR, ZERO_CELSIUS_K};
use kuniumi_world::{FieldKind, PlanetParams, Settings, World};

use super::insolation::monthly_insolation;
use super::moisture::{monthly_moisture, monthly_moisture_with};
use super::test_worlds::{earth_10k, earth_coupled_10k};
use super::*;

/// The world of [`earth_10k`] after the Climate stage, and the stage's
/// progress reports, computed once.
fn stage_world() -> &'static (World, Vec<f64>) {
    static WORLD: OnceLock<(World, Vec<f64>)> = OnceLock::new();
    WORLD.get_or_init(|| {
        let mut world = earth_10k().world.clone();
        let mut reports = Vec::new();
        run(&mut world, &mut |f| reports.push(f)).expect("the stage runs");
        (world, reports)
    })
}

/// The values of the field `name` of `world`.
fn values<'a>(world: &'a World, name: &str) -> &'a [f64] {
    &world
        .field(name)
        .unwrap_or_else(|| panic!("no field `{name}`"))
        .values
}

/// The bits of `values`, to compare them exactly.
fn bits(values: &[f64]) -> Vec<u64> {
    values.iter().map(|v| v.to_bits()).collect()
}

/// The mean of twelve monthly values of one cell, as the stage defines it:
/// the sum in month order, divided by 12.
fn mean_of_months(months: &[Vec<f64>; MONTHS], i: usize) -> f64 {
    let mut sum = 0.0;
    for month in months {
        sum += month[i];
    }
    sum / 12.0
}

/// The 30 fields of the stage in their order, with their units.
fn expected_names() -> Vec<(&'static str, &'static str)> {
    let mut names = vec![(TEMPERATURE_ANNUAL, "K")];
    names.extend(TEMPERATURE_MONTHS.iter().map(|&n| (n, "K")));
    names.push((PRECIPITATION_ANNUAL, "m/s"));
    names.extend(PRECIPITATION_MONTHS.iter().map(|&n| (n, "m/s")));
    names.extend([
        (WIND_EAST, "m/s"),
        (WIND_NORTH, "m/s"),
        (CURRENT_EAST, "m/s"),
        (CURRENT_NORTH, "m/s"),
    ]);
    names
}

#[test]
fn the_field_names_are_the_ticket_s() {
    // The monthly names of the ticket, spelt out.
    for k in 0..MONTHS {
        assert_eq!(TEMPERATURE_MONTHS[k], format!("temperature_m{:02}", k + 1));
        assert_eq!(
            PRECIPITATION_MONTHS[k],
            format!("precipitation_m{:02}", k + 1)
        );
    }
    assert_eq!(expected_names().len(), 30);
}

#[test]
fn the_stage_composes_the_models() {
    let (world, _) = stage_world();
    let before = &earth_10k().world;
    let params = PlanetParams::earth();
    let grid = &before.grid;
    let heights = values(before, SURFACE_HEIGHT);
    let z = before.sea_level_m;

    // The fields of the Crust stage and before, the sea level and the
    // stages: unchanged, with `climate` added.
    assert_eq!(&world.fields[..before.fields.len()], &before.fields[..]);
    assert_eq!(world.sea_level_m.to_bits(), z.to_bits());
    assert_eq!(world.stages, before.stages, "the runner records the stage");
    let added: Vec<_> = world.fields[before.fields.len()..]
        .iter()
        .map(|f| (f.name.as_str(), f.unit.as_str(), f.kind))
        .collect();
    let expected: Vec<_> = expected_names()
        .into_iter()
        .map(|(n, u)| (n, u, FieldKind::Quantity))
        .collect();
    assert_eq!(added, expected);

    // The models composed by hand, as the tests of the coupling compose
    // them: the energy balance's periodic state, the coupled state of the
    // sea surface, winds and currents from it, the moisture of its winds
    // over its temperatures.
    let coupled = earth_coupled_10k();
    let (circulation, currents) = (&coupled.circulation, &coupled.currents);
    let sea = &coupled.sea_surface.temperature;
    let moisture = monthly_moisture(&params, grid, heights, z, circulation, sea);

    let n = grid.len();
    for k in 0..MONTHS {
        assert!(
            bits(values(world, TEMPERATURE_MONTHS[k])) == bits(&sea.surface_k[k]),
            "{}",
            TEMPERATURE_MONTHS[k]
        );
        assert!(
            bits(values(world, PRECIPITATION_MONTHS[k])) == bits(&moisture.precipitation_m_s[k]),
            "{}",
            PRECIPITATION_MONTHS[k]
        );
    }
    let annual = |months: &[Vec<f64>; MONTHS]| -> Vec<f64> {
        (0..n).map(|i| mean_of_months(months, i)).collect()
    };
    assert!(bits(values(world, TEMPERATURE_ANNUAL)) == bits(&annual(&sea.surface_k)));
    assert!(
        bits(values(world, PRECIPITATION_ANNUAL)) == bits(&annual(&moisture.precipitation_m_s))
    );
    assert!(bits(values(world, WIND_EAST)) == bits(&annual(&circulation.wind_east_m_s)));
    assert!(bits(values(world, WIND_NORTH)) == bits(&annual(&circulation.wind_north_m_s)));
    assert!(bits(values(world, CURRENT_EAST)) == bits(&currents.current_east_m_s));
    assert!(bits(values(world, CURRENT_NORTH)) == bits(&currents.current_north_m_s));
    // Over the ocean the surface temperature is the sea-surface
    // temperature, bit for bit (ticket M4-05): no field of its own.
    for (surface, sea_level) in sea.surface_k.iter().zip(&sea.sea_level_k) {
        for ((s, l), h) in surface.iter().zip(sea_level).zip(heights) {
            if *h <= z {
                assert_eq!(s.to_bits(), l.to_bits());
            }
        }
    }
}

/// The area-weighted mean of `values` over the cells whose sine of latitude
/// passes `keep`.
fn area_mean(world: &World, values: &[f64], keep: impl Fn(f64) -> bool) -> f64 {
    let (mut sum, mut area) = (0.0, 0.0);
    for (i, v) in values.iter().enumerate() {
        let a = world.grid.area_sr(i as u32);
        if keep(world.grid.position(i as u32).z) {
            sum += a * v;
            area += a;
        }
    }
    sum / area
}

#[test]
fn the_climate_is_earth_like() {
    let (world, _) = stage_world();
    let heights = values(world, SURFACE_HEIGHT);
    let z = world.sea_level_m;
    for (name, _) in expected_names() {
        let v = values(world, name);
        assert!(v.iter().all(|x| x.is_finite()), "{name}");
        if name.starts_with("temperature") {
            assert!(v.iter().all(|&t| t > 0.0), "{name}");
        }
        if name.starts_with("precipitation") {
            assert!(v.iter().all(|&p| p >= 0.0), "{name}");
        }
    }
    for name in [CURRENT_EAST, CURRENT_NORTH] {
        let v = values(world, name);
        for (i, (c, h)) in v.iter().zip(heights).enumerate() {
            if *h > z {
                assert_eq!(c.to_bits(), 0, "{name} on land, cell {i}");
            }
        }
    }
    // Earth's global means: the calibration's 288 K (M4-05 and M4-17,
    // 40,000 cells; the coupled state of this 10,000-cell world 289.02 K in
    // the prototype of ticket M4-17, the chain of M4-07 288.98 K) and about
    // 1 m/yr (M4-06; the prototype 0.958 m/yr on this world; 0.833 m/yr
    // since the energy limit of the evaporation of ticket M4-13, 0.908
    // before it). Since the parameters tuned on Earth's relief (ticket
    // M4-61), no longer fitted on this world: 287.283 K and 0.872 m/yr,
    // within the same bounds; with the ice sheets and the `A` of ticket
    // M4-62, 288.033 K and 0.905 m/yr.
    let mean_k = area_mean(world, values(world, TEMPERATURE_ANNUAL), |_| true);
    let rain_m_yr =
        area_mean(world, values(world, PRECIPITATION_ANNUAL), |_| true) * SECONDS_PER_YEAR;
    println!("mean surface temperature {mean_k:.3} K, precipitation {rain_m_yr:.4} m/yr");
    assert!((mean_k - 288.0).abs() <= 1.5, "{mean_k}");
    assert!((0.8..=1.2).contains(&rain_m_yr), "{rain_m_yr}");
    // The seasons: the southern summer is January, the northern July.
    let s30 = -(PI / 6.0).sin();
    let n30 = (PI / 6.0).sin();
    let south = |m: &str| area_mean(world, values(world, m), |sin_lat| sin_lat < s30);
    let north = |m: &str| area_mean(world, values(world, m), |sin_lat| sin_lat > n30);
    let (jan, jul) = (TEMPERATURE_MONTHS[0], TEMPERATURE_MONTHS[6]);
    println!(
        "south of 30° S: January {:.2} K, July {:.2} K; north of 30° N: January {:.2} K, July {:.2} K",
        south(jan),
        south(jul),
        north(jan),
        north(jul)
    );
    assert!(south(jan) > south(jul));
    assert!(north(jan) < north(jul));
}

/// A 1,000-cell Earth world through the Crust stage.
fn small_world() -> World {
    let settings = Settings {
        cells: 1_000,
        allow_partial: true,
        ..Settings::default()
    };
    crate::generate_through_crust(&PlanetParams::earth(), &settings, 1).expect("a partial world")
}

/// The climate of [`small_world`] and the progress that [`climate`]
/// reported, computed once.
fn small_climate() -> &'static (Climate, Vec<f64>) {
    static CLIMATE: OnceLock<(Climate, Vec<f64>)> = OnceLock::new();
    CLIMATE.get_or_init(|| {
        let world = small_world();
        let mut reports = Vec::new();
        let result = climate(
            &world.params,
            &world.grid,
            values(&world, SURFACE_HEIGHT),
            world.sea_level_m,
            &mut |f| reports.push(f),
        );
        (result, reports)
    })
}

#[test]
fn overrides_reach_their_models() {
    // Ticket M4-60, on the Earth-parameter world of seed 1 on 1,000 cells:
    // `climate_with` with the moisture's gust speed overridden keeps every
    // model before the moisture bit for bit (the moisture does not feed
    // back) and its moisture is `monthly_moisture_with` of that gust speed
    // over the same winds and temperatures, which differs from the
    // climate's; with the coupled state's `A` lowered by 5 W/m² the energy
    // balance without currents (its own parameters) stays bit for bit and
    // the coupled state warms by more than 1 K. The sea surface's air–sea
    // exchange and the circulation's thermal depth each change the coupled
    // state (the sea surface, and the circulation) and leave the energy
    // balance without currents bit for bit; a brighter ice of the coupled
    // state's energy balance reaches the moisture's energy limit: its
    // moisture is `monthly_moisture_with` of that energy balance over its
    // own winds and temperatures, not of the energy balance without
    // currents (whose ice is not brighter, and whose other albedos differ
    // since ticket M4-61). The energy balance without
    // currents takes its own parameters: with its `A` lowered by 5 W/m² it
    // is `monthly_temperature_with` of them and differs from the climate's.
    // (`climate_with` of
    // `ClimateParams::for_planet` is the Climate stage's climate, which
    // `the_stage_composes_the_models` checks against the models.)
    let params = PlanetParams::earth();
    let settings = Settings {
        cells: 1_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 1).expect("a partial world");
    let grid = &world.grid;
    let heights = values(&world, SURFACE_HEIGHT);
    let z = world.sea_level_m;
    let run = |models: &ClimateParams| climate_with(&params, models, grid, heights, z, &mut |_| {});
    let earth = ClimateParams::for_planet(&params);
    let plain = climate(&params, grid, heights, z, &mut |_| {});

    let gusty = ClimateParams {
        moisture: MoistureParams {
            gust_speed_m_s: 2.0,
            ..earth.moisture
        },
        ..earth
    };
    let wet = run(&gusty);
    assert_eq!(wet.energy_balance, plain.energy_balance);
    assert_eq!(wet.circulation, plain.circulation);
    assert_eq!(wet.currents, plain.currents);
    assert_eq!(wet.sea_surface, plain.sea_surface);
    let by_hand = monthly_moisture_with(
        &params,
        (&gusty.moisture, &gusty.sea_surface_balance),
        grid,
        heights,
        z,
        &plain.circulation,
        &plain.sea_surface.temperature,
    );
    assert_eq!(wet.moisture, by_hand);
    assert_ne!(
        wet.moisture.precipitation_m_s,
        plain.moisture.precipitation_m_s
    );

    let warm = run(&ClimateParams {
        sea_surface_balance: EnergyBalanceParams {
            olr_at_freezing_w_m2: earth.sea_surface_balance.olr_at_freezing_w_m2 - 5.0,
            ..earth.sea_surface_balance
        },
        ..earth
    });
    assert_eq!(warm.energy_balance, plain.energy_balance);
    let mean = |c: &Climate| {
        let annual = annual_mean(&c.sea_surface.temperature.surface_k);
        let (mut sum, mut area) = (0.0, 0.0);
        for (i, t) in annual.iter().enumerate() {
            sum += grid.area_sr(i as u32) * t;
            area += grid.area_sr(i as u32);
        }
        sum / area
    };
    println!(
        "mean surface {:.3} K, with A − 5 W/m² {:.3} K",
        mean(&plain),
        mean(&warm)
    );
    assert!(mean(&warm) > mean(&plain) + 1.0);

    let exchange = run(&ClimateParams {
        sea_surface: SeaSurfaceParams {
            air_sea_coupling_w_m2_k: 15.0,
            ..earth.sea_surface
        },
        ..earth
    });
    assert_eq!(exchange.energy_balance, plain.energy_balance);
    assert_ne!(
        exchange.sea_surface.temperature,
        plain.sea_surface.temperature
    );
    let shallow = run(&ClimateParams {
        circulation: CirculationParams {
            thermal_depth: 0.2,
            ..earth.circulation
        },
        ..earth
    });
    assert_eq!(shallow.energy_balance, plain.energy_balance);
    assert_ne!(shallow.circulation, plain.circulation);

    let bright = ClimateParams {
        sea_surface_balance: EnergyBalanceParams {
            ice_albedo: 0.65,
            ..earth.sea_surface_balance
        },
        ..earth
    };
    let icy = run(&bright);
    assert_eq!(icy.energy_balance, plain.energy_balance);
    let moisture_of = |balance: &EnergyBalanceParams| {
        monthly_moisture_with(
            &params,
            (&bright.moisture, balance),
            grid,
            heights,
            z,
            &icy.circulation,
            &icy.sea_surface.temperature,
        )
    };
    assert_eq!(icy.moisture, moisture_of(&bright.sea_surface_balance));
    assert_ne!(icy.moisture, moisture_of(&bright.energy_balance));

    let start = EnergyBalanceParams {
        olr_at_freezing_w_m2: earth.energy_balance.olr_at_freezing_w_m2 - 5.0,
        ..earth.energy_balance
    };
    let started = run(&ClimateParams {
        energy_balance: start,
        ..earth
    });
    assert_eq!(
        started.energy_balance,
        monthly_temperature_with(&params, &start, grid, heights, z)
    );
    assert_ne!(started.energy_balance, plain.energy_balance);
}

#[test]
fn ice_sheets_cool_the_coupled_state_s_plateau() {
    // Ticket M4-62, on the Earth-parameter world of seed 1 on 1,000 cells
    // with a plateau 3,000 m above the sea poleward of 70° S: with the
    // coupled state's ice sheets (the defaults) the energy balance without
    // currents is that of the coupled state without them (its albedo the
    // snow's, no inversion) bit for bit, the plateau is an ice sheet (its
    // warmest month at or below T_f), colder in the annual mean, and in the
    // polar night (no sunlight in July, so `w` = 1) its reported surface
    // lies `k z` below `T − Γ z` (full snow, a whole ice sheet); without
    // them the reported surface is `T − Γ z` bit for bit. The column itself
    // (the sea-level temperature) is colder under the ice sheets' albedo
    // (both without the inversion), and warmer with the inversion than
    // without it (`k` = 0 with the same albedo), whose surface emits less
    // than the column would, so that the plateau emits less in the annual
    // mean (ticket M4-69). And the loop sets the ice sheets each year: from
    // a start whose plateau is 60 K warmer, so that its first year has no
    // ice sheet
    // (and set once, none would follow), it reaches the plateau's periodic
    // state of the run from the energy balance's start within 0.05 K.
    let params = PlanetParams::earth();
    let settings = Settings {
        cells: 1_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 1).expect("a partial world");
    let grid = &world.grid;
    let z = world.sea_level_m;
    let plateau: Vec<usize> = (0..grid.len())
        .filter(|&i| grid.position(i as u32).z < -(70.0_f64.to_radians().sin()))
        .collect();
    let mut heights = values(&world, SURFACE_HEIGHT).to_vec();
    for &i in &plateau {
        heights[i] = z + 3000.0;
    }
    let run =
        |models: &ClimateParams| climate_with(&params, models, grid, &heights, z, &mut |_| {});
    let earth = ClimateParams::for_planet(&params);
    let sheets = run(&earth);
    let bare = ClimateParams {
        sea_surface_balance: EnergyBalanceParams {
            ice_sheet_albedo: earth.sea_surface_balance.ice_albedo,
            ice_sheet_inversion_k_m: 0.0,
            ..earth.sea_surface_balance
        },
        ..earth
    };
    let without = run(&bare);
    assert_eq!(sheets.energy_balance, without.energy_balance);
    let p = earth.sea_surface_balance;
    // The inversion lowers the reported surface, which emits as cold, so
    // the column under it keeps more heat (ticket M4-69).
    let flat = run(&ClimateParams {
        sea_surface_balance: EnergyBalanceParams {
            ice_sheet_inversion_k_m: 0.0,
            ..p
        },
        ..earth
    });
    assert_ne!(
        flat.sea_surface.temperature.surface_k,
        sheets.sea_surface.temperature.surface_k
    );
    let warmer = plateau
        .iter()
        .map(|&i| {
            mean_of_months(&sheets.sea_surface.temperature.sea_level_k, i)
                - mean_of_months(&flat.sea_surface.temperature.sea_level_k, i)
        })
        .sum::<f64>()
        / plateau.len() as f64;
    // The annual emission of the plateau, Budyko's law at the reported
    // surface within the law's range (the inversion `(T − Γ z) − T_s`).
    let emission = |c: &Climate| -> f64 {
        let t = &c.sea_surface.temperature;
        let (a, b, lapse) = (p.olr_at_freezing_w_m2, p.olr_slope_w_m2_k, p.lapse_rate_k_m);
        let mut sum = 0.0;
        for &i in &plateau {
            for k in 0..MONTHS {
                let sea = t.sea_level_k[k][i];
                let inversion = (sea - lapse * 3000.0) - t.surface_k[k][i];
                let within = EnergyBalanceParams::ice_sheet_emission_share(sea);
                sum += a + b * (sea - ZERO_CELSIUS_K) - within * b * inversion;
            }
        }
        sum / (MONTHS * plateau.len()) as f64
    };
    let (emitted, emitted_flat) = (emission(&sheets), emission(&flat));
    assert!(p.ice_sheet_albedo > p.ice_albedo && p.ice_sheet_inversion_k_m > 0.0);
    let lapse = p.lapse_rate_k_m;
    let t = &sheets.sea_surface.temperature;
    let insolation = monthly_insolation(&params, grid);
    let (mut colder, mut column, mut dark) = (0.0, 0.0, 0);
    for &i in &plateau {
        column += mean_of_months(&without.sea_surface.temperature.sea_level_k, i)
            - mean_of_months(&flat.sea_surface.temperature.sea_level_k, i);
        let warmest = (0..MONTHS)
            .map(|k| t.sea_level_k[k][i] - lapse * 3000.0)
            .fold(f64::NEG_INFINITY, f64::max);
        assert!(warmest <= p.frozen_temperature_k, "cell {i}: {warmest} K");
        colder += mean_of_months(&without.sea_surface.temperature.surface_k, i)
            - mean_of_months(&t.surface_k, i);
        let july = 6;
        if insolation[july][i] == 0.0 {
            dark += 1;
            let column = t.sea_level_k[july][i] - lapse * 3000.0;
            let inversion = p.ice_sheet_inversion_k_m * 3000.0;
            assert!(
                (column - t.surface_k[july][i] - inversion).abs() < 1e-9,
                "cell {i}: {} K below the column, {inversion} K",
                column - t.surface_k[july][i]
            );
        }
    }
    let colder = colder / plateau.len() as f64;
    let column = column / plateau.len() as f64;
    println!(
        "{} plateau cells, {dark} dark in July, {colder:.2} K colder in the annual mean, \
         the column {column:.2} K under the albedo; the inversion's emission {warmer:.2} K \
         warmer, the plateau emitting {emitted:.2} W/m² against {emitted_flat:.2}",
        plateau.len()
    );
    assert!(dark > 0 && colder > 3.0, "{colder} K");
    assert!(column > 1.0, "{column} K");
    assert!(warmer > 2.0, "{warmer} K");
    assert!(
        emitted < emitted_flat,
        "{emitted} against {emitted_flat} W/m²"
    );
    // From a warm start, the ice sheets of the years.
    let mut warm = sheets.energy_balance.clone();
    for month in warm.sea_level_k.iter_mut().chain(warm.surface_k.iter_mut()) {
        for &i in &plateau {
            month[i] += 60.0;
        }
    }
    let balance = super::energy_balance::EnergyBalance::new(
        &p,
        grid,
        &heights,
        z,
        params.orbital_period_s,
        &super::insolation::monthly_zenith_cosine(&params, grid),
    );
    let first = balance.ice_sheet_shares(&warm.sea_level_k);
    assert!(plateau.iter().all(|&i| first[i] == 0.0));
    let later = coupled_sea_surface_with(
        &params,
        grid,
        &heights,
        z,
        &warm,
        (&earth.sea_surface, &earth.circulation, &p),
    );
    assert!(later.sea_surface.temperature.converged);
    let mut worst = 0.0_f64;
    for &i in &plateau {
        let d = mean_of_months(&later.sea_surface.temperature.sea_level_k, i)
            - mean_of_months(&t.sea_level_k, i);
        worst = worst.max(d.abs());
    }
    println!("from the warm start the plateau within {worst:.2e} K");
    assert!(worst <= 0.05, "{worst} K");
    let bare_t = &without.sea_surface.temperature;
    for k in 0..MONTHS {
        for (i, &h) in heights.iter().enumerate() {
            let height = if h > z { h - z } else { 0.0 };
            let column = bare_t.sea_level_k[k][i] - lapse * height;
            assert_eq!(
                bare_t.surface_k[k][i].to_bits(),
                column.to_bits(),
                "month {k}, cell {i}"
            );
        }
    }
}

#[test]
fn parameters_out_of_range_are_named() {
    // Ticket M4-60: `ClimateParams::out_of_range` names the first model
    // whose parameters its model does not accept; none for Earth's.
    let earth = ClimateParams::for_planet(&PlanetParams::earth());
    assert_eq!(earth.out_of_range(), None);
    let b = earth.sea_surface_balance;
    let cases = [
        (
            ClimateParams {
                energy_balance: EnergyBalanceParams {
                    olr_slope_w_m2_k: 0.0,
                    ..earth.energy_balance
                },
                ..earth
            },
            "energy_balance",
        ),
        (
            ClimateParams {
                sea_surface_balance: EnergyBalanceParams {
                    ice_albedo: 1.5,
                    ..b
                },
                ..earth
            },
            "sea_surface_balance",
        ),
        (
            // An ice-free albedo above 1 at the darkest zenith angle.
            ClimateParams {
                sea_surface_balance: EnergyBalanceParams {
                    land_albedo: 0.9,
                    ..b
                },
                ..earth
            },
            "sea_surface_balance",
        ),
        (
            ClimateParams {
                sea_surface_balance: EnergyBalanceParams {
                    frozen_temperature_k: b.melting_temperature_k,
                    ..b
                },
                ..earth
            },
            "sea_surface_balance",
        ),
        (
            ClimateParams {
                sea_surface_balance: EnergyBalanceParams {
                    inversion_transport_factor: 0.0,
                    ..b
                },
                ..earth
            },
            "sea_surface_balance",
        ),
        (
            ClimateParams {
                sea_surface_balance: EnergyBalanceParams {
                    diffusion_w_m2_k: f64::NAN,
                    ..b
                },
                ..earth
            },
            "sea_surface_balance",
        ),
        (
            ClimateParams {
                sea_surface: SeaSurfaceParams {
                    air_sea_coupling_w_m2_k: 0.0,
                    ..earth.sea_surface
                },
                ..earth
            },
            "sea_surface",
        ),
        (
            ClimateParams {
                circulation: CirculationParams {
                    thermal_depth: -0.1,
                    ..earth.circulation
                },
                ..earth
            },
            "circulation",
        ),
        (
            ClimateParams {
                moisture: MoistureParams {
                    recycling_fraction: 1.5,
                    ..earth.moisture
                },
                ..earth
            },
            "moisture",
        ),
    ];
    for (models, model) in cases {
        assert_eq!(models.out_of_range(), Some(model), "{models:?}");
    }
}

#[test]
fn climate_reports_its_progress() {
    let (result, reports) = small_climate();
    assert_eq!(reports, &PROGRESS);
    assert!(result.energy_balance.converged && result.sea_surface.temperature.converged);
    // The stage passes them on.
    let (_, stage_reports) = stage_world();
    assert_eq!(stage_reports, &PROGRESS);
}

#[test]
fn a_climate_that_settles_has_no_warnings() {
    // Earth on 1,000 cells (seed 1): every model periodic, every solve
    // converged (the scratch tool of ticket M4-16).
    let (result, _) = small_climate();
    assert!(result.energy_balance.converged);
    assert!(result.sea_surface.temperature.converged);
    assert!(result.moisture.converged);
    assert_eq!(
        (
            result.moisture.unsettled_steps,
            result.moisture.failed_solves
        ),
        (0, 0)
    );
    assert!(result.currents.solves.iter().all(|s| s.converged()));
    assert_eq!(result.warnings(), Vec::<String>::new());
    // Nor does the stage add any to the 10,000-cell Earth world.
    let (world, _) = stage_world();
    assert_eq!(world.warnings, []);
}

/// The six messages of [`Climate::warnings`] for the flags that
/// `warnings_name_each_model_that_did_not_settle` sets, written out by hand
/// from the ticket (M4-16, "The Climate stage's warnings"; the energy
/// balance's and the sea surface's as ticket M4-17 renamed them, the
/// moisture's solves with the balance steps of ticket M4-22), in their
/// order.
const UNSETTLED_MESSAGES: [&str; 6] = [
    "the energy balance without currents did not reach its periodic state in 100 years: a \
     monthly-mean sea-level temperature changed by 11.500 K in the last year, whose \
     temperatures are kept as the start of the coupled sea surface; they may be those of a \
     climate in transition (an ice front still advancing on a planet with little heat \
     transport, or a planet near an ice-albedo bifurcation)",
    "the currents of 2 of the 3 ocean basins did not reach the solver's tolerance (the \
     largest relative residual 3.200e-9): those currents, and the sea surface and moisture \
     made with them, may be inaccurate",
    "the sea surface coupled with its winds and currents did not reach its periodic state in \
     100 years: a monthly-mean sea-level temperature changed by 7.405 K in the last year, \
     whose temperatures, winds and currents are kept as the climate's, with the moisture made \
     from them; they may be those of a climate in transition (an ice front still advancing on \
     a planet with little heat transport, a planet near an ice-albedo bifurcation, or winds, \
     upwelling and currents that keep changing each other)",
    "the moisture did not reach its periodic state in 10 years: a monthly-mean column water \
     vapour changed by 2.006e-6 kg/m^2 in the last year, whose precipitation is kept as the \
     climate's; it may be that of an atmosphere still filling or drying",
    "3 of the moisture's 480 sub-steps did not settle the active set within 50 solves: each \
     kept the set of its last solve, in which a cell below the threshold rains a negative \
     excess",
    "2 of the moisture's monthly potentials, sub-steps and balance steps had a solve that did \
     not reach its tolerance: its precipitation may be inaccurate",
];

#[test]
fn warnings_name_each_model_that_did_not_settle() {
    use crate::operators::Solve;

    let (settled, _) = small_climate();
    // Each condition of the ticket, set by hand on the settled climate:
    // the energy balance after 100 years (Earth at 1,296 W/m², ticket
    // M4-02: 11.5 K), two of three basins at the solver's limit (the
    // larger failing residual second, the converged basin's larger than
    // both: the message takes the largest of the failing ones), the sea
    // surface after 100 years (corner 57 of the bounds tests: 7.4052 K),
    // the moisture after 10 years (corner 17: 2.006e-6 kg/m²), 3 sub-steps
    // unsettled and 2 solves failed.
    let edits: [fn(&mut Climate); 6] = [
        |c| {
            c.energy_balance.years = 100;
            c.energy_balance.change_k = 11.5;
            c.energy_balance.converged = false;
        },
        |c| {
            c.currents.solves = vec![
                Solve::new(12, 9e-9, true),
                Solve::new(20_000, 1.5e-9, false),
                Solve::new(20_000, 3.2e-9, false),
            ];
        },
        |c| {
            let t = &mut c.sea_surface.temperature;
            t.years = 100;
            t.change_k = 7.4052;
            t.converged = false;
        },
        |c| {
            c.moisture.years = 10;
            c.moisture.change_kg_m2 = 2.006e-6;
            c.moisture.converged = false;
        },
        |c| {
            // Of 10 years, alone too: 480 sub-steps.
            c.moisture.years = 10;
            c.moisture.unsettled_steps = 3;
        },
        |c| c.moisture.failed_solves = 2,
    ];
    // Each alone gives its message alone.
    for (edit, message) in edits.iter().zip(UNSETTLED_MESSAGES) {
        let mut climate = settled.clone();
        edit(&mut climate);
        assert_eq!(climate.warnings(), [message]);
    }
    // All together, the six in the order the models ran.
    let mut climate = settled.clone();
    for edit in edits {
        edit(&mut climate);
    }
    assert_eq!(climate.warnings(), UNSETTLED_MESSAGES);
}

#[test]
fn existing_outputs_leave_the_world_unchanged() {
    for (name, _) in expected_names() {
        let mut world = small_world();
        world
            .add_field(name, "", vec![0.0; world.grid.len()])
            .expect("a new field");
        let before = world.clone();
        let mut reports = 0;
        let result = run(&mut world, &mut |_| reports += 1);
        assert_eq!(
            result,
            Err(SimError::Field(FieldError::Duplicate { name: name.into() }))
        );
        // The fields, the stages and the warnings (none added).
        assert_eq!(world, before, "{name}");
        assert_eq!(reports, 0, "{name}");
    }
}

#[test]
#[should_panic(expected = "the Climate stage needs the field `surface_height` of the Crust stage")]
fn the_stage_needs_the_heights() {
    let mut world = small_world();
    world.fields.retain(|f| f.name != SURFACE_HEIGHT);
    let _ = run(&mut world, &mut |_| {});
}

#[test]
fn golden_fingerprints_of_the_climate_stage() {
    // The Earth world of seed 1 at 10,000 cells after the Climate stage:
    // FNV-1a over the bits of each field's values (f64, little-endian). A
    // change means that the same world has another climate. Recorded by
    // ticket M4-07 after the other tests of this file passed and the maps
    // of out/M4-07 were viewed, and again by ticket M4-15 (the balance step
    // after each year: Earth's temperatures within the periodic tolerance
    // of their periodic state, world-breaking) after the other tests passed
    // and the maps of out/M4-15 were viewed, and by ticket M4-17 (the
    // coupled state of the sea surface, winds and currents, world-breaking)
    // after the other tests passed and the maps of out/M4-17 were viewed,
    // and by ticket M4-21 (the thermal equator as the warm centre,
    // world-breaking) after the other tests passed and the maps of
    // out/M4-21 were viewed; `kuniumi generate` writes the same values (the
    // CLI's golden test). The
    // temperatures, winds and currents are those of the coupled state of
    // `coupling::tests` on this world.
    let (world, _) = stage_world();
    let fingerprints: Vec<(&str, u64)> = GOLDEN_FINGERPRINTS
        .iter()
        .map(|&(name, _)| {
            let bytes: Vec<u8> = values(world, name)
                .iter()
                .flat_map(|v| v.to_bits().to_le_bytes())
                .collect();
            (name, fnv1a64(&bytes))
        })
        .collect();
    for (name, fingerprint) in &fingerprints {
        println!("    (\"{name}\", {fingerprint:#018X}),");
    }
    let names: Vec<&str> = expected_names().into_iter().map(|(n, _)| n).collect();
    let golden: Vec<&str> = GOLDEN_FINGERPRINTS.iter().map(|&(n, _)| n).collect();
    assert_eq!(golden, names);
    assert_eq!(fingerprints, GOLDEN_FINGERPRINTS);
}

/// The fingerprints of `golden_fingerprints_of_the_climate_stage`.
/// Recorded again in ticket M4-10 (the zenith angle law of the albedo,
/// world-breaking) after the other tests passed and the images of out/M4-10
/// were viewed, in ticket M4-24 (the balance step's sunlight at the
/// sub-steps' mean temperatures, world-breaking; every field changed)
/// after the other tests passed and the images of out/M4-24 were viewed,
/// and in ticket M4-25 (the basins' solve preconditioned by the multigrid,
/// world-breaking; every field changed, `temperature_annual` was
/// 0xBDF5_F6C7_C7AE_E0D9) after the other tests passed and the images of
/// out/M4-25 were viewed, and in ticket M4-11 (sea ice in the energy
/// balance and the sea surface, with `A` and `D` fitted again,
/// world-breaking; every field changed, `temperature_annual` was
/// 0xE118_ADB5_E7E7_8BE5) after the other tests passed and the images of
/// out/M4-11 were viewed.
/// Recorded again in ticket M4-28 (the sea's ramp from its freezing point
/// and the winter inversion, with `A` and `D` fitted again;
/// world-breaking; every field changed, `temperature_annual` was
/// 0x65DA_5367_455B_CCFA) after the other tests passed and the images
/// of out/M4-28 were viewed.
/// Recorded again in ticket M4-29 (the extrapolation of the year's change
/// and the final extrapolation; world-breaking; every field changed,
/// `temperature_annual` was 0x3692_E30A_F068_FE12) after the other tests passed and the
/// images of out/M4-29 were viewed.
/// Recorded again in ticket M4-30 (the month's hierarchy under ice, the year
/// before's prediction of the sub-steps and the return inside BiCGSTAB:
/// Earth's fields move within the solvers' tolerance; world-breaking;
/// every field changed, `temperature_annual` was 0x64F4_0C7F_9CB1_2D8F) after the
/// other tests passed and the images of out/M4-30 were viewed.
/// Recorded again in ticket M4-31 (the balance step adds no sea ice by its
/// shift: Earth's fields move within the solvers' tolerance; world-breaking;
/// every field changed, `temperature_annual` was 0x10E2_86D9_B33A_AECF) after the
/// other tests passed and the images of out/M4-31 were viewed.
/// Recorded again in ticket M4-32 (the partial years of the frozen seas and
/// the final extrapolation's second try: the coupled state of the sea
/// surface, whose start the energy balance's state drives, within the
/// solvers' tolerance; world-breaking; every field changed,
/// `temperature_annual` was 0x26D9_A98D_4A59_BEE2) after the other tests
/// passed and the images of out/M4-32 were viewed.
/// Recorded again in ticket M4-33 (the partial years of the sea surface's
/// frozen seas in the coupled loop: its state within its tolerance;
/// world-breaking; every field changed, `temperature_annual` was
/// 0xB4C6_E82C_83E6_4DCB) after the other tests passed and the images of
/// out/M4-33 were viewed.
/// Recorded again in ticket M4-34 (the partial years' slow mode and the
/// final extrapolation's second try above a ninth of the tolerance:
/// the coupled state within its tolerance; world-breaking; every field
/// changed, `temperature_annual` was 0xBA5E_3AD9_5C66_7E1B) after the
/// other tests passed and the images of out/M4-34 were viewed.
/// Recorded again in ticket M4-37 (the sea surface's mixed layer in the
/// stage, with the winter inversion on land only, `A` and `D` fitted again
/// and the gust speed lowered to 1.5 m/s; world-breaking; every field
/// changed, `temperature_annual` was 0xBA25_D178_4AF5_7F35) after the other
/// tests passed and the maps of out/M4-37 were viewed.
/// Recorded again in ticket M4-38 (the partial years of the two layers'
/// frozen seas: the coupled state within its tolerance; world-breaking;
/// every field changed, `temperature_annual` was 0x7958_D7DA_2161_DB18)
/// after the other tests passed and the maps of out/M4-38 were viewed.
/// Recorded again in ticket M4-49 (the Climate stage with the Ekman
/// overturning, its loop accelerated from its stall, and `A` and `D` fitted
/// again; world-breaking; every field changed, `temperature_annual` was
/// 0x5394_E4A1_D8A0_CC09; ticket M4-43's implementation, whose loop did not
/// stall, recorded 0x2845_A0B1_D047_7252) after the other tests passed and
/// the maps of out/M4-49 were viewed.
/// Recorded again in ticket M4-52 (the Climate stage with the equatorial
/// easterly and the thermocline, `A`, `D` and the gust speed fitted again;
/// world-breaking; every field changed, `temperature_annual` was
/// 0xD14C_909B_3147_80BE) after the other tests passed and the maps of out/M4-52
/// were viewed.
/// Recorded again in ticket M4-51 (the balance step's sunlight without the
/// land's snow feedback; world-breaking; every field changed,
/// `temperature_annual` was 0x3AA9_0CBC_D0D4_A511) after the other tests
/// passed and the maps of out/M4-51 were viewed.
/// Recorded again in ticket M4-56 (the coupled loop's acceleration without
/// the land's start and with the step's damping released once accelerated;
/// world-breaking; every field changed, `temperature_annual` was
/// 0x3F7A_A1A4_EA8E_10DD) after the other tests passed and the maps of out/M4-56
/// were viewed.
/// Recorded again in ticket M4-54 (the lateral mixing of the sea surface's
/// mixed layer; world-breaking; every field changed, `temperature_annual`
/// was 0x37B0_A464_A7B0_CB83) after the other tests passed and the maps of
/// out/M4-54 were viewed.
/// Recorded again in ticket M4-58 (the stable column of the sea surface,
/// which on this world caps no open water and only changes Newton's path,
/// the monthly sea-level temperatures moving by at most 3.8 × 10⁻¹² K;
/// world-breaking; every field changed,
/// `temperature_annual` was 0x4247_4563_71AD_24D5) after the other tests
/// passed and the maps of out/M4-58 were viewed.
/// Recorded again in ticket M4-13 (the energy limit of the moisture's
/// evaporation; world-breaking; the precipitation's thirteen fields changed,
/// `precipitation_annual` was 0x48C6_7269_B0A3_5383, the temperatures,
/// winds and currents unchanged) after the other tests passed and the maps
/// of out/M4-13 were viewed.
/// Recorded again in ticket M4-61 (the values tuned on Earth's relief as the
/// defaults of the coupled state's energy balance, `γ` and the moisture;
/// world-breaking; every field changed, `temperature_annual` was
/// 0x302F_58C7_33AE_EC7A) after the other tests passed and the maps of
/// out/M4-61/world were viewed.
/// Recorded again in ticket M4-62 (the coupled state's ice sheets, their inversion capped at
/// 25 K, and its `A` of 208.25 W/m²;
/// world-breaking; every field changed, `temperature_annual` was
/// 0x49BC_44E6_895A_F3C9) after the other tests passed and the maps of
/// out/M4-62/world were viewed.
/// Recorded again in ticket M4-69 (the ice sheets' emission at their
/// reported surface within the linear law's range, their `k` of 6.5 K/km and
/// the coupled state's `A` of 209.0 W/m²; world-breaking; every field
/// changed, `temperature_annual` was 0x5AAC_F892_E4C9_5667) after the other tests
/// passed and the maps of out/M4-69/world were viewed.
const GOLDEN_FINGERPRINTS: [(&str, u64); 30] = [
    ("temperature_annual", 0x2B97_A61E_0075_7485),
    ("temperature_m01", 0xEB96_BA57_112B_1FA0),
    ("temperature_m02", 0x7BB0_6832_7367_AF8E),
    ("temperature_m03", 0xEC5E_AE02_3758_5DAB),
    ("temperature_m04", 0xAA64_2300_989E_2C3E),
    ("temperature_m05", 0x4040_5F74_081F_3236),
    ("temperature_m06", 0x57C0_6A8D_8130_D55D),
    ("temperature_m07", 0x3E01_74A2_BE13_4E2D),
    ("temperature_m08", 0xB23A_2613_73A9_D058),
    ("temperature_m09", 0xD08D_FBB0_8C8A_57AD),
    ("temperature_m10", 0x68E8_4574_CA97_23C0),
    ("temperature_m11", 0xC250_DBEF_D0F6_B2F6),
    ("temperature_m12", 0x9191_0325_F094_C7EC),
    ("precipitation_annual", 0x7E72_5848_D3C4_1F7F),
    ("precipitation_m01", 0xE11A_4711_D658_AAE4),
    ("precipitation_m02", 0x211E_B435_B9E7_6942),
    ("precipitation_m03", 0x2F36_FE24_9C39_A12D),
    ("precipitation_m04", 0x75DD_BE32_B18E_AEDB),
    ("precipitation_m05", 0x2EEC_2AD9_C43C_6839),
    ("precipitation_m06", 0x88AE_98D8_AE9C_0E54),
    ("precipitation_m07", 0x1875_8309_CBD1_D45D),
    ("precipitation_m08", 0xE919_7131_3628_AD71),
    ("precipitation_m09", 0x02DA_7148_154B_15D1),
    ("precipitation_m10", 0xEAC4_E046_FFF3_9E10),
    ("precipitation_m11", 0xD40C_296C_E867_1E6A),
    ("precipitation_m12", 0xC22E_A464_0E8E_2F17),
    ("wind_east", 0x5C5D_5F5A_CEF2_F772),
    ("wind_north", 0xE6AC_3E30_7CA7_91BF),
    ("current_east", 0xE700_0583_E0D4_D95B),
    ("current_north", 0xF22A_F417_7FD3_F89F),
];

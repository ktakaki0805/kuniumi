//! Tests of the equatorial thermocline and the warm pool (ticket M4-41).
//! Reference values are closed forms (the equatorial balance, the `tanh`
//! of Timmermann, Jin & Abshagen 2003, computed in Python in the comments),
//! conservation identities and the ticket's prototype; the coupled loop of
//! the warm pool is that of [`crate::stages::climate::test_worlds`]: 40,000
//! cells in release builds, 10,000 (another world) in debug builds.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;
use std::sync::OnceLock;

use kuniumi_world::PlanetParams;

use super::super::*;
use crate::stages::climate::circulation::CirculationModel;
use crate::stages::climate::energy_balance;
use crate::stages::climate::insolation::monthly_zenith_cosine;
use crate::stages::climate::ocean::ocean_currents;
use crate::stages::climate::test_worlds::{
    band_mean, coupled_heat_convergence, earth_10k, earth_coupled_reference,
    earth_overturning_coupled_reference, earth_reference, large_ocean, m4_60_sea, overturning,
    water, within, without_easterly,
};
use crate::stages::crust::SURFACE_HEIGHT;

/// One degree in radians.
const DEG: f64 = PI / 180.0;

/// The 10,000-cell grid of seed 1, built once.
fn grid_10k() -> &'static SphereGrid {
    static GRID: OnceLock<SphereGrid> = OnceLock::new();
    GRID.get_or_init(|| SphereGrid::fibonacci(10_000, 1).expect("grid"))
}

/// The latitude and longitude of cell `i` (degrees).
fn lat_lon_deg(grid: &SphereGrid, i: usize) -> (f64, f64) {
    let (lat, lon) = coords::lat_lon(grid.position(i as u32));
    (lat / DEG, lon / DEG)
}

/// An ocean with a meridional continent between 10° W and 10° E.
fn strip(grid: &SphereGrid) -> Vec<bool> {
    (0..grid.len())
        .map(|i| lat_lon_deg(grid, i).1.abs() > 10.0)
        .collect()
}

/// The depth `h` (m) bounded within the wind-driven layer of `ocean`,
/// `[0, H_w]` (the parent module's documentation, "The thermocline";
/// ticket M4-53).
fn bounded(h: f64, ocean: &OceanParams) -> f64 {
    h.clamp(0.0, ocean.layer_depth_m)
}

#[test]
fn the_wave_speed_and_the_rossby_radius_of_earth() {
    // `c = √(ε g H)` with Earth's `g′ = ε g` = 0.03 m/s² and `H` = 100 m:
    // √3 = 1.7320508 m/s; `L_R = √(c/β)`, `β = 2Ω/a` with Earth's sidereal
    // day 86,164.0905 s and 6,371 km: 275,069 m, 2.474° (Python:
    // math.sqrt(math.sqrt(3) / (2 * 2 * math.pi / 86164.0905 / 6.371e6))).
    let params = SeaSurfaceParams::earth();
    let ocean = OceanParams::earth();
    let c = thermocline_wave_speed_m_s(&params, &ocean);
    assert!((c - 3.0_f64.sqrt()).abs() <= 1e-12, "{c}");
    let radius = equatorial_radius_m(&params, &ocean);
    assert!((radius - 275_069.436_845_550_9).abs() <= 1e-6, "{radius}");
    let still = OceanParams {
        rotation_rate_rad_s: 0.0,
        ..ocean
    };
    assert_eq!(
        equatorial_radius_m(&params, &still).to_bits(),
        f64::INFINITY.to_bits()
    );
}

#[test]
fn the_contrast_follows_the_thermocline() {
    // `κ(h) = κ (1 + e^{2(H − z₀)/h*}) / (1 + e^{2(h − z₀)/h*})` with `κ` =
    // 0.3, `H` = 100 m, `z₀` = 75 m, `h*` = 62 m (Python, the same
    // formula): 0.3 at 100 m (bit for bit), 0.485992 at 75 m (half the
    // largest), 0.671984 at 50 m, 0.079419 at 150 m, 0.016937 at 200 m,
    // towards 0.971984 under a thermocline at the surface and 0 under a
    // deep one, decreasing with the depth.
    let params = SeaSurfaceParams::earth();
    assert_eq!(
        upwelled_contrast(&params, 100.0).to_bits(),
        0.3_f64.to_bits()
    );
    for (h, expected) in [
        (-1e4, 0.971_983_702_206_014),
        (0.0, 0.892_564_225_721_501_1),
        (50.0, 0.671_983_702_206_014),
        (75.0, 0.485_991_851_103_007),
        (150.0, 0.079_419_476_484_513_03),
        (200.0, 0.016_937_026_621_910_045),
    ] {
        let kappa = upwelled_contrast(&params, h);
        assert!((kappa - expected).abs() <= 1e-14, "{h}: {kappa}");
    }
    assert!(upwelled_contrast(&params, 1e4) < 1e-100);
    let mut last = f64::INFINITY;
    for k in -10..=40 {
        let kappa = upwelled_contrast(&params, 10.0 * f64::from(k));
        assert!(kappa < last && kappa > 0.0 && kappa <= 1.0, "{k}");
        last = kappa;
    }
}

#[test]
fn the_parameters_of_the_thermocline() {
    // The option is on in the Climate stage's sea surface since ticket
    // M4-52 and off in the single layer, which has no overturning; it needs
    // the overturning and a largest contrast `κ (1 + e^{2(H − z₀)/h*})` of
    // at most 1.
    assert!(SeaSurfaceParams::earth().thermocline);
    assert!(!SeaSurfaceParams::single_layer().thermocline);
    assert!(SeaSurfaceParams::earth().is_valid());
    assert!(SeaSurfaceParams::single_layer().is_valid());
    let without = SeaSurfaceParams {
        ekman_overturning: false,
        ..SeaSurfaceParams::earth()
    };
    assert!(!without.is_valid());
    let strong = SeaSurfaceParams {
        upwelling_contrast: 0.31,
        ..SeaSurfaceParams::earth()
    };
    assert!(!strong.is_valid(), "0.31 × 3.24 > 1");
    // Off, the thermocline's parameters are not checked.
    let off = SeaSurfaceParams {
        thermocline_sharpness_m: -1.0,
        ..overturning()
    };
    assert!(off.is_valid());
}

#[test]
fn a_uniform_easterly_tilts_the_thermocline_linearly() {
    // The equatorial balance `c² ∂h/∂x = τ/ρ₀` under a uniform easterly
    // `τ` = −0.05 Pa between the coasts of a meridional continent at 10° W
    // and 10° E (one run of ocean from 10° E eastwards to 10° W): a linear
    // tilt of `τ a / (ρ₀ c²)` = −0.05 × 6.371 × 10⁶ / (1025 × 3) =
    // −103.6 m per radian, deep in the west and shallow in the east, with
    // the mean depth `H` in the middle of the run (180°), within 1 % of its
    // range (about 614 m) at the equator; off the equator the tilt falls
    // with `g = exp(−φ²/(2 L_R²))`; on land `h = H`. Since ticket M4-53 the
    // depth is bounded within `[0, H_w]`: at the equator the linear tilt
    // lifts the thermocline above the surface east of about 125° W
    // (100 m / 103.6 m per radian = 55.3° east of 180°), where it lies at
    // the surface.
    let grid = grid_10k();
    let params = SeaSurfaceParams::earth();
    let ocean_params = OceanParams::earth();
    let ocean = strip(grid);
    let tau = -0.05;
    let east = vec![tau; grid.len()];
    let t = equatorial_thermocline(&params, &ocean_params, grid, &ocean, &east);
    let c2 = 3.0;
    let slope = tau * ocean_params.radius_m / (ocean_params.seawater_density_kg_m3 * c2);
    let range = slope.abs() * (340.0 * DEG);
    let width_deg = equatorial_radius_m(&params, &ocean_params) / ocean_params.radius_m / DEG;
    let (mut worst, mut checked, mut far) = (0.0_f64, 0, 0.0_f64);
    for (i, &sea) in ocean.iter().enumerate() {
        let (lat, lon) = lat_lon_deg(grid, i);
        let g = (-0.5 * (lat / width_deg) * (lat / width_deg)).exp();
        assert!((t.weight[i] - g).abs() <= 1e-12, "{i}");
        if !sea {
            assert_eq!(t.depth_m[i].to_bits(), params.thermocline_depth_m.to_bits());
            continue;
        }
        // The distance east of 180° (rad), from −170° to +170°.
        let x = (lon.rem_euclid(360.0) - 180.0) * DEG;
        if lat.abs() < 0.5 {
            let expected = bounded(
                params.thermocline_depth_m + t.weight[i] * slope * x,
                &ocean_params,
            );
            worst = worst.max((t.depth_m[i] - expected).abs());
            checked += 1;
        }
        if lat.abs() > 3.0 * width_deg {
            far = far.max((t.depth_m[i] - params.thermocline_depth_m).abs());
        }
    }
    println!(
        "uniform easterly: {checked} equatorial cells, worst {worst:.3} m of a range of \
         {range:.1} m; beyond 3 L_R at most {far:.3} m"
    );
    assert!(checked > 20);
    assert!(worst <= 0.01 * range, "{worst}");
    assert!(far <= (-4.5_f64).exp() * 0.5 * range * 1.01, "{far}");
    // Deep in the west, shallow in the east.
    let near = |lon: f64| {
        (0..grid.len())
            .filter(|&i| ocean[i] && lat_lon_deg(grid, i).0.abs() < 0.5)
            .min_by(|&a, &b| {
                let d = |i: usize| (lat_lon_deg(grid, i).1 - lon).abs();
                d(a).total_cmp(&d(b))
            })
            .expect("a cell")
    };
    assert!(t.depth_m[near(20.0)] > params.thermocline_depth_m + 250.0);
    assert_eq!(t.depth_m[near(-20.0)].to_bits(), 0.0_f64.to_bits());
}

#[test]
fn the_thermocline_lies_within_the_wind_driven_layer() {
    // Ticket M4-53: the depth of each ocean cell is bounded within the
    // wind-driven layer, `0 ≤ h ≤ H_w` (`H_w` = 1,000 m, the ocean's
    // `layer_depth_m`). A uniform easterly of 0.2 Pa between the coasts at
    // 10° W and 10° E tilts the linear thermocline by
    // 0.2 × 6.371 × 10⁶ / (1025 × 3) = 414.4 m per radian (Python:
    // 0.2 * 6.371e6 / (1025 * 3)), from about 1,329 m at the western coast
    // to −1,129 m at the eastern one at the equator: there the thermocline
    // lies at `H_w` west of about 55° E (900 m / 414.4 m per radian = 124.4°
    // west of 180°) and at the surface east of about 166° W (100 / 414.4 =
    // 13.8° east of 180°), each exactly, and follows the linear tilt between
    // them within 1 % of its range; every ocean cell's depth lies within the
    // bounds, land keeps `H`.
    let grid = grid_10k();
    let params = SeaSurfaceParams::earth();
    let ocean_params = OceanParams::earth();
    assert_eq!(ocean_params.layer_depth_m.to_bits(), 1_000.0_f64.to_bits());
    let ocean = strip(grid);
    let tau = -0.2;
    let t = equatorial_thermocline(&params, &ocean_params, grid, &ocean, &vec![tau; grid.len()]);
    let slope = tau * ocean_params.radius_m / (ocean_params.seawater_density_kg_m3 * 3.0);
    let range = slope.abs() * (340.0 * DEG);
    let deepest = ocean_params.layer_depth_m;
    let (mut worst, mut at_surface, mut at_bottom, mut between) = (0.0_f64, 0, 0, 0);
    for (i, &sea) in ocean.iter().enumerate() {
        let h = t.depth_m[i];
        if !sea {
            assert_eq!(h.to_bits(), params.thermocline_depth_m.to_bits(), "{i}");
            continue;
        }
        assert!((0.0..=deepest).contains(&h), "cell {i}: {h} m");
        let (lat, lon) = lat_lon_deg(grid, i);
        if lat.abs() < 0.5 {
            let x = (lon.rem_euclid(360.0) - 180.0) * DEG;
            let linear = params.thermocline_depth_m + t.weight[i] * slope * x;
            worst = worst.max((h - bounded(linear, &ocean_params)).abs());
            if linear < -0.02 * range {
                assert_eq!(h.to_bits(), 0.0_f64.to_bits(), "cell {i}: {linear} m");
                at_surface += 1;
            } else if linear > deepest + 0.02 * range {
                assert_eq!(h.to_bits(), deepest.to_bits(), "cell {i}: {linear} m");
                at_bottom += 1;
            } else {
                between += 1;
            }
        }
    }
    println!(
        "strong easterly: {at_surface} equatorial cells at the surface, {at_bottom} at H_w, \
         {between} between, worst {worst:.3} m of a range of {range:.1} m"
    );
    assert!(at_surface >= 5 && at_bottom >= 5 && between >= 5);
    assert!(worst <= 0.01 * range, "{worst}");
}

#[test]
#[should_panic(expected = "within the wind-driven layer")]
fn the_mean_depth_lies_within_the_wind_driven_layer() {
    let params = SeaSurfaceParams {
        thermocline_depth_m: 1_200.0,
        thermocline_entrainment_depth_m: 1_175.0,
        ..SeaSurfaceParams::earth()
    };
    assert!(params.is_valid());
    let _ = Thermocline::flat(&params, &OceanParams::earth(), &SphereGrid::octahedron());
}

#[test]
fn a_ring_of_ocean_or_no_zonal_stress_keeps_the_thermocline_flat() {
    // Around a ring of ocean a uniform stress piles no water against a
    // coast: the thermocline stays at `H` (within rounding); without a zonal
    // stress it is the flat thermocline, bit for bit.
    let grid = grid_10k();
    let params = SeaSurfaceParams::earth();
    let ocean_params = OceanParams::earth();
    let ocean = vec![true; grid.len()];
    let ring = equatorial_thermocline(
        &params,
        &ocean_params,
        grid,
        &ocean,
        &vec![-0.05; grid.len()],
    );
    let worst = ring
        .depth_m
        .iter()
        .map(|h| (h - params.thermocline_depth_m).abs())
        .fold(0.0_f64, f64::max);
    assert!(worst <= 1e-9, "{worst}");
    let flat = Thermocline::flat(&params, &ocean_params, grid);
    for mask in [ocean, strip(grid)] {
        let calm =
            equatorial_thermocline(&params, &ocean_params, grid, &mask, &vec![0.0; grid.len()]);
        assert_eq!(calm, flat);
    }
}

#[test]
fn a_stress_that_turns_piles_the_water_where_it_converges() {
    // An easterly of 0.05 Pa in the western half of the run (10° E to 180°)
    // and a westerly of 0.05 Pa in its eastern half (180° to 10° W): each
    // piles the water against its own coast, so the thermocline is
    // shallowest at 180° and as deep at both coasts, `|x| · 103.6 m/rad`
    // less its mean (a V; the mean of `|x|` over the run 85°), within 1.5 %
    // of its range at the equator (half a bin of longitude at the cells and
    // at each coast); since ticket M4-53 at the surface within about 30° of
    // 180°, where the V reaches 53.7 m above it.
    let grid = grid_10k();
    let params = SeaSurfaceParams::earth();
    let ocean_params = OceanParams::earth();
    let ocean = strip(grid);
    let east: Vec<f64> = (0..grid.len())
        .map(|i| {
            if lat_lon_deg(grid, i).1 > 0.0 {
                -0.05
            } else {
                0.05
            }
        })
        .collect();
    let t = equatorial_thermocline(&params, &ocean_params, grid, &ocean, &east);
    let per_rad = 0.05 * ocean_params.radius_m / (ocean_params.seawater_density_kg_m3 * 3.0);
    let range = per_rad * 170.0 * DEG;
    let mut worst = 0.0_f64;
    for (i, &sea) in ocean.iter().enumerate() {
        let (lat, lon) = lat_lon_deg(grid, i);
        if sea && lat.abs() < 0.5 {
            let x = (lon.rem_euclid(360.0) - 180.0).abs() * DEG;
            let expected = bounded(
                params.thermocline_depth_m + t.weight[i] * per_rad * (x - 85.0 * DEG),
                &ocean_params,
            );
            worst = worst.max((t.depth_m[i] - expected).abs());
        }
    }
    println!("turning stress: worst {worst:.3} m of a range of {range:.1} m");
    assert!(worst <= 0.015 * range, "{worst}");
}

/// The 40,000-cell grid of seed 1, built once.
fn grid_40k() -> &'static SphereGrid {
    static GRID: OnceLock<SphereGrid> = OnceLock::new();
    GRID.get_or_init(|| SphereGrid::fibonacci(40_000, 1).expect("grid"))
}

#[test]
fn the_band_s_stress_is_weighted_towards_the_equator() {
    // The band's stress of a bin is the mean over its ocean cells within
    // `3 L_R` of the equator weighted by area and `g = exp(−φ²/(2 L_R²))`:
    // an easterly of 0.05 Pa within `L_R` of the equator, none from `L_R`
    // to `3 L_R` and a westerly of 10 Pa beyond (outside the band, left
    // out) tilts the thermocline between the coasts at 10° W and 10° E as a
    // uniform easterly of 0.05 Pa times the share of the weight within
    // `L_R`, `erf(1/√2) / erf(3/√2)` = 0.684538 (Python:
    // math.erf(1 / math.sqrt(2)) / math.erf(3 / math.sqrt(2)); the cells'
    // `cos φ` within 7.4° of the equator differs from 1 by under 1 %),
    // within 2 % of the uniform tilt's range at the equator (40,000 cells),
    // bounded within `[0, H_w]` since ticket M4-53 (at the surface east of
    // about 99° W, 100 m / (0.6845 × 103.6 m per radian) = 80.8° east of
    // 180°).
    let grid = grid_40k();
    let params = SeaSurfaceParams::earth();
    let ocean_params = OceanParams::earth();
    let ocean = strip(grid);
    let width_deg = equatorial_radius_m(&params, &ocean_params) / ocean_params.radius_m / DEG;
    let east: Vec<f64> = (0..grid.len())
        .map(|i| {
            let lat = lat_lon_deg(grid, i).0.abs();
            if lat < width_deg {
                -0.05
            } else if lat < 3.0 * width_deg {
                0.0
            } else {
                10.0
            }
        })
        .collect();
    let t = equatorial_thermocline(&params, &ocean_params, grid, &ocean, &east);
    let share = 0.684_538_f64;
    let slope = -0.05 * ocean_params.radius_m / (ocean_params.seawater_density_kg_m3 * 3.0);
    let range = slope.abs() * (340.0 * DEG);
    let mut worst = 0.0_f64;
    for (i, &sea) in ocean.iter().enumerate() {
        let (lat, lon) = lat_lon_deg(grid, i);
        if sea && lat.abs() < 0.3 {
            let x = (lon.rem_euclid(360.0) - 180.0) * DEG;
            let expected = bounded(
                params.thermocline_depth_m + t.weight[i] * share * slope * x,
                &ocean_params,
            );
            worst = worst.max((t.depth_m[i] - expected).abs());
        }
    }
    println!("weighted band: worst {worst:.3} m of a range of {range:.1} m");
    assert!(worst <= 0.02 * range, "{worst}");
}

#[test]
fn an_island_is_a_coast_where_it_holds_half_the_band_s_weight() {
    // A bin is ocean where its ocean cells hold at least half the weight
    // of its cells in the band: under a uniform easterly of 0.05 Pa an
    // island between 10° W and 10° E reaching 0.3 `L_R` from the equator
    // (`erf(0.3/√2)/erf(3/√2)` = 0.237 of the weight) leaves a ring of
    // ocean, whose thermocline stays at `H`; one reaching 1.5 `L_R` (0.868)
    // is a coast, against which the easterly piles the water: deep east of
    // the island and shallow west of it, at the surface since ticket M4-53
    // (40,000 cells).
    let grid = grid_40k();
    let params = SeaSurfaceParams::earth();
    let ocean_params = OceanParams::earth();
    let width_deg = equatorial_radius_m(&params, &ocean_params) / ocean_params.radius_m / DEG;
    let island = |reach: f64| -> Vec<bool> {
        (0..grid.len())
            .map(|i| {
                let (lat, lon) = lat_lon_deg(grid, i);
                !(lon.abs() < 10.0 && lat.abs() < reach * width_deg)
            })
            .collect()
    };
    let east = vec![-0.05; grid.len()];
    let small = island(0.3);
    let ring = equatorial_thermocline(&params, &ocean_params, grid, &small, &east);
    let flat = ring
        .depth_m
        .iter()
        .map(|h| (h - params.thermocline_depth_m).abs())
        .fold(0.0_f64, f64::max);
    assert!(flat <= 1e-9, "{flat}");
    let large = island(1.5);
    let coast = equatorial_thermocline(&params, &ocean_params, grid, &large, &east);
    let near = |lon: f64| {
        (0..grid.len())
            .filter(|&i| large[i] && lat_lon_deg(grid, i).0.abs() < 0.3)
            .min_by(|&a, &b| {
                let d = |i: usize| (lat_lon_deg(grid, i).1 - lon).abs();
                d(a).total_cmp(&d(b))
            })
            .expect("a cell")
    };
    let (east_of, west_of) = (coast.depth_m[near(15.0)], coast.depth_m[near(-15.0)]);
    println!(
        "small island: flat within {flat:e} m; large island: {east_of:.1} m east of it, {west_of:.1} m west"
    );
    assert!(east_of > params.thermocline_depth_m + 250.0, "{east_of}");
    assert_eq!(west_of.to_bits(), 0.0_f64.to_bits(), "{west_of}");
}

#[test]
fn the_warmest_water_and_the_thermocline_s_water() {
    // `T_w`: the warmest annual-mean ocean cell, bounded to `[T_fz, T_c]`;
    // `T_th = T_d + λ max(T_w − T_d, 0)` (λ of the parameters).
    let params = SeaSurfaceParams::earth();
    let t_fz = params.freezing_temperature_k;
    let ocean = [true, true, false];
    let months: [Vec<f64>; MONTHS] = core::array::from_fn(|k| vec![290.0 + k as f64, 300.0, 400.0]);
    // Cell 0: 290 + 5.5 = 295.5 K; cell 1: 300 K; the land's 400 K left out.
    let bits = |x: f64| x.to_bits();
    assert_eq!(
        bits(warmest_water_temperature_k(&params, &ocean, &months)),
        bits(300.0)
    );
    let none = [false; 3];
    assert_eq!(
        bits(warmest_water_temperature_k(&params, &none, &months)),
        bits(t_fz)
    );
    let hot: [Vec<f64>; MONTHS] = core::array::from_fn(|_| vec![900.0]);
    assert_eq!(
        bits(warmest_water_temperature_k(&params, &[true], &hot)),
        bits(crate::stages::climate::circulation::MAX_SEA_LEVEL_TEMPERATURE_K)
    );
    let lambda = params.thermocline_water_fraction;
    let t_th = thermocline_water_temperature_k(&params, t_fz, 306.0);
    assert!((t_th - (t_fz + lambda * (306.0 - t_fz))).abs() <= 1e-12);
    assert_eq!(
        bits(thermocline_water_temperature_k(&params, 310.0, 306.0)),
        bits(310.0)
    );
}

/// The parts of Earth's sea surface on 10,000 cells with the winds and
/// currents of its energy balance without the equatorial easterly (the
/// circulation of ticket M4-41's tests, [`without_easterly`]; ticket
/// M4-52): the energy balance with currents, the ocean's parameters, the
/// currents' transports and the months' stresses.
fn earth_parts() -> (EnergyBalance, OceanParams, Vec<f64>, [WindStress; MONTHS]) {
    let run = earth_10k();
    let params = PlanetParams::earth();
    let grid = &run.world.grid;
    let heights = &run.world.field(SURFACE_HEIGHT).expect("heights").values;
    let sea_level = run.world.sea_level_m;
    let circulation = CirculationModel::new(&without_easterly(&params), grid)
        .monthly(&run.temperature.sea_level_k);
    let currents = ocean_currents(
        &params,
        grid,
        heights,
        sea_level,
        &circulation,
        &run.temperature,
    );
    let balance = EnergyBalance::new(
        &SeaSurfaceParams::energy_balance(&params),
        grid,
        heights,
        sea_level,
        params.orbital_period_s,
        &monthly_zenith_cosine(&params, grid),
    );
    let ocean_params = OceanParams::for_planet(&params);
    let stress = monthly_wind_stress(&ocean_params, &circulation, &run.temperature.sea_level_k);
    (balance, ocean_params, currents.transport_m3_s, stress)
}

/// The states of a year of sub-steps of `model` from its warm start, each
/// sub-step's budget (its largest imbalance, W/m²) and its deep ocean's
/// largest heat (W/m²).
fn year_of(model: &SeaSurfaceModel) -> (Vec<Vec<f64>>, f64, f64) {
    let insolation = monthly_insolation(&PlanetParams::earth(), &earth_10k().world.grid);
    let mut t = model.warm_start(&insolation);
    let mut states = Vec::new();
    let (mut worst, mut deep): (f64, f64) = (0.0, 0.0);
    for (month, ins) in insolation.iter().enumerate() {
        for _ in 0..energy_balance::SUBSTEPS_PER_MONTH {
            let b = model.substep(month, &mut t, ins);
            assert!(b.solve.converged() && b.settled, "{b:?}");
            worst = worst.max((b.storage_w_m2 - (b.absorbed_w_m2 - b.emitted_w_m2)).abs());
            deep = deep.max(b.upwelling_w_m2.abs());
            states.push(t.clone());
        }
    }
    (states, worst, deep)
}

#[test]
fn a_flat_thermocline_is_the_model_without_it() {
    // With a flat thermocline and the deep water as the thermocline's
    // water, `κ_i = κ` and `T_ref,i = T_d`: the model of the overturning
    // without the option, bit for bit, over a year of sub-steps (Earth on
    // 10,000 cells, both layers; the stage's sea surface without the lateral
    // mixing of ticket M4-54, as M4-49's `overturning`, and with its `γ` of
    // ticket M4-60, `m4_60_sea`, since ticket M4-61). With the stable
    // column of ticket M4-58 on (the stage's) and off (`overturning`): no
    // upwelled water is warmer than its mixed layer, as `T_ref,i = T_fz`.
    let stage = SeaSurfaceParams {
        lateral_mixing_m2_s: 0.0,
        ..m4_60_sea()
    };
    let (balance, ocean_params, transport, stress) = earth_parts();
    let grid = &earth_10k().world.grid;
    let mask = balance.ocean().to_vec();
    let ekman: [Vec<f64>; MONTHS] = core::array::from_fn(|k| {
        ekman_flux_m3_s(&overturning(), &ocean_params, grid, &mask, &stress[k])
    });
    let t_fz = SeaSurfaceParams::FREEZING_TEMPERATURE_K;
    let without = SeaSurfaceModel::with_overturning_and_deep_water(
        balance.clone(),
        &overturning(),
        grid,
        ocean_params.radius_m,
        &transport,
        ekman.clone(),
        t_fz,
    );
    let flat = SeaSurfaceModel::with_thermocline(
        balance,
        &stage,
        grid,
        ocean_params.radius_m,
        &transport,
        ekman,
        (t_fz, Thermocline::flat(&stage, &ocean_params, grid), t_fz),
    );
    let (a, _, _) = year_of(&without);
    let (b, _, _) = year_of(&flat);
    for (x, y) in a.iter().zip(&b) {
        for (u, v) in x.iter().zip(y) {
            assert_eq!(u.to_bits(), v.to_bits());
        }
    }
    let n = grid.len();
    let annual: [Vec<f64>; MONTHS] = core::array::from_fn(|k| a[4 * k + 3][..n].to_vec());
    assert_eq!(
        without.ocean_heat_convergence_w(&annual),
        flat.ocean_heat_convergence_w(&annual)
    );
}

#[test]
fn the_thermocline_closes_the_budgets() {
    // With the thermocline of the energy balance's winds and the
    // thermocline's water at 20 °C (Earth on 10,000 cells, both layers, a
    // year from the warm start): the storage equals the sunlight absorbed
    // less the radiation emitted in every sub-step within 10⁻⁵ W/m², as
    // without it, while the deep ocean takes and returns several W/m²; the
    // ocean heat convergence is 0 on land and sums to 0 within 10⁻¹² of the
    // heat it moves; the thermocline tilts (its depths differ). The sign
    // and the place of the warmer water are those of
    // `the_thermocline_s_water_warms_the_equator_s_upwelled_water`.
    let (balance, ocean_params, transport, stress) = earth_parts();
    let grid = &earth_10k().world.grid;
    let t_fz = SeaSurfaceParams::FREEZING_TEMPERATURE_K;
    let model = SeaSurfaceModel::from_stress_with_waters(
        balance,
        &SeaSurfaceParams::earth(),
        &ocean_params,
        grid,
        &transport,
        &stress,
        (t_fz, 293.15),
    );
    let (thermocline, t_th) = model.thermocline().expect("the thermocline");
    assert_eq!(t_th.to_bits(), 293.15_f64.to_bits());
    let (lo, hi) = thermocline
        .depth_m
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &h| {
            (a.min(h), b.max(h))
        });
    println!("the thermocline from {lo:.1} m to {hi:.1} m");
    assert!(hi - lo > 1.0);
    let (states, worst, deep) = year_of(&model);
    println!("largest imbalance {worst:e} W/m², the deep ocean's heat up to {deep:.3} W/m²");
    assert!(worst <= 1e-5);
    assert!(deep > 1.0);
    let n = grid.len();
    let months: [Vec<f64>; MONTHS] = core::array::from_fn(|k| states[4 * k + 3][..n].to_vec());
    let convergence = model.ocean_heat_convergence_w(&months);
    let ocean = model.balance().ocean();
    let (mut sum, mut moved) = (0.0, 0.0);
    for (i, c) in convergence.iter().enumerate() {
        assert!(ocean[i] || *c == 0.0, "{i}");
        sum += c;
        moved += c.abs();
    }
    println!("convergence sums to {sum:e} W of {moved:e} W");
    assert!(sum.abs() <= 1e-12 * moved, "{sum:e}");
}

#[test]
fn the_thermocline_s_water_warms_the_equator_s_upwelled_water() {
    // With the thermocline's water 20 K above the deep water (Earth on
    // 10,000 cells, the energy balance's winds): in every month each cell's
    // coupling is `κ_i max(δ_i, 0) − δ_i` with `κ_i = κ + g_i (κ(h_i) − κ)`
    // and its heat beyond `T_d` is `κ_i max(δ_i, 0) g_i (T_th − T_d)`; over
    // a year of sub-steps from the warm start the upwelling cells of the
    // equatorial band (`g > 0.5`) end warmer than with `T_th = T_d`, and
    // the ocean cells beyond it (`g < 10⁻⁶`), which only the return of the
    // deep ocean's heat and the transports reach, cool on average: the
    // warmer water's heat (0.36 PW in the annual mean under these winds)
    // is the deep ocean's, which returns that much less over the whole
    // ocean. The band warms by more than 1 K against the rest (measured: 62
    // cells, +1.38 K against −0.51 K). With the sign of `T_th − T_d`
    // reversed (a mutant) the coupling's check fails at once.
    let (balance, ocean_params, transport, stress) = earth_parts();
    let grid = &earth_10k().world.grid;
    let n = grid.len();
    let t_fz = SeaSurfaceParams::FREEZING_TEMPERATURE_K;
    let params = SeaSurfaceParams::earth();
    let build = |t_th: f64| {
        SeaSurfaceModel::from_stress_with_waters(
            balance.clone(),
            &params,
            &ocean_params,
            grid,
            &transport,
            &stress,
            (t_fz, t_th),
        )
    };
    let warm = build(t_fz + 20.0);
    let cold = build(t_fz);
    let (thermocline, _) = warm.thermocline().expect("the thermocline");
    let overturning = warm.overturning.as_ref().expect("the overturning");
    let reference = overturning.reference.as_ref().expect("the reference");
    let kappa = params.upwelling_contrast;
    for m in 0..MONTHS {
        for i in 0..n {
            let (h, g) = (thermocline.depth_m[i], thermocline.weight[i]);
            let kappa_i = kappa + g * (upwelled_contrast(&params, h) - kappa);
            let d = overturning.divergence[m][i];
            let c = warm.upwelling_coupling[m][i];
            let r = reference.months[m][i];
            if d > 0.0 {
                let scale = d.abs();
                assert!((c - (kappa_i * d - d)).abs() <= 1e-12 * scale, "{m} {i}");
                assert!(
                    (r - kappa_i * d * g * 20.0).abs() <= 1e-12 * 20.0 * scale,
                    "{m} {i}"
                );
            } else {
                assert!(c.to_bits() == (-d).to_bits() && r == 0.0, "{m} {i}");
            }
        }
    }
    let mean = |states: &[Vec<f64>]| -> Vec<f64> {
        (0..n)
            .map(|i| states.iter().map(|s| s[i]).sum::<f64>() / states.len() as f64)
            .collect()
    };
    let (a, _, _) = year_of(&warm);
    let (b, _, _) = year_of(&cold);
    let (ta, tb) = (mean(&a), mean(&b));
    let upwelling = |i: usize| overturning.mean_divergence[i] > 0.0;
    let (mut band, mut warmer, mut sum) = (0, 0, 0.0);
    let (mut far, mut far_sum, mut far_cells) = (0.0_f64, 0.0, 0);
    for i in 0..n {
        let g = thermocline.weight[i];
        let diff = ta[i] - tb[i];
        if warm.balance().ocean()[i] && g > 0.5 && upwelling(i) {
            band += 1;
            sum += diff;
            if diff > 0.0 {
                warmer += 1;
            }
        }
        if warm.balance().ocean()[i] && g < 1e-6 {
            far = far.max(diff.abs());
            far_sum += diff;
            far_cells += 1;
        }
    }
    let band_mean = sum / f64::from(band);
    let far_mean = far_sum / f64::from(far_cells);
    let r2 = ocean_params.radius_m * ocean_params.radius_m;
    println!(
        "the warmer water's heat: {:.3} PW in the annual mean",
        reference.mean_sum * r2 / 1e15
    );
    println!(
        "the thermocline's water 20 K warmer: {warmer} of {band} upwelling equatorial cells \
         warmer, by {band_mean:.3} K on average; the {far_cells} ocean cells beyond the band \
         {far_mean:+.4} K on average, at most {far:.3} K"
    );
    assert!(band > 50);
    assert_eq!(warmer, band);
    assert!(band_mean > 0.5, "{band_mean}");
    assert!(far_mean < 0.0, "{far_mean}");
    assert!(band_mean - far_mean > 1.0, "{band_mean} {far_mean}");
}

#[test]
fn the_stable_column_keeps_the_thermocline_s_water_from_warming_the_sea() {
    // Ticket M4-58: with the thermocline's water at 330 K, warmer than every
    // equatorial sea (Earth on 10,000 cells, the energy balance's winds,
    // both layers, the stage's sea surface with the stable column), over a
    // year of sub-steps from the warm start each upwelling cell's water
    // rises at `θ_i − κ_i (θ_i − T*_i)` with `T*_i = min(T_ref,i, θ_i)`:
    // the budget's upwelling of every sub-step, the deep ocean's heat, is
    // `Σ_{δ<0} (−δ_i) θ_i − Σ_{δ>0} δ_i (θ_i − κ_i (θ_i − T*_i))` at the
    // sub-step's end over the planet's area, computed here within 10⁻⁹ of
    // the heat it moves, while hundreds of cells' water is capped at their
    // own temperature (without the stable column the budget takes
    // `T_ref,i`, and so does this sum with the cap off).
    let (balance, ocean_params, transport, stress) = earth_parts();
    let grid = &earth_10k().world.grid;
    let n = grid.len();
    let params = SeaSurfaceParams::earth();
    let t_fz = params.freezing_temperature_k;
    let t_th = 330.0;
    let model = SeaSurfaceModel::from_stress_with_waters(
        balance,
        &params,
        &ocean_params,
        grid,
        &transport,
        &stress,
        (t_fz, t_th),
    );
    let (thermocline, _) = model.thermocline().expect("the thermocline");
    let overturning = model.overturning.as_ref().expect("the overturning");
    let ocean = model.balance().ocean().to_vec();
    let areas: Vec<f64> = (0..n).map(|i| grid.area_sr(i as u32)).collect();
    let total: f64 = areas.iter().sum();
    let kappa: Vec<f64> = (0..n)
        .map(|i| {
            let (h, g) = (thermocline.depth_m[i], thermocline.weight[i]);
            params.upwelling_contrast
                + g * (upwelled_contrast(&params, h) - params.upwelling_contrast)
        })
        .collect();
    let reference: Vec<f64> = thermocline
        .weight
        .iter()
        .map(|g| t_fz + g * (t_th - t_fz))
        .collect();
    let insolation = monthly_insolation(&PlanetParams::earth(), grid);
    let mut t = model.warm_start(&insolation);
    // The deep ocean's heat at the end `t` of a sub-step of `month` (W/m²)
    // and the heat it moves; counts the capped cells into `capped`.
    let deep_ocean = |month: usize, t: &[f64], capped: &mut usize| -> (f64, f64) {
        let (mut heat, mut moved) = (0.0, 0.0);
        for i in 0..n {
            let d = overturning.divergence[month][i];
            if !ocean[i] || d == 0.0 {
                continue;
            }
            let theta = if t[i] < t_fz { t_fz } else { t[i] };
            let gain = if d > 0.0 {
                let own = theta < reference[i];
                *capped += usize::from(own);
                let rising = if own { theta } else { reference[i] };
                -d * (theta - kappa[i] * (theta - rising))
            } else {
                -d * theta
            };
            heat += gain;
            moved += gain.abs();
        }
        (heat / total, moved / total)
    };
    let (mut capped, mut worst): (usize, f64) = (0, 0.0);
    let mut crossed = None;
    for (month, ins) in insolation.iter().enumerate() {
        for step in 0..energy_balance::SUBSTEPS_PER_MONTH {
            let start = t.clone();
            let b = model.substep(month, &mut t, ins);
            assert!(b.solve.converged() && b.settled, "{b:?}");
            let (heat, moved) = deep_ocean(month, &t, &mut capped);
            worst = worst.max((b.upwelling_w_m2 - heat).abs() / moved);
            if (month, step) == (6, 0) {
                // Review round 2 of the ticket: the same sub-step from a
                // guess that lifts every capped cell 1 K above `T_ref,i`,
                // so that Newton's iteration crosses back: its end within
                // 10⁻⁵ K of the sub-step's (the bound of the months' path
                // against the sub-steps solved afresh,
                // `the_months_take_the_year_before_s_prediction`) and its
                // budget the deep ocean's heat at that end.
                let mut guess = t.clone();
                let mut lifted = 0;
                for i in 0..n {
                    let d = overturning.divergence[month][i];
                    if ocean[i] && d > 0.0 && t[i] >= t_fz && t[i] < reference[i] {
                        guess[i] = reference[i] + 1.0;
                        lifted += 1;
                    }
                }
                let two = model.two_layer.as_ref().expect("the mixed layer");
                let operator = two.month_operator(&model, month);
                let mut again = start;
                let g = model.step_two_layer(
                    month,
                    &mut again,
                    ins,
                    &operator,
                    (&mut None, Some(&guess)),
                );
                assert!(
                    g.solve.converged() && g.settled && g.iterations >= 2,
                    "{g:?}"
                );
                let off = (0..t.len()).fold(0.0_f64, |w, i| w.max((again[i] - t[i]).abs()));
                let (heat, moved) = deep_ocean(month, &again, &mut 0);
                let difference = (g.upwelling_w_m2 - heat).abs() / moved;
                crossed = Some((lifted, g.iterations, off, difference));
                assert!(off <= 1e-5, "{off:e}");
                assert!(difference <= 1e-9, "{difference:e}");
            }
        }
    }
    println!(
        "{capped} cell sub-steps with their water capped; the budget's upwelling within \
         {worst:e} of the heat moved; with the capped cells guessed above T_ref (lifted, \
         iterations, K from the sub-step, the budget's difference): {crossed:?}"
    );
    assert!(capped > 100, "{capped}");
    assert!(worst <= 1e-9, "{worst:e}");
    assert!(crossed.is_some_and(|c| c.0 > 10), "{crossed:?}");
}

#[test]
#[should_panic(expected = "the thermocline takes `SeaSurfaceModel::with_thermocline`")]
fn the_thermocline_needs_its_constructor() {
    let (balance, ocean_params, transport, _) = earth_parts();
    let grid = &earth_10k().world.grid;
    let n = transport.len();
    SeaSurfaceModel::with_overturning(
        balance,
        &SeaSurfaceParams::earth(),
        grid,
        ocean_params.radius_m,
        &transport,
        core::array::from_fn(|_| vec![0.0; n]),
    );
}

#[test]
fn earth_has_a_warm_pool() {
    // Ticket M4-41's criterion, in the Climate stage since ticket M4-52: the
    // stage's coupled loop (the sea surface with the thermocline, the
    // circulation with the equatorial easterly). Release, 40,000 cells (the
    // calibration world, its large ocean at 55–160° E on the equator): the
    // equator (|φ| < 3°) at least 4 K warmer in its western third than in
    // its eastern third, the western third at least 28 °C and the eastern
    // at most 25 °C (observed about 29–30 °C and 24–25 °C in the Pacific);
    // M4-36's criteria kept (the equator at least 2 K colder than its
    // 5–10° N and S; at least 1.2 PW northwards at 10°, 15° and 20° N and as
    // much southwards at 10–20° S, the owner's bound of ticket M4-52, 1.3 PW
    // before); the coldest annual equatorial water at least 15 °C; the loop
    // settled within 35 years. Ticket M4-41 measured it on the coupled loop
    // with both options and the `A` and `D` of ticket M4-49: 29.48 and
    // 23.40 °C, 6.08 K; 4.40 and 4.72 K; 1.43, 1.42, 1.34 PW and −1.49,
    // −1.57, −1.53; 17.74 °C at 168° E; 25 years, accelerated from year 13.
    // Since ticket M4-52, the stage's, with the `A` and `D` fitted on it
    // (its scratch prototype, 203.2 W/m² and 0.455 W m⁻² K⁻¹): 29.18 and
    // 23.36 °C, 5.82 K; 4.08 and 4.36 K; 1.35, 1.35, 1.26 PW and −1.42,
    // −1.49, −1.45; 17.61 °C; 25 years, accelerated from year 20. Against
    // the loop of ticket M4-49's models with the same `A` and `D`
    // (`test_worlds::overturning`, `without_easterly`; printed) the warm
    // pool is the options': its western third is not warmer than its
    // eastern by 4 K (24.82 and 22.93 °C, +1.89 K, 27 years). Since the
    // lateral mixing of the mixed layer (ticket M4-54, `A` and `D`
    // unchanged): 29.72 and 24.01 °C, 5.72 K; 3.11 and 3.38 K; 1.29, 1.33,
    // 1.29 PW and −1.36, −1.44, −1.42; 18.91 °C; 26 years, accelerated from
    // year 22. Since the stable column (ticket M4-58), whose cap acts on
    // the equator in some sub-steps (1.1 TW of the thermocline's water's
    // warming gone): 29.72 and 24.00 °C, 5.72 K; 3.12 and 3.38 K; 1.29,
    // 1.33, 1.29 PW and −1.37, −1.44, −1.42; 18.91 °C; 26 years, accelerated
    // from year 22. Since the Earth-tuned parameters of ticket M4-61 the warm
    // pool is weaker: 28.13 and 25.37 °C, 2.77 K; 1.59 and 1.30 K; 0.89,
    // 0.97, 0.97 PW and −0.91, −1.01, −1.04; 21.10 °C at 168° E; 20 years,
    // never relaxed (M4-49's models with the `γ` of before: 25.55 and
    // 25.95 °C, −0.40 K, 21 years). Observed are about 29–30 °C and
    // 24–25 °C: the bounds are what this world measures with a margin, the
    // western third at least 27.5 °C, the eastern at most 26 °C, the
    // contrast at least 2 K and that of M4-49's models below 2 K,
    // the equator at least 1 K colder than its 5–10° N and S and the
    // transport at least 0.8 PW (the owner's decision in ticket M4-61;
    // follow-ups M4-55 and M4-66). Debug, 10,000 cells (another world, its
    // large ocean 60° wide; the prototype's contrast +0.67 K): the loop
    // settled, every value finite.
    let run = earth_reference();
    let grid = &run.world.grid;
    let coupled = earth_coupled_reference();
    let t = &coupled.sea_surface.temperature;
    let ocean = &coupled.sea_surface.ocean;
    let finite = t
        .sea_level_k
        .iter()
        .chain(&t.surface_k)
        .chain(&coupled.air_temperature_k)
        .chain(&coupled.circulation.wind_east_m_s)
        .all(|m| m.iter().all(|v| v.is_finite()));
    let t_fz = SeaSurfaceParams::FREEZING_TEMPERATURE_K;
    let w = water(&t.sea_level_k, t_fz);
    let stretch = large_ocean(grid, ocean);
    let width = (stretch.1 - stretch.0).rem_euclid(360.0) + 5.0;
    let third = width / 3.0;
    let west = band_mean(
        grid,
        ocean,
        &w,
        (-3.0, 3.0),
        (stretch.0, stretch.0 + third - 5.0),
    );
    let east = band_mean(
        grid,
        ocean,
        &w,
        (-3.0, 3.0),
        (stretch.0 + 2.0 * third, stretch.1),
    );
    let equator = band_mean(grid, ocean, &w, (-3.0, 3.0), stretch);
    let north = band_mean(grid, ocean, &w, (5.0, 10.0), stretch);
    let south = band_mean(grid, ocean, &w, (-10.0, -5.0), stretch);
    let mut coldest = (f64::INFINITY, 0.0);
    for i in 0..grid.len() {
        let (lat, lon) = lat_lon_deg(grid, i);
        if ocean[i] && lat.abs() < 3.0 && w[i] < coldest.0 {
            coldest = (w[i], lon);
        }
    }
    let lats: Vec<f64> = [-20.0, -15.0, -10.0, 10.0, 15.0, 20.0]
        .iter()
        .map(|d| d * DEG)
        .collect();
    let transport: Vec<f64> = northward_heat_transport_w(
        grid,
        &coupled_heat_convergence(run, coupled, &SeaSurfaceParams::earth()),
        &lats,
    )
    .iter()
    .map(|f| f / 1e15)
    .collect();

    let u = {
        let n = grid.len();
        (0..n)
            .map(|i| {
                let mut s = 0.0;
                for m in &coupled.circulation.wind_east_m_s {
                    s += m[i];
                }
                s / MONTHS as f64
            })
            .collect::<Vec<f64>>()
    };
    let wind = |stretch: (f64, f64)| {
        let (mut area, mut sum) = (0.0, 0.0);
        for i in 0..grid.len() {
            let (lat, lon) = lat_lon_deg(grid, i);
            if ocean[i] && lat.abs() < 3.0 && within(lon, stretch) {
                let a = grid.area_sr(i as u32);
                area += a;
                sum += a * u[i];
            }
        }
        sum / area
    };
    println!(
        "the warm pool: {} years, converged {}, relaxed {:?}; the large ocean {stretch:?}: \
         west third {:.2} °C, east third {:.2} °C ({:+.2} K); equator {:.2} °C, {:+.2} K to \
         5–10° N, {:+.2} K to 5–10° S; zonal wind {:+.2} m/s in the west third, {:+.2} m/s in \
         the east; the coldest equatorial water {:.2} °C at {:.1}° E; deep water {:.2} K; \
         northward transport 20° S..20° N {transport:.2?} PW",
        t.years,
        t.converged,
        coupled.relaxed_from_year,
        west - 273.15,
        east - 273.15,
        west - east,
        equator - 273.15,
        north - equator,
        south - equator,
        wind((stretch.0, stretch.0 + third - 5.0)),
        wind((stretch.0 + 2.0 * third, stretch.1)),
        coldest.0 - 273.15,
        coldest.1,
        coupled.deep_water_k,
    );
    assert!(finite);
    assert!(t.converged, "{} years, {} K", t.years, t.change_k);
    if cfg!(debug_assertions) {
        return;
    }
    // Release builds only: the loop of ticket M4-49's models, the same `A` and `D`.
    let base = earth_overturning_coupled_reference();
    let wb = water(&base.sea_surface.temperature.sea_level_k, t_fz);
    let (west0, east0) = (
        band_mean(
            grid,
            ocean,
            &wb,
            (-3.0, 3.0),
            (stretch.0, stretch.0 + third - 5.0),
        ),
        band_mean(
            grid,
            ocean,
            &wb,
            (-3.0, 3.0),
            (stretch.0 + 2.0 * third, stretch.1),
        ),
    );
    println!(
        "without the easterly and the thermocline (ticket M4-49's models): west third {:.2} °C, \
         east third {:.2} °C ({:+.2} K), {} years",
        west0 - 273.15,
        east0 - 273.15,
        west0 - east0,
        base.sea_surface.temperature.years
    );
    assert!(t.years <= 35, "{}", t.years);
    assert!(west - east >= 2.0, "{}", west - east);
    assert!(west >= 273.15 + 27.5, "{west}");
    assert!(east <= 273.15 + 26.0, "{east}");
    assert!(north - equator >= 1.0 && south - equator >= 1.0);
    for (k, f) in transport.iter().enumerate() {
        if k < 3 {
            assert!(*f <= -0.8, "{transport:?}");
        } else {
            assert!(*f >= 0.8, "{transport:?}");
        }
    }
    assert!(coldest.0 >= 273.15 + 15.0, "{coldest:?}");
    assert!(west0 - east0 < 2.0, "{}", west0 - east0);
}

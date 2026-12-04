//! The equatorial thermocline and the water the Ekman overturning brings up
//! from it (ticket M4-41; the parent module's documentation, "The
//! thermocline"): the thermocline's depth along the equator from the zonal
//! stress, the contrast `κ(h)` of the upwelled water, and the temperatures
//! of the warmest water and of the thermocline's water.

use core::f64::consts::PI;

use kuniumi_math::det;
use kuniumi_sphere::{SphereGrid, coords};

use super::SeaSurfaceParams;
use crate::stages::climate::circulation::MAX_SEA_LEVEL_TEMPERATURE_K;
use crate::stages::climate::insolation::MONTHS;
use crate::stages::climate::ocean::OceanParams;

/// The equatorial thermocline of a grid (the parent module's documentation,
/// "The thermocline"; ticket M4-41): the depth `h` of each cell and its
/// weight `g` in the equatorial band.
#[derive(Clone, Debug, PartialEq)]
pub struct Thermocline {
    /// `h` of each cell (m): `H + g Δh(λ)` at an ocean cell, bounded within
    /// the wind-driven layer `[0, H_w]` (ticket M4-53), `H` on land.
    pub depth_m: Vec<f64>,
    /// `g = exp(−φ² / (2 L_R²))` of each cell, `L_R` the equatorial Rossby
    /// radius ([`equatorial_radius_m`]): 1 on the equator.
    pub weight: Vec<f64>,
}

impl Thermocline {
    /// The flat thermocline of `grid`: `h = H` at every cell, with the
    /// weights of the planet of `ocean` (the thermocline of a stress without
    /// a zonal part).
    ///
    /// # Panics
    ///
    /// If the parameters are not valid, or `H` lies below the wind-driven
    /// layer (`H > H_w`, [`OceanParams::layer_depth_m`]).
    pub fn flat(params: &SeaSurfaceParams, ocean: &OceanParams, grid: &SphereGrid) -> Self {
        check(params, ocean);
        Self {
            depth_m: vec![params.thermocline_depth_m; grid.len()],
            weight: weights(params, ocean, grid),
        }
    }
}

/// Checks the parameters of the thermocline: its mean depth `H` within the
/// wind-driven layer `H_w` too, so that the bounds of the depth (the parent
/// module's documentation, "The thermocline"; ticket M4-53) keep a flat
/// thermocline at `H`.
fn check(params: &SeaSurfaceParams, ocean: &OceanParams) {
    assert!(
        params.is_valid(),
        "the thermocline needs valid parameters, got {params:?}"
    );
    assert!(
        ocean.is_valid(),
        "the thermocline needs finite positive ocean parameters, got {ocean:?}"
    );
    assert!(
        params.thermocline_depth_m <= ocean.layer_depth_m,
        "the thermocline's mean depth {} m must lie within the wind-driven layer of {} m",
        params.thermocline_depth_m,
        ocean.layer_depth_m
    );
}

/// The depth `h` (m) bounded within the wind-driven layer, `[0, H_w]` with
/// `H_w` = `deepest_m` (the parent module's documentation, "The
/// thermocline"; ticket M4-53): at the surface where the linear balance
/// would lift the thermocline above it, at the layer's base where it would
/// push it below.
fn within_layer(h: f64, deepest_m: f64) -> f64 {
    if h < 0.0 {
        0.0
    } else if h > deepest_m {
        deepest_m
    } else {
        h
    }
}

/// `c = √(ε g H)` (m/s), the speed of the thermocline's long gravity waves:
/// `ε` ([`SeaSurfaceParams::thermocline_stratification`]) times the
/// planet's gravity `g` of `ocean` is the reduced gravity `g′`, `H`
/// ([`SeaSurfaceParams::thermocline_depth_m`]) the mean depth. Earth
/// `√(0.03 × 100)` = 1.73 m/s.
pub fn thermocline_wave_speed_m_s(params: &SeaSurfaceParams, ocean: &OceanParams) -> f64 {
    (params.thermocline_stratification * ocean.surface_gravity_m_s2 * params.thermocline_depth_m)
        .sqrt()
}

/// `L_R = √(c / β)` (m), the equatorial Rossby radius of the thermocline
/// (`c` of [`thermocline_wave_speed_m_s`], `β = 2Ω / a` of `ocean`; Earth
/// 275 km, 2.47°): the half-width of the band in which the thermocline
/// follows the equator's zonal stress. Infinite where the planet does not
/// rotate.
pub fn equatorial_radius_m(params: &SeaSurfaceParams, ocean: &OceanParams) -> f64 {
    let beta = 2.0 * ocean.rotation_rate_rad_s / ocean.radius_m;
    if beta > 0.0 {
        (thermocline_wave_speed_m_s(params, ocean) / beta).sqrt()
    } else {
        f64::INFINITY
    }
}

/// `g = exp(−φ² / (2 L_R²))` of each cell of `grid`.
fn weights(params: &SeaSurfaceParams, ocean: &OceanParams, grid: &SphereGrid) -> Vec<f64> {
    let width_rad = equatorial_radius_m(params, ocean) / ocean.radius_m;
    grid.positions()
        .iter()
        .map(|&p| {
            let x = coords::lat_lon(p).0 / width_rad;
            det::exp(-0.5 * x * x)
        })
        .collect()
}

/// The equatorial thermocline of the annual-mean zonal stress `east_pa`
/// (Pa, one per cell of `grid`) over the ocean cells `ocean` of the planet of
/// `ocean_params` (the parent module's documentation, "The thermocline"):
/// the band's stress in `⌊2π/Δ⌋` bins of longitude (`Δ = √(4π/n)` the
/// grid's mean spacing), each the mean over the ocean cells within
/// `3 L_R` of the equator ([`equatorial_radius_m`]) weighted by area and
/// `g`; a bin is ocean where its ocean cells hold at least half the weight
/// of its cells (a bin without cells is ocean, its stress 0); along each run
/// of ocean bins, from west to east, the equatorial balance
/// `c² ∂h/∂x = τ / ρ₀` with the mean depth `H` over the run (its integral
/// at the bins' centres, `x` along the equator), and around a ring of
/// ocean bins the stress less its mean; each ocean cell's depth `H + g Δh`
/// of its bin, bounded within the wind-driven layer `[0, H_w]`
/// ([`OceanParams::layer_depth_m`] of `ocean_params`; ticket M4-53), which
/// moves no water elsewhere, so a run that reaches a bound no longer has
/// the mean depth `H`. Without
/// a zonal stress the thermocline is [`Thermocline::flat`], bit for bit.
///
/// # Panics
///
/// If the parameters are not valid (as [`Thermocline::flat`]), or `ocean`
/// or `east_pa` does not hold one finite value per cell.
pub fn equatorial_thermocline(
    params: &SeaSurfaceParams,
    ocean_params: &OceanParams,
    grid: &SphereGrid,
    ocean: &[bool],
    east_pa: &[f64],
) -> Thermocline {
    check(params, ocean_params);
    let n = grid.len();
    assert!(
        ocean.len() == n && east_pa.len() == n,
        "the thermocline needs one ocean flag and one stress per cell: {} and {} for {n} cells",
        ocean.len(),
        east_pa.len()
    );
    assert!(
        east_pa.iter().all(|t| t.is_finite()),
        "the thermocline needs finite stresses"
    );
    let weight = weights(params, ocean_params, grid);
    let band_rad = 3.0 * equatorial_radius_m(params, ocean_params) / ocean_params.radius_m;
    // At most `kuniumi_sphere::MAX_CELLS` cells: exact as f64.
    let spacing = (4.0 * PI / n as f64).sqrt();
    let bins = ((2.0 * PI / spacing).floor() as usize).max(1);
    let width = 2.0 * PI / bins as f64;
    let bin_of: Vec<usize> = grid
        .positions()
        .iter()
        .map(|&p| (((coords::lat_lon(p).1 + PI) / width).floor() as usize).min(bins - 1))
        .collect();
    let (mut all, mut sea, mut stress) = (vec![0.0; bins], vec![0.0; bins], vec![0.0; bins]);
    for i in 0..n {
        let lat = coords::lat_lon(grid.position(i as u32)).0;
        if lat.abs() < band_rad {
            let w = weight[i] * grid.area_sr(i as u32);
            let b = bin_of[i];
            all[b] += w;
            if ocean[i] {
                sea[b] += w;
                stress[b] += w * east_pa[i];
            }
        }
    }
    let wet: Vec<bool> = (0..bins).map(|b| sea[b] >= 0.5 * all[b]).collect();
    let tau: Vec<f64> = (0..bins)
        .map(|b| {
            if sea[b] > 0.0 {
                stress[b] / sea[b]
            } else {
                0.0
            }
        })
        .collect();
    let dx = ocean_params.radius_m * width;
    let c = thermocline_wave_speed_m_s(params, ocean_params);
    let scale = 1.0 / (ocean_params.seawater_density_kg_m3 * c * c);
    let mut tilt = vec![0.0; bins];
    // The depths of a run of bins (in their order, west to east) of the
    // stresses `run_tau`, with the mean depth `H`.
    let run_tilt = |run_tau: &[f64]| -> Vec<f64> {
        let mut x = Vec::with_capacity(run_tau.len());
        let mut sum = 0.0;
        for &t in run_tau {
            x.push(sum + 0.5 * t * dx);
            sum += t * dx;
        }
        let mut mean = 0.0;
        for &v in &x {
            mean += v;
        }
        mean /= x.len() as f64;
        x.iter().map(|v| (v - mean) * scale).collect()
    };
    if wet.iter().all(|&w| w) {
        // A ring of ocean: no coast takes the stress's mean.
        let mut mean = 0.0;
        for &t in &tau {
            mean += t;
        }
        mean /= bins as f64;
        let less: Vec<f64> = tau.iter().map(|t| t - mean).collect();
        tilt = run_tilt(&less);
    } else {
        for start in 0..bins {
            if !wet[start] || wet[(start + bins - 1) % bins] {
                continue;
            }
            let mut run = Vec::new();
            let mut b = start;
            while wet[b] {
                run.push(b);
                b = (b + 1) % bins;
            }
            let run_tau: Vec<f64> = run.iter().map(|&b| tau[b]).collect();
            for (&b, d) in run.iter().zip(run_tilt(&run_tau)) {
                tilt[b] = d;
            }
        }
    }
    let deepest = ocean_params.layer_depth_m;
    let depth_m = (0..n)
        .map(|i| {
            if ocean[i] {
                within_layer(
                    params.thermocline_depth_m + weight[i] * tilt[bin_of[i]],
                    deepest,
                )
            } else {
                params.thermocline_depth_m
            }
        })
        .collect();
    let thermocline = Thermocline { depth_m, weight };
    debug_assert!(thermocline.depth_m.iter().all(|h| h.is_finite()));
    thermocline
}

/// `κ(h) = κ F₁(h) / F₁(H)` (dimensionless), the contrast of the water
/// upwelled under a thermocline at the depth `depth_m` (m; the parent
/// module's documentation, "The thermocline"), with
/// `F₁(h) = (1 − tanh((h − z₀)/h*))/2 = 1 / (1 + exp(2 (h − z₀)/h*))`
/// (F.-F. Jin 1997; A. Timmermann, F.-F. Jin & J. Abshagen 2003, `z₀` =
/// 75 m, `h*` = 62 m) and `κ`, `H`, `z₀`, `h*` of `params`: `κ` itself,
/// bit for bit, at `h = H`; towards 0 under a deep thermocline and
/// `κ (1 + exp(2 (H − z₀)/h*)) / (1 + exp(−2 z₀/h*))` (Earth 0.893) under
/// one at the surface, the bound of [`equatorial_thermocline`] (ticket
/// M4-53); its limit as `h → −∞` is `κ (1 + exp(2 (H − z₀)/h*))` (Earth
/// 0.972).
pub fn upwelled_contrast(params: &SeaSurfaceParams, depth_m: f64) -> f64 {
    let e = |h: f64| {
        det::exp(
            2.0 * (h - params.thermocline_entrainment_depth_m) / params.thermocline_sharpness_m,
        )
    };
    params.upwelling_contrast * ((1.0 + e(params.thermocline_depth_m)) / (1.0 + e(depth_m)))
}

/// `T_w`, the warmest annual-mean sea-level temperature of an ocean cell
/// (K; the parent module's documentation, "The thermocline") of the
/// monthly mean sea-level temperatures `sea_level_k` (K, each month and
/// cell) over the ocean cells `ocean`: its months summed in order, over 12,
/// at least `T_fz` and at most `T_c` = 647.096 K
/// ([`MAX_SEA_LEVEL_TEMPERATURE_K`]); `T_fz` without an ocean cell.
///
/// # Panics
///
/// If `ocean` or a month does not hold one value per cell.
pub fn warmest_water_temperature_k(
    params: &SeaSurfaceParams,
    ocean: &[bool],
    sea_level_k: &[Vec<f64>; MONTHS],
) -> f64 {
    let n = ocean.len();
    for month in sea_level_k {
        assert_eq!(
            month.len(),
            n,
            "the warmest water needs one temperature per cell: {} for {n} cells",
            month.len()
        );
    }
    let freezing = params.freezing_temperature_k;
    let mut warmest = freezing;
    for i in 0..n {
        if ocean[i] {
            let mut sum = 0.0;
            for month in sea_level_k {
                sum += month[i];
            }
            let mean = sum / MONTHS as f64;
            debug_assert!(mean.is_finite(), "the annual mean of cell {i} is {mean}");
            if mean > warmest {
                warmest = mean;
            }
        }
    }
    if warmest > MAX_SEA_LEVEL_TEMPERATURE_K {
        MAX_SEA_LEVEL_TEMPERATURE_K
    } else {
        warmest
    }
}

/// `T_th = T_d + λ max(T_w − T_d, 0)` (K), the temperature of the
/// thermocline's water (the parent module's documentation, "The
/// thermocline"), of the deep water `deep_water_k` and the warmest water
/// `warmest_k` (K; [`warmest_water_temperature_k`]), with `λ` of `params`
/// ([`SeaSurfaceParams::thermocline_water_fraction`]).
pub fn thermocline_water_temperature_k(
    params: &SeaSurfaceParams,
    deep_water_k: f64,
    warmest_k: f64,
) -> f64 {
    let excess = warmest_k - deep_water_k;
    if excess > 0.0 {
        deep_water_k + params.thermocline_water_fraction * excess
    } else {
        deep_water_k
    }
}

#[cfg(test)]
mod tests;

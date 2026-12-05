//! The Ekman overturning of the surface layer (ticket M4-36; the parent
//! module's documentation, "The Ekman overturning"): the Ekman flux through
//! each Voronoi edge with the friction of the grid (ticket M4-45; "The
//! friction of the grid"), the months' transports of the surface layer with
//! their divergence and, with the thermocline, the heat of the water upwelled
//! from it (ticket M4-41; "The thermocline"), the ocean's implied northward
//! heat transport, and the deep water's temperature (ticket M4-44; "The
//! deep water").

use kuniumi_math::{Vec3, det};
use kuniumi_sphere::{SphereGrid, coords};

use super::{SeaSurfaceParams, check_inputs, ekman_transport_with_friction_m2_s};
use crate::stages::climate::circulation::MAX_SEA_LEVEL_TEMPERATURE_K;
use crate::stages::climate::insolation::MONTHS;
use crate::stages::climate::ocean::{OceanParams, WindStress};

/// `T_d`, the temperature of the deep water from which the upwelled water of
/// the Ekman overturning rises (K; the parent module's documentation, "The
/// deep water"; ticket M4-44), of a climate whose monthly mean sea-level
/// temperatures are `sea_level_k` (K, each month and cell) over the ocean
/// cells `ocean`: the coldest annual mean of an ocean cell (its months summed
/// in order, over 12), but at least `T_fz`
/// ([`SeaSurfaceParams::freezing_temperature_k`] of `params`) and at most
/// `T_c` = 647.096 K ([`MAX_SEA_LEVEL_TEMPERATURE_K`], the bound of the
/// circulation's temperatures, water's critical temperature); `T_fz`
/// without an ocean cell. Where some ocean cell's year is on average below
/// `T_fz`, as on Earth, whose polar seas lie under ice, `T_d` is `T_fz`, bit
/// for bit.
///
/// # Panics
///
/// If `ocean` or a month does not hold one value per cell.
pub fn deep_water_temperature_k(
    params: &SeaSurfaceParams,
    ocean: &[bool],
    sea_level_k: &[Vec<f64>; MONTHS],
) -> f64 {
    let n = ocean.len();
    for month in sea_level_k {
        assert_eq!(
            month.len(),
            n,
            "the deep water needs one temperature per cell: {} for {n} cells",
            month.len()
        );
    }
    let freezing = params.freezing_temperature_k;
    let mut coldest = f64::INFINITY;
    for i in 0..n {
        if ocean[i] {
            let mut sum = 0.0;
            for month in sea_level_k {
                sum += month[i];
            }
            let mean = sum / MONTHS as f64;
            debug_assert!(mean.is_finite(), "the annual mean of cell {i} is {mean}");
            if mean < coldest {
                coldest = mean;
            }
        }
    }
    if coldest == f64::INFINITY {
        freezing
    } else if coldest > MAX_SEA_LEVEL_TEMPERATURE_K {
        MAX_SEA_LEVEL_TEMPERATURE_K
    } else if coldest > freezing {
        coldest
    } else {
        freezing
    }
}

/// The Rayleigh friction of the Ekman overturning's transport on the grid
/// `grid` (1/s; the parent module's documentation, "The friction of the
/// grid"; ticket M4-45): `r = max(r_E, 2Ω sin(s Δ))`, with `r_E` and `s`
/// from `params` ([`SeaSurfaceParams::ekman_friction_rate_per_s`],
/// [`SeaSurfaceParams::ekman_layer_spacings`]), `2Ω` from `ocean_params`
/// and `Δ = √(4π/n)` the mean spacing of the grid's `n` cells (rad): the
/// equatorial frictional layer `|f| < r` at least `s` spacings wide on each
/// side of the equator, and `r_E` itself, bit for bit, wherever the grid
/// resolves it (`2Ω sin(s Δ) ≤ r_E`: Earth from 7,977 cells, 8-hour days
/// from 71,435, with `s` = 1) and where `s` is 0; `s Δ` at most `π/2`, the
/// layer then covering the sphere (`r = max(r_E, 2Ω)`).
pub fn overturning_friction_rate_per_s(
    params: &SeaSurfaceParams,
    ocean_params: &OceanParams,
    grid: &SphereGrid,
) -> f64 {
    let r_e = params.ekman_friction_rate_per_s;
    // At most `kuniumi_sphere::MAX_CELLS` cells: exact as f64.
    let spacing_rad = (4.0 * core::f64::consts::PI / grid.len() as f64).sqrt();
    // A layer of half-width beyond the pole (`s Δ > π/2`) covers the sphere:
    // the friction stays `2Ω`, rather than falling with the sine.
    let half_width_rad = params.ekman_layer_spacings * spacing_rad;
    let half_width_rad = if half_width_rad < core::f64::consts::FRAC_PI_2 {
        half_width_rad
    } else {
        core::f64::consts::FRAC_PI_2
    };
    let grid_rate = 2.0 * ocean_params.rotation_rate_rad_s * det::sin(half_width_rad);
    if grid_rate > r_e { grid_rate } else { r_e }
}

/// The Ekman flux of the surface layer under the stress `stress` through
/// each Voronoi edge (m³/s per CSR entry of `grid`, out of the cell):
/// `F_ij = R ℓ_ij M̄ · n_ij`, with `M̄ = (M_i + M_j)/2` the mean of the two
/// cells' Ekman transports (those of [`super::ekman_transport_m2_s`] with
/// the friction of the grid [`overturning_friction_rate_per_s`] in place of
/// `r_E`, the parent module's documentation, "The friction of the grid";
/// ticket M4-45; as 3-D vectors in
/// their tangent planes), `n_ij` the unit chord from the centre of `i` to
/// that of `j` (perpendicular to the Voronoi edge), `ℓ_ij R` the edge's
/// length and `R` the radius of `ocean_params`; 0 at every edge of a cell
/// that is not ocean (`ocean[i]` false), so no Ekman transport crosses a
/// coast (the parent module's documentation, "The Ekman overturning").
/// The flux of an edge is the same from both sides with the opposite sign,
/// bit for bit: `p_i − p_j` is `−(p_j − p_i)` and the mean is symmetric.
///
/// # Panics
///
/// If `ocean` does not hold one flag per cell, and as
/// [`super::ekman_transport_m2_s`].
pub fn ekman_flux_m3_s(
    params: &SeaSurfaceParams,
    ocean_params: &OceanParams,
    grid: &SphereGrid,
    ocean: &[bool],
    stress: &WindStress,
) -> Vec<f64> {
    let n = grid.len();
    assert_eq!(
        ocean.len(),
        n,
        "the Ekman flux needs one ocean flag per cell: {} flags for {n} cells",
        ocean.len()
    );
    check_inputs(params, ocean_params, grid, stress);
    let (east, north) = ekman_transport_with_friction_m2_s(
        overturning_friction_rate_per_s(params, ocean_params, grid),
        ocean_params,
        grid,
        stress,
    );
    let transport: Vec<Vec3> = (0..n)
        .map(|i| {
            let p = grid.position(i as u32);
            coords::east(p) * east[i] + coords::north(p) * north[i]
        })
        .collect();
    let radius = ocean_params.radius_m;
    let mut flux_m3_s = Vec::new();
    for i in 0..n {
        let p = grid.position(i as u32);
        let lengths = grid.edge_lengths_rad(i as u32);
        for (s, &j) in grid.neighbors(i as u32).iter().enumerate() {
            let j = j as usize;
            if !(ocean[i] && ocean[j]) {
                flux_m3_s.push(0.0);
                continue;
            }
            let chord = grid.position(j as u32) - p;
            let mean = (transport[i] + transport[j]) * 0.5;
            flux_m3_s.push(radius * lengths[s] * (mean.dot(chord) / chord.length()));
        }
    }
    debug_assert!(flux_m3_s.iter().all(|f| f.is_finite()));
    flux_m3_s
}

/// The ocean's northward heat transport (W) across each latitude of
/// `latitudes_rad` (radians, in [−π/2, π/2]) implied by the heat
/// convergence `convergence_w` (W, one per cell of `grid`, summing to 0
/// over the planet, as [`super::SeaSurfaceModel::ocean_heat_convergence_w`]):
/// the convergence of the cells north of it, whose centres lie above
/// `z = sin φ` (summed in index order), the heat the ocean carries into
/// them across that latitude (K. E. Trenberth & J. M. Caron 2001,
/// "Estimates of meridional atmosphere and ocean heat transports", J.
/// Climate 14, 3433–3443: the "implied" transport).
///
/// # Panics
///
/// If `convergence_w` does not hold one finite value per cell, or a
/// latitude is not finite or outside [−π/2, π/2].
pub fn northward_heat_transport_w(
    grid: &SphereGrid,
    convergence_w: &[f64],
    latitudes_rad: &[f64],
) -> Vec<f64> {
    assert_eq!(
        convergence_w.len(),
        grid.len(),
        "the heat transport needs one convergence per cell"
    );
    assert!(
        convergence_w.iter().all(|c| c.is_finite()),
        "the heat transport needs a finite convergence"
    );
    let half_pi = core::f64::consts::FRAC_PI_2;
    latitudes_rad
        .iter()
        .map(|&lat| {
            // Written so that NaN fails.
            assert!(
                (-half_pi..=half_pi).contains(&lat),
                "a latitude is in [−π/2, π/2], got {lat}"
            );
            let z = det::sin(lat);
            let mut sum = 0.0;
            for (p, c) in grid.positions().iter().zip(convergence_w) {
                if p.z > z {
                    sum += c;
                }
            }
            sum
        })
        .collect()
}

/// The months' transports of the surface layer with the Ekman overturning
/// (the parent module's documentation, "The Ekman overturning"), in the
/// units of the rows of the sub-step per kelvin: `q_e = ρ_w c_w (Q_e +
/// F_e) / R²` per CSR entry, the divergence `δ_i = Σ_e q_e` of each cell,
/// `Σ_i δ_i T_d`, and their annual means.
#[derive(Clone, Debug)]
pub(super) struct Overturning {
    /// `q_e` of each month per CSR entry, out of the cell.
    pub(super) advection: [Vec<f64>; MONTHS],
    /// `δ_i` of each month (positive where water rises).
    pub(super) divergence: [Vec<f64>; MONTHS],
    /// `Σ_i δ_i T_d` of each month, the deep ocean's constant.
    pub(super) deep: [f64; MONTHS],
    /// The annual mean of `δ`.
    pub(super) mean_divergence: Vec<f64>,
    /// `Σ_i δ̄_i T_d`.
    pub(super) mean_deep: f64,
    /// With the thermocline of ticket M4-41, the upwelled water's heat beyond
    /// `T_d` (the parent module's documentation, "The thermocline").
    pub(super) reference: Option<Reference>,
}

/// The heat that the water upwelled from the thermocline brings beyond that
/// of water at `T_d`, `u_i (T_ref,i − T_d)` with `u_i = κ_i max(δ_i, 0)`, in
/// the units of the rows (the parent module's documentation, "The
/// thermocline"; ticket M4-41).
#[derive(Clone, Debug)]
pub(super) struct Reference {
    /// Of each month and cell.
    pub(super) months: [Vec<f64>; MONTHS],
    /// Of each month, summed over the cells in index order.
    pub(super) sums: [f64; MONTHS],
    /// The annual mean of each cell (its months summed in order, over 12).
    pub(super) mean: Vec<f64>,
    /// The annual means summed over the cells in index order.
    pub(super) mean_sum: f64,
    /// `T_ref,i − T_d` of each cell (K), whose sum with `T_d` the stable
    /// column compares with the mixed layer (the parent module's
    /// documentation, "The stable column"; ticket M4-58).
    pub(super) excess_k: Vec<f64>,
}

impl Overturning {
    /// The transports of the gyres `transport_m3_s` and of the months'
    /// Ekman fluxes `ekman_m3_s` (m³/s per CSR entry `offsets`, checked by
    /// the caller), in place of the latter, with the heat capacity of a
    /// cubic metre of sea water `capacity` (J m⁻³ K⁻¹), the radius
    /// `radius_m` and the deep water's temperature `t_d` (K; `T_fz` unless
    /// the coupled loop gives another, ticket M4-44).
    pub(super) fn new(
        offsets: &[u32],
        transport_m3_s: &[f64],
        mut ekman_m3_s: [Vec<f64>; MONTHS],
        (capacity, radius_m, t_d): (f64, f64, f64),
    ) -> Self {
        let r2 = radius_m * radius_m;
        for month in &mut ekman_m3_s {
            for (f, q) in month.iter_mut().zip(transport_m3_s) {
                *f = capacity * (q + *f) / r2;
            }
        }
        let advection = ekman_m3_s;
        let n = offsets.len() - 1;
        let divergence: [Vec<f64>; MONTHS] = core::array::from_fn(|m| {
            (0..n)
                .map(|i| {
                    let mut sum = 0.0;
                    for &q in &advection[m][offsets[i] as usize..offsets[i + 1] as usize] {
                        sum += q;
                    }
                    sum
                })
                .collect()
        });
        let deep = core::array::from_fn(|m| {
            let mut sum = 0.0;
            for &d in &divergence[m] {
                sum += d;
            }
            sum * t_d
        });
        let mut mean_divergence = vec![0.0; n];
        for month in &divergence {
            for (m, d) in mean_divergence.iter_mut().zip(month) {
                *m += d;
            }
        }
        for m in &mut mean_divergence {
            *m /= MONTHS as f64;
        }
        let mut sum = 0.0;
        for &d in &mean_divergence {
            sum += d;
        }
        Self {
            advection,
            divergence,
            deep,
            mean_divergence,
            mean_deep: sum * t_d,
            reference: None,
        }
    }

    /// The upwelled water of the thermocline (the parent module's
    /// documentation, "The thermocline"; ticket M4-41) with each cell's
    /// contrast `kappas` (`κ_i`) and `excess_k` (`T_ref,i − T_d`, K): the heat
    /// `κ_i max(δ_i, 0) (T_ref,i − T_d)` of each month and cell, which the
    /// rows' right-hand sides and the deep ocean's constant take.
    pub(super) fn set_reference(&mut self, kappas: &[f64], excess_k: &[f64]) {
        let months: [Vec<f64>; MONTHS] = core::array::from_fn(|m| {
            self.divergence[m]
                .iter()
                .zip(kappas.iter().zip(excess_k))
                .map(|(&d, (&k, &e))| if d > 0.0 { k * d * e } else { 0.0 })
                .collect()
        });
        let sums = core::array::from_fn(|m| {
            let mut sum = 0.0;
            for &x in &months[m] {
                sum += x;
            }
            sum
        });
        let n = kappas.len();
        let mut mean = vec![0.0; n];
        for month in &months {
            for (m, x) in mean.iter_mut().zip(month) {
                *m += x;
            }
        }
        for m in &mut mean {
            *m /= MONTHS as f64;
        }
        let mut mean_sum = 0.0;
        for &x in &mean {
            mean_sum += x;
        }
        self.reference = Some(Reference {
            months,
            sums,
            mean,
            mean_sum,
            excess_k: excess_k.to_vec(),
        });
    }
}

#[cfg(test)]
mod tests;

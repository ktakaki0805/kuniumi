//! The Ekman overturning of the surface layer (ticket M4-36; the parent
//! module's documentation, "The Ekman overturning"): the Ekman flux through
//! each Voronoi edge, the months' transports of the surface layer with their
//! divergence, the ocean's implied northward heat transport, and the deep
//! water's temperature (ticket M4-44; "The deep water").

use kuniumi_math::{Vec3, det};
use kuniumi_sphere::{SphereGrid, coords};

use super::{SeaSurfaceParams, ekman_transport_m2_s};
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

/// The Ekman flux of the surface layer under the stress `stress` through
/// each Voronoi edge (m³/s per CSR entry of `grid`, out of the cell):
/// `F_ij = R ℓ_ij M̄ · n_ij`, with `M̄ = (M_i + M_j)/2` the mean of the two
/// cells' Ekman transports ([`ekman_transport_m2_s`], as 3-D vectors in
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
/// [`ekman_transport_m2_s`].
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
    let (east, north) = ekman_transport_m2_s(params, ocean_params, grid, stress);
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
        }
    }
}

#[cfg(test)]
mod tests;

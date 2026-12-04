//! The lateral mixing of the mixed layer (ticket M4-54; the parent module's
//! documentation, "The lateral mixing"): the exchange of heat between
//! neighbouring ocean cells by the mesoscale eddies of the surface ocean.

use super::SeaSurfaceParams;
use crate::stages::climate::energy_balance::{EnergyBalance, EnergyBalanceParams};

/// The exchange `e_ij = C_ml K_h w_ij / R²` of each CSR entry `(offsets,
/// neighbors)` of the grid of `balance` (the units of the rows per kelvin,
/// W/K over `R²`): between two ocean cells the mixed layer's heat capacity
/// per square metre `C_ml = ρ_w c_w H_ml` (`params`' water and the energy
/// balance's mixed layer of 75 m) times the diffusivity `K_h`
/// ([`SeaSurfaceParams::lateral_mixing_m2_s`]) times the weight `w_ij =
/// ℓ_ij / d_ij` of the energy balance's Laplacian over the square of the
/// radius `radius_m` (m); 0 towards land. The same from both sides, bit for
/// bit. Empty where `K_h` is 0, so that the operators without the mixing are
/// those before it, bit for bit.
pub(super) fn lateral_exchange(
    params: &SeaSurfaceParams,
    balance: &EnergyBalance,
    (offsets, neighbors): (&[u32], &[u32]),
    radius_m: f64,
) -> Vec<f64> {
    let n = balance.len();
    let diffusivity_m2_s = params.lateral_mixing_m2_s;
    if diffusivity_m2_s == 0.0 {
        return Vec::new();
    }
    let r2 = radius_m * radius_m;
    let coefficient = params.volumetric_heat_capacity_j_m3_k
        * EnergyBalanceParams::MIXED_LAYER_DEPTH_M
        * diffusivity_m2_s
        / r2;
    let ocean = balance.ocean();
    let laplacian = balance.laplacian();
    let mut exchange = Vec::with_capacity(neighbors.len());
    for i in 0..n {
        let weights = laplacian.weights(i as u32);
        for (s, k) in (offsets[i] as usize..offsets[i + 1] as usize).enumerate() {
            let j = neighbors[k] as usize;
            exchange.push(if ocean[i] && ocean[j] {
                coefficient * weights[s]
            } else {
                0.0
            });
        }
    }
    exchange
}

#[cfg(test)]
mod tests;

//! The sea ice's thickness in the two layers (ticket M4-70): the ice node's
//! enthalpy, the conduction through the ice and the consistent state (the
//! parent module's "The ice's thickness").

use super::SeaSurfaceParams;
use crate::stages::climate::energy_balance::EnergyBalanceParams;

/// The thermodynamic sea ice of Wagner & Eisenman (2015) in the two layers
/// (the parent module's "The ice's thickness"): the constants of an ocean
/// cell's surface node and its ice node.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Ice {
    /// `k_i` (W m⁻¹ K⁻¹), positive.
    conductivity_w_m_k: f64,
    /// `L_ice`, the latent heat of the ice over the sea's ramp (J/m²).
    ramp_j_m2: f64,
    /// `C_ml = C_ocean − C_air`, the surface node's heat capacity in open
    /// water, the mixed layer's (J m⁻² K⁻¹): the ice node's unit.
    mixed_j_m2_k: f64,
    /// `T_m` (K), the top of the sea's ramp.
    melting_k: f64,
    /// `T_fz` (K), the bottom of the sea's ramp, where the surface of thick
    /// ice is held while it melts.
    freezing_k: f64,
    /// `x_max` (K), the ice node of ice at the cap `h_max` (ticket M4-71),
    /// infinite for no cap.
    cap_k: f64,
}

impl Ice {
    /// The ice of the energy balance's parameters `balance` and the sea
    /// surface's `sea` (valid), none where `k_i` is 0.
    pub(super) fn new(balance: &EnergyBalanceParams, sea: &SeaSurfaceParams) -> Option<Self> {
        let ramp_j_m2 = balance.sea_ice_latent_heat_j_m2;
        let mixed_j_m2_k = balance.ocean_heat_capacity_j_m2_k - balance.land_heat_capacity_j_m2_k;
        let cap_k = if sea.sea_ice_max_thickness_m.is_finite() {
            (SeaSurfaceParams::SEA_ICE_VOLUMETRIC_LATENT_HEAT_J_M3 * sea.sea_ice_max_thickness_m
                - ramp_j_m2)
                / mixed_j_m2_k
        } else {
            f64::INFINITY
        };
        (sea.sea_ice_conductivity_w_m_k > 0.0).then_some(Self {
            conductivity_w_m_k: sea.sea_ice_conductivity_w_m_k,
            ramp_j_m2,
            mixed_j_m2_k,
            melting_k: balance.melting_temperature_k,
            freezing_k: balance.sea_water_freezing_temperature_k,
            cap_k,
        })
    }

    /// `C_ml` (J m⁻² K⁻¹): the latent heat of the ice beyond the ramp's is
    /// `C_ml x` for the ice node `x` (K).
    pub(super) fn mixed_j_m2_k(&self) -> f64 {
        self.mixed_j_m2_k
    }

    /// `T_fz` (K): the surface of thick ice is at most this.
    pub(super) fn freezing_k(&self) -> f64 {
        self.freezing_k
    }

    /// The thickness of the ice under full cover with the ice node `x` (K):
    /// `h = (L_ice + C_ml x) / (ρ_i L_f)` (m), 1.24 m at `x` = 0.
    pub(super) fn thickness_m(&self, ice_k: f64) -> f64 {
        (self.ramp_j_m2 + self.mixed_j_m2_k * ice_k)
            / SeaSurfaceParams::SEA_ICE_VOLUMETRIC_LATENT_HEAT_J_M3
    }

    /// The conduction through the ice under full cover with the ice node
    /// `x` (K), `κ = k_i / h` (W m⁻² K⁻¹): Wagner & Eisenman's (2015, eq. 8)
    /// `k (T_m − T₀)/h` per kelvin, with the linear profile of an ice whose
    /// heat capacity is neglected.
    pub(super) fn conductance_w_m2_k(&self, ice_k: f64) -> f64 {
        self.conductivity_w_m_k / self.thickness_m(ice_k)
    }

    /// The conduction through the ice under full cover over a sub-step of
    /// `dt` (s) from the ice node `x` and the surface at `T_o` (K) at its
    /// start, with the cap of ticket M4-71 (the parent module's "The cap"):
    /// [`conductance_w_m2_k`](Self::conductance_w_m2_k), `κ = k_i/h`, at
    /// most `C_ml (x_max − x) / (Δt (T_fz − T_o))`, the conduction that
    /// freezes the ice up to the cap within the sub-step at the start's
    /// surface, so that it falls continuously to 0 as the ice reaches the
    /// cap; 0 at and beyond the cap (ice that a run's extrapolation moved
    /// there); `κ` itself, bit for bit, where the surface is at or above
    /// `T_fz` or there is no cap.
    pub(super) fn substep_conductance_w_m2_k(&self, ice_k: f64, surface_k: f64, dt_s: f64) -> f64 {
        let free = self.conductance_w_m2_k(ice_k);
        if self.cap_k == f64::INFINITY {
            return free;
        }
        if ice_k >= self.cap_k {
            return 0.0;
        }
        let drop_k = self.freezing_k - surface_k;
        if drop_k <= 0.0 {
            return free;
        }
        let most = self.mixed_j_m2_k * (self.cap_k - ice_k) / (dt_s * drop_k);
        if most < free { most } else { free }
    }

    /// `H_o(T)`, the enthalpy of an ocean cell's surface node at `T` (K) in
    /// J/m², 0 at `T_m`: `C_ml (T − T_m)` in open water, `−L_ice (T_m −
    /// T)/(T_m − T_fz)` on the ramp, `−L_ice` under full ice (the two
    /// layers' enthalpy of the cell less its column of air).
    pub(super) fn surface_enthalpy_j_m2(&self, temperature_k: f64) -> f64 {
        if temperature_k >= self.melting_k {
            self.mixed_j_m2_k * (temperature_k - self.melting_k)
        } else if temperature_k >= self.freezing_k {
            -(self.ramp_j_m2 * (self.melting_k - temperature_k)
                / (self.melting_k - self.freezing_k))
        } else {
            -self.ramp_j_m2
        }
    }

    /// The consistent state of a surface node at `T` (K) with the ice node
    /// `x` (K) (the parent module's "The ice's thickness"): `(T, x)` itself,
    /// bit for bit, where `x` is 0 or `x > 0` and `T ≤ T_fz`; otherwise the
    /// state of the same enthalpy `E = H_o(T) − C_ml x`: where `E ≤ −L_ice`
    /// the ice beyond the ramp `x = (−L_ice − E)/C_ml` under a surface at
    /// `min(T, T_fz)`, else no ice beyond the ramp and the surface on the
    /// ramp or in open water at `H_o⁻¹(E)`.
    pub(super) fn consistent(&self, temperature_k: f64, ice_k: f64) -> (f64, f64) {
        if ice_k == 0.0 || (ice_k > 0.0 && temperature_k <= self.freezing_k) {
            return (temperature_k, ice_k);
        }
        let enthalpy = self.surface_enthalpy_j_m2(temperature_k) - self.mixed_j_m2_k * ice_k;
        if enthalpy <= -self.ramp_j_m2 {
            let surface = if temperature_k < self.freezing_k {
                temperature_k
            } else {
                self.freezing_k
            };
            (surface, (-self.ramp_j_m2 - enthalpy) / self.mixed_j_m2_k)
        } else if enthalpy < 0.0 {
            (
                self.melting_k + enthalpy * (self.melting_k - self.freezing_k) / self.ramp_j_m2,
                0.0,
            )
        } else {
            (self.melting_k + enthalpy / self.mixed_j_m2_k, 0.0)
        }
    }
}

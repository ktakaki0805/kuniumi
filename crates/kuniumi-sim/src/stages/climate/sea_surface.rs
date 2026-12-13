//! The sea-surface temperature: the energy balance with the heat carried by
//! the ocean currents and taken by coastal upwelling (design: 気候モデル /
//! 構成要素, row 海面水温; ticket M4-05), or by the Ekman overturning of its
//! surface layer with equatorial, open-ocean and coastal upwelling (below,
//! "The Ekman overturning"; ticket M4-36), the Climate stage's since ticket
//! M4-49 ([`SeaSurfaceParams::earth`]; the coastal upwelling alone with
//! `ekman_overturning` off and in [`SeaSurfaceParams::single_layer`]), whose
//! upwelled water rises in the equatorial band from a thermocline that
//! follows the zonal stress along the equator (below, "The thermocline";
//! ticket M4-41), the Climate stage's since ticket M4-52, and whose mixed
//! layer mixes laterally with its neighbours (below, "The lateral mixing";
//! ticket M4-54), the Climate stage's since that ticket, and whose upwelled
//! water is never warmer than the mixed layer it rises into (below, "The
//! stable column"; ticket M4-58), the Climate stage's since that ticket.
//!
//! The design asks that the currents move heat ("海流で熱を移流") and that
//! coastal upwelling on the eastern shores of the oceans cool the sea
//! ("東岸の沿岸湧昇で冷やす"): warm western boundary currents warm the high
//! latitudes, and equatorward eastern boundary currents with upwelling cool
//! the subtropical west coasts of the continents.
//!
//! # The model
//!
//! The variable stays the sea-level temperature `T_i` of the energy balance
//! ([`super::energy_balance`], ticket M4-02). Over the ocean it is the
//! temperature of the mixed layer, the sea-surface temperature (an ocean
//! cell has no height above sea level, so its surface temperature is the
//! same, bit for bit). Two source terms join each cell's balance, in the
//! units of the energy balance's rows (W m⁻² times the cell's area `a_i` on
//! the unit sphere; a physical heat flow in W divided by `R²`):
//!
//! ```text
//! a_i C_i dT_i/dt = a_i [Q_i (1 − α_i) − A − B (T_i − T₀)] + D Σ_j w_ij (T_j − T_i)
//!                   − (ρ_w c_w / R²) Σ_e Q_e T_up(e)                 (advection)
//!                   − u_i (T_i − T_fz)                               (upwelling)
//!                   + s_i Σ_k u_k (T_k − T_fz)                       (its return)
//! ```
//!
//! (on land under an ice sheet's surface inversion `I_i` the emission is
//! `A + B (T_i − I_i − T₀)`, the law at the surface the model reports,
//! within the law's fitted range; [`super::energy_balance`], "Ice sheets";
//! ticket M4-69).
//!
//! - **Advection.** `Q_e` is the transport of the currents through each
//!   Voronoi edge out of the cell ([`super::ocean::OceanCurrents::
//!   transport_m3_s`], m³/s: exactly 0 through coasts and antisymmetric bit
//!   for bit), `T_up(e)` the temperature of the cell the water comes from
//!   (first-order upwind, monotone) and `ρ_w c_w` the volumetric heat
//!   capacity of sea water. The whole wind-driven layer carries the
//!   sea-surface temperature: its transport `Hψ` does not depend on the
//!   layer's depth `H`, and neither does the heat it carries. In flux form
//!   the flux of an edge leaves one cell exactly as it enters the other, so
//!   the advection conserves heat in every basin
//!   ([`SeaSurfaceModel::advective_heat_flux_w`]).
//! - **Upwelling** ([`coastal_upwelling_m3_s`]). The Ekman transport of the
//!   surface layer ([`ekman_transport_m2_s`]),
//!
//!   ```text
//!   M = (r_E T − f k × T) / (r_E² + f²),   T = τ / ρ₀,   f = 2Ω sin φ
//!   ```
//!
//!   (m²/s), is `T × k / f`, 90° to the right of the stress in the north
//!   and to the left in the south, away from the equator, and downwind
//!   where `f` vanishes: the Rayleigh friction `r_E` = (2 days)⁻¹ of the
//!   surface layer of S. E. Zebiak & M. A. Cane (1987, "A model El
//!   Niño–Southern Oscillation", Mon. Wea. Rev. 115, 2262–2278), which
//!   matters within about 3° of the equator (`|f| = r_E` at 2.3° on Earth).
//!   No Ekman transport crosses a coast, so what the transport of a coastal
//!   cell carries out through its open edges has to come from below:
//!   `W_i = max(0, R Σ_{j land} ℓ_ij M_i · n_ij)` (m³/s), `n_ij` the unit
//!   vector from the land neighbour `j` towards `i` in the tangent plane of
//!   `i` (the Voronoi edge is perpendicular to it) and `ℓ_ij R` the edge's
//!   length. It is 0 away from the coasts and where the transport is
//!   onshore: downwelling does not change the temperature of the mixed
//!   layer. Each month has its own, from the month's stress
//!   ([`super::ocean::monthly_wind_stress`]), so upwelling follows the
//!   seasons, while the currents are those of the annual-mean wind, as the
//!   design says (気候モデル / 計算の流れ).
//! - **The upwelled water** is colder than the mixed layer by
//!   `κ (T_i − T_fz)`: below the mixed layer the temperature has fallen the
//!   fraction `κ` of the way from the surface towards `T_fz`, the freezing
//!   point of sea water, near which deep water forms. Linear in `T_i`, so it
//!   is solved implicitly; it does not cool water below freezing and
//!   vanishes over cold polar water, whose column is nearly uniform. So
//!   `u_i = κ ρ_w c_w W_i / R²`. Until the sea ice of ticket M4-11 a sea
//!   surface below `T_fz` warmed slightly where it upwelled (on the
//!   40,000-cell Earth 1,239 of the 9,871 months in which a cell upwelled,
//!   down to 255.4 K; ticket M4-05, review); now its water lies at `T_fz`
//!   under its ice and upwelling takes nothing (below, "Sea ice"). `κ` =
//!   0.3 is provisional (approved by the owner in ticket M4-05; ticket
//!   M4-08 calibrates it on Earth): upwelled
//!   water 6.5 K colder under a 20 °C sea, of the order of the several
//!   kelvin by which the cool coastal bands of the eastern boundary
//!   upwelling systems, 50–150 km wide, are colder than the sea offshore.
//! - **The return.** The deep ocean is in a steady state, so the heat that
//!   upwelling takes from the coasts goes back to the sea surface elsewhere,
//!   through the overturning and mixing that close the deep ocean's budget.
//!   The model returns it to the ocean cells in proportion to their areas,
//!   `s_i = a_i / Σ_ocean a` (0 on land), so upwelling moves heat without
//!   creating or destroying any. Without the return the coasts of the
//!   Earth-parameter world of seed 1 would be a sink of 2.4 W/m² averaged
//!   over the planet, which would cool its mean by 0.8 K (ticket M4-05,
//!   prototype).
//! - **Sea ice** (tickets M4-11 and M4-28). The heat stored by an ocean
//!   cell is the enthalpy `H(T)` of the energy balance
//!   ([`super::energy_balance`], "Sea ice"): the heat capacity of open
//!   water from `T_m` on, the latent heat of the ice over the sea's ramp
//!   to its freezing point `T_fz` (the energy balance's
//!   [`EnergyBalanceParams::SEA_WATER_FREEZING_TEMPERATURE_K`], the same
//!   as the water's here), the column of air under full ice.
//!   The water the currents carry and upwelling brings up is the mixed
//!   layer's, at `θ(T) = max(T, T_fz)`: a cell colder than `T_fz` holds
//!   water at its freezing point under its ice. So the advective flux of
//!   an edge is `ρ_w c_w Q_e θ(T_up)`, the same from both sides (the
//!   advection still conserves heat), upwelling takes `u_i (θ(T_i) − T_fz)`
//!   (nothing under ice), and the heat the currents bring into a frozen
//!   cell, `Σ_in ρ_w c_w |Q_e| (θ_up − T_fz)`, melts its ice. The ice does
//!   not move. With the mixed layer the sea ice can have a thickness
//!   instead ("The ice's thickness", below; ticket M4-70).
//! - **The winter inversion** (ticket M4-28). The atmosphere's diffusion
//!   takes the shares of the energy balance ([`super::energy_balance`],
//!   "The winter inversion"): across each edge `D w_ij h_ij`, with `h_ij`
//!   the harmonic mean of the two cells' shares at the start of the
//!   sub-step, less than 1 over snow and ice in the dark. The advection is
//!   the ocean's and keeps its fluxes. With the mixed layer (below, "The
//!   mixed layer") the shares are the land's only (ticket M4-37).
//!
//! # Time stepping
//!
//! The sub-steps of the energy balance (four a month, backward Euler, the
//! month's albedo at the temperatures at the start of the sub-step), with
//! the advection and the upwelling in the same implicit system, without
//! operator splitting ([`SeaSurfaceModel::substep`]):
//!
//! ```text
//! [a_i (C_i/Δt + B) + Σ_{e out} q_e + u_i] T'_i + D Σ_j w_ij h_ij (T'_i − T'_j) − Σ_{e in} |q_e| T'_j
//!     = a_i (C_i T_i/Δt + Q_i (1 − α_i) − A + B T₀) + u_i T_fz + s_i Σ_k u_k (T'_k − T_fz)
//! ```
//!
//! with `q_e = ρ_w c_w Q_e / R²` (and `h_ij` the shares of the winter
//! inversion, below, 1 without snow or ice in the dark). Without the return the matrix is a
//! non-symmetric M-matrix (the upwind fluxes), the same in every sub-step
//! of a month: it is solved by BiCGSTAB preconditioned by the multigrid of
//! [`crate::multigrid`] ([`crate::multigrid::bicgstab`], ticket M4-09) to
//! a relative residual of [`SOLVER_TOLERANCE`], started from the state.
//! One hierarchy serves the twelve months, which differ only in the
//! upwelling on the diagonal (with the Ekman overturning in their
//! advection too, below, "The Ekman overturning"): that of the matrix with
//! the annual-mean
//! upwelling, with the aggregates and prolongators of the energy balance's
//! symmetric sub-step matrix (the V-cycle smooths each month's own matrix
//! on the finest level). The return is
//! a rank-one term, `A − s uᵀ`, solved exactly by the Sherman–Morrison
//! formula with the vector `z = A⁻¹ s` of each month, computed the first
//! time the month's open water takes it (ticket M4-30; in
//! [`SeaSurfaceModel::new`] until then, though on Earth some cell is under
//! ice in every month, so that the 12 solves of each year's model were
//! never used): `T' = y + z (u·y) / (1 − u·z)` with
//! `y = A⁻¹ (b − s Σu T_fz)`. The columns of the diffusion and of the
//! advection sum to zero, so `1 − u·z` equals the sum of the masses
//! `a_i (C_i/Δt + B)` times `z_i`, which is how it is computed (a sum of
//! positive terms). An explicit advection would need sub-steps of about a
//! day against the 7.6 days of the energy balance's: the shortest upwind
//! time, a cell's heat capacity over the heat its outflow carries, is
//! 2.6 days on 10,000 cells and 1.2 days on 40,000, and it shortens as the
//! cells shrink (ticket M4-05). The
//! energy balance without currents keeps its conjugate-gradient path.
//!
//! Under sea ice (ticket M4-11) the step is Newton's method on the pieces
//! of the enthalpy, as the energy balance's ([`super::energy_balance`],
//! "Time stepping"), and on whether each cell's water is at `T_fz` (with the
//! stable column also on whether each upwelling cell's water rises at its
//! own temperature, below, "The stable column"; ticket M4-58): each
//! iteration takes the slope `c_i` of the piece of the iterate for `C_i`
//! (the storage term on the right as the energy balance forms it) and the
//! cells colder than `T_fz` with their water at `T_fz`, which takes their
//! advective outflow off their diagonal and their inflow into their
//! neighbours off the neighbours' rows (`q_e T_fz` goes to the right-hand
//! side) and their upwelling out of `u`. The return is solved inside
//! BiCGSTAB, whose operator is `A − s uᵀ`, a product with the matrix and a
//! dot product, preconditioned by the multigrid of `A`
//! ([`crate::multigrid::bicgstab_rank_one`]; ticket M4-30): the
//! preconditioned operator is the identity but for a rank one, which costs
//! about one more iteration, where Sherman–Morrison needed `z = A⁻¹ s` of
//! each iteration's matrix, a second solve to 10⁻¹² (until ticket M4-30;
//! below). The iteration stops when no cell has changed its piece or the
//! state of its water (exact), or after
//! [`super::energy_balance::ENTHALPY_ITERATIONS`]; the matrix is not
//! symmetric and the masks act off the diagonal, so Brugnano & Casulli's
//! finite termination is not proven here, but on Earth's world of 10,000
//! cells every sub-step of a year from the warm start settles within 4
//! iterations. A sub-step without ice is the system above, bit for bit. An
//! iteration under ice, or under the winter inversion of ticket M4-28,
//! whose diffusion's entries change too (`operator_with`, with the shares),
//! builds its own matrix and solves it with the coarse levels of the
//! month's first such iteration, made on the aggregates of the energy
//! balance's ([`Multigrid::with_prolongators_of`], with its fallbacks since
//! ticket M4-42, [`Multigrid::with_fallbacks`]) and kept for the month's
//! later iterations and sub-steps, as the energy balance's
//! ([`super::energy_balance`], "Time stepping"; ticket M4-30); and each
//! sub-step starts from the pieces that the year before predicts, or the
//! month's sub-step before, as the energy balance's. On Earth's world of
//! 10,000 cells the coupled sea surface took 2.65 iterations a sub-step,
//! each solve 5.1 iterations of BiCGSTAB and each `z` 8.8 (ticket M4-11);
//! in its coupled loop of 19 years 2.72 iterations a sub-step, each solving
//! its system in 5.22 iterations of BiCGSTAB and its `z` in 8.30 (and the
//! 12 `z` of each year's model, 228 in all, unused); with the month's
//! hierarchy, the year before's prediction and the return inside BiCGSTAB
//! 1.79, each solve 4.40, and no `z` (ticket M4-30, release).
//!
//! **The solver fallbacks** (ticket M4-42; [`crate::multigrid`],
//! "Fallbacks"). Every hierarchy of the sea surface (the months' of open
//! water, the iterations' under ice or the winter inversion, the frozen
//! sub-steps', the warm start's and the balance step's, with one layer and
//! with two) is made by [`Multigrid::with_fallbacks`], which takes the
//! unsmoothed aggregation of the same symmetric matrix, or the matrix's
//! single level, where a coarse level of the smoothed one loses its positive
//! diagonal; and every solve (the sub-steps', the frozen sub-steps', the
//! return's `z`, the balance step's and the partial years' answers) by
//! [`crate::multigrid::bicgstab_with_fallbacks`], which solves a system that
//! has not converged within [`SOLVER_MAX_ITERATIONS`] again from its start
//! with the W-cycle of the unsmoothed aggregation and then with the single
//! level, each within as many, and where none converges keeps the start of
//! that solve: the sub-step (or frozen sub-step) stops at the values that
//! Newton iteration started from (its start, the prediction it took, or an
//! earlier iteration's solution), unsettled, its budget's `solve`
//! unconverged (a return's `z` that does not
//! converge is not used either: the sub-step then solves its return inside
//! BiCGSTAB, as under ice). Where no fallback is taken, as on
//! every planet of the bounds tests without the Ekman overturning, each
//! result is the one before, bit for bit; with it, on the hot, fast water
//! worlds (below, "Limitations"), a few solves a run are solved again.
//!
//! # The periodic state
//!
//! As the energy balance's ([`SeaSurfaceModel::periodic_state`]; the same
//! driver): the warm start, the annual-mean balance with the annual-mean
//! upwelling and its return, iterated with the ice–albedo feedback; whole
//! years until no monthly mean changes by more than
//! [`super::energy_balance::PERIODIC_TOLERANCE_K`], at most
//! [`super::energy_balance::MAX_YEARS`]; and after each year the balance
//! step of [`super::energy_balance`] (ticket M4-15; its sunlight at the
//! mean temperatures of the year's sub-steps since ticket M4-24, whose
//! starts the months record), here with the advection
//! and the annual-mean upwelling in its operator, `B a + D L + q + ū`, the
//! warm start's (without the return, which only speeds up the approach and
//! does not change the fixed point), solved by BiCGSTAB with the warm
//! start's multigrid. Before the sea ice Earth's sea surface was periodic
//! in 7 years on 10,000, 40,000 and 650,000 cells (9, 12 and 12 with the
//! annual correction of ticket M4-02), within 3 × 10⁻⁴ K of its state
//! converged to 10⁻⁷ K on 40,000 and 160,000 cells; that of Earth at
//! 1,282 W/m² in 16 years (75 before; ticket M4-15). With the sea ice,
//! whose frozen cells the balance step holds, in 17 years on 40,000 cells
//! (15 on 10,000), 6.80 × 10⁻⁴ K from its state converged to 10⁻⁷ K
//! (7.23 × 10⁻⁴ K on 10,000); Earth at 1,282 W/m² in 4 (ticket M4-11,
//! accepted with the owner; follow-up M4-29). With the sea's ramp from its
//! freezing point and the winter inversion of ticket M4-28, in 21 years on
//! 40,000 cells, 1.09 × 10⁻³ K from its state converged to 10⁻⁷ K
//! (1.50 × 10⁻³ K on 10,000). With the extrapolation of the year's change
//! and the final extrapolation of ticket M4-29 (the same driver,
//! [`super::energy_balance`], "The extrapolation") in 16 years on 40,000
//! cells, 1.06 × 10⁻⁴ K from that state (15 years and 2.92 × 10⁻⁴ K on
//! 10,000, where the last two changes are not parallel enough for the
//! final extrapolation).
//!
//! **The partial years** (ticket M4-33; [`super::energy_balance`], "The
//! partial years", ticket M4-32). After the step and its damping the seas
//! under full ice at some point of the year, below `T_fz`, run up to
//! [`super::energy_balance::PARTIAL_YEARS`] years of their own before the
//! next counted year, the other cells on the year's record shifted by
//! their step, and after each the others answer the frozen seas' change of
//! annual mean through `B a + D L + q + ū` with the frozen seas held
//! (BiCGSTAB, as the step solves). Each sub-step of a partial year is the
//! sea surface's own restricted to the frozen seas' rows
//! (`SeaSurfaceModel::frozen_substep`), the other cells' values at the
//! sub-step's end as Dirichlet values: in the diffusion, with the shares of
//! the winter inversion at its start; in the water that their currents
//! bring in, at its temperature `θ(T_j)`; and in the return of their
//! upwelled heat, `s_i Σ_j u_j (θ(T_j) − T_fz)`. The frozen seas' own
//! currents and upwelling stay in the matrix, the return of their own
//! upwelled heat as the rank-one term of
//! [`crate::multigrid::bicgstab_rank_one`]; with the other cells at the
//! values of the whole sub-step it is the whole sub-step there. The
//! coupled loop of the Climate stage ([`super::coupling`]) runs them with
//! each year's model. Measured (release, ticket M4-33; the winds and
//! currents of the energy balance's state): 8-hour days at 0.1 bar and
//! obliquity 60° on 10,000 cells periodic from the warm start in 33 years
//! instead of 84 (seeds 2 and 3: 19 and 28; 45° and 90° 28 and 17), each
//! stable under 30 years without the step, its classes of seas those of the
//! years with the step alone but for a spot at the edge of the frozen band
//! (4 cells' annual means more than 1 K warmer, up to 1.45 K); on 2,000
//! cells 10 instead of 16; Earth at 1,282 W/m², a snowball, in 7 instead of
//! 5; Earth's sea surface in 15 years on 40,000 cells, 3.39 × 10⁻⁵ K from
//! its state run to 10⁻⁶ K (16 years and 1.05 × 10⁻⁴ K), and in 14 on
//! 10,000, 3.62 × 10⁻⁵ K. Where the frozen seas' changes become a slow mode
//! along one direction the partial years left are taken at once along it
//! and the partial years stop (ticket M4-34; [`super::energy_balance`],
//! "The slow mode"): the 60° planet's sea surface in 35, 19 and 28 years at
//! seeds 1 to 3 (33, 19 and 28), Earth's in 15 years on 40,000 cells,
//! 4.11 × 10⁻⁵ K from its state run to 10⁻⁶ K. With the mixed layer the
//! frozen seas run them with the air above them (below, "The mixed layer";
//! ticket M4-38).
//!
//! # The mixed layer
//!
//! (Ticket M4-12; the sea surface of [`SeaSurfaceParams::earth`] and of the
//! Climate stage since ticket M4-37, whose coupled loop of
//! [`super::coupling`] runs on the two layers since ticket M4-35; the single
//! layer above is [`SeaSurfaceParams::single_layer`].) With one temperature
//! per cell the atmosphere's diffusion acts on the sea surface at the
//! grid's scale (the first limitation below). With a finite air–sea
//! coupling `γ` ([`SeaSurfaceParams::air_sea_coupling_w_m2_k`]) each ocean
//! cell has two nodes, land keeps its one:
//!
//! - the **surface** `T_o`, the mixed layer (under full ice the surface of
//!   the ice): the sunlight `Q (1 − α)`, the emission `A + B (T_o − T₀)`
//!   (Budyko's law is a fit to the surface temperature, as above), the
//!   enthalpy of the cell less its column of air, the advection and the
//!   upwelling with its return (above);
//! - the **air** `T_a` above it: the column of air `C_air`, the land's heat
//!   capacity, and the atmosphere's diffusion, whose winter inversion acts
//!   on land only (below);
//! - coupled by the air–sea flux `γ (T_o − T_a)` (W/m²):
//!
//! ```text
//! a_i dH_o(T_o,i)/dt = a_i [Q_i (1 − α_i) − A − B (T_o,i − T₀) − γ (T_o,i − T_a,i)]
//!                      − advection − upwelling + return
//! a_i C_air dT_a,i/dt = a_i γ (T_o,i − T_a,i) + D Σ_j w_ij h_ij (X_j − T_a,i)
//! a_i C_air dT_i/dt   = a_i [Q_i (1 − α_i) − A − B (T_i − T₀)] + D Σ_j w_ij h_ij (X_j − T_i)
//! ```
//!
//! the last for land (its emission `A + B (T_i − I_i − T₀)` under an ice
//! sheet's surface inversion `I_i`, ticket M4-69), with `X_j` the air node
//! of an ocean neighbour and the node of a land one, and `h_ij` the
//! harmonic mean of the two cells' shares
//! of the transport under the winter inversion (above), whose shares are 1
//! at the ocean cells (below, "The winter inversion at sea"). `H_o(T) =
//! H(T) − C_air (T − T_m)`: its slope is the
//! mixed layer's `C_ocean − C_air = ρ_w c_w h` (Earth 3.07 × 10⁸ J m⁻² K⁻¹)
//! in open water, `L_ice / (T_m − T_fz)` (2.11 × 10⁸) on the sea's ramp and
//! 0 under full ice, where the surface of the ice holds no heat and its row
//! keeps `B + γ` on the diagonal. The two nodes together hold the cell's
//! heat capacity of the single layer, so as `γ → ∞` the model is the single
//! layer without the winter inversion at sea (below; `γ` = 10⁵ W m⁻² K⁻¹:
//! within 0.006 K of it on 2,000 cells, both without the inversion), and in
//! a uniform state `T_a = T_o`: the layers differ only where heat is carried.
//! Over scales larger than `R √(D/γ)`, about 1,000 km on Earth, the air
//! follows the sea and the transport is the single layer's; below it an
//! anomaly of the sea surface is damped by `γ + B` instead of by the
//! diffusion at the grid's scale (thousands of W m⁻² K⁻¹ a cell on 40,000
//! cells), so fronts and coastal bands stay sharp.
//!
//! `γ` ([`SeaSurfaceParams::AIR_SEA_COUPLING_W_M2_K`]) is 27.4 W m⁻² K⁻¹
//! since ticket M4-61, tuned on Earth's relief ("Calibration"), and was
//! 23.4 W m⁻² K⁻¹ from ticket M4-37 to ticket M4-60: the coefficient of the
//! ocean's equation of the coupled energy-balance model of J. J. Barsugli &
//! D. S. Battisti (1998, "The basic effects of
//! atmosphere–ocean thermal coupling on midlatitude variability", J. Atmos.
//! Sci. 55, 477–493, Table 1 and Appendix A): the linearised sensible and
//! latent heat flux per kelvin of air–sea difference, 20 W m⁻² K⁻¹, "a
//! representative midlatitude value", and the longwave exchange
//! `4 ε_a σ T̄_a³` with `ε_a` = 0.76 and `T̄_a` = 270 K (their heat capacity
//! of a column of air, 10⁷ J m⁻² K⁻¹, is this model's `C_air`). Not their
//! emission from the air: in the mean state a sea that absorbs about
//! 200 W/m² would then be `200/γ` ≈ 7–9 K warmer than its air (27.4 and
//! 23.4 W m⁻² K⁻¹). A larger
//! coefficient (the climatological restoring of R. L. Haney 1971, "Surface
//! thermal boundary condition for ocean circulation models", J. Phys.
//! Oceanogr. 1, 241–248, of which reanalyses give about 65–80 W m⁻² K⁻¹)
//! weakens the fronts; a smaller one sharpens them but moves the
//! calibration and leaves sub-steps unsettled (ticket M4-12, prototype:
//! `γ` = 50 and 10).
//!
//! **The winter inversion at sea** (ticket M4-37, the owner's choice among
//! three measured). Over a frozen sea the two layers already separate the
//! surface of the ice from the atmosphere's transport: the ice's surface
//! holds no heat and is joined to its air only by `γ`, so in the polar
//! night it lies about `E/(γ + B)` ≈ 5 K under its air. The shares of the
//! winter inversion (ticket M4-28, fitted on the single layer, in which the
//! surface is the air) counted that separation a second time: with them at
//! the ocean cells the frozen ocean north of 70° N of the Climate stage's
//! coupled state swung by 36.5 K, its coldest month at −35.5 °C, with `A`
//! and `D` fitted (the prototype of ticket M4-35; observed at the drifting
//! stations about 33–34 K and −32 to −34 °C; the single layer 33.0 K). So
//! the two layers' diffusion takes the shares of the land only, those of
//! the ocean cells 1: the harmonic
//! mean of an edge is 1 between two ocean cells and `2g/(1 + g)` between an
//! ocean cell and land of share `g`, and a sub-step whose only shares
//! below 1 are at sea takes the operator of open water. The frozen ocean
//! of the Climate stage then swings by 32.62 K, its coldest month at
//! −31.65 °C and its warmest at +0.97 °C (40,000 cells, `A` and `D` fitted;
//! the stage's single layer before ticket M4-37, with the `A` and `D` of
//! ticket M4-28, 33.01 K, −32.90 °C and +0.11 °C), without a fitted value
//! of its own; the shares refitted on the two layers (about 0.7: 33.7 K in
//! the prototype of ticket M4-35) were the other option. The warmest month,
//! open water at the margin of the summer ice, is about 1 K warmer than
//! with the single layer, whose summer surface took its air's temperature
//! ("within a degree of freezing" over the Arctic Basin, ticket M4-28). The
//! single layer keeps its shares at every cell.
//!
//! **Time stepping.** One block system a sub-step, as the single layer's,
//! of `n + m` unknowns (the cells, then the air nodes of the `m` ocean
//! cells in their order; [`SeaSurfaceModel::state_len`],
//! [`SeaSurfaceModel::air_node`]): the surface row `a (c_o/Δt + B + γ) +
//! outflow + u` on the diagonal with `−a γ` towards its air node and the
//! upwind inflow, the air row `a (C_air/Δt + γ) + Σ D w h` with `−a γ`
//! towards its surface and `−D w h` towards its neighbours' diffusing
//! nodes. Newton's method on the surface nodes' pieces and the state of
//! their water is the single layer's (its storage term less `C_air T`);
//! the return of the upwelled heat is the rank-one term of
//! [`crate::multigrid::bicgstab_rank_one`] in every sub-step. The
//! preconditioner is the smoothed aggregation of the symmetric sub-step
//! matrix of open water of the two layers, its prolongators carrying the
//! months' matrices with the advection and those of the iterations under
//! ice or the winter inversion (the month's first kept for the month, as
//! above). A month's mean of a cell is its surface node's (the sea-surface
//! temperature, or the ice's surface under full ice; on land its node), so
//! [`Temperature`], the circulation, the moisture and the outputs keep their
//! meaning; the air nodes are internal state.
//!
//! **The periodic state** keeps the single layer's machinery per cell: the
//! warm start is the single layer's, each air node at its cell's
//! temperature ([`SeaSurfaceModel::state_of`]); the balance step is the
//! single layer's on the cells, whose annual operator `B a + D L + q + ū`
//! is the limit `γ → ∞` of the two layers', on the drift of the energy of
//! each ocean cell's column,
//!
//! ```text
//! a φ(z) [(C − C_air)(y_o − x_o) + C_air (y_a − x_a)] / P
//! ```
//!
//! (the year from `x` to `y`, `o` the surface node, `a` the air node, `C`
//! the cell's heat capacity and `a φ(z) / P` its weight of the single
//! layer's step; ticket M4-35), and shifts each air node with its cell (a
//! periodic state still gives a shift of 0, so the step does not move the
//! fixed points). Ticket M4-12 took the surface's drift times the cell's
//! whole heat capacity, as if the air drifted with its sea, which it does
//! not where the column of air holds much of the cell's heat and lags its
//! sea: on corner 112 of the bounds tests (1,500 km, 1.26 m/s², 8-hour
//! days, a 90-day year, 2,500 W/m², all ocean, 10 bar) `C_air = p c_p / g`
//! = 8.0 × 10⁸ J m⁻² K⁻¹ is 2.6 times the mixed layer's and follows its sea
//! in `C_air / γ` ≈ 1.1 years (with the `γ` of ticket M4-35, 23.4
//! W m⁻² K⁻¹; 0.9 years with 27.4), so the step took the surface's drift
//! for 3.6 times the column's energy, and the coupled loop ran away
//! (changes of 6 to 28 K a year from year 2, monthly means above 2,000 K by
//! year 26, a
//! temperature below 0 K in year 29), where on the column's drift it
//! settles in 17 years and the sea surface alone in 11 (ticket M4-35; on
//! Earth `C_air` is 3 % of the column). A month also gives the sea-level
//! air temperature of each cell, the mean of its air node over the ocean
//! and of the cell on land, from which the coupled loop makes its
//! circulation ([`super::coupling`], "The drive"; ticket M4-35). The
//! step's damping and the extrapolations act on the whole state, each node
//! by its own drift, so that an air node's shift may be damped apart from
//! its cell's (the air follows its sea within days).
//!
//! **The partial years of the two layers** (ticket M4-38). The frozen seas
//! (above, "The partial years") run their partial years with the air nodes
//! above them: the frozen nodes are each such sea's surface and air nodes
//! (`FrozenSeasons::frozen_nodes`), the other nodes (land, the open seas'
//! surfaces and their air) are held on their stepped cycle, and each
//! sub-step is the two layers' restricted to the frozen nodes' rows
//! (`SeaSurfaceModel::frozen_substep`): the diffusion of a frozen sea's air
//! towards the other cells' diffusing nodes at their ends,
//! with the land's shares at their starts, the water their currents bring
//! in at `θ(T_j)` and the return of their upwelled heat on the right-hand
//! side, the coupling `γ` between a frozen sea's surface and its air in the
//! matrix. After each partial year the other cells answer the change of
//! the frozen seas' air nodes through the single layer's annual operator
//! `B a + D L + q + ū` with the frozen seas held, and each air node is
//! shifted with its cell, as the balance step shifts it: in the limit
//! `γ → ∞` the single layer's partial years. Ticket M4-12 answered the
//! change of the frozen seas' surface nodes through that operator, as if
//! each sea's air changed with the surface of its ice, which under full ice
//! is joined to it only by `γ` (about 5 K under its air in the polar
//! night): the answer cooled or warmed the open sea along the ice edge as
//! much as the ice itself, the edge moved by a cell a partial year, and
//! Earth's sea surface on 10,000 cells was not periodic after 100 years
//! (its last change 17.2 K, its frozen seas between 1,064 and 1,205 from
//! one counted year to the next, all ten partial years run in each;
//! reproduced in the prototype of ticket M4-38), so the two layers ran none
//! until ticket M4-38. Taking the change of the air, which the atmosphere's
//! diffusion carries to the neighbours, Earth's sea surface with the mixed
//! layer is periodic in 16 years on 40,000 cells and on 10,000 (21 and 18
//! without the partial years, 15 and 14 with one layer), within
//! 3.3 × 10⁻⁵ K of its run without them taken on to 10⁻⁵ K (10,000 cells);
//! 8-hour days at 0.1 bar and 60° on 10,000 cells in 19 years from the warm
//! start instead of 61 (seeds 2 and 3: 20 and 19 instead of 57 and 63; 45°
//! and 90° 18 and 17 instead of 64 and 40; on 2,000 cells 10 instead of
//! 23), Earth at 1,282 W/m², a snowball, in 6 instead of 5 (release; the
//! prototype of the ticket and its tests). As the single layer's (the
//! energy balance's "Two limits"), they may stop on another stable periodic
//! state than the years without them, with less ice along the edge: on the
//! 60° planet at seeds 1 to 3 15, 4 and 6 more seas open all year (of about
//! 7,000), the annual means of 154, 23 and 87 cells more than 1 K warmer
//! (up to 12.1 K), the global means by 0.069, 0.013 and 0.034 K; at 45° the
//! same state, at 90° two cells more than 1 K apart; each stable under 30
//! years without the step. A partial year costs about a fifth of a year on
//! the 60° planet, whose sea surface takes 95.8 s instead of 118.6 s
//! (release, one run at a time); the Climate stage's coupled loop runs them
//! too ([`super::coupling`], "Convergence" and "Cost").
//!
//! **Measured** (ticket M4-12, release; the Earth-parameter world of seed 1
//! with the winds and currents of the energy balance alone, 40,000 cells;
//! the single layer in brackets): the eastern-boundary seas (the west
//! coasts of the continents) less the western-boundary seas, annual water
//! temperature, −2.20 K in 15–30° N (−0.76 K) and −3.36 K in 15–30° S
//! (−1.33 K), +2.50 K in 45–65° N (+0.69 K) and +5.10 K in 45–65° S
//! (+2.58 K) (observed in the subtropics 4–8 K, which the weak gyres and
//! the missing cold tongue keep out of reach); on 10,000 cells −2.08,
//! −3.47, +2.97 and +6.97 K. Cold bands one or two cells wide hug the west
//! coasts at 10–35°, the western boundary currents leave the east coasts
//! as warm tongues at 35–50° with cold subpolar water just poleward of
//! them, and the open ocean keeps its broad pattern; the annual sea is up
//! to 11.7 K colder than the single layer's at the upwelling coasts and
//! 8.7 K warmer at the boundary currents, about 1 K warmer over the
//! subtropical gyres. The sea is 1–3 K warmer than its air over the
//! tropical and subtropical oceans, whose heat the atmosphere carries
//! polewards, and colder over the frozen seas; the annual `T_o − T_a`
//! spans −11.3 K (upwelling) to +8.6 K (the boundary currents). The mean
//! surface temperature is 288.27 K (287.90 K), the `P₂` coefficient
//! −28.81 K (−28.37 K: the atmosphere now needs an air–sea difference to
//! take up the tropics' heat), every 10° band within 4.54 K of North &
//! Coakley's fit, with the single layer's `A` and `D`; continental
//! interiors swing 4.1 to 5.4 times as much as the open ocean in 30–60°
//! (3.5 to 4.8). The frozen ocean north of 70° N swings by 37.1 K (33.5 K;
//! with the winter inversion's shares at sea, above). A year from the warm
//! start takes 7.20 s on 40,000 cells and 1.15 s on 10,000 (4.69 and
//! 1.04 s), the periodic state 92.9 and 16.8 s (52.8 and 10.3 s): 1.6 to 1.8
//! times the single layer.
//!
//! **In the Climate stage** (ticket M4-37, release, the same world; the
//! winter inversion on land only, `A` and `D` fitted again, below; the
//! single layer with the same `A` and `D` in brackets): with the winds and
//! currents of the energy balance alone the west coasts less the east
//! coasts −2.20, −3.34, +2.40 and +4.88 K (−0.74, −1.29, +0.66 and +2.51 K),
//! periodic in 21 years (15); in the coupled state of the stage −2.20,
//! −3.33, +2.47 and +5.11 K, its air up to 18.4 K from its sea in a month.
//! The stage's annual sea is up to 12.3 K colder than the single layer's
//! stage at the upwelling coasts and 8.3 K warmer at the separated boundary
//! currents, its annual temperature on land within 4.9 K of it (1.0 K
//! RMS). A coastal cell whose upwelling follows the monsoon swings by up to
//! 17.0 K through the year in the tropics (63 ocean cells within 30° of the
//! equator by more than 8 K; the single layer up to 9.3 K, 30 cells),
//! where the observed seasonal cooling of the strongest upwelling, off
//! Somalia, is about 8–10 K (`κ` is provisional; ticket M4-08). Land
//! diffuses with the air above the sea, whose column holds little heat,
//! instead of with the mixed layer, and in the polar night an edge between
//! the sea and dark snow on land takes `2g/(1 + g)` instead of `g`: against
//! the stage before ticket M4-37 (band means, land and sea apart) the land
//! poleward of 70° N is 3.1 and 4.5 K warmer over the year (70–80° and
//! 80–90° N), the continents of 30–60° swing through the year by 2.8 to
//! 3.7 K more, the tropics' land is 0.8 K colder and their sea 0.4 to 0.7 K
//! warmer, the global mean surface temperature the same within 0.01 K.
//!
//! # The ice's thickness
//!
//! (Ticket M4-70, the owner's choice, bounded in ticket M4-71; off in the
//! Climate stage until ticket M4-72,
//! [`SeaSurfaceParams::sea_ice_conductivity_w_m_k`] 0.) With a
//! positive conductivity `k_i` the two layers carry the thermodynamic sea
//! ice of T. J. W. Wagner & I. Eisenman (2015, "How climate model complexity
//! influences sea ice stability", J. Climate 28, 3998–4014; WE15), whose
//! thickness the winters build by conduction and the summers melt, beside
//! the fixed latent heat of the ramp ("Sea ice" above), with which the sea
//! melts out each summer over most of a polar cap (the energy balance's
//! "Limitations"). WE15 evolve the surface enthalpy `E`, `−L_f h` under
//! ice of thickness `h` (their eq. 1), by the net flux into the column (eq.
//! 2); under ice the surface temperature balances the surface's fluxes
//! with the conduction through the ice (eq. 8), a surface that the fluxes
//! would warm above the melting point stays there and melts the ice (eq.
//! 9), the ocean's heat "goes directly into the bottom of the ice", and the
//! albedo is the ice's while there is ice (eq. 4). Here:
//!
//! - **The ice node.** Each ocean cell has a third node, after the air
//!   nodes ([`SeaSurfaceModel::state_len`], `n + 2m`): `x ≥ 0` (K), the
//!   latent heat of its ice beyond the ramp's `L_ice` as the mixed layer's
//!   temperature, `E_x = C_ml x` with `C_ml = C_ocean − C_air = ρ_w c_w h`
//!   (Earth 3.07 × 10⁸ J m⁻² K⁻¹: 1 K is 1.00 m of ice). Under full cover
//!   the ice is `h = (L_ice + C_ml x) / (ρ_i L_f)` thick, 1.24 m at `x` = 0,
//!   with `ρ_i L_f` = 3.063 × 10⁸ J/m³
//!   ([`SeaSurfaceParams::SEA_ICE_VOLUMETRIC_LATENT_HEAT_J_M3`]; WE15's Table
//!   1: 9.5 W yr m⁻³ = 3.0 × 10⁸ J/m³), and conducts `κ = k_i / h` (W m⁻²
//!   K⁻¹), `k_i` = 2 W m⁻¹ K⁻¹ for pure ice
//!   ([`SeaSurfaceParams::SEA_ICE_CONDUCTIVITY_W_M_K`], WE15 Table 1; both
//!   not tuned). The cell's enthalpy is the surface node's `H_o(T)` ("The
//!   mixed layer") less `C_ml x`.
//! - **A consistent state** has `x > 0` only under a surface at most
//!   `T_fz`. A state that the balance step, the damping, the partial years,
//!   the extrapolation or the coupled loop's acceleration moved off it is
//!   made consistent at the start of each month and sub-step, keeping each
//!   cell's enthalpy: the surface at `min(T, T_fz)` with the ice that is
//!   left, or no ice beyond the ramp's and the surface on the ramp or in
//!   open water. A consistent state is left bit for bit.
//! - **Under full ice** a surface row conducts through its ice to the
//!   water at `T_fz` below it, `a κ` on its diagonal and `a κ T_fz` on its
//!   right-hand side (`κ` of the sub-step's start; WE15 eq. 8,
//!   `k (T_m − T₀)/h = −a S + A + B (T₀ − T_m) − D∇²T`, the two layers' `γ`
//!   to the air node standing for the diffusion, which WE15's "ghost layer"
//!   carries for the same reason), and the heat conducted,
//!   `κ (T_fz − T'_o)`, freezes ice at the base. Where there is ice beyond
//!   the ramp's, the ocean's heat that the row takes (the inflow of the
//!   currents and the mixing, the Ekman divergence's, a warm deep water's;
//!   WE15's `F_b`) goes to the base as far as that ice takes it: the row
//!   leaves out `B = clamp(O, 0, a C_ml x / Δt)`, `O` that heat at the
//!   sub-step's start, and the ice melts by it, so that the ocean's heat
//!   alone does not melt it through within a sub-step; the rest stays in
//!   the row, as on the ramp's ice, whose surface takes the ocean's heat as
//!   before. Both cruder splits failed (the ticket's tests): with all of a
//!   frozen cell's ocean heat at its base, a cell under the ramp's ice lost
//!   that heat from its row where the ramp kept it, and a sub-step's Newton
//!   iteration settled on two solutions (0.28 K apart from a guess 3 K
//!   low); with all of it at the base under ice beyond the ramp's only, the
//!   cells whose ocean heat exceeds the conduction melted through in one
//!   sub-step, back to the ramp's bottom, and froze again in the next, and
//!   Earth's world of 2,000 cells alternated between two years by 2.4 K for
//!   100 years.
//! - **A held surface.** Where `x > 0` and the surface reaches `T_fz` it is
//!   held there (WE15 eq. 9): its row is `T'_o = T_fz`, and its residual at
//!   `T_fz`, the net flux `a [S − A − B (T_fz − T₀) − γ (T_fz − T'_a)]` and
//!   the ocean's heat less `B`, melts the ice from the top. Newton's method
//!   holds a surface whose solution reaches `T_fz` and lets one go whose
//!   residual turns negative, a piece of its own: as the enthalpy's pieces
//!   rise with the temperature, the held surface is a vertical piece at
//!   `T_fz` above the conduction's slope `κ` (the same condition under full
//!   ice, `a (B + γ + κ)(T'_o − T_fz)` being the residual), and the split of
//!   the ocean's heat is fixed at the sub-step's start, so that each row
//!   still rises with its own temperature. While `x > 0` the cover is full
//!   (WE15 eq. 4); once `x` is gone the cell is on the ramp as before.
//! - **The ice update**, after the sub-step's iteration: a frozen surface's
//!   ice gains `Δt [κ (T_fz − T'_o) − B / a] / C_ml`, a held surface's loses
//!   `Δt [residual + B] / (a C_ml)`, the others keep theirs, and the state
//!   is made consistent (a held surface melted through goes up the ramp
//!   from its bottom). The sub-step's budget stores `−C_ml (x' − x)/Δt` too
//!   and still closes (within 2 × 10⁻⁶ W/m² over a year of Earth's world of
//!   2,000 cells with 1 m of ice beyond the ramp's under its frozen seas).
//! - **The cap** (ticket M4-71, the owner's choice): the ice stops
//!   thickening at `h_max` ([`SeaSurfaceParams::sea_ice_max_thickness_m`],
//!   [`SeaSurfaceParams::SEA_ICE_MAX_THICKNESS_M`] = 5 m, ice node `x_max =
//!   (ρ_i L_f h_max − L_ice)/C_ml`, 3.757 K for Earth). Without it a sea
//!   under perennial ice that no summer melts and no ocean heat reaches (a
//!   cold planet's, or a planet's without seasons) has no periodic
//!   thickness: the conduction thickens its ice every winter, by Stefan's
//!   law without end, and a run never settles (94 of the 405 coupled loops
//!   of the bounds tests' planets at seeds 1 to 3, the ticket's scan). A
//!   row's conduction over a sub-step of `Δt` from `x` and `T_o` at its
//!   start is `κ' = min(k_i/h, C_ml (x_max − x)/(Δt (T_fz − T_o)))`, at
//!   most what freezes the ice up to the cap at the start's surface, so
//!   that it falls continuously to 0 as the ice reaches the cap (a surface
//!   that cools within the sub-step takes it a little beyond), and 0 at
//!   and beyond the cap, where thick ice insulates the sea below it as the
//!   fixed latent heat of tickets M4-11 and M4-28 does; the whole sub-step
//!   and the frozen one take the same `κ'`. The conduction it leaves out is
//!   at most `k_i/h` of the ice where the limit starts to bind: on Earth,
//!   whose sub-steps are a 48th of a year and whose ice surfaces lie less
//!   than 40 K below `T_fz`, within about 0.03 K of the cap, `k_i/h_max` =
//!   0.4 W m⁻² K⁻¹ per kelvin, 1.4 % of the surface's `B + γ`; on a 10-year
//!   orbit, whose sub-steps are ten times as long, under surfaces 100–200 K
//!   below `T_fz`, from 1–2 K below the cap (3–4 m), up to about
//!   0.6 W m⁻² K⁻¹. The cap lies above Earth's perennial ice (WE15's model
//!   3.1–3.4 m at the North Pole). A sharp cap (no conduction from a
//!   capped ice node, full conduction below) leaves the ice at the cap
//!   alternating from one sub-step to the next, a cycle of the monthly
//!   means of 0.02–1 K on some planets; WE15's constant basal flux `F_b`
//!   (2 or 4 W/m²) gives an equilibrium thickness that the ice approaches
//!   over decades, leaving 13–22 loops unsettled, and thins Earth's Arctic
//!   ice further (the ticket's exploration).
//! - **The periodic state.** A frozen sea's ice node is one of the frozen
//!   nodes of the partial years, whose frozen sub-step has the same rows
//!   and update (with the other cells at their values, its solution is the
//!   whole sub-step's within 10⁻⁶ K, with ice at the cap too); the balance
//!   step and the other cells' answer leave the ice nodes; the
//!   extrapolation takes them with the other nodes, the coupled loop's
//!   acceleration does not (ticket M4-71: its guard, every proposed value
//!   above half the smallest of the iterate's, is made for temperatures,
//!   and the ice nodes at 0 lowered it to 0, so that the loop of a planet
//!   without any ice took other steps than without the thickness); and a
//!   run settles only when no ice node's value at the year's end changes by
//!   more than the tolerance either (`Seasons::ice_nodes`). Earth's world
//!   of 2,000 cells (seed 1, the Climate stage's sea surface with `k_i` =
//!   2 W m⁻¹ K⁻¹, the winds and currents of its energy balance alone)
//!   settles in 13 years from the warm start, 163 of its seas keeping ice
//!   beyond the ramp's through August (up to 3.7 m beyond it).
//! - **On Earth's relief** (`kuniumi calibrate`, 40,000 cells, seed 1,
//!   `--set sea_surface.sea_ice_conductivity_w_m_k=2`, nothing tuned; ticket
//!   M4-70's Result): the coupled loop settles in 28 years (20 without),
//!   the ice at the North Pole is 2.8 m thick at the end of May and covers
//!   the sea through July (95 % of the band poleward of 85° N, none
//!   without), and July's absorbed sunlight poleward of 70° N lies within
//!   +6 to +22 W/m² of the NCEP/NCAR reanalysis's (+29 to +83 without),
//!   while the ice still thins to partial cover in August and September
//!   near the pole is still 7–8 K warmer than the reanalysis (9–11 K
//!   without). The planet is 0.35 K cooler, for ticket M4-72 to tune. The
//!   cap changes none of it (its thickest ice, 3.1 m at 77° S, is below
//!   the cap; every printed value of the report within 0.001), the loop
//!   settling in 30 years with the ice nodes out of the acceleration.
//! - **On the bounds tests' planets** (1,000 cells, seeds 1 to 3, the
//!   stage's models with `k_i` = 2 W m⁻¹ K⁻¹; ticket M4-71's scan) every
//!   coupled loop that settles without the thickness settles with it and
//!   the cap but two, accepted by the owner: corner 16 at seed 3 (1,500 km,
//!   8-hour days, a 90-day year, 2,500 W/m², 42 seas, 0.1 bar), whose
//!   polar seas keep thin ice beyond the ramp's in some years and lose it
//!   in others, and orbit 4 at seed 1 (Earth without continents), a cycle
//!   of two years of 0.086 K in one Antarctic sea's April; the loops take
//!   1,553, 1,482 and 1,407 years summed (1,417, 1,353 and 1,342 without
//!   the thickness).
//!
//! # The Ekman overturning
//!
//! (Ticket M4-36; an option of the sea surface,
//! [`SeaSurfaceParams::ekman_overturning`], on in
//! [`SeaSurfaceParams::earth`] since the Climate stage took it in ticket
//! M4-49, once tickets M4-44 and M4-45 had made it settle on the hot, fast
//! water worlds, whose solves ticket M4-42 keeps finite, and ticket M4-48
//! had made Earth's own loop settle on the worlds where it did not (ticket
//! M4-43's finding on 160,000 cells), below, "The deep water", "The
//! friction of the grid" and "Limitations".)
//! The currents of ticket M4-04 are barotropic: across a latitude
//! their transport sums to zero, and the heat they carry comes only from
//! the east–west contrasts of the sea surface, 0.1–0.3 PW in the tropics,
//! where the ocean carries about 1.5–2 PW northwards at 10–25° N (K. E.
//! Trenberth & J. M. Caron 2001, "Estimates of meridional atmosphere and
//! ocean heat transports", J. Climate 14, 3433–3443; A. Ganachaud &
//! C. Wunsch 2003, "Large-scale ocean heat and freshwater transports during
//! the World Ocean Circulation Experiment", J. Climate 16, 696–705), most
//! of it by the shallow overturning of the trades: their Ekman transport
//! carries the warm surface water polewards and colder water returns
//! beneath it (B. A. Klinger & J. Marotzke 2000, "Meridional heat transport
//! by the subtropical cell", J. Phys. Oceanogr. 30, 696–705; I. M. Held
//! 2001, "The partitioning of the poleward energy transport between the
//! tropical ocean and atmosphere", J. Atmos. Sci. 58, 943–948), and the
//! water that the diverging trades lift at the equator is its cold tongue.
//! With the option the surface layer, the mixed layer, carries its Ekman
//! transport, as the surface layer of the intermediate model of Zebiak &
//! Cane (1987), whose friction `r_E` the Ekman transport above already
//! has:
//!
//! - **The Ekman flux** of each edge between two ocean cells
//!   ([`ekman_flux_m3_s`]): `F_ij = R ℓ_ij M̄ · n_ij`, with `M̄` the mean of
//!   the two cells' Ekman transports (above, "The model", with the friction
//!   of the grid in place of `r_E`, below, "The friction of the grid";
//!   ticket M4-45) and `n_ij` the
//!   unit chord from `i` to `j`, perpendicular to their Voronoi edge; 0
//!   through a coast. Each month has its own, from the month's stress.
//! - **The surface layer's transport** through an edge is the currents'
//!   `Q_e` plus `F_e`, upwind on their sum, at the water temperature `θ`
//!   (above). Across a latitude `Q` sums to zero and `F` to the Ekman
//!   transport, whose return lies below the mixed layer (the next items),
//!   so the heat the ocean carries across it is the currents' plus that of
//!   the overturning.
//! - **Upwelling and subduction.** The divergence of a cell's transport,
//!   `W_i = Σ_e (Q_e + F_e)` (the currents' part 0 up to rounding): where
//!   `W > 0` water rises into the mixed layer at the temperature `T_sub =
//!   θ − κ (θ − T_d)` of the coastal upwelling (above) with the deep water's
//!   `T_d` in place of `T_fz` (below, "The deep water"), Zebiak & Cane's
//!   `−max(w, 0) (T − T_sub) / h`; where `W < 0` the mixed layer's water
//!   sinks at `θ` and the cell's temperature does not change. The equator
//!   under easterlies, the subpolar gyres and the coasts with an offshore
//!   transport rise; the subtropical gyres sink. The coastal upwelling of
//!   ticket M4-05 is the coastal part of `W` (its formula is the flux of a
//!   uniform `M_i` through the coast; on the straight coast of its test the
//!   two agree within 1.2 %), so the model takes no coastal upwelling of
//!   its own ([`SeaSurfaceModel::with_overturning`]), and its
//!   [`SeaSurfaceModel::upwelling_m3_s`] is `max(W, 0)`.
//! - **The deep ocean**, not modelled, is in a steady state: the heat it
//!   gains, `H = ρ_w c_w Σ (max(−W, 0) θ − max(W, 0) T_sub)`, goes back to
//!   the sea surface by the return above, in proportion to the ocean
//!   cells' areas (the owner's choice in ticket M4-36; returned where the
//!   water sinks, the ticket's prototype gave it back to the line of
//!   sinking water that the winds of ticket M4-03 make along the equator,
//!   33–35 °C there, and the tropical transport was smaller).
//!
//! In the rows of the sub-step, with `q_e = ρ_w c_w (Q_e + F_e) / R²`,
//! `δ_i = Σ_e q_e` and `u_i = κ max(δ_i, 0)`, the diagonal takes the
//! upwind outflow `Σ_out q_e` as before and the coupling `c_i = u_i − δ_i`
//! in place of `u_i`, the right-hand side `u_i T_d = (c_i + δ_i) T_d`,
//! and the return is the rank-one term `s cᵀ` with the constant
//! `Σ_k (c_k + δ_k) T_d`:
//!
//! ```text
//! [a_i (C_i/Δt + B) + Σ_{e out} q_e + c_i] T'_i + D Σ_j w_ij h_ij (T'_i − T'_j) − Σ_{e in} |q_e| T'_j
//!     = a_i (C_i T_i/Δt + Q_i (1 − α_i) − A + B T₀) + (c_i + δ_i) T_d + s_i Σ_k [c_k (T'_k − T_d) − δ_k T_d]
//! ```
//!
//! As `Σ_out q_e − Σ_in |q_e| = δ_i`, the diagonal less the off-diagonals
//! is the mass plus `u_i` (an M-matrix, as before) and each column sums to
//! its mass: the step creates or destroys no heat, and the Sherman–Morrison
//! identity of the return (`1 − cᵀ z` is the sum of the masses times `z`)
//! holds as it did. Under ice (above, "Sea ice") the frozen water at `T_fz`
//! takes the same masks, `c_i (θ_i − T_d)` becoming the constant `c_i (T_fz
//! − T_d)` (0 where `T_d = T_fz`; below, "The deep water") and `δ_i T_d`
//! staying in its row. The transports change each month, so the month's
//! operator is assembled when the month starts, from the months' `q_e`
//! kept per CSR entry (`12 × 6n` values: about 370 MB at 650,000 cells);
//! the annual operator of the warm start and of the balance step takes the
//! annual means of the transports, of `c` and of `δ`, and the partial
//! years the month's. On the mixed layer the overturning acts on the
//! surface nodes, as the currents and the coastal upwelling do. The
//! ocean's heat convergence and the northward transport it implies are
//! [`SeaSurfaceModel::ocean_heat_convergence_w`] and
//! [`northward_heat_transport_w`]; the coupled loop of [`super::coupling`]
//! builds its sea surface with the option where the parameters ask for it
//! ([`SeaSurfaceModel::from_stress`]).
//!
//! **Measured** (ticket M4-36, release, the Earth-parameter world of seed 1,
//! 40,000 cells, the mixed layer, `A` and `D` of ticket M4-37; without the
//! overturning in brackets). With the winds and currents of the energy
//! balance alone the ocean carries 0.97, 1.18 and 1.09 PW northwards at
//! 10°, 15° and 20° N (0.15, 0.24, 0.30) and 1.00, 1.27 and 1.22 PW
//! southwards at 10–20° S (0.14, 0.27, 0.34); the sea surface is periodic
//! in 17 years (16). Those winds have no equatorial easterlies and converge
//! meridionally on the thermal equator (below, "Limitations"), so the Ekman
//! transport converges along the equator, where the water sinks, and the
//! water rises at 5–10° N and 2–8° S; the tropics cool by about 3 K. In the
//! coupled loop of the Climate stage with the overturning (23 years, never
//! relaxed; 19) the cooling moves the winds' convergence off the equator
//! (to about 3° S over the large ocean), the equator diverges and its water
//! rises: the ocean carries 1.74, 1.72 and 1.58 PW northwards at 10–20° N
//! (0.16, 0.25, 0.31; observed about 1.5–2) and 1.95, 1.96 and 1.84 PW
//! southwards at 10–20° S, and the equator of the large ocean (55–165° E,
//! |φ| < 3°) is at 24.1 °C, 4.3 K colder than its 5–10° N and 5.0 K colder
//! than its 5–10° S (33.1 °C, 0.7 K warmer than both), down to 20.5 °C at
//! its eastern end, where its annual wind is a weak easterly (−1.5 m/s at
//! 150° E; +0.6 m/s at 55° E). The calibration moves, the ocean now
//! carrying part of the heat that `D` stood for: the coupled state is at
//! 288.85 K with a `P₂` coefficient of −22.73 K and its worst 10° band
//! 8.23 K from North & Coakley's fit (287.99 K, −28.01 K, 4.16 K); ticket
//! M4-40 fitted `A` and `D` again (`A` = 203.0 W/m² and `D⊕` = 0.400
//! W m⁻² K⁻¹; below, "Calibration"). On
//! 10,000 cells the deep ocean's heat reaches about 10 W/m² over the
//! planet in a sub-step, every sub-step's budget closing within
//! 10⁻⁶ W/m². A year costs what it did, the months' operators being quickly
//! assembled: from the warm start 6.97 s on 40,000 cells (7.02 s) and
//! 1.15 s on 10,000 (1.28 s), the periodic state 103.7 s in 17 years
//! (98.2 s, 16) and 15.7 s in 15 (16.9 s, 16; release, one run at a time).
//!
//! **In the Climate stage** (ticket M4-49: [`SeaSurfaceParams::earth`] with
//! the overturning, the deep water, the friction of the grid and the loop's
//! acceleration of tickets M4-44, M4-45 and M4-48, and that `A` and `D`; the
//! Earth-parameter world of seed 1 on 40,000 cells, release; without the
//! overturning, with the same `A` and `D`, in brackets). The coupled loop
//! stalls and is accelerated from year 11 ([`super::coupling`],
//! "Relaxation"; ticket M4-48) and settles in 28 years, its deep water
//! `T_fz` in every year (19 before ticket M4-49, with the `A` and `D` of
//! ticket M4-37; 56 without the stall, to the same state to every digit
//! printed, ticket M4-43's implementation): the
//! ocean carries 1.90, 1.86 and 1.73 PW northwards at 10°, 15° and 20° N
//! (0.19, 0.30, 0.39) and 2.15, 2.14 and 2.01 PW southwards at 10–20° S;
//! the large ocean (55–160° E) is at 24.29 °C on the equator, 5.44 K colder
//! than its 5–10° N and 6.33 K colder than its 5–10° S (35.35 °C, 0.85 and
//! 0.94 K warmer), from 23.4 °C at 55° E through 24.6–25.7 °C to 20.0 °C
//! at 160° E, under an annual westerly of up to 1.0 m/s in the west of the
//! ocean and easterlies of up to 1.7 m/s east of 105° E; 109 Sv rise within 5° of
//! the equator, 41 Sv at 5–30° and 31 Sv poleward. With the winds of the
//! energy balance alone the transport is 1.02, 1.25 and 1.16 PW (0.16, 0.26,
//! 0.34). On the 10,000 cells of the debug builds (another world) the loop
//! takes 22 years (accelerated from year 12; 46 without the stall): 1.49,
//! 1.52 and 1.42 PW, the equator (165° E–135° W) at 18.38 °C, 4.77 and
//! 7.93 K colder. The cold band and the warm water at 5–15° on either side
//! of it move the precipitation off the equator into two bands
//! (`out/M4-49/`: the stage's state against `main`'s); the
//! tropical oceans' sea-level temperature and the extratropics' change as
//! described in "Calibration" below. Since ticket M4-52 the stage's
//! circulation has the equatorial easterly and its sea surface the
//! thermocline (below, "The thermocline"), with `A` and `D` fitted again:
//! the equator is warmer in the west of the large ocean, the ocean carries
//! 1.35, 1.35 and 1.26 PW northwards at 10°, 15° and 20° N, and the rain
//! returns to the equator. On the Earth-parameter worlds of other seeds
//! (ticket M4-50) the transport follows the extent of the equatorial ocean,
//! which on the calibration world is narrow: 0.91 to 2.86 PW at 10–20° N
//! and S on 41 worlds of 10,000 and 40,000 cells, carried by the deep
//! ocean's heat returned by area (below, "Limitations").
//!
//! # The deep water
//!
//! (Ticket M4-44, the owner's choice among the laws measured in its
//! refinement.) The premise of M4-05's upwelled water, that the water
//! below the mixed layer has fallen towards the freezing point "near which
//! deep water forms", holds where the sea freezes: the deep ocean is filled
//! with the densest, coldest water that the surface makes. On a planet
//! whose ocean is everywhere hot there is no such water, and with the
//! overturning's strong upwelling `T_fz` relaxed oceans of about 400 K
//! towards 271 K (below, "Limitations"). So the overturning's upwelled
//! water rises from a deep water at `T_d`, the coldest annual-mean
//! sea-level temperature of an ocean cell, at least `T_fz` and at most `T_c`
//! = 647.096 K, water's critical temperature and the circulation's bound
//! ([`deep_water_temperature_k`]): `T_sub = θ − κ (θ − T_d)`, `T_d` in
//! place of `T_fz` in every term of the overturning (the rows, the return's
//! constant, the deep ocean's `Σ δ T_d`, the warm start's and the partial
//! years' rows, the budgets and [`SeaSurfaceModel::ocean_heat_convergence_w`]).
//! The water under ice stays at `T_fz`, so a frozen cell takes the heat
//! `c_i (T_d − T_fz)` of the warmer water that rises into it, in its row
//! and in the return. The coupled loop gives each year's model the `T_d` of
//! the year before's monthly means (of the energy balance's state in its
//! first; [`super::coupling`], "The loop"); a model made otherwise takes
//! `T_fz` ([`SeaSurfaceModel::with_overturning`],
//! [`SeaSurfaceModel::from_stress`]), and the coastal upwelling of ticket
//! M4-05 keeps `T_fz` whatever it is given. Where some ocean cell's year is
//! on average below `T_fz`, as on Earth (the coldest annual mean of the
//! coupled loop on 40,000 cells 244–257 K), `T_d` is `T_fz` and the model
//! is the one before, bit for bit. With the stable column (below, "The
//! stable column"; ticket M4-58) the upwelled water is never warmer than
//! the mixed layer: a frozen cell no longer takes that heat, nor a winter
//! sea colder than `T_d` (the long winters of slow orbits) the deep water's.
//!
//! The annual mean, not the coldest month from which deep water forms in
//! winter: with the coldest monthly mean (M4-40's variant) `T_d` follows the
//! coldest water a year late while the upwelling ties that water to `T_d`,
//! a slow mode of the coupled loop (corner 112 of the bounds tests at seed
//! 3: 355 to 394 K over 50 years), and on the planet at obliquity 90° and
//! e = 0.99 under 2,500 W/m² the coldest month kept falling (647 to 572 K
//! over 300 years, still changing); the annual mean settles that planet
//! (`T_d = T_c`) and 127, 129 and 129 of the bounds planets at seeds 1 to 3
//! (126, 126 and 128 with the coldest month, 124, 124 and 127 with `T_fz`;
//! M4-40's fitted `A` and `D`, the ticket's prototype). Zebiak & Cane's
//! `T_sub(h)` of a thermocline that follows the zonal stress (ticket M4-41)
//! is the other law the ticket considered; it is now an option in the
//! equatorial band (below, "The thermocline").
//!
//! # The thermocline
//!
//! (Ticket M4-41, the owner's choice; [`SeaSurfaceParams::thermocline`], in
//! the Climate stage's [`SeaSurfaceParams::earth`] since ticket M4-52, with
//! the circulation's equatorial easterly.) The upwelled water of
//! the deep water above, `θ − κ (θ − T_d)`, follows the local water down:
//! under strong upwelling the sea relaxes towards `T_d` (on Earth `T_fz`),
//! and with the equatorial easterly of the circulation
//! ([`super::circulation`], "The equatorial easterly") the whole equator of
//! the Earth-parameter world cools to about 17.6 °C, its coldest water to
//! 7 °C (ticket M4-41's prototype). In the tropical oceans the water below
//! the mixed layer is the thermocline's, whose depth follows the zonal
//! stress along the equator: deep in the west of an ocean under the
//! easterlies, where the upwelled water is nearly the mixed layer's, shallow
//! in the east, where it is the thermocline's cold water (S. E. Zebiak &
//! M. A. Cane 1987, "A model El Niño–Southern Oscillation", Mon. Wea. Rev.
//! 115, 2262–2278, `T_sub(h)`; F.-F. Jin 1997, "An equatorial ocean
//! recharge paradigm for ENSO. Part I: Conceptual model", J. Atmos. Sci. 54,
//! 811–829). With the option:
//!
//! - **The thermocline's depth** ([`equatorial_thermocline`]): along the
//!   equator, the Sverdrup balance of the reduced-gravity models,
//!   `c² ∂h/∂x = τ / ρ₀` (`c = √(g′ H)` the thermocline's wave speed,
//!   [`thermocline_wave_speed_m_s`], `g′ = ε g`), from the annual-mean zonal
//!   stress of the months (the currents' year) averaged over the band within
//!   `3 L_R` of the equator, in bins of longitude of the grid's mean
//!   spacing, with the mean depth `H` over each run of ocean bins before the
//!   bounds below (a ring of ocean around the planet takes its stress less
//!   its mean); off the
//!   equator the depth returns to `H` with the weight
//!   `g = exp(−φ² / (2 L_R²))`, `L_R = √(c/β)` the equatorial Rossby radius
//!   ([`equatorial_radius_m`]; Earth 275 km, 2.47°): `h = H + g Δh(λ)`,
//!   bounded within the wind-driven layer, `0 ≤ h ≤ H_w` (ticket M4-53;
//!   `H_w` = 1,000 m, [`OceanParams::layer_depth_m`], the layer whose
//!   transport the currents carry). The linear balance is unbounded: under
//!   strong stresses on a small or fast ocean it lifted the thermocline
//!   above the surface (to −2,001 m on the planets of the bounds tests, 41
//!   of the 381 with an equatorial ocean; the scan of ticket M4-53) and
//!   pushed it below the layer (to +1,796 m). At the surface the
//!   thermocline outcrops and the upwelled water's contrast is `κ(0)` =
//!   0.893, where it saturated towards 0.972; at and below `H_w` it is
//!   about 10⁻¹³ or less, so the lower bound alone changes the water. Earth's
//!   thermocline lies within the bounds (39.9 to 148.8 m on 40,000 cells,
//!   72.4 to 131.6 m on 10,000), and a mean depth `H` within the layer
//!   keeps a flat thermocline at `H`. The bounds clip the depth without
//!   moving its water elsewhere, so the warm layer's volume is not kept: a
//!   run that outcrops has a mean depth greater than `H` (on corner 112 of the
//!   bounds tests at seed 1, 0 to 722 m along the equator).
//! - **The contrast** ([`upwelled_contrast`]): `κ(h) = κ F₁(h) / F₁(H)`,
//!   `F₁(h) = (1 − tanh((h − z₀)/h*))/2`, the `tanh` of Jin (1997) and of
//!   A. Timmermann, F.-F. Jin & J. Abshagen (2003, "A nonlinear theory for
//!   El Niño bursting", J. Atmos. Sci. 60, 152–165), with their `z₀` = 75 m
//!   and `h*` = 62 m and their reference depth `H` = 100 m of the eastern
//!   thermocline (Table 1, as reproduced by A. Roberts, E. Widiasih, A.
//!   Timmermann, C. K. R. T. Jones & J. Guckenheimer 2016, "Mixed mode
//!   oscillations of the El Niño–Southern Oscillation", arXiv:1511.07472):
//!   M4-05's `κ` = 0.3 at `h = H`, 0.08 at 150 m, 0.67 at 50 m, and 0.893
//!   under a thermocline at the surface, the bound of its depth above
//!   (0.972 the function's limit as `h → −∞`, which the bound no longer
//!   reaches).
//! - **The water**: each cell's upwelled water is
//!   `θ_i − κ_i (θ_i − T_ref,i)` with `κ_i = κ + g_i (κ(h_i) − κ)` and
//!   `T_ref,i = T_d + g_i (T_th − T_d)` (with the stable column at most
//!   `θ_i`, below, "The stable column"; ticket M4-58): in the equatorial band the
//!   thermocline's water `T_th` bounds the cooling of strong upwelling,
//!   elsewhere the deep water's law above. `T_th = T_d + λ (T_w − T_d)`
//!   ([`thermocline_water_temperature_k`]), `T_w` the warmest annual-mean
//!   sea-level temperature of an ocean cell of the energy balance's state
//!   that starts the coupled loop ([`warmest_water_temperature_k`], fixed
//!   through the loop) and `λ` = 0.625
//!   ([`SeaSurfaceParams::THERMOCLINE_WATER_FRACTION`]), Earth's 20 °C
//!   isotherm, the conventional middle of the tropical thermocline, on the
//!   calibration world.
//!
//! The form stays linear in `θ_i`, so the rows, the return and the budgets
//! keep the structure of "The Ekman overturning" above with `κ_i` in place
//! of `κ` (`u_i = κ_i max(δ_i, 0)`) and the heat `u_i (T_ref,i − T_d)` of
//! the warmer water on each row's right-hand side and in the deep ocean's
//! constant ([`SeaSurfaceModel::with_thermocline`]); a flat thermocline with
//! `T_th = T_d` is the model without the option, bit for bit. The coupled
//! loop ([`super::coupling`]) builds each year's thermocline from the
//! year's stress ([`SeaSurfaceModel::from_stress_with_waters`]) with the
//! circulation's equatorial easterly. The sea surface alone on the winds of
//! the energy balance's state ([`monthly_sea_surface_temperature`]; ticket
//! M4-52) takes the deep water at `T_fz` and the thermocline's water of that
//! state's warmest water ([`standalone_waters_k`]), as the coupled loop's
//! first year does where that state's coldest water is at `T_fz` (on Earth),
//! so that this first year stays the sea surface of the models composed
//! once, bit for bit (ticket M4-07).
//!
//! **Measured** (ticket M4-41; the coupled loop of the Climate stage's sea
//! surface with the option and the circulation's equatorial easterly, the
//! Earth-parameter world of seed 1 on 40,000 cells, release; the stage's
//! loop in brackets): the loop settles in 25 years, accelerated from year
//! 13 (28, from year 11); the large ocean's equator (55–160° E, |φ| < 3°)
//! is at 29.48 °C in its western third and 23.40 °C in its eastern third,
//! 6.08 K warmer in the west (24.79 and 22.60 °C, 2.20 K; the Pacific's warm
//! pool about 29–30 °C, its cold tongue about 24–25 °C), under an annual
//! zonal wind of −3.22 m/s in the west and −4.32 m/s in the east, the
//! thermocline from about 137 m in the west to 60 m in the east; the
//! equator is at 26.52 °C, 4.40 and 4.72 K colder than its 5–10° N and S
//! (24.29 °C, 5.44 and 6.33 K); the coldest annual equatorial water is
//! 17.74 °C (11.05 °C, the narrow ocean between the continents); the ocean
//! carries 1.43, 1.42 and 1.34 PW northwards at 10°, 15° and 20° N (1.90,
//! 1.86, 1.73) and 1.49, 1.57 and 1.53 PW southwards at 10–20° S, the
//! equator being warmer; its thermocline water is at 20.003 °C, `T_w`
//! 306.234 K. On the 10,000 cells of the debug builds (another world, its
//! large ocean 60° wide): 23 years, 23.98 and 23.57 °C (+0.41 K), the
//! equator 2.44 and 5.39 K colder than its 5–10° N and S, 1.20, 1.22 and
//! 1.15 PW, the coldest equatorial water 19.55 °C. The coupled state's
//! mean and `P₂` move (287.70 K, −30.17 K), so the Climate stage, which
//! takes both options since ticket M4-52, takes them with `A` and `D` fitted
//! again (below, "Calibration"): on 40,000 cells its loop settles in 25
//! years, accelerated from year 20, the large ocean's equator at 29.18 °C
//! in its western third and 23.36 °C in its eastern (+5.82 K; the loop of
//! ticket M4-49's models with the same `A` and `D` 24.82 and 22.93 °C,
//! +1.89 K), under an
//! annual zonal wind of −3.19 and −4.29 m/s, the thermocline from 39.9 m to
//! 148.8 m along the equator, the equator 4.08 and 4.36 K colder than its
//! 5–10° N and S, the coldest equatorial water 17.61 °C, and the ocean
//! carrying 1.35, 1.35 and 1.26 PW northwards at 10°, 15° and 20° N and
//! 1.45, 1.49 and 1.42 PW southwards at 10°, 15° and 20° S (M4-36's bound of 1.3 PW
//! lowered to 1.2 PW, the owner's decision in ticket M4-52; observed about
//! 1.5–2 PW); on 10,000 cells 20 years, +0.67 K (24.15 and 23.48 °C).
//!
//! # The stable column
//!
//! (Ticket M4-58, the owner's choice among the laws measured in its
//! refinement; [`SeaSurfaceParams::stable_column`], in the Climate stage's
//! [`SeaSurfaceParams::earth`] since that ticket.) The upwelled water of
//! "The deep water" and "The thermocline" above, `θ_i − κ_i (θ_i −
//! T_ref,i)`, is warmer than the mixed layer it rises into wherever `θ_i <
//! T_ref,i`: the thermocline's water `T_th`, made of the warmest water of
//! the energy balance's state that starts the coupled loop, can lie above an
//! equator that the overturning has cooled, the deep water `T_d`, the
//! coldest annual mean, above the winter seas of slow orbits, and either
//! above the water at `T_fz` under the ice. A stably stratified column holds
//! no water under its mixed layer warmer than it, so with the option each
//! upwelling cell's water rises from
//!
//! ```text
//! T*_i = min(T_ref,i, θ_i),   T_sub,i = θ_i − κ_i (θ_i − T*_i)
//! ```
//!
//! never warmer than the mixed layer: where `θ_i < T_ref,i` it rises at the
//! mixed layer's own temperature and takes nothing from the cell, under full
//! ice at `T_fz` (a frozen cell no longer takes the heat `c_i (T_d − T_fz)`
//! of a warm deep water). The cell's term `u_i (θ_i − T*_i) = u_i max(θ_i −
//! T_ref,i, 0)` is piecewise linear and convex in `θ_i`, as the water at
//! `T_fz` under ice, and joins the masks of Newton's method in every
//! sub-step (above, "Time stepping"): each iteration takes from its iterate
//! whether each upwelling cell's water lies strictly below `T_ref,i`, and
//! there the cell's coupling is `−δ_i` (`u_i` leaves its diagonal) and its
//! reference heat `u_i (T_ref,i − T_d)` leaves its row's constant and the
//! deep ocean's; the iteration stops when no cell changes its piece, the
//! state of its water or its upwelled water. The months' sub-steps of both
//! layers take it, and so do the frozen sub-steps of the partial years (the
//! frozen seas' own states in their iteration, the other cells' at their
//! ends in the return of their upwelled heat), whose solution stays the
//! whole sub-step's on the frozen seas; the budgets and the ocean's heat
//! convergence take it (the latter at the monthly means, with a kink at
//! `T_ref,i` as at `T_fz`). The warm start, the balance step and the partial
//! years' answer do not: their annual operator `B a + D L + q + ū`
//! approximates the year's map and does not move the fixed point, and the
//! warm start's annual state has no water under ice (with the law there
//! too, a dry planet off the box, corner 16 at seed 8, obliquity 0°, e =
//! 0.0167, wandered by up to 160 K a year instead of settling in 72 years;
//! the ticket's prototype). A model whose upwelled water is nowhere warmer
//! than its mixed layer is the model without the option, bit for bit.
//!
//! **Measured** (ticket M4-58, the stage's coupled loop; the scans of the
//! ticket's prototype and of the stage the same line for line; 1,000 cells
//! but where said). The warming the law removes, before it, in the last year's
//! sub-steps: on 167 of the bounds tests' 405 planets at seeds 1 to 3, by
//! the thermocline's water on 100 (at most 2.52 × 10¹⁵ W against 2.97 ×
//! 10¹⁵ W of cooling, corner 114 at seed 3; on corner 90 at seed 3 more than
//! the whole upwelling cooled) and by the deep water on 161 (orbit 1,
//! obliquity 90°, e = 0.99, 10 bar: 1.45 × 10¹⁵ W, 42 % of the upwelled
//! volume below `T_d`; corners 124 and 126, a 10-year orbit: 43–44 %); off
//! the box on 487 of ticket M4-38's 864, more than the whole upwelling
//! cooled on 139; Earth on 40,000 cells 1.1 TW against 2.75 PW of cooling,
//! none on 10,000 and 1,000 cells. With the law: none in any sub-step of any
//! last year; Newton's iterations a sub-step of the loops' last years on
//! average 1.002, 1.008 and 1.000 over the bounds planets, corners 112–127
//! and the 864 (1.001, 1.000 and 1.000 before), 1.02 and 1.03 over the hot
//! water worlds on 10,000 cells at seeds 1 to 3 and 4 to 6 (1.01 and 1.00),
//! at most 1.40 in a run (1.04), Earth's 1.08 on 40,000 cells as before. The
//! climates move where the warming was: orbit 0 at seed 4, 90°, e = 0.6,
//! 9.1 K RMS over its ocean, its equatorial basins, the planet's coolest
//! water, up to 37 K colder and the rest up to 8 K warmer (the deep ocean
//! returns the heat by area); corner 122 at seed 3 0.56 K RMS, its western
//! equator up to 2.9 K colder; orbit 1 at seed 3 0.29 K RMS, its winter seas
//! up to 1.65 K colder; the small seas of the dry corner 19 (90°, e = 0.6)
//! up to 18.5 K colder; the global means within 0.2 K. Earth's calibration
//! world moves by 0.001 K (288.136 K), its `P₂` by 0.003 K (−27.531 K) and
//! its warm pool by under 0.01 K (29.72 and 24.00 °C); its 10,000 cells by
//! at most 4 × 10⁻¹² K (Newton's path), its 1,000 cells at seeds 1 to 3 not
//! at all. The loops: on the bounds planets one not periodic after 100
//! years (corner 112 at seed 1; before, corner 114 at seeds 2 and 3), 4,031
//! years summed (4,044); corners 112–127 at seeds 1 to 10 three (three),
//! 3,341 years (3,266); the 864 the same 11, 13,960 years (13,956). On
//! 10,000 cells the hot water worlds of 10 bar and 8-hour days, whose
//! thermocline's water warmed their equator more than their upwelling
//! cooled it, mostly settle in fewer years, but 4 of the 18 loops of
//! corners 112–114 at seeds 1 to 6 are not periodic after 100 years (none
//! before; corner 114 at seed 1 settles in 204 when run on; below,
//! "Limitations").
//!
//! **The hot water worlds of 10 bar** (ticket M4-59, its scratch probe on
//! 10,000 cells; the owner accepted the remainder). The law makes their
//! loops slower: of the 36 loops of corners 112–114 at seeds 1 to 12, 9 are
//! not periodic after 100 years with it and 1 without it. Their
//! thermocline's water (408–410 K on corner 114, made of the energy
//! balance's warmest water) lies 6–16 K above their coupled equator, so
//! every upwelling cell of the equatorial band (about 300 of corner 114's
//! 10,000) takes its water at its own temperature all year: the upwelling
//! no longer holds the equator towards `T_th` from either side, and the deep
//! ocean's heat that warmed it is returned by area (corner 114 at seed 1:
//! the tropics up to 3.9 K colder, the extratropics up to 5.8 K warmer, the
//! contrast of its zonal sea surface 10.2 K instead of 15.6 K, 3.0 K RMS
//! from its state without the law). The equator against the extratropics is
//! then a weakly damped mode with several periodic states (corner 114 at
//! seeds 4 and 6 settle with the equator at 403.0–403.1 K, at seed 1 at
//! 399.4 K), and the loops wander for 100 years or more before landing on
//! one: corner 112's and 114's at the steep subtropical (about 37°) and
//! subpolar fronts ("The lateral mixing"), the air's residual at
//! 0.04–0.55 K while single front cells change by up to 2.5 K a year
//! (corner 114 at seeds 1, 4 and 6, years 30 to 100; at seed 8 1.5 and
//! 4.1 K, corner 112 at seed 10 1.1 and 3.4 K), corner 113's near the
//! equator (6–10°). Not the law's kink on corner 114: with every month
//! sub-step's masks held from year 30 its loops at seeds 1, 4 and 6 still
//! change by up to 1.5 K a year after 117–132 years (corner 113 at seed 5
//! settles with them in 82 years instead of 118). Run on, 7 of the 9 settle
//! within 300 years (118–259; corner 114 at seeds 10 and 11 not), the 100th
//! year of the four at seeds 1 to 6 within 0.001–1.6 K RMS of the periodic
//! state each reaches. With the values tuned on Earth's relief (ticket
//! M4-61; "Calibration") 23 of the 36 are not periodic after 100 years,
//! every value finite (corner 112 at 8 seeds, corner 113 at 4, corner 114
//! at all but seed 3; the owner's decision, follow-up M4-67).
//!
//! # The friction of the grid
//!
//! (Ticket M4-45, the owner's choice among the remedies measured in its
//! refinement.) Zebiak & Cane's friction `r_E` makes the Ekman transport
//! downwind where `|f| < r_E` (above, "The model"): within 2.3° of the
//! equator on Earth, but within 0.76° on a planet of 8-hour days, where the
//! 1,000 cells of the bounds tests lie 6.4° apart. Each cell's transport is
//! its centre's, and the overturning's flux of an edge the mean of its two
//! cells' (above, "The Ekman overturning"), so on such a grid the
//! divergence of the cells near the equator depends on where their
//! centres fall: on an 8-hour day the downwind transport of a cell 0.3°
//! from the equator is 14 times that of one 3° away. The hot water worlds
//! of 8-hour days among the corners of the bounds tests upwelled 1,700 to
//! 3,700 Sv (corner 113 at seed 1; Earth on the same grid 92 Sv), single
//! cells changing by up to 108 Sv from one year to the next, and their
//! coupled loops did not settle (below, "Limitations"). So the overturning's
//! transport ([`ekman_flux_m3_s`]) takes the friction of the grid
//! ([`overturning_friction_rate_per_s`]),
//!
//! ```text
//! r = max(r_E, 2Ω sin(s Δ)),   Δ = √(4π / n),   s = 1
//! ```
//!
//! with `Δ` the mean spacing of the grid's `n` cells: the equatorial
//! frictional layer `|f| < r` is at least `s` spacings wide on each side of
//! the equator ([`SeaSurfaceParams::ekman_layer_spacings`]). A numerical
//! friction where the grid cannot resolve the layer, as ocean models widen
//! their frictional boundary layers to their grids (S. M. Griffies 2004,
//! *Fundamentals of Ocean Climate Models*, Princeton University Press): it
//! is `r_E` itself, bit for bit, wherever the grid resolves the layer, on
//! Earth from 7,977 cells (so on the 10,000 and 40,000 cells of M4-36's
//! criteria) and on 8-hour days from 71,435. The coastal upwelling of
//! ticket M4-05 ([`coastal_upwelling_m3_s`], the Climate stage's sea surface
//! without the overturning) keeps `r_E` on every grid.
//!
//! **Measured** (ticket M4-45, its prototype and the scans of the branch;
//! the coupled loop of [`super::coupling`] with the deep water and the
//! acceleration; 1,000 cells): every one of the 135 planets of the bounds
//! tests settles at seeds 1 to 3 with the stage's `A` and `D` and with
//! M4-40's fit (130, 134 and 135 without the friction), in about a fifth
//! fewer years; at seeds 4 to 6 all but corner 49 at seed 4 with the
//! stage's (7.3 × 10⁻² K after 100 years; it settles without the friction).
//! Narrower layers (`s` = 0.32 to 0.75) leave some, wider ones (1.5, 2)
//! settle seeds 4 to 6 too but reach Earth's 10,000 cells. Where the grid
//! does not resolve the layer the friction spreads the equatorial upwelling
//! over the cells next to the equator and weakens it: Earth on 1,000 cells
//! (`r` = 2.8 `r_E`; seed 1, the stage's `A` and `D`) upwells 12 Sv within
//! 5° of the equator instead of 32, its ocean carries 0.55, 0.70 and 0.78 PW
//! northwards at 10°, 15° and 20° N instead of 1.07, 1.15 and 1.17 (40,000
//! cells: 1.6 to 1.9 PW), and its large ocean's equator lies 0.87 K below
//! its 5–10° N instead of 3.14 K; corner 112's upwelling, a ragged band of
//! single cells many above 30 m/day on either side of the equator, becomes a
//! narrower continuous band at the equator. Since the stall of ticket M4-48
//! and the stage's models (tickets M4-49 and M4-52) corner 49 at seed 4
//! settles too (27 years). On 10,000 cells (ticket M4-46's prototype, the
//! stage's models; below, "Limitations") a wider layer moves which hot
//! water worlds settle without settling all: with `s` = 1.5, 30 of the 33
//! loops of their scan at seeds 1 to 3 (27 with `s` = 1), the six left by
//! `s` = 1 settled but three others not; with `s` = 2, three of those six.
//! On Earth `s` = 1.5 is `r_E` from 17,949 cells, but on the 10,000 cells of
//! the debug builds it weakens the overturning: 74.6 Sv within 5° of the
//! equator instead of 106.4, the large ocean's equator 1.20 K below its
//! 5–10° N instead of 2.37 K, 0.97–1.03 PW northwards at 10–20° N instead of
//! 1.10–1.16.
//!
//! # The lateral mixing
//!
//! (Ticket M4-54, the owner's choice among the remedies measured in its
//! refinement; [`SeaSurfaceParams::lateral_mixing_m2_s`], in the Climate
//! stage's [`SeaSurfaceParams::earth`].) The upwind advection carries each
//! cell's water into its neighbours downstream, and its numerical diffusion
//! acts along the flow. Where the surface layer's transport converges, as at
//! the subtropical and subpolar convergences of the Ekman transport where
//! the zonal wind changes sign, the water enters a cell from both sides, and
//! nothing gives the front between the two waters a width of its own: it
//! lies in one cell. On the hot water worlds of 10 bar, 8-hour days and a
//! 90-day orbit among the corners of the bounds tests (corners 112–114,
//! 1,500 km) those fronts were steps of about 7 K one cell wide, and a small
//! shift of the zero of the zonal wind moved them by a cell, turning a cell
//! from warm to cold water: the coupled loop's map was steep at the scale of
//! the cells, where the acceleration's secant model fails ([`super::coupling`],
//! "Relaxation"), and on 10,000 cells six of their loops were not periodic
//! after 100 years (below, "Limitations"; the ticket's maps of corner 112 at
//! seed 1, its year-to-year changes largest in single cells along the
//! fronts). The mesoscale eddies of the surface ocean mix it down its
//! gradients with a diffusivity of the order of 10³ m²/s, up to about 10⁴
//! in the boundary currents (R. P. Abernathey & J. Marshall 2013, "Global
//! surface eddy diffusivities derived from satellite altimetry", J.
//! Geophys. Res. Oceans 118, 901–916; V. Zhurbas & I. S. Oh 2004,
//! "Drifter-derived maps of lateral diffusivity in the Pacific and Atlantic
//! Oceans in relation to surface circulation patterns", J. Geophys. Res.
//! 109, C05015), which ocean models carry as a lateral diffusivity (S. M.
//! Griffies 2004, *Fundamentals of Ocean Climate Models*, Princeton
//! University Press). So the mixed layer exchanges heat with each ocean
//! neighbour across their Voronoi edge,
//!
//! ```text
//! C_ml K (ℓ_ij / d_ij) (θ_j − θ_i)   (W)
//! e_ij = C_ml K w_ij / R²            (the rows' units per kelvin)
//! ```
//!
//! with `C_ml = ρ_w c_w H_ml` the mixed layer's heat capacity per square
//! metre (the energy balance's 75 m: 3.07 × 10⁸ J m⁻² K⁻¹), `ℓ_ij R` the
//! edge's length and `d_ij R` the distance of the two centres (`w_ij =
//! ℓ_ij / d_ij` the weight of the energy balance's Laplacian), on the water
//! temperatures `θ = max(T, T_fz)` with the masks of the advection (the
//! water under full ice at `T_fz`: off the matrix, `e_ij T_fz` on the
//! right-hand side), and 0 across a coast ([`SeaSurfaceModel`]'s operators
//! of the months, of the iterations under ice, of the warm start and the
//! balance step, the frozen seas' sub-steps of the partial years, and
//! [`SeaSurfaceModel::ocean_heat_convergence_w`]; not in
//! [`SeaSurfaceModel::advective_heat_flux_w`], the advection's). Symmetric,
//! the same from both sides bit for bit, it moves heat without creating
//! any, and implicit in the sub-step, whose matrix stays an M-matrix whose
//! columns sum to the masses, it keeps every temperature within the range
//! of its neighbours'. With the mixed layer (above) it acts between the
//! surface nodes. `K_h` = 3,000 m²/s
//! ([`SeaSurfaceParams::LATERAL_MIXING_M2_S`], provisional, the smallest of
//! the ticket's 1,000, 2,000 and 3,000 m²/s that settles the six): a cell's
//! mixing time `Δx²/K` is 11 days on the 10,000 cells of corners 112–114
//! (Δx = 53 km) and 2.7 days on 40,000, 196 days on Earth's 10,000 cells
//! (225 km) and 48 on its 40,000.
//!
//! **Coarse grids.** The diffusivity is `K_h` on every grid. On a coarser
//! grid the fronts stay one cell wide under it (a cell's mixing time 110
//! days on the 1,000 cells of corners 112–114, 168 km apart), and the
//! mixing only changes which of their chaotic loops take more than 100
//! years, as every change of the model had (ticket M4-53). The ticket
//! measured a mixing of the grid, `K = K_h max(1, n₀/n)` with `n₀` = 10,000,
//! which gives a cell of a coarser grid the mixing time of the 10,000-cell
//! grid's and settles every loop of the bounds planets on 1,000 cells; but
//! it makes the climate of a coarse grid depart from the same planet's on a
//! fine one (below), and the owner left it out.
//!
//! **Measured** (ticket M4-54; its prototype `out/M4-54/probe/`, the
//! branch's stage the same line for line, and its scans of the stage;
//! release). On 10,000 cells every one of the 33 coupled loops of the 11
//! hot water worlds of the bounds tests at seeds 1 to 3 settles (27 before),
//! in 1,260 years summed (1,614): the six of corners 112 to 114 in 75, 86,
//! 89, 40, 40 and 64 years, corners 57 and 59 in 13 to 16 (20 to 25 before),
//! corner 122 in 23 (19). With 1,000 m²/s three of the six settle, with
//! 2,000 five. At seeds 4 to 6 corners 112–114 settle in 31 to 81 years
//! (4 of the 9 did not); on 20,000 cells 8 of the 9 loops at seeds 1 to 3
//! (corner 114 at seed 1 not, 0.67 K; 4 of the 9 settled before); on 40,000
//! cells at seed 1 corners 112, 113 and 114 in 61, 98 and 44 years (112 and
//! 114 not before, 7.9 K and 3.2 × 10⁻² K in their last year). Corner 112 at
//! seed 1 settles in a state whose fronts are smoother and farther from the
//! equator (41–45° S and 27° N against ±33–37°; 3 K across 4° against 7 K).
//! On 1,000 cells the bounds planets settle at seeds 1 to 3 in 1,384, 1,328
//! and 1,332 years summed (1,511, 1,375 and 1,390) but for corner 114 at
//! seeds 2 and 3 (6.4 × 10⁻³ and 0.060 K in the 100th year; at seed 3 in
//! exactly 100 before); of corners 112–127 at seeds 1 to 10 three loops do
//! not settle (four before), and off the box (ticket M4-38's 864 planets) 11
//! (none before): corner 48 at obliquity 0° at seeds 1, 3, 4, 7 and 8 with
//! e = 0.3 and 1, 3, 4, 5, 7 and 8 with e = 0.0167 (2.6 × 10⁻² to 0.59 K a
//! year after 300 years); the owner accepted them.
//!
//! The mixing changes the climates of the small water worlds of thin air,
//! whose air carries almost no heat: on corners 48, 50, 56 and 58 (1,500 km,
//! 0.1 bar, 2,500 W/m², all water; their air's `D` about 0.005 W m⁻² K⁻¹
//! against the mixing's `C_ml K_h / R²` of 0.41) the annual sea surface moves
//! by 19–26 K RMS on 1,000 and 10,000 cells alike and the contrast of its
//! zonal mean from the warmest band to the coldest falls from 128–136 K to
//! 57–76 K (the probe's `climate_change.py` on the bounds planets at seed 3;
//! the zonal profiles of 1,000 and 10,000 cells within 0.4–3.3 K RMS of each
//! other). Of the 134 bounds planets with a sea 19 move by more than 1 K on
//! 1,000 cells and 24 on 10,000, 9 by more than 5 K on each, half of them by
//! at most 0.01 K; the largest change, orbit 0 (Earth's radius, 0.1 bar,
//! 2,500 W/m², e = 0.99, obliquity 90°), is 16 K RMS on 1,000 cells and
//! 58 K on 10,000, a few per cent of its sea surface of 700–3,100 K. With
//! the mixing of the grid the same four moved by 32–35 K
//! on 1,000 cells, their contrast down to 14 K against 57–76 K on 10,000, and
//! Earth's 1,000 cells by 2.4 K. Earth's calibration world (40,000 cells, `A`
//! and `D` unchanged) lies at 288.135 K, `P₂` −27.534 K and its worst band
//! 4.70 K from North & Coakley's fit (288.023 K, −27.984 K and 4.45 K before;
//! the bounds of `coupling`'s calibration test 288.0 ± 0.3 K, −28.0 ± 0.5 K
//! and 5 K): the mixing carries heat polewards. Its annual sea surface moves
//! by 0.45 K RMS over the ocean, 590 cells by more than 1 K: the one-cell cold
//! bands of coastal upwelling on the continents' west coasts warm by up to
//! 5.9 K, the equatorial cold band and the ice edges by about 0.5–1 K, the
//! tropics and subtropics between them cool by about 0.5 K; the large
//! ocean's warm pool and cold tongue are at 29.72 and 24.01 °C (29.18 and
//! 23.36), its equator 3.11 and 3.38 K below its 5–10° N and S (4.08 and
//! 4.36), and the ocean carries 1.29, 1.33 and 1.29 PW northwards at 10°, 15°
//! and 20° N (1.35, 1.35, 1.26). On the 10,000 cells of the debug builds the
//! equator lies 1.90 K below its 5–10° N (2.37 K), below M4-36's bound of
//! 2 K, which the owner lowered to 1.5 K there; Earth's 1,000-cell world of
//! seed 3 moves by 0.32 K. Earth's coupled loop settles in 26 years on
//! 40,000 cells, accelerated from year 22 (25, from year 20), and in 24 on
//! 10,000, never relaxed (20, from year 14).
//!
//! # Calibration
//!
//! `D` of the energy balance alone stands for the heat carried by the
//! atmosphere's eddies and by the ocean. With the currents carrying the
//! ocean's share, Earth's annual-mean sea-level temperature flattens: on
//! the 40,000-cell Earth-parameter world of seed 1 of ticket M4-02, with
//! its `A` and `D`, the `P₂` coefficient goes from −28.03 to −24.43 K and
//! the mean surface temperature from 287.96 to 289.13 K (less ice). So `A`
//! and `D` of the model with currents are fitted again on the same world,
//! with its winds and currents, to the same targets as there (a `P₂`
//! coefficient of −28.0 K and a mean surface temperature of 288.0 K), by
//! steps with differences and rounded to 0.1 W/m² and 0.001 W m⁻² K⁻¹:
//! `A` = 202.6 W/m² and `D⊕` = 0.508 W m⁻² K⁻¹ give −27.97 K and
//! 287.99 K, and every 10° band within 4.5 K of North & Coakley's fit
//! (ticket M4-05; [`SeaSurfaceParams::EARTH_OLR_AT_FREEZING_W_M2`],
//! [`SeaSurfaceParams::EARTH_DIFFUSION_W_M2_K`]). The energy balance alone
//! keeps its own ([`EnergyBalanceParams::earth`]). The Climate stage runs
//! the sea surface coupled with its winds and currents
//! ([`super::coupling`], ticket M4-17), with the circulation's thermal
//! anomaly smoothed over 1,000 km: its coupled state on the same world
//! (288.02 K and −27.94 K) meets the same targets with the same `A` and
//! `D`, which were kept; with the smoothed winds of the energy balance
//! alone the sea surface gives 287.72 K and −28.74 K. With the zenith
//! angle law of the albedo (ticket M4-10; [`super::energy_balance`], "The
//! zenith angle law") the coupled state warmed to 288.28 K, its `P₂`
//! coefficient weakened to −27.56 K and its worst band left the 5 K of
//! ticket M4-02 (5.10 K), so `A` and `D` were fitted again in the same way
//! on the coupled state: `A` = 202.8 W/m² and `D⊕` = 0.502 W m⁻² K⁻¹ give
//! 287.99 K, −27.97 K and every band within 4.5 K (the sea surface with
//! the winds of the energy balance alone 287.72 K and −28.75 K). With the
//! sea ice (ticket M4-11) the frozen caps swing through the seasons, their
//! summers warmer and freer of ice: the coupled state warmed to 288.97 K
//! and its `P₂` coefficient weakened to −26.97 K, so `A` and `D` were
//! fitted again in the same way: `A` = 204.1 W/m² and `D⊕` = 0.486
//! W m⁻² K⁻¹ give 287.97 K, −28.03 K and every band within 3.6 K
//! (with the winds and currents of the energy balance alone 287.91 K,
//! −28.33 K and 3.29 K). A change of 1 W/m² in `A` now moves the mean by
//! 0.67 K (0.95 K without the ice), of 0.01 in `D` the `P₂` coefficient by
//! 0.40 K. With the sea's ramp from its freezing point and the winter
//! inversion (ticket M4-28) `A` and `D` were fitted again in the same way
//! on the coupled state (prototype of the ticket, from 202.9 W/m² and
//! 0.555 W m⁻² K⁻¹): `A` = 203.0 W/m² and `D⊕` = 0.549 W m⁻² K⁻¹ give
//! 287.98 K, −28.00 K and every band within 4.1 K (with the winds and
//! currents of the energy balance alone 287.90 K, −28.37 K and 4.14 K).
//! With the mixed layer in the Climate stage (ticket M4-37; above, "The
//! mixed layer"), whose atmosphere needs an air–sea difference to take up
//! the tropics' heat and whose frozen ocean keeps no winter inversion of
//! its own, `A` and `D` were fitted again in the same way on the coupled
//! state (the prototype of the ticket; `∂T̄/∂A` −0.74 K per W/m², `∂P₂/∂D`
//! +0.37 K per 0.01 W m⁻² K⁻¹): `A` = 203.4 W/m² and `D⊕` = 0.561
//! W m⁻² K⁻¹ give 287.993 K, −28.011 K and every band within 4.16 K (with
//! the winds and currents of the energy balance alone 287.96 K, −28.21 K
//! and 4.02 K; with `A` and `D` of the single layer the coupled state of
//! the mixed layer was 288.31 K and −28.54 K, ticket M4-35). One pair for
//! both layers: the single layer, a limit for tests and comparisons since
//! then, is no longer calibrated on its own (with these `A` and `D` and the
//! winds of the energy balance alone 287.71 K and −28.03 K). The moisture's
//! gust speed was lowered with them ([`super::moisture`], "Calibration").
//! With the Ekman overturning in the Climate stage (ticket M4-49; above,
//! "The Ekman overturning"), whose ocean carries part of the heat that `D`
//! stood for, the coupled state with those `A` and `D` warmed to 288.85 K
//! and its `P₂` coefficient weakened to −22.73 K (its worst band 8.23 K;
//! ticket M4-36), so `A` and `D` were fitted again in the same way on its
//! coupled state (the prototype of ticket M4-40, whose state the deep water,
//! the acceleration and the friction of the grid of tickets M4-44 and M4-45
//! leave bit for bit on 40,000 cells, and the stall of ticket M4-48 to every
//! digit printed; `∂T̄/∂A` −0.80 K per W/m², `∂P₂/∂A`
//! −0.85 K per W/m², `∂P₂/∂D` +0.41 K per 0.01 W m⁻² K⁻¹, `∂T̄/∂D` +0.09 K
//! per 0.01; the Newton step from 203.0 and 0.40 lands at 203.04 and
//! 0.4005): `A` = 203.0 W/m² and `D⊕` = 0.400 W m⁻² K⁻¹ give 288.030 K,
//! −27.984 K and every band within 4.70 K, a precipitation of 1.060 m/yr
//! and 24.9 kg/m² of precipitable water at the gust speed of 1.5 m/s,
//! which stays (targets 1.0 ± 0.1 m/yr and 25 ± 3 kg/m²): 29 % less
//! diffusion than with the coastal upwelling. The frozen ocean north of
//! 70° N swings by 35.47 K, its coldest month −34.93 °C and its warmest
//! +0.53 °C (32.62 K, −31.65 °C and +0.97 °C before; observed about
//! 33–34 K). Against the stage's state before (the coastal upwelling and
//! the `A` and `D` of ticket M4-37; `out/M4-49/`) the equatorial oceans are
//! about 5 K colder in their 10° bands (up to 16 K along the equator), the
//! subtropical and southern oceans 1–2 K warmer, and the northern land
//! poleward of 50° N 2–4 K colder (the less diffusive air carrying less heat
//! over the continents), so that the 10° bands depart from North & Coakley's
//! fit by −1.8 K at the equator and −4.6 K at the north pole (+1.0 and
//! −1.9 K before); the precipitation leaves the equatorial oceans (about
//! 2 m/yr less in their 10° bands) for bands at 10–20° on either side
//! (about 1 m/yr more). With the winds of the energy balance alone the sea
//! surface is no longer near the calibration (287.50 K, −31.51 K, its worst
//! band 7.26 K; without the overturning 286.56 K, −36.04 K, 11.44 K): those
//! winds have no equatorial divergence, so the overturning sinks water at
//! the equator (above), and only the coupled state is fitted.
//! With the circulation's equatorial easterly and the thermocline in the
//! Climate stage (ticket M4-52; above, "The thermocline"), whose equator is
//! warmer and whose ocean carries less heat through the tropics, the
//! coupled state with those `A` and `D` cooled to 287.70 K and its `P₂`
//! coefficient steepened to −30.16 K (its worst band 6.30 K; ticket M4-41),
//! so `A` and `D` were fitted again in the same way on its coupled state
//! (the ticket's scratch prototype; `∂T̄/∂A` −0.79 K per W/m², `∂P₂/∂A`
//! −0.73 K per W/m², `∂T̄/∂D` +0.080 K and `∂P₂/∂D` +0.39 K per
//! 0.01 W m⁻² K⁻¹; the Newton step from 203.3 and 0.46 lands at 203.23 and
//! 0.455): `A` = 203.2 W/m² and `D⊕` = 0.455 W m⁻² K⁻¹ give 288.023 K,
//! −27.984 K and every band within 4.45 K, 14 % more diffusion than with
//! the overturning alone. The warmer equatorial ocean evaporates more:
//! 1.133 m/yr at the gust speed of 1.5 m/s, above the target's 1.1, so the
//! gust speed was lowered to 0.5 m/s (the owner's decision; 1.097 m/yr with
//! 23.8 kg/m² of precipitable water; [`super::moisture`], "Calibration").
//! The frozen ocean north of 70° N swings by 34.54 K, its coldest month
//! −33.74 °C and its warmest +0.80 °C. Against the stage's state before (the
//! overturning without the warm pool and the `A` and `D` of ticket M4-49;
//! `out/M4-52/maps/`) the equatorial oceans are 1.5–1.8 K warmer in their
//! 10° bands, the subtropical oceans 0.6–0.9 K colder and the northern land
//! poleward of 50° N 0.9–1.7 K warmer, and the rain is back on the equator
//! (0.6–1.3 m/yr more at 10° S–10° N) from the bands at 10–20° on either
//! side (0.3–0.65 m/yr less). The sea surface alone with the winds of the
//! energy balance, which have the easterly too, gives 287.741 K, −29.735 K
//! and every band within 4.68 K (with the thermocline's water at `T_fz`
//! instead, 288.339 K and −26.259 K).
//! With the lateral mixing of the mixed layer (ticket M4-54; above, "The
//! lateral mixing"), which carries heat polewards, the coupled state with
//! those `A` and `D` lies at 288.135 K, −27.534 K and every band within
//! 4.70 K, 1.097 m/yr and 23.8 kg/m², within the calibration's bounds, which
//! the owner kept without a new fit; the frozen ocean north of 70° N swings
//! by 34.00 K (−33.11 °C to +0.89 °C), and the sea surface alone with the
//! winds of the energy balance gives 287.868 K, −29.229 K and 4.25 K.
//!
//! Since ticket M4-61 the energy balance with currents and `γ` take the
//! values tuned on Earth's real relief by the Earth calibration
//! (`kuniumi calibrate`, ticket M4-08) in ticket M4-60, each within its
//! published range or the range the owner approved with that ticket's plan
//! (the constants' documentation): `A` = 209.5 W/m², `D⊕` = 0.475
//! W m⁻² K⁻¹, the ice-free albedos of the ocean and the land 0.283 and 0.28,
//! that of snow and ice 0.55, the winter inversion's share `g` = 0.7
//! ([`SeaSurfaceParams::energy_balance`]) and `γ` = 27.4 W m⁻² K⁻¹, with the
//! moisture's ([`super::moisture`], "Calibration"). On Earth's relief (40,000
//! cells, seed 1) the zonal means of the annual, January and July
//! temperature depart from the reanalysis by 2.487, 2.270 and 2.913 K
//! (RMS over 5° bands; 4.502 K over land) and its global mean by +0.091 K,
//! within the owner's thresholds of "broadly match" (2.5, 2.5, 3.0 and
//! 5.0 K, 0.5 K), against 4.513, 3.693, 5.837 and 6.417 K and +1.934 K with
//! the values before; the Antarctic plateau stays 4–12 K too warm and the
//! northern continents' winter too cold (follow-ups M4-62 and M4-63). The
//! energy balance alone, which only starts the coupled loop, keeps its fit
//! to North & Coakley on the Earth-parameter world
//! ([`EnergyBalanceParams::earth`]). On that world (seed 1, 40,000 cells)
//! the coupled state is 286.708 K, −28.507 K and every 10° band within
//! 2.82 K of North & Coakley's fit, 1.3 K colder than the fit's mean (the
//! reanalysis' 1991–2020 global mean on Earth's relief, 287.35 K, is 0.6 K
//! below the fit's 288 K); the sea surface alone with the winds of the
//! energy balance gives 286.662 K, −28.899 K and 3.06 K. Its frozen ocean
//! north of 70° N swings by 35.46 K (−34.35 °C to +1.11 °C). Its tropical
//! ocean carries less heat (0.89–0.97 PW at 10–20° N, against 1.29–1.33
//! before and the observed 1.5–2 PW), its equator is 1.3–1.6 K colder than
//! its 5–10° (3.1–3.4 K before) and its large ocean's equator 2.77 K warmer
//! in its western third than in its eastern (5.72 K before; observed about
//! 5 K): neither `γ` nor the loop's start, but the tuned energy balance
//! (with `γ` at 23.4 the contrast is 2.71 K, with the energy balance alone
//! tuned too 2.82 K; the ticket's exploration). The tests' bounds are what
//! the world measures with a margin (the owner's decision in ticket M4-61;
//! follow-ups M4-55 and M4-66).
//!
//! Since ticket M4-62 the coupled state's energy balance has ice sheets,
//! land under snow the whole year ([`super::energy_balance`], "Ice
//! sheets"), with their own albedo under snow, 0.72
//! ([`SeaSurfaceParams::EARTH_ICE_SHEET_ALBEDO`]), and surface inversion in
//! the dark, 4.5 K/km
//! ([`SeaSurfaceParams::EARTH_ICE_SHEET_INVERSION_K_M`]), tuned on Earth's
//! relief with `A`, now 208.25 W/m², by the search over those three
//! (`tools/calibrate_search.py --keys`; the search's `A` of 208.5 scores the
//! same on 40,000 cells but leaves two hot water worlds of the bounds tests
//! unsettled). On Earth's relief the Antarctic bands from 67.5° S to
//! 87.5° S lie within −1.0 to +3.6 K of the reanalysis in the annual mean
//! (+4.4 to +11.8 K before) and −3.4 to +3.1 K in July (+4.1 to +12.1 K),
//! and the zonal temperature's RMS is 1.525, 1.839 and 2.118 K (annual,
//! January, July), 2.775 K over land, the global mean +0.118 K; Greenland's
//! ice sheet is 7–14 K too cold above 1.5 km (3–4 K before; follow-up
//! M4-63). On the Earth-parameter world (seed 1, 40,000 cells) the coupled
//! state is 287.185 K, −28.295 K and every 10° band within 2.61 K of North
//! & Coakley's fit (286.708 K, −28.507 K and 2.82 K before), 0.965 m/yr and
//! 27.39 kg/m²; the sea surface alone with the winds of the energy balance
//! gives 287.044 K, −28.849 K and 3.10 K. Its frozen ocean north of 70° N
//! swings by 34.35 K (−33.22 °C to +1.13 °C), its tropical ocean carries
//! 0.92–1.00 PW at 10–20° N, its equator is 1.65 and 1.45 K colder than its
//! 5–10° N and S, and its large ocean's equator 2.81 K warmer in its western
//! third than in its eastern; the tests' bounds follow, as in ticket M4-61.
//!
//! Since ticket M4-69 an ice sheet emits Budyko's law at the surface it
//! reports ([`super::energy_balance`], "Ice sheets"), so its column keeps the
//! heat that the transport brings above the inversion; `k` and `A` were tuned
//! again on 40,000 cells of Earth's relief, 6.5 K/km and 209.0 W/m²
//! (`α_sheet` 0.72 kept: the search's darker sheet on 10,000 cells absorbs
//! 10–13 W/m² too much on the plateau on 40,000; 208.75 W/m² scores nearly
//! the same but leaves corners 112 and 114 of the bounds tests unsettled at
//! seed 1). The four bands poleward of 70° S then emit +0.4 to +5.6 W/m²
//! against the reanalysis in the annual mean (+12.7 to +21.1 before) and take
//! +2.9 to +9.6 W/m² from the transport (+11.6 to +30.4); the Antarctic bands
//! from 67.5° S to 87.5° S lie within −2.4 to +3.1 K of the reanalysis in the
//! annual mean and −4.9 to +3.1 K in July, the zonal temperature's RMS 1.685,
//! 2.011 and 2.265 K (annual, January, July), 2.998 K over land, the global
//! mean −0.037 K; Greenland's ice sheet, emitting as its cold surface, is
//! 13.5 K too cold above 1.5 km (follow-up M4-63). On the Earth-parameter
//! world (seed 1, 40,000 cells) the coupled state is 286.827 K, −28.423 K and
//! every 10° band within 2.64 K of North & Coakley's fit, 0.947 m/yr and
//! 26.83 kg/m²; the tests' bounds follow, as in ticket M4-61.
//!
//! # Limitations
//!
//! - With the single layer the atmosphere's diffusion acts on the sea
//!   surface at the grid's scale, so the anomalies of the currents and of
//!   upwelling spread over the diffusion length (about 3,000 km on Earth):
//!   the subtropical west coasts of the Earth-parameter world are colder
//!   than its east coasts by about 1 K (observed: 4–8 K), and the cooling of
//!   a coastal cell (up to about 1,500 W/m²) shows as broad cool water
//!   rather than a coastal band. With the sea ice (ticket M4-11) the eastern
//!   sides of the oceans in 45–65° N are only about 0.5 K warmer than the
//!   western sides (1.8 K before, when the western sides' water cooled
//!   below its freezing point). The mixed layer under the air keeps sharp
//!   fronts (above, "The mixed layer"; ticket M4-12), the Climate stage's
//!   since ticket M4-37 (2.2 and 3.3 K in the subtropics, 2.5 and 5.1 K in
//!   45–65°).
//! - With the mixed layer: `γ` is one midlatitude value for every sea and
//!   planet (its sensible part scales with the air's density, its latent
//!   part grows by about 6 % a kelvin); the air has no emission of its
//!   own; the winter inversion acts on land only (above), whose share was
//!   fitted on the single layer; the frozen ocean's warmest month is about
//!   +1 °C (+0.1 °C with one layer; observed within a degree of freezing);
//!   a coastal cell of monsoonal upwelling swings through the year by up to
//!   17 K (observed 8–10 K off Somalia); the partial years (above) do not
//!   settle where the frozen seas flip between ice and open water under
//!   their held boundary, as the single layer's do not, and a run drops them
//!   once they swing from one counted year to the next
//!   ([`super::energy_balance`], "The swing"; ticket M4-39): corner 48 of
//!   the bounds tests (1,500 km, 8-hour days, a 90-day year, 2,500 W/m², the
//!   most water, 0.1 bar) at obliquity 0°, whose coupled loop did not settle
//!   within [`MAX_YEARS`] at 17 of 24 seeds and eccentricities with them
//!   (ticket M4-38), settles in each of the 23 that settled without them,
//!   in 35 to 69 years, but its single layer at e = 0.0167 and seed 6, which
//!   settles without its partial years in 44, is not periodic after
//!   [`MAX_YEARS`] (its partial years dropped in the eleventh counted year;
//!   its last year's change 4.3 × 10⁻⁴ K, but its residual from the drive,
//!   the change it reports, 1.5 × 10⁻³ K, its relaxed loop falling by 0.93
//!   a year);
//!   the years' changes stop falling at about 10⁻⁶ K, the
//!   tolerance of the solves at the air nodes (one layer: a few 10⁻⁷ K).
//! - Without the Ekman overturning (above; the Climate stage's sea surface
//!   before ticket M4-49) the currents are the barotropic gyres of ticket
//!   M4-04: no overturning, no Ekman heat transport, no equatorial upwelling
//!   or cold tongue. The ocean's northward heat
//!   transport on Earth is about 0.4 PW at 45–60° N and −0.35 PW at 45–60°
//!   S, but only about 0.1–0.3 PW at 10–30° N and nearly 0 within 10° of
//!   the equator, where the observed 1.5–2 PW are carried mostly by the
//!   overturning.
//! - With the Ekman overturning: without the circulation's equatorial
//!   easterly (the circulation of tickets M4-03 to M4-49; at `f = 0` its
//!   wind blows down the pressure gradient, so over the large ocean the
//!   winds converge meridionally on the thermal equator) the water sinks
//!   along the equator and rises at 5–10°, and in the coupled loop the
//!   equator cools across the whole large ocean, with no warm pool in its
//!   west (the easterly and the thermocline above make one, ticket M4-41,
//!   the Climate stage's since ticket M4-52); without the thermocline
//!   `T_sub` follows the local water down, so strong upwelling relaxes the
//!   sea towards `T_d` (on Earth `T_fz`: the narrow ocean between the
//!   continents of the Earth-parameter world cooled to 11–19 °C on the
//!   equator in the Climate stage of ticket M4-49, Earth's coldest
//!   equatorial water about 23–24 °C; with the thermocline 17.6 °C, ticket
//!   M4-52); away from the equatorial band it still does; the
//!   currents' own transport is still at the surface temperature over the
//!   whole layer (next item), and the return of the Ekman transport below
//!   the mixed layer appears only in the deep ocean's heat, returned by
//!   area. The flux of an edge takes the mean of its two cells' Ekman
//!   transports, which on the irregular Voronoi grid leaves noise of the
//!   cells' scale in the divergence (the review of ticket M4-36, a water
//!   world under a uniform easterly against the exact divergence: up to
//!   30 % at single cells at 15–60°, the total upwelling 309 against
//!   331 Sv on 10,000 cells and 329 against 337 Sv on 40,000), the speckle
//!   of its maps.
//! - With the Ekman overturning the coupled loop of [`super::coupling`]
//!   did not settle on a few of the water worlds of 8-hour days under
//!   2,500 W/m² among the corners of the bounds tests (`lib.rs`; 1,000
//!   cells) until the friction of the grid (above; ticket M4-45), with which
//!   every planet of the bounds tests settles at seeds 1 to 3; on 10,000
//!   cells at seed 3 7 of the 11 hot water worlds settled (corners 48, 50,
//!   113–115, 120 and orbit 0; without it 115, 120, 122 and orbit 0), but
//!   corner 122, settled in 23 years without it, did not end within the 30
//!   minutes its run was given, and corners 57 and 59 (13,000 km, a 10-year
//!   orbit, 0.1 bar, frozen seas), 0.75 and 0.46 K from settling without it,
//!   swung by about 117 K a year, never relaxed. With the stage's models
//!   since ticket M4-52 (the overturning, the equatorial easterly and the
//!   thermocline) 27 of the 33 loops of the 11 hot water worlds on 10,000
//!   cells at seeds 1 to 3 settle, corners 57 and 59 in 20 to 25 years and
//!   corner 122 in 18 to 19 among them (with the models of ticket M4-49, 14
//!   of the 33), every value finite (ticket M4-46's scan). The six left are
//!   those of corners 112 (seeds 1 and 2, 0.54 K and 3.6 × 10⁻³ K in their
//!   last year), 113 (seed 2, 2.3 K) and 114 (seeds 1 to 3, 0.39 to 1.25 K),
//!   the water worlds of 10 bar, 8-hour days and a 90-day orbit, relaxed and
//!   accelerated from year 4 or 5; on 40,000 cells at seed 1 the same three
//!   corners do not settle (4.8, 0.012 and 0.36 K) and the others tried do
//!   (corners 48, 50, 57, 59, 115 and orbit 0). On corners 112 and 114
//!   (1,500 km) the sea surface lies in zonal bands with sharp fronts at
//!   the subtropical convergences of the Ekman transport, where the zonal
//!   wind changes sign (on corner 112 at seed 1 6.5 K across about 4° at
//!   37–41° S and 4 K at 29–31° N), and one or two rows of cells along them
//!   change by up to 5.7 K from one year to the next; corner 113 (13,000 km)
//!   has a planet-wide mode, its equatorial band against the rest of the
//!   ocean, and at least two periodic states (the deep water at 369.72 and
//!   at 359.58 K). Run on to 300 years corner 112 settles at seeds 1 and 2
//!   (216 and 114 years) and corner 113 at seed 2 (158), corner 114 at none;
//!   the lateral mixing of ticket M4-54 (above, "The lateral mixing")
//!   settles them, below. The Climate
//!   stage, which takes the overturning since ticket M4-49, warns of such a
//!   loop ([`super::Climate::warnings`]); of the 864 planets of ticket
//!   M4-38's scan (1,000 cells, off the bounds tests' box) 34 have a coupled
//!   loop not periodic after 100 years (51 before; 28 newly settled, among
//!   them all 18 of corner 48's, and 11 newly unsettled), among them the
//!   hot water worlds corner 48 at obliquity 45° at seeds 4 and 6 and orbit
//!   0 at obliquity 0° at seeds 4 and 6, at seed 4 changing by 4.4 K in its
//!   last year (the CLI's warnings test; corner 48's two and orbit 0's at
//!   seed 4 settled before and are unsettled by the overturning), and 30 of
//!   the dry corner 16's (24 before, the `A` and `D` fitted with the
//!   overturning unsettling 7 more; follow-up M4-51 for both; the scan of
//!   ticket M4-49). With the equatorial easterly and the thermocline (ticket
//!   M4-52) every planet of the bounds tests still settles at seed 3, but
//!   two hot water worlds of 10 bar and 8-hour days do not at seeds 1 and
//!   2, chaotic under the easterly (corner 112 at seed 1, 0.56 K in its last
//!   year, and corner 123 at seed 2, 0.083 K; ticket M4-53, below); off the box
//!   35 of the 864 coupled loops are not periodic after 100 years (9 newly
//!   unsettled, 6 of them corner 16's, corner 48 at obliquity 45° and
//!   e = 0.3 at seeds 4 and 7 and orbit 0 at obliquity 0° at seed 5; 8
//!   newly settled, among them orbit 0 at seed 4, the CLI's warnings planet
//!   before, which takes corner 48 at seed 4 since). With the balance
//!   step's sunlight without the land's snow feedback (ticket M4-51;
//!   [`super::energy_balance`], "The step's snow and sea ice") 10 of the
//!   864 coupled loops are not periodic after 100 years: corner 48 at
//!   obliquity 45° and e = 0.3 at seeds 4 and 7 and 8 of corner 16's (32
//!   before, whose loops were those of its energy balance with the sea
//!   surface's `A` and `D`, cycling in the step on its mountains), left
//!   unsettled by the loop's relaxation and acceleration, 9 of them
//!   settling relaxed by `β` alone or without the relaxation. With the
//!   land left out of the acceleration and the step's damping released
//!   once accelerated (ticket M4-56; [`super::coupling`], "Relaxation", "The
//!   land and the damping") those 9 settle and 1 loop of the 864 is not
//!   periodic, corner 16's at seed 2, 90°, e = 0.3 (its energy balance's own
//!   slow mode, which the extrapolation's slow mode of ticket M4-57 settles
//!   in 50 years, every loop of the 864 then settling); the bounds planets
//!   settle as before, and
//!   on 10,000 cells 27 of the 33 loops of the hot water worlds, corner 113
//!   at seed 2 now and at seed 1 no longer. With the thermocline's depth
//!   bounded (above, "The thermocline") and the equatorial easterly at least
//!   a mean spacing of the grid wide (ticket M4-53; [`super::circulation`],
//!   "The equatorial easterly") every coupled loop of the bounds planets
//!   settles at seeds 1 to 3 (corner 123 at seed 2, whose easterly of 2.0°
//!   fell between the 1,000 cells' rows, in 17 years; corner 114 at seed 3
//!   in 100) and every one of the 864; the water worlds of 10 bar, 8-hour
//!   days and a 90-day orbit (corners 112 and 114, 1,500 km) stay slow and
//!   chaotic on 1,000 cells, every change of the model moving which of
//!   their runs take more than 100 years (of corners 112–127 at seeds 1 to
//!   10, 4 of the 160 loops, corner 112 at seeds 5 and 8 and corner 114 at
//!   seeds 6 and 7, against 4 before; run on, such loops settle in 104 to
//!   228 years), and on 10,000 cells the same 27 of the 33 loops settle.
//!   With the lateral mixing of the mixed layer (ticket M4-54; above, "The
//!   lateral mixing") every one of the 33 loops settles on 10,000 cells,
//!   corners 112–114 at seeds 4 to 6 too and at seed 1 on 40,000 cells; the
//!   mixing does not settle every such loop on every grid: on 20,000 cells
//!   corner 114 at seed 1 is not periodic after 100 years (0.67 K in its last
//!   year; 8 of the 9 loops of corners 112–114 at seeds 1 to 3 settle), on
//!   5,000 cells corner 112 at seed 1 and corner 113 at seed 1 (0.87 and
//!   3.4 K; 7 of the 9), corner 113's planet-wide mode on cells of 13,000 km
//!   hardly reached by the mixing, and on 1,000 cells, where the fronts stay
//!   a cell wide, the water worlds of 10 bar stay chaotic: corner 114 at
//!   seeds 2 and 3 (6.4 × 10⁻³ and 0.060 K; the bounds tests' list of
//!   unsettled loops takes corner 114) and of corners 112–127 at seeds 1 to
//!   10 corner 112 at seed 8 and corner 114 at seeds 2 and 3; of the 864 off
//!   the box 11 loops of corner 48 at obliquity 0° (none before, none after
//!   300 years either); the owner accepted them. With the values tuned on
//!   Earth's relief (ticket M4-61; "Calibration") 23 of the 36 loops of
//!   corners 112–114 at seeds 1 to 12 on 10,000 cells are not periodic
//!   after 100 years (9 before, "The stable column"), on 1,000 cells five of
//!   corners 112–127 at seeds 1 to 10 and 18 of the 864 (corner 48 at
//!   obliquity 0° at 16, corner 16 at obliquity 0° at 2), every value
//!   finite; the owner accepted them (follow-up M4-67). Corner 48 at
//!   obliquity 45° has two periodic states, one with a cold equatorial
//!   band, which its loop without relaxation reaches, and one with a warm
//!   equator, 5.7 K RMS apart at seed 4; its accelerated loops reach one or
//!   the other. Earth's own
//!   loop with the overturning (M4-40's `A` and `D`, the stage's sea
//!   surface since ticket M4-49) settled in 46 and 56 years on 10,000 and
//!   40,000 cells but was not periodic after [`MAX_YEARS`] on 160,000,
//!   changing by 15–26 K a year (ticket M4-43): not a property of the fine
//!   grid but of that world, whose equatorial ocean and the circulation's
//!   thermal anomaly drive each other chaotically (the world of seed 1 is
//!   made on each grid; resampled to 40,000 cells it does not settle
//!   either), as half of the Earth-parameter worlds of seeds 1 to 16 on
//!   10,000 cells did not; since ticket M4-48 such a loop is accelerated
//!   once it stalls ([`super::coupling`], "Relaxation") and settles (the
//!   world of seed 1 in 22, 28, 28, 39 and 34 years on 10,000, 40,000,
//!   80,000, 160,000 and 650,000 cells; the Climate stage's loop the
//!   same 39 years on 160,000, ticket M4-49). With the Climate stage's
//!   models of ticket M4-52 every one of the Earth-parameter worlds of
//!   ticket M4-50's scan settles (seeds 1 to 32 on 10,000 cells in 20 to 28
//!   years, 1 to 9 on 40,000 in 23 to 27, 1 to 3 on 160,000 in 25 to 28),
//!   and the overturning's strength on them follows their equatorial ocean
//!   (below, the return of the upwelled heat).
//!   Where the grid does not resolve the equatorial frictional layer the
//!   friction weakens the equatorial upwelling (above). Without it the
//!   overturning upwells hundreds to thousands of sverdrups on those
//!   planets (corner 112, 1,500 km and 10 bar: 306 to 2,034 Sv
//!   summed over its 1,000 cells, where Earth's coupled state on the same
//!   grid has about 100 Sv), and the circulation's thermal highs and lows of
//!   the contrasts it makes move the upwelling; each year's balance step
//!   takes the sea surface to the periodic state of that year's
//!   circulation, which is too sensitive to it for the loop's relaxation
//!   (ticket M4-42, "The refinement"). With `T_fz` as the deep water 10, 10
//!   and 8 of the 135 planets at seeds 1, 2 and 3 were not periodic after
//!   [`MAX_YEARS`] with the stage's `A` and `D` (corners 48, 50, 112–115,
//!   120 and 122 changing by 5.0 to 165 K in their last year, corners 57 and
//!   59 at seeds 1 and 2 by 1.5 × 10⁻³ to 1.4 × 10⁻² K); with the deep water
//!   (above) and the loop's acceleration ([`super::coupling`], "Relaxation";
//!   ticket M4-44) 5, 1 and 0: corners 112 (0.28 K), 113 (4.6 K), 115
//!   (4.6 K), 122 (1.9 × 10⁻² K) and 57 (0.10 K) at seed 1 and 112
//!   (1.1 × 10⁻² K) at seed 2; with the friction of the grid none. The
//!   advection of the sub-steps of corners 120 and 122 (1,500 km, a 10-year
//!   orbit, 10 bar) dominated their storage
//!   with `T_fz`: a few of their solves stopped unconverged after
//!   [`SOLVER_MAX_ITERATIONS`] (2, 5 and 2 at seeds 1 to 3) and at seed 1 a
//!   coarse level of a sub-step's multigrid lost its positive diagonal, of
//!   the unsmoothed aggregation too. Until ticket M4-42 the loop used the
//!   unconverged iterate (months of −10⁵ K, which the circulation refused)
//!   or panicked on that level (corner 122 at seed 1, corner 120 at seeds 2
//!   and 3); the solver fallbacks (above, "Time stepping") solve each of
//!   those systems again, every one by the W-cycle, and precondition that
//!   sub-step by its single level, and every value stays finite; with the
//!   deep water neither takes a fallback. Without the option every planet of
//!   the bounds tests settles, and none takes a fallback.
//! - The whole wind-driven layer carries the surface temperature, which
//!   over-states the heat of water that cools with depth; the gyres of
//!   ticket M4-04 are weak (about 13 Sv against 30–50 Sv observed).
//! - The lateral mixing (above; ticket M4-54) is one diffusivity for every
//!   sea and planet (the observed surface diffusivities vary from a few
//!   hundred to about 10⁴ m²/s with the eddies' energy), Laplacian and
//!   horizontal, not along isopycnals, and independent of the winds that
//!   drive the eddies, so that on the small water worlds of thin air, whose
//!   air carries almost no heat, it carries most of the heat polewards and
//!   moves their sea surface by 19–26 K RMS (the contrast of their zonal
//!   mean from 128–136 K to 57–76 K; above), where weaker winds would make
//!   weaker eddies. On 1,000 cells it does not widen the fronts of the hot
//!   water worlds of 10 bar (above). On Earth's calibration world it widens
//!   and warms the one-cell cold bands of coastal upwelling (by up to 5.9 K)
//!   and makes the equatorial cold band about 1 K shallower, within the
//!   calibration's bounds.
//! - The upwelled heat is returned evenly over the ocean, not where the
//!   water sinks; `κ` is provisional. This return, not the Ekman transport
//!   across the tropics, carries the overturning's tropical heat transport
//!   (ticket M4-50: the Climate stage's coupled loop on the Earth-parameter
//!   worlds of other seeds, its scratch probe's split of the implied
//!   transport). The deep ocean gains 4.9 to 9.0 PW on the worlds of 10,000
//!   and 40,000 cells, its water rising at 16–20 °C and sinking at
//!   21–27 °C, mostly within 5° of the equator, where a line of upwelling on
//!   the equator is flanked by sinking at 2–5°; returned by area it carries
//!   1.8 to 3.9 PW across 10° N and S, 1.3 to 1.9 times the whole transport,
//!   while the advection across the latitude and the vertical exchange
//!   poleward of it carry −0.6 to −1.3 PW. The Ekman volume across 10–20° is
//!   2 to 15 Sv, under the circulation's weak trades (−1.3 to −3.0 m/s over
//!   the ocean at 10–20°; [`super::circulation`], "Limitations"). Returned
//!   where the water rises, the deep ocean's heat leaves the world of seed 1
//!   on 10,000 cells 0.02–0.06 PW at 10–20° N and no cold tongue (its large
//!   ocean's equator at 32.7 °C, warmer than its 5–10° N and S); returned
//!   where it sinks, 0.31–0.53 PW and 29.4 °C. So the transport follows the
//!   volume upwelled near the equator, and with it the ocean's share of the
//!   band within 5° of the equator, `f_eq` (the upwelling's correlation
//!   with it 0.81 and 0.91 on 10,000 and 40,000 cells): the 41 worlds of
//!   seeds 1 to 32 on 10,000 cells and 1 to 9 on 40,000 carry 0.91 to
//!   2.86 PW at 10°, 15° and 20° N and S (their hemispheres' means
//!   1.79 ± 0.36 PW, about 0.18 + 2.22 `f_eq` PW, 1.9 PW at Earth's `f_eq`
//!   of about three quarters; observed about 1.5–2 PW at 10–20° N), with
//!   106 to 275 Sv rising within 5° of the equator (K. Wyrtki 1981, "An
//!   estimate of equatorial upwelling in the Pacific", J. Phys. Oceanogr.
//!   11, 1205–1214: about 50 Sv in the central and eastern Pacific), and
//!   their large oceans' equators lie at 21.0 to 30.7 °C, 1.5 to 5.8 K
//!   below their 5–10° N and S (ticket M4-48's 13 °C was before the
//!   easterly and the thermocline). The calibration world, whose equatorial
//!   ocean is the narrowest of its scan with that of seed 2 (`f_eq` 0.60),
//!   carries the least of the 40,000-cell worlds northwards in the mean of
//!   10–20° N (1.26–1.35 PW; seed 2, with the same `f_eq`, 1.69–1.82 PW, so
//!   the narrow equatorial ocean is only part of it); the worlds of seeds 1
//!   to 3 on 160,000 cells carry 1.34 to 2.71 PW, their large oceans'
//!   equators at 20.1 to 24.5 °C, and the world of seed 1 on the default
//!   650,000 cells 2.00 to 2.32 PW (`f_eq` 0.63, 258 Sv rising within 5°;
//!   another geography than the 160,000-cell world of seed 1, `f_eq` 0.71,
//!   351 Sv), its large ocean's equator at 19.6 °C. Finer grids resolve the
//!   frictional layer of `r_E` and upwell more, their equators colder: the
//!   160,000-cell world of seed 1 carries 7 % and 18 % more than itself
//!   resampled onto 40,000 and 10,000 cells (its upwelling within 5° 12 %
//!   and 46 % more, its equator 0.5 and 1.9 K colder). A smaller `κ`
//!   (0.2), a larger `r_E` ((1 day)⁻¹) or a warmer thermocline water
//!   (`λ` = 0.75) lowers every world together, the spread staying (the
//!   worlds of seeds 1 and 14 on 10,000 cells, 1.10–1.16 and 2.25–2.62 PW
//!   northwards, then 0.73–1.01 and 1.83–2.22 PW). Carrying
//!   the transport by the Ekman transport needs trades as strong as
//!   observed and the deep ocean's heat returned where it physically goes
//!   (follow-up M4-55, after the calibration on Earth's topography of
//!   ticket M4-08).
//! - The currents are annual and do not feel the sea ice: the wind drives
//!   them under the ice as over open water, and the ice does not move.
//!   The ice has no thickness (`super::energy_balance`, "Limitations").
//! - With the thermocline (above, "The thermocline"; the Climate stage's
//!   since ticket M4-52): the equatorial balance is linear, so under strong
//!   stresses on a small or fast ocean its depth leaves the ocean, which
//!   the bounds of ticket M4-53 stop at the surface and at the base of the
//!   wind-driven layer: in the review of ticket M4-41, on seven extreme
//!   planets of the v1 range (1,000 cells, seed 1), from −216 m to +362 m
//!   on a planet under 2,500 W/m² with 10 bar and down to −26 m on the
//!   smallest (`g` = 1.3 m/s², 8-hour days, `c` = 0.63 m/s); in the scan of
//!   ticket M4-53 (the 135 planets of the bounds tests at seeds 1 to 3,
//!   1,000 cells, the last year's thermocline of each loop) from −2,001 m to
//!   +1,796 m before the bounds (corners 112 at seeds 2 and 1: 1,500 km,
//!   8-hour days, a 90-day year, 2,500 W/m², the most water, 10 bar), 41 of
//!   the 381 planets with an equatorial ocean above the surface somewhere,
//!   and from 0 to 1,000 m with them (the linear depth −1,523 to +2,479 m;
//!   Earth's world of seed 3 on those cells at the surface on 2 cells, its
//!   linear depth −7.9 m). Where the mixed layer was colder than `T_ref,i`
//!   the upwelled water warmed it, which a stably stratified column would
//!   not hold: in that scan on 169 of the 405 planets, the thermocline's
//!   water on 104 (up to 2.5 × 10¹⁵ W against 3.2 × 10¹⁵ W of cooling) and
//!   the deep water in the long winters of a 10-year orbit (42–43 % of the
//!   upwelled volume on corners 124 and 126), off the box more than the
//!   whole upwelling cooled on 135 of the 864, on the calibration world
//!   2.3 TW against 2.65 PW. The stable column of ticket M4-58 (above, "The
//!   stable column") removes it; with it, on 10,000 cells, 4 of the 18 loops
//!   of the hot water worlds of 10 bar and 8-hour days (corners 112–114 at
//!   seeds 1 to 6), which the lateral mixing had settled, are not periodic
//!   after 100 years (corner 113 at seed 5, corner 114 at seeds 1, 4 and 6;
//!   0.02 to 2.5 K in their last year; at seeds 7 to 12 5 of 18, without the
//!   law 1), accepted by the owner (ticket M4-59): their thermocline's water
//!   lies above their coupled equator, whose upwelling the law takes out of
//!   the exchange, and their equator against the extratropics becomes a
//!   weakly damped mode with several periodic states, along which the loops
//!   wander for 100 years or more (above, "The stable column"); the last
//!   year of the four at seeds 1 to 6 lies 0.001–1.6 K RMS from the
//!   periodic state each reaches when run on. The thermocline is one
//!   reduced-gravity layer in a band of the Rossby radius: no off-equatorial
//!   Sverdrup depth, no seasonal adjustment (the annual stress), no Kelvin or
//!   Rossby waves, and `T_th` one temperature for the planet.
//!
//! Everything runs sequentially over the cells in index order with IEEE
//! arithmetic; the thermocline's exponentials (above, "The thermocline")
//! come from [`kuniumi_math::det`], and no other transcendental function is
//! needed; there is no randomness.

use std::borrow::Cow;
use std::sync::OnceLock;

use kuniumi_math::det;
use kuniumi_math::units::ZERO_CELSIUS_K;
use kuniumi_sphere::{SphereGrid, coords};
use kuniumi_world::PlanetParams;

use super::circulation::Circulation;
use super::energy_balance::{
    self, BALANCE_SOLVER_TOLERANCE, ENTHALPY_ITERATIONS, EnergyBalance, EnergyBalanceParams,
    FrozenSeas, FrozenSeasons, FrozenStep, MAX_YEARS, PERIODIC_TOLERANCE_K, PartialYearsHistory,
    Piece, Seasons, Temperature, WARM_START_ITERATIONS, balance_step, largest_difference_k,
    run_partial_years,
};
use super::insolation::{MONTHS, monthly_insolation, monthly_zenith_cosine};
use super::ocean::{OceanCurrents, OceanParams, WindStress, monthly_wind_stress};
use crate::multigrid::{self, Multigrid};
use crate::operators::Solve;
use crate::sparse::SparseMatrix;
use overturning::Overturning;
use two_layer::TwoLayer;

/// The relative residual at which the solve of a sub-step stops
/// ([`crate::multigrid::bicgstab`]): 10⁻¹⁰, as the energy balance's.
pub const SOLVER_TOLERANCE: f64 = 1e-10;

/// The iterations after which a solve stops whether or not it has reached
/// its tolerance: 20,000 (a sub-step of the Earth-parameter world takes
/// about 100 on 40,000 cells); a solve that has not converged is solved
/// again within as many by each fallback (module documentation, "Time
/// stepping"; ticket M4-42).
pub const SOLVER_MAX_ITERATIONS: u32 = 20_000;

/// The relative residual of the solves of the return's vectors
/// `z = A⁻¹ s` (module documentation, "Time stepping"): 10⁻¹².
const RETURN_TOLERANCE: f64 = 1e-12;

/// The parameters of the sea surface, SI (module documentation for the
/// sources): the same for every planet.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SeaSurfaceParams {
    /// `κ`, the fraction of the way from the sea-surface temperature to
    /// `T_fz` by which upwelled water is colder (dimensionless, 0 to 1);
    /// 0.3, provisional.
    pub upwelling_contrast: f64,
    /// `r_E`, the Rayleigh friction of the surface layer's Ekman transport
    /// (1/s); 1/(2 days).
    pub ekman_friction_rate_per_s: f64,
    /// `T_fz`, the freezing point of sea water (K); 271.35 K (−1.8 °C).
    pub freezing_temperature_k: f64,
    /// `ρ_w c_w`, the heat capacity of a cubic metre of sea water
    /// (J m⁻³ K⁻¹); 1025 × 3990, the energy balance's sea water.
    pub volumetric_heat_capacity_j_m3_k: f64,
    /// `γ`, the air–sea heat flux per kelvin between the surface of an
    /// ocean cell and the air above it (W m⁻² K⁻¹; module documentation,
    /// "The mixed layer"; ticket M4-12): positive, or `f64::INFINITY` for
    /// the single layer of tickets M4-05 to M4-34, one temperature per
    /// cell ([`single_layer`](Self::single_layer)).
    /// [`AIR_SEA_COUPLING_W_M2_K`](Self::AIR_SEA_COUPLING_W_M2_K) = 27.4 in
    /// [`earth`](Self::earth), the Climate stage's, since ticket M4-61 (23.4
    /// since ticket M4-37).
    pub air_sea_coupling_w_m2_k: f64,
    /// Whether the surface layer carries the Ekman overturning of ticket
    /// M4-36 (module documentation, "The Ekman overturning"): its Ekman
    /// transport through the cells' edges with the currents, upwelling
    /// where it diverges and subduction where it converges
    /// ([`SeaSurfaceModel::with_overturning`]); otherwise the coastal
    /// upwelling of ticket M4-05 ([`SeaSurfaceModel::new`]). True in
    /// [`earth`](Self::earth), the Climate stage's since ticket M4-49 (after
    /// tickets M4-42, M4-44, M4-45 and M4-48 made it settle); false in
    /// [`single_layer`](Self::single_layer).
    pub ekman_overturning: bool,
    /// `s`, the least half-width of the equatorial frictional layer of the
    /// Ekman overturning's transport in mean spacings of the grid's cells
    /// (dimensionless, at least 0; module documentation, "The Ekman
    /// overturning", "The friction of the grid"; ticket M4-45):
    /// [`EKMAN_LAYER_SPACINGS`](Self::EKMAN_LAYER_SPACINGS) = 1 in
    /// [`earth`](Self::earth); 0 keeps `r_E` on every grid. The coastal
    /// upwelling of ticket M4-05 keeps `r_E` whatever it is.
    pub ekman_layer_spacings: f64,
    /// Whether the Ekman overturning's upwelled water rises from an
    /// equatorial thermocline that follows the zonal stress along the
    /// equator (module documentation, "The thermocline"; ticket M4-41;
    /// [`SeaSurfaceModel::with_thermocline`]); it needs
    /// `ekman_overturning`. True in [`earth`](Self::earth), the Climate
    /// stage's since ticket M4-52; false in
    /// [`single_layer`](Self::single_layer).
    pub thermocline: bool,
    /// `H`, the mean depth of the equatorial thermocline (m; "The
    /// thermocline"):
    /// [`THERMOCLINE_DEPTH_M`](Self::THERMOCLINE_DEPTH_M) = 100.
    pub thermocline_depth_m: f64,
    /// `ε = g′ / g`, the reduced gravity of the thermocline over the
    /// planet's gravity, the density step across it over the water's
    /// density (dimensionless; "The thermocline"):
    /// [`THERMOCLINE_STRATIFICATION`](Self::THERMOCLINE_STRATIFICATION),
    /// Earth's `g′` = 0.03 m/s², provisional.
    pub thermocline_stratification: f64,
    /// `z₀`, the depth from which the upwelled water rises (m; "The
    /// thermocline"):
    /// [`THERMOCLINE_ENTRAINMENT_DEPTH_M`](Self::THERMOCLINE_ENTRAINMENT_DEPTH_M)
    /// = 75.
    pub thermocline_entrainment_depth_m: f64,
    /// `h*`, the sharpness of the thermocline (m; "The thermocline"):
    /// [`THERMOCLINE_SHARPNESS_M`](Self::THERMOCLINE_SHARPNESS_M) = 62.
    pub thermocline_sharpness_m: f64,
    /// `λ`, the fraction of the way from the deep water `T_d` to the
    /// warmest water `T_w` at which the thermocline's water lies
    /// (dimensionless, 0 to 1; "The thermocline"):
    /// [`THERMOCLINE_WATER_FRACTION`](Self::THERMOCLINE_WATER_FRACTION),
    /// provisional.
    pub thermocline_water_fraction: f64,
    /// `K_h`, the lateral diffusivity of the mixed layer, the mixing of its
    /// mesoscale eddies down the gradients of the sea surface (m²/s, finite
    /// and at least 0; module documentation, "The lateral mixing"; ticket
    /// M4-54), the same on every grid:
    /// [`LATERAL_MIXING_M2_S`](Self::LATERAL_MIXING_M2_S) = 3,000 in
    /// [`earth`](Self::earth), the Climate stage's; 0, none, in
    /// [`single_layer`](Self::single_layer).
    pub lateral_mixing_m2_s: f64,
    /// Whether the water that the Ekman overturning brings up is never
    /// warmer than the mixed layer it rises into, as a stably stratified
    /// column would hold (module documentation, "The stable column"; ticket
    /// M4-58): each upwelling cell's water rises from `min(T_ref,i, θ_i)`
    /// instead of `T_ref,i` (the deep water's `T_d`, or the thermocline's
    /// `T_ref,i`). True in [`earth`](Self::earth), the Climate stage's since
    /// ticket M4-58; false in [`single_layer`](Self::single_layer). Without
    /// the overturning it changes nothing: the coastal upwelling's water,
    /// `θ − κ (θ − T_fz)`, is never warmer than the mixed layer.
    pub stable_column: bool,
    /// `k_i`, the thermal conductivity of the sea ice whose thickness the
    /// winters build and the summers melt (W m⁻¹ K⁻¹, finite and at least
    /// 0; module documentation, "The ice's thickness"; ticket M4-70): 0
    /// gives the sea ice of tickets M4-11 and M4-28, a fixed latent heat
    /// and no thickness; positive gives each ocean cell of the two layers
    /// an ice node, and needs the mixed layer and, from the energy
    /// balance's parameters, a positive latent heat of the sea's ice and an
    /// ocean heat capacity above the land's (which
    /// `is_valid` cannot see; the model checks them).
    /// [`SEA_ICE_CONDUCTIVITY_W_M_K`](Self::SEA_ICE_CONDUCTIVITY_W_M_K) = 2
    /// is the value of Wagner & Eisenman (2015); 0 in
    /// [`earth`](Self::earth), the Climate stage's, until ticket M4-72, and
    /// in [`single_layer`](Self::single_layer).
    pub sea_ice_conductivity_w_m_k: f64,
    /// `h_max`, the thickness at which the sea ice of
    /// [`sea_ice_conductivity_w_m_k`](Self::sea_ice_conductivity_w_m_k)
    /// stops thickening (m, positive and not NaN; infinite for no cap;
    /// module documentation, "The ice's thickness", "The cap"; ticket
    /// M4-71): the conduction through the ice under it is at most what
    /// freezes the ice up to `h_max` within a sub-step, none through ice at
    /// it. With the thickness it must exceed the ramp's ice,
    /// `L_ice / (ρ_i L_f)` (1.24 m for Earth), which `is_valid` cannot see
    /// (the model checks it).
    /// [`SEA_ICE_MAX_THICKNESS_M`](Self::SEA_ICE_MAX_THICKNESS_M) = 5 in
    /// [`earth`](Self::earth) and [`single_layer`](Self::single_layer),
    /// unused while the conductivity is 0.
    pub sea_ice_max_thickness_m: f64,
}

impl SeaSurfaceParams {
    /// `κ` (module documentation, "The model"): provisional.
    pub const UPWELLING_CONTRAST: f64 = 0.3;

    /// `k_i` (W m⁻¹ K⁻¹; module documentation, "The ice's thickness"): 2,
    /// the thermal conductivity of pure ice of T. J. W. Wagner & I. Eisenman
    /// (2015, "How climate model complexity influences sea ice stability",
    /// J. Climate 28, 3998–4014, Table 1: "sea ice thermal conductivity",
    /// 2 W m⁻¹ K⁻¹), not tuned (the owner's choice in ticket M4-70).
    pub const SEA_ICE_CONDUCTIVITY_W_M_K: f64 = 2.0;

    /// `h_max` (m; module documentation, "The ice's thickness", "The cap"):
    /// 5, the owner's choice in ticket M4-71, a bound of the model without a
    /// published source, so that a sea under perennial ice without a summer
    /// reaches a periodic state (without it the conduction thickens its ice
    /// every winter without end). It lies above Earth's perennial ice (3.1–
    /// 3.4 m at the North Pole in the model of Wagner & Eisenman 2015; 2.8 m
    /// and at most 3.1 m on Earth's relief in ticket M4-70's measurement),
    /// and the conduction it leaves out, `k_i / h` of the ice where its limit
    /// starts to bind, is on Earth `k_i / h_max` = 0.4 W m⁻² K⁻¹, 1.4 % of
    /// the surface's `B + γ` (up to about 0.6 W m⁻² K⁻¹ on the longest
    /// orbits, whose long sub-steps bind it from 3–4 m). Of the caps
    /// measured in ticket M4-71 (5, 10 and 20 m, continuous), the one with
    /// which the most coupled loops of the bounds tests' planets settle.
    pub const SEA_ICE_MAX_THICKNESS_M: f64 = 5.0;

    /// `ρ_i`, the density of sea ice (kg/m³): 917, that of pure ice, behind
    /// the energy balance's
    /// [`EnergyBalanceParams::SEA_ICE_LATENT_HEAT_J_M2`] (1.24 m of ice).
    pub const SEA_ICE_DENSITY_KG_M3: f64 = 917.0;

    /// `L_f`, the latent heat of fusion of ice (J/kg): 3.34 × 10⁵, behind
    /// [`EnergyBalanceParams::SEA_ICE_LATENT_HEAT_J_M2`].
    pub const ICE_LATENT_HEAT_J_KG: f64 = 3.34e5;

    /// `ρ_i L_f`, the latent heat of a cubic metre of sea ice (J/m³;
    /// module documentation, "The ice's thickness"): 917 × 3.34 × 10⁵ =
    /// 3.063 × 10⁸, Wagner & Eisenman's (2015, Table 1) "sea ice latent heat
    /// of fusion" of 9.5 W yr m⁻³ (3.0 × 10⁸ J/m³) for pure ice, with the
    /// density and the latent heat behind `L_ice`, so that `L_ice` is the
    /// latent heat of 1.237 m of this ice.
    pub const SEA_ICE_VOLUMETRIC_LATENT_HEAT_J_M3: f64 =
        Self::SEA_ICE_DENSITY_KG_M3 * Self::ICE_LATENT_HEAT_J_KG;

    /// `s` (module documentation, "The friction of the grid"): 1, the
    /// smallest of the widths measured in ticket M4-45 with which every
    /// planet of the bounds tests settles at seeds 1 to 3 (the owner's
    /// choice), Earth's transport unchanged from 7,977 cells.
    pub const EKMAN_LAYER_SPACINGS: f64 = 1.0;

    /// `r_E` (1/s): (2 days)⁻¹, Zebiak & Cane (1987).
    pub const EKMAN_FRICTION_RATE_PER_S: f64 = 1.0 / 172_800.0;

    /// `H` (m; module documentation, "The thermocline"): 100 m, the
    /// reference depth of the eastern equatorial thermocline of A.
    /// Timmermann, F.-F. Jin & J. Abshagen (2003, "A nonlinear theory for El
    /// Niño bursting", J. Atmos. Sci. 60, 152–165, Table 1), at which
    /// `κ(h)` is `κ`.
    pub const THERMOCLINE_DEPTH_M: f64 = 100.0;

    /// `ε` (module documentation, "The thermocline"): Earth's reduced gravity
    /// `g′` = 0.03 m/s² over its gravity 9.806 65 m/s², a density step of
    /// about 3 kg/m³ across the thermocline, so that `c = √(g′ H)` =
    /// 1.73 m/s (provisional; the owner's choice in ticket M4-41: the first
    /// baroclinic mode of the equatorial Pacific, about 2.4–2.9 m/s, tilts
    /// the thermocline less).
    pub const THERMOCLINE_STRATIFICATION: f64 = 0.03 / 9.806_65;

    /// `z₀` (m; module documentation, "The thermocline"): 75 m,
    /// Timmermann, Jin & Abshagen (2003), Table 1.
    pub const THERMOCLINE_ENTRAINMENT_DEPTH_M: f64 = 75.0;

    /// `h*` (m; module documentation, "The thermocline"): 62 m,
    /// Timmermann, Jin & Abshagen (2003), Table 1.
    pub const THERMOCLINE_SHARPNESS_M: f64 = 62.0;

    /// `λ` (module documentation, "The thermocline"): 0.625, fitted so
    /// that the thermocline's water is at 20 °C (20.003 °C), Earth's 20 °C
    /// isotherm, the conventional middle of the tropical thermocline, on
    /// the Earth-parameter world of seed 1 on 40,000 cells, whose energy
    /// balance's warmest annual-mean sea is at 306.234 K (33.08 °C; ticket
    /// M4-41, the owner's choice; provisional, with `κ`, for ticket M4-08).
    /// Timmermann, Jin & Abshagen's 16 °C under a surfaced thermocline
    /// between `T_fz` and their 29.5 °C would give 0.57.
    pub const THERMOCLINE_WATER_FRACTION: f64 = 0.625;

    /// `K_h` (m²/s; module documentation, "The lateral mixing"): 3,000, of
    /// the observed eddy diffusivities of the surface ocean, of the order of
    /// 10³ m²/s and up to about 10⁴ in the boundary currents (R. P.
    /// Abernathey & J. Marshall 2013; V. Zhurbas & I. S. Oh 2004), the
    /// smallest of the values measured in ticket M4-54 (1,000, 2,000 and
    /// 3,000 m²/s) with which every coupled loop of the hot water worlds of
    /// the bounds tests settles on 10,000 cells at seeds 1 to 3 (the owner's
    /// choice; provisional).
    pub const LATERAL_MIXING_M2_S: f64 = 3_000.0;

    /// `T_fz` (K): −1.8 °C, the conventional freezing point of sea water in
    /// climate models: by the formula of N. P. Fofonoff & R. C. Millard
    /// (1983, "Algorithms for computation of fundamental properties of
    /// seawater", UNESCO Technical Papers in Marine Science 44, after
    /// F. J. Millero 1978), `−0.0575 S + 1.710523 × 10⁻³ S^1.5
    /// − 2.154996 × 10⁻⁴ S²` °C at the surface, that of a salinity of about
    /// 33, the fresher surface water of the polar seas where sea water
    /// freezes (−1.92 °C at the mean ocean's 35). The energy balance's
    /// [`EnergyBalanceParams::SEA_WATER_FREEZING_TEMPERATURE_K`], below
    /// which the sea is under full ice (ticket M4-28).
    pub const FREEZING_TEMPERATURE_K: f64 = EnergyBalanceParams::SEA_WATER_FREEZING_TEMPERATURE_K;

    /// Earth's `A` (W/m²) for the energy balance with currents: 209.0,
    /// tuned on Earth's relief within the published fits of the outgoing
    /// longwave radiation, 202 W/m² (M. I. Budyko 1969) to 212 W/m² (R. D.
    /// Cess 1976; North & Coakley's 203.3), so that the climate's zonal
    /// means broadly match the observed (module documentation,
    /// "Calibration"; with the ice sheets' emission at their reported
    /// surface in ticket M4-69, whose warmer columns warmed the planet:
    /// 208.75 scores nearly the same on 40,000 cells but leaves two hot water
    /// worlds of the bounds tests unsettled, corners 112 and 114 at seed 1,
    /// which 209.0 settles; 208.25 with the ice sheets in ticket M4-62,
    /// whose brighter snow cooled the planet: the search's 208.5 scored the
    /// same on 40,000 cells but left corner 112 at seed 3 and corner 114 at
    /// seed 2 unsettled; 209.5 in ticket M4-60,
    /// the default since ticket M4-61; 203.2
    /// fitted with the equatorial easterly and the thermocline on the
    /// Earth-parameter world, ticket M4-52; 203.0 with the Ekman overturning
    /// alone, ticket M4-40, taken by the Climate stage in ticket M4-49; 203.4
    /// with the mixed layer and the coastal upwelling, ticket M4-37; 203.0
    /// with the single layer, fitted with the sea's ramp from its freezing
    /// point and the winter inversion of ticket M4-28, 204.1 with the sea
    /// ice of ticket M4-11 before them, 202.8 with the zenith angle law of
    /// the albedo before that, 202.6 with the `P₂` form); the energy balance
    /// alone has 202.8.
    pub const EARTH_OLR_AT_FREEZING_W_M2: f64 = 209.0;

    /// Earth's `D` (W m⁻² K⁻¹) for the energy balance with currents: 0.475,
    /// tuned on Earth's relief within 0.38–0.65, the range of the
    /// energy-balance models (G. R. North et al. 1981; D. M. Williams &
    /// J. F. Kasting 1997), which the coupled state's own fits 0.400–0.561
    /// lie within (module documentation, "Calibration"; ticket M4-60, the
    /// default since ticket M4-61; 0.455 fitted with the equatorial easterly
    /// and the thermocline on the Earth-parameter world, whose warmer
    /// equator's ocean carries less of the heat that `D` stood for, ticket
    /// M4-52; 0.400 with the Ekman overturning alone, ticket M4-40, taken by
    /// the Climate stage in ticket M4-49; 0.561 with the mixed layer and the
    /// coastal upwelling, ticket M4-37; 0.549 with the single layer of ticket
    /// M4-28, 0.486 with the sea ice of ticket M4-11 before it, 0.502 with
    /// the zenith angle law before that, 0.508 with the `P₂` form); the
    /// energy balance alone has 0.612.
    pub const EARTH_DIFFUSION_W_M2_K: f64 = 0.475;

    /// `α_ocean` of the energy balance with currents: 0.283, tuned on
    /// Earth's relief within 0.22–0.30, the top-of-atmosphere albedo of the
    /// ice-free ocean with its clouds (ERBE; E. F. Harrison et al. 1990,
    /// "Seasonal variation of cloud radiative forcing derived from the Earth
    /// Radiation Budget Experiment", J. Geophys. Res. 95, 18687–18703)
    /// (module documentation, "Calibration"; ticket M4-60, the default since
    /// ticket M4-61; the energy balance alone's
    /// [`EnergyBalanceParams::OCEAN_ALBEDO`], 0.263, before).
    pub const EARTH_OCEAN_ALBEDO: f64 = 0.283;

    /// `α_land` of the energy balance with currents: 0.28, tuned on Earth's
    /// relief within 0.25 (forests) to 0.40 (deserts), the top-of-atmosphere
    /// albedo of snow-free land with its clouds (ERBE; Harrison et al. 1990)
    /// (module documentation, "Calibration"; ticket M4-60, the default since
    /// ticket M4-61; the energy balance alone's
    /// [`EnergyBalanceParams::LAND_ALBEDO`], 0.363, before).
    pub const EARTH_LAND_ALBEDO: f64 = 0.28;

    /// `α_ice` of the energy balance with currents: 0.55, tuned on Earth's
    /// relief within 0.50–0.65, a range without a published source approved
    /// by the owner with ticket M4-60's plan around North et al.'s (1981)
    /// 0.62 and the model's 0.6 (module documentation, "Calibration"; ticket
    /// M4-60, the default since ticket M4-61; the energy balance alone's
    /// [`EnergyBalanceParams::ICE_ALBEDO`], 0.6, before).
    pub const EARTH_ICE_ALBEDO: f64 = 0.55;

    /// `g` of the energy balance with currents, the share of the eddy
    /// transport that a surface under snow or ice in the dark takes: 0.7,
    /// tuned on Earth's relief within 0.3–1, a range without a published
    /// value approved by the owner with ticket M4-60's plan (module
    /// documentation, "Calibration"; ticket M4-60, the default since ticket
    /// M4-61; the energy balance alone's
    /// [`EnergyBalanceParams::INVERSION_TRANSPORT_FACTOR`], 0.5, fitted in
    /// ticket M4-28 to the drifting stations of the central Arctic Ocean,
    /// before).
    pub const EARTH_INVERSION_TRANSPORT_FACTOR: f64 = 0.7;

    /// `α_sheet` of the energy balance with currents, the albedo under snow
    /// of an ice sheet (land under snow the whole year;
    /// [`super::energy_balance`], "Ice sheets"; ticket M4-62): 0.72, tuned
    /// on Earth's relief with `A` and `k` within 0.65–0.75, a range approved
    /// by the owner with ticket M4-62's plan around the top-of-atmosphere
    /// albedos of about 0.64–0.72 over the East Antarctic plateau at solar
    /// zenith angles of 55–85° (modelled and from CERES; A. Radkevich &
    /// S. Kato, NASA Technical Reports Server 20160007460), the plateau's
    /// surface of dry snow under a thin, dry and mostly clear atmosphere,
    /// against the 0.55 of `α_ice`, the zonal snow and sea ice (module
    /// documentation, "Calibration"); `α_ice` before.
    pub const EARTH_ICE_SHEET_ALBEDO: f64 = 0.72;

    /// `k` (K/m) of the energy balance with currents, the strength of an
    /// ice sheet's surface inversion in the dark per metre of its height
    /// ([`super::energy_balance`], "Ice sheets"): 6.5 K/km, tuned on
    /// Earth's relief with `A` within 0–7.5 K/km, a range approved by the
    /// owner with ticket M4-62's plan, after the ice sheets came to emit at
    /// their reported surface (ticket M4-69; 4.5 K/km, tuned with `A` and
    /// `α_sheet`, in ticket M4-62): over the
    /// Antarctic ice sheet the winter inversion generally exceeds 20 K on
    /// the plateau and weakens towards the coast (J. Phillpot & J. W.
    /// Zillman 1970, "The surface temperature inversion over the Antarctic
    /// continent", J. Geophys. Res. 75, 4161–4169), above 25 K in the
    /// interior (W. M. Connolley 1996, "The Antarctic temperature
    /// inversion", Int. J. Climatol. 16, 1333–1342), about 7.5 K/km over the
    /// 3.3 km of the plateau (module documentation, "Calibration"); none
    /// before.
    pub const EARTH_ICE_SHEET_INVERSION_K_M: f64 = 6.5e-3;

    /// `γ` (W m⁻² K⁻¹) of the two layers (module documentation, "The mixed
    /// layer"): 27.4, tuned on Earth's relief within 15–35 W m⁻² K⁻¹, a
    /// range without a published source approved by the owner with ticket
    /// M4-60's plan (module documentation, "Calibration"; ticket M4-60, the
    /// default since ticket M4-61), around 23.4, the value of tickets M4-37
    /// to M4-60: the coefficient of the ocean's equation `λ_so` of J. J.
    /// Barsugli & D. S. Battisti (1998, "The basic effects of
    /// atmosphere–ocean thermal coupling on midlatitude variability",
    /// J. Atmos. Sci. 55, 477–493, Table 1 and Appendix A), the linearised
    /// sensible and latent heat flux `λ` = 20 W m⁻² K⁻¹ per kelvin of
    /// air–sea difference, "a representative midlatitude value", and the
    /// longwave exchange `4 ε_a σ T̄_a³` with `ε_a` = 0.76 and `T̄_a` = 270 K.
    pub const AIR_SEA_COUPLING_W_M2_K: f64 = 27.4;

    /// The parameters (the same for every planet), with the mixed layer
    /// under the air, `γ` =
    /// [`AIR_SEA_COUPLING_W_M2_K`](Self::AIR_SEA_COUPLING_W_M2_K), the
    /// Ekman overturning of ticket M4-36 with its friction of the grid, the
    /// equatorial thermocline of ticket M4-41 and the lateral mixing of
    /// ticket M4-54: the sea surface of the
    /// Climate stage (module documentation, "The mixed layer", "The Ekman
    /// overturning", "The thermocline" and "The lateral mixing"; the mixed
    /// layer since ticket M4-37, the single layer before it; the overturning
    /// since ticket M4-49, the coastal upwelling of ticket M4-05 before it,
    /// which `ekman_overturning: false` with `thermocline: false` gives; the
    /// thermocline since ticket M4-52, which `thermocline: false` leaves
    /// out; the mixing since ticket M4-54, which `lateral_mixing_m2_s: 0.0`
    /// leaves out), without the ice's thickness of ticket M4-70
    /// (`sea_ice_conductivity_w_m_k` 0) until ticket M4-72.
    pub fn earth() -> Self {
        Self {
            upwelling_contrast: Self::UPWELLING_CONTRAST,
            ekman_friction_rate_per_s: Self::EKMAN_FRICTION_RATE_PER_S,
            freezing_temperature_k: Self::FREEZING_TEMPERATURE_K,
            volumetric_heat_capacity_j_m3_k: EnergyBalanceParams::SEAWATER_DENSITY_KG_M3
                * EnergyBalanceParams::SEAWATER_SPECIFIC_HEAT_J_KG_K,
            air_sea_coupling_w_m2_k: Self::AIR_SEA_COUPLING_W_M2_K,
            ekman_overturning: true,
            ekman_layer_spacings: Self::EKMAN_LAYER_SPACINGS,
            thermocline: true,
            thermocline_depth_m: Self::THERMOCLINE_DEPTH_M,
            thermocline_stratification: Self::THERMOCLINE_STRATIFICATION,
            thermocline_entrainment_depth_m: Self::THERMOCLINE_ENTRAINMENT_DEPTH_M,
            thermocline_sharpness_m: Self::THERMOCLINE_SHARPNESS_M,
            thermocline_water_fraction: Self::THERMOCLINE_WATER_FRACTION,
            lateral_mixing_m2_s: Self::LATERAL_MIXING_M2_S,
            stable_column: true,
            sea_ice_conductivity_w_m_k: 0.0,
            sea_ice_max_thickness_m: Self::SEA_ICE_MAX_THICKNESS_M,
        }
    }

    /// [`earth`](Self::earth) with the single layer of tickets M4-05 to
    /// M4-34, one temperature per cell, and its coastal upwelling (ticket
    /// M4-05): the limit `γ = ∞` of the mixed layer (module documentation,
    /// "The mixed layer") without the Ekman overturning, and so without the
    /// thermocline, and without the lateral mixing of ticket M4-54, for
    /// tests and comparisons. It takes the same
    /// [`energy_balance`](Self::energy_balance), whose `A`, `D⊕`, albedos
    /// and `g` are tuned with the mixed layer, the overturning and the
    /// thermocline (tickets M4-60 and M4-61; `A` and `D⊕` fitted with them
    /// in tickets M4-37, M4-49 and M4-52 before).
    pub fn single_layer() -> Self {
        Self {
            air_sea_coupling_w_m2_k: f64::INFINITY,
            ekman_overturning: false,
            thermocline: false,
            lateral_mixing_m2_s: 0.0,
            stable_column: false,
            ..Self::earth()
        }
    }

    /// Whether the sea surface has a mixed layer under the air, two
    /// temperatures per ocean cell (a finite `γ`).
    pub fn has_mixed_layer(&self) -> bool {
        self.air_sea_coupling_w_m2_k.is_finite()
    }

    /// The energy balance's parameters of the planet `params` (valid) for
    /// the model with currents, the coupled state's of the Climate stage:
    /// [`EnergyBalanceParams::for_planet`] with Earth's `A` and `D⊕`
    /// replaced by
    /// [`EARTH_OLR_AT_FREEZING_W_M2`](Self::EARTH_OLR_AT_FREEZING_W_M2) and
    /// [`EARTH_DIFFUSION_W_M2_K`](Self::EARTH_DIFFUSION_W_M2_K), `D` scaled
    /// with the pressure and the rotation as there, and the albedos of the
    /// ocean, the land and snow and ice and the winter inversion's share
    /// by [`EARTH_OCEAN_ALBEDO`](Self::EARTH_OCEAN_ALBEDO),
    /// [`EARTH_LAND_ALBEDO`](Self::EARTH_LAND_ALBEDO),
    /// [`EARTH_ICE_ALBEDO`](Self::EARTH_ICE_ALBEDO) and
    /// [`EARTH_INVERSION_TRANSPORT_FACTOR`](Self::EARTH_INVERSION_TRANSPORT_FACTOR),
    /// the same for every planet (tuned on Earth's relief, ticket M4-60; the
    /// defaults since ticket M4-61, the energy balance alone's albedos and
    /// `g` before), and its ice sheets' albedo and inversion by
    /// [`EARTH_ICE_SHEET_ALBEDO`](Self::EARTH_ICE_SHEET_ALBEDO) and
    /// [`EARTH_ICE_SHEET_INVERSION_K_M`](Self::EARTH_ICE_SHEET_INVERSION_K_M)
    /// (tuned on Earth's relief with `A`, tickets M4-62 and M4-69; none
    /// before).
    pub fn energy_balance(params: &PlanetParams) -> EnergyBalanceParams {
        EnergyBalanceParams {
            ocean_albedo: Self::EARTH_OCEAN_ALBEDO,
            land_albedo: Self::EARTH_LAND_ALBEDO,
            ice_albedo: Self::EARTH_ICE_ALBEDO,
            inversion_transport_factor: Self::EARTH_INVERSION_TRANSPORT_FACTOR,
            ice_sheet_albedo: Self::EARTH_ICE_SHEET_ALBEDO,
            ice_sheet_inversion_k_m: Self::EARTH_ICE_SHEET_INVERSION_K_M,
            ..EnergyBalanceParams::for_planet_with(
                params,
                Self::EARTH_OLR_AT_FREEZING_W_M2,
                Self::EARTH_DIFFUSION_W_M2_K,
            )
        }
    }

    /// Whether `κ` is in `[0, 1]`, `γ` positive (infinite for the single
    /// layer), `s`, `K_h` and `k_i` finite and at least 0 (`k_i` 0 without
    /// the mixed layer), `h_max` positive (infinite for no cap) and the
    /// others finite and positive;
    /// with the thermocline, the Ekman overturning too, `H`, `ε` and `h*`
    /// finite and positive, `z₀` finite, `λ` in `[0, 1]` and the largest
    /// contrast `κ (1 + exp(2 (H − z₀)/h*))` at most 1 (module
    /// documentation, "The thermocline").
    pub(crate) fn is_valid(&self) -> bool {
        let positive = |x: f64| x > 0.0 && x.is_finite();
        let base = (0.0..=1.0).contains(&self.upwelling_contrast)
            && positive(self.ekman_friction_rate_per_s)
            && positive(self.freezing_temperature_k)
            && positive(self.volumetric_heat_capacity_j_m3_k)
            // Written so that NaN fails.
            && self.air_sea_coupling_w_m2_k > 0.0
            && self.ekman_layer_spacings >= 0.0
            && self.ekman_layer_spacings.is_finite()
            && self.lateral_mixing_m2_s >= 0.0
            && self.lateral_mixing_m2_s.is_finite()
            && self.sea_ice_conductivity_w_m_k >= 0.0
            && self.sea_ice_conductivity_w_m_k.is_finite()
            && (self.sea_ice_conductivity_w_m_k == 0.0 || self.has_mixed_layer())
            // Written so that NaN fails; infinite is no cap.
            && self.sea_ice_max_thickness_m > 0.0;
        if !self.thermocline {
            return base;
        }
        let shape = positive(self.thermocline_depth_m)
            && positive(self.thermocline_stratification)
            && positive(self.thermocline_sharpness_m)
            && self.thermocline_entrainment_depth_m.is_finite()
            && (0.0..=1.0).contains(&self.thermocline_water_fraction);
        // Written so that NaN fails.
        let largest = self.upwelling_contrast
            * (1.0
                + det::exp(
                    2.0 * (self.thermocline_depth_m - self.thermocline_entrainment_depth_m)
                        / self.thermocline_sharpness_m,
                ));
        base && self.ekman_overturning && shape && largest <= 1.0
    }
}

/// Checks the parameters and a stress of one finite value per cell.
fn check_inputs(
    params: &SeaSurfaceParams,
    ocean: &OceanParams,
    grid: &SphereGrid,
    stress: &WindStress,
) {
    assert!(
        params.is_valid(),
        "the sea surface needs κ in [0, 1], a positive γ and finite positive parameters, got \
             {params:?}"
    );
    assert!(
        ocean.is_valid(),
        "the sea surface needs finite positive ocean parameters, got {ocean:?}"
    );
    let n = grid.len();
    assert!(
        stress.east_pa.len() == n && stress.north_pa.len() == n,
        "the Ekman transport needs one stress per cell: {} and {} for {n} cells",
        stress.east_pa.len(),
        stress.north_pa.len()
    );
    assert!(
        stress
            .east_pa
            .iter()
            .chain(&stress.north_pa)
            .all(|t| t.is_finite()),
        "the Ekman transport needs a finite stress"
    );
}

/// The Ekman transport of the surface layer under the stress `stress` (m²/s,
/// towards the east and the north, one per cell):
/// `M = (r_E T − f k × T) / (r_E² + f²)` with `T = τ / ρ₀` and
/// `f = 2Ω sin φ` (module documentation, "The model"), from `ocean` the
/// rotation rate and the density of sea water.
///
/// # Panics
///
/// If a parameter is out of range, or the stress does not hold one finite
/// value per cell and component.
pub fn ekman_transport_m2_s(
    params: &SeaSurfaceParams,
    ocean: &OceanParams,
    grid: &SphereGrid,
    stress: &WindStress,
) -> (Vec<f64>, Vec<f64>) {
    check_inputs(params, ocean, grid, stress);
    ekman_transport_with_friction_m2_s(params.ekman_friction_rate_per_s, ocean, grid, stress)
}

/// [`ekman_transport_m2_s`] with the friction `r` (1/s, positive) in place
/// of `r_E`: `M = (r T − f k × T) / (r² + f²)`; the inputs checked by the
/// caller ([`ekman_transport_m2_s`], or the overturning's
/// [`ekman_flux_m3_s`] with its friction of the grid,
/// [`overturning_friction_rate_per_s`]; ticket M4-45).
fn ekman_transport_with_friction_m2_s(
    r: f64,
    ocean: &OceanParams,
    grid: &SphereGrid,
    stress: &WindStress,
) -> (Vec<f64>, Vec<f64>) {
    let two_omega = 2.0 * ocean.rotation_rate_rad_s;
    let n = grid.len();
    let mut east_m2_s = Vec::with_capacity(n);
    let mut north_m2_s = Vec::with_capacity(n);
    for (i, p) in grid.positions().iter().enumerate() {
        let tx = stress.east_pa[i] / ocean.seawater_density_kg_m3;
        let ty = stress.north_pa[i] / ocean.seawater_density_kg_m3;
        let f = two_omega * p.z;
        let d = r * r + f * f;
        // k × T = (−T_y, T_x) in the cell's east/north frame.
        east_m2_s.push((r * tx + f * ty) / d);
        north_m2_s.push((r * ty - f * tx) / d);
    }
    (east_m2_s, north_m2_s)
}

/// The coastal upwelling (m³/s) of each ocean cell under the stress
/// `stress`: the Ekman transport ([`ekman_transport_m2_s`]) that leaves the
/// cell through its open edges because none crosses its coast,
/// `max(0, R Σ_{j land} ℓ_ij M_i · n_ij)` (module documentation, "The
/// model"); 0 on land and at cells without a land neighbour. `ocean[i]`
/// says whether cell `i` is ocean.
///
/// # Panics
///
/// If `ocean` does not hold one flag per cell, and as
/// [`ekman_transport_m2_s`].
pub fn coastal_upwelling_m3_s(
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
        "the upwelling needs one ocean flag per cell: {} flags for {n} cells",
        ocean.len()
    );
    let (east, north) = ekman_transport_m2_s(params, ocean_params, grid, stress);
    let mut upwelling_m3_s = Vec::with_capacity(n);
    for i in 0..n {
        if !ocean[i] {
            upwelling_m3_s.push(0.0);
            continue;
        }
        let p = grid.position(i as u32);
        let m = coords::east(p) * east[i] + coords::north(p) * north[i];
        let lengths = grid.edge_lengths_rad(i as u32);
        let mut sum = 0.0;
        for (s, &j) in grid.neighbors(i as u32).iter().enumerate() {
            if ocean[j as usize] {
                continue;
            }
            // Towards the land neighbour, in the tangent plane of the cell.
            let q = grid.position(j);
            let towards = q - p * p.dot(q);
            let length = towards.length();
            if length > 0.0 {
                sum -= lengths[s] * m.dot(towards) / length;
            }
        }
        upwelling_m3_s.push(if sum > 0.0 {
            sum * ocean_params.radius_m
        } else {
            0.0
        });
    }
    debug_assert!(upwelling_m3_s.iter().all(|w| w.is_finite()));
    upwelling_m3_s
}

/// The global energy budget of one sub-step of the sea surface
/// ([`SeaSurfaceModel::substep`]), each term the mean over the sphere
/// (W/m²). The advection and the upwelling with its return move heat
/// without creating it, so `storage = absorbed − emitted` up to the
/// solver's tolerance where the step `settled` (its cells in the pieces of
/// the enthalpy and the states of their water they were solved in).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SeaSurfaceBudget {
    /// Sunlight absorbed, `Q (1 − α)` with the albedo of the step.
    pub absorbed_w_m2: f64,
    /// Longwave radiation emitted at the end of the step,
    /// `A + B (T' − I − T₀)`, `I` an ice sheet's surface inversion at the
    /// start of the step ([`super::energy_balance`], "Ice sheets"; ticket
    /// M4-69; 0 without one).
    pub emitted_w_m2: f64,
    /// Heat stored, `(H(T') − H(T)) / Δt`, the enthalpy of an ocean cell
    /// with the latent heat of its sea ice and `C T` on land
    /// ([`super::energy_balance::EnergyBalanceParams::ocean_enthalpy_j_m2`]),
    /// with the ice's thickness less that of the ice beyond the ramp's,
    /// `C_ml (x' − x) / Δt` (module documentation, "The ice's thickness").
    pub storage_w_m2: f64,
    /// Heat that upwelling takes from the coastal cells at the end of the
    /// step, `Σ u (θ(T') − T_fz)`, and returns to the ocean: none from a
    /// cell whose water lies at the freezing point under its ice (module
    /// documentation, "The model"). With the Ekman overturning the heat the
    /// deep ocean gains, `Σ c (θ(T') − T_fz) − Σ δ T_fz`, and returns
    /// ("The Ekman overturning").
    pub upwelling_w_m2: f64,
    /// Heat that the sea surface gives the air above it at the end of the
    /// step, `Σ a γ (T_o' − T_a')` (module documentation, "The mixed
    /// layer"): it moves heat between the two layers of a cell without
    /// creating any, and is 0 with a single layer.
    pub exchanged_w_m2: f64,
    /// What the last solve did.
    pub solve: Solve,
    /// The Newton iterations of the step, as the energy balance's
    /// ([`super::energy_balance::Budget::iterations`]): the pieces of the
    /// enthalpy and whether the water is at its freezing point.
    pub iterations: u32,
    /// Whether the last iteration left every cell in the piece and the
    /// state of its water it was solved in, so that the step is exact;
    /// otherwise it stopped after [`ENTHALPY_ITERATIONS`].
    pub settled: bool,
}

/// The hierarchy of a month of the sea surface under ice or the winter
/// inversion (module documentation, "Time stepping"; ticket M4-30): made
/// from the matrix of the month's first Newton iteration that is not of
/// open water, with the pieces of the enthalpy and the frozen water it was
/// made for and whether its diffusion was decoupled; it preconditions the
/// month's later iterations and sub-steps, each solving its own matrix,
/// which is the hierarchy's own where its pieces and frozen water are the
/// same and neither is decoupled.
#[derive(Clone, Debug)]
struct IcedSystem {
    pieces: Vec<Piece>,
    frozen: Vec<bool>,
    /// The water each cell's upwelling brings (module documentation, "The
    /// stable column"; ticket M4-58), which sets its coupling.
    upwelled: Vec<Upwelled>,
    decoupled: bool,
    multigrid: Multigrid,
}

/// The water that the Ekman overturning brings up into a cell in a
/// sub-step (module documentation, "The stable column"; ticket M4-58): one
/// of the masks of Newton's method, with the pieces of the enthalpy and the
/// water under ice.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Upwelled {
    /// From `T_ref,i` (the deep water's `T_d`, or the thermocline's
    /// `T_ref,i`): the law of "The deep water" and "The thermocline".
    Reference,
    /// At the mixed layer's own temperature `θ_i`, colder than `T_ref,i`,
    /// with the stable column: the cell's coupling is `−δ_i` and its row
    /// takes no reference heat.
    Own,
}

/// The water that rises into the surface layer, as the model is built
/// ([`SeaSurfaceModel::new`], [`SeaSurfaceModel::with_overturning`]).
enum Vertical {
    /// The coastal upwelling of each month (m³/s per cell; ticket M4-05).
    Coastal([Vec<f64>; MONTHS]),
    /// The Ekman fluxes of each month (m³/s per CSR entry; ticket M4-36),
    /// the deep water's temperature `T_d` (K; ticket M4-44) and, with the
    /// thermocline, the thermocline and its water's temperature `T_th` (K;
    /// ticket M4-41).
    Ekman([Vec<f64>; MONTHS], f64, Option<(Thermocline, f64)>),
}

/// The diffusion of `balance`, the upwind advection `advection` and the
/// lateral mixing's exchange `exchange` (the units of the rows per kelvin,
/// per CSR entry `(offsets, neighbors)`, the advection out of the cell; the
/// exchange empty without the mixing): off the diagonal `−D w_ij +
/// min(q_e, 0) − e_ij`, on it `Σ_j D w_ij + Σ_e max(q_e, 0) + Σ_j e_ij`.
fn advection_operator(
    balance: &EnergyBalance,
    (offsets, neighbors): (&[u32], &[u32]),
    advection: &[f64],
    exchange: &[f64],
) -> SparseMatrix {
    let n = balance.len();
    let d = balance.params().diffusion_w_m2_k;
    let laplacian = balance.laplacian();
    let mut diagonal = Vec::with_capacity(n);
    let mut rows: Vec<Vec<(u32, f64)>> = Vec::with_capacity(n);
    for i in 0..n {
        let w = laplacian.weights(i as u32);
        let mut sum = 0.0;
        let mut row = Vec::with_capacity(w.len());
        for (s, k) in (offsets[i] as usize..offsets[i + 1] as usize).enumerate() {
            let q = advection[k];
            sum += d * w[s];
            let mut off = -(d * w[s]);
            if q > 0.0 {
                sum += q;
            } else {
                off += q;
            }
            if !exchange.is_empty() {
                sum += exchange[k];
                off -= exchange[k];
            }
            row.push((neighbors[k], off));
        }
        row.sort_by_key(|e| e.0);
        diagonal.push(sum);
        rows.push(row);
    }
    SparseMatrix::from_rows(diagonal, &rows)
}

/// `operator` with the masses `mass` and the couplings `u` added to its
/// diagonal.
fn with_couplings(operator: &SparseMatrix, mass: &[f64], u: &[f64]) -> SparseMatrix {
    let base = operator.diagonal();
    operator.with_diagonal((0..base.len()).map(|i| base[i] + mass[i] + u[i]).collect())
}

/// The energy balance of a planet with the heat carried by its ocean
/// currents and taken by coastal upwelling (module documentation): the
/// energy balance, the coefficients of the advection and of the upwelling,
/// and what the solves of each month share, computed once.
#[derive(Clone, Debug)]
pub struct SeaSurfaceModel {
    balance: EnergyBalance,
    params: SeaSurfaceParams,
    /// CSR offsets of the grid.
    offsets: Vec<u32>,
    /// The neighbours, as in the grid.
    neighbors: Vec<u32>,
    /// `ρ_w c_w Q_e` per CSR entry (W/K), out of the cell; with the Ekman
    /// overturning the annual mean of `ρ_w c_w (Q_e + F_e)`.
    heat_flow_w_k: Vec<f64>,
    /// `q_e = ρ_w c_w Q_e / R²` per CSR entry, out of the cell (the units of
    /// the rows per kelvin); with the Ekman overturning the annual mean of
    /// the months' (`Overturning::advection`).
    advection: Vec<f64>,
    /// The diffusion and the advection: off the diagonal
    /// `−D w_ij + min(q_e, 0)`, on it `Σ_j D w_ij + Σ_e max(q_e, 0)`.
    operator: SparseMatrix,
    /// `u_i` of each month (the units of the rows per kelvin); with the
    /// Ekman overturning `c_i = u_i − δ_i` (module documentation, "The Ekman
    /// overturning").
    upwelling_coupling: [Vec<f64>; MONTHS],
    /// The annual mean of `u_i` (of `c_i` with the Ekman overturning).
    mean_upwelling_coupling: Vec<f64>,
    /// The upwelling of each month (m³/s).
    upwelling_m3_s: [Vec<f64>; MONTHS],
    /// `s_i`, the share of the returned heat (0 on land).
    share: Vec<f64>,
    /// `a_i (C_i/Δt + B)`.
    step_mass: Vec<f64>,
    /// The multigrid of the sub-step's matrix with the annual-mean
    /// upwelling, with the prolongators of the energy balance's sub-step
    /// matrix: the preconditioner of every month's sub-steps of open water
    /// and their returns.
    step_multigrid: Multigrid,
    /// `z = A⁻¹ s` of each month's sub-step matrix of open water, empty
    /// where the month has no upwelling or the planet no ocean; computed the
    /// first time the month's open-water path takes it (ticket M4-30).
    returns: [OnceLock<Vec<f64>>; MONTHS],
    /// The mixed layer's air nodes and matrices (module documentation, "The
    /// mixed layer"; ticket M4-12), none with a single layer.
    two_layer: Option<TwoLayer>,
    /// The planet's radius (m).
    radius_m: f64,
    /// The months' transports of the surface layer with the Ekman
    /// overturning (module documentation, "The Ekman overturning"; ticket
    /// M4-36), none with the coastal upwelling of ticket M4-05.
    overturning: Option<Overturning>,
    /// `T_d`, the temperature of the deep water from which the upwelled
    /// water of the Ekman overturning rises (K; module documentation, "The
    /// deep water"; ticket M4-44): `T_fz` with the coastal upwelling.
    deep_water_k: f64,
    /// The thermocline and its water's temperature `T_th` (K; module
    /// documentation, "The thermocline"; ticket M4-41), none without it.
    thermocline: Option<(Thermocline, f64)>,
    /// The lateral mixing's exchange `e_ij = C_ml K w_ij / R²` per CSR entry
    /// (the units of the rows per kelvin; module documentation, "The lateral
    /// mixing"; ticket M4-54), empty without the mixing.
    exchange: Vec<f64>,
}

impl SeaSurfaceModel {
    /// The sea surface over the energy balance `balance` of the grid `grid`
    /// (for a planet, with the parameters of
    /// [`SeaSurfaceParams::energy_balance`], those of the model with
    /// currents), on a planet of radius `radius_m`, with the
    /// transports `transport_m3_s` of the currents (m³/s per CSR entry of
    /// the grid, out of the cell, as
    /// [`super::ocean::OceanCurrents::transport_m3_s`]) and the coastal
    /// upwelling of each month `upwelling_m3_s` (m³/s per cell,
    /// [`coastal_upwelling_m3_s`]; ticket M4-05). The Ekman overturning
    /// takes [`with_overturning`](Self::with_overturning).
    ///
    /// # Panics
    ///
    /// If a parameter is out of range or the radius not finite and
    /// positive; if `params` asks for the Ekman overturning; if the energy
    /// balance is not of `grid`, or its freezing
    /// point of sea water (where its sea is under full ice) is not the
    /// water's `T_fz` here, bit for bit (a cell's piece of the enthalpy and
    /// the state of its water would disagree; ticket M4-28); if `params`
    /// asks for the ice's thickness and the energy balance's latent heat of
    /// the sea's ice is not positive or its ocean heat capacity not above the
    /// land's (ticket M4-70), or the cap of the ice's thickness not above the
    /// ramp's ice (ticket M4-71); if the transports
    /// do not hold one finite value per CSR entry, are not antisymmetric
    /// (`Q_ji = −Q_ij`) or are not zero at an edge of a land cell; if a
    /// month's upwelling does not hold one finite, non-negative value per
    /// cell, zero on land.
    pub fn new(
        balance: EnergyBalance,
        params: &SeaSurfaceParams,
        grid: &SphereGrid,
        radius_m: f64,
        transport_m3_s: &[f64],
        upwelling_m3_s: [Vec<f64>; MONTHS],
    ) -> Self {
        assert!(
            !params.ekman_overturning,
            "the coastal upwelling needs `ekman_overturning` off: the overturning takes \
             `SeaSurfaceModel::with_overturning`"
        );
        Self::build(
            balance,
            params,
            grid,
            radius_m,
            transport_m3_s,
            Vertical::Coastal(upwelling_m3_s),
        )
    }

    /// The sea surface over the energy balance `balance` of the grid `grid`
    /// with the Ekman overturning of ticket M4-36 (module documentation,
    /// "The Ekman overturning"), on a planet of radius `radius_m`: the
    /// transports `transport_m3_s` of the currents, as in
    /// [`new`](Self::new), and the Ekman fluxes of the surface layer of each
    /// month `ekman_m3_s` (m³/s per CSR entry, out of the cell,
    /// [`ekman_flux_m3_s`]), whose sum is the surface layer's transport and
    /// whose divergence its upwelling and subduction; the months'
    /// [`upwelling_m3_s`](Self::upwelling_m3_s) are the positive part of
    /// that divergence.
    ///
    /// # Panics
    ///
    /// As [`new`](Self::new), but if `params` does not ask for the Ekman
    /// overturning, or asks for the thermocline (which takes
    /// [`with_thermocline`](Self::with_thermocline)); and if a month's Ekman
    /// fluxes do not hold one finite value per CSR entry, are not
    /// antisymmetric or are not zero at an edge of a land cell.
    pub fn with_overturning(
        balance: EnergyBalance,
        params: &SeaSurfaceParams,
        grid: &SphereGrid,
        radius_m: f64,
        transport_m3_s: &[f64],
        ekman_m3_s: [Vec<f64>; MONTHS],
    ) -> Self {
        let freezing = params.freezing_temperature_k;
        Self::with_overturning_and_deep_water(
            balance,
            params,
            grid,
            radius_m,
            transport_m3_s,
            ekman_m3_s,
            freezing,
        )
    }

    /// [`with_overturning`](Self::with_overturning) with the deep water's
    /// temperature `deep_water_k` (K) in place of `T_fz` in the upwelled
    /// water and the deep ocean's heat (module documentation, "The deep
    /// water"; ticket M4-44), as the coupled loop gives it
    /// ([`deep_water_temperature_k`]); with `T_fz` it is
    /// [`with_overturning`](Self::with_overturning), bit for bit.
    ///
    /// # Panics
    ///
    /// As [`with_overturning`](Self::with_overturning) (so also if `params`
    /// asks for the thermocline), and if `deep_water_k` is not finite or
    /// below `T_fz`.
    pub fn with_overturning_and_deep_water(
        balance: EnergyBalance,
        params: &SeaSurfaceParams,
        grid: &SphereGrid,
        radius_m: f64,
        transport_m3_s: &[f64],
        ekman_m3_s: [Vec<f64>; MONTHS],
        deep_water_k: f64,
    ) -> Self {
        assert!(
            params.ekman_overturning,
            "the overturning needs `ekman_overturning`: the coastal upwelling takes \
             `SeaSurfaceModel::new`"
        );
        assert!(
            !params.thermocline,
            "the thermocline takes `SeaSurfaceModel::with_thermocline`"
        );
        // Written so that NaN fails.
        assert!(
            deep_water_k >= params.freezing_temperature_k && deep_water_k.is_finite(),
            "the deep water needs a finite temperature of at least the freezing point {} K, got \
             {deep_water_k} K",
            params.freezing_temperature_k
        );
        Self::build(
            balance,
            params,
            grid,
            radius_m,
            transport_m3_s,
            Vertical::Ekman(ekman_m3_s, deep_water_k, None),
        )
    }

    /// [`with_overturning_and_deep_water`](Self::with_overturning_and_deep_water)
    /// with the thermocline of ticket M4-41 (module documentation, "The
    /// thermocline"), whose parameters `params` must ask for it: `waters`
    /// holds the deep water's temperature `T_d` (K), the thermocline
    /// ([`equatorial_thermocline`]) and its water's temperature `T_th` (K;
    /// [`thermocline_water_temperature_k`]). Each cell's upwelled water is
    /// `θ − κ_i (θ − T_ref,i)`, `κ_i = κ + g_i (κ(h_i) − κ)` and
    /// `T_ref,i = T_d + g_i (T_th − T_d)`; with a flat thermocline
    /// ([`Thermocline::flat`]) and `T_th = T_d` it is the model of
    /// [`with_overturning_and_deep_water`](Self::with_overturning_and_deep_water)
    /// without the option, bit for bit.
    ///
    /// # Panics
    ///
    /// As [`with_overturning_and_deep_water`](Self::with_overturning_and_deep_water)
    /// (but that `params` must ask for the thermocline); if the thermocline
    /// does not hold one finite depth and one weight in `[0, 1]` per cell, or
    /// `T_th` is not finite or below `T_fz`.
    pub fn with_thermocline(
        balance: EnergyBalance,
        params: &SeaSurfaceParams,
        grid: &SphereGrid,
        radius_m: f64,
        transport_m3_s: &[f64],
        ekman_m3_s: [Vec<f64>; MONTHS],
        (deep_water_k, thermocline, thermocline_water_k): (f64, Thermocline, f64),
    ) -> Self {
        assert!(
            params.ekman_overturning && params.thermocline,
            "the thermocline needs `ekman_overturning` and `thermocline`"
        );
        let freezing = params.freezing_temperature_k;
        // Written so that NaN fails.
        assert!(
            deep_water_k >= freezing && deep_water_k.is_finite(),
            "the deep water needs a finite temperature of at least the freezing point {freezing} K, \
             got {deep_water_k} K"
        );
        assert!(
            thermocline_water_k >= freezing && thermocline_water_k.is_finite(),
            "the thermocline's water needs a finite temperature of at least the freezing point \
             {freezing} K, got {thermocline_water_k} K"
        );
        let n = grid.len();
        assert!(
            thermocline.depth_m.len() == n && thermocline.weight.len() == n,
            "the thermocline needs one depth and one weight per cell"
        );
        assert!(
            thermocline.depth_m.iter().all(|h| h.is_finite())
                && thermocline.weight.iter().all(|g| (0.0..=1.0).contains(g)),
            "the thermocline needs finite depths and weights in [0, 1]"
        );
        Self::build(
            balance,
            params,
            grid,
            radius_m,
            transport_m3_s,
            Vertical::Ekman(
                ekman_m3_s,
                deep_water_k,
                Some((thermocline, thermocline_water_k)),
            ),
        )
    }

    /// The sea surface of [`new`](Self::new) with the coastal upwelling
    /// ([`coastal_upwelling_m3_s`]) of the months' stresses `stress`, or,
    /// where `params` asks for it, of
    /// [`with_overturning`](Self::with_overturning) with their Ekman fluxes
    /// ([`ekman_flux_m3_s`]), on the planet of `ocean` (its radius, rotation
    /// and sea water): [`from_stress_with_deep_water`](Self::from_stress_with_deep_water)
    /// with the deep water at `T_fz`, and so, where `params` asks for the
    /// thermocline, with its water at `T_fz` too (`T_th = T_d`). The coupled
    /// loop ([`super::coupling`]) and [`monthly_sea_surface_temperature`]
    /// take [`from_stress_with_waters`](Self::from_stress_with_waters) with
    /// their own waters since ticket M4-52.
    ///
    /// # Panics
    ///
    /// As [`new`](Self::new), [`with_overturning`](Self::with_overturning),
    /// [`coastal_upwelling_m3_s`] and [`ekman_flux_m3_s`].
    pub fn from_stress(
        balance: EnergyBalance,
        params: &SeaSurfaceParams,
        ocean: &OceanParams,
        grid: &SphereGrid,
        transport_m3_s: &[f64],
        stress: &[WindStress; MONTHS],
    ) -> Self {
        let freezing = params.freezing_temperature_k;
        Self::from_stress_with_deep_water(
            balance,
            params,
            ocean,
            grid,
            transport_m3_s,
            stress,
            freezing,
        )
    }

    /// [`from_stress`](Self::from_stress) with the deep water's temperature
    /// `deep_water_k` (K) of
    /// [`with_overturning_and_deep_water`](Self::with_overturning_and_deep_water)
    /// where `params` asks for the Ekman overturning; the coastal upwelling
    /// without it does not take it (its upwelled water keeps `T_fz`, ticket
    /// M4-05), so that the model is [`from_stress`](Self::from_stress)'s, bit
    /// for bit, whatever `deep_water_k` (ticket M4-44). Where `params` asks
    /// for the thermocline it is
    /// [`from_stress_with_waters`](Self::from_stress_with_waters) with the
    /// deep water as the thermocline's water.
    ///
    /// # Panics
    ///
    /// As [`from_stress`](Self::from_stress), and with the overturning as
    /// [`with_overturning_and_deep_water`](Self::with_overturning_and_deep_water).
    pub fn from_stress_with_deep_water(
        balance: EnergyBalance,
        params: &SeaSurfaceParams,
        ocean: &OceanParams,
        grid: &SphereGrid,
        transport_m3_s: &[f64],
        stress: &[WindStress; MONTHS],
        deep_water_k: f64,
    ) -> Self {
        if params.thermocline {
            return Self::from_stress_with_waters(
                balance,
                params,
                ocean,
                grid,
                transport_m3_s,
                stress,
                (deep_water_k, deep_water_k),
            );
        }
        let mask = balance.ocean().to_vec();
        if params.ekman_overturning {
            let ekman: [Vec<f64>; MONTHS] =
                core::array::from_fn(|k| ekman_flux_m3_s(params, ocean, grid, &mask, &stress[k]));
            Self::with_overturning_and_deep_water(
                balance,
                params,
                grid,
                ocean.radius_m,
                transport_m3_s,
                ekman,
                deep_water_k,
            )
        } else {
            let upwelling: [Vec<f64>; MONTHS] = core::array::from_fn(|k| {
                coastal_upwelling_m3_s(params, ocean, grid, &mask, &stress[k])
            });
            Self::new(
                balance,
                params,
                grid,
                ocean.radius_m,
                transport_m3_s,
                upwelling,
            )
        }
    }

    /// [`from_stress_with_deep_water`](Self::from_stress_with_deep_water)
    /// with the waters `(T_d, T_th)` (K) of the overturning's upwelled water:
    /// where `params` asks for the thermocline (module documentation, "The
    /// thermocline"; ticket M4-41), [`with_thermocline`](Self::with_thermocline)
    /// with the thermocline of the months' mean zonal stress
    /// ([`equatorial_thermocline`]), the deep water `T_d` and the
    /// thermocline's water `T_th`; otherwise
    /// [`from_stress_with_deep_water`](Self::from_stress_with_deep_water)
    /// with `T_d`, bit for bit, whatever `T_th`.
    ///
    /// # Panics
    ///
    /// As [`from_stress_with_deep_water`](Self::from_stress_with_deep_water),
    /// [`with_thermocline`](Self::with_thermocline) and
    /// [`equatorial_thermocline`] (a mean depth `H` below the wind-driven
    /// layer, since ticket M4-53).
    pub fn from_stress_with_waters(
        balance: EnergyBalance,
        params: &SeaSurfaceParams,
        ocean: &OceanParams,
        grid: &SphereGrid,
        transport_m3_s: &[f64],
        stress: &[WindStress; MONTHS],
        (deep_water_k, thermocline_water_k): (f64, f64),
    ) -> Self {
        if !params.thermocline {
            return Self::from_stress_with_deep_water(
                balance,
                params,
                ocean,
                grid,
                transport_m3_s,
                stress,
                deep_water_k,
            );
        }
        let mask = balance.ocean().to_vec();
        let ekman: [Vec<f64>; MONTHS] =
            core::array::from_fn(|k| ekman_flux_m3_s(params, ocean, grid, &mask, &stress[k]));
        let n = grid.len();
        let mut east_pa = vec![0.0; n];
        for month in stress {
            assert_eq!(
                month.east_pa.len(),
                n,
                "the thermocline needs one stress per cell"
            );
            for (e, t) in east_pa.iter_mut().zip(&month.east_pa) {
                *e += t;
            }
        }
        for e in &mut east_pa {
            *e /= MONTHS as f64;
        }
        let thermocline = equatorial_thermocline(params, ocean, grid, &mask, &east_pa);
        Self::with_thermocline(
            balance,
            params,
            grid,
            ocean.radius_m,
            transport_m3_s,
            ekman,
            (deep_water_k, thermocline, thermocline_water_k),
        )
    }

    /// [`new`](Self::new) and [`with_overturning`](Self::with_overturning)
    /// with the water that rises into the surface layer `vertical`.
    fn build(
        balance: EnergyBalance,
        params: &SeaSurfaceParams,
        grid: &SphereGrid,
        radius_m: f64,
        transport_m3_s: &[f64],
        vertical: Vertical,
    ) -> Self {
        assert!(
            params.is_valid(),
            "the sea surface needs κ in [0, 1], a positive γ and finite positive parameters, got \
             {params:?}"
        );
        // Written so that NaN fails.
        assert!(
            radius_m > 0.0 && radius_m.is_finite(),
            "the sea surface needs a finite positive radius, got {radius_m}"
        );
        let n = grid.len();
        assert_eq!(
            balance.len(),
            n,
            "the sea surface needs the energy balance of its grid: {} cells for {n}",
            balance.len()
        );
        let freezing = balance.params().sea_water_freezing_temperature_k;
        assert_eq!(
            freezing.to_bits(),
            params.freezing_temperature_k.to_bits(),
            "the sea surface needs the energy balance's freezing point of sea water, got {freezing} \
             K for the water's {} K",
            params.freezing_temperature_k
        );
        // The ice's thickness (module documentation, "The ice's thickness";
        // ticket M4-70): its thinnest ice is the ramp's, `L_ice / (ρ_i L_f)`,
        // and its ice node counts in units of the mixed layer's `C_ml`.
        let p = balance.params();
        let mixed = p.ocean_heat_capacity_j_m2_k - p.land_heat_capacity_j_m2_k;
        assert!(
            params.sea_ice_conductivity_w_m_k == 0.0
                || (p.sea_ice_latent_heat_j_m2 > 0.0 && mixed > 0.0),
            "the sea ice's thickness needs a positive latent heat of the sea's ice and an ocean \
             heat capacity above the land's, got {} J/m² and {mixed} J m⁻² K⁻¹ above",
            p.sea_ice_latent_heat_j_m2
        );
        // The cap of ticket M4-71 above the ramp's ice.
        let ramp_m =
            p.sea_ice_latent_heat_j_m2 / SeaSurfaceParams::SEA_ICE_VOLUMETRIC_LATENT_HEAT_J_M3;
        assert!(
            params.sea_ice_conductivity_w_m_k == 0.0 || params.sea_ice_max_thickness_m > ramp_m,
            "the sea ice's cap needs a thickness above the ramp's ice, got {} m against {ramp_m} m",
            params.sea_ice_max_thickness_m
        );
        let mut offsets = Vec::with_capacity(n + 1);
        let mut neighbors = Vec::new();
        offsets.push(0u32);
        for i in 0..n as u32 {
            neighbors.extend_from_slice(grid.neighbors(i));
            // At most 6n − 12 entries, as in the grid's own u32 offsets.
            offsets.push(neighbors.len() as u32);
        }
        assert_eq!(
            transport_m3_s.len(),
            neighbors.len(),
            "the sea surface needs one transport per CSR entry: {} for {}",
            transport_m3_s.len(),
            neighbors.len()
        );
        assert!(
            transport_m3_s.iter().all(|q| q.is_finite()),
            "the sea surface needs finite transports"
        );
        let ocean = balance.ocean();
        if let Vertical::Ekman(ekman, _, _) = &vertical {
            for (k, month) in ekman.iter().enumerate() {
                assert_eq!(
                    month.len(),
                    neighbors.len(),
                    "month {} of the overturning needs one Ekman flux per CSR entry: {} for {}",
                    k + 1,
                    month.len(),
                    neighbors.len()
                );
                assert!(
                    month.iter().all(|f| f.is_finite()),
                    "month {} of the overturning needs finite Ekman fluxes",
                    k + 1
                );
            }
        }
        for i in 0..n {
            for k in offsets[i] as usize..offsets[i + 1] as usize {
                let j = neighbors[k] as usize;
                let back = (offsets[j] as usize..offsets[j + 1] as usize)
                    .find(|&b| neighbors[b] as usize == i)
                    .expect("the grid's neighbours are symmetric");
                assert!(
                    // Exactly zero only if one is the other negated.
                    transport_m3_s[back] + transport_m3_s[k] == 0.0,
                    "the sea surface needs antisymmetric transports: cell {i} to {j}"
                );
                assert!(
                    (ocean[i] && ocean[j]) || transport_m3_s[k] == 0.0,
                    "the sea surface needs no transport at a land cell: cell {i} to {j}"
                );
                if let Vertical::Ekman(ekman, _, _) = &vertical {
                    for month in ekman {
                        assert!(
                            month[back] + month[k] == 0.0,
                            "the overturning needs antisymmetric Ekman fluxes: cell {i} to {j}"
                        );
                        assert!(
                            (ocean[i] && ocean[j]) || month[k] == 0.0,
                            "the overturning needs no Ekman flux at a land cell: cell {i} to {j}"
                        );
                    }
                }
            }
        }
        if let Vertical::Coastal(upwelling_m3_s) = &vertical {
            for (k, month) in upwelling_m3_s.iter().enumerate() {
                assert_eq!(
                    month.len(),
                    n,
                    "month {} of the upwelling needs one value per cell",
                    k + 1
                );
                assert!(
                    month
                        .iter()
                        .zip(ocean)
                        .all(|(&w, &o)| w >= 0.0 && w.is_finite() && (o || w == 0.0)),
                    "month {} of the upwelling needs finite, non-negative values, zero on land",
                    k + 1
                );
            }
        }

        let r2 = radius_m * radius_m;
        let capacity = params.volumetric_heat_capacity_j_m3_k;
        let kappa = params.upwelling_contrast;
        // With the thermocline of ticket M4-41, the thermocline and its water.
        let mut vertical = vertical;
        let thermocline = match &mut vertical {
            Vertical::Ekman(_, _, thermocline) => thermocline.take(),
            Vertical::Coastal(_) => None,
        };
        let (heat_flow_w_k, upwelling_coupling, upwelling_m3_s, overturning, deep_water_k) =
            match vertical {
                Vertical::Coastal(upwelling_m3_s) => {
                    let heat_flow_w_k: Vec<f64> =
                        transport_m3_s.iter().map(|q| capacity * q).collect();
                    let upwelling_coupling: [Vec<f64>; MONTHS] = core::array::from_fn(|k| {
                        upwelling_m3_s[k]
                            .iter()
                            .map(|w| kappa * (capacity * w) / r2)
                            .collect()
                    });
                    (
                        heat_flow_w_k,
                        upwelling_coupling,
                        upwelling_m3_s,
                        None,
                        params.freezing_temperature_k,
                    )
                }
                Vertical::Ekman(ekman_m3_s, deep_water_k, _) => {
                    // The annual-mean transport of the surface layer.
                    let heat_flow_w_k: Vec<f64> = (0..neighbors.len())
                        .map(|k| {
                            let mut sum = 0.0;
                            for month in &ekman_m3_s {
                                sum += month[k];
                            }
                            capacity * (transport_m3_s[k] + sum / MONTHS as f64)
                        })
                        .collect();
                    let mut overturning = Overturning::new(
                        &offsets,
                        transport_m3_s,
                        ekman_m3_s,
                        (capacity, radius_m, deep_water_k),
                    );
                    // With the thermocline, each cell's `κ_i` and
                    // `T_ref,i − T_d` (module documentation, "The
                    // thermocline"), and the upwelled water's heat beyond
                    // `T_d`.
                    let kappas: Option<Vec<f64>> = thermocline.as_ref().map(|(t, t_th)| {
                        let kappas: Vec<f64> = t
                            .depth_m
                            .iter()
                            .zip(&t.weight)
                            .map(|(&h, &g)| kappa + g * (upwelled_contrast(params, h) - kappa))
                            .collect();
                        let excess: Vec<f64> =
                            t.weight.iter().map(|g| g * (t_th - deep_water_k)).collect();
                        overturning.set_reference(&kappas, &excess);
                        kappas
                    });
                    // `c = u − δ` with `u = κ max(δ, 0)`, and the rising water.
                    let upwelling_coupling: [Vec<f64>; MONTHS] = core::array::from_fn(|k| {
                        overturning.divergence[k]
                            .iter()
                            .enumerate()
                            .map(|(i, &d)| {
                                let kappa = kappas.as_ref().map_or(kappa, |c| c[i]);
                                if d > 0.0 { kappa * d - d } else { -d }
                            })
                            .collect()
                    });
                    let upwelling_m3_s: [Vec<f64>; MONTHS] = core::array::from_fn(|k| {
                        overturning.divergence[k]
                            .iter()
                            .map(|&d| if d > 0.0 { d * r2 / capacity } else { 0.0 })
                            .collect()
                    });
                    (
                        heat_flow_w_k,
                        upwelling_coupling,
                        upwelling_m3_s,
                        Some(overturning),
                        deep_water_k,
                    )
                }
            };
        let advection: Vec<f64> = heat_flow_w_k.iter().map(|f| f / r2).collect();
        let exchange = mixing::lateral_exchange(params, &balance, (&offsets, &neighbors), radius_m);
        let operator = advection_operator(&balance, (&offsets, &neighbors), &advection, &exchange);
        let mut mean_upwelling_coupling = vec![0.0; n];
        for month in &upwelling_coupling {
            for (m, u) in mean_upwelling_coupling.iter_mut().zip(month) {
                *m += u;
            }
        }
        for m in &mut mean_upwelling_coupling {
            *m /= MONTHS as f64;
        }
        let areas = balance.areas_sr();
        let mut ocean_area = 0.0;
        for i in 0..n {
            if ocean[i] {
                ocean_area += areas[i];
            }
        }
        let share: Vec<f64> = (0..n)
            .map(|i| if ocean[i] { areas[i] / ocean_area } else { 0.0 })
            .collect();
        let (b, dt) = (balance.params().olr_slope_w_m2_k, balance.substep_s());
        let capacities = balance.heat_capacity_j_m2_k();
        let step_mass: Vec<f64> = (0..n)
            .map(|i| areas[i] * (capacities[i] / dt + b))
            .collect();
        let mean_matrix = with_couplings(&operator, &step_mass, &mean_upwelling_coupling);
        let step_multigrid = Multigrid::with_fallbacks(mean_matrix, balance.step_multigrid());
        let mut model = Self {
            balance,
            params: *params,
            offsets,
            neighbors,
            heat_flow_w_k,
            advection,
            operator,
            upwelling_coupling,
            mean_upwelling_coupling,
            upwelling_m3_s,
            share,
            step_mass,
            step_multigrid,
            returns: core::array::from_fn(|_| OnceLock::new()),
            two_layer: None,
            radius_m,
            overturning,
            deep_water_k,
            thermocline,
            exchange,
        };
        if params.has_mixed_layer() {
            model.two_layer = Some(TwoLayer::new(&model, params.air_sea_coupling_w_m2_k));
        }
        model
    }

    /// `z = A⁻¹ s` of month `month`'s sub-step matrix of open water,
    /// computed the first time it is asked for (module documentation,
    /// "Time stepping"), from the month's own matrix, whoever asks first.
    fn open_return(&self, month: usize) -> &[f64] {
        self.returns[month].get_or_init(|| {
            let u = &self.upwelling_coupling[month];
            let matrix = with_couplings(&self.month_operator(month), &self.step_mass, u);
            self.return_vector(&matrix, &self.step_multigrid, u)
        })
    }

    /// The diffusion and the advection of month `month` (module
    /// documentation, "Time stepping"): the operator of the currents, or with
    /// the Ekman overturning that of the month's transports of the surface
    /// layer, assembled here ("The Ekman overturning").
    fn month_operator(&self, month: usize) -> Cow<'_, SparseMatrix> {
        match &self.overturning {
            None => Cow::Borrowed(&self.operator),
            Some(o) => Cow::Owned(advection_operator(
                &self.balance,
                (&self.offsets, &self.neighbors),
                &o.advection[month],
                &self.exchange,
            )),
        }
    }

    /// The advection `q_e` of month `month` per CSR entry (the units of the
    /// rows per kelvin): that of the currents, or with the Ekman
    /// overturning the month's transports of the surface layer.
    fn month_advection(&self, month: usize) -> &[f64] {
        match &self.overturning {
            None => &self.advection,
            Some(o) => &o.advection[month],
        }
    }

    /// With the Ekman overturning, the constant `Σ_i δ_i T_d` of the deep
    /// ocean's heat of month `month`, or of the annual mean where `month` is
    /// none (module documentation, "The Ekman overturning"; `T_d` the deep
    /// water's temperature, "The deep water"); none otherwise.
    fn deep_heat(&self, month: Option<usize>) -> Option<f64> {
        self.overturning
            .as_ref()
            .map(|o| match (month, &o.reference) {
                (Some(m), None) => o.deep[m],
                (None, None) => o.mean_deep,
                (Some(m), Some(r)) => o.deep[m] + r.sums[m],
                (None, Some(r)) => o.mean_deep + r.mean_sum,
            })
    }

    /// With the Ekman overturning, `δ_i T_d` of cell `i` in month `month`,
    /// or of the annual mean where `month` is none, for the right-hand side
    /// of its row; none otherwise.
    fn divergence_heat(&self, month: Option<usize>, i: usize) -> Option<f64> {
        let t_d = self.deep_water_k;
        self.overturning
            .as_ref()
            .map(|o| match (month, &o.reference) {
                (Some(m), None) => o.divergence[m][i] * t_d,
                (None, None) => o.mean_divergence[i] * t_d,
                (Some(m), Some(r)) => o.divergence[m][i] * t_d + r.months[m][i],
                (None, Some(r)) => o.mean_divergence[i] * t_d + r.mean[i],
            })
    }

    /// `T_d − T_fz` where the deep water is warmer than the freezing point
    /// (module documentation, "The deep water"; ticket M4-44), none where it
    /// is `T_fz` (always without the overturning): the water under ice lies
    /// at `T_fz`, so the upwelled water brings a frozen cell `i` the heat
    /// `c_i (T_d − T_fz)`, which its row and the return take.
    pub(super) fn warm_deep_water_k(&self) -> Option<f64> {
        let excess = self.deep_water_k - self.params.freezing_temperature_k;
        (excess > 0.0).then_some(excess)
    }

    /// The water that the Ekman overturning brings up into cell `i` in
    /// month `month` at its sea-level temperature `t_k` (K; module
    /// documentation, "The stable column"; ticket M4-58): at the mixed
    /// layer's own temperature where [`SeaSurfaceParams::stable_column`]
    /// asks for it, the cell upwells (`δ_i > 0`) and its water `θ_i` is
    /// colder than `T_ref,i = T_d + (T_ref,i − T_d)`, strictly, so that a
    /// model whose upwelled water is nowhere warmer than its mixed layer is
    /// the model without the stable column, bit for bit; from `T_ref,i`
    /// otherwise. Under full ice `θ_i = T_fz`.
    fn upwelled(&self, month: usize, i: usize, t_k: f64) -> Upwelled {
        let Some(o) = self
            .overturning
            .as_ref()
            .filter(|_| self.params.stable_column)
        else {
            return Upwelled::Reference;
        };
        // The divergences are finite (checked when the model is built).
        if o.divergence[month][i] <= 0.0 {
            return Upwelled::Reference;
        }
        let excess = o.reference.as_ref().map_or(0.0, |r| r.excess_k[i]);
        if self.water_k(t_k) < self.deep_water_k + excess {
            Upwelled::Own
        } else {
            Upwelled::Reference
        }
    }

    /// The coupling of cell `i` in month `month` whose upwelled water is
    /// `upwelled` (module documentation, "The stable column"): the month's
    /// `c_i = u_i − δ_i`, or `−δ_i` where the water rises at the mixed
    /// layer's own temperature (`u_i (θ_i − T*_i)` vanishes).
    fn coupling_in(&self, month: usize, i: usize, upwelled: Upwelled) -> f64 {
        match (upwelled, &self.overturning) {
            (Upwelled::Own, Some(o)) => -o.divergence[month][i],
            _ => self.upwelling_coupling[month][i],
        }
    }

    /// The reference heat `r_i = u_i (T_ref,i − T_d)` of cell `i` in month
    /// `month` that its upwelled water `upwelled` leaves out (module
    /// documentation, "The stable column"): all of it where the water rises
    /// at the mixed layer's own temperature, taken off the row's constant
    /// ([`divergence_heat`](Self::divergence_heat), `δ_i T_d + r_i`) and the
    /// deep ocean's ([`deep_heat`](Self::deep_heat)); 0 where it rises from
    /// `T_ref,i`, so that both stay bit for bit.
    fn dropped_heat(&self, month: usize, i: usize, upwelled: Upwelled) -> f64 {
        match upwelled {
            Upwelled::Reference => 0.0,
            Upwelled::Own => self
                .overturning
                .as_ref()
                .and_then(|o| o.reference.as_ref())
                .map_or(0.0, |r| r.months[month][i]),
        }
    }

    /// `T_d`, the temperature of the deep water from which the upwelled
    /// water of the Ekman overturning rises (K; module documentation, "The
    /// deep water"; ticket M4-44): that of
    /// [`with_overturning_and_deep_water`](Self::with_overturning_and_deep_water),
    /// `T_fz` with the coastal upwelling of [`new`](Self::new) and by default.
    pub fn deep_water_k(&self) -> f64 {
        self.deep_water_k
    }

    /// The thermocline and its water's temperature `T_th` (K) of
    /// [`with_thermocline`](Self::with_thermocline) (module documentation,
    /// "The thermocline"; ticket M4-41), none without it.
    pub fn thermocline(&self) -> Option<(&Thermocline, f64)> {
        self.thermocline.as_ref().map(|(t, t_th)| (t, *t_th))
    }

    /// The energy balance.
    pub fn balance(&self) -> &EnergyBalance {
        &self.balance
    }

    /// The parameters.
    pub fn params(&self) -> &SeaSurfaceParams {
        &self.params
    }

    /// The number of cells.
    pub fn len(&self) -> usize {
        self.balance.len()
    }

    /// Whether there are no cells.
    pub fn is_empty(&self) -> bool {
        self.balance.is_empty()
    }

    /// The number of values of a state of the model: one per cell, with a
    /// mixed layer one more per ocean cell, its air node (module
    /// documentation, "The mixed layer"), and with the ice's thickness one
    /// more again, its ice node ("The ice's thickness"; ticket M4-70).
    pub fn state_len(&self) -> usize {
        self.two_layer.as_ref().map_or(self.len(), TwoLayer::len)
    }

    /// The index in a state of the air node of cell `i`: none on land or
    /// with a single layer (module documentation, "The mixed layer").
    ///
    /// # Panics
    ///
    /// If `i` is not a cell.
    pub fn air_node(&self, i: usize) -> Option<usize> {
        assert!(i < self.len(), "cell {i} of {}", self.len());
        self.two_layer.as_ref().and_then(|two| two.air_of(i))
    }

    /// The state with each cell at `cells_k` (K, one per cell) and, with a
    /// mixed layer, each air node at its cell's temperature and each ice
    /// node at 0, no ice beyond the ramp's (module documentation, "The ice's
    /// thickness").
    ///
    /// # Panics
    ///
    /// If `cells_k` does not hold one value per cell.
    pub fn state_of(&self, cells_k: &[f64]) -> Vec<f64> {
        assert_eq!(cells_k.len(), self.len(), "one temperature per cell");
        if self.two_layer.is_some() {
            self.two_layer_state(cells_k)
        } else {
            cells_k.to_vec()
        }
    }

    /// The upwelling of each month (m³/s per cell): the coastal upwelling
    /// of [`new`](Self::new), or with the Ekman overturning the positive
    /// part of the divergence of the surface layer's transport (module
    /// documentation, "The Ekman overturning").
    pub fn upwelling_m3_s(&self) -> &[Vec<f64>; MONTHS] {
        &self.upwelling_m3_s
    }

    /// The advective heat flux (W) out of each cell through each of its
    /// Voronoi edges for the temperatures `temperature_k` (K), per CSR
    /// entry in the order of [`SphereGrid::neighbors`]:
    /// `ρ_w c_w Q_e T_up(e)`, with the temperature of the cell the water
    /// comes from; with the Ekman overturning the annual-mean transport of
    /// the surface layer, `ρ_w c_w (Q_e + F̄_e) T_up(e)` (module
    /// documentation, "The Ekman overturning"). The flux of an edge is the
    /// same from both sides with the opposite sign, bit for bit, so the
    /// fluxes of a closed basin sum to zero.
    ///
    /// # Panics
    ///
    /// If `temperature_k` does not hold one value per cell.
    pub fn advective_heat_flux_w(&self, temperature_k: &[f64]) -> Vec<f64> {
        let n = self.len();
        assert_eq!(temperature_k.len(), n, "one temperature per cell");
        let mut flux_w = Vec::with_capacity(self.neighbors.len());
        for i in 0..n {
            for k in self.offsets[i] as usize..self.offsets[i + 1] as usize {
                let q = self.heat_flow_w_k[k];
                let upwind = if q > 0.0 {
                    temperature_k[i]
                } else {
                    temperature_k[self.neighbors[k] as usize]
                };
                flux_w.push(q * self.water_k(upwind));
            }
        }
        flux_w
    }

    /// The ocean's annual-mean heat convergence of each cell (W) at the
    /// monthly sea-level temperatures `months_k` (K, one per cell: the
    /// cells' means, the surface nodes' with the mixed layer, as
    /// [`Temperature::sea_level_k`]): in each month, at the water
    /// temperatures `θ = max(T, T_fz)`, the heat the currents (and with the
    /// Ekman overturning the surface layer's transport) bring in less what
    /// they carry out, `−Σ_e q_e θ_up(e)`; the vertical exchange,
    /// `−c_i (θ_i − T_d) + δ_i T_d` (the upwelling `−u_i (θ_i − T_fz)`
    /// without the overturning); the return of the deep ocean's heat,
    /// `s_i Σ_j [c_j (θ_j − T_d) − δ_j T_d]` (module documentation, "The
    /// Ekman overturning", with the deep water's `T_d`, "The deep water");
    /// and the lateral mixing's, `Σ_j e_ij (θ_j − θ_i)` ("The lateral
    /// mixing"; ticket M4-54); times `R²`, averaged over the months; with the
    /// stable column each cell's coupling and reference heat those of its
    /// upwelled water at the month's mean ("The stable column"; ticket
    /// M4-58). It is 0 on land and sums to 0 over the planet up to rounding.
    /// [`northward_heat_transport_w`] gives the northward transport it
    /// implies. For a month's transports it is linear in `θ`, so at the
    /// monthly means it is the mean over the month's sub-steps but for the
    /// ends of the trapezoidal mean, the kink of `θ` at `T_fz` and, with the
    /// stable column, that of the upwelled water at `T_ref,i`.
    ///
    /// # Panics
    ///
    /// If a month does not hold one temperature per cell.
    pub fn ocean_heat_convergence_w(&self, months_k: &[Vec<f64>; MONTHS]) -> Vec<f64> {
        let n = self.len();
        for month in months_k {
            assert_eq!(month.len(), n, "one temperature per cell");
        }
        let t_d = self.deep_water_k;
        let r2 = self.radius_m * self.radius_m;
        let mut convergence_w = vec![0.0; n];
        for (month, temperature_k) in months_k.iter().enumerate() {
            let water: Vec<f64> = temperature_k.iter().map(|&t| self.water_k(t)).collect();
            let advection = self.month_advection(month);
            // With the stable column, the water each cell's upwelling brings
            // at the month's mean (module documentation, "The stable
            // column"), and the couplings it gives.
            let upwelled: Vec<Upwelled> = (0..n)
                .map(|i| self.upwelled(month, i, temperature_k[i]))
                .collect();
            let c: Vec<f64> = (0..n)
                .map(|i| self.coupling_in(month, i, upwelled[i]))
                .collect();
            let divergence = self.overturning.as_ref().map(|o| &o.divergence[month]);
            let delta = |i: usize| divergence.map_or(0.0, |d| d[i]);
            // With the thermocline, the upwelled water's heat beyond `T_d`
            // (module documentation, "The thermocline"), of the cells whose
            // water rises from `T_ref,i`.
            let months = self
                .overturning
                .as_ref()
                .and_then(|o| o.reference.as_ref())
                .map(|r| &r.months[month]);
            let reference = |i: usize| match (months, upwelled[i]) {
                (Some(r), Upwelled::Reference) => Some(r[i]),
                _ => None,
            };
            let mut deep = 0.0;
            for i in 0..n {
                deep += match reference(i) {
                    None => c[i] * (water[i] - t_d) - delta(i) * t_d,
                    Some(r) => c[i] * (water[i] - t_d) - delta(i) * t_d - r,
                };
            }
            for (i, total) in convergence_w.iter_mut().enumerate() {
                let mut x = 0.0;
                for k in self.offsets[i] as usize..self.offsets[i + 1] as usize {
                    let q = advection[k];
                    let upwind = if q > 0.0 {
                        water[i]
                    } else {
                        water[self.neighbors[k] as usize]
                    };
                    x -= q * upwind;
                    if !self.exchange.is_empty() {
                        x -= self.exchange[k] * (water[i] - water[self.neighbors[k] as usize]);
                    }
                }
                x += match reference(i) {
                    None => delta(i) * t_d - c[i] * (water[i] - t_d) + self.share[i] * deep,
                    Some(r) => delta(i) * t_d - c[i] * (water[i] - t_d) + r + self.share[i] * deep,
                };
                *total += x * r2;
            }
        }
        for x in &mut convergence_w {
            *x /= MONTHS as f64;
        }
        debug_assert!(convergence_w.iter().all(|x| x.is_finite()));
        convergence_w
    }

    /// `θ(T)`, the temperature of the water of a cell whose sea-level
    /// temperature is `T` (K): `T`, or `T_fz` where the cell is colder, its
    /// water at the freezing point under its ice (module documentation,
    /// "The model").
    fn water_k(&self, temperature_k: f64) -> f64 {
        let freezing = self.params.freezing_temperature_k;
        if temperature_k < freezing {
            freezing
        } else {
            temperature_k
        }
    }

    /// The diffusion, the advection and the lateral mixing of
    /// [`Self::operator`] with the advection and the mixing of the water of
    /// the cells `frozen` (whose water lies at `T_fz` under their ice) taken
    /// out of the matrix: their outflow off their diagonal and their inflow
    /// into their neighbours off the neighbours' rows (the constants `q_e
    /// T_fz` and `e_ij T_fz` go to the right-hand side,
    /// [`Self::frozen_inflow`]); and, with `factors`, the diffusion
    /// of each edge multiplied by the harmonic mean of its two cells'
    /// shares of the transport under the winter inversion (ticket M4-28,
    /// as [`crate::operators::Laplacian::matrix_with_factors`]), the
    /// advection unchanged. The same arithmetic as [`Self::new`] for every
    /// other entry, so with no cell frozen and no factors it is the
    /// operator, bit for bit.
    fn operator_with(
        &self,
        month: usize,
        frozen: &[bool],
        factors: Option<&[f64]>,
    ) -> SparseMatrix {
        let n = self.len();
        let advection = self.month_advection(month);
        let d = self.balance.params().diffusion_w_m2_k;
        let laplacian = self.balance.laplacian();
        let mut diagonal = Vec::with_capacity(n);
        let mut rows: Vec<Vec<(u32, f64)>> = Vec::with_capacity(n);
        for i in 0..n {
            let w = laplacian.weights(i as u32);
            let mut sum = 0.0;
            let mut row = Vec::with_capacity(w.len());
            for (s, k) in (self.offsets[i] as usize..self.offsets[i + 1] as usize).enumerate() {
                let q = advection[k];
                let j = self.neighbors[k];
                let conductance = match factors {
                    None => d * w[s],
                    Some(g) => {
                        let (gi, gj) = (g[i], g[j as usize]);
                        d * w[s] * (2.0 * gi * gj / (gi + gj))
                    }
                };
                sum += conductance;
                let mut off = -conductance;
                if q > 0.0 {
                    if !frozen[i] {
                        sum += q;
                    }
                } else if !frozen[j as usize] {
                    off += q;
                }
                // The lateral mixing, with the advection's masks.
                if !self.exchange.is_empty() {
                    let e = self.exchange[k];
                    if !frozen[i] {
                        sum += e;
                    }
                    if !frozen[j as usize] {
                        off -= e;
                    }
                }
                row.push((j, off));
            }
            row.sort_by_key(|e| e.0);
            diagonal.push(sum);
            rows.push(row);
        }
        SparseMatrix::from_rows(diagonal, &rows)
    }

    /// The advective heat of the water of the cells `frozen` at `T_fz` in
    /// the row of cell `i`, `−Σ_e q_e T_fz` over the edges of `i` out of a
    /// frozen `i` and into `i` from a frozen neighbour (in CSR order), and
    /// the lateral mixing's, `−Σ_j e_ij T_fz` of a frozen `i` and `+e_ij T_fz`
    /// of each frozen neighbour (in CSR order, after the advection's; module
    /// documentation, "The lateral mixing"), for the right-hand side.
    fn frozen_inflow(&self, month: usize, i: usize, frozen: &[bool]) -> f64 {
        let freezing = self.params.freezing_temperature_k;
        let entries = self.offsets[i] as usize..self.offsets[i + 1] as usize;
        let advection = &self.month_advection(month)[entries.clone()];
        let mut sum = 0.0;
        for (&q, &j) in advection.iter().zip(&self.neighbors[entries.clone()]) {
            if (q > 0.0 && frozen[i]) || (q < 0.0 && frozen[j as usize]) {
                sum -= q * freezing;
            }
        }
        // The lateral mixing's exchange with the water at `T_fz` of a frozen
        // cell and of its frozen neighbours.
        if !self.exchange.is_empty() {
            for k in entries {
                let e = self.exchange[k];
                let j = self.neighbors[k] as usize;
                if frozen[i] {
                    sum -= e * freezing;
                }
                if frozen[j] {
                    sum += e * freezing;
                }
            }
        }
        sum
    }

    /// The matrix with the masses `mass` and the upwelling couplings `u` on
    /// its diagonal, besides the diffusion and the advection.
    fn matrix(&self, mass: &[f64], u: &[f64]) -> SparseMatrix {
        with_couplings(&self.operator, mass, u)
    }

    /// The multigrid of the matrix with the masses `mass` and the
    /// upwelling couplings `u`, with the prolongators of the energy
    /// balance's `mass + D L`: the warm start's and the correction's.
    fn multigrid(&self, mass: &[f64], u: &[f64]) -> Multigrid {
        let symmetric = self.balance.diffusion_multigrid(mass);
        Multigrid::with_fallbacks(self.matrix(mass, u), &symmetric)
    }

    /// Whether the upwelling couplings `u` return heat: some cell upwells
    /// and the planet has an ocean.
    fn returns_heat(&self, u: &[f64]) -> bool {
        !(u.iter().all(|&x| x == 0.0) || self.share.iter().all(|&s| s == 0.0))
    }

    /// `z = A⁻¹ s` for the matrix `matrix` with the upwelling couplings `u`
    /// (preconditioned by `multigrid`, from zero), or nothing where there is
    /// no upwelling or no ocean, or where its solve does not converge with
    /// the fallbacks (ticket M4-42; [`solve_with_return`](Self::solve_with_return)
    /// then returns the heat inside BiCGSTAB).
    fn return_vector(&self, matrix: &SparseMatrix, multigrid: &Multigrid, u: &[f64]) -> Vec<f64> {
        if !self.returns_heat(u) {
            return Vec::new();
        }
        let mut z = vec![0.0; self.len()];
        let solve = multigrid::bicgstab_with_fallbacks(
            (matrix, multigrid),
            None,
            &self.share,
            (RETURN_TOLERANCE, [SOLVER_MAX_ITERATIONS; 3]),
            &mut z,
        );
        if solve.converged() { z } else { Vec::new() }
    }

    /// Solves the system of `matrix` (masses `mass`, upwelling couplings
    /// `u`), preconditioned by `multigrid`, with the return of the upwelled
    /// heat for the right-hand side `rhs` (which holds `u_i T_d`, and with
    /// the Ekman overturning `δ_i T_d`), starting from and into `values`
    /// (module documentation, "Time stepping"); `deep` is the deep ocean's
    /// constant `Σ δ_i T_d` of the Ekman overturning ("The Ekman
    /// overturning"), with the heat a warm deep water brings to the frozen
    /// cells ("The deep water"). `T_d` is `T_fz` but with a warmer deep
    /// water. Where `z` is empty although the cells return heat (its
    /// solve did not converge, ticket M4-42), the return is solved inside
    /// BiCGSTAB instead ([`solve_iced`](Self::solve_iced)).
    fn solve_with_return(
        &self,
        (matrix, multigrid): (&SparseMatrix, &Multigrid),
        mass: &[f64],
        (u, deep): (&[f64], Option<f64>),
        z: &[f64],
        rhs: &mut [f64],
        values: &mut [f64],
    ) -> Solve {
        if z.is_empty() && self.returns_heat(u) {
            return self.solve_iced((matrix, multigrid), (u, deep), rhs, values);
        }
        let n = self.len();
        if !z.is_empty() {
            let mut total = 0.0;
            for &x in u {
                total += x;
            }
            let mut returned = total * self.deep_water_k;
            if let Some(deep) = deep {
                returned += deep;
            }
            for (r, s) in rhs.iter_mut().zip(&self.share) {
                *r -= s * returned;
            }
        }
        let solve = multigrid::bicgstab_with_fallbacks(
            (matrix, multigrid),
            None,
            rhs,
            (SOLVER_TOLERANCE, [SOLVER_MAX_ITERATIONS; 3]),
            values,
        );
        // An unconverged solve keeps its start (ticket M4-42), which the
        // return does not move.
        if !z.is_empty() && solve.converged() {
            let (mut uy, mut denominator) = (0.0, 0.0);
            for i in 0..n {
                uy += u[i] * values[i];
                denominator += mass[i] * z[i];
            }
            let factor = uy / denominator;
            for (x, &zi) in values.iter_mut().zip(z) {
                *x += zi * factor;
            }
        }
        solve
    }

    /// Solves the system of `matrix` under ice (upwelling couplings `u`),
    /// preconditioned by `multigrid`, with the return of the upwelled heat
    /// inside BiCGSTAB, whose operator is `A − s uᵀ`
    /// ([`multigrid::bicgstab_rank_one`]; module documentation, "Time
    /// stepping"), for the right-hand side `rhs` (which holds `u_i T_d`),
    /// starting from and into `values`; `deep` as for
    /// [`solve_with_return`](Self::solve_with_return).
    fn solve_iced(
        &self,
        (matrix, multigrid): (&SparseMatrix, &Multigrid),
        (u, deep): (&[f64], Option<f64>),
        rhs: &mut [f64],
        values: &mut [f64],
    ) -> Solve {
        if !self.returns_heat(u) {
            return multigrid::bicgstab_with_fallbacks(
                (matrix, multigrid),
                None,
                rhs,
                (SOLVER_TOLERANCE, [SOLVER_MAX_ITERATIONS; 3]),
                values,
            );
        }
        let mut total = 0.0;
        for &x in u {
            total += x;
        }
        let mut returned = total * self.deep_water_k;
        if let Some(deep) = deep {
            returned += deep;
        }
        for (r, s) in rhs.iter_mut().zip(&self.share) {
            *r -= s * returned;
        }
        multigrid::bicgstab_with_fallbacks(
            (matrix, multigrid),
            Some((&self.share, u)),
            rhs,
            (SOLVER_TOLERANCE, [SOLVER_MAX_ITERATIONS; 3]),
            values,
        )
    }

    /// One sub-step of month `month` (0 to 11) from the sea-level
    /// temperatures `temperature_k` (K), in place, under the insolation
    /// `insolation_w_m2` (W/m², one per cell): the implicit step of the
    /// module documentation ("Time stepping"). With the mixed layer
    /// `temperature_k` is the state of the two layers, the cells, then the
    /// air nodes and, with the sea ice's thickness, the ice nodes
    /// ([`state_len`](Self::state_len) values; module documentation, "The
    /// mixed layer" and "The ice's thickness"). Returns its global energy
    /// budget.
    ///
    /// # Panics
    ///
    /// If `month` is not below 12, or the temperatures do not hold one value
    /// per cell (per node of the state with the mixed layer) or the
    /// insolation one per cell.
    pub fn substep(
        &self,
        month: usize,
        temperature_k: &mut [f64],
        insolation_w_m2: &[f64],
    ) -> SeaSurfaceBudget {
        assert!(month < MONTHS, "a month is 0 to 11, got {month}");
        if let Some(two) = &self.two_layer {
            let operator = two.month_operator(self, month);
            return self.step_two_layer(
                month,
                temperature_k,
                insolation_w_m2,
                &operator,
                (&mut None, None),
            );
        }
        let operator = self.month_operator(month);
        let matrix = with_couplings(&operator, &self.step_mass, &self.upwelling_coupling[month]);
        self.step(
            (&operator, &matrix),
            month,
            temperature_k,
            insolation_w_m2,
            (&mut None, None),
        )
    }

    /// [`substep`](Self::substep) with the month's operator `operator`
    /// ([`month_operator`](Self::month_operator)) and its matrix `matrix`,
    /// that of open water: Newton's method on the pieces of the enthalpy and
    /// the state of the water (module documentation, "Time stepping").
    fn step(
        &self,
        (operator, matrix): (&SparseMatrix, &SparseMatrix),
        month: usize,
        temperature_k: &mut [f64],
        insolation_w_m2: &[f64],
        (system, guess): (&mut Option<IcedSystem>, Option<&[f64]>),
    ) -> SeaSurfaceBudget {
        let n = self.len();
        assert_eq!(temperature_k.len(), n, "one temperature per cell");
        assert_eq!(insolation_w_m2.len(), n, "one insolation per cell");
        let balance = &self.balance;
        let p = balance.params();
        let (a, b) = (p.olr_at_freezing_w_m2, p.olr_slope_w_m2_k);
        let dt = balance.substep_s();
        let areas = balance.areas_sr();
        let ocean = balance.ocean();
        let u = &self.upwelling_coupling[month];
        let t_fz = self.params.freezing_temperature_k;
        let t_d = self.deep_water_k;
        let warm = self.warm_deep_water_k();
        let albedos = balance.albedos(month, temperature_k);
        let mut absorbed = Vec::with_capacity(n);
        for i in 0..n {
            absorbed.push(insolation_w_m2[i] * (1.0 - albedos[i]));
        }
        let before = temperature_k.to_vec();
        let factors = balance.inversion_factors(&before, &absorbed);
        // The ice sheets' surfaces emit as cold (ticket M4-69; none at sea).
        let inverted = balance.inversion_emission_w_m2(&before, &absorbed);
        let frozen_into = |t: &[f64], out: &mut Vec<bool>| {
            out.clear();
            out.extend((0..n).map(|i| ocean[i] && t[i] < t_fz));
        };
        let mut start = Vec::with_capacity(n);
        balance.pieces_into(&before, &mut start);
        let mut pieces = start.clone();
        let mut frozen = Vec::with_capacity(n);
        frozen_into(&before, &mut frozen);
        // The water each cell's upwelling brings (module documentation, "The
        // stable column").
        let upwelled_into = |t: &[f64], out: &mut Vec<Upwelled>| {
            out.clear();
            out.extend((0..n).map(|i| self.upwelled(month, i, t[i])));
        };
        let mut upwelled = Vec::with_capacity(n);
        upwelled_into(&before, &mut upwelled);
        let (mut next_pieces, mut next_frozen) = (Vec::with_capacity(n), Vec::with_capacity(n));
        let mut next_upwelled = Vec::with_capacity(n);
        if let Some(guess) = guess {
            balance.pieces_into(guess, &mut next_pieces);
            frozen_into(guess, &mut next_frozen);
            upwelled_into(guess, &mut next_upwelled);
            if next_pieces != pieces || next_frozen != frozen || next_upwelled != upwelled {
                core::mem::swap(&mut pieces, &mut next_pieces);
                core::mem::swap(&mut frozen, &mut next_frozen);
                core::mem::swap(&mut upwelled, &mut next_upwelled);
                temperature_k.copy_from_slice(guess);
            }
        }
        let mut rhs = vec![0.0; n];
        let mut couplings = vec![0.0; n];
        let mut iterations = 0;
        // The deep ocean's constant, with the heat that a deep water warmer
        // than `T_fz` brings to the frozen cells (module documentation, "The
        // deep water").
        let mut deep;
        let (solve, settled) = loop {
            iterations += 1;
            let any_frozen = frozen.iter().any(|&f| f);
            let plain = factors.is_none()
                && !any_frozen
                && pieces.iter().all(|&q| q == Piece::Open)
                && upwelled.iter().all(|&w| w == Upwelled::Reference);
            // The reference heat the water rising at its own temperature
            // leaves out of the deep ocean's constant.
            let mut dropped = 0.0;
            for i in 0..n {
                couplings[i] = if frozen[i] {
                    0.0
                } else {
                    self.coupling_in(month, i, upwelled[i])
                };
                let c = balance.capacity_in(i, pieces[i]);
                let stored = balance.storage_term(
                    i,
                    (start[i], before[i]),
                    (pieces[i], temperature_k[i]),
                    c,
                );
                let mut source = stored / dt + absorbed[i] - a + b * ZERO_CELSIUS_K;
                if let Some(cut) = &inverted {
                    source += cut[i];
                }
                rhs[i] = areas[i] * source + couplings[i] * t_d;
                if any_frozen {
                    rhs[i] += self.frozen_inflow(month, i, &frozen);
                }
                if let Some(heat) = self.divergence_heat(Some(month), i) {
                    let r = self.dropped_heat(month, i, upwelled[i]);
                    rhs[i] += heat - r;
                    dropped += r;
                }
            }
            deep = self.deep_heat(Some(month)).map(|d| d - dropped);
            if let (Some(excess), true) = (warm, any_frozen) {
                let mut brought = 0.0;
                for i in 0..n {
                    if frozen[i] {
                        let c = self.coupling_in(month, i, upwelled[i]);
                        rhs[i] += c * excess;
                        brought += c * excess;
                    }
                }
                deep = deep.map(|d| d + brought);
            }
            let solve = if plain {
                let z = self.open_return(month);
                self.solve_with_return(
                    (matrix, &self.step_multigrid),
                    &self.step_mass,
                    (u, deep),
                    z,
                    &mut rhs,
                    temperature_k,
                )
            } else {
                let decoupled = factors.is_some();
                let same = |s: &IcedSystem| {
                    !decoupled
                        && !s.decoupled
                        && s.pieces == pieces
                        && s.frozen == frozen
                        && s.upwelled == upwelled
                };
                let mut own = None;
                if !system.as_ref().is_some_and(same) {
                    // The iteration's own matrix.
                    let masked;
                    let operator = if any_frozen || factors.is_some() {
                        masked = self.operator_with(month, &frozen, factors.as_deref());
                        &masked
                    } else {
                        operator
                    };
                    let base = operator.diagonal();
                    let matrix = operator.with_diagonal(
                        (0..n)
                            .map(|i| {
                                base[i]
                                    + areas[i] * (balance.capacity_in(i, pieces[i]) / dt + b)
                                    + couplings[i]
                            })
                            .collect(),
                    );
                    if system.is_none() {
                        *system = Some(IcedSystem {
                            pieces: pieces.clone(),
                            frozen: frozen.clone(),
                            upwelled: upwelled.clone(),
                            decoupled,
                            multigrid: Multigrid::with_fallbacks(
                                matrix,
                                self.balance.step_multigrid(),
                            ),
                        });
                    } else {
                        own = Some(matrix);
                    }
                }
                let kept = &system.as_ref().expect("the system was just made").multigrid;
                let matrix = own.as_ref().unwrap_or(kept.matrix());
                self.solve_iced((matrix, kept), (&couplings, deep), &mut rhs, temperature_k)
            };
            // A solve that none of its fallbacks converged has kept its
            // start (ticket M4-42): the sub-step stops there, unsettled.
            if !solve.converged() {
                break (solve, false);
            }
            balance.pieces_into(temperature_k, &mut next_pieces);
            frozen_into(temperature_k, &mut next_frozen);
            upwelled_into(temperature_k, &mut next_upwelled);
            if next_pieces == pieces && next_frozen == frozen && next_upwelled == upwelled {
                break (solve, true);
            }
            if iterations >= ENTHALPY_ITERATIONS {
                break (solve, false);
            }
            core::mem::swap(&mut pieces, &mut next_pieces);
            core::mem::swap(&mut frozen, &mut next_frozen);
            core::mem::swap(&mut upwelled, &mut next_upwelled);
        };
        let (mut area, mut gained, mut emitted, mut stored, mut upwelled) =
            (0.0, 0.0, 0.0, 0.0, 0.0);
        for i in 0..n {
            let s = areas[i];
            area += s;
            gained += s * absorbed[i];
            emitted += s * (a + b * (temperature_k[i] - ZERO_CELSIUS_K));
            if let Some(cut) = &inverted {
                emitted -= s * cut[i];
            }
            stored += s * balance.stored_j_m2(i, before[i], temperature_k[i]) / dt;
            upwelled += couplings[i] * (temperature_k[i] - t_d);
        }
        if let Some(deep) = deep {
            upwelled -= deep;
        }
        debug_assert!(
            temperature_k.iter().all(|t| t.is_finite()),
            "a temperature is not finite"
        );
        SeaSurfaceBudget {
            absorbed_w_m2: gained / area,
            emitted_w_m2: emitted / area,
            storage_w_m2: stored / area,
            upwelling_w_m2: upwelled / area,
            exchanged_w_m2: 0.0,
            solve,
            iterations,
            settled,
        }
    }

    /// The hierarchy that preconditions the frozen sub-steps
    /// ([`frozen_substep`](Self::frozen_substep)) of the frozen seas
    /// `frozen`: the energy balance's ([`EnergyBalance::frozen_hierarchy`]);
    /// with the mixed layer that of the frozen nodes' rows of the two layers'
    /// symmetric sub-step matrix of open water (ticket M4-38).
    pub(crate) fn frozen_hierarchy(&self, frozen: &FrozenSeas) -> Multigrid {
        if self.two_layer.is_some() {
            self.frozen_hierarchy_two_layer(frozen)
        } else {
            self.balance.frozen_hierarchy(frozen)
        }
    }

    /// One sub-step of the frozen seas `frozen` alone (module documentation,
    /// "The periodic state"; ticket M4-33): the implicit step of
    /// [`substep`](Self::substep) restricted to their rows, as the energy
    /// balance's [`EnergyBalance::frozen_substep`], from their sea-level
    /// temperatures `values` (K, in their order, in place), the other cells
    /// at `step.around_k` (every cell at the sub-step's start and at its
    /// end; the frozen seas' entries are not read) as Dirichlet values: the
    /// diffusion towards another cell at its end on the right-hand side,
    /// with the shares of the winter inversion at the start; the water that
    /// another cell's current brings in at its end's water temperature
    /// `θ(T_j)` on the right-hand side, the frozen seas' own inflow and
    /// outflow in the matrix (or at `T_fz` on the right-hand side where the
    /// water lies under full ice); their upwelling on the diagonal; and the
    /// return of the upwelled heat, the other cells' part at their ends on
    /// the right-hand side and the frozen seas' own the rank-one term of
    /// [`multigrid::bicgstab_rank_one`]. Newton's method on the frozen seas'
    /// pieces of the enthalpy and the states of their water as the
    /// sub-step's, from those of `step.guess` where they differ from the
    /// start's, each solve BiCGSTAB preconditioned by the month's hierarchy
    /// in `systems.1`, made by its first iteration on the aggregates of
    /// `systems.0` ([`EnergyBalance::frozen_hierarchy`]) if it holds none.
    /// With the other cells at the values of the whole sub-step, its
    /// solution is the whole sub-step's on the frozen seas. Returns the
    /// Newton iterations and whether the pieces and the states of the water
    /// settled. With the mixed layer `frozen` holds the frozen nodes, the
    /// seas and their air nodes ([`FrozenSeasons::frozen_nodes`]), and the
    /// sub-step is that of the two layers restricted to their rows (module
    /// documentation, "The mixed layer"; ticket M4-38).
    ///
    /// # Panics
    ///
    /// As [`EnergyBalance::frozen_substep`].
    pub(crate) fn frozen_substep(
        &self,
        frozen: &FrozenSeas,
        (hierarchy, system): (&Multigrid, &mut Option<Multigrid>),
        step: FrozenStep<'_>,
        values: &mut [f64],
    ) -> (u32, bool) {
        if self.two_layer.is_some() {
            return self.frozen_substep_two_layer(frozen, (hierarchy, system), step, values);
        }
        let n = self.len();
        let m = frozen.len();
        let FrozenStep {
            month,
            insolation_w_m2,
            around_k: (around_start, around_end),
            guess,
        } = step;
        assert!(month < MONTHS, "a month is 0 to 11, got {month}");
        assert_eq!(values.len(), m, "one temperature per frozen sea");
        assert!(
            insolation_w_m2.len() == n && around_start.len() == n && around_end.len() == n,
            "one insolation and one temperature at each end per cell"
        );
        let balance = &self.balance;
        let p = balance.params();
        let (a, b) = (p.olr_at_freezing_w_m2, p.olr_slope_w_m2_k);
        let (d, dt) = (p.diffusion_w_m2_k, balance.substep_s());
        let areas = balance.areas_sr();
        let ocean = balance.ocean();
        let laplacian = balance.laplacian();
        let u = &self.upwelling_coupling[month];
        let t_fz = self.params.freezing_temperature_k;
        let cells = frozen.cells();
        let advection = self.month_advection(month);
        let absorbed: Vec<f64> = (0..m)
            .map(|l| {
                let i = cells[l];
                balance
                    .cell_sunlight(month, i, values[l], insolation_w_m2[i])
                    .1
            })
            .collect();
        let shares: Vec<f64> = (0..m)
            .map(|l| {
                let i = cells[l];
                balance.cell_share(month, i, values[l], insolation_w_m2[i])
            })
            .collect();
        // Each edge of a frozen sea, in CSR order: the neighbour's number
        // among the frozen seas (none for another cell), the transport
        // `D w_ij h_ij`, the advection `q_e` out of the sea and the lateral
        // mixing's exchange `e_ij`; towards another cell, that cell's end in
        // the diffusion, the water its current brings in and the water the
        // mixing exchanges, on the right-hand side.
        let mut edges: Vec<(Option<usize>, f64, f64, f64)> = Vec::new();
        let mut first_edge = Vec::with_capacity(m + 1);
        let mut boundary = Vec::with_capacity(m);
        for (l, &i) in cells.iter().enumerate() {
            first_edge.push(edges.len());
            let gi = shares[l];
            let weights = laplacian.weights(i as u32);
            let mut edge = 0.0;
            for (s, k) in (self.offsets[i] as usize..self.offsets[i + 1] as usize).enumerate() {
                let j = self.neighbors[k] as usize;
                let local = frozen.local(j);
                let gj = match local {
                    Some(k) => shares[k],
                    None => balance.cell_share(month, j, around_start[j], insolation_w_m2[j]),
                };
                let h = if gi >= 1.0 && gj >= 1.0 {
                    1.0
                } else {
                    2.0 * gi * gj / (gi + gj)
                };
                let conductance = d * weights[s] * h;
                let q = advection[k];
                let e = if self.exchange.is_empty() {
                    0.0
                } else {
                    self.exchange[k]
                };
                if local.is_none() {
                    edge += conductance * around_end[j];
                    if q < 0.0 {
                        edge -= q * self.water_k(around_end[j]);
                    }
                    if e != 0.0 {
                        edge += e * self.water_k(around_end[j]);
                    }
                }
                edges.push((local, conductance, q, e));
            }
            boundary.push(edge);
        }
        first_edge.push(edges.len());
        // The upwelled heat of the other cells at their ends, which the
        // return brings to the frozen seas, and the frozen seas' shares.
        let returns = self.returns_heat(u);
        let t_d = self.deep_water_k;
        let warm = self.warm_deep_water_k();
        // The water each cell's upwelling brings (module documentation, "The
        // stable column"): the other cells' at their ends, the frozen seas'
        // of each iteration below.
        let upwelled: Vec<Upwelled> = (0..n)
            .map(|k| self.upwelled(month, k, around_end[k]))
            .collect();
        let mut returned = 0.0;
        // The other cells' reference heat their water leaves out of the deep
        // ocean's constant.
        let mut others_dropped = 0.0;
        if returns {
            for k in 0..n {
                if frozen.local(k).is_none() {
                    returned += self.coupling_in(month, k, upwelled[k])
                        * (self.water_k(around_end[k]) - t_d);
                    others_dropped += self.dropped_heat(month, k, upwelled[k]);
                }
            }
        }
        let share: Vec<f64> = cells.iter().map(|&i| self.share[i]).collect();
        // With the Ekman overturning, the deep ocean's constant `Σ δ T_d`.
        let deep = self.deep_heat(Some(month)).map(|d| d - others_dropped);
        let piece_of = |l: usize, t: f64| {
            if ocean[cells[l]] {
                p.ocean_piece(t)
            } else {
                Piece::Open
            }
        };
        let iced_of = |l: usize, t: f64| ocean[cells[l]] && t < t_fz;
        let upwelled_of = |l: usize, t: f64| self.upwelled(month, cells[l], t);
        let before = values.to_vec();
        let start: Vec<Piece> = (0..m).map(|l| piece_of(l, before[l])).collect();
        let mut pieces = start.clone();
        let mut iced: Vec<bool> = (0..m).map(|l| iced_of(l, before[l])).collect();
        let mut own: Vec<Upwelled> = (0..m).map(|l| upwelled_of(l, before[l])).collect();
        if let Some(guess) = guess {
            assert_eq!(guess.len(), m, "one guess per frozen sea");
            let predicted: Vec<Piece> = (0..m).map(|l| piece_of(l, guess[l])).collect();
            let predicted_iced: Vec<bool> = (0..m).map(|l| iced_of(l, guess[l])).collect();
            let predicted_own: Vec<Upwelled> = (0..m).map(|l| upwelled_of(l, guess[l])).collect();
            if predicted != pieces || predicted_iced != iced || predicted_own != own {
                pieces = predicted;
                iced = predicted_iced;
                own = predicted_own;
                values.copy_from_slice(guess);
            }
        }
        let mut rhs = vec![0.0; m];
        let mut couplings = vec![0.0; m];
        let mut iterations = 0;
        let settled = loop {
            iterations += 1;
            let mut coupled = 0.0;
            // The heat a warm deep water brings to the seas under ice
            // (module documentation, "The deep water").
            let mut brought = 0.0;
            // The frozen seas' reference heat their water leaves out.
            let mut dropped = 0.0;
            for l in 0..m {
                let c = self.coupling_in(month, cells[l], own[l]);
                couplings[l] = if iced[l] { 0.0 } else { c };
                coupled += couplings[l];
                if let (Some(excess), true) = (warm, iced[l]) {
                    brought += c * excess;
                }
                dropped += self.dropped_heat(month, cells[l], own[l]);
            }
            let deep = deep.map(|d| d - dropped);
            let mut diagonal = Vec::with_capacity(m);
            let mut rows = Vec::with_capacity(m);
            for (l, &i) in cells.iter().enumerate() {
                let c = balance.capacity_in(i, pieces[l]);
                let stored =
                    balance.storage_term(i, (start[l], before[l]), (pieces[l], values[l]), c);
                let mut r = areas[i] * (stored / dt + absorbed[l] - a + b * ZERO_CELSIUS_K)
                    + boundary[l]
                    + couplings[l] * t_d;
                if let Some(heat) = self.divergence_heat(Some(month), i) {
                    r += heat - self.dropped_heat(month, i, own[l]);
                }
                if let (Some(excess), true) = (warm, iced[l]) {
                    r += self.coupling_in(month, i, own[l]) * excess;
                }
                let mut diag = areas[i] * (c / dt + b) + couplings[l];
                let mut row = Vec::with_capacity(first_edge[l + 1] - first_edge[l]);
                for &(local, conductance, q, e) in &edges[first_edge[l]..first_edge[l + 1]] {
                    diag += conductance;
                    // The outflow at the sea's own water temperature.
                    if q > 0.0 {
                        if iced[l] {
                            r -= q * t_fz;
                        } else {
                            diag += q;
                        }
                    }
                    // The mixing's exchange from the sea's own water.
                    if e != 0.0 {
                        if iced[l] {
                            r -= e * t_fz;
                        } else {
                            diag += e;
                        }
                    }
                    if let Some(k) = local {
                        let mut off = -conductance;
                        // The inflow from a frozen sea, at its water's.
                        if q < 0.0 {
                            if iced[k] {
                                r -= q * t_fz;
                            } else {
                                off += q;
                            }
                        }
                        // The exchange with a frozen sea's water.
                        if e != 0.0 {
                            if iced[k] {
                                r += e * t_fz;
                            } else {
                                off -= e;
                            }
                        }
                        // At most `MAX_CELLS` frozen seas, numbered from 0.
                        row.push((k as u32, off));
                    }
                }
                if returns {
                    let mut back = returned - coupled * t_d - deep.unwrap_or(0.0);
                    if warm.is_some() {
                        back -= brought;
                    }
                    r += share[l] * back;
                }
                row.sort_unstable_by_key(|e| e.0);
                rows.push(row);
                diagonal.push(diag);
                rhs[l] = r;
            }
            let matrix = SparseMatrix::from_rows(diagonal, &rows);
            let month_hierarchy =
                system.get_or_insert_with(|| Multigrid::with_fallbacks(matrix.clone(), hierarchy));
            let rank_one = (returns && couplings.iter().any(|&x| x != 0.0))
                .then_some((share.as_slice(), couplings.as_slice()));
            let solve = multigrid::bicgstab_with_fallbacks(
                (&matrix, month_hierarchy),
                rank_one,
                &rhs,
                (SOLVER_TOLERANCE, [SOLVER_MAX_ITERATIONS; 3]),
                values,
            );
            // Kept at its start where no fallback converged (ticket M4-42).
            if !solve.converged() {
                break false;
            }
            let next: Vec<Piece> = (0..m).map(|l| piece_of(l, values[l])).collect();
            let next_iced: Vec<bool> = (0..m).map(|l| iced_of(l, values[l])).collect();
            let next_own: Vec<Upwelled> = (0..m).map(|l| upwelled_of(l, values[l])).collect();
            if next == pieces && next_iced == iced && next_own == own {
                break true;
            }
            if iterations >= ENTHALPY_ITERATIONS {
                break false;
            }
            pieces = next;
            iced = next_iced;
            own = next_own;
        };
        debug_assert!(
            values.iter().all(|t| t.is_finite()),
            "a temperature is not finite"
        );
        (iterations, settled)
    }

    /// Month `month` (0 to 11) of four sub-steps from the sea-level
    /// temperatures `temperature_k` (K; with the mixed layer the state of
    /// the two layers, as [`substep`](Self::substep)), in place, under the
    /// month's mean insolation `insolation_w_m2` (W/m², one per cell).
    /// Returns the month's mean sea-level temperature of each cell (K), the
    /// trapezoidal mean of the values at the ends of the sub-steps, as the
    /// energy balance's.
    ///
    /// # Panics
    ///
    /// As [`substep`](Self::substep).
    pub fn month(
        &self,
        month: usize,
        temperature_k: &mut [f64],
        insolation_w_m2: &[f64],
    ) -> Vec<f64> {
        self.month_recording(month, temperature_k, insolation_w_m2, &mut [])
    }

    /// [`month`](Self::month), which also copies the temperatures at the
    /// start of its sub-steps into `starts` (K, sea level; none if it is
    /// empty), as [`EnergyBalance::month_recording`] does, for the balance
    /// step. `starts` is the record from the month's first sub-step to the
    /// year's last: before the month overwrites a start it predicts the
    /// sub-step's end from the year before's starts there
    /// (`energy_balance::year_before`; module documentation, "Time
    /// stepping"). The months of the same record, bit for bit; without the
    /// year before's starts (empty vectors) the same months as
    /// [`month`](Self::month).
    pub(crate) fn month_recording(
        &self,
        month: usize,
        temperature_k: &mut [f64],
        insolation_w_m2: &[f64],
        starts: &mut [Vec<f64>],
    ) -> Vec<f64> {
        assert!(month < MONTHS, "a month is 0 to 11, got {month}");
        energy_balance::check_starts(starts);
        if self.two_layer.is_some() {
            return self
                .month_two_layer(month, temperature_k, insolation_w_m2, starts)
                .0;
        }
        let operator = self.month_operator(month);
        let matrix = with_couplings(&operator, &self.step_mass, &self.upwelling_coupling[month]);
        let steps = energy_balance::SUBSTEPS_PER_MONTH;
        let mut sum: Vec<f64> = temperature_k.iter().map(|t| 0.5 * t).collect();
        // The month's hierarchy under ice or the winter inversion, and the
        // start of the sub-step before, whose change predicts the next
        // one's pieces where the year before has no prediction.
        let mut system = None;
        let mut previous: Option<Vec<f64>> = None;
        for step in 0..steps {
            let guess = energy_balance::year_before(starts, step, temperature_k).or_else(|| {
                previous
                    .as_ref()
                    .map(|p| energy_balance::extrapolate(p, temperature_k))
            });
            if let Some(start) = starts.get_mut(step) {
                start.clear();
                start.extend_from_slice(temperature_k);
            }
            previous = Some(temperature_k.to_vec());
            self.step(
                (&operator, &matrix),
                month,
                temperature_k,
                insolation_w_m2,
                (&mut system, guess.as_deref()),
            );
            let weight = if step + 1 == steps { 0.5 } else { 1.0 };
            for (s, &t) in sum.iter_mut().zip(temperature_k.iter()) {
                *s += weight * t;
            }
        }
        sum.iter().map(|s| s / steps as f64).collect()
    }

    /// [`month_recording`](Self::month_recording), which also gives with
    /// the mixed layer the month's sea-level air temperature of each cell
    /// (K): the trapezoidal mean of the ends of its sub-steps of the air node
    /// over the ocean and of the cell on land (module documentation, "The
    /// mixed layer"; ticket M4-35), and none with a single layer, whose air
    /// temperature is the cell's. The months of the same record and their
    /// means, bit for bit.
    pub(crate) fn month_with_air(
        &self,
        month: usize,
        temperature_k: &mut [f64],
        insolation_w_m2: &[f64],
        starts: &mut [Vec<f64>],
    ) -> (Vec<f64>, Option<Vec<f64>>) {
        if self.two_layer.is_some() {
            assert!(month < MONTHS, "a month is 0 to 11, got {month}");
            energy_balance::check_starts(starts);
            let (cells, air) = self.month_two_layer(month, temperature_k, insolation_w_m2, starts);
            (cells, Some(air))
        } else {
            let cells = self.month_recording(month, temperature_k, insolation_w_m2, starts);
            (cells, None)
        }
    }

    /// The warmest annual-mean steady state (K, sea level) with the
    /// currents and the annual-mean upwelling and its return: as
    /// [`EnergyBalance::warm_start`], the ice-free state and then the
    /// iteration with the ice–albedo feedback, with the operator of the
    /// sea surface (module documentation, "The periodic state"); with the
    /// mixed layer the state of the two layers, each air node at its cell's
    /// temperature.
    ///
    /// # Panics
    ///
    /// If a month of the insolation does not hold one value per cell.
    pub fn warm_start(&self, insolation_w_m2: &[Vec<f64>; MONTHS]) -> Vec<f64> {
        self.start_with(&self.annual_multigrid(), insolation_w_m2)
    }

    /// The start of a run with the multigrid `warm` of the annual operator:
    /// the warm start ([`warm_start_with`](Self::warm_start_with)) of the
    /// cells, with a mixed layer each air node at its cell's temperature
    /// (module documentation, "The mixed layer").
    fn start_with(&self, warm: &Multigrid, insolation_w_m2: &[Vec<f64>; MONTHS]) -> Vec<f64> {
        let cells = self.warm_start_with(warm, insolation_w_m2);
        if self.two_layer.is_some() {
            self.two_layer_state(&cells)
        } else {
            cells
        }
    }

    /// The multigrid of the annual operator `B a + D L + q + ū`, with the
    /// prolongators of the energy balance's `B a + D L`: the warm start's
    /// and the balance step's matrix (module documentation, "The periodic
    /// state").
    fn annual_multigrid(&self) -> Multigrid {
        let b = self.balance.params().olr_slope_w_m2_k;
        let mass: Vec<f64> = self.balance.areas_sr().iter().map(|s| s * b).collect();
        self.multigrid(&mass, &self.mean_upwelling_coupling)
    }

    /// [`warm_start`](Self::warm_start) with the multigrid `warm` of the
    /// annual operator ([`annual_multigrid`](Self::annual_multigrid)).
    fn warm_start_with(&self, warm: &Multigrid, insolation_w_m2: &[Vec<f64>; MONTHS]) -> Vec<f64> {
        self.balance.check_months(insolation_w_m2);
        let p = self.balance.params();
        let (a, b) = (p.olr_at_freezing_w_m2, p.olr_slope_w_m2_k);
        let n = self.len();
        let areas = self.balance.areas_sr();
        let u = &self.mean_upwelling_coupling;
        let t_d = self.deep_water_k;
        let mass: Vec<f64> = areas.iter().map(|s| s * b).collect();
        let matrix = warm.matrix();
        let z = self.return_vector(matrix, warm, u);
        let (free_w_m2, lost_w_m2) = self.balance.annual_sunlight_w_m2(insolation_w_m2);
        let mut temperature_k = Vec::with_capacity(n);
        let mut rhs = Vec::with_capacity(n);
        for i in 0..n {
            let absorbed = free_w_m2[i];
            let mut r = areas[i] * (absorbed - a + b * ZERO_CELSIUS_K) + u[i] * t_d;
            if let Some(heat) = self.divergence_heat(None, i) {
                r += heat;
            }
            rhs.push(r);
            temperature_k.push(ZERO_CELSIUS_K + (absorbed - a) / b);
        }
        self.solve_with_return(
            (matrix, warm),
            &mass,
            (u, self.deep_heat(None)),
            &z,
            &mut rhs,
            &mut temperature_k,
        );
        for _ in 0..WARM_START_ITERATIONS {
            let surface = self.balance.surface_temperature_k(&temperature_k);
            for i in 0..n {
                let absorbed = free_w_m2[i]
                    - p.ice_fraction(self.balance.ocean()[i], surface[i]) * lost_w_m2[i];
                rhs[i] = areas[i] * (absorbed - a + b * ZERO_CELSIUS_K) + u[i] * t_d;
                if let Some(heat) = self.divergence_heat(None, i) {
                    rhs[i] += heat;
                }
            }
            let before = temperature_k.clone();
            self.solve_with_return(
                (matrix, warm),
                &mass,
                (u, self.deep_heat(None)),
                &z,
                &mut rhs,
                &mut temperature_k,
            );
            if largest_difference_k(&before, &temperature_k) <= PERIODIC_TOLERANCE_K {
                break;
            }
        }
        debug_assert!(temperature_k.iter().all(|t| t.is_finite()));
        temperature_k
    }

    /// The balance step of the energy balance
    /// ([`EnergyBalance::periodic_state`]) with the advection and the
    /// annual-mean upwelling in its operator, `B a + D L + q + ū` (the
    /// multigrid `annual`, [`annual_multigrid`](Self::annual_multigrid)),
    /// solved by [`crate::multigrid::bicgstab_with_fallbacks`] (module
    /// documentation, "The periodic state" and "Time stepping", "The solver
    /// fallbacks").
    fn balance_step(
        &self,
        annual: &Multigrid,
        start: &[f64],
        temperature_k: &mut [f64],
        substeps: &[Vec<f64>],
        insolation_w_m2: &[Vec<f64>; MONTHS],
    ) -> u32 {
        balance_step(
            &self.balance,
            (annual, false),
            start,
            temperature_k,
            substeps,
            insolation_w_m2,
        )
    }

    /// The periodic state under the monthly-mean insolation
    /// `insolation_w_m2` (W/m², one `Vec` per month, cells in index order):
    /// the energy balance's driver with the sea surface's warm start,
    /// months and balance step (module documentation, "The periodic
    /// state").
    /// The surface temperature of an ocean cell is its sea-level
    /// temperature: that of the open water, or under ice that of the ice and
    /// the air above it, whose water lies at the freezing point, `max(T,
    /// T_fz)` (module documentation, "The model").
    ///
    /// # Panics
    ///
    /// If a month of the insolation does not hold one value per cell.
    pub fn periodic_state(&self, insolation_w_m2: &[Vec<f64>; MONTHS]) -> Temperature {
        self.periodic_state_with(insolation_w_m2, PERIODIC_TOLERANCE_K, MAX_YEARS)
    }

    /// [`periodic_state`](Self::periodic_state) to `tolerance_k` within
    /// `max_years`.
    pub(crate) fn periodic_state_with(
        &self,
        insolation_w_m2: &[Vec<f64>; MONTHS],
        tolerance_k: f64,
        max_years: u32,
    ) -> Temperature {
        energy_balance::periodic_run(self, insolation_w_m2, None, true, tolerance_k, max_years).0
    }
}

impl Seasons for SeaSurfaceModel {
    fn annual(&self) -> Multigrid {
        self.annual_multigrid()
    }

    fn start(&self, annual: &Multigrid, insolation_w_m2: &[Vec<f64>; MONTHS]) -> Vec<f64> {
        self.start_with(annual, insolation_w_m2)
    }

    fn step_month(
        &self,
        month: usize,
        temperature_k: &mut [f64],
        insolation_w_m2: &[f64],
        starts: &mut [Vec<f64>],
    ) -> Vec<f64> {
        self.month_recording(month, temperature_k, insolation_w_m2, starts)
    }

    fn balance_year(
        &self,
        annual: &Multigrid,
        start: &[f64],
        temperature_k: &mut [f64],
        substeps: &[Vec<f64>],
        insolation_w_m2: &[Vec<f64>; MONTHS],
    ) {
        if self.two_layer.is_some() {
            self.balance_two_layer(annual, start, temperature_k, substeps, insolation_w_m2);
        } else {
            self.balance_step(annual, start, temperature_k, substeps, insolation_w_m2);
        }
    }

    fn surface_k(&self, month: usize, sea_level_k: &[f64], insolation_w_m2: &[f64]) -> Vec<f64> {
        self.balance
            .month_surface_temperature_k(month, sea_level_k, insolation_w_m2)
    }

    fn partial_years(
        &self,
        annual: &Multigrid,
        record: (&[Vec<f64>], &[f64]),
        next: &mut [f64],
        insolation_w_m2: &[Vec<f64>; MONTHS],
        history: &mut PartialYearsHistory,
    ) -> u32 {
        run_partial_years(self, annual, record, next, insolation_w_m2, history)
    }

    fn ice_nodes(&self) -> core::ops::Range<usize> {
        match &self.two_layer {
            Some(two) if two.ice.is_some() => two.nodes()..two.len(),
            _ => 0..0,
        }
    }
}

impl FrozenSeasons for SeaSurfaceModel {
    fn energy_balance(&self) -> &EnergyBalance {
        &self.balance
    }

    fn frozen_nodes(&self, frozen: &[bool]) -> Vec<bool> {
        if self.two_layer.is_some() {
            self.frozen_nodes_two_layer(frozen)
        } else {
            frozen.to_vec()
        }
    }

    fn frozen_hierarchy(&self, frozen: &FrozenSeas) -> Multigrid {
        SeaSurfaceModel::frozen_hierarchy(self, frozen)
    }

    fn frozen_substep(
        &self,
        frozen: &FrozenSeas,
        systems: (&Multigrid, &mut Option<Multigrid>),
        step: FrozenStep<'_>,
        values: &mut [f64],
    ) -> (u32, bool) {
        SeaSurfaceModel::frozen_substep(self, frozen, systems, step, values)
    }

    fn solve_annual(
        &self,
        matrix: &SparseMatrix,
        annual: &Multigrid,
        rhs: &[f64],
        response: &mut [f64],
    ) {
        multigrid::bicgstab_with_fallbacks(
            (matrix, annual),
            None,
            rhs,
            (
                BALANCE_SOLVER_TOLERANCE,
                [crate::operators::SOLVER_MAX_ITERATIONS; 3],
            ),
            response,
        );
    }

    fn answer(
        &self,
        (others, annual): (&SparseMatrix, &Multigrid),
        frozen: &[bool],
        change_k: &[f64],
    ) -> Vec<f64> {
        if self.two_layer.is_some() {
            self.answer_two_layer((others, annual), frozen, change_k)
        } else {
            energy_balance::frozen_answer(self, (others, annual), frozen, change_k)
        }
    }
}

/// The monthly sea-surface temperature of a planet
/// ([`monthly_sea_surface_temperature`]).
#[derive(Clone, Debug, PartialEq)]
pub struct SeaSurface {
    /// The periodic state of the energy balance with currents and
    /// upwelling: monthly sea-level and surface temperatures (K). At the
    /// ocean cells `surface_k` equals `sea_level_k`: the temperature of the
    /// open water, or under ice that of the ice and the air above it; the
    /// water's temperature, the sea-surface temperature, is `max(T, T_fz)`
    /// (module documentation, "The model").
    pub temperature: Temperature,
    /// Whether each cell is ocean.
    pub ocean: Vec<bool>,
    /// The upwelling of each month (m³/s per cell): the coastal upwelling,
    /// or with the Ekman overturning that of the surface layer's
    /// divergence ([`SeaSurfaceModel::upwelling_m3_s`]).
    pub upwelling_m3_s: [Vec<f64>; MONTHS],
}

/// The monthly sea-surface temperature of the planet `params` (valid) on
/// `grid`: the surface `heights_m` (m, one per cell, on the datum of
/// `sea_level_m`, ocean where at most the sea level), the energy balance's
/// parameters of [`SeaSurfaceParams::energy_balance`], the currents
/// `currents` (ticket M4-04), and the Ekman overturning (the coastal
/// upwelling before ticket M4-49) of the monthly stress
/// ([`monthly_wind_stress`]) of the circulation `circulation` (ticket M4-03)
/// over the sea-level temperatures of `temperature` (ticket M4-02, from
/// which the winds and currents were computed), with the sea surface of
/// [`SeaSurfaceParams::earth`] ([`SeaSurfaceModel::from_stress_with_waters`]
/// with the waters of [`standalone_waters_k`]: the deep water at `T_fz` and,
/// since ticket M4-52, the thermocline's water of the warmest water of
/// `temperature`), its energy balance with the ice sheets of `temperature`
/// ([`EnergyBalance::ice_sheet_shares`]; [`super::energy_balance`], "Ice
/// sheets"; ticket M4-62), as the coupled loop's first year takes them;
/// run to its periodic state ([`SeaSurfaceModel::periodic_state`]).
///
/// # Panics
///
/// As [`EnergyBalance::new`], [`monthly_wind_stress`],
/// [`standalone_waters_k`] and [`SeaSurfaceModel::from_stress_with_waters`].
pub fn monthly_sea_surface_temperature(
    params: &PlanetParams,
    grid: &SphereGrid,
    heights_m: &[f64],
    sea_level_m: f64,
    circulation: &Circulation,
    temperature: &Temperature,
    currents: &OceanCurrents,
) -> SeaSurface {
    let mut balance = EnergyBalance::new(
        &SeaSurfaceParams::energy_balance(params),
        grid,
        heights_m,
        sea_level_m,
        params.orbital_period_s,
        &monthly_zenith_cosine(params, grid),
    );
    balance.set_ice_sheets(balance.ice_sheet_shares(&temperature.sea_level_k));
    let ocean = balance.ocean().to_vec();
    let ocean_params = OceanParams::for_planet(params);
    let sea = SeaSurfaceParams::earth();
    let stress = monthly_wind_stress(&ocean_params, circulation, &temperature.sea_level_k);
    let waters = standalone_waters_k(&sea, &ocean, &temperature.sea_level_k);
    let model = SeaSurfaceModel::from_stress_with_waters(
        balance,
        &sea,
        &ocean_params,
        grid,
        &currents.transport_m3_s,
        &stress,
        waters,
    );
    let upwelling_m3_s = model.upwelling_m3_s().clone();
    let temperature = model.periodic_state(&monthly_insolation(params, grid));
    SeaSurface {
        temperature,
        ocean,
        upwelling_m3_s,
    }
}

/// The waters `(T_d, T_th)` (K) of the sea surface alone on the winds and
/// currents of the periodic state of the energy balance whose monthly mean
/// sea-level temperatures are `sea_level_k` (K, each month and cell), with
/// the ocean cells `ocean` ([`monthly_sea_surface_temperature`]; ticket
/// M4-52): the deep water at `T_fz` and, where `params` asks for the
/// thermocline, its water made of the warmest water of that state,
/// [`thermocline_water_temperature_k`] of `T_fz` and
/// [`warmest_water_temperature_k`] (module documentation, "The
/// thermocline"), as the coupled loop's first year takes them where that
/// state's coldest annual-mean water is at `T_fz`, as on Earth
/// ([`super::coupling`], "The loop"); `T_th = T_fz` without the
/// thermocline.
///
/// # Panics
///
/// As [`warmest_water_temperature_k`]: if `ocean` or a month does not hold
/// one value per cell.
pub fn standalone_waters_k(
    params: &SeaSurfaceParams,
    ocean: &[bool],
    sea_level_k: &[Vec<f64>; MONTHS],
) -> (f64, f64) {
    let freezing = params.freezing_temperature_k;
    if !params.thermocline {
        return (freezing, freezing);
    }
    let warmest = warmest_water_temperature_k(params, ocean, sea_level_k);
    (
        freezing,
        thermocline_water_temperature_k(params, freezing, warmest),
    )
}

mod ice;
mod mixing;
mod overturning;
mod thermocline;
mod two_layer;

pub use overturning::{
    deep_water_temperature_k, ekman_flux_m3_s, northward_heat_transport_w,
    overturning_friction_rate_per_s,
};
pub use thermocline::{
    Thermocline, equatorial_radius_m, equatorial_thermocline, thermocline_water_temperature_k,
    thermocline_wave_speed_m_s, upwelled_contrast, warmest_water_temperature_k,
};

#[cfg(test)]
mod tests;

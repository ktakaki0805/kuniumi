//! Moisture and precipitation by month (design: 気候モデル / 構成要素, rows
//! 水蒸気 and 降水; ticket M4-06).
//!
//! The design asks that water vapour be carried by the wind, evaporated
//! from the sea (depending on its temperature and the wind speed) and
//! returned by evapotranspiration over land
//! ("風で移流。海面から蒸発（水温と風速に依存）、陸地からも蒸発散で再供給"),
//! and that it rain where the column exceeds its saturation, where the
//! wind converges and where it rises on windward slopes, drying the lee
//! ("飽和水蒸気量を超えた分＋収束域＋風上斜面の上昇で降らせ、風下は乾かす"):
//! wet tropics, dry subtropics, rain shadows.
//!
//! # The model
//!
//! The state is the column water vapour `W_i` (kg/m², the precipitable
//! water) of every cell. Each sub-step solves, in the units of its rows
//! (kg/s divided by `R²`; `a_i` the cell's area on the unit sphere, sr),
//!
//! ```text
//! a_i (W'_i − W_i)/Δt + Σ_e c_e W'_up(e) = a_i (E_i − P_i)
//! ```
//!
//! with every term at the end of the step (backward Euler).
//!
//! - **Saturation** ([`saturation_vapour_pressure_pa`]). Clausius–Clapeyron
//!   with a constant latent heat from the triple point,
//!   `e_s(T) = e_t exp((L/R_v)(1/T_t − 1/T))`, `T_t` = 273.16 K,
//!   `e_t` = 611.657 Pa, `R_v` = 461.5 J kg⁻¹ K⁻¹, and `L = L_v` =
//!   2.501 × 10⁶ J/kg at and above `T_t`, `L_s` = 2.834 × 10⁶ J/kg below
//!   (over ice). It lies within 2.6 % of the fit of D. Bolton (1980, "The
//!   computation of equivalent potential temperature", Mon. Wea. Rev. 108,
//!   1046–1053, eq. 10) over water at 273–303 K (4.2 % at 313 K: the
//!   constant latent heat over-states the steepness as it warms) and within
//!   0.25 % of that of D. M. Murphy & T. Koop (2005, "Review of the vapour
//!   pressures of ice and supercooled water for atmospheric applications",
//!   Q. J. R. Meteorol. Soc. 131, 1539–1565, eq. 7) over ice at 253–273 K.
//!   The saturated vapour density is `ρ_vs = e_s/(R_v T)`. Along the lapse
//!   rate `Γ` of the energy balance a saturated column's vapour density
//!   falls with height with the scale height
//!   `H_w = R_v T² / (Γ (L − R_v T))` ([`vapour_scale_height_m`]; 2,487 m
//!   at 288 K, 2,705 m at 300 K, 1,632 m at 250 K), so the column holds
//!   `W_s = ρ_vs(T_s) H_w(T_s)` at the cell's surface temperature `T_s`
//!   (the energy balance's sea-level temperature less `Γ z`): 31.8 kg/m² at
//!   288 K, 70.5 at 300 K. This is the leading term of the column's
//!   integral `∫ ρ_vs dz` along the lapse rate, which it over-states by
//!   8–15 % at 250–300 K (ticket M4-06, by quadrature; the threshold `r_c`
//!   below is a share of it). A column over higher ground holds less:
//!   since `dρ_vs/dT = ρ_vs/(Γ H_w)`,
//!   `dW_s/dz = −ρ_vs (1 + Γ dH_w/dT)`, with
//!   `Γ dH_w/dT = R_v T (2L − R_v T)/(L − R_v T)²`, 9–12 % more than the
//!   vapour of the layer it lacks. Above the boiling point at the planet's
//!   surface pressure ([`boiling_temperature_k`]: `e_s = p`, 367.9 K at
//!   1 atm with the constant `L`) the saturation is that of the boiling
//!   point, so that the hottest corners of the v1 range (monthly means up
//!   to about 12,000 K: 12,029 K in the tests, ticket M4-02) stay finite.
//! - **Transport.** `c_e = u_e ℓ_e / R` (s⁻¹ in the units of the rows, per
//!   CSR entry, out of the cell; `ℓ_e` the Voronoi edge's length in
//!   radians), the flux `c_e W` of the upwind cell (first order, monotone;
//!   [`MoistureModel::vapour_flux_kg_s`]). The normal wind of an edge is
//!   `u⁰_e = ½ (v_i + v_j) · (p_j − p_i)/|p_j − p_i|`, with `v_i` the 3-D
//!   tangent vector of the cell's east and north wind (ticket M4-03),
//!   computed once per edge and negated for the other side, so the flows
//!   of an edge cancel bit for bit; its discrete divergence is
//!   `D_i = Σ_e c⁰_e / a_i` (s⁻¹).
//! - **The divergent part.** A column advected as a whole by the surface
//!   wind would export all its vapour where the wind diverges and import it
//!   where it converges. But the boundary layer's divergence is balanced by
//!   convergence aloft, where the air is drier: the overturning moves only
//!   the difference, `(q_b − q_t) ρ h ∇·v`, with `q_b` the specific humidity
//!   of the boundary layer, `q_t` that of the air above its top and `ρh` its
//!   mass, the "gross moisture stratification" of the moist static energy
//!   budget (J. D. Neelin & I. M. Held 1987, "Modeling tropical convergence
//!   based on the moist static energy budget", Mon. Wea. Rev. 115, 3–12;
//!   J.-Y. Yu, C. Chou & J. D. Neelin 1998, "Estimating the gross moist
//!   stability of the tropical atmosphere", J. Atmos. Sci. 55, 1354–1372).
//!   So the divergent part of the wind carries the fraction
//!   `δ = (q_b − q_t) ρ h / W` of the column: in the trades `q_b` ≈
//!   15 g/kg under an inversion at 1.5 km (`ρh` ≈ 1,650 kg/m²) with `q_t` ≈
//!   4 g/kg above it, and `W` ≈ 35 kg/m², so `δ` ≈ 0.5, the value chosen
//!   with the owner in ticket M4-06 and kept until ticket M4-61, which made
//!   0.15 the default, tuned on Earth's relief
//!   ([`MoistureParams::DIVERGENT_FRACTION`]; "Calibration"). Discretely
//!   the potential `χ` of
//!   `Σ_j w_ij (χ_j − χ_i) = a_i D_i` (the weights of
//!   [`crate::operators::Laplacian`], `χ` in s⁻¹; solved by the conjugate
//!   gradient method with the multigrid of [`crate::multigrid`] (ticket
//!   M4-09) with the small mass [`POTENTIAL_MASS`] `a_i` for the constant
//!   null space, to [`POTENTIAL_TOLERANCE`], once per month)
//!   gives the divergent flows `(χ_j − χ_i) w_ij`, whose divergence is `D`,
//!   and the model's flows are `c_e = c⁰_e − (1 − δ)(χ_j − χ_i) w_ij`: the
//!   rotational part is kept, the divergent part scaled by `δ`, and the
//!   effective divergence is `δ D`. On the 40,000-cell Earth-parameter
//!   world (prototype of ticket M4-06), `δ` = 1 against 0.5: global mean
//!   precipitable water 17.9 against 24.5 kg/m² (Earth about 25), the
//!   annual precipitation of 10° S–10° N 15.8 against 11.3 mm/day.
//! - **Evaporation from the ocean**: the bulk formula
//!   `E = C_E U (ρ_vs(T_s) − W/H_w)` (kg m⁻² s⁻¹), with `W/H_w` the vapour
//!   density of the air at the surface under the same profile, `C_E` =
//!   1.2 × 10⁻³ (the neutral Dalton number for 4–14 m/s of the HEXOS
//!   experiment, M. DeCosmo et al. 1996, "Air-sea exchange of water vapor
//!   and sensible heat: the Humidity Exchange Over the Sea (HEXOS)
//!   results", J. Geophys. Res. 101, 12001–12016; the drag coefficient of
//!   the ocean model of ticket M4-04 has the same value) and the wind speed
//!   `U = √(|v|² + U_g²)`, whose gust speed `U_g` stands for the winds that
//!   a monthly mean leaves out, so that calm water still evaporates (the
//!   gustiness of M. J. Miller, A. C. M. Beljaars & T. N. Palmer 1992, "The
//!   sensitivity of the ECMWF model to the parameterization of evaporation
//!   from the tropical oceans", J. Climate 5, 418–434). The sea-surface
//!   temperature is the surface temperature of an ocean cell. Linear in
//!   `W'`, so implicit; negative (dew and frost) where the air holds more
//!   than the sea surface's saturation, which the threshold below keeps
//!   rare.
//! - **Recycling over land**: `E = β P` of the same step, `β` = 0.59 (0.6
//!   until ticket M4-61; "Calibration"), the share of the land's
//!   precipitation that evaporates over the land: 0.59
//!   (T. Oki & S. Kanae 2006, "Global hydrological cycles and world water
//!   resources", Science 313, 1068–1072) to 0.65 (K. E. Trenberth et al.
//!   2007, "Estimates of the global water budget and its annual cycle using
//!   observational and model data", J. Hydrometeorol. 8, 758–769). A land
//!   row loses `(1 − β) P`.
//! - **Precipitation**:
//!   `P = (W − r_c W_s)⁺/τ_c + ε_c W (−δ D)⁺ + ε_o (W/H_w)(v·∇z)⁺`.
//!   - The saturation excess: the column relaxes to `r_c` = 0.7 of
//!     saturation since ticket M4-61 ("Calibration"; Frierson's 2007
//!     reference relative humidity), 0.85 before, the threshold of the
//!     energy–moisture balance atmosphere of the UVic model (A. J. Weaver
//!     et al. 2001, "The UVic Earth System Climate Model: model
//!     description, climatology, and applications to past, present and
//!     future climates", Atmosphere-Ocean 39, 361–428: precipitation where
//!     the relative humidity exceeds 85 %), in `τ_c` =
//!     4 hours, the relaxation time of the large-scale condensation of
//!     SPEEDY (F. Molteni 2003, "Atmospheric simulations using a GCM with
//!     simplified physical parametrizations. I: model climatology and
//!     variability in multi-decadal experiments", Clim. Dyn. 20, 175–191;
//!     `trlsc` = 4 h in its code). With `W_s` at the surface temperature,
//!     air carried up a slope rains the vapour its column can no longer
//!     hold: for air at the threshold `r_c ρ_vs (1 + Γ dH_w/dT) v·∇z`,
//!     the source `C_w v·∇z` of the linear theory of R. B. Smith &
//!     I. Barstad (2004, "A linear theory of orographic precipitation",
//!     J. Atmos. Sci. 61, 1377–1391) with `C_w` about `1.1 r_c ρ_vs`
//!     (theirs `ρ_vs Γ_m/γ` for saturated air). Air crossing a range keeps
//!     what the crest's column holds, and as it descends its relative
//!     humidity falls: the rain shadow.
//!   - Convergence: the vapour that the net convergence `−δ D` brings into
//!     the column rains at once, `ε_c` = 1 (the cumulus scheme of H. L. Kuo
//!     1974, "Further studies of the parameterization of the influence of
//!     cumulus convection on large-scale flow", J. Atmos. Sci. 31,
//!     1232–1240, with no share `b` left to moisten the column), so that
//!     convergence zones rain below the threshold.
//!   - Orographic lift: the upslope wind `v·∇z` (m/s), with `z` the height
//!     above sea level (0 on the ocean) and `∇z` the least-squares gradient
//!     of [`crate::operators::Gradient`] per metre, lifting the column's
//!     surface vapour density `W/H_w`. `ε_o` = 0.75, about Smith &
//!     Barstad's uplift sensitivity `C_w = ρ_vs Γ_m/γ` over `ρ_vs`
//!     (`Γ_m/γ` = 0.72 at 288 K and 1000 hPa, 0.56 at 300 K, 1.07 at 270 K),
//!     provisional. It rains from columns below the threshold too (onshore
//!     trades over a coast); for a column at the threshold it adds to the
//!     saturation excess (limitations).
//!
//!   Precipitation and evaporation are reported as liquid water,
//!   `P / ρ_w` with `ρ_w` = 1000 kg/m³ (m/s).
//!
//! # The energy limit
//!
//! Evaporation takes its latent heat from the surface, and the surface's
//! absorbed sunlight pays for its net longwave loss, its sensible and its
//! latent heat flux, each non-negative in the mean, so a planet cannot
//! evaporate more than the sunlight its surface absorbs
//! (R. T. Pierrehumbert 2002, "The hydrologic cycle in deep-time climate
//! problems", Nature 419, 191–198; P. A. O'Gorman, R. P. Allan,
//! M. P. Byrne & M. Previdi 2012, "Energetic constraints on precipitation
//! under climate change", Surv. Geophys. 33, 585–608). The bulk formula and
//! the fixed recycling know nothing of it: without a limit the 2,500 W/m²
//! planet of the tests evaporated the latent heat of 3,189 W/m² against
//! the 447 W/m² it absorbs, and the 10 bar water worlds of the bounds tests
//! up to 66 times their sunlight (ticket M4-13). The energy balance already
//! holds the latent heat implicitly, in the outgoing longwave `A + B T`
//! fitted to Earth, the diffusion `D` that carries the moist heat transport
//! and the mixed layer's air–sea coupling `γ`, which includes the latent
//! flux ([`super::energy_balance`], [`super::sea_surface`]), so the latent
//! heat is not taken from its equations again; instead each cell's
//! evaporation is limited to what its absorbed sunlight pays for (chosen
//! with the owner in ticket M4-13), which leaves the temperatures, winds
//! and currents unchanged:
//!
//! - The energy `G` (W/m²; [`evaporation_energy_w_m2`]) is the sunlight
//!   the cell absorbs, `S = Q (1 − α)`, with the month's mean insolation
//!   and the albedo of the coupled state's energy balance
//!   ([`super::sea_surface::SeaSurfaceParams::energy_balance`], whose
//!   albedos are tuned on Earth's relief since ticket M4-61; the energy
//!   balance alone's, then the same, before) at the month's zenith angle
//!   and mean surface temperature (its snow and ice at that temperature,
//!   not at each sub-step's, and since ticket M4-62 the albedo of an ice
//!   sheet where the warmest month leaves the land under snow,
//!   [`super::energy_balance`], "Ice sheets"; the surface temperature of the
//!   column, without the ice sheets' surface inversion, which lowers the
//!   reported 2 m air and its emission but not the column, here as for the
//!   vapour's saturation): on the
//!   ocean the annual mean, since the mixed layer
//!   stores the season's heat; on land the month's, since its heat
//!   capacity is the air column's, which forgets its start within weeks
//!   ([`super::energy_balance`], ticket M4-51).
//! - The limit `E_max = G / L(T_s)` (kg m⁻² s⁻¹), with the latent heat of
//!   the saturation at the cell's surface temperature (`L_v` at and above
//!   the triple point, `L_s` below), held over the month's sub-steps as
//!   the winds and temperatures are ([`MoistureModel::month_limited`]).
//! - The ocean evaporates `min(C_E U (ρ_vs − W/H_w), E_max)` and land
//!   `min(β P, E_max)`; dew is unchanged. So every cell's latent heat flux
//!   is at most its energy in every sub-step, and a planet's annual latent
//!   heat flux at most its annual absorbed sunlight, whatever its
//!   temperatures and winds.
//!
//! The sunlight is that absorbed at the top of the atmosphere, the energy
//! balance's (Earth: 239 W/m², of which the surface absorbs 161;
//! K. E. Trenberth, J. T. Fasullo & J. Kiehl 2009, "Earth's global energy
//! budget", Bull. Amer. Meteor. Soc. 90, 311–323), so the limit is
//! generous: it leaves out the net longwave and sensible fluxes, and gives
//! nothing for the heat that the ocean's currents converge (on Earth of the
//! order of 100 W/m² over the western boundary currents), where it binds
//! only if the bulk formula already exceeds the cell's own sunlight. A
//! limited ocean row loses its exchange `a C_E U / H_w` from the diagonal
//! and gains `a E_max` on the right-hand side; a limited land row keeps all
//! its precipitation (`keep` = 1) and gains `a E_max`. Both stay isotone in
//! the cell's own vapour (the ocean's `−E` is
//! `max(C_E U (W/H_w − ρ_vs), −E_max)`, the land's `P − E` is
//! `max((1 − β) P, P − E_max)`), so the system remains a continuous,
//! surjective M-function and the solvers below apply. The month of
//! [`MoistureModel::month`] has no limit (`E_max` infinite), the model of
//! ticket M4-06.
//!
//! # Time stepping
//!
//! Each month has the energy balance's
//! [`super::energy_balance::SUBSTEPS_PER_MONTH`] sub-steps (the year over
//! 48; 7.6 days for Earth), backward Euler ([`MoistureModel::substep`]).
//! The vapour's own time constants (hours to about ten days) are short
//! against the month, whose winds and temperatures are held, so the
//! sub-steps mostly carry the state from one month's balance to the next:
//! against 60 sub-steps a month, the annual precipitation of a cell on
//! 10,000 cells differs by 0.014 mm/day RMS and 0.39 mm/day at most (9 %
//! where it exceeds 0.5 mm/day), with one a month by 0.028 and 0.83, with
//! 30 by 0.0016 and 0.049; the global and zonal means agree to
//! 0.01 mm/day (ticket M4-06, prototype).
//!
//! The matrix of a sub-step has the upwind inflows `min(c_e, 0)` off the
//! diagonal and `a_i/Δt`, the outflows `Σ max(c_e, 0)`, the ocean's
//! `a_i C_E U / H_w` and the precipitation's coefficients (times `1 − β` on
//! land) on it: a non-symmetric M-matrix whose columns are strictly
//! diagonally dominant (a column's entries off the diagonal are the
//! outflows that its diagonal holds besides `a_i/Δt` and the sinks). The
//! Courant numbers `Σ max(c_e, 0) Δt / a_i` reach thousands (8,450 on
//! 650,000 cells; ticket M4-09), so the vapour of a sub-step travels many
//! cells along the wind. The saturation excess and the energy limit
//! (above) are piecewise linear in `W'`: each row has four pieces, below
//! or above the threshold and its evaporation free or at its limit, which
//! agree where they meet. Each sub-step solves the system in two parts
//! (ticket M4-14):
//!
//! - **Nonlinear sweeps.** [`NONLINEAR_SWEEPS`] Gauss–Seidel sweeps of the
//!   sub-step's equations in the month's downwind order
//!   ([`MoistureMonth::downwind_order`], [`crate::sparse::downwind_order`]
//!   of the matrix without the excess and the limit), from the previous
//!   state: each cell
//!   solves its own piecewise-linear equation with its neighbours' latest
//!   values: below the threshold or, where that solution exceeds it, above
//!   it (the two agree at the threshold), and since ticket M4-13 the same
//!   across the vapour where the evaporation reaches its limit, the pieces
//!   taken in increasing order of the vapour. In the downwind order a sweep
//!   carries the vapour along the wind in one pass, and only the closed
//!   streamlines that the order cuts need more. The system is a
//!   continuous, surjective M-function (an M-matrix plus an isotone
//!   function of each cell's own vapour), for which the nonlinear
//!   Gauss–Seidel iteration converges in any order and from any start to
//!   the unique solution (W. C. Rheinboldt 1970, "On M-functions and their
//!   application to nonlinear Gauss–Seidel iterations and to network
//!   flows", J. Math. Anal. Appl. 32, 274–307); on the Earth-parameter
//!   world it gains a factor of about 0.6 (160,000 cells) to 0.8 (650,000)
//!   per sweep, and the cells above the threshold settle within 10 to 30.
//! - **The active set method**, the primal–dual active set method, a
//!   semi-smooth Newton method (M. Hintermüller, K. Ito & K. Kunisch 2002,
//!   "The primal-dual active set strategy as a semismooth Newton method",
//!   SIAM J. Optim. 13, 865–888), from the sweeps' sets and vapour: with
//!   the set of the cells above the threshold and that of the cells whose
//!   evaporation is at its limit, the linear system with
//!   `(W − r_c W_s)/τ_c` on the first and `E_max` on the second is solved,
//!   the sets updated from the solution, until both repeat; at most
//!   [`MAX_ACTIVE_SET_ITERATIONS`] times. Each linear system is solved in the downwind order by
//!   [`crate::sparse::bicgstab_gauss_seidel`] (BiCGSTAB preconditioned by
//!   one Gauss–Seidel sweep) to [`SOLVER_TOLERANCE`].
//!
//! The sweeps only choose the start: the result is the solution of the
//! same system with the same stops (the set repeats, the solve reaches its
//! tolerance) as with any other start or linear solver. Against the
//! Jacobi-preconditioned BiCGSTAB from the previous sub-step's set (ticket
//! M4-06), the periodic state of the Earth-parameter world differs by at
//! most 1.1 × 10⁻⁹, 1.9 × 10⁻⁹ and 5.0 × 10⁻⁹ kg/m² of monthly-mean vapour
//! on 10,000, 40,000 and 160,000 cells, the error that the solvers leave at
//! their tolerance, with one or two linear solves per sub-step where the
//! Jacobi solver needed three to six (ticket M4-14). Each sub-step's
//! precipitation and evaporation are evaluated from `W'` with the
//! coefficients of its last solve, so the global budget
//! `Σ a (W' − W)/Δt = Σ a (E − P)` closes up to the solver: the fluxes of
//! an edge cancel bit for bit. The monthly means are the means of the
//! sub-steps' rates and states.
//!
//! # The periodic state
//!
//! [`MoistureModel::periodic_state`] starts from no vapour and runs whole
//! years, each followed by the Newton–Krylov step below (ticket M4-23),
//! whose preconditioner is the balance step of ticket M4-22, until no
//! monthly-mean vapour of any cell changes by more than
//! [`PERIODIC_TOLERANCE_KG_M2`] from one year to the next, at most
//! [`MAX_YEARS`] (20; 10 until ticket M4-23). It reports the water budget
//! of its last year, which no step follows.
//!
//! A wet planet forgets its start within weeks. A planet without water does
//! not: where its air hardly moves and nothing rains, vapour leaves a cell
//! only with the wind (a polar cell of a 13,000 km planet with a 240-hour
//! day and 10 bar: winds of 0.06 to 0.7 mm/s at −82°, a residence time of
//! about 60 years), and from the threshold `r_c W_s`, where ticket M4-06
//! started, the years alone reached the tolerance after 231 years there
//! and after more than 300 on other planets of the bounds tests. The start
//! at the threshold also had the cells of a dry planet dry out below it
//! over several years, changing the set of raining cells from year to year;
//! from no vapour they start below it, in the set they end with.
//!
//! **The balance step** (ticket M4-22). After a year from the vapour `x` to
//! `y` (kg/m²), with the matrices `A_s` of its sub-steps `s` without their
//! storage `a/Δt` (the upwind advection, and on the diagonal `a keep` times
//! the lift, the ocean's `a C_E U / H_w` and `a keep / τ_c` where the cell
//! rained its excess in the sub-step's last solve; since ticket M4-13
//! without the ocean's exchange where its evaporation was at its limit, and
//! with `keep` = 1 on land there), the year's operator `Y` gives the shift
//! `δ = K (y − x)`:
//!
//! ```text
//! Y = Δt Σ_s A_s + μ a                                         (sr)
//! Y u = a (y − x)
//! (a + Y/48) v_{k+1} = a v_k,   v_0 = u,   k = 0 … 23,   δ = v_24
//! ```
//!
//! Over a year the change `a (y − x)` is the year's budget
//! `Σ_s Δt (b_s − A_s W_s)`, and shifting every sub-step's vapour by `u`
//! changes it by `−Y u`: `u` is the shift of the whole year, its seasonal
//! cycle kept, that closes each cell's annual water budget, and under the
//! year's mean operator `Z = Y/a` the year's mean departure from the
//! periodic state. `δ` carries it from the middle of the year to its end:
//! 24 sub-steps of the model's `Δt` (half a year) of the year's mean
//! operator without its sources, by backward Euler. Under a constant
//! operator the next year's departure is exactly
//! `(e^Z − I)⁻¹ (y − x) = Z⁻¹ φ(Z) (y − x)`, with `φ(z) = z/(e^z − 1)` the
//! share of its start that a mode remembers through the year (the weight of
//! the energy balance's step, [`super::energy_balance`], ticket M4-15), and
//! `φ(z) = e^{−z/2} (z/2)/sinh(z/2)`: the half year is right to second order
//! for the slow modes. The weight is a function of the operator, not of each
//! cell's own loss as for the temperatures, because the vapour's cells
//! exchange with their neighbours far faster than its slow modes drain. For
//! a cell alone with the loss `k` (`z = kP`) the years leave the factor
//! `(1 + kΔt)^{−48}` of an error of their start, and a year with its step
//! the factor `g`, at most 0.021 in magnitude (at `z` = 2.3; 5.3 × 10⁻⁴ at
//! the 0.155 of the polar cell above), against 0.075 with `φ` replaced by
//! `1/(1 + z/2)` and 0.29 with the mean shift `u` alone
//! (`tools/moisture_step_reference.py`). The mass `μ` ([`BALANCE_MASS`], a
//! decay of 10⁻⁹ a year) keeps `Y` non-singular where a cell has no outflow
//! and no sink all year (calm land, whose vapour never changes). Both
//! systems are M-matrices, solved by [`crate::sparse::bicgstab_gauss_seidel`]
//! in the downwind order of `a + Y/48` without the excess (built once per
//! periodic state) to a relative residual of 10⁻⁶, as the energy balance's
//! step, each relaxing solve from the last `v`. Ticket M4-22 started the
//! next year from `(y + δ)⁺`.
//!
//! **The year map.** Where the sets of raining cells (and of limited cells,
//! ticket M4-13) of the year's 48 sub-steps are fixed, the year is affine,
//! `F(x) = M x + c`, with `M = Π_s S_s⁻¹ (a/Δt)` (`S_s` the matrix of
//! sub-step `s` with the sets of its last solve, `a/Δt` its storage) and `c` from the sources, and its
//! periodic state `x* = F(x*)` follows from any year `x → y = F(x)` by the
//! Newton step
//!
//! ```text
//! (I − M) e = r,   r = y − x,   x* = x + e.
//! ```
//!
//! The balance step takes `(I − M)⁻¹ ≈ I + K`: right for a cell alone (the
//! factor `g` above), but not where the operators of the seasons do not
//! commute, air whose wind turns with the seasons, and the finer the grid
//! the slower the modes it misses. On corner 21 of the bounds tests
//! (13,000 km, a 240-hour day, a 90-day year, 2,500 W/m², 0.1 bar, no water;
//! seed 3) its change fell by a factor of about 13 a year on 1,000 cells,
//! 3.2 on 10,000, 2.1 on 40,000 and 1.7 on 160,000, which took 10, 18, 27 and
//! 41 years; the exact `(e^Z − I)⁻¹` of the year's mean operator, by a dense
//! matrix exponential on 1,000 cells, did no better (ticket M4-22).
//!
//! **The Newton–Krylov step** (ticket M4-23) solves the Newton step by
//! GMRES (Y. Saad & M. H. Schultz 1986, "GMRES: a generalized minimal
//! residual algorithm for solving nonsymmetric linear systems", SIAM J. Sci.
//! Stat. Comput. 7, 856–869) without forming `M`, preconditioned by the
//! balance step, as the periodic states of seasonally varying ocean tracers
//! are found with a preconditioner of the annual-mean transport (X. Li &
//! F. W. Primeau 2008, "A fast Newton–Krylov solver for seasonally varying
//! global ocean biogeochemistry models", Ocean Modelling 23, 13–20;
//! S. Khatiwala 2008, "Fast spin up of ocean biogeochemical models using
//! matrix-free Newton–Krylov", Ocean Modelling 23, 121–129):
//!
//! ```text
//! (I − M) P z = r,   P = I + K,   z_0 = r        (GMRES in ⟨u, v⟩ = Σ_i a_i u_i v_i)
//! d = δ + Σ_j γ_j P v_j,                        the next year from (y + d)⁺
//! ```
//!
//! right-preconditioned, with modified Gram–Schmidt and Givens rotations,
//! the vectors `P v_j` of its basis `v_j` kept. Each product `M u` is a
//! linearised year: in turn each sub-step's system with its sets and without
//! sources, `S_s u' = (a/Δt) u`, solved by
//! [`crate::sparse::bicgstab_gauss_seidel`] in the month's downwind order to
//! a relative residual of 10⁻⁶ from `u`. GMRES stops when its residual
//! reaches 10⁻³ of `‖r‖` (10⁻² left the 64 dry planets of the bounds tests on
//! 10,000 cells 10 more years summed, 10⁻⁴ and 10⁻⁶ saved 2 and 9 for more
//! solves), after at most 5 iterations or where its Krylov space is
//! exhausted. From `z_0 = r` it starts at `P z_0 = r + δ`, the balance
//! step's: where that residual is already within the tolerance, as on
//! Earth (10⁻¹¹ to 10⁻⁷ of `‖r‖`), it makes no iteration, `d = δ`, and the
//! year is the balance step's bit for bit. As the columns of a dry planet
//! fill, the sets of raining cells change for a few years, and the step,
//! built on the sets of the year just run, is then a semismooth Newton step
//! of the year map: the years follow the sets (corner 85 on 10,000 cells:
//! 21,253, 2,721, 133, 4 and 4 of its cells' sub-steps change set in years
//! 2 to 6, its largest change 1,740, 487, 546, 55 and 8.5 kg/m², then none
//! and 3.6 × 10⁻⁴ and 1.8 × 10⁻⁹ kg/m²).
//!
//! The positive part keeps the vapour non-negative, as the sub-steps do (an
//! M-matrix with a non-negative right-hand side). Where a solve of the
//! balance step does not reach its tolerance the year has no step, where
//! one of the Newton–Krylov iterations does the step is the balance step's,
//! and either counts in [`Moisture::failed_solves`]. A periodic state
//! (`y = x`) gives `r = δ = 0`, no iteration and `d = 0` exactly: the
//! periodic states are those of the model's own years, whatever the steps'
//! approximations.
//!
//! Measured (tickets M4-22 and M4-23, release, the winds and sea surface of
//! the coupled climate): on the 135 planets of the bounds tests every
//! moisture is periodic within 7 years on 1,000 cells at seeds 1 to 3 (with
//! the balance step alone 10, and at seed 1 corners 21 and 23 in 11; the
//! years alone take 57 to more than 300) and within 8 on 10,000 cells (seed
//! 3; with the balance step alone 18, corners 21 and 23, and 6 planets
//! beyond 10 years); the 64 dry ones within 7 on 40,000 cells (the balance
//! step alone up to 28); corners 21, 23, 85 and 93 within 10 on 160,000
//! cells (6, 6, 10 and 10; the balance step alone 41, 44, 16 and 15) and
//! corners 21, 85, 87 and 93 within 7 on 650,000 (5, 7, 7 and 4; corner 85
//! with the balance step alone 17). Over 1,458 planets without water (1,000
//! cells, seed 3: radii of 1,500, 6,371 and 13,000 km, days of 8, 24 and
//! 240 hours, years of 90 days, 1 and 10 years, eccentricities 0.0167, 0.5
//! and 0.99, obliquities 23.4° and 90°, 0.1, 1 and 10 bar, 400, 1,361 and
//! 2,500 W/m²) every one within 8 years, where the balance step alone left
//! 32 beyond 10 (most with 240-hour days and 90-day years, the slow modes
//! under strong seasons) and the years alone 146 (ticket M4-22). No planet takes more
//! years than with the balance step alone but 2 of the 1,458 and corner 71
//! on 40,000 cells, by one. Earth's moisture (seed 1) is periodic in 3 years
//! and the same bit for bit as with the balance step alone on 10,000,
//! 40,000, 160,000 and 650,000 cells; its last change on 650,000 cells is
//! 3.3 × 10⁻⁷ kg/m², a third of the tolerance (7.3 × 10⁻¹⁰ before the
//! balance step). The sets' transient leaves corners 85 and 93 on 160,000
//! cells periodic only in their tenth year (corner 93's ninth change
//! 1.02 × 10⁻⁶ kg/m²), so [`MAX_YEARS`] was raised to 20 for the margin
//! (chosen with the owner in ticket M4-23); a planet that does not settle
//! keeps its last year, which the Climate stage reports as a warning
//! (ticket M4-16). With the energy limit of ticket M4-13 the 129 planets of
//! the box (1,000 cells, seeds 1 to 3, the Climate stage's winds and
//! temperatures; the ticket's scratch probe) are periodic within 8 years:
//! corner 85 at seeds 2 and 3 and corner 87 at seed 3 take 8, every other
//! at most 7; no sub-step leaves its sets unsettled and no solve fails.
//!
//! # Cost
//!
//! On the Earth-parameter world of seed 1 (release; ticket M4-14) the
//! twelve months, with their potentials (ticket M4-09) and downwind orders,
//! take 0.15, 0.70, 3.4 and 18.7 s on 10,000, 40,000, 160,000 and 650,000
//! cells, and the periodic state (3 years) 0.3, 1.5, 8.2 and 62 s; with
//! the Jacobi-preconditioned solves of ticket M4-06 the periodic state took
//! 3.0, 26.6 and 303 s and 40 minutes on 650,000 cells. With the winds and
//! sea surface of the coupled state the periodic state took 0.35, 1.69 and
//! 8.3 s on 10,000, 40,000 and 160,000 cells, and with its two balance
//! steps (after the first and the second year) 0.46, 2.44 and 15.7 s (ticket
//! M4-22), and on 650,000 cells 61.5 and 106.8 s: each step costs about two
//! thirds of a year on 40,000 cells and 1.3 years on 160,000 and 650,000,
//! mostly its 24 relaxing solves, whose iterations grow with the grid (about
//! 11 each on 40,000 cells and 24 on 160,000). The Newton–Krylov step adds a
//! linearised year to each of them, about as long as a model year, to find
//! that it needs no iteration (ticket M4-23, the same machine idle): 0.47,
//! 2.31, 15.6 and 103.5 s become 0.59, 3.10, 21.5 and 141.9 s on 10,000 to
//! 650,000 cells, 26 to 38 % more, against a Climate stage of about 20
//! minutes on 650,000 cells. On a dry planet each iteration costs a
//! linearised year and a balance step, and saves years: with the balance
//! step alone and with the Newton–Krylov step corner 21 takes 14.6 s (27
//! years) and 5.8 s (5) on 40,000 cells and 113 s (41) and 43 s (6) on
//! 160,000, and 205 s (5) on 650,000; corner 85 7.0 s (14) and 5.2 s (7) on
//! 40,000 and 181 s (17) and 133 s (7) on 650,000; corner 83 on 40,000 cells
//! 9.4 s (13) and 12.6 s (7), corner 93 on 160,000 38.6 s (15) and 42.6 s
//! (10). The energy limit of ticket M4-13 (the rows' four pieces and the
//! second set) makes the periodic state about 20 % longer with the Climate
//! stage's winds and temperatures: Earth 4.36 → 5.23 s on 40,000 cells and
//! 0.87 → 1.04 s on 10,000 (the unlimited months on the same code 4.75 and
//! 0.89 s), the 2,500 W/m² planet on 10,000 cells 0.93 → 1.53 s, 3 → 4
//! years (release, this machine, three runs each).
//!
//! # Calibration
//!
//! Since ticket M4-61 the threshold `r_c`, the gust speed `U_g`, the
//! recycling `β` and the divergent fraction `δ` take the values tuned on
//! Earth's real relief by the Earth calibration (`kuniumi calibrate`,
//! ticket M4-08) in ticket M4-60, with the coupled state's energy balance
//! and the sea surface's `γ` ([`super::sea_surface`], "Calibration"), each
//! within its published range or the range the owner approved with that
//! ticket's plan: `r_c` 0.7 (0.7–0.9), `U_g` 3.75 m/s (0–4), `β` 0.59
//! (0.59–0.65) and `δ` 0.15 (0.15–1), three of them at the ends of their
//! ranges, the zonal profile of the rain asking for more than they can
//! give (follow-up M4-64); `ε_c`, `ε_o`, `τ_c` and `C_E` stay. On Earth's
//! relief (40,000 cells, seed 1) the zonal means of the annual, January
//! and July precipitation depart from GPCP's by 1.106, 0.985 and
//! 1.183 mm/day (RMS over 5° bands; 1.101 over land) and its global mean
//! is 1.7 % below GPCP's (2.644 against 2.691 mm/day), within the owner's
//! thresholds (1.5 mm/day, 1.2 over land, 10 %), against 2.506, 2.942,
//! 3.239 and 1.805 mm/day and +2.7 % with the values before; the
//! equatorial bands (2.5° S to 2.5° N) remain about 2 mm/day too wet and
//! the storm tracks 1–2 mm/day too dry. On the Earth-parameter world of
//! seed 1 (40,000 cells) the coupled state rains 0.937 m/yr with
//! 26.46 kg/m² of precipitable water, still within the targets of ticket
//! M4-06 (1.0 ± 0.1 m/yr, 25 ± 3 kg/m²), and its rain band is broader:
//! 10° S–10° N receives 2.47 times the global mean with the sea surface
//! alone's temperatures (4.07 before; GPCP 1.68 on Earth's relief) and
//! 20–30° N and S 0.585 and 0.503 times (0.03 and 0.02 before; GPCP 0.68
//! and 0.75), while the land of 15–35° N receives 1.112 times the land's
//! mean (0.36 before; follow-up M4-66).
//!
//! Before ticket M4-61 the parameters were those of ticket M4-06 (`r_c`
//! 0.85, `β` 0.6, `δ` 0.5) and the gust speed `U_g` was fitted on the
//! Earth-parameter world (2 m/s, chosen with the owner in ticket M4-06,
//! until ticket M4-37, 1.5 m/s until ticket M4-52, 0.5 m/s until ticket
//! M4-61): on the 40,000-cell
//! Earth-parameter world of seed 1 2 m/s gave a
//! global mean precipitation close to GPCP's, about 2.7 mm/day or 1.0 m/yr
//! (R. F.
//! Adler et al. 2018, "The Global Precipitation Climatology Project (GPCP)
//! monthly analysis (new version 2.3) and a review of 2017 global
//! precipitation", Atmosphere 9, 138), and, with `δ` = 0.5, a precipitable
//! water close to Earth's, about 25 kg/m² (the 1.27 × 10¹⁶ kg of water
//! vapour of K. E. Trenberth & L. Smith 2005, "The mass of the atmosphere:
//! a constraint on global analyses", J. Climate 18, 864–875, over
//! 5.1 × 10¹⁴ m²). With the winds and sea surface of the coupled state of
//! the Climate stage ([`super::coupling`], ticket M4-17) the same `U_g`
//! gives 1.09 m/yr and 24.9 kg/m² on that world (1.04 m/yr at 1 m/s, 1.02
//! at 0), within the same targets, so it was kept. With the mixed layer of
//! the sea surface in the Climate stage (ticket M4-37; [`super::sea_surface`],
//! "The mixed layer"), whose sea is 1–3 K warmer than its air over the
//! tropical oceans, from which the bulk formula evaporates, the coupled
//! state with `A` and `D` fitted again rained 1.104 m/yr at 2 m/s, above
//! the target's 1.1; at 1.5 m/s (the owner's decision: the least change
//! into the target) it rains 1.079 m/yr with 24.6 kg/m² of precipitable
//! water. With the circulation's equatorial easterly and the sea surface's
//! thermocline in the Climate stage (ticket M4-52; [`super::sea_surface`],
//! "The thermocline"), whose warmer equatorial ocean evaporates more, the
//! coupled state with `A` and `D` fitted again rained 1.133 m/yr at
//! 1.5 m/s and 1.112 m/yr at 1 m/s, above the target; at 0.5 m/s (the
//! owner's decision: the least change, in the same steps, into the target)
//! it rains 1.097 m/yr with 23.8 kg/m² of precipitable water (1.090 m/yr
//! at 0). The energy limit (ticket M4-13) takes from it the evaporation
//! that the cells' sunlight does not pay for, mostly the recycling of the
//! wet windward slopes and coasts: the coupled state rains 0.971 m/yr with
//! 23.6 kg/m², still within the targets, so `U_g` was kept. Every planet
//! takes the same parameters: the planet enters through its temperatures,
//! winds, radius, surface pressure (the boiling point) and the energy
//! balance's lapse rate.
//!
//! # Limitations
//!
//! - One column with one profile: the surface air's relative humidity is
//!   the column's, so evaporation in the dry subtropics is high, and there
//!   is no boundary layer apart from the free troposphere beyond `δ`.
//! - The circulation's thermal equator moves only about 7° over the year
//!   (ticket M4-03), so the annual-mean rain band stays on the equator
//!   (Earth's at 5–10° N in July) and is too wet there: with the
//!   parameters of ticket M4-06 about 11 mm/day over 10° S–10° N against
//!   Earth's zonal-mean peak of about 6 mm/day and about 0.1 mm/day at
//!   20–30° against Earth's 1–2; since the values tuned on Earth's relief
//!   (ticket M4-61), which spread the rain, about 2 mm/day too wet on the
//!   equator of Earth's relief: no monsoon rains far from the equator, no
//!   subtropical fronts or tropical cyclones (follow-ups M4-64, M4-65).
//! - Recycling is a fixed fraction, limited by the month's sunlight (ticket
//!   M4-13) but not by soil water (ticket M5-01 computes
//!   evapotranspiration). No eddy diffusion of vapour: the
//!   upwind scheme's own diffusion, about `U Δx / 2`, falls with the
//!   spacing.
//! - Windward slopes rain the whole fall of their column's capacity in the
//!   cell where it happens, without the drift of the condensate over the
//!   crest of Smith & Barstad's delays, and for a column at the threshold
//!   the orographic term adds to it (both are lifting): on the 40,000-cell
//!   Earth-parameter world the wettest cells, slopes at 1–3.7 km under an
//!   upslope wind of 0.05–0.14 m/s, receive up to 73 mm/day in the year
//!   (96 without the orographic term, which rains part of the vapour
//!   further upwind; Earth's wettest places about 32; with the parameters
//!   of ticket M4-06). `ε_o` is provisional.
//! - The latent heat is bounded, not exchanged: the energy limit takes no
//!   heat from the energy balance, whose temperatures carry the latent heat
//!   only through `A`, `B`, `D` and `γ`, fitted to Earth. A hot planet
//!   whose evaporation the limit holds keeps the surface temperatures of
//!   its energy balance (the 2,500 W/m² planet up to 419 K, above the
//!   boiling point at 1 atm, while it evaporates at most its sunlight), and
//!   a cell evaporates its whole sunlight where the bulk formula exceeds it,
//!   with nothing left for its net longwave and sensible fluxes. The limit
//!   gives the ocean nothing for the heat its currents converge.
//! - No snow, ice sheets or sea ice; the vapour pressure of pure water with
//!   constant latent heats; above the boiling point the saturation is held
//!   at it.
//!
//! Everything runs sequentially with IEEE arithmetic and the
//! transcendental functions of [`kuniumi_math::det`], over the cells in
//! index order except the sub-steps' sweeps and solves, which run in each
//! month's downwind order ([`crate::sparse::downwind_order`]: integers and
//! the bits of non-negative shares compared, ties broken by index, so the
//! order itself is deterministic; ticket M4-14); there is no randomness.

use kuniumi_math::{Vec3, det};
use kuniumi_sphere::{SphereGrid, coords};
use kuniumi_world::PlanetParams;

use super::circulation::Circulation;
use super::energy_balance::{EnergyBalanceParams, SUBSTEPS_PER_MONTH, Temperature};
use super::insolation::{MONTHS, monthly_insolation, monthly_zenith_cosine};
use super::sea_surface::SeaSurfaceParams;
use crate::multigrid::{self, Multigrid};
use crate::operators::{self as ops, Gradient, Laplacian, Solve};
use crate::sparse::{SparseMatrix, bicgstab_gauss_seidel, downwind_order};

/// The relative residual at which the solve of a sub-step stops
/// ([`crate::sparse::bicgstab_gauss_seidel`]): 10⁻¹².
pub const SOLVER_TOLERANCE: f64 = 1e-12;

/// The iterations after which a solve stops whether or not it has reached
/// its tolerance: 20,000 (after the sweeps a solve of the Earth-parameter
/// world takes none to about 20; ticket M4-14).
pub const SOLVER_MAX_ITERATIONS: u32 = 20_000;

/// The nonlinear Gauss–Seidel sweeps of each sub-step in the month's
/// downwind order before its active set method (module documentation,
/// "Time stepping"): 40, chosen with the owner in ticket M4-14 from the
/// cost of the periodic state of the Earth-parameter world (650,000 cells:
/// 30, 40, 50 and 60 sweeps 89, 73, 68 and 68 s; 160,000 cells: 20, 30,
/// 40 and 60 sweeps 11.5, 10.1, 10.2 and 13.3 s; prototype). They choose
/// only the start of the solves, not the solution.
pub const NONLINEAR_SWEEPS: u32 = 40;

/// The relative residual at which the solve of the potential of the
/// divergent wind stops ([`crate::multigrid::conjugate_gradient`]):
/// 10⁻¹².
pub const POTENTIAL_TOLERANCE: f64 = 1e-12;

/// The mass of the solve of the potential, per unit of a cell's area
/// (module documentation, "The divergent part"): 10⁻⁹, which fixes the
/// constant that the Laplacian leaves free and changes the divergence by
/// about 10⁻⁹ of itself.
pub const POTENTIAL_MASS: f64 = 1e-9;

/// The most active-set iterations of a sub-step (module documentation,
/// "Time stepping"): 50.
pub const MAX_ACTIVE_SET_ITERATIONS: u32 = 50;

/// The largest change of a monthly-mean vapour (kg/m²) from one year to
/// the next at which the state is periodic: 10⁻⁶ kg/m².
pub const PERIODIC_TOLERANCE_KG_M2: f64 = 1e-6;

/// The most years of [`MoistureModel::periodic_state`]: 20 (10 until ticket
/// M4-23, raised with the owner for the margin of the dry planets on fine
/// grids; module documentation, "The periodic state").
pub const MAX_YEARS: u32 = 20;

/// `μ`, the mass of the year's operator of the balance step, per unit of a
/// cell's area (module documentation, "The periodic state"): 10⁻⁹, a decay
/// of 10⁻⁹ a year, which keeps the operator non-singular where a cell has
/// no outflow and no sink all year (ticket M4-22).
pub const BALANCE_MASS: f64 = 1e-9;

/// The relative residual of each solve of the balance step: 10⁻⁶, as the
/// energy balance's (ticket M4-15). The step only speeds up the approach to
/// the periodic state, whose fixed point does not depend on it (on Earth's
/// world of 160,000 cells it moves the periodic state by 6 × 10⁻¹⁴ kg/m²
/// against 10⁻¹², and takes 1,241 iterations instead of 2,335; ticket
/// M4-22).
const BALANCE_SOLVER_TOLERANCE: f64 = 1e-6;

/// The most GMRES iterations of the Newton–Krylov step (module
/// documentation, "The periodic state"): 5 (ticket M4-23; the prototype's
/// steps took 0 to 5, mostly 1 to 3).
const NEWTON_ITERATIONS: usize = 5;

/// The residual of the Newton–Krylov step's GMRES, relative to the year's
/// change, at which it stops: 10⁻³ (ticket M4-23: 10⁻² left the dry planets
/// of the bounds tests on 10,000 cells 10 more years summed, 10⁻⁴ and 10⁻⁶
/// saved 2 and 9 years for more iterations).
const NEWTON_TOLERANCE: f64 = 1e-3;

/// The sub-steps of the year's mean operator by which the balance step
/// carries the year's mean shift to the year's end: half a year's, 24.
const RELAXING_SUBSTEPS: usize = MONTHS * SUBSTEPS_PER_MONTH / 2;

/// The triple point of water (K).
pub const TRIPLE_POINT_K: f64 = 273.16;

/// The vapour pressure of water at its triple point (Pa): 611.657 Pa.
pub const TRIPLE_POINT_PRESSURE_PA: f64 = 611.657;

/// The latent heat of vaporisation of water at 0 °C (J/kg).
pub const LATENT_HEAT_VAPORISATION_J_KG: f64 = 2.501e6;

/// The latent heat of sublimation of ice at 0 °C (J/kg).
pub const LATENT_HEAT_SUBLIMATION_J_KG: f64 = 2.834e6;

/// The gas constant of water vapour (J kg⁻¹ K⁻¹).
pub const VAPOUR_GAS_CONSTANT_J_KG_K: f64 = 461.5;

/// The density of liquid water (kg/m³), for precipitation and evaporation
/// as depths per second.
pub const LIQUID_WATER_DENSITY_KG_M3: f64 = 1000.0;

/// `x` where it is positive, `+0` elsewhere (never `−0`).
fn positive(x: f64) -> f64 {
    if x > 0.0 { x } else { 0.0 }
}

/// The latent heat (J/kg) at the temperature `t` (K): of vaporisation at
/// and above the triple point, of sublimation below.
fn latent_heat_j_kg(t: f64) -> f64 {
    if t >= TRIPLE_POINT_K {
        LATENT_HEAT_VAPORISATION_J_KG
    } else {
        LATENT_HEAT_SUBLIMATION_J_KG
    }
}

/// The saturation vapour pressure (Pa) at `temperature_k` (K), over water
/// at and above the triple point and over ice below:
/// `e_t exp((L/R_v)(1/T_t − 1/T))` (module documentation, "Saturation").
///
/// # Panics
///
/// If the temperature is not finite and positive.
pub fn saturation_vapour_pressure_pa(temperature_k: f64) -> f64 {
    // Written so that NaN fails.
    assert!(
        temperature_k > 0.0 && temperature_k.is_finite(),
        "the saturation needs a finite positive temperature, got {temperature_k}"
    );
    let l = latent_heat_j_kg(temperature_k);
    TRIPLE_POINT_PRESSURE_PA
        * det::exp(l / VAPOUR_GAS_CONSTANT_J_KG_K * (1.0 / TRIPLE_POINT_K - 1.0 / temperature_k))
}

/// The temperature (K) at which the saturation vapour pressure over water
/// is `pressure_pa`: `1/T_b = 1/T_t − (R_v/L_v) ln(p/e_t)`.
///
/// # Panics
///
/// If the pressure is not finite or not above the triple point's.
pub fn boiling_temperature_k(pressure_pa: f64) -> f64 {
    // Written so that NaN fails.
    assert!(
        pressure_pa > TRIPLE_POINT_PRESSURE_PA && pressure_pa.is_finite(),
        "boiling needs a finite pressure above the triple point, got {pressure_pa} Pa"
    );
    1.0 / (1.0 / TRIPLE_POINT_K
        - VAPOUR_GAS_CONSTANT_J_KG_K / LATENT_HEAT_VAPORISATION_J_KG
            * det::ln(pressure_pa / TRIPLE_POINT_PRESSURE_PA))
}

/// The scale height (m) with which the vapour density of a saturated
/// column falls along the lapse rate `lapse_rate_k_m` (K/m) above a surface
/// at `temperature_k` (K): `R_v T² / (Γ (L − R_v T))`, with the latent heat
/// of [`saturation_vapour_pressure_pa`].
///
/// # Panics
///
/// If the temperature is not finite and positive or not below `L/R_v`
/// (5,419 K over water), or the lapse rate not finite and positive.
pub fn vapour_scale_height_m(temperature_k: f64, lapse_rate_k_m: f64) -> f64 {
    let l = latent_heat_j_kg(temperature_k);
    let r = VAPOUR_GAS_CONSTANT_J_KG_K;
    // Written so that NaN fails.
    assert!(
        temperature_k > 0.0 && temperature_k.is_finite() && l - r * temperature_k > 0.0,
        "the scale height needs a positive temperature below L/R_v, got {temperature_k}"
    );
    assert!(
        lapse_rate_k_m > 0.0 && lapse_rate_k_m.is_finite(),
        "the scale height needs a finite positive lapse rate, got {lapse_rate_k_m}"
    );
    r * temperature_k * temperature_k / (lapse_rate_k_m * (l - r * temperature_k))
}

/// The parameters of the moisture (module documentation; ticket M4-06).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MoistureParams {
    /// `r_c`, the share of the column's saturated vapour above which the
    /// excess rains, in `(0, 1]`.
    pub precipitation_threshold: f64,
    /// `τ_c` (s), the time in which the excess rains.
    pub condensation_time_s: f64,
    /// `C_E`, the Dalton number of the bulk formula of evaporation.
    pub dalton_number: f64,
    /// `U_g` (m/s), the gust speed added to the monthly wind's in the bulk
    /// formula.
    pub gust_speed_m_s: f64,
    /// `β`, the share of the land's precipitation that evaporates again,
    /// in `[0, 1]`.
    pub recycling_fraction: f64,
    /// `ε_c`, the share of the vapour brought by the net convergence that
    /// rains at once.
    pub convergence_efficiency: f64,
    /// `ε_o`, the share of the vapour lifted by the upslope wind that rains.
    pub orographic_efficiency: f64,
    /// `δ`, the share of the column that the divergent part of the wind
    /// carries, in `[0, 1]`.
    pub divergent_fraction: f64,
    /// `Γ` (K/m), the lapse rate of the energy balance.
    pub lapse_rate_k_m: f64,
    /// The planet's surface pressure (Pa), for the boiling point.
    pub surface_pressure_pa: f64,
    /// The planet's radius (m).
    pub radius_m: f64,
}

impl MoistureParams {
    /// `r_c`: 0.7, tuned on Earth's relief within the published thresholds
    /// of the relative humidity above which the excess rains, 0.7 (D. M. W.
    /// Frierson 2007, "The dynamics of idealized convection schemes and
    /// their effect on the zonally averaged tropical circulation", J. Atmos.
    /// Sci. 64, 1959–1976) to 0.9 (Molteni 2003), at its lower end (module
    /// documentation, "Calibration"; ticket M4-60, the default since ticket
    /// M4-61; 0.85, the threshold of the UVic model, Weaver et al. 2001,
    /// before).
    pub const PRECIPITATION_THRESHOLD: f64 = 0.7;

    /// `τ_c`: 4 hours, SPEEDY's large-scale condensation (Molteni 2003).
    pub const CONDENSATION_TIME_S: f64 = 14_400.0;

    /// `C_E`: 1.2 × 10⁻³, the neutral Dalton number of HEXOS (DeCosmo et
    /// al. 1996).
    pub const DALTON_NUMBER: f64 = 1.2e-3;

    /// `U_g`: 3.75 m/s, tuned on Earth's relief within 0–4 m/s, a range
    /// without a published source approved by the owner with ticket M4-60's
    /// plan: convective gusts of about 1 m/s (J. S. Godfrey & A. C. M.
    /// Beljaars 1991, "On the turbulent fluxes of buoyancy, heat and
    /// moisture at the air-sea interface at low wind speeds", J. Geophys.
    /// Res. 96, 22043–22048) and the sub-monthly winds that a monthly-mean
    /// wind leaves out (module documentation, "Calibration"; ticket M4-60,
    /// the default since ticket M4-61; 0.5 m/s since ticket M4-52, 1.5 m/s
    /// since ticket M4-37, 2 m/s before, each fitted on the Earth-parameter
    /// world).
    pub const GUST_SPEED_M_S: f64 = 3.75;

    /// `β`: 0.59, the land's evaporation over its precipitation, tuned on
    /// Earth's relief within the observed 0.59 (Oki & Kanae 2006) to 0.65
    /// (Trenberth et al. 2007), at its lower end (module documentation,
    /// "Calibration"; ticket M4-60, the default since ticket M4-61; 0.6
    /// before).
    pub const RECYCLING_FRACTION: f64 = 0.59;

    /// `ε_c`: 1, all of it (Kuo 1974 with no moistening share).
    pub const CONVERGENCE_EFFICIENCY: f64 = 1.0;

    /// `ε_o`: 0.75, about `Γ_m/γ` of Smith & Barstad (2004); provisional.
    pub const OROGRAPHIC_EFFICIENCY: f64 = 0.75;

    /// `δ`: 0.15, tuned on Earth's relief within 0.15–1, a range without a
    /// published value approved by the owner with ticket M4-60's plan, at
    /// its lower end: the model's estimate of the gross moisture
    /// stratification is 0.5 in the trade-wind boundary layer and less
    /// under a moister free troposphere (module documentation, "The
    /// divergent part" and "Calibration"; ticket M4-60, the default since
    /// ticket M4-61; 0.5 before).
    pub const DIVERGENT_FRACTION: f64 = 0.15;

    /// Earth's parameters: [`for_planet`](Self::for_planet) of
    /// [`PlanetParams::earth`].
    pub fn earth() -> Self {
        Self::for_planet(&PlanetParams::earth())
    }

    /// The parameters of the planet `params`: the constants above, the
    /// lapse rate of its energy balance
    /// ([`EnergyBalanceParams::for_planet`]), its surface pressure and its
    /// radius.
    pub fn for_planet(params: &PlanetParams) -> Self {
        Self {
            precipitation_threshold: Self::PRECIPITATION_THRESHOLD,
            condensation_time_s: Self::CONDENSATION_TIME_S,
            dalton_number: Self::DALTON_NUMBER,
            gust_speed_m_s: Self::GUST_SPEED_M_S,
            recycling_fraction: Self::RECYCLING_FRACTION,
            convergence_efficiency: Self::CONVERGENCE_EFFICIENCY,
            orographic_efficiency: Self::OROGRAPHIC_EFFICIENCY,
            divergent_fraction: Self::DIVERGENT_FRACTION,
            lapse_rate_k_m: EnergyBalanceParams::for_planet(params).lapse_rate_k_m,
            surface_pressure_pa: params.surface_pressure_pa,
            radius_m: params.radius_m,
        }
    }

    /// Whether every parameter is in its range (written so that NaN fails).
    pub(crate) fn is_valid(&self) -> bool {
        let non_negative = |x: f64| x >= 0.0 && x.is_finite();
        let positive = |x: f64| x > 0.0 && x.is_finite();
        let fraction = |x: f64| (0.0..=1.0).contains(&x);
        self.precipitation_threshold > 0.0
            && self.precipitation_threshold <= 1.0
            && positive(self.condensation_time_s)
            && non_negative(self.dalton_number)
            && non_negative(self.gust_speed_m_s)
            && fraction(self.recycling_fraction)
            && non_negative(self.convergence_efficiency)
            && non_negative(self.orographic_efficiency)
            && fraction(self.divergent_fraction)
            && positive(self.lapse_rate_k_m)
            && self.surface_pressure_pa > TRIPLE_POINT_PRESSURE_PA
            && self.surface_pressure_pa.is_finite()
            && positive(self.radius_m)
    }
}

/// The coefficients of one month (module documentation), built by
/// [`MoistureModel::month`] from its winds and surface temperatures, or by
/// [`MoistureModel::month_limited`] with the energy that limits its
/// evaporation too.
#[derive(Clone, Debug, PartialEq)]
pub struct MoistureMonth {
    /// `c_e` per CSR entry, out of the cell (s⁻¹ in the units of the rows).
    flow: Vec<f64>,
    /// `D`, the divergence of the surface wind (s⁻¹).
    divergence_per_s: Vec<f64>,
    /// The divergence of the flows, `δ D` (s⁻¹).
    effective_divergence_per_s: Vec<f64>,
    /// `v·∇z` (m/s).
    upslope_m_s: Vec<f64>,
    /// `ρ_vs` (kg/m³).
    saturation_density_kg_m3: Vec<f64>,
    /// `H_w` (m).
    scale_height_m: Vec<f64>,
    /// `W_s` (kg/m²).
    saturated_kg_m2: Vec<f64>,
    /// `C_E U` on the ocean, 0 on land (m/s).
    exchange_m_s: Vec<f64>,
    /// `ε_c (−δ D)⁺ + ε_o (v·∇z)⁺ / H_w` (s⁻¹).
    lift_per_s: Vec<f64>,
    /// `E_max = G / L(T_s)`, the most a cell evaporates (kg m⁻² s⁻¹),
    /// infinite where the month is not limited ([`MoistureModel::month`]).
    evaporation_limit_kg_m2_s: Vec<f64>,
    /// The downwind order of the month's sub-step matrix: `order[q]` is the
    /// cell in place `q`.
    order: Vec<u32>,
    /// The upwind advection renumbered in `order`
    /// ([`SparseMatrix::permuted`]): the outflows on the diagonal, the
    /// inflows off it.
    advection: SparseMatrix,
    /// What the solve of the potential did.
    potential: Solve,
}

impl MoistureMonth {
    /// The flow `c_e` of every CSR entry, out of the cell (s⁻¹ in the units
    /// of the rows: m/s times the edge's length in radians over the radius);
    /// the flows of an edge cancel bit for bit.
    pub fn flow(&self) -> &[f64] {
        &self.flow
    }

    /// The divergence `D` of the surface wind of each cell (s⁻¹).
    pub fn divergence_per_s(&self) -> &[f64] {
        &self.divergence_per_s
    }

    /// The divergence of the model's flows of each cell, `δ D` (s⁻¹).
    pub fn effective_divergence_per_s(&self) -> &[f64] {
        &self.effective_divergence_per_s
    }

    /// The upslope wind `v·∇z` of each cell (m/s).
    pub fn upslope_m_s(&self) -> &[f64] {
        &self.upslope_m_s
    }

    /// The saturated vapour density `ρ_vs` at each cell's surface
    /// temperature (kg/m³).
    pub fn saturation_density_kg_m3(&self) -> &[f64] {
        &self.saturation_density_kg_m3
    }

    /// The scale height `H_w` of each cell's saturated column (m).
    pub fn scale_height_m(&self) -> &[f64] {
        &self.scale_height_m
    }

    /// The saturated column `W_s` of each cell (kg/m²).
    pub fn saturated_kg_m2(&self) -> &[f64] {
        &self.saturated_kg_m2
    }

    /// The most each cell evaporates in a sub-step of the month,
    /// `E_max = G / L(T_s)` (kg m⁻² s⁻¹; module documentation, "The energy
    /// limit"): infinite in a month of [`MoistureModel::month`], which is
    /// not limited.
    pub fn evaporation_limit_kg_m2_s(&self) -> &[f64] {
        &self.evaporation_limit_kg_m2_s
    }

    /// What the solve of the potential of the divergent wind did (nothing
    /// to solve where `δ` = 1).
    pub fn potential_solve(&self) -> Solve {
        self.potential
    }

    /// The downwind order of the month's cells
    /// ([`crate::sparse::downwind_order`] of its sub-step matrix without
    /// the saturation excess; module documentation, "Time stepping"):
    /// `order[q]` is the cell in place `q`, after the cells that flow into
    /// it except where closed streamlines are cut.
    pub fn downwind_order(&self) -> &[u32] {
        &self.order
    }
}

/// One sub-step of the moisture ([`MoistureModel::substep`]): the
/// precipitation and evaporation of every cell and the global means of the
/// budget (kg m⁻² s⁻¹ over the sphere), with `storage = evaporation −
/// precipitation` up to the solver's tolerance.
#[derive(Clone, Debug, PartialEq)]
pub struct MoistureStep {
    /// The precipitation of each cell (kg m⁻² s⁻¹).
    pub precipitation_kg_m2_s: Vec<f64>,
    /// The evaporation of each cell (kg m⁻² s⁻¹; negative where dew forms).
    pub evaporation_kg_m2_s: Vec<f64>,
    /// The mean change of the vapour, `(W' − W)/Δt`.
    pub storage_mean_kg_m2_s: f64,
    /// The mean evaporation.
    pub evaporation_mean_kg_m2_s: f64,
    /// The mean precipitation.
    pub precipitation_mean_kg_m2_s: f64,
    /// The set of the last solve: the cells whose excess over the
    /// threshold rains (the cells above the threshold where `settled`).
    pub active: Vec<bool>,
    /// The other set of the last solve: the cells whose evaporation is
    /// their limit `E_max` (module documentation, "The energy limit"; those
    /// whose bulk evaporation or recycling exceeds it where `settled`).
    pub limited: Vec<bool>,
    /// The linear solves of the active set method, after the sweeps.
    pub active_set_iterations: u32,
    /// Whether the active set repeated within
    /// [`MAX_ACTIVE_SET_ITERATIONS`] (otherwise the last solve's set is
    /// kept, and a cell of it below the threshold rains a negative excess).
    pub settled: bool,
    /// Whether every solve reached its tolerance.
    pub solves_converged: bool,
}

/// The water budget of a year (kg over the planet): the change of the
/// vapour, the evaporation and the precipitation, with
/// `storage = evaporation − precipitation` up to the solver.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WaterBudget {
    /// The change of the planet's vapour over the year (kg).
    pub storage_kg: f64,
    /// The year's evaporation (kg).
    pub evaporation_kg: f64,
    /// The year's precipitation (kg).
    pub precipitation_kg: f64,
}

/// The monthly moisture of a planet in its periodic state
/// ([`MoistureModel::periodic_state`]).
#[derive(Clone, Debug, PartialEq)]
pub struct Moisture {
    /// The monthly-mean precipitation of each cell, as liquid water (m/s).
    pub precipitation_m_s: [Vec<f64>; MONTHS],
    /// The monthly-mean evaporation of each cell, as liquid water (m/s;
    /// negative where dew forms).
    pub evaporation_m_s: [Vec<f64>; MONTHS],
    /// The monthly-mean column water vapour of each cell (kg/m²).
    pub vapour_kg_m2: [Vec<f64>; MONTHS],
    /// The water budget of the last year.
    pub budget: WaterBudget,
    /// The years run.
    pub years: u32,
    /// The largest change of a monthly-mean vapour in the last year
    /// (kg/m²; infinite after one year).
    pub change_kg_m2: f64,
    /// Whether the state is periodic (`change_kg_m2` within
    /// [`PERIODIC_TOLERANCE_KG_M2`]).
    pub converged: bool,
    /// The sub-steps whose active set did not settle.
    pub unsettled_steps: u32,
    /// The monthly potentials, the sub-steps and the steps after the years
    /// (the Newton–Krylov steps with their balance steps) that had a solve
    /// that did not reach its tolerance (one with several such solves
    /// counts once).
    pub failed_solves: u32,
}

/// The moisture of a planet on a grid (module documentation): the
/// parameters, the geometry of the Voronoi edges, the ocean, the slope of
/// the relief and the Laplacian, computed once ([`MoistureModel::new`]).
#[derive(Clone, Debug)]
pub struct MoistureModel {
    params: MoistureParams,
    /// CSR offsets of the grid.
    offsets: Vec<u32>,
    /// The neighbours, as in the grid.
    neighbors: Vec<u32>,
    /// The CSR entry of each pair seen from the other side.
    reverse: Vec<u32>,
    /// The unit chord from the cell towards each neighbour.
    chords: Vec<Vec3>,
    /// The length of each Voronoi edge on the unit sphere (rad).
    lengths_rad: Vec<f64>,
    /// The east unit vector of each cell.
    east: Vec<Vec3>,
    /// The north unit vector of each cell.
    north: Vec<Vec3>,
    /// The area of each cell (sr).
    areas_sr: Vec<f64>,
    /// The sum of the areas (sr).
    total_area_sr: f64,
    /// Whether each cell is ocean.
    ocean: Vec<bool>,
    /// The slope of the height above sea level, east and north (m/m).
    slope_east: Vec<f64>,
    /// See `slope_east`.
    slope_north: Vec<f64>,
    /// The Laplacian of the grid.
    laplacian: Laplacian,
    /// The multigrid of the potential's matrix `10⁻⁹ a + L`, the same
    /// every month, which holds the matrix; none where `δ` = 1, which needs
    /// no potential.
    potential: Option<Multigrid>,
    /// The boiling point at the surface pressure (K).
    boiling_k: f64,
    /// The length of a sub-step (s).
    substep_s: f64,
}

impl MoistureModel {
    /// The moisture of the surface `heights_m` (m, one per cell of `grid`,
    /// on the datum of `sea_level_m`; ocean where at most the sea level)
    /// of a planet whose year lasts `orbital_period_s`, with the parameters
    /// `params`.
    ///
    /// # Panics
    ///
    /// If a parameter is out of range; if `heights_m` does not hold one
    /// finite height per cell or the sea level is not finite; if the year
    /// is not finite and positive.
    pub fn new(
        params: &MoistureParams,
        grid: &SphereGrid,
        heights_m: &[f64],
        sea_level_m: f64,
        orbital_period_s: f64,
    ) -> Self {
        assert!(
            params.is_valid(),
            "the moisture needs a threshold in (0, 1], fractions β and δ in [0, 1], a surface \
             pressure above the triple point and finite non-negative parameters, got {params:?}"
        );
        let n = grid.len();
        assert_eq!(
            heights_m.len(),
            n,
            "the moisture needs one height per cell: {} heights for {n} cells",
            heights_m.len()
        );
        assert!(
            heights_m.iter().all(|h| h.is_finite()) && sea_level_m.is_finite(),
            "the moisture needs finite heights and a finite sea level"
        );
        // Written so that NaN fails.
        assert!(
            orbital_period_s > 0.0 && orbital_period_s.is_finite(),
            "the moisture needs a finite positive year, got {orbital_period_s}"
        );
        let mut offsets = Vec::with_capacity(n + 1);
        let mut neighbors = Vec::new();
        let mut chords = Vec::new();
        let mut lengths_rad = Vec::new();
        offsets.push(0u32);
        for i in 0..n as u32 {
            let p = grid.position(i);
            neighbors.extend_from_slice(grid.neighbors(i));
            lengths_rad.extend_from_slice(grid.edge_lengths_rad(i));
            for &j in grid.neighbors(i) {
                let d = grid.position(j) - p;
                chords.push(d / d.length());
            }
            // At most 6n − 12 entries, as in the grid's own u32 offsets.
            offsets.push(neighbors.len() as u32);
        }
        let mut reverse = Vec::with_capacity(neighbors.len());
        for i in 0..n {
            for k in offsets[i] as usize..offsets[i + 1] as usize {
                let j = neighbors[k] as usize;
                let back = (offsets[j] as usize..offsets[j + 1] as usize)
                    .find(|&b| neighbors[b] as usize == i)
                    .expect("the grid's neighbours are symmetric");
                reverse.push(back as u32);
            }
        }
        let ocean: Vec<bool> = heights_m.iter().map(|&h| h <= sea_level_m).collect();
        let elevation_m: Vec<f64> = heights_m
            .iter()
            .map(|&h| {
                if h <= sea_level_m {
                    0.0
                } else {
                    h - sea_level_m
                }
            })
            .collect();
        let (slope_east, slope_north) = Gradient::new(grid).apply(&elevation_m);
        let radius = params.radius_m;
        let areas_sr: Vec<f64> = (0..n as u32).map(|i| grid.area_sr(i)).collect();
        let total_area_sr = areas_sr.iter().sum();
        let laplacian = Laplacian::new(grid);
        let potential = (params.divergent_fraction < 1.0).then(|| {
            let mass: Vec<f64> = areas_sr.iter().map(|a| POTENTIAL_MASS * a).collect();
            Multigrid::new(laplacian.matrix(&mass, 1.0))
        });
        Self {
            params: *params,
            offsets,
            neighbors,
            reverse,
            chords,
            lengths_rad,
            east: grid.positions().iter().map(|&p| coords::east(p)).collect(),
            north: grid.positions().iter().map(|&p| coords::north(p)).collect(),
            areas_sr,
            total_area_sr,
            ocean,
            slope_east: slope_east.iter().map(|g| g / radius).collect(),
            slope_north: slope_north.iter().map(|g| g / radius).collect(),
            laplacian,
            potential,
            boiling_k: boiling_temperature_k(params.surface_pressure_pa),
            substep_s: orbital_period_s / (MONTHS * SUBSTEPS_PER_MONTH) as f64,
        }
    }

    /// The parameters.
    pub fn params(&self) -> &MoistureParams {
        &self.params
    }

    /// The number of cells.
    pub fn len(&self) -> usize {
        self.areas_sr.len()
    }

    /// Whether there are no cells.
    pub fn is_empty(&self) -> bool {
        self.areas_sr.is_empty()
    }

    /// Whether each cell is ocean.
    pub fn ocean(&self) -> &[bool] {
        &self.ocean
    }

    /// The length of a sub-step (s): the year over 48.
    pub fn substep_s(&self) -> f64 {
        self.substep_s
    }

    /// The CSR range of cell `i`.
    fn range(&self, i: usize) -> core::ops::Range<usize> {
        self.offsets[i] as usize..self.offsets[i + 1] as usize
    }

    /// The coefficients of a month with the surface wind `wind_east_m_s`
    /// and `wind_north_m_s` (m/s, ticket M4-03) and the surface
    /// temperatures `surface_k` (K, ticket M4-02 or M4-05) of every cell
    /// (module documentation, "The model"), whose evaporation is not
    /// limited by energy (the model of ticket M4-06; [`month_limited`]
    /// limits it).
    ///
    /// [`month_limited`]: Self::month_limited
    ///
    /// # Panics
    ///
    /// If the inputs do not hold one value per cell, a wind is not finite
    /// or a temperature not finite and positive.
    pub fn month(
        &self,
        wind_east_m_s: &[f64],
        wind_north_m_s: &[f64],
        surface_k: &[f64],
    ) -> MoistureMonth {
        self.build_month(wind_east_m_s, wind_north_m_s, surface_k, None)
    }

    /// As [`month`](Self::month), with each cell's evaporation limited to
    /// what the energy `energy_w_m2` (W/m², one per cell: `G`,
    /// [`evaporation_energy_w_m2`]) pays for, `E_max = G / L(T_s)` with the
    /// latent heat of the saturation at the cell's surface temperature
    /// (module documentation, "The energy limit"; ticket M4-13).
    ///
    /// # Panics
    ///
    /// As [`month`](Self::month), and if `energy_w_m2` does not hold one
    /// finite non-negative value per cell.
    pub fn month_limited(
        &self,
        wind_east_m_s: &[f64],
        wind_north_m_s: &[f64],
        surface_k: &[f64],
        energy_w_m2: &[f64],
    ) -> MoistureMonth {
        let n = self.len();
        assert_eq!(
            energy_w_m2.len(),
            n,
            "a limited month needs one energy per cell: {} for {n} cells",
            energy_w_m2.len()
        );
        // Written so that NaN fails.
        assert!(
            energy_w_m2.iter().all(|&g| g >= 0.0 && g.is_finite()),
            "a limited month needs finite non-negative energies"
        );
        self.build_month(wind_east_m_s, wind_north_m_s, surface_k, Some(energy_w_m2))
    }

    /// The month of [`month`](Self::month) and
    /// [`month_limited`](Self::month_limited), limited by `energy_w_m2`
    /// where given (checked by the caller).
    fn build_month(
        &self,
        wind_east_m_s: &[f64],
        wind_north_m_s: &[f64],
        surface_k: &[f64],
        energy_w_m2: Option<&[f64]>,
    ) -> MoistureMonth {
        let n = self.len();
        assert!(
            wind_east_m_s.len() == n && wind_north_m_s.len() == n && surface_k.len() == n,
            "a month needs one wind and one temperature per cell: {}, {} and {} for {n} cells",
            wind_east_m_s.len(),
            wind_north_m_s.len(),
            surface_k.len()
        );
        assert!(
            wind_east_m_s
                .iter()
                .chain(wind_north_m_s)
                .all(|v| v.is_finite())
                && surface_k.iter().all(|&t| t > 0.0 && t.is_finite()),
            "a month needs finite winds and positive finite temperatures"
        );
        let p = &self.params;
        let wind: Vec<Vec3> = (0..n)
            .map(|i| self.east[i] * wind_east_m_s[i] + self.north[i] * wind_north_m_s[i])
            .collect();
        // The flows of the averaged edge winds, once per edge.
        let entries = self.neighbors.len();
        let mut surface_flow = vec![0.0; entries];
        for i in 0..n {
            for k in self.range(i) {
                let j = self.neighbors[k] as usize;
                if i < j {
                    let u = 0.5 * (wind[i] + wind[j]).dot(self.chords[k]);
                    let c = u * self.lengths_rad[k] / p.radius_m;
                    surface_flow[k] = c;
                    surface_flow[self.reverse[k] as usize] = -c;
                }
            }
        }
        let outflow = |flow: &[f64], i: usize| self.range(i).map(|k| flow[k]).sum::<f64>();
        let divergence_per_s: Vec<f64> = (0..n)
            .map(|i| outflow(&surface_flow, i) / self.areas_sr[i])
            .collect();
        // The divergent part, scaled by δ.
        let (flow, potential) = if let Some(hierarchy) = &self.potential {
            let rhs: Vec<f64> = (0..n).map(|i| -outflow(&surface_flow, i)).collect();
            let mut chi = vec![0.0; n];
            let solve = multigrid::conjugate_gradient(
                hierarchy.matrix(),
                hierarchy,
                &rhs,
                POTENTIAL_TOLERANCE,
                ops::SOLVER_MAX_ITERATIONS,
                &mut chi,
            );
            let scale = 1.0 - p.divergent_fraction;
            let mut flow = vec![0.0; entries];
            for i in 0..n {
                let weights = self.laplacian.weights(i as u32);
                for (s, k) in self.range(i).enumerate() {
                    let j = self.neighbors[k] as usize;
                    if i < j {
                        let c = surface_flow[k] - scale * ((chi[j] - chi[i]) * weights[s]);
                        flow[k] = c;
                        flow[self.reverse[k] as usize] = -c;
                    }
                }
            }
            (flow, solve)
        } else {
            (surface_flow, Solve::new(0, 0.0, true))
        };
        let effective_divergence_per_s: Vec<f64> = (0..n)
            .map(|i| outflow(&flow, i) / self.areas_sr[i])
            .collect();
        // The cells' coefficients.
        let mut upslope_m_s = Vec::with_capacity(n);
        let mut saturation_density_kg_m3 = Vec::with_capacity(n);
        let mut scale_height_m = Vec::with_capacity(n);
        let mut saturated_kg_m2 = Vec::with_capacity(n);
        let mut exchange_m_s = Vec::with_capacity(n);
        let mut lift_per_s = Vec::with_capacity(n);
        for i in 0..n {
            let (u, v) = (wind_east_m_s[i], wind_north_m_s[i]);
            let up = u * self.slope_east[i] + v * self.slope_north[i];
            let t = if surface_k[i] < self.boiling_k {
                surface_k[i]
            } else {
                self.boiling_k
            };
            let rho = saturation_vapour_pressure_pa(t) / (VAPOUR_GAS_CONSTANT_J_KG_K * t);
            let h = vapour_scale_height_m(t, p.lapse_rate_k_m);
            let speed = (u * u + v * v + p.gust_speed_m_s * p.gust_speed_m_s).sqrt();
            upslope_m_s.push(up);
            saturation_density_kg_m3.push(rho);
            scale_height_m.push(h);
            saturated_kg_m2.push(rho * h);
            exchange_m_s.push(if self.ocean[i] {
                p.dalton_number * speed
            } else {
                0.0
            });
            lift_per_s.push(
                p.convergence_efficiency * positive(-effective_divergence_per_s[i])
                    + p.orographic_efficiency * positive(up) / h,
            );
        }
        // The upwind advection: outflows on the diagonal, inflows off it.
        let mut outflows = Vec::with_capacity(n);
        let mut rows: Vec<Vec<(u32, f64)>> = Vec::with_capacity(n);
        for i in 0..n {
            let mut out = 0.0;
            let mut row = Vec::with_capacity(self.range(i).len());
            for k in self.range(i) {
                let c = flow[k];
                out += positive(c);
                if c < 0.0 {
                    row.push((self.neighbors[k], c));
                }
            }
            row.sort_by_key(|e| e.0);
            outflows.push(out);
            rows.push(row);
        }
        // The downwind order of the sub-step matrix without the excess (the
        // same in every sub-step of the month), and the advection in it.
        let sub_step: Vec<f64> = (0..n)
            .map(|i| {
                outflows[i]
                    + self.own_coefficient(i, lift_per_s[i], exchange_m_s[i], scale_height_m[i])
            })
            .collect();
        let advection = SparseMatrix::from_rows(sub_step, &rows);
        let order = downwind_order(&advection);
        let evaporation_limit_kg_m2_s = match energy_w_m2 {
            Some(energy) => (0..n)
                .map(|i| energy[i] / latent_heat_j_kg(surface_k[i]))
                .collect(),
            None => vec![f64::INFINITY; n],
        };
        let advection = advection
            .permuted(&order)
            .with_diagonal(order.iter().map(|&i| outflows[i as usize]).collect());
        MoistureMonth {
            flow,
            divergence_per_s,
            effective_divergence_per_s,
            upslope_m_s,
            saturation_density_kg_m3,
            scale_height_m,
            saturated_kg_m2,
            exchange_m_s,
            lift_per_s,
            evaporation_limit_kg_m2_s,
            order,
            advection,
            potential,
        }
    }

    /// The vapour flux (kg/s) out of each cell through each of its Voronoi
    /// edges in the month `month` for the vapour `vapour_kg_m2` (kg/m²), per
    /// CSR entry in the order of [`SphereGrid::neighbors`]: the flow times
    /// the upwind cell's vapour times `R²`; the fluxes of an edge cancel bit
    /// for bit.
    ///
    /// # Panics
    ///
    /// If `vapour_kg_m2` does not hold one value per cell.
    pub fn vapour_flux_kg_s(&self, month: &MoistureMonth, vapour_kg_m2: &[f64]) -> Vec<f64> {
        let n = self.len();
        assert_eq!(vapour_kg_m2.len(), n, "one vapour per cell");
        let r2 = self.params.radius_m * self.params.radius_m;
        let mut flux = Vec::with_capacity(self.neighbors.len());
        for i in 0..n {
            for k in self.range(i) {
                let c = month.flow[k];
                let up = if c > 0.0 {
                    vapour_kg_m2[i]
                } else {
                    vapour_kg_m2[self.neighbors[k] as usize]
                };
                flux.push(c * up * r2);
            }
        }
        flux
    }

    /// The threshold `r_c W_s` of every cell in the month `month` (kg/m²):
    /// the vapour above which the excess rains (module documentation, "The
    /// model"). The periodic state of ticket M4-06 started from it; since
    /// ticket M4-22 it starts from no vapour ("The periodic state").
    pub fn threshold_kg_m2(&self, month: &MoistureMonth) -> Vec<f64> {
        month
            .saturated_kg_m2
            .iter()
            .map(|w| self.params.precipitation_threshold * w)
            .collect()
    }

    /// The share of a cell's precipitation that leaves its column: 1 on the
    /// ocean, `1 − β` on land, where the share `β` evaporates again.
    fn keep(&self, i: usize) -> f64 {
        if self.ocean[i] {
            1.0
        } else {
            1.0 - self.params.recycling_fraction
        }
    }

    /// The coefficient of cell `i`'s own vapour in its row of a sub-step
    /// besides the outflows and the saturation excess (module documentation,
    /// "Time stepping"): `a_i/Δt + a_i keep lift`, plus the ocean's
    /// `a_i C_E U / H_w`, with the month's lift `lift_per_s` (s⁻¹), exchange
    /// `C_E U` (`exchange_m_s`, m/s) and scale height `scale_height_m` (m).
    /// The month's downwind order and every sub-step use it.
    fn own_coefficient(
        &self,
        i: usize,
        lift_per_s: f64,
        exchange_m_s: f64,
        scale_height_m: f64,
    ) -> f64 {
        let a = self.areas_sr[i];
        let mut d = a / self.substep_s + a * self.keep(i) * lift_per_s;
        if self.ocean[i] {
            d += a * exchange_m_s / scale_height_m;
        }
        d
    }

    /// The rows of a sub-step of the month `month` from the vapour
    /// `vapour_kg_m2` in the month's downwind order (module documentation,
    /// "Time stepping" and "The energy limit"); the inputs are checked by
    /// the caller.
    fn rows(&self, month: &MoistureMonth, vapour_kg_m2: &[f64]) -> SubstepRows {
        let n = self.len();
        let p = &self.params;
        let dt = self.substep_s;
        let tau = p.condensation_time_s;
        let mut rows = SubstepRows {
            diagonal: Vec::with_capacity(n),
            rhs: Vec::with_capacity(n),
            limit: Vec::with_capacity(n),
            limited_at: Vec::with_capacity(n),
            limited_below: Vec::with_capacity(n),
        };
        for (q, &i) in month.order.iter().enumerate() {
            let i = i as usize;
            let a = self.areas_sr[i];
            let keep = self.keep(i);
            let lift = month.lift_per_s[i];
            let exchange = month.exchange_m_s[i];
            let d = self.own_coefficient(i, lift, exchange, month.scale_height_m[i]);
            let stored = a * vapour_kg_m2[i] / dt;
            let mut b = stored;
            if self.ocean[i] {
                b += a * exchange * month.saturation_density_kg_m3[i];
            }
            let threshold = p.precipitation_threshold * month.saturated_kg_m2[i];
            let out = month.advection.diagonal()[q];
            let dry_diagonal = out + d;
            let wet_diagonal = out + (d + a * keep / tau);
            let dry_rhs = b;
            let wet_rhs = b + a * keep * threshold / tau;
            let e_max = month.evaporation_limit_kg_m2_s[i];
            // The limited pieces: the evaporation E_max, no exchange, and
            // on land all the precipitation lost (keep 1).
            let (limited_diagonal, limited_rhs, at) = if e_max.is_finite() {
                let own = a / dt + a * lift;
                let limited = stored + a * e_max;
                let at = if self.ocean[i] {
                    if exchange > 0.0 {
                        month.scale_height_m[i]
                            * (month.saturation_density_kg_m3[i] - e_max / exchange)
                    } else {
                        f64::NEG_INFINITY
                    }
                } else if p.recycling_fraction > 0.0 {
                    // Where β P(W) reaches E_max, P = lift W + (W − r_c W_s)⁺/τ_c.
                    let reached = e_max / p.recycling_fraction;
                    if lift * threshold > reached {
                        reached / lift
                    } else {
                        (reached + threshold / tau) / (lift + 1.0 / tau)
                    }
                } else {
                    f64::INFINITY
                };
                (
                    [out + own, out + (own + a / tau)],
                    [limited, limited + a * threshold / tau],
                    at,
                )
            } else {
                let at = if self.ocean[i] {
                    f64::NEG_INFINITY
                } else {
                    f64::INFINITY
                };
                ([dry_diagonal, wet_diagonal], [dry_rhs, wet_rhs], at)
            };
            rows.diagonal.push([
                dry_diagonal,
                limited_diagonal[0],
                wet_diagonal,
                limited_diagonal[1],
            ]);
            rows.rhs
                .push([dry_rhs, limited_rhs[0], wet_rhs, limited_rhs[1]]);
            rows.limit.push(threshold);
            rows.limited_at.push(at);
            rows.limited_below.push(self.ocean[i]);
        }
        rows
    }

    /// One backward-Euler sub-step of the month `month` from the vapour
    /// `vapour_kg_m2` (kg/m², replaced by the new one): the nonlinear
    /// Gauss–Seidel sweeps in the month's downwind order, then the active
    /// set method from their result (module documentation, "Time
    /// stepping"); the sets of its last solve are the step's
    /// [`MoistureStep::active`] and [`MoistureStep::limited`].
    ///
    /// # Panics
    ///
    /// If `month` is not of this model's grid, if `vapour_kg_m2` does not
    /// hold one value per cell, or a vapour is not finite.
    pub fn substep(&self, month: &MoistureMonth, vapour_kg_m2: &mut [f64]) -> MoistureStep {
        let n = self.len();
        assert!(
            month.lift_per_s.len() == n
                && month.order.len() == n
                && month.flow.len() == self.neighbors.len(),
            "a sub-step needs a month of its model's grid"
        );
        assert_eq!(
            vapour_kg_m2.len(),
            n,
            "a sub-step needs one vapour per cell: {} for {n} cells",
            vapour_kg_m2.len()
        );
        assert!(
            vapour_kg_m2.iter().all(|w| w.is_finite()),
            "a sub-step needs finite vapour"
        );
        let p = &self.params;
        let dt = self.substep_s;
        let tau = p.condensation_time_s;
        let threshold: Vec<f64> = month
            .saturated_kg_m2
            .iter()
            .map(|w| p.precipitation_threshold * w)
            .collect();
        let matrix = &month.advection;
        let rows = self.rows(month, vapour_kg_m2);
        let limit = &rows.limit;
        let mut x: Vec<f64> = month
            .order
            .iter()
            .map(|&i| vapour_kg_m2[i as usize])
            .collect();
        for _ in 0..NONLINEAR_SWEEPS {
            nonlinear_sweep(matrix, &rows, &mut x);
        }
        // The active set method from the sweeps' sets: the raining cells
        // and the limited ones (module documentation, "The energy limit").
        let mut active: Vec<bool> = (0..n).map(|q| x[q] > limit[q]).collect();
        let mut limited: Vec<bool> = (0..n).map(|q| rows.is_limited(q, x[q])).collect();
        let mut iterations = 0;
        let mut settled = false;
        let mut solves_converged = true;
        loop {
            iterations += 1;
            let pieces: Vec<usize> = (0..n).map(|q| piece(active[q], limited[q])).collect();
            let system =
                matrix.with_diagonal((0..n).map(|q| rows.diagonal[q][pieces[q]]).collect());
            let rhs: Vec<f64> = (0..n).map(|q| rows.rhs[q][pieces[q]]).collect();
            let solve = bicgstab_gauss_seidel(
                &system,
                &rhs,
                SOLVER_TOLERANCE,
                SOLVER_MAX_ITERATIONS,
                &mut x,
            );
            solves_converged &= solve.converged();
            let next: Vec<bool> = (0..n).map(|q| x[q] > limit[q]).collect();
            let next_limited: Vec<bool> = (0..n).map(|q| rows.is_limited(q, x[q])).collect();
            if next == active && next_limited == limited {
                settled = true;
                break;
            }
            if iterations >= MAX_ACTIVE_SET_ITERATIONS {
                break;
            }
            active = next;
            limited = next_limited;
        }
        // Back in the cells' order.
        let mut w = vec![0.0; n];
        let mut raining = vec![false; n];
        let mut capped = vec![false; n];
        for (q, &i) in month.order.iter().enumerate() {
            w[i as usize] = x[q];
            raining[i as usize] = active[q];
            capped[i as usize] = limited[q];
        }
        let mut precipitation = Vec::with_capacity(n);
        let mut evaporation = Vec::with_capacity(n);
        let (mut storage, mut e_sum, mut p_sum) = (0.0, 0.0, 0.0);
        for i in 0..n {
            let excess = if raining[i] {
                (w[i] - threshold[i]) / tau
            } else {
                0.0
            };
            let pr = month.lift_per_s[i] * w[i] + excess;
            let ev = if capped[i] {
                month.evaporation_limit_kg_m2_s[i]
            } else if self.ocean[i] {
                month.exchange_m_s[i]
                    * (month.saturation_density_kg_m3[i] - w[i] / month.scale_height_m[i])
            } else {
                p.recycling_fraction * pr
            };
            let a = self.areas_sr[i];
            storage += a * (w[i] - vapour_kg_m2[i]) / dt;
            e_sum += a * ev;
            p_sum += a * pr;
            precipitation.push(pr);
            evaporation.push(ev);
        }
        vapour_kg_m2.copy_from_slice(&w);
        debug_assert!(
            vapour_kg_m2
                .iter()
                .chain(&precipitation)
                .chain(&evaporation)
                .all(|v| v.is_finite())
        );
        MoistureStep {
            precipitation_kg_m2_s: precipitation,
            evaporation_kg_m2_s: evaporation,
            storage_mean_kg_m2_s: storage / self.total_area_sr,
            evaporation_mean_kg_m2_s: e_sum / self.total_area_sr,
            precipitation_mean_kg_m2_s: p_sum / self.total_area_sr,
            active: raining,
            limited: capped,
            active_set_iterations: iterations,
            settled,
            solves_converged,
        }
    }

    /// The periodic state of the months `months` (module documentation,
    /// "The periodic state"): from no vapour, whole years of
    /// [`substep`](Self::substep)s, each followed by the Newton–Krylov step
    /// preconditioned by the balance step, until no monthly-mean vapour
    /// changes by more than [`PERIODIC_TOLERANCE_KG_M2`], at most
    /// [`MAX_YEARS`].
    ///
    /// # Panics
    ///
    /// If a month is not of this model's grid.
    pub fn periodic_state(&self, months: &[MoistureMonth; MONTHS]) -> Moisture {
        self.run_years(months, MAX_YEARS, PERIODIC_TOLERANCE_KG_M2, Step::Newton)
    }

    /// The years of [`periodic_state`](Self::periodic_state) until no
    /// monthly-mean vapour changes by more than `tolerance_kg_m2`, at most
    /// `max_years`, with the step `kind` after each year that is not
    /// periodic (the others than [`Step::Newton`] for the tests).
    fn run_years(
        &self,
        months: &[MoistureMonth; MONTHS],
        max_years: u32,
        tolerance_kg_m2: f64,
        kind: Step,
    ) -> Moisture {
        let n = self.len();
        let r2 = self.params.radius_m * self.params.radius_m;
        let dt = self.substep_s;
        let per_step = 1.0 / SUBSTEPS_PER_MONTH as f64;
        let total = |w: &[f64]| (0..n).map(|i| self.areas_sr[i] * w[i]).sum::<f64>();
        let operator = (kind != Step::None).then(|| self.year_operator(months));
        let mut w = vec![0.0; n];
        let mut previous: Option<[Vec<f64>; MONTHS]> = None;
        let mut unsettled_steps = 0;
        let mut failed_solves = months
            .iter()
            .map(|m| u32::from(!m.potential.converged()))
            .sum::<u32>();
        let mut years = 0;
        loop {
            years += 1;
            let begin = w.clone();
            let start = total(&w);
            let mut sets = YearSets::new(n, kind == Step::Newton);
            let (mut e_sum, mut p_sum) = (0.0, 0.0);
            let mut precipitation: [Vec<f64>; MONTHS] = core::array::from_fn(|_| vec![0.0; n]);
            let mut evaporation: [Vec<f64>; MONTHS] = core::array::from_fn(|_| vec![0.0; n]);
            let mut vapour: [Vec<f64>; MONTHS] = core::array::from_fn(|_| vec![0.0; n]);
            for (m, month) in months.iter().enumerate() {
                for _ in 0..SUBSTEPS_PER_MONTH {
                    let step = self.substep(month, &mut w);
                    unsettled_steps += u32::from(!step.settled);
                    failed_solves += u32::from(!step.solves_converged);
                    e_sum += total(&step.evaporation_kg_m2_s);
                    p_sum += total(&step.precipitation_kg_m2_s);
                    for i in 0..n {
                        precipitation[m][i] += step.precipitation_kg_m2_s[i];
                        evaporation[m][i] += step.evaporation_kg_m2_s[i];
                        vapour[m][i] += w[i];
                    }
                    sets.record(self, month, step.active, step.limited);
                }
                for i in 0..n {
                    precipitation[m][i] *= per_step / LIQUID_WATER_DENSITY_KG_M3;
                    evaporation[m][i] *= per_step / LIQUID_WATER_DENSITY_KG_M3;
                    vapour[m][i] *= per_step;
                }
            }
            let budget = WaterBudget {
                storage_kg: (total(&w) - start) * r2,
                evaporation_kg: e_sum * dt * r2,
                precipitation_kg: p_sum * dt * r2,
            };
            let change_kg_m2 = previous.as_ref().map_or(f64::INFINITY, |prev| {
                let mut largest: f64 = 0.0;
                for (a, b) in prev.iter().zip(&vapour) {
                    for (x, y) in a.iter().zip(b) {
                        largest = largest.max((x - y).abs());
                    }
                }
                largest
            });
            let converged = change_kg_m2 <= tolerance_kg_m2;
            if converged || years >= max_years {
                return Moisture {
                    precipitation_m_s: precipitation,
                    evaporation_m_s: evaporation,
                    vapour_kg_m2: vapour,
                    budget,
                    years,
                    change_kg_m2,
                    converged,
                    unsettled_steps,
                    failed_solves,
                };
            }
            previous = Some(vapour);
            if let Some(operator) = &operator {
                let change: Vec<f64> = (0..n).map(|i| w[i] - begin[i]).collect();
                let (correction, converged) = if kind == Step::Newton {
                    self.newton_step(operator, months, &sets, &change)
                } else {
                    let delta = self.balance_step(operator, &sets, &change);
                    let converged = delta.is_some();
                    (delta, converged)
                };
                failed_solves += u32::from(!converged);
                if let Some(delta) = correction {
                    for (v, d) in w.iter_mut().zip(&delta) {
                        *v = positive(*v + d);
                    }
                }
            }
        }
    }

    /// The year's operator of the months `months` for the balance step
    /// (module documentation, "The periodic state"): `Y = Δt Σ_s A_s + μ a`
    /// over the year's sub-steps `s` without the excess of the raining
    /// cells, which [`balance_step`](Self::balance_step) adds from the
    /// year's set; the half year's `a + Y/48`; both renumbered in the
    /// downwind order of the latter.
    fn year_operator(&self, months: &[MoistureMonth; MONTHS]) -> YearOperator {
        let n = self.len();
        let dt = self.substep_s;
        let substeps = SUBSTEPS_PER_MONTH as f64;
        let year = (MONTHS * SUBSTEPS_PER_MONTH) as f64;
        // In the cells' order: the diagonal, and the inflows per CSR entry.
        let mut diagonal: Vec<f64> = self.areas_sr.iter().map(|a| BALANCE_MASS * a).collect();
        let mut inflow = vec![0.0; self.neighbors.len()];
        for month in months {
            for (i, d) in diagonal.iter_mut().enumerate() {
                let a = self.areas_sr[i];
                let mut own = a * self.keep(i) * month.lift_per_s[i];
                if self.ocean[i] {
                    own += a * month.exchange_m_s[i] / month.scale_height_m[i];
                }
                for k in self.range(i) {
                    let c = month.flow[k];
                    own += positive(c);
                    if c < 0.0 {
                        inflow[k] += substeps * dt * c;
                    }
                }
                *d += substeps * dt * own;
            }
        }
        let rows: Vec<Vec<(u32, f64)>> = (0..n)
            .map(|i| {
                let mut row: Vec<(u32, f64)> = self
                    .range(i)
                    .filter(|&k| inflow[k] < 0.0)
                    .map(|k| (self.neighbors[k], inflow[k]))
                    .collect();
                row.sort_by_key(|e| e.0);
                row
            })
            .collect();
        let half_rows: Vec<Vec<(u32, f64)>> = rows
            .iter()
            .map(|row| row.iter().map(|&(j, v)| (j, v / year)).collect())
            .collect();
        let half_diagonal = (0..n)
            .map(|i| self.areas_sr[i] + diagonal[i] / year)
            .collect();
        let half = SparseMatrix::from_rows(half_diagonal, &half_rows);
        let order = downwind_order(&half);
        let tau = self.params.condensation_time_s;
        YearOperator {
            year: SparseMatrix::from_rows(diagonal, &rows).permuted(&order),
            half: half.permuted(&order),
            areas_sr: order.iter().map(|&i| self.areas_sr[i as usize]).collect(),
            excess: order
                .iter()
                .map(|&i| {
                    let i = i as usize;
                    dt * self.areas_sr[i] * self.keep(i) / tau
                })
                .collect(),
            order,
        }
    }

    /// The balance step `δ = K r` of a year whose vapour changed by
    /// `change` (`r = y − x`, kg/m², by cell), whose sub-steps' sets were
    /// `sets` (module documentation, "The periodic state"): the shift
    /// (kg/m², by cell) of the next year's start from the year's end that
    /// ticket M4-22 took, and the preconditioner `K` of the Newton–Krylov
    /// step ([`newton_step`](Self::newton_step)), linear in `change`;
    /// `None` where a solve did not reach its tolerance.
    fn balance_step(
        &self,
        operator: &YearOperator,
        sets: &YearSets,
        change: &[f64],
    ) -> Option<Vec<f64>> {
        let n = self.len();
        let year = (MONTHS * SUBSTEPS_PER_MONTH) as f64;
        let order = &operator.order;
        let a = &operator.areas_sr;
        let diagonal: Vec<f64> = (0..n)
            .map(|q| {
                let i = order[q] as usize;
                operator.year.diagonal()[q]
                    + f64::from(sets.raining[i]) * operator.excess[q]
                    + sets.limited_sr[i]
            })
            .collect();
        let half = operator
            .half
            .with_diagonal((0..n).map(|q| a[q] + diagonal[q] / year).collect());
        let system = operator.year.with_diagonal(diagonal);
        // The mean shift: Y u = a (y − x).
        let rhs: Vec<f64> = (0..n).map(|q| a[q] * change[order[q] as usize]).collect();
        let mut v = vec![0.0; n];
        let solve = bicgstab_gauss_seidel(
            &system,
            &rhs,
            BALANCE_SOLVER_TOLERANCE,
            SOLVER_MAX_ITERATIONS,
            &mut v,
        );
        if !solve.converged() {
            return None;
        }
        // Carried forward by half a year: (a + Y/48) v' = a v.
        for _ in 0..RELAXING_SUBSTEPS {
            let rhs: Vec<f64> = (0..n).map(|q| a[q] * v[q]).collect();
            let solve = bicgstab_gauss_seidel(
                &half,
                &rhs,
                BALANCE_SOLVER_TOLERANCE,
                SOLVER_MAX_ITERATIONS,
                &mut v,
            );
            if !solve.converged() {
                return None;
            }
        }
        let mut delta = vec![0.0; n];
        for (q, &i) in order.iter().enumerate() {
            delta[i as usize] = v[q];
        }
        Some(delta)
    }

    /// The Newton–Krylov step after a year whose change of vapour is
    /// `change` (kg/m², by cell: `r = y − x`), whose sub-steps' sets were
    /// `sets` (module documentation, "The periodic state"): the correction
    /// `d` (kg/m², by cell) of the next year's start from the year's end,
    /// and whether every solve reached its tolerance. GMRES on `(I − M) P z = r`, `P = I + K`
    /// with `K` the balance step ([`balance_step`](Self::balance_step)),
    /// from `z₀ = r`, in the inner product of the cells' areas; `d = δ +
    /// Σ_j γ_j P v_j` with `δ = K r`, which is `d` where no iteration is
    /// needed. Where a solve of `δ` fails there is no step; where one of
    /// the iterations fails the step is `δ`.
    fn newton_step(
        &self,
        operator: &YearOperator,
        months: &[MoistureMonth; MONTHS],
        sets: &YearSets,
        change: &[f64],
    ) -> (Option<Vec<f64>>, bool) {
        let n = self.len();
        let Some(delta) = self.balance_step(operator, sets, change) else {
            return (None, false);
        };
        let areas = &self.areas_sr;
        let dot = |u: &[f64], v: &[f64]| (0..n).map(|i| areas[i] * u[i] * v[i]).sum::<f64>();
        // `(I − M) u` of a preconditioned vector `u = P z`.
        let apply = |u: &[f64]| -> Option<Vec<f64>> {
            let m = self.linearised_year(months, &sets.substeps, u)?;
            Some((0..n).map(|i| u[i] - m[i]).collect())
        };
        let start: Vec<f64> = (0..n).map(|i| change[i] + delta[i]).collect();
        let Some(applied) = apply(&start) else {
            return (Some(delta), false);
        };
        let residual: Vec<f64> = (0..n).map(|i| change[i] - applied[i]).collect();
        let target = NEWTON_TOLERANCE * dot(change, change).sqrt();
        let mut product = |v: &[f64]| -> Option<(Vec<f64>, Vec<f64>)> {
            let shift = self.balance_step(operator, sets, v)?;
            let pv: Vec<f64> = (0..n).map(|i| v[i] + shift[i]).collect();
            Some((apply(&pv)?, pv))
        };
        // The correction from `y` starts at `δ`: `x + P z₀ = y + δ`.
        let solution = gmres(
            areas,
            &residual,
            delta.clone(),
            target,
            NEWTON_ITERATIONS,
            &mut product,
        );
        match solution {
            Some(solution) if solution.correction.iter().all(|d| d.is_finite()) => {
                (Some(solution.correction), true)
            }
            _ => (Some(delta), false),
        }
    }

    /// The linearised year `M v` of the sets `sets` (one per sub-step) for
    /// the vapour `v` (kg/m², by cell; module documentation, "The periodic
    /// state"): each sub-step's system with the diagonal of its sets' pieces
    /// and no sources, `S_s v' = (a/Δt) v`, solved in turn in the month's
    /// downwind order to [`BALANCE_SOLVER_TOLERANCE`] from `v`; `None` where
    /// a solve did not reach it.
    fn linearised_year(
        &self,
        months: &[MoistureMonth; MONTHS],
        sets: &[SubstepSets],
        v: &[f64],
    ) -> Option<Vec<f64>> {
        let n = self.len();
        let dt = self.substep_s;
        let zero = vec![0.0; n];
        let mut w = v.to_vec();
        let mut sets = sets.iter();
        for month in months {
            let rows = self.rows(month, &zero);
            for _ in 0..SUBSTEPS_PER_MONTH {
                let set = sets.next().expect("a set for every sub-step");
                let diagonal = month
                    .order
                    .iter()
                    .enumerate()
                    .map(|(q, &i)| {
                        let i = i as usize;
                        rows.diagonal[q][piece(set.raining[i], set.limited[i])]
                    })
                    .collect();
                let system = month.advection.with_diagonal(diagonal);
                let rhs: Vec<f64> = month
                    .order
                    .iter()
                    .map(|&i| self.areas_sr[i as usize] * w[i as usize] / dt)
                    .collect();
                let mut x: Vec<f64> = month.order.iter().map(|&i| w[i as usize]).collect();
                let solve = bicgstab_gauss_seidel(
                    &system,
                    &rhs,
                    BALANCE_SOLVER_TOLERANCE,
                    SOLVER_MAX_ITERATIONS,
                    &mut x,
                );
                if !solve.converged() {
                    return None;
                }
                for (q, &i) in month.order.iter().enumerate() {
                    w[i as usize] = x[q];
                }
            }
        }
        Some(w)
    }
}

/// What [`gmres`] found: the solution, its iterations and the norm of its
/// residual as the method updated it.
struct Gmres {
    /// The start's `x₀` plus `Σ_j γ_j P v_j` (`x₀` itself, bit for bit,
    /// where it made no iteration).
    correction: Vec<f64>,
    /// The iterations, at most the limit.
    iterations: usize,
    /// The norm of the residual in the weighted inner product, as the
    /// rotations updated it.
    residual_norm: f64,
}

/// A product of [`gmres`]: `(A P v, P v)` of a basis vector `v`, or `None`.
type Product<'a> = dyn FnMut(&[f64]) -> Option<(Vec<f64>, Vec<f64>)> + 'a;

/// GMRES (Y. Saad & M. H. Schultz 1986, "GMRES: a generalized minimal
/// residual algorithm for solving nonsymmetric linear systems", SIAM J. Sci.
/// Stat. Comput. 7, 856–869), right-preconditioned, from the start `start`
/// (`x₀`) whose residual `b − A x₀` is `residual`, in the inner product
/// `⟨u, v⟩ = Σ_i weights_i u_i v_i`: the Arnoldi basis `v_j` by modified
/// Gram–Schmidt, the least squares by Givens rotations, until the residual's
/// norm is at most `target`, after at most `max_iterations` iterations or
/// where the Krylov space is exhausted. `product(v)` gives `(A P v, P v)`
/// for the preconditioner `P`; the solution is `x₀ + Σ_j γ_j P v_j`, so the
/// vectors `P v_j` are kept (as flexible GMRES does). `None` where
/// `product` returns `None`. A start whose residual is within `target`
/// makes no iteration.
fn gmres(
    weights: &[f64],
    residual: &[f64],
    start: Vec<f64>,
    target: f64,
    max_iterations: usize,
    product: &mut Product<'_>,
) -> Option<Gmres> {
    let n = residual.len();
    let dot = |u: &[f64], v: &[f64]| (0..n).map(|i| weights[i] * u[i] * v[i]).sum::<f64>();
    let beta = dot(residual, residual).sqrt();
    let mut solution = Gmres {
        correction: start,
        iterations: 0,
        residual_norm: beta,
    };
    // A residual of 0 against a target of 0 stops too.
    if beta <= target {
        return Some(solution);
    }
    let k = max_iterations;
    let mut basis: Vec<Vec<f64>> = vec![residual.iter().map(|r| r / beta).collect()];
    let mut preconditioned: Vec<Vec<f64>> = Vec::with_capacity(k);
    // The Hessenberg matrix by columns, rotated to triangular as it grows.
    let mut hessenberg: Vec<Vec<f64>> = Vec::with_capacity(k);
    let (mut cosines, mut sines) = (Vec::with_capacity(k), Vec::with_capacity(k));
    let mut rhs = vec![beta];
    for j in 0..k {
        let (mut w, pv) = product(&basis[j])?;
        // Modified Gram–Schmidt.
        let mut column = Vec::with_capacity(j + 2);
        for v in &basis {
            let c = dot(&w, v);
            for (x, y) in w.iter_mut().zip(v) {
                *x -= c * y;
            }
            column.push(c);
        }
        let norm = dot(&w, &w).sqrt();
        // The rotations of the earlier columns, then this column's own.
        for l in 0..j {
            let (c, s) = (cosines[l], sines[l]);
            let (a, b) = (column[l], column[l + 1]);
            column[l] = c * a + s * b;
            column[l + 1] = c * b - s * a;
        }
        let rho = (column[j] * column[j] + norm * norm).sqrt();
        if !(rho > 0.0 && rho.is_finite()) {
            break;
        }
        let (c, s) = (column[j] / rho, norm / rho);
        column[j] = rho;
        cosines.push(c);
        sines.push(s);
        let g = rhs[j];
        rhs[j] = c * g;
        rhs.push(-s * g);
        hessenberg.push(column);
        preconditioned.push(pv);
        if rhs[j + 1].abs() <= target || norm == 0.0 || j + 1 == k {
            break;
        }
        basis.push(w.iter().map(|x| x / norm).collect());
    }
    // The triangular system of the least squares, by back substitution.
    let used = hessenberg.len();
    let mut y = vec![0.0; used];
    for j in (0..used).rev() {
        let mut sum = rhs[j];
        for l in j + 1..used {
            sum -= hessenberg[l][j] * y[l];
        }
        y[j] = sum / hessenberg[j][j];
    }
    for (yj, pv) in y.iter().zip(&preconditioned) {
        for (d, p) in solution.correction.iter_mut().zip(pv) {
            *d += yj * p;
        }
    }
    solution.iterations = used;
    solution.residual_norm = rhs[used].abs();
    Some(solution)
}

/// The step after a year that is not periodic
/// ([`MoistureModel::run_years`]; module documentation, "The periodic
/// state").
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Step {
    /// No step: the model's years alone.
    None,
    /// The balance step of ticket M4-22 alone (for the tests).
    #[cfg(test)]
    Mean,
    /// The Newton–Krylov step, preconditioned by the balance step (ticket
    /// M4-23).
    Newton,
}

/// The sets of one sub-step's last solve, by cell: the cells that rained
/// their excess and those whose evaporation was at its limit.
struct SubstepSets {
    raining: Vec<bool>,
    limited: Vec<bool>,
}

/// What a year's sub-steps leave for the steps after it (module
/// documentation, "The periodic state"): how many times each cell rained
/// its excess, the year's change of each cell's diagonal of `Y` in the
/// sub-steps where its evaporation was at its limit (sr; module
/// documentation, "The energy limit"), and, for the Newton–Krylov step,
/// each sub-step's sets.
struct YearSets {
    raining: Vec<u32>,
    limited_sr: Vec<f64>,
    substeps: Vec<SubstepSets>,
    keep_substeps: bool,
}

impl YearSets {
    /// No sub-steps yet, for `n` cells; each sub-step's sets kept where
    /// `keep_substeps`.
    fn new(n: usize, keep_substeps: bool) -> Self {
        Self {
            raining: vec![0; n],
            limited_sr: vec![0.0; n],
            substeps: Vec::with_capacity(if keep_substeps {
                MONTHS * SUBSTEPS_PER_MONTH
            } else {
                0
            }),
            keep_substeps,
        }
    }

    /// Records a sub-step of `model` in the month `month` whose last solve
    /// had the sets `raining` and `limited` (by cell): a limited ocean cell
    /// loses its exchange `Δt a C_E U / H_w` from the diagonal of `Y`, a
    /// limited land cell keeps the share `β` of its precipitation too,
    /// `Δt a β (lift + 1/τ_c where it rains)`.
    fn record(
        &mut self,
        model: &MoistureModel,
        month: &MoistureMonth,
        raining: Vec<bool>,
        limited: Vec<bool>,
    ) {
        let dt = model.substep_s;
        let p = &model.params;
        for i in 0..raining.len() {
            self.raining[i] += u32::from(raining[i]);
            if limited[i] {
                let a = model.areas_sr[i];
                self.limited_sr[i] += if model.ocean[i] {
                    -(dt * a * month.exchange_m_s[i] / month.scale_height_m[i])
                } else {
                    let excess = if raining[i] {
                        1.0 / p.condensation_time_s
                    } else {
                        0.0
                    };
                    dt * a * p.recycling_fraction * (month.lift_per_s[i] + excess)
                };
            }
        }
        if self.keep_substeps {
            self.substeps.push(SubstepSets { raining, limited });
        }
    }
}

/// The year's operator of the balance step
/// ([`MoistureModel::year_operator`]), in a downwind order: row `q` is the
/// cell `order[q]`.
struct YearOperator {
    /// The order: `order[q]` is the cell in place `q`.
    order: Vec<u32>,
    /// `Y = Δt Σ_s A_s + μ a` without the raining cells' excess (sr).
    year: SparseMatrix,
    /// `a + Y/48`, the same without the excess (sr).
    half: SparseMatrix,
    /// The cells' areas `a` in the order (sr).
    areas_sr: Vec<f64>,
    /// `Δt a keep / τ_c` in the order: what each sub-step in which a cell
    /// rains its excess adds to its diagonal of `Y` (sr).
    excess: Vec<f64>,
}

/// The rows of a sub-step in the month's downwind order (row `q` is the
/// cell `order[q]`; [`MoistureModel::substep`]): the diagonal and the
/// right-hand side of each of a cell's four pieces ([`piece`]: below or
/// above the threshold, its evaporation free or at its limit), its
/// threshold `r_c W_s`, and the vapour at which its evaporation reaches
/// its limit `E_max` (module documentation, "The energy limit"): the ocean
/// is limited below it, where the bulk formula exceeds `E_max`, land above
/// it, where the recycling `β P` does; `−∞` and `∞` where it never is.
struct SubstepRows {
    diagonal: Vec<[f64; 4]>,
    rhs: Vec<[f64; 4]>,
    limit: Vec<f64>,
    limited_at: Vec<f64>,
    limited_below: Vec<bool>,
}

impl SubstepRows {
    /// Whether row `q` is limited at the vapour `x`.
    fn is_limited(&self, q: usize, x: f64) -> bool {
        if self.limited_below[q] {
            x < self.limited_at[q]
        } else {
            x > self.limited_at[q]
        }
    }

    /// The solution of row `q`'s own piecewise-linear equation with the
    /// inflow `inflow` from its neighbours (module documentation, "Time
    /// stepping"): from the piece of the smallest vapour, the solution of
    /// each piece in turn while it lies beyond the next breakpoint, the
    /// threshold or the limit's, in increasing order. The row is continuous
    /// and increasing, so the first solution within its piece is the one.
    fn solve(&self, q: usize, inflow: f64) -> f64 {
        let threshold = self.limit[q];
        let at = self.limited_at[q];
        let mut raining = false;
        let mut limited = self.limited_below[q] && at > f64::NEG_INFINITY;
        let value = |raining: bool, limited: bool| {
            let k = piece(raining, limited);
            (self.rhs[q][k] - inflow) / self.diagonal[q][k]
        };
        let mut x = value(raining, limited);
        let points = if at < threshold {
            [(at, false), (threshold, true)]
        } else {
            [(threshold, true), (at, false)]
        };
        for (point, rains) in points {
            if !point.is_finite() {
                continue;
            }
            if x > point {
                if rains {
                    raining = true;
                } else {
                    limited = !limited;
                }
                x = value(raining, limited);
            } else {
                break;
            }
        }
        x
    }
}

/// The index of the piece of a row: whether the cell rains its excess
/// (`raining`) and whether its evaporation is at its limit (`limited`).
fn piece(raining: bool, limited: bool) -> usize {
    usize::from(raining) * 2 + usize::from(limited)
}

/// One nonlinear Gauss–Seidel sweep of the sub-step's rows `rows` with the
/// renumbered advection `matrix` over the vapour `x` (in the downwind
/// order): each cell solves its own piecewise-linear equation with its
/// neighbours' latest values ([`SubstepRows::solve`]; module documentation,
/// "Time stepping").
fn nonlinear_sweep(matrix: &SparseMatrix, rows: &SubstepRows, x: &mut [f64]) {
    for q in 0..x.len() {
        let (columns, values) = matrix.row(q);
        let mut inflow = 0.0;
        for (&c, &v) in columns.iter().zip(values) {
            inflow += v * x[c as usize];
        }
        x[q] = rows.solve(q, inflow);
    }
}

/// The monthly moisture of the planet `params` on `grid`: the surface
/// `heights_m` (m, one per cell, on the datum of `sea_level_m`),
/// [`MoistureParams::for_planet`], the surface winds of `circulation`
/// (ticket M4-03) and the surface temperatures of the column of
/// `temperature` (its sea-level temperatures less `Γ z`, without the ice
/// sheets' surface inversion, ticket M4-62; the periodic state of the sea
/// surface with currents, ticket M4-05, or of the energy balance, ticket
/// M4-02), each cell's evaporation limited by
/// the sunlight it absorbs at those temperatures under the albedo of the
/// coupled state's energy balance, the Climate stage's
/// ([`evaporation_energy_w_m2`], [`MoistureModel::month_limited`]; ticket
/// M4-13); run to its periodic state ([`MoistureModel::periodic_state`]).
///
/// # Panics
///
/// As [`MoistureModel::new`] and [`MoistureModel::month`].
pub fn monthly_moisture(
    params: &PlanetParams,
    grid: &SphereGrid,
    heights_m: &[f64],
    sea_level_m: f64,
    circulation: &Circulation,
    temperature: &Temperature,
) -> Moisture {
    monthly_moisture_with(
        params,
        (
            &MoistureParams::for_planet(params),
            &SeaSurfaceParams::energy_balance(params),
        ),
        grid,
        heights_m,
        sea_level_m,
        circulation,
        temperature,
    )
}

/// [`monthly_moisture`] with the moisture's parameters `moisture` and the
/// energy balance's `balance`, whose albedo limits the evaporation
/// ([`evaporation_energy_with`]), in place of [`MoistureParams::for_planet`]
/// and [`SeaSurfaceParams::energy_balance`] (`models`; the Earth
/// calibration's overrides, ticket M4-60); the insolation, the zenith
/// angles and the year of the planet `params`.
///
/// # Panics
///
/// As [`monthly_moisture`].
pub fn monthly_moisture_with(
    params: &PlanetParams,
    (moisture, balance): (&MoistureParams, &EnergyBalanceParams),
    grid: &SphereGrid,
    heights_m: &[f64],
    sea_level_m: f64,
    circulation: &Circulation,
    temperature: &Temperature,
) -> Moisture {
    let model = MoistureModel::new(
        moisture,
        grid,
        heights_m,
        sea_level_m,
        params.orbital_period_s,
    );
    let energy =
        evaporation_energy_with(params, balance, grid, heights_m, sea_level_m, temperature);
    let surface_k = column_surface_k(balance, heights_m, sea_level_m, temperature);
    let months: [MoistureMonth; MONTHS] = core::array::from_fn(|k| {
        model.month_limited(
            &circulation.wind_east_m_s[k],
            &circulation.wind_north_m_s[k],
            &surface_k[k],
            &energy[k],
        )
    });
    model.periodic_state(&months)
}

/// The monthly surface temperature of the column (K) of each cell of
/// `temperature`: its sea-level temperature less `Γ z` of the energy
/// balance's parameters `balance`, with `z` the height of land above
/// `sea_level_m` (0 at sea), as
/// [`super::energy_balance::EnergyBalance::surface_temperature_k`] gives
/// it, bit for bit. It is `temperature`'s surface temperature but
/// for the surface inversion of the ice sheets, which lowers the reported
/// 2 m air below the column and the emission with it (tickets M4-62 and
/// M4-69; [`super::energy_balance`], "Ice sheets"): the moisture's vapour,
/// snow and ice sheets are the column's.
fn column_surface_k(
    balance: &EnergyBalanceParams,
    heights_m: &[f64],
    sea_level_m: f64,
    temperature: &Temperature,
) -> [Vec<f64>; MONTHS] {
    let lapse = balance.lapse_rate_k_m;
    core::array::from_fn(|k| {
        temperature.sea_level_k[k]
            .iter()
            .zip(heights_m)
            .map(|(&t, &h)| {
                let z = if h <= sea_level_m {
                    0.0
                } else {
                    h - sea_level_m
                };
                t - lapse * z
            })
            .collect()
    })
}

/// The energy `G` (W/m²) that limits the evaporation of each cell of
/// `grid` in each month (module documentation, "The energy limit"): the
/// sunlight it absorbs, `S = Q (1 − α)`, with the month's mean insolation
/// `Q` ([`monthly_insolation`]) and the albedo `α` of the coupled state's
/// energy balance ([`EnergyBalanceParams::albedo`] of
/// [`SeaSurfaceParams::energy_balance`], the Climate stage's; of
/// [`EnergyBalanceParams::for_planet`], then the same, before ticket M4-61)
/// at the month's insolation-weighted cosine of the zenith angle
/// ([`monthly_zenith_cosine`]) and the month's mean surface temperature of
/// the column of `temperature` (its sea-level temperature less `Γ z`, as
/// the energy balance takes it: without the ice sheets' surface inversion,
/// ticket M4-62), with the albedo of an ice sheet under snow
/// ([`EnergyBalanceParams::albedo_with_ice_sheet`]; ticket M4-62) where its
/// warmest month's surface temperature leaves the cell under snow the whole
/// year ([`EnergyBalanceParams::ice_sheet_share`]); on the ocean (a height
/// `heights_m` at most `sea_level_m`) the mean of the twelve months in month
/// order, on land the month's.
///
/// # Panics
///
/// If `heights_m` or a month of `temperature` does not hold one value per
/// cell, or a temperature is not finite and positive.
pub fn evaporation_energy_w_m2(
    params: &PlanetParams,
    grid: &SphereGrid,
    heights_m: &[f64],
    sea_level_m: f64,
    temperature: &Temperature,
) -> [Vec<f64>; MONTHS] {
    evaporation_energy_with(
        params,
        &SeaSurfaceParams::energy_balance(params),
        grid,
        heights_m,
        sea_level_m,
        temperature,
    )
}

/// [`evaporation_energy_w_m2`] with the albedo of the energy balance's
/// parameters `balance` in place of [`SeaSurfaceParams::energy_balance`]'s
/// (ticket M4-60); the insolation and zenith angles of the planet `params`.
///
/// # Panics
///
/// As [`evaporation_energy_w_m2`].
pub fn evaporation_energy_with(
    params: &PlanetParams,
    balance: &EnergyBalanceParams,
    grid: &SphereGrid,
    heights_m: &[f64],
    sea_level_m: f64,
    temperature: &Temperature,
) -> [Vec<f64>; MONTHS] {
    let n = grid.len();
    assert!(
        heights_m.len() == n
            && temperature.surface_k.iter().all(|t| t.len() == n)
            && temperature.sea_level_k.iter().all(|t| t.len() == n),
        "the energy of the evaporation needs one height and one temperature per cell"
    );
    // The column's surface, the one this function reads (ticket M4-62).
    let surface = column_surface_k(balance, heights_m, sea_level_m, temperature);
    assert!(
        surface.iter().flatten().all(|&t| t > 0.0 && t.is_finite()),
        "the energy of the evaporation needs positive finite temperatures"
    );
    let p = balance;
    let insolation = monthly_insolation(params, grid);
    let zenith = monthly_zenith_cosine(params, grid);
    let ocean: Vec<bool> = heights_m.iter().map(|&h| h <= sea_level_m).collect();
    // The ice sheets of the year (ticket M4-62): the share of each cell from
    // its warmest monthly surface temperature, none at sea.
    let ice_sheet: Vec<f64> = (0..n)
        .map(|i| {
            let mut warmest = surface[0][i];
            for month in &surface[1..] {
                if month[i] > warmest {
                    warmest = month[i];
                }
            }
            p.ice_sheet_share(ocean[i], warmest)
        })
        .collect();
    let mut energy: [Vec<f64>; MONTHS] = core::array::from_fn(|k| {
        (0..n)
            .map(|i| {
                let albedo =
                    p.albedo_with_ice_sheet(ocean[i], zenith[k][i], surface[k][i], ice_sheet[i]);
                insolation[k][i] * (1.0 - albedo)
            })
            .collect()
    });
    for i in 0..n {
        if ocean[i] {
            let mut sum = 0.0;
            for month in &energy {
                sum += month[i];
            }
            let mean = sum / MONTHS as f64;
            for month in &mut energy {
                month[i] = mean;
            }
        }
    }
    energy
}

#[cfg(test)]
mod tests;

//! The energy balance of the surface: monthly sea-level and surface
//! temperature (design: 気候モデル / 構成要素, row 気温; ticket M4-02).
//!
//! A seasonal two-dimensional energy-balance model on the grid, in the
//! form of North, Cahalan & Coakley (1981, "Energy balance climate
//! models", Rev. Geophys. Space Phys. 19, 91–121, eq. 53; NCC81 below),
//! with land and ocean heat capacity, heat diffusion, the ice–albedo
//! feedback and the lapse rate, run to a periodic state.
//!
//! # The model
//!
//! For every cell `i` (area `a_i` on the unit sphere, sr) the sea-level
//! temperature `T_i` (K) obeys
//!
//! ```text
//! C_i dT_i/dt = Q_i(t) (1 − α_i) − (A + B (T_i − T₀)) + (D / a_i) Σ_j w_ij (T_j − T_i)
//! ```
//!
//! with `T₀` = 273.15 K, `Q_i(t)` the monthly-mean insolation of
//! [`super::insolation`] (W/m²), held through each month, `w_ij` the weights
//! of [`Laplacian`] (ticket M3-04) and `D` the diffusion coefficient on the
//! unit sphere (W m⁻² K⁻¹): NCC81 write `C ∂T/∂t − D∇²T + A + BT = QSa`
//! with `∇` on the unit sphere. Every term is in W m⁻² per unit-sphere
//! area; the physical heat flow across an edge is `D R² w_ij (T_j − T_i)`
//! (W), so `D = K / R²` for a conductance `K` (W/K).
//!
//! - **Outgoing longwave radiation** `A + B (T − T₀)`, the linear law of
//!   Budyko (1969), NCC81 eq. 7 with `T` in °C: `B` = 2.09 W m⁻² K⁻¹ as
//!   fitted to Northern Hemisphere data by North & Coakley (1979; NCC81
//!   p. 93, who give `A` = 203.3 W/m²). `A` is the strength of the
//!   greenhouse: a stronger greenhouse emits less at the same temperature,
//!   a smaller `A`. Earth's value here is calibrated ("Earth calibration").
//! - **Sea-level temperature.** The model's variable is the temperature at
//!   sea level, the one the fit of `A + BT` uses (NCC81 Table 1: "`T(x, t)`
//!   is sea level temperature"). The surface temperature is
//!   `T_s = T − Γ z` with the lapse rate `Γ` = 6.5 × 10⁻³ K/m and `z` the
//!   height of a land cell above sea level (0 for the ocean); snow and ice
//!   follow `T_s`, so mountains carry snow.
//! - **Heat capacity** (J m⁻² K⁻¹). Land holds the column of air,
//!   `C_air = p c_p / g` with `c_p` = 1004 J kg⁻¹ K⁻¹ (NCC81 p. 101: "heat
//!   capacities for a column of air and a column of ocean mixed layer
//!   (75 m)", their `C_L ≈ 0.16 B` years): Earth 1.037 × 10⁷, a time
//!   constant `C_air / B` of 57 days. The ocean adds a mixed layer,
//!   `ρ_w c_w h` with `ρ_w` = 1025 kg/m³, `c_w` = 3990 J kg⁻¹ K⁻¹ and
//!   `h` = 75 m: Earth 3.171 × 10⁸ in all (NCC81's `C_W ≈ 4.7 B` years,
//!   3.10 × 10⁸), a time constant of 4.8 years. A cell is ocean where its
//!   height is at most the sea level, as for drainage
//!   ([`crate::drainage`]).
//! - **Albedo** at the top of the atmosphere, clouds included
//!   ([`EnergyBalanceParams::albedo`]). Ice-free, in month `k`,
//!   `α_free = α_type + b (μ_r − μ̄_k)` (ticket M4-10), with `μ̄_k` the
//!   insolation-weighted mean cosine of the star's zenith angle of the
//!   month at the cell's latitude ([`super::insolation`], "The zenith
//!   angle"), `α_ocean` = 0.263, `α_land` = 0.363, `b` = 0.338 and
//!   `μ_r` = 0.644 ("The zenith angle law", below); under snow and ice
//!   `α_ice` = 0.6. `α_type` and `α_ice` are the values of the land–sea
//!   seasonal model of C. M. Bitz's course notes, "adapted from North and
//!   Coakley (1979)"
//!   (<https://atmos.uw.edu/~bitz/model/model_instructions/node1.html>);
//!   NCC81 (p. 93) give the co-albedo of an ice-covered planet as 0.38
//!   (`α` = 0.62) and of an ice-free one with half its sky clouded as
//!   about 0.70. Snow covers the fraction
//!   `f = (T_m − T_s) / (T_m − T_f)` of a land cell, clamped to `[0, 1]`:
//!   none above `T_m` = 273.15 K, all below `T_f` = 263.15 K
//!   ([`EnergyBalanceParams::ice_fraction`]); NCC81 (p. 102) put the
//!   seasonal snow line at the 0 °C isotherm and the edge of permanent ice
//!   at −10 °C. Sea ice covers `(T_m − T) / (T_m − T_fz)` of an ocean cell,
//!   all below the freezing point of sea water `T_fz` = 271.35 K ("Sea ice",
//!   below; ticket M4-28). Then `α = (1 − f) α_free + f α_ice`. A ramp rather than a
//!   step, so that a cell's year depends continuously on its start (with a
//!   step, a cell at the threshold could jump between ice-free and
//!   ice-covered from one year to the next).
//!
//!   **The zenith angle law.** North & Coakley's form,
//!   `α_type + α₂ P₂(sin φ)` with `α₂` = 0.08 (`P₂(x) = (3x² − 1)/2`;
//!   ticket M4-02), stood for the larger zenith angles and cloud cover of
//!   Earth's high latitudes, and made the poles of a planet of high
//!   obliquity, which see a high sun in summer, too bright. The albedo is
//!   linear in the cosine of the zenith angle because the two-stream
//!   (Eddington) reflectance of a non-absorbing cloud layer of optical
//!   depth `τ` and asymmetry `g`,
//!   `R(μ₀) = [(1 − g) τ + (2/3 − μ₀)(1 − e^{−τ/μ₀})] / [4/3 + (1 − g) τ]`
//!   (E. P. Shettle & J. A. Weinman 1970, "The transfer of solar irradiance
//!   through inhomogeneous turbid atmospheres evaluated by Eddington's
//!   approximation", J. Atmos. Sci. 27, 1048–1055; the conservative case of
//!   W. E. Meador & W. R. Weaver 1980, "Two-stream approximations to
//!   radiative transfer in planetary atmospheres", J. Atmos. Sci. 37,
//!   630–643), is linear in `μ₀` for a thick layer and rises as the sun
//!   sinks, as R. D. Cess (1976, "Climate change: an appraisal of
//!   atmospheric feedback mechanisms employing zonal climatology", J.
//!   Atmos. Sci. 33, 1831–1843) found Earth's zonal cloud albedo to do.
//!   With an albedo linear in `μ`, the insolation-weighted `μ̄_k` makes the
//!   month's absorbed sunlight `Q̄_k (1 − α(μ̄_k))` exactly the month's mean
//!   of `Q (1 − α(μ))`. `b` and `μ_r` give the annual ice-free absorbed
//!   sunlight of Earth's obliquity the global mean and the `P₂` moment of
//!   North & Coakley's form, the two moments to which the model's mean and
//!   `P₂` temperatures answer, so that Earth keeps its calibration:
//!   `b` = 0.33802, `μ_r` = 0.64410 (`tools/zenith_albedo_reference.py`;
//!   the annual integrals depend on the obliquity only), rounded to 0.338
//!   and 0.644, which keep both moments within 5 × 10⁻⁵. Then each 10°
//!   band's insolation-weighted annual ice-free albedo is within 0.0045 of
//!   the `P₂` form's equatorward of 60°, and the caps are brighter by up to
//!   0.028 at 80–90° (their sun never stands high; they are under snow and
//!   ice most of the year). At obliquity 90° the pole's annual `μ̄` is `π/4`
//!   and the equator's `π²/16`, an ice-free ocean's co-albedo 0.785 and
//!   0.728, where the `P₂` form gave 0.657 and 0.777: the pole absorbs 1.69
//!   times the equator's sunlight, its insolation being π/2 = 1.57 times
//!   (1.33 with the `P₂` form). In the coupled climate of the
//!   Earth-parameter world of seed 1 on 40,000 cells (the Climate stage's,
//!   with the `A` and `D` of each law): at obliquity 90° the cap 80–90° S
//!   absorbs 338 W/m² instead of 284 and its annual surface temperature
//!   rises from 300.7 to 311.4 K, while 5° S–5° N absorbs 188 W/m² instead
//!   of 202 and cools from 281.9 to 279.8 K; at 60° the cap absorbs 280
//!   W/m² instead of 247 (292.5 to 299.8 K), the equator 232 instead of
//!   246 (289.0 to 287.2 K); at 23.44° the zonal annual surface
//!   temperatures move by −0.45 to +0.15 K (ticket M4-10). The law spans
//!   `α_type − 0.12` under an overhead sun to `α_type + 0.218` at a
//!   grazing one (ocean 0.143 to 0.481), below `α_ice`. Each month's
//!   ice-free albedo is computed once ([`EnergyBalance::free_albedos`]).
//! - **Sea ice** (tickets M4-11 and M4-28). The heat stored by an ocean
//!   cell is an enthalpy `H(T)` (J/m², 0 at `T_m`) of its sea-level
//!   temperature, equal to its surface temperature, continuous and
//!   piecewise linear: its heat capacity `dH/dT` is `C_ocean` from `T_m` on
//!   (open water), `C_ice` from `T_fz` to `T_m` (the sea's ramp of the
//!   albedo, where ice spreads over the cell) and `C_air`, the land's
//!   column of air, below `T_fz` (full ice, which insulates the mixed
//!   layer). `C_ice = C_air + L_ice / (T_m − T_fz)` spreads the latent heat
//!   `L_ice` of the ice that covers the cell over the ramp
//!   ([`EnergyBalanceParams::ocean_enthalpy_j_m2`]). So the cover of the
//!   albedo and of the capacity are one, and a frozen sea swings through
//!   the seasons like land, after giving up the latent heat of its ice.
//!   The sea's ramp runs from the freezing point of sea water, `T_fz` =
//!   271.35 K (−1.8 °C, that of the water under the ice of the model with
//!   currents, [`super::sea_surface`], ticket M4-05), to `T_m`, not over
//!   NCC81's 10 K of land's snow (ticket M4-28): T. J. W. Wagner &
//!   I. Eisenman (2015, "How climate model complexity influences sea ice
//!   stability", J. Climate 28, 3998–4014, section 2c; WE15) let ice grow
//!   "if the ocean mixed layer cools to `T_m`", and under melting ice "the
//!   surface temperature remains at the melting point". A melting sea
//!   then stays within 1.8 K of 0 °C until its latent heat is gone, its
//!   cover falling with the latent heat left, and a freezing one gives its
//!   latent heat back at its freezing point; over the ramp of 10 K the sea
//!   opened while its surface lay well below freezing (−4.9 °C in June over
//!   the frozen ocean poleward of 70° N of the Earth-parameter world, half
//!   open), and its summers warmed above 0 °C. Earth's `C_ice` is
//!   2.21 × 10⁸ J m⁻² K⁻¹. North, Mengel & Short (1983, "Simple energy balance model
//!   resolving the seasons and the continents: application to the
//!   astronomical theory of the ice ages", J. Geophys. Res. 88,
//!   6576–6586), as D. M. Williams & J. F. Kasting (1997, Appendix D;
//!   WK97) report them, "chose `C_o = 60 C_l` and `C_i = 9.2 C_l`, where
//!   the value of `C_o` corresponds to a wind-mixed ocean layer 75 m deep,
//!   and the value of `C_i` was introduced and adjusted to raise the
//!   amplitudes of seasonal cycles in the high latitudes", with `C_l` =
//!   5.25 × 10⁶ J m⁻² K⁻¹; WK97 keep `9.2 C_l` for "thin transient sea-ice
//!   (263 K < T < 273 K)" and take `2.0 C_l` "over the ice cap". Their
//!   `C_o` is this model's `C_ocean` (3.15 against 3.171 × 10⁸), their
//!   `2.0 C_l` the column of air `C_air` (1.05 against 1.037 × 10⁷), and
//!   `L_ice` = 3.79 × 10⁸ J/m² gave Earth their `C_i` over the ramp of
//!   10 K of ticket M4-11 (4.827 × 10⁷ J m⁻² K⁻¹): the latent heat of
//!   1.24 m of sea ice (`ρ_i L_f` = 917 × 3.34 × 10⁵ J/m³;
//!   [`EnergyBalanceParams::SEA_ICE_LATENT_HEAT_J_M2`]), kept with the
//!   sea's ramp.
//!   On another planet `C_air` follows its pressure and gravity and
//!   `L_ice` stays, the ocean's: the slopes rise with the temperature
//!   (`C_air < C_ice < C_ocean`), so `H` is convex. On the Earth-parameter
//!   world of seed 1 (40,000 cells) the ocean under full ice in its
//!   coldest month swung by 4.4–4.7 K a year poleward of 70° (the land of
//!   the same latitudes by 7–9 K, tied by the diffusion to the slow sea
//!   around it); with the ice, in the Climate stage's coupled state, by
//!   28.4 K poleward of 70° N and by 22.3 K poleward of 70° S, the land
//!   poleward of 70° N by 29.6 K (ticket M4-11); with the sea's ramp and
//!   the winter inversion (below), by 33.0 K (its coldest month at
//!   −32.9 °C, its warmest at +0.1 °C), 25.6 K and 34.9 K (ticket M4-28).
//! - **The winter inversion** (ticket M4-28). Over snow and ice in the
//!   dark a surface-based inversion separates the surface from the air
//!   above, in more than 80 % of the winter soundings at most Arctic
//!   stations and 30–40 % in spring and summer (Y. Zhang, D. J. Seidel,
//!   J.-C. Golaz, C. Deser & R. A. Tomas 2011, "Climatological
//!   characteristics of Arctic and Antarctic surface-based inversions",
//!   J. Climate 24, 5167–5186): the atmosphere's eddies carry their heat
//!   into the polar column aloft, whence it leaves to space, rather than to
//!   the surface. A single layer took all of it at the surface, so that the
//!   winter cap of the Earth-parameter world was about 7 K warmer than at
//!   the drifting stations of the central Arctic Ocean (−27.3 against
//!   about −34 °C). So the diffusion across the edge `(i, j)` is
//!   `D w_ij h_ij`, with `h_ij = 2 g_i g_j / (g_i + g_j)` the harmonic mean
//!   of the two cells' shares (two conductances in series, each cell's
//!   half of the edge scaled by its own), and
//!   `g_i = 1 − (1 − g) f_i w_i` ([`EnergyBalanceParams::inversion_factor`]):
//!   `f_i` the cell's cover of snow or ice at its surface temperature,
//!   `w_i = clamp(1 − S_i / E_i, 0, 1)` the share of its emission
//!   `E_i = A + B (T_i − T₀)` that its absorbed sunlight `S_i` does not
//!   supply (1 in the polar night, 0 where the sun supplies it all, and 0
//!   where `E_i ≤ 0`), both at the start of the sub-step as its albedo, and
//!   `g` = 0.5 the share under full cover in the dark
//!   ([`EnergyBalanceParams::INVERSION_TRANSPORT_FACTOR`]; the coupled
//!   state's energy balance of the Climate stage takes 0.7, tuned on
//!   Earth's relief since ticket M4-61,
//!   [`super::sea_surface::SeaSurfaceParams::EARTH_INVERSION_TRANSPORT_FACTOR`]).
//!   `g` has no published value: it is fitted, as NMS83's `C_i` was
//!   "adjusted to raise the amplitudes of seasonal cycles in the high
//!   latitudes", so that the frozen polar ocean of the Earth-parameter
//!   world swings about as much as at the drifting stations NP-7 and NP-8
//!   of the central Arctic Ocean, about 33 K (United States Central
//!   Intelligence Agency 1978, *Polar Regions Atlas*, p. 8: about −32 to
//!   −34 °C from December
//!   to March, about 0 °C in July, the annual mean −18.2 °C). The fluxes
//!   stay symmetric, so the diffusion moves heat without making it, and a
//!   cell without snow or ice in the dark keeps its whole transport: a
//!   planet without them has the matrix of ticket M4-02, bit for bit. The
//!   shares are smooth in the temperature (a share that jumped from 1 to `g`
//!   under full ice in radiative deficit kept the Earth-parameter world
//!   from a periodic state within 100 years with the sea's ramp, in the
//!   prototype of ticket M4-28). A cooler winter cap alone is undone by the
//!   calibration, whose larger `D` warms it again: before `A` and `D` were
//!   fitted again, the sea's ramp alone made the cap swing by 29.1 K, by
//!   25.7 K after; the shares cut the transport only where the inversion
//!   is, and keep their effect.
//! - **Ice sheets** (ticket M4-62). Land that keeps its snow the whole
//!   year is an ice sheet: a cell's share `s` of one is the snow cover of
//!   its warmest monthly-mean surface temperature of the year,
//!   `s = f(max_k T_s,k)` ([`EnergyBalanceParams::ice_sheet_share`]), 1
//!   where even the warmest month stays at or below `T_f`, NCC81's edge of
//!   permanent ice, 0 where it reaches `T_m`, and none at sea. Two things
//!   set it apart from the seasonal snow and the sea ice that `α_ice`
//!   stands for, the zonal albedo of snow and ice with their clouds. Its
//!   albedo under snow is `α_ice + s (α_sheet − α_ice)`
//!   ([`EnergyBalanceParams::snow_albedo`]): the dry snow of a high plateau
//!   under a thin, dry and mostly clear atmosphere is brighter at the top
//!   of the atmosphere (about 0.64–0.72 over the East Antarctic plateau at
//!   solar zenith angles of 55–85°, modelled and from CERES;
//!   [`super::sea_surface::SeaSurfaceParams::EARTH_ICE_SHEET_ALBEDO`]). And
//!   in the dark its surface lies below the column's air by the inversion
//!   `min(k z, ΔT_max) s f w`
//!   ([`EnergyBalanceParams::ice_sheet_inversion_k`]), with `z`
//!   its height above the sea, `f` its snow cover and `w` the dark share of
//!   "The winter inversion" above: the winter inversion over the Antarctic
//!   ice sheet exceeds 20 K on the plateau and weakens towards the coast,
//!   down whose slopes the cold air drains (J. Phillpot & J. W. Zillman
//!   1970, "The surface temperature inversion over the Antarctic
//!   continent", J. Geophys. Res. 75, 4161–4169), above 25 K in the
//!   interior (W. M. Connolley 1996, "The Antarctic temperature
//!   inversion", Int. J. Climatol. 16, 1333–1342), which bounds it at
//!   `ΔT_max` = 25 K ([`EnergyBalanceParams::ICE_SHEET_INVERSION_MAX_K`]; the
//!   owner's choice in the ticket's review: on the 13.6 km mountains of a
//!   cold planet of the bounds tests `k z` alone left a surface of 24 K at
//!   4.5 K/km and none above 0 K at 6.5 K/km, 60 K with the cap; on Earth's
//!   relief of 40,000 cells the largest inversion was about 18 K, in
//!   Antarctica, and the largest `k z` of land with an ice sheet 24.5 K, on a
//!   cell of the Karakoram with a share of 0.28, under the cap, with `k` =
//!   4.5 K/km; with 6.5 K/km (ticket M4-69) the inversion reaches the cap on
//!   the highest cells of the Antarctic plateau, nine cells of 3.9–4.0 km at
//!   80–82° S, and `k z` is 35 K (a share of 0.32) on the Karakoram). The
//!   inversion lowers the surface temperature that the model reports
//!   ([`EnergyBalance::month_surface_temperature_k`], with the snow cover,
//!   the absorbed sunlight and the emission of the month's means), and the
//!   cell emits Budyko's law at that surface, `A + B (T − I − T₀)` with `I`
//!   the inversion at the start of each sub-step (its snow cover, absorbed
//!   sunlight and the column's emission `A + B (T − T₀)` there; "Time
//!   stepping"), while its snow and the shares take `T − Γ z` (ticket
//!   M4-69). The law is North & Coakley's fit of the emission to the
//!   surface temperature reduced to sea level, and over the Antarctic
//!   plateau the air above the inversion is warmer than the surface and the
//!   emission follows the cold surface: the greenhouse effect
//!   `σ T_s⁴ − OLR` is near zero or negative there (H. Schmithüsen,
//!   J. Notholt, G. König-Langlo, P. Lemke & T. Jung 2015, "How increasing
//!   CO2 leads to an increased negative greenhouse effect in Antarctica",
//!   Geophys. Res. Lett. 42, 10,422–10,428). On Earth's relief (40,000
//!   cells) the law at the NCEP/NCAR reanalysis's own 2 m temperature gives
//!   the reanalysis's emission within −2.2 to +4.7 W/m² in the annual means
//!   of the four 5° bands poleward of 70° S, where the column's law emitted
//!   12.7–21.1 W/m² too much and the caps took 11.6–30.4 W/m² too much from
//!   the transport (ticket M4-68's comparison): a column that emits as if no
//!   inversion lay under it draws the diffusion's heat. The column keeps the
//!   heat that the eddies bring above the inversion. The surface's emission
//!   holds within the fitted range of the linear law only: the whole `B I`
//!   from a column's sea-level temperature of 240 K, none at and below 230 K,
//!   linear between ([`EnergyBalanceParams::ice_sheet_emission_share`]; the
//!   owner's choice in ticket M4-69): on the coldest corners of the bounds
//!   tests, planets that are one ice sheet with columns of 186–195 K, the law
//!   emits only 27–45 W/m², less than the 52 W/m² of the inversion's cap and
//!   nearly as much as the sunlight absorbed, where the dark share `w` is
//!   steep, and the whole cut made the surface's emission fall as the column
//!   warmed, so that their coupled loops did not settle within 100 years; on
//!   Earth's relief the ramp touches only a few northern land cells colder
//!   than 240 K at sea level in winter (the Earth calibration's values within
//!   0.001 of the whole cut's). Inside the ramp the emission
//!   `A + B (T − T₀) − r B I`, `r` rising by 1/10 K⁻¹, can still fall as the
//!   column warms where `I` exceeds 10 K (down to −1.5 `B` at the 25 K cap),
//!   a window of 10 K taken explicitly at each sub-step's start, as the
//!   snow's ramp is; no planet of the bounds tests at seeds 1 to 3 leaves it
//!   unsettled. The coupled loop ([`super::coupling`]) gives its energy
//!   balance each year the shares of the year before
//!   ([`EnergyBalance::ice_sheet_shares`],
//!   [`EnergyBalance::set_ice_sheets`]), so that its periodic state has its
//!   own, and the sea surface alone
//!   ([`super::sea_surface::monthly_sea_surface_temperature`]) those of its
//!   input temperature, as the loop's first year; the energy balance alone
//!   has none, its parameters `α_sheet = α_ice` and `k = 0`
//!   ([`EnergyBalanceParams::for_planet`]). Without an ice sheet, or with
//!   `α_sheet = α_ice` and `k = 0`, the model is that of before, bit for
//!   bit. On Earth's relief the Antarctic plateau was 10–12 K too warm in
//!   the annual zonal means from 77.5° S to 87.5° S (ticket M4-62, 40,000
//!   cells): in its summer 5–7 K at every height, the sunlight absorbed
//!   under `α_ice` (a transport cut to a third left it), and in its winter
//!   5 K at 1 km rising to 16 K at 3.7 km, the missing surface inversion.
//!   With the ice sheets (`α_sheet` = 0.72, `k` = 4.5 K/km, tuned on that
//!   relief with the coupled state's `A`, 208.25 W/m²;
//!   [`super::sea_surface`], "Calibration") the five bands from 67.5° S to
//!   87.5° S lie within −1.0 to +3.6 K of the reanalysis in the annual mean
//!   (+4.4 to +11.8 K before) and −3.4 to +3.1 K in July (+4.1 to +12.1 K),
//!   the ice sheet above 1.5 km within ±2 K at every height in the annual
//!   mean and its summer 1.5–6 K too cold; the ice shelves, which melt out
//!   in the model's summer and so are no ice sheets, stay about 8 K too
//!   warm, and Greenland's ice sheet, 3–4 K too cold before with the
//!   northern land's winter, is 7–14 K too cold above 1.5 km. With the
//!   emission of the reported surface (ticket M4-69; `k` = 6.5 K/km and `A` =
//!   209.0 W/m², tuned again) the four bands poleward of 70° S emit +0.4 to
//!   +5.6 W/m² against the reanalysis in the annual mean and +0.5 to +8.6 in
//!   July, and take +2.9 to +9.6 W/m² from the transport; the five bands lie
//!   within −2.4 to +3.1 K of the reanalysis in the annual mean and −4.9 to
//!   +3.1 K in July, and Greenland's ice sheet, emitting as its cold surface,
//!   is 13.5 K too cold above 1.5 km.
//! - **Diffusion.** `D` stands for the heat carried by the atmosphere's
//!   eddies and by the ocean; the model with the ocean's currents
//!   ([`super::sea_surface`], ticket M4-05) carries the ocean's share itself
//!   and has its own, smaller `D⊕`. For a planet other than Earth it scales
//!   as
//!   `D = D⊕ (p / p⊕) (Ω⊕ / Ω)²` ([`EnergyBalanceParams::for_planet`]),
//!   the scaling of Williams & Kasting (1997, "Habitable planets with high
//!   obliquities", Icarus 129, 254–267, eq. 9): the eddy heat flux
//!   `∝ p c_p [v'T']` of Gierasch & Toon (1973) with `[v'T'] ∝ 1/f²`, the
//!   Coriolis parameter `f ∝ Ω`, of Stone (1972), for an atmosphere with
//!   Earth's heat capacity and molecular mass. Radius and gravity do not
//!   enter, as in WK97. A slower spin carries heat polewards more easily:
//!   over the v1 range (8 to 240 h, 0.1 to 10 bar) `D` spans `D⊕ / 91`
//!   (fast and thin) to `990 D⊕` (slow and thick). WK97 calibrated
//!   `D⊕` = 0.58 W m⁻² K⁻¹; NCC81 found 0.649 for their albedo.
//!
//! # Time stepping
//!
//! Each month has [`SUBSTEPS_PER_MONTH`] sub-steps of `Δt = P / 48` (7.6
//! days for Earth), backward Euler for the storage, the emission and the
//! diffusion, with the month's albedo at the temperature at the start of
//! the sub-step, so that each sub-step solves
//!
//! ```text
//! a_i (H_i(T'_i) − H_i(T_i))/Δt + a_i B T'_i + D Σ_j w_ij h_ij (T'_i − T'_j) = a_i (Q_i (1 − α_i) − A + B T₀ + B I_i)
//! ```
//!
//! (`α_i` the albedo of the month; `h_ij` the shares of the transport
//! under the winter inversion at the start of the sub-step, 1 without snow
//! or ice in the dark; `I_i` the surface inversion of an ice sheet at the
//! start of the sub-step, times its share within the law's range, 0
//! without one, "Ice sheets" above; `H_i(T) = C_i T` on land) by Newton's
//! method on the pieces of the enthalpy (ticket M4-11): from `T* = T`, each
//! iteration takes the slope `c_i` of the piece that holds `T*_i` and
//! solves the linear system
//!
//! ```text
//! a_i (c_i/Δt + B) T'_i + D Σ_j w_ij h_ij (T'_i − T'_j) = a_i (s_i/Δt + Q_i (1 − α_i) − A + B T₀ + B I_i)
//! ```
//!
//! with `s_i = c_i T_i` where `T*_i` lies in the piece of `T_i` and
//! `s_i = c_i T*_i − (H_i(T*_i) − H_i(T_i))` otherwise (the linearisation of
//! the enthalpy at `T*`, the same in exact arithmetic), until no cell has
//! left the piece it was solved in, when the step is solved exactly (L.
//! Brugnano & V. Casulli 2008, "Iterative solution of piecewise linear
//! systems", SIAM J. Sci. Comput. 30, 463–472, Lemma 3), or after
//! [`ENTHALPY_ITERATIONS`]. For a system `q(x) + T x = b` with `T` a
//! Stieltjes matrix (here `a B + D L_h`) and `q` a non-decreasing piecewise
//! linear diagonal function, Brugnano & Casulli prove for `q = max{0, x}`
//! that the iterates decrease from the second on and stop after finitely
//! many steps (their Theorem 2; "in practice … convergence to the exact
//! solution can be obtained in just a few iterations", their Remark 2);
//! the convex `H` is a sum of such terms with non-negative weights. A
//! sub-step whose cells stay within their pieces takes one solve: where no
//! ocean cell lies below `T_m` it is the system of ticket M4-02, bit for
//! bit. Each is solved by the conjugate gradient method preconditioned by
//! the multigrid of [`crate::multigrid`] (ticket M4-09) to a relative
//! residual of [`SOLVER_TOLERANCE`] ([`EnergyBalance::substep`]), the
//! hierarchy of the matrix of open water and land built once
//! ([`EnergyBalance::new`]). Under ice only the diagonal changes; where a
//! cell takes less than its whole transport (the winter inversion, ticket
//! M4-28) the off-diagonal entries change too, the iteration's matrix made
//! from the Laplacian with the shares
//! ([`crate::operators::Laplacian::matrix_with_factors`]). Each such
//! iteration solves its own matrix, but its coarse levels are those of the
//! month's first iteration that left the open hierarchy, made on the same
//! aggregates ([`Multigrid::with_prolongators_of`]) and kept for the
//! month's later iterations and sub-steps (ticket M4-30; the cycle smooths
//! the iteration's own matrix on the finest level, as the sea surface's
//! twelve months share one hierarchy). Until ticket M4-30 each iteration
//! under the inversion, on Earth most sub-steps, made coarse levels of its
//! own (the Climate stage about 1.5 times as long, ticket M4-28): in the 15
//! years of Earth's energy balance of 10,000 cells 1,950 hierarchies, 180
//! with the month's, whose solves take 7.43 conjugate-gradient iterations
//! instead of 7.29 (ticket M4-30, release). Each sub-step starts its
//! iteration from the pieces of a predicted end (at that point, where they
//! differ from the start's): `T + (T'_{s+1} − T'_s)` from the starts `T'`
//! of the same sub-step and the next in the year before, which the balance
//! step's record of the year's sub-steps holds until the months overwrite
//! it (`year_before`; ticket M4-30), or, in a run's first year, at the
//! year's last sub-step and in runs without the step, `T + (T − T_before)`,
//! the end that the month's sub-step before predicts (none for a month's
//! first sub-step; ticket M4-11). The same step, in fewer iterations: on
//! the coupled sea surface of Earth's world of 10,000 cells 3.16 a sub-step
//! from the start's pieces and 2.65 with the month's prediction (ticket
//! M4-11); in Earth's energy balance and coupled loop of 10,000 cells 2.71
//! and 2.72 with the month's, 1.88 and 1.79 with the year before's (ticket
//! M4-30). The years then depend, within the solves' tolerance, on the year
//! before's record, and their changes stop falling at a floor of a few
//! 10⁻⁷ K (between 2 × 10⁻⁷ and 3 × 10⁻⁶ K from about the 22nd year of
//! Earth's runs; ticket M4-30): a thousandth of [`PERIODIC_TOLERANCE_K`],
//! but the tests' references, which ran to 10⁻⁷ K, run to 10⁻⁶ K since (the
//! owner's decision; Earth's sea surface of 10,000 cells did not settle to
//! 10⁻⁷ K within 400 years). The storage is accounted as `a (H(T') − H(T))/Δt`, so the global energy
//! budget of a sub-step, the latent heat included, closes to about
//! 10⁻⁶ W/m². Backward Euler damps the seasonal harmonic of land, whose
//! time constant is about a month, by about 3 % with these sub-steps (by
//! 10 % with steps of a month). The monthly mean temperature is the
//! trapezoidal mean of the values at the ends of the sub-steps
//! ([`EnergyBalance::month`]).
//!
//! # The periodic state
//!
//! [`EnergyBalance::periodic_state`] starts from the warmest annual-mean
//! steady state ([`EnergyBalance::warm_start`]): the ice-free state, then
//! the iteration of the annual-mean balance with the ice–albedo feedback,
//! which falls monotonically from it to the largest solution. A planet
//! that can hold a warm climate keeps it: the feedback allows more than
//! one periodic state, and a planet started cold may stay frozen. It then
//! runs whole years, each followed by the balance step (ticket M4-15) and
//! the extrapolation of the year's change (ticket M4-29). The state is
//! periodic when no monthly-mean sea-level temperature of any cell changes
//! by more than [`PERIODIC_TOLERANCE_K`] from one year to the next (after
//! the final extrapolation, below, from the year after it on), and, for the
//! sea surface with the ice's thickness, no ice node's value at the year's
//! end either (`Seasons::ice_nodes`; [`super::sea_surface`], "The ice's
//! thickness"; ticket M4-70; the reported change is the larger); after
//! [`MAX_YEARS`] years the result says that it did not converge.
//!
//! **The balance step.** After a year from the state `x` to `y` (K, sea
//! level), whose sub-steps had the mean temperatures `T̄_ks` (month `k`,
//! sub-step `s`) under the monthly insolation `Q_k`, the step finds the
//! shift `δ` of the whole year, its seasonal cycle kept, that closes each
//! cell's annual energy budget, and the next year starts from `y + δ`:
//!
//! ```text
//! (B a + D L) δ − a [S(T + δ) − S(T)] = a C φ(z) (y − x) / P
//! S_i(T) = (1/48) Σ_k Σ_s Q_ik (1 − α_ik(T̄_iks))
//! T̄_iks = (T_iks + T_ik,s+1) / 2,   φ(z) = z / (e^z − 1),   z_i = B P / C_i
//! ```
//!
//! with `P` the year, `T̄_iks` the trapezoid of the temperatures `T_iks` at
//! the start and `T_ik,s+1` at the end of the sub-step (whose mean over a
//! month's [`SUBSTEPS_PER_MONTH`] sub-steps is the month's mean
//! temperature, the trapezoidal mean of the ends of its sub-steps) and
//! `α_ik` month `k`'s albedo at its surface temperature (ticket M4-24;
//! "The sub-steps' temperatures", below). Over a year the storage
//! `a C (y − x) / P` is the year's mean net heating; shifting the year by
//! `δ` adds `B a δ` to the emission, `D L δ` to the diffusion and
//! `a [S(T + δ) − S(T)]` to the absorbed sunlight, and `δ` cancels the net
//! heating. `φ` weighs the drift by how much of its start a cell remembers
//! through the year
//! ([`EnergyBalance::memory`]): a cell alone, `C dT/dt = −B T + f(t)`,
//! keeps the factor `e^{−z}` of an error of its start over the year, so
//! its periodic state is `y + (y − x) / (e^z − 1)`, which is what the step
//! gives it. `φ` tends to 1 where the year is short against `C / B` and to
//! 0 where a cell forgets its start within the year: Earth's ocean
//! remembers (`z` = 0.21, `φ` = 0.90), its land forgets within weeks (6.4,
//! 0.011). Linearised in `δ`, without `φ` and with the restoring
//! slope less the feedback floored at a tenth of `B`, the step is the
//! annual correction of ticket M4-02, which could not carry a cell across
//! the ramp of the albedo, so ice fronts and planets near a lost balance
//! crept for decades, and which overshot where a long year makes the
//! ocean forget its start: planets of 3,650-day years at 8 h, 0.1 bar and
//! 2,500 W/m² alternated between two years by up to 15 K at the polar sea,
//! though their own years have a stable periodic state (ticket M4-15).
//!
//! **Cells held by the ice** (ticket M4-11). The step keeps each cell's
//! seasonal cycle and shifts it; under sea ice the seasonal cycle depends
//! on the temperature (the heat capacity of each piece of the enthalpy:
//! a sea that freezes over swings by tens of kelvins, an open one by a
//! few), so a shift is not that cell's next year. On thin, fast planets of
//! short years (corners 16–19 and 48–51 of the bounds tests: 8-hour days, a
//! 90-day year, 2,500 W/m², 0.1 bar; 1,000 cells, seed 3) the step moved a
//! polar sea that was open the year round 25 K down into the ice, and the
//! next year, frozen, 19 K back up: the years swung by 5 to 99 K for the
//! 100 years, while the model's own years settle in 73 (corner 16) to 253
//! (corner 49). Weighing the drift by the year's energy, or leaving such
//! cells out of the step after it was solved, did not settle them (the
//! open neighbours were still solved with the frozen cells shifted). So the
//! step holds the ocean cells whose sea freezes over in the year (the start
//! of a sub-step or the end of the year below `T_f`, full ice) where they
//! are, `δ = 0`, and solves the others with them held, their rows and
//! columns out of the operator (Dirichlet). A held cell reaches its
//! periodic state by its own years, quickly where full ice leaves it the
//! small heat capacity of the air; a sea that only enters the ramp is
//! stepped as before, as land and every planet without sea ice are, bit
//! for bit. Holding every cell that leaves open water (below `T_m`) held
//! too the seas that dip into the ramp for a few weeks, which remember
//! their start for years: corner 49 then took 116 years and corners 48
//! and 50 57 and 62; holding those below `T_f`,
//! the eight corners settle, corner 16 in 44 years (10 before the sea ice)
//! and the others in 8 to 14. Earth's energy balance in 16 years (40,000
//! cells; 7 before the sea ice). Since the sea's ramp of ticket M4-28 the
//! sea is under full ice from `T_fz`, 8.2 K above `T_f`, but the step
//! still holds the cells below `T_f`, deep under full ice: holding those
//! below `T_fz`, which comes to holding those that leave open water,
//! held the seas that dip below their freezing point for a few weeks and
//! remember their start for years, and the planet of a 90-day year took
//! 47 years instead of 25 and 8 h at 0.1 bar and 45° 88 instead of 71,
//! and Earth's energy balance 23 instead of 20 (40,000 cells; ticket
//! M4-28).
//!
//! **The step's snow and sea ice** (tickets M4-31 and M4-51). For the same
//! reason a shift down does not describe a sea that would freeze: in
//! `S(T + δ)` its sub-steps enter the sea's ramp as if it kept its small
//! seasonal cycle of open water, whereas a sea that freezes swings like
//! land and melts and absorbs in its summer. So in `S` the ice fraction of
//! an ocean cell at a sub-step is its fraction at the shifted mean
//! temperature but no more than at the sub-step's own
//! (`min(f(T̄ + δ), f(T̄))`): a shift may take ice from a sea but adds none,
//! the years freezing the seas themselves. A land cell keeps the snow of
//! its own sub-steps (`f(T̄)`): a shift neither adds snow nor takes any,
//! and the land's `S` does not depend on `δ` (ticket M4-51; below). `S`
//! still does not fall as `δ` rises (at a sea it is constant for `δ ≤ 0`,
//! on land everywhere), so the iteration below stays monotone, and at a
//! periodic state nothing changes. The emission that an ice sheet's
//! surface inversion takes ("Ice sheets"; ticket M4-69) is likewise that
//! of the year's own sub-steps, which the drift carries, and does not
//! depend on `δ`: the step's operator keeps `B a` for the emission. On the
//! planets of 8-hour days and 0.1 bar (10,000 cells, seed 1) the step had
//! pushed open seas into the ice that the years melted again: from an
//! ice-free start its first shift put 4,078 seas of obliquity 45° under
//! the ice, and at 60° a sea that freezes for a few weeks cycled with the
//! step's shifts into and out of the ice (ticket M4-29). Measured
//! (release, 10,000 cells, seed 1; the prototype of ticket M4-31): 45° in
//! 65 years instead of 71, 60° in 51 (not periodic within [`MAX_YEARS`]
//! before), 90° in 33 instead of 45; at seeds 2 and 3 72, 49 and 29 and 86,
//! 45 and 28 years (before: not periodic, 50 and 31, and 95, 44 and 58).
//! No sea-ice feedback in the step at all, both ways, took 81, 54 and 33
//! years. Earth's energy balance as before (13 years on 40,000 cells,
//! 1.77 × 10⁻⁴ K from its state run to 10⁻⁶ K). Some planets of short
//! years settle later, the years freezing what the step froze before: of
//! the bounds tests' corners (1,000 cells, seeds 1 to 3), corner 48's
//! energy balance (1,500 km, 8-hour days, a 90-day year, 2,500 W/m²,
//! 0.1 bar, the most ocean) took 24, 22 and 22 years instead of 14, 10 and
//! 12, and the coupled loops of corners 49 and 51 (the same at 13,000 km,
//! at the least and the most gravity) were relaxed at seeds 1 and 3, in 32
//! and 38, and 32 and 32 years instead of 14 and 13, and 13 and 13; every
//! planet of the bounds tests still settles (2,287 and 4,285
//! years of energy balance and coupled loop summed over Earth and the 128
//! corners at seeds 1 to 3, 2,247 and 4,204 before).
//!
//! Until ticket M4-51 the land kept its snow both ways in `S`, on the
//! ground that its capacity is the same at every temperature, so that its
//! shifted cycle is its next year. That holds for a cell that remembers its
//! start through the year, not for one that forgets it: Earth's land keeps
//! `e^{−z}` of a shift of its start over the year with `z` = 6.4 (above),
//! and the dry corner 16 of the bounds tests (1,500 km, 8-hour days, a
//! 90-day year, 2,500 W/m², no water, 0.1 bar), whose air column of
//! 7.98 × 10⁶ J m⁻² K⁻¹ gives `C/B` = 44 days, keeps 13 %. Its sea level
//! lies at its lowest surface, −8,000 m, and its mountains stand up to
//! 13.6 km above it, in the ramp of the snow's albedo though their sea-level
//! temperatures are 290–400 K; the snow's feedback on a shift of the whole
//! cycle, up to about 20 W m⁻² K⁻¹ in a sub-step under 850 W/m², exceeds
//! `B` over tens of kelvins, so that the iteration crossed to a balance far
//! away: at obliquity 45°, seed 2 (1,000 cells), with the sea surface's `A`
//! and `D`, three mountain cells took shifts of +10.8 to +38.1 K on drifts
//! of +0.05 to +0.31 K, the next year undid most of each (drifts of −7.8 to
//! −31.8 K, monthly means changing by 20 to 47 K), and the cycle repeated
//! every 4 to 5 years for 1,000 years, the damping halving and doubling
//! back once a cycle, as in "The sub-steps' temperatures" below, while the
//! model's own years, without the step, settle in 87 (87 to 145 in six such
//! runs). The partial years and the extrapolation played no part. In the
//! scan of corner 16 of ticket M4-38 (obliquities 0°, 45°, 60° and 90°,
//! e = 0.0167, 0.3 and 0.6, seeds 1 to 8; 1,000 cells) its energy balance
//! did not settle in 25 of the 96 runs, with the sea surface's `A` and `D`,
//! as the coupled loop runs it, in 31, and with the `A` and `D` of tickets
//! M4-39 and M4-49 in 24 and 32: which runs cycled depended on `A` and `D`.
//! Without the land's snow in the step every run settles, and with the sea
//! surface's `A` and `D` all but 2 (2.96 × 10⁻³ and 3.98 × 10⁻³ K after
//! 100 years); a land's snow taken by a shift but never added, as a sea's
//! ice, left 8 and 9 runs unsettled, the step at e = 0.6 still jumping
//! upwards by about 20 K on drifts of a hundredth of a kelvin (the ticket's
//! scratch probe).
//! Earth's energy balance takes the same 13 years on 10,000 and 40,000
//! cells (seed 1), its mean within 10⁻⁶ K; corner 16 at seed 3 19 years
//! instead of 12, at seeds 1 and 2 19 and 25 instead of 14 and 17; the
//! energy balances of the bounds tests' 135 planets at seeds 1 to 3 778,
//! 794 and 783 years summed instead of 772, 785 and 775. The rule covers
//! all land, that under a thick atmosphere too, which remembers its start
//! (10 bar at 1.26 m/s²: an air column of about 8 × 10⁸ J m⁻² K⁻¹, `C/B`
//! about 12 years), where the old rule held; on the dry corners of 10 bar
//! of the bounds tests with land in the ramp (corners 80–83 and 88–91,
//! whose bits change) the energy balances take the same years at seeds 1
//! to 3 and the coupled loops the same, but corner 82's at seed 2 one fewer
//! (the ticket's scratch scans), so one rule for all land is kept.
//!
//! The step is solved by the iteration of the warm start,
//! `δ ← (B a + D L)⁻¹ [a C φ (y − x) / P + a (S(T + δ) − S(T))]` from
//! `δ = 0`, until no cell's shift changes by more than
//! [`BALANCE_TOLERANCE_K`] or after [`BALANCE_ITERATIONS`] solves. `S`
//! rises with the temperature and the inverse of the M-matrix `B a + D L`
//! has no negative entry, so each iterate is an order-preserving function
//! of the last, the monotone iteration of D. H.
//! Sattinger (1972, "Monotone methods in nonlinear elliptic and parabolic
//! boundary value problems", Indiana Univ. Math. J. 21, 979–1000). Where
//! the year's drift has one sign everywhere, as on a planet cooling into
//! a snowball or away from an unstable state, the iterates move in that
//! direction and stop at the first balance in it, where the years would
//! arrive (a cooling sea without the ice its shift would add, and land
//! without the snow, which the years then make; "The step's snow and sea
//! ice" above): so the step carries a planet past the ghost of a lost
//! balance
//! and leaves an unstable periodic state the way the years do. Where some
//! cells warm and others cool, the iterates stay between those of the two
//! drifts taken one sign at a time, but need not settle within
//! [`BALANCE_ITERATIONS`]; the step then uses its last iterate, which
//! only the next year's drift corrects. A periodic state
//! (`y = x`) gives `δ = 0` exactly: the periodic states are those of the
//! model's own years, whatever the step's approximations (the sub-steps'
//! mean temperatures for their albedo, the seasonal cycle kept across the
//! shift).
//!
//! **Damping.** Where a cell's annual balance is nearly neutral, its
//! ice–albedo feedback almost cancelling its emission and diffusion, while
//! its seasons still restore it, the step overshoots, and a cell can swing
//! between two years: a coastal sea in the ramp of the albedo on a thin,
//! fast planet swung by 1.04 K (2,000 cells; ticket M4-15). So each cell's
//! shift is scaled by a factor that halves whenever the cell's drift over a
//! year turns against its drift of the year before and is at least as
//! large, a swing that does not die down (at most
//! [`STEP_DAMPING_HALVINGS`] times), and doubles back towards 1 while the
//! drift keeps its sign: steps of each cell adapted to
//! the sign of its drift, as the RPROP method of M. Riedmiller & H. Braun
//! (1993, "A direct adaptive method for faster backpropagation learning:
//! the RPROP algorithm", Proc. IEEE Int. Conf. on Neural Networks,
//! 586–591) adapts its steps to the sign of the gradient. A cell whose
//! factor is 1 is stepped as without damping, bit for bit, and a periodic
//! state, whose shift is 0, is left alone. The coupled loop, once Anderson's
//! acceleration takes its years, releases the damping: the factors double
//! back to 1 whatever the drifts, which then run from the acceleration's
//! start and turn with its steps rather than the step's (`coupling`,
//! "Relaxation", "The land and the damping"; ticket M4-56).
//!
//! **The partial years** (ticket M4-32). On a planet with little heat
//! transport the ice edge retreats from the warm start a cell every two to
//! three years, as in the model's own years: a sea frozen over in winter
//! forgets its start and opens only when its open neighbours have warmed,
//! which the step cannot hasten, as it holds the seas below `T_f` and its
//! shift of a whole cycle does not describe a sea that freezes over (8-hour
//! days at 0.1 bar, 10,000 cells, seed 1: 65, 51 and 33 years at
//! obliquities 45°, 60° and 90°, 163, 107 and 73 without the step; ticket
//! M4-31; the last limit below). So after the step and its
//! damping the seas under full ice at some point of the year, below `T_fz`
//! (`EnergyBalance::frozen_seas`; the held ones among them), run years
//! of their own, partial years, before the next counted year: each the
//! year's 48 sub-steps of the frozen seas alone
//! (`EnergyBalance::frozen_substep`), from their stepped start, with the
//! other cells on their stepped cycle, the year's record shifted by their
//! step (`c_j(s) = T_js + δ_j`), as Dirichlet values. Each is the
//! sub-step's backward-Euler system restricted to the frozen seas' rows:
//! the others' ends enter the diffusion on the right-hand side and their
//! starts the shares of the winter inversion, Newton's method runs on the
//! frozen seas' pieces from the cycle of their partial year before, and the
//! conjugate gradient method is preconditioned by a hierarchy of their rows
//! (`EnergyBalance::frozen_hierarchy`); with the others at the values of
//! the whole sub-step it is the whole sub-step there. After each partial
//! year the other cells answer the frozen seas' change of annual mean `Δh`
//! from their stepped cycle, `K_oo δ' = −K_oh Δh` with the annual operator
//! `K = B a + D L` and the frozen seas held, the steady answer of the
//! others' annual means, and shift their cycle by `δ'` (`frozen_answer`),
//! so that the next partial year sees them warmer or cooler. Up to
//! [`PARTIAL_YEARS`], stopping after the first whose largest `|Δh|` is at
//! most [`PERIODIC_TOLERANCE_K`] (`run_partial_years`); the next year
//! starts from the frozen seas' end of their last partial year and the
//! others' shifted end. A partial year costs about the frozen seas' share of
//! a year. At a periodic state a frozen sea's partial year is its year, so
//! the answer is 0 and the fixed point is kept; a planet without seas under
//! full ice runs none. The sea surface runs them too, with its own frozen
//! sub-step and its annual operator, in its periodic state and in the
//! coupled loop of the Climate stage (ticket M4-33; [`super::sea_surface`],
//! "The periodic state"; `Seasons::partial_years`). Measured (release,
//! 10,000 cells): those
//! planets periodic in 20, 17 and 16 years at seed 1 (17, 15 and 12 at
//! seed 2; 23, 23 and 17 at seed 3), on 2,000 cells in 14, 13 and 13; 12 h
//! at 0.3 bar and 60° in 19 years instead of 37, 24 h at 0.5 atm and 90°
//! (seed 2) in 16 and 15 instead of 20 and 22 at 1,370 and 1,375 W/m²,
//! Earth at 1,282 W/m² in 7 instead of 5, corner 16 in 12 (12); Earth's
//! energy balance in 13 years on 10,000 and 40,000 cells (15 and 13),
//! 1.2 × 10⁻⁵ and 3.2 × 10⁻⁵ K from its state run to 10⁻⁶ K (3.7 × 10⁻⁵
//! and 1.77 × 10⁻⁴ K); Earth with a year of 90 days (2,000 cells) in 17
//! instead of 27. Their periodic states lie near those of the model's own
//! years, which the runs with the step alone reached within 10⁻³ K, but
//! are not all the same, these planets having several stable ones, and the
//! partial years, as the step (below, the first of the "Two limits"), may
//! stop on one with less ice than the years one after another reach: on
//! 10,000 cells at 60° four seas fewer held at the
//! northern edge of the frozen band (4,434 open all year, 1 in the ramp, 15
//! under full ice above `T_f`, 2,639 held, against 4,424, 1, 21 and 2,643),
//! the annual means of 98 cells more than 1 K warmer (up to 7.2 K), the
//! global mean 0.034 K; at 45° and 90° a few seas at the edge, 20 and 14
//! cells more than 1 K warmer, the global mean 0.007 K; each stable under 30
//! years without the step. In the prototype of the ticket the held seas
//! alone (below `T_f`) ran the partial years from their end of the year:
//! those planets in 35, 22 and 18 years at seed 1, but Earth with a year of
//! 90 days in 41, its seas frozen briefly above `T_f`, which the step and
//! the answer shift with their whole cycle, swinging by up to 3 K in a
//! month from one year to the next; at most 3 or 5 partial years left 45°
//! at 38 years; without the answer of the other cells 55 (the frozen seas
//! settle under the year's boundary but the edge does not move); the answer
//! with the frozen seas following in its operator (the Schur complement)
//! diverged; stopping the partial years where their change falls by less
//! than a factor (0.5 to 0.99) left 45° above 40 years and at 0.99 the 60°
//! planet unsettled. The sea surface with the mixed layer runs them on the
//! nodes of its state (ticket M4-38; [`super::sea_surface`], "The mixed
//! layer"): each frozen sea's surface and the air above it run the partial
//! years together, and the other cells answer the change of that air, each
//! air node shifted with its cell (`FrozenSeasons::frozen_nodes` and
//! `FrozenSeasons::answer`).
//!
//! **The slow mode** (ticket M4-34). Where the frozen seas are strongly
//! coupled to the cells around them (Earth's polar seas, a snowball), one
//! to three partial years in which they forget their start under their
//! stepped boundary (their changes falling by 0.1 to 0.4 from one to the
//! next) are followed by a slow mode: the changes run along one direction
//! (parallel to within 10⁻⁴) and fall by only 0.92 to 0.99 a partial year,
//! the frozen seas following their boundary and the boundary answering them
//! across a diffusion much stronger than the emission, so that most counted
//! years ran all [`PARTIAL_YEARS`] ("Limitations"). Its limit is not the
//! periodic state: run towards it (up to 150 partial years a counted
//! year), Earth's partial years moved its frozen seas so far from the
//! model's own years that its counted years changed by 26 K, still by
//! 5.3 K after 40, and did not settle in 59 (10,000 cells): the others'
//! answer through the annual operator leaves out their seasons and their
//! ice–albedo feedback, and the near-singular coupling amplifies the
//! difference. Its first steps do help: stopping the partial years where it
//! begins took Earth's energy balance on 40,000 cells back to its years
//! without partial years (15, 15 and 14 at seeds 1 to 3, against 13, 13 and
//! 11 with them). So after partial year `p ≥ 2`, where its change of the
//! frozen seas' annual means is above the tolerance and parallel to the one
//! before to within [`PARTIAL_YEARS_COSINE`] (the plain inner product over
//! the frozen seas in order) at a ratio `λ` of at least
//! [`PARTIAL_YEARS_RATIO`], the partial years left are taken at once along
//! it, each `min(λ, 1)` times the one before: the frozen seas' cycle moves
//! on by `F = Σ_{k=1}^{K} min(λ, 1)^k` times its change (`K` =
//! [`PARTIAL_YEARS`] − `p`) and the others' shift by `F` times the
//! partial year's answer (`slow_mode`), and the partial years stop. The
//! answer stays linear in the frozen seas' change, so the others' whole
//! shift still closes their annual balance against it, and a periodic state
//! (whose first partial year changes nothing) is kept. On the thin, fast
//! planets the edge's changes are rarely parallel to within 0.999, and they
//! run as before: at a cosine of 0.99 the step along them took the sea
//! surface of 8 h at 0.1 bar and 60° (10,000 cells, from its warm start)
//! from 33 to 81 years. Neither converging the partial years faster nor
//! widening them did better: Aitken's extrapolation to the slow mode's
//! limit within the partial years took Earth's energy balance on 10,000
//! cells from 13 to 22 years, and an overlap of six rings of the open cells
//! next to the frozen seas (the overlapping Schwarz method; the cells 2.3
//! times as many) the slow mode's ratio only from 0.97–0.98 to 0.95, the
//! diffusion length `√(D/B)` being about 15 cells on 10,000 cells. Measured
//! (release; the prototype of the ticket and the implementation): Earth's
//! energy balance in 13, 14 and 13 years on 10,000 cells at seeds 1 to 3
//! (13, 14 and 12 before) with 31, 36 and 36 partial years (61, 71 and 59),
//! on 40,000 cells in 13, 14 and 11 (13, 13 and 11) with 36, 36 and 32 (72,
//! 72 and 74), 5.2 × 10⁻⁵ K from its state run to 10⁻⁶ K (3.2 × 10⁻⁵ K); the
//! snowball of Earth at 1,282 W/m² (10,000 cells) in 7, 6 and 6 years with
//! 13, 12 and 12 (7 years and 34 at each seed); the thin, fast planets in
//! the same years as before (45°, 60° and 90°: 60, 55 and 45 years summed
//! over seeds 1 to 3).
//!
//! **The swing** (ticket M4-39). Where the frozen seas flip between ice and
//! open water under their held boundary, the partial years swing them from
//! one counted year to the next instead of settling them: corner 48 of the
//! bounds tests (1,500 km, 8-hour days, a 90-day year, 2,500 W/m², the most
//! water, 0.1 bar) at obliquity 0°, off the bounds tests' box, ran all
//! [`PARTIAL_YEARS`] in every counted year, their changes falling from
//! 10–30 K to 2–8 K without reaching the tolerance nor the slow mode, its
//! frozen seas 86, 54, 41, 66, 45, 55, … from one counted year to the next,
//! and the displacement of each counted year's partial years (the cells'
//! next start after them less before them) turned against that of the
//! counted year before (cosines of −0.6 to −0.92) without shrinking (25 to
//! 46 K), so that its coupled loop, which settled without the partial years
//! (relaxed, in 35 to 69 years), changed by 35–58 K a year and did not
//! settle within [`MAX_YEARS`] at 17 of 24 seeds and eccentricities (1 to 8,
//! e = 0.0167, 0.3 and 0.6; with the single layer at 18; the scratch scans
//! of tickets M4-38 and M4-39, 1,000 cells, seed 7 at e = 0.3 traced). So a
//! run remembers its partial years (`PartialYearsHistory`, one for each
//! run of `periodic_run` and of the coupled loop): where those of two
//! counted years in a row did not settle (all [`PARTIAL_YEARS`] ran without
//! a change within the tolerance or the slow mode) and the second's
//! displacement of the cells turns against the first's,
//! `⟨d_y, d_{y−1}⟩ < 0`, and is at least as large,
//! `‖d_y‖ ≥ ‖d_{y−1}‖` (`swings`: a swing that does not die down, as
//! the step's damping recognises one cell by cell, above), the second's
//! partial years are undone, the next start left as the step and its
//! damping gave it, and the run takes none after them; its counted years
//! then go on as without partial years. Where the partial years help, their
//! displacements keep their direction or die down: the thin, fast planets'
//! first counted years run all ten unsettled as the ice edge retreats, at
//! cosines of +0.1 to +0.47 with the one before (8 h at 0.1 bar and 60°,
//! 10,000 cells, seed 1); on Earth's 1,000 cells, ten corners and two
//! orbits of the bounds tests successive displacements alternate (cosines
//! of −0.5 to −1.0) but fall by a factor of 2 to 10 a counted year, an
//! overshoot that dies down; Earth's coupled loop on 40,000 cells has a
//! single unsettled counted year, its first. Neither undoing every counted
//! year's partial years that do not settle nor stopping them after the
//! first such year will do (the thin, fast planets' and Earth's partial
//! years would stop in their first counted year: Earth's coupled loop on
//! 40,000 cells 23 years instead of 19, the 60° planet's energy balance 51
//! instead of 17 and its sea surface 61 instead of 19), nor refusing a
//! partial year whose change exceeds the one before's (14 of corner 48's 24
//! runs settle), nor stopping at any turn of the displacement, whatever its
//! size (the 60° planet's sea surfaces at seeds 1 to 3 23, 26 and 26 years
//! instead of 19, 20 and 19). Measured (release; the prototype of the
//! ticket, `out/M4-39/probe/`, and the implementation): corner 48 at
//! obliquity 0° settles in 23 of its 24 runs, as before the mixed layer's
//! partial years of ticket M4-38 (seed 7 at e = 0.6 in neither), relaxed,
//! in 35 to 69 years (1,267 summed, 1,197 before), its partial years
//! stopped after the second to the ninth counted year; with the single
//! layer in 23 (24 without its partial years; seed 6 at e = 0.0167 stops
//! them in its eleventh counted year and is not periodic 100 years later,
//! its last change 4.3 × 10⁻⁴ K but its residual from the drive 1.5 × 10⁻³
//! K, its relaxed loop falling by 0.93 a year); of the
//! 864 planets of the scan of ticket M4-38 only corner 48's 24 runs at
//! obliquity 0° swing, every planet that settled before or after ticket
//! M4-38 settles (813), and no run of the bounds planets at seeds 1 to 3,
//! of the thin, fast planets, of the snowball or of Earth swings: they are
//! the same bit for bit.
//!
//! **The extrapolation** (ticket M4-29). The years with the step approach
//! the periodic state linearly, and where the step holds many cells
//! ("Cells held by the ice", above) their slowest mode is slow: Earth's
//! frozen seas and the open sea around them, which the step cannot speed
//! up, as it solves the open cells with the held ones fixed, fell by a
//! factor of about 0.6 a year, so that a run stopped at a change of
//! [`PERIODIC_TOLERANCE_K`] lay about 1.5 times that from its periodic state
//! (9.1 × 10⁻⁴ K on 40,000 cells, 1.19 × 10⁻³ K on 10,000; ticket M4-28).
//! So after the step and its damping, with `x_k` the start of year `k`,
//! `x_{k+1}` the start the step gives and `Δ_k = x_{k+1} − x_k`, where the
//! cosine of `Δ_k` and `Δ_{k−1}` (the plain inner product over the cells in
//! order) is at least [`EXTRAPOLATION_COSINE`], their ratio
//! `λ_k = ⟨Δ_k, Δ_{k−1}⟩ / ⟨Δ_{k−1}, Δ_{k−1}⟩` lies in
//! `(0, EXTRAPOLATION_RATIO]` and within [`EXTRAPOLATION_STEADINESS`] of the
//! ratio the year before, the start of year `k + 1` becomes
//! `x_{k+1} + Δ_k λ_k / (1 − λ_k)`: the limit of a sequence whose changes
//! fall by `λ_k` along one direction, Aitken's Δ² process (A. C. Aitken
//! 1926, "On Bernoulli's numerical solution of algebraic equations", Proc.
//! R. Soc. Edinburgh 46, 289–305) for a vector sequence, the minimal
//! polynomial extrapolation of one term (S. Cabay & L. W. Jackson 1976, "A
//! polynomial extrapolation method for finding limits and antilimits of
//! vector sequences", SIAM J. Numer. Anal. 13, 734–752). After it the next
//! year's change, which carries the jump, is not compared, and
//! [`EXTRAPOLATION_WAIT_YEARS`] comparisons pass before another
//! (`Extrapolation`). It follows only a convergence the years show,
//! parallel, steady and with a ratio below 1, so it does not land on an
//! unstable periodic state as the root-finders of ticket M4-15 did (below,
//! "Measured"), and at a periodic state `Δ = 0` moves nothing. The year
//! whose change first reaches the tolerance is then stepped once more and,
//! where its change and the one before have a cosine of at least
//! [`FINAL_EXTRAPOLATION_COSINE`] and a ratio in `(0, EXTRAPOLATION_RATIO]`
//! (no steadiness asked), extrapolated, once a run, and the run goes on for
//! another year (the final extrapolation): a run stopped at the tolerance
//! otherwise leaves the slowest mode's `λ / (1 − λ)` times the change.
//! After it the next year's change is not compared and the wait passes, as
//! after any extrapolation; and a run that does not settle again within
//! its years returns the year that settled (review of ticket M4-29: corner
//! 64 of the bounds tests settles in year 35, changes by 5.5 × 10⁻³ K in
//! year 36 after its final extrapolation at a ratio of 0.85, and settles
//! again in year 38). Where the final extrapolation is refused the run goes
//! on (ticket M4-32): the year is kept as the year that settled, its start
//! extrapolated as any year's, and the next year that settles is tried
//! again and returned, extrapolated or not ([`FINAL_EXTRAPOLATION_TRIES`]);
//! a year whose change is at most
//! `tolerance × (1 − EXTRAPOLATION_RATIO) / EXTRAPOLATION_RATIO`, a ninth of
//! it, is returned (ticket M4-34; `worth_another_try`): an extrapolation the
//! run accepts (a ratio of at most [`EXTRAPOLATION_RATIO`]) moves the start
//! by at most 9 times the start's change, which near the periodic state is
//! about the year's change of its monthly means, so it could hardly move
//! the state by the tolerance, and a snowball, whose runs settle at 10⁻⁴ K
//! or less, was tried again for a year; so is a year that repeats the one
//! before, the periodic state itself. With the
//! partial years (above) the last two changes of Earth's
//! runs were less often parallel (a cosine of 0.85 on 10,000 cells in the
//! prototype of ticket M4-32), and a run stopped at a change of
//! 9.3 × 10⁻⁴ K lay 1.2 × 10⁻³ K from its state; tried again a year later,
//! the final extrapolation was accepted in every case measured. It adds a
//! year to a run whose final extrapolation is refused (Earth's coupled loop
//! on the 1,000 cells of the bounds tests, seed 3: 13 years instead of 12).
//! The
//! constants were set in the prototype of ticket M4-29 (a cosine of 0.95
//! and a steadiness of 0.1 ended Earth's energy balance on 10,000 cells a
//! year earlier, 3.6 × 10⁻⁴ K from its state). Measured (release):
//! Earth's energy balance periodic in 13 years on 40,000 cells and 15 on
//! 10,000 (20 before), 1.83 × 10⁻⁴ K and 3.58 × 10⁻⁵ K from its state run
//! to 10⁻⁷ K; 12 h at 0.3 bar and 60° in 37 years on 10,000 cells (57),
//! 24 h at 0.5 atm and 90° in 20 and 22 at 1,370 and 1,375 W/m² (33 and
//! 31), corner 16 in 12 (12), Earth at 1,282 W/m² in 5 (4); the 8-hour
//! planets at 0.1 bar as before (45° 71, 90° 45, 60° not settling; below,
//! and "The step's snow and sea ice" above);
//! the 128 corners of the bounds tests (1,000 cells, seed 3) all periodic,
//! in 752 years summed over the corners (739 before).
//!
//! **A slow mode** (ticket M4-57). The extrapolation also takes a mode
//! slower than [`EXTRAPOLATION_RATIO`] that the years show cleanly: where
//! the cosine of `Δ_k` and `Δ_{k−1}` is at least
//! [`SLOW_EXTRAPOLATION_COSINE`], their ratio `λ_k` lies in
//! `(EXTRAPOLATION_RATIO, SLOW_EXTRAPOLATION_RATIO]` and within
//! [`SLOW_EXTRAPOLATION_STEADINESS`]` × (1 − λ_k)` of the ratio the year
//! before (no wait left), the start of year `k + 1` becomes
//! `x_{k+1} + Δ_k λ_k / (1 − λ_k)` as above, and the wait follows as after
//! any extrapolation. The factor `λ / (1 − λ)` grows to 49 at 0.98, and an
//! error `ε` of the ratio moves it by about `ε / (1 − λ)²`: a steadiness of
//! 0.05 at λ = 0.95 is the whole of `1 − λ`, so the slow mode asks for its
//! ratio to hold within a twentieth of `1 − λ` (the factor known to about
//! 5 %), and for a cosine a hundred times closer to 1 than the ordinary
//! extrapolation's. A ratio of at most [`EXTRAPOLATION_RATIO`] is judged as
//! before, bit for bit; the final extrapolation and its retry
//! (`worth_another_try`) keep [`EXTRAPOLATION_RATIO`]. Such a mode is the
//! year's own: on the dry corner 16 of the bounds tests (1,500 km, 8-hour
//! days, a 90-day year, 2,500 W/m², no water, 0.1 bar; 1,000 cells) at
//! obliquity 90°, e = 0.3 and seed 2, with the sea surface's `A` and `D`,
//! the surface of a land cell of 5,652 m at 6.7° N (cell 458) crosses the
//! snow's ramp in 16 of the year's 48 sub-steps (months 1–3, 8 and 12)
//! under 251 to 1,086 W/m², where the snow's feedback on a change of the
//! sub-step's start, `Q (α_ice − α_free) / (T_m − T_f)`, is 3.5 to
//! 29.7 W m⁻² K⁻¹ against `B` = 2.09: alone the cell would amplify a
//! change of its start 3.05 times over its year (the product of the
//! sub-steps' `(C/Δt + F) / (C/Δt + B)`; 0.136 without the snow). The
//! diffusion holds it (on its row of the annual operator 0.88 of its
//! `B a`): its year keeps 0.852 of a change of its own start (finite
//! differences of ±10⁻³ to ±10⁻¹ K), and the Jacobian of the year map on the
//! cell and its two rings of neighbours (19 land cells of 4.4 to 9.6 km) has
//! its largest eigenvalue at 0.973, its mode on the highland. The step,
//! whose land keeps the snow of its own sub-steps ("The step's snow and sea
//! ice" above), treats the cell as keeping `e^{−z}` = 0.13 of its start and
//! shifts it by about a tenth of its drift, which leaves the mode at
//! `(0.973 − 0.13) / (1 − 0.13)` ≈ 0.97 a year: the run's changes were
//! parallel to within 10⁻⁴ from its 28th year at ratios of 0.953 to 0.971,
//! and it was not periodic after [`MAX_YEARS`] (3.98 × 10⁻³ K in its last
//! year), 0.133 K from its periodic state run to 10⁻⁷ K (462 years); at seed
//! 1, 60° and e = 0.0167 a highland of 6,996 m at 25.7° S the same (11
//! sub-steps in the ramp, an eigenvalue of 0.981 on its rings, the run's
//! ratio 0.959 to 0.962; 2.96 × 10⁻³ K, 0.075 K from its state). With the
//! slow mode they are periodic in 38 and 45 years, 2.7 × 10⁻³ and
//! 3.7 × 10⁻⁴ K from those states (`a_dry_planet_s_slow_land_mode_settles`).
//! Measured (release; the ticket's scratch probe, `out/M4-57/probe/`): of
//! the energy balances of the 864 planets of ticket M4-38's scan (the
//! corners 16, 17, 19, 48, 49, 51, 64 and 96 and the first orbit of the
//! bounds tests at obliquities of 0°, 45°, 60° and 90°, e = 0.0167, 0.3 and
//! 0.6, seeds 1 to 8), every one settles with its own `A` and `D` and with
//! the sea surface's (those two did not; 7,333 and 7,381 years summed,
//! 7,413 and 7,507 before), the slow mode changing only corner 96's (1,500
//! km, 8-hour days, a 90-day year, 400 W/m², the most water, 10 bar) at
//! obliquity 45° and e = 0.3 and at 60° and e = 0.6 (18 → 16 and 21 → 13
//! years at each seed, closer to their periodic states: at seed 8 and 60°
//! 2.06 × 10⁻² → 3.1 × 10⁻³ K, at seed 1 and 45° 1.46 × 10⁻² →
//! 2.4 × 10⁻³ K) and with the sea surface's `A` and `D` corner 96's at 90°
//! and e = 0.6 (17 → 18 years at 7 seeds, at seed 1 2.1 × 10⁻² →
//! 1.6 × 10⁻³ K) and corner 16's at seed 3, 0° and e = 0.3 (48 → 32); the
//! energy balances of the 135 planets of the bounds tests at seeds 1 to 3
//! and Earth's on 10,000 and 40,000 cells are the same bit for bit. Laxer
//! constants changed more runs and some for the worse: a cosine of 0.999
//! and a steadiness of `0.1 (1 − λ)` 60 and 43 of the 864 (corner 96 at 0°,
//! e = 0.6, 10 → 14 years); the ordinary extrapolation's ratio bound raised
//! to 0.98 with its steadiness of 0.05 67 and 44, corner 16 at seed 4, 90°
//! and e = 0.0167 taking 65 years instead of 33. A bound of 0.99 instead of
//! 0.98 changed none of the runs measured. The coupled loop, which
//! extrapolates with the same rule, see `coupling`, "Convergence".
//!
//! **The sub-steps' temperatures.** Until ticket M4-24 the step took `S`
//! at the twelve monthly means, which put a whole month into or out of
//! the ramp of the albedo at one temperature. On a planet whose months are
//! short against its seasons that made the step jump: on corner 16 of the
//! bounds tests (1,500 km, 8-hour days, a 90-day year, 2,500 W/m², no
//! ocean, 0.1 bar; 1,000 cells, seed 3) a mountain cell at 42° N and
//! 8,100 m warms by 5 K within a month of 7.5 days; its month 7 lay
//! 0.09 K below `T_f`, so that a shift of 0.09 K brought the whole month
//! into the ramp and added `Q₇ (α_ice − α_free) / (12 × 10 K)` ≈
//! 1.9 W m⁻² K⁻¹ to its feedback: its net balance `B δ − [S(T + δ) − S(T)]`
//! fell by 1.70 W/m² from δ = +0.1 to +1.1 K, so that from any positive
//! drift the monotone iteration crossed the whole interval. Three such
//! cells cycled with a period of three years (shifts of 1.3–1.6 K on
//! drifts of 0.0003 to 0.056 K, the next year undoing about 0.6 of them),
//! for 400 years, the damping halving their factors once and doubling them
//! back once a cycle; the model's own years settle in 207. At the
//! sub-steps' mean temperatures the same net balance rises with the shift
//! from −0.7 to +0.9 K, and the corner is periodic in 10 years at the
//! years' own state. The sub-steps' starts, at which each sub-step takes
//! its albedo, are not used: on a planet that forgets a shift within days
//! (obliquity 90°, e = 0.99, 2,500 W/m², 8 h, 0.1 bar; `C/B` = 5.6 days)
//! a land cell receives 58,173 W/m² in month 3 alone, and the month's first
//! sub-step starts at 273 K, at the edge of the ramp, and ends near
//! 9,700 K: its albedo at the start would weigh as a feedback of
//! 33 W m⁻² K⁻¹ on the step's uniform shift, which the cell does not keep,
//! and the step cycled for 100 years; at the sub-step's mean temperature,
//! about 5,000 K, it is clear of the ramp, and the planet is periodic in 8
//! years. The step holds the starts of the year's 48 sub-steps through the
//! year: 384 bytes a cell (250 MB on 650,000 cells).
//!
//! Measured (ticket M4-15, release): Earth periodic in 7 years on 10,000,
//! 40,000, 160,000 and 650,000 cells (10, 12, 8 and 11 with the correction
//! of ticket M4-02), on 10,000 and 40,000 cells within 10⁻⁴ K of its state
//! converged to 10⁻⁷ K (the correction's 6.9 × 10⁻⁴ and 1.05 × 10⁻³ K).
//! Planets with little heat transport and strong seasons, whose cells are
//! nearly independent and bistable so that ice spreads as a front of a
//! cell or so a year (8 h at 0.1 bar, `D` = `D⊕ / 91`, obliquity 45° to
//! 90°; 12 h at 0.3 bar and 60°): 13 to 30 years on 10,000 cells (107 to
//! 267 with the correction), 17 to 93 on 40,000 (53 to 988). Planets
//! close to an ice–albedo bifurcation, whose state creeps past the ghost
//! of the lost warm state and then collapses
//! (Earth at 1,282 W/m², seed 1, and at 1,296 W/m², 2,000 cells, seed 2;
//! 24 h at 0.5 atm with obliquity 90° at 1,370 and 1,375 W/m², seed 2):
//! 11 to 16 years (59 to 113). Root-finders of the year map, Anderson
//! acceleration and Newton–Krylov shooting, solve the same fixed point
//! without following the climate: Anderson acceleration converged at
//! 1,370 W/m² to an unstable periodic state 31.8 K from the climate's,
//! stalled near the ghost at 1,282 and 1,296 W/m², and did not converge in
//! 300 years for the thin, fast planets (ticket M4-15).
//!
//! Two limits remain (accepted with the owner in ticket M4-15):
//!
//! - Planets with little heat transport have several stable periodic
//!   states, whose cells along the ice edge, nearly independent and
//!   bistable, are frozen or open, and the step may stop at another one
//!   than the years one after another would reach: on 10,000 cells for 5
//!   of the 9 thin, fast planets of the measurement, each time with less
//!   ice (a stretch of sea along the edge, an embayment or an inland sea of
//!   8 to 81 cells' area open instead of frozen) and a global mean surface
//!   temperature 0.04 to 0.41 K higher, the step having stopped at the
//!   first balance where the years go on freezing cell after cell; each
//!   state stable under 100 years without the step. On 40,000 cells the
//!   same states in the four cases measured. With the sub-steps' mean
//!   temperatures (ticket M4-24) the same: of the 9 planets, the step's
//!   states lie within 4.4 × 10⁻³ K of those of the monthly means but at
//!   60°, seeds 2 and 3, where it stops at another state than theirs,
//!   again with less ice than the years' own (32.04 against 32.24 % and
//!   41.64 against 41.89 % of the area).
//! - Their ice fronts still advance a few cells a year: 93 years at 60° on
//!   40,000 cells (ticket M4-15; 37 since the zenith angle law of ticket
//!   M4-10, 34 since ticket M4-24). A finer grid may need more than
//!   [`MAX_YEARS`]; such a planet is returned unconverged with the
//!   temperatures of its last year and its change, which may be those of a
//!   climate in transition, and the Climate stage reports it as a warning
//!   (tickets M4-07, M4-16).
//!
//! The sea ice of ticket M4-11 added three, accepted with the owner there,
//! all from the cells that the step holds ("Cells held by the ice" above):
//! Earth's periodic state lay 6.2 × 10⁻⁴ K from its state run to 10⁻⁷ K on
//! 40,000 cells (9.8 × 10⁻⁵ K before); the thin, fast planets took longer
//! (on 10,000 cells 8 h at 0.1 bar and 45° 80 years and 90° 50, 24 h at
//! 0.5 atm and 90° 48 and 56 years at 1,370 and 1,375 W/m², corner 16 of
//! the bounds tests 44); and 8 h at 0.1 bar and 60° on 10,000 cells did not
//! settle within [`MAX_YEARS`]. The sea's ramp from its freezing point and
//! the winter inversion of ticket M4-28, with `A` and `D` fitted again,
//! changed these: Earth's energy balance periodic in 20 years on 40,000
//! cells, 9.1 × 10⁻⁴ K from its state (1.19 × 10⁻³ K on 10,000; the tests'
//! bound raised to 2 × 10⁻³ K); 24 h at 0.5 atm and 90° 32 and 31 years,
//! 12 h at 0.3 bar and 60° 57 instead of 38 (its bound raised from 40 to
//! 60; the sea's ice–albedo feedback acts over 1.8 K instead of 10 K, and
//! that planet's own years without the step take 91 instead of 62). The
//! step's operator with the year's mean shares of the transport changed
//! these years by at most 3 (the prototype of ticket M4-28) and is not
//! used. The extrapolation of ticket M4-29 (above) brings Earth within
//! 3 × 10⁻⁴ K of its state and the 12-hour and 24-hour planets within
//! their bounds of ticket M4-15 again; one limit remained (accepted with the
//! owner in tickets M4-29 and M4-31), which the partial years of ticket
//! M4-32 (above) take from the energy balance (those planets periodic in 20,
//! 17 and 16 years on 10,000 cells) and those of ticket M4-33 from the sea
//! surface (the 60° planet's own run below in 33 years); the coupled loop
//! keeps it:
//!
//! - The planets of 8-hour days and 0.1 bar take longer than before the sea
//!   ice: on 10,000 cells 65 years at 45°, 51 at 60° and 33 at 90° with the
//!   step's sea ice of ticket M4-31 (11, 18 and 15 in the prototype of
//!   ticket M4-15). From the warm start, which gives each sea below
//!   freezing the albedo of ice the year round, the ice edge retreats a cell
//!   every two to three years (at 45° from about 25° of latitude to about
//!   55°, the held seas falling from 4,066 to 1,134; at 60° and 90° the
//!   frozen equatorial band narrowing), as in the model's own years
//!   without the step (163, 107 and 73 years to the same held seas). A sea
//!   frozen over in winter forgets its start (its air, 1.02 × 10⁶ J m⁻² K⁻¹
//!   under 0.1 bar, forgets 57 % of it in each frozen sub-step), opens only
//!   when its open neighbours have warmed, and is held by the step; near
//!   the final edge the opening slows (a sea's winter minimum creeping from
//!   214 to 268 K over 30 years). Every variant of the prototype of ticket
//!   M4-31 that let the step move the held seas (freed with or without their
//!   feedback, a hold from 245 or 240 K instead of `T_f`) swung, cycled, or
//!   diverged on some planet or seed; a warm start with less ice changed
//!   which periodic state the planets reach (the 60° planet without most of
//!   its frozen equatorial band). The sea surface's own run of 8 h at
//!   0.1 bar and 60° on 10,000 cells, from its own warm start, took 93
//!   years (84 with the winds of the energy balance's partial years, 33
//!   with its own since ticket M4-33); the coupled loop of the Climate
//!   stage, which starts the sea surface from the same warm start under the
//!   circulation of the energy balance's state, settled in 61 years,
//!   unrelaxed (review of ticket M4-31), and with the sea surface's partial
//!   years in 59, relaxed from year 12 (62 and unrelaxed before; ticket
//!   M4-33): the winds of each year's temperatures still move its edge.
//!
//! # Earth calibration
//!
//! `A` and `D` for Earth are calibrated provisionally, until ticket M4-08
//! brings Earth's real topography, on the Earth-parameter world of seed 1
//! on 40,000 cells (the relief of the Crust stage, which the Climate stage
//! sees first) against the observed sea-level temperature as North &
//! Coakley fitted it (NCC81 Table 1, the symmetrised northern hemisphere):
//! annual mean `14.9 − 28.0 P₂(sin φ)` °C, rms error 2.0 K. `D⊕` makes the
//! `P₂` coefficient of the annual-mean sea-level temperature −28.0 K, as
//! NCC81 set their `D`; `A` makes the global annual mean of the surface
//! temperature 288.0 K. Solved by Newton steps with differences, then
//! rounded to 0.1 W/m² and 0.001 W m⁻² K⁻¹: with the `P₂` form of the
//! albedo, `A` = 202.7 W/m² and `D⊕` = 0.583 W m⁻² K⁻¹ gave −28.03 K and
//! 287.96 K (ticket M4-02). With the zenith angle law (ticket M4-10) the
//! same `A` and `D⊕` give 288.22 K and −27.68 K: under snow and ice the
//! brighter caps of the law do not count, while the mid-latitudes are
//! 0.003–0.004 darker. Fitted again in the same way, `A` = 202.8 W/m² and
//! `D⊕` = 0.579 W m⁻² K⁻¹ give a `P₂` coefficient of −27.97 K and a mean
//! surface temperature of 288.04 K (sea level 290.08 K), every 10° band
//! within 3.9 K of the fit, and a planetary albedo of 0.2998 (0.3006 with
//! the `P₂` form, 0.2990 with the law before the fit;
//! [`EnergyBalanceParams::EARTH_OLR_AT_FREEZING_W_M2`],
//! [`EnergyBalanceParams::EARTH_DIFFUSION_W_M2_K`]). A change of 1 W/m² in
//! `A` moved the mean by 0.95 K, of 0.01 in `D` the `P₂` coefficient by
//! 0.56 K. With the sea ice (ticket M4-11) the same `A` and `D⊕` give
//! 289.07 K and −26.36 K: the frozen caps swing through the seasons, their
//! summers warmer and freer of ice. Fitted again in the same way,
//! `A` = 204.0 W/m² and `D⊕` = 0.543 W m⁻² K⁻¹ give a `P₂` coefficient of
//! −28.01 K and a mean surface temperature of 288.01 K, every 10° band
//! within 3.1 K of the fit; a change of
//! 1 W/m² in `A` now moves the mean by 0.68 K, of 0.01 in `D` the `P₂`
//! coefficient by 0.42 K. With the sea's ramp from its freezing point and
//! the winter inversion (ticket M4-28) the same `A` and `D⊕` give
//! 286.36 K and −31.91 K: more sea under full ice (from −1.8 °C instead of
//! −10 °C) and colder winter caps (the prototype of ticket M4-28). Fitted
//! again in the same way, `A` = 202.8 W/m² and `D⊕` = 0.612 W m⁻² K⁻¹
//! give a `P₂` coefficient of −28.00 K and a mean surface temperature of
//! 288.01 K, every 10° band within 3.7 K of the fit; a change of 1 W/m² in `A`
//! moves the mean by 0.76 K, of 0.01 in `D` the `P₂` coefficient by
//! 0.43 K. The calibration holds the polar caps' annual mean near the
//! fit's (−13.1 °C at the pole), about 6 K warmer than at the drifting
//! stations of the central Arctic Ocean (−18.2 °C, "The winter
//! inversion" above): a change that only cools the winter cap is undone
//! by a larger `D`.
//!
//! These constants are the energy balance alone's, which in the Climate
//! stage only starts the coupled loop; since ticket M4-61 the coupled
//! state's energy balance has its own `A`, `D⊕`, albedos and `g`, tuned on
//! Earth's real relief against the observed climate in ticket M4-60
//! ([`super::sea_surface::SeaSurfaceParams::energy_balance`];
//! [`super::sea_surface`], "Calibration").
//!
//! # Limitations
//!
//! - `A + B (T − T₀)` is a fit to the present Earth (North & Coakley 1979,
//!   over the range of Earth's zonal and seasonal temperatures, about 240
//!   to 305 K). It knows no runaway greenhouse, no saturation of the
//!   emission and no thin or thick atmosphere of its own, so well outside
//!   that range the temperatures are qualitative: at 2,500 W/m² Earth
//!   reaches 340 to 419 K, and at obliquity 90° with e = 0.99, whose
//!   annual flux is `S / √(1 − e²)` = 7.1 S, 919 to 1,057 K (ticket M4-02,
//!   `extreme_planets_stay_finite_and_report_convergence`). Monthly means
//!   go further at combined corners: up to about 11,600 K in the month of
//!   periapsis with 2,500 W/m², e = 0.99, obliquity 90°, 8 h, 0.1 bar and
//!   no ocean, and down to about 95 K on cold corners (review of ticket
//!   M4-02); finite and positive, but the later stages must not assume a
//!   bound.
//! - The zenith angle law carries all of the rise of Earth's albedo
//!   towards the poles, the cloud cover of the storm tracks included,
//!   which follows the circulation rather than the height of the sun:
//!   there are no clouds of their own, so a planet of another obliquity or
//!   rotation keeps Earth's clouds as a function of the sun. The albedo of
//!   snow and ice does not depend on the zenith angle.
//! - Sea ice (ticket M4-11) has no thickness: the latent heat `L_ice` of
//!   the ramp is fixed, multi-year ice is no thicker, the ice conducts no
//!   heat from the sea below and does not move. So the sea melts out over
//!   most of the polar cap each summer (on the Earth-parameter world a
//!   patch of ice about 10° across survives September near the pole, where
//!   the real Arctic keeps its perennial ice), and the autumn of the frozen
//!   ocean poleward of 70° N stays 6–16 K warmer than at the drifting
//!   stations NP-7 and NP-8 (October −3.5 against about −17 °C, November
//!   −11 against about −27 °C) while it gives back the latent heat of the
//!   summer's melt (ticket M4-28, "Findings"). Its range of 33.0 K matches
//!   theirs, about 33 K, with the winter inversion's share `g`, a fitted
//!   parameter; the thermodynamic sea ice of Wagner & Eisenman (2015), with
//!   the same diffusion and no inversion, gives the pole about 20 K (their
//!   Fig. 2). The sea surface's two layers can carry that sea ice instead,
//!   whose thickness the winters build by conduction and the summers melt
//!   ([`super::sea_surface`], "The ice's thickness"; ticket M4-70), off in
//!   the Climate stage until ticket M4-72 (bounded by a cap, ticket M4-71).
//! - The winter inversion is that of the transport only: the surface has
//!   no layer of its own under the atmosphere, and NCC81's emission
//!   `A + B (T − T₀)`, a fit to the surface temperature, is emitted at the
//!   surface temperature under the inversion too. An ice sheet's surface
//!   inversion is a diagnostic of the surface below the column, which
//!   emits the law at that surface (ticket M4-69): the full `B` for the
//!   surface's share of the emission, which over the dry plateau's thin
//!   air is nearly all of it (Schmithüsen et al. 2015), but over a moister
//!   polar night less: the reanalysis's Arctic in January emits 9–20 W/m²
//!   more than the law at its own 2 m temperature (ticket M4-69).
//! - The ice sheets (ticket M4-62) are those of the climate alone: land is
//!   one by the snow of its warmest month, without the design's mass
//!   balance of snowfall and melt (氷床), a thickness or a height of its
//!   own, so an ice shelf whose summer the model melts is none, and the
//!   ice sheets of another climate come and go with its summers. Their
//!   inversion is a fixed `k` per metre of height up to 25 K, a linear
//!   stand-in for an inversion that the katabatic drainage of the slopes
//!   weakens and the plateau's calm strengthens.
//! - `D` does not depend on latitude, so the tropics are not as flat as
//!   the Hadley cells make them (NCC81 p. 97); the ocean's heat transport
//!   is part of `D` (the model with currents of ticket M4-05 carries it
//!   explicitly).
//! - The diffusion is stiff at the grid's scale (`D L` reaches
//!   10⁵ W m⁻² K⁻¹ per cell on 650,000 cells against `C/Δt + B` ≈ 18 for
//!   land), so the conjugate gradient method with the Jacobi
//!   preconditioner needed more iterations the finer the grid (78, 153,
//!   333 and 662 per solve on 10,000 to 650,000 cells; 277 s per model
//!   year on 650,000; ticket M4-02). The multigrid's iterations hardly
//!   depend on the grid: per model year 0.24 s on 10,000 cells, 0.96 s on
//!   40,000, 4.8 s on 160,000 and 23 s on 650,000 (release; ticket M4-09).
//!   Earth's periodic state took 3.1 minutes on 650,000 cells, 7 years and
//!   their balance steps (4.0 minutes and 11 years with the annual
//!   correction of ticket M4-02; ticket M4-15). These are the times before
//!   the sea ice: under ice a sub-step takes several Newton iterations
//!   (at most 5 on Earth's 10,000 cells, from a year's warm start), each
//!   solving a matrix of its own, and Earth takes 16 years instead of 7
//!   (40,000 cells); the Climate stage takes about 6 times as long as
//!   before (ticket M4-11; [`super`], "Cost"; follow-up M4-29). The winter
//!   inversion builds a matrix and its coarse levels in each Newton
//!   iteration of most sub-steps, and Earth takes 20 years instead of 16:
//!   the Climate stage 1.4 to 1.6 times as long again (ticket M4-28;
//!   [`super`], "Cost"). The extrapolation of ticket M4-29 brings Earth's
//!   years down to 13, and the month's hierarchy and the year before's
//!   prediction of ticket M4-30 ("Time stepping") the cost of a year under
//!   ice: Earth's energy balance of 10,000 cells in 1.88 Newton iterations
//!   a sub-step instead of 2.71, with 180 hierarchies instead of 1,950
//!   in its 15 years (the Climate stage 2.3 to 2.5 times as long as
//!   before the sea ice; [`super`], "Cost"). The partial years of ticket
//!   M4-32 ("The partial years") cost each about the frozen seas' share of
//!   a year; where the frozen seas are strongly coupled to the open sea
//!   around them, as Earth's polar seas, their changes fall slowly from one
//!   partial year to the next and most counted years run all
//!   [`PARTIAL_YEARS`]: Earth's energy balance on 40,000 cells 32.1 → 46.0 s
//!   in the same 13 years, on 10,000 7.7 → 8.9 s in 13 instead of 15; the
//!   8-hour planet at 0.1 bar and 60° 21.6 → 13.5 s; a snowball (Earth at
//!   1,282 W/m², 10,000 cells, 7,089 frozen seas) 2.2 → 12.4 s, 7 years
//!   instead of 5, its partial years each nearly a whole year (release,
//!   this machine). The sea surface's partial years of ticket M4-33 cost
//!   the coupled loop of the Climate stage as much: Earth's on 40,000 cells
//!   58.4 → 76.3 s in 15 years instead of 18, the snowball's 3.2 → 14.8 s
//!   in 7 instead of 5 ([`super`], "Cost"). The slow mode of ticket M4-34
//!   ("The slow mode") halves Earth's partial years: its energy balance on
//!   40,000 cells 46.0 → 37.6 s in the same 13 years (36 partial years
//!   instead of 72), the snowball's 12.5 → 6.7 s (13 instead of 34), and
//!   the Climate stage of both at about its time before the sea surface's
//!   partial years ([`super`], "Cost").
//!
//! Everything runs sequentially over the cells in index order; the one
//! transcendental function, the exponential of [`EnergyBalance::memory`],
//! is [`kuniumi_math::det::exp`]; there is no randomness.

use kuniumi_math::det;
use kuniumi_math::units::ZERO_CELSIUS_K;
use kuniumi_sphere::SphereGrid;
use kuniumi_world::PlanetParams;

use super::insolation::{MONTHS, monthly_insolation, monthly_zenith_cosine};
use crate::multigrid::{self, Multigrid};
use crate::operators::{Laplacian, SOLVER_MAX_ITERATIONS, Solve};
use crate::sparse::SparseMatrix;

/// Sub-steps of each month (module documentation, "Time stepping").
pub const SUBSTEPS_PER_MONTH: usize = 4;

/// The sub-steps of a year, whose starts the months record and whose mean
/// temperatures the balance step takes (module documentation, "The
/// periodic state"): 48.
pub(crate) const YEAR_SUBSTEPS: usize = MONTHS * SUBSTEPS_PER_MONTH;

/// The largest change (K) of a monthly-mean sea-level temperature from
/// one year to the next at which the state counts as periodic: 10⁻³ K.
pub const PERIODIC_TOLERANCE_K: f64 = 1e-3;

/// The most years [`EnergyBalance::periodic_state`] runs.
pub const MAX_YEARS: u32 = 100;

/// The most solves of the iteration with the ice–albedo feedback in
/// [`EnergyBalance::warm_start`].
pub const WARM_START_ITERATIONS: u32 = 200;

/// The relative residual at which the solve of a sub-step stops
/// ([`multigrid::conjugate_gradient`]): 10⁻¹⁰. The global energy budget of
/// a sub-step then closes to about 10⁻⁶ W/m² (at 10⁻⁸ to about
/// 10⁻⁴ W/m²; ticket M4-02).
pub const SOLVER_TOLERANCE: f64 = 1e-10;

/// The largest change (K) of the balance step's shift of any cell between
/// two of its iterations at which the step stops (module documentation,
/// "The periodic state"): 10⁻⁴ K, a tenth of [`PERIODIC_TOLERANCE_K`].
pub const BALANCE_TOLERANCE_K: f64 = 1e-4;

/// The most iterations of the balance step after a year: 200, as
/// [`WARM_START_ITERATIONS`].
pub const BALANCE_ITERATIONS: u32 = 200;

/// The most halvings of the balance step of a cell whose drift swings from
/// year to year (module documentation, "The periodic state"): 6, a shift
/// of at least 1/64.
pub const STEP_DAMPING_HALVINGS: u32 = 6;

/// The smallest cosine of two successive changes of the start of the year
/// at which they are extrapolated to their limit (module documentation,
/// "The extrapolation"; ticket M4-29): 0.99.
pub const EXTRAPOLATION_COSINE: f64 = 0.99;

/// The largest ratio of two successive changes of the start of the year
/// that is extrapolated (module documentation, "The extrapolation"): 0.9,
/// a factor `λ / (1 − λ)` of at most 9.
pub const EXTRAPOLATION_RATIO: f64 = 0.9;

/// The largest change of that ratio from one year to the next at which it
/// counts as steady (module documentation, "The extrapolation"): 0.05.
pub const EXTRAPOLATION_STEADINESS: f64 = 0.05;

/// The smallest cosine of two successive changes of the start of the year
/// at which a slow mode, whose ratio lies above [`EXTRAPOLATION_RATIO`], is
/// extrapolated (module documentation, "The extrapolation", "A slow mode";
/// ticket M4-57): 0.9999.
pub const SLOW_EXTRAPOLATION_COSINE: f64 = 0.9999;

/// The largest ratio of two successive changes of the start of the year
/// that a slow mode extrapolates (module documentation, "The
/// extrapolation", "A slow mode"; ticket M4-57): 0.98, a factor
/// `λ / (1 − λ)` of at most 49.
pub const SLOW_EXTRAPOLATION_RATIO: f64 = 0.98;

/// The largest change of a slow mode's ratio `λ` from one year to the next,
/// as a fraction of `1 − λ`, at which it counts as steady (module
/// documentation, "The extrapolation", "A slow mode"; ticket M4-57): 0.05,
/// so that the factor `λ / (1 − λ)` is known to within about 5 %.
pub const SLOW_EXTRAPOLATION_STEADINESS: f64 = 0.05;

/// The years after an extrapolation whose comparisons it waits out besides
/// the change of the year after it (module documentation, "The
/// extrapolation"): 2, so that the next comes at the earliest four years
/// later.
pub const EXTRAPOLATION_WAIT_YEARS: u32 = 2;

/// The smallest cosine of the final extrapolation, at the year whose change
/// first reaches the tolerance (module documentation, "The extrapolation"):
/// 0.9.
pub const FINAL_EXTRAPOLATION_COSINE: f64 = 0.9;

/// The years that settle at which the final extrapolation is tried (module
/// documentation, "The extrapolation"; ticket M4-32): 2, the first and,
/// where it was refused and the year's change is above
/// `tolerance × (1 − EXTRAPOLATION_RATIO) / EXTRAPOLATION_RATIO` (ticket
/// M4-34), the next.
pub const FINAL_EXTRAPOLATION_TRIES: u32 = 2;

/// The most partial years of the frozen seas after a year's balance step
/// (module documentation, "The partial years"; ticket M4-32): 10, the
/// owner's choice among the 3, 5 and 10 of the ticket's prototype.
pub const PARTIAL_YEARS: u32 = 10;

/// The smallest cosine of two successive changes of the frozen seas'
/// annual means that makes their partial years a slow mode (module
/// documentation, "The slow mode"; ticket M4-34): 0.999. Earth's
/// strongly coupled frozen seas reach 0.9995–0.9999; at 0.99 the edge of
/// thin, fast planets qualified at times, and the step along the mode took
/// one of their sea surfaces from 33 to 81 years.
pub const PARTIAL_YEARS_COSINE: f64 = 0.999;

/// The smallest ratio of two successive changes of the frozen seas' annual
/// means that makes their partial years a slow mode (module documentation,
/// "The slow mode"; ticket M4-34): 0.9. Earth's slow mode falls by
/// 0.94–0.99 a partial year, the frozen seas' own forgetting before it by
/// 0.1–0.4.
pub const PARTIAL_YEARS_RATIO: f64 = 0.9;

/// The local number of a cell that is not frozen ([`FrozenSeas`]).
const NOT_FROZEN: u32 = u32::MAX;

/// The relative residual of each solve of the balance step: 10⁻⁶, that of
/// the annual correction of ticket M4-02. The step only speeds up the
/// approach to the periodic state, whose fixed point does not depend on
/// it.
pub(crate) const BALANCE_SOLVER_TOLERANCE: f64 = 1e-6;

/// The most Newton iterations of a sub-step (module documentation, "Time
/// stepping"): 50. The iteration stops when no cell has changed the piece
/// of its enthalpy, at which point the step is solved exactly; for the
/// energy balance it does so after finitely many iterations (Brugnano &
/// Casulli 2008), a few in practice.
pub const ENTHALPY_ITERATIONS: u32 = 50;

/// The hierarchy of a month under ice or the winter inversion (module
/// documentation, "Time stepping"; ticket M4-30): made from the matrix of
/// the month's first Newton iteration whose matrix is not the open one,
/// with the pieces it was made for and whether its diffusion was
/// decoupled; it preconditions the month's later iterations and
/// sub-steps, each solving its own matrix, which is the hierarchy's own
/// where its pieces are the same and neither is decoupled
/// ([`EnergyBalance::substep_from`]).
#[derive(Clone, Debug)]
pub(crate) struct IcedHierarchy {
    pieces: Vec<Piece>,
    decoupled: bool,
    multigrid: Multigrid,
}

/// The piece of the enthalpy of an ocean cell that holds a temperature
/// (module documentation, "Sea ice"): each has its own heat capacity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Piece {
    /// Below `T_fz`: full ice, the column of air over it (`C_air`).
    Frozen,
    /// From `T_fz` to below `T_m`: the ramp, where ice spreads over the cell
    /// (`C_ice`).
    Ramp,
    /// From `T_m` on: open water (`C_ocean`); every land cell (its own
    /// heat capacity).
    Open,
}

/// The parameters of the energy balance, SI (module documentation, "The
/// model", for the sources). [`EnergyBalanceParams::earth`] gives Earth's,
/// [`EnergyBalanceParams::for_planet`] those of any planet in the v1
/// range.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EnergyBalanceParams {
    /// `A`, the outgoing longwave radiation at `T₀` = 273.15 K (W/m²):
    /// the greenhouse strength, smaller for a stronger greenhouse; Earth
    /// [`EARTH_OLR_AT_FREEZING_W_M2`](Self::EARTH_OLR_AT_FREEZING_W_M2).
    pub olr_at_freezing_w_m2: f64,
    /// `B`, the increase of the outgoing longwave radiation with the
    /// sea-level temperature (W m⁻² K⁻¹); 2.09.
    pub olr_slope_w_m2_k: f64,
    /// `D`, the diffusion coefficient on the unit sphere (W m⁻² K⁻¹);
    /// Earth [`EARTH_DIFFUSION_W_M2_K`](Self::EARTH_DIFFUSION_W_M2_K).
    pub diffusion_w_m2_k: f64,
    /// The heat capacity of land, the column of air `p c_p / g`
    /// (J m⁻² K⁻¹); Earth 1.037 × 10⁷.
    pub land_heat_capacity_j_m2_k: f64,
    /// The heat capacity of the ocean, the column of air and a mixed layer
    /// of 75 m (J m⁻² K⁻¹); Earth 3.171 × 10⁸.
    pub ocean_heat_capacity_j_m2_k: f64,
    /// `α_ocean`, the ice-free albedo of the ocean where the mean cosine of
    /// the zenith angle is `μ_r`; 0.263.
    pub ocean_albedo: f64,
    /// `α_land`, the snow-free albedo of land where the mean cosine of the
    /// zenith angle is `μ_r`; 0.363.
    pub land_albedo: f64,
    /// `b`, the rise of the ice-free albedo as the mean cosine of the zenith
    /// angle falls (per unit of the cosine); 0.338.
    pub albedo_zenith_slope: f64,
    /// `μ_r`, the mean cosine of the zenith angle at which the ice-free
    /// albedo is `α_ocean` or `α_land`; 0.644.
    pub reference_zenith_cosine: f64,
    /// `α_ice`, the albedo under snow and ice; 0.6.
    pub ice_albedo: f64,
    /// `T_m`, the surface temperature (K) above which there is no snow or
    /// ice; 273.15 K.
    pub melting_temperature_k: f64,
    /// `T_f`, the surface temperature (K) below which snow covers the
    /// whole of a land cell; 263.15 K. Below `melting_temperature_k`.
    pub frozen_temperature_k: f64,
    /// `T_fz`, the freezing point of sea water (K), below which ice covers
    /// the whole of an ocean cell (module documentation, "Sea ice");
    /// [`SEA_WATER_FREEZING_TEMPERATURE_K`](Self::SEA_WATER_FREEZING_TEMPERATURE_K).
    /// Below `melting_temperature_k`.
    pub sea_water_freezing_temperature_k: f64,
    /// `Γ`, the decrease of temperature with height on land (K/m);
    /// 6.5 × 10⁻³ K/m.
    pub lapse_rate_k_m: f64,
    /// `L_ice`, the latent heat of the sea ice that covers an ocean cell
    /// across the ramp from `T_m` to `T_fz` (J/m², not negative);
    /// [`SEA_ICE_LATENT_HEAT_J_M2`](Self::SEA_ICE_LATENT_HEAT_J_M2) (module
    /// documentation, "Sea ice").
    pub sea_ice_latent_heat_j_m2: f64,
    /// `g`, the share of the atmosphere's eddy heat transport that a
    /// surface under snow or ice in the dark takes, in `(0, 1]` (1 leaves
    /// the transport whole);
    /// [`INVERSION_TRANSPORT_FACTOR`](Self::INVERSION_TRANSPORT_FACTOR)
    /// (module documentation, "The winter inversion").
    pub inversion_transport_factor: f64,
    /// `α_sheet`, the albedo under snow of an ice sheet, land under snow
    /// the whole year (module documentation, "Ice sheets"); `α_ice` for the
    /// energy balance alone, which has none, and
    /// [`SeaSurfaceParams::EARTH_ICE_SHEET_ALBEDO`](super::sea_surface::SeaSurfaceParams::EARTH_ICE_SHEET_ALBEDO)
    /// for the coupled state's.
    pub ice_sheet_albedo: f64,
    /// `k`, the strength of an ice sheet's surface inversion in the dark
    /// per metre of its height above the sea (K/m, not negative; module
    /// documentation, "Ice sheets"): 0 for the energy balance alone and
    /// [`SeaSurfaceParams::EARTH_ICE_SHEET_INVERSION_K_M`](super::sea_surface::SeaSurfaceParams::EARTH_ICE_SHEET_INVERSION_K_M)
    /// for the coupled state's.
    pub ice_sheet_inversion_k_m: f64,
}

impl EnergyBalanceParams {
    /// Earth's `A` (W/m²): 202.8, calibrated with the sea's ramp from its
    /// freezing point and the winter inversion (module documentation,
    /// "Earth calibration"; ticket M4-28; 204.0 with the sea ice of ticket
    /// M4-11 before them, 202.8 with the zenith angle law before that,
    /// 202.7 with the `P₂` form). North & Coakley (1979) fitted
    /// 203.3 W/m².
    pub const EARTH_OLR_AT_FREEZING_W_M2: f64 = 202.8;

    /// Earth's `D` (W m⁻² K⁻¹): 0.612, calibrated with the sea's ramp from
    /// its freezing point and the winter inversion (module documentation,
    /// "Earth calibration"; ticket M4-28; 0.543 with the sea ice of ticket
    /// M4-11 before them, 0.579 with the zenith angle law before that,
    /// 0.583 with the `P₂` form). Williams & Kasting (1997) used 0.58,
    /// NCC81 0.649.
    pub const EARTH_DIFFUSION_W_M2_K: f64 = 0.612;

    /// `B` (W m⁻² K⁻¹): North & Coakley (1979), NCC81 p. 93.
    pub const OLR_SLOPE_W_M2_K: f64 = 2.09;

    /// The specific heat of air at constant pressure (J kg⁻¹ K⁻¹): 1004,
    /// dry air.
    pub const AIR_SPECIFIC_HEAT_J_KG_K: f64 = 1004.0;

    /// The density of sea water (kg/m³): 1025.
    pub const SEAWATER_DENSITY_KG_M3: f64 = 1025.0;

    /// The specific heat of sea water (J kg⁻¹ K⁻¹): 3990.
    pub const SEAWATER_SPECIFIC_HEAT_J_KG_K: f64 = 3990.0;

    /// The depth of the ocean's mixed layer (m): 75 (NCC81 p. 101).
    pub const MIXED_LAYER_DEPTH_M: f64 = 75.0;

    /// `α_ocean` (module documentation, "Albedo").
    pub const OCEAN_ALBEDO: f64 = 0.263;

    /// `α_land` (module documentation, "Albedo").
    pub const LAND_ALBEDO: f64 = 0.363;

    /// `b`: 0.338, fitted to North & Coakley's albedo on Earth's
    /// obliquity (module documentation, "The zenith angle law").
    pub const ALBEDO_ZENITH_SLOPE: f64 = 0.338;

    /// `μ_r`: 0.644 (a zenith angle of 49.9°), fitted with `b` (module
    /// documentation, "The zenith angle law").
    pub const REFERENCE_ZENITH_COSINE: f64 = 0.644;

    /// `α_ice` (module documentation, "Albedo").
    pub const ICE_ALBEDO: f64 = 0.6;

    /// `T_m` (K): 0 °C, the seasonal snow line of NCC81.
    pub const MELTING_TEMPERATURE_K: f64 = ZERO_CELSIUS_K;

    /// `T_f` (K): −10 °C, the edge of permanent ice of NCC81.
    pub const FROZEN_TEMPERATURE_K: f64 = ZERO_CELSIUS_K - 10.0;

    /// `T_fz` (K): −1.8 °C, the freezing point of sea water, that of the
    /// water under the ice of the model with currents
    /// ([`super::sea_surface::SeaSurfaceParams::FREEZING_TEMPERATURE_K`],
    /// ticket M4-05, after Fofonoff & Millard 1983): the sea freezes over
    /// once its water reaches its freezing point (Wagner & Eisenman 2015;
    /// module documentation, "Sea ice").
    pub const SEA_WATER_FREEZING_TEMPERATURE_K: f64 = ZERO_CELSIUS_K - 1.8;

    /// `g`: 0.5, fitted on the Earth-parameter world so that its frozen
    /// polar ocean swings through the seasons about as much as at the
    /// drifting stations of the central Arctic Ocean (ticket M4-28); no
    /// published value (module documentation, "The winter inversion").
    pub const INVERSION_TRANSPORT_FACTOR: f64 = 0.5;

    /// `Γ` (K/m): 6.5 K/km.
    pub const LAPSE_RATE_K_M: f64 = 6.5e-3;

    /// `ΔT_max` (K): 25 K, the largest surface inversion of an ice sheet
    /// (module documentation, "Ice sheets"; ticket M4-62, the owner's choice
    /// in its review): the winter inversion over the Antarctic plateau
    /// averages above 25 K in the interior (W. M. Connolley 1996, "The
    /// Antarctic temperature inversion", Int. J. Climatol. 16, 1333–1342)
    /// and generally exceeds 20 K (J. Phillpot & J. W. Zillman 1970, "The
    /// surface temperature inversion over the Antarctic continent", J.
    /// Geophys. Res. 75, 4161–4169). It bounds `k z` on the high mountains
    /// of cold planets, where it would leave a surface of a few kelvins;
    /// on Earth's relief of 40,000 cells, with `k` = 6.5 K/km (ticket
    /// M4-69), the inversion reaches it on the highest cells of the
    /// Antarctic plateau and `k z` exceeds it on the Karakoram (ticket
    /// M4-62: with 4.5 K/km the largest inversion was about 18 K and the
    /// largest `k z` of an ice sheet 24.5 K, under it).
    pub const ICE_SHEET_INVERSION_MAX_K: f64 = 25.0;

    /// The sea-level temperature (K) of an ice sheet's column from which
    /// its whole surface inversion lowers its emission, `A + B (T − I − T₀)`
    /// (module documentation, "Ice sheets"; ticket M4-69): 240 K, the lower
    /// end of the temperatures over which North & Coakley (1979) fitted the
    /// linear law, about 240 to 305 K (module documentation,
    /// "Limitations"). Below it the share of `B I` falls linearly to none at
    /// [`ICE_SHEET_EMISSION_NONE_K`](Self::ICE_SHEET_EMISSION_NONE_K) (the
    /// owner's choice in ticket M4-69): on the coldest corners of the
    /// bounds tests, a planet that is one ice sheet with columns of
    /// 186–195 K, the law emits only 27–45 W/m², less than the 52 W/m² of
    /// the inversion's cap, nearly as much as the sunlight absorbed, and the
    /// whole cut made the surface's emission fall as the column warmed, so
    /// that their coupled loops did not settle within 100 years.
    pub const ICE_SHEET_EMISSION_FULL_K: f64 = 240.0;

    /// The sea-level temperature (K) of an ice sheet's column at and below
    /// which its surface inversion leaves its emission the column's law
    /// (ticket M4-69): 230 K, 10 K below
    /// [`ICE_SHEET_EMISSION_FULL_K`](Self::ICE_SHEET_EMISSION_FULL_K), a ramp
    /// as wide as the land's snow ramp, so that the emission stays
    /// continuous in the temperature (inside it the emission can still fall
    /// as the column warms where the inversion exceeds 10 K: module
    /// documentation, "Ice sheets").
    pub const ICE_SHEET_EMISSION_NONE_K: f64 = 230.0;

    /// The share of an ice sheet's surface inversion that lowers the
    /// emission of a column of sea-level temperature `T` (K; ticket M4-69):
    /// 1 from [`ICE_SHEET_EMISSION_FULL_K`](Self::ICE_SHEET_EMISSION_FULL_K),
    /// 0 at and below
    /// [`ICE_SHEET_EMISSION_NONE_K`](Self::ICE_SHEET_EMISSION_NONE_K),
    /// linear between: within the fitted range of the linear law.
    pub fn ice_sheet_emission_share(sea_level_k: f64) -> f64 {
        let (none, full) = (
            Self::ICE_SHEET_EMISSION_NONE_K,
            Self::ICE_SHEET_EMISSION_FULL_K,
        );
        ((sea_level_k - none) / (full - none)).clamp(0.0, 1.0)
    }

    /// `L_ice` (J/m²): 3.79 × 10⁸, the latent heat of 1.24 m of sea ice,
    /// which over the ramp of 10 K of ticket M4-11 gave Earth's ocean the
    /// heat capacity `C_air + L_ice / 10 K` = 4.83 × 10⁷ J m⁻² K⁻¹, the
    /// `C_i = 9.2 C_l` of North, Mengel & Short (1983), with `C_l` =
    /// 5.25 × 10⁶ J m⁻² K⁻¹ (as Williams & Kasting 1997 report them); over
    /// the sea's ramp from `T_fz` (ticket M4-28) `C_air + L_ice / 1.8 K` =
    /// 2.21 × 10⁸ (module documentation, "Sea ice").
    pub const SEA_ICE_LATENT_HEAT_J_M2: f64 = 3.79e8;

    /// Earth's parameters: [`for_planet`](Self::for_planet) of
    /// [`PlanetParams::earth`].
    pub fn earth() -> Self {
        Self::for_planet(&PlanetParams::earth())
    }

    /// The parameters of the planet `params` (valid,
    /// [`PlanetParams::validate`]): Earth's, with the heat capacity of the
    /// column of air `p c_p / g` from its surface pressure and gravity, and
    /// `D = D⊕ (p / p⊕) (P / P⊕)²` from its surface pressure and rotation
    /// period (`Ω⊕ / Ω = P / P⊕`; module documentation, "Diffusion"). For
    /// Earth the ratios are exactly 1. Its ice sheets take the albedo of
    /// snow and ice and no inversion (`α_sheet = α_ice`, `k = 0`; module
    /// documentation, "Ice sheets"), as the energy balance alone has none.
    pub fn for_planet(params: &PlanetParams) -> Self {
        Self::for_planet_with(
            params,
            Self::EARTH_OLR_AT_FREEZING_W_M2,
            Self::EARTH_DIFFUSION_W_M2_K,
        )
    }

    /// [`for_planet`](Self::for_planet) with Earth's `A` and `D⊕` given:
    /// those of the energy balance with ocean currents
    /// ([`super::sea_surface::SeaSurfaceParams::energy_balance`], ticket
    /// M4-05), the same expressions otherwise.
    pub(crate) fn for_planet_with(
        params: &PlanetParams,
        earth_olr_at_freezing_w_m2: f64,
        earth_diffusion_w_m2_k: f64,
    ) -> Self {
        let earth = PlanetParams::earth();
        let air_j_m2_k = params.surface_pressure_pa * Self::AIR_SPECIFIC_HEAT_J_KG_K
            / params.surface_gravity_m_s2;
        let mixed_layer_j_m2_k = Self::SEAWATER_DENSITY_KG_M3
            * Self::SEAWATER_SPECIFIC_HEAT_J_KG_K
            * Self::MIXED_LAYER_DEPTH_M;
        let pressure = params.surface_pressure_pa / earth.surface_pressure_pa;
        let spin = params.rotation_period_s / earth.rotation_period_s;
        Self {
            olr_at_freezing_w_m2: earth_olr_at_freezing_w_m2,
            olr_slope_w_m2_k: Self::OLR_SLOPE_W_M2_K,
            diffusion_w_m2_k: earth_diffusion_w_m2_k * pressure * (spin * spin),
            land_heat_capacity_j_m2_k: air_j_m2_k,
            ocean_heat_capacity_j_m2_k: air_j_m2_k + mixed_layer_j_m2_k,
            ocean_albedo: Self::OCEAN_ALBEDO,
            land_albedo: Self::LAND_ALBEDO,
            albedo_zenith_slope: Self::ALBEDO_ZENITH_SLOPE,
            reference_zenith_cosine: Self::REFERENCE_ZENITH_COSINE,
            ice_albedo: Self::ICE_ALBEDO,
            melting_temperature_k: Self::MELTING_TEMPERATURE_K,
            frozen_temperature_k: Self::FROZEN_TEMPERATURE_K,
            lapse_rate_k_m: Self::LAPSE_RATE_K_M,
            sea_ice_latent_heat_j_m2: Self::SEA_ICE_LATENT_HEAT_J_M2,
            sea_water_freezing_temperature_k: Self::SEA_WATER_FREEZING_TEMPERATURE_K,
            inversion_transport_factor: Self::INVERSION_TRANSPORT_FACTOR,
            ice_sheet_albedo: Self::ICE_ALBEDO,
            ice_sheet_inversion_k_m: 0.0,
        }
    }

    /// `C_ice`, the heat capacity of an ocean cell in the ramp of the ice
    /// (J m⁻² K⁻¹): `C_air + L_ice / (T_m − T_fz)`, the column of air and
    /// the latent heat of the ice spread over the ramp; Earth 2.21 × 10⁸
    /// (module documentation, "Sea ice").
    pub fn sea_ice_heat_capacity_j_m2_k(&self) -> f64 {
        self.land_heat_capacity_j_m2_k
            + self.sea_ice_latent_heat_j_m2
                / (self.melting_temperature_k - self.sea_water_freezing_temperature_k)
    }

    /// Whether the parameters are in range (ticket M4-60, for the Earth
    /// calibration's overrides): `A`, `Γ`'s and the temperatures finite;
    /// `B`, the heat capacities positive; `D`, `Γ`, `L_ice` and the ice
    /// sheet's inversion `k` (ticket M4-62) not negative; every albedo, the
    /// ice-free ones at any mean cosine of the zenith angle in `[0, 1]`
    /// (`α + b (μ_r − μ̄)`), within `[0, 1]`, with `μ_r` too, and the ice
    /// sheet's; `T_f` and `T_fz` below `T_m`; `g` in `(0, 1]`; and the
    /// ramp's heat capacity at most the open ocean's, as
    /// [`EnergyBalance::new`] needs. Every comparison is written so that NaN
    /// fails.
    pub(crate) fn is_valid(&self) -> bool {
        let finite = |x: f64| x.is_finite();
        let positive = |x: f64| x > 0.0 && x.is_finite();
        let non_negative = |x: f64| x >= 0.0 && x.is_finite();
        let unit = |x: f64| (0.0..=1.0).contains(&x);
        let free = |base: f64| {
            let b = self.albedo_zenith_slope;
            let mu = self.reference_zenith_cosine;
            unit(base + b * mu) && unit(base + b * (mu - 1.0))
        };
        let melting = self.melting_temperature_k;
        finite(self.olr_at_freezing_w_m2)
            && positive(self.olr_slope_w_m2_k)
            && non_negative(self.diffusion_w_m2_k)
            && positive(self.land_heat_capacity_j_m2_k)
            && positive(self.ocean_heat_capacity_j_m2_k)
            && finite(self.albedo_zenith_slope)
            && unit(self.reference_zenith_cosine)
            && unit(self.ocean_albedo)
            && unit(self.land_albedo)
            && free(self.ocean_albedo)
            && free(self.land_albedo)
            && unit(self.ice_albedo)
            && unit(self.ice_sheet_albedo)
            && non_negative(self.ice_sheet_inversion_k_m)
            && finite(melting)
            && finite(self.frozen_temperature_k)
            && self.frozen_temperature_k < melting
            && finite(self.sea_water_freezing_temperature_k)
            && self.sea_water_freezing_temperature_k < melting
            && non_negative(self.lapse_rate_k_m)
            && non_negative(self.sea_ice_latent_heat_j_m2)
            && self.inversion_transport_factor > 0.0
            && self.inversion_transport_factor <= 1.0
            && self.sea_ice_heat_capacity_j_m2_k() <= self.ocean_heat_capacity_j_m2_k
    }

    /// The piece of the enthalpy of an ocean cell that holds the
    /// temperature `T` (K): open water from `T_m` on, the ramp from `T_fz`,
    /// full ice below.
    pub(crate) fn ocean_piece(&self, temperature_k: f64) -> Piece {
        if temperature_k >= self.melting_temperature_k {
            Piece::Open
        } else if temperature_k >= self.sea_water_freezing_temperature_k {
            Piece::Ramp
        } else {
            Piece::Frozen
        }
    }

    /// The heat capacity of an ocean cell in the piece `piece`
    /// (J m⁻² K⁻¹): `C_ocean`, `C_ice` or `C_air`.
    pub(crate) fn piece_heat_capacity_j_m2_k(&self, piece: Piece) -> f64 {
        match piece {
            Piece::Open => self.ocean_heat_capacity_j_m2_k,
            Piece::Ramp => self.sea_ice_heat_capacity_j_m2_k(),
            Piece::Frozen => self.land_heat_capacity_j_m2_k,
        }
    }

    /// The heat capacity `dH/dT` of an ocean cell at the temperature `T`
    /// (K), in J m⁻² K⁻¹: `C_ocean` from `T_m` on, `C_ice` from `T_fz`,
    /// `C_air` below (module documentation, "Sea ice").
    pub fn ocean_heat_capacity_at_j_m2_k(&self, temperature_k: f64) -> f64 {
        self.piece_heat_capacity_j_m2_k(self.ocean_piece(temperature_k))
    }

    /// The enthalpy `H(T)` of an ocean cell at the temperature `T` (K), in
    /// J/m², 0 at `T_m`: continuous and piecewise linear, with the slopes
    /// of [`ocean_heat_capacity_at_j_m2_k`](Self::ocean_heat_capacity_at_j_m2_k)
    /// (module documentation, "Sea ice").
    pub fn ocean_enthalpy_j_m2(&self, temperature_k: f64) -> f64 {
        let (melting, frozen) = (
            self.melting_temperature_k,
            self.sea_water_freezing_temperature_k,
        );
        match self.ocean_piece(temperature_k) {
            Piece::Open => self.ocean_heat_capacity_j_m2_k * (temperature_k - melting),
            Piece::Ramp => -(self.sea_ice_heat_capacity_j_m2_k() * (melting - temperature_k)),
            Piece::Frozen => {
                -(self.sea_ice_heat_capacity_j_m2_k() * (melting - frozen))
                    - self.land_heat_capacity_j_m2_k * (frozen - temperature_k)
            }
        }
    }

    /// The fraction of an ocean (`ocean`) or land cell under ice or snow at
    /// the surface temperature `T_s` (K): 0 at and above `T_m`, 1 at and
    /// below the end of its ramp, `T_fz` for the sea and `T_f` for land,
    /// `(T_m − T_s) / (T_m − T_fz)` or `(T_m − T_s) / (T_m − T_f)` between
    /// (module documentation, "Albedo" and "Sea ice").
    pub fn ice_fraction(&self, ocean: bool, surface_temperature_k: f64) -> f64 {
        let melting = self.melting_temperature_k;
        let frozen = if ocean {
            self.sea_water_freezing_temperature_k
        } else {
            self.frozen_temperature_k
        };
        if surface_temperature_k >= melting {
            0.0
        } else if surface_temperature_k <= frozen {
            1.0
        } else {
            (melting - surface_temperature_k) / (melting - frozen)
        }
    }

    /// The ice-free albedo of an ocean or land cell whose sunlight falls at
    /// the insolation-weighted mean cosine of the zenith angle `μ̄`
    /// (`zenith_cosine`, in `[0, 1]`): `α_type + b (μ_r − μ̄)`.
    pub fn free_albedo(&self, ocean: bool, zenith_cosine: f64) -> f64 {
        let base = if ocean {
            self.ocean_albedo
        } else {
            self.land_albedo
        };
        base + self.albedo_zenith_slope * (self.reference_zenith_cosine - zenith_cosine)
    }

    /// The albedo of an ocean or land cell at the mean cosine of the zenith
    /// angle `zenith_cosine` and the surface temperature `T_s` (K):
    /// `(1 − f) α_free + f α_ice` with `f` the
    /// [`ice_fraction`](Self::ice_fraction), exactly `α_free` without ice
    /// and `α_ice` under full cover.
    pub fn albedo(&self, ocean: bool, zenith_cosine: f64, surface_temperature_k: f64) -> f64 {
        let f = self.ice_fraction(ocean, surface_temperature_k);
        (1.0 - f) * self.free_albedo(ocean, zenith_cosine) + f * self.ice_albedo
    }

    /// The share of an ice sheet of a cell whose warmest monthly-mean
    /// surface temperature of the year is `T_w` (K; module documentation,
    /// "Ice sheets"; ticket M4-62): none at sea; on land the snow cover
    /// [`ice_fraction`](Self::ice_fraction) of `T_w`, 1 where even the
    /// warmest month stays at or below `T_f`, 0 where it reaches `T_m`.
    pub fn ice_sheet_share(&self, ocean: bool, warmest_surface_k: f64) -> f64 {
        if ocean {
            0.0
        } else {
            self.ice_fraction(false, warmest_surface_k)
        }
    }

    /// The albedo under full snow or ice of a cell with the share `s` of an
    /// ice sheet (module documentation, "Ice sheets"):
    /// `α_ice + s (α_sheet − α_ice)`, exactly `α_ice` where `s` is 0 or the
    /// two albedos are the same.
    pub fn snow_albedo(&self, ice_sheet_share: f64) -> f64 {
        self.ice_albedo + ice_sheet_share * (self.ice_sheet_albedo - self.ice_albedo)
    }

    /// [`albedo`](Self::albedo) of a cell with the share `s` of an ice
    /// sheet: `(1 − f) α_free + f` [`snow_albedo`](Self::snow_albedo), the
    /// same bit for bit where `s` is 0.
    pub fn albedo_with_ice_sheet(
        &self,
        ocean: bool,
        zenith_cosine: f64,
        surface_temperature_k: f64,
        ice_sheet_share: f64,
    ) -> f64 {
        let f = self.ice_fraction(ocean, surface_temperature_k);
        (1.0 - f) * self.free_albedo(ocean, zenith_cosine) + f * self.snow_albedo(ice_sheet_share)
    }

    /// The share `g_i` of the atmosphere's eddy heat transport that a cell
    /// takes (module documentation, "The winter inversion"):
    /// `1 − (1 − g) f w`, with `f` its cover of snow or ice (`cover`, in
    /// `[0, 1]`) and `w = clamp(1 − S / E, 0, 1)` the share of its
    /// emission `E` (`emitted_w_m2`) that its absorbed sunlight `S`
    /// (`absorbed_w_m2`) does not supply, 0 where `E ≤ 0`. Exactly 1
    /// without snow or ice, or where the sun supplies the whole emission;
    /// `g` under full cover in the dark.
    pub fn inversion_factor(&self, cover: f64, absorbed_w_m2: f64, emitted_w_m2: f64) -> f64 {
        let dark = Self::dark_share(absorbed_w_m2, emitted_w_m2);
        1.0 - (1.0 - self.inversion_transport_factor) * cover * dark
    }

    /// `w = clamp(1 − S / E, 0, 1)`, the share of the emission `E`
    /// (`emitted_w_m2`) that the absorbed sunlight `S` (`absorbed_w_m2`)
    /// does not supply, 0 where `E ≤ 0` (module documentation, "The winter
    /// inversion").
    fn dark_share(absorbed_w_m2: f64, emitted_w_m2: f64) -> f64 {
        if emitted_w_m2 > 0.0 {
            (1.0 - absorbed_w_m2 / emitted_w_m2).clamp(0.0, 1.0)
        } else {
            0.0
        }
    }

    /// The surface inversion of an ice sheet (K; module documentation,
    /// "Ice sheets"; ticket M4-62): `min(k z, ΔT_max) s f w`, with `z` the
    /// height of land above the sea (`height_m`), `ΔT_max`
    /// [`ICE_SHEET_INVERSION_MAX_K`](Self::ICE_SHEET_INVERSION_MAX_K), `s`
    /// the cell's share of an ice sheet, `f` its snow cover (`cover`) and
    /// `w` the dark share of its emission (`absorbed_w_m2` and
    /// `emitted_w_m2`, as [`inversion_factor`](Self::inversion_factor)); 0
    /// where any is 0.
    pub fn ice_sheet_inversion_k(
        &self,
        height_m: f64,
        ice_sheet_share: f64,
        cover: f64,
        absorbed_w_m2: f64,
        emitted_w_m2: f64,
    ) -> f64 {
        let dark = Self::dark_share(absorbed_w_m2, emitted_w_m2);
        let strength = self.ice_sheet_inversion_k_m * height_m;
        let strength = if strength > Self::ICE_SHEET_INVERSION_MAX_K {
            Self::ICE_SHEET_INVERSION_MAX_K
        } else {
            strength
        };
        strength * ice_sheet_share * cover * dark
    }
}

/// The global energy budget of one sub-step ([`EnergyBalance::substep`]),
/// each term the mean over the sphere (W/m²). The diffusion moves heat
/// without creating it, so `storage = absorbed − emitted` up to the
/// solver's tolerance where the step `settled`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Budget {
    /// Sunlight absorbed, `Q (1 − α)` with the albedo of the step.
    pub absorbed_w_m2: f64,
    /// Longwave radiation emitted at the end of the step,
    /// `A + B (T' − I − T₀)`, `I` an ice sheet's surface inversion at the
    /// start of the step times its share within the law's range (module
    /// documentation, "Ice sheets"; 0 without one).
    pub emitted_w_m2: f64,
    /// Heat stored, `(H(T') − H(T)) / Δt`: `C (T' − T) / Δt` on land and
    /// in open water, the latent heat of the sea ice included (module
    /// documentation, "Sea ice").
    pub storage_w_m2: f64,
    /// What the last solve did.
    pub solve: Solve,
    /// The Newton iterations of the step, one solve each (module
    /// documentation, "Time stepping"): 1 where no cell left the piece of
    /// its enthalpy, as on a planet without sea ice.
    pub iterations: u32,
    /// Whether the last iteration left every cell in the piece it was
    /// solved in, so that the step is exact; otherwise it stopped after
    /// [`ENTHALPY_ITERATIONS`].
    pub settled: bool,
}

/// The periodic state of the energy balance
/// ([`EnergyBalance::periodic_state`]).
#[derive(Clone, Debug, PartialEq)]
pub struct Temperature {
    /// Monthly-mean sea-level temperature (K), months 1 to 12, cells in
    /// index order.
    pub sea_level_k: [Vec<f64>; MONTHS],
    /// Monthly-mean surface temperature (K): the sea-level temperature
    /// less `Γ` times the height of land above sea level, and on the ice
    /// sheets of the coupled state and of the sea surface alone less their
    /// surface inversion in the dark
    /// ([`EnergyBalance::month_surface_temperature_k`]; ticket M4-62).
    pub surface_k: [Vec<f64>; MONTHS],
    /// The years run, the last one being the year returned; or, where a run
    /// settled, extrapolated by the final extrapolation and did not settle
    /// again within its years, the year that settled (module documentation,
    /// "The extrapolation").
    pub years: u32,
    /// The largest change (K) of a monthly-mean sea-level temperature from
    /// the year before the last.
    pub change_k: f64,
    /// Whether `change_k` reached [`PERIODIC_TOLERANCE_K`] within
    /// [`MAX_YEARS`]. If not, the temperatures are those of the last year
    /// run, possibly of a climate in transition, which the caller should
    /// report.
    pub converged: bool,
}

/// The energy balance of a planet's surface on a grid: the parameters and
/// what they give each cell, computed once.
#[derive(Clone, Debug)]
pub struct EnergyBalance {
    params: EnergyBalanceParams,
    laplacian: Laplacian,
    areas_sr: Vec<f64>,
    /// `C_i` (J m⁻² K⁻¹).
    heat_capacity_j_m2_k: Vec<f64>,
    ocean: Vec<bool>,
    /// The ice-free albedo of each cell in each month, `α_free` at the
    /// month's mean cosine of the zenith angle.
    free_albedo: [Vec<f64>; MONTHS],
    /// The height of land above sea level (m), 0 for the ocean.
    elevation_m: Vec<f64>,
    /// The multigrid of the sub-step's matrix `a (C/Δt + B) + D L`, which
    /// holds the matrix.
    step: Multigrid,
    /// The diagonal of the sub-step's matrix of each cell were it an ocean
    /// cell in the ramp of the ice (`C_ice` for `C`) and under full ice
    /// (`C_air`), as the matrix forms its own (module documentation, "Time
    /// stepping").
    ice_diagonals: [Vec<f64>; 2],
    /// `a C φ(B P / C) / P` of each cell, the weight of a year's drift in
    /// the balance step (module documentation, "The periodic state").
    drift_weight: Vec<f64>,
    /// `Δt` (s).
    substep_s: f64,
    /// The share of an ice sheet of each cell, 0 at sea (module
    /// documentation, "Ice sheets"; ticket M4-62); none until
    /// [`set_ice_sheets`](Self::set_ice_sheets).
    ice_sheet: Vec<f64>,
    /// The albedo of each cell under full snow or ice,
    /// [`EnergyBalanceParams::snow_albedo`] of its share of an ice sheet:
    /// `α_ice` without one.
    snow_albedo: Vec<f64>,
}

impl EnergyBalance {
    /// The energy balance of the surface `heights_m` (m, one per cell of
    /// `grid`, on the datum of `sea_level_m`) of a planet whose year lasts
    /// `orbital_period_s` and whose sunlight falls in each month at the
    /// insolation-weighted mean cosine of the zenith angle `zenith_cosine`
    /// (one `Vec` per month, cells in index order, in `[0, 1]`:
    /// [`monthly_zenith_cosine`]), with the parameters `params`. A cell is
    /// ocean where its height is at most the sea level, land elsewhere.
    ///
    /// # Panics
    ///
    /// If `heights_m` or a month of `zenith_cosine` does not hold one value
    /// per cell, if a height or the sea level is not finite, if the year is
    /// not finite and positive, if a cosine lies outside `[0, 1]`, if the
    /// latent heat of the sea ice is not finite and non-negative, if the
    /// freezing point of sea water does not lie below the melting point (the
    /// sea's ramp would have no width), if the ramp's heat capacity
    /// `C_ice = C_air + L_ice / (T_m − T_fz)` exceeds that of open water (in
    /// either case the enthalpy would not be convex, which the Newton
    /// iteration of the sub-steps needs: module documentation, "Time
    /// stepping"; Earth's `C_ice` is 0.70 of `C_ocean`, and a ramp narrower
    /// than 1.23 K would exceed it), or if the share of the transport under
    /// the winter inversion is not in `(0, 1]`.
    pub fn new(
        params: &EnergyBalanceParams,
        grid: &SphereGrid,
        heights_m: &[f64],
        sea_level_m: f64,
        orbital_period_s: f64,
        zenith_cosine: &[Vec<f64>; MONTHS],
    ) -> Self {
        let n = grid.len();
        assert_eq!(
            heights_m.len(),
            n,
            "EnergyBalance needs one height per cell: {} heights for {n} cells",
            heights_m.len()
        );
        assert!(
            heights_m.iter().all(|h| h.is_finite()) && sea_level_m.is_finite(),
            "EnergyBalance needs finite heights and a finite sea level"
        );
        // Written so that NaN fails.
        assert!(
            orbital_period_s > 0.0 && orbital_period_s.is_finite(),
            "EnergyBalance needs a finite positive year, got {orbital_period_s}"
        );
        let latent = params.sea_ice_latent_heat_j_m2;
        assert!(
            latent >= 0.0 && latent.is_finite(),
            "EnergyBalance needs a finite, non-negative latent heat of the sea ice, got {latent}"
        );
        let (freezing, melting) = (
            params.sea_water_freezing_temperature_k,
            params.melting_temperature_k,
        );
        // Written so that NaN fails.
        assert!(
            freezing < melting && freezing.is_finite(),
            "EnergyBalance needs the freezing point of sea water below the melting point, got \
             {freezing} K and {melting} K"
        );
        let (ramp, open) = (
            params.sea_ice_heat_capacity_j_m2_k(),
            params.ocean_heat_capacity_j_m2_k,
        );
        assert!(
            ramp <= open,
            "EnergyBalance needs a convex enthalpy of the ocean, the ramp's heat capacity at most \
             open water's: got {ramp} and {open} J m⁻² K⁻¹"
        );
        let share = params.inversion_transport_factor;
        assert!(
            share > 0.0 && share <= 1.0,
            "EnergyBalance needs a share of the transport under the inversion in (0, 1], got {share}"
        );
        for (k, month) in zenith_cosine.iter().enumerate() {
            assert_eq!(
                month.len(),
                n,
                "month {} of the zenith cosines needs one value per cell",
                k + 1
            );
            // Written so that NaN fails.
            assert!(
                month.iter().all(|&mu| (0.0..=1.0).contains(&mu)),
                "EnergyBalance needs cosines of the zenith angle in [0, 1]"
            );
        }
        let ocean: Vec<bool> = heights_m.iter().map(|&h| h <= sea_level_m).collect();
        let free_albedo = core::array::from_fn(|k| {
            (0..n)
                .map(|i| params.free_albedo(ocean[i], zenith_cosine[k][i]))
                .collect()
        });
        let heat_capacity_j_m2_k: Vec<f64> = ocean
            .iter()
            .map(|&o| {
                if o {
                    params.ocean_heat_capacity_j_m2_k
                } else {
                    params.land_heat_capacity_j_m2_k
                }
            })
            .collect();
        let elevation_m = heights_m
            .iter()
            .map(|&h| {
                if h <= sea_level_m {
                    0.0
                } else {
                    h - sea_level_m
                }
            })
            .collect();
        let laplacian = Laplacian::new(grid);
        let areas_sr: Vec<f64> = (0..n as u32).map(|i| grid.area_sr(i)).collect();
        let substep_s = orbital_period_s / (MONTHS * SUBSTEPS_PER_MONTH) as f64;
        let b = params.olr_slope_w_m2_k;
        let mass: Vec<f64> = (0..n)
            .map(|i| areas_sr[i] * (heat_capacity_j_m2_k[i] / substep_s + b))
            .collect();
        let step = Multigrid::new(laplacian.matrix(&mass, params.diffusion_w_m2_k));
        let ice_diagonals = [Piece::Ramp, Piece::Frozen].map(|piece| {
            let c = params.piece_heat_capacity_j_m2_k(piece);
            let sums = laplacian.weight_sums();
            (0..n)
                .map(|i| areas_sr[i] * (c / substep_s + b) + params.diffusion_w_m2_k * sums[i])
                .collect()
        });
        let drift_weight = (0..n)
            .map(|i| {
                let c = heat_capacity_j_m2_k[i];
                areas_sr[i] * c * Self::memory(b * orbital_period_s / c) / orbital_period_s
            })
            .collect();
        Self {
            params: *params,
            laplacian,
            areas_sr,
            heat_capacity_j_m2_k,
            ocean,
            free_albedo,
            elevation_m,
            step,
            ice_diagonals,
            drift_weight,
            substep_s,
            ice_sheet: vec![0.0; n],
            snow_albedo: vec![params.ice_albedo; n],
        }
    }

    /// `φ(z) = z / (e^z − 1)`, the weight of a year's drift in the balance
    /// step for a cell whose year is `z` times its radiative time constant
    /// `C / B`: the step then gives a cell alone its periodic state (module
    /// documentation, "The periodic state"). 1 in the limit of a short
    /// year, 0.90 for Earth's ocean (`z` = 0.21), 0.011 for its land
    /// (`z` = 6.4); 0 from `z` = 700 on, where `e^z` nears the largest
    /// double, and `1 − z/2 + z²/12` below `z` = 10⁻⁴, where `e^z − 1`
    /// loses its digits (1 at `z` = 0). `z` must not be negative.
    pub fn memory(z: f64) -> f64 {
        if z >= 700.0 {
            0.0
        } else if z < 1e-4 {
            1.0 - 0.5 * z + z * z / 12.0
        } else {
            z / (det::exp(z) - 1.0)
        }
    }

    /// The parameters.
    pub fn params(&self) -> &EnergyBalanceParams {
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

    /// The heat capacity of each cell (J m⁻² K⁻¹): that of land, and that
    /// of open water for the ocean (under sea ice it is smaller,
    /// [`EnergyBalanceParams::ocean_heat_capacity_at_j_m2_k`]).
    pub fn heat_capacity_j_m2_k(&self) -> &[f64] {
        &self.heat_capacity_j_m2_k
    }

    /// The heat stored per unit area (J/m², 0 at `T_m`) of each cell at the
    /// sea-level temperatures `sea_level_k` (K): the enthalpy `H(T)` of an
    /// ocean cell ([`EnergyBalanceParams::ocean_enthalpy_j_m2`]),
    /// `C (T − T_m)` of land.
    ///
    /// # Panics
    ///
    /// If `sea_level_k` does not hold one value per cell.
    pub fn enthalpy_j_m2(&self, sea_level_k: &[f64]) -> Vec<f64> {
        assert_eq!(sea_level_k.len(), self.len(), "one temperature per cell");
        (0..self.len())
            .map(|i| self.cell_enthalpy_j_m2(i, sea_level_k[i]))
            .collect()
    }

    /// The enthalpy (J/m², 0 at `T_m`) of cell `i` at the sea-level
    /// temperature `T` (K).
    fn cell_enthalpy_j_m2(&self, i: usize, temperature_k: f64) -> f64 {
        if self.ocean[i] {
            self.params.ocean_enthalpy_j_m2(temperature_k)
        } else {
            self.heat_capacity_j_m2_k[i] * (temperature_k - self.params.melting_temperature_k)
        }
    }

    /// The piece of the enthalpy of each cell at the sea-level
    /// temperatures `sea_level_k` (K), [`Piece::Open`] for land, into
    /// `pieces`.
    pub(crate) fn pieces_into(&self, sea_level_k: &[f64], pieces: &mut Vec<Piece>) {
        pieces.clear();
        pieces.extend((0..self.len()).map(|i| {
            if self.ocean[i] {
                self.params.ocean_piece(sea_level_k[i])
            } else {
                Piece::Open
            }
        }));
    }

    /// The heat capacity (J m⁻² K⁻¹) of cell `i` in the piece `piece`: its
    /// own on land and in open water.
    pub(crate) fn capacity_in(&self, i: usize, piece: Piece) -> f64 {
        if self.ocean[i] && piece != Piece::Open {
            self.params.piece_heat_capacity_j_m2_k(piece)
        } else {
            self.heat_capacity_j_m2_k[i]
        }
    }

    /// The storage term of the right-hand side of a Newton iteration of a
    /// sub-step for cell `i` (J/m², divided by `Δt` there): from the
    /// sub-step's start `T` in the piece `start`, the linearisation of the
    /// enthalpy at the iterate `T*` in the piece `piece` with the slope
    /// `c`, `c T* − (H(T*) − H(T))`; `c T` where both lie in one piece, the
    /// same in exact arithmetic (module documentation, "Time stepping").
    pub(crate) fn storage_term(
        &self,
        i: usize,
        (start, start_k): (Piece, f64),
        (piece, iterate_k): (Piece, f64),
        c: f64,
    ) -> f64 {
        if piece == start {
            c * start_k
        } else {
            c * iterate_k
                - (self.cell_enthalpy_j_m2(i, iterate_k) - self.cell_enthalpy_j_m2(i, start_k))
        }
    }

    /// The heat stored per unit area by cell `i` from `T` to `T'` (J/m²):
    /// `C (T' − T)` on land and in open water at both ends, the difference
    /// of the enthalpy otherwise.
    pub(crate) fn stored_j_m2(&self, i: usize, start_k: f64, end_k: f64) -> f64 {
        let open = !self.ocean[i]
            || (self.params.ocean_piece(start_k) == Piece::Open
                && self.params.ocean_piece(end_k) == Piece::Open);
        if open {
            self.heat_capacity_j_m2_k[i] * (end_k - start_k)
        } else {
            self.cell_enthalpy_j_m2(i, end_k) - self.cell_enthalpy_j_m2(i, start_k)
        }
    }

    /// The length of a sub-step (s): the year over 48.
    pub fn substep_s(&self) -> f64 {
        self.substep_s
    }

    /// The area of each cell (sr).
    pub(crate) fn areas_sr(&self) -> &[f64] {
        &self.areas_sr
    }

    /// The ice-free albedo of each cell in month `month` (0 to 11), at the
    /// month's mean cosine of the zenith angle.
    pub fn free_albedos(&self, month: usize) -> &[f64] {
        &self.free_albedo[month]
    }

    /// The Laplacian of the grid.
    pub(crate) fn laplacian(&self) -> &Laplacian {
        &self.laplacian
    }

    /// The multigrid of the sub-step's matrix `a (C/Δt + B) + D L`.
    pub(crate) fn step_multigrid(&self) -> &Multigrid {
        &self.step
    }

    /// The multigrid of `mass + D L` (one mass per cell), and the sea
    /// surface's (ticket M4-05) for their prolongators.
    pub(crate) fn diffusion_multigrid(&self, mass: &[f64]) -> Multigrid {
        Multigrid::new(self.laplacian.matrix(mass, self.params.diffusion_w_m2_k))
    }

    /// The multigrid of the annual operator `B a + D L`: the warm start's
    /// and the balance step's matrix (module documentation, "The periodic
    /// state").
    pub(crate) fn annual_multigrid(&self) -> Multigrid {
        let b = self.params.olr_slope_w_m2_k;
        let mass: Vec<f64> = self.areas_sr.iter().map(|a| a * b).collect();
        self.diffusion_multigrid(&mass)
    }

    /// The surface temperature (K) of each cell for the sea-level
    /// temperatures `sea_level_k`: `T − Γ z`, the ocean's equal to its
    /// sea-level temperature bit for bit.
    pub fn surface_temperature_k(&self, sea_level_k: &[f64]) -> Vec<f64> {
        assert_eq!(sea_level_k.len(), self.len(), "one temperature per cell");
        let lapse = self.params.lapse_rate_k_m;
        sea_level_k
            .iter()
            .zip(&self.elevation_m)
            .map(|(&t, &z)| t - lapse * z)
            .collect()
    }

    /// The monthly-mean surface temperature (K) that the model reports for
    /// month `month` (0 to 11) of the monthly-mean sea-level temperatures
    /// `sea_level_k` under the month's insolation `insolation_w_m2` (W/m²):
    /// `T − Γ z` ([`surface_temperature_k`](Self::surface_temperature_k)),
    /// less on an ice sheet its surface inversion in the dark
    /// ([`EnergyBalanceParams::ice_sheet_inversion_k`]) with the snow cover,
    /// the absorbed sunlight and the emission of the month's means (module
    /// documentation, "Ice sheets"; ticket M4-62). Bit for bit `T − Γ z`
    /// without an ice sheet or without the inversion's strength `k`. The
    /// inversion lowers the air at the surface below the column, whose
    /// emission is Budyko's law at that surface from a column's sea-level
    /// temperature of 240 K, `r I` of it between 230 and 240 K and none
    /// below (ticket M4-69, with the inversion of each sub-step's start;
    /// module documentation, "Ice sheets"); the reported surface lies the
    /// whole `I` below the column at every temperature, and the snow and
    /// the ice sheets take `T − Γ z`.
    pub fn month_surface_temperature_k(
        &self,
        month: usize,
        sea_level_k: &[f64],
        insolation_w_m2: &[f64],
    ) -> Vec<f64> {
        assert_eq!(insolation_w_m2.len(), self.len(), "one insolation per cell");
        let mut surface = self.surface_temperature_k(sea_level_k);
        let p = &self.params;
        if p.ice_sheet_inversion_k_m > 0.0 {
            let (a, b) = (p.olr_at_freezing_w_m2, p.olr_slope_w_m2_k);
            for (i, t) in surface.iter_mut().enumerate() {
                let share = self.ice_sheet[i];
                if share > 0.0 {
                    let (cover, absorbed) =
                        self.cell_sunlight(month, i, sea_level_k[i], insolation_w_m2[i]);
                    let emitted = a + b * (sea_level_k[i] - ZERO_CELSIUS_K);
                    *t -= p.ice_sheet_inversion_k(
                        self.elevation_m[i],
                        share,
                        cover,
                        absorbed,
                        emitted,
                    );
                }
            }
        }
        surface
    }

    /// The share of an ice sheet of each cell (module documentation, "Ice
    /// sheets"; ticket M4-62): 0 at sea, and none until
    /// [`set_ice_sheets`](Self::set_ice_sheets).
    pub fn ice_sheets(&self) -> &[f64] {
        &self.ice_sheet
    }

    /// The shares of an ice sheet of the year whose monthly-mean sea-level
    /// temperatures are `sea_level_k` (K): of each cell,
    /// [`EnergyBalanceParams::ice_sheet_share`] of its warmest monthly-mean
    /// surface temperature `T − Γ z` (module documentation, "Ice sheets").
    pub fn ice_sheet_shares(&self, sea_level_k: &[Vec<f64>; MONTHS]) -> Vec<f64> {
        let n = self.len();
        assert!(
            sea_level_k.iter().all(|m| m.len() == n),
            "one temperature per cell in every month"
        );
        let p = &self.params;
        let lapse = p.lapse_rate_k_m;
        (0..n)
            .map(|i| {
                let mut warmest = sea_level_k[0][i];
                for month in &sea_level_k[1..] {
                    if month[i] > warmest {
                        warmest = month[i];
                    }
                }
                p.ice_sheet_share(self.ocean[i], warmest - lapse * self.elevation_m[i])
            })
            .collect()
    }

    /// Sets the share of an ice sheet of each cell, `shares` (one per cell,
    /// in `[0, 1]`, 0 at sea), which the albedo under snow takes from then
    /// on (module documentation, "Ice sheets"; ticket M4-62): the coupled
    /// loop sets each year those of the year before
    /// ([`ice_sheet_shares`](Self::ice_sheet_shares)).
    ///
    /// # Panics
    ///
    /// If `shares` does not hold one value per cell, if a share lies outside
    /// `[0, 1]`, or if an ocean cell has a share other than 0.
    pub fn set_ice_sheets(&mut self, shares: Vec<f64>) {
        assert_eq!(
            shares.len(),
            self.len(),
            "one share of an ice sheet per cell"
        );
        for (i, &share) in shares.iter().enumerate() {
            // Written so that NaN fails.
            assert!(
                (0.0..=1.0).contains(&share),
                "a share of an ice sheet in [0, 1], got {share} at cell {i}"
            );
            assert!(
                !self.ocean[i] || share == 0.0,
                "an ice sheet needs land: cell {i} is ocean, with a share of {share}"
            );
        }
        let p = &self.params;
        self.snow_albedo = shares.iter().map(|&s| p.snow_albedo(s)).collect();
        self.ice_sheet = shares;
    }

    /// The albedo of each cell in month `month` (0 to 11) at the sea-level
    /// temperatures `sea_level_k`: `(1 − f) α_free + f α_ice` with the
    /// month's ice-free albedo and the ice fraction of the surface
    /// temperature ([`EnergyBalanceParams::albedo`]), with the albedo of
    /// the cell's ice sheet under snow in place of `α_ice`
    /// ([`EnergyBalanceParams::albedo_with_ice_sheet`]; ticket M4-62).
    pub fn albedos(&self, month: usize, sea_level_k: &[f64]) -> Vec<f64> {
        let surface = self.surface_temperature_k(sea_level_k);
        let p = &self.params;
        self.free_albedo[month]
            .iter()
            .zip(&surface)
            .zip(&self.ocean)
            .zip(&self.snow_albedo)
            .map(|(((&free, &t), &ocean), &snow)| {
                let f = p.ice_fraction(ocean, t);
                (1.0 - f) * free + f * snow
            })
            .collect()
    }

    /// The annual sunlight of each cell under the monthly insolation
    /// `insolation_w_m2` (W/m²): the mean over the months of `Q_k (1 −
    /// α_free,k)`, what an ice-free cell absorbs, and of `Q_k (α_ice −
    /// α_free,k)`, what full snow and ice take from it, so that a cell
    /// under the ice fraction `f` absorbs the first less `f` times the
    /// second (the warm starts' annual balance, module documentation, "The
    /// periodic state").
    pub(crate) fn annual_sunlight_w_m2(
        &self,
        insolation_w_m2: &[Vec<f64>; MONTHS],
    ) -> (Vec<f64>, Vec<f64>) {
        let n = self.len();
        let (mut free, mut lost) = (vec![0.0; n], vec![0.0; n]);
        for (q, albedo) in insolation_w_m2.iter().zip(&self.free_albedo) {
            for i in 0..n {
                free[i] += q[i] * (1.0 - albedo[i]);
                lost[i] += q[i] * (self.snow_albedo[i] - albedo[i]);
            }
        }
        let months = MONTHS as f64;
        (
            free.iter().map(|s| s / months).collect(),
            lost.iter().map(|s| s / months).collect(),
        )
    }

    /// The warmest annual-mean steady state (K, sea level): the largest
    /// solution of `(B a + D L) T = a (S(T) − A + B T₀)`, with `S(T)` the
    /// mean over the twelve months of `insolation_w_m2` (W/m², one `Vec`
    /// per month, cells in index order) of `Q_k (1 − α_k)`, `α_k` the
    /// albedo of the month's ice-free albedo and of the ice fraction at
    /// the cell's annual surface temperature.
    ///
    /// First the ice-free state, with `α_free` everywhere, started from
    /// each cell's own balance `T₀ + (S_free − A) / B`; then the
    /// iteration `T ← (B a + D L)⁻¹ a (S(T) − A + B T₀)`, each
    /// solve started from the last state, until no cell changes by more
    /// than [`PERIODIC_TOLERANCE_K`] or after [`WARM_START_ITERATIONS`]
    /// solves. The map is monotone (the albedo falls as the temperature
    /// rises, and the inverse of the M-matrix `B a + D L` has no negative
    /// entry), and the ice-free state lies above every solution, so the
    /// iterates fall towards the largest solution (module documentation,
    /// "The periodic state").
    pub fn warm_start(&self, insolation_w_m2: &[Vec<f64>; MONTHS]) -> Vec<f64> {
        self.warm_start_with(&self.annual_multigrid(), insolation_w_m2)
    }

    /// [`warm_start`](Self::warm_start) with the multigrid `warm` of
    /// `B a + D L` ([`annual_multigrid`](Self::annual_multigrid)).
    pub(crate) fn warm_start_with(
        &self,
        warm: &Multigrid,
        insolation_w_m2: &[Vec<f64>; MONTHS],
    ) -> Vec<f64> {
        self.check_months(insolation_w_m2);
        let p = &self.params;
        let (a, b) = (p.olr_at_freezing_w_m2, p.olr_slope_w_m2_k);
        let n = self.len();
        let (free_w_m2, lost_w_m2) = self.annual_sunlight_w_m2(insolation_w_m2);
        let mut rhs = Vec::with_capacity(n);
        let mut temperature_k = Vec::with_capacity(n);
        for (&absorbed, &area) in free_w_m2.iter().zip(&self.areas_sr) {
            rhs.push(area * (absorbed - a + b * ZERO_CELSIUS_K));
            temperature_k.push(ZERO_CELSIUS_K + (absorbed - a) / b);
        }
        let solve = |rhs: &[f64], values: &mut [f64]| {
            multigrid::conjugate_gradient(
                warm.matrix(),
                warm,
                rhs,
                SOLVER_TOLERANCE,
                SOLVER_MAX_ITERATIONS,
                values,
            )
        };
        solve(&rhs, &mut temperature_k);
        for _ in 0..WARM_START_ITERATIONS {
            let surface = self.surface_temperature_k(&temperature_k);
            for i in 0..n {
                let absorbed =
                    free_w_m2[i] - p.ice_fraction(self.ocean[i], surface[i]) * lost_w_m2[i];
                rhs[i] = self.areas_sr[i] * (absorbed - a + b * ZERO_CELSIUS_K);
            }
            let before = temperature_k.clone();
            solve(&rhs, &mut temperature_k);
            let change = largest_difference_k(&before, &temperature_k);
            if change <= PERIODIC_TOLERANCE_K {
                break;
            }
        }
        debug_assert!(temperature_k.iter().all(|t| t.is_finite()));
        temperature_k
    }

    /// One sub-step of month `month` (0 to 11) from the sea-level
    /// temperatures `temperature_k` (K), in place, under the insolation
    /// `insolation_w_m2` (W/m², one per cell): the backward-Euler step of
    /// the module documentation ("Time stepping"), with the month's albedo
    /// at the temperatures at its start. Returns the global energy budget
    /// of the step.
    pub fn substep(
        &self,
        month: usize,
        temperature_k: &mut [f64],
        insolation_w_m2: &[f64],
    ) -> Budget {
        self.substep_from(month, temperature_k, insolation_w_m2, (&mut None, None))
    }

    /// [`substep`](Self::substep), its Newton iteration started from the
    /// pieces of `guess` (K, sea level, one per cell; module documentation,
    /// "Time stepping") where they differ from those of the start, at
    /// `guess` itself; from the start's otherwise, as `substep`; and each
    /// iteration under ice or the winter inversion preconditioned by the
    /// month's hierarchy in `system`, made there by the first such
    /// iteration if it holds none (ticket M4-30). The step it solves is the
    /// same: only the iterations to it differ.
    pub(crate) fn substep_from(
        &self,
        month: usize,
        temperature_k: &mut [f64],
        insolation_w_m2: &[f64],
        (system, guess): (&mut Option<IcedHierarchy>, Option<&[f64]>),
    ) -> Budget {
        let n = self.len();
        assert!(month < MONTHS, "a month is 0 to 11, got {month}");
        assert_eq!(temperature_k.len(), n, "one temperature per cell");
        assert_eq!(insolation_w_m2.len(), n, "one insolation per cell");
        let p = &self.params;
        let (a, b) = (p.olr_at_freezing_w_m2, p.olr_slope_w_m2_k);
        let dt = self.substep_s;
        let albedos = self.albedos(month, temperature_k);
        let mut absorbed = Vec::with_capacity(n);
        for i in 0..n {
            absorbed.push(insolation_w_m2[i] * (1.0 - albedos[i]));
        }
        let before = temperature_k.to_vec();
        let factors = self.inversion_factors(&before, &absorbed);
        let inverted = self.inversion_emission_w_m2(&before, &absorbed);
        let mut start = Vec::with_capacity(n);
        self.pieces_into(&before, &mut start);
        let mut pieces = start.clone();
        let mut next = Vec::with_capacity(n);
        if let Some(guess) = guess {
            assert_eq!(guess.len(), n, "one guess per cell");
            self.pieces_into(guess, &mut next);
            if next != start {
                core::mem::swap(&mut pieces, &mut next);
                temperature_k.copy_from_slice(guess);
            }
        }
        let mut rhs = vec![0.0; n];
        let mut iterations = 0;
        let (solve, settled) = loop {
            iterations += 1;
            for i in 0..n {
                let c = self.capacity_in(i, pieces[i]);
                let stored =
                    self.storage_term(i, (start[i], before[i]), (pieces[i], temperature_k[i]), c);
                let mut source = stored / dt + absorbed[i] - a + b * ZERO_CELSIUS_K;
                if let Some(cut) = &inverted {
                    source += cut[i];
                }
                rhs[i] = self.areas_sr[i] * source;
            }
            let mut own = None;
            let (matrix, hierarchy) = if factors.is_none()
                && pieces.iter().all(|&p| p == Piece::Open)
            {
                (self.step.matrix(), &self.step)
            } else {
                let decoupled = factors.is_some();
                let same = |h: &IcedHierarchy| !decoupled && !h.decoupled && h.pieces == pieces;
                if !system.as_ref().is_some_and(same) {
                    // The iteration's own matrix: under the winter
                    // inversion that of its masses with the transport of
                    // each edge scaled, otherwise the open matrix with its
                    // masses on the diagonal.
                    let matrix = if let Some(factors) = &factors {
                        let mass: Vec<f64> = (0..n)
                            .map(|i| self.areas_sr[i] * (self.capacity_in(i, pieces[i]) / dt + b))
                            .collect();
                        self.laplacian
                            .matrix_with_factors(&mass, p.diffusion_w_m2_k, factors)
                    } else {
                        self.step.matrix().with_diagonal(self.diagonal_in(&pieces))
                    };
                    if system.is_none() {
                        *system = Some(IcedHierarchy {
                            pieces: pieces.clone(),
                            decoupled,
                            multigrid: Multigrid::with_prolongators_of(matrix, &self.step),
                        });
                    } else {
                        own = Some(matrix);
                    }
                }
                let kept = &system
                    .as_ref()
                    .expect("the hierarchy was just made")
                    .multigrid;
                match &own {
                    Some(matrix) => (matrix, kept),
                    None => (kept.matrix(), kept),
                }
            };
            let solve = multigrid::conjugate_gradient(
                matrix,
                hierarchy,
                &rhs,
                SOLVER_TOLERANCE,
                SOLVER_MAX_ITERATIONS,
                temperature_k,
            );
            self.pieces_into(temperature_k, &mut next);
            if next == pieces {
                break (solve, true);
            }
            if iterations >= ENTHALPY_ITERATIONS {
                break (solve, false);
            }
            core::mem::swap(&mut pieces, &mut next);
        };
        let (mut area, mut gained, mut emitted, mut stored) = (0.0, 0.0, 0.0, 0.0);
        for i in 0..n {
            let s = self.areas_sr[i];
            area += s;
            gained += s * absorbed[i];
            emitted += s * (a + b * (temperature_k[i] - ZERO_CELSIUS_K));
            if let Some(cut) = &inverted {
                emitted -= s * cut[i];
            }
            stored += s * self.stored_j_m2(i, before[i], temperature_k[i]) / dt;
        }
        debug_assert!(
            temperature_k.iter().all(|t| t.is_finite()),
            "a temperature is not finite"
        );
        Budget {
            absorbed_w_m2: gained / area,
            emitted_w_m2: emitted / area,
            storage_w_m2: stored / area,
            solve,
            iterations,
            settled,
        }
    }

    /// The share `g_i` of the atmosphere's eddy heat transport of each cell
    /// at the sea-level temperatures `sea_level_k` (K) under the absorbed
    /// sunlight `absorbed_w_m2` (W/m², one per cell), from its cover of
    /// snow or ice at its surface temperature and its emission
    /// `A + B (T − T₀)` ([`EnergyBalanceParams::inversion_factor`]; module
    /// documentation, "The winter inversion"); `None` where every share is
    /// 1, so that the matrix is the model's own.
    pub(crate) fn inversion_factors(
        &self,
        sea_level_k: &[f64],
        absorbed_w_m2: &[f64],
    ) -> Option<Vec<f64>> {
        let p = &self.params;
        let (a, b) = (p.olr_at_freezing_w_m2, p.olr_slope_w_m2_k);
        let surface = self.surface_temperature_k(sea_level_k);
        let factors: Vec<f64> = (0..self.len())
            .map(|i| {
                let cover = p.ice_fraction(self.ocean[i], surface[i]);
                let emitted = a + b * (sea_level_k[i] - ZERO_CELSIUS_K);
                p.inversion_factor(cover, absorbed_w_m2[i], emitted)
            })
            .collect();
        // Each share is at most 1 (`g` in (0, 1], `f w` in [0, 1]), so at
        // least 1 is exactly 1.
        if factors.iter().all(|&g| g >= 1.0) {
            None
        } else {
            Some(factors)
        }
    }

    /// The emission (W/m²) that each cell's surface inversion on an ice
    /// sheet takes from the law of its column, `B I` (module documentation,
    /// "Ice sheets"; ticket M4-69), at the sea-level temperatures
    /// `sea_level_k` (K) under the absorbed sunlight `absorbed_w_m2` (W/m²,
    /// one per cell): `I` [`EnergyBalanceParams::ice_sheet_inversion_k`]
    /// with the snow cover of the column's surface `T − Γ z` and the dark
    /// share of the column's emission `A + B (T − T₀)`, as the reported
    /// surface and the winter inversion's shares take them, so that the
    /// cell emits Budyko's law at the surface it reports,
    /// `A + B (T − I − T₀)`, within the law's fitted range: times
    /// [`EnergyBalanceParams::ice_sheet_emission_share`] of `T` (none below
    /// 230 K). `None` where no cell has an ice sheet or the
    /// inversion has no strength (`k` = 0), so that the sub-steps are those
    /// without it bit for bit.
    pub(crate) fn inversion_emission_w_m2(
        &self,
        sea_level_k: &[f64],
        absorbed_w_m2: &[f64],
    ) -> Option<Vec<f64>> {
        let p = &self.params;
        if p.ice_sheet_inversion_k_m <= 0.0 || self.ice_sheet.iter().all(|&s| s <= 0.0) {
            return None;
        }
        let (a, b) = (p.olr_at_freezing_w_m2, p.olr_slope_w_m2_k);
        let lapse = p.lapse_rate_k_m;
        Some(
            (0..self.len())
                .map(|i| {
                    let share = self.ice_sheet[i];
                    if share > 0.0 {
                        let z = self.elevation_m[i];
                        let cover = p.ice_fraction(self.ocean[i], sea_level_k[i] - lapse * z);
                        let emitted = a + b * (sea_level_k[i] - ZERO_CELSIUS_K);
                        let within = EnergyBalanceParams::ice_sheet_emission_share(sea_level_k[i]);
                        within
                            * b
                            * p.ice_sheet_inversion_k(z, share, cover, absorbed_w_m2[i], emitted)
                    } else {
                        0.0
                    }
                })
                .collect(),
        )
    }

    /// The cover of snow or ice and the absorbed sunlight (W/m²) of cell `i`
    /// at the sea-level temperature `temperature_k` (K) in month `month`
    /// under the insolation `insolation_w_m2` (W/m²): those of
    /// [`albedos`](Self::albedos) and of the sub-step, for one cell.
    pub(crate) fn cell_sunlight(
        &self,
        month: usize,
        i: usize,
        temperature_k: f64,
        insolation_w_m2: f64,
    ) -> (f64, f64) {
        let p = &self.params;
        let surface = temperature_k - p.lapse_rate_k_m * self.elevation_m[i];
        let f = p.ice_fraction(self.ocean[i], surface);
        let albedo = (1.0 - f) * self.free_albedo[month][i] + f * self.snow_albedo[i];
        (f, insolation_w_m2 * (1.0 - albedo))
    }

    /// The share `g_i` of the transport of cell `i` at the sea-level
    /// temperature `temperature_k` (K) in month `month` under the insolation
    /// `insolation_w_m2` (W/m²): that of
    /// [`inversion_factors`](Self::inversion_factors), for one cell.
    pub(crate) fn cell_share(
        &self,
        month: usize,
        i: usize,
        temperature_k: f64,
        insolation_w_m2: f64,
    ) -> f64 {
        let p = &self.params;
        let (cover, absorbed) = self.cell_sunlight(month, i, temperature_k, insolation_w_m2);
        let emitted =
            p.olr_at_freezing_w_m2 + p.olr_slope_w_m2_k * (temperature_k - ZERO_CELSIUS_K);
        p.inversion_factor(cover, absorbed, emitted)
    }

    /// The hierarchy of the frozen seas' rows of the sub-step's matrix of
    /// open water and land, `a (C/Δt + B) + D L`, the other cells' columns
    /// taken out ([`FrozenSeas::rows_of`]): the preconditioner of the frozen
    /// sub-steps of a counted year's partial years, whose months make their
    /// own coarse levels on its aggregates (module documentation, "The
    /// partial years"; ticket M4-32).
    pub(crate) fn frozen_hierarchy(&self, frozen: &FrozenSeas) -> Multigrid {
        Multigrid::new(frozen.rows_of(self.step.matrix()))
    }

    /// One sub-step of the frozen seas `frozen` alone (module documentation,
    /// "The partial years"; ticket M4-32): the backward-Euler step of
    /// [`substep`](Self::substep) restricted to their rows, from their
    /// sea-level temperatures `values` (K, in their order, in place), the
    /// other cells at `step.around_k` (every cell at the sub-step's start
    /// and at its end; the frozen seas' entries are not read): the end
    /// values enter the diffusion as Dirichlet values, the start values the
    /// shares of the winter inversion. Newton's method on the frozen seas'
    /// pieces of the enthalpy as the sub-step's, from those of `step.guess`
    /// where they differ from the start's, each solve the conjugate gradient
    /// method preconditioned by the month's hierarchy in `systems.1`, made
    /// by its first iteration on the aggregates of `systems.0`
    /// ([`frozen_hierarchy`](Self::frozen_hierarchy)) if it holds none. With
    /// the other cells at the values of the whole sub-step, its solution is
    /// the whole sub-step's on the frozen seas. Returns the Newton
    /// iterations and whether the pieces settled.
    ///
    /// # Panics
    ///
    /// If `month` is not below 12, if `values` or the guess does not hold
    /// one value per frozen sea, or the insolation and the other cells'
    /// values one per cell.
    pub(crate) fn frozen_substep(
        &self,
        frozen: &FrozenSeas,
        (hierarchy, system): (&Multigrid, &mut Option<Multigrid>),
        step: FrozenStep<'_>,
        values: &mut [f64],
    ) -> (u32, bool) {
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
        let p = &self.params;
        let (a, b) = (p.olr_at_freezing_w_m2, p.olr_slope_w_m2_k);
        let (d, dt) = (p.diffusion_w_m2_k, self.substep_s);
        let cells = frozen.cells();
        let absorbed: Vec<f64> = (0..m)
            .map(|l| {
                let i = cells[l];
                self.cell_sunlight(month, i, values[l], insolation_w_m2[i])
                    .1
            })
            .collect();
        let shares: Vec<f64> = (0..m)
            .map(|l| {
                let i = cells[l];
                self.cell_share(month, i, values[l], insolation_w_m2[i])
            })
            .collect();
        // The transport of each edge of a frozen sea, `D w_ij h_ij`: summed on
        // its diagonal, off it towards a frozen neighbour, and towards another
        // cell times that cell's end on the right-hand side.
        let mut rows = Vec::with_capacity(m);
        let mut sums = Vec::with_capacity(m);
        let mut boundary = Vec::with_capacity(m);
        for (l, &i) in cells.iter().enumerate() {
            let gi = shares[l];
            let weights = self.laplacian.weights(i as u32);
            let neighbours = self.laplacian.neighbors(i as u32);
            let (mut sum, mut edge) = (0.0, 0.0);
            let mut row = Vec::with_capacity(neighbours.len());
            for (&j, &w) in neighbours.iter().zip(weights) {
                let j = j as usize;
                let local = frozen.local(j);
                let gj = match local {
                    Some(k) => shares[k],
                    None => self.cell_share(month, j, around_start[j], insolation_w_m2[j]),
                };
                let h = if gi >= 1.0 && gj >= 1.0 {
                    1.0
                } else {
                    2.0 * gi * gj / (gi + gj)
                };
                let conductance = d * w * h;
                sum += conductance;
                match local {
                    // At most `MAX_CELLS` frozen seas, numbered from 0.
                    Some(k) => row.push((k as u32, -conductance)),
                    None => edge += conductance * around_end[j],
                }
            }
            row.sort_unstable_by_key(|e| e.0);
            rows.push(row);
            sums.push(sum);
            boundary.push(edge);
        }
        let shape = SparseMatrix::from_rows(sums.clone(), &rows);
        let piece_of = |l: usize, t: f64| {
            if self.ocean[cells[l]] {
                p.ocean_piece(t)
            } else {
                Piece::Open
            }
        };
        let before = values.to_vec();
        let start: Vec<Piece> = (0..m).map(|l| piece_of(l, before[l])).collect();
        let mut pieces = start.clone();
        if let Some(guess) = guess {
            assert_eq!(guess.len(), m, "one guess per frozen sea");
            let predicted: Vec<Piece> = (0..m).map(|l| piece_of(l, guess[l])).collect();
            if predicted != start {
                pieces = predicted;
                values.copy_from_slice(guess);
            }
        }
        let mut rhs = vec![0.0; m];
        let mut iterations = 0;
        let settled = loop {
            iterations += 1;
            let mut diagonal = Vec::with_capacity(m);
            for (l, &i) in cells.iter().enumerate() {
                let c = self.capacity_in(i, pieces[l]);
                let stored = self.storage_term(i, (start[l], before[l]), (pieces[l], values[l]), c);
                rhs[l] = self.areas_sr[i] * (stored / dt + absorbed[l] - a + b * ZERO_CELSIUS_K)
                    + boundary[l];
                diagonal.push(self.areas_sr[i] * (c / dt + b) + sums[l]);
            }
            let matrix = shape.with_diagonal(diagonal);
            let month_hierarchy = system
                .get_or_insert_with(|| Multigrid::with_prolongators_of(matrix.clone(), hierarchy));
            multigrid::conjugate_gradient(
                &matrix,
                month_hierarchy,
                &rhs,
                SOLVER_TOLERANCE,
                SOLVER_MAX_ITERATIONS,
                values,
            );
            let next: Vec<Piece> = (0..m).map(|l| piece_of(l, values[l])).collect();
            if next == pieces {
                break true;
            }
            if iterations >= ENTHALPY_ITERATIONS {
                break false;
            }
            pieces = next;
        };
        debug_assert!(
            values.iter().all(|t| t.is_finite()),
            "a temperature is not finite"
        );
        (iterations, settled)
    }

    /// The diagonal of the sub-step's matrix with the cells in the pieces
    /// `pieces`: the matrix's own (of open water and land) where a cell is
    /// [`Piece::Open`], that with `C_ice` or `C_air` in the mass where it
    /// is in the ramp or under full ice (module documentation, "Time
    /// stepping").
    fn diagonal_in(&self, pieces: &[Piece]) -> Vec<f64> {
        let own = self.step.matrix().diagonal();
        (0..self.len())
            .map(|i| match pieces[i] {
                Piece::Open => own[i],
                Piece::Ramp => self.ice_diagonals[0][i],
                Piece::Frozen => self.ice_diagonals[1][i],
            })
            .collect()
    }

    /// Month `month` (0 to 11) of [`SUBSTEPS_PER_MONTH`] sub-steps from the
    /// sea-level temperatures `temperature_k` (K), in place, under the
    /// monthly-mean insolation `insolation_w_m2` (W/m², one per cell).
    /// Returns the month's mean sea-level temperature (K): the trapezoidal
    /// mean of the values at the ends of the sub-steps, the start included.
    pub fn month(
        &self,
        month: usize,
        temperature_k: &mut [f64],
        insolation_w_m2: &[f64],
    ) -> Vec<f64> {
        self.month_recording(month, temperature_k, insolation_w_m2, &mut [])
    }

    /// [`month`](Self::month), which also copies the temperatures at the
    /// start of its sub-steps into `starts` (K, sea level; the
    /// [`SUBSTEPS_PER_MONTH`] sub-steps in order, the temperatures at which
    /// each takes its albedo), the balance step's year (module
    /// documentation, "The periodic state"); none if `starts` is empty.
    /// `starts` is the record from the month's first sub-step to the
    /// year's last ([`month_substeps`]): before the month overwrites a
    /// start it predicts the sub-step's end from the year before's starts
    /// there ([`year_before`]; module documentation, "Time stepping"). The
    /// months of the same record, bit for bit; without the year before's
    /// starts (empty vectors) the same months as [`month`](Self::month).
    pub(crate) fn month_recording(
        &self,
        month: usize,
        temperature_k: &mut [f64],
        insolation_w_m2: &[f64],
        starts: &mut [Vec<f64>],
    ) -> Vec<f64> {
        check_starts(starts);
        let mut sum: Vec<f64> = temperature_k.iter().map(|t| 0.5 * t).collect();
        // The start of the sub-step before, whose change predicts the
        // pieces of the next sub-step's end.
        let mut previous: Option<Vec<f64>> = None;
        // The month's hierarchy under ice or the winter inversion.
        let mut system = None;
        for step in 0..SUBSTEPS_PER_MONTH {
            let guess = year_before(starts, step, temperature_k)
                .or_else(|| previous.as_ref().map(|p| extrapolate(p, temperature_k)));
            if let Some(start) = starts.get_mut(step) {
                start.clear();
                start.extend_from_slice(temperature_k);
            }
            previous = Some(temperature_k.to_vec());
            self.substep_from(
                month,
                temperature_k,
                insolation_w_m2,
                (&mut system, guess.as_deref()),
            );
            let weight = if step + 1 == SUBSTEPS_PER_MONTH {
                0.5
            } else {
                1.0
            };
            for (s, &t) in sum.iter_mut().zip(temperature_k.iter()) {
                *s += weight * t;
            }
        }
        sum.iter().map(|s| s / SUBSTEPS_PER_MONTH as f64).collect()
    }

    /// The periodic state under the monthly-mean insolation
    /// `insolation_w_m2` (W/m², one `Vec` per month, cells in index order),
    /// from the [`warm_start`](Self::warm_start), with the balance step
    /// after each year (module documentation, "The periodic state").
    pub fn periodic_state(&self, insolation_w_m2: &[Vec<f64>; MONTHS]) -> Temperature {
        self.periodic_state_with(insolation_w_m2, true, PERIODIC_TOLERANCE_K, MAX_YEARS)
    }

    /// [`periodic_state`](Self::periodic_state) with or without the balance
    /// step, to `tolerance_k` within `max_years`.
    pub(crate) fn periodic_state_with(
        &self,
        insolation_w_m2: &[Vec<f64>; MONTHS],
        step: bool,
        tolerance_k: f64,
        max_years: u32,
    ) -> Temperature {
        periodic_run(self, insolation_w_m2, None, step, tolerance_k, max_years).0
    }

    /// The balance step after a year from `start` to `temperature_k`, in
    /// place, whose sub-steps started at `substeps` (K, sea level; the
    /// [`YEAR_SUBSTEPS`] in order, [`month_recording`](Self::month_recording))
    /// under `insolation_w_m2`, with the multigrid `annual` of `B a + D L`
    /// ([`annual_multigrid`](Self::annual_multigrid)). Returns the solves
    /// made.
    pub(crate) fn balance(
        &self,
        annual: &Multigrid,
        start: &[f64],
        temperature_k: &mut [f64],
        substeps: &[Vec<f64>],
        insolation_w_m2: &[Vec<f64>; MONTHS],
    ) -> u32 {
        balance_step(
            self,
            (annual, true),
            start,
            temperature_k,
            substeps,
            insolation_w_m2,
        )
    }

    /// `a_i C_i φ(z_i) (T_end − T_start) / P`, the weighted drift of the
    /// year from `start` to `temperature_k` (module documentation, "The
    /// periodic state").
    pub(crate) fn drift(&self, start: &[f64], temperature_k: &[f64]) -> Vec<f64> {
        (0..self.len())
            .map(|i| self.drift_weight[i] * (temperature_k[i] - start[i]))
            .collect()
    }

    /// `a_i φ(z_i) / P`, the weight of a year's change of heat (J/m²) of
    /// cell `i` in the balance step: its weight of [`drift`](Self::drift)
    /// per unit of heat capacity (ticket M4-35).
    pub(crate) fn heat_drift_weight(&self, i: usize) -> f64 {
        self.drift_weight[i] / self.heat_capacity_j_m2_k[i]
    }

    /// Whether the balance step holds each cell where it is (module
    /// documentation, "The periodic state"; ticket M4-11): an ocean cell
    /// whose sea freezes over in the year, the start of one of its
    /// sub-steps `substeps` (K, sea level; the [`YEAR_SUBSTEPS`] of the
    /// year) or the year's end `end` below `T_f`, deep under full ice (the
    /// sea's ice is full from `T_fz` on since ticket M4-28, 8.2 K above
    /// `T_f`; module documentation, "Cells held by the ice").
    pub(crate) fn held_by_ice(&self, end: &[f64], substeps: &[Vec<f64>]) -> Vec<bool> {
        let frozen = self.params.frozen_temperature_k;
        (0..self.len())
            .map(|i| self.ocean[i] && (end[i] < frozen || substeps.iter().any(|t| t[i] < frozen)))
            .collect()
    }

    /// The seas that run partial years (module documentation, "The partial
    /// years"; ticket M4-32): the ocean cells under full ice at some point
    /// of the year, the start of one of its sub-steps `substeps` (K, sea
    /// level; the [`YEAR_SUBSTEPS`] of the year) or the year's end `end`
    /// below `T_fz`; among them those the step holds
    /// ([`held_by_ice`](Self::held_by_ice), below `T_f`).
    pub(crate) fn frozen_seas(&self, end: &[f64], substeps: &[Vec<f64>]) -> Vec<bool> {
        let frozen = self.params.sea_water_freezing_temperature_k;
        (0..self.len())
            .map(|i| self.ocean[i] && (end[i] < frozen || substeps.iter().any(|t| t[i] < frozen)))
            .collect()
    }

    /// `S_i(T + δ)` of the balance step: the mean over the year's
    /// sub-steps of `Q_ik (1 − α_ik(T̄_iks + δ_i))` (W/m²) of each cell, with
    /// `T̄_iks` the mean sea-level temperature of sub-step `s` of month `k`,
    /// the trapezoid of its start and end: `substeps` holds the starts of
    /// the [`YEAR_SUBSTEPS`] sub-steps in order (month `k` the `k`-th group
    /// of [`SUBSTEPS_PER_MONTH`]) and `end_k` the end of the last one, the
    /// end of the year. The mean of a month's four is its monthly mean. Each
    /// shifted by `shift_k`, under the monthly insolation `insolation_w_m2`,
    /// in sub-step order, with the albedo of [`albedos`](Self::albedos),
    /// but for the ice and the snow: an ocean cell's fraction at the shifted
    /// mean, at most its fraction at the sub-step's own mean, so that a
    /// shift may take ice from a sea but not add any (ticket M4-31), and a
    /// land cell's at the sub-step's own mean, so that a shift neither adds
    /// snow nor takes any and its `S_i` does not depend on `δ_i` (ticket
    /// M4-51; module documentation, "The step's snow and sea ice"). `S_i`
    /// does not fall as `δ_i` rises.
    ///
    /// # Panics
    ///
    /// If `substeps` does not hold [`YEAR_SUBSTEPS`] temperatures of one
    /// value per cell.
    pub(crate) fn annual_absorbed_w_m2(
        &self,
        substeps: &[Vec<f64>],
        end_k: &[f64],
        shift_k: &[f64],
        insolation_w_m2: &[Vec<f64>; MONTHS],
    ) -> Vec<f64> {
        let n = self.len();
        assert_eq!(substeps.len(), YEAR_SUBSTEPS, "the year's sub-steps");
        let p = &self.params;
        let lapse = p.lapse_rate_k_m;
        let mut sum = vec![0.0; n];
        for (s, start) in substeps.iter().enumerate() {
            let next = substeps.get(s + 1).map_or(end_k, |v| v.as_slice());
            assert!(
                start.len() == n && next.len() == n,
                "one temperature per cell"
            );
            let k = s / SUBSTEPS_PER_MONTH;
            let (free, insolation) = (&self.free_albedo[k], &insolation_w_m2[k]);
            for i in 0..n {
                let mean = 0.5 * (start[i] + next[i]);
                let own = p.ice_fraction(self.ocean[i], mean - lapse * self.elevation_m[i]);
                let f = if self.ocean[i] {
                    // A shift takes ice from a sea but adds none (ticket
                    // M4-31).
                    let surface = (mean + shift_k[i]) - lapse * self.elevation_m[i];
                    p.ice_fraction(true, surface).min(own)
                } else {
                    // Land keeps the snow of its own sub-step (ticket
                    // M4-51).
                    own
                };
                let albedo = (1.0 - f) * free[i] + f * self.snow_albedo[i];
                sum[i] += insolation[i] * (1.0 - albedo);
            }
        }
        sum.iter().map(|s| s / YEAR_SUBSTEPS as f64).collect()
    }

    /// Checks that each month of `insolation_w_m2` has one value per cell.
    pub(crate) fn check_months(&self, insolation_w_m2: &[Vec<f64>; MONTHS]) {
        for (k, month) in insolation_w_m2.iter().enumerate() {
            assert_eq!(
                month.len(),
                self.len(),
                "month {} of the insolation needs one value per cell",
                k + 1
            );
        }
    }
}

/// The balance step (module documentation, "The periodic state") of the
/// energy balance `balance` after a year from `start` to `temperature_k`,
/// in place, whose sub-steps started at the sea-level temperatures
/// `substeps` ([`YEAR_SUBSTEPS`] in order) under `insolation_w_m2`: from
/// `δ = 0`, `δ ← K⁻¹ [w (y − x) + a (S(T + δ) − S(T))]` with `K` the
/// matrix of the multigrid `annual` (the annual operator of the model,
/// `B a + D L` for the energy balance), solved by the conjugate gradient
/// method if `symmetric` and BiCGSTAB otherwise, both preconditioned by
/// `annual`, until no cell's `δ` changes by more than
/// [`BALANCE_TOLERANCE_K`] or after [`BALANCE_ITERATIONS`] solves; then
/// `temperature_k += δ`. The ocean cells whose sea freezes over in the
/// year, below `T_f` ([`EnergyBalance::held_by_ice`]), are held: `δ = 0`
/// there, the others solved with them held (their rows and columns taken
/// out of `K`, which still preconditions through `annual`).
/// Returns the solves made (0 where nothing drifted).
pub(crate) fn balance_step(
    balance: &EnergyBalance,
    (annual, symmetric): (&Multigrid, bool),
    start: &[f64],
    temperature_k: &mut [f64],
    substeps: &[Vec<f64>],
    insolation_w_m2: &[Vec<f64>; MONTHS],
) -> u32 {
    let drift = balance.drift(start, temperature_k);
    balance_step_from_drift(
        balance,
        (annual, symmetric),
        drift,
        temperature_k,
        substeps,
        insolation_w_m2,
    )
}

/// [`balance_step`] with the year's weighted drift `drift` given (the
/// units of the rows, one per cell; [`EnergyBalance::drift`] there), for a
/// model whose cells hold more than one node: the two layers of the sea
/// surface give the drift of each ocean cell's column, its surface and its
/// air ([`super::sea_surface`], "The mixed layer"; ticket M4-35). The drift
/// of a held cell is taken as 0.
pub(crate) fn balance_step_from_drift(
    balance: &EnergyBalance,
    (annual, symmetric): (&Multigrid, bool),
    mut drift: Vec<f64>,
    temperature_k: &mut [f64],
    substeps: &[Vec<f64>],
    insolation_w_m2: &[Vec<f64>; MONTHS],
) -> u32 {
    let n = balance.len();
    assert_eq!(drift.len(), n, "one drift per cell");
    let held = balance.held_by_ice(temperature_k, substeps);
    for (r, &h) in drift.iter_mut().zip(&held) {
        if h {
            *r = 0.0;
        }
    }
    if drift.iter().all(|&r| r == 0.0) {
        return 0;
    }
    let held_matrix;
    let matrix = if held.iter().any(|&h| h) {
        held_matrix = without_held(annual.matrix(), &held);
        &held_matrix
    } else {
        annual.matrix()
    };
    let areas = balance.areas_sr();
    let mut delta = vec![0.0; n];
    let end = temperature_k.to_vec();
    let base = balance.annual_absorbed_w_m2(substeps, &end, &delta, insolation_w_m2);
    let mut rhs = drift.clone();
    let mut solves = 0;
    while solves < BALANCE_ITERATIONS {
        if solves > 0 {
            let absorbed = balance.annual_absorbed_w_m2(substeps, &end, &delta, insolation_w_m2);
            for i in 0..n {
                rhs[i] = if held[i] {
                    0.0
                } else {
                    drift[i] + areas[i] * (absorbed[i] - base[i])
                };
            }
        }
        let before = delta.clone();
        if symmetric {
            multigrid::conjugate_gradient(
                matrix,
                annual,
                &rhs,
                BALANCE_SOLVER_TOLERANCE,
                SOLVER_MAX_ITERATIONS,
                &mut delta,
            );
        } else {
            // The sea surface's operator (ticket M4-42: its fallbacks).
            multigrid::bicgstab_with_fallbacks(
                (matrix, annual),
                None,
                &rhs,
                (BALANCE_SOLVER_TOLERANCE, [SOLVER_MAX_ITERATIONS; 3]),
                &mut delta,
            );
        }
        for (d, &h) in delta.iter_mut().zip(&held) {
            if h {
                *d = 0.0;
            }
        }
        solves += 1;
        if largest_difference_k(&before, &delta) <= BALANCE_TOLERANCE_K {
            break;
        }
    }
    for (t, d) in temperature_k.iter_mut().zip(&delta) {
        *t += d;
    }
    debug_assert!(temperature_k.iter().all(|t| t.is_finite()));
    solves
}

/// `matrix` with the rows and columns of the cells `held` taken out but
/// for their diagonal: the system of the cells that are not held, those
/// held at 0 (Dirichlet), and for a held cell `δ_i = rhs_i / K_ii`
/// (`rhs_i` = 0 in the balance step). Symmetric where `matrix` is.
pub(crate) fn without_held(matrix: &SparseMatrix, held: &[bool]) -> SparseMatrix {
    let rows: Vec<Vec<(u32, f64)>> = (0..matrix.len())
        .map(|i| {
            let (columns, values) = matrix.row(i);
            if held[i] {
                return Vec::new();
            }
            columns
                .iter()
                .zip(values)
                .filter(|&(&j, _)| !held[j as usize])
                .map(|(&j, &v)| (j, v))
                .collect()
        })
        .collect();
    SparseMatrix::from_rows(matrix.diagonal().to_vec(), &rows)
}

/// The seas under full ice in a year ([`EnergyBalance::frozen_seas`]), or
/// their nodes (with the mixed layer each sea and its air node,
/// [`FrozenSeasons::frozen_nodes`]; ticket M4-38), and their own numbering,
/// for the systems of their partial years (module documentation, "The
/// partial years"; ticket M4-32). Its "cells" are the nodes of the state.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct FrozenSeas {
    /// The frozen cells (nodes), in index order.
    cells: Vec<usize>,
    /// The number of each cell (node) among the frozen ones, [`NOT_FROZEN`]
    /// where it is not frozen.
    local: Vec<u32>,
}

impl FrozenSeas {
    /// The cells where `frozen` is true, numbered in index order.
    pub(crate) fn new(frozen: &[bool]) -> Self {
        let mut cells = Vec::new();
        let mut local = vec![NOT_FROZEN; frozen.len()];
        for (i, &f) in frozen.iter().enumerate() {
            if f {
                // At most `kuniumi_sphere::MAX_CELLS` cells and as many air
                // nodes, below u32::MAX.
                local[i] = cells.len() as u32;
                cells.push(i);
            }
        }
        Self { cells, local }
    }

    /// The number of frozen seas.
    pub(crate) fn len(&self) -> usize {
        self.cells.len()
    }

    /// Whether no sea is frozen.
    pub(crate) fn is_empty(&self) -> bool {
        self.cells.is_empty()
    }

    /// The frozen cells, in index order.
    pub(crate) fn cells(&self) -> &[usize] {
        &self.cells
    }

    /// The number of cell `i` among the frozen seas, none if it is not
    /// frozen.
    pub(crate) fn local(&self, i: usize) -> Option<usize> {
        let l = self.local[i];
        (l != NOT_FROZEN).then_some(l as usize)
    }

    /// The rows and columns of the frozen seas of `matrix` (one row per
    /// cell), in their numbering: the system of the frozen seas with the
    /// other cells' values fixed (Dirichlet), whose entries towards them
    /// belong to the right-hand side. Symmetric where `matrix` is.
    pub(crate) fn rows_of(&self, matrix: &SparseMatrix) -> SparseMatrix {
        let diagonal = self.cells.iter().map(|&i| matrix.diagonal()[i]).collect();
        let rows: Vec<Vec<(u32, f64)>> = self
            .cells
            .iter()
            .map(|&i| {
                let (columns, values) = matrix.row(i);
                columns
                    .iter()
                    .zip(values)
                    .filter_map(|(&j, &v)| {
                        let l = self.local[j as usize];
                        (l != NOT_FROZEN).then_some((l, v))
                    })
                    .collect()
            })
            .collect();
        SparseMatrix::from_rows(diagonal, &rows)
    }
}

/// One sub-step of the frozen seas alone ([`EnergyBalance::frozen_substep`]).
#[derive(Clone, Copy, Debug)]
pub(crate) struct FrozenStep<'a> {
    /// The month, 0 to 11.
    pub(crate) month: usize,
    /// The month's insolation (W/m², one per cell).
    pub(crate) insolation_w_m2: &'a [f64],
    /// Every node's temperature (K) at the sub-step's start and at its end:
    /// each cell's sea-level temperature, and with the mixed layer then the
    /// air nodes (ticket M4-38; [`FrozenSeasons::frozen_nodes`]); the frozen
    /// nodes' entries are not read.
    pub(crate) around_k: (&'a [f64], &'a [f64]),
    /// A guess of the frozen nodes' end (K, in their order), whose pieces
    /// start the Newton iteration where they differ from the start's.
    pub(crate) guess: Option<&'a [f64]>,
}

/// A model whose frozen seas run partial years ([`run_partial_years`]; module
/// documentation, "The partial years"): the energy balance (ticket M4-32)
/// and the sea surface (`SeaSurfaceModel::frozen_substep`, ticket M4-33),
/// with the mixed layer too (ticket M4-38). Its state holds one node per
/// cell, in index order, and with the mixed layer the air nodes after them.
pub(crate) trait FrozenSeasons {
    /// The model's energy balance, which says which seas are frozen.
    fn energy_balance(&self) -> &EnergyBalance;
    /// The nodes of the state that run the partial years of the frozen seas
    /// `frozen` (one flag per cell), one flag per node: the seas themselves
    /// where the state holds one node per cell (the energy balance, the
    /// single layer of the sea surface); with the mixed layer each sea and
    /// the air node above it (ticket M4-38).
    fn frozen_nodes(&self, frozen: &[bool]) -> Vec<bool> {
        frozen.to_vec()
    }
    /// The hierarchy that preconditions the frozen sub-steps of the frozen
    /// nodes `frozen` ([`EnergyBalance::frozen_hierarchy`]).
    fn frozen_hierarchy(&self, frozen: &FrozenSeas) -> Multigrid;
    /// One sub-step of the frozen nodes alone
    /// ([`EnergyBalance::frozen_substep`]).
    fn frozen_substep(
        &self,
        frozen: &FrozenSeas,
        systems: (&Multigrid, &mut Option<Multigrid>),
        step: FrozenStep<'_>,
        values: &mut [f64],
    ) -> (u32, bool);
    /// Solves `matrix δ = rhs` (the annual operator with the frozen seas
    /// held, [`without_held`]) from `δ = 0` into `response`, preconditioned
    /// by the multigrid `annual` of the annual operator, as the balance step
    /// solves.
    fn solve_annual(
        &self,
        matrix: &SparseMatrix,
        annual: &Multigrid,
        rhs: &[f64],
        response: &mut [f64],
    );
    /// The other nodes' answer to a change `change_k` (K, one per node, 0
    /// but at the frozen nodes) of the frozen nodes' annual means, with the
    /// model's annual operator of the cells in the multigrid `annual` and
    /// `others`, that operator with the frozen seas `frozen` (one flag per
    /// cell) held: the shift of each node, 0 at the frozen nodes. Where the
    /// state holds one node per cell [`frozen_answer`]; with the mixed layer
    /// that of the change of the seas' air nodes, each air node shifted with
    /// its cell (ticket M4-38).
    fn answer(
        &self,
        (others, annual): (&SparseMatrix, &Multigrid),
        frozen: &[bool],
        change_k: &[f64],
    ) -> Vec<f64> {
        frozen_answer(self, (others, annual), frozen, change_k)
    }
}

impl FrozenSeasons for EnergyBalance {
    fn energy_balance(&self) -> &EnergyBalance {
        self
    }

    fn frozen_hierarchy(&self, frozen: &FrozenSeas) -> Multigrid {
        EnergyBalance::frozen_hierarchy(self, frozen)
    }

    fn frozen_substep(
        &self,
        frozen: &FrozenSeas,
        systems: (&Multigrid, &mut Option<Multigrid>),
        step: FrozenStep<'_>,
        values: &mut [f64],
    ) -> (u32, bool) {
        EnergyBalance::frozen_substep(self, frozen, systems, step, values)
    }

    fn solve_annual(
        &self,
        matrix: &SparseMatrix,
        annual: &Multigrid,
        rhs: &[f64],
        response: &mut [f64],
    ) {
        multigrid::conjugate_gradient(
            matrix,
            annual,
            rhs,
            BALANCE_SOLVER_TOLERANCE,
            SOLVER_MAX_ITERATIONS,
            response,
        );
    }
}

/// The other cells' answer to a change `change_k` (K, one per cell, 0 but
/// at the frozen seas) of the frozen seas' annual means (module
/// documentation, "The partial years"): the shift `δ'` of the others that
/// solves `K_oo δ' = −K_oh Δh`, with `K` the model's annual operator (the
/// matrix of the multigrid `annual`, whose rows of the other cells give
/// `K_oh Δh`) and `others` that operator with the frozen seas `frozen`
/// held ([`without_held`]), solved by the model as the balance step
/// solves: the steady answer of the others' annual means. 0 at the frozen
/// seas, and everywhere where nothing changed.
pub(crate) fn frozen_answer<M: FrozenSeasons + ?Sized>(
    model: &M,
    (others, annual): (&SparseMatrix, &Multigrid),
    frozen: &[bool],
    change_k: &[f64],
) -> Vec<f64> {
    let n = frozen.len();
    let mut coupled = vec![0.0; n];
    annual.matrix().apply(change_k, &mut coupled);
    let rhs: Vec<f64> = (0..n)
        .map(|i| if frozen[i] { 0.0 } else { -coupled[i] })
        .collect();
    let mut response = vec![0.0; n];
    if rhs.iter().any(|&r| r != 0.0) {
        model.solve_annual(others, annual, &rhs, &mut response);
        for (r, &f) in response.iter_mut().zip(frozen) {
            if f {
                *r = 0.0;
            }
        }
    }
    response
}

/// The partial years of the frozen seas of `model` (module documentation,
/// "The partial years"; ticket M4-32) after a year whose sub-steps started
/// at `substeps` ([`YEAR_SUBSTEPS`] in order) and which ended at `end` (K,
/// the model's state: sea level, and with the mixed layer the air nodes),
/// under `insolation_w_m2`, and whose balance step and damping gave the
/// next start `next` (K, in place), with the multigrid `annual` of the
/// model's annual operator. The seas under full ice in the year
/// ([`EnergyBalance::frozen_seas`]), their nodes
/// ([`FrozenSeasons::frozen_nodes`]; with the mixed layer each sea and its
/// air, ticket M4-38), run up to [`PARTIAL_YEARS`] years alone, from their
/// stepped start `next`, each sub-step a frozen sub-step with the other
/// nodes on their stepped cycle (the year's record shifted by their step,
/// `next − end`); after each the other nodes answer the frozen nodes'
/// change of annual mean from their stepped cycle
/// ([`FrozenSeasons::answer`]) and shift their cycle by it; the years stop
/// after the first whose largest change of a frozen sea's annual mean (its
/// node of the cell) is at most [`PERIODIC_TOLERANCE_K`], or after the
/// first whose change of the frozen nodes is a slow mode along the one
/// before ([`slow_mode`]; ticket M4-34), whose partial years left are then
/// taken at once along it: the frozen nodes' cycle moved on by `F` times its
/// change in the partial year and the others' shift by `F` times their
/// answer. `next` becomes the frozen nodes' end of their last partial year
/// (moved on along the slow mode) and the others' shifted end, unless the
/// partial years swing against those of the counted year before
/// (`history`, [`PartialYearsHistory::after`]; ticket M4-39), which undoes
/// them: `next` is then left as it came, bit for bit, and the run takes no
/// more. Returns the partial years run, undone or not: 0 where no sea is
/// frozen (the history forgets the year before) or the history has
/// stopped them, `next` unchanged.
pub(crate) fn run_partial_years<M: FrozenSeasons + ?Sized>(
    model: &M,
    annual: &Multigrid,
    (substeps, end): (&[Vec<f64>], &[f64]),
    next: &mut [f64],
    insolation_w_m2: &[Vec<f64>; MONTHS],
    history: &mut PartialYearsHistory,
) -> u32 {
    if history.stopped() {
        return 0;
    }
    let mask = model.energy_balance().frozen_seas(end, substeps);
    // The frozen nodes: the frozen seas, and with the mixed layer their air.
    let frozen = FrozenSeas::new(&model.frozen_nodes(&mask));
    if frozen.is_empty() {
        history.forget();
        return 0;
    }
    let n = mask.len();
    let nodes = end.len();
    assert!(
        next.len() == nodes && nodes >= n,
        "one temperature per node at the end and the next start"
    );
    // The next start as the balance step and its damping gave it, which a
    // swing restores (ticket M4-39).
    let stepped_next = next.to_vec();
    let m = frozen.len();
    let hierarchy = model.frozen_hierarchy(&frozen);
    let others = without_held(annual.matrix(), &mask);
    // Each node's shift of the year's record by its step (0 where it is
    // held), and the frozen nodes' cycle: the starts of their sub-steps and
    // the end of their last year, from the year's shifted record.
    let mut shift: Vec<f64> = next.iter().zip(end).map(|(t, e)| t - e).collect();
    let stepped = |values: &[f64]| -> Vec<f64> {
        frozen
            .cells()
            .iter()
            .map(|&i| values[i] + shift[i])
            .collect()
    };
    let mut cycle: Vec<Vec<f64>> = substeps
        .iter()
        .map(|s| stepped(s))
        .chain(core::iter::once(stepped(end)))
        .collect();
    let (mut around_start, mut around_end) = (vec![0.0; nodes], vec![0.0; nodes]);
    let mut years = 0;
    // Whether the partial years settled: a change within the tolerance, or
    // the slow mode, before PARTIAL_YEARS ran out (ticket M4-39).
    let mut settled = false;
    // The frozen nodes' change of annual mean in the partial year before, in
    // their order, for the slow mode.
    let mut last: Option<Vec<f64>> = None;
    while years < PARTIAL_YEARS {
        years += 1;
        let mut values = cycle[YEAR_SUBSTEPS].clone();
        let mut new_cycle = Vec::with_capacity(YEAR_SUBSTEPS + 1);
        new_cycle.push(values.clone());
        let mut system = None;
        for s in 0..YEAR_SUBSTEPS {
            let month = s / SUBSTEPS_PER_MONTH;
            if s % SUBSTEPS_PER_MONTH == 0 {
                system = None;
            }
            let record_end = substeps.get(s + 1).map_or(end, |v| v.as_slice());
            for i in 0..nodes {
                around_start[i] = substeps[s][i] + shift[i];
                around_end[i] = record_end[i] + shift[i];
            }
            let guess: Vec<f64> = (0..m)
                .map(|l| values[l] + (cycle[s + 1][l] - cycle[s][l]))
                .collect();
            model.frozen_substep(
                &frozen,
                (&hierarchy, &mut system),
                FrozenStep {
                    month,
                    insolation_w_m2: &insolation_w_m2[month],
                    around_k: (&around_start, &around_end),
                    guess: Some(&guess),
                },
                &mut values,
            );
            new_cycle.push(values.clone());
        }
        // The change of each frozen node's annual mean, the trapezoid of the
        // year's sub-steps; the largest of the frozen seas' (the nodes of the
        // cells).
        let annual_mean = |c: &[Vec<f64>], l: usize| {
            let mut sum = 0.0;
            for s in 0..YEAR_SUBSTEPS {
                sum += 0.5 * (c[s][l] + c[s + 1][l]);
            }
            sum / YEAR_SUBSTEPS as f64
        };
        let mut change = vec![0.0; nodes];
        let mut ours = Vec::with_capacity(m);
        let mut largest = 0.0_f64;
        for (l, &i) in frozen.cells().iter().enumerate() {
            let d = annual_mean(&new_cycle, l) - annual_mean(&cycle, l);
            change[i] = d;
            ours.push(d);
            if i < n && d.abs() > largest {
                largest = d.abs();
            }
        }
        // The slow mode (ticket M4-34): the partial years left taken at once
        // along this change, the frozen nodes' cycle moved on by `F` times
        // its change and the others' shift by `F` times the answer.
        let step = match &last {
            Some(before) if largest > PERIODIC_TOLERANCE_K => {
                slow_mode(&ours, before, PARTIAL_YEARS - years)
            }
            _ => None,
        };
        if let Some(f) = step {
            for (new, old) in new_cycle.iter_mut().zip(&cycle) {
                for (v, o) in new.iter_mut().zip(old) {
                    *v += f * (*v - o);
                }
            }
        }
        cycle = new_cycle;
        let answer = model.answer((&others, annual), &mask, &change);
        // 1 exactly where there is no step, which leaves the shift as `+= a`.
        let scale = 1.0 + step.unwrap_or(0.0);
        for (s, a) in shift.iter_mut().zip(&answer) {
            *s += scale * a;
        }
        if largest <= PERIODIC_TOLERANCE_K || step.is_some() {
            settled = true;
            break;
        }
        last = Some(ours);
    }
    for i in 0..nodes {
        next[i] = match frozen.local(i) {
            Some(l) => cycle[YEAR_SUBSTEPS][l],
            None => end[i] + shift[i],
        };
    }
    // The swing (ticket M4-39): the displacement of the cells by these
    // partial years against that of the counted year before.
    let moved: Vec<f64> = (0..n).map(|i| next[i] - stepped_next[i]).collect();
    if history.after(settled, moved) {
        next.copy_from_slice(&stepped_next);
    }
    debug_assert!(next.iter().all(|t| t.is_finite()));
    years
}

/// What a run of years remembers of the partial years of its frozen seas
/// from one counted year to the next (module documentation, "The swing";
/// ticket M4-39): the displacement of the cells by the last counted year's
/// partial years where they did not settle, and whether the run takes no
/// more. One for each run of [`periodic_run`] and of the coupled loop
/// (`coupling::coupled_run`).
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct PartialYearsHistory {
    /// The displacement of each cell's temperature (K, one per cell in
    /// index order: the sea-level temperatures, with the mixed layer the
    /// surfaces) by the partial years of the counted year before (the next
    /// start after them less before them), where they ran all
    /// [`PARTIAL_YEARS`] without settling; none where they settled or did
    /// not run.
    unsettled: Option<Vec<f64>>,
    /// Whether the partial years swung, after which the run takes none.
    stopped: bool,
}

impl PartialYearsHistory {
    /// The history of a run before its first counted year.
    pub(crate) fn new() -> Self {
        Self::default()
    }

    /// Whether the run takes no more partial years.
    pub(crate) fn stopped(&self) -> bool {
        self.stopped
    }

    /// A counted year that ran no partial years (no sea under full ice): the
    /// counted year before is forgotten, its displacement no longer the one
    /// before.
    pub(crate) fn forget(&mut self) {
        self.unsettled = None;
    }

    /// After a counted year's partial years, which `settled` (a change of
    /// the frozen seas within the tolerance, or the slow mode, before
    /// [`PARTIAL_YEARS`] ran out) or not, and which moved the cells by
    /// `moved` (K, one per cell): whether they swing ([`swings`]) against
    /// the displacement of the counted year before, both unsettled, so that
    /// the caller undoes them, and the history then stops; otherwise it
    /// keeps `moved` where they did not settle and forgets where they did.
    pub(crate) fn after(&mut self, settled: bool, moved: Vec<f64>) -> bool {
        if settled {
            self.unsettled = None;
            return false;
        }
        if self
            .unsettled
            .as_deref()
            .is_some_and(|before| swings(&moved, before))
        {
            self.unsettled = None;
            self.stopped = true;
            return true;
        }
        self.unsettled = Some(moved);
        false
    }
}

/// Whether the displacement `moved` of the cells by a counted year's partial
/// years swings against `before`, that of the counted year before (K, one
/// per cell; module documentation, "The swing"; ticket M4-39): it turns
/// against it, `⟨moved, before⟩ < 0`, and is at least as large,
/// `⟨moved, moved⟩ ≥ ⟨before, before⟩` (the plain inner products over the
/// cells in index order), a swing that does not die down; never against a
/// displacement of 0.
pub(crate) fn swings(moved: &[f64], before: &[f64]) -> bool {
    debug_assert_eq!(moved.len(), before.len(), "one displacement per cell");
    let (mut mm, mut bb, mut mb) = (0.0, 0.0, 0.0);
    for (m, b) in moved.iter().zip(before) {
        mm += m * m;
        bb += b * b;
        mb += m * b;
    }
    bb > 0.0 && mb < 0.0 && mm >= bb
}

/// The step along the slow mode of the partial years (module
/// documentation, "The slow mode"; ticket M4-34): where the change
/// `change` of the frozen seas' annual means (K, in their order) and the
/// one before, `last`, have a cosine of at least [`PARTIAL_YEARS_COSINE`]
/// and a ratio `λ = ⟨change, last⟩ / ⟨last, last⟩` of at least
/// [`PARTIAL_YEARS_RATIO`] (the plain inner product over the frozen seas
/// in order), the factor `F = Σ_{k=1}^{left} min(λ, 1)^k` by which the
/// `left` partial years left move the state on along `change`, each
/// `min(λ, 1)` times the one before (0 where none is left); none where the
/// changes are less parallel, fall faster or one of them is 0.
pub(crate) fn slow_mode(change: &[f64], last: &[f64], left: u32) -> Option<f64> {
    match compare(change, last) {
        (Some(cosine), Some(ratio))
            if cosine >= PARTIAL_YEARS_COSINE && ratio >= PARTIAL_YEARS_RATIO =>
        {
            let lambda = if ratio < 1.0 { ratio } else { 1.0 };
            let (mut sum, mut power) = (0.0, 1.0);
            for _ in 0..left {
                power *= lambda;
                sum += power;
            }
            Some(sum)
        }
        _ => None,
    }
}

/// Whether a year that settled with the change `change_k` (K) at the
/// tolerance `tolerance_k` (K) and whose final extrapolation was refused is
/// tried again at the next year that settles (module documentation, "The
/// extrapolation"; tickets M4-32 and M4-34): where its change exceeds
/// `tolerance_k × (1 − EXTRAPOLATION_RATIO) / EXTRAPOLATION_RATIO`. Below,
/// an extrapolation the run accepts (a ratio of at most
/// [`EXTRAPOLATION_RATIO`]) moves the start by at most 9 times the start's
/// change, which near the periodic state is about the year's change
/// `change_k` of its monthly means (the change of the start is the step's,
/// the damping's and the partial years', which `change_k` does not bound
/// exactly), so it could hardly move the state by the tolerance; and a year
/// that repeats the one before (a change of 0), the periodic state itself,
/// is never tried again. Both drivers take it ([`periodic_run`] and the
/// coupled loop, `coupling::coupled_run`).
pub(crate) fn worth_another_try(change_k: f64, tolerance_k: f64) -> bool {
    change_k > tolerance_k * (1.0 - EXTRAPOLATION_RATIO) / EXTRAPOLATION_RATIO
}

/// A model of the seasons that [`periodic_run`] runs to a periodic state:
/// the energy balance, and the energy balance with the ocean's currents and
/// upwelling ([`super::sea_surface::SeaSurfaceModel`], ticket M4-05).
pub(crate) trait Seasons {
    /// The model's annual operator, the warm start's and the balance
    /// step's, as its multigrid: built once for a run.
    fn annual(&self) -> Multigrid;
    /// The warm start of the first year, with the annual operator `annual`.
    fn start(&self, annual: &Multigrid, insolation_w_m2: &[Vec<f64>; MONTHS]) -> Vec<f64>;
    /// Month `month` (0 to 11) from `temperature_k`, in place; its mean.
    /// The temperatures at the start of its sub-steps are copied into
    /// `starts` ([`SUBSTEPS_PER_MONTH`] of them; none if it is empty).
    fn step_month(
        &self,
        month: usize,
        temperature_k: &mut [f64],
        insolation_w_m2: &[f64],
        starts: &mut [Vec<f64>],
    ) -> Vec<f64>;
    /// The balance step of the state `temperature_k` at the end of a year
    /// that started at `start` and whose sub-steps started at `substeps`
    /// ([`YEAR_SUBSTEPS`] in order), with the annual operator `annual`.
    fn balance_year(
        &self,
        annual: &Multigrid,
        start: &[f64],
        temperature_k: &mut [f64],
        substeps: &[Vec<f64>],
        insolation_w_m2: &[Vec<f64>; MONTHS],
    );
    /// The monthly-mean surface temperature that the model reports for
    /// month `month` (0 to 11) of the monthly-mean sea-level temperatures
    /// `sea_level_k` under the month's insolation `insolation_w_m2`
    /// ([`EnergyBalance::month_surface_temperature_k`]).
    fn surface_k(&self, month: usize, sea_level_k: &[f64], insolation_w_m2: &[f64]) -> Vec<f64>;
    /// The partial years of the model's frozen seas ([`run_partial_years`])
    /// after a year whose sub-steps started at `record.0` and which ended at
    /// `record.1`, on the next start `next` that its balance step and
    /// damping gave, in place, with the run's `history` of them (ticket
    /// M4-39); the partial years run. None by default, for
    /// a model without a frozen sub-step (the tests' own models; the energy
    /// balance and the sea surface run theirs, tickets M4-32 and M4-33).
    fn partial_years(
        &self,
        _annual: &Multigrid,
        _record: (&[Vec<f64>], &[f64]),
        _next: &mut [f64],
        _insolation_w_m2: &[Vec<f64>; MONTHS],
        _history: &mut PartialYearsHistory,
    ) -> u32 {
        0
    }
    /// The nodes of the state that hold the sea ice's thickness (the sea
    /// surface's ice nodes; [`super::sea_surface`], "The ice's thickness";
    /// ticket M4-70), whose year's end a run requires to settle as its
    /// monthly means; none by default.
    fn ice_nodes(&self) -> core::ops::Range<usize> {
        0..0
    }
}

impl Seasons for EnergyBalance {
    fn annual(&self) -> Multigrid {
        self.annual_multigrid()
    }

    fn start(&self, annual: &Multigrid, insolation_w_m2: &[Vec<f64>; MONTHS]) -> Vec<f64> {
        self.warm_start_with(annual, insolation_w_m2)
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
        self.balance(annual, start, temperature_k, substeps, insolation_w_m2);
    }

    fn surface_k(&self, month: usize, sea_level_k: &[f64], insolation_w_m2: &[f64]) -> Vec<f64> {
        self.month_surface_temperature_k(month, sea_level_k, insolation_w_m2)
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
}

/// The periodic state of `model` under the monthly-mean insolation
/// `insolation_w_m2` (module documentation, "The periodic state"): from
/// `start_k`, or the model's warm start if none, whole years until no
/// monthly mean changes by more than `tolerance_k` from the year before or
/// `max_years` have run, with the balance step after each year if `step`,
/// its damping and the extrapolation of the year's change, and the final
/// extrapolation, which may add a year after the first that settles
/// (module documentation, "The extrapolation"; ticket M4-29). Returns the
/// last year (or, where the run settled before its final extrapolation and
/// did not settle again, the year that settled) and the state (K, sea
/// level) at its start.
pub(crate) fn periodic_run<S: Seasons>(
    model: &S,
    insolation_w_m2: &[Vec<f64>; MONTHS],
    start_k: Option<Vec<f64>>,
    step: bool,
    tolerance_k: f64,
    max_years: u32,
) -> (Temperature, Vec<f64>) {
    let annual = model.annual();
    let mut temperature_k = match start_k {
        Some(t) => t,
        None => model.start(&annual, insolation_w_m2),
    };
    let mut previous: Option<[Vec<f64>; MONTHS]> = None;
    let mut damping = StepDamping::new(temperature_k.len());
    let mut extrapolation = Extrapolation::new();
    // The run's partial years from one counted year to the next (ticket
    // M4-39).
    let mut partial = PartialYearsHistory::new();
    // The year that settled, kept after its final extrapolation or its
    // refusal, and the refusals.
    let mut settled = None;
    let mut refused = 0;
    // The temperatures at the start of the year's sub-steps, for the step.
    let mut substeps = year_substeps(step);
    // The sea ice's thickness at the end of the year before (ticket M4-70).
    let ice = model.ice_nodes();
    let mut previous_ice: Option<Vec<f64>> = None;
    let mut years = 0;
    let result = |means: [Vec<f64>; MONTHS], years, change_k, converged| {
        let surface_k =
            core::array::from_fn(|k| model.surface_k(k, &means[k], &insolation_w_m2[k]));
        Temperature {
            sea_level_k: means,
            surface_k,
            years,
            change_k,
            converged,
        }
    };
    loop {
        years += 1;
        let start = temperature_k.clone();
        let means: [Vec<f64>; MONTHS] = core::array::from_fn(|k| {
            model.step_month(
                k,
                &mut temperature_k,
                &insolation_w_m2[k],
                month_substeps(&mut substeps, k),
            )
        });
        let change_k = match &previous {
            None => f64::INFINITY,
            Some(last) => largest_change_k(last, &means),
        };
        let change_k = ice_change_k(
            change_k,
            previous_ice.as_deref(),
            &temperature_k[ice.clone()],
        );
        if !ice.is_empty() {
            previous_ice = Some(temperature_k[ice.clone()].to_vec());
        }
        let converged = change_k <= tolerance_k;
        // The final extrapolation (module documentation, "The
        // extrapolation"): the year that settles is stepped once more and,
        // if its change and the one before allow it, extrapolated, and the
        // run goes on for another year.
        let finish = converged && step && years < max_years && extrapolation.can_finish();
        if (converged || years >= max_years) && !finish {
            // A run that settled before its final extrapolation and does
            // not settle again within `max_years` returns the year that
            // settled.
            if let (false, Some(kept)) = (converged, settled.take()) {
                return kept;
            }
            return (result(means, years, change_k, converged), start);
        }
        if step {
            let end = temperature_k.clone();
            model.balance_year(
                &annual,
                &start,
                &mut temperature_k,
                &substeps,
                insolation_w_m2,
            );
            damping.apply(&start, &end, &mut temperature_k);
            model.partial_years(
                &annual,
                (&substeps, &end),
                &mut temperature_k,
                insolation_w_m2,
                &mut partial,
            );
            if !finish {
                extrapolation.apply(&start, &mut temperature_k);
            } else if extrapolation.finish(&start, &mut temperature_k) {
                settled = Some((result(means.clone(), years, change_k, converged), start));
            } else if refused + 1 < FINAL_EXTRAPOLATION_TRIES
                && worth_another_try(change_k, tolerance_k)
            {
                // Refused (ticket M4-32): the year is kept, its start
                // extrapolated as any year's, and the next year that settles
                // tried again; not a year whose change is too small for an
                // extrapolation to matter (ticket M4-34), nor one that
                // repeats the one before, the periodic state itself.
                refused += 1;
                settled = Some((
                    result(means.clone(), years, change_k, converged),
                    start.clone(),
                ));
                extrapolation.apply(&start, &mut temperature_k);
            } else {
                return (result(means, years, change_k, converged), start);
            }
        }
        previous = Some(means);
    }
}

/// The buffer of the temperatures at the start of a year's sub-steps
/// ([`YEAR_SUBSTEPS`] vectors, filled by the months), or none (empty) if
/// `step` is false, for a run without the balance step.
pub(crate) fn year_substeps(step: bool) -> Vec<Vec<f64>> {
    if step {
        vec![Vec::new(); YEAR_SUBSTEPS]
    } else {
        Vec::new()
    }
}

/// The part of the buffer `substeps` ([`year_substeps`]) from month
/// `month` (0 to 11) on: the month's [`SUBSTEPS_PER_MONTH`] vectors, which
/// it records, and those of the later months, the year before's starts
/// (ticket M4-30); or none if the buffer is empty.
pub(crate) fn month_substeps(substeps: &mut [Vec<f64>], month: usize) -> &mut [Vec<f64>] {
    if substeps.is_empty() {
        substeps
    } else {
        &mut substeps[month * SUBSTEPS_PER_MONTH..]
    }
}

/// Checks that `starts`, the buffer of a month's sub-steps and the year's
/// later ones, holds none or a positive multiple of [`SUBSTEPS_PER_MONTH`]
/// vectors, at most [`YEAR_SUBSTEPS`].
pub(crate) fn check_starts(starts: &[Vec<f64>]) {
    assert!(
        starts.len() % SUBSTEPS_PER_MONTH == 0 && starts.len() <= YEAR_SUBSTEPS,
        "a month records none or its {SUBSTEPS_PER_MONTH} sub-steps and the year's later ones, \
         got {}",
        starts.len()
    );
}

/// The prediction of the end of sub-step `step` of a month from its start
/// `temperature_k` (K, sea level) by the year before (module
/// documentation, "Time stepping"; ticket M4-30): `T + (T'_{s+1} − T'_s)`
/// with `T'_s` and `T'_{s+1}` the year before's starts of this sub-step and
/// the next in `starts` (the record from the month on, [`month_substeps`],
/// read before the month overwrites them), cell by cell; none where the
/// record does not hold both with one value per cell (a run's first year,
/// whose record is empty, and the year's last sub-step, whose end is not
/// recorded).
pub(crate) fn year_before(
    starts: &[Vec<f64>],
    step: usize,
    temperature_k: &[f64],
) -> Option<Vec<f64>> {
    let n = temperature_k.len();
    match (starts.get(step), starts.get(step + 1)) {
        (Some(this), Some(next)) if this.len() == n && next.len() == n => Some(
            temperature_k
                .iter()
                .zip(this.iter().zip(next))
                .map(|(t, (a, b))| t + (b - a))
                .collect(),
        ),
        _ => None,
    }
}

/// The damping of the balance step of each cell (module documentation,
/// "The periodic state"): a cell whose drift over a year turns against the
/// drift of the year before and is at least as large has its shift halved
/// from then on, at most [`STEP_DAMPING_HALVINGS`] times, and a cell whose
/// drift keeps its sign has its factor doubled again, up to 1. The coupled
/// loop, once accelerated, releases it ([`StepDamping::apply_released`];
/// ticket M4-56).
pub(crate) struct StepDamping {
    /// The factor of each cell's shift, 1 to `2^−STEP_DAMPING_HALVINGS`.
    factor: Vec<f64>,
    /// Each cell's drift of the year before (K), none before the first.
    drift_k: Option<Vec<f64>>,
}

impl StepDamping {
    pub(crate) fn new(n: usize) -> Self {
        Self {
            factor: vec![1.0; n],
            drift_k: None,
        }
    }

    /// Updates the factors with the drift of the year from `start` to
    /// `end`, and scales the shift from `end` to `stepped` by them, in
    /// place; a cell whose factor is 1 keeps its shift bit for bit.
    pub(crate) fn apply(&mut self, start: &[f64], end: &[f64], stepped: &mut [f64]) {
        let floor = 1.0 / f64::from(1_u32 << STEP_DAMPING_HALVINGS);
        let drift: Vec<f64> = end.iter().zip(start).map(|(e, s)| e - s).collect();
        if let Some(last) = &self.drift_k {
            for (i, (&d, &l)) in drift.iter().zip(last).enumerate() {
                if d * l < 0.0 && d.abs() >= l.abs() {
                    self.factor[i] = if self.factor[i] > floor {
                        0.5 * self.factor[i]
                    } else {
                        floor
                    };
                } else if d * l > 0.0 {
                    self.factor[i] = if self.factor[i] < 0.5 {
                        2.0 * self.factor[i]
                    } else {
                        1.0
                    };
                }
            }
        }
        self.scale(end, stepped);
        self.drift_k = Some(drift);
    }

    /// Doubles each factor back towards 1, as for a drift that keeps its
    /// sign, whatever the drift, and scales the shift from `end` to
    /// `stepped` by the new factors, in place: the damping released, of the
    /// coupled loop once accelerated, whose drifts run from the
    /// acceleration's start (the `coupling` module's documentation,
    /// "Relaxation"; ticket M4-56). Within [`STEP_DAMPING_HALVINGS`] calls
    /// every factor is 1 and every shift whole, bit for bit; the drift of
    /// the year before is forgotten.
    pub(crate) fn apply_released(&mut self, end: &[f64], stepped: &mut [f64]) {
        for f in &mut self.factor {
            *f = if *f < 0.5 { 2.0 * *f } else { 1.0 };
        }
        self.drift_k = None;
        self.scale(end, stepped);
    }

    /// Scales the shift from `end` to `stepped` by the factors, in place; a
    /// cell whose factor is 1 keeps its shift bit for bit.
    fn scale(&self, end: &[f64], stepped: &mut [f64]) {
        for (i, t) in stepped.iter_mut().enumerate() {
            if self.factor[i] < 1.0 {
                *t = end[i] + self.factor[i] * (*t - end[i]);
            }
        }
    }
}

/// The extrapolation of the changes of the start of the year to their limit
/// (module documentation, "The extrapolation"; ticket M4-29), after the
/// balance step and its damping: the last change of the start, the ratio
/// of the last two, the years still to wait after an extrapolation, and
/// whether the final extrapolation was made.
#[derive(Clone, Debug, Default)]
pub(crate) struct Extrapolation {
    /// The change of the start (K, each cell) of the year before, none
    /// before the first and in the year after an extrapolation.
    last_k: Option<Vec<f64>>,
    /// The ratio of that change to the one before it, none where there was
    /// none or it was 0.
    ratio: Option<f64>,
    /// The comparisons still to pass before the next extrapolation.
    wait: u32,
    /// Whether the final extrapolation was made.
    finished: bool,
}

impl Extrapolation {
    pub(crate) fn new() -> Self {
        Self::default()
    }

    /// After a year from `start` whose step and damping gave the next start
    /// `next` (K, each cell), in place: extrapolates the change
    /// `Δ = next − start` along the year before's where their cosine is at
    /// least [`EXTRAPOLATION_COSINE`], their ratio `λ` lies in
    /// `(0, EXTRAPOLATION_RATIO]` and within [`EXTRAPOLATION_STEADINESS`] of
    /// the ratio the year before, and no wait is left: `next + Δ λ / (1 − λ)`.
    /// A slow mode is extrapolated the same way (ticket M4-57): a cosine of
    /// at least [`SLOW_EXTRAPOLATION_COSINE`], a ratio in
    /// `(EXTRAPOLATION_RATIO, SLOW_EXTRAPOLATION_RATIO]` within
    /// [`SLOW_EXTRAPOLATION_STEADINESS`]` × (1 − λ)` of the ratio the year
    /// before, and no wait left. Returns whether it did; then the next year's
    /// change is kept but not compared, and [`EXTRAPOLATION_WAIT_YEARS`]
    /// comparisons pass before another.
    pub(crate) fn apply(&mut self, start: &[f64], next: &mut [f64]) -> bool {
        let change: Vec<f64> = next.iter().zip(start).map(|(n, s)| n - s).collect();
        if let Some(last) = &self.last_k {
            let (cosine, ratio) = compare(&change, last);
            let steady = match (ratio, self.ratio) {
                (Some(r), Some(before)) => (r - before).abs() <= EXTRAPOLATION_STEADINESS,
                _ => false,
            };
            if let (Some(c), Some(r)) = (cosine, ratio) {
                let ordinary = steady && c >= EXTRAPOLATION_COSINE && in_range(r);
                if self.wait == 0 && (ordinary || slow_mode_of_the_years(c, r, self.ratio)) {
                    to_limit(next, &change, r);
                    self.last_k = None;
                    self.ratio = None;
                    self.wait = EXTRAPOLATION_WAIT_YEARS;
                    return true;
                }
            }
            if self.wait > 0 {
                self.wait -= 1;
            }
            self.ratio = ratio;
        }
        self.last_k = Some(change);
        false
    }

    /// Whether [`finish`](Self::finish) may still extrapolate: once a run,
    /// after a change of the start was kept.
    pub(crate) fn can_finish(&self) -> bool {
        !self.finished && self.last_k.is_some()
    }

    /// The final extrapolation, after the year that settles, from `start`
    /// to the next start `next` that its step and damping gave (K, each
    /// cell), in place: as [`apply`](Self::apply) with the year before's
    /// change, at a cosine of at least [`FINAL_EXTRAPOLATION_COSINE`] and no
    /// steadiness asked, once a run. Returns whether it extrapolated; then,
    /// as after [`apply`](Self::apply), the next year's change is kept but
    /// not compared, and [`EXTRAPOLATION_WAIT_YEARS`] comparisons pass
    /// before another extrapolation.
    pub(crate) fn finish(&mut self, start: &[f64], next: &mut [f64]) -> bool {
        if !self.can_finish() {
            return false;
        }
        let Some(last) = &self.last_k else {
            return false;
        };
        let change: Vec<f64> = next.iter().zip(start).map(|(n, s)| n - s).collect();
        match compare(&change, last) {
            (Some(c), Some(r)) if c >= FINAL_EXTRAPOLATION_COSINE && in_range(r) => {
                to_limit(next, &change, r);
                self.finished = true;
                self.last_k = None;
                self.ratio = None;
                self.wait = EXTRAPOLATION_WAIT_YEARS;
                true
            }
            _ => false,
        }
    }
}

/// The cosine of the changes `change` and `last` and the ratio
/// `⟨change, last⟩ / ⟨last, last⟩`, with the plain inner product over the
/// cells in order; none where a change is 0.
fn compare(change: &[f64], last: &[f64]) -> (Option<f64>, Option<f64>) {
    let (mut cc, mut ll, mut cl) = (0.0, 0.0, 0.0);
    for (c, l) in change.iter().zip(last) {
        cc += c * c;
        ll += l * l;
        cl += c * l;
    }
    let ratio = if ll > 0.0 { Some(cl / ll) } else { None };
    let cosine = if cc > 0.0 && ll > 0.0 {
        Some(cl / (cc * ll).sqrt())
    } else {
        None
    };
    (cosine, ratio)
}

/// Whether a ratio of changes lies in `(0, EXTRAPOLATION_RATIO]`.
fn in_range(ratio: f64) -> bool {
    ratio > 0.0 && ratio <= EXTRAPOLATION_RATIO
}

/// Whether two successive changes of the start of the year at the cosine
/// `cosine` and the ratio `ratio`, after a ratio `before` the year before
/// (none where there was none), follow a slow mode that the extrapolation
/// takes (module documentation, "The extrapolation", "A slow mode"; ticket
/// M4-57): a cosine of at least [`SLOW_EXTRAPOLATION_COSINE`], a ratio `λ`
/// in `(EXTRAPOLATION_RATIO, SLOW_EXTRAPOLATION_RATIO]` and within
/// [`SLOW_EXTRAPOLATION_STEADINESS`]` × (1 − λ)` of `before`.
fn slow_mode_of_the_years(cosine: f64, ratio: f64, before: Option<f64>) -> bool {
    cosine >= SLOW_EXTRAPOLATION_COSINE
        && ratio > EXTRAPOLATION_RATIO
        && ratio <= SLOW_EXTRAPOLATION_RATIO
        && before
            .is_some_and(|b| (ratio - b).abs() <= SLOW_EXTRAPOLATION_STEADINESS * (1.0 - ratio))
}

/// `next + change λ / (1 − λ)`, in place: the limit of a sequence whose
/// changes fall by `λ` each.
fn to_limit(next: &mut [f64], change: &[f64], ratio: f64) {
    let factor = ratio / (1.0 - ratio);
    for (x, c) in next.iter_mut().zip(change) {
        *x += factor * c;
    }
}

/// `T + (T − T_before)` of each cell: the end of a sub-step from `now` if
/// it changes as the sub-step before, from `before` to `now`, did; the
/// guess of the pieces of the next sub-step's Newton iteration (module
/// documentation, "Time stepping").
pub(crate) fn extrapolate(before: &[f64], now: &[f64]) -> Vec<f64> {
    before.iter().zip(now).map(|(b, t)| t + (t - b)).collect()
}

/// The largest `|b − a|` over every month and cell, in order.
pub(crate) fn largest_change_k(a: &[Vec<f64>; MONTHS], b: &[Vec<f64>; MONTHS]) -> f64 {
    let mut largest = 0.0_f64;
    for (x, y) in a.iter().zip(b) {
        let d = largest_difference_k(x, y);
        if d > largest {
            largest = d;
        }
    }
    largest
}

/// The change of a year, `change_k` (K, its monthly means'), with the sea
/// ice's thickness (ticket M4-70): the larger of it and the largest change of
/// the ice nodes from the year before's end `last` to the year's end `end`
/// (K; none before the second year, and `change_k` itself, bit for bit,
/// without ice nodes).
pub(crate) fn ice_change_k(change_k: f64, last: Option<&[f64]>, end: &[f64]) -> f64 {
    match last {
        Some(last) if !end.is_empty() => {
            let ice = largest_difference_k(last, end);
            if ice > change_k { ice } else { change_k }
        }
        _ => change_k,
    }
}

/// The largest `|b_i − a_i|`, in order.
pub(crate) fn largest_difference_k(a: &[f64], b: &[f64]) -> f64 {
    let mut largest = 0.0_f64;
    for (u, v) in a.iter().zip(b) {
        let d = (v - u).abs();
        if d > largest {
            largest = d;
        }
    }
    largest
}

/// The periodic monthly temperature of the surface `heights_m` (m, one per
/// cell of `grid`, on the datum of `sea_level_m`) of the planet `params`
/// (valid): the insolation of [`monthly_insolation`] and the parameters of
/// [`EnergyBalanceParams::for_planet`]. About 10 s for Earth on 40,000
/// cells (7 years, release; ticket M4-15). A planet with little heat
/// transport on a fine grid may still come back unconverged after
/// [`MAX_YEARS`] ([`Temperature::converged`]; module documentation, "The
/// periodic state").
pub fn monthly_temperature(
    params: &PlanetParams,
    grid: &SphereGrid,
    heights_m: &[f64],
    sea_level_m: f64,
) -> Temperature {
    monthly_temperature_with(
        params,
        &EnergyBalanceParams::for_planet(params),
        grid,
        heights_m,
        sea_level_m,
    )
}

/// [`monthly_temperature`] with the energy balance's parameters `balance`
/// in place of [`EnergyBalanceParams::for_planet`] (the Earth calibration's
/// overrides, ticket M4-60); the insolation, the zenith angles and the year
/// of the planet `params`.
///
/// # Panics
///
/// As [`EnergyBalance::new`].
pub fn monthly_temperature_with(
    params: &PlanetParams,
    balance: &EnergyBalanceParams,
    grid: &SphereGrid,
    heights_m: &[f64],
    sea_level_m: f64,
) -> Temperature {
    let model = EnergyBalance::new(
        balance,
        grid,
        heights_m,
        sea_level_m,
        params.orbital_period_s,
        &monthly_zenith_cosine(params, grid),
    );
    model.periodic_state(&monthly_insolation(params, grid))
}

#[cfg(test)]
mod tests;

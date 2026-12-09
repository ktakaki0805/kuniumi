//! Sea-level pressure and surface winds by month (design: 気候モデル /
//! 構成要素, rows 気圧帯 and 地上風; ticket M4-03).
//!
//! The pressure belts are placed by latitude, as the design says: an
//! equatorial low that follows the thermal equator, subtropical highs,
//! subpolar lows and polar highs, whose number and width follow the
//! rotation rate; the land–sea temperature contrast (of the energy
//! balance, [`super::energy_balance`], or of the sea surface coupled with
//! the winds, [`super::coupling`]), smoothed over about 1,000 km, adds
//! thermal lows and highs; the surface
//! wind is the balance of the pressure gradient, the Coriolis force and the
//! friction of the boundary layer.
//!
//! # The cells
//!
//! One scale factor `k = √((Ω a) / (Ω⊕ a⊕))`, with `Ω = 2π / P` the
//! rotation rate and `a` the radius, sets two widths
//! ([`CirculationParams::for_planet`]):
//!
//! - the edge of the Hadley cell, `φ_H = 30° / k`. Held (2000, "The
//!   general circulation of the atmosphere", Program in Geophysical Fluid
//!   Dynamics, Woods Hole Oceanographic Institution) ends the cell where
//!   its angular-momentum-conserving wind becomes baroclinically unstable,
//!   `φ_H ≈ (g H Δθ_v / (Ω² a² θ₀))^{1/4}`, so `φ_H ∝ (Ω a)^{-1/2}` for an
//!   atmosphere like Earth's; Frierson, Lu & Chen (2007, "Width of the
//!   Hadley cell in simple and comprehensive general circulation models",
//!   GRL 34, L18804) found the widths of their GCMs to follow it. The
//!   inviscid axisymmetric theory of Held & Hou (1980, J. Atmos. Sci. 37,
//!   515–533) gives the steeper `∝ (Ω a)^{-1}`; in GCMs the cell widens as
//!   the spin slows and becomes nearly global at the slowest rates (Kaspi
//!   & Showman 2015, ApJ 804, 60). Earth's edge is 30°.
//! - the width of an extratropical cell, `w = 30° / k`: the spacing of the
//!   eddy-driven jets follows the Rhines scale `(U / β)^{1/2}`,
//!   `β = 2Ω cos φ / a` (Rhines 1975, "Waves and turbulence on a
//!   beta-plane", J. Fluid Mech. 69, 417–443), an angle `∝ (Ω a)^{-1/2}`
//!   at Earth's wind speed `U`. Earth's Ferrel and polar cells are 30°
//!   wide.
//!
//! At the surface the thermal equator is a low and each pole a high, so a
//! hemisphere has an odd number of cells, `1 + 2m` ([`Cells::new`]): the
//! Hadley cell, capped at the pole, and
//! `m = ⌊(90° − φ_H) / (2w) + ½⌋` pairs of a Ferrel-like and a direct cell,
//! stretched to fill `90° − φ_H` exactly. With `m = 0` and `φ_H < 90°` the
//! high stays flat from `φ_H` to the pole. For an Earth-sized planet: 8 h
//! gives 5 cells (boundaries 17.3°, 35.5°, 53.7°, 71.8°), 24 h Earth's 3,
//! 48 h 3 (42.5°, 66.2°), 96 h one cell to 60.1° and a flat high, 240 h one
//! cell to the pole; 13,000 km at 8 h gives 7.
//!
//! # The zonal profile
//!
//! In the stretched latitude `ψ` ([`stretched_latitude_rad`]) the
//! sea-level pressure `B(ψ)` ([`Cells::pressure_pa`]) takes fixed values at
//! the boundaries and follows a half-cosine between two of them,
//! `B = B_k + (B_{k+1} − B_k)(1 − cos πs)/2` with `s` the fraction of the
//! way across: smooth, with its extrema on the boundaries. Earth's values
//! are round numbers of the observed zonal and annual mean with the two
//! hemispheres averaged (the southern subpolar trough is near 985–990 hPa,
//! the northern near 1010 hPa): the equatorial low 1010 hPa, the
//! subtropical highs 1018 hPa, the subpolar lows 1000 hPa and the polar
//! highs 1015 hPa; further highs of a fast rotator take the subtropical
//! value and further lows the subpolar one. They are provisional until
//! ticket M4-08 calibrates them on a reanalysis. Another planet's values
//! are Earth's times `p / p⊕`, its surface pressure over Earth's.
//!
//! # The thermal equator
//!
//! The equatorial low follows the thermal equator `φ_T`, the warm centre of
//! the month's zonal-mean sea-level temperature (ticket M4-21). With `f` the
//! fit of the temperatures by Legendre polynomials in `sin φ` to degree
//! [`ZONAL_FIT_DEGREE`] ([`ZonalFit`]), evaluated at the 1,201 latitudes
//! `φ_k = −60° + 0.1° k` within [`THERMAL_EQUATOR_CAP_RAD`] of the equator,
//! and `f*` its largest value there ([`ZonalFit::warm_centre_rad`]):
//!
//! ```text
//! φ_T = Σ_k c_k cos φ_k e_k φ_k / Σ_k c_k cos φ_k e_k,   e_k = max(0, f(φ_k) − f* + ΔT)
//! ```
//!
//! with the trapezoidal weights `c_k` (½ at the two ends): the area-weighted
//! mean latitude of the latitudes within `ΔT` = 2 K
//! ([`THERMAL_EQUATOR_BAND_K`]) of the warmest, each weighted by how much
//! warmer it is than `f* − ΔT`. GCM studies locate the ITCZ likewise by a
//! weighted mean latitude rather than a maximum: the centroid of the
//! zonal-mean precipitation (D. M. W. Frierson & Y.-T. Hwang 2012,
//! "Extratropical influence on ITCZ shifts in slab ocean simulations of
//! global warming", J. Climate 25, 720–733), or its mean weighted by the
//! precipitation to the 10th power (O. Adam, T. Bischoff & T. Schneider
//! 2016, "Seasonal and interannual variations of the energy flux equator
//! and ITCZ. Part I", J. Climate 29, 3219–3230); here the weight is the
//! warmth. The energy-flux equator (T. Bischoff & T. Schneider 2014,
//! "Energetic constraints on the position of the intertropical convergence
//! zone", J. Climate 27, 4937–4951) is no alternative here: the energy
//! balance's transport is diffusive (ticket M4-02), so its flux vanishes
//! where `∂f/∂φ = 0`, at the warmest latitude again.
//!
//! The warmest latitude itself ([`ZonalFit::maximum_rad`], the thermal
//! equator of ticket M4-03) is a discontinuous function of the
//! temperatures: where two latitudes are almost equally warm it jumps from
//! one to the other, and the coupled loop ([`super::coupling`]) may then
//! have no fixed point, the circulation of either making the other warmer
//! (ticket M4-20). The warm centre is continuous: `f` is linear in the
//! temperatures, `f*` and the positive part are 1-Lipschitz, so a change of
//! the fit by at most `ε` changes each `e_k` by at most `2ε`, and the
//! largest value's own `e_k = ΔT` keeps the denominator at least
//! `½ cos 60° ΔT`. Where two separated warm regions trade places as the
//! warmer, a continuous rule must cross the latitudes between them, so at a
//! tie the thermal equator lies between them.
//!
//! `ΔT` is a choice of the model, not a cited parameterisation: about the
//! offset of the threshold of deep convection over the tropical oceans
//! below the warmest sea surface (convection sets in near 27.5 °C,
//! N. E. Graham & T. P. Barnett 1987, "Sea surface temperature, surface
//! wind divergence, and convection over tropical oceans", Science 238,
//! 657–659, against 29–30 °C in the warm pool; the threshold moves with the
//! tropical mean, N. C. Johnson & S.-P. Xie 2010, "Changes in the sea
//! surface temperature threshold for tropical convection", Nature
//! Geoscience 3, 842–845), and of the bands of 0.25 to 4 K the one that
//! settled the most planets of the bounds tests without losing one (ticket
//! M4-21).
//!
//! What it gives (ticket M4-21):
//!
//! - Earth: from the energy balance's temperatures, every month within
//!   0.085° of the warmest latitude on the 40,000-cell Earth of ticket
//!   M4-02 and within 0.61° on 10,000 cells (seed 1), about −4° to +3°; in
//!   the coupled state within 0.8° of the warmest latitude of its own
//!   temperatures on 40,000 cells (seeds 1, 2, 3) and 1.2° on 10,000 (seed
//!   1), the seasonal range 7.6° instead of 8.5° (40,000 cells, seed 1).
//! - One warm region: its thermal equator lies in it, within 2 K of the
//!   warmest (the centre of an interval lies in it), a little poleward of a
//!   peak in `sin φ` (12.37° for a parabola in `sin φ` peaking at 12.3°: the
//!   band reaches further in latitude on its poleward side). A warm region
//!   at the cap is cut by it and its centre lies inside: 56.45° for a fit
//!   `300 + 20 sin φ` (K), warmest at the pole, and 51.39° for a parabola
//!   peaking at 59°.
//! - A fit within 2 K of its warmest over most of the cap (in some months of
//!   every planet of the bounds tests with a 240-hour day and 10 bar, 33 of
//!   the 135, at seed 3): a thermal equator near the middle of the cap, up
//!   to 60° from the warmest latitude but within 0.8 K of its temperature.
//! - Two separated warm regions within 2 K of each other: a thermal
//!   equator between them, below the warmest by up to 9.3 K (corner 82 of
//!   the bounds tests, 22.5° from the warmest latitude; 6.1 K for corner
//!   88).
//!
//! The cap keeps at least 30° for the summer hemisphere's belts. The whole
//! pattern moves with `φ_T`, less towards the poles: `ψ` maps `[φ_T, 90°]`
//! linearly onto `[0, 90°]` and `[−90°, φ_T]` onto `[−90°, 0]`, so the poles
//! stay put, and `B'(0) = 0` keeps the pressure smooth across `φ_T`. The
//! warm centre costs one sine and one cosine per latitude and month.
//!
//! # Thermal lows and highs
//!
//! A cell warmer than the zonal mean `T̄` at its latitude has a lower
//! sea-level pressure, as a shallow layer whose top is undisturbed: if the
//! pressure at the height `H` does not change and the layer below has the
//! cell's temperature `T`, the hypsometric equation gives
//!
//! ```text
//! p = B(ψ) · exp(h (T̄ / T − 1)),   h = g H / (R_d T̄)
//! ```
//!
//! with `h` the depth of the layer in scale heights: 0.36, `H` = 3 km on
//! Earth at 288 K, about the depth of heat lows and of cold winter highs
//! (below about 700 hPa); to first order `δp = −p h δT / T̄`, −127 Pa/K on
//! Earth. `h` is the same for every planet, so the layer's depth in metres
//! follows the scale height `R_d T̄ / g` (twice as deep at half the
//! gravity) and the fractional anomaly `δp / p` does not depend on the
//! pressure or the gravity. `T̄` is the Legendre fit, kept within the month's range of
//! temperatures so that it stays positive; the sea-level temperature is
//! used, so mountains are not cold highs. The exponential keeps the
//! pressure positive and bounded by `exp(h (T_max / T_min − 1))` times the
//! belts; temperatures are required within a factor of 1,000 of each other
//! in a month, so that it stays finite (the energy balance ranges from
//! about 95 K to 14,000 K at the most extreme planets of the v1 range,
//! tickets M4-02 and M4-10), and the circulation takes them bounded above
//! at 647.096 K (below, "The temperature bound"), so that `T_max` is at
//! most that. The exponent is then smoothed (below), and finally every
//! pressure is multiplied by `p / ⟨p⟩` (the mean over the sphere), so that
//! the global mean sea-level pressure is the planet's surface pressure
//! ([`PlanetParams::surface_pressure_pa`]).
//!
//! # The smoothing
//!
//! The exponent `x_i = h (T̄/T_i − 1)` of each cell is replaced by `x̃`, the
//! solution of the screened Poisson (Helmholtz) equation
//! `x̃ − (ℓ/a)² ∇² x̃ = x` on the unit sphere, with the finite-volume
//! Laplacian of [`crate::operators::Laplacian`] (cell areas `a_i` in sr):
//!
//! ```text
//! (diag(a_i) + (ℓ/a)² L) x̃ = a ∘ x
//! ```
//!
//! symmetric and positive definite, solved by the conjugate gradient method
//! preconditioned by the multigrid of [`crate::multigrid`] (ticket M4-09) to
//! a relative residual of [`SMOOTHING_TOLERANCE`], from `x` (15 or 16
//! iterations for Earth on 40,000 cells). The filter multiplies a spherical
//! harmonic of degree `l` by `1 / (1 + (ℓ/a)² l(l + 1))`: on Earth, with
//! `ℓ` = 1,000 km ([`CirculationParams::SMOOTHING_LENGTH_M`]), 0.871 for
//! degree 2, 0.270 for degree 10 (a wavelength of 4,000 km) and 0.088 for
//! degree 20; it keeps the area-weighted mean (the columns of `L` sum to
//! zero) and a constant bit for bit. `ℓ` = 0 skips it: the circulation of
//! ticket M4-03, bit for bit. The pressure and the winds are those of `x̃`.
//!
//! Ticket M4-03 added no smoothing: the energy balance's temperatures vary
//! on its diffusion length (about 3,000 km on Earth). The sea surface with
//! currents and coastal upwelling (ticket M4-05) does not: upwelling cools
//! single coastal cells by up to about 1,500 W/m², a cold spot of one cell
//! that the anomaly turns into a high of one cell. Near the equator the
//! wind is the pressure gradient over the friction (`G / r`, below), about
//! 21 m/s per kelvin per 100 km of temperature gradient (`R_d h / r`), and
//! within 3° of it the Ekman transport of that wind's stress is downwind
//! and about 18 times that of the same stress at 45°, so the wind moves
//! the upwelling that made it. Without the smoothing the coupled loop of
//! temperature, winds and currents ([`super::coupling`], ticket M4-17)
//! wanders by several kelvin at equatorial coastal cells on 10,000 cells
//! and diverges on 40,000 (the winds changing by up to 57 m/s), and the
//! gain grows as the cells shrink; with `ℓ` = 250, 500, 750 and 1,000 km
//! it settled faster and nearer the calibration of tickets M4-05 and M4-06
//! as `ℓ` grew (ticket M4-17).
//!
//! The length is a choice of the model, not a cited parameterisation. The
//! air of the boundary layer is not at the temperature of each cell's
//! surface: it takes up the surface's temperature over the distance it
//! travels while its heat is exchanged, of order `h_b / C_H` for a layer of
//! depth `h_b` and a bulk transfer coefficient `C_H` (1,000 km for a 1.2-km
//! mixed layer and `C_H` ≈ 1.2 × 10⁻³, whatever the wind), and 1,000 km is
//! several cells at every resolution of the generator (10,000 cells: about
//! 220 km apart; 650,000: about 28 km). On the energy balance's own
//! temperatures (the 40,000-cell Earth) it changes the monthly winds by
//! 0.72 m/s (RMS, at most 4.8 m/s) and the zonal-mean winds by less than
//! 0.1 m/s. `ℓ` is the same for every planet, as `r`, so a small planet's
//! land–sea contrast is smoothed more: a harmonic of degree 2 keeps 27 % of
//! its amplitude at the smallest radius of v1 (1,500 km).
//!
//! # The surface wind
//!
//! The steady balance of the pressure gradient, the Coriolis force and
//! linear (Rayleigh) friction in the boundary layer,
//! `0 = −∇p / ρ − f k × v − r v`, solved for the wind ([`surface_wind`]):
//!
//! ```text
//! v = (r G − f k × G) / (r² + f²),   G = −∇p / ρ,   f = 2Ω sin φ,   ρ = p / (R_d T)
//! ```
//!
//! the slab boundary layer with linear drag (Holton & Hakim 2013, *An
//! Introduction to Dynamic Meteorology*, 5th ed., ch. 8; Lindzen & Nigam
//! 1987, "On the role of sea surface temperature gradients in forcing
//! low-level winds and convergence in the tropics", J. Atmos. Sci. 44,
//! 2418–2436). Where `|f| ≫ r` this is the geostrophic wind turned
//! towards low pressure by `atan(r / |f|)` and slowed by its cosine; at the
//! equator, `f = 0`, it is `G / r`, straight down the pressure gradient,
//! so the Coriolis parameter needs no special case. `r` = 4.8 × 10⁻⁵ s⁻¹
//! (1/(5.8 h)) turns the wind by 25.0° at 45° on Earth, 29.8° at 35° and
//! 20.8° at 60°: the 20–30° of the design over the mid-latitudes. Towards
//! the equator the angle grows (51.8° at 15°, 90° at 0°), as the
//! north-easterly trades cross the isobars. `r` belongs to the boundary
//! layer and is the same for every planet, so a fast rotator's
//! mid-latitude winds are nearer geostrophic and a slow rotator's nearer
//! the gradient. `R_d` is that of Earth's dry air, as the energy balance's
//! `c_p`.
//!
//! The pressure gradient is `∇p = p ∇(ln B + x̃)`, with `x̃` the smoothed
//! exponent of the thermal anomaly (the mean's scale is a constant):
//! the belts' part exactly, `(1/a) (dB/dψ)(dψ/dφ) / B` towards the north
//! ([`Cells::pressure_and_slope`]), and the anomaly's by the least-squares
//! gradient of `x̃` ([`crate::operators::Gradient`]), divided by the radius.
//! The least-squares gradient is only first-order accurate, and the belts
//! curve most where their gradient vanishes: on 10,000 cells it erred by up
//! to 12 % of the largest belt wind at the thermal equator, where the wind
//! is most sensitive to it (`G / r`), against well below 1 % for the exact
//! part (ticket M4-03). The smoothed anomalies vary over `ℓ` or more,
//! much more slowly.
//!
//! On the 40,000-cell Earth of ticket M4-02 the annual zonal-mean wind is
//! easterly from the equator to 25–30° (at most −3.1 m/s) and westerly from
//! 30–35° to 55–60° (at most +5.4 m/s), with polar easterlies beyond
//! (ticket M4-03, Result).
//!
//! # The equatorial easterly
//!
//! (Ticket M4-41; [`CirculationParams::equatorial_easterly_width_rad`], in
//! [`CirculationParams::for_planet`], the Climate stage's, since ticket
//! M4-52; 0 turns it off.) The trades' easterly is the Coriolis part of the
//! balance, `f G_n / (r² + f²)`, which vanishes at the equator: with `r` the
//! band `|f| < r` reaches 19° on Earth, and at `f = 0` only the zonal
//! pressure gradient is left, whose mean around a latitude is zero. Its
//! zonally varying part is the response to the thermal anomaly of R. S.
//! Lindzen & S. Nigam (1987, above), `u = (R_d h / r) ∂T/∂x`: a contrast of
//! 5 K across a 10,000-km ocean makes about 1 m/s. On Earth the air that
//! flows towards the equator keeps the trades' momentum, which the boundary
//! layer takes down from the free troposphere (B. Stevens, J. Duan, J. C.
//! McWilliams, M. Münnich & J. D. Neelin 2002, "Entrainment, Rayleigh
//! friction, and boundary layer winds over the tropical Pacific", J.
//! Climate 15, 30–44; L. E. Back & C. S. Bretherton 2009, "On the
//! relationship between SST gradients, boundary layer winds, and
//! convergence over the tropical oceans", J. Climate 22, 4182–4196): the
//! zonally uniform "external" easterly of the Hadley circulation that the
//! intermediate coupled models take, and whose upwelling the coupled
//! feedbacks of the thermocline turn into a cold tongue in the east of the
//! ocean (H. A. Dijkstra & J. D. Neelin 1995, "Ocean–atmosphere interaction
//! and the tropical climatology. Part II: Why the Pacific cold tongue is in
//! the east", J. Climate 8, 1325–1342). With the option, after the balance,
//! each month:
//!
//! ```text
//! u_i += U_t exp(−φ_i² / (2 L²)),   U_t = min(0, ½ (min_{0 ≤ φ_k ≤ φ_H} ū_k + min_{−φ_H ≤ φ_k ≤ 0} ū_k))
//! ```
//!
//! with `ū_k` the area-weighted zonal mean of the balance's zonal wind in
//! the `k`-th of the bands of the grid's mean spacing `Δ = √(4π/n)` in
//! latitude (`⌊π/Δ⌋` bands; summed in index order, a band without cells
//! skipped), `φ_k` its centre and `φ_H` the edge of the Hadley cell
//! ([`Cells::hadley_edge_rad`], at most π/2, taken in the geographic
//! latitude): the strongest zonal-mean trades of each hemisphere within the
//! Hadley cell, averaged, carried into a Gaussian band of half-width
//! `L = φ_H / 6` ([`CirculationParams::with_equatorial_easterly`]; Earth's
//! 5°, 2.9° for 8-hour days, 15° where the cell reaches the pole), or the
//! grid's mean spacing `Δ = √(4π/n)` where that is wider
//! ([`CirculationParams::EQUATORIAL_EASTERLY_MIN_SPACINGS`]; ticket M4-53):
//! a narrower band falls between the rows of cells, the cell nearest the
//! equator taking much of it or little as its latitude happens to lie,
//! which kept the coupled loop of corner 123 of the bounds tests at seed 2
//! from settling (13,000 km, 8-hour days: `L` = 2.0° on the 1,000 cells,
//! 6.4° apart; with the band 6.4° wide it settles in 17 years). `L` itself
//! wherever the grid resolves it: Earth from 1,650 cells, an Earth-sized
//! planet of 8-hour days from 4,900, corner 123 from 10,300. The
//! amplitude is the planet's own trades, so a planet without trades has
//! none; the width is the model's choice (ticket M4-41's prototype, whose
//! alternative, the zonal mean between the two hemispheres' strongest
//! trades raised to their interpolation, made the same warm pool but
//! changed the trades over ±18°). The meridional wind and the pressure are
//! the balance's. On the 40,000-cell Earth of ticket M4-41 (the coupled
//! loop with the thermocline of [`super::sea_surface`], "The thermocline")
//! `U_t` is about −2.6 m/s and the zonal-mean zonal wind at the equator
//! −3.2 m/s instead of 0; along the equator of the large ocean −3.2 m/s in
//! its western third and −4.3 m/s in its eastern third, over the cold
//! tongue (the Lindzen–Nigam part). In the Climate stage, with `A` and `D`
//! fitted again (ticket M4-52), −3.19 and −4.29 m/s, the easterly added
//! along the whole equator up to −4.0 m/s in the annual mean.
//!
//! # The temperature bound
//!
//! The circulation takes the month's sea-level temperatures bounded above
//! at `T_c` = 647.096 K ([`MAX_SEA_LEVEL_TEMPERATURE_K`]), the critical
//! temperature of water (W. Wagner & A. Pruß 2002, "The IAPWS formulation
//! 1995 for the thermodynamic properties of ordinary water substance for
//! general and scientific use", J. Phys. Chem. Ref. Data 31, 387–535):
//! every use of them, the zonal fit and the thermal equator, the thermal
//! anomaly and the air density of the wind, takes `min(T, T_c)` (ticket
//! M4-26). It is a bound of the model's range, not physics: above `T_c` no
//! surface holds liquid water at any pressure, so the ocean whose currents
//! and coastal upwelling these winds drive ([`super::coupling`]) cannot
//! exist, and the parameterisations of this module, of an Earth-like
//! atmosphere, are far outside the range they were made for. Without it
//! the thin, fast planet at obliquity 90° and e = 0.99 under 2,500 W/m² of
//! the bounds tests (8-hour days, 0.1 bar), whose month of periapsis spans
//! 485 K to 14,000 K, had pressures of tens of times the belts', winds of
//! up to 13,000 m/s and a coastal upwelling of up to 3 × 10⁹ m³/s, whose
//! heat, about 4,000 W/m² of ocean, as much as the planet's sunlight, drove
//! the coupled loop with a gain above 1: it drifted for 70 years and then
//! wandered by 50 to 130 K a year, 74 K after 400 years. Earth at e = 0.99
//! (350 K to 2,150 K, winds of about 700 m/s) did not settle either. No
//! factor of the loop's relaxation and no cap on the winds (100 m/s,
//! 340 m/s or the speed of sound) settled the first at every seed and
//! grid, nor the second at all, and bounding the temperatures of the
//! anomaly alone, of the fit alone or of the density alone settled less.
//! Bounded, the first settles in 18 years on the 1,000 cells of the bounds
//! tests (seed 3; 59 and 64 at seeds 1 and 2, 79 on 10,000 cells), its
//! monthly winds at most 500 m/s (740 m/s on 10,000 cells), and the second
//! in 10 or 11 years without relaxing, its winds at most 14 m/s. A month
//! entirely above `T_c` has the belts' circulation alone at `T_c`: no
//! thermal anomaly, and the thermal equator at the equator. Earth at
//! e = 0.99 lies above `T_c` at nearly every cell in every month (its
//! monthly surface temperatures at least 624 K on 1,000 cells and 688 K on
//! 10,000), so its circulation is nearly the belts' alone. No other planet
//! of the bounds tests gives the circulation a month above `T_c` in any
//! year of its loop (seeds 1, 2 and 3; the warmest such month 572 K, corner
//! 80 at seed 1, whose final climate peaks at 446 K; the final climates of
//! all of them at most 491 K; review of ticket M4-26), and so their
//! circulations are those without the bound, bit for bit: the comparison
//! is explicit, and a month at or below `T_c` is used as given, without a
//! copy. The wind stress of the currents and the
//! upwelling ([`super::ocean::monthly_wind_stress`]) takes the air density
//! at the temperatures given.
//!
//! # Limitations
//!
//! - One friction rate for land and ocean, although the wind crosses the
//!   isobars by about 10–20° over the ocean and 25–45° over land.
//! - No orographic blocking or channelling: the wind is that of the
//!   sea-level pressure.
//! - The belts keep their strength through the year; only their position
//!   (the thermal equator) and the thermal anomalies change.
//! - One equatorial low: where two separated regions are within 2 K of the
//!   warmest, the thermal equator is a compromise between them, where
//!   neither is, rather than two zones of convergence (a double ITCZ;
//!   above, "The thermal equator").
//! - The smoothing's length is a choice (above, "The smoothing"), and the
//!   filter is isotropic, whereas the air carries the surface's
//!   temperature downwind.
//! - The thermal anomalies take the energy balance's land–sea contrast,
//!   whose continents are cooler than the ocean in the annual mean (ticket
//!   M4-02): continents carry a small permanent high, and summer heat lows
//!   are weaker than observed.
//! - The equatorial easterly (above) is a Gaussian band of a chosen width
//!   carrying the trades' strength, not the air's own momentum nor a Walker
//!   circulation of the convective heating; without it no easterly crosses
//!   the equator but that of the zonal contrasts, the zonal-mean zonal wind
//!   there about 0 (Earth's coupled state of ticket M4-41: −0.01 m/s, −2.4
//!   m/s at 18° N and S). On a grid coarser than the band (the 1,000 cells
//!   of the bounds tests, 6.4° apart, under a fast rotator: `L` of 2.0° and
//!   6.0° on corners 123 and 112) the band takes the grid's spacing (above;
//!   ticket M4-53), so its easterly reaches farther from the equator than
//!   on a finer grid. Under it the coupled loops of the water worlds of
//!   10 bar, 8-hour days and a 90-day orbit (corners 112 and 114) stay
//!   chaotic on those cells, every change of the model moving which of
//!   their seeds take more than 100 years; the lateral mixing of the mixed
//!   layer settles them on 10,000 cells but not on these (ticket M4-54;
//!   [`super::sea_surface`], "The lateral mixing", "Limitations").
//! - The trades are weaker than observed (zonal means of about −3 against
//!   −5 to −7 m/s).
//! - Far beyond Earth (temperatures of hundreds of kelvin above it, a very
//!   fast and thin atmosphere) the anomalies and winds are only
//!   qualitative: the hydrostatic factor is bounded by
//!   `exp(h (T_max/T_min − 1))`, about 8 for a month spanning 95 K to the
//!   bound of 647 K (about 10¹⁹ for the 95 K to 11,600 K of ticket M4-02's
//!   most extreme corners without the bound), and a fast rotator with
//!   little heat transport has tropical winds of up to 40 m/s between its
//!   winter highs and its heat lows (8 h, ticket M4-03; in the coupled
//!   states of the corners of the bounds tests at most 49.7 m/s at seed 3
//!   and 53.5 m/s at seed 1, corner 88).
//! - Above the critical temperature of water the circulation sees no
//!   contrast at all (above, "The temperature bound"): a planet hotter
//!   than that everywhere has the belts alone, and its land and sea, or its
//!   hot and its less hot hemisphere, make no thermal lows or highs.
//!
//! Everything runs sequentially over the cells in index order with IEEE
//! arithmetic and the transcendental functions of [`kuniumi_math::det`];
//! there is no randomness.

use core::f64::consts::{FRAC_PI_2, FRAC_PI_3, PI};

use kuniumi_math::det;
use kuniumi_sphere::{SphereGrid, coords};
use kuniumi_world::PlanetParams;

use super::energy_balance::Temperature;
use super::insolation::MONTHS;
use crate::multigrid::{self, Multigrid};
use crate::operators::{Gradient, Laplacian};

/// The largest latitude, north or south, of the thermal equator: 60°
/// (module documentation, "The thermal equator").
pub const THERMAL_EQUATOR_CAP_RAD: f64 = FRAC_PI_3;

/// The step of the search for the thermal equator: 0.1°, refined by a
/// parabola ([`ZonalFit::maximum_rad`]).
pub const THERMAL_EQUATOR_STEP_RAD: f64 = PI / 1800.0;

/// `ΔT`, the band below the warmest zonal-mean temperature whose
/// latitudes make the thermal equator ([`ZonalFit::warm_centre_rad`];
/// module documentation, "The thermal equator"): 2 K.
pub const THERMAL_EQUATOR_BAND_K: f64 = 2.0;

/// The degree of the Legendre fit of the zonal-mean temperature: 8.
pub const ZONAL_FIT_DEGREE: usize = 8;

/// The relative residual at which the smoothing of the thermal anomaly
/// stops ([`crate::multigrid::conjugate_gradient`]; module documentation,
/// "The smoothing"): 10⁻¹⁰.
pub const SMOOTHING_TOLERANCE: f64 = 1e-10;

/// The iterations after which the smoothing stops in any case: 10,000
/// (Earth on 40,000 cells takes 15 or 16).
pub const SMOOTHING_MAX_ITERATIONS: u32 = 10_000;

/// `T_c`, the largest sea-level temperature the circulation takes (K):
/// 647.096 K, the critical temperature of water (module documentation,
/// "The temperature bound"; ticket M4-26).
pub const MAX_SEA_LEVEL_TEMPERATURE_K: f64 = 647.096;

/// The largest ratio of the warmest to the coldest temperature of a month
/// that [`CirculationModel::month`] accepts: 1,000 (module documentation,
/// "Thermal lows and highs").
pub const MAX_TEMPERATURE_RATIO: f64 = 1_000.0;

/// The parameters of the circulation, SI (module documentation for the
/// sources). [`CirculationParams::earth`] gives Earth's,
/// [`CirculationParams::for_planet`] those of any planet.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CirculationParams {
    /// `φ_H`, the edge of the Hadley cell from the thermal equator (rad, in
    /// the stretched latitude); Earth 30°. Beyond π/2 the cell reaches the
    /// pole ([`Cells::new`] caps it).
    pub hadley_edge_rad: f64,
    /// `w`, the width of an extratropical cell (rad); Earth 30°.
    pub cell_width_rad: f64,
    /// The sea-level pressure of the equatorial low (Pa); Earth 1010 hPa.
    pub equatorial_low_pa: f64,
    /// The sea-level pressure of the subtropical highs (Pa); Earth
    /// 1018 hPa.
    pub subtropical_high_pa: f64,
    /// The sea-level pressure of the subpolar lows (Pa); Earth 1000 hPa.
    pub subpolar_low_pa: f64,
    /// The sea-level pressure of the polar highs (Pa); Earth 1015 hPa.
    pub polar_high_pa: f64,
    /// `h`, the depth of the layer of a thermal low or high in scale
    /// heights (dimensionless); 0.36.
    pub thermal_depth: f64,
    /// `r`, the friction rate of the boundary layer (1/s); 4.8 × 10⁻⁵.
    pub friction_rate_per_s: f64,
    /// `R_d`, the specific gas constant of the air (J kg⁻¹ K⁻¹); 287.05.
    pub gas_constant_j_kg_k: f64,
    /// The global mean sea-level pressure (Pa): the planet's surface
    /// pressure, Earth 101,325 Pa.
    pub mean_pressure_pa: f64,
    /// `Ω`, the rotation rate (rad/s); Earth 7.292 × 10⁻⁵.
    pub rotation_rate_rad_s: f64,
    /// `a`, the radius (m); Earth 6,371 km.
    pub radius_m: f64,
    /// `ℓ`, the length over which the thermal anomaly is smoothed (m;
    /// module documentation, "The smoothing"); 1,000 km for every planet,
    /// 0 for none (the circulation of ticket M4-03).
    pub smoothing_length_m: f64,
    /// `L`, the half-width of the band of the equatorial easterly (rad;
    /// module documentation, "The equatorial easterly"; ticket M4-41):
    /// `φ_H / 6` with
    /// [`with_equatorial_easterly`](Self::with_equatorial_easterly), as in
    /// [`for_planet`](Self::for_planet) since ticket M4-52 (Earth 5°); 0
    /// for none (the circulation of tickets M4-21 to M4-49, bit for bit).
    /// A grid whose mean spacing is wider takes its spacing instead
    /// ([`EQUATORIAL_EASTERLY_MIN_SPACINGS`](Self::EQUATORIAL_EASTERLY_MIN_SPACINGS);
    /// ticket M4-53).
    pub equatorial_easterly_width_rad: f64,
}

impl CirculationParams {
    /// Earth's `φ_H`: 30° (module documentation, "The cells").
    pub const EARTH_HADLEY_EDGE_RAD: f64 = PI / 6.0;

    /// Earth's `w`: 30° (module documentation, "The cells").
    pub const EARTH_CELL_WIDTH_RAD: f64 = PI / 6.0;

    /// Earth's equatorial low: 1010 hPa (module documentation, "The zonal
    /// profile").
    pub const EARTH_EQUATORIAL_LOW_PA: f64 = 101_000.0;

    /// Earth's subtropical highs: 1018 hPa.
    pub const EARTH_SUBTROPICAL_HIGH_PA: f64 = 101_800.0;

    /// Earth's subpolar lows: 1000 hPa.
    pub const EARTH_SUBPOLAR_LOW_PA: f64 = 100_000.0;

    /// Earth's polar highs: 1015 hPa.
    pub const EARTH_POLAR_HIGH_PA: f64 = 101_500.0;

    /// `h`: 0.36 scale heights, 3 km on Earth at 288 K (module
    /// documentation, "Thermal lows and highs").
    pub const THERMAL_DEPTH: f64 = 0.36;

    /// `r` (1/s): turns Earth's wind by 25° at 45° (module documentation,
    /// "The surface wind").
    pub const FRICTION_RATE_PER_S: f64 = 4.8e-5;

    /// `R_d` (J kg⁻¹ K⁻¹): the universal gas constant over the molar mass
    /// of dry air, 8.314 / 0.028 965.
    pub const DRY_AIR_GAS_CONSTANT_J_KG_K: f64 = 287.05;

    /// `ℓ` (m): 1,000 km, the same for every planet (module documentation,
    /// "The smoothing"; ticket M4-17).
    pub const SMOOTHING_LENGTH_M: f64 = 1.0e6;

    /// `L / φ_H`, the half-width of the band of the equatorial easterly
    /// over the edge of the Hadley cell (module documentation, "The
    /// equatorial easterly"; ticket M4-41): 1/6, Earth's 5°.
    pub const EQUATORIAL_EASTERLY_WIDTH_FRACTION: f64 = 1.0 / 6.0;

    /// `s`, the least half-width of the band of the equatorial easterly in
    /// mean spacings `Δ = √(4π/n)` of the grid of `n` cells (module
    /// documentation, "The equatorial easterly"; ticket M4-53): 1, so that
    /// the band spans more than the row of cells nearest the equator; the
    /// band is `max(L, s Δ)` wide, `L` itself wherever the grid resolves it
    /// (Earth's 5° from 1,650 cells).
    pub const EQUATORIAL_EASTERLY_MIN_SPACINGS: f64 = 1.0;

    /// Earth's parameters: [`for_planet`](Self::for_planet) of
    /// [`PlanetParams::earth`].
    pub fn earth() -> Self {
        Self::for_planet(&PlanetParams::earth())
    }

    /// The parameters of the planet `params`: `φ_H` and `w` are Earth's
    /// over `k = √((P⊕ / P)(a / a⊕))` (`Ω / Ω⊕ = P⊕ / P`; module
    /// documentation, "The cells"), the belts' pressures Earth's times
    /// `p / p⊕`, `Ω = 2π / P`, `a` and `p` the planet's, `ℓ`
    /// [`SMOOTHING_LENGTH_M`](Self::SMOOTHING_LENGTH_M), and the equatorial
    /// easterly of [`with_equatorial_easterly`](Self::with_equatorial_easterly)
    /// (since ticket M4-52; none before, which
    /// `equatorial_easterly_width_rad: 0.0` gives). For Earth the ratios are
    /// exactly 1.
    pub fn for_planet(params: &PlanetParams) -> Self {
        let earth = PlanetParams::earth();
        let spin_radius = (earth.rotation_period_s / params.rotation_period_s)
            * (params.radius_m / earth.radius_m);
        let k = spin_radius.sqrt();
        let pressure = params.surface_pressure_pa / earth.surface_pressure_pa;
        let balance = Self {
            hadley_edge_rad: Self::EARTH_HADLEY_EDGE_RAD / k,
            cell_width_rad: Self::EARTH_CELL_WIDTH_RAD / k,
            equatorial_low_pa: Self::EARTH_EQUATORIAL_LOW_PA * pressure,
            subtropical_high_pa: Self::EARTH_SUBTROPICAL_HIGH_PA * pressure,
            subpolar_low_pa: Self::EARTH_SUBPOLAR_LOW_PA * pressure,
            polar_high_pa: Self::EARTH_POLAR_HIGH_PA * pressure,
            thermal_depth: Self::THERMAL_DEPTH,
            friction_rate_per_s: Self::FRICTION_RATE_PER_S,
            gas_constant_j_kg_k: Self::DRY_AIR_GAS_CONSTANT_J_KG_K,
            mean_pressure_pa: params.surface_pressure_pa,
            rotation_rate_rad_s: 2.0 * PI / params.rotation_period_s,
            radius_m: params.radius_m,
            smoothing_length_m: Self::SMOOTHING_LENGTH_M,
            equatorial_easterly_width_rad: 0.0,
        };
        balance.with_equatorial_easterly()
    }

    /// These parameters with the equatorial easterly of ticket M4-41
    /// (module documentation, "The equatorial easterly"): its half-width
    /// `L = min(φ_H, π/2)` times
    /// [`EQUATORIAL_EASTERLY_WIDTH_FRACTION`](Self::EQUATORIAL_EASTERLY_WIDTH_FRACTION),
    /// the edge of the Hadley cell as [`Cells::new`] caps it: Earth 5°.
    pub fn with_equatorial_easterly(self) -> Self {
        let hadley = if self.hadley_edge_rad < FRAC_PI_2 {
            self.hadley_edge_rad
        } else {
            FRAC_PI_2
        };
        Self {
            equatorial_easterly_width_rad: hadley * Self::EQUATORIAL_EASTERLY_WIDTH_FRACTION,
            ..self
        }
    }

    /// Whether every parameter is finite, and positive where it must be.
    pub(crate) fn is_valid(&self) -> bool {
        let positive = |x: f64| x > 0.0 && x.is_finite();
        positive(self.hadley_edge_rad)
            && positive(self.cell_width_rad)
            && positive(self.equatorial_low_pa)
            && positive(self.subtropical_high_pa)
            && positive(self.subpolar_low_pa)
            && positive(self.polar_high_pa)
            && self.thermal_depth >= 0.0
            && self.thermal_depth.is_finite()
            && positive(self.friction_rate_per_s)
            && positive(self.gas_constant_j_kg_k)
            && positive(self.mean_pressure_pa)
            && self.rotation_rate_rad_s >= 0.0
            && self.rotation_rate_rad_s.is_finite()
            && positive(self.radius_m)
            && self.smoothing_length_m >= 0.0
            && self.smoothing_length_m.is_finite()
            && self.equatorial_easterly_width_rad >= 0.0
            && self.equatorial_easterly_width_rad.is_finite()
    }
}

/// The cells of a hemisphere and the zonal profile `B(ψ)` (module
/// documentation, "The cells" and "The zonal profile"): boundaries in the
/// stretched latitude from 0 (the thermal equator) to π/2 (the pole), and
/// the sea-level pressure at each. The southern hemisphere mirrors the
/// northern.
#[derive(Clone, Debug, PartialEq)]
pub struct Cells {
    /// `ψ` of the boundaries (rad), increasing from 0 to π/2.
    boundaries_rad: Vec<f64>,
    /// `B` at each boundary (Pa).
    pressures_pa: Vec<f64>,
    /// `1 + 2m`.
    per_hemisphere: usize,
}

impl Cells {
    /// The cells of `params`: the Hadley cell to `min(φ_H, π/2)`, then
    /// `m = ⌊(π/2 − φ_H) / (2w) + ½⌋` pairs of cells of equal width to the
    /// pole, or with `m = 0` a flat high from `φ_H` to the pole. The
    /// pressures: the equatorial low at 0, the subtropical high at `φ_H`,
    /// then alternately the subpolar low and the subtropical high, the
    /// pole taking the polar high (or, with `m = 0`, the subtropical high).
    ///
    /// # Panics
    ///
    /// If `φ_H` or `w` is not finite and positive.
    pub fn new(params: &CirculationParams) -> Self {
        let (hadley, width) = (params.hadley_edge_rad, params.cell_width_rad);
        // Written so that NaN fails.
        assert!(
            hadley > 0.0 && hadley.is_finite() && width > 0.0 && width.is_finite(),
            "Cells needs a finite positive Hadley edge and cell width, got {hadley} and {width}"
        );
        let hadley = if hadley < FRAC_PI_2 {
            hadley
        } else {
            FRAC_PI_2
        };
        let pairs = ((FRAC_PI_2 - hadley) / (2.0 * width) + 0.5).floor();
        // At most π/(4w) + 1 pairs; w is a planet's 30°/k, k a few.
        let pairs = pairs as usize;
        let mut boundaries_rad = vec![0.0, hadley];
        let mut pressures_pa = vec![params.equatorial_low_pa, params.subtropical_high_pa];
        if pairs == 0 {
            if hadley < FRAC_PI_2 {
                boundaries_rad.push(FRAC_PI_2);
                pressures_pa.push(params.subtropical_high_pa);
            }
        } else {
            let cells = 2 * pairs;
            let w = (FRAC_PI_2 - hadley) / cells as f64;
            for j in 1..=cells {
                boundaries_rad.push(if j == cells {
                    FRAC_PI_2
                } else {
                    hadley + w * j as f64
                });
                pressures_pa.push(if j % 2 == 1 {
                    params.subpolar_low_pa
                } else if j == cells {
                    params.polar_high_pa
                } else {
                    params.subtropical_high_pa
                });
            }
        }
        Self {
            boundaries_rad,
            pressures_pa,
            per_hemisphere: 1 + 2 * pairs,
        }
    }

    /// The number of cells in a hemisphere, `1 + 2m`: odd.
    pub fn per_hemisphere(&self) -> usize {
        self.per_hemisphere
    }

    /// The edge of the Hadley cell in the stretched latitude (rad): `φ_H`,
    /// at most π/2.
    pub fn hadley_edge_rad(&self) -> f64 {
        self.boundaries_rad[1]
    }

    /// The boundaries in the stretched latitude (rad), from 0 to π/2.
    pub fn boundaries_rad(&self) -> &[f64] {
        &self.boundaries_rad
    }

    /// The sea-level pressure at each boundary (Pa).
    pub fn pressures_pa(&self) -> &[f64] {
        &self.pressures_pa
    }

    /// `B(|ψ|)` (Pa) at the stretched latitude `stretched_lat_rad`: the
    /// half-cosine between the boundaries around `|ψ|`, the same for `±ψ`.
    pub fn pressure_pa(&self, stretched_lat_rad: f64) -> f64 {
        self.pressure_and_slope(stretched_lat_rad).0
    }

    /// `B(|ψ|)` (Pa) and its derivative `dB/dψ` (Pa/rad, odd in `ψ`) at the
    /// stretched latitude `stretched_lat_rad`: between the boundaries
    /// `ψ_k ≤ |ψ| ≤ ψ_{k+1}`, with `s = (|ψ| − ψ_k) / (ψ_{k+1} − ψ_k)`,
    /// `B = B_k + (B_{k+1} − B_k)(1 − cos πs)/2` and
    /// `|dB/dψ| = (B_{k+1} − B_k)(π/2) sin(πs) / (ψ_{k+1} − ψ_k)`, 0 on
    /// every boundary.
    pub fn pressure_and_slope(&self, stretched_lat_rad: f64) -> (f64, f64) {
        let x = stretched_lat_rad.abs();
        let b = &self.boundaries_rad;
        let last = b.len() - 2;
        let mut k = 0;
        while k < last && x > b[k + 1] {
            k += 1;
        }
        let width = b[k + 1] - b[k];
        let s = ((x - b[k]) / width).clamp(0.0, 1.0);
        let (lo, hi) = (self.pressures_pa[k], self.pressures_pa[k + 1]);
        let (sin, cos) = det::sin_cos(PI * s);
        let pressure = lo + (hi - lo) * (0.5 * (1.0 - cos));
        let slope = (hi - lo) * (0.5 * PI) * sin / width;
        let slope = if stretched_lat_rad < 0.0 {
            -slope
        } else {
            slope
        };
        (pressure, slope)
    }
}

/// The stretched latitude `ψ` (rad) of the latitude `lat_rad` when the
/// thermal equator lies at `thermal_equator_rad` (module documentation,
/// "The thermal equator"): `[φ_T, π/2]` maps linearly onto `[0, π/2]` and
/// `[−π/2, φ_T]` onto `[−π/2, 0]`; `ψ(φ_T) = 0` and `ψ(±π/2) = ±π/2`
/// exactly.
///
/// # Panics
///
/// If `|thermal_equator_rad|` is not below π/2.
pub fn stretched_latitude_rad(lat_rad: f64, thermal_equator_rad: f64) -> f64 {
    let t = thermal_equator_rad;
    // Written so that NaN fails.
    assert!(
        t.abs() < FRAC_PI_2,
        "the thermal equator must lie within ±π/2, got {t}"
    );
    if lat_rad >= t {
        FRAC_PI_2 * ((lat_rad - t) / (FRAC_PI_2 - t))
    } else {
        FRAC_PI_2 * ((lat_rad - t) / (FRAC_PI_2 + t))
    }
}

/// A fit of a cell field by Legendre polynomials in `x = sin φ`,
/// `u(x) ≈ Σ_l c_l P_l(x)`, by area-weighted projection over the cells:
/// `c_0 = ū = Σ_i a_i u_i / Σ_i a_i`, the mean, and for `l ≥ 1`
/// `c_l = (2l + 1) Σ_i a_i (u_i − ū) P_l(x_i) / Σ_i a_i`, the discrete form
/// of `c_l = (2l + 1)/2 ∫ u P_l dx` (the `P_l` are orthogonal on the sphere
/// with `⟨P_l²⟩ = 1/(2l + 1)`, and `⟨P_l⟩ = 0` for `l ≥ 1`). Projecting the
/// deviation from the mean keeps the error of the cells' quadrature of
/// `⟨P_l⟩` from leaking the mean into the other coefficients (a mean of
/// 300 K moved them by up to 0.013 K at 10,000 cells; ticket M4-03). The
/// zonal mean of a smooth field, on any grid; a constant gives itself.
#[derive(Clone, Debug, PartialEq)]
pub struct ZonalFit {
    /// `c_0 … c_L`.
    coefficients: Vec<f64>,
}

/// `P_0(x) … P_L(x)` into `out`, by Bonnet's recurrence
/// `(l + 1) P_{l+1} = (2l + 1) x P_l − l P_{l−1}`.
fn legendre_into(x: f64, out: &mut [f64]) {
    if let Some(p0) = out.first_mut() {
        *p0 = 1.0;
    }
    if out.len() > 1 {
        out[1] = x;
    }
    for l in 1..out.len().saturating_sub(1) {
        let lf = l as f64;
        out[l + 1] = ((2.0 * lf + 1.0) * x * out[l] - lf * out[l - 1]) / (lf + 1.0);
    }
}

impl ZonalFit {
    /// The fit of `values` (one per cell of `grid`) to degree `degree`.
    ///
    /// # Panics
    ///
    /// If `values` does not hold one value per cell, or the grid is empty.
    pub fn new(grid: &SphereGrid, values: &[f64], degree: usize) -> Self {
        let sin_lat: Vec<f64> = grid.positions().iter().map(|p| p.z).collect();
        let areas_sr: Vec<f64> = (0..grid.len() as u32).map(|i| grid.area_sr(i)).collect();
        Self::from_cells(&areas_sr, &sin_lat, values, degree)
    }

    /// [`new`](Self::new) from the areas (sr) and the sines of latitude of
    /// the cells.
    fn from_cells(areas_sr: &[f64], sin_lat: &[f64], values: &[f64], degree: usize) -> Self {
        assert_eq!(
            values.len(),
            areas_sr.len(),
            "ZonalFit needs one value per cell: {} values for {} cells",
            values.len(),
            areas_sr.len()
        );
        assert!(!values.is_empty(), "ZonalFit needs at least one cell");
        let (mut weighted, mut area) = (0.0, 0.0);
        for (&a, &u) in areas_sr.iter().zip(values) {
            weighted += a * u;
            area += a;
        }
        let mean = weighted / area;
        let mut sums = vec![0.0; degree + 1];
        let mut p = vec![0.0; degree + 1];
        for ((&a, &x), &u) in areas_sr.iter().zip(sin_lat).zip(values) {
            legendre_into(x, &mut p);
            let deviation = u - mean;
            for (s, pl) in sums.iter_mut().zip(&p).skip(1) {
                *s += a * deviation * pl;
            }
        }
        let coefficients = sums
            .iter()
            .enumerate()
            .map(|(l, s)| {
                if l == 0 {
                    mean
                } else {
                    (2 * l + 1) as f64 * (s / area)
                }
            })
            .collect();
        Self { coefficients }
    }

    /// The coefficients `c_0 … c_L`.
    pub fn coefficients(&self) -> &[f64] {
        &self.coefficients
    }

    /// The fit at `x = sin_lat`: `Σ_l c_l P_l(x)`, summed from `l = 0`,
    /// with the `P_l` of Bonnet's recurrence (as [`ZonalFit::new`] uses
    /// them) carried along without allocating.
    pub fn at(&self, sin_lat: f64) -> f64 {
        let x = sin_lat;
        let c = &self.coefficients;
        let mut sum = 0.0;
        if let Some(c0) = c.first() {
            sum += c0 * 1.0;
        }
        if c.len() > 1 {
            sum += c[1] * x;
        }
        let (mut previous, mut current) = (1.0, x);
        for l in 1..c.len().saturating_sub(1) {
            let lf = l as f64;
            let next = ((2.0 * lf + 1.0) * x * current - lf * previous) / (lf + 1.0);
            sum += c[l + 1] * next;
            previous = current;
            current = next;
        }
        sum
    }

    /// The latitude (rad) of the largest value of the fit within
    /// `|φ| ≤ cap_rad`: the fit at `φ_k = −cap + 2 cap (k / N)`,
    /// `N = ⌈2 cap / `[`THERMAL_EQUATOR_STEP_RAD`]`⌉`, the first largest
    /// in order from the south, refined by the vertex of the parabola
    /// through it and its two neighbours (at most half a step away); at
    /// either end, the cap itself. Where the fit is exactly flat (a uniform
    /// field, which the energy balance does not produce) every step ties
    /// and the first, the southern cap, is returned.
    ///
    /// # Panics
    ///
    /// If `cap_rad` is not finite and positive.
    pub fn maximum_rad(&self, cap_rad: f64) -> f64 {
        // Written so that NaN fails.
        assert!(
            cap_rad > 0.0 && cap_rad.is_finite(),
            "maximum_rad needs a finite positive cap, got {cap_rad}"
        );
        let (steps, values) = self.search(cap_rad);
        let latitude = |k: usize| search_latitude_rad(cap_rad, steps, k);
        let mut best = 0;
        for (k, &v) in values.iter().enumerate() {
            if v > values[best] {
                best = k;
            }
        }
        if best == 0 || best == steps {
            return latitude(best);
        }
        let (below, here, above) = (values[best - 1], values[best], values[best + 1]);
        let curvature = below - 2.0 * here + above;
        if curvature < 0.0 {
            let shift = 0.5 * (below - above) / curvature;
            let phi = latitude(best) + shift * (2.0 * cap_rad / steps as f64);
            phi.clamp(-cap_rad, cap_rad)
        } else {
            latitude(best)
        }
    }

    /// The warm centre (rad) of the fit within `|φ| ≤ cap_rad`: the
    /// area-weighted mean latitude of the latitudes whose fit is within
    /// `band_k` (`ΔT`, K) of the warmest, each weighted by how much warmer
    /// it is than `f* − ΔT` (module documentation, "The thermal equator"),
    ///
    /// ```text
    /// φ_c = Σ_k c_k cos φ_k e_k φ_k / Σ_k c_k cos φ_k e_k,
    /// e_k = max(0, f(φ_k) − f* + ΔT),   f* = max_k f(φ_k),
    /// ```
    ///
    /// over the steps `φ_k` of [`maximum_rad`](Self::maximum_rad), with the
    /// trapezoidal weights `c_k` (½ at the two ends, 1 otherwise), summed
    /// from the south; a continuous function of the fit. The steps of the
    /// largest value have `e_k = ΔT`, so the denominator is positive. It is
    /// a convex combination of the `φ_k`, kept within the cap against the
    /// rounding of the division. Where the fit is exactly flat (a uniform
    /// field) every step weighs by its area alone and the centre is the
    /// equator, up to rounding.
    ///
    /// # Panics
    ///
    /// If `cap_rad` is not in (0, π/2] (beyond the poles `cos φ` would
    /// weigh latitudes negatively), or `band_k` is not finite and positive.
    pub fn warm_centre_rad(&self, cap_rad: f64, band_k: f64) -> f64 {
        // Written so that NaN fails.
        assert!(
            cap_rad > 0.0 && cap_rad <= FRAC_PI_2,
            "warm_centre_rad needs a cap in (0, π/2], got {cap_rad}"
        );
        assert!(
            band_k > 0.0 && band_k.is_finite(),
            "warm_centre_rad needs a finite positive band, got {band_k}"
        );
        let (steps, values) = self.search(cap_rad);
        let mut warmest = values[0];
        for &v in &values[1..] {
            if v > warmest {
                warmest = v;
            }
        }
        let (mut weighted, mut total) = (0.0, 0.0);
        for (k, &v) in values.iter().enumerate() {
            let excess = v - warmest + band_k;
            if excess > 0.0 {
                let phi = search_latitude_rad(cap_rad, steps, k);
                let end = if k == 0 || k == steps { 0.5 } else { 1.0 };
                let weight = excess * det::cos(phi) * end;
                weighted += weight * phi;
                total += weight;
            }
        }
        (weighted / total).clamp(-cap_rad, cap_rad)
    }

    /// The steps of the search within `|φ| ≤ cap_rad`
    /// ([`maximum_rad`](Self::maximum_rad),
    /// [`warm_centre_rad`](Self::warm_centre_rad)): their number
    /// `N = ⌈2 cap / `[`THERMAL_EQUATOR_STEP_RAD`]`⌉` (at least 2) and the
    /// fit at each latitude [`search_latitude_rad`], `k = 0 … N`.
    fn search(&self, cap_rad: f64) -> (usize, Vec<f64>) {
        let steps = (2.0 * cap_rad / THERMAL_EQUATOR_STEP_RAD).ceil();
        // 1,200 for the cap of 60°; at most 1,800 for a cap of π/2.
        let steps = (steps as usize).max(2);
        let values = (0..=steps)
            .map(|k| self.at(det::sin(search_latitude_rad(cap_rad, steps, k))))
            .collect();
        (steps, values)
    }
}

/// The latitude (rad) of step `k` of `steps` of the search for the thermal
/// equator within `|φ| ≤ cap_rad`: `φ_k = −cap + 2 cap (k / N)`.
fn search_latitude_rad(cap_rad: f64, steps: usize, k: usize) -> f64 {
    -cap_rad + 2.0 * cap_rad * (k as f64 / steps as f64)
}

/// The surface wind (m/s, east and north) of the balance of the module
/// documentation ("The surface wind") for the pressure gradient
/// `(gradient_east_pa_m, gradient_north_pa_m)` (Pa/m), the Coriolis
/// parameter `f = 2Ω sin φ` (1/s), the air density `ρ` (kg/m³) and the
/// friction rate `r` (1/s): with `G = −∇p / ρ`,
/// `u = (r G_e + f G_n) / (r² + f²)`, `v = (r G_n − f G_e) / (r² + f²)`.
/// It always blows towards lower pressure, across the isobars by
/// `atan(r / |f|)`.
pub fn surface_wind(
    gradient_east_pa_m: f64,
    gradient_north_pa_m: f64,
    coriolis_per_s: f64,
    density_kg_m3: f64,
    friction_rate_per_s: f64,
) -> (f64, f64) {
    let (f, r) = (coriolis_per_s, friction_rate_per_s);
    let ge = -gradient_east_pa_m / density_kg_m3;
    let gn = -gradient_north_pa_m / density_kg_m3;
    let d = r * r + f * f;
    ((r * ge + f * gn) / d, (r * gn - f * ge) / d)
}

/// The circulation of one month ([`CirculationModel::month`]), cells in
/// index order.
#[derive(Clone, Debug, PartialEq)]
pub struct CirculationMonth {
    /// Sea-level pressure (Pa).
    pub pressure_pa: Vec<f64>,
    /// Surface wind towards the east (m/s).
    pub wind_east_m_s: Vec<f64>,
    /// Surface wind towards the north (m/s).
    pub wind_north_m_s: Vec<f64>,
    /// The thermal equator `φ_T` (rad), within
    /// [`THERMAL_EQUATOR_CAP_RAD`].
    pub thermal_equator_rad: f64,
}

/// The circulation of the twelve months ([`CirculationModel::monthly`],
/// [`monthly_circulation`]): months 1 to 12, cells in index order.
#[derive(Clone, Debug, PartialEq)]
pub struct Circulation {
    /// Monthly sea-level pressure (Pa).
    pub pressure_pa: [Vec<f64>; MONTHS],
    /// Monthly surface wind towards the east (m/s).
    pub wind_east_m_s: [Vec<f64>; MONTHS],
    /// Monthly surface wind towards the north (m/s).
    pub wind_north_m_s: [Vec<f64>; MONTHS],
    /// The thermal equator of each month (rad).
    pub thermal_equator_rad: [f64; MONTHS],
    /// The cells of a hemisphere.
    pub cells: Cells,
}

/// The circulation of a planet on a grid: the parameters, the cells and
/// what they give each cell of the grid, computed once.
#[derive(Clone, Debug)]
pub struct CirculationModel {
    params: CirculationParams,
    cells: Cells,
    gradient: Gradient,
    areas_sr: Vec<f64>,
    sin_lat: Vec<f64>,
    lat_rad: Vec<f64>,
    /// `f = 2Ω sin φ` (1/s).
    coriolis_per_s: Vec<f64>,
    /// The multigrid of the smoothing's matrix `diag(a_i) + (ℓ/a)² L`,
    /// which holds the matrix; none where `ℓ` is 0 (module documentation,
    /// "The smoothing").
    smoothing: Option<Multigrid>,
    /// The equatorial easterly's bands and weights (module documentation,
    /// "The equatorial easterly"); none where `L` is 0.
    easterly: Option<Easterly>,
}

/// The bands of latitude of the equatorial easterly and its weight at each
/// cell (module documentation, "The equatorial easterly"; ticket M4-41).
#[derive(Clone, Debug)]
struct Easterly {
    /// The band of each cell.
    band: Vec<u32>,
    /// The number of bands.
    bands: usize,
    /// Whether each band's centre lies within the Hadley cell of the north
    /// (`0 ≤ φ_k ≤ φ_H`) and of the south (`−φ_H ≤ φ_k ≤ 0`).
    north: Vec<bool>,
    south: Vec<bool>,
    /// `exp(−φ_i² / (2 L²))` of each cell.
    weight: Vec<f64>,
}

impl Easterly {
    /// The bands of the grid of `n` cells at the latitudes `lat_rad`, for
    /// the Hadley edge `hadley_rad` (at most π/2) and the half-width
    /// `width_rad` (positive), at least
    /// [`CirculationParams::EQUATORIAL_EASTERLY_MIN_SPACINGS`] mean spacings
    /// of the grid (ticket M4-53).
    fn new(lat_rad: &[f64], hadley_rad: f64, width_rad: f64) -> Self {
        let n = lat_rad.len();
        // At most `kuniumi_sphere::MAX_CELLS` cells: exact as f64.
        let spacing = (4.0 * PI / n as f64).sqrt();
        let least_rad = CirculationParams::EQUATORIAL_EASTERLY_MIN_SPACINGS * spacing;
        let width_rad = if width_rad < least_rad {
            least_rad
        } else {
            width_rad
        };
        // At least one band; about √(πn)/2 ≈ 0.89 √n (177 on 40,000 cells).
        let bands = ((PI / spacing).floor() as usize).max(1);
        let height = PI / bands as f64;
        let band = lat_rad
            .iter()
            .map(|&lat| {
                let k = ((lat + FRAC_PI_2) / height).floor() as usize;
                // The north pole falls in the last band.
                k.min(bands - 1) as u32
            })
            .collect();
        let centre = |k: usize| -FRAC_PI_2 + (k as f64 + 0.5) * height;
        let north = (0..bands)
            .map(|k| (0.0..=hadley_rad).contains(&centre(k)))
            .collect();
        let south = (0..bands)
            .map(|k| (-hadley_rad..=0.0).contains(&centre(k)))
            .collect();
        let weight = lat_rad
            .iter()
            .map(|&lat| {
                let x = lat / width_rad;
                det::exp(-0.5 * x * x)
            })
            .collect();
        Self {
            band,
            bands,
            north,
            south,
            weight,
        }
    }

    /// `U_t` (m/s, at most 0) of the zonal winds `east_m_s` over the cells of
    /// areas `areas_sr`: half the sum of the hemispheres' least zonal means
    /// within the Hadley cell (0 for a hemisphere without a band there),
    /// bounded above by 0.
    fn trades_m_s(&self, areas_sr: &[f64], east_m_s: &[f64]) -> f64 {
        let mut area = vec![0.0; self.bands];
        let mut sum = vec![0.0; self.bands];
        for (i, &k) in self.band.iter().enumerate() {
            area[k as usize] += areas_sr[i];
            sum[k as usize] += areas_sr[i] * east_m_s[i];
        }
        let (mut north, mut south) = (0.0_f64, 0.0_f64);
        let (mut any_north, mut any_south) = (false, false);
        for k in 0..self.bands {
            if area[k] > 0.0 {
                let mean = sum[k] / area[k];
                if self.north[k] && (!any_north || mean < north) {
                    north = mean;
                    any_north = true;
                }
                if self.south[k] && (!any_south || mean < south) {
                    south = mean;
                    any_south = true;
                }
            }
        }
        let trades = 0.5 * (north + south);
        if trades < 0.0 { trades } else { 0.0 }
    }
}

impl CirculationModel {
    /// The circulation of the parameters `params` on `grid`.
    ///
    /// # Panics
    ///
    /// If a parameter is not finite, or not positive where it must be
    /// (every one but `h`, `Ω` and `ℓ`, which may be 0), or as
    /// [`Gradient::new`].
    pub fn new(params: &CirculationParams, grid: &SphereGrid) -> Self {
        assert!(
            params.is_valid(),
            "CirculationModel needs finite positive parameters, got {params:?}"
        );
        let positions = grid.positions();
        let areas_sr: Vec<f64> = (0..grid.len() as u32).map(|i| grid.area_sr(i)).collect();
        let smoothing = (params.smoothing_length_m > 0.0).then(|| {
            let ratio = params.smoothing_length_m / params.radius_m;
            Multigrid::new(Laplacian::new(grid).matrix(&areas_sr, ratio * ratio))
        });
        let cells = Cells::new(params);
        let lat_rad: Vec<f64> = positions.iter().map(|&p| coords::lat_lon(p).0).collect();
        let easterly = (params.equatorial_easterly_width_rad > 0.0).then(|| {
            Easterly::new(
                &lat_rad,
                cells.hadley_edge_rad(),
                params.equatorial_easterly_width_rad,
            )
        });
        Self {
            params: *params,
            cells,
            gradient: Gradient::new(grid),
            areas_sr,
            sin_lat: positions.iter().map(|p| p.z).collect(),
            lat_rad,
            coriolis_per_s: positions
                .iter()
                .map(|p| 2.0 * params.rotation_rate_rad_s * p.z)
                .collect(),
            smoothing,
            easterly,
        }
    }

    /// The parameters.
    pub fn params(&self) -> &CirculationParams {
        &self.params
    }

    /// The cells of a hemisphere.
    pub fn cells(&self) -> &Cells {
        &self.cells
    }

    /// The number of cells of the grid.
    pub fn len(&self) -> usize {
        self.areas_sr.len()
    }

    /// Whether the grid has no cells.
    pub fn is_empty(&self) -> bool {
        self.areas_sr.is_empty()
    }

    /// `values` (one per cell) smoothed over `ℓ` (module documentation,
    /// "The smoothing"): the solution `x̃` of `(diag(a_i) + (ℓ/a)² L) x̃ =
    /// a ∘ x` by the conjugate gradient method preconditioned by the
    /// multigrid, to a relative residual of [`SMOOTHING_TOLERANCE`], from
    /// `values`; `values` themselves where `ℓ` is 0.
    fn smoothed(&self, values: &[f64]) -> Vec<f64> {
        let mut smoothed = values.to_vec();
        if let Some(multigrid) = &self.smoothing {
            let rhs: Vec<f64> = values
                .iter()
                .zip(&self.areas_sr)
                .map(|(x, a)| a * x)
                .collect();
            let solve = multigrid::conjugate_gradient(
                multigrid.matrix(),
                multigrid,
                &rhs,
                SMOOTHING_TOLERANCE,
                SMOOTHING_MAX_ITERATIONS,
                &mut smoothed,
            );
            debug_assert!(
                solve.converged(),
                "the smoothing did not converge: {solve:?}"
            );
        }
        smoothed
    }

    /// The circulation of a month whose mean sea-level temperatures are
    /// `sea_level_k` (K, one per cell; [`Temperature::sea_level_k`]),
    /// bounded above at [`MAX_SEA_LEVEL_TEMPERATURE_K`] (module
    /// documentation, "The temperature bound"): the thermal equator of
    /// their Legendre fit, the pressure of the belts and the thermal
    /// anomalies scaled to the mean pressure, and the winds of its gradient
    /// (module documentation), with the equatorial easterly where
    /// [`CirculationParams::equatorial_easterly_width_rad`] is positive
    /// ("The equatorial easterly"; ticket M4-41).
    ///
    /// # Panics
    ///
    /// If `sea_level_k` does not hold one temperature per cell, if a
    /// temperature is not finite and positive, or if the warmest exceeds
    /// [`MAX_TEMPERATURE_RATIO`] times the coldest (of the temperatures
    /// given, before the bound).
    pub fn month(&self, sea_level_k: &[f64]) -> CirculationMonth {
        let n = self.len();
        assert_eq!(
            sea_level_k.len(),
            n,
            "the circulation needs one temperature per cell: {} temperatures for {n} cells",
            sea_level_k.len()
        );
        // Written so that NaN fails.
        assert!(
            sea_level_k.iter().all(|&t| t > 0.0 && t.is_finite()),
            "the circulation needs finite positive temperatures"
        );
        let (mut coldest, mut warmest) = (f64::INFINITY, 0.0_f64);
        for &t in sea_level_k {
            if t < coldest {
                coldest = t;
            }
            if t > warmest {
                warmest = t;
            }
        }
        assert!(
            warmest <= MAX_TEMPERATURE_RATIO * coldest,
            "the circulation needs the temperatures of a month within a factor of 1,000 \
             of each other, got {coldest} K to {warmest} K"
        );
        // The bound: compared explicitly, so that a month at or below it is
        // its own, bit for bit, and copied only where a cell exceeds it.
        let bounded: Vec<f64>;
        let sea_level_k = if warmest > MAX_SEA_LEVEL_TEMPERATURE_K {
            bounded = sea_level_k
                .iter()
                .map(|&t| {
                    if t > MAX_SEA_LEVEL_TEMPERATURE_K {
                        MAX_SEA_LEVEL_TEMPERATURE_K
                    } else {
                        t
                    }
                })
                .collect();
            warmest = MAX_SEA_LEVEL_TEMPERATURE_K;
            if coldest > MAX_SEA_LEVEL_TEMPERATURE_K {
                coldest = MAX_SEA_LEVEL_TEMPERATURE_K;
            }
            &bounded[..]
        } else {
            sea_level_k
        };
        let p = &self.params;
        let fit =
            ZonalFit::from_cells(&self.areas_sr, &self.sin_lat, sea_level_k, ZONAL_FIT_DEGREE);
        let thermal_equator_rad =
            fit.warm_centre_rad(THERMAL_EQUATOR_CAP_RAD, THERMAL_EQUATOR_BAND_K);
        // The slopes of ψ on either side of the thermal equator.
        let (north_slope, south_slope) = (
            FRAC_PI_2 / (FRAC_PI_2 - thermal_equator_rad),
            FRAC_PI_2 / (FRAC_PI_2 + thermal_equator_rad),
        );
        // `B(ψ)` and `∂(ln B)/∂φ` (per radian) of the belts, and
        // `x = h (T̄/T − 1)`, the exponent of the thermal anomaly.
        let mut belts_pa = Vec::with_capacity(n);
        let mut belt_slope_per_rad = Vec::with_capacity(n);
        let mut anomaly = Vec::with_capacity(n);
        for (i, &temperature) in sea_level_k.iter().enumerate() {
            let lat = self.lat_rad[i];
            let psi = stretched_latitude_rad(lat, thermal_equator_rad);
            let (belts, slope) = self.cells.pressure_and_slope(psi);
            let dpsi = if lat >= thermal_equator_rad {
                north_slope
            } else {
                south_slope
            };
            let zonal = fit.at(self.sin_lat[i]).clamp(coldest, warmest);
            belts_pa.push(belts);
            belt_slope_per_rad.push(slope * dpsi / belts);
            anomaly.push(p.thermal_depth * (zonal / temperature - 1.0));
        }
        if self.smoothing.is_some() {
            anomaly = self.smoothed(&anomaly);
        }
        let mut pressure_pa = Vec::with_capacity(n);
        let (mut weighted, mut area) = (0.0, 0.0);
        for i in 0..n {
            let pressure = belts_pa[i] * det::exp(anomaly[i]);
            weighted += self.areas_sr[i] * pressure;
            area += self.areas_sr[i];
            pressure_pa.push(pressure);
        }
        let scale = p.mean_pressure_pa / (weighted / area);
        for pressure in &mut pressure_pa {
            *pressure *= scale;
        }
        // `∇p = p ∇(ln B + x)`: the belts' part exactly, northwards, the
        // anomaly's by least squares.
        let (east, north) = self.gradient.apply(&anomaly);
        let mut wind_east_m_s = Vec::with_capacity(n);
        let mut wind_north_m_s = Vec::with_capacity(n);
        for i in 0..n {
            let density = pressure_pa[i] / (p.gas_constant_j_kg_k * sea_level_k[i]);
            let per_m = pressure_pa[i] / p.radius_m;
            let (u, v) = surface_wind(
                per_m * east[i],
                per_m * (belt_slope_per_rad[i] + north[i]),
                self.coriolis_per_s[i],
                density,
                p.friction_rate_per_s,
            );
            wind_east_m_s.push(u);
            wind_north_m_s.push(v);
        }
        // The equatorial easterly (module documentation, "The equatorial
        // easterly"; ticket M4-41).
        if let Some(easterly) = &self.easterly {
            let trades = easterly.trades_m_s(&self.areas_sr, &wind_east_m_s);
            if trades < 0.0 {
                for (u, w) in wind_east_m_s.iter_mut().zip(&easterly.weight) {
                    *u += trades * w;
                }
            }
        }
        debug_assert!(
            pressure_pa.iter().all(|x| x.is_finite() && *x > 0.0),
            "a pressure is not finite and positive"
        );
        debug_assert!(
            wind_east_m_s
                .iter()
                .chain(&wind_north_m_s)
                .all(|x| x.is_finite()),
            "a wind is not finite"
        );
        CirculationMonth {
            pressure_pa,
            wind_east_m_s,
            wind_north_m_s,
            thermal_equator_rad,
        }
    }

    /// The circulation of the twelve months whose mean sea-level
    /// temperatures are `sea_level_k` (K, one `Vec` per month), each month
    /// by [`month`](Self::month).
    ///
    /// # Panics
    ///
    /// As [`month`](Self::month).
    pub fn monthly(&self, sea_level_k: &[Vec<f64>; MONTHS]) -> Circulation {
        let mut circulation = Circulation {
            pressure_pa: Default::default(),
            wind_east_m_s: Default::default(),
            wind_north_m_s: Default::default(),
            thermal_equator_rad: [0.0; MONTHS],
            cells: self.cells.clone(),
        };
        for (k, temperature) in sea_level_k.iter().enumerate() {
            let month = self.month(temperature);
            circulation.pressure_pa[k] = month.pressure_pa;
            circulation.wind_east_m_s[k] = month.wind_east_m_s;
            circulation.wind_north_m_s[k] = month.wind_north_m_s;
            circulation.thermal_equator_rad[k] = month.thermal_equator_rad;
        }
        circulation
    }
}

/// The monthly circulation of the planet `params` on `grid` from the
/// periodic temperatures of its energy balance (`temperature`, ticket
/// M4-02): [`CirculationParams::for_planet`] and
/// [`CirculationModel::monthly`] of the sea-level temperatures.
///
/// # Panics
///
/// As [`CirculationModel::new`] and [`CirculationModel::month`].
pub fn monthly_circulation(
    params: &PlanetParams,
    grid: &SphereGrid,
    temperature: &Temperature,
) -> Circulation {
    CirculationModel::new(&CirculationParams::for_planet(params), grid)
        .monthly(&temperature.sea_level_k)
}

#[cfg(test)]
mod tests;

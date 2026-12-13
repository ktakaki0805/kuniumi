//! The coupled periodic state of the sea surface, the winds and the
//! currents (design: 気候モデル / 計算の流れ; tickets M4-17, M4-20).
//!
//! The design's loop: "12か月を1年としてループし、各月で日射 → 気温 → 気圧と風
//! … の順に更新します。海流は年平均の風で年1回だけ解けば十分です。年ごとの差が十分
//! 小さくなるまで数年分回します". The sea surface with currents and upwelling
//! ([`super::sea_surface`], ticket M4-05) runs year after year, and after
//! each year the winds, the upwelling and the currents follow its
//! temperatures, so that the climate's winds and currents are those of its
//! own temperatures.
//!
//! # The loop
//!
//! [`coupled_sea_surface`], from the monthly sea-level temperatures
//! `start` (the energy balance without currents, ticket M4-02). For year
//! `y` = 1, 2, …:
//!
//! 1. the monthly circulation ([`CirculationModel::monthly`], ticket M4-03,
//!    with its thermal anomaly smoothed over 1,000 km; with the equatorial
//!    easterly of ticket M4-41, [`super::circulation`], "The equatorial
//!    easterly", in [`CirculationParams::for_planet`] since ticket M4-52)
//!    of the monthly
//!    sea-level air temperatures of year `y − 1` (of `start` for `y` = 1;
//!    with a single layer the sea surface's sea-level temperatures, below,
//!    "The drive"), or of their relaxation once the loop oscillates (below,
//!    "Relaxation");
//! 2. the currents of its annual-mean wind stress
//!    ([`OceanModel::currents`], ticket M4-04), solved once a year, and the
//!    coastal upwelling of its monthly stress
//!    ([`super::sea_surface::coastal_upwelling_m3_s`]), or with the Ekman
//!    overturning of ticket M4-36 where the sea surface's parameters ask
//!    for it, as the Climate stage's do since ticket M4-49, its Ekman
//!    fluxes ([`super::sea_surface::ekman_flux_m3_s`]);
//! 3. the sea surface with them ([`SeaSurfaceModel::from_stress`]; the energy
//!    balance and the ocean's basins are built once; with the Ekman
//!    overturning [`SeaSurfaceModel::from_stress_with_deep_water`], whose
//!    deep water is that of the monthly means of year `y − 1`, of `start` for
//!    `y` = 1, [`super::sea_surface::deep_water_temperature_k`],
//!    [`super::sea_surface`], "The deep water"; ticket M4-44; with the
//!    thermocline of ticket M4-41, the Climate stage's since ticket M4-52,
//!    [`SeaSurfaceModel::from_stress_with_waters`], whose
//!    thermocline follows the year's annual-mean zonal stress and whose
//!    thermocline water is made of the year's deep water and the warmest
//!    water of `start`, [`super::sea_surface`], "The thermocline"), its
//!    energy balance with the ice sheets of the monthly means of year
//!    `y − 1`, of `start` for `y` = 1 ([`EnergyBalance::ice_sheet_shares`],
//!    [`super::energy_balance`], "Ice sheets"; ticket M4-62): twelve
//!    months from the state at the end of year `y − 1`, or from the sea
//!    surface's warm start for `y` = 1, so that the first year is the first
//!    year of the sea surface of ticket M4-07, bit for bit, where `start`
//!    has no ice sheet;
//! 4. the loop stops when no monthly mean sea-level temperature has
//!    changed by more than [`PERIODIC_TOLERANCE_K`] (10⁻³ K, the models'
//!    own tolerance) from year `y − 1` (with the sea ice's thickness, nor
//!    any ice node's value at the year's end, [`super::sea_surface`], "The
//!    ice's thickness"; ticket M4-70) and none differs by more than it
//!    from the temperatures that drove the year's circulation (the same
//!    number until the loop is relaxed, below), and with the Ekman
//!    overturning the deep water of the year's means differs by at most it
//!    from the one the year ran with (ticket M4-45; until the loop is
//!    accelerated, below, at most the year's change up to rounding), or
//!    after [`MAX_YEARS`]
//!    years, and keeps year `y`; otherwise the balance step of ticket
//!    M4-15 with this year's model, its damping, the partial years of the
//!    model's frozen seas (tickets M4-32 and M4-33; [`super::sea_surface`],
//!    "The periodic state"; those left taken at once along their slow mode,
//!    ticket M4-34; with the mixed layer, its frozen seas and their air,
//!    ticket M4-38) and the extrapolation of the year's change of
//!    ticket M4-29, as in the periodic state of the energy balance
//!    ([`super::energy_balance`], "The periodic state", "The partial years"
//!    and "The extrapolation"), and year `y + 1`. The first year that
//!    settles is followed, once a run, by its step, its damping and the
//!    final extrapolation where the last two changes of the start allow it,
//!    and the loop goes on for a year (ticket M4-29); where they do not, the
//!    year is kept, the loop goes on, and the next year that settles is
//!    tried again and kept (ticket M4-32), unless its change is at most a
//!    ninth of the tolerance, below which an extrapolation the loop accepts
//!    (at most 9 times the change of the start, about the year's change)
//!    could hardly move it by the tolerance, and the year is kept at once
//!    (ticket M4-34); a
//!    loop that does not settle again within its years keeps the year that
//!    settled.
//!
//! One criterion: when the temperatures stop changing, so do the winds,
//! the upwelling and the currents made from them. The winds and currents
//! returned are those of the last year, made from the temperatures that
//! drove it (the year before's, or their relaxation), which differ from
//! the last year's by at most the tolerance. Until the loop oscillates
//! (or, with the Ekman overturning, stalls; "Relaxation") the coupling is
//! not damped: the temperatures that drive the circulation are the year
//! before's own.
//!
//! # The drive
//!
//! The circulation is made from the sea-level air temperature ("海面気温",
//! design: 気候モデル / 構成要素, row 気圧帯): with the mixed layer of ticket
//! M4-12 ([`super::sea_surface`], "The mixed layer"; the Climate stage's sea
//! surface since ticket M4-37) the monthly mean of
//! the air node above each ocean cell and of the land's temperature at sea
//! level ([`Coupled::air_temperature_k`]); with a single layer the sea
//! surface's sea-level temperatures, which are the air's, so that the loop
//! is that of ticket M4-17 bit for bit (ticket M4-35). The year's largest
//! residual is that of its air temperatures from those that drove its
//! circulation (with a single layer and until the loop is relaxed, the
//! year's change), and the loop settles when both the year's change of
//! the sea-level temperatures and that residual reach the tolerance.
//! Made from the sea surface's temperature instead, the coupled loops of 12
//! corners of the bounds tests and an orbit planet (13,000 km, 2,500 W/m²
//! and 10 bar without water; 1,500 km, 240-hour days, 2,500 W/m², all ocean
//! and 10 bar; obliquity 90°, e = 0.99 and 10 bar; 1,000 cells, seed 3) did
//! not settle within their 100 years with the mixed layer (last change 0.12
//! to 90 K), all of which settle with one layer: where the air is almost
//! isothermal (`D` up to 1,000 `D⊕`) and holds its seas only through the
//! air–sea coupling, the surfaces of corner 85's seas spread from 366–374 K
//! to 297–383 K, and the circulation turned those contrasts into thermal
//! highs and lows that moved the upwelling (the feedback of ticket M4-17,
//! "Convergence"); the air varies on the scale of the atmosphere's
//! transport. With the air temperature all 135 planets of the bounds tests
//! settle with the mixed layer at seeds 1, 2 and 3 (with the balance step
//! of [`super::sea_surface`] on each column's energy; a scratch scan of
//! ticket M4-35), in 1,658, 1,362 and 1,639 years summed, 11, 9 and 16 of
//! them relaxed, corner 85 in 10 years, corner 96 in 100, 100 and 99, the
//! slowest (10 with the single layer's partial years; ticket M4-38, below).
//! With the winter inversion on land only and the `A` and `D` of ticket
//! M4-37 they settle in 1,686, 1,333 and 1,679 years summed, 12, 7 and 17
//! of them relaxed, corner 85 in 10 years at seed 3, corner 96 in 90, 90
//! and 89 (a scratch scan of ticket M4-37). With the partial years of the
//! two layers' frozen seas (ticket M4-38; [`super::sea_surface`], "The
//! mixed layer") in 1,479, 1,239 and 1,492 years summed, 11, 10 and 16 of
//! them relaxed, corner 96 in 8, 10 and 8 years, the slowest corner 16 in
//! 77 at seed 1, orbit 0 in 58 at seed 2 and corner 19 in 71 at seed 3; at
//! seed 2 corners 49 and 51 and orbit 2 (Earth with obliquity 180°) now
//! relax and take 33, 43 and 27 years (17, 25 and 13) (a scratch scan of the
//! ticket). Off the bounds tests' planets corner 48 at obliquity 0°, whose
//! partial years swing its frozen seas between ice and open water, no
//! longer settled at most seeds; since the loop drops the partial years
//! once they swing (ticket M4-39; [`super::energy_balance`], "The swing")
//! it settles at each of the 23 of its 24 seeds and eccentricities that
//! settled before ticket M4-38, in 35 to 69 years, and the bounds planets'
//! loops at seeds 1 to 3 are the same bit for bit (a scratch scan of the
//! ticket).
//!
//! # Relaxation
//!
//! The loop is a fixed-point iteration `D_{y+1} = G(D_y)` of the monthly
//! sea-level temperatures `D_y` that drive the circulation of year `y`
//! (with the sea surface's own state carried from year to year): `G`
//! gives the year's temperatures `T_y` (its air temperatures, "The
//! drive"), and the loop takes `D_{y+1} = T_y`. On some planets at the
//! corners of the v1 range it swings from one year to the next instead of
//! settling (ticket M4-20): the year's lag between the temperatures and the
//! winds made from them, with a gain below −1 at the coastal upwelling near
//! the equator, makes the temperatures alternate between two years, or
//! cycle over three or four, around a state that exists. From the year
//! after the first year that *oscillates* the drive is relaxed,
//!
//! ```text
//! D_{y+1} = D_y + β (T_y − D_y),   β = 1/3 (RELAXATION)
//! ```
//!
//! which has the same fixed points (`T = D`) and multiplies a linear mode
//! of factor `λ` by `1 − β (1 − λ)` instead: an oscillation (`λ < 0`)
//! decays for any `λ > −5` and one of `λ = −2` vanishes, while a monotone
//! mode slows (`λ = 0.9` becomes 0.967): the relaxation of a fixed-point
//! iteration (W. R. Mann 1953, "Mean value methods in iteration", Proc.
//! Amer. Math. Soc. 4, 506–510), as in the under-relaxation of partitioned
//! coupled solvers (U. Küttler & W. A. Wall 2008, "Fixed-point
//! fluid–structure interaction solvers with dynamic relaxation", Comput.
//! Mech. 43, 61–72). So it is used only once the loop oscillates: year
//! `y ≥ 3` oscillates when the largest residual `max |T_y − D_y|` exceeds
//! the year before's and the residual `R_y = T_y − D_y` has reversed, this
//! year or the year before, `⟨R_y, R_{y−1}⟩ < 0` with the area-weighted
//! sum over every month and cell in order (the year before catches
//! cycles of about four years, which reverse every other year).
//! A growth without a reversal is a monotone drift, which the relaxation
//! would only slow (relaxed after any growth, two planets of the bounds
//! tests that settle slowly would not within the 100 years at seed 1;
//! ticket M4-20). An extrapolation of the year's change (ticket M4-29;
//! "The loop", step 4) interrupts the iteration: the residuals of the
//! [`EXTRAPOLATION_WAIT_YEARS`] + 1 years after it (its jump, then the
//! winds' answer to it) are not compared, nor that of a year extrapolated
//! by the final extrapolation (Earth's loop at seed 3 on 1,000 cells grew
//! by 9 % three years after an extrapolation, reversed, and was relaxed
//! otherwise). Before it the loop
//! is that of ticket M4-17 bit for bit, and Earth never oscillates
//! (below, "Convergence"). [`Coupled::relaxed_from_year`] gives the first
//! relaxed year.
//!
//! **Anderson's acceleration** (ticket M4-44). With the Ekman overturning
//! the loop of the hot, fast water worlds has modes of both kinds: the
//! upwelling's feedback on the circulation, through the thermal highs and
//! lows of the contrasts it makes, swings from one year to the next with a
//! gain far below −1, and the deep water follows the coldest water, which
//! the upwelling ties to it, a slow mode; no `β` settles both
//! ([`super::sea_surface`], "Limitations"; the prototype of ticket M4-42:
//! `β` down to 0.03 and Aitken's dynamic relaxation). So once such a loop
//! is relaxed the drive, the start of the next year (after the balance
//! step, its damping, the partial years and the extrapolation) and the next
//! year's deep water are Anderson's acceleration of the year's map from
//! them to the year's air temperatures, the start it gives and the deep
//! water of its means (D. G. Anderson 1965, "Iterative procedures for
//! nonlinear integral equations", J. ACM 12, 547–560; H. F. Walker & P. Ni
//! 2011, "Anderson acceleration for fixed-point iterations", SIAM J. Numer.
//! Anal. 49, 1715–1735; `coupling::anderson`): of depth 5 with the mixing
//! 0.5, the residual weighted by each month's cell area for the drive,
//! twelve times each cell's area and twelve times the mean area of a cell
//! for the state's cells and air nodes and twelve times the sphere's for
//! the deep water, the history cleared and the relaxation 0.2 taken where
//! the weighted sum of squares of the residual has more than doubled from
//! the year before, and the relaxation 0.5 where a step would leave a value not
//! finite or below half the smallest temperature, or the least squares are
//! singular; the deep water bounded to `[T_fz, T_c]`. Its fixed points are
//! the loop's (`T = D`, a periodic start and the deep water of the year's
//! means). Since ticket M4-45 a step is refused too where it would leave a
//! value at or above twice the largest of the iterate and its image
//! (`anderson::ANDERSON_UPPER_FACTOR`; the circulation needs a month's
//! temperatures within a factor of 1,000, and in the scans of ticket M4-44's
//! review the accepted steps stayed within 2.9 % above the range of the
//! year's drive and air temperatures), and the loop settles only once the
//! deep water's own residual is within the tolerance too ("The loop", step
//! 4; in those scans at most 1.0 × 10⁻⁴ K where the loops settled); in the
//! scans of the bounds planets at seeds 1 to 3 neither changes a loop (the
//! ticket's prototype: every state the same bit for bit). With it and the
//! deep water 130, 134 and 135 of the 135 planets of
//! the bounds tests settle at seeds 1 to 3 with the stage's `A` and `D`
//! (125, 125 and 127 before) and 130, 134 and 135 with the `A` and `D` of
//! ticket M4-40's fit (124, 124 and 127), every one that settled before
//! still settling ("Convergence"). Its outcome on the planets it leaves is
//! sensitive to its weights: with each air node weighted by its own cell's
//! area instead of the mean, 131, 132 and 133 settle at the fit (corners
//! 113 and 115 at seed 2 and 112 and 113 at seed 3 lost, 113 at seed 1
//! gained; the ticket's scratch scans). It acts with the overturning only:
//! without it the relaxation settles every planet of the bounds tests,
//! and the acceleration would shorten their loops (1,262, 1,190 and 1,229
//! years summed against 1,479, 1,239 and 1,492) but lose corner 51 at seed
//! 2 (the prototype of ticket M4-44), so the loops without the overturning
//! are those before, bit for bit. Since the Climate stage takes the
//! overturning (ticket M4-49) every relaxed loop of the stage is
//! accelerated, the dry planets' too (whose only seas are the cells at the
//! sea level).
//!
//! **The land and the damping** (ticket M4-56). The state the acceleration
//! takes is the ocean's, its cells and their air nodes
//! (`accelerated_nodes`): a land cell's start is the year's own, after the
//! balance step, its damping, the partial years and the extrapolation, and
//! so are the ice nodes of the sea ice's thickness (ticket M4-71; with them
//! in it from ticket M4-70, their 0 where there was no ice lowered the
//! bound of the guard above, half the smallest value, to 0, and a planet
//! without any ice, corner 113 of the bounds tests, took other steps than
//! without the thickness and no longer settled at seeds 2 and 3). And once
//! the loop is accelerated the step's damping ([`super::energy_balance`],
//! "The periodic state", "Damping") is released: each node's factor
//! doubles back towards 1 every year and no longer halves, so that within
//! [`super::energy_balance::STEP_DAMPING_HALVINGS`] years every shift is
//! whole. Both keep the map the acceleration takes a map of its iterate:
//! the fixed points are the loop's (a periodic state repeats its land's
//! start, and its shifts are 0 whatever their factors), and on a planet
//! without land the acceleration's values are those before. Off the bounds tests' box (the
//! 864 planets of ticket M4-38's scan, 1,000 cells) 10 accelerated loops
//! were not periodic after 100 years, 9 of which the loop without the
//! relaxation, or relaxed by `β` alone, settles (the ticket's scratch
//! probe):
//! - 7 of the dry corner 16's (1,500 km, 8-hour days, a 90-day year,
//!   2,500 W/m², no water, 0.1 bar): in every year from the 20th the
//!   largest change lay on the land's highlands (5.2 to 10.5 km above the
//!   sea level), in most of them where the surface crosses the snow's ramp
//!   (at seed 7, 90°, e = 0.0167, equatorial cells of 5.5–5.8 km about the
//!   equinoxes, 14 K a year on average, up to 57 K). A land cell holds only
//!   its air column and keeps `e^{−z}` of its start through its year
//!   (corner 16: 13 %, `z` = 2.04; [`super::energy_balance`], "The step's
//!   snow and sea ice"), so that its own year and the step settle it, while
//!   the acceleration made its start a combination of earlier starts, which
//!   the year threw back through the ramp, a map whose slope jumps at the
//!   ramp's ends, across which the acceleration's secant model does not
//!   hold; on a dry planet the circulation reaches the land only through
//!   the few seas' diffusion;
//! - corner 48 (the same with the most water, all ocean) at obliquity 45°
//!   and e = 0.3 at seeds 4 and 7: its residual stayed at 0.34 to 11 K
//!   through 96 accelerated years, while the step's damping, which halves a
//!   factor where a drift turns and grows and doubles it where the drift
//!   keeps its sign, kept 37 to 359 of its 2,000 nodes below 1, a count
//!   changing every year: the drift of an accelerated year runs from the
//!   acceleration's start, so its reversals are the acceleration's own, and
//!   the map changed under a method made for a fixed map (Anderson 1965;
//!   Walker & Ni 2011).
//!
//! With both, 9 of the 10 settle (corner 16's in 30 to 67 years, corner
//! 48's in 23 and 41); the tenth (corner 16 at seed 2, 90°, e = 0.3) is the
//! slow mode of its energy balance of the sea surface's `A` and `D`, which
//! alone does not settle either (follow-up M4-57). Every loop of the 864 and
//! of the bounds planets at seeds 1 to 3 that settled still settles. Left
//! out of the acceleration without the damping released, corner 48's two
//! stay; held instead of released (its factors applied as they stand,
//! never updated), the damping settles them too, but in a corner 48 state
//! other than the one the loop without relaxation reaches for 8 more loops
//! of the 864 (below); off once accelerated, corner 114 of the bounds tests
//! at seed 1 no longer settles. Some planets have several periodic states:
//! corner 48 at 45° one with a cold equatorial band between warm bands at
//! about 15–25° N and S, which the loop without relaxation reaches, and one
//! with a warm equator, up to 12 K warmer there and cooler at middle and high
//! latitudes (at seed 4, 5.7 K RMS apart, the global mean the same). The
//! accelerated loop reaches one or the other: of the 38 corner 48 loops
//! that settle both accelerated and without relaxation, 14 at the other
//! (13 of 36 before; at seed 4 the cold equator's, at seed 7 the warm
//! one's). Against the loops before, the settled states of the 864 are the
//! same within 0.01 K but 3 (542 bit for bit; corner 48 at 45°, e = 0.3,
//! seed 8 and at 0°, e = 0.0167, seed 2 at the other state, 5.8 and 18.4 K
//! RMS apart; orbit 0 at seed 5 within 1.05 K), and those of the bounds
//! planets but 2 (corners 113 and 114 at seed 1, 3.4 and 3.0 K RMS).
//!
//! **The stall** (ticket M4-48). With the Ekman overturning the loop of
//! many Earth-parameter worlds neither settles nor oscillates: its
//! equatorial ocean and the circulation's thermal anomaly drive each other
//! (a warm anomaly makes a low whose winds, down the pressure gradient near
//! the equator, weaken the easterly stress and the equatorial Ekman
//! divergence that cool it: the Bjerknes feedback, J. Bjerknes 1969,
//! "Atmospheric teleconnections from the equatorial Pacific", Mon. Wea.
//! Rev. 97, 163–172), so that from one year to the next anomalies of up to
//! about 9 K over thousands of kilometres trade places along the equator,
//! the residual's area-weighted inner product with the year before's stays
//! positive (no reversal) and its largest value stays at 7–12 K (the
//! world of seed 1 made on 160,000 cells; on the 10,000-cell worlds of
//! other seeds the last year's change is 4.6–17.7 K): the
//! sea-surface temperature mode of an ocean whose currents and winds follow
//! its temperatures at once (J. D. Neelin 1991, "The slow sea surface
//! temperature mode and the fast-wave limit", J. Atmos. Sci. 48, 584–606),
//! which with the annual cycle becomes chaotic in intermediate coupled
//! models (F.-F. Jin, J. D. Neelin & M. Ghil 1994, "El Niño on the devil's
//! staircase: annual subharmonic steps to chaos", Science 264, 70–72; E.
//! Tziperman, L. Stone, M. A. Cane & H. Jarosh 1994, "El Niño chaos:
//! overlapping of resonances between the seasonal cycle and the Pacific
//! ocean–atmosphere oscillator", Science 264, 72–74). Others fall by about
//! 0.9 a year, a slow mode. So with the overturning the loop is relaxed,
//! and accelerated, also from the year after it *stalls*: a year `y` whose
//! largest residual exceeds `STALL_FRACTION` (1/2) times that of
//! `STALL_YEARS` (3) years before, `R_y > ½ R_{y−3}` (`stalls`, the
//! residuals of every year from the second), a loop that falls by less than
//! `2^{−1/3}` ≈ 0.79 a year or not at all. Its fixed points are the loop's,
//! so it settles where the loop's own years would (on Earth's 10,000- and
//! 40,000-cell worlds of seed 1 the same state to every digit printed, in
//! 22 and 28 years instead of 46 and 56). Where the loop's own years are
//! chaotic it reaches the periodic state, unstable as it is, that the
//! design asks for (計算の流れ: "年ごとの差が十分小さくなるまで"), the
//! climatology of a year that repeats, as the moisture's Newton–Krylov
//! step does (ticket M4-23): on the world of seed 1 made on 160,000 cells,
//! resampled to 40,000, the mean of 60 of its chaotic years lies 0.56 K RMS
//! from the periodic state over the ocean (0.97 K within 10° of the
//! equator, where the years vary by 3.6 K RMS), its cold tongue a little
//! broader and less deep (the ticket's prototype). A loop that has settled
//! once (the year of its final extrapolation, "The loop", step 4) no longer
//! stalls, for good, where the oscillation's test resumes once the years
//! after an extrapolation have passed; and unlike that test the stall
//! compares the residuals across the years after an ordinary extrapolation
//! of the year's change (ticket M4-29). The loops that halve their residual
//! within three years, as most of the bounds planets, are those before, bit
//! for bit; a loop near its tolerance may stall where an extrapolation
//! lifts its residual (Earth's 1,000-cell loop of seed 3 on the Ekman
//! transport of ticket M4-44, `r_E` on every grid: in year 18, settling in
//! the same 20 years). It acts with the overturning only, and not with `β`
//! = 1 (`Control`). On that transport, which is not the model's since
//! ticket M4-45, corner 115 of the bounds tests at seed 3 no longer settles
//! with the stall (11.4 K after 100 years, accelerated from year 6; 66 years
//! before), while on the model's it settles in 31 (29 before). In the
//! Climate stage (ticket M4-49) Earth's loop never oscillates but stalls:
//! on the world of seed 1 it is accelerated from year 11 on 40,000 cells
//! and from year 12 on 10,000, and settles in 28 and 22 years; with the
//! equatorial easterly and the thermocline (ticket M4-52) from years 20 and
//! 14, in 25 and 20 years (without the stall the 40,000-cell loop is never
//! relaxed and settles in 32 years, the 10,000-cell loop oscillates and is
//! relaxed from year 21, settling in 26).
//!
//! Earth's slow mode is the coupling's own, on the equator (ticket M4-47;
//! traces of the ticket's scratch probe on the world of seed 1). Without the
//! stall and the relaxation the largest residual falls by about 0.75 a year
//! on 40,000 cells and 0.74 on 10,000 (years 12 to 46 and 12 to 42; the
//! year's change from 10⁻³ K to 10⁻⁵ K in 16 and 15 years, against 32 on
//! 40,000 cells before the equatorial easterly and the thermocline, about
//! 0.87 a year, ticket M4-43, and 6 without the overturning, about 0.46,
//! ticket M4-38). 57 to 79 % of its area-weighted square lies within 15° of
//! the equator and its largest value within 3.4° of it: warm and cold
//! anomalies of the annual mean, centred on the equator, drift westwards by
//! about 15–25° of longitude a year, a new one of the other sign rising in
//! the east (on 40,000 cells in the large ocean, about 55–60° apart, from
//! about 145° E to 60° E; on 10,000 in the ocean between 95° E and 150° E;
//! years 24 to 27). The residuals of two years running are so far from
//! parallel (their cosine −0.21 to 0.47, about 0.15 on average), and the
//! extrapolation of the year's change of ticket M4-29, which takes a mode
//! whose changes keep their direction, is never taken in those loops (48 and
//! 43 years). The deep water stays at the freezing point throughout, the
//! upwelling's volume is constant from about year 10 on 40,000 cells (185 Sv)
//! and year 8 on 10,000 (166 Sv), at most 5 and 12 % of the residual's square
//! lies poleward of 60°, and with the drive held at that of year 12 (its
//! circulation, currents, upwelling and thermocline fixed) the sea surface's
//! own years settle: the year's change falls below the tolerance within 4
//! years on 10,000 cells (by 0.17 to 0.4 a year) and 9 on 40,000 (by 0.3 to
//! 0.65, then the extrapolation of the year's change after year 19, its
//! changes now parallel). So the slow mode is the circulation's answer to the
//! equatorial temperatures, the Bjerknes feedback above, which decays slowly,
//! not the deep water, the upwelling's volume or the frozen seas' partial
//! years. The stall takes it only just: its factor lies below the stall's
//! `2^{−1/3}` ≈ 0.79, but the largest residual, whose cell moves along the
//! equator, falls by 0.54 to 1.04 in single years from year 10 on 40,000
//! cells (0.43 to 1.23 on 10,000) and by 0.31 to 0.57 in three years from
//! year 12 (0.23 to 0.63), about the stall's half, and the loop stalls in the
//! first year whose three years fall by less than a half (year 19 on 40,000
//! cells, to 0.504 of year 16's, after three-year factors of 0.18 to 0.49;
//! year 13 on 10,000, 0.588, after 0.09 to 0.43). Earth's bound of 30 years
//! (`earth_reaches_its_coupled_periodic_state`, the goal of ticket M4-47)
//! holds with the stall only: without it the 40,000-cell loop takes 32.
//!
//! The relaxation alone did not settle a planet whose thermal equator, then
//! the warmest latitude, jumped between two latitudes from one year to the
//! next (ticket M4-20): the argument of a maximum is a discontinuous
//! function of the temperatures, and where two latitudes are almost equally
//! warm the loop may have no fixed point, the circulation of either making
//! the other warmer. The thermal equator is now the warm centre of the
//! temperatures, a continuous function of them ([`super::circulation`],
//! "The thermal equator"; ticket M4-21), and those planets settle (below).
//!
//! # Convergence
//!
//! Measured in ticket M4-17 (Earth's parameters, the Earth-parameter
//! worlds through the Crust stage): the largest change of a year falls by
//! a factor of 2 to 4 each year; the loop settles in 11 years on 10,000
//! cells (seeds 1, 2, 3: 11, 12, 11), 12 on 40,000 (12, 12, 12) and 11 on
//! 650,000 (seed 1), against 7 years for the sea surface alone. Without the
//! smoothing of the circulation's thermal anomaly ([`super::circulation`],
//! "The smoothing") it does not settle: the coastal upwelling and the
//! thermal highs and lows near the equator drive each other at the scale of
//! the cells. On the 40,000-cell world of the calibrations of tickets M4-05
//! and M4-06 the coupled state keeps them, with their parameters: a mean
//! surface temperature of 288.01 K and a `P₂` coefficient of −27.95 K
//! (targets 288.0 ± 0.3 and −28.0 ± 0.5 K), a precipitation of 1.09 m/yr
//! (1.0 ± 0.1) at the gust speed of 2 m/s (288.02 K, −27.94 K and 1.09 m/yr
//! with the thermal equator of ticket M4-03; ticket M4-21).
//!
//! Earth's loop never oscillates, so it is not relaxed: on 1,000 cells
//! (seeds 1, 2, 3), 1,200 (seed 5), 1,500 (seed 3), 10,000 and 40,000
//! (seeds 1, 2, 3) the largest residual falls every year (ticket M4-20),
//! and so it does on 650,000 (seed 1; the sequence of ticket M4-17). With
//! the warm centre as the thermal equator (ticket M4-21) it is not relaxed
//! on any of them either, and settles in the same years on 10,000, 40,000
//! and 650,000 cells. With the Ekman overturning in the stage (ticket
//! M4-49) it still never oscillates, but it stalls and is relaxed, and
//! accelerated, from the year after ("Relaxation", "The stall"); so it does
//! with the equatorial easterly and the thermocline (ticket M4-52). Its
//! slow mode, the coupling's on the equator, is described with the stall
//! ("Relaxation", "The stall"; ticket M4-47).
//!
//! The 135 planets of the bounds tests (Earth, the 128 corners of the v1
//! range and 6 planets at the bounds of the orbit; 1,000 cells, seed 3):
//! without the relaxation 109 settle and 26 do not within the 100 years,
//! mostly planets with a 10-bar atmosphere, an 8-hour day or no water
//! (ticket M4-17). With it 125 settled and 10 did not (ticket M4-20): 8
//! corners and a planet at obliquity 90° with e = 0.99 whose thermal
//! equator, then the warmest latitude, jumped (most of them with 240-hour
//! days and 10 bar, whose two poles take turns as the warmest in a month
//! near an equinox), and Earth at e = 0.99. With the continuous thermal
//! equator of ticket M4-21 all settle but Earth at e = 0.99, whose monthly
//! winds reach about 700 m/s (last change 201 K), beyond the circulation's
//! range of validity: 134 of the 135, 32 of them relaxed (38 before), in
//! 1,928 years summed over the 135 (2,872 before). At seeds 1 and 2, 129
//! and 133 settle (123 and 126 before); at seed 1 corners 74 and 91, which
//! settled before in 98 and 90 years, do not (their residual 2.0 and
//! 2.4 × 10⁻³ K after 100 years, still falling), nor 64 and 66, whose
//! thermal equator stays at −1° all year (the equatorial upwelling of
//! ticket M4-20), the thin, fast planet at obliquity 90° and e = 0.99
//! (1.4 × 10⁻³ K) and Earth at e = 0.99; at seed 2 those two. On 10,000
//! cells (seed 3) 133 settle (122 before, 11 of the 13 left planets whose
//! thermal equator jumped), all but the same two, in 1,310 years summed
//! (2,524 before). Since the zenith angle law of the albedo (ticket M4-10)
//! the thin, fast planet at obliquity 90° and e = 0.99 under 2,500 W/m²
//! did not settle on 1,000 cells at seed 3 either: its monthly means reach
//! 14,000 K and its winds reached 13,000 m/s, and relaxed from year 4 it
//! still changed by 65 to 105 K a year after 100 to 400 years, the residual
//! of a mode whose gain exceeds 1 (the relaxed loop's `λ` of 0.96 to 1.13
//! for 50 years), through the coastal upwelling of those winds (ticket
//! M4-26). Since the circulation takes the sea-level temperatures bounded
//! at the critical temperature of water ([`super::circulation`], "The
//! temperature bound"; ticket M4-26) all 135 settle at seeds 2 and 3, the
//! thin, fast planet in 18 years at seed 3 without relaxing (59 at seed 1,
//! 64 at seed 2 and 79 on 10,000 cells, relaxed from years 4, 9 and 10) and
//! Earth at e = 0.99 in 10 or 11 at each seed and on 10,000 cells, never
//! relaxed; every other planet's loop is the same, bit for bit. At seed 1
//! corners 16, 64, 66 and 74 still do not (their last change 1.7 × 10⁻³,
//! 2.0, 0.60 and 2.3 × 10⁻³ K). Since the sea ice of ticket M4-11, with
//! `A` and `D` fitted again, every climate changes: at seed 3 all 135
//! still settle, 17 of the corners relaxed (corner 72 no longer, corner
//! 80 from year 7), in 1,545 years summed over Earth and the 128 corners;
//! at seed 1 corners 16 and 89 do not (1.9 × 10⁻³ and 1.3 × 10⁻² K after
//! 100 years) and 64, 66 and 74 do; at seed 2 all of Earth and the corners
//! settle. Earth's loop is still never relaxed and settles in 16 years on
//! 10,000 cells and 17 on 40,000 (12 before), 1.18 × 10⁻³ K from the
//! fixed point it reaches in 25 (the scratch runs and tests of ticket
//! M4-11; follow-up M4-29). Since the sea's ramp from its freezing point
//! and the winter inversion of ticket M4-28, with `A` and `D` fitted
//! again, every climate changes again: at seed 3 Earth and the 128
//! corners still settle, 18 of the corners relaxed (corner 83 from year
//! 4; corner 80's loop, relaxed from year 8, would now settle without
//! relaxing in 26 years), in 1,521 years summed; at seed 1 corner 16 does not (1.3 ×
//! 10⁻³ K after 100 years) and 89 does; at seed 2 all settle (1,516 and
//! 1,151 years summed). Earth's loop is never relaxed and settles in
//! 22 years on 40,000 cells (15 to 25 on the 1,000 cells of seeds 1 to 3;
//! the scratch runs and tests of ticket M4-28). With the extrapolation of
//! the year's change and the final extrapolation of ticket M4-29 Earth's
//! loop settles in 18 years on 40,000 cells and 19 on 10,000, 8.9 × 10⁻⁵ K
//! and 6.7 × 10⁻⁵ K from the loop run on to 10⁻⁵ K (9.2 × 10⁻⁴ and
//! 1.40 × 10⁻³ K, against 10⁻⁶ K, with the first alone in the prototype of
//! the ticket, which extrapolates once, early: the year's changes are no
//! longer parallel after it), and on 1,000 cells in 19, 15 and 12 years at
//! seeds 1 to 3 (25, 18 and 15 before), never relaxed. Of the bounds
//! tests' planets (1,000 cells) every coupled loop settles at seeds 1, 2
//! and 3 (corner 16 at seed 1 in 99 years), 17, 8 and 18 of them relaxed,
//! in 1,513, 1,158 and 1,531 years summed over Earth and the 128 corners
//! (1,516, 1,151 and 1,521 before); at seeds 4 to 8 corners 80 and 82 at
//! seed 7 do not, as before (a scratch tool of ticket M4-29). With the
//! partial years of the sea surface's frozen seas (ticket M4-33) Earth's
//! loop settles in 15 years on 40,000 cells and 14 on 10,000, 5.8 × 10⁻⁴ K
//! and 1.6 × 10⁻⁴ K from the loop run on to 10⁻⁵ K (18 and 19 years,
//! 9.5 × 10⁻⁵ and 7.0 × 10⁻⁵ K, with the energy balance's partial years of
//! ticket M4-32 alone), never relaxed; of the bounds tests' planets (1,000
//! cells) every loop settles at seeds 1, 2 and 3, 18, 8 and 18 of them
//! relaxed (19, 8 and 20 before: corners 49 and 51 no longer at seed 3, 49
//! at seed 1), in 1,461, 1,116 and 1,473 years summed over Earth and the 128
//! corners (1,641, 1,248 and 1,671): corner 96 in 10 years instead of 99 at
//! each seed, corner 64 in 15, 13 and 13 instead of 66, 49 and 62, while
//! most corners of 400 W/m² without water (0–15 and 70–79, whose only seas,
//! the cells at the sea level, lie under ice) take a year or two more (a
//! scratch scan of the ticket). With the partial years' slow mode of ticket
//! M4-34 ([`super::energy_balance`], "The slow mode") Earth's loop settles
//! in 16, 16 and 15 years on 40,000 cells at seeds 1 to 3 (15, 17 and 16)
//! with 43, 45 and 42 partial years of its frozen seas (89, 87 and 85), and
//! in 15, 18 and 22 on 10,000 (14, 18 and 22), at seed 1 2.3 × 10⁻⁴ K from
//! the loop run on to 10⁻⁵ K on 40,000 cells, never relaxed but on 10,000
//! cells at seed 3, as before; a snowball (Earth at 1,282 W/m², 10,000
//! cells) in 7 years with 13 partial years (34). With the mixed layer of
//! ticket M4-12, which runs no partial years, and the circulation of its air
//! temperature ("The drive"; ticket M4-35) Earth's loop settles in 21 years
//! on 40,000 cells and on 10,000, never relaxed, within 8.2 × 10⁻⁵ K of the
//! loop run on to 10⁻⁵ K on 10,000 cells (28 years on 40,000 cells with the
//! circulation of the sea surface's temperature, in the prototype of the
//! ticket). In the Climate stage since ticket M4-37, with the winter
//! inversion on land only and `A` and `D` fitted again, in 23 years on
//! 40,000 cells and 22 on 10,000, never relaxed, 7.4 × 10⁻⁵ K from the
//! loop run on to 10⁻⁵ K (31 years) on 40,000 cells, and in 22, 20 and 20
//! years on the 1,000 cells of seeds 1 to 3. With the partial years of the
//! two layers' frozen seas (ticket M4-38) in 19 years on 40,000 cells and
//! 16 on 10,000, never relaxed, 4.3 × 10⁻⁵ K from the loop run on to
//! 10⁻⁵ K (25 years) on 40,000 cells, and in 15, 14 and 16 years on the
//! 1,000 cells of seeds 1 to 3. With the Ekman overturning of ticket
//! M4-36, before the stage took it (ticket M4-49), 125, 125 and
//! 127 of the bounds tests' planets settled at seeds 1 to 3 with the stage's
//! `A` and `D`, the hot, fast water worlds among the corners not
//! ([`super::sea_surface`], "Limitations"); since the sea surface's solver
//! fallbacks of ticket M4-42 every one of them stays finite, where corners
//! 120 and 122 panicked before (a scratch scan of the ticket). With the deep
//! water and the acceleration of ticket M4-44 ("Relaxation") 130, 134 and
//! 135 settle, in 2,038, 1,760 and 1,731 years summed (2,586, 2,390 and
//! 2,537), every one that settled before still settling and Earth's loop
//! the same bit for bit; left are corners 112, 113, 115, 122 and 57 at seed
//! 1 and 112 at seed 2 (a scratch scan of the ticket). With the friction of
//! the overturning's Ekman transport at the grid's resolution of ticket
//! M4-45 ([`super::sea_surface`], "The friction of the grid") all 135
//! settle at seeds 1 to 3 with the stage's `A` and `D` and with those of
//! ticket M4-40's fit, in 1,558, 1,425 and 1,415 and in 1,591, 1,458 and
//! 1,433 years summed (2,038, 1,760 and 1,731 and 2,034, 1,871 and 1,836
//! before), Earth's loop on 10,000 and 40,000 cells the same bit for bit;
//! on 10,000 cells 7 of the 11 hot water worlds settled at seed 3 (4
//! without it), but corner 122, which settled without it, did not end within
//! 30 minutes (a scratch scan of the ticket; below, ticket M4-46). Earth's own
//! loop with the overturning and M4-40's `A` and `D` settled in 46 and 56
//! years on 10,000 and 40,000 cells, never relaxed, but on 160,000 changed
//! by 15–26 K a year from its third year to its hundredth, never relaxed
//! (ticket M4-43). The world of seed 1 is made on each grid, by its plate
//! tectonics, and it was that world, not the grid: resampled to 40,000
//! cells by the nearest cell it did not settle either (21.4 K after 100
//! years), and the 40,000-cell world resampled to 160,000 cells settled as
//! on 40,000; on 10,000 cells 8 of the Earth-parameter worlds of seeds 1 to
//! 16 did not settle (6 changing by 4.6–17.7 K in their last year, 2
//! falling by about 0.92 a year), all 16 in 18–22 years without the
//! overturning. About three quarters of their change lay in the open
//! ocean within 10° of the equator; with the circulation's thermal anomaly
//! held the loop settled, with its zonal fit and thermal equator held it
//! did not ("Relaxation", "The stall"). Since the stall (ticket M4-48)
//! the world of seed 1 settles in 22, 28, 28, 39 and 34 years on 10,000,
//! 40,000, 80,000, 160,000 and 650,000 cells, accelerated from years 12,
//! 11, 12, 7 and 8, and each of the 10,000-cell worlds of seeds 1 to 16 in
//! 22 to 30 years; with the stage's `A` and `D` Earth's 10,000-cell worlds
//! of seeds 1 to 16 in 19 to 30 years (19 to 60 before), Earth's 40,000-cell
//! loop the same bit for bit (23 years, it does not stall); the bounds
//! planets at seeds 1 to 3 all settle, 117 to 124 of the 135 a seed the
//! same bit for bit, in 1,414, 1,408 and 1,397 years summed with M4-40's
//! `A` and `D` and 1,424, 1,374 and 1,359 with the stage's (1,591, 1,458
//! and 1,433 and 1,558, 1,425 and 1,415 before), the slowest corner 113 at
//! seed 2 with M4-40's (74 years, 30 before), corner 48 in 31 to 33 years
//! instead of 71 to 79; without the overturning every loop is the same bit
//! for bit (scratch scans of the ticket).
//! In the Climate stage with the overturning and the `A` and `D` fitted
//! with it (ticket M4-49; [`super::sea_surface`], "Calibration") Earth's
//! loop settles in 28 years on 40,000 cells and 22 on 10,000 (seed 1; 19
//! and 16 before), accelerated from its stall in years 11 and 12, 3.98 ×
//! 10⁻⁴ K and 3.65 × 10⁻⁴ K from the loop run on to 10⁻⁵ K (44 and 31
//! years; without the stall, ticket M4-43's implementation, 56 and 46
//! years, never relaxed, its slowest mode falling by about 0.87 a year, and
//! to 10⁻⁵ K in 88 and 70), on 160,000 cells in 39 (the stage's timing of
//! ticket M4-49, below, "Cost"), and in 16, 17 and
//! 18 years on the 1,000 cells of seeds 1 to 3; every planet of the bounds
//! tests settles at seeds 1 to 3, every model of the stage without a
//! warning, in the coupled loops' 1,414, 1,408 and 1,397 years summed above
//! (ticket M4-49's scratch scan of the stage).
//! With the circulation's equatorial easterly and the thermocline in the
//! stage, and `A`, `D` and the gust speed fitted again (ticket M4-52;
//! [`super::sea_surface`], "The thermocline" and "Calibration"), Earth's
//! loop settles in 25 years on 40,000 cells, 20 on 10,000 and 27 on
//! 160,000 (seed 1), accelerated from its stall in years 20 and 14 on the
//! first two and never relaxed on the third, 3.75 × 10⁻⁴ K from the
//! 40,000-cell loop run on to 10⁻⁵ K (38 years), and in 16, 15 and 17 years
//! on the 1,000 cells of seeds 1 to 3; every planet of the bounds tests
//! settles at seed 3, but two hot water worlds of 10 bar and 8-hour days,
//! chaotic under the easterly, do not at seeds 1 and 2 (corner 112 at seed
//! 1, 0.56 K in its last year, and corner 123 at seed 2, 0.083 K; follow-up
//! M4-53), the other loops in 1,455, 1,484 and 1,412 years summed with
//! those two (the ticket's scratch scan of the stage). With the
//! thermocline's depth bounded within the wind-driven layer and the
//! easterly at least a mean spacing of the grid wide (ticket M4-53;
//! [`super::sea_surface`], "The thermocline"; [`super::circulation`], "The
//! equatorial easterly") Earth's loop is the same bit for bit on 10,000 and
//! 40,000 cells and settles in 17, 15 and 17 years on the 1,000 cells of
//! seeds 1 to 3, and every planet of the bounds tests settles at seeds 1 to
//! 3, the coupled loops in 1,511, 1,375 and 1,390 years summed, corner 123
//! at seed 2 in 17 and corner 114 at seed 3 in 100 (the ticket's scratch
//! scan of the stage).
//! On 10,000 cells (ticket M4-46's scratch scan of the stage's loop at
//! seeds 1 to 3) 27 of the 33 loops of the 11 hot water worlds of the
//! bounds tests settle, corners 57, 59 and 122 among them, every value
//! finite; the six left, those of the 10-bar water worlds of 8-hour days
//! and a 90-day orbit (corners 112 at seeds 1 and 2, 113 at seed 2 and 114
//! at seeds 1 to 3), are accelerated from year 4 or 5 but keep changing,
//! at fronts of the sea surface one or two cells wide or in a planet-wide
//! mode with several periodic states ([`super::sea_surface`],
//! "Limitations"); neither a deeper acceleration (10 or 20 iterates) nor a
//! wider frictional layer settles every hot water world (1.5 spacings
//! settles the six but unsettles three others). The lateral mixing of the
//! mixed layer (ticket M4-54; [`super::sea_surface`], "The lateral
//! mixing"), which gives those fronts a width of about a cell, settles every
//! one of the 33 on 10,000 cells (in 1,260 years summed against 1,614) and
//! corners 112–114 at seed 1 on 40,000 cells; on 1,000 cells, whose fronts
//! it leaves a cell wide, corner 114 at seeds 2 and 3 is not periodic after
//! 100 years (the bounds planets in 1,384, 1,328 and 1,332 years summed),
//! nor are 3 of corners 112–127 at seeds 1 to 10 and 11 of the 864 off the
//! box (corner 48 at obliquity 0°; none before), accepted by the owner.
//! The stable column of the sea surface (ticket M4-58; [`super::sea_surface`],
//! "The stable column"), whose upwelled water no longer warms the colder
//! seas of the hot water worlds, settles corner 114 at seeds 2 and 3 on
//! 1,000 cells but not corner 112 at seed 1 (the bounds planets in 1,427,
//! 1,312 and 1,292 years summed), 3 of corners 112–127 at seeds 1 to 10 are
//! not periodic after 100 years (corner 112 at seeds 1 and 8, corner 114 at
//! seed 8) and the same 11 of the 864; on 10,000 cells 4 of the 18 loops of
//! corners 112–114 at seeds 1 to 6 are not (corner 114 at seeds 1, 4 and 6,
//! corner 113 at seed 5), accepted by the owner (ticket M4-59), nor are 5 of
//! the 18 at seeds 7 to 12 (1 without the stable column): their equatorial
//! band's upwelling out of the exchange, their equator against the
//! extratropics is a weakly damped mode with several periodic states, along
//! which the acceleration wanders for 100 years or more (corner 112's and
//! 114's loops at the subtropical and subpolar fronts, corner 113's near
//! the equator;
//! [`super::sea_surface`], "The stable column"); neither the law's kink
//! (the masks held from year 30 settle none of corner 114's three; corner
//! 113 at seed 5 settles with them in 82 years instead of 118) nor the
//! acceleration's tuning (a restart growth of 10 leaves 5 of the 18 at
//! seeds 1 to 6, a depth of 10 three, and on 1,000 cells 2, 4 and 12 of the
//! bounds planets, corners 112–127 and the 864 against 1, 3 and 11). Run on,
//! 7 of the 9 settle within 300 years (118 to 259), and so do the three
//! such loops on 1,000 cells (115 to 164), not the 11 of corner 48 at
//! obliquity 0°. Every other loop of the bounds planets at seeds 1 to 3 on
//! 10,000 cells settles within 100 years (1,470, 1,471 and 1,398 years
//! summed; the ticket's scratch probe).
//! Earth's loop settles in 26 years on 40,000 cells, accelerated from year
//! 22, and in 24 on 10,000, never relaxed. With the values tuned on Earth's
//! relief as the defaults of the coupled state's energy balance, `γ` and the
//! moisture (ticket M4-61; [`super::sea_surface`], "Calibration") it settles
//! in 20 years on both, never relaxed; the bounds planets at seeds 1 to 3
//! on 1,000 cells as before (every loop but corner 112's at seed 1; 1,431,
//! 1,310 and 1,266 years summed), while 23 of the 36 loops of corners
//! 112–114 at seeds 1 to 12 on 10,000 cells, five of corners 112–127 at
//! seeds 1 to 10 and 18 of the 864 off the box on 1,000 cells are not
//! periodic after 100 years (9, 3 and 11 before), every value finite; the
//! owner accepted them (follow-up M4-67).
//! Off the bounds tests' box (ticket M4-38's scan of 864 planets, 1,000
//! cells) 32 loops of the dry corner 16 (1,500 km, 8-hour days, a 90-day
//! year, 2,500 W/m², no water, 0.1 bar) were not periodic after 100 years
//! (24 with the `A` and `D` of ticket M4-39, 30 with those of ticket
//! M4-49): they were its energy balance's with the sea surface's `A` and
//! `D` (that model alone did not settle in 31 runs, 29 of them the same),
//! whose balance step cycled on the planet's mountains in the ramp of the
//! snow's albedo, the circulation and the few seas at its sea level
//! deciding none of them; since the step takes no snow feedback on land
//! (ticket M4-51; [`super::energy_balance`], "The step's snow and sea
//! ice") 8 are not, 7 of which settle relaxed by `β` alone or without the
//! relaxation, as do corner 48's two at obliquity 45° and e = 0.3 at seeds
//! 4 and 7, the other 2 of the 10 left: the relaxation and the
//! acceleration left them unsettled (the ticket's scratch probe). With the
//! land left out of the acceleration and the damping released once
//! accelerated (ticket M4-56; "Relaxation", "The land and the damping")
//! one is not, corner 16 at seed 2, 90°, e = 0.3, its energy balance's own
//! slow mode (follow-up M4-57), and the loops take 15,176 years summed over
//! the 864 (16,745 before). The bounds planets at seeds 1 to 3 settle as
//! before, all but corner 112 at seed 1 and corner 123 at seed 2, in 1,480,
//! 1,416 and 1,383 years summed (1,460, 1,505 and 1,408), corner 114 at
//! seed 1 in 92 years instead of 48, Earth in 16, 15 and 17; on 10,000
//! cells 27 of the 33 loops of the 11 hot water worlds (ticket M4-46), as
//! before, corner 113 at seed 2 now settling (86 years) and at seed 1, which
//! settled in its 100th year, no longer, both chaotic 10-bar water worlds
//! ([`super::sea_surface`], "Limitations"); Earth's loop of seed 1 in 20
//! and 25 years on 10,000 and 40,000 cells, as before, accelerated from
//! years 14 and 20, 1.0 × 10⁻³ and 4.4 × 10⁻⁴ K from the loop run on to
//! 10⁻⁵ K (9.9 × 10⁻⁴ and 3.9 × 10⁻⁴ K before) (the ticket's scratch
//! probe). With the extrapolation's slow mode (ticket M4-57;
//! [`super::energy_balance`], "The extrapolation", "A slow mode"), which the
//! loop's extrapolation of the year's change takes too, every loop of the
//! 864 settles: corner 16 at seed 2, 90°, e = 0.3 in 50 years, relaxed from
//! year 7 as before, 3.1 × 10⁻⁴ K from its loop without relaxation run to
//! 10⁻⁶ K (369 years without the slow mode), the mode of a highland of
//! 5,652 m at 6.7° N; corner 16 at seed
//! 1, 0°, e = 0.3 in 36 years instead of 69; the 17 loops of corner 96
//! whose energy balance changes (their start) within −2 to +1 years of
//! before; the others the same bit for bit (845 of the 864), 15,092 years
//! summed. The bounds planets at seeds 1 to 3 as before but corners 84 and
//! 86 at seed 1 (31 → 30 and 32 → 30 years; 1,477, 1,416 and 1,383 years
//! summed); the hot water worlds on 10,000 cells and Earth's loop of seed 1
//! on 10,000 cells the same bit for bit (the ticket's scratch probe).
//! Those that do not settle keep their last year, which
//! [`super::Climate::warnings`] reports; every value stays finite.
//!
//! # Cost
//!
//! A year costs more than a year of the sea surface alone: the
//! circulation, the currents' solve and the sea surface's model are made
//! again each year. On 650,000 cells (Earth, seed 1, release) about 80 s a
//! year: the circulation 8 s, the currents 36 s, the model 10 s, the
//! twelve months 22 s and the balance step 1–10 s (the prototype of ticket
//! M4-17); the loop 926 s for its 11 years (939 s with the thermal equator
//! of ticket M4-21, not relaxed), against 4.5 minutes for the
//! circulation, the currents and the sea surface composed once (ticket
//! M4-07). Since the basins' solve is preconditioned by the multigrid
//! (ticket M4-25; [`super::ocean`], "Solver") Earth's currents take about
//! 2 s of such a year instead of 36 (the world ocean of 650,000 cells with
//! the winds of the energy balance: 1.7 s against 36.9 s, and 0.3 s once
//! for the hierarchies), and Earth's climate on 40,000 cells 38 s instead
//! of 44. A basin whose smoothed multigrid does not converge within its 100
//! iterations is solved again with the W-cycle of the unsmoothed
//! aggregation (ticket M4-27): the currents of the water worlds of 8-hour
//! days among the corners of the v1 range take 0.11, 0.5–0.6 and 2.6–2.8 s
//! on 10,000, 40,000 and 160,000 cells, the first solve's 100 iterations
//! included, and corner 105's 13.3 s on 650,000, where the Jacobi
//! preconditioner of ticket M4-25's fallback took 0.2–0.5, 4.2–4.7 and
//! 42–47 s and on 650,000 cells stopped unconverged after 310 s; their
//! climates on 10,000 cells settle in the same years, up to 45 % faster.
//! A planet whose loop does not settle runs all [`MAX_YEARS`]: on
//! an Earth-sized grid of 650,000 cells about 2 hours instead of 15
//! minutes; one that settles relaxed runs its years, 6 to 80 at 1,000
//! cells (seed 3; 6 to 81 at seed 1, 14 to 67 at seed 2), up to about three
//! times the years of the loop without the relaxation where that settles
//! too (ticket M4-20: corner 6 from 8 to 19 years at seed 3). With the
//! continuous thermal equator the years summed over the 135 planets of the
//! bounds tests fell by a third or more (1,000 cells: from 2,872 to 1,928
//! at seed 3, from 3,103 to 2,148 at seed 1, from 2,266 to 1,427 at seed
//! 2; 10,000 cells, seed 3: from 2,524 to 1,310), though a few planets take
//! longer (corner 90 from 42 to 59 years at seed 3, 74 from 40 to 67 at
//! seed 2; ticket M4-21). The relaxation itself costs two passes over the
//! twelve months a year (the inner product and the relaxed drive) and
//! holds one more set of twelve monthly fields (62 MB at 650,000 cells;
//! ticket M4-20). The bound of the circulation's temperatures (ticket
//! M4-26) costs a comparison per cell and month, and a copy of the month
//! only where a cell exceeds it; the two planets of the bounds tests that
//! it settles run 10 to 79 years instead of all 100.
//!
//! The loop on the mixed layer (ticket M4-35) runs more years at more cost
//! a year: Earth on 10,000 cells 21 years in 21.0 s against the single
//! layer's 15 in 14.1 s, on 40,000 cells 21 years in 113.6 s against 16 in
//! 63.9 s (release, this machine, one run at a time, from the energy
//! balance's state). In the Climate stage (ticket M4-37) Earth's loop runs
//! 22, 23 and 23 years on 10,000, 40,000 and 160,000 cells (15, 16 and 18
//! with the single layer), and the stage takes 1.35, 1.53 and 1.79 times as
//! long ([`super`], "Cost"). With the partial years of its frozen seas
//! (ticket M4-38) the loop runs 16, 19 and 19 years, and the partial years
//! cost about what the fewer years save: the stage takes 0.96, 1.02 and
//! 1.03 times as long as before them. With the Ekman overturning (ticket
//! M4-49) the loop runs 22, 28 and 39 years, accelerated from its stall,
//! and the stage takes 1.44, 1.41 and 1.51 times as long ([`super`],
//! "Cost"). With the equatorial easterly and the thermocline (ticket M4-52)
//! it runs 20, 25 and 27 years, and the stage takes 0.86, 0.88 and 0.82 times as
//! long as before them (fewer years at about the same cost a year).
//!
//! Anderson's acceleration of the relaxed loop with the Ekman overturning
//! (ticket M4-44; "Relaxation") keeps its last six iterates and residuals,
//! each of `12n` drive values, the ocean's state (its cells and, with the
//! mixed layer, an air node per ocean cell; the land's cells not since
//! ticket M4-56, the ice nodes not since ticket M4-71) and the deep
//! water, about `13.4n` values with Earth's 70 % of ocean (`13.7n` with
//! the land's cells): about 0.9 GB at 650,000 cells, the indices of the
//! state's nodes taken, and
//! about 0.4 GB more for a year's iterate, image, residual, step and
//! weights; each year it forms the normal equations from the history, at
//! most 30 passes over those values, 0.44 s a year at 650,000 cells
//! (release, a scratch measurement of the ticket; the loop's year about
//! 80 s). Without the overturning, or before the loop is relaxed, it holds
//! nothing.
//!
//! Everything runs sequentially over the cells in index order with IEEE
//! arithmetic; there is no randomness.

use kuniumi_sphere::SphereGrid;
use kuniumi_world::PlanetParams;

use super::circulation::{Circulation, CirculationModel, CirculationParams};
use super::energy_balance::{
    EXTRAPOLATION_WAIT_YEARS, EnergyBalance, EnergyBalanceParams, Extrapolation,
    FINAL_EXTRAPOLATION_TRIES, MAX_YEARS, PERIODIC_TOLERANCE_K, PartialYearsHistory, Seasons,
    StepDamping, Temperature, ice_change_k, largest_change_k, month_substeps, worth_another_try,
    year_substeps,
};
use super::insolation::{MONTHS, monthly_insolation, monthly_zenith_cosine};
use super::ocean::{
    OceanCurrents, OceanModel, OceanParams, annual_wind_stress, monthly_wind_stress,
};
use super::sea_surface::{
    SeaSurface, SeaSurfaceModel, SeaSurfaceParams, deep_water_temperature_k,
    thermocline_water_temperature_k, warmest_water_temperature_k,
};
use crate::stages::climate::circulation::MAX_SEA_LEVEL_TEMPERATURE_K;
use anderson::{Anderson, AndersonStep};

mod anderson;

/// The coupled periodic state of the sea surface, the winds and the
/// currents ([`coupled_sea_surface`]).
#[derive(Clone, Debug, PartialEq)]
pub struct Coupled {
    /// The monthly circulation of the last year: that of the monthly
    /// sea-level air temperatures that drove it (module documentation, "The
    /// drive"), those of the year before it or, once the loop is relaxed,
    /// their relaxation ("Relaxation").
    pub circulation: Circulation,
    /// The currents of the annual-mean wind stress of `circulation`.
    pub currents: OceanCurrents,
    /// The sea surface of the last year (or, where the loop settled before
    /// its final extrapolation and did not settle again within its years,
    /// of the year that settled, as the circulation and the currents; module
    /// documentation, "The loop"), with the currents of `currents` and the
    /// upwelling of `circulation`. Its temperature's `years`, `change_k` and
    /// `converged` are those of the coupled loop: the years up to that year,
    /// the larger of the last year's largest change from the year
    /// before and its largest difference from the temperatures that drove
    /// its circulation (the same number unless relaxed), and whether both,
    /// and with the Ekman overturning the deep water's own residual (module
    /// documentation, "The loop", step 4; ticket M4-45), reached
    /// [`PERIODIC_TOLERANCE_K`] within [`MAX_YEARS`].
    pub sea_surface: SeaSurface,
    /// The first year whose circulation was driven by relaxed temperatures
    /// (module documentation, "Relaxation"); none where the loop did not
    /// oscillate, as on Earth, nor, with the Ekman overturning, stall
    /// (ticket M4-48).
    pub relaxed_from_year: Option<u32>,
    /// The monthly sea-level air temperature of the year of `sea_surface`
    /// (K, each month and cell; module documentation, "The drive"; ticket
    /// M4-35): with the mixed layer the air above each ocean cell and the
    /// land's temperature at sea level, with a single layer the sea
    /// surface's sea-level temperatures themselves.
    pub air_temperature_k: [Vec<f64>; MONTHS],
    /// `T_d`, the deep water's temperature of the sea surface of the year of
    /// `sea_surface` (K; [`super::sea_surface`], "The deep water"; ticket
    /// M4-44): `T_fz` without the Ekman overturning.
    pub deep_water_k: f64,
}

/// `β`, the factor of the relaxation of the temperatures that drive the
/// circulation once the loop oscillates (module documentation,
/// "Relaxation"): 1/3, under which an oscillation of factor `λ` decays for
/// any `λ > −5` (ticket M4-20).
pub const RELAXATION: f64 = 1.0 / 3.0;

/// The coupled periodic state of the planet `params` (valid) on `grid`,
/// with the surface `heights_m` (m, one per cell, on the datum of
/// `sea_level_m`, ocean where at most the sea level), from the monthly
/// sea-level temperatures of `start` (the periodic state of the energy
/// balance without currents, ticket M4-02): the loop of the module
/// documentation with the sea surface of [`SeaSurfaceParams::earth`] (the
/// mixed layer since ticket M4-37, the Ekman overturning since ticket
/// M4-49, the thermocline since ticket M4-52) and the circulation of
/// [`CirculationParams::for_planet`] (with the equatorial easterly since
/// ticket M4-52), to [`PERIODIC_TOLERANCE_K`] within [`MAX_YEARS`], relaxed by
/// [`RELAXATION`] once it oscillates or, with the overturning, stalls
/// (module documentation, "Relaxation"), and then accelerated.
///
/// # Panics
///
/// As [`EnergyBalance::new`], [`CirculationModel::month`],
/// [`OceanModel::currents`] and [`SeaSurfaceModel::from_stress`]: if
/// `heights_m` does not hold one finite height per cell, the sea level is not finite, or a month of `start` does not
/// hold one finite positive temperature per cell.
pub fn coupled_sea_surface(
    params: &PlanetParams,
    grid: &SphereGrid,
    heights_m: &[f64],
    sea_level_m: f64,
    start: &Temperature,
) -> Coupled {
    coupled_run(
        params,
        grid,
        heights_m,
        sea_level_m,
        start,
        STAGE_CONTROL,
        &SeaSurfaceParams::earth(),
    )
}

/// [`coupled_sea_surface`] with the sea surface's parameters `sea`, the
/// circulation's `circulation` and the energy balance's `balance` (`models`)
/// in place of [`SeaSurfaceParams::earth`],
/// [`CirculationParams::for_planet`] and
/// [`SeaSurfaceParams::energy_balance`] (the Earth calibration's overrides,
/// ticket M4-60): the same loop, the same controls; with those three, bit
/// for bit [`coupled_sea_surface`].
///
/// # Panics
///
/// As [`coupled_sea_surface`], and if a model's parameters are out of range
/// ([`SeaSurfaceModel::from_stress`], [`CirculationModel::new`],
/// [`EnergyBalance::new`]).
pub fn coupled_sea_surface_with(
    params: &PlanetParams,
    grid: &SphereGrid,
    heights_m: &[f64],
    sea_level_m: f64,
    start: &Temperature,
    models: (&SeaSurfaceParams, &CirculationParams, &EnergyBalanceParams),
) -> Coupled {
    coupled_run_with(
        params,
        grid,
        heights_m,
        sea_level_m,
        start,
        STAGE_CONTROL,
        models,
    )
}

/// The controls of [`coupled_sea_surface`]: [`PERIODIC_TOLERANCE_K`] within
/// [`MAX_YEARS`], relaxed by [`RELAXATION`], stabilised.
const STAGE_CONTROL: Control = Control {
    tolerance_k: PERIODIC_TOLERANCE_K,
    max_years: MAX_YEARS,
    relaxation: RELAXATION,
    stabilised: true,
};

/// The controls of the coupled loop ([`coupled_run`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Control {
    /// The tolerance of the largest change and residual of a year (K).
    pub(crate) tolerance_k: f64,
    /// The most years run, at least 1.
    pub(crate) max_years: u32,
    /// `β`, in (0, 1]; 1 never relaxes, the loop of ticket M4-17.
    pub(crate) relaxation: f64,
    /// With the Ekman overturning, the deep water of the year before's
    /// coldest annual-mean water ([`super::sea_surface`], "The deep water")
    /// and Anderson's acceleration of the relaxed loop (module documentation,
    /// "Relaxation"; ticket M4-44), the deep water's residual in the
    /// stopping test (ticket M4-45) and the relaxation of a loop that stalls
    /// (ticket M4-48), as in [`coupled_sea_surface`]; false
    /// keeps the deep water at `T_fz` and the relaxation by `β`, with the sea
    /// surface's [`SeaSurfaceParams::ekman_layer_spacings`] 0 (ticket M4-45)
    /// the loop of ticket M4-42 bit for bit. Without the overturning it
    /// changes nothing.
    pub(crate) stabilised: bool,
}

/// Whether a year oscillates (module documentation, "Relaxation"): its
/// largest residual `residual_k` (K) exceeds the year before's,
/// `previous_k`, and the residual reversed this year (`reversed`: a
/// negative area-weighted inner product with the year before's residual)
/// or the year before (`reversed_before`).
pub(crate) fn oscillates(
    previous_k: f64,
    residual_k: f64,
    reversed: bool,
    reversed_before: bool,
) -> bool {
    residual_k > previous_k && (reversed || reversed_before)
}

/// The years over which the coupled loop with the Ekman overturning must
/// halve its largest residual not to stall (module documentation,
/// "Relaxation"; ticket M4-48): 3.
pub(crate) const STALL_YEARS: usize = 3;

/// The fraction of its largest residual of [`STALL_YEARS`] years before
/// above which the coupled loop with the Ekman overturning stalls: 1/2, so
/// that a loop whose residual falls by less than `2^{−1/3}` ≈ 0.79 a year,
/// or not at all, stalls (ticket M4-48).
pub(crate) const STALL_FRACTION: f64 = 0.5;

/// Whether the coupled loop stalls in its last year (module documentation,
/// "Relaxation"; ticket M4-48): `residuals_k` holds the largest residuals
/// of its years from the second on (K), oldest first, and the last exceeds
/// [`STALL_FRACTION`] times the one [`STALL_YEARS`] years before it; false
/// with fewer than `STALL_YEARS + 1` of them.
pub(crate) fn stalls(residuals_k: &[f64]) -> bool {
    let n = residuals_k.len();
    n > STALL_YEARS && residuals_k[n - 1] > STALL_FRACTION * residuals_k[n - 1 - STALL_YEARS]
}

/// Whether a year settles (module documentation, "The loop", step 4): its
/// largest change from the year before `change_k`, its largest residual
/// from the temperatures that drove its circulation `residual_k` and, with
/// the Ekman overturning, the deep water's own residual `deep_residual_k`
/// (the deep water of the year's means less the one the year ran with; 0
/// without the overturning; ticket M4-45) are all at most `tolerance_k`
/// (K).
pub(crate) fn year_settles(
    change_k: f64,
    residual_k: f64,
    deep_residual_k: f64,
    tolerance_k: f64,
) -> bool {
    change_k <= tolerance_k && residual_k <= tolerance_k && deep_residual_k <= tolerance_k
}

/// The residual of a year, `means − drive` (K, each month and cell), into
/// `residual`, which holds the year before's; whether it reversed, its
/// area-weighted inner product with the year before's,
/// `Σ_k Σ_i a_i R_ki R'_ki` (summed months then cells in order), being
/// negative.
fn replace_residual(
    areas_sr: &[f64],
    means: &[Vec<f64>; MONTHS],
    drive: &[Vec<f64>; MONTHS],
    residual: &mut [Vec<f64>; MONTHS],
) -> bool {
    let mut sum = 0.0;
    for ((t, d), r) in means.iter().zip(drive).zip(residual.iter_mut()) {
        for (i, last) in r.iter_mut().enumerate() {
            let now = t[i] - d[i];
            sum += areas_sr[i] * now * *last;
            *last = now;
        }
    }
    sum < 0.0
}

/// [`coupled_sea_surface`] with the controls `control` and the sea
/// surface's parameters `sea` (the mixed layer, the Ekman overturning and
/// the thermocline of [`SeaSurfaceParams::earth`], or the single layer of
/// [`SeaSurfaceParams::single_layer`]; tickets M4-35, M4-49 and M4-52): to its
/// tolerance within its years, relaxed by its factor once the loop
/// oscillates; the circulation of [`CirculationParams::for_planet`].
pub(crate) fn coupled_run(
    params: &PlanetParams,
    grid: &SphereGrid,
    heights_m: &[f64],
    sea_level_m: f64,
    start: &Temperature,
    control: Control,
    sea: &SeaSurfaceParams,
) -> Coupled {
    coupled_run_with(
        params,
        grid,
        heights_m,
        sea_level_m,
        start,
        control,
        (
            sea,
            &CirculationParams::for_planet(params),
            &SeaSurfaceParams::energy_balance(params),
        ),
    )
}

/// [`coupled_run`] with the sea surface's parameters `sea`, the
/// circulation's `circulation` and the energy balance's `balance`
/// (`models`; tickets M4-41 and M4-52): with
/// [`CirculationParams::for_planet`] and
/// [`SeaSurfaceParams::energy_balance`] of the planet the loop of
/// [`coupled_run`], bit for bit. The tests run the loop's machinery on the
/// models of ticket M4-49 with it (the sea surface without the thermocline,
/// the circulation without the equatorial easterly and that ticket's `A`
/// and `D`), on which its scenarios were measured.
pub(crate) fn coupled_run_with(
    params: &PlanetParams,
    grid: &SphereGrid,
    heights_m: &[f64],
    sea_level_m: f64,
    start: &Temperature,
    control: Control,
    (sea, circulation, balance): (&SeaSurfaceParams, &CirculationParams, &EnergyBalanceParams),
) -> Coupled {
    let mut balance = EnergyBalance::new(
        balance,
        grid,
        heights_m,
        sea_level_m,
        params.orbital_period_s,
        &monthly_zenith_cosine(params, grid),
    );
    let ocean = balance.ocean().to_vec();
    let ocean_params = OceanParams::for_planet(params);
    let ocean_model = OceanModel::new(&ocean_params, grid, &ocean);
    let circulation_model = CirculationModel::new(circulation, grid);
    let insolation = monthly_insolation(params, grid);
    let n = grid.len();
    let areas_sr: Vec<f64> = (0..n as u32).map(|i| grid.area_sr(i)).collect();
    let Control {
        tolerance_k,
        max_years,
        relaxation,
        stabilised,
    } = control;
    debug_assert!(
        relaxation > 0.0 && relaxation <= 1.0,
        "the relaxation needs a factor in (0, 1], got {relaxation}"
    );
    // Sized by the model's state, a value per node (ticket M4-35).
    let mut damping: Option<StepDamping> = None;
    let mut extrapolation = Extrapolation::new();
    // The loop's partial years from one year to the next (ticket M4-39).
    let mut partial = PartialYearsHistory::new();
    // The years after an extrapolation whose residuals are not compared.
    let mut digesting = 0;
    // With the Ekman overturning, the deep water of the year (of the energy
    // balance's state in the first; `sea_surface`, "The deep water") and the
    // acceleration of the relaxed loop, with the weights of its values
    // (module documentation, "Relaxation"; ticket M4-44).
    let overturning = sea.ekman_overturning && stabilised;
    let freezing = sea.freezing_temperature_k;
    let mut deep_water_k = if overturning {
        deep_water_temperature_k(sea, &ocean, &start.sea_level_k)
    } else {
        freezing
    };
    // With the thermocline (ticket M4-41; `sea_surface`, "The
    // thermocline"), the warmest water of the energy balance's state, fixed
    // through the loop, of which each year's thermocline water is made.
    let warmest_water_k = sea
        .thermocline
        .then(|| warmest_water_temperature_k(sea, &ocean, &start.sea_level_k));
    let mut anderson = Anderson::coupled_loop();
    let mut accelerated: Option<Vec<usize>> = None;
    let mut weights: Option<Vec<f64>> = None;
    // The year that settled, kept after its final extrapolation or its
    // refusal, and the refusals.
    let mut settled = None;
    let mut refused = 0;
    // The temperatures at the start of the year's sub-steps, for the step.
    let mut substeps = year_substeps(true);
    // The state at the end of the year before, its monthly means and, with
    // the mixed layer, its monthly air temperatures (module documentation,
    // "The drive").
    let mut state_k: Option<Vec<f64>> = None;
    // The sea ice's thickness at the end of the year before (ticket M4-70).
    let mut previous_ice: Option<Vec<f64>> = None;
    let mut previous: Option<[Vec<f64>; MONTHS]> = None;
    let mut previous_air: Option<[Vec<f64>; MONTHS]> = None;
    // The relaxed drive of the year, once the loop is relaxed.
    let mut relaxed: Option<[Vec<f64>; MONTHS]> = None;
    let mut relaxed_from_year = None;
    // Until then: the residual of the year before (`T − D`), its largest
    // value and whether it had reversed.
    let mut last_residual: Option<([Vec<f64>; MONTHS], f64, bool)> = None;
    // With the Ekman overturning, the largest residuals of the last years
    // from the second, for the stall (module documentation, "Relaxation";
    // ticket M4-48).
    let mut stall_residuals: Vec<f64> = Vec::with_capacity(STALL_YEARS + 1);
    let mut years = 0;
    loop {
        years += 1;
        let drive = relaxed
            .as_ref()
            .or(previous_air.as_ref())
            .or(previous.as_ref())
            .unwrap_or(&start.sea_level_k);
        let circulation = circulation_model.monthly(drive);
        let currents =
            ocean_model.currents(&annual_wind_stress(&ocean_params, &circulation, drive));
        // The ice sheets of the year before's monthly means, of `start`'s in
        // the first year (`energy_balance`, "Ice sheets"; ticket M4-62).
        balance.set_ice_sheets(
            balance.ice_sheet_shares(previous.as_ref().unwrap_or(&start.sea_level_k)),
        );
        let stress = monthly_wind_stress(&ocean_params, &circulation, drive);
        let model = match warmest_water_k {
            None => SeaSurfaceModel::from_stress_with_deep_water(
                balance.clone(),
                sea,
                &ocean_params,
                grid,
                &currents.transport_m3_s,
                &stress,
                deep_water_k,
            ),
            Some(warmest) => SeaSurfaceModel::from_stress_with_waters(
                balance.clone(),
                sea,
                &ocean_params,
                grid,
                &currents.transport_m3_s,
                &stress,
                (
                    deep_water_k,
                    thermocline_water_temperature_k(sea, deep_water_k, warmest),
                ),
            ),
        };
        let upwelling_m3_s = model.upwelling_m3_s().clone();
        let annual = model.annual();
        let mut temperature_k = match state_k.take() {
            Some(t) => t,
            None => model.start(&annual, &insolation),
        };
        let year_start = temperature_k.clone();
        let mut months_air: [Option<Vec<f64>>; MONTHS] = core::array::from_fn(|_| None);
        let means: [Vec<f64>; MONTHS] = core::array::from_fn(|k| {
            let (cells, air) = model.month_with_air(
                k,
                &mut temperature_k,
                &insolation[k],
                month_substeps(&mut substeps, k),
            );
            months_air[k] = air;
            cells
        });
        // The year's air temperatures with the mixed layer, none with a
        // single layer, whose air temperatures are its means.
        let year_air: Option<[Vec<f64>; MONTHS]> = if months_air.iter().all(Option::is_some) {
            Some(months_air.map(|m| m.expect("every month has its air")))
        } else {
            None
        };
        let air = year_air.as_ref().unwrap_or(&means);
        let change_k = match &previous {
            None => f64::INFINITY,
            Some(last) => largest_change_k(last, &means),
        };
        let ice = model.ice_nodes();
        let change_k = ice_change_k(
            change_k,
            previous_ice.as_deref(),
            &temperature_k[ice.clone()],
        );
        if !ice.is_empty() {
            previous_ice = Some(temperature_k[ice].to_vec());
        }
        // The largest residual, of the year's air temperatures from the
        // drive (module documentation, "The drive"): the change itself with a
        // single layer until the loop is relaxed, as the drive is then the
        // year before's means, bit for bit.
        let residual_k = match &previous {
            None => f64::INFINITY,
            Some(_) => largest_change_k(drive, air),
        };
        // The deep water of this year's means (`sea_surface`, "The deep
        // water"), the next year's unless accelerated, and its own residual
        // (ticket M4-45): until the loop is accelerated at most the year's
        // change up to rounding.
        let means_deep_k = if overturning {
            deep_water_temperature_k(sea, &ocean, &means)
        } else {
            freezing
        };
        let deep_residual_k = (means_deep_k - deep_water_k).abs();
        let converged = year_settles(change_k, residual_k, deep_residual_k, tolerance_k);
        // The final extrapolation of the energy balance's periodic state
        // (`energy_balance`, "The extrapolation"; ticket M4-29).
        let finish = converged && years < max_years && extrapolation.can_finish();
        let result = |circulation,
                      currents,
                      means: [Vec<f64>; MONTHS],
                      air_temperature_k,
                      ocean,
                      upwelling_m3_s| {
            let surface_k = core::array::from_fn(|k| model.surface_k(k, &means[k], &insolation[k]));
            Coupled {
                circulation,
                currents,
                sea_surface: SeaSurface {
                    temperature: Temperature {
                        sea_level_k: means,
                        surface_k,
                        years,
                        change_k: if residual_k > change_k {
                            residual_k
                        } else {
                            change_k
                        },
                        converged,
                    },
                    ocean,
                    upwelling_m3_s,
                },
                relaxed_from_year,
                air_temperature_k,
                deep_water_k,
            }
        };
        if (converged || years >= max_years) && !finish {
            // A loop that settled before its final extrapolation and does
            // not settle again within `max_years` returns the year that
            // settled.
            if let (false, Some(kept)) = (converged, settled.take()) {
                return kept;
            }
            let air = air.clone();
            return result(circulation, currents, means, air, ocean, upwelling_m3_s);
        }
        let end = temperature_k.clone();
        model.balance_year(
            &annual,
            &year_start,
            &mut temperature_k,
            &substeps,
            &insolation,
        );
        // Once accelerated the damping is released (module documentation,
        // "Relaxation"; ticket M4-56): the drift of an accelerated year runs
        // from the acceleration's start, and the map the acceleration takes
        // must not change with it.
        let damping = damping.get_or_insert_with(|| StepDamping::new(model.state_len()));
        if overturning && relaxed_from_year.is_some() {
            damping.apply_released(&end, &mut temperature_k);
        } else {
            damping.apply(&year_start, &end, &mut temperature_k);
        }
        model.partial_years(
            &annual,
            (&substeps, &end),
            &mut temperature_k,
            &insolation,
            &mut partial,
        );
        let extrapolated = if !finish {
            extrapolation.apply(&year_start, &mut temperature_k)
        } else if extrapolation.finish(&year_start, &mut temperature_k) {
            settled = Some(result(
                circulation,
                currents,
                means.clone(),
                air.clone(),
                ocean.clone(),
                upwelling_m3_s,
            ));
            true
        } else if refused + 1 < FINAL_EXTRAPOLATION_TRIES
            && worth_another_try(change_k, tolerance_k)
        {
            // Refused (ticket M4-32): the year is kept, its start
            // extrapolated as any year's, and the next year that settles
            // tried again; not a year whose change is too small for an
            // extrapolation to matter (ticket M4-34), nor one that repeats
            // the one before, the periodic state itself.
            refused += 1;
            settled = Some(result(
                circulation,
                currents,
                means.clone(),
                air.clone(),
                ocean.clone(),
                upwelling_m3_s,
            ));
            extrapolation.apply(&year_start, &mut temperature_k)
        } else {
            let air = air.clone();
            return result(circulation, currents, means, air, ocean, upwelling_m3_s);
        };
        state_k = Some(temperature_k);
        // A year that settled, extrapolated by the final extrapolation or
        // refused it (ticket M4-32; the next year is then compared with the
        // year before it), is not tested for an oscillation (its residual is
        // within the tolerance), nor are the years while an extrapolation is
        // digested:
        // the residuals of the next EXTRAPOLATION_WAIT_YEARS + 1 years (the
        // jump, then the winds' answer to it) start the comparison again,
        // which resumes when the extrapolation's own does (module
        // documentation, "Relaxation").
        if relaxed.is_none() && relaxation < 1.0 && !finish {
            if digesting > 0 {
                last_residual = None;
                digesting -= 1;
            }
            match &mut last_residual {
                None => {
                    let residual = core::array::from_fn(|k| {
                        air[k].iter().zip(&drive[k]).map(|(t, d)| t - d).collect()
                    });
                    last_residual = Some((residual, residual_k, false));
                }
                Some((residual, last_k, reversed_before)) => {
                    let reversed = replace_residual(&areas_sr, air, drive, residual);
                    if oscillates(*last_k, residual_k, reversed, *reversed_before) {
                        relaxed_from_year = Some(years + 1);
                        last_residual = None;
                    } else {
                        *last_k = residual_k;
                        *reversed_before = reversed;
                    }
                }
            }
        }
        // The stall (ticket M4-48): with the overturning a loop whose
        // largest residual has not halved in `STALL_YEARS` years is relaxed,
        // and so accelerated, from the next year, as one that oscillates
        // (module documentation, "Relaxation").
        // A loop that has settled once (a year that took or refused the
        // final extrapolation, this year or before) no longer stalls, for
        // good (the oscillation's test resumes after the years of an
        // extrapolation); the stall does compare the residuals across the
        // years after an ordinary extrapolation, which that test leaves out.
        if overturning && years > 1 && settled.is_none() {
            if stall_residuals.len() > STALL_YEARS {
                stall_residuals.remove(0);
            }
            stall_residuals.push(residual_k);
            if relaxed_from_year.is_none() && relaxation < 1.0 && stalls(&stall_residuals) {
                relaxed_from_year = Some(years + 1);
                last_residual = None;
            }
        }
        let mut next = relaxed_from_year.map(|_| {
            core::array::from_fn(|k| {
                drive[k]
                    .iter()
                    .zip(&air[k])
                    .map(|(d, t)| d + relaxation * (t - d))
                    .collect()
            })
        });
        // The deep water of the next year, of this year's monthly means
        // (`sea_surface`, "The deep water").
        let mut next_deep_k = means_deep_k;
        if overturning && relaxed_from_year.is_some() {
            // Anderson's acceleration of the drive, the ocean's start of the
            // next year and the deep water together (module documentation,
            // "Relaxation"; tickets M4-44 and M4-56): the land's start is
            // the year's own.
            let state = state_k
                .as_mut()
                .expect("the next year's start was just kept");
            let nodes = accelerated
                .get_or_insert_with(|| accelerated_nodes(&ocean, state.len(), model.ice_nodes()));
            let weights = weights.get_or_insert_with(|| acceleration_weights(&areas_sr, nodes));
            let mut x: Vec<f64> = drive.iter().flatten().copied().collect();
            x.extend(nodes.iter().map(|&j| year_start[j]));
            x.push(deep_water_k);
            let mut g: Vec<f64> = air.iter().flatten().copied().collect();
            g.extend(nodes.iter().map(|&j| state[j]));
            g.push(next_deep_k);
            let (mut proposal, _step): (Vec<f64>, AndersonStep) = anderson.next(&x, &g, weights);
            let deep = proposal.pop().expect("the deep water is the last value");
            next_deep_k = if deep > MAX_SEA_LEVEL_TEMPERATURE_K {
                MAX_SEA_LEVEL_TEMPERATURE_K
            } else if deep > freezing {
                deep
            } else {
                freezing
            };
            let start_of_next = proposal.split_off(MONTHS * n);
            for (&j, &t) in nodes.iter().zip(&start_of_next) {
                state[j] = t;
            }
            next = Some(core::array::from_fn(|k| {
                proposal[k * n..(k + 1) * n].to_vec()
            }));
        }
        deep_water_k = next_deep_k;
        relaxed = next;
        previous = Some(means);
        previous_air = year_air;
        if extrapolated {
            digesting = EXTRAPOLATION_WAIT_YEARS + 1;
        }
    }
}

/// The nodes of the state that the coupled loop's acceleration takes
/// (module documentation, "Relaxation"; ticket M4-56): of a state of
/// `state_len` values over the cells `ocean` (`n` of them, then, with the
/// mixed layer, an air node per ocean cell and, with the sea ice's
/// thickness, the ice nodes `ice`; ticket M4-70), the ocean's cells and
/// every air node, in index order; a land cell's start and the ice nodes
/// are the year's own (ticket M4-71: the acceleration's guard is made for
/// temperatures, `anderson::in_range`, which the ice nodes defeated).
pub(crate) fn accelerated_nodes(
    ocean: &[bool],
    state_len: usize,
    ice: core::ops::Range<usize>,
) -> Vec<usize> {
    let n = ocean.len();
    (0..state_len)
        .filter(|&j| (j >= n || ocean[j]) && !ice.contains(&j))
        .collect()
}

/// The weights of the values of the coupled loop's acceleration (module
/// documentation, "Relaxation"): each month's cell of the drive its area
/// `areas_sr` (sr), each of the state's `nodes` ([`accelerated_nodes`]) that
/// is a cell twelve times its area, each that is an air node of a mixed
/// layer twelve times the mean area of a cell, `4π/n`, and the deep water
/// twelve times the sphere's, `4π`.
pub(crate) fn acceleration_weights(areas_sr: &[f64], nodes: &[usize]) -> Vec<f64> {
    let n = areas_sr.len();
    let months = MONTHS as f64;
    let sphere = 4.0 * core::f64::consts::PI;
    let mut weights = Vec::with_capacity(MONTHS * n + nodes.len() + 1);
    for _ in 0..MONTHS {
        weights.extend_from_slice(areas_sr);
    }
    for &j in nodes {
        weights.push(if j < n {
            months * areas_sr[j]
        } else {
            months * sphere / n as f64
        });
    }
    weights.push(months * sphere);
    weights
}

#[cfg(test)]
mod tests;

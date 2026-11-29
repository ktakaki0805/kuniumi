# M4-36 The cold tongue: Ekman overturning and equatorial upwelling

- Status: done
- Milestone: M4
- Depends on: M4-37
- Crates: kuniumi-sim (stages/climate: sea_surface, sea_surface/overturning (new), sea_surface/two_layer, coupling, test_worlds and their tests; the module documentation of stages/climate.rs)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

The equatorial oceans have a cold tongue where the trade winds diverge the
surface water, and the Ekman transport carries heat polewards in the tropics,
which the barotropic gyres of M4-04 lack.

## Scope

Refined from a prototype (below, "Findings"); split as the owner decided on
2026-11-29 (below, "The owner's decisions"):

In:
- The Ekman overturning of the surface layer as an option of the sea
  surface, on the single layer and on the mixed layer of M4-12, with the
  machinery of their periodic state (warm start, balance step, partial
  years): the month's Ekman transport of M4-05 carried by the mixed layer
  through the Voronoi edges with the gyres' transport, upwelling where it
  diverges (the equator, the subpolar gyres and the coasts: M4-05's coastal
  upwelling becomes the coastal part of it), subduction where it converges,
  and the deep ocean's budget closed by M4-05's return.
- The coupled loop of the Climate stage (M4-17, M4-35) with the option, so
  that the criteria can be measured on the coupled state; the stage itself
  unchanged (`SeaSurfaceParams::earth()` keeps the option off).
- The ocean's implied northward heat transport as a diagnostic.

Out:
- The Climate stage on the overturning: `earth()` with the option on, `A`
  and `D` fitted again (the prototype: `D⊕` about 0.40 instead of 0.561),
  the golden values (world-breaking), the bounds tests, the timing, the
  design document's rows: follow-up M4-40 (draft).
- The east–west structure of the cold tongue (a warm pool in the west of
  the large ocean): equatorial easterlies, which the circulation of M4-03
  does not have, and a thermocline that tilts with them: follow-up M4-41
  (draft).
- A dynamical ocean.

## Implementation notes

Gaps of the draft: the depth of the return flow and its temperature, the
coupling with the mixed layer of M4-12, the recalibration (all named by the
draft as the owner's), and how the cold tongue and the heat transport are
measured.

A prototype outside the repository (a patched copy of `main` at 711c95b
under the git-ignored `out/M4-36/proto/`: `prototype.patch`, `README.txt`,
the logs in `logs/` and the maps in `out/M4-36/maps/`; release, this
machine, several runs at a time) measured the numbers below on the
Earth-parameter world of seed 1, 40,000 cells, with the two layers of the
Climate stage (M4-37) and its `A` and `D`.

### The model (design: 海流; 海面水温)

The surface layer is the mixed layer (`h` = 75 m, about the depth of the
Ekman layer); its temperature, the water temperature `θ = max(T, T_fz)` of
the surface node, is what the gyres and the Ekman transport carry. This is
the sea-surface equation of the intermediate coupled model of S. E. Zebiak &
M. A. Cane (1987, "A model El Niño–Southern Oscillation", Mon. Wea. Rev.
115, 2262–2278), whose surface layer's friction `r_E` M4-05 already uses:
the surface layer's currents advect the temperature, and where they diverge
water rises into it at the temperature `T_sub` of the water below,
`−max(w, 0) (T − T_sub) / h`. Closed globally here so that energy is
conserved:

- **The Ekman flux** of each edge between two ocean cells `i`, `j` (m³/s,
  out of `i`): `F_ij = R ℓ_ij M̄ · n_ij`, `M̄ = (M_i + M_j)/2` the mean of the
  two cells' Ekman transports of M4-05 (`M = (r_E T − f k × T)/(r_E² + f²)`,
  `T = τ/ρ₀`, the month's stress, as 3-D vectors), `n_ij` the unit chord
  from `i` to `j` (perpendicular to the Voronoi edge), `ℓ_ij R` the edge's
  length; 0 at an edge of a land cell (no transport crosses a coast).
  Antisymmetric bit for bit (`p_i − p_j = −(p_j − p_i)` and the mean is
  symmetric). Monthly, as M4-05's coastal upwelling; the gyres stay annual.
- **The surface layer's transport** through an edge is the gyres' `Q_e`
  (M4-04, at the surface temperature as in M4-05) plus `F_e`, upwind on
  their sum. The zonal integral of `Q` across a latitude is 0 and that of
  `F` is the Ekman transport, whose compensating return lies below the
  mixed layer, so across a latitude the heat transport is the gyres' plus
  `ρ_w c_w F (θ − T_sub)`, the overturning's (B. A. Klinger & J. Marotzke
  2000, "Meridional heat transport by the subtropical cell", J. Phys.
  Oceanogr. 30, 696–705; I. M. Held 2001, "The partitioning of the poleward
  energy transport between the tropical ocean and atmosphere", J. Atmos.
  Sci. 58, 943–948).
- **Upwelling and subduction.** The divergence of a cell's transport,
  `W_i = Σ_e (Q_e + F_e)` (m³/s; the gyres' part is 0 up to rounding):
  where `W > 0` water rises at `T_sub = θ − κ (θ − T_fz)`, M4-05's law with
  its `κ` = 0.3 (provisional, M4-08); where `W < 0` the mixed layer's water
  sinks at `θ` and the cell's temperature does not change. So the equator
  under easterlies, the subpolar gyres and the coasts with offshore Ekman
  transport upwell, the subtropical gyres subduct, and M4-05's coastal
  upwelling is the coastal part of `W` (its own formula is the flux of a
  uniform `M_i` through the coast).
- **The deep ocean** (not modelled) is in a steady state: the heat it gains,
  `H = ρ_w c_w Σ (W⁻ θ − W⁺ T_sub)`, goes back to the sea surface by M4-05's
  rule, in proportion to the ocean cells' areas (option (a) below; the
  alternative, where the water sinks, was measured and is not proposed).
  No new parameter.

In the rows of the sub-step (the units of M4-05's, per kelvin), with
`q_e = ρ_w c_w (Q_e + F_e)/R²`, `δ_i = Σ_e q_e` and `u_i = κ max(δ_i, 0)`:
the diagonal takes the conservative upwind outflow `Σ_out q_e` plus the
coupling `c_i = u_i − δ_i`, the right-hand side `u_i T_fz = (c_i + δ_i)
T_fz`, and the return is the rank-one term `s cᵀ` of M4-05 and M4-30 with
the constant `−s Σ (u_i T_fz)`. Then the diagonal less the off-diagonal is
the mass plus `u_i` (an M-matrix, as now), the columns sum to the masses (no
heat created or destroyed, up to the solver's tolerance), the frozen water
(M4-11) takes the same treatment as the gyres' (`θ = T_fz` under ice), and
the Sherman–Morrison and `bicgstab_rank_one` paths stay as they are with `c`
for `u`. Without the option the model is M4-05/M4-37's, bit for bit (the
same code path; every existing golden value unchanged).

On the mixed layer (M4-12) the overturning acts on the surface nodes only,
as the gyres and the coastal upwelling do; the air nodes are unchanged.

The month's transports change each month: the month's operator is
assembled when the month starts (the prototype stores twelve; the
implementation keeps the months' transports per CSR entry, the `12 × 6n`
values of the input, about 370 MB at 650,000 cells, measured in M4-40, and
assembles the month's matrix, a cost of the order of the Newton
iterations' matrices under ice).
The annual operator of the warm start and of the balance step takes the
annual mean of the twelve transports and couplings.

**The heat transport** (diagnostic, `SeaSurfaceModel::ocean_heat_convergence_w`
and `northward_heat_transport_w`): the ocean heat convergence of each cell
(W), the advective flux of every edge, `−c (θ − T_fz) + δ T_fz` and the
return, which sums to 0 over the planet, at each month's mean temperatures
(for a month's transports it is linear in the water temperature, so it is
the mean over the month's sub-steps up to the trapezoid's ends and the kink
of `θ` at freezing; the prototype took the 48 sub-steps' ends); the
northward transport across a latitude is the annual convergence of the
cells poleward of it (the "implied" transport
of K. E. Trenberth & J. M. Caron 2001, "Estimates of meridional atmosphere
and ocean heat transports", J. Climate 14, 3433–3443).

### Findings of the prototype (40,000 cells, seed 1)

**M4-05's setup** (the winds and currents of the energy balance alone; the
sea surface run to its periodic state):

| | gyres and coastal upwelling (now) | overturning, return by area | overturning, return where water sinks |
| --- | --- | --- | --- |
| northward heat transport 10° / 15° / 20° / 25° N | 0.15 / 0.24 / 0.30 / 0.30 PW | 0.98 / 1.19 / 1.09 / 0.86 PW | 0.66 / 0.97 / 0.81 / 0.47 PW |
| the same at 10° / 15° / 20° / 25° S | −0.14 / −0.27 / −0.34 / −0.36 | −1.00 / −1.28 / −1.22 / −1.04 | −0.44 / −0.80 / −0.70 / −0.44 |
| upwelling: within 5° / 5–30° / poleward | 8.8 / 15.0 / 8.0 Sv | 30.0 / 49.7 / 27.9 Sv (subduction 107.7) | the same |
| mean surface temperature, `P₂`, worst 10° band | 287.959 K, −28.214 K, 4.02 K | 288.551 K, −24.966 K, 6.20 K | 287.853 K, −28.356 K, 3.55 K |
| the large ocean's equator (\|φ\| < 3°), 60–130° E | 32.6–34.0 °C | 30.3–30.9 °C | 33.4–34.8 °C |
| its 5–10° N, the same longitudes | 32.5–33.1 °C | 29.1–29.8 °C | 29.4–30.4 °C |
| years to the periodic state, time | 16, 102 s | 17, 107 s | 18, 109 s |

Every sub-step's budget closes within 1.4 × 10⁻⁷ W/m², the heat
convergence sums to 4 W of 8.8 × 10¹⁵ W moved, the Ekman fluxes are
antisymmetric (checked at every edge and month). With these winds there is
**no equatorial cold tongue**: over the large ocean the circulation of
M4-03 has no equatorial easterlies (annual zonal wind within 3° of the
equator −0.19 to +0.09 m/s at 60–140° E, +0.29 to +0.59 m/s at 10° W–40° E),
its winds converging meridionally into the thermal equator (±4–5 m/s at
10°; at `f = 0` the wind is the pressure gradient over the friction,
straight down the gradient, M4-03). Under the friction `r_E` the Ekman
transport there is downwind, so it converges at about 1° N (subduction up
to 650 m/yr in a line along the equator) and the water rises in bands at
5–10° N and 2–8° S (`out/M4-36/maps/area/vertical_m_yr.png`). The tropics
cool by about 3 K (`sst_less_base.png`), the extratropics warm, and the
eastern end of the large ocean's equator is colder (27.5 and 20.5 °C at
150 and 160° E against 32.0 and 28.9). Where the deep heat is returned
where the water sinks, that line along the equator gets it back (33–35 °C
on the equator, a warm stripe in `maps/sink/sst_less_base.png`) and the
tropical transport is smaller: not proposed.

**The coupled loop** (the Climate stage's, M4-17/M4-35/M4-37, with the
option; the transport with the coupled state's winds and currents held):

| | now | overturning, `A`, `D` of M4-37 | `A` 203.4, `D⊕` 0.45 | `A` 203.4, `D⊕` 0.42 | `A` 202.4, `D⊕` 0.42 |
| --- | --- | --- | --- | --- | --- |
| years (never relaxed) | 19 | 23 | 34 | 45 | 45 |
| mean surface temperature | 287.993 K | 288.849 K | 288.132 K | 287.885 K | 288.667 K |
| `P₂`, worst 10° band | −28.011 K, 4.16 K | −22.725 K, 8.23 K | −26.321 K, 5.37 K | −27.497 K, 4.65 K | −26.688 K, 5.75 K |
| northward heat transport 10° / 15° / 20° / 25° N | 0.16 / 0.25 / 0.31 / 0.33 PW | 1.76 / 1.74 / 1.60 / 1.33 PW | 1.82 / 1.80 / 1.66 / 1.40 PW | 1.85 / 1.82 / 1.69 / 1.43 PW | 1.96 / 1.90 / 1.76 / 1.49 PW |
| the same at 10° / 15° / 20° / 25° S | −0.17 / −0.29 / −0.36 / −0.39 | −1.97 / −1.98 / −1.86 / −1.62 | −2.05 / −2.05 / −1.93 / −1.69 | −2.09 / −2.09 / −1.96 / −1.72 | −2.21 / −2.19 / −2.05 / −1.80 |
| upwelling within 5° | 11.0 Sv | 97.9 Sv (5–30°: 42.1, poleward 29.7; subduction 169.6) | 101.3 Sv | 103.8 Sv | 111.3 Sv |
| the large ocean's equator, 60–130° E | 32.6–33.9 °C | 24.4–25.2 °C | 24.9–25.8 °C | 25.0–25.8 °C | 24.7–25.6 °C |
| its 5–10° N and 5–10° S | 32.4–33.0, 32.5–33.3 °C | 28.4–28.8, 28.9–30.0 °C | 29.2–29.7, 29.8–31.0 °C | 29.4–30.0, 30.0–31.4 °C | 29.8–30.4, 30.2–31.7 °C |
| the equator at 150 / 160° E | 31.9 / 29.0 °C | 22.0 / 18.7 °C | 21.7 / 18.5 °C | 21.6 / 18.4 °C | 21.6 / 18.5 °C |

In the coupled loop the equator of the large ocean **is** a cold band, 3.5
to 5 K colder than 5–10° on either side, about 8–9 K colder than now, coldest
at its eastern end: the cooling moves the convergence of the winds off the
equator (to about 3° S at 60–140° E), so the equator diverges (98 Sv
upwell within 5°; observed about 50 Sv in the Pacific, K. Wyrtki 1981, "An
estimate of equatorial upwelling in the Pacific", J. Phys. Oceanogr. 11,
1205–1214) (`maps/coupled_ekman/coupled_sst_annual.png`,
`coupled_vertical_m_yr.png`). The ocean's northward heat transport,
1.6–1.8 PW at 10–20° N and −1.9 to −2.0 PW at 10–20° S, is that observed
(about 1.5–2 PW at 10–25° N; Trenberth & Caron 2001; A. Ganachaud &
C. Wunsch 2003, "Large-scale ocean heat and freshwater transports during
the World Ocean Circulation Experiment", J. Climate 16, 696–705), against
0.16–0.31 PW now. What is not Earth's: the band spans the whole large ocean
(25–26 °C in its west too, where Earth's warm pool is 29–30 °C: the warm
pool needs equatorial easterlies and a thermocline deep in the west, which
the circulation and `T_sub` lack), and the narrow ocean between the
continents at 160–100° W cools to 15–19 °C on the equator (`T_sub` follows
the local water down, so strong upwelling relaxes the sea towards `T_fz`;
Earth's coldest equatorial water, near the Galápagos, is about 23–24 °C in
the annual mean).

**The calibration moves**: the ocean now carries part of the heat that `D`
stood for, so `P₂` weakens from −28.0 to −22.7 K and the worst band leaves
5 K. Fitted again on the coupled state (M4-37's method; sensitivities from
the probes: `∂T̄/∂A` −0.78 K per W/m², `∂P₂/∂A` −0.81 K per W/m²,
`∂P₂/∂D` +0.39 K per 0.01, `∂T̄/∂D` +0.08 K per 0.01) the fit lands near
`A` = 203.0 W/m² and `D⊕` = 0.40 W m⁻² K⁻¹ (29 % less atmospheric
diffusion), with the worst band near 4.7 K; the coupled loop then takes
about 45 years instead of 19 (the planets of the bounds tests not yet
measured with it). That is M4-40's work.

### The owner's decisions (2026-11-29: the split, as proposed)

1. **The scope of the cold tongue.** With the winds of M4-03 the
   overturning gives the observed tropical heat transport and, in the
   coupled loop, a cold equatorial band across the large ocean, but no warm
   pool: the east–west structure needs equatorial easterlies (a change to
   the circulation of M4-03) and a thermocline that tilts with them (a
   `T_sub` that depends on the place, Zebiak & Cane's `T_sub(h)`). Proposed:
   M4-36 measures the cold band and the heat transport; the east–west
   structure is follow-up M4-41 (draft, depends on M4-40).
2. **The split.** As M4-12/M4-35/M4-37: M4-36 the model as an option and the
   coupled loop with it, accepted on the coupled loop's cold equatorial band
   and its tropical heat transport (not world-breaking, about 1,150 lines: code 350,
   documentation 250, tests 550); M4-40 (draft, depends on M4-36) the
   Climate stage on it, `A` and `D` fitted again, the golden values, the
   bounds tests, the timing, the design document's rows 海流, 海面水温 and
   較正 (world-breaking).
3. **The return of the deep heat**: by area as M4-05, not where the water
   sinks (above).
4. **The upwelled water's temperature**: M4-05's `κ` law, unchanged; the
   overcooling of strong upwelling (15–19 °C in the narrow ocean) recorded
   as a limitation, for M4-08 (which calibrates `κ`) or M4-41.

### The plan

API (`sea_surface.rs`; the overturning's own items in a new submodule
`sea_surface/overturning.rs`, re-exported):

```rust
/// The Ekman flux of the surface layer through each edge (m³/s per CSR
/// entry, out of the cell), 0 at an edge of a land cell.
pub fn ekman_flux_m3_s(params: &SeaSurfaceParams, ocean: &OceanParams,
                       grid: &SphereGrid, ocean_mask: &[bool],
                       stress: &WindStress) -> Vec<f64>;
pub struct SeaSurfaceParams {
    // …
    /// Whether the surface layer carries the Ekman overturning (false in
    /// `earth()` until M4-40).
    pub ekman_overturning: bool,
}
impl SeaSurfaceModel {
    /// The sea surface with the Ekman overturning of the monthly Ekman
    /// fluxes `ekman_m3_s` (its upwelling the transport's divergence);
    /// `params.ekman_overturning` must be set (and unset for `new`).
    pub fn with_overturning(balance: EnergyBalance, params: &SeaSurfaceParams,
                            grid: &SphereGrid, radius_m: f64,
                            transport_m3_s: &[f64],
                            ekman_m3_s: [Vec<f64>; MONTHS]) -> Self;
    /// `new` with the coastal upwelling of the months' stresses, or
    /// `with_overturning` with their Ekman fluxes, as `params` says: what
    /// the coupled loop, `monthly_sea_surface_temperature` and the tests'
    /// worlds build.
    pub fn from_stress(balance: EnergyBalance, params: &SeaSurfaceParams,
                       ocean: &OceanParams, grid: &SphereGrid,
                       transport_m3_s: &[f64],
                       stress: &[WindStress; MONTHS]) -> Self;
    /// The annual-mean ocean heat convergence of each cell (W) at the
    /// monthly sea-level temperatures `months_k` (the surface nodes').
    pub fn ocean_heat_convergence_w(&self, months_k: &[Vec<f64>; MONTHS]) -> Vec<f64>;
}
/// The northward heat transport (W) across each latitude of
/// `latitudes_rad` of the heat convergence `convergence_w`.
pub fn northward_heat_transport_w(grid: &SphereGrid, convergence_w: &[f64],
                                  latitudes_rad: &[f64]) -> Vec<f64>;
```

`upwelling_m3_s()` gives `max(W, 0)`; `SeaSurfaceBudget::upwelling_w_m2` the
deep ocean's heat `H`. The coupled loop (`coupling.rs`) and
`monthly_sea_surface_temperature` build their models by `from_stress` (bit
for bit as now without the option); `test_worlds` gains the runs with the
option (M4-05's setup and the coupled loop, 40,000 cells in release, 10,000
in debug).

Tests (`sea_surface/overturning/tests.rs`; reference values are closed
forms in the tests, conservation identities and the prototype's maps):

- `the_ekman_fluxes_are_antisymmetric_and_stop_at_coasts` (bit for bit;
  0 at every edge of a land cell).
- `equatorial_easterlies_upwell_at_the_equator`: a water world without
  coasts under a uniform easterly stress, the upwelling within ±φ₀ against
  the closed form `2 · 2πR cos φ₀ · (−f τ_x) / (ρ₀ (r_E² + f²))` at
  `φ₀` = 5°, 10°, 20° (within 5 %), subduction poleward.
- `a_straight_coast_upwells_as_m4_05`: the coastal cells' upwelling of the
  overturning within 10 % of `coastal_upwelling_m3_s` on M4-05's straight
  coast.
- `upwelling_and_subduction_by_hand`: 2,000 cells, no radiation, one Ekman
  flux between two ocean cells: one sub-step against the closed form of
  the implicit system (the upwelling cell cooled by `κ`, the subducting
  cell warmed by the inflow, the deep heat returned by area).
- `the_overturning_closes_its_budget_in_every_substep` (Earth, 10,000
  cells, both layers; within 10⁻⁵ W/m²) and
  `the_heat_convergence_sums_to_zero` (within 10⁻¹² of the heat moved).
- `without_the_overturning_the_sea_surface_is_unchanged` (the option off:
  every existing golden value; checked by the suite).
- `earth_s_ocean_carries_heat_through_the_tropics` (criterion 1),
  `earth_s_equator_is_cold_in_the_coupled_loop` (criterion 2),
  `earth_with_the_overturning_converges` and
  `extreme_planets_stay_finite_with_the_overturning` (8 h at 0.1 bar, 240 h
  at 10 bar, a water world, no ocean; 2,000 cells).
- `golden_fingerprint_of_earth_overturning_sea_surface` (10,000 cells),
  recorded after the tests above and the maps.

## Acceptance criteria

- [x] Earth (40,000 cells, release): the northward heat transport of the
      ocean with the overturning at 10°, 15° and 20° N at least 0.8 PW with
      the winds of the energy balance alone (prototype 0.98, 1.19, 1.09;
      now 0.15, 0.24, 0.30) and at least 1.3 PW in the coupled loop
      (1.76, 1.74, 1.60; observed about 1.5–2; the coupled state's heat
      convergence with its last circulation and currents), and as large
      southwards at 10–20° S (`earth_s_ocean_carries_heat_through_the_tropics`; debug
      bounds on 10,000 cells measured in the implementation).
- [x] Earth's coupled loop with the overturning: the large ocean's
      equator (|φ| < 3°; the large ocean the longest stretch of longitudes
      whose cells within 3° of the equator are all ocean: 55–165° E on
      this world, where an island at 40–55° E reaches within 3° of the
      equator) at least 2 K colder than its 5–10° N and 5–10° S
      in the annual mean (prototype 3.5–5 K; now about 0.5–1 K warmer), its
      equatorial profile and that of the winds recorded
      (`earth_s_equator_is_cold_in_the_coupled_loop`).
- [x] Energy conserved per sub-step: the budget within 10⁻⁵ W/m² in every
      sub-step of a year (Earth, 10,000 cells, both layers), the heat
      convergence summing to 0, the hand tests above.
- [x] The periodic state within 40 years (M4-05's setup) and the coupled
      loop within `MAX_YEARS` with the overturning; the extreme planets
      finite; without the option every existing golden value unchanged.
- [x] Maps in `out/M4-36/` (the annual sea-surface temperature, its
      departure from the zonal mean and from today's, the vertical
      velocity) viewed and described; the timing of a year recorded.
- [x] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim sea_surface
cargo test --release -p kuniumi-sim coupling
```

Maps in `out/M4-36/`; the prototype's in `out/M4-36/maps/`.

## Result

What was done:
- `kuniumi-sim::stages::climate::sea_surface`: `SeaSurfaceParams::
  ekman_overturning` (false in `earth()` and `single_layer()`);
  `SeaSurfaceModel::with_overturning` (the months' Ekman fluxes), `from_stress`
  (the coastal upwelling of `new` or the overturning, as the parameters
  say: the model of the coupled loop, of `monthly_sea_surface_temperature`
  and of the tests' worlds, bit for bit as before without the option) and
  `ocean_heat_convergence_w`; `new` refuses the option and
  `with_overturning` needs it. The model keeps the months' transports of
  the surface layer (`q_e` per CSR entry), their divergence `δ` and the
  deep ocean's constant `Σ δ T_fz` (`Overturning`), assembles the month's
  operator when the month starts (`month_operator`, both layers), and puts
  `c = u − δ` in place of `u`, `δ T_fz` on every row and the constant in the
  return, in the sub-steps, the months, the warm start, the frozen
  sub-steps of the partial years and the budget; without the option every
  path is the one before (the operator's assembly moved into
  `advection_operator`, the same arithmetic). The module documentation
  gains "The Ekman overturning" (the model, its sources, the
  discretisation, the measured numbers) and the limitations.
- New `sea_surface/overturning.rs`: `ekman_flux_m3_s`,
  `northward_heat_transport_w` (re-exported), `Overturning`; 22 tests in
  `overturning/tests.rs`.
- `coupling.rs`: the loop builds its model by `from_stress`, so
  `coupled_run` takes the option from its parameters; `test_worlds`:
  `overturning()`, `earth_overturning_sea_10k`/`_reference`,
  `earth_overturning_coupled_reference`, `sea_model_of` by `from_stress`.
- The existing tests' calls of the private `operator_with`, `frozen_inflow`,
  `step`, `solve_with_return` and `solve_iced` take the month or the deep
  constant (none); `stages/climate.rs` says what exists; `CHANGELOG.md`
  (Added); follow-ups M4-40 and M4-41 (drafts) in `docs/tickets/README.md`.

Deviations from the plan:
- The heat convergence is evaluated at the monthly means (the refined
  plan), where the prototype took the 48 sub-steps' ends: on 40,000 cells
  0.97, 1.18, 1.09 PW against the prototype's 0.98, 1.19, 1.09 with the
  energy balance's winds, and 1.74, 1.72, 1.58 against 1.76, 1.74, 1.60 in
  the coupled loop.
- Test names: `a_straight_coast_upwells_as_the_coastal_upwelling` (planned
  `..._as_m4_05`, within 5 % instead of 10 %: 1.2 %) and
  `without_the_option_the_model_is_m4_05_s`; added
  `the_mixed_layer_conserves_the_overturning_s_heat`,
  `the_northward_transport_of_a_hand_convergence` and the panics.
- The subducting cell of the hand test cools (it takes the cooled water of
  the upwelling cell), as the closed form says; the plan's sketch had it
  warmed.
- `equatorial_easterlies_upwell_at_the_equator` checks the band at
  φ₀ = 10°, 20° and 30° within 2 % (the plan: 5°, 10°, 20° within 5 %; 5°
  is about two cells wide on 10,000 cells and inside the friction's band),
  and the sinking poleward as the cells at 15–60° that rise carrying at
  most 10⁻³ of what the others sink (none rises: 0 Sv against 82.3 Sv;
  added in review round 1).
- Review round 1 added `a_frozen_sub_step_with_the_overturning_is_its_
  whole_sub_step` and `a_frozen_sub_step_of_two_layers_with_the_overturning_
  is_its_whole_sub_step` (below).

Evidence (release, this machine, the Earth-parameter world of seed 1 on
40,000 cells, the mixed layer and `A`, `D` of M4-37, unless said):

1. Criterion 1, `earth_s_ocean_carries_heat_through_the_tropics`: the
   ocean's northward heat transport at 10°, 15°, 20° N with the winds of
   the energy balance alone 0.97, 1.18, 1.09 PW (without the overturning
   0.15, 0.24, 0.30) and at 10–20° S −1.00, −1.27, −1.22 (−0.14, −0.27,
   −0.34); in the coupled loop 1.74, 1.72, 1.58 PW (0.16, 0.25, 0.31) and
   −1.95, −1.96, −1.84 (−0.17, −0.29, −0.36); bounds 0.8 and 1.3 PW.
   Debug, 10,000 cells (another world): 0.84, 1.04, 0.99 and −1.07, −1.29,
   −1.27; coupled 1.33, 1.37, 1.28 and −1.67, −1.70, −1.65 (bounds 0.6 and
   1.0 PW).
2. Criterion 2, `earth_s_equator_is_cold_in_the_coupled_loop`: the large
   ocean (the longest stretch of 5° bins whose equatorial cells are all
   ocean) 55–165° E, an island at 40–55° E cutting it off from the coast at
   10° W; its equator at 24.13 °C, 4.27 K colder than 5–10° N
   (28.40 °C) and 5.02 K colder than 5–10° S (29.15 °C); without the
   overturning 33.11 °C, 0.70 K warmer than both. Along the equator from
   23.6 °C at 55° E through 24.5–25.2 °C to 20.5 °C at 160° E, the annual
   zonal wind +0.64 m/s at 55° E to −1.49 m/s at 150° E. Debug: 165° E to
   130° W, 19.65 °C, 3.93 and 6.65 K colder (31.54 °C, 0.97 and 0.51 K
   warmer).
3. Criterion 3: `upwelling_and_subduction_by_hand` (2,000 cells, 1 Sv
   between two cells, Cramer's rule): both cells within 10⁻⁹ K, every other
   ocean cell within 10⁻⁹ K of its share of the deep heat, the planet's
   heat within 10⁻⁹ of the heat moved;
   `the_mixed_layer_conserves_the_overturning_s_heat`: 289.7933 and
   289.9935 K against the single layer's 289.7960 and 289.9937 K, the
   budget's storage 7.3 × 10⁻⁶ W/m² (bound 10⁻⁵) while the deep ocean
   moves 0.046 W/m²; `the_overturning_closes_its_budget_in_every_substep`
   (10,000 cells, a year from the warm start): 6.3 × 10⁻⁷ W/m² (single
   layer) and 3.5 × 10⁻⁷ W/m² (mixed layer) at most, the deep ocean's heat
   up to 9.2 and 10.2 W/m²; `the_heat_convergence_sums_to_zero`: −22 W of
   8.1 × 10¹⁵ W (5.8 W of 6.0 × 10¹⁵ without the overturning).
   `equatorial_easterlies_upwell_at_the_equator`: 146.3, 72.9 and 46.3 Sv
   within 10°, 20° and 30° against the closed form's 144.3, 72.6 and
   46.1 Sv; `the_ekman_fluxes_are_antisymmetric_and_stop_at_coasts`
   (51,008 ocean and 8,980 land entries, bit for bit);
   `a_straight_coast_upwells_as_the_coastal_upwelling`: 4.644 against
   M4-05's 4.590 Sv, inland at most 0.017 Sv. The frozen sub-steps of the partial
   years with the overturning (review round 1):
   `a_frozen_sub_step_with_the_overturning_is_its_whole_sub_step` (2,000
   cells, months 3 and 7, the cold seas with their neighbours and every
   ocean cell within 10° of the equator) within 7.2 × 10⁻⁷ K of the whole
   sub-step (bound 2 × 10⁻⁶ K), the two layers' within 6.7 × 10⁻⁷ K (bound
   10⁻⁵ K); a mutant without `δ T_fz` in the single layer's frozen rows
   is 8.19 K off and fails.
4. Criterion 4: `earth_with_the_overturning_converges`: the sea surface in
   17 years (debug 15), the coupled loop in 23 (debug 19), never relaxed
   (19 without the overturning). `extreme_planets_stay_finite_with_the_
   overturning` (2,000 cells): 8 h at 0.1 bar 14 years, 169.2–329.0 K; 240 h
   at 10 bar 7 years; a water world 12 years, upwelling up to 0.69 Sv a
   cell; no ocean 4 years, none; every year's budget within 1.7 × 10⁻⁶
   W/m². `without_the_option_the_model_is_m4_05_s` (bit for bit) and every
   existing golden value unchanged (`mise run ci`).
5. Criterion 5. Maps (`out/M4-36/40k/`, a scratch renderer in a copy of the
   branch, the shared runs of the tests; viewed):
   `coupled_sst_annual.png` (268–306 K): a cold band along the equator of
   the large ocean and of the narrow ocean west of it, between warm bands
   at 5–15° N and S, coldest at the large ocean's eastern coast;
   `coupled_sst_less_without.png` (±10 K; −15.6 to +11.0 K): the equator
   10–15 K colder, the tropics cooler, the extratropics 1–3 K warmer, most
   at 40–60° S and 40–50° N; `coupled_vertical_m_yr.png` (±100 m/yr):
   upwelling just north of the equator over the east of the large ocean
   and just south of it in the west, a line of sinking water between, the
   coasts by their orientation, sinking at 20–35° and rising at 45–60° in
   both hemispheres; `coupled_wind_east.png`: trades, westerlies, polar
   easterlies, and weak westerlies at the equator in the west of the
   oceans, no equatorial easterlies (M4-41); `coupled_temperature_less_
   without.png`: the extratropics and the poles 1–5 K warmer, the equatorial
   sea 10–15 K colder (the coupled state 288.85 K, `P₂` −22.73 K, worst band
   8.23 K, against 287.99 K, −28.01 K, 4.16 K: M4-40 fits `A` and `D`);
   `sea_upwelling_m_yr.png` (the energy balance's winds): rising bands at
   2–10° N and 2–8° S, none on the equator, the coasts and the subpolar
   bands; `coupled_sst_zonal_anomaly.png` and `sea_sst_zonal_anomaly.png`
   (±6 K) and the maps without the overturning for comparison. Timing
   (release, one run at a time): a year from the warm start 6.97 s on
   40,000 cells (7.02 s without) and 1.15 s on 10,000 (1.28 s), the
   periodic state 103.7 s in 17 years (98.2 s, 16) and 15.7 s in 15 (16.9 s,
   16). `golden_fingerprint_of_earth_overturning_sea_surface`:
   `0xAF0E_A094_D4ED_CA5F` (10,000 cells, 15 years, the same in debug and
   release), recorded after the tests above passed and the maps were
   viewed.
6. Criterion 6: `mise run ci` passes (24 min 20 s): fmt, clippy `-D
   warnings`, rustdoc, the browser build's lints, 2,357 tests summed over
   debug and release (kuniumi-sim 682 in debug, 626 s, and 676 in release,
   344 s), MSRV 1.85.0, cargo-deny (advisories, bans, licences and sources
   ok).

Review: 1 round, approved. The reviewer re-ran `mise run ci` (24 min 38 s,
2,357 tests), the criteria's tests in release on a copy of the branch
(every number of criteria 1 and 2 reproduced; the transports summed again
from the north and from the south; the cold band also over fixed
longitudes: 3.8 and 4.9 K at 60–130° E, 4.4 and 5.1 K at 100–165° E, 6.0
and 4.9 K at 10° W–50° E), re-derived the rows, the column sums and the
M-matrix property from the upwind budget with Zebiak & Cane's `T_sub`,
recomputed the closed forms, rendered and viewed its own maps
(`out/review/M4-36/maps/`; the +11 K maximum is a shifted front at a
separating western boundary current, not a defect) and ran the frozen
sub-steps with the option in scratch tests. Findings, all addressed before
landing: R1-1 minor, the frozen sub-steps' new terms were covered only by
the golden value: the two frozen sub-step tests above added, a mutant
checked; R1-2 nit, criterion 2 named the large ocean 10° W–170° E while
its definition gives 55–165° E (an island): corrected in the criterion
and the evidence; R1-3 nit, the equatorial test's latitudes and tolerance
differed from the plan without a deviation and it did not check the
sinking poleward: deviation listed, assertion added; R1-4 nit, "Time
stepping" and `advective_heat_flux_w` were stale with the option:
qualified; R1-5 nit, the `Crates:` line now names `stages/climate.rs`;
R1-6 nit, the mean of two cells' transports leaves cell-scale noise in
the divergence on the irregular grid: a sentence in the limitations, with
the reviewer's measurement. `mise run ci` again after the fixes: passes (23 min 48 s,
2,361 tests summed over debug and release, 0 failed).

Follow-ups: M4-40 (the Climate stage with the overturning, `A` and `D`
fitted again) and M4-41 (the warm pool), drafts from the owner's split.

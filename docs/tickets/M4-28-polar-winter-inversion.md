# M4-28 The polar winter: a seasonal range closer to the observed

- Status: done
- Milestone: M4
- Depends on: M4-11
- Crates: kuniumi-sim (operators: `Laplacian::matrix_with_factors`; stages/climate: energy_balance, sea_surface, coupling, the stage's docs, and the tests of circulation, ocean, moisture and the stage; the bounds tests of lib.rs), kuniumi-cli (tests: golden values, the warnings test)
- Design: 気候モデル / 構成要素; 気候モデル / 較正：地球を正解として使う
- Decisions: D-08, D-12, D-22

## Goal

The frozen polar ocean swings through the seasons by about as much as at
the drifting stations of the central Arctic Ocean (about 33 K): winters
near −30 °C, summers held near 0 °C while the ice melts, instead of the
28 K of a single diffusive layer whose winter cap takes the heat of lower
latitudes and whose summer sea opens and warms above 0 °C.

## Scope

In:
- Found in M4-11 (the owner left it to this ticket): in the coupled state
  of the Climate stage (the Earth-parameter world of seed 1, 40,000 cells)
  the frozen ocean poleward of 70° N swings by 28.4 K, its coldest month at
  −27.3 °C and its warmest at +1.1 °C, and the whole latent heat of the
  ramp melts every summer: the northern polar sea is free of ice in
  September (the southern in March), and its autumn is 9–17 K warmer than
  observed while the open sea and the latent heat are given back
  ("Diagnosis").
- Chosen with the owner ("Decision"): the sea's ice between the freezing
  point of sea water and the melting point (Wagner & Eisenman 2015), and
  a surface under snow or ice in the dark that takes only a share of the
  atmosphere's eddy heat transport (the winter inversion) ("The change").
- `A` and `D` of both models fitted again on the same world to the same
  targets (as in M4-05, M4-10 and M4-11); the golden values, the bounds
  tests and the measured numbers of the modules again (world-breaking).

Out:
- An ice thickness (M4-11, "Options measured"): ice that thickens over
  years and survives the summer. The September ice of the central Arctic
  is reported (with the narrow ramp it survives over a small part of the
  cap), not a criterion.
- A surface layer of its own under the atmosphere over snow and ice
  ("Options considered").
- The calibration target (North & Coakley's `P₂` fit, whose pole is about
  6 K warmer than the drifting stations' annual mean; "Findings").

## Implementation notes

The ticket was `draft`. A scratch test module inside `stages/climate` and a
scratch test of `kuniumi-cli` for the maps (not committed; release, this
machine; kept as a patch with the logs in the git-ignored
`out/M4-28/prototype/`) measured the energy balance alone (EB) and the
coupled state of the Climate stage on the Earth-parameter world of seed 1
on 40,000 cells (the world of the calibrations of M4-02, M4-05, M4-10 and
M4-11), with `A` and `D` fitted again for each variant as the calibration
does (Newton steps with differences, three runs a step, rounded to
0.1 W/m² and 0.001 W m⁻² K⁻¹; every fit within 0.04 K of 288.0 K and
0.04 K of a `P₂` coefficient of −28.0 K, every 10° band within 4.1 K of
the fit).

### Diagnosis

The area-weighted monthly-mean surface temperature (°C) of the ocean cells
poleward of 70° N fully under ice in their coldest month (972 cells; the
cells of `frozen_polar_oceans_swing_like_land`), in the coupled state on
`main`, against the Soviet drifting stations NP-7 and NP-8 of the central
Arctic Ocean ("Observations"):

| | J | F | M | A | M | J | J | A | S | O | N | D | Range | Mean |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `main`, coupled | −23.1 | −27.3 | −26.7 | −20.2 | −11.3 | −4.9 | 0.2 | 1.1 | 0.7 | −2.3 | −7.7 | −15.8 | 28.4 | −11.4 |
| NP-7/8 (read) | −33 | −34 | −32 | −26 | −9 | −1.5 | 0 | −1.5 | −8.5 | −17 | −27 | −32 | 34 | −18.2 |

- The winter is about 7 K too warm, the summer 1–2 K, the autumn 9–17 K:
  the sea melts out every summer (no ice left in September), its mixed
  layer warms by about 1 K (`C_ocean` = 3.2 × 10⁸ J m⁻² K⁻¹), and the
  autumn gives that heat and the ramp's latent heat (3.79 × 10⁸ J/m²)
  back before it cools.
- In June the sea lies in the albedo's ramp (−4.9 °C, partly open): the
  ramp from −10 °C to 0 °C (NCC81's seasonal snow line and edge of
  permanent ice, fits to zonal means) opens the sea while its surface is
  well below freezing.
- The cap's annual mean (−11.4 °C) is held by the calibration: North &
  Coakley's fit `14.9 − 28.0 P₂` °C gives −13.1 °C at the pole and
  −12.5 °C over 80–90°, 6 K warmer than the stations' −18.2 °C. With
  summers at 0 °C a 33 K range needs a colder annual mean than the fit's.

### Observations

- **NP-7 and NP-8** (Soviet drifting stations in the central Arctic Ocean,
  late 1950s): United States Central Intelligence Agency (1978), *Polar
  Regions Atlas*, p. 8, "Monthly and annual temperature and precipitation
  climatologies at eight Arctic and sub-Arctic stations", the panel "NP
  7-8" (the two stations combined), as reproduced on Wikimedia Commons
  (<https://commons.wikimedia.org/wiki/File:ArcticStationClimatologies.png>,
  public domain; a copy in `out/M4-28/observations/`). The panel prints the
  annual mean, −18.2 °C; the monthly bars of the daily mean temperature
  range are read to about ±1 °C (the table above; their means average
  −18.5 °C): the coldest months −32 to −34 °C (December to March), July
  about 0 °C, a range of about 33–34 K.
- Wikipedia, "Climate of the Arctic", the Arctic Basin: "average winter
  temperatures around −30 to −35 °C", in summer "within a degree of
  freezing" (uncited there); with M. C. Serreze & R. G. Barry (2005, *The
  Arctic Climate System*), "temperatures over the central Arctic Ocean in
  July averaging just below freezing". So 29–36 K.
- R. Davy & S. Outten (2020, "The Arctic surface climate in CMIP6: status
  and developments since CMIP5", J. Climate 33; preprint
  <https://arxiv.org/abs/1912.11654>), on July: "There is almost zero
  difference over ice where the air temperature is limited by the melting
  of sea ice".
- Y. Zhang, D. J. Seidel, J.-C. Golaz, C. Deser & R. A. Tomas (2011,
  "Climatological characteristics of Arctic and Antarctic surface-based
  inversions", J. Climate 24, 5167–5186;
  <https://staff.cgd.ucar.edu/cdeser/docs/zhang.polar_sfcinversions.jclim11.pdf>):
  surface-based inversions in more than 80 % of the winter soundings at
  most Arctic stations and 30–40 % in spring and summer ("more frequent,
  deeper, and more intense in winter and autumn (polar night) than in
  spring and summer (polar day)"); median over the Arctic stations 46 %,
  356 m and 6.1 K; above 15 K over Siberia in winter, below 7 K in spring
  and summer.
- T. J. W. Wagner & I. Eisenman (2015, "How climate model complexity
  influences sea ice stability", J. Climate 28, 3998–4014; WE15): "If the
  ocean mixed layer cools to `T_m`, ice begins to grow"; under melting ice
  "the surface temperature remains at the melting point, `T = T_m`"; ice
  covers a grid point wherever its enthalpy is negative.

The criterion uses the stations' range, 33–34 K, within the band of the
text sources: 30 to 36 K.

### Options measured

Each variant with `A` and `D` fitted again (the coupled rows: the sea
surface's, from the energy balance's own). The frozen ocean poleward of
70° N as above (range; area-weighted coldest and warmest month; the
open water `1 − f` in September, computed by the prototype with land's
ramp of 10 K for every variant, so for those with the sea's ramp of 1.8 K
(R, R + I, R + O) it counts only the sea under nearly full ice: with the
sea's own ramp the implementation of R + I, coupled, has 0.31 of the
frozen cap's area under ice in September, open 0.69, full ice over a cap
about 10° across; review of this ticket), the land poleward of 70° N and
the frozen ocean poleward of 70° S (ranges), the years to the periodic
state:

| Variant | Model | `A`, `D` | Ocean 70–90° N | Coldest, warmest | Open, Sep. | Land 70–90° N | Ocean 70–90° S | Years |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `main` | EB | 204.0, 0.543 | 27.0 K | −25.8, +1.2 °C | 1.00 | 28.3 K | 22.7 K | 16 |
| `main` | coupled | 204.1, 0.486 | 28.4 K | −27.3, +1.1 °C | 0.99 | 29.6 K | 22.3 K | 17 |
| R: narrow ramp | EB | 202.2, 0.586 | 24.2 K | −24.3, −0.1 °C | 0.92 | 26.1 K | 20.5 K | 24 |
| R: narrow ramp | coupled | 202.4, 0.527 | 25.7 K | −25.9, −0.2 °C | 0.91 | 27.5 K | 20.3 K | 26 |
| I: decoupling, `g` = 0.5 | EB | 204.3, 0.566 | 33.7 K | −32.4, +1.3 °C | 1.00 | 35.5 K | 27.0 K | 16 |
| I: decoupling, `g` = 0.5 | coupled | 204.4, 0.505 | 35.1 K | −33.9, +1.2 °C | 1.00 | 36.7 K | 26.5 K | 17 |
| R + I (proposed) | EB | 202.8, 0.612 | 31.6 K | −31.4, +0.2 °C | 0.95 | 33.6 K | 26.3 K | 23 |
| R + I (proposed) | coupled | 203.0, 0.549 | 33.0 K | −32.9, +0.1 °C | 0.94 | 34.9 K | 25.6 K | 24 |
| O: emission of the inversion, Δ = 10 K | EB | 202.8, 0.569 | 28.9 K | −27.6, +1.3 °C | 1.00 | 30.2 K | 23.5 K | 16 |
| R + O | EB | 200.7, 0.617 | 25.8 K | −25.7, +0.1 °C | 0.95 | 27.7 K | 21.6 K | 24 |

Monthly (°C), the coupled state:

| Variant | J | F | M | A | M | J | J | A | S | O | N | D | Mean |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `main` | −23.1 | −27.3 | −26.7 | −20.2 | −11.3 | −4.9 | 0.2 | 1.1 | 0.7 | −2.3 | −7.7 | −15.8 | −11.4 |
| R | −22.8 | −25.9 | −24.8 | −18.3 | −8.6 | −2.3 | −1.0 | −0.3 | −0.7 | −4.1 | −10.4 | −17.3 | −11.4 |
| I | −28.2 | −33.8 | −32.0 | −22.6 | −11.5 | −4.5 | 0.3 | 1.2 | 0.9 | −1.8 | −7.5 | −17.9 | −13.1 |
| R + I | −28.9 | −32.9 | −30.3 | −20.7 | −8.9 | −2.2 | −0.8 | 0.0 | −0.2 | −3.5 | −11.4 | −21.0 | −13.4 |
| NP-7/8 | −33 | −34 | −32 | −26 | −9 | −1.5 | 0 | −1.5 | −8.5 | −17 | −27 | −32 | −18.2 |

The variants:

- **R, the narrow ramp** (WE15): the sea's ice spreads between the
  freezing point of its water, `T_fz` = 271.35 K (M4-05), and `T_m`, for
  the albedo and for the enthalpy alike (`C_ice = C_air + L_ice / 1.8 K` =
  2.21 × 10⁸ J m⁻² K⁻¹ on Earth); land keeps NCC81's ramp from −10 to
  0 °C. A melting sea stays within 1.8 K of 0 °C until its latent heat is
  gone, under the cover of the ice left (the cover falls with the latent
  heat); a freezing one gives its latent heat back at its freezing point
  and then cools with the column of air. Before the refit the cap swings
  by 29.1 K, but the global mean falls by 2.1 K and `P₂` to −30.6 K (full
  ice wherever the sea dips below −1.8 °C); the refit (`A` −1.8 W/m², `D`
  +0.043) warms the winter cap again. A ramp of 0.5 K: 30.8 K before the
  refit, the global mean 2.9 K lower; not pursued.
- **I, the decoupling under the inversion**: the diffusion across the edge
  `(i, j)` is multiplied by the harmonic mean of the two cells' factors,
  `h_ij = 2 g_i g_j / (g_i + g_j)`, with `g_i = 1 − (1 − g) f_i w_i`,
  `f_i` the cell's snow and ice cover and `w_i = clamp(1 − S_i / E_i, 0, 1)`
  the share of its emission `E_i = A + B (T_i − T₀)` that its absorbed
  sunlight `S_i` does not supply (1 in the polar night, 0 where the sun
  supplies it all; 0 where `E_i ≤ 0`), both at the start of the sub-step
  as the albedo: a surface under snow or ice in the dark, under a
  surface-based inversion most of the time (Zhang et al. 2011), takes only
  the share `g` of the atmosphere's eddy heat transport, which leaves the
  column aloft. The fluxes stay symmetric (energy conserved); only the
  matrix changes. `g` = 0.5 has no published value (a choice, as NMS83's
  `C_i` was "adjusted to raise the amplitudes of seasonal cycles in the
  high latitudes"); `g` = 0.25 (a step form) gave 45 K before the refit.
  A step form (`g` under full ice in radiative deficit, 1 elsewhere) does
  as well alone but with R did not settle within 100 years (7 × 10⁻² K);
  the smooth form settles.
- **O, the emission of the inversion**: the outgoing longwave radiation
  `A + B (T − T₀) + B Δ f w` with Δ = 10 K, the column emitting from the
  warmer air above the inversion (Zhang et al. 2011): energy-conserving
  and cheap, but the refit puts the heat back through `D` (1.9 K more
  range alone, 0.4 K less with R). Not proposed.

### Findings

- The calibration holds the cap's annual mean: a change that only cools
  the winter cap (R before its refit, O) steepens the annual profile, and
  the refit's larger `D` warms the cap again. The decoupling keeps its
  effect after the refit (I: the cap's annual mean −13.1 °C against
  −11.4 °C), because it cuts the transport only where the inversion is.
- The narrow ramp holds the summer at the melting point (warmest month
  −0.2 to +0.2 °C instead of +1.1 to +1.3 °C), cools the autumn (October
  −3.5 °C instead of −1.8 to −2.3 °C, November −11.4 °C instead of
  −7.5 °C) and keeps ice through September (R + I, coupled: 31 % of the
  frozen cap's area under ice, full ice over a cap about 10° across), but
  alone lowers the range (25.7 K) through its refit.
- R + I: 33.0 K, the coldest month −32.9 °C (February, as observed), the
  warmest 0.0 °C (August); the autumn stays 6–16 K warmer than observed
  (no ice thick enough to survive the summer: out of scope). The polar
  land swings by 34.9 K (29.6 K before), the frozen southern ocean by
  25.6 K (22.3 K).
- Maps of the coupled states (`out/M4-28/{main,ramp,inversion,ramp_inversion}`,
  the panels side by side in `out/M4-28/compare_*.png`, viewed): the
  seasonal range brightest over the northern polar ocean with I and R + I
  (larger and more uniform over the cap); January colder over the polar
  ocean and the land around it with I and R + I; in September a patch of
  ice about 10° across survives near the pole with R and R + I (none on
  `main` or with I); in March the ice edges of R and R + I sharp (the
  1.8 K ramp) and a little further out, graded over the 10 K ramp
  otherwise; the southern winter ice likewise. No artefact at the edges
  of the decoupled regions.
- Every planet of the bounds tests (1,000 cells, seed 3, both radii)
  settles without warnings with R (Earth's `A` and `D`) and with R + I
  (`A` and `D` near the refit's): the two tests pass (61 s, two threads).
- Earth takes 23–26 years with R (16–17 on `main`): the balance step
  holds the ocean cells whose year reaches full ice, now below `T_fz`
  (M4-11, follow-up M4-29).
- Cost, the prototype (40,000 cells, release; the energy balance and the
  coupled state, the Climate stage's first two models): `main` 56 + 181 s
  (16 and 17 years), R + I 95 + 255 s (23 and 24 years), 1.5 times; I
  alone 68 + 195 s. The decoupling builds a matrix and its coarse levels
  in each Newton iteration of every sub-step with snow or ice in the dark
  (most of them).

### Options considered, not measured

- A surface layer of its own under the atmosphere over snow and ice (a
  small heat capacity coupled to the column by a conductance): a second
  state variable for every cell, two new parameters without a source
  here, and NCC81's linear emission (a fit to the surface temperature) to
  split between the layers; the decoupling is its one-layer limit for the
  transport. A diagnostic offset `T_s = T − ΔT_inv` would change no energy,
  only the reported temperature.

### Decision

The owner's decision (after the refinement): R + I in this one ticket
(over the guideline of 800 lines, as proposed), `g` = 0.5 recorded as a
fitted parameter without a published value, and the criteria below (the
range of the frozen ocean poleward of 70° N between 30 and 36 K after
NP-7/8, its warmest month at most +0.5 °C and its coldest at most
−28 °C, in the coupled state on 40,000 cells).

### The change (design: 気温)

**R, the sea's ice ramp.** `EnergyBalanceParams` gains
`sea_water_freezing_temperature_k` (`T_fz` = 271.35 K,
`SEA_WATER_FREEZING_TEMPERATURE_K`, the value of M4-05, which
`SeaSurfaceParams::FREEZING_TEMPERATURE_K` then names). An ocean cell's
ice fraction is `f = clamp((T_m − T) / (T_m − T_fz), 0, 1)`, land's keeps
`(T_m − T_s) / (T_m − T_f)`; the ocean's enthalpy has its ramp from `T_fz`
to `T_m`:

```text
C(T) = C_ocean   T ≥ T_m
       C_ice     T_fz ≤ T < T_m,   C_ice = C_air + L_ice / (T_m − T_fz)   (Earth 2.21 × 10⁸ J m⁻² K⁻¹)
       C_air     T < T_fz
```

The pieces, the Newton iteration, the storage, the water under ice at
`max(T, T_fz)` and the cells held by the balance step (now below `T_fz`;
implemented below `T_f` instead, a deviation from this plan: Result)
are M4-11's with `T_fz` for the ocean's `T_f`. The warm start and the
balance step take the ocean's fraction.

**I, the decoupling.** Each sub-step's diffusion across the edge
`(i, j)` is `D w_ij h_ij` with `h_ij = 2 g_i g_j / (g_i + g_j)` and
`g_i = 1 − (1 − g) f_i w_i` as above, at the sub-step's start: in the
energy balance a matrix `a (c/Δt + B) + D L_h` (`L_h` the Laplacian with
the weights `w_ij h_ij`, symmetric bit for bit) built where any `g_i < 1`,
with coarse levels on the aggregates of the open matrix
(`Multigrid::with_prolongators_of`, as under ice); in the sea surface the
same factors on the diffusion of its operator (`operator_with`), the
advection unchanged. Where every `g_i = 1` (no snow or ice in the dark)
the matrix is the old one, bit for bit. The warm start and the balance
step keep `B a + D L` (their fixed points are those of the years). `g`:
`EnergyBalanceParams::inversion_transport_factor`, in `(0, 1]`,
`INVERSION_TRANSPORT_FACTOR` = 0.5.

**Calibration** (provisional until M4-08): `A` and `D⊕` of both models
fitted again on the same world to the same targets (prototype: EB 202.8
W/m² and 0.612 W m⁻² K⁻¹; coupled 203.0 and 0.549), M4-06's precipitation
and M4-17's coupled targets checked again with `U_g` kept.

### Parameters

| Parameter | Value | Source |
| --- | --- | --- |
| `T_fz`, the sea's ice full below | 271.35 K | M4-05 (Fofonoff & Millard 1983); WE15 |
| `T_m` | 273.15 K | M4-02 |
| `L_ice` | 3.79 × 10⁸ J/m² (unchanged) | M4-11 |
| `g`, the share of the transport under the inversion | 0.5 | fitted, no published value (the owner's decision) |
| `A`, `D⊕` (both models) | fitted again | above |

### API

`energy_balance.rs`:

```rust
impl EnergyBalanceParams {
    /// `T_fz` (K): 271.35.
    pub const SEA_WATER_FREEZING_TEMPERATURE_K: f64;
    pub sea_water_freezing_temperature_k: f64,      // new field
    /// `g`: 0.5.
    pub const INVERSION_TRANSPORT_FACTOR: f64;
    pub inversion_transport_factor: f64,            // new field, in (0, 1]
    /// The cover of a cell under snow or ice: the sea's ramp from `T_fz`
    /// to `T_m` for the ocean, NCC81's from `T_f` to `T_m` for land.
    pub fn ice_fraction(&self, ocean: bool, surface_temperature_k: f64) -> f64;
    /// `g_i` of a cell with the cover `f`, the absorbed sunlight `S` and
    /// the emission `E` (W/m²).
    pub fn inversion_factor(&self, cover: f64, absorbed_w_m2: f64, emitted_w_m2: f64) -> f64;
}
impl EnergyBalance {
    /// `g_i` of every cell at the sea-level temperatures `T` under the
    /// absorbed sunlight `S` (empty where all are 1).
    pub(crate) fn inversion_factors(&self, sea_level_k: &[f64], absorbed_w_m2: &[f64]) -> Vec<f64>;
}
```

`Laplacian` gains `matrix_with_factors(mass, coupling, factors)` (the
harmonic mean of the two cells' factors on each edge; `matrix` is its
case of all ones, bit for bit). Everything sequential in index order; no
new transcendental function; no randomness.

### Tests (written first)

Reference values are hand calculations in the test comments.

- `the_ocean_enthalpy_is_continuous_and_convex` (updated): kinks at `T_fz`
  and `T_m`, slopes `C_air`, `C_ice` = 1.037 × 10⁷ + 3.79 × 10⁸ / 1.8 =
  2.209 × 10⁸ and `C_ocean`.
- `the_sea_freezes_between_its_freezing_and_melting_points` (new): the
  ocean's cover 0 at `T_m`, 0.5 at 272.25 K, 1 at `T_fz`; land's 0.09 at
  272.25 K.
- `a_cell_alone_freezes_and_melts_with_its_latent_heat` (updated hand
  values of the ramp's crossing).
- `the_inversion_factor_follows_dark_snow_and_ice` (new): `g_i` = 0.5
  under full cover in the polar night, 1 without cover or where the sun
  supplies the emission, 0.875 at half cover and half the emission
  supplied; 1 for `E ≤ 0`.
- `the_decoupled_matrix_is_symmetric_and_conservative` (new): the
  off-diagonals of `matrix_with_factors` symmetric bit for bit and each
  row of `D L_h` summing to 0 within rounding; all ones give `matrix`
  bit for bit.
- `energy_is_conserved_in_every_substep` and
  `the_budget_closes_in_every_substep` (existing, both models, a year from
  the warm start, so with the decoupling active in most sub-steps, which
  each test counts) and `a_frozen_basin_conserves_its_enthalpy` (no
  diffusion): within 10⁻⁵ W/m² (criterion 2).
- `a_planet_without_sea_ice_is_solved_as_before` and the M4-05 one
  (existing): still bit for bit on a planet without snow or ice.
- `the_frozen_polar_ocean_swings_as_observed` (replaces
  `frozen_polar_oceans_swing_like_land`, criterion 1).
- The calibration and convergence tests of M4-02, M4-05, M4-15 and M4-17
  with the refitted `A` and `D`; the bounds tests (lists measured again
  by a scratch tool).
- The golden fingerprints of the energy balance, the sea surface, the
  coupling, the Climate stage and the CLI recorded again after the tests
  above and the maps (world-breaking).

### Images and timing

A scratch test renders into `out/M4-28/after/` (Earth, seed 1, 40,000
cells; the coupled state): the seasonal range, the surface temperature of
January, July and October, the sea ice of March and September, each also
over each pole, beside `out/M4-28/main/` (`main`, rendered the same way;
`out/M4-11/after` with M4-11's scale). Timing of the Climate stage at
10,000, 40,000 and 160,000 cells before and after.

### Size

About 900–1,200 lines: the ramp and the decoupling about 250 with their
documentation, the sea surface about 60, the tests about 450, the module
documentation (calibration, limits, measured numbers), the design
document and the golden values the rest. Over the guideline of 800;
proposed as one ticket because the two changes share the refit, the
golden values and the criterion (R alone lowers the range, I alone leaves
the summer open and above 0 °C).

### Risks

- Every planet with snow or sea ice changes (world-breaking); the bounds
  tests passed in the prototype, but finer grids and the slow planets of
  M4-15 (10,000 cells) are measured again; a planet that stops settling is
  reported and either fixed here or, with the owner's agreement, listed
  with its cause.
- Earth takes about 24 years instead of 16–17 (the cells held below
  `T_fz`); the cost of the decoupling's matrices.

### Limitations (documented in the modules)

- No ice thickness: the sea melts out over most of the cap each summer and
  its autumn stays 6–16 K warmer than observed.
- `g` is a choice, not a measured quantity; the decoupling is that of the
  transport only (no surface layer of its own).
- The cap's annual mean is held near North & Coakley's `P₂` fit, about
  5 K warmer than the drifting stations'.

### Design document

`気候モデル / 構成要素`, row 気温: the sea's ice between the freezing point
of sea water and the melting point (WE15), and the heat transport over
snow and ice in the dark reduced to `g` (the winter inversion);
`気候モデル / 較正` gains the refit of `A` and `D`.

### Limits accepted by the owner (after the implementation)

The implementation meets the criteria below, but three tests of earlier
tickets needed wider bounds (Result, "Bounds of other tickets' tests
raised"), which the owner accepted as limits: the 12-hour, 0.3-bar, 60°
planet of M4-15 on 10,000 cells (57 years; the bound 40 → 60 years), the
thermal equator of M4-21 on 40,000 cells (1.02°; 1° → 1.1°, and the
design document's "1°以内" with it), and Earth's periodic states of M4-15
and M4-11 against their states run to 10⁻⁷ K (up to 1.50 × 10⁻³ K;
10⁻³ → 2 × 10⁻³ K). The convergence goes to M4-29; every other threshold
is kept.

## Acceptance criteria

- [ ] Earth (the Earth-parameter world of seed 1, the Climate stage's
      coupled state, 40,000 cells in release): the area-weighted seasonal
      range of the ocean cells poleward of 70° N fully under ice in their
      coldest month between 30 and 36 K (observed at NP-7/8 about 33 K;
      prototype 33.0 K), their area-weighted warmest month at most
      +0.5 °C (prototype +0.1 °C, `main` +1.1 °C) and coldest month at
      most −28 °C (prototype −32.9 °C, observed −34 °C); on the 10,000
      cells of debug builds with the thresholds measured and stated in
      the test (`the_frozen_polar_ocean_swings_as_observed`).
- [ ] Energy conserved in every sub-step of both models within
      10⁻⁵ W/m², with the decoupling active and through freezing and
      melting; the decoupled matrix symmetric bit for bit.
- [ ] With the refitted `A` and `D` both models meet M4-02's and M4-05's
      calibration targets and the coupled state M4-17's; Earth periodic
      within 40 years in both models and the coupled loop; every planet of
      the bounds tests finite and the lists of planets that do not settle
      recorded (empty unless explained).
- [ ] Maps in `out/M4-28/` viewed and described against `main`'s; golden
      fingerprints recorded again (world-breaking, in `CHANGELOG.md`);
      timing recorded.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim energy_balance
cargo test --release -p kuniumi-sim sea_surface
cargo test --release -p kuniumi-sim coupling
```

Images in `out/M4-28/after/` from the scratch test, compared with
`out/M4-28/main/` and `out/M4-11/after/`.

## Result

Implemented as planned (R + I, `g` = 0.5, `A` and `D` of both models
fitted again: the energy balance 202.8 W/m² and 0.612 W m⁻² K⁻¹, the sea
surface 203.0 and 0.549, the prototype's values, which the implementation
meets as they were), with these deviations:

- **The balance step still holds the cells below `T_f`** (263.15 K, as in
  M4-11), not below the sea's new full-ice point `T_fz` as the approved
  plan said (a deviation of the periodic-state solver's numerics, which
  keeps M4-11's threshold and changes no periodic state; reported to the
  owner with the landing): holding those
  below `T_fz`, which comes to holding every sea that leaves open water,
  held the seas that dip below their freezing point for a few weeks and
  remember their start for years (M4-11's finding for a hold at `T_m`).
  Measured (release, the probe of this ticket): the 90-day year 47 → 25
  years, 24 h at 0.5 atm and 90° 41 → 37, 8 h at 0.1 bar and 45° 88 → 71,
  12 h at 0.3 bar and 60° 63 → 57, Earth's energy balance (40,000 cells)
  23 → 20; only 8 h at 0.1 bar and 60° settled with the hold at `T_fz` and
  does not at `T_f` (as before this ticket).
- **The step's operator keeps `B a + D L`**: the year's mean shares in it
  changed the years by at most 3 (Earth 20, the 12-hour planet 56, the
  90-day year 22) and are not used.
- **Bounds of other tickets' tests raised** (accepted by the owner as
  limits, "Limits accepted by the owner"; follow-up M4-29): 12 h at 0.3
  bar and 60° (M4-15) 57 years on 10,000
  cells against the bound of 40 (raised to 60; its own years without the
  step take 91 instead of 62; R alone 43, I alone 36 with the step); the
  thermal equator within 1.02° of the warmest latitude on 40,000 cells in
  June (M4-21; bound 1° raised to 1.1°; 0.87° on 10,000); Earth's periodic
  states from their states run to 10⁻⁷ K 9.14 × 10⁻⁴ K (energy balance)
  and 1.09 × 10⁻³ K (sea surface) on 40,000 cells, 1.19 × 10⁻³ and
  1.50 × 10⁻³ K on 10,000 (M4-11's bound 10⁻³ K raised to 2 × 10⁻³ K).
- **Recorded values of other tests changed** (deterministic, recorded
  again with scratch runs that stopped the loop after each year): corner
  80's loop now settles without relaxing (26 years; relaxed, from year 8,
  40), so the relaxed-loop tests of M4-20 take corner 83 (13,000 km,
  40 m/s², 8-hour days, a 90-day year, 2,500 W/m², no water, 10 bar), whose
  loop swings by 17.2 K after 100 years without the relaxation and,
  relaxed from year 4, settles in 45 (of the 18 relaxed corners at seed 3
  the others whose loop does not settle unrelaxed are 19, 25, 27, 89 and
  91); the
  hottest orbit (M4-26) now relaxes once, from year 11, and settles in 38
  years (18, unrelaxed); the CLI's warnings test takes corner 16 at seed 1
  (corner 89 settles now); the 8-hour, 60° planet's sea surface is still
  left out (its energy balance still does not settle on 10,000 cells).
- `a_substep_matches_the_jacobi_solver` (both models) compares with the
  Jacobi-preconditioned BiCGSTAB on the factored matrix, which the step
  does not use; `the_parameters` and the snow test take the new values.

Evidence:

- Criterion 1 (`the_frozen_polar_ocean_swings_as_observed`, release,
  40,000 cells, the coupled state): the frozen ocean poleward of 70° N
  (972 cells) swings by 33.01 K, its coldest month −32.90 °C, its warmest
  +0.11 °C; the land poleward of 70° N 34.85 K, the frozen ocean poleward
  of 70° S 25.59 K (`main`: 28.35 K, −27.28 °C, +1.07 °C, 29.59 K and
  22.28 K). On the 10,000 cells of debug builds 28.89 K, −28.43 °C,
  +0.46 °C (thresholds there 26 K, −26 °C, +1 °C).
- Criterion 2: `energy_is_conserved_in_every_substep` (10,000 cells, a
  year from the warm start: all 48 sub-steps decoupled, the budget closing
  to 2.19 × 10⁻⁷ W/m², at most 5 Newton iterations),
  `the_budget_closes_in_every_substep` (the sea surface of Earth's 10,000
  cells within 2.1 × 10⁻⁷ W/m², all 48 of its sub-steps
  decoupled; its other cases within 7.4 × 10⁻⁷),
  `a_cell_alone_freezes_and_melts_with_its_latent_heat` (the sea's ramp,
  within 10⁻⁶ K of the hand values, the budget 3.3 × 10⁻¹¹ W/m²),
  `a_substep_decouples_dark_snow_and_ice` (hand shares, 303 cells of 2,000
  below 0.75 and 1,568 at 1: the step's relative residual 4.5 × 10⁻¹¹ in
  the decoupled equation, 3.4 × 10⁻³ in the undecoupled one),
  `the_shares_take_each_cell_s_own_ramp_and_emission` (hand shares of a
  sea at 272.25 K and of land 2,000 m above the sea, added in review),
  `the_decoupled_operator_scales_the_diffusion_only` (the sea surface's
  operator with the shares less without them equals the Laplacian's, to
  2.9 × 10⁻¹⁶ of the largest entry; added in review), `factored_matrix_by_hand`
  and `a_factored_matrix_is_symmetric_on_a_grid` (symmetric bit for bit,
  rows summing to 0 within 10⁻¹²), `a_frozen_basin_conserves_its_enthalpy`
  (a year of advection under ice: a relative drift of 1.1 × 10⁻¹²).
- Criterion 3: `earth_zonal_means_match_north_and_coakley` and the energy
  balance alone 288.014 K, `P₂` −28.003 K, every band within 3.66 K; the
  coupled state (`earth_is_calibrated_with_its_coupled_climate`) 287.983 K,
  −27.995 K, 4.09 K, 1.0825 m/yr of precipitation, 24.96 kg/m² of vapour;
  the sea surface with the winds of the energy balance alone 287.899 K,
  −28.374 K, 4.14 K. Earth periodic in 20 years (energy balance, 40,000
  cells), 21 (sea surface), 22 (coupled, never relaxed). The bounds tests
  pass (every planet finite, no warning); a scratch tool ran Earth and the
  128 corners at seeds 1 to 3 (1,000 cells): at seed 3 all settle (18
  relaxed, 1,521 coupled years summed), at seed 1 all but corner 16's
  coupled loop (1.3 × 10⁻³ K after 100 years), at seed 2 all.
- Criterion 4: maps in `out/M4-28/after/` (and `main_vs_after_*.png`,
  `main` left, after right), viewed: the seasonal range brighter over the
  northern polar ocean (about 33 K at the centre against 28) and over the
  southern frozen ocean, smooth, the tropics unchanged; January colder over
  the polar ocean and the land around it; in September a patch of ice
  about 10° across near the pole (none on `main`); in March the sea's ice
  edges sharp (the 1.8 K ramp); no artefact at the edges of the decoupled
  regions. Golden values recorded again (world-breaking): the energy
  balance, the circulation (smoothed and not), the currents, the sea
  surface, the moisture, the relaxed loop, the hottest orbit, the Climate
  stage's 30 fields and the CLI world's 30 climate fields (the other 16
  unchanged). Timing of the Climate stage (release, Earth, seed 1, this
  machine, a scratch test calling `stages::climate::climate` alone, one
  run at a time): 10,000 cells 55.2 → 79.0 s, 40,000 cells 242.4 →
  326.3 s, 160,000 cells 1,124.1 s (M4-11's measurement of the same code)
  → 1,784.9 s: 1.35 to 1.59 times (the plan expected about 1.5); 650,000
  cells, not measured, about 2.3 to 3 hours by the same factor.
- Criterion 5: `mise run ci` passes (fmt, clippy, doc, web-check, the
  tests in debug and release, MSRV, cargo-deny; 60.3 minutes on the code
  as landed), with the bounds the owner accepted.

Review: 1 round (approved). Minor findings, fixed before landing: the
ticket's September ice figures, measured by the prototype with land's
10 K ramp (corrected above: 31 % of the cap under ice with the sea's
ramp); stale evidence numbers of two tests; three doc passages of the old
ramp (the albedo, `Piece`, `SEA_ICE_LATENT_HEAT_J_M2`); no check that the
enthalpy stays convex (`EnergyBalance::new` now asserts `C_ice ≤
C_ocean`, `new_needs_a_convex_enthalpy`); no independent test of the sea
surface's decoupled operator and of the shares of ocean and elevated land
cells (`the_decoupled_operator_scales_the_diffusion_only`,
`the_shares_take_each_cell_s_own_ramp_and_emission`); the two freezing
points not checked to agree (`SeaSurfaceModel::new` now asserts it,
`the_model_needs_the_energy_balance_s_freezing_point`); the hold below
`T_f`, a deviation from the plan, recorded above. Nits fixed: the coupled
loop's years in a comment, the sea surface's budget test counting its
decoupled sub-steps, the header's `Crates:` line.

Follow-ups: none new (M4-29 takes up the balance step under ice and the
cost, which this ticket makes longer; an ice thickness remains out of
scope).

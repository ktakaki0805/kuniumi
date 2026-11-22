# M4-11 Sea ice in the energy balance

- Status: done
- Milestone: M4
- Depends on: M4-05
- Crates: kuniumi-sim (stages/climate: energy_balance, sea_surface, coupling; the bounds tests of lib.rs), kuniumi-cli (tests: golden values, the warnings test)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ; 気候モデル / 較正：地球を正解として使う
- Decisions: D-08, D-12, D-22

## Goal

A frozen ocean insulates its mixed layer, so polar oceans get a seasonal
range much closer to that of the real Arctic instead of that of open water.

## Scope

In:
- In M4-02 sea ice only raises the albedo: the cell keeps the heat capacity
  of a 75 m mixed layer, so a frozen ocean swings by a few kelvin a year
  (the Arctic swings by about 30 K).
- A smaller effective heat capacity under sea ice, as North, Mengel &
  Short (1983) introduced it and Williams & Kasting (1997) extended it,
  written as an enthalpy of the cell's temperature so that energy is
  conserved through freezing and melting (below, "The model").
- The water under the ice at the freezing point for the currents and the
  coastal upwelling of M4-05.
- Earth's `A` and `D` refitted for both models (the energy balance alone and
  with currents), as in M4-05 and M4-10; the golden values, the bounds tests
  and the measured numbers of the modules again (world-breaking).

Out:
- Sea-ice motion.
- An ice thickness as a prognostic variable (the thermodynamic sea ice of
  Semtner 1976 and Wagner & Eisenman 2015; "Options measured", below).
- The winter inversion and a diffusion that weakens over the polar cap,
  which limit the seasonal range of every high-latitude cell of the model,
  land included (follow-up M4-28).
- A field of the sea-ice cover: it is the ice fraction of the monthly
  surface temperatures, which M5-05 can take from the temperature fields.

## Implementation notes

The ticket was `draft`. A scratch test module inside `stages/climate` (not
committed; release, this machine; kept as a patch in the git-ignored
`out/M4-11/prototype/`) measured the Climate stage's coupled state and
variants of the energy balance on the Earth-parameter world of seed 1 on
40,000 cells (the world of the calibrations of M4-02, M4-05 and M4-10).

### Diagnosis

The seasonal range (warmest less coldest monthly-mean surface temperature)
of ocean cells fully under ice in their coldest month (at most
`T_f` = 263.15 K), area-weighted, against land at the same latitudes:

| Band | Ocean, coupled state | Land, coupled state | Ocean, energy balance alone |
| --- | --- | --- | --- |
| 70–80° N | 4.55 K (671 cells) | 9.43 K | 4.69 K |
| 80–90° N | 4.36 K (276 cells) | 7.08 K | 4.25 K |
| 70–80° S | 3.91 K (132 cells) | — | 3.89 K |
| 80–90° S | 3.60 K (296 cells) | — | 3.43 K |

(In this world the south pole is ocean.) The coldest months of the frozen
ocean are 257–265 K and the warmest 261–269 K: the 75 m mixed layer
(`C/B` = 4.8 years) barely feels the seasons. The land of the same
latitudes swings by only 7–9 K too, because the diffusion (the diffusion
length `√(D/B)` is about 3,000 km on Earth, larger than the polar cap
within 70°) ties its small heat capacity to the ocean around it.

### Options measured

The energy balance without currents (M4-02's `A` and `D`, not refitted),
the ocean below `T_m` with a smaller heat capacity:

| Variant | 70–80° N ocean | 80–90° N ocean | 70–80° N land | 80–90° S ocean | Years | Global mean, `P₂` |
| --- | --- | --- | --- | --- | --- | --- |
| M4-02 | 4.69 K | 4.25 K | 8.89 K | 3.43 K | 7 | 288.04 K, −27.97 K |
| `C` switched at the start of each sub-step, `C_ice` in the ramp, `C_air` below `T_f` | 20.06 K | 23.28 K | 22.91 K | 17.18 K | 100, unsettled (3 × 10⁻² K) | 289.87 K, −25.24 K |
| the same, `C_air` in the ramp too | 21.52 K | 24.72 K | 24.51 K | 19.23 K | 100, unsettled (0.11 K) | 290.37 K, −24.51 K |
| the first, and a conduction of 1 W m⁻² K⁻¹ to `T_fz` under full ice (2 m of ice) | 18.83 K | 21.79 K | 22.05 K | 16.44 K | 100, unsettled (3 × 10⁻² K) | 289.99 K, −25.05 K |
| enthalpy, Newton's method (below, "The model") | 22.50 K | 25.54 K | 25.12 K | 20.83 K | 19 | 289.07 K, −26.36 K |

- A smaller heat capacity under the ice multiplies the frozen ocean's range
  by four to five, and the land of the polar cap swings with it (23–25 K
  instead of 7–9 K): the cap as a whole now has a small heat capacity, so
  the diffusion no longer ties it to a slow ocean. The seasonal range of
  the frozen ocean then is that of land at the same latitude.
- Switched at the start of each sub-step the heat capacity is a
  discontinuous function of the temperature, and so is the year: no
  variant settled within 100 years (cells at the edges of the ramp flip
  between capacities). The enthalpy, a continuous function, with each
  sub-step solved exactly (below), settles in 19 years (M4-02: 7), its
  global budget closing to 2.3 × 10⁻⁷ W/m² in every sub-step; on this
  world it takes 106 s instead of about 10 s (5.6 s a model year against
  1.4 s, and more years; below, "Cost").
- The conduction through ice of a fixed thickness (`k/h` with
  `k` = 2 W m⁻¹ K⁻¹, `h` = 2 m) lowers the range by about 1.5 K; with a
  fixed thickness it creates heat (the ice does not grow from the heat it
  conducts), so it is not part of the plan.
- Thermodynamic sea ice (Wagner & Eisenman 2015, "WE15": an enthalpy
  `E = −L_f h` under ice, the ice's surface temperature from the balance of
  the conduction `k (T_m − T)/h`, surface melt at `T_m`, the ocean's heat
  `F_b` into the ice's base) would make the ice thickness a second state
  variable of every ocean cell: the periodic-state driver, the warm start,
  the balance step, its damping and the coupled loop carry one temperature
  per cell (M4-15, M4-17, M4-20, M4-24), multi-year ice thickens over years
  (an e-folding time of about 3 years at 3 m), and on a planet frozen
  over it thickens without bound unless a heat flux `F_b` from below is
  added, which WE15 take as an outside source (4 W/m²; "this makes the
  global ocean a heat source"). Its seasonal range is diffusion-limited as
  well: WE15's own zonal model (`D` = 0.6 W m⁻² K⁻¹, as here) has the pole
  at about −13 °C at their winter time and −3 °C at their summer time
  (their Fig. 2d), about 20 K over the year (Fig. 2b), against the
  observed 30 K. Estimated at 2,000–2,500 lines with its documentation
  and tests; not chosen.
- Observed: over the central Arctic Ocean the monthly-mean surface air
  temperature falls to about −30 to −35 °C in winter and stays near 0 °C
  in summer, over melting ice, a range of about 30–35 K (the drifting
  stations of the North Pole series; M. C. Serreze & R. G. Barry 2014, *The
  Arctic Climate System*, 2nd ed., Cambridge University Press; I. G.
  Rigor, R. L. Colony & S. Martin 2000, "Variations in surface air
  temperature observations in the Arctic, 1979–97", J. Climate 13,
  896–914). To be confirmed in the sources before the numbers are written
  into the module and the test (the design document's note on references
  without links).

### The model (design: 気温)

The heat stored by an ocean cell is an enthalpy `H(T)` (J/m²) of its
sea-level temperature (equal to its surface temperature, as an ocean cell
has no height above the sea), continuous and piecewise linear, with the
heat capacity `C(T) = dH/dT`:

```text
C(T) = C_ocean   T ≥ T_m            (open water: the air and a 75 m mixed layer; M4-02)
       C_ice     T_f ≤ T < T_m      (the ramp, where ice spreads over the fraction f of the cell)
       C_air     T < T_f            (full ice: the column of air over insulating ice)
H(T) = C_ocean (T − T_m)                          T ≥ T_m
       −C_ice (T_m − T)                            T_f ≤ T < T_m
       −C_ice (T_m − T_f) − C_air (T_f − T)        T < T_f
```

with `T_m` = 273.15 K and `T_f` = 263.15 K, the ends of the ramp of the
ice's albedo (M4-02), so that the cover of the albedo and the cover of the
capacity are one. Land keeps `C_air` (M4-02).

- `C_ice`: D. M. Williams & J. F. Kasting (1997, "Habitable planets with
  high obliquities", Icarus 129, 254–267, Appendix D; WK97) report that
  "North et al. (1983) chose `C_o = 60 C_l` and `C_i = 9.2 C_l`, where the
  value of `C_o` corresponds to a wind-mixed ocean layer 75 m deep, and
  the value of `C_i` was introduced and adjusted to raise the amplitudes
  of seasonal cycles in the high latitudes", with "the effective heat
  capacity of the atmosphere over land, `C_l`, used by North et al.
  (1983), 5.25 × 10⁶ J m⁻² K⁻¹" (G. R. North, J. G. Mengel & D. A. Short
  1983, "Simple energy balance model resolving the seasons and the
  continents: application to the astronomical theory of the ice ages",
  J. Geophys. Res. 88, 6576–6586; NMS83, not seen in the original). WK97
  keep `9.2 C_l` for "thin transient sea-ice (263 K < T < 273 K)" and take
  `2.0 C_l` "over the ice cap" (T < 263 K). NMS83's `C_o` = 3.15 × 10⁸ is this model's `C_ocean`
  (3.171 × 10⁸, M4-02); their `C_l` is half this model's column of air
  (`C_air` = 1.037 × 10⁷, M4-02), and WK97's `2.0 C_l` over the ice cap
  (1.05 × 10⁷) is the column of air itself. So `C_air` below `T_f`, and in
  the ramp `C_ice = C_air + L_ice / (T_m − T_f)`, the column of air and the
  latent heat `L_ice` of the ice that spreads over the cell, spread over
  the ramp's 10 K: `L_ice` = 3.79 × 10⁸ J/m² gives Earth NMS83's
  `9.2 C_l` = 4.83 × 10⁷ J m⁻² K⁻¹ — the latent heat of 1.24 m of sea ice
  (`ρ_i L_f` = 917 × 3.34 × 10⁵ J/m³), of the order of the first-year ice
  of the Arctic. For another planet `C_air` follows its pressure and
  gravity (M4-02) and `L_ice` stays (it is the ocean's, not the air's), so
  the ramp's capacity is never below the air's.
- **Energy.** Each sub-step stores `a (H(T') − H(T)) / Δt`; the heat that
  crosses `T_m` or `T_f` within a sub-step is accounted at the capacity of
  each piece, so heating a cell from one temperature to another takes the
  same heat whatever the path: the latent heat of the ramp is released on
  freezing and taken back on melting. The global budget of every
  sub-step closes as in M4-02, `storage = absorbed − emitted`.
- **Advection and upwelling (M4-05).** The water carried by the currents
  and brought up by coastal upwelling is the mixed layer's, at
  `θ(T) = max(T, T_fz)` (`T_fz` = 271.35 K, M4-05): a cell colder than
  `T_fz` holds water at its freezing point under its ice. So the
  advective flux of an edge is `ρ_w c_w Q_e θ(T_up)` (still the same from
  both sides, bit for bit: conservative), and the upwelling takes
  `u_i (θ(T_i) − T_fz)`, nothing under ice (no longer a warming of seas
  below `T_fz`, M4-05's note). The heat that the currents bring into a
  frozen cell, `Σ_in ρ_w c_w |Q_e| (θ_up − T_fz)`, melts its ice (raises
  its enthalpy).
- The albedo, the warm start (an annual-mean steady state, which no heat
  capacity enters) and the lapse rate are unchanged.

### Time stepping

Backward Euler in the enthalpy: each sub-step solves

```text
a_i (H_i(T'_i) − H_i(T_i))/Δt + a_i B T'_i + D (L T')_i [+ advection and upwelling of θ(T')]
    = a_i (Q_i (1 − α_i) − A + B T₀) [+ the return of M4-05]
```

by Newton's method on the pieces of `H`: from `T* = T`, each iteration
takes for every ocean cell the slope `c_i = H'(T*_i)` of the piece that
holds `T*_i` (and the masks of `θ` at `T*` in the sea surface) and solves

```text
a_i (c_i/Δt + B) T'_i + D (L T')_i [+ …] = a_i (Q_i (1 − α_i) − A + B T₀ + (c_i T*_i − H_i(T*_i) + H_i(T_i))/Δt) [+ …]
```

the linear system of M4-02 or M4-05 with `C_i` replaced by `c_i` and a
right-hand side that makes it the linearisation of the enthalpy at `T*`.
It stops when no cell has changed its piece: then `T'` solves the step
exactly (L. Brugnano & V. Casulli 2008, "Iterative solution of piecewise
linear systems", SIAM J. Sci. Comput. 30, 463–472, Lemma 3). For a system
`q(x) + T x = b` with `T` a Stieltjes matrix (`a B + D L`) and `q` a
non-decreasing convex piecewise linear diagonal function (here `H`, whose
slopes rise with the temperature: `C_air < C_ice < C_ocean`) the iterates
fall monotonically from the second on and the iteration terminates in a
finite number of steps (their Theorem 2, for `max{0, x}`; `H` is a sum of
such terms with non-negative weights), "in practice … in just a few
iterations". A sub-step whose cells all stay within their pieces is solved
by its first solve, the matrix of M4-02 itself where no cell is under ice
(bit for bit). The sea surface's matrix is not symmetric and its `θ`
masks act off the diagonal, outside the theorem: the same iteration, at
most `ENTHALPY_ITERATIONS` (50) solves; the storage is accounted as
`a (H(T') − H(T))/Δt` in both models, so a step whose iteration did not
settle (counted in the budget's `iterations`, reported like the solves)
shows in its budget. The energy balance alone keeps its conjugate
gradient with the multigrid of M4-09 (only the diagonal changes,
`SparseMatrix::with_diagonal`), the sea surface its BiCGSTAB; their
hierarchies are those of the open ocean's matrix (built once), whose
finest level smooths each iteration's own matrix (`multigrid::bicgstab`
and `conjugate_gradient` take the matrix apart from the hierarchy). The
return of M4-05 by Sherman–Morrison needs `z = A⁻¹ s` of the iteration's
matrix: computed again only where the matrix differs from the month's
open-ocean matrix. Prototype (energy balance alone, 40,000 cells):
4.49 solves per sub-step on average and 12.2 conjugate-gradient
iterations per solve; a chord (Picard) iteration instead took 15.1 solves
per sub-step to a change of 10⁻⁷ K and did not always settle within 30.

### The periodic state

The driver, the warm start, the damping and the coupled loop are
unchanged (one temperature per cell). The balance step's drift becomes the
year's energy, `a_i φ(z_i) (H_i(y_i) − H_i(x_i)) / P` instead of
`a_i C_i φ(z_i) (y_i − x_i) / P`, with `z_i = B Σ_s Δt / c_is` over the
year's sub-steps (the chord capacity of each, from the starts the months
record, M4-24): a cell alone with a capacity that changes over the year
keeps `exp(−∫ B/C dt)` of an error of its start (M4-15's argument). For an
ocean cell that stays open the year round both are M4-15's exactly.
Prototype: Earth periodic in 15 years with the year's energy as the drift,
19 with the drift of M4-15 (the same state within the tolerance; M4-02:
7).

### Cost

The prototype (energy balance alone, 40,000 cells, release): 85.9 s for
Earth's 15 years, 5.7 s a model year against M4-02's 1.4 s (4.5 solves a
sub-step instead of 1, and a matrix built for each), about 8.6 times the
periodic state of M4-02 on this world. The implementation changes only the
diagonal of the existing matrix (`with_diagonal`) and starts each
sub-step's Newton iteration from the pieces of the end of the sub-step
before (a sub-step in the same pieces then needs one solve); the time of
the Climate stage is measured at 10,000, 40,000 and 160,000 cells and
estimated at 650,000 (about 20 minutes now, ticket M4-17): expected 2 to 4
times longer, to be reported before landing.

The sea surface's sub-steps (M4-05) take the same iteration with the
masks of `θ` and, where any cell is under ice, a second solve for the
return's `z` in each iteration.

### Calibration (provisional, until M4-08)

As in M4-05 and M4-10: `A` and `D⊕` of the energy balance alone and of the
model with currents (on its coupled state, the Climate stage's) refitted
on the same world to the same targets (`P₂` −28.0 ± 0.5 K, mean surface
288.0 ± 0.3 K, every 10° band within 5 K of North & Coakley's fit), by
Newton steps with differences, rounded to 0.1 W/m² and 0.001 W m⁻² K⁻¹.
Before the refit the prototype is 289.07 K and −26.36 K (the frozen caps
warmer in summer by more than they are colder in winter, and less ice); M4-06's precipitation
(1.0 ± 0.1 m/yr) and M4-17's coupled targets checked again with `U_g`
kept.

### Parameters

| Parameter | Value | Source |
| --- | --- | --- |
| `L_ice`, the latent heat of the ramp | 3.79 × 10⁸ J/m² (1.24 m of ice) | NMS83's `C_i = 9.2 C_l` on Earth (above) |
| `C_air` under full ice | the land's, `p c_p / g` | WK97's `2.0 C_l`; M4-02 |
| `T_m`, `T_f` | 273.15 K, 263.15 K | M4-02's ramp |
| `T_fz`, the water under the ice | 271.35 K | M4-05 |
| `ENTHALPY_ITERATIONS` | 50 | numerical (the iteration stops when no cell changes its piece) |
| `A`, `D⊕` (both models) | refitted | above |

`L_ice` needs the owner's approval (not given by the
design).

### API

`energy_balance.rs`:

```rust
impl EnergyBalanceParams {
    /// `L_ice` (J/m²): 3.79 × 10⁸.
    pub const SEA_ICE_LATENT_HEAT_J_M2: f64;
    pub sea_ice_latent_heat_j_m2: f64,           // new field
    /// The enthalpy (J/m², 0 at `T_m`) and the heat capacity of an ocean
    /// cell at the temperature `T` (K).
    pub fn ocean_enthalpy_j_m2(&self, temperature_k: f64) -> f64;
    pub fn ocean_heat_capacity_at_j_m2_k(&self, temperature_k: f64) -> f64;
}
impl EnergyBalance {
    /// The heat stored per unit area (J/m²) of each cell at `sea_level_k`:
    /// `H(T)` of the ocean, `C_air T` of land.
    pub fn enthalpy_j_m2(&self, sea_level_k: &[f64]) -> Vec<f64>;
}
/// The most Newton iterations of a sub-step: 50.
pub const ENTHALPY_ITERATIONS: u32 = 50;
```

`Budget` and `SeaSurfaceBudget` gain `iterations: u32` (the Newton
iterations of the step) and `settled: bool` (no cell changed its piece
at the last); `heat_capacity_j_m2_k` stays the open-water and
land capacities. `sea_surface.rs`: the step with the masks of `θ`;
`advective_heat_flux_w` with `θ(T_up)`. Everything sequential in index
order; no transcendental function besides the existing `det::exp` of
`memory`; no randomness.

### Tests

Reference values are hand calculations in the test comments and the
closed form of a cell alone (below).

- `the_enthalpy_is_continuous_and_rises` (each kink matches from both
  sides; `H(T_m) − H(T_f) = C_ice × 10 K` with `C_ice` = 4.83 × 10⁷ on
  Earth; slopes `C_ocean`, `C_ice`, `C_air`).
- `a_cell_alone_freezes_and_melts_with_its_latent_heat`: one ocean cell
  without diffusion under a constant forcing from 280 K: the time it takes
  to cross the ramp, by hand `H` over the net flux; the sub-steps' storage
  equals `ΔH / Δt` exactly.
- `energy_is_conserved_in_every_substep` and
  `the_budget_closes_in_every_substep` (both models, a year from the warm
  start through freezing and melting): `|storage − (absorbed − emitted)|`
  within 10⁻⁵ W/m² (criterion 2); the advection of `θ` still conservative
  in the closed basin of M4-05 with a frozen corner.
- `a_frozen_cell_takes_no_upwelling` and
  `currents_melt_the_ice_they_flow_under` (hand values of the flux into a
  frozen cell).
- `without_ice_it_is_m4_02` / `_m4_05`: a planet whose ocean never cools
  below `T_m` gives M4-02's and M4-05's states bit for bit (the same
  matrix, one solve a sub-step).
- `frozen_polar_oceans_swing_like_land` (criterion 1): the coupled state of
  the 40,000-cell Earth (release; 10,000 in debug with the threshold
  stated there): the area-weighted seasonal range of the ocean cells
  poleward of 70° N under full ice in their coldest month at least
  18 K, of those poleward of 70° S at least 14 K, and at least 80 % of the
  range of the land poleward of 70° N (prototype, energy balance alone
  before the refit: 22.5–25.5 K north, 17.8–20.8 K south, land 25.1–26.5
  K); the observed range recorded in the test comment.
- `earth_stays_calibrated` (both models) and the convergence tests of
  M4-02, M4-05, M4-15, M4-17 with their thresholds; the bounds tests
  (`UNSETTLED_*` lists) measured again by a scratch tool.
- The golden fingerprints of the energy balance, the sea surface, the
  coupling and the Climate stage recorded again after the tests above and
  the images (world-breaking).

### Images and timing

A scratch tool renders into `out/M4-11/` (Earth, seed 1, 40,000 cells):
the seasonal range before and after, January and July surface
temperature, the ice cover `f` of March and September, the polar
stereographic views where the renderer allows. Timing of the Climate
stage at 10,000, 40,000 and 160,000 cells, before and after.

### Size

About 1,200–1,500 lines: the model and the step about 300 with the
documentation, the sea surface's masks about 150, the tests about 500, the
golden values, measured numbers and documents the rest. Over the
guideline of 800; proposed as one ticket because the two models share the
step, and the calibration and the criterion need both.

### Risks

- Every planet whose ocean freezes changes: the slow planets of M4-15
  (cells near the ice edge, bistable), the snowball-edge planets and the
  135 planets of the bounds tests, whose lists of planets that do not
  settle are empty now. A planet that stops settling is reported and
  either fixed within this ticket or, with the owner's agreement,
  listed with its cause and a follow-up.
- The cost (above, "Cost").

### Limitations (documented in the modules)

- The seasonal range of the polar cap is limited by the diffusion of a
  single layer: winter months of the frozen ocean about 10–15 K warmer
  than observed (no winter inversion), the summer above `T_m` by a few
  kelvin (no surface melt that pins it at the melting point); follow-up
  M4-28.
- No ice thickness: `L_ice` is fixed, multi-year ice is not thicker, the
  ocean's heat does not thin the ice from below by a thickness, and the
  ice does not move.
- `C_ice` is NMS83's tuning, read as a latent heat.

### Design document

`気候モデル / 構成要素`, row 気温: the frozen ocean takes the small heat
capacity of the air over the ice and the latent heat of the ice over the
albedo's ramp (NMS83, WK97), in enthalpy form; `気候モデル / 較正` gains the
refit of `A` and `D`.

## Acceptance criteria

- [ ] Earth (the Earth-parameter world of seed 1, the Climate stage's
      coupled state, 40,000 cells in release): the area-weighted seasonal
      range of the ocean cells poleward of 70° N fully under ice in their
      coldest month at least 18 K (from 4.5 K) and at least 80 % of the
      land's poleward of 70° N, poleward of 70° S at least 14 K (from
      3.7 K); 10,000 cells in debug with the thresholds stated in the test;
      documented against the observed range
      of about 30–35 K over the central Arctic Ocean
      (`frozen_polar_oceans_swing_like_land`).
- [ ] Energy, the latent heat of the ramp included, conserved in every
      sub-step of both models within 10⁻⁵ W/m², through freezing and
      melting; the advection still conservative
      (`energy_is_conserved_in_every_substep`,
      `the_budget_closes_in_every_substep`,
      `a_cell_alone_freezes_and_melts_with_its_latent_heat`).
- [ ] With the refitted `A` and `D` both models meet M4-02's and M4-05's
      calibration targets; Earth periodic within 40 years in both models
      and the coupled loop; every planet of the bounds tests finite, and
      the lists of planets that do not settle recorded (empty unless
      explained).
- [ ] Maps in `out/M4-11/` viewed and described; golden fingerprints
      recorded again (world-breaking, in `CHANGELOG.md`); timing recorded.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim energy_balance
cargo test --release -p kuniumi-sim sea_surface
cargo test --release -p kuniumi-sim coupling
```

Images in `out/M4-11/` from the scratch tool.

## Result

Implemented as planned in the model (the NMS83/WK97 enthalpy of an ocean
cell, `L_ice` = 3.79 × 10⁸ J/m², `C_ice` = 4.83 × 10⁷ J m⁻² K⁻¹ on Earth;
Newton's method on its pieces in every sub-step of both models; the water
under the ice at 271.35 K for the currents and the upwelling; `A` and `D`
fitted again for both models), with these deviations:

- **The balance step holds the cells that freeze over.** The planned drift
  weighed by the year's energy left corners 16–19 and 48–51 of the bounds
  tests unsettled: the step threw their polar seas between open water and
  full ice from one year to the next (5 to 99 K a year), the seasonal cycle
  that it keeps being itself a function of the temperature under ice.
  The step now keeps M4-15's drift and holds at zero the ocean cells whose
  year (its end or any sub-step's start) reaches full ice, below `T_f`
  (`held_by_ice`, `without_held`: their rows and columns dropped, their
  diagonal kept), so they approach their periodic state by their own years.
  Holding from `T_m` instead made corner 49 take 116 years; a clamped or
  energy-extrapolated step of the held cells, Aitken's extrapolation, a
  hold kept once set and other thresholds did no better (follow-up M4-29).
- **The solves under ice** build their matrix's own coarse levels on the
  aggregates of the open-ocean hierarchy (`Multigrid::with_prolongators_of`)
  rather than smoothing with the iteration's matrix on the open ocean's
  levels, and keep them (and in the sea surface the return's `z`, from the
  last one) across a month's sub-steps while the pieces stay the same; each
  sub-step but a month's first starts from the pieces that
  `T + (T − T_before)` predicts.
- **Criteria accepted as limits by the owner** (the owner's decision after
  the implementation): Earth's periodic states within 10⁻³ K of their
  states run to 10⁻⁷ K (3 × 10⁻⁴ K in M4-15; measured 6.17 × 10⁻⁴ K for the
  energy balance and 6.80 × 10⁻⁴ K for the sea surface on 40,000 cells,
  5.16 × 10⁻⁴ K and 7.23 × 10⁻⁴ K on 10,000) and the coupled state within
  1.5 × 10⁻³ K of its fixed point (10⁻³ K in M4-17; 1.18 × 10⁻³ K, and
  5.63 × 10⁻⁴ K on 10,000); the slow planets' bounds raised to the years
  measured (10,000 cells: 8 h, 0.1 bar, 45° 80 years and 90° 50, 24 h at
  1,370 and 1,375 W/m² 48 and 56; corner 16 44; 12 h, 0.3 bar, 60° 50 on
  the 2,000 cells of debug builds); 8 h, 0.1 bar, 60° on 10,000 cells
  recorded as not settling within 100 years (8.6 K; its own years take
  309), its sea surface left out of `slow_sea_surfaces_…`; M4-05's west
  coasts measured on the water temperature `max(T, T_fz)`, and their
  45–65° N bound on 40,000 cells lowered from 1 K to 0.5 K (measured
  +0.53 K, +0.78 K on the cell temperature, +1.83 K before; the western
  sides' water no longer cools below its freezing point, and the frozen
  seas' summers are warmer; 10,000 cells +1.95 K against 1 K; the gap
  added to M4-12); the Climate stage about 6 times longer (expected 2 to
  4). Follow-up M4-29 takes up the balance step under ice and the cost.
- The relaxed loop of M4-20 is now corner 80's (corner 72 settles without
  relaxing, in 8 years), and the CLI's warnings test takes corner 89 at
  seed 1 (corner 64 settles).
- Tests as planned, with these names: `the_enthalpy_is_continuous_and_rises`
  is `the_ocean_enthalpy_is_continuous_and_convex`, `without_ice_it_is_m4_02`
  is `a_planet_without_sea_ice_is_solved_as_before`; `without_ice_it_is_m4_05`
  and `currents_melt_the_ice_they_flow_under` were added in review round 1
  (the latter with hand values of a loop of three cells through a frozen
  one); added besides: `without_held_takes_the_held_cells_out`,
  `the_step_holds_the_cells_whose_year_freezes`,
  `a_frozen_basin_conserves_its_enthalpy`,
  `new_needs_a_non_negative_latent_heat`, and the budget of every sub-step
  of the months' own path (predicted pieces, kept systems) in the by-hand
  replays of `the_step_takes_its_sunlight_at_the_sub_steps_mean_temperatures`
  and `the_months_record_the_starts_of_their_sub_steps`.

Evidence:

- Criterion 1 (`frozen_polar_oceans_swing_like_land`): on 40,000 cells
  the frozen ocean poleward of 70° N swings by 28.35 K (972 cells), 96 %
  of the land's 29.59 K (237 cells), and poleward of 70° S by 22.28 K
  (1,205 cells); before 4.50, 9.18 and 3.70 K (a scratch tool on `main`).
  On 10,000 cells 24.83, 25.95 and 18.97 K. Observed over the central
  Arctic Ocean about 30–35 K: the gap, and the polar seas free of ice in
  their summers (the north in September, the south in March: no sea ice
  survives the summer), are left to M4-28.
- Criterion 2: in a year from the warm start on Earth's 10,000 cells the
  budgets close in every sub-step to 1.45 × 10⁻⁷ W/m² (energy balance, at
  most 5 Newton iterations) and 2.3 × 10⁻⁷ W/m² (sea surface, at most 4)
  (`energy_is_conserved_in_every_substep`,
  `the_budget_closes_in_every_substep`); a cell alone freezes and melts
  within 10⁻⁶ K of the hand values, its budget to 1.4 × 10⁻¹¹ W/m²
  (`a_cell_alone_freezes_and_melts_with_its_latent_heat`); a frozen basin
  under advection keeps its enthalpy over a year to a relative drift of
  2.1 × 10⁻¹² (bound 10⁻¹⁰) and carries `ρ c q T_fz` out of a frozen
  cell, bit for bit (`a_frozen_basin_conserves_its_enthalpy`).
- Criterion 3: the energy balance alone with `A` = 204.0 W/m² and
  `D⊕` = 0.543 W m⁻² K⁻¹: 288.006 K, `P₂` −28.011 K, every band within
  3.12 K; the coupled state with 204.1 and 0.486: 287.971 K, −28.031 K,
  3.59 K, 1.09 m/yr of precipitation and 25.0 kg/m² of vapour. Earth
  periodic in 16 years (energy balance, 40,000 cells; 15 on 10,000),
  17 (sea surface) and 17 (coupled; 16 on 10,000), never relaxed. The
  bounds tests (seed 3): every planet finite and settled, the lists empty
  and their comments updated; 17 corners relaxed.
- Criterion 4: the maps of `out/M4-11/before` and `out/M4-11/after`
  (seasonal range, sea ice in March and September, January and July
  surface temperatures, each also over each pole) viewed: the seasonal
  range is now brightest over both polar oceans (before: over the
  continents, the polar ocean dark); in March the northern ice reaches
  about 60° N, in September the northern ocean is free of ice (perennial
  ice before) and the southern ice full; the northern winter cap colder.
  Golden values recorded again (world-breaking, `CHANGELOG.md`). Timing
  of the Climate stage (release, Earth, seed 1): 10,000 cells 8.6 → 54.4 s,
  40,000 cells 40.1 → 237.2 s, 160,000 cells 214.7 → 1,124.1 s (5.2 to 6.3
  times; 650,000 cells, not measured, about 1.5 to 2 hours instead of
  19.7 minutes by the same factor).
- Criterion 5: `mise run ci` passes.

Review: 2 rounds.

- Round 1 (changes requested): one major finding, that no test checked
  that the sub-step itself carries the water under ice at `T_fz` (a mutant
  without the masks passed every test but the golden values); fixed by
  `currents_melt_the_ice_they_flow_under` (hand values of a loop of three
  cells through a frozen one, which fails on that mutant) and
  `without_ice_it_is_m4_05`. Minor findings, all fixed: the sea surface's
  budget and temperature docs, the cost figures of the design document and
  the energy balance, the coupled calibration comment, the ticket's header
  lines and planned tests. Nits, fixed: the budget of every sub-step on
  the months' own path, an assert on `L_ice`.
- Round 2 (approved): minor findings fixed before landing: the README's
  timing, the sea surface's periodic-state figures and the energy balance's
  list of limits, the southern summer free of ice (in M4-28 too).

Follow-up tickets: M4-28 (extended), M4-29 (new), M4-12 (extended).

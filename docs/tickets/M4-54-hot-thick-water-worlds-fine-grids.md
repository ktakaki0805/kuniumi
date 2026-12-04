# M4-54 The hot 10-bar water worlds on finer grids: fronts and several periodic states

- Status: done
- Milestone: M4
- Depends on: M4-53
- Crates: kuniumi-sim (stages/climate: sea_surface and its new mixing and two_layer (the lateral mixing), test_worlds, the documentation of coupling, circulation and the stage, and their tests; lib.rs: the bounds tests' list of unsettled sea surfaces and its documentation), kuniumi-cli (tests: the golden world's climate fields and the warnings test's documentation)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08, D-22

## Goal

The coupled loops of the Climate stage settle on the hot water worlds of
10 bar, 8-hour days and a 90-day orbit (corners 112–114 of the bounds
tests) on 10,000 cells and more, as their neighbours do.

## Scope

Found by M4-46 (its "The refinement", the owner's decision of 2026-12-02
sends them here): on `main` at 7289423 the stage's coupled loop settles 27
of the 33 loops of the 11 hot water worlds of the bounds tests on 10,000
cells at seeds 1 to 3; six do not after 100 years, each relaxed and
accelerated from year 4 or 5, every value finite: corner 112 at seeds 1
and 2 (0.54 K and 3.6 × 10⁻³ K in the last year), corner 113 at seed 2
(2.3 K), corner 114 at seeds 1 to 3 (1.25, 0.86 and 0.39 K); on 40,000
cells at seed 1 corners 112, 113 and 114 (4.8, 0.012 and 0.36 K).

- **Corners 112 and 114** (1,500 km): sharp fronts of the sea surface at
  the subtropical convergences of the Ekman transport, where the zonal
  wind changes sign (6.5 K across about 4° at 37–41° S and 4 K at
  29–31° N on corner 112 at seed 1), one or two rows of cells along them
  changing by up to 5.7 K a year.
- **Corner 113** (13,000 km): a planet-wide mode, the equatorial band
  against the rest of the ocean, with at least two periodic states (the
  deep water at 369.72 K and at 359.58 K).
- Run on to 300 years, corner 112 settles at seeds 1 and 2 (216 and 114
  years) and corner 113 at seed 2 (158), corner 114 at no seed.
- M4-46's remedies move which of these planets settle without settling
  all: Anderson's depth 10 or 20 settles one of the six; the friction's
  layer of 1.5 spacings settles the six but unsettles three others (30 of
  33) and costs the debug world's overturning its bounds; 2 spacings
  settle three of the six.

- On 1,000 cells (M4-53, the owner's decision of 2026-12-04) the same
  water worlds (corners 112 and 114) stay slow and chaotic: with M4-53's
  thermocline bounds and easterly width 4 of the 160 loops of corners
  112–127 at seeds 1 to 10 are not periodic after 100 years (corner 112 at
  seeds 5 and 8, corner 114 at seeds 6 and 7; 0.09 to 1.53 K), every
  change of the model moving which of their seeds take more than 100
  years (corner 114 at seed 3, the bounds tests' seed, in exactly 100);
  run on, such loops settle in 104 to 228 years (M4-53's
  `out/M4-53/probe/`, `scan/br_hot1k`, `logs/long_*`).

In: these six loops (and the 40,000-cell ones) and the 1,000-cell loops of
corners 112 and 114 at seeds 1 to 10, the mechanisms above, a
remedy within the design (for example for the fronts, which first-order
upwind advection and the year's lag between the temperatures and the
circulation leave at the scale of the cells), measured on the bounds
planets at seeds 1 to 3 on 1,000 and 10,000 cells and on Earth, and the
owner's choice among them. M4-53 may change these planets (its thermocline
bounds and the easterly), so this ticket starts from its result.

Out:
- The thermocline's bounds and the easterly's width (M4-53, done: corner
  123 at seed 2 settles).

## Implementation notes

### The refinement (2026-12-04): a prototype

A scratch probe outside the repository (`out/M4-54/probe/`, M4-53's with
new hooks): `sync.sh` builds `main` at c1287ea with the stage's probe
(`extra/proto_stage.rs`, the Climate stage's `climate` of a planet),
`extra/proto_render54.rs` (maps and 2° zonal profiles of the loop's
per-year dumps, and a map of two runs' difference), `extra/proto_earth54.rs`
(Earth's 10,000-cell debug world in release) and the env-controlled hooks
of `hooks.py`, each off by default: `PROTO_KH` (the lateral mixing below,
m²/s), `PROTO_KH_GRID` (its floor on coarse grids, below),
`PROTO_KH_STAGE_ONLY` (the mixing in the stage's models only, not in
M4-49's machinery models), `PROTO_TRACE`, `PROTO_DUMP_DIR` (each year's
annual mean and largest monthly change), `PROTO_MAXY`; `scan_stage.sh`
runs a list (`lists_bounds.txt` the 135 planets at seeds 1 to 3,
`lists_hot1k.txt` corners 112–127 at seeds 1 to 10, `lists_hot10k.txt`
M4-46's 11 hot water worlds at seeds 1 to 3, `lists_six10k.txt` the six
loops, `lists_40k.txt` corners 112–114 at seed 1, `lists_hot_mid.txt`
corners 112–114 at seeds 1 to 3, `lists_warn.txt` M4-38's 864 off the
box); `summ.sh` and `cmp.sh` summarise and compare the scans; `earth.sh`
runs Earth's calibration, warm pool and periodic-state tests with the
hooks; release, this machine, up to 30 runs at a time (the times are
inflated). Without a hook the probe is `main` line for line: the bounds
scan (405 of 405) and the hot water worlds on 1,000 cells (160 of 160) as
M4-53's `scan/br_*`, corner 112 at seed 1 on 10,000 cells at 9.956 ×
10⁻² K in its 100th year as there.

**`main` (c1287ea).** On 10,000 cells 27 of the 33 loops of the 11 hot
water worlds settle (M4-53's `scan/br_hot10k`; 1,614 years summed); the six
left are corner 112 at seeds 1 and 2 (0.100 and 1.30 K in the 100th year),
corner 113 at seed 1 (1.7 × 10⁻³ K; seed 2 settles since M4-56, in 87
years) and corner 114 at seeds 1 to 3 (1.07, 0.47 and 2.20 K). On 1,000
cells every loop of the bounds planets settles at seeds 1 to 3 (4,276
years; corner 114 at seed 3 in 100), and of corners 112–127 at seeds 1 to
10 all but corner 112 at seeds 5 and 8 and corner 114 at seeds 6 and 7
(3,478 years). On 40,000 cells at seed 1 corner 113 settles in 99 years,
corners 112 and 114 do not (7.9 K and 3.2 × 10⁻² K in the 100th year;
`scan/k40_base`).

**Where the loops do not settle** (corner 112 at seed 1, 10,000 cells,
`out/M4-54/maps/c112s1_10k_main_y30_*.png` and `…_y100_*.png`, viewed):
the annual sea surface lies in zonal bands with ragged fronts one cell
wide at ±33–37° (in year 100 about 7 K across 4°: 395.0 K at 37° S, 402.1 K
at 33° S) and ±63°, the subtropical and subpolar convergences of the
Ekman transport. In year 30 of the accelerated loop (a change of 9.2 K)
the extratropics move by 2.5–3.4 K and the tropics by 0.7–2.1 K in some
month, and the cells that move most, by up to 9.2 K at 37° S and 5.4 K at
31° N, are single cells along the fronts (the speckle of `…_y30_dmax.png`);
in year 100 (0.100 K) the largest changes are still the fronts' (0.10 K at
35° S, 0.07 K at 35° N, at most 0.055 K elsewhere). A cell on a
convergence holds the mixture of the water flowing in from both sides,
upwind, so that a small shift of the zero of the zonal wind moves the
front by a whole cell and turns a cell from warm to cold water: the loop's
map is continuous but steep at the scale of the cells, where the
acceleration's secant model fails. Nothing gives the front a width of its
own: the upwind scheme's numerical diffusion acts along the flow, and at a
convergence the flow enters the front from both sides.

**The remedy measured: the lateral mixing of the mixed layer.** The
mesoscale eddies mix the surface ocean down its gradients with a
diffusivity of the order of 10³ m²/s, more in the boundary currents (R. P.
Abernathey & J. Marshall 2013, "Global surface eddy diffusivities derived
from satellite altimetry", J. Geophys. Res. Oceans 118, 901–916; V.
Zhurbas & I. S. Oh 2004, "Drifter-derived maps of lateral diffusivity in
the Pacific and Atlantic Oceans in relation to surface circulation
patterns", J. Geophys. Res. 109, C05015; the values to be checked against
the papers when the ticket is implemented), which ocean models carry as a
lateral diffusivity (S. M. Griffies 2004, *Fundamentals of Ocean Climate
Models*). The hook adds it to the mixed layer: across the edge between two
ocean cells the heat flow `C_ml K ℓ_ij/d_ij (θ_j − θ_i)` (W; `C_ml = ρ_w
c_w H_ml` = 3.07 × 10⁸ J m⁻² K⁻¹, the mixed layer's 75 m; `ℓ_ij/d_ij =
w_ij` the weight of the energy balance's Laplacian), in the rows' units the
exchange `e_ij = C_ml K w_ij / R²` per kelvin, symmetric, on the water
temperatures `θ = max(T, T_fz)` with the upwind advection's masks (water
under ice at `T_fz`), in every operator of the sea surface (the months',
the iterations' under ice, the annual operator of the warm start and the
balance step, the frozen seas' partial years of the two layers) and in the
ocean's heat convergence; implicit in the sub-step's matrix, which stays
an M-matrix whose columns sum to the masses. A cell's mixing time `Δx²/K`
at 3,000 m²/s: 11 days on the 10,000 cells of corners 112–114 (Δx =
53 km), 2.7 days on 40,000, 110 days on 1,000; on Earth 196 days on
10,000 cells and 48 on 40,000.

**The mixing of the grid** (`PROTO_KH_GRID`): below `n₀` = 10,000 cells
`K = K_h n₀/n`, so that a cell's mixing time `R² Δ²/K` (Δ = √(4π/n)) is
that of the 10,000-cell grid: a numerical diffusion where the grid cannot
resolve the fronts that `K_h` resolves on 10,000 cells, as the friction of
the grid (M4-45) widens the equatorial layer to the grid; `K_h` itself
from 10,000 cells, so Earth's 10,000 and 40,000 cells are not touched by
it. On 1,000 cells `K` = 10 `K_h`.

**The six loops on 10,000 cells** (years, or the 100th year's change;
`scan/s_k*`):

| loop | `main` | `K` = 1,000 | 2,000 | 3,000 m²/s |
| --- | --- | --- | --- | --- |
| corner 112 at seed 1 | 0.100 K | 0.91 K | 79 | 75 |
| corner 112 at seed 2 | 1.30 K | 1.17 K | 62 | 86 |
| corner 113 at seed 1 | 1.7 × 10⁻³ K | 5.7 × 10⁻³ K | 2.2 × 10⁻³ K | 89 |
| corner 114 at seed 1 | 1.07 K | 43 | 36 | 40 |
| corner 114 at seed 2 | 0.47 K | 38 | 40 | 40 |
| corner 114 at seed 3 | 2.20 K | 35 | 41 | 64 |

With 3,000 m²/s every one of the 33 loops of the 11 hot water worlds
settles (`scan/t_k3000`; 1,260 years summed against 1,614; corners 57 and
59 in 13–16 years instead of 20–25, corner 120 in 29–34 instead of 30–92,
corner 122 in 23 instead of 19; corner 48 at seed 2 still warns of its
energy balance, as on `main`). Corner 112 at seed 1 settles in another
state (`…_10k_k3000_y75_sst.png`, viewed): zonal bands with smoother fronts
at 41–45° S, 27° N and ±60° (3 K across 4° at 43° S), 390.9–402.6 K.
Beyond the bounds tests' seeds (corners 112–114 at seeds 4 to 6, 10,000
cells; `scan/u_*`) `main` leaves 4 of the 9 (corner 112 at seeds 4 to 6,
8.7 × 10⁻³ to 4.9 K; corner 114 at seed 5, 1.17 K; the others in 50 to 95
years), 3,000 m²/s none (31 to 81 years): the mixing settles the class,
not only the seeds of the scan. On 20,000 cells (corners 112–114 at seeds
1 to 3; `scan/v20_*`) `main` leaves 5 of the 9 (corner 112 at seeds 1 to
3, 0.13 to 0.63 K; corner 113 at seed 1, 2.6 × 10⁻² K; corner 114 at seed
2, 4.9 K), 3,000 m²/s one (corner 114 at seed 1, 0.67 K; the others in
51 to 88 years).

On 40,000 cells at seed 1 (`scan/k40_*`) 3,000 m²/s settles corners 112,
113 and 114 in 61, 98 and 44 years (`main`: 7.9 K, 99 years, 3.2 ×
10⁻² K), every value finite.

**The 1,000 cells** (the bounds planets at seeds 1 to 3, 405 runs, and
corners 112–127 at seeds 1 to 10, 160 runs; the loops not settled after
100 years; years summed; `scan/b_*`, `scan/h_*`):

| `K` on 1,000 cells | bounds planets | corners 112–127, seeds 1–10 |
| --- | --- | --- |
| `main` | none (4,276) | 112 s5, s8, 114 s6, s7 (3,478) |
| 1,000 m²/s | 112 s2 (0.21 K), **114 s3** (0.41 K) (4,231) | 112 s2, s5, s8, 114 s3, s8 (3,417) |
| 3,000 | 114 s2 (6.4 × 10⁻³ K), **114 s3** (0.060 K) (4,044) | 112 s8, 114 s2, s3 (3,266) |
| 10,000 | none (3,681) | 112 s5, s8, 114 s5, s6 (2,938) |
| 20,000 (2,000 with the mixing of the grid) | none (3,498) | 112 s6, s8 (2,594) |
| 30,000 (3,000 with the mixing of the grid) | none (3,442) | none (2,354) |

(In bold a loop at seed 3, the bounds tests' seed.) `K_h` alone changes
which of the chaotic loops of corners 112 and 114 take more than 100 years,
as every change of the model has (M4-53); a mixing that gives the 1,000
cells' fronts the width that `K_h` gives the 10,000 cells' settles every
one, in a fifth fewer years (the bounds planets in 1,204, 1,121 and 1,117
years at seeds 1 to 3 against 1,511, 1,375 and 1,390).

**Between** (corners 112–114 at seeds 1 to 3; `scan/m25_*`, `scan/m5_*`):
on 2,500 cells `main` leaves corner 112 at seed 2 (3.2 K), `K_h` = 3,000
the same (1.4 × 10⁻³ K), the mixing of the grid (`K` = 12,000) none; on
5,000 cells `main` leaves 3 (112 s2, 113 s1, s2; 0.93 to 5.9 K), `K_h` 2
(112 s1, 113 s1), the mixing of the grid (6,000) 1 (113 s2, 2.7 × 10⁻²
K): corner 113 (13,000 km, cells 8.7 times wider than corner 112's) keeps
its planet-wide mode, which the mixing hardly reaches.

**Off the box** (M4-38's 864, 1,000 cells; `scan/w_*`): `main` every loop
settles (15,072 years); `K` = 3,000: 11 not (corner 48 at obliquity 0° at
seeds 1, 3, 4, 7 and 8 with e = 0.3 and 1, 3, 4, 5, 7 and 8 with
e = 0.0167; 9.4 × 10⁻³ to 0.73 K; 13,956 years); with the mixing of the
grid (30,000): 7 not (corner 49 at 0° at seeds 2 and 4 with e = 0.3 and 7
with e = 0.0167; corner 51 at 0°, e = 0.3, seed 2; corner 16 at 60°,
e = 0.3, seed 7; orbit 0 at 0° at seed 1 with e = 0.3 and 0.0167, by 20
and 13 K; 0.017 to 20 K; 12,239 years). Run on to 300 years
(`scan/w7_k30000_300`) corner 16's settles (147 years) and the other six
do not (corners 49 and 51 by 0.016 to 0.60 K, orbit 0 by 14 and 22 K in
the 300th year).

**Earth** (the calibration world, seed 1, 40,000 cells, `logs/earth_*`;
the debug world, seed 1, 10,000 cells, `logs/earth10k_debugworld.log`; the
same `A` and `D`):

| | `main` | `K` = 1,000 | 3,000 m²/s |
| --- | --- | --- | --- |
| mean, `P₂`, worst band (40,000) | 288.023 K, −27.984 K, 4.45 K | 288.057, −27.858, 4.51 | 288.135, **−27.534**, 4.70 |
| precipitation, vapour | 1.0966 m/yr, 23.75 kg/m² | 1.0971, 23.76 | 1.0973, 23.77 |
| warm pool west, east | 29.18, 23.36 °C (+5.82 K) | 29.40, 23.62 (+5.78) | 29.72, 24.01 (+5.72) |
| equator below 5–10° N, S | 4.08, 4.36 K | 3.69, 3.98 | 3.11, 3.38 |
| coldest equatorial water | 17.61 °C | 18.14 | 18.91 |
| northward at 10, 15, 20° N | 1.35, 1.35, 1.26 PW | 1.33, 1.34, 1.26 | 1.29, 1.33, 1.29 |
| years (relaxed from) | 25 (20) | 26 (22) | 26 (22) |
| debug world: equator below 5–10° N, S | 2.37, 5.03 K | 2.19, 4.72 | **1.90**, 4.22 |
| debug world: northward at 10–20° N; years | 1.10–1.16 PW; 20 | 1.10–1.16; 22 | 1.09–1.16; 24 |

The calibration's bounds hold at both (288.0 ± 0.3 K, `P₂` −28.0 ± 0.5 K,
every band within 5 K), `P₂` at 3,000 m²/s 0.034 K inside its bound: the
mixing carries heat polewards. The debug world's equator, 2.37 K below
its 5–10° N on `main` against M4-36's bound of 2 K
(`earth_s_equator_is_cold_in_the_coupled_loop`, debug builds), lies 1.90 K
below at 3,000 m²/s. Over the calibration world's ocean the annual sea
surface moves by 0.45 K RMS, 590 cells by more than 1 K
(`earth40k_k3000_vs_main_sst_b_less_a.png`, ±2 K, viewed): the one-cell
cold bands of coastal upwelling on the continents' west coasts warm by up
to 5.9 K (wider and less cold, as the observed bands of 50–150 km would be
on cells of 112 km), the equatorial cold band and the ice edges at about
60° warm by about 0.5–1 K, the tropics and subtropics between them cool by
about 0.5 K. At 2,000 m²/s Earth lies between (288.096 K, `P₂` −27.701 K,
4.60 K; 1.30, 1.33 and 1.27 PW; the debug world's equator 2.04 K below its
5–10° N), but corner 113 at seed 1 is left on 10,000 cells (above), and
with the mixing of the grid (20,000 m²/s on 1,000 cells) corner 112 at
seeds 6 and 8 of corners 112–127 (the bounds planets all settle, 3,498
years).

**The tests** (the probe's release suite with 3,000 m²/s and the mixing
of the grid in the stage's models, `PROTO_KH_STAGE_ONLY`;
`logs/suite_stage_k3000g.log`): 741 of 750 pass. The 9 that fail are the
four golden values of Earth's climate (the stage's, the sea surface's, the
moisture's and the coupled mixed layer's) and five tests that pin a loop:
Earth's 10,000-cell loop no longer stalls (24 years, never relaxed;
`earth_s_loop_is_accelerated_from_its_stall`, M4-48) and its 40,000-cell
loop is relaxed from year 22 instead of 20
(`earth_s_coupled_loop_on_the_mixed_layer`); corner 48 at obliquity 45°,
e = 0.3 and seed 4 settles in 8 years, never accelerated
(`a_hot_water_world_s_accelerated_loop_settles`, M4-56); corner 16 at 90°,
e = 0.3 and seed 2 settles in 41 years but 4.5 × 10⁻³ K from its loop
without relaxation (`a_dry_planet_s_slow_land_mode_settles_in_the_loop`,
M4-57); and `a_flat_thermocline_is_the_model_without_it` compares the
stage's model with M4-49's, which the hook left without the mixing. The
bounds tests, Earth's calibration, warm pool and transports on 40,000
cells (the cold equator 3.11 K below its 5–10° N against M4-36's 2 K),
M4-50's other worlds and M4-46's release test pass; in debug builds the
debug world's cold equator (1.90 K) would fail M4-36's 2 K.

**Findings.**
- The six loops are the fronts' (corners 112 and 114) and corner 113's
  slow mode at seed 1, nearly settled (1.7 × 10⁻³ K). A lateral mixing of
  3,000 m²/s, within the observed surface diffusivities, spreads the
  fronts over about a cell on 10,000 cells and settles all six and every
  one of the 33, corners 112–114 at seeds 4 to 6 too, and corners
  112–114 at seed 1 on 40,000 cells (on 20,000 cells 8 of 9); 1,000 m²/s
  settles corner 114's three, 2,000 m²/s five.
- On 1,000 cells the same mixing lies far below the cells' scale and only
  reshuffles the chaotic loops (corner 114 at seed 3, the bounds tests'
  seed, among them); scaled to the grid it settles every loop of the
  bounds planets and of corners 112–127 at seeds 1 to 10, but leaves 7 of
  the 864 off the box (none on `main`; `K_h` alone 11), each variant
  unsettling other hot water worlds of that scan.
- Earth keeps its calibration's bounds without a new fit, `P₂` close to
  its bound at 3,000 m²/s; its equatorial cold band is shallower by about
  1 K and its coastal upwelling bands wider and warmer; the debug world's
  cold equator falls below M4-36's 2 K.
- The change is world-breaking for every planet with an ocean.

### The question to the owner (2026-12-04)

Whether the sea surface takes the lateral mixing of its mixed layer, a
process the design does not name yet (row 海面水温: "海流で熱を移流"), and
how. Options:

1. **`K_h` = 3,000 m²/s with the mixing of the grid below 10,000 cells**
   (recommended; world-breaking for every planet with an ocean): the six
   loops and every one of the 33 settle on 10,000 cells, and corners
   112–114 at seed 1 on 40,000 (on 20,000 cells 8 of 9); on 1,000
   cells every loop of the bounds planets and of corners 112–127 at seeds 1
   to 10; 7 of the 864 off the box do not (none on `main`; 6 of them not
   within 300 years either: corners 49 and 51 and orbit 0, 13,000 km and
   Earth's radius, 8-hour days, 0.1 bar, 2,500 W/m², at obliquity 0°); Earth's
   calibration within its bounds with `A` and `D` unchanged (`P₂` −27.53 K
   against −28.0 ± 0.5), its cold equatorial band about 1 K shallower and
   its coastal upwelling bands warmer, so that the debug world's equator,
   1.90 K below its 5–10° N, needs M4-36's bound of 2 K lowered to 1.5 K
   in debug builds (the calibration world keeps 2 K: 3.11 K).
2. As 1 without the mixing of the grid: on 1,000 cells corner 114 at seeds
   2 and 3 do not settle (seed 3 is the bounds tests': their list of
   unsettled loops takes corner 114), 3 of corners 112–127 at seeds 1 to 10
   and 11 of the 864 (corner 48 at obliquity 0°) do not.
3. As 1 with `A` and `D` fitted again on the calibration world (`P₂` back
   to −28.0 K; a fit of the prototype's kind, about two more hours of
   runs, and the calibration's documents).
4. No change to the model: the six loops and the 1,000-cell chaos accepted
   as measured, the documentation brought up to date with this scan (not
   world-breaking).

### The owner's decision (2026-12-05)

**Option 1** ("1: K_h + 格子の混合 (Recommended)"): the lateral mixing of the
mixed layer, `K_h` = 3,000 m²/s, with the mixing of the grid below 10,000
cells; `A` and `D` unchanged; M4-36's bound on the debug world's cold
equator lowered from 2 K to 1.5 K in debug builds (the calibration world
keeps 2 K); the 7 loops of M4-38's 864 that no longer settle accepted. The
plan below approved as written, with the design document's row 海面水温.

### Review round 1: the climates the mixing changes (2026-12-05)

The first review (R1-1, major) found that the mixing, and above all the
mixing of the grid, changes the climates of coarse grids and small planets
by far more than the refinement reported, which the owner's choice did not
weigh. Measured since (the probe's `climate_change.py`: the bounds planets
at seed 3 dumped by `main`, the branch and the prototype's `K_h` alone on
1,000 and 10,000 cells; the annual sea-level temperature of the ocean
cells; `logs/climate_change_branch.txt`, `…_option2.txt`, `…_k10000.txt`):

| | the branch (`K_h` and the mixing of the grid) | `K_h` alone (option 2) |
| --- | --- | --- |
| change against `main` on 1,000 cells, RMS over the ocean | median 0.06 K; 35 planets above 1 K, 15 above 5 K, 8 above 10 K | median 0.01 K; 19, 9 and 5 |
| the same on 10,000 cells | median 0.01 K; 24, 9 and 5 (the same runs) | the same |
| corners 48, 50, 56, 58 (1,500 km, 0.1 bar, 2,500 W/m², all water) | 32–35 K on 1,000 cells, 23–26 K on 10,000; their equator-to-pole contrast of the zonal sea surface 14 K on 1,000 cells against 57–76 K on 10,000 (`main` 128–136 K on both) | 19–22 K on 1,000 cells, the same 23–26 K on 10,000; 63–75 K on 1,000 against 57–76 K |
| the zonal profile on 1,000 cells against 10,000 (RMS of 10° bands), corners 48–58 | 18–25 K (`main` 4.6–8.4 K) | 0.4–3.3 K |
| Earth (seed 3) | 2.4 K on 1,000 cells, 0.39 K on 10,000 | 0.32 K and 0.39 K |

So `K_h` itself, the same diffusivity on every planet, moves the climates of
the small water worlds of thin air, whose air carries almost no heat (`D`
about 0.005 W m⁻² K⁻¹ against the mixing's `C_ml K/R²` of 0.41 on 10,000
cells), by 20–26 K on every grid, consistently from one grid to the next;
the mixing of the grid, which makes `K` ten times `K_h` on 1,000 cells,
also makes the 1,000-cell climates of those planets and of Earth (2.4–3.7 K)
depart from the 10,000-cell ones, and plausibly unsettles the 7 loops of
the 864 (orbit 0 at seed 1 settles with `K_h` alone). A capped mixing of the
grid (10,000 m²/s on 1,000 cells, which settles every bounds loop) still
moves corners 48–58 by 27–29 K there. The minor findings R1-2 to R1-4 are
fixed in 5a32e96 (a test of the mixing in the ocean's heat convergence,
failing on its sign flipped; the design document's paragraph; the
wrapping and the changelog's wording).

**The second question to the owner** (2026-12-05): whether the mixing of
the grid stays. Options:

1. **`K_h` alone, without the mixing of the grid** (recommended; option 2 of
   the first question): the climates consistent across grids (above) and
   Earth's 1,000 cells within 0.32 K of `main`; on 10,000 and 40,000 cells
   the same as now (every one of the 33 loops settles, corners 112–114 at
   seed 1 on 40,000); on 1,000 cells corner 114 at seeds 2 and 3 not
   periodic after 100 years (6.4 × 10⁻³ and 0.060 K; seed 3 is the bounds
   tests': their list of unsettled loops takes corner 114), of corners
   112–127 at seeds 1 to 10 three (112 s8, 114 s2, s3), of the 864 eleven
   (corner 48 at obliquity 0°); the small water worlds of thin air 20–26 K
   from `main` on every grid; the debug world's bound of 1.5 K kept.
2. The mixing of the grid kept as implemented, the climate changes above
   recorded in the documents.
3. This plan held: a scale-selective mixing that smooths only the
   grid-scale fronts (a biharmonic diffusion, as ocean models damp their
   grid-scale noise; Griffies 2004) prototyped and measured as above before
   a choice (more work; it would not keep every temperature within its
   neighbours' range).
4. No change to the model (the first question's option 4).

### The owner's second decision (2026-12-05)

**Option 1 of the second question** ("K_h だけにする (Recommended)"): the
lateral mixing `K_h` = 3,000 m²/s on every grid, without the mixing of the
grid; the bounds tests' list of unsettled loops takes corner 114 (seed 3
on 1,000 cells); the 3 loops of corners 112–127 at seeds 1 to 10 and the 11
of the 864 that do not settle accepted; the debug world's bound of 1.5 K
kept. It replaces the mixing of the grid of the first decision; the plan
below with the changes stated in it, the climate changes of the small
water worlds of thin air (20–26 K) recorded in the documents.

### The plan (option 1, the owner's choice; amended by the second decision)

1. **The parameters** (`sea_surface.rs`): `SeaSurfaceParams::
   lateral_mixing_m2_s` (`K_h`, m²/s, finite and at least 0;
   `LATERAL_MIXING_M2_S` = 3,000 in `earth()`; 0 in `single_layer()` and in
   `test_worlds::overturning()`, M4-49's machinery models, which so stay
   bit for bit), the same on every grid (the second decision: the mixing
   of the grid, `mixing_reference_cells`, `K = K_h max(1, n₀/n)` below
   10,000 cells, implemented first, removed).
2. **The exchange** (`SeaSurfaceModel::build`): per CSR entry
   `e_ij = C_ml K w_ij / R²` between two ocean cells, 0 towards land, with
   `C_ml` the energy balance's ocean heat capacity less its column of air
   (ρ_w c_w × 75 m) and `w_ij` its Laplacian's weights; empty with
   `K` = 0, so that a model without the mixing is the one before, bit for
   bit.
3. **The operators**: the exchange on `θ` with the advection's masks in
   `advection_operator` (the annual operator of the warm start and the
   balance step; the months' of one layer), `operator_with`,
   `frozen_inflow` (a frozen cell's or neighbour's water at `T_fz` on the
   right-hand side), `two_layer::Layout::operator_with` (the surface
   nodes), `frozen_substep_two_layer` and the single layer's
   `frozen_substep` (the partial years; the other cells' water at their
   ends' `θ` on the right-hand side), and `ocean_heat_convergence_w` (so
   `northward_heat_transport_w`), as the prototype's hooks.
4. **Tests first** (failing on `main`): the exchange of a grid against the
   hand formula (`C_ml K_h w_ij / R²`, symmetric, 0 towards land; `K_h` on
   every grid, by the second decision); a sub-step of a
   water world under the mixing alone conserves heat (the operator's
   columns sum to the masses, the budget closes) and keeps each
   temperature within its start's range (a step in the sea surface, no
   currents); a frozen neighbour's water at `T_fz` (`frozen_inflow`); M4-46's
   release test (`the_hot_water_worlds_settle_on_finer_grids`) with corner
   114 at seed 2 on 10,000 cells (the prototype: 40 years); the bounds
   tests at seed 3 with corner 114 in the list of unsettled sea surfaces
   and every other list empty (the second decision); the CLI's warnings
   test on a planet that warns (corner 112 at seed 8 still warns with
   `K_h` alone); the tests that pin a planet's loop and lose it
   (in the prototype's suite Earth's stall on 10,000 cells, corner 48 at
   45° of M4-56 and corner 16 of M4-57) measured again, their mechanism
   kept with the mixing off where the planet no longer shows it, or
   another planet chosen that does;
   Earth's measured tests measured again with their bounds, the debug
   world's cold equator at least 1.5 K below its 5–10° N and S.
5. **Golden values** recorded again after the invariant tests passed and
   the maps were viewed (world-breaking: every world with an ocean); the
   machinery models' unchanged by construction.
6. **Documents**: `sea_surface` (a new "The lateral mixing" with its
   sources, "The model", "Limitations": the six loops, the fronts, the
   1,000 cells, the 864, Earth's coastal bands and cold equator),
   `coupling` ("Convergence"), `lib.rs` (the bounds tests' scan), the design
   document's rows 海面水温 (the mixing) and 計算の流れ (the six loops
   settle, the 1,000 cells, the climates of the small water worlds of thin
   air), `CHANGELOG.md` (Added, World-breaking); the bounds tests' list of
   unsettled sea surfaces takes corner 114 (the second decision).
7. **Measurements** into `out/M4-54/`: the prototype's scans on the branch
   (the six and the 33 on 10,000 cells, corners 112–114 on 40,000, the
   bounds planets and corners 112–127 on 1,000, the 864, Earth on 10,000 and
   40,000 cells) against `main`; maps of corner 112 at seed 1 and of Earth's
   40,000 cells against `main`, viewed.

Size: about 950 changed lines (code 150, tests 250, documents, measured
comments and golden values 300, this ticket 250); one part, the model with
its golden values, so no split is proposed.

With option 2 the plan drops `mixing_reference_cells` and puts corner 114
into the bounds tests' list of unsettled loops; with option 3 it adds the
fit of `A` and `D` (`EARTH_OLR_AT_FREEZING_W_M2`,
`EARTH_DIFFUSION_W_M2_K`) and the calibration's documents; with option 4
it keeps only item 6 (the scans as measured, follow-ups for the loops).

## Acceptance criteria

The criteria of option 1 (the owner's choice), amended by the second
decision:

- [x] The lateral mixing by unit tests that fail on `main`: the exchange of
      a grid is `C_ml K w_ij / R²` between ocean cells (0 towards land,
      symmetric) with `K_h` the same on every grid; a sub-step under the mixing
      alone conserves heat and keeps every temperature within its start's
      range; a frozen cell's water mixes at `T_fz`; without the mixing every
      model is the one before, bit for bit (M4-49's machinery tests and
      their golden values unchanged).
- [x] The six loops settle on 10,000 cells and corners 112–114 at seed 1
      on 40,000, every value finite, and every one of the 33 loops of the
      hot water worlds at seeds 1 to 3 on 10,000 cells (the scans
      recorded against `main`; the release test on corner 114 at seed 2).
- [x] Every loop of the bounds planets settles at seeds 1 to 3 on 1,000
      cells but corner 114 at seeds 2 and 3 (the scan recorded; the bounds
      tests at seed 3 pass in release and debug builds with corner 114 in
      the list of unsettled sea surfaces, every other list empty); corners
      112–127 at seeds 1 to 10 and M4-38's 864 recorded against `main`; the
      climate changes of the bounds planets on 1,000 and 10,000 cells
      measured and recorded (the small water worlds of thin air 20–26 K);
      the CLI's warnings test on a planet that warns.
- [x] Earth's calibration within its bounds with `A` and `D` unchanged
      (the 40,000-cell calibration, warm pool and transport tests), its
      measured numbers recorded again, the debug world's cold equator at
      least 1.5 K below its 5–10° N and S; maps of corner 112 at seed 1 and
      of Earth's 40,000 cells against `main` in `out/M4-54/` viewed and
      described.
- [x] Golden values recorded again after the invariant tests and the
      maps, the change stated under World-breaking in `CHANGELOG.md`; the
      design document's rows 海面水温 and 計算の流れ updated.
- [x] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim mixing
cargo test --release -p kuniumi-sim coupling
cargo test --release -p kuniumi-sim bounds
cargo test --release -p kuniumi-cli warnings
```

The probe, scans, logs and maps in `out/M4-54/`.

## Result

What was done (option 1 of the first question, the owner's choice, with
the mixing of the grid left out by the second decision):
- **The lateral mixing** (`sea_surface/mixing.rs`, new): `lateral_exchange`
  builds `e_ij = C_ml K_h w_ij / R²` per CSR entry between ocean cells
  (`C_ml = ρ_w c_w H_ml`, the energy balance's 75 m), empty without the
  mixing; `SeaSurfaceParams::lateral_mixing_m2_s` (`LATERAL_MIXING_M2_S` =
  3,000 m²/s in `earth()`, 0 in `single_layer()`), the same on every grid,
  and its validity check.
- **The operators** (`sea_surface.rs`, `two_layer.rs`): the exchange on `θ`
  with the advection's masks in `advection_operator`, `operator_with`,
  `frozen_inflow`, `Layout::operator_with`, `frozen_substep_two_layer` (its
  rows merged where the advection's and the exchange's entries share a
  column) and the single layer's `frozen_substep`, and in
  `ocean_heat_convergence_w`; the arithmetic of the prototype's hooks, so
  that the branch's stage is the prototype's line for line.
- **Tests**: `sea_surface::mixing::tests` (the parameters, the exchange
  against the hand formula on 1,000 and 2,000 cells, heat and range under
  the mixing alone with one and two layers, the frozen cells' masks, the
  ocean's heat convergence, a mixing that is not finite), the frozen
  sub-steps of one and two layers with the mixing; M4-46's release test
  with corner 114 at seed 2 on 10,000 cells; the debug builds' bound of
  M4-36's cold equator 1.5 K; the stall's and the mixed layer's loops
  measured again (Earth's 10,000-cell loop no longer stalls); the tests of
  M4-56 and M4-57 on the stage's sea surface without the mixing
  (`unmixed`), the machinery models (`overturning`, `coastal`) without it;
  the bounds tests' list of unsettled sea surfaces takes corner 114; the
  CLI's warnings test keeps corner 112 at seed 8 (0.620 K in its 100th
  year); the golden values of the stage, of Earth's sea surface, of its
  coupled mixed layer and moisture, and the CLI's 30 climate fields
  recorded again (all of 10,000- and 40,000-cell worlds, which the second
  decision leaves as they were).
- **Documents**: `sea_surface` ("The lateral mixing" with its coarse grids
  and the climates it changes, the introduction, "Calibration",
  "Limitations"), `coupling` ("Convergence"), `circulation`
  ("Limitations"), `climate.rs`, `lib.rs` (the bounds tests' scan and
  list), the measured comments of Earth's tests, the design document's rows
  海面水温 and 計算の流れ, `CHANGELOG.md` (Added, Changed, World-breaking).

Deviations from the plan:
- The mixing of the grid was implemented first, as approved, and removed
  after review round 1 by the owner's second decision (above).
- `test_worlds::coastal()` keeps no mixing too, besides `overturning()`:
  it is the stage's sea surface of tickets M4-37 to M4-48, the model of the
  two layers' machinery tests and of the comparisons without the
  overturning, which so stay bit for bit.
- The mixing's heat capacity is `ρ_w c_w H_ml` with the energy balance's
  `MIXED_LAYER_DEPTH_M` (the prototype's arithmetic), equal to the energy
  balance's ocean heat capacity less its column of air within rounding
  (checked in the exchange's test), not that difference itself.
- The tests of M4-56 and M4-57 keep their planets on the stage's sea
  surface without the mixing (`unmixed`, the stage's loop before the
  ticket bit for bit): with the mixing corner 48 at 45° settles in 8 years,
  never accelerated, and corner 16 at 90° ends 4.5 × 10⁻³ K from its loop
  without relaxation (the plan allowed either).
- The test of the mixing's conservation checks the range of every node and
  that without the mixing nothing moves, instead of a separate test of a
  front.

Evidence (release, this machine; the probe `out/M4-54/probe/`: `bin/branch3`
is the branch's code without hooks (`NOHOOKS=1 REV=HEAD ./sync.sh
branch3`), `scan/br3_*` its scans, `bin/branch` and `scan/br_*` the same
before the second decision; logs in `out/M4-54/logs/`):

0. **The branch is the prototype, line for line.** Its scans give the
   prototype's lines of `PROTO_KH=3000` for every run: the bounds planets
   (405 of 405, `cmp.sh b_k3000 br3_bounds`), corners 112–127 at seeds 1
   to 10 (160 of 160, `h_k3000`), M4-38's 864 (864 of 864, `w_k3000`),
   M4-46's 11 hot water worlds on 10,000 cells (33 of 33, `t_k3000`
   against `br_hot10k`; three of them again on `branch3`, `br3_spot10k`,
   the same), corners 112, 113 and 114 at seed 1 on 40,000 cells (61, 98
   and 44 years, both; `k40_k3000` against `br_k40`); Earth's stage on
   40,000 cells dumps the same bits as the prototype's
   (`probe/logs/earth40k_branch_cmp.log`). On 10,000 cells and finer the
   second decision changes nothing (the mixing of the grid was `K_h`
   there, bit for bit).
1. **Criterion 1** (the mixing by unit tests). The five tests that check
   the exchange (`the_exchange_is_the_mixed_layer_s_eddy_diffusion`,
   `the_mixing_conserves_heat_and_keeps_the_range`,
   `a_frozen_cell_mixes_at_its_freezing_point` and the two frozen
   sub-steps with the mixing) fail against a stub whose exchange is empty
   (`logs/tests_before.log`; on `main` they do not compile, its parameters
   having no mixing) and pass on the branch: 5,266 wet entries and 162
   across a coast on 1,000 cells, each within 10⁻¹⁴ of `C_ml K_h w_ij /
   R²` (`C_ml` = 306,731,250 J m⁻² K⁻¹, `K_h` = 3,000 m²/s), the same on
   2,000 cells, the same bits from both sides; a year under the mixing
   alone keeps the heat within 2.1 × 10⁻¹⁵ (one layer) and 4.0 × 10⁻¹²
   (two layers) and every node within its start's range while moving them
   by 9.7 K, and without the mixing by 0 K; 272 exchanges across an ice
   edge and 944 under ice on both sides take `T_fz`'s masks; the frozen
   sub-steps within 1.2 × 10⁻⁶ K (one layer; on the open cells next to
   full ice, added in review round 2, 2.5 × 10⁻⁷ K) and 1.4 × 10⁻⁶ K (two
   layers) of the whole sub-steps; the ocean's heat convergence is the
   mixing's by hand on a still planet (the test of review round 1, which
   fails with the term's sign flipped). Without the mixing nothing changes:
   every golden value of the machinery models (the relaxed loop's
   0xFC83_5FAD_E349_16CC, the hottest orbit's 0xE74E_6DA1_40EB_CF71 and
   the others printed by the suite) is `main`'s
   (`probe/logs/suite_main_nocapture.log` against `logs/suite_rel1.log`).
2. **Criterion 2** (the hot water worlds on finer grids). The six loops on
   10,000 cells settle in 75, 86, 89, 40, 40 and 64 years (`main`: 0.100,
   1.30, 1.7 × 10⁻³, 1.07, 0.47 and 2.20 K in the 100th year), every one of
   the 33 in 1,260 years summed (1,614; 27 settled), every value finite
   (`scan/br_hot10k`); corners 112, 113 and 114 at seed 1 on 40,000 cells
   in 61, 98 and 44 years (`main`: 7.9 K, 99 years, 3.2 × 10⁻² K;
   `scan/k40_*`, `br_k40`); corners 112–114 at seeds 4 to 6 on 10,000
   cells all settle (31–81 years; `main` 4 of 9 not); on 20,000 cells 8 of 9
   (corner 114 at seed 1 not, 0.67 K; `main` 5 of 9 not). The release test
   `the_hot_water_worlds_settle_on_finer_grids` passes: corner 114 at seed
   2 in 40 years (386.8–404.3 K), corners 57 and 59 at seed 3 in 15 and 13.
3. **Criterion 3** (the 1,000 cells and the climates). The bounds planets
   settle at seeds 1 to 3 in 1,384, 1,328 and 1,332 years summed (`main`
   1,511, 1,375, 1,390), every value finite, all but corner 114 at seeds 2
   and 3 (6.4 × 10⁻³ and 0.060 K in the 100th year; seed 1 in 31), Earth in
   16, 15 and 19 (17, 15, 17), 345 of the 405 loops ending otherwise
   (`scan/br3_bounds`); the bounds tests at seed 3 pass with corner 114 in
   the list of unsettled sea surfaces (release, `cargo test --release
   bounds`; debug and release in `mise run ci`). Corners 112–127 at seeds 1
   to 10: 157 of 160 settle (corner 112 at seed 8, corner 114 at seeds 2
   and 3 not; `main` 4 not), 3,266 years (3,478; `scan/br3_hot1k`). M4-38's
   864: 11 not periodic after 100 years, corner 48 at obliquity 0° (seeds
   1, 3, 4, 7, 8 with e = 0.3 and 1, 3, 4, 5, 7, 8 with e = 0.0167), none of
   them after 300 years either (2.6 × 10⁻² to 0.59 K; `scan/w11_k3000_300`);
   13,956 years (`main` none, 15,072; `scan/br3_warn`); accepted by the
   owner. The climates (`climate_change.py` on the bounds planets at seed 3
   dumped by `main` and the stage with `K_h`, 1,000 and 10,000 cells;
   `probe/logs/climate_change_option2.txt`): against `main` half of the 134
   planets with a sea move by at most 0.01 K RMS, 19 by more than 1 K on
   1,000 cells and 24 on 10,000, 9 by more than 5 K on each; the small
   water worlds of thin air (corners 48, 50, 56, 58) by 19–22 K on 1,000
   cells and 23–26 K on 10,000, the contrast of their zonal sea surface
   from 128–136 K to 57–76 K, the zonal profiles of the two grids within
   0.4–3.3 K RMS of each other (`main` 4.6–8.4 K); Earth (seed 3) by 0.32 K
   on 1,000 cells and 0.39 K on 10,000. Recorded in `sea_surface` ("The
   lateral mixing", "Limitations"), the design document and the changelog.
   The CLI's warnings test on corner 112 at seed 8 passes (its loop
   0.620 K in its 100th year).
4. **Criterion 4** (Earth and the maps). With `A` and `D` unchanged the
   calibration world (40,000 cells) lies at 288.135 K, `P₂` −27.534 K, the
   worst band 4.70 K, 1.097 m/yr and 23.8 kg/m² (the bounds 288.0 ± 0.3 K,
   −28.0 ± 0.5 K, 5 K, 0.9–1.1 m/yr, 22–28 kg/m²), the warm pool 29.72 and
   24.01 °C (+5.72 K against the bound 4 K), the equator 3.11 and 3.38 K
   below its 5–10° N and S (bound 2 K), 1.29, 1.33 and 1.29 PW northwards
   at 10–20° N (bound 1.2), the coldest equatorial water 18.91 °C (bound
   15), 26 years accelerated from year 22: Earth's tests pass in release;
   the debug world (10,000 cells) 288.357 K and −25.010 K against the energy
   balance's 288.332 K and −26.182 K, its equator 1.90 and 4.22 K below its
   5–10° N and S (the bound now 1.5 K), 24 years never relaxed: the debug
   tests pass. The measured comments of Earth's tests record the new
   numbers. Maps (`out/M4-54/maps/`, viewed): `c112s1_10k_main_y30_sst.png`
   and `…_y30_dmax.png` (`main`, year 30 of the accelerated loop: zonal
   bands with ragged fronts one cell wide at ±33–37° and ±63°; the
   extratropics changing by 2.5–3.4 K, the tropics by 0.7–2.1 K, single cells
   along the fronts by up to 9.2 K), `…_y100_sst.png` and `…_y100_dmax.png`
   (year 100, 0.100 K: the largest changes still at the fronts),
   `c112s1_10k_k3000_y75_sst.png` (the mixing's settled state: smoother
   fronts at 41–45° S, 27° N and ±60°, 390.9–402.6 K, no ragged rows);
   `earth40k_branch_vs_main_sst_b_less_a.png` (the branch's annual sea
   surface less `main`'s, ±2 K: 0.45 K RMS over the ocean, the one-cell
   coastal upwelling bands of the west coasts up to 5.9 K warmer, the
   equatorial cold band and the ice edges near 60° 0.5–1 K warmer, the
   tropics and subtropics between about 0.5 K cooler); the second
   reviewer's maps of corner 48 at seed 3 with `K_h` alone against `main`
   (`out/review/M4-54/r2/maps/c48s3_{1k,10k}_main_vs_kh_sst_*.png`, viewed):
   `main`'s two warm belts at about ±20° and its cooler equator give way to
   one smooth warm equatorial band with cooler poles, alike on 1,000 and
   10,000 cells (19.95 and 25.86 K RMS against `main`).
5. **Criterion 5** (golden values and documents). The four golden values
   of Earth's climate (the stage's 30 fields, `temperature_annual` was
   0x37B0_A464_A7B0_CB83; the sea surface's 0xC3EC_EC15_407F_AE4F; the
   coupled mixed layer's 0xC7D3_7DE8_09FF_7515; the moisture's
   0xC2CE_ACEB_586C_2052) and the CLI's 30 climate fields recorded again
   after the tests above passed and the maps were viewed; the 16 other CLI
   fields unchanged. `CHANGELOG.md` (Added, Changed, World-breaking), the
   design document's rows 海面水温 and 計算の流れ.
6. **Criterion 6.** `mise run ci` passes at 1b3ceed (`out/M4-54/ci2.log`;
   at 8d8459e before the second decision, `ci1.log`): fmt, clippy `-D
   warnings`, rustdoc, the browser build's lints, 2,521 tests over debug and
   release (kuniumi-sim 764 in debug, 799 s, and 758 in release, 482 s; the
   CLI's 16 in debug, 376 s, and in release, 41 s), 0 failed, MSRV 1.85.0,
   cargo-deny (advisories, bans, licences and sources ok). The golden
   values recorded before the second decision pass unchanged (they are of
   10,000- and 40,000-cell worlds).

Review: round 1 (CHANGES_REQUESTED; the reviewer re-ran `mise run ci` at
65d3b59, exit 0, and the probe's scans and dumps, `out/review/M4-54/`):
R1-1 (major; the climates the mixing changes on coarse grids and small
planets, unreported): measured (above, "Review round 1") and put to the
owner, whose second decision removed the mixing of the grid (0b743df) and
had the climate changes recorded (this Result, `sea_surface`, the design
document, the changelog); R1-2 (minor; no test of the mixing in the heat
convergence): `the_ocean_s_heat_convergence_takes_the_mixing`, failing
with the term's sign flipped, in 5a32e96; R1-3 (minor; stale numbers and
broken lines in the design document's paragraph): marked as before M4-54
and joined, in 5a32e96; R1-4 (nit; the changelog's "every world with an
ocean", long lines): reworded and rewrapped, in 5a32e96. Round 2
(APPROVE; the reviewer re-ran `mise run ci` at eb7e35c, exit 0, 2,521
tests, rebuilt the probe from the branch and re-ran spot runs, the climate
table and mutations, `out/review/M4-54/r2/`), with three minor findings and
two nits, all taken: R2-1 (the doc comment of `ocean_heat_convergence_w`
without the mixing's term): added; R2-2 (no single-layer frozen sub-step
with a neighbour under full ice outside the set: a mutant reading that
neighbour's temperature instead of `θ` passed): the single layer's test
takes the open cells next to full ice too, and the mutant fails; R2-3 (the
plan's item 4, the header's crates and a map reference still of the
mixing of the grid): amended, the second reviewer's maps of corner 48 at
seed 3 with `K_h` alone viewed and described; R2-4 (orbit 0's change, the
largest in absolute terms, unrecorded): added to `sea_surface` and the
changelog; R2-5 (ragged comments): rewrapped. `mise run ci` passes after
them at e0c454a (`out/M4-54/ci3.log`: 2,521 tests, 0 failed; MSRV and
cargo-deny ok).

Follow-ups: none (the loops left unsettled accepted by the owner).

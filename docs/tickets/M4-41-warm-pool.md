# M4-41 The warm pool: equatorial easterlies and a tilted thermocline

- Status: done
- Milestone: M4
- Depends on: M4-49
- Crates: kuniumi-sim (stages/climate: circulation, ocean, sea_surface, sea_surface/overturning, sea_surface/thermocline (new), coupling, test_worlds and their tests)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

The cold tongue of the large ocean lies in its east, with a warm pool in its
west, as on Earth (the Pacific's warm pool about 29–30 °C, its cold tongue
about 24–25 °C in the annual mean).

## Scope

Split from M4-36 by the owner (2026-11-29). M4-36 found that the circulation
of M4-03 has no equatorial easterlies: at `f = 0` its wind is the pressure
gradient over the friction, straight down the gradient, so over the large
ocean the winds converge meridionally into the thermal equator and the
zonal wind within 3° of the equator is about 0 (−0.19 to +0.09 m/s on the
Earth-parameter world). With the Ekman overturning the coupled loop then
cools the whole equator of the large ocean (about 25 °C from west to east),
with no warm pool, and the narrow ocean between the continents cools to
15–19 °C because the upwelled water's temperature follows the local water
down.

In (as refined below, "The plan"; the owner's decision of 2026-12-01, "The
owner's decision"):
- Equatorial easterlies in the circulation: the trades' easterly carried
  into the equatorial band, where the circulation's frictional balance
  cannot turn the wind (an option of the circulation).
- The temperature of the upwelled water from a thermocline whose depth
  follows the zonal stress along the equator (S. E. Zebiak & M. A. Cane
  1987, Mon. Wea. Rev. 115, 2262–2278, `T_sub(h)`), which also bounds the
  cooling of strong upwelling (an option of the sea surface).
- Both measured in the coupled loop of the Climate stage, as M4-36 measured
  the overturning; the stage itself unchanged.

Out:
- Interannual variability (ENSO): the model is periodic.
- The Climate stage with the warm pool (both options on in the stage, `A`
  and `D` fitted again, the golden values, the bounds planets, the timing,
  the design document's rows): follow-up M4-52 (draft, depends on M4-41),
  the owner's split.
- A Walker circulation of the convective heating (A. E. Gill 1980, "Some
  simple solutions for heat-induced tropical circulation", Q. J. R.
  Meteorol. Soc. 106, 447–462; the atmosphere of Zebiak & Cane 1987): not
  needed for the warm pool on the calibration world (below, "Findings").

## Implementation notes

### The refinement (2026-12-01): a prototype

A scratch prototype outside the repository (`out/M4-41/proto/`: `sync.sh`,
`git archive` of this branch with `extra/proto_thermo.rs`,
`extra/proto_m4_41.rs`, `extra/circ_patch.py` and `hooks.py`, all
env-controlled; logs in `logs/`, maps in `out/M4-41/maps/`; release, this
machine, several runs at a time) ran the coupled loop of the Climate stage
(`coupled_run` with `SeaSurfaceParams::earth()`, M4-49's `A` and `D`) on the
Earth-parameter world of seed 1, 40,000 cells (the calibration world: its
large ocean at 55–160° E on the equator, 105° wide) and 10,000 cells (the
debug world, another world: its large ocean at 165° E–135° W, 60° wide).
The warm pool is measured as the annual water temperature of the large
ocean's equator (|φ| < 3°, ocean cells) in the western third of its
longitudes against the eastern third.

**What `main` has** (40,000 cells; `logs/base40k.log`, `z_base_40k.log`):
the equator of the large ocean at 24.29 °C, from 23.4 °C at 55° E through
25.7 °C at 110° E to 20.0 °C at 160° E (west third 24.79 °C, east third
22.60 °C, +2.20 K), under an annual westerly of up to +1.0 m/s in the west
and an easterly of up to −1.7 m/s east of 105° E; the zonal-mean zonal
wind −2.4 m/s at 18° N and S and −0.01 m/s at the equator; the coldest
annual equatorial water 11.05 °C (the narrow ocean at 134° W). On 10,000
cells (`base10k.log`) the equator is at 18.38 °C and colder in the west
(−1.75 K), under easterlies of −2.6 m/s in the west and westerlies of
+1.6 m/s in the east.

**Why the circulation has no equatorial easterlies.** The frictional
balance of M4-03 gives `u = (r G_e + f G_n)/(r² + f²)`: the trades'
easterly is the Coriolis part `f G_n/(r² + f²)`, which vanishes at `f = 0`,
and with `r` = 4.8 × 10⁻⁵ s⁻¹ the band `|f| < r` reaches 19° on Earth. At
the equator only the zonal pressure gradient remains, whose zonal mean
around a latitude is zero; its zonally varying part is the Lindzen–Nigam
response to the thermal anomaly (R. S. Lindzen & S. Nigam 1987, J. Atmos.
Sci. 44, 2418–2436), already in the model: `u = (R_d h / r) ∂T/∂x`,
21.5 m/s per kelvin per 100 km of the air's temperature, so a contrast of
5 K across a 10,000-km basin makes about 1 m/s, before the smoothing and
the air's smaller contrast. Earth's equatorial easterlies (about −4 to
−6 m/s over the central and eastern Pacific) come from the trades'
momentum, which the boundary layer takes from the free troposphere (B.
Stevens, J. Duan, J. C. McWilliams, M. Münnich & J. D. Neelin 2002,
"Entrainment, Rayleigh friction, and boundary layer winds over the tropical
Pacific", J. Climate 15, 30–44; L. E. Back & C. S. Bretherton 2009, "On
the relationship between SST gradients, boundary layer winds, and
convergence over the tropical oceans", J. Climate 22, 4182–4196), and from
the Walker circulation; in the intermediate models the zonally uniform part
is an "external" easterly of the Hadley circulation, which the coupled
feedbacks (the thermocline and the upwelling) turn into the cold tongue in
the east (H. A. Dijkstra & J. D. Neelin 1995, "Ocean–atmosphere
interaction and the tropical climatology. Part II: Why the Pacific cold
tongue is in the east", J. Climate 8, 1325–1342).

**Findings** (40,000 cells unless said; "years" of the coupled loop, all
settled; the thermocline and the upwelled water of "The plan" below, items
2 and 3, with `T_th` fixed for the prototype):

| run (log) | easterly at the equator | upwelled water | west third / east third, contrast | equator, its 5–10° N / S | coldest equatorial water | heat transport 10/15/20° N | mean, `P₂`, worst band | years |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `main` (`base40k`) | none | `κ` = 0.3, `T_d` | 24.79 / 22.60 °C, +2.20 K | 24.29 °C; +5.44 / +6.33 K | 11.05 °C | 1.90 / 1.86 / 1.73 PW | 288.030 K, −27.984 K, 4.70 K | 28 |
| thermocline, `κ(h)` with `T_d` (`t10k`, 10,000 cells) | none | `κ(h)`, `T_d` | 17.71 / 19.52 °C, −1.81 K (`main` −1.75) | 18.29 °C | 15.97 °C | 1.49 / 1.53 / 1.43 | — | 22 |
| imposed 4 m/s (`e4_40k`) | −4 m/s, Gaussian 5° | `κ` = 0.3, `T_d` | 15.55 / 15.07 °C, +0.48 K | 15.50 °C; +12.3 / +12.3 K | 6.07 °C | 3.17 / 3.00 / 2.73 | 288.805 K, −22.763 K, 8.53 K | 29 |
| the trades' easterly alone (`tr_only_40k`) | the trades', Gaussian 5° | `κ` = 0.3, `T_d` | 18.11 / 16.69 °C, +1.42 K | 17.63 °C; +11.1 / +11.3 K | 7.24 °C | 2.82 / 2.64 / 2.38 | 288.546 K, −24.575 K, 6.90 K | 30 |
| bounded water alone (`c20e0_40k`) | none | `κ(h)`, `T_th` 20 °C | 30.97 / 29.24 °C, +1.73 K | 30.64 °C; +0.45 / +1.13 K | 19.61 °C | 1.11 / 1.24 / 1.16 | 287.530 K, −31.152 K, 7.11 K | 26 |
| imposed 3 m/s (`c20e3_40k`) | −3 m/s | `κ(h)`, 20 °C | 29.82 / 23.66 °C, +6.16 K | 26.85 °C; +4.18 / +4.52 K | 17.91 °C | 1.39 / 1.39 / 1.31 | 287.666 K, −30.348 K, 6.47 K | 25 |
| imposed 4 m/s (`c20e4_40k`) | −4 m/s | `κ(h)`, 20 °C | 28.07 / 22.45 °C, +5.62 K | 25.24 °C; +5.12 / +5.47 K | 17.26 °C | 1.62 / 1.57 / 1.48 | 287.848 K, −29.324 K, 5.58 K | 25 |
| imposed 5 m/s (`c20e5_40k`) | −5 m/s | `κ(h)`, 20 °C | 26.62 / 21.55 °C, +5.08 K | 23.99 °C; +5.70 / +6.09 K | 16.78 °C | 1.82 / 1.74 / 1.65 | 288.029 K, −28.277 K, 4.68 K | 24 |
| imposed 6 m/s (`c20e6_40k`) | −6 m/s | `κ(h)`, 20 °C | 25.47 / 20.91 °C, +4.56 K | 23.04 °C; +6.10 / +6.48 K | 16.40 °C | 2.00 / 1.89 / 1.80 | 288.192 K, −27.298 K, 5.06 K | 22 |
| imposed 4 m/s, `T_th` 17 °C (`c17e4_40k`) | −4 m/s | `κ(h)`, 17 °C | 26.36 / 20.66 °C, +5.69 K | 23.46 °C; +6.25 / +6.72 K | 16.33 °C | 1.86 / 1.77 / 1.67 | 288.025 K, −28.226 K, 4.69 K | 26 |
| imposed 4 m/s, `T_th` 22 °C (`c22e4_40k`) | −4 m/s | `κ(h)`, 22 °C | 29.17 / 23.66 °C, +5.51 K | 26.42 °C; +4.39 / +4.64 K | 17.78 °C | 1.46 / 1.43 / 1.35 | 287.721 K, −30.072 K, 6.20 K | 27 |
| imposed 4 m/s, `c` 2.37 m/s (`c20e4g56_40k`) | −4 m/s | `κ(h)`, 20 °C | 28.25 / 23.34 °C, +4.92 K | 25.87 °C; +4.81 / +5.07 K | 18.64 °C | 1.52 / 1.48 / 1.40 | 287.772 K, −29.782 K, 5.96 K | 26 |
| **the trades' easterly** (`tr_c20_40k`) | the trades', Gaussian 5° | `κ(h)`, 20 °C | **29.49 / 23.41 °C, +6.08 K** | 26.53 °C; +4.40 / +4.72 K | 17.74 °C | 1.43 / 1.42 / 1.34 | 287.701 K, −30.166 K, 6.30 K | 25 |
| the trades', `c` 2.37 m/s (`tr_c20g56_40k`) | the trades' | `κ(h)`, 20 °C | 29.74 / 24.28 °C, +5.46 K | 27.15 °C; +4.07 / +4.31 K | 19.07 °C | 1.33 / 1.34 / 1.26 | 287.620 K, −30.632 K, 6.69 K | 25 |
| the trades', `c` 2.37 m/s, `T_th` 22.6 °C (`tr_c22_40k`) | the trades' | `κ(h)`, 22.6 °C | 30.98 / 25.62 °C, +5.36 K | 28.46 °C; +3.25 / +3.38 K | 19.96 °C | 1.16 / 1.19 / 1.12 | 287.467 K, −31.466 K, 7.38 K | 27 |
| the trades' plateau (`pl_c20_40k`) | the trades' plateau | `κ(h)`, 20 °C | 29.47 / 23.36 °C, +6.11 K | 26.48 °C; +3.53 / +4.31 K | 17.87 °C | 1.60 / 1.54 / 1.40 | 287.732 K, −29.963 K, 6.15 K | 26 |
| the plateau, `c` 2.37 m/s (`pl_c20g56_40k`) | the trades' plateau | `κ(h)`, 20 °C | 29.70 / 24.23 °C, +5.47 K | 27.09 °C; +3.28 / +3.96 K | 19.16 °C | 1.50 / 1.45 / 1.31 | 287.648 K, −30.450 K, 6.55 K | 27 |
| the plateau alone (`pl_only_40k`) | the trades' plateau | `κ` = 0.3, `T_d` | 18.83 / 17.31 °C, +1.52 K | 18.27 °C; +9.37 / +9.59 K | 7.98 °C | 2.92 / 2.71 / 2.44 | 288.568 K, −24.463 K, 6.97 K | 32 |

(`c` the thermocline's wave speed `√(g′H)`, 1.73 m/s unless said. "The
trades'": the easterly of "The plan", item 1, a Gaussian of 5° whose
amplitude is the month's strongest zonal-mean trades, about −2.6 m/s;
"the plateau": between the two hemispheres' strongest zonal-mean trades
the zonal mean raised to their linear interpolation, about −3.0 m/s from
15° S to 15° N, no width.) In short:

1. **The ocean half needs the bounded upwelled water.** With the
   overturning's upwelled water of M4-36/M4-44 (`T_sub = θ − κ (θ − T_d)`,
   `T_d` = `T_fz` on Earth) any equatorial easterly cools the whole equator
   (to 15.5–17.6 °C, the coldest water 6–7 °C, 2.4–3.7 PW): strong
   upwelling relaxes the sea towards `T_fz`. A thermocline that only sets
   `κ` (`κ(h)` with `T_d`) cannot bound that cooling. With the water rising
   from the thermocline's water `T_th` in the equatorial band the equator's
   cooling is bounded by `T_th` and its contrast follows the thermocline.
2. **The atmosphere half needs the easterlies.** Without them the
   thermocline does not tilt (the zonal stress along the equator is
   ±0.01 Pa: ±3 m) and the bounded water alone leaves the equator warm
   (30.6 °C, 0.45 K below its 5–10° N: M4-36's cold equator lost).
3. **Together** they make the warm pool on the calibration world: 4.6 to
   6.2 K across the large ocean for easterlies of 3 to 6 m/s, `T_th` of 17
   to 22.6 °C and `c` of 1.73 and 2.37 m/s, the trades' Gaussian and their
   plateau alike (6.08 and 6.11 K); a warmer `T_th` or a faster `c` warms
   the equator and weakens the tropical heat transport below M4-36's
   1.3 PW at 20° N (1.26 PW with `c` 2.37 m/s, 1.12 PW with 22.6 °C as
   well), the plateau keeping more of it (1.31 PW with `c` 2.37 m/s). With
   the trades' own easterly
   (no fitted amplitude, below) the western third at 29.49 °C, the eastern
   at 23.41 °C, the thermocline from 137 m at 55° E to 60 m at 155° E, the
   annual zonal wind from −2.6 m/s in the west to −4.4 m/s in the east
   (the Lindzen–Nigam response adds the zonal gradient), M4-36's criteria
   kept (4.40 and 4.72 K; 1.43, 1.42, 1.34 PW, the bound 1.3), the coldest
   equatorial water 17.74 °C instead of 11.05 °C, the loop settled in 25
   years (28 in `main`). Maps (`out/M4-41/maps/tr_c20_40k_*.png`, viewed):
   the warm water reaching the equator in the west of the large ocean and
   the cold tongue narrowing eastwards to its eastern coast; easterlies
   along the whole equator, strongest over the cold tongue; the thermocline
   deep in the west of each equatorial stretch and shallow in its east;
   upwelling in a line on the equator with sinking on either side at 2–4°.
4. **The calibration moves** (the equator warmer, the tropics' ocean heat
   transport smaller): 287.70 K and `P₂` −30.17 K with the trades' easterly
   against the targets 288.0 ± 0.3 K and −28.0 ± 0.5 K, so `A` and `D` are
   fitted again when the stage takes it (M4-52).
5. **The debug world** (10,000 cells, its large ocean 60° wide) keeps a
   small contrast in every variant: +0.48 K with the trades' easterly
   (`tr_c20_10k`; +0.55 K with `c` 2.37 m/s and 22.6 °C, +0.23 K with the
   plateau), +0.86 to +1.94 K with imposed 4–6 m/s, its equator at
   23–26 °C, every loop settled in 20–28 years; the criterion is measured
   on the calibration world.

### The plan

1. **The trades' equatorial easterly** (`circulation.rs`; an option of
   `CirculationParams`, `equatorial_easterly_width_rad`, 0 = off, the
   circulation of M4-03/M4-21 bit for bit). Each month, after the balance:
   the zonal means `ū(φ)` of its zonal wind in bands of 1° (area-weighted,
   in index order); `U_t = min(0, ½ (min_{0 ≤ φ ≤ φ_H} ū + min_{−φ_H ≤ φ ≤ 0} ū))`,
   the strongest zonal-mean trades of the two hemispheres within the Hadley
   cell (`φ_H` the cell's edge, M4-03); every cell's zonal wind
   `u += U_t exp(−φ² / (2 L²))`, `L = φ_H / 6` (Earth 5°, the prototype's;
   8-hour days 2.9°; the slowest rotators, whose cell reaches the pole,
   15°) (Earth: `U_t` ≈ −2.6 m/s, the equator's zonal mean from 0 to
   −3.2 m/s). The air that flows towards the equator keeps the trades'
   momentum, which the boundary layer takes down from the free troposphere
   (Stevens et al. 2002) and which the frictional balance loses where
   `|f| ≪ r`: the external easterly of Dijkstra & Neelin (1995), whose
   amplitude here is the planet's own trades, so a planet without trades
   has none. `L` is the model's choice
   (the prototype's 5°, scaled with the cell); the plateau (above) needs no
   width but changes the trades over ±18° (the zonal mean at 5–15° from
   −0.4 to −2.2 m/s to about −3.0 m/s, the open-ocean upwelling at 5–30°
   from 25 to 21 Sv) for the same warm pool, so the Gaussian is proposed,
   the smaller change. The wind stress, the currents, the
   Ekman overturning and the moisture take it as any wind.
2. **The equatorial thermocline** (`sea_surface/thermocline.rs`, new; a
   function of the annual-mean zonal stress, the grid and the ocean mask):
   the equatorial band's stress `τ̄(λ)` in longitude bins of the grid's
   mean spacing (ocean cells within 3 `L_R` of the equator weighted by
   area and `g = exp(−φ²/(2 L_R²))`, `L_R = √(c/β)` the equatorial Rossby
   radius, `β = 2Ω/a`; a bin is ocean where at least half its weight is);
   along each run of ocean bins, west to east, the equatorial balance
   `c² ∂h/∂x = τ̄/ρ₀` (the Sverdrup balance on the equator of the reduced
   gravity models; Zebiak & Cane 1987; F.-F. Jin 1997, "An equatorial ocean
   recharge paradigm for ENSO. Part I", J. Atmos. Sci. 54, 811–829), its
   mean depth `H` over the run (the run's mass), on a ring of ocean around
   the planet the stress less its mean; each ocean cell's depth
   `h = H + g Δh(λ)`. `H` = 100 m (Timmermann et al.'s reference depth of
   the eastern thermocline, below) and `c` = 1.73 m/s, `g′` = 0.03 m/s², a
   density step of about 3 kg/m³ across the thermocline (provisional; the
   first baroclinic mode of the equatorial Pacific, about 2.4–2.9 m/s, tilts
   less and leaves 1.26 PW at 20° N, the findings above); `c` scales with
   `√(g/g⊕)` (the reduced gravity is the planet's gravity times Earth's
   stratification).
3. **The upwelled water** (`sea_surface`, `sea_surface/overturning`; an
   option of `SeaSurfaceParams`, off in `earth()` and `single_layer()`):
   `T_sub,i = θ_i − κ_i (θ_i − T_ref,i)` with
   `κ_i = (1 − g_i) κ + g_i F(h_i)`, `F(h) = κ_max (1 − tanh((h − z₀)/h*))/2`,
   and `T_ref,i = T_d + g_i (T_th − T_d)`: the thermocline's `tanh` of F.-F.
   Jin (1997) and A. Timmermann, F.-F. Jin & J. Abshagen (2003, "A
   nonlinear theory for El Niño bursting", J. Atmos. Sci. 60, 152–165),
   `z₀` = 75 m and `h*` = 62 m (their Table 1, as reproduced by A.
   Roberts, E. Widiasih, A. Timmermann, C. K. R. T. Jones & J. Guckenheimer
   2016, "Mixed mode oscillations of the El Niño–Southern Oscillation",
   arXiv:1511.07472, Table 1), with `κ_max` = 0.972 so that `F(H)` is
   M4-05's `κ` = 0.3: a flat thermocline is the model of M4-49 in `κ`. The
   form stays linear in `θ_i`, so the rows, the return and the budgets keep
   their structure with a per-cell `κ_i` and `T_ref,i` in place of `κ` and
   `T_d` (the rows' right-hand sides `u_i T_ref,i`, the deep ocean's
   `Σ δ_i T_d + Σ u_i (T_ref,i − T_d)`, the frozen cells' excess, the heat
   convergence). `T_th`, the thermocline water's temperature, is Earth's
   20 °C isotherm (the conventional middle of the tropical thermocline) on
   the calibration world: `T_th = T_d + λ (T_w − T_d)`, `T_w` the warmest
   annual-mean sea-level temperature of an ocean cell of the energy
   balance's state that starts the loop (fixed through the loop, no new
   feedback; about 33 °C on the calibration world), `λ` fitted so that
   `T_th` is 20 °C there (about 0.63; provisional, with `κ`, for M4-08;
   Timmermann et al.'s 16 °C under a surfaced thermocline between `T_fz` and
   their 29.5 °C would give 0.57). With 22.6 °C (`λ` = 0.7, 20 °C between
   `T_fz` and the warm pool's 29.5 °C, applied to `T_w`) and `c` 2.37 m/s
   the eastern third is 25.6 °C and the transport at 20° N 1.12 PW
   (above).
4. **The coupled loop** (`coupling.rs`): each year's sea surface takes the
   thermocline of the year's annual stress, as its currents; `T_w` from
   `start`; the year's model otherwise M4-49's. `test_worlds` gains the
   coupled runs with both options (40,000 cells in release, 10,000 in
   debug), as M4-36's.
5. **Tests** (reference values from closed forms and the prototype's maps):
   - the thermocline: a uniform easterly stress over one equatorial run of
     an aquaplanet with two meridional coasts gives the linear tilt
     `Δh = τ̄ (x − x̄)/(ρ₀ c²)` within 1 % of its range and a zero mean; a
     ring of ocean gives `h = H`; a stress that changes sign gives its
     integral; off the equator `h → H` with `g`;
   - the upwelled water: `F(H) = κ` (0.3) to 10⁻¹²; with a flat thermocline
     and `T_th = T_d` the model is M4-49's bit for bit; every sub-step's
     budget closes with the per-cell reference (the existing bound);
   - the easterly: on a zonally uniform month the equator's added wind is
     `U_t` exactly; off, the circulation is M4-21's bit for bit;
   - the criteria below on the coupled loop with the options.
6. **Documents**: `circulation` ("The surface wind", "Limitations": the
   equatorial easterly), `sea_surface` ("The Ekman overturning", "The deep
   water", "Limitations": the thermocline), `coupling` ("The loop"),
   `CHANGELOG.md` (Added). The design document's rows when the stage takes
   them (M4-52).

### The question to the owner (2026-12-01)

The plan above, with the split. Options:

1. **The plan as written** (recommended): the trades' equatorial easterly
   (a Gaussian of `L = φ_H/6`, Earth 5°, of the planet's own strongest
   zonal-mean trades) and the upwelled water of a thermocline that follows
   the zonal stress along the equator, bounded by the thermocline's water
   (`c` = 1.73 m/s, `T_th` 20 °C on the calibration world), both options
   off in the Climate stage; M4-41 measures them in the coupled loop (not
   world-breaking; about 950 lines: code 400, documentation 200, tests
   350), and follow-up M4-52 (draft, depends on M4-41) takes them into the
   stage with `A` and `D` fitted again, the golden values (world-breaking),
   the bounds planets at seeds 1 to 3, the timing and the design
   document's rows 地上風, 海面水温 and 較正.
2. The same with the trades' plateau instead of the Gaussian (no width
   parameter; the same warm pool, 6.11 K, the trades stronger at 5–15°).
3. The equatorial easterlies from a Walker circulation of the convective
   heating (Gill 1980, the atmosphere of Zebiak & Cane 1987) instead: a
   new ticket for that atmosphere first (a damped shallow-water solve each
   month), on which M4-41 then depends; not measured.
4. M4-41 held (`blocked`), the missing warm pool kept as a limitation.

The prototype's evidence for option 1: `tr_c20_40k` above (6.08 K, the
western third 29.49 °C, the eastern 23.41 °C, M4-36's criteria kept, 25
years).

### The owner's decision (2026-12-01)

**The plan as written** (the recommended option, "計画どおり承認"): the
trades' equatorial easterly as a Gaussian of `L = φ_H/6` (Earth 5°) whose
amplitude is the planet's own strongest zonal-mean trades; the thermocline
with `c` = 1.73 m/s, `T_th` 20 °C on the calibration world and `κ(h)` the
`tanh` of Timmermann et al. (2003); the split: M4-41 builds both as options,
off in the Climate stage, and measures them in the coupled loop (not
world-breaking); M4-52 (draft, depends on M4-41) takes them into the stage
with `A` and `D` fitted again, the golden values, the bounds planets and
the design document (world-breaking).

## Acceptance criteria

- [x] The thermocline, the upwelled water and the easterly pass their unit
      tests (plan, item 5): the linear tilt within 1 % with a zero mean,
      `h = H` on a ring, `F(H) = κ`, M4-49's model bit for bit with a flat
      thermocline and `T_th = T_d`, the budgets closed, `U_t` at the
      equator.
- [x] Earth (the coupled loop with both options, 40,000 cells, seed 1,
      release): the large ocean's equator (|φ| < 3°) at least 4 K warmer in
      its western third than in its eastern third (prototype 6.08 K), the
      western third at least 28 °C (29.49 °C) and the eastern at most 25 °C
      (23.41 °C); M4-36's criteria kept in that loop (the equator at least
      2 K colder than its 5–10° N and S: 4.40, 4.72 K; at least 1.3 PW
      northwards at 10°, 15° and 20° N: 1.43, 1.42, 1.34 PW); the coldest
      annual equatorial water at least 15 °C (17.74 °C; `main` 11.05 °C);
      the loop settled within 35 years (25). Debug (10,000 cells): the loop
      settled, every value finite.
- [x] Without the options every golden value is unchanged (the Climate
      stage keeps M4-49's model).
- [x] Maps in `out/M4-41/` (the annual sea-surface temperature, the zonal
      wind, the thermocline's depth and the vertical velocity of the loop
      with the options, against the stage's) viewed and described.
- [x] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim warm_pool
cargo test --release -p kuniumi-sim thermocline
```

The prototype in `out/M4-41/proto/`, the maps in `out/M4-41/maps/`.

## Result

What was done (the plan as the owner approved it):
- **The circulation** (`circulation.rs`):
  `CirculationParams::equatorial_easterly_width_rad` (0 in `for_planet`,
  off: the circulation of M4-21 bit for bit), `with_equatorial_easterly()`
  (`L = min(φ_H, π/2) · EQUATORIAL_EASTERLY_WIDTH_FRACTION`, 1/6: Earth 5°);
  each month, after the balance, `u += U_t exp(−φ²/(2L²))` with `U_t` the
  mean of the hemispheres' strongest zonal-mean trades within the Hadley
  cell (bands of the grid's mean spacing); documented in "The equatorial
  easterly" and "Limitations".
- **The thermocline** (`sea_surface/thermocline.rs`, new; re-exported by
  `sea_surface`): `Thermocline` (`depth_m`, `weight`, `flat`),
  `equatorial_thermocline` (the equatorial balance along each run of ocean
  bins, a ring taking its stress less its mean),
  `thermocline_wave_speed_m_s`, `equatorial_radius_m`, `upwelled_contrast`
  (`κ F₁(h)/F₁(H)`, `κ` itself at `H` bit for bit),
  `warmest_water_temperature_k`, `thermocline_water_temperature_k`.
- **The sea surface** (`sea_surface.rs`, `sea_surface/overturning.rs`):
  `SeaSurfaceParams::thermocline` (off in `earth()` and `single_layer()`)
  and its parameters `thermocline_depth_m` (100 m),
  `thermocline_stratification` (`g′/g`, Earth's `g′` 0.03 m/s²),
  `thermocline_entrainment_depth_m` (75 m), `thermocline_sharpness_m`
  (62 m), `thermocline_water_fraction` (`λ` = 0.625), validated (the
  overturning needed, the largest contrast at most 1);
  `SeaSurfaceModel::with_thermocline`, `from_stress_with_waters` and
  `thermocline()`; the per-cell `κ_i` in the overturning's couplings and
  the heat `u_i (T_ref,i − T_d)` of the warmer water
  (`Overturning::set_reference`) in the rows' right-hand sides, the deep
  ocean's constant and `ocean_heat_convergence_w`; documented in "The
  thermocline", "The deep water", "Limitations".
  `OceanParams::surface_gravity_m_s2` for the reduced gravity.
- **The coupled loop** (`coupling.rs`): `coupled_run_with` (the
  circulation's parameters beside the sea surface's; `coupled_run` is it
  with `CirculationParams::for_planet`, bit for bit); with the thermocline
  `T_w` of the energy balance's state once and each year's `T_th` from the
  year's deep water; "The loop", steps 1 and 3.
- **Tests**: `sea_surface/thermocline/tests.rs` (11 tests: the wave speed
  and the Rossby radius, the contrast, the parameters, the linear tilt of a
  uniform easterly, the ring and the calm stress, the turning stress, the
  warmest and the thermocline's water, the flat thermocline bit for bit,
  the budgets, the constructor's panic, the warm pool in the coupled loop),
  three of the easterly in `circulation/tests.rs`; `test_worlds`:
  `warm_pool()`, `warm_pool_circulation()`,
  `earth_warm_pool_coupled_reference()`, and the large-ocean helpers
  (`large_ocean`, `within`, `band_mean`) moved there from the overturning's
  tests.
- `CHANGELOG.md` (Added); M4-52 (draft) in `docs/tickets/README.md`.

Deviations from the plan:
- `λ` = 0.625, fitted on the calibration world's energy balance, whose
  warmest annual-mean sea is at 306.234 K (33.08 °C; the plan said about
  0.63 and 33 °C): its thermocline water at 20.003 °C.
- The easterly's bands are of the grid's mean spacing (1.017° on 40,000
  cells, 177 bands) instead of the prototype's 1°, so that coarse grids
  average over several cells a band.
- `with_overturning_and_deep_water` (and `with_overturning`) panic with the
  thermocline's parameters, which need `with_thermocline`, rather than
  ignoring them; `from_stress_with_deep_water` with them is
  `from_stress_with_waters` with `T_th = T_d`.
- The loop takes the circulation's parameters through `coupled_run_with`,
  the existing `coupled_run` unchanged.

Evidence (release, this machine, unless said; logs and maps in `out/M4-41/`):

1. Criterion 1 (the unit tests). `the_wave_speed_and_the_rossby_radius_of_earth`
   (`c` = √3 m/s, `L_R` = 275,069 m); `the_contrast_follows_the_thermocline`
   (`κ(100 m)` = 0.3 bit for bit, Python values to 10⁻¹⁴);
   `a_uniform_easterly_tilts_the_thermocline_linearly` (75 equatorial
   cells, worst 1.83 m of a range of 614.7 m, 0.30 %; beyond 3 `L_R` at
   most 3.24 m); `a_ring_of_ocean_or_no_zonal_stress_keeps_the_thermocline_flat`
   (within 10⁻⁹ m; the calm stress the flat thermocline bit for bit);
   `a_stress_that_turns_piles_the_water_where_it_converges` (2.89 m of
   307.4 m); `a_flat_thermocline_is_the_model_without_it` (a year of
   sub-steps of both layers, every value bit for bit, and the heat
   convergence); `the_thermocline_closes_the_budgets` (largest imbalance
   6.5 × 10⁻⁷ W/m², the deep ocean's heat up to 8.72 W/m², the convergence
   summing to −0.63 W of 8.0 × 10¹⁵ W); `the_equatorial_easterly_carries_the_trades`
   (the added wind `U_t exp(−φ²/(2L²))` within 10⁻¹² m/s at every cell in
   every month, `U_t` −3.14 to −3.28 m/s on the energy balance's winds,
   the pressure and the meridional wind unchanged); since the review
   (R1-1, R1-2) `the_thermocline_s_water_warms_the_equator_s_upwelled_water`
   (every cell's coupling and heat beyond `T_d` against `κ_i` and
   `κ_i max(δ, 0) g (T_th − T_d)` in every month; with `T_th = T_d + 20 K`
   all 62 upwelling cells of the band warmer, by 1.38 K, against −0.51 K
   beyond it, where the deep ocean returns 0.36 PW less; it fails against
   the sign's mutant), `the_band_s_stress_is_weighted_towards_the_equator`
   (the share `erf(1/√2)/erf(3/√2)` of an easterly within `L_R`, worst
   1.80 m of 614.7 m, the stress beyond `3 L_R` left out) and
   `an_island_is_a_coast_where_it_holds_half_the_band_s_weight` (an island
   to 0.3 `L_R` leaves a ring, flat within 2 × 10⁻¹² m; one to 1.5 `L_R` a
   coast, the thermocline 398 m deep east of it and at −198 m west of it,
   the unbounded balance of "Limitations"). Debug: the 13 new tests of the
   first filter passed before the review (`out/M4-41/debug_thermocline.log`,
   365 s), and every test in the full debug runs of `mise run ci` (below).
2. Criterion 2 (Earth's warm pool).
   `earth_has_a_warm_pool_with_the_easterly_and_the_thermocline`: 25
   years, accelerated from year 13; the large ocean 55–160° E; western
   third 29.48 °C, eastern 23.40 °C, +6.08 K (bounds 4 K, 28 °C, 25 °C;
   the stage's loop 24.79 and 22.60 °C, +2.20 K); the equator 26.52 °C,
   4.40 and 4.72 K colder than its 5–10° N and S (bound 2 K); 1.43, 1.42,
   1.34 PW northwards at 10°, 15°, 20° N and −1.49, −1.57, −1.53 PW at
   10–20° S (bound 1.3); the coldest annual equatorial water 17.74 °C at
   168° E (bound 15 °C; the stage's 11.05 °C); the zonal wind −3.22 m/s in
   the western third and −4.32 m/s in the eastern. Debug (10,000 cells, its
   large ocean 165° E–135° W): 23 years, settled, every value finite;
   23.98 and 23.57 °C (+0.41 K), 2.44 and 5.39 K, 1.20, 1.22, 1.15 PW,
   19.55 °C.
3. Criterion 3 (no golden value changes): the options are off in the
   stage; `mise run ci` passes with every golden test unchanged (below).
4. Criterion 4 (maps, `out/M4-41/maps/final/`, 40,000 cells, the loop with
   the options against the stage's loop, viewed; a scratch renderer,
   `out/M4-41/render/`): `warm_sst_tropics.png` (288–306 K): the warm water
   reaches the equator in the west of the large ocean, east of the island
   at 50° E, and the cold tongue narrows and cools eastwards to the
   continent at 165° E; `sst_less_base.png` (±8 K; −10.0 to +13.8 K): the
   equator of the large ocean up to 8 K and more warmer in its west and
   about as cold in its east, the narrow ocean west of the central
   continent much warmer at its coasts (its cold spots gone), the
   subtropics and extratropics slightly cooler (under 1 K); `warm_depth.png`
   (0–200 m; 39 to 150 m): 100 m off the equator, along the equator deep
   (about 140–150 m) in the west of each stretch of ocean and shallow
   (about 40 m) against its eastern coast; `wind_east_less_base.png`
   (±4 m/s; −4.1 to +0.8 m/s): an easterly band added along the whole
   equator, over the large ocean strongest in its west and centre (about
   −3.6 m/s at 55° E and −3.9 m/s at 100° E) and weakest over the cold
   tongue (−2.8 to −2.9 m/s at 140–155° E; the review's profile, R1-4),
   where the total easterly is strongest (−4.4 to −4.5 m/s), the
   westerlies at about 40–45° slightly stronger (up to +0.8 m/s);
   `warm_vertical.png` (±100 m/yr; −1,870 to +1,667 m/yr at single coastal
   cells): a line of upwelling on the equator with sinking at 2–4° on
   either side, against the stage's upwelling bands off the equator
   (`base_vertical.png`).
5. Criterion 5. `mise run ci` passes on the branch at dedcec3 (the code,
   tests and documents after the review's round 1; `out/M4-41/ci2.log`,
   35 min 2 s; before it at ebbe617, `ci1.log`, 35 min 11 s, and the
   reviewer's at 9ebbcfa, `out/review/M4-41/ci.log`): fmt, clippy
   `-D warnings`, rustdoc, the browser build's lints, 2,477 tests summed
   over debug and release (kuniumi-sim 742 in debug, 901 s, and 736 in
   release, 509 s), 0 failed, MSRV 1.85.0, cargo-deny (advisories, bans,
   licences and sources ok).

Review: round 1 (APPROVE; the reviewer ran `mise run ci` at 9ebbcfa,
re-ran the 14 new tests and the warm pool with its own equatorial profile,
recomputed the closed forms in Python, regenerated the maps, checked the
rows, the return and the deep constant against `T_sub = θ − κ_i (θ −
T_ref,i)`, ran seven extreme planets with both options and a sign mutant;
`out/review/M4-41/`), with five minor findings and three nits, all
addressed: R1-1 (the sign and place of the thermocline's water untested;
the sign mutant passed every unit test): the test
`the_thermocline_s_water_warms_the_equator_s_upwelled_water`, which fails
against it; R1-2 (the band, its weighting and the half-weight rule
untested): the tests `the_band_s_stress_is_weighted_towards_the_equator`
and `an_island_is_a_coast_where_it_holds_half_the_band_s_weight`; R1-3
(the unbounded depth and the warming of a cold mixed layer undocumented):
both in `sea_surface`'s "Limitations" with the review's numbers and in
M4-52's scope; R1-4 (the wind map's description): corrected; R1-5 (the
new panic of `with_overturning` and `with_overturning_and_deep_water`):
in their `# Panics`; R1-6 to R1-8 (nits: the band count's comment, 1.017°,
the debug test count): fixed.

Follow-ups: M4-52 (draft, the owner's split: the Climate stage with the
warm pool, `A` and `D` fitted again, the golden values, the bounds planets,
the design document).

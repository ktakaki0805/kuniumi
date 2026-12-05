# M4-58 The upwelled water no warmer than the mixed layer

- Status: done
- Milestone: M4
- Depends on: M4-53, M4-54
- Crates: kuniumi-sim (stages/climate: sea_surface and its submodules overturning, thermocline and two_layer, test_worlds, the documentation of coupling and the stage, and their tests; the bounds tests' list and documentation in lib.rs), kuniumi-cli (tests: the climate's golden values)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08, D-22

## Goal

The water that the Ekman overturning brings up never warms a mixed layer
colder than it, as a stably stratified column would not, without slowing
the coupled loops.

## Scope

Found by M4-53 (its "The refinement"; the owner's decision of 2026-12-04
leaves the warming as measured and sends it here):

- The thermocline's water `T_ref,i` warms colder mixed layers: on the
  bounds planets (1,000 cells, seeds 1 to 3) on 104 of the 405, at most
  2.5 × 10¹⁵ W against 3.2 × 10¹⁵ W of cooling (corner 112 at seed 2),
  nearly as much as the cooling on corners 88 and 90 at seed 3; off the
  box (M4-38's 864) more than the cooling on 135, the small seas of the dry
  corners 16–19 and orbit 0 at obliquity 90°, e = 0.6, whose `T_w` of the
  energy balance's state lies far above their coupled equator; Earth on
  40,000 cells 2.3 TW against 2.65 PW.
- The deep water `T_d`, the coldest *annual* mean (M4-44), warms the
  winter mixed layers of slow orbits: 42–43 % of the upwelled volume on
  corners 124 and 126 (10 bar, a 10-year orbit).
- M4-53's prototype bounded the thermocline's excess by the year before's
  monthly mean of the mixed layer (linear within the year): the warming
  fell to 10¹¹ W and Earth's calibration moved by 0.005 K, but the loops
  took 3 to 15 % more years and several did not settle (corner 114 at seed
  3 of the bounds tests, orbit 0 at seed 8 off the box), the lag being a
  variable the loop's acceleration does not take.

In: an exact bound within the sub-step (the upwelled water at
`min(T_ref,i, θ_i)`, a piece of Newton's iteration like the water at `T_fz`
under ice, in every solve of the sea surface: the months, the frozen
sub-steps, the partial years, the warm start and the balance step), or
another remedy without the lag; the deep water's winter warming measured
with it; the owner's choice; Earth's calibration kept.

Out:
- The hot 10-bar water worlds' slow loops (M4-54).

## Implementation notes

### The refinement (2026-12-05): a prototype

A scratch probe outside the repository (`out/M4-58/probe/`, M4-54's
with a new prototype): `sync.sh` builds `main` at 4138c35 with the
prototype `proto.patch` and the probes of `extra/` (`proto_stage.rs`,
the stage's `climate` of a planet; `a_proto58.rs`, Earth's coupled
references; `proto_render58.rs`, maps), each hook off by default:
`PROTO_CAP=f|t` (the law below), `PROTO_CAP_NOWARM` (not in the warm
start), `PROTO_TH` (the accounting below), `PROTO_TRACE`, `PROTO_DUMP`;
`scan_stage.sh` runs a list (`lists_bounds.txt` the 135 planets of the
bounds tests at seeds 1 to 3, `lists_hot1k.txt` corners 112–127 at seeds
1 to 10, `lists_warn.txt` M4-38's 864, `lists_hot10k.txt` M4-46's 11 hot
water worlds at seeds 1 to 3 on 10,000 cells), `th.py`, `cmp.sh` and
`climate_change.py` summarise and compare, `earth.sh` runs Earth's
calibration, warm pool and periodic-state tests (40,000 cells) and the
debug world (10,000); release, this machine. Without a hook the probe is
`main` bit for bit (`scan/b_main` against `scan/b_base`, 405 of 405; the
dump of Earth's stage on 10,000 cells, `cmp`).

**The law.** Each cell's upwelled water is `θ_i − κ_i (θ_i − T*_i)`
with, in place of `T_ref,i = T_d + g_i (T_th − T_d)` ("The
thermocline"):

- **F** (the full bound): `T*_i = min(T_ref,i, θ_i)`: no upwelled water
  warmer than the mixed layer it rises into, neither the thermocline's
  nor the deep water's; under full ice (`θ = T_fz`) the water rises at
  `T_fz`, so a frozen cell no longer takes the heat `c_i (T_d − T_fz)`
  of a warm deep water (M4-44).
- **T** (the thermocline's excess only): `T*_i = min(T_ref,i, max(θ_i,
  T_d))`: M4-44's deep water as it stands, the thermocline's water at
  most the mixed layer's above `T_d`.

Both are piecewise linear in `θ_i` (F convex, as the water at `T_fz`
under ice; T with slopes `u`, 0, `u`) and are a third set of masks of
Newton's method in the sub-step, next to the enthalpy's pieces and the
water under ice: where `T* = θ` the cell's coupling is `−δ_i` (its water
rises at its own temperature) and its reference heat `r_i = u_i (T_ref,i −
T_d)` leaves its row and the deep ocean's constant; where `T* = T_d` (T
only) `r_i` leaves. The prototype takes them in the months' sub-steps
(both layers), the frozen sub-steps of the partial years (the seas' own
states, and the other cells' at their ends in the return), the ocean's
heat convergence at the monthly means, and, but with `PROTO_CAP_NOWARM`,
the warm start (at its annual state, which has no water under ice: a
cell below `T_fz` is read at its temperature); the annual operator of the
balance step and of the partial years' answer keeps `ū` (an
approximation of the year's map, as the answer's advection already is,
which does not move the fixed point).

**The accounting** (`PROTO_TH`): in each month sub-step of the loop's
last year, at its end and with the masks its last solve used, the
upwelled water's heat `u_i (T*_i − θ_i) R²` of each upwelling ocean cell,
split into warming (positive; the thermocline's own the part above
`max(θ_i, T_d)`, the deep water's the rest) and cooling, averaged over the
year's 48 sub-steps. M4-53's metric at the monthly means is printed too
(Earth on 40,000 cells: 1.08 TW in the sub-steps, 0.93 TW at the monthly
means). With M4-54's mixing the numbers of M4-53 and of "Scope" moved.

**`main`** (4138c35; `scan/b_base`, `h_base`, `w_base`, `t_base`,
`logs/earth_base.log`):
- The bounds planets (405 runs): the upwelled water warms a colder mixed
  layer on 167; the thermocline's water on 100, at most 2.52 × 10¹⁵ W
  against 2.97 × 10¹⁵ W of cooling (corner 114 at seed 3), on corner 90
  at seed 3 the warming (1.95 × 10¹⁴ W, the thermocline's 1.88) above the
  cooling (1.91); the deep water below `T_d` on 161, at most 1.34–1.45 ×
  10¹⁵ W against 3.5–3.7 × 10¹⁵ W on orbit 1 (obliquity 90°, e = 0.99,
  10 bar; 41–42 % of the upwelled volume) and 43–44 % of the volume on
  corners 124 and 126 (up to 8.8 × 10¹⁴ W).
- Corners 112–127 at seeds 1 to 10 (160): on 156, the thermocline's on
  105 (at most 2.59 × 10¹⁵ against 3.09 × 10¹⁵ W, corner 114 at seed 4),
  the deep water's on 143.
- M4-38's 864: on 487, the thermocline's on 385 and above the cooling on
  139 (orbit 0 at seed 4, 90°, e = 0.6: 3.31 × 10¹⁵ against 2.21 × 10¹⁵ W;
  corner 19 at seed 3, 90°, e = 0.6: 5.32 × 10¹⁴ against 3.94 × 10¹³ W),
  the deep water's on 417 (up to 57 % of the upwelled volume below `T_d`
  on corner 51 at 60°, e = 0.3).
- The hot water worlds on 10,000 cells (33): on 21, the thermocline's on
  18 and above the cooling on 6 (corner 112 at seeds 1 to 3: 1.26 ×
  10¹⁶ against 9.95 × 10¹⁵ W).
- Earth: on 40,000 cells 1.08 TW (0.73 % of the upwelled volume) against
  2.75 PW; none on 10,000 cells nor on 1,000 at seeds 1 to 3.

**The variants** (F and T with the warm start, F-nw and T-nw without):
with each, every warming above is 0 in every last year (F), or the
thermocline's (T; the deep water's about as on `main`, orbit 1 at seed 3
1.45 × 10¹⁵ W); no sub-step of a last year leaves its masks unsettled,
Newton's iterations a sub-step 1.000–1.008 on average over each 1,000-cell
scan (`main` 1.000–1.001). The loops (not
periodic after 100 years, with the last year's change; coupled years
summed):

| Variant | Bounds, seeds 1–3 | Years | At seed 3 | 112–127, seeds 1–10 | Years | The 864 | Years | Bounds runs differing |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `main` | 114 s2 (6.4 × 10⁻³ K), 114 s3 (0.060 K) | 4,044 | 114 | 112 s8, 114 s2, s3 | 3,266 | 11 (corner 48 at 0°) | 13,956 | |
| F | 112 s1 (0.84), 112 s2 (0.83), 114 s3 (0.34) | 3,986 | 114 | 4 (112 s1, s2, s5, 114 s3) | 3,218 | **12** (+ corner 16 s8, 0°, e = 0.0167: 39 K) | 13,122 | 338 |
| T | 112 s1 (0.23), 114 s3 (0.81) | 4,032 | 114 | 3 (112 s1, 114 s3, s9) | 3,329 | 11 | 13,927 | 116 |
| **F-nw** | **112 s1 (1.74)** | **4,031** | **none** (114 in 69 years) | 3 (112 s1, s8, 114 s8) | 3,341 | 11 | 13,960 | 161 |
| T-nw | 112 s2 (0.29) | 4,064 | none (114 in exactly 100) | 3 (112 s2, s5, 114 s9) | 3,346 | 11 | 13,959 | 114 |

The hot water worlds on 10,000 cells (`scan/t_*`): `main` all 33 settle,
1,260 years summed; F-nw 32 (corner 114 at seed 1 not: 2.5 K in its
100th year, settling in 204 years when run on to 300), 1,104 years,
corner 112 at seeds 1 to 3 in 35–37 instead of 75–90; T-nw 32 (corner
114 at seed 2 not: 0.27 K), 1,185 years. Corner 114 at seed 2 is a
planet of the release test `the_hot_water_worlds_settle_on_finer_grids`
(M4-46's, with corner 114 since M4-54; within 60 years: F-nw 24, T-nw not
periodic). At seeds 4 to 6 (`scan/s_*`, corners 112–114, 10,000 cells):
`main` all 9 settle (478 years); F-nw 6 (corner 113 at seed 5, 0.020 K; corner 114 at
seeds 4 and 6, 0.13 and 0.096 K), 547 years; T-nw 7 (corner 114 at seeds
4 and 5, 0.28 and 1.44 K), 616 years. So of the 18 loops of corners
112–114 at seeds 1 to 6 on 10,000 cells, which M4-54 settled, F-nw leaves
4 and T-nw 3.

**Earth** (the world of seed 1): on 40,000 cells `main` 288.135 K, `P₂`
−27.534 K, the worst band 4.70 K, 1.0973 m/yr, 23.77 kg/m², the warm pool
29.72 and 24.01 °C (+5.72 K), the equator 3.11 and 3.38 K below its
5–10° N and S, the coldest equatorial water 18.91 °C, 1.29, 1.33 and
1.29 PW northwards at 10–20° N and 1.36, 1.44 and 1.42 PW southwards, 26
years relaxed from 22; F-nw (and F, T, whose only difference on Earth,
where `T_d = T_fz`, is the warm start) 288.136 K, −27.531 K, 4.70 K,
1.0973 m/yr, 23.77 kg/m², 29.72 and 24.00 °C (+5.72 K), 3.12 and 3.38 K,
18.91 °C, 1.29, 1.33, 1.29 and 1.37, 1.44, 1.42 PW, 26 years from 22; the
cap acts in 4,966 cell-sub-steps over the loop, at most 1.49 TW. On
10,000 cells (the debug world) every printed number the same (24 years;
the cap acts in no month sub-step, the states within 4 × 10⁻¹² K: the
masks of the frozen seas' tiny `r_i` and of intermediate iterates change
Newton's path), on 1,000 cells at seeds 1 to 3 the same years (16, 15,
19). The four Earth tests pass with each variant.

**The climates** (`climate_change.py`, the annual sea-level temperature
of the ocean cells, F-nw and T-nw less `main`, 1,000 cells): the global
means within 0.03 K but on the small seas of corner 19 (0.17 K); corner
122 at seed 3 0.57 and 0.48 K RMS, its western equator up to 2.9 K
colder; orbit 0 at seed 4, 90°, e = 0.6, 9.1 and 5.7 K RMS, its equatorial
basins up to 37 and 22 K colder (the thermocline's water of `T_w`, the
energy balance's warmest water, above the coupled equator), the rest up
to 8 K warmer (the deep ocean returns the heat by area); corner 19 at
seed 3, 90°, e = 0.6, 4.7 K RMS, up to 18.5 K colder; corners 88 and 90
at seed 3 1.3–2.0 and 1.2–1.6 K RMS; the deep water's part (F less T):
corners 124 and 126 0.12 K RMS, orbit 1 at seed 3 0.29 K RMS (its winter
seas up to 1.65 K colder); Earth's world of seed 3 unchanged. Maps in
`out/M4-58/maps/` (`orbit0_s4_o90_e0.6_f_less_main_*`,
`corner122_s3_f_less_main_*`, `orbit1_s3_f_less_main_*`), viewed: on
orbit 0 the equatorial band, the planet's coolest water (about 390–400
K against 500 K at the poles), cools in its western basins and around
120° E, the higher latitudes warm by a few kelvin; on corner 122 the
equatorial row cools in the western half, ±50° warm by up to 1.5 K; on
orbit 1 the mid-latitude seas cool by up to 1.65 K.

**Findings.**
- The exact bound removes the warming in every sub-step without slowing
  the loops: years summed within −0.3 % and +2.5 % of `main` without the
  warm start's cap (−6.0 % to +1.9 % with it), Newton's iterations a
  sub-step unchanged to 1 %.
- The hot water worlds of 10 bar and 8-hour days (corners 112–114) stay
  chaotic on 1,000 cells, each variant moving which of their seeds take
  more than 100 years, as M4-53 and M4-54 found; on 10,000 cells, where
  M4-54's mixing settled all 18 of their loops at seeds 1 to 6, each law
  leaves 3 or 4 (corner 114 at seed 1 with F-nw settles when run on, in
  204 years), while corner 112's settle in about half the years. Their
  thermocline's water warmed more than their whole upwelling cooled
  (corner 112 at seeds 1–3); the law removes a large term of their
  balance.
- The warm start's cap moves only the start (the fixed points are the
  sub-steps'), and its annual state has no water under ice, so the law
  there reads a cell below `T_fz` at its temperature: with it F loses
  corner 16 at seed 8, 0°, e = 0.0167 off the box (a dry planet's 34-cell
  sea, its loop wandering by 2 to 160 K a year from year 2; without it,
  72 years as on `main`) and keeps corner 114 at seed 3.
- The deep water's warming is widespread (161 of the 405, 417 of the 864)
  but changes the climates little (≤ 0.3 K RMS on the planets above);
  the thermocline's changes the planets whose `T_w` lies far above their
  coupled equator by up to tens of kelvin.

### The plan (option 1, recommended: F-nw)

1. **The law** (`sea_surface.rs`): a new parameter
   `SeaSurfaceParams::stable_column: bool` (on in `earth()`, off in
   `single_layer()`, in `test_worlds::overturning()` and `coastal()` (the
   machinery models) and in the coupling tests' `unmixed()` (the stage of
   tickets M4-52 to M4-57, the models of M4-56's and M4-57's tests), which
   so stay bit for bit; documented in "The stable column", a new section
   after "The thermocline"): with the Ekman
   overturning each upwelling cell's water rises at
   `T*_i = min(T_ref,i, θ_i)` (`T_ref,i = T_d` without the thermocline).
   A private `enum Upwelled { Reference, Own }` per cell, `Own` where
   `stable_column`, `δ_i > 0` and `θ_i < T_ref,i` strictly (so that a
   model with no water warmer than its mixed layer is the model without
   the law, bit for bit), with `coupling_in(month, i, state)` (`c_i` or
   `−δ_i`) and `reference_heat_in(month, i, state)` (`r_i` or 0).
2. **The solves**: the masks in Newton's method of `step` and
   `step_two_layer` (the states from the iterate and from the guess, the
   termination when no state changes, `IcedSystem` keyed by them too, the
   single layer's open-water fast path only without `Own`), of
   `frozen_substep` and `frozen_substep_two_layer` (the seas' own states;
   the other cells' at their ends in the return), the budgets
   (`SeaSurfaceBudget::upwelling_w_m2`) and `ocean_heat_convergence_w`
   (the states at the monthly means; its documentation notes the new
   kink); the warm start, the balance step and the partial years' answer
   unchanged (documented: their annual operator takes `ū`, an
   approximation that does not move the fixed point; the warm start's
   annual state has no water under ice).
3. **Tests first** (each failing on `main` where it can compile against a
   stub with the parameter off): by hand, `one_flux_from` with a deep
   water of 300 K above the mixed layer's 290 K, the single layer: cell
   `a`'s water rises at its own temperature, `m_a (T'_a − T₀) = s_a H`,
   `m_b (T'_b − T₀) = q (T'_a − T'_b) + s_b H`, `H = q (T'_b − T'_a)`, the
   budget's upwelling `H` (Cramer's rule, as
   `upwelling_and_subduction_by_hand_with_a_deep_water`); the frozen cell
   of `a_frozen_cell_takes_the_heat_of_a_warm_deep_water` takes none
   (`a` stores `s_a H`, `H = q (T'_b − T_fz)`); with the mixed layer the
   same planet conserves heat within the two layers' tolerance and the
   budget's upwelling is `q (T'_b − T'_a)` of its surfaces; Earth on
   10,000 cells with the thermocline's water at 330 K: in every sub-step
   of a year from the warm start the budget's upwelling is the deep
   ocean's heat of `T* = min(T_ref, θ)` at the sub-step's end computed by
   the test, with some cells capped, every cell's upwelled water at most
   its mixed layer; the frozen sub-steps of two layers with a warm deep
   water and the law within 2 × 10⁻⁶ K of the whole sub-steps (as M4-38's
   and M4-54's); `T_th = T_d = T_fz`: a year bit for bit with the law on
   and off; the parameters (`earth()` on, `single_layer()` off).
4. **The measured tests**: Earth's calibration and warm pool (40,000
   cells) and periodic state measured again (the bounds hold:
   288.136 K, −27.531 K, 4.70 K; +5.72 K; 26 years);
   `the_hot_water_worlds_settle_on_finer_grids` (corner 114 at seed 2 in
   24 years with F-nw, corners 57 and 59 at seed 3 in 15 and 13); the
   bounds tests' `UNSETTLED_SEA_SURFACE` from `[114]` to `[]` (corner 114
   at seed 3 in 69 years) with its documentation; the CLI's warnings test keeps corner
   112 at seed 8 (1.69 K in its 100th year with F-nw).
5. **Golden values**: the stage's and Earth's sea surface and coupled
   state on 10,000 cells and the CLI's climate fields recorded again if
   they change (the debug world's states move by up to 4 × 10⁻¹² K; the
   machinery models stay); a world-breaking change: the Climate stage
   wherever upwelled water was warmer than its mixed layer (the hot
   worlds, the slow orbits' winter seas, frozen seas over a warm deep
   water) and, by rounding, elsewhere.
6. **Documents**: `sea_surface` (the introduction, "The stable column",
   "Time stepping" (the masks), "The deep water" (the frozen cell's heat
   gone), "The thermocline" (`T*` in place of `T_ref`), "Limitations"
   (the warming paragraph replaced by what the law does and its measured
   climates)), `coupling` and `climate.rs` where they cite the
   unsettled loops, `lib.rs` (the bounds tests' scan and list), the
   design document's row 海面水温 (湧き上がる水は、その海の混合層より暖かく
   ならない) and 計算の流れ where it cites M4-58; `CHANGELOG.md`
   (Changed, World-breaking).
7. **Measurements** into `out/M4-58/`: the branch's stage (without hooks)
   on the four scans against the prototype's `*_f_nw` lines (the same
   lines expected), Earth on 1,000, 10,000 and 40,000 cells; the
   accounting with a probe on the branch; maps of orbit 0 (seed 4, 90°,
   e = 0.6), corner 122 at seed 3 and orbit 1 at seed 3 against `main`,
   viewed.
8. **Follow-up** (a new draft after this ticket in
   `docs/tickets/README.md`, if the owner accepts the loops left): M4-59,
   the hot 10-bar water worlds' loops on 10,000 cells under the stable
   column (corners 112–114 at seeds 1 to 6).

Size: about 800 changed lines (code 200, tests 300, documents 150, this
ticket 150).

With option 2 (T-nw) the law is `T*_i = min(T_ref,i, max(θ_i, T_d))`
(three states: `Reference`, `Own`, `Deep`), the frozen cell keeps M4-44's
heat, the hand tests take a thermocline (`with_thermocline` with a
weight of 1 at cell `a`) instead of the deep water, and the bounds tests'
list becomes `[]` with corner 114 at seed 3 settling in exactly 100 years
(at the edge: the list may need corner 114 again). With option 3 the
warm start takes the law too (its annual state, a cell below `T_fz` at
its temperature): the bounds tests' list keeps `[114]` and the off-box
scan has corner 16 at seed 8 unsettled.

### The question to the owner (2026-12-05)

Which law, and where. Options:

1. **F-nw** (recommended): no upwelled water warmer than its mixed layer,
   neither the thermocline's nor the deep water's (frozen seas over a
   warm deep water no longer warmed from below), in every sub-step (the
   months and the partial years), not in the warm start; the goal in
   full. Loops: on the bounds planets one not settled (corner 112 at seed
   1; `main` two, corner 114 at seeds 2 and 3), 4,031 years (4,044), the
   bounds tests' list empty at seed 3; corners 112–127 at seeds 1–10
   three (three); the 864 the same 11; on 10,000 cells 32 of the 33 hot
   water worlds at seeds 1 to 3 (corner 114 at seed 1 not, 204 years when
   run on; `main` 33) and 6 of corners 112–114's 9 at seeds 4 to 6
   (`main` 9), to be accepted by the owner (follow-up M4-59); Earth's
   calibration +0.001 K, `P₂` +0.003 K, its warm pool unchanged to
   0.01 K. A world-breaking change.
2. **T-nw**: the thermocline's water only; M4-44's deep water keeps
   warming the winter seas below `T_d` (161 of the 405 bounds planets, up
   to 1.45 × 10¹⁵ W on orbit 1) and frozen seas over a warm deep water.
   Loops: one not settled (corner 112 at seed 2), 4,064 years, corner 114
   at seed 3 settling in exactly 100; otherwise as option 1; on 10,000
   cells 32 of 33 (corner 114 at seed 2 not, a planet of the release test
   `the_hot_water_worlds_settle_on_finer_grids`, which then needs
   another) and 7 of 9 at seeds 4 to 6.
3. **F with the warm start too** (the ticket's "In" as written): the
   same law, also in the warm start; three bounds loops not settled
   (corner 114 at seed 3 among them), corner 16 at seed 8 (0°, e =
   0.0167) not settled off the box (39 K in its 100th year), 3,986 years.
4. **Keep the warming as measured** and close the ticket without a law
   (the numbers above recorded in "Limitations").

### The owner's decision (2026-12-05)

**Option 1, F-nw** ("F-nw、4 ループは M4-59 へ (Recommended)"): the law
`T* = min(T_ref, θ)` in every sub-step of the months and of the partial
years, not in the warm start; the 4 loops of corners 112–114 at seeds 1 to
6 on 10,000 cells that no longer settle within 100 years are accepted and
go to a new draft follow-up, M4-59. The plan above approved as written.

## Acceptance criteria

(For option 1; the owner's choice may change them, as "The plan" says.)

- [x] The law by unit tests that fail on `main` (or against a stub with
      the parameter off): the hand sub-steps of `one_flux` with a deep
      water warmer than the mixed layer (the cell's water rising at its
      own temperature) and with a frozen cell (no heat from below) within
      10⁻⁹ K and 10⁻⁸ of the heat moved; the mixed layer's planet
      conserving heat within 10⁻⁵ W/m²; Earth on 10,000 cells with a
      330-K thermocline water, every sub-step of a year: the budget's
      upwelling the deep ocean's heat of `min(T_ref, θ)` at its end within
      10⁻⁹ of the heat moved, some cells capped, none warmed; the frozen
      sub-steps within 2 × 10⁻⁶ K of the whole sub-steps; a year bit for
      bit with the law on and off where no water is warmer than its mixed
      layer.
- [x] The warming of colder mixed layers by the thermocline's water and by
      the deep water measured before and after on the bounds planets
      (seeds 1 to 3), corners 112–127 (seeds 1 to 10), M4-38's 864, the
      hot water worlds on 10,000 cells and Earth on 1,000, 10,000 and
      40,000 cells: 0 W in every sub-step of every last year after (a
      probe of the branch).
- [x] The loops: the branch's stage the prototype's F-nw line for line on
      the four scans; on the bounds planets at most the prototype's one
      loop not periodic after 100 years (the bounds tests at seed 3 with
      every list empty, release and debug), corners 112–127 three, the
      864 the same 11 as `main`, the hot water worlds on 10,000 cells 32 of
      33 at seeds 1 to 3 (corner 114 at seed 2 within 60 years, M4-46's
      release test) and 6 of corners 112–114's 9 at seeds 4 to 6, the
      loops left accepted by the owner; years summed within 3 % of `main`
      on the 1,000-cell scans.
- [x] Earth's calibration and warm pool kept: on 40,000 cells within
      0.01 K of `main`'s mean and `P₂` and the bounds of the tests
      (288.0 ± 0.3 K, −28.0 ± 0.5 K, 5 K; the warm pool's 4 K, 28 and
      25 °C, 2 K, 1.2 PW, 15 °C; 30 years), their measured comments
      updated; the golden values that change recorded again as a
      world-breaking change in `CHANGELOG.md`; the maps of item 7 viewed
      and described; the design document's row 海面水温 updated.
- [x] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim stable_column
cargo test --release -p kuniumi-sim thermocline
cargo test --release -p kuniumi-sim bounds
cargo test --release -p kuniumi-sim earth_
cargo test --release -p kuniumi-cli warnings
```

The probe, scans, logs and maps in `out/M4-58/`.

## Result

What was done (option 1, F-nw, the owner's choice):
- **The law** (`sea_surface.rs`): `SeaSurfaceParams::stable_column` (on in
  `earth()`, off in `single_layer()`, `test_worlds::overturning()`,
  `coastal()` and the coupling tests' `unmixed()`); a private mask
  `Upwelled { Reference, Own }` per cell, `Own` where the cell upwells and
  its water `θ_i` lies strictly below `T_ref,i = T_d + (T_ref,i − T_d)`
  (`Reference::excess_k`, new, in `overturning.rs`); `coupling_in` (`c_i`
  or `−δ_i`) and `dropped_heat` (the reference heat `r_i` taken off the
  row's constant and the deep ocean's).
- **The solves**: the mask in Newton's method of `step`, `step_two_layer`,
  `frozen_substep` and `frozen_substep_two_layer` (from the iterate and the
  guess, the termination, `IcedSystem::upwelled`, the single layer's
  open-water fast path only without `Own`; the frozen seas' own masks and
  the other cells' at their ends), the budgets and
  `ocean_heat_convergence_w` (at the monthly means); the warm start, the
  balance step and the partial years' answer unchanged.
- **Tests** (new): `the_stable_column_raises_the_water_at_the_mixed_layer_s_own_temperature`,
  `under_the_stable_column_a_frozen_cell_takes_no_heat_from_below`,
  `the_stable_column_conserves_heat_with_the_mixed_layer`,
  `the_stable_column_keeps_the_thermocline_s_water_from_warming_the_sea`,
  `a_frozen_sub_step_with_the_stable_column_is_its_whole_sub_step` (one
  layer) and
  `a_frozen_sub_step_of_two_layers_with_the_stable_column_is_its_whole_sub_step`,
  and, after review round 1, `a_frozen_sub_step_with_capped_thermocline_water_is_its_whole_sub_step`
  and `a_frozen_sub_step_of_two_layers_with_capped_thermocline_water_is_its_whole_sub_step`
  (the reference heat dropped in the frozen sub-steps; `test_worlds::sea_model_waters`, new);
  after review round 2, `newton_s_iteration_corrects_a_wrong_guess_of_the_upwelled_water`
  (a guess with the wrong water, one layer and two, alone and through a
  kept `IcedSystem`; `own_water_by_hand`, new) and
  `the_stable_column_drops_the_thermocline_s_heat` (a thermocline of weight
  1 at one cell: the sub-step by hand and the heat convergence), the two
  capped-water frozen sub-step tests extended (a guess that lifts the
  capped frozen seas above `T_ref,i`; a start with the far capped other
  cells above it) and the 330-K test with a sub-step from a guess above
  `T_ref,i`;
  `the_parameters` and `the_parameters_of_the_mixed_layer` extended;
  `a_flat_thermocline_is_the_model_without_it` now also checks the law on
  and off bit for bit; the bounds tests' `UNSETTLED_SEA_SURFACE` empty; the
  measured comments of Earth's calibration, warm pool and periodic state
  and of `the_hot_water_worlds_settle_on_finer_grids`; the golden values
  of the stage, Earth's sea surface, its coupled mixed layer and moisture
  and the CLI's 30 climate fields recorded again.
- **Documents**: `sea_surface` (the introduction, "Time stepping", "The
  deep water", "The thermocline", the new "The stable column",
  "Limitations", `ocean_heat_convergence_w`), `coupling` ("Convergence"),
  `climate.rs`, `lib.rs` (the bounds tests' scan and list), the design
  document's rows 海面水温 and 計算の流れ, `CHANGELOG.md` (Added, Changed,
  World-breaking); follow-up M4-59 (draft) in `docs/tickets/README.md`.

Deviations from the plan:
- The first implementation summed the deep ocean's reference heat over the
  cells rising from `T_ref,i` and gave each row `δ_i T_d` alone where its
  water rose at its own temperature; its stage differed from the
  prototype's on 2 of the 405 bounds runs (corner 114 at seed 2 not
  periodic after 100 years, settled in 90 by the prototype), the chaotic
  class's rounding. The branch takes the dropped heat off the precomputed
  constants, as the prototype did (`dropped_heat`), and so reproduces the
  prototype's scans line for line, the owner's accepted loops among them.
- The single layer's frozen sub-step got its own test besides the two
  layers' (the plan named one); the law-off/on bit-for-bit check is the
  existing flat-thermocline test (its two models now differ in the
  parameter), not a new year.

Evidence (release, this machine; the probe `out/M4-58/probe/`: `bin/branch`
is the branch's code without hooks (`NOHOOKS=1 ./sync.sh branch`),
`bin/branch_th` the same with the accounting of `hooks_branch.py`, which
reads only; `scan/br*_*` their scans; logs in `out/M4-58/logs/` and
`out/M4-58/probe/logs/`):

0. **The branch is the prototype, line for line**: its scans give the
   prototype's F-nw lines (`PROTO_CAP=f PROTO_CAP_NOWARM=1`) for every
   run: the bounds planets 405 of 405 (`cmp.sh b_f_nw br_bounds`; with and
   without the accounting the same 405), corners 112–127 at seeds 1 to 10
   160 of 160 (`h_f_nw`), M4-38's 864 864 of 864 (`w_f_nw`), the hot water
   worlds on 10,000 cells 33 of 33 at seeds 1 to 3 (`t_f_nw`) and corners 112–114 at seeds 4 to 6
   9 of 9 (`s_f_nw`); Earth on 40,000 cells the same last
   change to every digit (1.0216229065918014 × 10⁻⁴ K).
1. **Criterion 1** (the law by unit tests). The four law tests fail against
   the parameter stub (`logs/tests_before.log`, commit 5679192: cell `a`
   290.109 K against 290.0001 K by hand, the frozen `a` storing
   2.6 × 10⁻¹ against 8.2 × 10⁻⁴, the two layers' upwelling 0.0142 against
   0.0142 − κ q (T_d − θ_a)/Σa, the 330-K thermocline's budget 9.4 × 10⁻⁴
   of the heat moved off with 3,198 cell sub-steps capped) and pass on the
   branch: `a` and `b` within 10⁻⁹ K of Cramer's rule (290.000080550 and
   294.842690393 K), the heat convergence at a uniform 290 K exactly 0, the
   frozen `a` storing `s_a H` within 10⁻⁸ of the heat moved, the two
   layers' storage within 3 × 10⁻⁶ W/m² and their upwelling `q (T'_b −
   θ'_a)` within 10⁻⁵ W/m² for both deep waters, the thermocline's water at
   330 K: 3,229 cell sub-steps capped over the year, every sub-step's
   budget within 5.3 × 10⁻¹⁶ of the heat moved of the test's sum; the
   frozen sub-steps within 1.1 × 10⁻⁶ K (one layer, 82 open upwelling seas
   colder than the deep water) and 2.7 × 10⁻⁷ K (two layers, 272 under
   full ice, 85 open upwelling seas colder than the deep water) of the
   whole sub-steps; the frozen sub-steps of the stage's sea surface with
   the thermocline's water at 330 K (Earth on 2,000 cells, month 3; 28
   capped equatorial cells with a reference heat among the other cells,
   then among the frozen seas) within 3.7 × 10⁻⁷ K of the whole sub-steps,
   one layer and two, where a mutant keeping the other cells' dropped heat
   in the deep ocean's constant is 0.15 and 0.25 K off and one keeping the
   frozen seas' own in their rows 1.65 and 2.35 K off (both caught); the
   flat thermocline with the law on and off bit for bit. The criterion's
   2 × 10⁻⁶ K of the frozen sub-steps holds by these measurements; the
   tests assert the existing `FROZEN_STEP_BOUND_K` of their modules
   (3 × 10⁻⁶ K for one layer, 10⁻⁵ K for two). After review round 2 the
   masks of the upwelled water change within the sub-steps of the tests:
   from a guess that puts `a` at 310 K, above the 300-K deep water, the
   single layer's sub-step (with a cell under ice, so that it solves the
   system under ice) takes 2 iterations and ends within 5.1 × 10⁻¹³ K of
   the sub-step without a guess and within 10⁻⁹ K of Cramer's rule, then
   through the kept system 0 K; the two layers' 3.1 × 10⁻⁸ K (2
   iterations) and 2.8 × 10⁻¹² K; with a thermocline of weight 1 at `a`
   and `T_th` = 300 K the sub-step is Cramer's rule within 10⁻⁹ K and the
   heat convergence at a uniform 290 K at most 0.14 W against the 1.2 ×
   10¹⁵ W the flux moves; the capped frozen seas guessed 1 K above
   `T_ref,i` settle in 2 iterations within 1.7 × 10⁻⁷ K (one layer) and
   3.7 × 10⁻⁷ K (two), and with the 28 far capped other cells 1 K above
   `T_ref,i` at the start within 3.7 × 10⁻⁷ K; on Earth with the 330-K
   water a sub-step of month 6 from a guess with 77 capped cells lifted
   above `T_ref,i` takes 2 iterations, ends within 1.2 × 10⁻⁶ K of the
   sub-step (asserted 10⁻⁵ K, the months' bound) and its budget within
   1.8 × 10⁻¹⁶ of the deep ocean's heat at its end. The nine mutants that
   survived the suite in the review (`out/review/M4-58/r2/mutants`: the
   stopping tests without the upwelled masks, one layer and two, and of
   the frozen sub-steps; `IcedSystem` keyed without them; the other cells'
   masks of the frozen sub-steps at their starts; the heat convergence
   keeping a capped cell's `r_i`) all fail the new tests
   (`out/M4-58/r2mut/summary.txt`: the frozen sub-steps 0.60, 0.77, 0.050
   and 0.076 K off, the kept system 3.2 K, the heat convergence 3.5 ×
   10¹³ W).
2. **Criterion 2** (the warming before and after). Before (`main`, the
   prototype without hooks, `scan/b_base`, `h_base`, `w_base`, `t_base`,
   the sub-steps of each loop's last year): on 167 of the 405 bounds runs
   (the thermocline's water on 100, at most 2.52 × 10¹⁵ W against 2.97 ×
   10¹⁵ W, corner 114 at seed 3; the deep water on 161, at most 1.45 ×
   10¹⁵ W on orbit 1), on 156 of the 160 hot water worlds, on 487 of the
   864 (above the cooling on 139), on 21 of the 33 on 10,000 cells; Earth
   1.08 TW on 40,000 cells, none on 10,000 and 1,000. After (the branch's
   accounting, `scan/br_bounds`, `br_hot1k`, `br_warn`, `br_hot10k`,
   `br_s456`, `logs/earth_branch.log`): 0 W in every sub-step of every
   last year of the 405, 160, 864, the 42 runs on 10,000 cells and of Earth on 40,000 (216 cell
   sub-steps of its last year rising at their own temperature) and on 10,000 cells (the debug world);
   no sub-step of a last year unsettled.
3. **Criterion 3** (the loops). The bounds planets at seeds 1 to 3: one
   not periodic after 100 years (corner 112 at seed 1, 1.74 K; `main` two,
   corner 114 at seeds 2 and 3), 1,427, 1,312 and 1,292 years summed
   (`main` 1,384, 1,328, 1,332; 4,031 against 4,044, −0.3 %), corner 114 at
   seed 3 in 69, every value finite; the bounds tests at seed 3 pass with
   every list empty (release, the suite; debug in `mise run ci`). Corners
   112–127 at seeds 1 to 10: three (corner 112 at seeds 1 and 8, corner
   114 at seed 8; `main` three), 3,341 years (3,266, +2.3 %). The 864: the
   same 11 (corner 48 at 0°), 13,960 years (13,956). The hot water worlds
   on 10,000 cells: 32 of 33 at seeds 1 to 3 settle (corner 114 at seed 1 not, 2.5 K in its
   100th year; `main` 33), 1,104 years (1,260); corners 112–114 at seeds 4
   to 6 6 of 9 (corner 113 at seed 5 and corner 114 at seeds 4 and 6, 0.020,
   0.13 and 0.096 K; `main` 9), 547 years (478): the 4 loops the owner
   accepted (follow-up M4-59). M4-46's release test
   `the_hot_water_worlds_settle_on_finer_grids` passes: corner 114 at seed
   2 in 24 years (387.4–403.7 K), corners 57 and 59 in 15 and 13.
4. **Criterion 4** (Earth, golden values, maps, design). Earth's world of
   seed 1 on 40,000 cells (`probe/logs/earth_branch.log`): 288.136 K, `P₂`
   −27.531 K, the worst band 4.70 K, 1.0973 m/yr, 23.77 kg/m² (`main`
   288.135, −27.534, 4.70, 1.0973, 23.77); the warm pool 29.72 and
   24.00 °C (+5.72 K; `main` 29.72, 24.01), the equator 3.12 and 3.38 K
   below its 5–10° N and S, the coldest equatorial water 18.91 °C, 1.29,
   1.33 and 1.29 PW northwards, 26 years from 22; the four Earth tests
   pass. On 10,000 cells the stage within 3.8 × 10⁻¹² K of `main` (the
   dumps, `probe/dump/e10k_*`), Earth's sea surface alone within 7.0 ×
   10⁻¹² K (`dump/sea10k`), 24 and 15 years as before: the golden values of
   the stage, the sea surface, the coupled mixed layer and the moisture and
   the CLI's 30 climate fields (16 others unchanged) recorded again after
   the other tests passed and the maps were viewed. Maps
   (`out/M4-58/maps/branch_*`, the branch's dumps against `main`'s,
   viewed): orbit 0 at seed 4, 90°, e = 0.6, 9.06 K RMS, its equatorial
   basins west of 60° E and around 120° E and 160° W up to 37 K colder,
   the higher latitudes 1–8 K warmer; corner 122 at seed 3 0.56 K RMS, its
   annual sea zonal bands with a cooler equatorial row, cooler by up to
   2.9 K in the western half, ±50° up to 1.5 K warmer; orbit 1 at seed 3
   0.29 K RMS, its mid-latitude seas up to 1.65 K colder; Earth on 1,000
   cells unchanged (0 K). The design document's rows 海面水温 and 計算の流れ
   updated; `CHANGELOG.md` (Added, Changed, World-breaking).
5. **Criterion 5**. `mise run ci` passes at d305338 (`out/M4-58/ci1.log`,
   34 min 54 s, with the 10,000-cell scans beside it): fmt, clippy
   `-D warnings`, rustdoc, 2,533 tests summed over debug and release
   (kuniumi-sim 770 in debug, 840 s, and 764 in release, 496 s), 0 failed,
   MSRV 1.85.0, cargo-deny (advisories, bans, licences and sources ok);
   again after review round 1 at 02c76f6 (`out/M4-58/ci2.log`, 33 min
   13 s): 2,537 tests (kuniumi-sim 772 in debug and 766 in release), 0
   failed, every check ok; and after review round 2 at da3bfcc
   (`out/M4-58/ci3.log`, 32 min 38 s): 2,541 tests (kuniumi-sim 774 in
   debug, 836 s, and 768 in release, 503 s), 0 failed, every check ok.

Review: 3 rounds. Round 1 (CHANGES_REQUESTED; the reviewer re-ran `mise
run ci`, the probe's scans and the maps, `out/review/M4-58/`): R1-1
(major; no test ran the frozen sub-steps' dropped reference heat with
`r_i ≠ 0`, a mutant without it passing the suite): the two capped-water
frozen sub-step tests and `test_worlds::sea_model_waters`, which catch it
(0.15 and 0.25 K) and the frozen seas' own (1.65 and 2.35 K); R1-2 (minor;
the module's Newton iterations did not match the scans): the per-scan
means and the largest per-run mean; R1-3 (nit; the 2 × 10⁻⁶ K of the
frozen sub-steps asserted by the modules' bounds): said in the Result;
R1-4 (nit; "the branch's scans" in permanent documentation): reworded.
Round 2 (a first round-2 reviewer was stopped before its verdict and gave
no findings; a new one, CHANGES_REQUESTED, `out/review/M4-58/r2/`): R2-1
(major; no test changed a cell's mask of the upwelled water within a
sub-step, eight mutants of the stopping tests, the `IcedSystem` key and
the frozen sub-steps' masks surviving): the new hand test from a wrong
guess and through a kept system, the frozen sub-step tests with a lifted
guess and a lifted far start, the 330-K test's sub-step from a lifted
guess, which catch all eight (`out/M4-58/r2mut/`); R2-2 (minor; the heat
convergence's dropped `r_i` untested):
`the_stable_column_drops_the_thermocline_s_heat`. Round 3: APPROVE (the reviewer's own `mise run ci`
at b1c67fa, exit 0, 2,541 tests, and the eight mutants and m29 re-run,
each failing a new test); its nit R3-1 (the CHANGELOG's list of new tests
without the thermocline's dropped heat) fixed.

Follow-ups: M4-59 (draft; the hot 10-bar water worlds' loops on 10,000
cells under the stable column).

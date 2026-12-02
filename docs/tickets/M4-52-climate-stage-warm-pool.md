# M4-52 The Climate stage with the warm pool

- Status: done
- Milestone: M4
- Depends on: M4-41
- Crates: kuniumi-sim (stages/climate: circulation, sea_surface, moisture, coupling, the stage's documentation, test_worlds and the tests of circulation, ocean, sea_surface and its submodules, coupling, moisture and the stage; the bounds tests' documentation in lib.rs), kuniumi-cli (tests: golden values, the warnings test's planet)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ; 気候モデル / 較正：地球を正解として使う
- Decisions: D-08, D-22

## Goal

The Climate stage runs with the trades' equatorial easterly and the
thermocline of M4-41, so that generated worlds have a warm pool in the west
of their large oceans and a cold tongue in the east, with `A` and `D`
fitted again on the coupled state.

## Scope

Split from M4-41 by the owner (2026-12-01; M4-41's "The owner's
decision"). M4-41 builds the two as options, off in the stage, and measures
them in the coupled loop of the calibration world (the Earth-parameter
world of seed 1, 40,000 cells): in its prototype the large ocean's equator
29.49 °C in its western third and 23.41 °C in its eastern, the coupled
state at 287.70 K with a `P₂` coefficient of −30.17 K and its worst band
6.30 K from the targets (M4-41's "Findings").

In:
- `CirculationParams::for_planet` with the equatorial easterly and
  `SeaSurfaceParams::earth()` with the thermocline (the Climate stage's
  models; the single layer and the coastal upwelling without them).
- `A` and `D` (and `U_g` if the precipitation leaves its target) fitted
  again on the coupled state (M4-17's targets: 288.0 ± 0.3 K, `P₂`
  −28.0 ± 0.5 K, every 10° band within 5 K, 1.0 ± 0.1 m/yr, 25 ± 3 kg/m²);
  M4-41's warm pool and M4-36's criteria measured again in the stage.
- The bounds tests (Earth, the 128 corners, the 6 orbit planets; 1,000
  cells, seeds 1 to 3) and M4-38's off-box scan with the options; the
  tests whose bounds change, each with its measured value; the
  thermocline's limitations found in M4-41's review (finding R1-3) measured
  on them: its depth is unbounded (−216 m to +362 m on a planet under
  2,500 W/m² with 10 bar, −26 m on the smallest planet; `κ(h)` saturates),
  and its water warms a mixed layer colder than it.
- The golden values (world-breaking), the stage's timing on 10,000, 40,000
  and 160,000 cells against `main`, the maps against `main`.
- The design document's rows 地上風, 海流, 海面水温 and the sections
  計算の流れ and 較正.

Out:
- Interannual variability (ENSO): the model is periodic.
- The Ekman overturning's strength on other worlds (M4-50).

## Implementation notes

### The refinement (2026-12-02): a prototype

A scratch prototype outside the repository (`out/M4-52/proto/`: `sync.sh`,
`git archive` of this branch with `hooks.py` and the probes of M4-40,
M4-43 and M4-49 in `extra/`; logs in `logs/`, scans in `scan/`; release,
this machine, several runs at a time) turns both options on in the stage's
models (`CirculationParams::for_planet` with `with_equatorial_easterly()`,
`SeaSurfaceParams::earth()` with `thermocline: true`, `single_layer()` and
the tests' `coastal()` with `thermocline: false`) and reads `A`, `D` and
`U_g` from the environment (`PROTO_A`, `PROTO_D`, `PROTO_UG`; `PROTO_MAIN`
for `main`'s models).

**The fit** (the coupled loop of the stage, `coupled_run`, on the
Earth-parameter world of seed 1, 40,000 cells; `A` in W/m², `D⊕` in
W m⁻² K⁻¹, `U_g` in m/s; `logs/fit_<A>_<D>[_ug<U_g>].log`):

| `A` | `D⊕` | years (relaxed from) | mean | `P₂` | worst band | west / east third | 10/15/20° N | precipitation (`U_g`) | vapour |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 203.0 | 0.400 (`main`) | 25 (13) | 287.701 K | −30.163 K | 6.30 K | 29.48 / 23.40 °C | 1.43 / 1.42 / 1.34 PW | 1.156 m/yr (1.5) | 25.4 kg/m² |
| 203.1 | 0.46 | 27 (22) | 288.141 | −27.717 | 4.69 | 29.17 / 23.38 | 1.36 / 1.35 / 1.26 | 1.136 (1.5) | 25.1 |
| 203.3 | 0.44 | 25 (15) | 287.817 | −28.667 | 4.32 | 29.25 / 23.36 | 1.36 / 1.36 / 1.27 | 1.133 (1.5) | 25.0 |
| 203.3 | 0.46 | 27 (22) | 287.985 | −27.861 | 4.46 | 29.13 / 23.35 | 1.34 / 1.34 / 1.25 | 1.128 (1.5) | 24.9 |
| 203.3 | 0.48 | 27 (22) | 288.138 | −27.106 | 4.93 | 29.02 / 23.33 | 1.33 / 1.32 / 1.23 | 1.122 (1.5) | 24.9 |
| 203.5 | 0.46 | 27 (22) | 287.826 | −28.009 | 4.23 | 29.10 / 23.31 | 1.33 / 1.33 / 1.24 | 1.120 (1.5) | 24.7 |
| 203.2 | 0.450 | 25 (20) | 287.983 | −28.182 | 4.33 | 29.21 / 23.37 | 1.36 / 1.35 / 1.27 | 1.134 (1.5) | 25.1 |
| 203.3 | 0.455 | 25 (20) | 287.944 | −28.057 | 4.34 | 29.16 / 23.35 | 1.35 / 1.34 / 1.26 | 1.129 (1.5) | 24.9 |
| **203.2** | **0.455** | **25 (20)** | **288.023** | **−27.984** | **4.45** | **29.18 / 23.36** | **1.35 / 1.35 / 1.26** | 1.133 (1.5), 1.112 (1.0), **1.097 (0.5)**, 1.090 (0) | 25.0, 24.3, **23.8**, 23.5 |

(The first row is M4-41's measured loop, to every digit printed: the
options as the stage takes them are M4-41's.) Sensitivities about
(203.3, 0.46): `∂T̄/∂A` −0.79 K per W/m², `∂P₂/∂A` −0.73 K per W/m²,
`∂T̄/∂D` +0.080 K and `∂P₂/∂D` +0.39 K per 0.01 W m⁻² K⁻¹; the Newton
step lands at (203.23, 0.455), rounded as in M4-05 to M4-40: **`A` =
203.2 W/m², `D⊕` = 0.455 W m⁻² K⁻¹** (14 % more diffusion than 0.400:
the warm equator makes the ocean carry less). In that state: the frozen
ocean north of 70° N swings by 34.54 K (bound 30–36 K), −33.74 °C to
+0.80 °C; M4-12's fronts −2.39, −3.65, +2.46, +5.38 K (bounds −1.5,
−2.5, +1, +1); the large ocean's equator (55–160° E) 26.37 °C, 4.08 and
4.36 K colder than its 5–10° N and S; the warm pool 29.18 °C in the west
third and 23.36 °C in the east (+5.82 K), the coldest equatorial water
17.61 °C, the thermocline 39.9 to 148.8 m, `T_th` 293.153 K; the ocean's
heat transport 1.35, 1.35, 1.26 PW northwards at 10, 15, 20° N and 1.42,
1.49, 1.45 PW southwards at 20, 15, 10° S.

**The precipitation leaves its target**: the warmer equatorial ocean
evaporates more, 1.133 m/yr at `U_g` = 1.5 m/s (target 1.0 ± 0.1). `U_g`
does not touch the coupled state; 1.0 m/s gives 1.112 m/yr, **0.5 m/s
1.097 m/yr** with 23.8 kg/m² of precipitable water, 0 m/s 1.090.

**M4-36's transport criterion** (at least 1.3 PW northwards at 10°, 15°
and 20° N, M4-49's criterion 2, M4-41's criterion 2) **fails at 20° N**
with the refit: 1.26 PW (1.34 with `main`'s `A` and `D`, where the mean
and `P₂` miss their targets). The more diffusive atmosphere carries the
heat the warmer equator's ocean no longer does. On the debug world
(10,000 cells) 1.15, 1.16, 1.10 PW (bound 1.0).

**The debug world** (10,000 cells, release numerics; `logs/fit10k_*`):
20 years, relaxed from year 14 (`main` 22, from 12); 288.184 K,
−25.648 K (`main` 288.074, −26.269); the warm pool +0.67 K (24.15 /
23.48 °C; `main` −1.75 K); 0.905 m/yr at 0.5 m/s.

**The sea surface alone** (the winds and currents of the energy balance,
`earth_stays_calibrated`; `logs/sea_fit_*`): its circulation is
`for_planet`'s, so it has the easterly too. With `T_th = T_fz` (what
`SeaSurfaceModel::from_stress` gives today) 288.339 K, −26.259 K, 5.76 K
on 40,000 cells, 288.467 K and −24.014 K on 10,000; with the thermocline
water of its own energy balance's state, `T_fz + λ (T_w − T_fz)` as the
coupled loop's first year takes it, 287.741 K, −29.735 K, 4.68 K, and
288.025 K and −26.646 K on 10,000 (the energy balance alone 288.332 K,
−26.182 K): both within the owner's bounds of M4-43 (1 K, 4 K, 8 K; debug
1 K and 3 K of the energy balance alone).

**The bounds planets** (the stage's `climate` of the 135 planets at seeds
1 to 3, 1,000 cells; `scan/b_fit.all`): every model of 403 settles with
every value finite, no panic; **2 coupled loops are not periodic after
100 years: corner 112 at seed 1 (0.561 K in its last year) and corner 123
at seed 2 (0.083 K)**; at seed 3, the bounds tests' seed, every planet
settles (the bounds tests pass in release with every list empty,
`logs/suite_rel1.log`). The coupled loops take 1,455, 1,484 and 1,412
years summed (M4-49's scan 1,414, 1,408, 1,397), the slowest settled
corner 114 at seed 3 (83 years), Earth 16, 15 and 17; every moisture
within 7 years. Corner 112 at seed 1 wanders by 0.1 to 2 K a year for
100 years, relaxed from year 4 (`PROTO_TRACE`): chaotic, not slow. With
`main`'s `A` and `D` the same scan had 6 unsettled loops (corners 112
and 114 at seeds 1 and 2, 123 at seeds 1 and 3); of those 9 runs of the
three corners the easterly alone leaves 4 unsettled, the thermocline alone
1, `main` none, and an easterly at least one or 1.5 grid spacings wide (the
three corners' `L` of 2.0° and 6.0° are narrower than the 1,000 cells'
6.4°) moves which of them settle without settling all
(`scan/u_*.all`): the hot water worlds of 10 bar and 8-hour days, whose
overturning needed M4-42 to M4-48 to settle, are chaotic under the
easterly.

**The thermocline's limitations** (M4-41's review, R1-3; the last year's
thermocline of each loop, ocean cells with `g ≥ 1/2`; the upwelled water
against the year before's monthly means): its depth spans −2,199 m to
+2,126 m (corner 112 at seed 1); 42 of the 381 planets with an
equatorial ocean have a thermocline above the surface somewhere (Earth on
1,000 cells at seed 3 down to 0.5 m). Where the mixed layer is colder than
`T_ref,i` the upwelled water warms it: up to 43 % of the upwelled volume
on the hot water worlds of 10 bar and a 10-year orbit (corners 122, 124
and 126, `T_th` 398–410 K), the warming up to the cooling on corner 88 at seed 3 (1.7 ×
10¹⁴ W each); 0 on Earth's 1,000 and 10,000 cells. Every value finite,
every loop but the two above settled.

**Off the box** (M4-38's 864 planets; `scan/w_fit.all`): 37 warn (M4-49
37), 35 coupled loops not periodic after 100 years (34): 9 newly
unsettled (6 of corner 16, corner 48 at 45° and e = 0.3 at seeds 4 and 7,
orbit 0 at 0° at seed 5) and 8 newly settled (4 of corner 16, corner 48
at 45° at seeds 4 (e = 0.0167) and 6, orbit 0 at 0° at seeds 4 and 6).
**The CLI's warnings planet (orbit 0 at 0°, seed 4) now settles.** The
largest remaining warnings off corner 16: corner 48 at obliquity 45°,
e = 0.3, seeds 4 (0.337 K) and 7 (0.300 K); orbit 0 at seed 5 1.05 ×
10⁻³ K.

**Earth on 160,000 cells** (the stage's `climate`, at the fit,
`logs/e160k_fit.log`): the coupled loop settles in 27 years, never
relaxed (M4-49's 39, accelerated), no warning; the stage 1,205.5 s (with
other runs on the machine; M4-49's 1,455.2 s).

**The maps** (40,000 cells, the stage at the fit against `main`;
`out/M4-52/maps/`, viewed): the thermocline deep (about 150 m) in the
west of the large ocean and of the narrow ocean west of it, shallow
(about 40 m) against their eastern coasts, 100 m off the equator
(`depth_m.png`); the easterly band added along the whole equator, up to
−4.0 m/s (`wind_east_less_main.png`); the stage's climate in 10° bands
against `main`: the equatorial oceans 1.5–1.8 K warmer, the subtropical
oceans 0.6–0.9 K colder, the northern land poleward of 50° N 0.9–1.7 K
warmer, the rain back on the equator (+0.6 to +1.3 m/yr at 10° S–10° N)
and off 10–20° N and S (−0.3 to −0.65 m/yr).

**The suites** (release, the options on at the fit, `U_g` 1.5;
`logs/suite_rel1.log`): 700 passed, 36 failed: the parameters' tests
(4); the circulation's tests that take `CirculationParams::earth()` as
the balance without the easterly (4); the tests that build the
overturning, or compare with the model without the thermocline, from
`earth()` (`with_overturning` refuses the thermocline; 4); the golden
values (8); Earth's measured values (the calibration, the years, the
first relaxed year, the warm pool, the hydrological cycle) and the first
year of the sea surface alone (6); the moisture's Newton step on corner
21 (5 years instead of 6); and the machinery tests of the coupled loop
(9: the relaxation, the bounded circulation, the drive, the column step,
the stall and the overturning's stabilisation on corners 88, 112–115,
120–122 and the hottest orbit), whose planets' loops change with the
easterly (corner 112 at seed 1 no longer settles; at seed 3 it takes 41
years against a bound of 40).

### The plan

1. **The models** (world-breaking):
   - `CirculationParams::for_planet` with the equatorial easterly,
     `equatorial_easterly_width_rad = min(φ_H, π/2) / 6` (Earth 5°);
     `with_equatorial_easterly()` stays (it sets the same width on
     parameters made otherwise). `monthly_circulation` (the energy
     balance's winds) takes it with `for_planet`.
   - `SeaSurfaceParams::earth()` with `thermocline: true`;
     `single_layer()` and the tests' `coastal()` with `thermocline: false`
     (they have no overturning).
   - `EARTH_OLR_AT_FREEZING_W_M2` 203.0 → **203.2 W/m²**,
     `EARTH_DIFFUSION_W_M2_K` 0.400 → **0.455 W m⁻² K⁻¹**,
     `MoistureParams::GUST_SPEED_M_S` 1.5 → **0.5 m/s** (the least change
     of the steps of 0.5 m/s used since M4-37 into the target).
   - `monthly_sea_surface_temperature` takes the thermocline's water of
     its energy balance's state, `T_th = T_fz + λ (T_w − T_fz)` with `T_w`
     of `temperature` (`from_stress_with_waters`), so that the coupled
     loop's first year stays the sea surface of the models composed once,
     bit for bit (`the_first_year_is_the_sea_surface_s_first_year`, M4-07);
     `SeaSurfaceModel::from_stress` keeps `T_th = T_d`.
   - The coupled loop is unchanged (M4-41's `coupled_run_with` remains for
     the tests).
2. **Tests**:
   - `test_worlds`: `warm_pool()`, `warm_pool_circulation()` and
     `earth_warm_pool_coupled_reference()` removed (the stage's loop is
     now theirs); `overturning()` (the stage's sea surface of M4-49:
     `earth()` without the thermocline) and `without_easterly()` (the
     circulation of M4-49) for the machinery and the comparisons; the
     test helpers that build the sea surface alone take the thermocline's
     water as `monthly_sea_surface_temperature` does.
   - M4-41's `earth_has_a_warm_pool_with_the_easterly_and_the_thermocline`
     on the stage's loop (`earth_coupled_reference`), its bounds kept (4 K,
     28 °C, 25 °C, 15 °C, 35 years; measured 5.82 K, 29.18, 23.36, 17.61
     °C, 25 years), against M4-49's loop (24.79 and 22.60 °C, printed).
   - M4-36's criteria in the stage (`earth_s_ocean_carries_heat_through_the_tropics`,
     `earth_s_equator_is_cold_in_the_coupled_loop`, and the warm pool
     test): **the northward transport's bound 1.3 → 1.2 PW at 10°, 15° and
     20° N and southwards** (the owner's rule of M4-43: a bound raised or
     lowered to what it measures, with a margin; measured 1.35, 1.35,
     1.26 and 1.42, 1.49, 1.45 PW), the energy balance's winds and debug
     bounds as measured (to be printed in the test).
   - Earth's coupled tests measured again (`earth_is_calibrated_with_its_coupled_climate`,
     the years, the first relaxed year 20 on 40,000 cells and 14 on 10,000
     with the stall's mutant, the loop to 10⁻⁵ K, the frozen ocean, the
     fronts, the moisture's calibration), their bounds unchanged; the
     moisture's tests on the stage's coupled climate (corner 21's Newton
     step: 5 years) measured again.
   - The circulation's tests of the balance against its closed form take
     the circulation without the easterly; the easterly's tests take
     `for_planet` as the option on.
   - **The machinery tests of the coupled loop and the overturning**
     (tickets M4-20 to M4-48: the relaxation, the bounded circulation, the
     drive, the column step, the partial years, the deep water, the
     acceleration, the friction of the grid, the fallbacks, the stall)
     **run on M4-49's models** (`overturning()` and `without_easterly()`
     through `coupled_run_with`), their values, golden values (the relaxed
     loop, the hottest orbit) and mutants unchanged, as M4-49 moved the
     machinery onto `coastal()`; the stage's models are covered by the
     bounds tests and the scans. The unit tests that build the overturning
     from `earth()` take `overturning()`.
   - The bounds tests (`lib.rs`): every list stays empty (seed 3); their
     documentation gains this ticket's scan (seeds 1–3, the two unsettled
     loops, the off-box scan).
   - The CLI's warnings test on **corner 48 at obliquity 45°, e = 0.3,
     seed 4** (0.337 K in its 100th year), orbit 0 at seed 4 now settling.
   - Golden values recorded again after the tests and the maps: the
     circulation's, the currents', the sea surface's, the moisture's, the
     coupled mixed layer's, the stage's 30 fields and the CLI's.
3. **Documents**: `circulation` ("The equatorial easterly",
   `for_planet`), `sea_surface` ("The thermocline", "Calibration",
   "Limitations": the measured depth range and warming, the unsettled
   loops), `moisture` ("Calibration": `U_g`), `coupling` ("The loop",
   "Convergence", "Cost"), `climate.rs`, `lib.rs`; the design document's
   rows 地上風, 海流, 海面水温 and 計算の流れ, 較正; `CHANGELOG.md`
   (Changed, World-breaking).
4. **Measurements** into `out/M4-52/`: the maps against `main` (the annual
   sea-surface temperature, the tropics, the zonal wind, the
   thermocline's depth, the vertical velocity, the temperature and the
   precipitation), the stage's time on 10,000, 40,000 and 160,000 cells
   against `main` (one run at a time), the bounds scan and the off-box scan
   recorded in the Result.
5. **Follow-up** (draft, listed after M4-51): M4-53, the thermocline's
   bounds on the hot water worlds (its unbounded depth, its water warming
   a colder mixed layer) and the coupled loops the easterly leaves
   unsettled (corner 112 at seed 1, corner 123 at seed 2).

Size: about 1,100 changed lines (code 60, tests 550, documents 350, this
ticket 150), most of them the comments of the measured tests.

### The question to the owner (2026-12-02)

The plan above, in particular: the fit (`A` 203.2, `D⊕` 0.455, `U_g`
1.5 → 0.5 m/s); M4-36's transport bound lowered to 1.2 PW (20° N at
1.26 PW); two coupled loops of the bounds planets unsettled at seeds 1
and 2 (seed 3 all settled), recorded with follow-up M4-53; the machinery
tests on M4-49's models. Options:

1. **The plan as written** (recommended).
2. The plan with `U_g` kept at 1.5 m/s and the precipitation's target
   widened (1.133 m/yr).
3. The plan split: first the machinery tests on M4-49's models, explicit
   (not world-breaking, about 400 lines), then this ticket (about 700).
4. M4-52 held: first bound the thermocline (its depth, its water no
   warmer than the mixed layer) in a new ticket, then this one.

### The owner's decision (2026-12-02)

**The plan as written, in one ticket** (the recommended option, "計画どおり
1 チケットで"): `A` = 203.2 W/m², `D⊕` = 0.455 W m⁻² K⁻¹, `U_g` 1.5 →
0.5 m/s; M4-36's transport bound 1.3 → 1.2 PW; the two unsettled loops of
seeds 1 and 2 recorded and taken, with the thermocline's limitations, by a
new draft M4-53; the machinery tests on M4-49's models; the sea surface
alone with the thermocline's water of its own energy balance's state; the
CLI's warnings test on a new planet.

## Acceptance criteria

- [x] Earth's coupled state in the stage (40,000 cells, seed 1, release)
      with `A` = 203.2 W/m², `D⊕` = 0.455 W m⁻² K⁻¹ and `U_g` = 0.5 m/s
      meets M4-17's targets: 288.0 ± 0.3 K, `P₂` −28.0 ± 0.5 K, every 10°
      band within 5 K, 1.0 ± 0.1 m/yr, 25 ± 3 kg/m²
      (`earth_is_calibrated_with_its_coupled_climate`); it settles within
      35 years, relaxed only by its stall (without the stall never relaxed,
      a mutant), within 10⁻³ K of the loop run on to 10⁻⁵ K; M4-12's
      fronts and the frozen ocean's bounds of M4-37 hold in it.
- [x] M4-41's warm pool in the stage: the large ocean's equator (|φ| < 3°)
      at least 4 K warmer in its western third than in its eastern third,
      the western third at least 28 °C and the eastern at most 25 °C, the
      coldest annual equatorial water at least 15 °C; M4-36's criteria:
      the equator at least 2 K colder than its 5–10° N and S, at least
      1.2 PW northwards at 10°, 15°, 20° N and as much southwards at
      10–20° S (debug, 10,000 cells: settled, every value finite, 1.0 PW).
- [x] Every planet of the bounds tests finite and settled at seed 3 with
      every list empty (release and debug); the stage's scan at seeds 1 to
      3 and M4-38's off-box scan recorded in the Result, the unsettled
      loops named; the thermocline's depth range and the warming of colder
      mixed layers measured on them and stated in `sea_surface`'s
      "Limitations".
- [x] The machinery tests on M4-49's models with their values and golden
      values unchanged; the CLI's warnings test on a planet that warns.
- [x] Golden values of the stage's models recorded again after the tests
      and the maps; the maps in `out/M4-52/` viewed and described; the
      stage's timing on 10,000, 40,000 and 160,000 cells recorded against
      `main`, Earth's loop settling on 160,000 cells; the design document's
      rows 地上風, 海流, 海面水温 and 計算の流れ, 較正 updated.
- [x] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim climate
cargo test --release -p kuniumi-sim bounds
cargo test --release -p kuniumi-cli generate
```

The prototype, scans and logs in `out/M4-52/proto/`, the maps in
`out/M4-52/maps/`.

## Result

What was done (the plan as the owner approved it):
- **The models** (world-breaking): `CirculationParams::for_planet` ends
  with `with_equatorial_easterly()` (Earth's half-width 5°);
  `SeaSurfaceParams::earth()` has `thermocline: true`, `single_layer()` and
  the tests' `coastal()` `thermocline: false`; `EARTH_OLR_AT_FREEZING_W_M2`
  203.2 W/m², `EARTH_DIFFUSION_W_M2_K` 0.455 W m⁻² K⁻¹,
  `MoistureParams::GUST_SPEED_M_S` 0.5 m/s; `monthly_sea_surface_temperature`
  takes the waters of the new `standalone_waters_k` (`T_fz` and the
  thermocline's water of its energy balance's state).
- **The loop's models in the tests**: `coupled_run_with` takes the energy
  balance's parameters too (`(sea, circulation, balance)`; `coupled_run`
  passes `SeaSurfaceParams::energy_balance`, bit for bit), so that the tests
  can run the models of M4-49 with that ticket's `A` and `D`.
- **Tests**: `test_worlds` gains `overturning()`, `without_easterly()`,
  `m4_49_coupled_run`, `m4_49_sea_model`, `M4_49_OLR_AT_FREEZING_W_M2` and
  `M4_49_DIFFUSION_W_M2_K`, `earth_overturning_coupled_reference()` (the
  comparison of the warm pool) and `coupled_heat_convergence` (shared by
  the transport and warm pool tests); `warm_pool()`,
  `warm_pool_circulation()` and `earth_warm_pool_coupled_reference()` are
  gone (the stage's loop is theirs); the sea surface alone of the tests takes
  `standalone_waters_k`. M4-41's warm pool test is the stage's
  (`earth_has_a_warm_pool`); M4-36's transport bound 1.2 PW; the machinery
  tests of the coupled loop (relaxation, digest pause, kept year, bounded
  circulation, drive, column step, partial years and swing, fallbacks, deep
  water, acceleration, friction of the grid, stall, and the sea surface
  alone of `a_thick_atmosphere_steps_on_its_column`) on M4-49's models, bit
  for bit (their hashes and the golden values of the relaxed loop and the
  hottest orbit unchanged); the circulation's closed-form tests on
  `balance_only()`; the thermocline's unit tests on `earth()` with the
  winds of the energy balance without the easterly (M4-41's), and their
  comparisons with `overturning()`; the Earth tests, the moisture's Newton
  step and the tests that cite the stage's numbers measured again; the
  CLI's warnings test on corner 48 at obliquity 45°, e = 0.3, seed 4.
- **Documents**: `circulation` ("The equatorial easterly",
  "Limitations", `for_planet`, the width's field), `sea_surface` (the
  module's first paragraph, "The Ekman overturning", "The thermocline",
  "Calibration", "Limitations", the parameters and constants,
  `monthly_sea_surface_temperature`), `moisture` ("Calibration",
  `GUST_SPEED_M_S`), `coupling` ("The loop", "Relaxation", "Convergence",
  "Cost", `coupled_sea_surface`, `coupled_run`, `coupled_run_with`),
  `climate.rs` (the models, the stage, "Cost", `Climate::sea_surface`),
  `lib.rs` (the bounds' lists, the debug corners), `docs/design-ja.md`
  (rows 地上風, 海流, 海面水温; 計算の流れ; 較正), `CHANGELOG.md` (Changed,
  World-breaking), M4-53 (draft) in `docs/tickets/README.md`.

Deviations from the plan:
- `coupled_run_with` takes the energy balance's parameters as well: with the
  refit, M4-49's models with the new `A` and `D` are not M4-49's loops, and
  the machinery tests' values, hashes and golden values stay bit for bit
  only with that ticket's `A` and `D` (203.0 W/m², 0.400 W m⁻² K⁻¹). The
  stage's `coupled_run` passes `SeaSurfaceParams::energy_balance`, bit for
  bit.
- The thermocline's unit tests (M4-41's) keep the winds of the energy
  balance without the easterly (`without_easterly`): with the easterly 3 of
  155 equatorial upwelling cells are not warmed by the thermocline's water
  (the transports reach them), and their numbers are M4-41's measurements.
- The moisture's standalone test (`earth_hydrological_cycle_is_calibrated`)
  takes the release bound 1.15 m/yr (the owner's decision during the
  implementation, above).
- Without the stall the 10,000-cell Earth loop is relaxed by its
  oscillation from year 21 (26 years), not never relaxed as on 40,000 cells
  (32 years): `earth_s_loop_is_accelerated_from_its_stall` still fails
  against that mutant (its first relaxed year).

Evidence (release, this machine, unless said; the scratch probes
`out/M4-52/proto/` (the refinement) and `out/M4-52/branch/` (`sync.sh`:
`git archive` of the branch with the probes and `hooks.py`: `PROTO_MAIN` for
`main`'s models bit for bit, `MUT_NO_STALL`, `PROTO_TRACE`, `PROTO_TH`,
`PROTO_REF10K` for the tests' 10,000-cell references with release numerics,
`PROTO_UG`), their logs in `logs/`, scans in `scan/`; the suites' logs in
`out/M4-52/logs/`):

1. Criterion 1 (Earth's fit and loop). `earth_is_calibrated_with_its_coupled_climate`:
   288.023 K, `P₂` −27.984 K, the worst band 4.45 K, 1.0966 m/yr,
   23.75 kg/m² (targets 288.0 ± 0.3 K, −28.0 ± 0.5 K, 5 K, 1.0 ± 0.1 m/yr,
   25 ± 3 kg/m²); debug (10,000 cells) 288.184 K and −25.648 K against the
   energy balance alone's 288.332 K and −26.182 K, 0.905 m/yr, 22.3 kg/m²
   (`branch/logs/ref10k.log`). The loop: 25 years on 40,000 cells, relaxed
   (accelerated) from year 20, and 20 on 10,000, from year 14
   (`earth_reaches_its_coupled_periodic_state`, bound 35;
   `earth_s_coupled_loop_on_the_mixed_layer`, 40;
   `earth_s_loop_is_accelerated_from_its_stall`); without the stall
   (`MUT_NO_STALL`, `branch/logs/nostall_40k.log`, `nostall_10k.log`) 32
   years never relaxed on 40,000 cells, to the same state to every digit
   printed, and 26 years relaxed from year 21 (its oscillation) on 10,000.
   `the_coupled_state_is_within_the_tolerance_of_its_fixed_point`: to
   10⁻⁵ K in 38 years, relaxed from year 20 as the stage's, 3.75 × 10⁻⁴ K
   away, the air 6.4 × 10⁻⁵ K (bound 10⁻³ K), the winds 6.3 × 10⁻⁵ m/s,
   the currents and the upwelling 5.9 × 10⁻⁸ and 1.3 × 10⁻⁷ of their
   largest. M4-12's fronts in the coupled state −2.39, −3.65, +2.46,
   +5.38 K (bounds −1.5, −2.5, +1, +1), on 10,000 cells −2.17, −3.09,
   +3.00, +8.24 K. `the_frozen_polar_ocean_swings_as_observed`: 34.54 K,
   −33.74 °C, +0.80 °C (bounds 30–36 K, −28 °C, +1.5 °C), land 36.96 K, the
   south 24.85 K; debug 31.27 K, −30.66 °C, +0.60 °C.
2. Criterion 2 (the warm pool and M4-36's criteria). `earth_has_a_warm_pool`
   (the stage's loop, `logs/rest1.log`): the large ocean 55–160° E, its
   western third 29.18 °C and its eastern 23.36 °C, +5.82 K (bounds 4 K,
   28 °C, 25 °C), the coldest equatorial water 17.61 °C at 168° E (15 °C),
   25 years (35), the zonal wind −3.19 and −4.29 m/s; the loop of M4-49's
   models with the same `A` and `D` 24.82 and 22.93 °C, +1.89 K (asserted
   below 4 K). `earth_s_equator_is_cold_in_the_coupled_loop`: 26.37 °C,
   4.08 and 4.36 K colder than 5–10° N and S (bound 2 K; without the
   overturning 34.03 °C, warmer than both), from 30.2 °C at 55° E to
   21.8 °C at 160° E; debug (165° E–135° W) 23.68 °C, 2.37 and 5.03 K.
   `earth_s_ocean_carries_heat_through_the_tropics`: coupled 1.35, 1.35,
   1.26 PW at 10, 15, 20° N and −1.45, −1.49, −1.42 PW at 10–20° S (bound
   1.2, the owner's decision; without the overturning 0.22, 0.33, 0.41),
   with the energy balance's winds 0.96, 1.07, 0.98 and −0.89, −1.10,
   −1.08 (bound 0.8); debug coupled 1.15, 1.16, 1.10 and −1.43, −1.46,
   −1.44 (1.0), the energy balance's winds 0.89, 0.99, 0.93 and −1.10,
   −1.25, −1.24 (0.6). Debug's warm pool (10,000 cells, its large ocean
   165° E–135° W): settled in 20 years, every value finite, +0.67 K (24.15
   and 23.48 °C).
3. Criterion 3 (the bounds planets and the thermocline's limitations). The
   bounds tests at seed 3 pass in release (`logs/rest1.log`, the suites
   below) and debug (CI) with every list empty. The stage's models of the
   135 planets at seeds 1 to 3 (`branch/scan/bounds.all`, the branch's
   code; the same as the refinement's `proto/scan/b_fit.all` for every
   model of every planet): 403 settle every model with no warning, every
   value finite, no panic; corner 112 at seed 1 (0.561 K in its 100th year)
   and corner 123 at seed 2 (0.083 K) do not settle their coupled loop
   (chaotic under the easterly; follow-up M4-53); the coupled loops in
   1,455, 1,484 and 1,412 years summed, the slowest settled corner 114 at
   seed 3 (83 years), Earth 16, 15 and 17, every moisture within 7 years;
   the debug corners at seed 3 (`branch/logs/debug_corners.log`) 48, 49,
   64, 80, 96, 112 and 113 relax, from years 6, 10, 13, 9, 6, 4 and 6, the
   slowest 112 in 41. Off the box (`branch/scan/warn.all`, M4-38's 864
   planets): 37 warn (37 in M4-49's scan), 35 coupled loops not periodic
   after 100 years (34): 9 newly unsettled (6 of corner 16, corner 48 at
   45° and e = 0.3 at seeds 4 and 7, orbit 0 at 0° at seed 5), 8 newly
   settled (4 of corner 16, corner 48 at 45° at seeds 4 at e = 0.0167 and
   6, orbit 0 at 0° at seeds 4 and 6); corner 16's energy balance does not
   settle in 25 runs, as before. The thermocline's limitations
   (`PROTO_TH`, the last year's thermocline of each loop, ocean cells with
   `g ≥ 1/2`): its depth −2,199 m to +2,126 m (corner 112 at seed 1), 42
   of the 381 planets with an equatorial ocean above the surface somewhere
   (Earth's 1,000 cells at seed 3 down to 0.5 m; on 40,000 cells 39.9 to
   148.8 m); the warming of colder mixed layers up to 43 % of the upwelled
   volume (corners 122, 124 and 126), as much as the cooling on corner 88 at
   seed 3 (1.7 × 10¹⁴ W each), 1.2 % on the calibration world (2.3 TW
   against 2.65 PW), none on Earth's 10,000 and 1,000 cells; stated in
   `sea_surface`'s "Limitations", follow-up M4-53.
4. Criterion 4 (the machinery tests and the CLI's warnings). The coupled
   loop's machinery tests on M4-49's models pass with their values,
   hashes and golden values unchanged (`logs/coupling1.log`: the relaxed
   loop 0xD1BA_1D01_12F2_325A, 22 years; the hottest orbit
   0x7C45_71E4_4FEB_2964, 24 years; Earth's 1,000-cell loops
   0xBD08_53F9_C7E5_6CC6 and 0x94B4_21C6_50AB_244A; the stall's guard
   0xC1C6_E616_5D78_A288), as are the unsmoothed circulation's golden value
   (`balance_only()`) and the thermocline's unit tests (M4-41's numbers).
   The CLI's warnings test on corner 48 at obliquity 45°, e = 0.3, seed 4
   (its coupled loop 0.337 K in its 100th year, `branch/scan/warn.all`)
   passes (`logs/cli1.log`).
5. Criterion 5 (golden values, maps, timing, design). Recorded again after
   the tests above passed and the maps were viewed: the circulation
   0x1AC3_6403_AD93_3560, the currents 0xA8E3_1EB7_2FD0_9DCD, the sea
   surface 0x9794_30D4_B6EF_5C0E (16 years), the moisture
   0x6896_9073_0983_B64E, the coupled mixed layer 0x58FC_1C65_C137_F2EF (20
   years), the stage's 30 fields (`temperature_annual`
   0x3AA9_0CBC_D0D4_A511), the CLI's 30 climate fields
   (`temperature_annual` 0x9CBB_F0F0_5554_53FC); the 16 other CLI fields
   and every other golden value unchanged. Maps (`out/M4-52/maps/`, 40,000
   cells, the stage against `main`'s models, made by the branch's code,
   `branch/logs/render_*.log`, the same ranges as the refinement's maps;
   viewed): `sst_tropics.png`
   and `sst_tropics_main.png` (288–306 K): `main`'s cold band along the
   whole equator of the large ocean becomes a warm west and a cold tongue
   narrowing eastwards to the continent at 165° E; `sst_less_main.png`
   (±10 K; −8.0 to +13.5 K): the equator of the large ocean much warmer in
   its west (most just east of the island at 50° E) and little changed in
   its east, the narrow ocean west of the central continent warmer at its
   coasts, the subtropics slightly cooler; `depth_m.png` (0–200 m; 39.5 to
   149.0 m): 100 m off the equator, about 150 m in the west of each
   equatorial stretch of ocean and about 40 m against its eastern coast;
   `wind_east_less_main.png` (±4 m/s; −4.0 to +0.7 m/s): an easterly band
   along the whole equator, slightly stronger westerlies at about 40–45°;
   `vertical_m_yr.png` (±100 m/yr): a line of upwelling on the equator
   with sinking at 2–4° on either side, against `main`'s upwelling off the
   equator (`vertical_m_yr_main.png`); `temperature_annual_less_main.png`
   (±6 K) and the band means: the equatorial oceans 1.5–1.8 K warmer, the
   subtropical oceans 0.6–0.9 K colder, the northern land poleward of
   50° N 0.9–1.7 K warmer; `precipitation_annual_less_main.png` (±1 m/yr):
   the rain back on the equator (+0.6 to +1.3 m/yr at 10° S–10° N) from the
   bands at 10–20° N and S (−0.3 to −0.65 m/yr). The stage's time (`branch/logs/timing.log`, release, this machine
   quiet, one run at a time, the branch against `main`'s models,
   `PROTO_MAIN`): 10,000 cells 35.3 s (20 years) against 40.9 s (22),
   40,000 cells 205.7 s (25) against 232.5 s (28), 160,000 cells 1,179.8 s
   (27 years, settled, never relaxed, no warning) against 1,441.9 s (39):
   0.86, 0.88 and 0.82 times (`main`'s as M4-49 measured it: 40.4, 232.9,
   1,455.2 s); an earlier run under other users' load (62.8 and 299.8 s
   against 51.8 and 365.0 s) was discarded. The
   design document's rows 地上風, 海流, 海面水温, 計算の流れ and 較正
   updated.
6. Criterion 6. `mise run ci` passes on the branch at d51bae6 (the code,
   tests and documents before the review; `out/M4-52/ci1.log`, 30 min
   22 s): fmt, clippy `-D warnings`, rustdoc, the browser build's lints,
   2,477 tests summed over debug and release (kuniumi-sim 742 in debug,
   754 s, and 736 in release, 442 s), 0 failed, MSRV 1.85.0, cargo-deny
   (advisories, bans, licences and sources ok).

Review: round 1 (APPROVE; the reviewer re-ran `mise run ci` at 29fa1b1,
31 min 55 s, 2,477 tests, and probed the branch's and `main`'s code
independently: the fit, the warm pool, the no-stall mutant on both grids,
the scans' files and corners 112 and 123, corner 48 at 45° for the CLI, the
maps from both trees, the timing one run at a time and the 160,000-cell
loop; `out/review/M4-52/`), with one minor finding and two nits: R1-1
(minor; the documentation of `SeaSurfaceModel::from_stress` still called it
the model of the coupled loop and of `monthly_sea_surface_temperature`):
corrected (`from_stress_with_deep_water` at `T_fz`, with the thermocline
`T_th = T_d`; the loop and the sea surface alone take
`from_stress_with_waters`); R1-2 (nit; the fixed-point test rebuilds the
upwelling with `T_th = T_d`): its comment says that the volumes do not
depend on the waters; R1-3 (nit; `moisture`'s "Limitations" gives the
wettest cells as 73 mm/day, stale on `main` already, and the warm pool
raises the stage's wettest annual mean from 65.4 to 84.7 mm/day by the
reviewer's dumps): left as it is, outside this ticket's targets (the
moisture's limitations are measured on the energy balance's winds), noted
here for the moisture's next calibration (M4-08). `mise run ci` passes
again after the fixes (at ade66b9, `out/M4-52/ci2.log`, 29 min 42 s: 2,477
tests summed, kuniumi-sim 742 in debug, 757 s, and 736 in release, 443 s,
0 failed, MSRV 1.85.0, cargo-deny ok).

Follow-ups: M4-53 (draft; the thermocline's bounds, its water warming
colder mixed layers, and the two coupled loops of the bounds planets the
easterly leaves unsettled at seeds 1 and 2; listed after M4-51).

### The question to the owner during the implementation (2026-12-02)

`moisture::tests::earth_hydrological_cycle_is_calibrated` (M4-06's
criterion 4: the moisture of the energy balance's winds over the sea
surface alone, release 40,000 cells, 0.9–1.1 m/yr and 22–28 kg/m²) gives
1.114 m/yr and 23.75 kg/m²: the sea surface alone now has the warm equator
of the thermocline's water of its energy balance's state (the approved
plan), and its rain is above the bound; at `U_g` = 0 m/s still 1.107 m/yr
(`out/M4-52/branch/`, the probe's `PROTO_UG`). The calibration's target,
the coupled state (`coupling::tests::earth_is_calibrated_with_its_coupled_climate`),
rains 1.097 m/yr; debug builds (10,000 cells, bound 0.8–1.1) 0.947 m/yr.
Options: (1, recommended) the release bound of that test raised to
1.15 m/yr (what it measures with a margin, the owner's rule of M4-43 for the
sea surface alone; the coupled state keeps 1.0 ± 0.1); (2) the test run on
the coupled state's winds and temperatures instead; (3) M4-52 held.

### The owner's decision during the implementation (2026-12-02)

**The release bound raised to 1.15 m/yr** (the recommended option, "上限を
1.15 m/年に上げる"): `earth_hydrological_cycle_is_calibrated` measures
1.114 m/yr against 0.9–1.15 m/yr, its comment giving the value and the
reason; the coupled state's target 1.0 ± 0.1 m/yr unchanged.

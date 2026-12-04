# M4-53 The thermocline's bounds and the hot water worlds under the easterly

- Status: done
- Milestone: M4
- Depends on: M4-52
- Crates: kuniumi-sim (stages/climate: sea_surface/thermocline (the depth's bounds), circulation (the easterly's width) and their tests; the documentation of sea_surface, circulation, coupling and the stage; the bounds tests' documentation in lib.rs), kuniumi-cli (tests: the warnings test's planet)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08, D-22

## Goal

The equatorial thermocline of the Climate stage stays within the ocean and
never warms the water it rises into, and the coupled loops of the bounds
tests' planets settle at seeds 1 to 3 with the equatorial easterly, as they
did before M4-52. (By the owner's decision of 2026-12-04 the warming is
left as measured and goes to M4-58; this ticket bounds the depth and
settles the loops.)

## Scope

Found by M4-52 (its "The refinement", "The thermocline's limitations" and
"The bounds planets"; the owner's decision of 2026-12-02 sends them here):

- The thermocline's depth is unbounded: the linear equatorial balance
  `c² ∂h/∂x = τ/ρ₀` gives −2,199 m to +2,126 m on the bounds planets
  (corner 112 at seed 1; 1,000 cells, the last year's thermocline of each
  loop), and 42 of the 381 planets with an equatorial ocean have it above
  the surface somewhere, where `κ(h)` saturates.
- The upwelled water warms a mixed layer colder than `T_ref,i`: up to 43 %
  of the upwelled volume on the hot water worlds of 10 bar and a 10-year
  orbit (corners 122, 124 and 126, `T_th` 398–410 K above their cooler
  coupled equator), as much warming as cooling on corner 88 at seed 3
  (1.7 × 10¹⁴ W each); 1.2 % of the volume on the calibration world (2.3 TW
  against 2.65 PW of cooling), none on Earth's 10,000 and 1,000 cells.
- Two coupled loops of the bounds tests' planets are not periodic after
  100 years with the easterly: corner 112 at seed 1 (0.561 K in its last
  year, wandering by 0.1–2 K a year, relaxed from year 4) and corner 123 at
  seed 2 (0.083 K); at seed 3 every planet settles. With M4-49's `A` and
  `D` the same scan had six (corners 112 and 114 at seeds 1 and 2, 123 at
  seeds 1 and 3); of those, the easterly alone leaves four, the
  thermocline alone one; an easterly at least one or 1.5 grid spacings wide
  (the three corners' `L` of 2.0° and 6.0° are narrower than the 1,000
  cells' 6.4°) moves which of them settle without settling all (M4-52's
  `out/M4-52/proto/scan/u_*.all`).

In: candidate remedies measured on the bounds planets at seeds 1 to 3 and
on Earth (a depth bounded within the ocean, an upwelled water no warmer
than the mixed layer, an easterly band resolved by the grid), the owner's
choice among them, and the stage with it.

Out:
- The Ekman overturning's strength on other worlds (M4-50); the loops off
  the bounds tests' box (M4-51).

## Implementation notes

### The refinement (2026-12-04): a prototype

A scratch probe outside the repository (`out/M4-53/probe/`, M4-57's with
new hooks): `sync.sh` builds `main` at 5b4c976 with the stage's probe
(`extra/proto_stage.rs`) and the env-controlled hooks of `hooks.py`, each
off by default: `PROTO_TH` (the last year's thermocline: its linear depth
and the depth used over the ocean cells with `g ≥ 1/2`, and the upwelled
water against the year's monthly means, its warming split into the
thermocline's own, `T_ref,i` above `max(θ_i, T_d)`, and the deep water's,
`θ_i` below `T_d`), `PROTO_HB` (the depth bounded), `PROTO_CAP` (the
upwelled water bounded by the mixed layer, below), `PROTO_EAST_SPACINGS`
(M4-52's: the easterly's half-width at least that many mean spacings of
the grid), `PROTO_MAXY` (the stage loop's most years), `PROTO_TRACE`,
`PROTO_NO_EASTERLY` and `PROTO_NO_THERMO` (diagnostics, `A` and `D` not
refitted); `scan_stage.sh` runs the stage's `climate` of each planet of a
list (`lists_bounds.txt` the 135 planets at seeds 1 to 3, `lists_hot1k.txt`
corners 112–127 at seeds 1 to 10, `lists_warn.txt` M4-38's 864,
`lists_hot10k.txt` M4-46's 11 hot water worlds at seeds 1 to 3 on 10,000
cells), `th.py`, `summ.sh` and `cmp.sh` summarise and compare the scans;
`earth.sh` runs Earth's calibration and warm pool tests with the hooks;
release, this machine. Without a hook the probe is `main` line for line
(`scan/b_base` against `scan/b_main`, a build without the hooks: 405 of
405), and `main` reproduces M4-57's scan (2 loops not periodic, 1,477,
1,416 and 1,383 years summed).

**`main`** (`scan/b2_base`, the last year's thermocline of each loop):
the depth spans −2,001 m (corner 112 at seed 2) to +1,796 m (corner 112
at seed 1), and 41 of the 381 planets with an equatorial ocean have it
above the surface somewhere (M4-52's −2,199 to +2,126 m and 42, before
M4-56 and M4-57); Earth on 1,000 cells 0.5–165.8 m, on 10,000 72.4–131.6 m,
on 40,000 39.9–148.8 m. The upwelled water warms a colder mixed layer
somewhere on 169 planets. M4-52's 43 % of the upwelled volume on corners
122, 124 and 126 (10 bar, a 10-year orbit) is the thermocline's on corner
122 (8.5 × 10¹⁴ of its 1.0 × 10¹⁵ W) but the deep water's on corners 124
and 126: their monthly means fall below `T_d`, the coldest *annual* mean
(M4-44), in the long winters of a 10-year orbit (42–43 % of the volume),
while their `T_th` lies within 1 K of `T_d` (the thermocline's own
warming 5.6 × 10¹¹ to 1.2 × 10¹³ W of 6.9 × 10¹⁴ to 8.6 × 10¹⁴ W). The
thermocline's own warming is largest on corner 114 at seed 3
(2.45 × 10¹⁵ W against 2.98 × 10¹⁵ W of cooling) and as large as the
cooling on corners 88 and 90 at seed 3 (1.70 and 1.94 × 10¹⁴ W); off the
box it exceeds the cooling on orbit 0 at seed 4, obliquity 90°, e = 0.6
(3.1 × 10¹⁵ W against 2.4 × 10¹⁵ W) and in the small seas of the dry
corners 16–19 (corner 19 at seed 3, 0.1 bar: 5.3 × 10¹⁴ W against
3.7 × 10¹³ W); on the calibration world 1.16 % of the volume, 2.3 TW
against 2.65 PW (M4-52's); none on Earth's 10,000 and 1,000 cells.

**The remedies measured:**
- **HB**, the depth bounded within the wind-driven layer: `h_i` at least
  0 (the surface) and at most `H_w` = 1,000 m
  (`OceanParams::layer_depth_m`, the layer whose transport the currents
  carry). The upper bound changes nothing physical (`κ(1,000 m)` ≈ 10⁻¹³);
  the lower bound caps `κ(h)` at `κ(0)` = 0.893 instead of 0.972.
- **CAP**, the upwelled water no warmer than the mixed layer: the
  thermocline's excess `T_ref,i − T_d` of each month at most
  `max(θ_i − T_d, 0)` with `θ_i = max(T_i, T_fz)` of the year before's
  monthly mean (of the energy balance's state in the first year), so that
  the model stays linear within the year; in the periodic state no
  month's upwelled water is warmer than the month's mean mixed layer
  above `T_d`. Variants: of the year before's annual mean (CAP-a), and
  including the deep water, `T_ref,i` at most `θ_i` even below `T_d`
  (CAP-f, which changes M4-44's law away from the equator too).
- **E1, E1.5**, the easterly resolved by the grid: its half-width
  `max(L, s Δ)` with `Δ` the grid's mean spacing and `s` = 1 or 1.5 (M4-52's
  hook). With `s` = 1 it changes Earth (`L` = 5°) only below 1,650
  cells, an Earth-sized planet of 8-hour days (2.9°) below 4,900, corner
  123 (13,000 km, 8-hour days: 2.0°) below 10,300 and corners 112–114
  (1,500 km: 6.0°) below 1,140.

**The bounds planets** (405 runs at seeds 1 to 3, 1,000 cells; the loops
not periodic after 100 years and their last year's change; years summed;
runs whose stage differs from `main`):

| Variant | Not settled | Years s1 / s2 / s3 | Differ | Depth used | Thermocline's own warming, largest |
| --- | --- | --- | --- | --- | --- |
| `main` | 112 s1 (3.9 × 10⁻³ K), 123 s2 (0.214 K) | 1,477 / 1,416 / 1,383 | | −2,001 to 1,796 m (41 above the surface) | 2.45 × 10¹⁵ W (114 s3) |
| HB | 112 s1, **114 s3** (8.7 × 10⁻³ K), 123 s2 | 1,476 / 1,413 / 1,430 | 39 | 0 to 1,000 m | as `main` |
| CAP | 112 s2 (1.3 × 10⁻² K), 123 s2 (0.32 K) | 1,444 / 1,503 / 1,455 | 82 | as `main` | 1.1 × 10¹² W (112 s2) |
| CAP-a | 112 s1, 114 s2, 123 s2 | 1,478 / 1,506 / 1,428 | 43 | | |
| CAP-f | 112 s2 (1.05 K), 123 s2 (0.51 K) | 1,676 / 1,520 / 1,595 | 155 | | every warming ≤ 1.7 × 10¹¹ W |
| E1 | 112 s1, 112 s2, **114 s3** (2.5 × 10⁻³ K) | 1,477 / 1,406 / 1,393 | 203 | | |
| E1.5 | 114 s1, 114 s2 | 1,445 / 1,388 / 1,371 | 207 | | |
| HB + CAP | 112 s1, 114 s2 (0.96 K), 123 s2 | 1,483 / 1,534 / 1,473 | 103 | 0 to 1,000 m | 4.9 × 10¹³ W (114 s2) |
| **HB + E1** | **none** | **1,511 / 1,375 / 1,390** | 203 | 0 to 1,000 m | 2.5 × 10¹⁵ W (112 s2) |
| HB + E1.5 | **112 s3** (2.9 K), 114 s1, 114 s2 | 1,454 / 1,385 / 1,419 | 207 | | |
| CAP + E1 | 112 s1, 112 s2 | 1,537 / 1,421 / 1,445 | 246 | | |
| CAP + E1.5 | 112 s2, **112 s3**, 114 s1–**s3** | 1,543 / 1,463 / 1,511 | 250 | | |
| HB + CAP + E1 | 112 s2, 114 s2 (2.5 K), **114 s3** (1.5 K) | 1,497 / 1,451 / 1,502 | 246 | 0 to 1,000 m | 1.0 × 10¹¹ W (112 s2) |
| HB + CAP + E1.5 | **112 s3**, 114 s1–**s3** | 1,511 / 1,455 / 1,508 | 250 | | |
| no easterly | 123 s2 (5.3 K) | 1,414 / 1,404 / 1,341 | 359 | | |
| no thermocline | 4 | 1,512 / 1,487 / 1,442 | 292 | | |

(In bold, a loop at seed 3, the bounds tests' seed: such a variant fails
the bounds tests as they stand.)

**The hot water worlds of 10 bar** (corners 112–127 at seeds 1 to 10,
1,000 cells, 160 runs; `scan/h_*`): `main` 4 not settled (112 s1, s8,
114 s9, 123 s2), 3,696 years summed; HB 4 (3,683); CAP 7 (adding corner
120 at seeds 7 and 10; 4,232); E1 6 (3,327) and E1.5 6 (3,542), all of
corners 112 and 114; HB + E1 4 (112 s5, s8, 114 s6, s7; 3,478); HB + CAP 5
(4,118); HB + CAP + E1 4 (3,799); HB + CAP + E1.5 15 (4,181). Run on to
300 years (`logs/long_*`), 10 of the 11 loops of corners 112 and 114 not
periodic after 100 years that were tried settle, in 104 to 228 years
(corner 114 at seed 2 with HB + CAP + E1 0.43 K after 300); corner 123 at
seed 2 does not without a wider easterly (0.09 to 0.11 K after 300,
wandering by 0.01–0.9 K a year, relaxed from year 7; an ocean all round
the planet, 13,000 km), and settles in 16 or 17 years with it, in each of
the eight variants with E1 or E1.5.

**Off the box** (M4-38's 864 planets; `scan/w_*`): `main` every loop
settles, 15,092 years summed (M4-57's); HB + E1 every loop, 15,072 (826
runs differ); HB + CAP 4 not settled (orbit 0 at seed 8, obliquity 60° and
90°, e = 0.3 and 0.6; 2.5 × 10⁻³ to 0.13 K), 16,476 years; HB + CAP + E1 5
(the same and e = 0.0167 at 90°), 16,508. With CAP the thermocline's own
warming falls to at most 2.3 × 10¹¹ W off the box (`main` 3.1 × 10¹⁵ W).

**Earth** (the world of seed 1, `logs/earth_*`, `logs/e40k_*`): on
40,000 cells `main` 288.023 K, `P₂` −27.984 K, the worst band 4.45 K,
1.0966 m/yr, 23.75 kg/m², the warm pool 29.18 and 23.36 °C (+5.82 K), the
coldest equatorial water 17.61 °C, 1.35, 1.35 and 1.26 PW at 10, 15 and
20° N, 25 years relaxed from year 20 (M4-52's numbers); HB + E1 the same
stage bit for bit (its depth 39.9–148.8 m within the bounds, its `L` of 5°
wider than 1°); CAP 288.024 K, −27.979 K, 4.45 K, 1.0965 m/yr,
23.75 kg/m², 29.18 and 23.35 °C (+5.83 K), 17.61 °C, 1.36, 1.35, 1.26 PW,
25 years, its warming 3.0 MW (2.3 TW); CAP-f the same as CAP (`T_d` is
`T_fz`). On 10,000 cells HB + E1 the same bit for bit (20 years), CAP 19
years; on 1,000 cells HB + E1 17, 15 and 17 years at seeds 1 to 3 (`main`
16, 15, 17), its easterly 6.4° wide.

**The hot water worlds on 10,000 cells** (M4-46's 11 at seeds 1 to 3,
`scan/t_*`; only `main` and HB + E1): `main` settles 27 of the 33 loops
(not corners 112 at seeds 1 and 2, 113 at seed 1 and 114 at seeds 1 to 3,
M4-57's; corner 48 at seed 2 warns of its energy balance), 1,479 years
summed; HB + E1 the same 27 (21 runs differ; corners 48, 50, 114 and 122
bit for bit at each seed), 1,614 years, corner 120 at seeds 2 and 3 in 69
and 92 years instead of 32.

**Findings.**
- The hot water worlds of 10 bar and 8-hour days on 1,000 cells (corners
  112 and 114, 1,500 km, a 90-day orbit) are slow and chaotic under every
  variant: each change of the model moves which of their runs take more
  than 100 years (M4-46's and M4-54's planets, there on 10,000 cells), 3
  to 6 of their 20 runs at seeds 1 to 10 (15 with HB + CAP + E1.5), while
  their loops settle when run on. No variant settles them as a class; which loops a variant leaves
  at seeds 1 to 3 is chance (HB + E1 settles all, corner 114 at seed 3 in
  exactly 100 years).
- Corner 123 at seed 2 is the easterly's under-resolution: its band of
  `L` = 2.0° falls between the 1,000 cells' rows (6.4°), and an easterly at
  least one spacing wide settles it in every variant.
- The bound on the depth is physical and cheap, and leaves Earth on
  10,000 and 40,000 cells bit for bit.
- The bound on the upwelled water, lagged by a year as measured, costs
  convergence: 3 to 5 % more years summed on the bounds planets, 3 to
  15 % on the hot water worlds and 9 % off the box than the same variant
  without it, corner 120 at one or two seeds, 4–5 loops of orbit 0 at
  seed 8 off the box. It removes the thermocline's warming (Earth: 2.3 TW to 3 MW) while
  Earth's calibration stays within 0.005 K. An exact bound within the
  sub-step (a piece of Newton's iteration, as the water at `T_fz` under
  ice) would not lag, but touches every solve of the sea surface (the
  months, the frozen sub-steps, the partial years, the warm start and the
  balance step); not measured.

### The plan (option 1, the owner's choice)

1. **The depth's bounds** (`sea_surface/thermocline.rs`,
   `equatorial_thermocline`): each ocean cell's depth
   `h_i = min(max(H + g_i Δh(λ_i), 0), H_w)`, `H_w` the wind-driven
   layer's depth of the ocean's parameters (`OceanParams::layer_depth_m`,
   1,000 m), written with comparisons as the prototype; land keeps `H`.
   Documented in "The thermocline" (the thermocline outcrops where the
   linear balance would lift it above the surface; `κ(0)` = 0.893) and
   in `Thermocline::depth_m`.
2. **The easterly's width** (`circulation.rs`, `CirculationModel::new` /
   `Easterly::new`): the band's half-width `max(L, s Δ)` where `L > 0`,
   `s` = 1 a new constant
   (`CirculationParams::EQUATORIAL_EASTERLY_MIN_SPACINGS`), `Δ = √(4π/n)`;
   `L` = 0 stays off (M4-49's circulation, `test_worlds::without_easterly`).
   Documented in "The equatorial easterly" with the grids it changes.
3. **Tests first**: the depth within `[0, H_w]` under a uniform easterly
   strong enough to lift the linear thermocline above the surface and
   below `H_w` (a 1,000-cell strip, the linear closed form of
   `a_uniform_easterly_tilts_the_thermocline_linearly` computed in the test
   for the cells within the bounds), failing on `main`; the easterly's
   weight at a 1,000-cell grid `exp(−φ²/(2Δ²))`, and Earth's 5° on 10,000
   cells unchanged, failing on `main`; the bounds tests at seed 3 with
   every list empty; the CLI's warnings test on a planet that warns (corner
   123 at seed 2 settles: one of HB + E1's four of the hot water worlds at
   seeds 4 to 10, corner 112 at seed 5 or 8 or 114 at seed 6 or 7, by its
   last year's change); the tests whose measured numbers change on coarse
   grids measured again (none of the 10,000- and 40,000-cell Earth tests
   should).
4. **Golden values**: Earth's stage and the CLI's world (10,000 cells) and
   the machinery tests (M4-49's models) unchanged by construction; any
   golden value on a coarser grid recorded again only if it changes, as a
   world-breaking change (the Climate stage on grids coarser than about
   1,650 cells, and where the thermocline outcrops).
5. **Documents**: `sea_surface` ("The thermocline", "Limitations": the
   depth bounded, the warming measured and split, the loops),
   `circulation` ("The equatorial easterly"), `coupling` and `climate.rs`
   where they cite the unsettled loops, `lib.rs` (the bounds tests' scan),
   the design document's rows 地上風 and 海流; `CHANGELOG.md` (Changed,
   World-breaking).
6. **Measurements** into `out/M4-53/`: the bounds scan at seeds 1 to 3,
   the hot water worlds at seeds 1 to 10 (1,000 cells) and at seeds 1 to 3
   (10,000), the 864 off the box, Earth on 1,000, 10,000 and 40,000 cells,
   each against `main`; maps of a bounded thermocline (corner 112 at seed 1:
   its depth, linear and bounded, and its annual sea surface) and of
   Earth's 1,000-cell easterly against `main`, viewed.
7. **Follow-ups** (drafts): M4-58, the upwelled water no warmer than the
   mixed layer (the thermocline's own warming, exact within the sub-step,
   and the deep water's warming of the long winters of slow orbits,
   M4-44's annual `T_d`), after M4-54; M4-54's scope extended to the
   1,000-cell loops of corners 112 and 114 at seeds 1 to 10.

Size: about 600 changed lines (code 40, tests 200, documents 200, this
ticket 160).

With option 2 the plan adds CAP: `SeaSurfaceModel::from_stress_with_waters`
and `with_thermocline` take the year before's monthly means, the
overturning's reference becomes monthly (`Overturning::set_reference`),
`monthly_sea_surface_temperature` takes those of its energy balance's
state (the coupled loop's first year bit for bit), Earth's measured tests
and the stage's golden values change (10,000 cells, 19 years), and the
bounds tests' list of unsettled loops at seed 3 holds corner 114 (about
900 lines).

### The question to the owner (2026-12-04)

Which remedies the stage takes. Options:

1. **HB + E1** (recommended): the depth within 0–1,000 m, the easterly at
   least one grid spacing wide; every loop of the bounds planets settles
   at seeds 1 to 3 (corner 114 at seed 3 in exactly 100 years) and every
   one of the 864; the hot water worlds as on `main` (4 of 160 not settled
   at seeds 1 to 10 on 1,000 cells, the same 6 of 33 on 10,000, M4-54's);
   Earth on 10,000 and 40,000 cells unchanged bit for bit;
   the thermocline's warming of colder mixed layers left as measured
   (on the bounds planets at most 2.5 × 10¹⁵ W against 3.2 × 10¹⁵ W of
   cooling, corner 112 at seed 2; off the box more than the cooling on a
   few; Earth 2.3 TW) and stated in "Limitations", follow-up M4-58 for an
   exact bound.
2. HB + CAP + E1: the ticket's goal in full (the thermocline's warming at
   most 10¹¹ W, Earth's calibration within 0.005 K); three loops of the
   bounds planets not settled, corner 114 at seed 3 among them (the bounds
   tests' list changed, the owner accepting it), five off the box, 4–9 %
   more years summed.
3. HB + CAP without E1: the depth and the warming bounded; three loops not
   settled at seeds 1 and 2 (corners 112 s1, 114 s2, 123 s2), seed 3 all
   settled; four off the box.
4. M4-53 held: first the exact bound of the upwelled water within the
   sub-step (a new ticket, measured as here), then the choice.

### The owner's decision (2026-12-04)

**HB + E1** (the recommended option, "HB+E1 (Recommended)"): the
thermocline's depth bounded within 0–1,000 m and the easterly's half-width
at least one mean spacing of the grid; the thermocline's warming of colder
mixed layers stays as measured, stated in `sea_surface`'s "Limitations",
with follow-up M4-58 (draft); M4-54 takes corners 112 and 114 on 1,000
cells. The plan above approved as written.

## Acceptance criteria

- [x] The thermocline's depth of every ocean cell within `[0, H_w]`
      (`H_w` = 1,000 m) by a unit test that fails on `main`; on the bounds
      planets at seeds 1 to 3 measured before (−2,001 to +1,796 m, 41
      planets above the surface somewhere) and after (0 to 1,000 m), and the
      warming of colder mixed layers measured before and after, split into
      the thermocline's own and the deep water's, stated in `sea_surface`'s
      "Limitations" (the owner's bound: left as measured, follow-up M4-58).
- [x] The easterly's half-width at least the grid's mean spacing by a unit
      test that fails on `main` (Earth's 5° on 10,000 cells unchanged);
      every coupled loop of the bounds planets settles at seeds 1 to 3
      (the scan recorded, the bounds tests at seed 3 with every list empty
      in release and debug builds), every loop of M4-38's 864 settles, the
      hot water worlds at seeds 1 to 10 on 1,000 cells and at seeds 1 to 3
      on 10,000 recorded against `main`.
- [x] Earth's calibration and M4-41's warm pool kept: the stage on 10,000
      and 40,000 cells the same as `main` bit for bit (the stage's golden
      values and Earth's measured tests unchanged), Earth on 1,000 cells
      measured; the CLI's warnings test on a planet that warns.
- [x] The maps of item 6 in `out/M4-53/` viewed and described; the changed
      runs stated under World-breaking in `CHANGELOG.md`; the design
      document's rows 地上風 and 海流 updated.
- [x] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim thermocline
cargo test --release -p kuniumi-sim easterly
cargo test --release -p kuniumi-sim bounds
cargo test --release -p kuniumi-cli warnings
```

The probe, scans and logs in `out/M4-53/probe/`.

## Result

What was done (option 1, HB + E1, the owner's choice):
- **The depth's bounds** (`sea_surface/thermocline.rs`): each ocean cell's
  depth `H + g Δh` bounded within `[0, H_w]` (`within_layer`, comparisons
  as the prototype), `H_w` = `OceanParams::layer_depth_m` (1,000 m); the
  thermocline's parameter check panics where `H > H_w` (a flat
  thermocline then could not stay at `H`).
- **The easterly's width** (`circulation.rs`): `Easterly::new` takes the
  half-width `max(L, s Δ)` with the new
  `CirculationParams::EQUATORIAL_EASTERLY_MIN_SPACINGS` = 1; `L` = 0 stays
  off.
- **Tests**: `the_thermocline_lies_within_the_wind_driven_layer`,
  `the_mean_depth_lies_within_the_wind_driven_layer` (should panic) and
  `the_equatorial_easterly_is_at_least_a_grid_spacing_wide` (new); the
  thermocline's tests of strong stresses (`a_uniform_easterly_tilts_the_thermocline_linearly`,
  `a_stress_that_turns_piles_the_water_where_it_converges`,
  `the_band_s_stress_is_weighted_towards_the_equator`,
  `an_island_is_a_coast_where_it_holds_half_the_band_s_weight`) expect the
  bounded linear depth; the CLI's warnings test on corner 112 at seed 8.
- **Documents**: `sea_surface` ("The thermocline", "Limitations": the
  bounds, the warming measured and split, the loops), `circulation` ("The
  equatorial easterly", "Limitations", the new constant), `coupling`
  ("Convergence"), `climate.rs`, `lib.rs` (the bounds tests' scan), the
  design document's rows 地上風 and 海流, `CHANGELOG.md` (Changed,
  World-breaking).

Deviations from the plan:
- The test of the easterly's width runs on a 1,000-cell grid under a
  zonal climate written in the test (300 − 40 sin²φ K with a 4 K wave in
  longitude), not on Earth's world of 1,000 cells: the rule does not
  depend on the world, and the grid alone is cheap in debug builds.
- The bounds' mean-depth check (`H ≤ H_w`) was not in the plan; without it
  a thermocline of `H` below the layer would not be flat without a zonal
  stress.
- Its first draft took the 1,000 cells' spacing as 6.416° (a hand
  calculation; Python gives 6.4228°) and so failed on `main` at that
  assertion rather than at the width: corrected, it fails on `main`'s
  `circulation.rs` at the width (the band of `L` alone 0.577 m/s off,
  `out/M4-53/logs/easterly_test_on_main.log`) and passes on the branch.
  `the_thermocline_lies_within_the_wind_driven_layer` asked for more than
  10 equatorial cells at `H_w`, of which the strip has 7; it asks for 5 at
  each bound.

Evidence (release, this machine; the scratch probe `out/M4-53/probe/`:
`bin/branch` is the branch's code without hooks, `scan/br_*` its scans,
`scan/b_base`, `h_base`, `w_base`, `t_base` `main`'s; logs in
`out/M4-53/logs/` and `out/M4-53/probe/logs/`):

1. Criterion 1 (the depth's bounds and the warming). The four
   thermocline tests of strong stresses and the new one fail on `main`
   (`logs/tests_before.log`: the depth outside `[0, H_w]`, the linear
   depth where it is bounded, the island's coast at −197.5 m) and pass on
   the branch; `the_mean_depth_lies_within_the_wind_driven_layer` panics
   on the branch only. The strong easterly: 35 equatorial cells at the
   surface, 7 at `H_w`, 33 between, within 6.3 m of the bounded linear
   tilt (range 2,459 m). On the bounds planets at seeds 1 to 3 (the last
   year's thermocline of each loop, ocean cells with `g ≥ 1/2`): before,
   −2,001 to +1,796 m, 41 of the 381 planets with an equatorial ocean above
   the surface somewhere (`scan/b2_base`); after, 0 to 1,000 m (the linear
   depth −1,523 to +2,479 m; the prototype's `scan/b3_hb_e1`, whose
   stage is the branch's line for line, 405 of 405), Earth's world of seed
   3 at the surface on 2 cells (its linear depth −7.9 m). The warming of
   colder mixed layers, split: before, on 169 planets, by the
   thermocline's water on 105, at most 2.45 × 10¹⁵ W against 2.98 × 10¹⁵ W
   of cooling (corner 114 at seed 3), by the deep water below `T_d` on
   corners 124 and 126 (42–43 % of the upwelled volume); after, on 169, by
   the thermocline's water on 104, at most 2.48 × 10¹⁵ W against
   3.21 × 10¹⁵ W (corner 112 at seed 2), the deep water's as before; off
   the box more than the cooling on 135 of the 864 (orbit 0 at seed 4,
   90°, e = 0.6: 3.3 × 10¹⁵ W against 2.3 × 10¹⁵ W); Earth's 40,000 cells
   2.3 TW against 2.65 PW, unchanged. Stated in `sea_surface`'s
   "Limitations", left as measured by the owner's decision (follow-up
   M4-58).
2. Criterion 2 (the easterly and the loops).
   `the_equatorial_easterly_is_at_least_a_grid_spacing_wide`: on 1,000
   cells `U_t` −3.165 m/s, the added easterly `U_t exp(−φ²/(2Δ²))` within
   1.3 × 10⁻¹⁵ m/s, the band of `L` alone up to 0.577 m/s off (the test
   fails on `main` there); `the_equatorial_easterly_carries_the_trades`
   (10,000 cells, `L` = 5°) unchanged. The bounds planets at seeds 1 to 3
   (`scan/br_bounds`): every model of the 405 settles with every value
   finite and no warning, the coupled loops in 1,511, 1,375 and 1,390
   years summed (`main` 1,477, 1,416, 1,383, two not settled), corner 123
   at seed 2 in 17, corner 112 at seed 1 in 88, corner 114 at seed 3 in
   100 (`main` 57), 203 runs differing from `main`; the bounds tests pass
   in release (the suite, `logs/suite_rel1.log`: 748 passed, the two
   failures the test drafts above) and debug (`mise run ci`). M4-38's 864
   (`scan/br_warn`): every loop settles, 15,072 years summed (`main`
   15,092), 826 differ. The hot water worlds of 10 bar at seeds 1 to 10 on
   1,000 cells (`scan/br_hot1k`, the prototype's `h_hb_e1` line for line):
   4 of 160 not settled (corner 112 at seeds 5 and 8, 0.121 and 0.683 K;
   corner 114 at seeds 6 and 7, 0.088 and 1.53 K), 3,478 years (`main` 4,
   112 s1, s8, 114 s9, 123 s2, 3,696). M4-46's 11 hot
   water worlds at seeds 1 to 3 on 10,000 cells (`scan/br_hot10k`, the
   prototype's `t_hb_e1` line for line): the same 27 of 33 loops settle as
   on `main` (not corners 112 at seeds 1 and 2, 113 at seed 1 and 114 at
   seeds 1 to 3; corner 48 at seed 2 warns of its energy balance), 1,614
   years summed (1,479), 21 runs differ (corners 48, 50, 114 and 122 the
   same bit for bit).
3. Criterion 3 (Earth and the CLI). Earth's world of seed 1 on 40,000
   cells: the stage's coupled sea-level temperatures of the branch and of
   `main` the same bit for bit (`probe/dump40k/`, `cmp`; 25 years,
   2.683 × 10⁻⁴ K, both); on 10,000 cells the stage's golden values and
   every Earth test unchanged (the suites); the calibration and the warm
   pool therefore those of M4-52 (288.023 K, −27.984 K, 4.45 K,
   1.0966 m/yr, 23.75 kg/m²; 29.18 and 23.36 °C, 17.61 °C; 1.35, 1.35,
   1.26 PW; `probe/logs/earth_base.log`). On 1,000 cells at seeds 1 to 3 17,
   15 and 17 years (`main` 16, 15, 17), its depth 61.2–128.1, 74.8–120.6
   and 0–174.1 m. The CLI's warnings test on corner 112 at seed 8 passes
   (`logs/cli_warnings.log`; 5.8 s in release), its loop 0.683 K in its
   100th year.
4. Criterion 4 (maps, `out/M4-53/maps/`, the branch's dumps against
   `main`'s, `probe/extra/render53.rs`; viewed):
   `corner112_s1_1000_depth_main.png` and `…_depth_branch.png` (blue below,
   red above 100 m, ±1,700 m): on `main` the equatorial row of this ocean
   planet runs from −1,583 m (blue between about 80° W and 45° E, darkest
   near 15° W) to +1,796 m (darkest red, at the dateline); on the branch pale, 0 to 722 m,
   its shallowest cells at the surface; `…_sst_branch.png` (360–420 K):
   smooth zonal bands, 393–402 K, warmest at the equator, no front;
   `earth_s1_1000_wind_branch_less_main.png` (±2 m/s): the band widened to
   the rows at about ±6° (−0.3 to −0.6 m/s more easterly), the equatorial
   row itself nearly unchanged, nothing beyond about 15°;
   `earth_s1_1000_sst_branch_less_main.png` (±2 K): −0.77 to +0.52 K, the
   tropical seas cooler (most at 60–100° E), the high latitudes slightly
   warmer; `corner123_s2_1000_wind_branch_less_main.png` (±4 m/s): the
   easterly now over the rows within about ±10° (up to −3.4 m/s), a few
   equatorial cells that took the whole narrow band before slightly less;
   `corner123_s2_1000_depth_branch.png`: the ring ocean's thermocline 0 to
   176 m, at the surface on one cell. As expected: the depth bounded, the
   band spread over the grid's rows.
5. Criterion 5. `mise run ci` passes on the branch at 5429a5f (the code
   and documents; the later commits change only tickets;
   `out/M4-53/ci1.log`, 35 min 10 s, with the 10,000-cell scan running
   beside it): fmt, clippy `-D warnings`, rustdoc, the browser build's
   lints, 2,505 tests summed over debug and release (kuniumi-sim 756 in
   debug, 870 s, and 750 in release, 464 s; the CLI's 16 in release,
   41 s, and in debug, 536 s), 0 failed, MSRV 1.85.0, cargo-deny
   (advisories, bans, licences and sources ok).

Review: round 1 (CHANGES_REQUESTED; the reviewer re-ran `mise run ci` at
0849950, exit 0, 31 min 48 s, built `main` and the branch independently,
ran the 405 bounds runs, Earth on 40,000 cells (`cmp`), the tests on
`main`'s code and the maps, `out/review/M4-53/`): R1-1 (major; the design
document's 計算の流れ still said the depth was unbounded, −2,199 to
+2,126 m, and that corners 112 and 123 did not settle, follow-up M4-53):
rewritten (the bound, the measured range before it, the clipped volume,
every loop settling at seeds 1 to 3 with the easterly's width, corners 112
and 114 chaotic on 1,000 cells, M4-54, the warming left to M4-58) in
9a2476a; R1-2 (minor; "at most 0.972 under a thermocline at the surface"
in `sea_surface` and `upwelled_contrast`): 0.893 at the surface, the bound,
0.972 the function's limit, in 9a2476a; R1-3 (minor; the clipped depth no
longer keeps the run's mean depth `H`): stated in "The thermocline" and
`equatorial_thermocline`, in 9a2476a; R1-4 (nit; `from_stress_with_waters`'
panics): `equatorial_thermocline` added, in 9a2476a; R1-5 (nit; the Goal's
warming): the Goal notes the owner's decision, in 9a2476a. `mise run ci`
passes again after the fixes (at 9a2476a, `out/M4-53/ci2.log`). Round 2
(APPROVE; the reviewer re-ran `mise run ci` at 07b03b3, exit 0, 37 min
14 s, 2,505 tests, rebuilt `main` and the branch with a dump probe, checked
the scans' numbers against "Limitations" and regenerated the maps,
`out/review/M4-53/r2/`), with two nits, both taken: R2-1 (a run that
outcrops has a mean depth "above `H`", read as shallower): "greater than
`H`"; R2-2 (the contrast "under 10⁻¹³" below `H_w`, 1.07 × 10⁻¹³ at the
bound): "about 10⁻¹³ or less". `mise run ci` passes after them
(`out/M4-53/ci3.log`).

Follow-ups: M4-58 (draft; the upwelled water no warmer than the mixed
layer, after M4-54); M4-54 extended to the 1,000-cell loops of corners 112
and 114 at seeds 1 to 10.

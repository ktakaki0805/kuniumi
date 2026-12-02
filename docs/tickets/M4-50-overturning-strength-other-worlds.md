# M4-50 The Ekman overturning's strength on generated worlds

- Status: done
- Milestone: M4
- Depends on: M4-49, M4-52
- Crates: kuniumi-sim (stages/climate: the tests of sea_surface/overturning, test_worlds, sea_surface's documentation)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ; 気候モデル / 較正：地球を正解として使う
- Decisions: D-08

## Goal

As drafted: the Ekman overturning's tropical heat transport and cold
tongue stay within the observed range on the Earth-parameter worlds of
other seeds and grids, not only on the calibration world (seed 1, 40,000
cells).

Since the owner's decision (2026-12-02, option 1 below): the overturning's
strength on generated worlds measured, explained by their geography and
held within bounds by a test, its mechanism a follow-up (M4-55).

## Scope

Found by M4-48's refinement (the owner's decision, 2026-11-30; M4-48's
"The overturning's strength on other worlds" gives the numbers): in the
periodic states of the coupled loop with the overturning and M4-40's `A`
and `D`, the Earth-parameter worlds of seeds 1 to 16 on 10,000 cells carry
1.4–4.2 PW northwards at 10–20° N (observed about 1.5–2 PW; K. E. Trenberth
& J. M. Caron 2001) with 82–234 Sv of upwelling within 5° of the equator,
seed 1 at the low end (1.42–1.52 PW, 82 Sv); the world of seed 1 on
160,000 cells carries 3.9–4.3 PW, its large ocean's equator at 13.2 °C,
10.4 and 12.3 K below its 5–10° N and S (Earth's coldest equatorial water
about 23–24 °C), its `P₂` coefficient −20.6 K (target −28 K on the
calibration world). M4-49 fits `A` and `D` on seed 1 at 40,000 cells only.

In:
- How the overturning's strength depends on the geography (the width of
  the equatorial oceans, cross-equatorial winds, equatorial coasts): a
  scan of worlds and seeds with the Climate stage of M4-49.
- Whether the model lacks a limit of the equatorial upwelling (the
  upwelled water's `κ`, the Ekman friction `r_E`, the thermocline of
  M4-41), measured against the observed tropical heat transport.

Out:
- The warm pool and the east–west structure of the cold tongue: M4-41.
- The coupled loop's convergence: M4-48.

## Implementation notes

### The refinement (2026-12-02): measured on `main` at 8874430

Since this ticket was drafted, M4-49 put the overturning into the Climate
stage and M4-52 added the equatorial easterly and the thermocline (with
`A`, `D` and `U_g` fitted again); the numbers of the Scope are from
before both. Measured again with a scratch probe, never committed
(`out/M4-50/proto/`: `sync.sh` builds `git archive` of the branch with
`extra/proto_m4_50.rs` and the hook of `hooks.py`; `scan.sh` runs the
probe's `proto_world`, the stage's coupled loop `coupled_run` with
`SeaSurfaceParams::earth()`, on the Earth-parameter world of a seed and a
grid; `py/table.py` and `py/regress.py` tabulate the scans; logs in
`logs/`, scans in `scan/`, maps in `out/M4-50/maps/`; release, this
machine). The probe reproduces the stage's numbers bit for bit (seed 1 on
10,000 cells: 20 years, relaxed from year 14, 1.15, 1.16, 1.10 PW, the
large ocean's equator 23.68 °C; on 40,000 cells 25 years, 1.35, 1.35,
1.26 PW, 26.37 °C: M4-52's).

**The scans** (`scan/base10k/`, `scan/base40k/`, `scan/base160k/`):

- Every loop settles: the 10,000-cell worlds of seeds 1 to 32 in 20 to 28
  years, the 40,000-cell worlds of seeds 1 to 9 in 23 to 27 (and the
  160,000-cell worlds below in 25 to 28, the 650,000-cell world of seed 1
  in 25, the Result).
- The ocean's northward transport at 10°, 15° and 20° N: 1.10 to 2.62 PW
  on 10,000 cells, 1.22 to 2.65 PW on 40,000; southwards at 10–20° S 0.91
  to 2.64 and 1.31 to 2.86 PW. The calibration world (seed 1 on 40,000
  cells) carries 1.26–1.35 PW northwards, the least of its scan in the
  mean of 10–20° N (seed 5 carries 1.22 PW at 20° N), and the 10,000-cell
  world of seed 1 (the debug builds') 1.10–1.16, the least of the
  10,000-cell scan. Averaged over 10–20° in each hemisphere the 41 worlds
  carry
  1.79 ± 0.36 PW (1.05 to 2.78; 40 of the 82 hemispheres within the
  observed 1.5–2 PW, 20 below, 22 above).
- The upwelling within 5° of the equator: 106 to 275 Sv on 10,000 cells,
  131 to 272 Sv on 40,000 (M4-48's 82–234 Sv were before M4-52's
  easterly; for scale, K. Wyrtki (1981, "An estimate of equatorial
  upwelling in the Pacific", J. Phys. Oceanogr. 11, 1205–1214) estimated
  about 50 Sv between 5° S and 5° N in the central and eastern Pacific).
- The cold tongue: the large ocean's equator (|φ| < 3°, as M4-36's test)
  at 21.0 to 30.7 °C on 10,000 cells and 22.1 to 27.1 °C on 40,000, 1.5
  to 5.8 K below both its 5–10° N and S; no world has M4-48's 13 °C. The
  coldest annual-mean equatorial cell is 11.6 to 21.1 °C on 10,000 cells
  (14.4 to 18.2 on 40,000), 2–3° from the equator and mostly next to a
  coast (on six worlds, `scan/cold10k/`, the coldest cell with no land
  within two rings of neighbours is 13.8 to 21.7 °C).
- The world of seed 1 on 160,000 cells (`logs/s1_160k.log`; 1,121 s):
  27 years, never relaxed; 2.71, 2.63, 2.51 PW northwards at 10°, 15°,
  20° N and 2.13, 2.01, 1.76 PW southwards (M4-48: 3.9–4.3 PW); 351 Sv
  rise within 5° of the equator; its large ocean (120–165° E, 50° wide)
  at 21.67 °C on the equator, 5.75 and 5.08 K below its 5–10° N and S
  (M4-48: 13.2 °C), all its equatorial oceans at 21.58 °C, the coldest
  equatorial cell 14.09 °C; mean 287.93 K, `P₂` −24.23 K, the worst band
  8.04 K (the calibration world: 288.02 K, −27.98 K, 4.45 K). The
  worlds of seeds 2 and 3 on 160,000 cells (`scan/base160k/`): 25 years
  (relaxed from year 7) and 28 (never relaxed); 1.82–2.24 and 1.70–1.91 PW
  northwards, 2.07–2.42 and 1.34–1.49 southwards; 278 and 176 Sv within
  5°; their large oceans' equators at 20.13 and 24.50 °C (at least 3.65
  and 3.99 K below their 5–10° N and S), the coldest equatorial cells
  13.46 and 14.22 °C.
- **Grids.** The same world resampled by the nearest cell onto 10,000 and
  40,000 cells (`PROTO_FROM`, as M4-48's probe; `scan/from160k_*`)
  carries 2.15–2.29 and 2.36–2.54 PW northwards (1.53–1.75 and 1.66–1.96
  southwards) with 240 and 313 Sv within 5°: on 160,000 cells the
  transport is 18 % larger than on 10,000 and 7 % larger than on 40,000
  (the hemispheres' means at 10–20°),
  the upwelling 46 % and 12 % (the frictional layer of `r_E`, 2.3° on
  either side of the equator, resolved by finer grids; converging), and
  the equator 1.9 K colder (23.59, 22.18, 21.67 °C). The rest of its
  strength is its geography: on 10,000 cells it ranks with the strongest
  of the scan. The default grid's world of seed 1 (650,000 cells) was
  measured again after the refinement (below, the Result).

**The geography.** Across the worlds the transport follows the ocean's
share of the band within 5° of the equator, `f_eq` (0.51 to 0.89): the
equatorial upwelling grows with it (correlation 0.81 on the 32 worlds of
10,000 cells, 0.91 on the 9 of 40,000), and the transport with the
upwelling (0.64 and 0.77 at 15° N and S on 10,000 cells, 0.55 and 0.61 on
40,000). A least-squares line through the 41 worlds' hemispheric means
(`py/regress.py`) is 0.18 + 2.22 `f_eq` PW (northwards 0.40 + 1.95 `f_eq`,
southwards −0.03 + 2.50 `f_eq`), 1.9 PW at `f_eq` = 0.77; Earth's
equatorial band is about three quarters ocean (South America, Africa and
the islands of the Maritime Continent span roughly 90° of longitude
between 5° S and 5° N; to be measured on ETOPO in M4-08). The calibration
world has the narrowest equatorial ocean of its scan with seed 2 (`f_eq`
0.60 on 40,000 cells; the 10,000-cell world of seed 1, 0.51, the narrowest
of its), which accounts for part of its low transport (seed 2, with the
same `f_eq`, carries 1.69–1.82 PW northwards). The transport per unit
`f_eq` still varies
by a factor of two (1.6 to 3.4 PW; 2.48 on average), partly with the
ocean's share of 10–20° N (correlation 0.66 and 0.60 with the transport at
15° N; 0.38 and 0.22 in the south); the 160,000-cell worlds (`f_eq` 0.64
to 0.71) carry 2.5 to 3.2 PW per unit `f_eq` (above, "Grids").

**The mechanism** (`proto_world`'s `SPLIT`: the implied transport across
a latitude split into the return of the deep ocean's heat north of it,
`H` times the ocean area north of it over the ocean's, and the rest, the
advection across the latitude and the vertical exchange north of it; and
`EKMAN`, the annual-mean Ekman volume across the latitude):

- The deep ocean gains `H` = 4.9 to 9.0 PW (10,000 cells) and 5.2 to 7.9
  PW (40,000): 166 to 354 Sv rise at 15.8–19.5 °C and sink at 21.3–26.5 °C,
  mostly within 5° of the equator, where a line of upwelling on the
  equator is flanked by sinking at 2–5° (seed 1 on 10,000 cells: 44 Sv
  rise and 5 sink within 2°, 19 rise and 29 sink at 2–5°; the maps
  `s1_40k_vertical_m_yr.png` and `s18_10k_vertical_m_yr.png`).
- Returned by area (M4-36's choice), `H` carries 2.0 to 3.7 PW across 10°
  N and 1.8 to 3.9 PW across 10° S, 1.3 to 1.9 times the whole transport;
  the advection and vertical exchange carry −0.56 to −1.27 PW (towards the
  equator). The transport is the deep ocean's return, not the Ekman
  transport across the latitude: that is 2 to 15 Sv at 10–20°, under the
  circulation's trades, whose annual-mean zonal wind over the ocean at
  10–20° is −1.3 to −3.0 m/s and speed 2.8–4.3 m/s (the 30 worlds with
  the probe's `WIND` line; observed zonal-mean trades 5–7 m/s,
  `circulation`'s "Limitations"), the zonal stress −0.008 to −0.019 Pa.
- With the hook `PROTO_RETURN` (`hooks.py`; seed 1 on 10,000 cells, the
  stage's `A` and `D`): the deep ocean's heat returned where the water
  rises gives 0.02 to 0.06 PW at 10–20° N and a large ocean's equator at
  32.7 °C, warmer than its 5–10° N and S (no cold tongue); returned where
  it sinks, 0.31 to 0.53 PW and 29.4 °C. A local return of the deep
  ocean's heat removes most of the transport and the cold tongue, because
  the Ekman transport across the tropics is weak.

**The limits the ticket names** (the 10,000-cell worlds of seeds 1 and 14,
the weakest and the strongest northward transport of seeds 1 to 16;
`scan/var/`; the stage's `A` and `D`, not fitted again; 1.10–1.16 and
2.25–2.62 PW at 10–20° N on `main`):

- `κ` 0.3 → 0.2: 0.78–0.85 and 1.87–2.19 PW;
- `λ` 0.625 → 0.75 (the thermocline's water 19.4 → 23.6 °C): 0.95–1.01
  and 1.94–2.22 PW;
- `r_E` (2 days)⁻¹ → (1 day)⁻¹: 0.73–0.85 and 1.83–2.08 PW (the
  upwelling within 5° 106 → 39 Sv and 239 → 104 Sv).

Each lowers both worlds; the ratio of their means at 10–20° N stays 2.1
to 2.5 (corrected in the review, R1-7; 2.2 to 2.6 before). None is a
missing limit of the spread: each would take the calibration world further
below the observed range (with `A` and `D` fitted again).

### Options (the recommended first)

1. **Record the dependence, test it on other worlds, no world change.**
   The ticket's premise (1.4–4.2 PW, an equator at 13 °C) no longer holds
   on `main`; the remaining spread follows the equatorial ocean's extent,
   and at Earth's extent the model carries about the observed transport
   (1.9 PW on 10,000 and 40,000 cells; finer grids 7–18 % more). The
   scans and the mechanism go into `sea_surface`'s documentation and the
   design document (replacing M4-48's sentences on other worlds); a test
   holds three other worlds within bounds; a new draft ticket takes the
   mechanism (the transport by the deep ocean's return rather than by the
   Ekman transport, with the weak trades) to the calibration on Earth's
   topography (after M4-08). World-breaking: no. The goal becomes: the
   overturning's strength on generated worlds measured, explained by
   their geography and held within bounds by a test, its mechanism a
   follow-up.
2. **Bound the equatorial upwelling** with `κ`, `λ` or `r_E` (above),
   `A` and `D` fitted again (world-breaking): lowers every world together;
   the calibration world would carry about 0.7–1.0 PW. Not recommended.
3. **Return the deep ocean's heat locally now** (where the water rises or
   sinks, or where deep water forms), `A` and `D` fitted again
   (world-breaking): measured above, the transport and the cold tongue
   largely vanish until the trades are as strong as observed, which is the
   circulation's calibration (M4-08); a redesign of several tickets, not
   this one.
4. Something else.

### The plan (option 1)

1. **Tests** (`sea_surface/overturning/tests.rs`, `test_worlds.rs`):
   - `test_worlds::earth_run_of(cells, seed)`: `earth_run` for another
     seed (`earth_run(cells)` becomes `earth_run_of(cells, 1)`, bit for
     bit);
   - `the_overturning_carries_heat_on_other_worlds` (release builds; in
     debug builds it returns after a note, as the tests of 40,000 cells
     do): the stage's coupled loop on the 10,000-cell Earth-parameter
     worlds of seeds 7, 14 and 18 (the weakest southward transport, the
     strongest northward and the largest single southward value of the
     scan, `f_eq` 0.66, 0.75 and 0.88); each settles; the transport at 10°, 15° and
     20° N and S between 0.8 and 2.9 PW (measured 0.91 to 2.64; the
     observed 1.5–2 PW widened by the scan's spread, the owner's rule of
     M4-43 for bounds: what it measures, with a margin); the large ocean's
     equator between 20 and 31 °C and at least 1 K below its 5–10° N and
     S (measured 25.5–26.4 °C, 1.9–5.8 K); the measured values in its
     comment. About 100 s in release builds.
2. **Documents**: `sea_surface`'s "The Ekman overturning" (the mechanism:
   the deep ocean's return carries the transport; the measured split) and
   "Limitations" (M4-48's numbers on other worlds replaced by the scans,
   the geography, the local returns, the weak trades); `docs/design-ja.md`
   計算の流れ (the sentence on other worlds and M4-50) and 構成要素's row
   海流 only if its transport's account changes; `CHANGELOG.md` (Changed:
   documentation of the overturning's strength on other worlds; no world
   changes).
3. **Follow-up** (draft, listed after M4-54 in `docs/tickets/README.md`):
   M4-55, the tropical ocean heat transport by the Ekman transport: the
   trades as strong as observed (the circulation's calibration on Earth's
   topography), the deep ocean's heat returned where it physically goes,
   `A` and `D` fitted again, measured against the observed transport on
   Earth and the scans of this ticket; depends on M4-08.
4. **Evidence**: the scans in the Result, with the world of seed 1 on the
   default 650,000 cells measured once (the probe's run started in the
   refinement, `logs/s1_650k.log`, about 3 hours); every golden value
   unchanged; the new test in release; `mise run ci`.

### The question to the owner (2026-12-02)

Which option for M4-50: on `main` (after M4-49 and M4-52) the worlds of
other seeds carry 0.9–2.9 PW at 10–20° on 10,000 and 40,000 cells (mean
1.8 PW; the three 160,000-cell worlds 1.3–2.7 PW), their large oceans'
equators at 20–31 °C (M4-48's 13 °C is gone); the spread follows the
equatorial ocean's extent, finer grids carrying 7–18 % more; the
transport is carried by the deep ocean's return of its heat by area, not
by the Ekman transport, which the weak trades keep small.

### The owner's decision (2026-12-02)

**Option 1** ("モデルは変えない", the recommended option), and with it the
plan above: no change to the model (World-breaking: no); the scans and the
mechanism recorded in `sea_surface`'s documentation and the design
document's 計算の流れ; the release test on the 10,000-cell worlds of seeds
7, 14 and 18 (0.8–2.9 PW, the large ocean's equator at 20–31 °C and at
least 1 K colder than its 5–10° N and S); the follow-up M4-55 drafted
after M4-08 (the trades as strong as observed and the return of the deep
ocean's heat).

## Acceptance criteria

(Of option 1, the owner's decision.)

- [x] The scans recorded in the Result: the 10,000-cell worlds of seeds 1
      to 32, the 40,000-cell worlds of seeds 1 to 9, the 160,000-cell
      worlds of seeds 1 to 3 and the 650,000-cell world of seed 1, and
      the 160,000-cell world resampled onto 10,000 and 40,000 cells
      (years, the transport at 10–20° N and S, the
      upwelling within 5°, the deep ocean's gain and its share of the
      transport, the large ocean's equator, the coldest equatorial water),
      with the dependence on the equatorial ocean and the measured limits
      (`κ`, `λ`, `r_E`, the local returns).
- [x] `the_overturning_carries_heat_on_other_worlds` passes in release
      builds: the 10,000-cell worlds of seeds 7, 14 and 18 settle, carry
      0.8–2.9 PW at 10°, 15° and 20° N and S, and their large oceans'
      equators lie at 20–31 °C, at least 1 K colder than their 5–10° N
      and S.
- [x] `sea_surface`'s documentation and the design document's 計算の流れ
      give the scans and the mechanism in place of M4-48's numbers.
- [x] No world changes: every golden value unchanged; the follow-up M4-55
      drafted and listed.
- [x] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim overturning
```

The probe, scans and maps in `out/M4-50/`.

## Result

What was done (option 1, the owner's decision; no change to the model):
- `test_worlds::earth_run_of(cells, seed)` (`earth_run(cells)` is
  `earth_run_of(cells, 1)`, bit for bit) and `earth_coupled` shared with
  the tests; `the_overturning_carries_heat_on_other_worlds` in
  `sea_surface/overturning/tests.rs` (release builds; debug builds return
  after a note): the stage's coupled loop on the 10,000-cell worlds of
  seeds 7, 14 and 18, each settling, carrying 0.8–2.9 PW at 10°, 15° and
  20° N and S, its large ocean's equator at 20–31 °C and at least 1 K
  below its 5–10° N and S, the measured values in its comment.
- Documents: `sea_surface`'s "The Ekman overturning" (the worlds of other
  seeds, pointing to "Limitations") and "Limitations" (the return of the
  upwelled heat: the mechanism, the scans, the geography, the grids, the
  local returns and the limits; M4-48's numbers on other worlds
  replaced); `docs/design-ja.md` 計算の流れ (M4-48's sentence on other
  worlds replaced by the scans and the mechanism); `CHANGELOG.md`
  (Changed; no world changes); the test module's list of criteria.
- M4-55 (draft): the tropical ocean heat transport by the Ekman transport
  (the trades as strong as observed, the deep ocean's heat returned where
  it goes), depending on M4-08 and this ticket, listed after M4-08 in
  `docs/tickets/README.md`; this ticket's row there now depends on M4-49
  and M4-52.

Deviations from the plan:
- The design document's row 海流 of 構成要素 is unchanged: it names the
  phenomenon (the subtropical cells' tropical transport, about 1.5–2 PW),
  whose account in 計算の流れ changed.

Evidence (release, this machine; the probe `out/M4-50/proto/`, its logs
in `logs/`, scans in `scan/`, maps in `out/M4-50/maps/`; the mutant run
in `out/M4-50/mut/`):

1. Criterion 1 (the scans). Above, "The refinement": the 32 worlds of
   10,000 cells, the 9 of 40,000 and the 3 of 160,000, the 160,000-cell
   world resampled onto 10,000 and 40,000 cells, the geography, the
   mechanism, the local returns and the limits `κ`, `λ`, `r_E`
   (`scan/base10k/`, `scan/base40k/`, `scan/base160k/`,
   `scan/from160k_*`, `scan/var/`, `logs/ret_*_s1_10k.log`). The deep
   ocean's gain and its return (added in the review, R2-2): on the
   160,000-cell worlds of seeds 1 to 3 the deep ocean gains 8.29, 7.84 and
   6.10 PW, its return by area carrying 3.81, 2.96 and 2.78 PW across
   10° N (1.41, 1.32 and 1.46 times the transport) and 3.09, 3.56 and
   2.31 PW across 10° S (1.45, 1.47 and 1.55 times); the 160,000-cell
   world of seed 1 resampled onto 10,000 and 40,000 cells gains 7.00 and
   7.75 PW (its return 1.40 times the transport at 10° N), its coldest
   equatorial cell at 16.97 and 15.46 °C. The world
   of seed 1 on the default 650,000 cells (`logs/s1_650k.log`, the probe
   started at the end of the refinement; 9,227 s with other runs on the
   machine): 25 years, relaxed (accelerated) from year 20; 2.19, 2.14,
   2.00 PW northwards at 10°, 15°, 20° N and 2.32, 2.21, 2.08 PW
   southwards (M4-48, before M4-52: 2.78–3.20 PW northwards); `f_eq`
   0.633, 257.7 Sv rising within 5° of the equator (144 Sv rise and 43
   sink within 2°, 37 rise and 92 sink at 2–5°); the deep ocean's gain
   7.72 PW (320 Sv rising at 16.13 °C, sinking at 22.03 °C), its return by
   area carrying 3.10 PW across 10° N and 3.43 PW across 10° S (1.42 and
   1.48 times the transport); the Ekman volume across 10–20° 3.1 to 6.0
   Sv under trades of −1.55 and −1.45 m/s; its large ocean (0–55° E,
   60° wide) at 19.64 °C on the equator (M4-48: 13.25 °C), 3.19 and
   8.12 K below its 5–10° N and S, all its equatorial oceans at 21.10 °C,
   the coldest equatorial cell 12.51 °C; mean 288.13 K, `P₂` −23.92 K, the
   worst band 5.11 K. Its transport per unit `f_eq` (3.4 PW) is at the top
   of the coarser grids' range (1.6 to 3.4) and its equator below the
   test's 20 °C for the 10,000-cell worlds: finer grids upwell more and
   cool the equator, as the 160,000-cell world resampled onto coarser
   grids shows at a fixed geography (the documents say so). The world of
   seed 1 differs by grid (each is made by its own plate tectonics): the
   650,000-cell world carries less northwards than the 160,000-cell one
   (2.00–2.19 against 2.51–2.71 PW) and more southwards (2.08–2.32
   against 1.76–2.13 PW), 2.16 against 2.29 PW in the hemispheres' mean,
   with a narrower equatorial ocean (`f_eq` 0.63 against 0.71) and less
   upwelling (258 against 351 Sv): a different world, so it does not test
   the trend measured at a fixed geography (corrected in the review,
   R2-1). M4-48 measured the same pair with the models before M4-52
   (2.78–3.20 against 3.9–4.3 PW northwards).
   Maps viewed: `s1_40k_vertical_m_yr.png`, `s18_10k_vertical_m_yr.png`
   and `s1_160k_vertical_m_yr.png` (±100 m/yr): a line of upwelling on the
   equator of each ocean, one or two cells wide, flanked by sinking at
   2–5° on either side, stronger and narrower on finer grids (single
   cells up to about 1,700 m/yr on 40,000 cells and 12,000 m/yr on
   160,000), coastal upwelling and sinking by the coasts' orientation,
   weak sinking at 15–30° and rising at 45–60°; `s1_40k_sst.png`, `s18_10k_sst.png`
   and `s1_160k_sst.png` (268–306 K): a cooler equatorial band between
   warm bands at about 5–15° N and S, coldest in the east of each large
   ocean (seed 18: its western third at 31.4 °C, its eastern at
   21.0 °C), the polar seas at freezing.
2. Criterion 2 (the test). `the_overturning_carries_heat_on_other_worlds`
   passes in 104.8 s (release): seed 7 28 years, relaxed from year 27,
   1.79, 1.80, 1.75 PW northwards and 1.18, 1.07, 0.91 PW southwards, the
   large ocean (60–155° E) at 26.37 °C, 4.41 and 1.90 K below its 5–10° N
   and S; seed 14 21 years, 2.62, 2.47, 2.25 and 2.14, 2.00, 1.83 PW,
   25.48 °C, 5.77 and 3.11 K; seed 18 24 years, 2.29, 2.15, 1.91 and 2.64,
   2.43, 2.19 PW, 25.54 °C, 2.97 and 5.61 K (the probe's numbers). Against
   the mutant that returns the deep ocean's heat where the water rises
   (`hooks.py`'s `PROTO_RETURN=rise` on the branch, `out/M4-50/mut/rise.log`)
   it fails on its first world: seed 7 carries −0.08 PW at 10° N, its
   equator at 33.32 °C, warmer than both sides. Since the review (R1-4)
   each world is pinned by its `f_eq` (0.657, 0.746, 0.876, within
   0.005): with `earth_run_of` ignoring its seed (`out/M4-50/mut/seed.sh`,
   `seed.log`) the test fails on seed 7's `f_eq` of 0.510.
3. Criterion 3 (the documents): above, "What was done".
4. Criterion 4 (no world changes). Only tests, test helpers and
   documentation change; every golden value passes unchanged in the
   suites of `mise run ci` (below). M4-55 drafted and listed.
5. Criterion 5. `mise run ci` passes on the branch at 626d5f0 (the code,
   tests and documents before the review; `out/M4-50/ci1.log`, 32 min
   11 s): fmt, clippy `-D warnings`, rustdoc, the browser build's lints,
   2,481 tests summed over debug and release (kuniumi-sim 744 in debug,
   819 s, and 738 in release, 495 s; `main` 2,479: the new test in each
   build), 0 failed, MSRV 1.85.0, cargo-deny (advisories, bans, licences
   and sources ok). After the review's round-1 fixes again at 224b5e9
   (`out/M4-50/ci2.log`, 30 min 49 s): 2,481 tests (kuniumi-sim 744 in
   debug, 773 s, and 738 in release, 460 s), 0 failed, MSRV 1.85.0,
   cargo-deny ok; and after round 2's fixes at cd34833
   (`out/M4-50/ci3.log`, 30 min 17 s): 2,481 tests (kuniumi-sim 744 in
   debug, 754 s, and 738 in release, 459 s), 0 failed, MSRV 1.85.0,
   cargo-deny ok.

Review: round 1 (CHANGES_REQUESTED; the reviewer re-ran `mise run ci` at
1bd1bae, 33 min 8 s, recomputed the scans from the probe's logs with its
own script, rebuilt the probe and re-ran seed 18 on 10,000 cells (the same
hash, byte-identical maps) and ran the new test, 105.3 s;
`out/review/M4-50/`): R1-1 (blocker) the 650,000-cell world missing from
criterion 1 while its run went on: recorded when it finished (224b5e9), in
the Result, `sea_surface`, the design document and `CHANGELOG.md`; R1-2
(minor) "a smaller `r_E`" for the doubled friction: "a larger"; R1-3
(minor) "D. Wyrtki": K. Wyrtki; R1-4 (minor) nothing pinned the test's
worlds: each world's `f_eq` asserted within 0.005, the seed-ignoring
mutant failing on it; R1-5 (minor) the calibration world's equatorial
ocean is tied narrowest with seed 2's and its transport the least only in
the 10–20° N mean: corrected in every document and the test's comment;
R1-6 (minor) the Goal restated after the owner's decision; R1-7 (nit)
seed 18's description and the ratio of the limits (2.1 to 2.5); R1-8 (nit)
a long line, M4-55's "calibration world of 10,000 cells", the changelog's
13 °C: fixed. `mise run ci` passed again at 224b5e9. Round 2 (APPROVE; the
reviewer re-ran `mise run ci` at 0a9fe26, 29 min 44 s, recomputed the
scans and the 650,000-cell numbers, rebuilt the seed mutant and re-ran
the test, 103.2 s): R2-1 (minor) the comparison of the 650,000- and
160,000-cell worlds set two ranges side by side and claimed what was not
measured: both hemispheres, `f_eq` and the upwelling given, a different
world that does not test the trend; R2-2 (minor) the 160,000-cell worlds'
deep gain and its share of the transport, and the resampled worlds'
coldest water: added; R2-3 (nit) a long line in `sea_surface`: rewrapped
(the 650,000-cell world's `f_eq` contrast added there too).

Follow-ups: M4-55 (draft; the tropical ocean heat transport by the Ekman
transport, after M4-08).

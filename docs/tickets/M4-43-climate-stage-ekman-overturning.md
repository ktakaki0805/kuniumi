# M4-43 The Climate stage with the Ekman overturning

- Status: draft
- Milestone: M4
- Depends on: M4-45
- Crates: kuniumi-sim (stages/climate), kuniumi-cli (tests: golden values)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ; 気候モデル / 較正：地球を正解として使う
- Decisions: D-08, D-22

## Goal

The Climate stage runs the sea surface with the Ekman overturning of M4-36,
stabilised by M4-42, M4-44 and M4-45, so that generated worlds have its tropical ocean heat
transport and cold equatorial band, with `A` and `D` fitted again on its
coupled state.

## Scope

The scope of M4-40 before the owner split it (2026-11-29): M4-40 records
the prototype's fit and the bounds planets that did not settle or panicked
with the overturning; M4-42 keeps their solves finite and M4-44 and
M4-45 make them settle; this ticket takes the
overturning into the stage.

In:
- `SeaSurfaceParams::earth()` with `ekman_overturning` on.
- `A` and `D` of the model with currents fitted again on the coupled state
  of the Earth-parameter world (40,000 cells, seed 1) to M4-17's targets
  (M4-40's fit, before M4-42 and M4-44: `A` = 203.0 W/m², `D⊕` = 0.400 W m⁻² K⁻¹,
  288.030 K, `P₂` −27.984 K, the worst band 4.70 K, 1.060 m/yr, 24.9 kg/m²,
  the loop 56 years instead of 19); the precipitation and the gust speed
  checked as in M4-37.
- The bounds tests (every planet settled since M4-45, or listed with its
  warning), the golden values of the sea surface, the moisture, the stage
  and the CLI's world (world-breaking), the timing of the stage at 10,000,
  40,000 and 160,000 cells and the memory of the months' transports at
  650,000 cells (and of the acceleration's history of M4-44, about 0.9 GB
  there, in a relaxed loop), the design document's rows 海流, 海面水温 and 較正, the
  maps in `out/M4-43/`.

Out:
- The warm pool and the east–west structure of the cold tongue (M4-41).

## Implementation notes

To be refined from M4-40's findings and the Results of M4-42, M4-44 and M4-45. The plan sketched
in M4-40's refinement (before the split), as M4-37's: the stage's model,
`earth()`, wherever a test checks Earth's climate, the stage or a planet as
the stage runs it; an explicit model where a test checks another's
machinery.

1. **Parameters** (`sea_surface.rs`): `SeaSurfaceParams::earth()` with
   `ekman_overturning: true`; `single_layer()` stays the single layer of
   tickets M4-05 to M4-34, `γ = ∞` **without** the overturning (its
   machinery tests build the coastal upwelling with `SeaSurfaceModel::new`,
   which refuses the option), documented as such;
   `EARTH_OLR_AT_FREEZING_W_M2` and `EARTH_DIFFUSION_W_M2_K` fitted again
   (M4-40: 203.4 → 203.0 and 0.561 → 0.400; one pair for every sea surface
   with currents, as now).
2. **Tests.** `test_worlds`: `earth_sea_*` and `earth_coupled_*` become the
   overturning's (the M4-36 duplicates `overturning()`,
   `earth_overturning_sea_*` and `earth_overturning_coupled_reference`
   removed), and `coastal()` (`earth()` without the option) with
   `earth_coastal_sea_reference` and `earth_coastal_coupled_reference` for
   the comparisons of M4-36's criteria. The two layers' hand tests that
   build `SeaSurfaceModel::new` take `coastal()`; the fixed-point test
   (M4-17) makes the upwelling again with the overturning
   (`from_stress`'s `upwelling_m3_s`); the Earth tests' bounds (the
   coupled loop within 25 years and the mixed layer's within 40, which
   M4-40's 56 years exceed; `earth_stays_calibrated` with the energy
   balance's winds; the moisture's Earth bounds) measured again and kept
   where they hold; the scenario tests (corners 27 and 70, the hottest
   orbit, corner 96, corner 48 at obliquity 0°) re-measured, each scenario
   checked by its mutant, another planet where it no longer shows;
   debug-build (10,000-cell) bounds measured again, and any that no longer
   holds reported, not loosened silently.
3. **The bounds tests** (`lib.rs`): the lists and their documentation from
   the bounds tests at seed 3 in release and debug builds and a scan at
   seeds 1 to 3.
4. **Golden values** (world-breaking), recorded again after the other
   tests and the maps: the sea surface (10,000 cells), the overturning's
   sea surface (the same model then: merged), the moisture, the coupled
   mixed layer, the relaxed loop and the hottest orbit where they change,
   the stage's 30 fields and the CLI's 30 climate fields; the CLI's
   warnings test's planet (corner 48 at obliquity 90°, seed 7, a water
   world) re-measured.
5. **Documents**: `sea_surface` (the stage's model, "The Ekman
   overturning" measured in the stage, "Calibration", the limitations),
   `coupling` ("Convergence", "Cost"), `climate.rs`, `lib.rs`,
   `docs/design-ja.md` (構成要素 rows 海流 and 海面水温, 計算の流れ, 較正),
   `CHANGELOG.md` (Changed, World-breaking).
6. **Maps and timing**: `out/M4-43/` (40,000 cells, the CLI's world of
   seed 1 against `main`'s: the annual sea-surface temperature and its
   departure from the zonal mean, the vertical velocity, the annual
   temperature and precipitation and their differences); the stage's time
   on 10,000, 40,000 and 160,000 cells against `main` (release, one run at
   a time); the months' transports at 650,000 cells (`12 × 6n` values,
   about 370 MB: their size from the grid's CSR entries and the peak
   resident memory of building the model, a scratch test).

## Acceptance criteria

- [ ] Earth's coupled state with the overturning meets M4-17's targets
      with `A` and `D` fitted again; M4-36's criteria (the cold equatorial
      band, the tropical heat transport) hold in the stage.
- [ ] Every planet of the bounds tests finite and settled or listed with
      its warning.
- [ ] Golden values recorded again; timing recorded; maps viewed.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim climate
cargo test --release -p kuniumi-sim bounds
```

## Result

_(filled in when the ticket is implemented)_

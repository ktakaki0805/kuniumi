# M4-37 The Climate stage on the mixed layer

- Status: draft
- Milestone: M4
- Depends on: M4-35
- Crates: kuniumi-sim (stages/climate; the bounds tests of lib.rs), kuniumi-cli (tests)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ; 気候モデル / 較正：地球を正解として使う
- Decisions: D-08, D-22

## Goal

The Climate stage runs the sea surface with the mixed layer of M4-12 in
the coupled loop of M4-35, so that generated worlds have its sharp
sea-surface fronts, with `A` and `D` (and the gust speed `U_g`) fitted
again on its coupled state.

## Scope

Split from M4-35 while refining it (approved by the owner on 2026-11-28;
M4-35's "Findings" give the prototype's numbers).

In:
- `SeaSurfaceParams::earth()` takes `γ` = 23.4 W m⁻² K⁻¹
  (`AIR_SEA_COUPLING_W_M2_K`); `single_layer()` gives the limit `γ = ∞`;
  `with_mixed_layer` removed (`CHANGELOG.md`, Removed).
- **The frozen ocean's inversion, decided by the owner (option (c))**:
  the winter inversion's shares `g_i` of M4-28 are 1 at the ocean cells in
  the two layers' diffusion (the edge between an ocean cell and dark snow on
  land takes the harmonic mean of 1 and the land's share): over the sea the
  separation of the ice's surface from the transport is the air–sea
  coupling `1/γ`, over land the share of M4-28, each counted once.
  M4-35's prototype, `A` and `D` fitted: the frozen ocean north of 70° N
  swings by 32.91 K, coldest month −31.98 °C, warmest +0.93 °C (the single
  layer 32.76 K, −32.61 °C, +0.16 °C; observed about 33–34 K).
- `A` and `D` of the model with currents fitted again on the coupled state
  of the Earth-parameter world (40,000 cells, seed 1) to M4-17's targets:
  mean surface temperature 288.0 ± 0.3 K, `P₂` −28.0 ± 0.5 K, every 10°
  band within 5 K, precipitation 1.0 ± 0.1 m/yr (M4-35's prototype:
  203.3 W/m² and 0.550 W m⁻² K⁻¹ give 288.010 K and −28.245 K; the final
  fit lands near 203.4 and 0.557).
- **The gust speed, decided by the owner**: `U_g` 2 → 1.5 m/s
  (`MoistureParams::GUST_SPEED_M_S`) if the fitted coupled state's
  precipitation stays above 1.1 m/yr (the prototype: 1.111 m/yr at 2 m/s,
  1.085 at 1.5).
- **Limits accepted by the owner** (until M4-38): M4-28's bound of the
  frozen ocean's warmest month raised from +0.5 °C to +1.5 °C (about
  +0.9 °C with the two layers); the test of the slow sea surfaces
  (`slow_sea_surfaces_reach_a_stable_periodic_state`, M4-33's partial
  years) run on the single layer, the two layers' years recorded (8-hour
  days at 0.1 bar and 60° on 10,000 cells: 91 years from the warm start);
  corner 96's coupled loop at the edge of `MAX_YEARS` (99–100 years at
  seeds 1–3), warned where it misses.
- The tests of the single layer's machinery (partial years, the open
  water's Sherman–Morrison returns, the frozen sub-step, the Jacobi
  comparison, the periodic state's tolerance) on an explicit single layer;
  the Earth tests of the sea surface on the two layers with their bounds.
- The bounds tests (lists of unsettled planets measured again), the golden
  values of the sea surface, the moisture, the stage and the CLI's world
  (world-breaking, `CHANGELOG.md`), the timing of the stage (10,000,
  40,000 and 160,000 cells), the design document's rows 気温 and 海面水温
  and 較正, and the maps of the stage in `out/M4-37/`.

Out:
- An acceleration of the two layers' frozen seas (M4-38).
- The cold tongue (M4-36).

## Implementation notes

To be refined from M4-35's "Findings" and its Result.

## Acceptance criteria

- [ ] Earth's coupled state meets M4-17's targets with the refitted `A`
      and `D` (and `U_g` as decided); M4-12's fronts hold in the stage.
- [ ] The frozen ocean north of 70° N: range within 30–36 K, coldest at
      most −28 °C, warmest at most +1.5 °C (40,000 cells).
- [ ] Every planet of the bounds tests finite and settled (or reported).
- [ ] Golden values recorded again; timing recorded; maps viewed.
- [ ] `mise run ci` passes.

## Verification

Maps of the Climate stage's sea-surface temperature in `out/M4-37/`.

## Result

_(filled in when the ticket is implemented)_

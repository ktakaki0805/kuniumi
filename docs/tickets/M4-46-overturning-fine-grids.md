# M4-46 The Ekman overturning on the hot, fast water worlds: finer grids

- Status: draft
- Milestone: M4
- Depends on: M4-45
- Crates: kuniumi-sim (stages/climate: sea_surface, sea_surface/overturning, coupling)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

The coupled loop with the Ekman overturning settles on the hot, fast water
worlds of the bounds tests on finer grids than the bounds tests' 1,000
cells, as M4-45 made it settle on those.

## Scope

Split from M4-45 by the owner (2026-11-30; M4-45's "The refinement", "On
10,000 cells", gives the prototype's numbers): M4-45 raises the friction of
the overturning's Ekman transport where the grid does not resolve the
equatorial frictional layer (`r = max(r_E, 2Ω sin Δ)`, `Δ = √(4π/n)`), so
that every planet of the bounds tests settles on 1,000 cells; on 10,000
cells (seed 3, the stage's `A` and `D`, M4-45's prototype) 7 of the 11 hot
water worlds settle with it (corners 48, 50, 113–115, 120 and orbit 0;
without it 4: corners 115, 120, 122 and orbit 0). Two regressions: corner
122, which settles without the friction in 23 years (514 s), did not end
with it within the 30 minutes its run was given; and corners 57 and 59 (13,000 km,
8-hour days, a 10-year orbit, 0.1 bar, frozen seas), 0.75 and 0.46 K from
settling without it, become chaotic, their equatorial cells swinging by
about 117 K a year, never relaxed (their residuals never reverse over the
area); relaxed from year 5 whatever, they are left at 1.4 and 4.5 K.
Corner 112 is left at 0.34 K (2.5 K without).

In:
- The hot water worlds of the bounds tests (corners 48, 50, 57, 59,
  112–115, 120, 122 and orbit 0) on 10,000 cells and more, at seeds 1 to
  3, with the stage's `A` and `D` and with the `A` and `D` that M4-49
  fits (M4-40's 203.0 W/m² and 0.400 W m⁻² K⁻¹ in M4-43's
  implementation).
- Corner 49 at seed 4 at the stage on 1,000 cells (7.3 × 10⁻² K after 100
  years with M4-45's friction; it settles without it).

Out:
- The Climate stage with the overturning (M4-49 does not wait for this
  ticket; the planets it leaves are the stage's warnings meanwhile).
  Earth's own loop on finer grids is M4-48's (M4-43's finding: not
  periodic on 160,000 cells); the two may share a cause.

## Implementation notes

To be refined from M4-45's prototype (`out/M4-45/proto/`, its `README.txt`,
`p10k.sh` and the scans `scan/*_10k/`) and its Result. Directions measured
there: a wider friction (`s` = 1.5 and 2 spacings: corners 112, 57 and 59
or 57 and 59 left on 10,000 cells), the relaxation's trigger (corners 57
and 59 never relax), the acceleration.

## Acceptance criteria

- [ ] The hot water worlds of the bounds tests settle on 10,000 cells at
      seeds 1 to 3 with the overturning, every value finite (a scan
      recorded in the Result; a committed test on the worst planets), or
      the owner narrows the criterion with the measurements.
- [ ] The bounds tests on 1,000 cells keep M4-45's result (every planet
      settles at seeds 1 to 3).
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim coupling
```

## Result

_(filled in when the ticket is implemented)_

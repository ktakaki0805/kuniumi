# M4-35 The Climate stage on the mixed layer

- Status: draft
- Milestone: M4
- Depends on: M4-12
- Crates: kuniumi-sim (stages/climate)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ; 気候モデル / 較正：地球を正解として使う
- Decisions: D-08

## Goal

The Climate stage runs the sea surface with the mixed layer of M4-12, so
that generated worlds have its sharp sea-surface fronts, with `A` and `D`
fitted again on its coupled state.

## Scope

In:
- `SeaSurfaceParams::earth()` takes the air–sea coupling of M4-12; the
  coupled loop of M4-17 carries the two-layer state from year to year.
- `A` and `D` of the model with currents fitted again on the coupled state
  of the Earth-parameter world (40,000 cells) to M4-17's targets (mean
  surface temperature 288.0 ± 0.3 K, `P₂` −28.0 ± 0.5 K, every 10° band
  within 5 K; precipitation 1.0 ± 0.1 m/yr).
- The frozen polar ocean's seasonal range: with two layers the ice surface is
  separated from the atmosphere's transport by `1/γ` (a surface inversion of
  its own), so the winter inversion's share `g` of M4-28 may count it twice
  (M4-12's prototype: 37.1 K north of 70° N against 33.5 K with one layer;
  observed about 33–34 K): to be decided with the owner (keep, refit `g`,
  or drop the shares over the ocean's air nodes).
- The bounds tests' planets, the golden values of the stage (world-breaking,
  `CHANGELOG.md`), the timing of the stage, the design document's rows
  気温 and 海面水温 and 較正.
- The partial years of the frozen seas (M4-32 to M4-34), which M4-12 does
  not run with the mixed layer: on Earth's 10,000 cells the frozen seas'
  own years with the other cells held moved the ice edge by a cell a
  partial year and kept the counted years from settling (the surface of a
  sea, coupled to the air only through `γ`, freezes or melts with its own
  ice–albedo feedback). Without them Earth settles in 18 years, but the
  thin, fast planets for which they were made may need them again, or
  another acceleration, in the coupled loop and the bounds tests.

Out:
- The cold tongue and the Ekman overturning (M4-36).

## Implementation notes

To be refined after M4-12, with its measured cost and convergence.

## Acceptance criteria

- [ ] Earth's coupled state meets M4-17's targets with the refitted `A` and
      `D`; M4-12's fronts hold in the coupled state.
- [ ] Every planet of the bounds tests finite and settled (or reported).
- [ ] Golden values recorded again; timing recorded.
- [ ] `mise run ci` passes.

## Verification

Maps of the Climate stage's sea-surface temperature in `out/M4-35/`.

## Result

_(filled in when the ticket is implemented)_

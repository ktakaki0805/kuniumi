# M4-54 The hot 10-bar water worlds on finer grids: fronts and several periodic states

- Status: draft
- Milestone: M4
- Depends on: M4-53
- Crates: kuniumi-sim (stages/climate: sea_surface, coupling, circulation and their tests)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08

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

To be refined: start from M4-46's prototype (`out/M4-46/proto/`, its
`scan.sh`, `PROTO_MODELS`, `PROTO_SPACINGS`, `PROTO_AA_*`, the trace and
`proto_render`'s maps and zonal profiles) and its Result.

## Acceptance criteria

- [ ] The six loops settle on 10,000 cells, and corners 112–114 at seed 1
      on 40,000, every value finite, or the owner accepts the ones that do
      not.
- [ ] Every loop of the bounds planets that settles at seeds 1 to 3 on
      1,000 and 10,000 cells still settles; Earth's calibration kept.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim coupling
```

## Result

_(filled in when the ticket is implemented)_

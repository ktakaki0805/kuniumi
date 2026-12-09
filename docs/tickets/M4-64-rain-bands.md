# M4-64 The equatorial rain band and the rain of the storm tracks

- Status: draft
- Milestone: M4
- Depends on: M4-61
- Crates: kuniumi-sim (stages/climate: moisture, circulation)
- Design: 気候モデル / 構成要素; 気候モデル / 較正：地球を正解として使う
- Decisions: none

## Goal

The zonal profile of the precipitation has Earth's shape: an equatorial
band as wet as observed, north of the equator, and the rain of the
extratropical storm tracks over the oceans.

## Scope

Found by M4-60 (its Result gives the numbers): after the tuning within
published ranges the precipitation's zonal means are within the
thresholds, but the equatorial bands (2.5° S to 2.5° N) are about
1.5–2 mm/day too wet and centred on the equator instead of 5–10° N, and
the storm tracks at 50–60° S and N about 1–2 mm/day too dry; the search
pushed the moisture's divergent fraction and threshold to the ends of
their ranges. The moisture rains where the column exceeds a share of its
saturation, where the surface wind converges and on slopes; it has no rain
from the fronts of the extratropical cyclones, and the thermal equator
that places the rain band follows the zonal-mean temperature.

In:
- The cause of each error on Earth's relief and a documented change (for
  example frontal rain where the westerlies' eddies converge vapour, or
  the rain band's latitude), with its source.
- The scores of `kuniumi calibrate` before and after, every threshold of
  M4-60 still met.

Out:
- The monsoons (M4-65).

## Implementation notes

To be refined.

## Acceptance criteria

- [ ] The largest annual precipitation error and the storm tracks' errors
      reduced, by amounts agreed with the owner, on 40,000 cells; every
      threshold of M4-60 met.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo run --release -p kuniumi-cli -- calibrate --data data/earth --out out/M4-64/40k
```

## Result

_(filled in when the ticket is implemented)_

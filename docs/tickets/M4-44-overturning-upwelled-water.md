# M4-44 The Ekman overturning on the hot, fast water worlds: the upwelled water and the coupling

- Status: draft
- Milestone: M4
- Depends on: M4-42
- Crates: kuniumi-sim (stages/climate: sea_surface, sea_surface/overturning, sea_surface/two_layer, coupling)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

With the Ekman overturning of M4-36 (and the solver fallbacks of M4-42)
the coupled loop of every planet of the bounds tests settles, so that the
Climate stage can take the overturning (M4-43).

## Scope

Split from M4-42 by the owner (2026-11-29; M4-42's "The refinement" gives
the prototype's numbers, its "The owner's decision" the split): M4-42 the
solver fallbacks, this ticket the rest of M4-42's scope before the split.

In:
- **The upwelled water's temperature on planets without frozen seas.** The
  water rises at `θ − κ (θ − T_fz)` (M4-05's law), so strong upwelling
  relaxes a 400 K ocean towards 271 K: M4-40's coldest-water variant
  (`T_fz` where the sea freezes, as on Earth, bit for bit), Zebiak &
  Cane's thermocline (M4-41's `T_sub(h)`) or another law, chosen with the
  owner in the refinement. M4-42 measured the variant with the fallbacks:
  126, 126 and 128 of the 135 planets settle (124, 124, 127 without it),
  corners 120–122 settle, but orbit 0 (an ocean never colder than 750 K)
  then drifts with the variant's reference a year late (2.5 to 85 K).
- **The coupling of strong upwelling.** Whatever the loop needs to settle
  where the overturning upwells hundreds to thousands of sverdrups. M4-42
  found the cause: with the circulation held the sea surface is periodic,
  and without the balance step most hot water worlds settle, but with it
  each year's sea surface reaches the periodic state of that year's
  circulation, which is too sensitive to it for the drive's relaxation
  (`β` down to 0.03, Aitken's dynamic relaxation); turning the step off
  once relaxed slows the planets that need it (corners 17, 19, 49, 51, 80;
  57 and 59 with their frozen seas). Corners 57 and 59 at seed 1 also
  change slowly and monotonically, never relaxed.
- The coupled loops of the bounds planets measured with the stage's `A`
  and `D` and with those of M4-40's fit (203.0 W/m², 0.400 W m⁻² K⁻¹).

Out:
- The Climate stage with the overturning, `A` and `D` fitted again: M4-43.
- The warm pool and the east–west structure of the cold tongue: M4-41.

## Implementation notes

To be refined from M4-42's findings and its prototype
(`out/M4-42/proto/`: the hooks `PROTO_FALLBACK`, `PROTO_DEEP`,
`PROTO_DEEP_CAP`, `PROTO_BETA`, `PROTO_AITKEN`, `PROTO_NOSTEP`,
`PROTO_STEPBETA`, `PROTO_FREEZE`, `PROTO_MEANOP`; the probe test
`proto_loop`, `scan_bounds.sh`, `scan_list.sh`). The stage keeps the
overturning off until M4-43, so its worlds are unchanged unless a fix also
touches the path without the option (to be stated, with its golden values,
if so).

## Acceptance criteria

- [ ] Every planet of the bounds tests (Earth, the 128 corners and the 6
      orbit planets; 1,000 cells, seeds 1 to 3) settles in the coupled loop
      with the overturning, every value finite (a scan recorded in the
      Result; a committed test on the worst planets).
- [ ] Earth's sea surface and coupled loop with the overturning keep M4-36's
      criteria (the tropical heat transport, the cold equatorial band);
      golden values unchanged or recorded again as stated.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim sea_surface
cargo test --release -p kuniumi-sim coupling
```

## Result

_(filled in when the ticket is implemented)_

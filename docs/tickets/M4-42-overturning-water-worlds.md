# M4-42 The Ekman overturning on the hot, fast water worlds

- Status: draft
- Milestone: M4
- Depends on: M4-36
- Crates: kuniumi-sim (stages/climate: sea_surface, sea_surface/overturning, sea_surface/two_layer, coupling; multigrid)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

With the Ekman overturning of M4-36 the coupled loop of every planet of the
bounds tests settles with every value finite, and no unconverged or
ill-posed solve of the sea surface reaches the loop, so that the Climate
stage can take the overturning (M4-43).

## Scope

Split from M4-40 by the owner (2026-11-29; M4-40's "The finding" gives the
prototype's numbers): the overturning is stabilised before the stage takes
it.

In:
- **Unconverged and ill-posed solves.** A sea-surface sub-step whose solve
  does not reach its tolerance is caught and solved by a fallback solver
  (or another remedy found in the refinement), so that no unconverged
  result reaches the months; and a coarse level of the multigrid of a
  sub-step's matrix that loses its positive diagonal does not panic. M4-40:
  corner 120 (1,500 km, 8-hour days, a 10-year orbit, 2,500 W/m², the most
  water, 10 bar) panics at seeds 1 to 3, after 25 BiCGSTAB solves that
  stopped at 20,000 iterations (seed 3) or on a coarse level with a
  negative diagonal (seeds 1 and 2).
- **The upwelled water's temperature on planets without frozen seas.** The
  water rises at `θ − κ (θ − T_fz)` (M4-05's law), so strong upwelling
  relaxes a 400 K ocean towards 271 K: either the coldest water of the
  planet in place of `T_fz` (M4-40's variant, `T_fz` where the sea freezes,
  as on Earth) or Zebiak & Cane's thermocline (M4-41's `T_sub(h)`),
  chosen with the owner in the refinement.
- **The coupling of strong upwelling.** Whatever else the loop needs to
  settle where the overturning upwells hundreds to thousands of sverdrups
  (M4-40: with the variant, corners 48, 50, 113 and 115 still change by
  5.5–20.9 K in their last year; corners 57 and 59, 13,000 km at 0.1 bar,
  whose seas freeze, are left bit for bit as they were by the variant and
  swing by about 3 K, never relaxed, so the hot ocean's `T_sub` does not
  explain them).
- The coupled loops of the bounds planets with the overturning measured
  with the stage's `A` and `D` and with those of M4-40's fit (203.0 W/m²,
  0.400 W m⁻² K⁻¹; a scratch hook).

Out:
- The Climate stage with the overturning, `A` and `D` fitted again: M4-43.
- The warm pool and the east–west structure of the cold tongue: M4-41.

## Implementation notes

To be refined from M4-40's findings and its prototype (`out/M4-40/proto/`:
the hooks `PROTO_TRACE`, `PROTO_SOLVES` and `PROTO_DEEP`, the probe test
`proto_loop`, `scan_bounds.sh`). The stage keeps the overturning off until
M4-43, so its worlds are unchanged unless a fix also touches the path
without the option (to be stated, with its golden values, if so). On
Earth, whose polar seas freeze, the coldest-water variant is `T_fz` bit for
bit.

## Acceptance criteria

- [ ] Every planet of the bounds tests (Earth, the 128 corners and the 6
      orbit planets; 1,000 cells, seeds 1 to 3) settles in the coupled loop
      with the overturning, every value finite (a scan recorded in the
      Result; a committed test on the worst planets).
- [ ] A sea-surface solve that does not converge is never used as it is,
      and a coarse level without a positive diagonal does not panic (tests
      that force each).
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

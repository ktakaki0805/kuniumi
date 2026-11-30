# M4-50 The Ekman overturning's strength on generated worlds

- Status: draft
- Milestone: M4
- Depends on: M4-49
- Crates: kuniumi-sim (stages/climate: sea_surface, sea_surface/overturning, circulation)
- Design: 気候モデル / 構成要素; 気候モデル / 較正：地球を正解として使う
- Decisions: D-08

## Goal

The Ekman overturning's tropical heat transport and cold tongue stay
within the observed range on the Earth-parameter worlds of other seeds and
grids, not only on the calibration world (seed 1, 40,000 cells).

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

To be refined from M4-48's prototype (`out/M4-48/proto/`: `scan.sh`
runs Earth's worlds by seed, `proto_earth` prints each world's heat
transport, equator and upwelling) and M4-49's Result.

## Acceptance criteria

- [ ] To be set in the refinement (for example: the 10,000-cell worlds of
      seeds 1 to 16 within a stated range of the observed transport).
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim overturning
```

## Result

_(filled in when the ticket is implemented)_

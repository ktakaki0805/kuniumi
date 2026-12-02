# M4-53 The thermocline's bounds and the hot water worlds under the easterly

- Status: draft
- Milestone: M4
- Depends on: M4-52
- Crates: kuniumi-sim (stages/climate: sea_surface/thermocline, sea_surface, circulation, coupling and their tests)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

The equatorial thermocline of the Climate stage stays within the ocean and
never warms the water it rises into, and the coupled loops of the bounds
tests' planets settle at seeds 1 to 3 with the equatorial easterly, as they
did before M4-52.

## Scope

Found by M4-52 (its "The refinement", "The thermocline's limitations" and
"The bounds planets"; the owner's decision of 2026-12-02 sends them here):

- The thermocline's depth is unbounded: the linear equatorial balance
  `c² ∂h/∂x = τ/ρ₀` gives −2,199 m to +2,126 m on the bounds planets
  (corner 112 at seed 1; 1,000 cells, the last year's thermocline of each
  loop), and 42 of the 381 planets with an equatorial ocean have it above
  the surface somewhere, where `κ(h)` saturates.
- The upwelled water warms a mixed layer colder than `T_ref,i`: up to 43 %
  of the upwelled volume on the hot water worlds of 10 bar and a 10-year
  orbit (corners 122, 124 and 126, `T_th` 398–410 K above their cooler
  coupled equator), as much warming as cooling on corner 88 at seed 3
  (1.7 × 10¹⁴ W each); 1.2 % of the volume on the calibration world (2.3 TW
  against 2.65 PW of cooling), none on Earth's 10,000 and 1,000 cells.
- Two coupled loops of the bounds tests' planets are not periodic after
  100 years with the easterly: corner 112 at seed 1 (0.561 K in its last
  year, wandering by 0.1–2 K a year, relaxed from year 4) and corner 123 at
  seed 2 (0.083 K); at seed 3 every planet settles. With M4-49's `A` and
  `D` the same scan had six (corners 112 and 114 at seeds 1 and 2, 123 at
  seeds 1 and 3); of those, the easterly alone leaves four, the
  thermocline alone one; an easterly at least one or 1.5 grid spacings wide
  (the three corners' `L` of 2.0° and 6.0° are narrower than the 1,000
  cells' 6.4°) moves which of them settle without settling all (M4-52's
  `out/M4-52/proto/scan/u_*.all`).

In: candidate remedies measured on the bounds planets at seeds 1 to 3 and
on Earth (a depth bounded within the ocean, an upwelled water no warmer
than the mixed layer, an easterly band resolved by the grid), the owner's
choice among them, and the stage with it.

Out:
- The Ekman overturning's strength on other worlds (M4-50); the loops off
  the bounds tests' box (M4-51).

## Implementation notes

To be refined: start from M4-52's prototype (`out/M4-52/proto/`, its hooks
`PROTO_TH`, `PROTO_EAST_SPACINGS` and the scans).

## Acceptance criteria

- [ ] The thermocline's depth and the warming of colder mixed layers on the
      bounds planets measured before and after, within bounds the owner
      decides.
- [ ] Every coupled loop of the bounds tests' planets settles at seeds 1 to
      3, or the owner accepts the ones that do not.
- [ ] Earth's calibration and M4-41's warm pool kept (M4-52's criteria).
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim thermocline
cargo test --release -p kuniumi-sim bounds
```

## Result

_(filled in when the ticket is implemented)_

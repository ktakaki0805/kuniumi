# M4-58 The upwelled water no warmer than the mixed layer

- Status: draft
- Milestone: M4
- Depends on: M4-53, M4-54
- Crates: kuniumi-sim (stages/climate: sea_surface and its submodules overturning, thermocline and two_layer, coupling, and their tests)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

The water that the Ekman overturning brings up never warms a mixed layer
colder than it, as a stably stratified column would not, without slowing
the coupled loops.

## Scope

Found by M4-53 (its "The refinement"; the owner's decision of 2026-12-04
leaves the warming as measured and sends it here):

- The thermocline's water `T_ref,i` warms colder mixed layers: on the
  bounds planets (1,000 cells, seeds 1 to 3) on 104 of the 405, at most
  2.5 × 10¹⁵ W against 3.2 × 10¹⁵ W of cooling (corner 112 at seed 2),
  nearly as much as the cooling on corners 88 and 90 at seed 3; off the
  box (M4-38's 864) more than the cooling on 135, the small seas of the dry
  corners 16–19 and orbit 0 at obliquity 90°, e = 0.6, whose `T_w` of the
  energy balance's state lies far above their coupled equator; Earth on
  40,000 cells 2.3 TW against 2.65 PW.
- The deep water `T_d`, the coldest *annual* mean (M4-44), warms the
  winter mixed layers of slow orbits: 42–43 % of the upwelled volume on
  corners 124 and 126 (10 bar, a 10-year orbit).
- M4-53's prototype bounded the thermocline's excess by the year before's
  monthly mean of the mixed layer (linear within the year): the warming
  fell to 10¹¹ W and Earth's calibration moved by 0.005 K, but the loops
  took 3 to 15 % more years and several did not settle (corner 114 at seed
  3 of the bounds tests, orbit 0 at seed 8 off the box), the lag being a
  variable the loop's acceleration does not take.

In: an exact bound within the sub-step (the upwelled water at
`min(T_ref,i, θ_i)`, a piece of Newton's iteration like the water at `T_fz`
under ice, in every solve of the sea surface: the months, the frozen
sub-steps, the partial years, the warm start and the balance step), or
another remedy without the lag; the deep water's winter warming measured
with it; the owner's choice; Earth's calibration kept.

Out:
- The hot 10-bar water worlds' slow loops (M4-54).

## Implementation notes

To be refined: start from M4-53's probe (`out/M4-53/probe/`, its hooks
`PROTO_TH` and `PROTO_CAP`, `th.py` and the scans).

## Acceptance criteria

- [ ] The warming of colder mixed layers by the thermocline's water and by
      the deep water measured on the bounds planets, off the box and on
      Earth before and after, within bounds the owner decides.
- [ ] The bounds planets' and the 864's coupled loops settle as before, or
      the owner accepts the ones that do not; Earth's calibration and warm
      pool kept.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim thermocline
cargo test --release -p kuniumi-sim bounds
```

## Result

_(filled in when the ticket is implemented)_

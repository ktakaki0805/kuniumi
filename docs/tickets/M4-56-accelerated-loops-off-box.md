# M4-56 The accelerated coupled loops off the box that the plain loop settles

- Status: draft
- Milestone: M4
- Depends on: M4-51
- Crates: kuniumi-sim (stages/climate: coupling, coupling/anderson and their tests)
- Design: 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

The coupled loops off the bounds tests' box that the relaxation and
Anderson's acceleration leave unsettled, though the loop without them, or
relaxed by `β` alone, settles them, settle.

## Scope

Found in M4-51's refinement (its "The refinement"; the probe
`out/M4-51/probe/`, M4-38's 864 planets, 1,000 cells): with M4-51's step
(no land snow feedback) 10 coupled loops of the 864 are not periodic after
100 years:
- corner 48 (1,500 km, 8-hour days, a 90-day year, 2,500 W/m², the most
  water, 0.1 bar) at obliquity 45°, e = 0.3, seeds 4 and 7 (0.337 and
  0.300 K in their last year), newly unsettled by M4-52: at seed 4 the
  loop is relaxed in year 4 after an early growth of its residual (3.08 →
  7.67 K) that the loop without relaxation outgrows (it settles in 22
  years), and accelerated its residual stays at 0.3 to 11 K for 100 years;
  by `β` alone 36 and 38 years, without the equatorial easterly 52 and 58;
- 8 of corner 16's (the dry planet), 7 of which settle by `β` alone (40 to
  63 years) or without relaxation (24 to 68), the eighth (seed 2, 90°,
  e = 0.3) at 9.6 × 10⁻³ and 3.0 × 10⁻³ K in neither.

Measured in M4-51's prototype and rejected (each changes which loops
settle without settling all): giving up the acceleration once the
accelerated loop stalls (`R_y > ½ R_{y−3}`) and relaxing by `β` after it
(35 of the 864 unsettled, among them 16 of corner 48's at 90°, which need
the acceleration since M4-49) or running the plain loop after it (78);
no Ekman overturning on a planet without water (the bounds tests' corners
80 and 82 at seed 1 not periodic). The hot water worlds of the bounds tests
under the easterly (M4-53, M4-54) show the same sensitivity.

In:
- Why the accelerated loop wanders on these planets (its history, its
  restarts, the non-smooth parts of the year's map: the sea ice's partial
  years, the snow's ramp, the circulation's thermal equator), and a remedy
  within the design, measured on the 864 planets and the bounds planets at
  seeds 1 to 3 without losing a loop that settles.

Out:
- The bounds tests' hot water worlds (M4-53, M4-54), Earth's loop (M4-47).

## Implementation notes

To be refined: start from M4-51's probe (`hooks.py`: `MUT_NO_ANDERSON`,
`MUT_NO_RELAX`, `MUT_NO_STALL`, `PROTO_ACC_STALL`, `PROTO_TRACE`).

## Acceptance criteria

- [ ] Of M4-38's 864 planets at most the loops that M4-51 leaves unsettled
      stay unsettled, fewer by a remedy the owner accepts, or the owner
      accepts them as they are.
- [ ] Every planet of the bounds tests settles at seeds 1 to 3 as before.
- [ ] `mise run ci` passes.

## Verification

The probe's scans of the 864 and the bounds planets.

## Result

_(filled in when the ticket is implemented)_

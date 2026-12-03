# M4-57 The energy balance's slow land mode on the dry planet

- Status: draft
- Milestone: M4
- Depends on: M4-56
- Crates: kuniumi-sim (stages/climate: energy_balance and its tests)
- Design: 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

The energy balance of corner 16 at seed 2, obliquity 90°, e = 0.3 (with the
sea surface's `A` and `D`, the coupled loop's), and so its coupled loop,
settle within their 100 years.

## Scope

Found in M4-56's refinement (its "The eighth corner 16 loop is its energy
balance's"; the probe `out/M4-56/probe/`, 1,000 cells): corner 16 of the
bounds tests (1,500 km, the gravity of the smallest bulk density, 8-hour
days, a 90-day year, 2,500 W/m², no water, 0.1 bar) at obliquity 90°,
e = 0.3, seed 2 is the one loop of M4-38's 864 planets left unsettled
after M4-56 (5.5 × 10⁻² K after 100 years, with M4-56's released
damping). Its energy balance with the sea
surface's `A` and `D` alone is not periodic after 100 years either
(3.98 × 10⁻³ K, one of M4-51's two), its year's change falling by a factor
of about 0.97 a year at cell 458, a highland of 5,652 m at 6.7° N, the
same cell as the coupled loop's without relaxation (3.0 × 10⁻³ K). The
ratio lies above the extrapolation's `EXTRAPOLATION_RATIO` (0.9), which
the energy balance's extrapolation of the year's change never takes.
Accelerated with the land's state and without the step's damping (one of
M4-56's mutants) the coupled loop settles in 67 years.

In:
- Why the land of that highland converges so slowly (its seasonal cycle
  through the snow's ramp, its air column's memory, the step's shift on
  land without the snow feedback since M4-51), and a remedy within the
  design, measured on the 864 planets and the bounds planets at seeds 1 to
  3 without losing a loop or an energy balance that settles.

Out:
- The other loops (M4-53, M4-54).

## Implementation notes

To be refined: start from M4-56's probe (`runm.sh`, `PROTO_EBTRACE`).

## Acceptance criteria

- [ ] The energy balance of corner 16 at seed 2, 90°, e = 0.3 with the sea
      surface's `A` and `D`, and its coupled loop, settle within 100 years;
      every energy balance and loop of the 864 and of the bounds planets
      that settles on `main` still settles.
- [ ] `mise run ci` passes.

## Verification

The probe's scans of the 864 and the bounds planets.

## Result

_(filled in when the ticket is implemented)_

# M4-39 Partial years that do not settle

- Status: draft
- Milestone: M4
- Depends on: M4-38
- Crates: kuniumi-sim (stages/climate: energy_balance (the partial years' driver), sea_surface, coupling)
- Design: 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

The partial years of the frozen seas (M4-32 to M4-34, the two layers' since
M4-38) never keep a coupled loop from settling that settles without them.

## Scope

Found in M4-38 (its Result; the owner accepted the limit there):
- A scratch scan of 864 planets off the bounds tests' box (corners 16, 17,
  19, 48, 49, 51, 64 and 96 and orbit 0 at obliquities of 0, 45, 60 and
  90° and eccentricities of 0.0167, 0.3 and 0.6, seeds 1 to 8, 1,000
  cells): with the two layers' partial years 17 coupled loops no longer
  settle within 100 years, all of them corner 48 (1,500 km, 8-hour days, a
  90-day year, 2,500 W/m², the most water, 0.1 bar) at obliquity 0° (2, 8
  and 7 of 8 seeds at e = 0.0167, 0.3 and 0.6), whose loops settled without
  them (relaxed, in 37 to 69 years), with last changes of 0.08 to 68 K.
- Each counted year runs all ten partial years, whose changes stay at
  several kelvins (they do not fall), and the frozen seas jump between 39
  and 86 cells from one counted year to the next: the seas flip between ice
  and open water under the held boundary. The single layer's partial years
  fail on the same planet (18 of the 24), so the weakness is the method's.
- At most one partial year a counted year settles corner 48 at seeds 1 and
  7 (49 and 40 years); at most two leaves 9 of the 24 unsettled. A cap
  alone is not the answer.

In:
- A safeguard of the partial years for both layers (for example: partial
  years whose changes do not fall are not taken, or the run stops taking
  them once they have not settled in a counted year), measured on corner 48
  at obliquity 0°, the thin, fast planets of M4-32 and M4-38 (their years
  must stay within the bounds of `slow_sea_surfaces_reach_a_stable_periodic_
  state`), Earth and the bounds tests; a test on corner 48.

Out:
- Planets whose loops did not settle before the partial years either (51
  of the 864: corner 48 at obliquity 90°, the CLI's warnings planet, and
  others).

## Implementation notes

To be refined: prototype first, the scan of M4-38 (`out/M4-38/probe/`
holds its tools) as the measure.

## Acceptance criteria

- [ ] Corner 48 at obliquity 0° settles at every seed and eccentricity of
      M4-38's scan where it settled without the partial years.
- [ ] The years of the thin, fast planets and of Earth within those of
      M4-38 (60° on 10,000 cells: 19 years; Earth's coupled loop on 40,000
      cells: 19).
- [ ] `mise run ci` passes.

## Verification

The scan of M4-38; the bounds tests.

## Result

_(filled in when the ticket is implemented)_

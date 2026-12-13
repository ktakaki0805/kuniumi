# M4-71 The perennial sea ice on Earth's relief

- Status: draft
- Milestone: M4
- Depends on: M4-70
- Crates: kuniumi-sim (stages/climate: sea_surface), kuniumi-cli (calibrate), `tools/`
- Design: 気候モデル / 構成要素; 気候モデル / 較正：地球を正解として使う
- Decisions: none

## Goal

The central Arctic Ocean keeps ice through the summer on Earth's relief,
as observed, so that its summer absorbs the sunlight of ice, not of open
water: the sea ice with a thickness of M4-70 on in the Climate stage's
coupled state.

## Scope

Chosen with the owner in M4-70's refinement (option 1 and its split,
2026-12-13): M4-70 built the thermodynamic sea ice of Wagner & Eisenman
(2015) in the sea surface's two layers, off in the Climate stage, and
measured it on Earth's relief (its Result); this ticket turns it on.

In:
- `SeaSurfaceParams::earth()` with `k_i` = 2 W m⁻¹ K⁻¹ (WE15's value for
  pure ice, not tuned; `ρ_i L_f` as M4-70; no constant ocean heat flux).
- `A`, `D⊕`, `γ` and `g` tuned again within their approved ranges where
  the target needs it.
- The scores and the budget of `kuniumi calibrate` before and after;
  the bounds tests' planets (they settle as now, or the owner is asked).
- A test of each run's ice criterion where it binds (Implementation
  notes; M4-70's review).
- World-breaking: the golden values and generated-world tests that move,
  the design's 気温 row and 較正 section, `CHANGELOG.md`.

Out:
- The northern winter (M4-63), though the conduction moves it (recorded).

## Implementation notes

To be refined from M4-70's Result.

- The bounds tests: in M4-70's round-1 review a scratch probe ran their
  frozen corner 96 (the 1,000 cells of `bounds_loop`, seed 3) with
  `k_i` = 2 W m⁻¹ K⁻¹. It settled in 71 years, relaxed from year 8,
  against 16 years without the thickness (`MAX_YEARS` = 100;
  `out/M4-70/review1/probe.log`, not kept in the repository). A starting
  point for this ticket's check of the bounds planets: the frozen
  planets may need many more years with the ice's thickness.
- A test that a run settles only when its ice does (M4-70's round-2
  review, R2-1): `periodic_run` and the coupled loop call
  `energy_balance::ice_change_k`, which M4-70 tests alone, but no test
  fails if either call is removed. In the review's mutants the 2,000-cell
  periodic test reported 3.43 × 10⁻⁵ K instead of 9.50 × 10⁻⁵ K and still
  passed, and in `the_coupled_loop_settles_with_thick_ice` the ice
  criterion never binds. With the thickness on, add a test of each run
  in which the criterion binds (a run does not settle while its ice nodes
  still move by more than the tolerance).

## Acceptance criteria

- [ ] On 40,000 cells (seed 1, `kuniumi calibrate` without overrides),
      model − reanalysis: July's absorbed sunlight of each 5° band from
      72.5° N to 87.5° N within ±30 W/m² (+29.0, +52.4, +81.9 and +83.2
      on M4-69), and September's temperature of the same bands within
      ±5 K (+2.0, +4.3, +8.9 and +10.6); M4-69's Antarctic target kept
      (the four bands poleward of 70° S within ±8 W/m² of the
      reanalysis's emission in the annual mean and ±10 in July, within
      ±10 W/m² of its transport in the annual mean; the five bands from
      67.5° S within ±6 K in the annual mean and in July); every threshold
      of M4-60.
- [ ] Recorded, not targets: the ice's thickness at the pole in March and
      September (WE15's model 3.1–3.4 m), October to March by band, the
      Southern Ocean's sea ice zone.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo run --release -p kuniumi-cli -- calibrate --data data/earth --out out/M4-71/40k
```

## Result

_(filled in when the ticket is implemented)_

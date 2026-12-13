# M4-72 The perennial sea ice on Earth's relief

- Status: draft
- Milestone: M4
- Depends on: M4-71
- Crates: kuniumi-sim (stages/climate: sea_surface), kuniumi-cli (calibrate), `tools/`
- Design: 気候モデル / 構成要素; 気候モデル / 較正：地球を正解として使う
- Decisions: none

## Goal

The central Arctic Ocean keeps ice through the summer on Earth's relief,
as observed, so that its summer absorbs the sunlight of ice, not of open
water: the sea ice with a thickness of M4-70, bounded by M4-71, on in the
Climate stage's coupled state.

## Scope

Split from M4-71 by the owner (2026-12-13, M4-71's "The owner's first
choice", option 1): M4-71's refinement found that the thickness switched
on leaves 94 of the bounds planets' 405 coupled loops unsettled (a sea
under perennial ice has no periodic thickness), so M4-71 bounds the ice
first, and this ticket, M4-71's original scope, turns it on.

In:
- `SeaSurfaceParams::earth()` with `k_i` = 2 W m⁻¹ K⁻¹ (WE15's value for
  pure ice, not tuned; `ρ_i L_f` as M4-70) and M4-71's bound.
- The tuning that the target needs. M4-71's exploration measured that
  `A`, `D⊕`, `γ` and `g` within their approved ranges do not reach
  September at 82.5° and 87.5° N (only `D⊕` moves the pole, and the 0.42
  that reaches it misses two of M4-60's thresholds and the Antarctic
  target): the refinement asks the owner whether to tune `α_ice` too
  (within its approved 0.50–0.65; 0.60 kept the pole's ice through the
  summer but cooled the planet by 1.7 K) or to relax the target (the
  owner's choice in M4-71).
- The scores and the budget of `kuniumi calibrate` before and after;
  the bounds tests' planets (they settle, with M4-71's bound, or the
  owner is asked).
- World-breaking: the golden values and generated-world tests that move,
  the design's 気温 row and 較正 section, `CHANGELOG.md`.

Out:
- The northern winter (M4-63), though the conduction moves it (recorded).

## Implementation notes

To be refined from M4-71's Result.

- The starting point: M4-71's "Exploration" (`out/M4-71/x/`, the table of
  `kuniumi calibrate` runs with `k_i` = 2 W m⁻¹ K⁻¹ and one or two of `A`,
  `D⊕`, `γ`, `g` and `α_ice` moved; `out/M4-71/target.py` computes the
  target from a run's report and M4-70's scratch dumps). With the
  defaults July's absorption is within the target and September at 82.5°
  and 87.5° N is +6.7 and +8.1 K, the ice thinning to partial cover in
  August. Two settings left Earth's own coupled loop unsettled after 100
  years (`D⊕` 0.38; `D⊕` 0.43 with `A` 208.1; `α_ice` 0.60 with `A` 209
  and 208).
- The bounds tests' running time: with the thickness on the coupled loops
  take more years (M4-71's measurement with its bound); the debug and
  release bounds tests' times to be measured and reported.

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
      of M4-60. (Or the owner's relaxed target; refinement.)
- [ ] Recorded, not targets: the ice's thickness at the pole in March and
      September (WE15's model 3.1–3.4 m), October to March by band, the
      Southern Ocean's sea ice zone.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo run --release -p kuniumi-cli -- calibrate --data data/earth --out out/M4-72/40k
```

## Result

_(filled in when the ticket is implemented)_

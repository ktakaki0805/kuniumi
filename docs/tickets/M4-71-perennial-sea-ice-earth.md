# M4-71 The sea ice's thickness reaches a periodic state

- Status: done
- Milestone: M4
- Depends on: M4-70
- Crates: kuniumi-sim (stages/climate: sea_surface and its two layers, coupling, energy_balance's periodic run)
- Design: 気候モデル / 構成要素
- Decisions: none

## Goal

With the sea ice's thickness of M4-70 switched on, every planet of the
bounds tests reaches its periodic state as it does without: a bound on the
ice of the two layers under which no sea's ice grows without end, still
off in the Climate stage until M4-72 turns it on.

## Scope

The draft turned the thickness on with a target on Earth's relief
("The perennial sea ice on Earth's relief"). Its refinement found that
the thickness switched on leaves 94 of the bounds planets' 405 coupled
loops unsettled and that `A`, `D⊕`, `γ` and `g` do not reach the target
("Exploration"); the owner chose to split (below, "The owner's first
choice"): this ticket bounds the ice, M4-72 (draft) turns it on with the
target.

In:
- A bound on the ice of the two layers with which every coupled loop of
  the bounds planets that settles without the thickness settles with
  `k_i` = 2 W m⁻¹ K⁻¹. Its kind and values are not in the design: the
  refinement measures candidates ("The bound") and asks the owner before
  implementing one.
- Its tests, among them a test of each run's ice criterion where it binds
  (M4-70's review, R2-1; Implementation notes).
- Measured with `k_i` = 2 W m⁻¹ K⁻¹: the scan of the bounds planets at
  seeds 1 to 3 (settled loops, years, every value finite) and Earth's
  relief (`kuniumi calibrate --set sea_surface.sea_ice_conductivity_w_m_k=2`,
  against M4-70's measurement).
- Off in the Climate stage (`k_i` = 0 in `SeaSurfaceParams::earth()`):
  every golden value unchanged, not world-breaking.
- The sea surface's documentation ("The ice's thickness"), the design's
  気温 row, `CHANGELOG.md`; M4-72 (draft) in `docs/tickets/README.md`.

Out:
- Turning the thickness on, the tuning and the target on Earth's relief
  (M4-72).
- The northern winter (M4-63).

## Exploration (refinement, before the owner's answer)

The refinement measured, before planning, the two things the draft left
open: whether the bounds tests' planets settle with the thickness on, and
whether `A`, `D⊕`, `γ` and `g` within their approved ranges reach the
target. Neither holds (below), so the plan needs the owner's choice ("The
owner's choice"). Nothing here changes a world; every patch was reverted.

Tools, all under `out/M4-71/` (not in the repository): the scratch scan
`m4_71_scan.rs` (M4-69's, with overrides of `k_i`, `A`, `D⊕`, `γ` and `g`
by environment variables: the stage's models, `climate_with`, on the
worlds of the Crust stage); `probe_patch.py` (each year's change of the
monthly means and of the ice nodes, the largest ice node); `proto_patch.py`
(two prototype bounds of the ice, below); M4-70's dump patch
(`out/M4-70/explore2.patch`) for `kuniumi calibrate`; `run.sh`, `runp.sh`,
`batch1.sh`, `batch2.sh`; `target.py` (the target from a run's report and
dumps: M4-60's ratios and objective, July's absorbed sunlight and
September's temperature of the Arctic bands, October to March, M4-69's
Antarctic target, the ice by band at the ends of March, August and
September). It reproduces M4-70's Evidence 3 from M4-70's own run and
dumps (`x/m470`).

### The bounds planets with the thickness on

The scan of the 135 planets (Earth, the 128 corners, the 6 orbits) at
seeds 1 to 3 on 1,000 cells, `k_i` = 2 W m⁻¹ K⁻¹, nothing else changed
(`scan/bounds-ki2.tsv`, against `scan/bounds-ki0.tsv`, `main`'s, whose
coupled loops sum to the years of M4-69's scan):

- **94 of the 405 coupled loops are not periodic after 100 years** (none
  without), 27 of them at seed 3, the bounds tests' seed: corners 2, 10,
  14, 34, 41, 43, 44, 66–71, 73, 76–78, 96, 99, 100, 104, 106, 108–110 and
  113 and orbit 2. Every value is finite and every energy balance and
  moisture settles. Earth's loop settles in 15, 15 and 14 years (13, 14
  and 14 without).
- **The cause: a sea under perennial ice has no periodic thickness.** On
  the cold corners (400 W/m²) and on orbit 2 (obliquity 180°, no seasons)
  no summer melts the ice and, without a basal heat flux (M4-70's choice:
  the model's currents and deep water bring the ocean's heat, and under a
  frozen cap they bring none), the conduction thickens it every winter,
  by Stefan's law without end. The monthly means settle (10⁻⁵ K a year)
  while the ice nodes do not, and the loop's extrapolation and
  acceleration throw them further: on corner 0 at seed 1 every one of its
  56 seas grows, the thickest to 1,592 K (about 1.6 km of ice beyond the
  ramp's) by year 95; on corner 12 at seed 2 to 3.3 × 10⁵ K by year 100,
  a change of 7.5 × 10⁴ K in its last year (`scan/probe-c*.err`).
- **The loops that settle take 3.7 times as many years**: 38 on average
  against 10 (the coupled loops at seeds 1 to 3 sum to 7,163, 7,132 and
  6,918 years against 1,417, 1,353 and 1,342), and the planets at seed 3
  take 1,172 s against 149 s (the runs' own times, beside other jobs on
  the machine; the bounds tests' time), the slowest settled loops 95–100
  years.

Two prototype bounds of the ice (`proto_patch.py`, the scan's binary
`m4_71_proto-bin`; both in the whole sub-step and the frozen one):

| Bound | Unsettled (seeds 1–3) | At seed 3 | Years summed | Seed 3's time |
| --- | --- | --- | --- | --- |
| none (`k_i` = 0, `main`) | 0 | 0 | 1,417 / 1,353 / 1,342 | 149 s |
| none (`k_i` = 2) | 94 | 27 | 7,163 / 7,132 / 6,918 | 1,172 s |
| `F_b` = 2 W/m² | 22 | 8 | 3,980 / 4,050 / 4,018 | 514 s |
| `F_b` = 4 W/m² | 13 | 6 | 3,239 / 3,420 / 3,572 | 554 s |
| cap at 10 m | 11 | 3 | 2,062 / 2,193 / 1,961 | 380 s |
| cap at 5 m | 19 | 6 | 2,326 / 2,186 / 2,151 | 400 s |

- `F_b`: WE15's constant basal heat flux (their Table 1, 4 W/m²; 2 W/m² of
  Maykut & Untersteiner 1971), here melting any ice under full cover from
  below, outside the rows (so the budget no longer closes: a prototype).
  It gives a perennial sea an equilibrium thickness `k_i ΔT / F_b`, but
  one it approaches over decades; Earth's 1,000-cell loop does not settle
  at seeds 2 and 3 with 4 W/m² (0.046 and 0.042 K in its 100th year),
  and corners 16, 17, 49 and 51 and orbits 2 and 4 stay unsettled.
- Cap: no conduction through ice beyond a thickness (`κ` = 0 from that ice
  node at the sub-step's start; 10 m is `x` = 8.75 K, 5 m `x` = 3.76 K), so
  that the ice stops growing there and insulates as the sea ice of tickets
  M4-11 and M4-28 does. The ice no longer grows without end, but some
  loops keep a cycle of their monthly means instead: with 10 m orbit 2
  (all three seeds; 0.029 K a year from year 11 to 100, its ice at the cap),
  orbit 4 at seed 1 (alternating years of 0.087 and 0.0004 K), orbit 5 at
  seed 2 and corners 16, 57, 59 and 113 (`scan/probe-cap10-s1.err`); with
  5 m more of them, Earth at seed 1 among them.
- Corner 113 at seeds 2 and 3 (a hot water world of 13,000 km, 10 bar,
  8-hour days and a 90-day year, chaotic on 1,000 cells; M4-53, M4-67) is
  unsettled with every `k_i` = 2 variant by the same 0.0133 and 0.0014 K:
  the ice nodes change its loop's arithmetic, not its climate.

Neither bound alone restores the bounds tests, both cost 1.5–2.8 times the
years, and neither is in the design or in M4-70's choice (no `F_b`; no
cap).

### Earth's relief: `A`, `D⊕`, `γ` and `g`

`kuniumi calibrate` on 40,000 cells (seed 1) with `k_i` = 2 W m⁻¹ K⁻¹,
one parameter moved at a time from the defaults, then combinations
(`x/<run>`; M4-70's run `x/m470` is the starting point), model −
reanalysis:

| Run | Coupled years | Scores (K): annual / Jan / Jul / land, global | Objective | July ASR 72.5–87.5° N (W/m²) | Sep T 72.5–87.5° N (K) | Antarctic target |
| --- | --- | --- | --- | --- | --- | --- |
| `m470` (defaults) | 28 | 1.697 / 2.024 / 2.284 / 3.155, −0.390 | 5.25 | +17.5 +19.7 +22.3 +6.3 | +0.6 +2.6 +6.7 +8.1 | met |
| `A` 207 | 22 | 1.998 / 1.746 / 2.805 / 2.425, +1.060 | 9.67 | +26.8 +38.8 +42.1 +21.5 | +1.5 +3.4 +7.7 +9.1 | missed |
| `A` 208 | 23 | 1.693 / 1.721 / 2.413 / 2.693, +0.352 | 4.99 | +23.2 +29.3 +31.4 +12.7 | +1.0 +3.0 +7.2 +8.7 | met |
| `A` 210 | 27 | 2.057 / 2.564 / 2.494 / 3.763, −1.166 | 11.15 | +10.1 +10.6 +15.3 +3.2 | +0.1 +2.1 +5.9 +6.7 | missed |
| `D⊕` 0.38 | 100, not periodic | 3.002 / 3.975 / 3.100 / 4.551, −1.125 | 13.77 | −9.5 −9.5 +5.7 +1.9 | −1.4 −0.4 +1.6 +1.3 | missed |
| `D⊕` 0.42 | 28 | 2.306 / 3.075 / 2.563 / 3.792, −0.807 | 8.99 | +2.0 +0.3 +9.4 +2.0 | −0.4 +1.3 +4.0 +3.6 | missed |
| `D⊕` 0.55 | 37 | 1.754 / 1.189 / 2.693 / 3.126, +0.082 | 4.30 | +28.3 +45.8 +54.6 +35.1 | +1.7 +3.8 +8.1 +9.5 | missed |
| `γ` 15 | 34 | 1.874 / 2.609 / 2.021 / 3.370, −0.455 | 5.75 | +6.4 +9.3 +20.5 +5.5 | +0.7 +2.7 +6.8 +8.0 | met |
| `γ` 20 | 24 | 1.762 / 2.271 / 2.112 / 3.247, −0.404 | 5.30 | +14.1 +16.2 +22.4 +6.9 | +0.6 +2.6 +6.8 +8.2 | met |
| `γ` 35 | 26 | 1.677 / 1.908 / 2.430 / 3.112, −0.400 | 5.40 | +18.0 +20.3 +20.7 +5.2 | +0.5 +2.5 +6.5 +7.9 | missed |
| `g` 0.3 | 24 | 1.863 / 2.872 / 2.403 / 3.210, −0.283 | 5.71 | +16.2 +16.3 +19.2 +4.6 | +0.6 +2.5 +6.6 +7.9 | missed |
| `g` 0.5 | 24 | 1.750 / 2.376 / 2.292 / 3.150, −0.350 | 5.38 | +16.8 +18.0 +20.7 +5.4 | +0.6 +2.5 +6.6 +8.0 | missed |
| `g` 1.0 | 33 | 1.661 / 1.659 / 2.306 / 3.196, −0.426 | 5.19 | +18.6 +22.2 +24.8 +8.1 | +0.6 +2.6 +6.8 +8.3 | missed |
| `D⊕` 0.42, `g` 1.0, `A` 207.9 | 26 | 1.929 / 2.219 / 2.380 / 3.060, −0.008 | 5.27 | +11.5 +11.1 +14.8 +2.9 | +0.2 +2.1 +5.7 +6.5 | missed |
| `D⊕` 0.43, `A` 208.1 | 100, not periodic | 1.935 / 2.488 / 2.352 / 3.078, −0.042 | 5.38 | +11.8 +10.9 +14.7 +2.9 | +0.2 +2.1 +5.8 +6.6 | missed |

- July's absorption is within ±30 W/m² untuned. September at 82.5 and
  87.5° N is the miss, +6.7 and +8.1 K, because the ice thins to partial
  cover in August (cover 0.14 and 0.30 at the end of August, 0.17 and
  0.37 m of ice) and the ramp's latent heat must freeze again before the
  surface can cool.
- `γ` and `g` move September by at most 0.3 K; `A` by 0.5–1.4 K per
  W/m² at 82.5–87.5° N while it moves the global mean by 0.72 K per W/m²
  (whose threshold is ±0.5 K, now −0.39 K).
- Only `D⊕` moves the pole: 0.42 brings September within the target
  (+4.0 and +3.6 K) but cools the planet by 0.42 K (global −0.81 K,
  January's RMS 3.08 K: two of M4-60's thresholds missed) and the
  Antarctic (July −10.3 K at 87.5° S, emission −8.4 W/m² annual and −10.7
  in July: missed); warming it back with `A` (and `g` 1.0 for the
  Antarctic's winter) warms the pole back to +5.7 and +6.5 K, with
  July at 87.5° S still −6.1 K and the land's precipitation at a ratio of
  1.002 of its threshold. 0.38 and 0.43 with `A` 208.1 leave Earth's own coupled loop
  unsettled after 100 years.
- Outside the four approved parameters, for the record: `α_ice` 0.60
  (within its approved 0.50–0.65; M4-60) keeps the pole's ice through the
  summer (September −1.8 to +1.1 K, 3.5 m at the pole at the end of
  September) but cools the planet by 1.7 K (global −2.08 K) and leaves the
  coupled loop unsettled after 100 years, with `A` 208.0 too (global
  −1.09 K; `x/ai060`, `x/ai060_a2080`). `F_b` makes the Arctic worse:
  with 2 and 4 W/m² September is +7.0 / +8.5 and +7.3 / +8.8 K at 82.5 /
  87.5° N, July's absorption up to +36.8 W/m² (`x/fb2`, `x/fb4`).

So the target is not reached within the approved ranges of `A`, `D⊕`, `γ`
and `g` in these runs, and the colder poles it needs make Earth's own
coupled loop slower to settle, the same thickening ice as on the bounds
planets.

## The owner's first choice

Turning the thickness on as the draft scoped it breaks the bounds tests
(27 unsettled loops at seed 3) and does not reach the target with the
approved parameters. The owner chose option 1 (2026-12-13: "分割して上限を
先に"): this ticket bounds the ice, the bound's kind and values come back
to the owner with the measurements, the R2-1 test is here, and M4-72
(draft) turns the thickness on and asks whether to tune `α_ice` or to
relax the target. The options were:

1. **Recommended: split.** M4-71 narrowed to the ice's thickness reaching
   a periodic state: a bound on the ice of the two layers with which every
   planet of the bounds tests settles with `k_i` = 2 W m⁻¹ K⁻¹ (as many
   as without, in at most about twice the years), still off in the
   Climate stage (not world-breaking), with its tests (among them the
   test of each run's ice criterion where it binds, M4-70's R2-1), and
   measured on Earth's relief. The kind of bound (`F_b`, a cap on the
   conduction, a tolerance of the ice nodes' own, or a combination) and
   its values are not in the design, so the refinement measures the
   candidates and asks again before implementing one. Turning the
   thickness on with the target becomes a new draft, M4-72 (depends on
   M4-71), whose refinement asks how to reach September at the pole
   (`α_ice` among the tuned parameters with `A`, or a relaxed target).
2. **Stop.** The thickness stays off; M4-71 `blocked` with this
   exploration; the Arctic's summer stays the energy balance's
   documented limitation ("Sea ice").
3. **Turn it on now** with the unsettled loops accepted (their ice grows
   without end; 27 corners of the bounds tests' lists at seed 3) and `D⊕`
   tuned against M4-60's thresholds and the Antarctic target. Not
   recommended.

## The bound (measured; the owner's second choice)

Candidates measured after the owner's first choice, by the scan of the
bounds planets at seeds 1 to 3 with `k_i` = 2 W m⁻¹ K⁻¹ (scratch patches
`proto_patch.py`, `proto_patch2.py`, `proto_patch3.py` with
`probe_patch.py`; binaries `m4_71_proto2-bin`, `m4_71_proto3-bin`; the
scans one at a time, 16 threads).

**A defect of M4-70 found on the way: the ice nodes in the coupled loop's
acceleration.** Anderson's step is refused unless every proposed value
lies above half the smallest value of the iterate and its image and below
`ANDERSON_UPPER_FACTOR` times the largest (`anderson::in_range`, ticket
M4-45), a guard made for temperatures. The ice nodes (0 where there is no
ice beyond the ramp's, up to thousands of kelvin on the frozen planets)
lower that bound to 0 and raise the upper one, so the guard accepts steps
it refused before: corner 113, a hot water world without any ice
(347–410 K), takes another path from its 8th year and does not settle at
seeds 2 and 3, and the frozen planets' ice is thrown to 10⁵ K. With the
ice nodes left out of the acceleration (they keep the year's own end, as a
land cell's start does) corner 113 settles as without the thickness, in
the same years with the same last change at every seed. Left out alone it does not
bound the ice (198 loops unsettled: the acceleration had been carrying
some frozen seas to the thick ice faster).

**A cap on the ice's thickness `h_max`.** No conduction through ice at
`h_max`: thick ice stops thickening and insulates the sea below it as the
fixed latent heat of tickets M4-11 and M4-28 does (`κ = k_i/h_max` is
0.4 W m⁻² K⁻¹ at 5 m, 1.4 % of the surface's `B + γ` = 29.5 W m⁻² K⁻¹).
Two forms:

- *Sharp*: `κ` = 0 from an ice node at the cap at the sub-step's start.
  Ice at the cap alternates between conducting and not from one sub-step
  to the next, a cycle of the monthly means of 0.02–1 K (orbit 2 at all
  seeds, its ice at 8.75 K, the cap; corners 16, 57 and 59; orbit 5).
  Clamping the ice nodes to the cap when the state is made consistent
  makes it worse (143 and 186 loops unsettled at 10 and 5 m).
- *Continuous*: below the cap the conduction is at most what freezes the
  ice up to the cap within the sub-step at the start's surface
  temperature, `κ' = min(k_i/h, C_ml (x_max − x) / (Δt (T_fz − T_o)))`,
  0 at the cap, so that the conduction falls to 0 continuously as the
  ice reaches it.

| Bound (with the ice nodes out of the acceleration but the first two) | Unsettled (seeds 1–3) | At seed 3 | Years summed | Seed 3's time |
| --- | --- | --- | --- | --- |
| none, `k_i` = 0 (`main`) | 0 | 0 | 1,417 / 1,353 / 1,342 | 149 s |
| none, `k_i` = 2 | 94 | 27 | 7,163 / 7,132 / 6,918 | 1,172 s |
| ice nodes out of the acceleration alone | 198 | 66 | 7,678 / 7,632 / 7,512 | 876 s |
| sharp cap, 10 m | 10 | 3 | 1,696 / 1,881 / 1,627 | 192 s |
| **continuous cap, 5 m** | **2** | **1** | **1,554 / 1,478 / 1,406** | **163 s** |
| continuous cap, 10 m | 3 | 1 | 1,625 / 1,581 / 1,516 | 185 s |
| continuous cap, 20 m | 6 | 2 | 1,921 / 1,859 / 1,749 | 225 s |

(`scan/b-noacc.tsv`, `b-noacc-cap10.tsv`, `b-nl5.tsv`, `b-nl10.tsv`,
`b-nl20.tsv`; the times are the runs' own, sums over the 135 planets.)
With the continuous cap at 5 m every value is finite, no other warning,
Earth settles in 15, 15 and 14 years (13, 14 and 14 without the
thickness), the settled loops take 10.5 years on average (10.2 without),
the slowest corner 112 at seed 1 in 90 (as M4-69's scan). The two loops
left:

- corner 16 at seed 3 (1,500 km, 8-hour days, a 90-day year, 2,500 W/m²,
  42 seas, 0.1 bar; 67 years without the thickness, the slowest of its
  seeds; 7.0 K in its 100th year): its polar seas at 76–86° N keep ice
  beyond the ramp's in some years and lose it in others (0.02 to 0.98 m
  beyond the ramp's at the year's end), their November means 10–24 K
  apart from one year to the next: the seasonal ice of a thin ice cover
  near its threshold, which the ramp's fixed latent heat did not have
  (`scan/pr-16-s3.err`, with the 10 m cap);
- orbit 4 at seed 1 (Earth without continents): a cycle of two years in
  April's mean of one Antarctic sea at 67.7° S, 0.086 K, its ice node
  the same (0.168 K) at each year's end (`scan/pr-nl5-s1.err`).

On Earth's relief (`kuniumi calibrate`, 40,000 cells, seed 1,
`k_i` = 2 W m⁻¹ K⁻¹; `x/nl5`, `x/nl10`, against M4-70's
`out/M4-70/40k-ice`) the continuous cap at 5 and 10 m gives M4-70's
report to within 0.001 of every printed value: its thickest ice is 3.1 m
(77° S), below either cap, and the loop settles in 30 and 31 years
(28 with the ice nodes accelerated).

The other candidates of the first exploration (`F_b`, 13–22 loops left,
Earth's 1,000-cell world unsettled at 4 W/m², Earth's Arctic further from
M4-72's target) are not proposed.

## Implementation notes

The owner chose the proposal (2026-12-13, "連続形 5 m、残る 2 本は受け入れ"):
the continuous cap at 5 m with the ice nodes out of the coupled loop's
acceleration, the two loops left (corner 16 at seed 3, orbit 4 at seed 1)
accepted and recorded; M4-72 lists corner 16 among the bounds tests'
unsettled loops when it turns the thickness on.

### The cap (kuniumi-sim, sea_surface and its two layers)

- `SeaSurfaceParams::sea_ice_max_thickness_m` (`h_max`, m): positive and
  not NaN (`is_valid`), infinite for no cap (M4-70's ice);
  `SEA_ICE_MAX_THICKNESS_M` = 5 in `earth()` and `single_layer()`
  (unused while `k_i` = 0). With the thickness the model also needs it
  above the ramp's ice, `L_ice / (ρ_i L_f)` (1.24 m), which `is_valid`
  cannot see (as M4-70's checks of `L_ice`): `SeaSurfaceModel` panics
  otherwise.
- `Ice` gains the cap's ice node `x_max = (ρ_i L_f h_max − L_ice) / C_ml`
  (K; 3.757 K for Earth's 5 m: (1.5315 × 10⁹ − 3.790 × 10⁸) / 3.067 × 10⁸)
  and `Ice::substep_conductance_w_m2_k(x, T_o, Δt)`, the conduction of a
  sub-step of `Δt` from the ice node `x` and the surface `T_o` at its start:
  `κ' = min(k_i/h, C_ml (x_max − x) / (Δt (T_fz − T_o)))` where
  `T_o < T_fz` and `x < x_max`, `k_i/h` where `T_o ≥ T_fz` (no limit
  needed; continuous as `T_o → T_fz`), 0 where `x ≥ x_max`, and `k_i/h`
  bit for bit with no cap. The whole sub-step (`step_two_layer`) and the
  frozen one (`frozen_substep_two_layer`) take it in place of
  `conductance_w_m2_k`, so the frozen sub-step stays the whole one's.
  Without the thickness nothing changes (no `Ice`).

### The acceleration (kuniumi-sim, coupling)

- `accelerated_nodes(ocean, state_len, ice)` leaves out the ice nodes
  `ice` (`Seasons::ice_nodes` of the year's model): they keep the year's
  own end, as a land cell's start does, and the extrapolation of the
  year's change takes them as before. `acceleration_weights`' doc and the
  module documentation ("Relaxation") follow.

### Tests (written first)

- `the_ice_stops_thickening_at_its_cap` (sea_surface ice tests, the 2 × 2
  system of `a_frozen_cell_conducts_through_its_ice_by_hand`, `D` = 0, no
  currents): the constants by hand (`x_max` of 5 m); a frozen cell 0.01 K
  below the cap whose conduction the cap limits, `(B + γ + κ') T'_o −
  γ T'_a = S − A + B T₀ + κ' T_fz` with `κ'` by hand, its ice ending at
  `x + Δt κ' (T_fz − T'_o) / C_ml`; a cell at the cap, insulated (the
  system without `κ`), its ice unchanged; a cell far below the cap as
  without it, bit for bit; the budget closed within 10⁻⁵ W/m².
- `the_ice_s_thickness_is_an_option_of_the_two_layers`: the new parameter
  (5 m in `earth()` and `single_layer()`; `is_valid` refuses 0, a negative
  value and NaN, accepts infinity); `the_ice_s_thickness_needs_the_latent_heat_of_the_sea_s_ice`
  gains a cap below the ramp's ice (panics).
- The acceleration: `the_acceleration_leaves_out_the_land` with the ice
  nodes left out by hand; `the_ice_nodes_leave_the_acceleration_s_guard`:
  corner 113 of the bounds tests (a hot water world without ice, 1,000
  cells, seed 3) whose coupled loop with the thickness is bit for bit the
  loop without it (it was not: the ice nodes at 0 defeated
  `anderson::in_range`; release builds).
- R2-1, `a_run_waits_for_its_ice` (coupling tests): corner 0 of the bounds
  tests (1,000 cells, seed 3; 56 seas under perennial ice, no summer) with
  the thickness and no cap (`h_max` infinite), whose ice grows without end
  while its monthly means settle: its sea surface alone
  (`energy_balance::periodic_run`) and its coupled loop each run a few
  years, and in the last the monthly means change by at most the
  tolerance (two runs, one year apart) while the run reports it not
  periodic, its change above the tolerance (the ice's); with the cap
  (5 m) both settle. It fails with either call of `ice_change_k` removed
  (checked by a mutation, recorded).
- The off state: every golden value unchanged (the cap and the
  acceleration change nothing without the thickness).

### Measured (with the implementation)

- The scan of the bounds planets at seeds 1 to 3 with `k_i` = 2 W m⁻¹ K⁻¹
  (`out/M4-71/m4_71_scan.rs` with `SCAN_KI=2`, the stage's models, as an
  example of `kuniumi-sim`, removed after), against the prototype's
  `scan/b-nl5.tsv` and `main`'s `scan/bounds-ki0.tsv`.
- `kuniumi calibrate --data data/earth` without overrides (the off state,
  M4-70's report line for line) and with
  `--set sea_surface.sea_ice_conductivity_w_m_k=2` (against M4-70's
  Evidence 3 and the prototype's `x/nl5`); its July budget and annual
  temperature difference viewed.
- The documentation: the sea surface's "The ice's thickness" (the cap, the
  acceleration, the bounds planets), the coupled loop's "Relaxation", the
  design's 気温 row (the cap; "M4-72 まで使わない"), the references to
  "until ticket M4-71" moved to M4-72, `CHANGELOG.md` (Changed and Fixed,
  not world-breaking).

### The history of these notes

- The bounds tests: in M4-70's round-1 review a scratch probe ran their
  frozen corner 96 (the 1,000 cells of `bounds_loop`, seed 3) with
  `k_i` = 2 W m⁻¹ K⁻¹. It settled in 71 years, relaxed from year 8,
  against 16 years without the thickness (`MAX_YEARS` = 100;
  `out/M4-70/review1/probe.log`, not kept in the repository). (The
  refinement's scan: corner 96 at seed 3 is not periodic after 100 years
  in the stage's models, its ice nodes at 323 K; with the bound it settles
  in about 20 years.)
- A test that a run settles only when its ice does (M4-70's round-2
  review, R2-1): `periodic_run` and the coupled loop call
  `energy_balance::ice_change_k`, which M4-70 tests alone, but no test
  fails if either call is removed. In the review's mutants the 2,000-cell
  periodic test reported 3.43 × 10⁻⁵ K instead of 9.50 × 10⁻⁵ K and still
  passed, and in `the_coupled_loop_settles_with_thick_ice` the ice
  criterion never binds; with the cap it binds on none of the bounds
  planets at seed 1 either (the refinement's probe), hence corner 0
  without the cap above.

## Acceptance criteria

- [x] With `k_i` = 2 W m⁻¹ K⁻¹ and the cap (the scratch scan of the
      stage's models on the 135 planets of the bounds tests at seeds 1 to
      3, 1,000 cells): every coupled loop that settles without the
      thickness settles but the two the owner accepted (corner 16 at
      seed 3, orbit 4 at seed 1), every value finite; the years summed
      recorded against those without.
- [x] The tests above pass: the cap by hand, the parameter, the
      acceleration (corner 113 bit for bit), and R2-1 (each run waits for
      its ice; fails with either call of `ice_change_k` removed).
- [x] Off in the Climate stage: every golden value unchanged; `kuniumi
      calibrate` without overrides gives M4-70's report but its run time.
- [x] Earth's relief with the thickness on measured and recorded against
      M4-70's (Evidence 3); its maps viewed.
- [x] `mise run ci` passes.

## Verification

The scratch scan of the bounds planets (`out/M4-71/m4_71_scan.rs`, run as
an example of `kuniumi-sim` and removed), with and without the thickness;

```sh
cargo run --release -p kuniumi-cli -- calibrate --data data/earth \
    --set sea_surface.sea_ice_conductivity_w_m_k=2 --out out/M4-71/40k-ice
```

## Result

### What was done

- The cap (`sea_surface.rs`, `sea_surface/ice.rs`, `sea_surface/two_layer.rs`):
  `SeaSurfaceParams::sea_ice_max_thickness_m` (5 m in `earth()` and
  `single_layer()`, `SEA_ICE_MAX_THICKNESS_M`, cited as the owner's choice;
  `is_valid` positive and not NaN, infinite for none), the model's check
  that it exceeds the ramp's ice (with the thickness), `Ice`'s cap node
  `x_max` and `Ice::substep_conductance_w_m2_k`, taken by the whole and
  the frozen sub-step.
- The acceleration (`coupling.rs`): `accelerated_nodes(ocean, state_len,
  ice)` leaves out the ice nodes (`Seasons::ice_nodes` of the year's
  model).
- Documents: the sea surface's "The ice's thickness" (the cap, the
  acceleration, Earth's relief with the cap, the bounds planets), the
  field and constant, the coupled loop's "Relaxation", "The land and the
  damping" and its memory note, `accelerated_nodes` and
  `acceleration_weights`, the energy balance's "Limitations"; the design's
  気温 row; "until ticket M4-71" moved to M4-72 (code, M4-63's note);
  `CHANGELOG.md` (Changed, Fixed; not world-breaking).
- Tests (written first; they failed to compile before the
  implementation): `the_ice_stops_thickening_at_its_cap`,
  `the_ice_s_cap_is_above_the_ramp_s_ice`, the cap in
  `the_ice_s_thickness_is_an_option_of_the_two_layers`, the ice nodes in
  `the_acceleration_leaves_out_the_land`,
  `the_ice_nodes_leave_the_acceleration_s_guard`, `a_run_waits_for_its_ice`;
  `a_frozen_sub_step_with_ice_at_its_cap_is_its_whole_sub_step` (added in
  review round 1).

### Deviations from the plan

- `a_run_waits_for_its_ice` runs corner 0 with a conduction of
  0.002 W m⁻¹ K⁻¹ (a thousandth of WE15's), not WE15's: with WE15's ice and
  no cap the monthly means themselves keep changing by 1–2 × 10⁻³ K a year
  for decades (the conduction `k_i/h` falls as the ice thickens), and at
  0.02 W m⁻¹ K⁻¹ still by 1.7 × 10⁻³ K in year 12 (a scratch probe of the
  test); at 0.002 they change by 2.9 × 10⁻⁴ K from year 6 while the ice
  grows by 6.8 × 10⁻³ K a year (the sea surface alone without the
  thickness settles in 5 years).
- The cap's hand test asserts that a cell 0.01 K below the cap may end a
  little beyond it (3.765 K against 3.757): the limit is taken at the
  start's surface, and a surface that cools within the sub-step conducts
  more (documented with the cap); the next sub-step takes no conduction.
- `the_ice_nodes_leave_the_acceleration_s_guard` runs in release builds
  only (22 years of corner 113's loop), as the other bounds-world tests of
  the coupled loop.

### Evidence

1. **The bounds planets with the thickness on** (the scan of the stage's
   models with `SCAN_KI=2`, the implementation's binary,
   `out/M4-71/scan/impl-ki2.tsv`; 40 s with 16 threads): 403 of the 405
   coupled loops settle; the two accepted are not periodic after 100 years,
   orbit 4 at seed 1 (0.086 K) and corner 16 at seed 3 (7.29 K); every
   value finite, no other warning, every energy balance and moisture
   settled. The loops take 1,553, 1,482 and 1,407 years summed at seeds 1
   to 3 (1,417, 1,353 and 1,342 without the thickness, `bounds-ki0.tsv`;
   7,163, 7,132 and 6,918 with it and no cap), 10.5 years on average where
   they settle; Earth 15, 15 and 14 years, corner 96 17 at each seed (not
   periodic at seeds 2 and 3 without the cap), corner 0 6, corner 113 29,
   32 and 22 (as without the thickness; not periodic at seeds 2 and 3 with
   the ice nodes in the acceleration). The prototype's scan
   (`b-nl5.tsv`) gives the same loops unsettled and years within 4 of
   these (its cap 3.757 K was the rounded `x_max`).
2. **The tests** (release, `out/M4-71/tests-sim-release.log`: 808 passed,
   0 failed, 8 min 44 s with 12 threads; the new tests in debug 18 s):
   `the_ice_stops_thickening_at_its_cap` (κ' 0.2185 against k_i/h 0.4008
   W m⁻² K⁻¹ 0.01 K below the cap, the ice ending at 3.764862 K by hand;
   within 10⁻⁵ K, the ice within 10⁻⁹ K, the budget within 10⁻⁵ W/m²;
   `substep_conductance_w_m2_k` bit for bit `k_i/h` far below the cap, at
   `T_fz` and without a cap); `the_ice_s_cap_is_above_the_ramp_s_ice`;
   `the_ice_s_thickness_is_an_option_of_the_two_layers`;
   `the_acceleration_leaves_out_the_land`;
   `the_ice_nodes_leave_the_acceleration_s_guard` (22 years with and
   without the thickness, every temperature bit for bit);
   `a_run_waits_for_its_ice` (the sea surface alone and the coupled loop:
   year 8 changes the monthly means by 2.79 × 10⁻⁴ K while the runs report
   6.82 × 10⁻³ K, not periodic; with WE15's ice and the cap both settle
   in 6 years). Mutants (`out/M4-71/mutant-*.log`): without
   `ice_change_k` in `periodic_run`, or in the coupled loop, the run
   settles and `a_run_waits_for_its_ice` fails; with the ice nodes back in
   the acceleration `the_acceleration_leaves_out_the_land` and
   `the_ice_nodes_leave_the_acceleration_s_guard` fail (corner 113 not
   periodic after 100 years); without the cap
   `the_ice_stops_thickening_at_its_cap` fails and so does
   `a_run_waits_for_its_ice` (corner 0's sea surface with the cap not
   periodic after 100 years). Added in review round 1:
   `a_frozen_sub_step_with_ice_at_its_cap_is_its_whole_sub_step` (Earth's
   2,000-cell world in January with ice at, just below and beyond the cap:
   41 seas grown to the cap, 87 kept; the frozen sub-step within
   3.6–4.2 × 10⁻⁷ K of the whole one), which fails with the frozen
   sub-step's cap removed (0.62 K apart; `out/M4-71/mutant-frozen-cap.log`).
   The thick-ice tests of M4-70 print what
   they did (13 years and 163 seas with ice beyond the ramp's in August,
   the most 3.728 K; the coupled loop of the bounds world 14 years).
3. **Off, bit for bit**: every golden value unchanged (the release run
   above); `kuniumi calibrate --data data/earth --out out/M4-71/40k`
   (163.6 s, coupled loop 20 years) gives M4-70's base report
   (`out/M4-70/x/base`) line for line but `run_time_s`, all 16 images
   byte-identical.
4. **Earth's relief with the thickness on**: `kuniumi calibrate --data
   data/earth --set sea_surface.sea_ice_conductivity_w_m_k=2 --out
   out/M4-71/40k-ice` (220.4 s, coupled loop 30 years, energy balance 13,
   moisture 4, no warning) gives the prototype's report (`x/nl5`) line for
   line but `run_time_s`, within 0.001 of every printed value of M4-70's
   Evidence 3 (`out/M4-70/40k-ice`): the scores 1.697 / 2.024 / 2.284 /
   3.155 K and −0.390 K, July's absorption +17.5, +19.7, +22.3 and +6.3
   W/m² and September's temperature +0.6, +2.6, +6.7 and +8.1 K at 72.5–
   87.5° N (the prototype's dumps), the ice at the end of March 2.40–2.65 m
   and its thickest 3.1 m (77° S), below the cap. Nine of its 16 images
   are byte-identical to M4-70's, the other seven differ in at most 335
   of 6.3 million bytes. Viewed: `zonal_budget_july.png`, the model's
   absorption (red) falling with the reanalysis's (black) poleward of
   70° N and ending a little above it at the pole, as M4-70 described;
   `temperature_annual_difference.png`, M4-70's pattern (Greenland and
   Siberia deep blue, the Southern Ocean's ring of sea ice pale red, the
   Arctic Ocean white).
5. **`mise run ci`** on `6bf863b` (`out/M4-71/ci1.log`): exit 0, 39 min
   10 s with `RUST_TEST_THREADS=12`: fmt, clippy, rustdoc, the browser
   build's lints, 2,715 tests in debug and release (0 failed), MSRV 1.85.0,
   cargo-deny (advisories, bans, licences, sources ok). A first start on
   `99f0541` was stopped after two minutes to rewrap a comment line. The
   reviewer's own run on `3c355a4`: exit 0, 38 min 29 s, 2,715 tests. After
   round 1's fixes, on the final tree `9753854` (`out/M4-71/ci2.log`; only
   this line and the last criterion's box written after it): exit 0,
   37 min 58 s, 2,717 tests in debug and release (the new one in both),
   0 failed, every stage as above.

### Review

One round. Round 1 (a new `ticket-reviewer` on `3c355a4`; it reran
`mise run ci`, the scan of the bounds planets with and without the
thickness from an export of the branch, line for line the same, an ice
probe of every planet, both Earth runs, byte-identical, and its own
mutants): APPROVE with one minor finding and two nits, all taken:

- R1-1 (minor): no test checked the frozen sub-step against the whole one
  where the cap binds (`a_frozen_sub_step_of_two_layers_with_thick_ice_is_its_whole_sub_step`
  starts from 1 K, far below the cap; the reviewer's mutant of the frozen
  sub-step's call was caught only indirectly). Added
  `a_frozen_sub_step_with_ice_at_its_cap_is_its_whole_sub_step`, which
  fails with that mutant (Evidence 2).
- R1-2 (nit): "the conduction it leaves out is at most `k_i/h_max`" holds
  near the cap only, as on Earth; on a 10-year orbit's long sub-steps the
  limit binds from 1–2 K below the cap, up to about 0.6 W m⁻² K⁻¹ (the
  reviewer's hand calculation; its probe found ice up to 3.858 K, about
  10 cm past the cap, on corners 41–43). The module documentation and the
  constant's now give both.
- R1-3 (nit): short lines of rewrapped doc comments refilled (the coupled
  loop's "Relaxation" and "The land and the damping", the sea surface's
  "The periodic state").

### Follow-ups

- M4-72 (draft): the perennial sea ice on Earth's relief (on, tuned; the
  owner asked whether to tune `α_ice` or relax the target), which lists
  corner 16 among the bounds tests' unsettled loops.

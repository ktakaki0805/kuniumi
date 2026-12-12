# M4-69 The top-of-atmosphere budget of the polar caps

- Status: done
- Milestone: M4
- Depends on: M4-68
- Crates: kuniumi-sim (stages/climate: energy_balance, sea_surface and its two layers, moisture's docs; the stage, coupling and moisture tests and golden values; lib.rs's record of the bounds tests), kuniumi-cli (calibrate; tests/cli.rs's golden values), `tools/` (calibrate_search.json, README.md)
- Design: 気候モデル / 構成要素; 気候モデル / 較正：地球を正解として使う
- Decisions: none

## Goal

The polar caps' outgoing longwave radiation and the heat they take from
the transport are closer to the observed on Earth's relief, so that their
temperatures are right for the right reason.

## Chosen with the owner (refinement)

The draft left to the owner the amount by which the caps' budget must
improve, and the change it needs is not in the design: M4-62 made the
ice sheets' inversion lower only the reported 2 m air ("the energy
balance, the snow and the ice sheets take `T − Γ z`", the design's 気温
row), and the candidates below either reverse that or add a parameter.
Before asking, an exploration on this branch measured the cause and what
each candidate reaches (below, "Exploration"; it changes no world). The
owner chose option 1 (2026-12-12) with its target, `k` and `A` tuned
again within their approved ranges, the change world-breaking, and the
Arctic unchanged here (M4-70 added as a draft, the Arctic's causes
recorded in M4-63); the others are kept for the record.

1. **Recommended.** The emission of an ice sheet's surface: the energy
   balance emits Budyko's law at the surface it reports,
   `A + B (T − I − T₀)`, with `I` the ice sheet's inversion of M4-62
   (`min(k z, 25 K) s f w`), instead of `A + B (T − T₀)` of the column
   above it. No new parameter: the law is North & Coakley's fit of the
   emission to the surface temperature reduced to sea level, and over the
   Antarctic plateau the atmosphere is warmer than the surface and the
   emission follows the cold surface (the greenhouse effect `σ T_s⁴ − OLR`
   near zero or negative; H. Schmithüsen, J. Notholt, G. König-Langlo,
   P. Lemke & T. Jung 2015, "How increasing CO2 leads to an increased
   negative greenhouse effect in Antarctica", Geophys. Res. Lett. 42,
   10,422–10,428). On Earth's relief the law at the reanalysis's own 2 m
   temperature gives its emission within −2.2 to +4.7 W/m² in the four
   Antarctic bands poleward of 70° S, where the model's column emits 12.7
   to 21.1 W/m² too much (Exploration). The column then keeps the heat
   that the transport brings above the inversion, so its surface warms
   (+1.0 to +5.2 K in the five bands with `k` unchanged) and `k` and `A`
   are tuned again within M4-62's approved ranges (0–7.5 K/km, 202–212
   W/m²; `α_sheet` 0.65–0.75 too, but 0.72 stays best on 40,000 cells).
   Explored on 40,000 cells (Exploration, the table): with `k` 7.0 K/km
   and `A` 208.75 W/m² (`t8`) the four bands' annual emission −0.9 to
   +5.3 W/m² (+12.7 to +21.1 now), July −1.0 to +8.2 (+17.3 to +27.5),
   their transport +2.1 to +8.3 (+11.6 to +30.4); the five bands'
   temperature −2.9 to +3.4 K in the annual mean (−1.0 to +3.6 now) and
   −5.5 to +3.7 K in July (−3.4 to +3.1); the scores 1.692 / 1.948 /
   2.317 / 2.877 K and +0.142 K (1.525 / 1.839 / 2.118 / 2.775 K and
   +0.118 K now; M4-60's objective 4.58 against 4.32; the precipitation
   within 0.02 mm/day). The proposed target on 40,000 cells (seed 1):
   each of the four bands poleward of 70° S within ±8 W/m² of the
   reanalysis's emission in the annual mean and ±10 W/m² in July, and its
   transport (OLR − ASR) within ±10 W/m² in the annual mean; the five
   Antarctic bands' temperature within ±6 K in the annual mean and in
   July (M4-62's target, kept); every threshold of M4-60. World-breaking
   (the coupled state over the ice sheets, and through `A` everywhere).
   The cost: Greenland, whose surface is already 10–13 K too cold above
   2 km (M4-63), cools further with the larger `k` (above 1.5 km −13.9 K
   in the annual mean, −10.3 now) and emits as its cold surface (−20.0
   W/m² against the reanalysis, +1.9 now), so January's score rises and
   the bands at 72.5–77.5° N emit up to 1.7 W/m² less; recorded in M4-63.
2. The same with a share `c` of the inversion that the emission sees,
   `A + B (T − c I − T₀)`, `c` a new parameter tuned in a range the owner
   approves (for example 0.5–1; no published value: the surface's own
   sensitivity `4 σ T_s³ τ` with a window transmissivity `τ` of
   0.6–0.8 is 1.4–2.2 W m⁻² K⁻¹ at 220–230 K, against `B` = 2.09).
   Explored with `c` = 0.5 and `k` unchanged: the four bands' annual
   emission +10.5 to +14.3 W/m² (+12.7 to +21.1 now), their transport
   +8.7 to +23.5 W/m². Target as option 1, a little wider.
3. The transport into the ice sheets scaled by their column's mass,
   `e^{−z s / H}` (`H` = 8 km, the scale height; the local form of
   `D ∝ p` of Williams & Kasting 1997, eq. 9, which the model applies to
   the planet): the four bands' annual emission only 0.3–3.0 W/m² lower
   (+12.4 to +18.1), their transport as much; on all land (as
   M4-62 explored it) the same in Antarctica and the January score 1.84 →
   2.14 K as the northern high land cools. Too weak alone; with option 1
   it takes 0.4–2.9 W/m² more off (+4.5 to +8.4 W/m² untuned) and costs
   the January score (2.08 K). Not recommended.
4. Record the cause only and change nothing: the reported surface stays
   right through the inversion while the column emits 13–21 W/m² too
   much and takes 12–30 W/m² too much from the transport.

**The Arctic (every option).** Its two errors have causes outside this
ticket's change, which moves them by at most 1.7 W/m² (Greenland's
part):

- In July the model absorbs 29–83 W/m² more poleward of 72.5° N because
  its frozen ocean melts out every summer (July–September ice-free
  everywhere poleward of 70° N, its July albedo 0.35–0.38, September
  +1.4 to +3.3 °C where the reanalysis has −9.2 to +1.5 °C): its sea ice
  has a fixed latent heat and no thickness, so there is no perennial ice
  (the energy balance's documented limitation, "Sea ice"). Proposed: a
  new draft ticket M4-70, "The perennial sea ice of the Arctic".
- In January it emits 25–30 W/m² less: its surface is 5–9 K too cold at
  72.5–87.5° N (the northern winter, M4-63), which is 10–20 W/m² of it;
  the rest is the reanalysis's own Arctic emitting 9–20 W/m² more than
  Budyko's law at its own surface (the moist polar night's air above the
  inversion), which no option changes. Recorded in M4-63.

## The cold corners (implementation; chosen with the owner)

The owner chose the ramp below (2026-12-12): the surface's emission only
within the linear law's fitted range, the new constants 230 K and 240 K
recorded with their source and reason, the 19 of the 864 off-box planets
unsettled (18 on `main`) recorded; the other options were to accept the
unsettled corners or to withdraw the emission.

The approved emission, with `k` 6.5 K/km and `A` 209.0 W/m² tuned on
40,000 cells (Result), leaves four coupled loops of the bounds tests' 405
planets (seeds 1 to 3, 1,000 cells; `out/M4-69/scan/bounds.tsv`) not
periodic after 100 years where `main` settles them in 6 to 9 years:
corner 68 at seeds 1, 2 and 3 and corner 70 at seed 3 (1,500 km, 240-hour
days, a 90-day year, 400 W/m², no water, 10 bar; corner 70 with the most
gravity), their last changes 0.05–0.14 K. The bounds tests run seed 3, so
`UNSETTLED_SEA_SURFACE` would fail; and the 405 loops take 1,768, 1,739
and 1,663 years summed against 1,434, 1,348 and 1,269. The cause
(`out/M4-69/m4_69_probe.rs`): these planets are a single ice sheet with
isothermal columns of 186–195 K, whose law `A + B (T − T₀)` emits only
27–45 W/m², less than the 52 W/m² that the 25 K cap takes, with nearly as
much sunlight absorbed (`S ≈ E`), where the dark share `w = 1 − S/E` is
steep: in 3,498 of corner 68's 10,988 partly lit cell-months of ice
sheet (seed 3) the surface's emission `E − B I` falls as the column warms
(down to −0.62 W m⁻² K⁻¹), and the loop does not settle. `k` of
4.5 K/km or more does it (0.5, 1 and 2 K/km settle).
Tried: bounding the inversion so that the surface emits at least its
sunlight (`B I ≤ E − S`, parameter-free) makes the emission monotone but
flat (corner 68 still unsettled at all three seeds); keeping a share of
the deficit (`B I ≤ (1 − c)(E − S)`) settles corner 70 from `c` = 0.25
but corner 68 only at `c` = 0.9 of those tried (not at 0.25, 0.5 or
0.75), which would bind on Earth too (wherever `E` < 52/(1 − c) W/m²).
What settles them (`out/M4-69/scan/bounds-ramp.tsv`): the cut only where
the column lies within the fitted range of the linear law (North &
Coakley 1979, about 240–305 K; the energy balance's "Limitations"), full
from a sea-level temperature of 240 K and none at or below 230 K, linear
between (a ramp of 10 K, as the snow's): every one of the 405 loops
settles (1,417, 1,353 and 1,342 years summed), every value finite; off
the box 19 of the 864 planets of M4-38's scan do not (18 on `main`; the
two hot planets that flip, corner 16 at 0°, e = 0.6, seed 3 and corner
48 at 0°, e = 0.0167, seed 1, are those that M4-62 settled, flipping with
`A`); on Earth's relief it touches a few northern land cells colder than
240 K at sea level in winter, the report's values within 0.001 of
without it (`out/M4-69/ramp-40k`).

## Exploration (before the owner's answer)

`kuniumi calibrate --data data/earth` (40,000 cells, seed 1) with a
scratch patch (`out/M4-69/explore1.patch`, reverted): environment
switches for the candidates (the emission's share of the inversion,
`KUNIUMI_X_EMIT` = `c B`, at each sub-step's start in the two layers'
land rows; the transport's column mass, `KUNIUMI_X_H`, on all land or on
the ice sheets' share), the report's model emission with the same cut of
the monthly means' inversion, and a dump of every cell's monthly
sea-level, reported and observed temperature and both budgets
(`out/M4-69/x/dump-*.txt`). The run without switches (`out/M4-69/x/base`)
has the report of `main` line for line. Scripts: `out/M4-69/compare.py`
(the scores and the polar bands of the reports), `byheight.py`
(Antarctica and Greenland by height), `budyko.py` (the law at the
observed and the model's surface against the reanalysis).

- **The cause.** The model's emission error over Antarctica grows with
  the height, as its inversion does: annual +5.2 W/m² at 0–0.5 km, +9.6
  at 1–1.5 km, +18.8 at 2–2.5 km, +33.4 at 3–3.5 km, +40.2 at 4–4.5 km
  (July +12 to +50 W/m²), while the reported surface is within −2.0 to
  +0.7 K above 1.5 km and the inversion averages 5.7 to 13.4 K there.
  The column `T − Γ z` lies 3.7 (72.5° S) to 8.8 K (87.5° S) above the
  reported surface in the annual mean and emits `A + B (T − T₀)`, about
  `B I` = 8–18 W/m² more than the law at the surface the model reports.
  Budyko's law at the reanalysis's own 2 m temperature (`A` 208.25, `B`
  2.09, `Γ` 6.5 K/km over the cells' land) gives its emission (annual /
  July, W/m², law against reanalysis): 87.5° S 157.4 / 133.7 against 152.7 / 123.7;
  82.5° S 157.9 / 134.3 against 160.1 / 131.5; 77.5° S 161.8 / 137.2
  against 163.3 / 135.2; 72.5° S 173.4 / 150.8 against 174.0 / 148.9.
  The law at the model's reported surface: 155.4 / 126.6, 163.9 / 137.5,
  169.2 / 143.7, 178.9 / 155.3; the model emits 173.8 / 151.2, 176.6 /
  154.6, 181.1 / 159.9, 186.7 / 166.1. The plateau absorbs as the
  reanalysis (within 1.2 W/m² at 72.5–82.5° S, M4-68), so the extra
  emission is the extra transport: the diffusion feeds a column that
  emits as if no inversion lay under it.
- **Option 1 untuned** (`c` = 1, `k` 4.5 K/km; `out/M4-69/x/e1`): the
  four bands' annual emission +7.4 to +10.0 W/m² (now +12.7 to +21.1),
  July +9.9 to +14.7 (+17.3 to +27.5), transport +6.0 to +16.6 (+11.6 to
  +30.4); the column 1.6–2.3 K warmer, the reported surface with it (the
  five bands −1.0 to +3.6 K → +1.3 to +5.5 K annual), the planet 0.30 K
  warmer; scores 1.774 / 1.797 / 2.409 / 2.907 K (annual, January, July,
  land; now 1.525 / 1.839 / 2.118 / 2.775), global mean +0.414 K
  (+0.118), precipitation within 0.01 mm/day.
- **Option 1 with `k` 7.5 K/km** (`e1k75`, `A` unchanged): annual
  emission −1.9 to +5.4 W/m², July −2.0 to +8.8, transport +1.6 to +7.1;
  the five bands −3.2 to +4.0 K annual, −5.7 to +4.7 K July; by height
  above 1.5 km the emission within −0.8 to +9.9 W/m² and the surface within
  −3.1 to −0.8 K; the inversion at 87.5° S 14.8 K in the annual mean
  (8.8 now; observed above 20 K in winter); scores 1.762 / 1.867 / 2.463 /
  2.677 K, global mean +0.482 K; in July the sea ice zone at 62.5° S +4.1 K
  (−1.0 now), the coast's column drawing less heat from it, and the
  southern winter's subtropics 0.3–0.6 K warmer (the planet's warmth,
  which `A` takes back). Greenland above 2 km 13.9–19.3 K too cold
  (10.1–13.5 now).
- **Option 2** (`c` = 0.5; `e1h`) and `k` 6 K/km with `c` = 1 (`e1k6`):
  between the two above (annual emission +10.5 to +14.3 and +2.8 to +7.4
  W/m²).
- **Option 3** (`e2`, all land; `e2s`, the ice sheets' share; `e3`, with
  option 1): above.
- **Tuned option 1.** M4-62's search (`tools/calibrate_search.py --keys`
  over `A`, `α_sheet` and `k`, 10,000 cells, with the patched binary;
  `out/M4-69/search-e1.log`) ends at `α_sheet` 0.655 and `k` 7.5 K/km,
  near the lower and at the upper end of their ranges, with `A` 209.25
  (every ratio below 1 on 10,000 cells, the largest 0.978).
  On 40,000 cells the darker sheet absorbs 10–13 W/m² more than the
  reanalysis at 72.5–82.5° S and scores worse than 0.72 (`t5`, `t6`), so
  the table varies `A` and `k` on 40,000 cells with `α_sheet` near 0.72
  (`out/M4-69/table.py` and `mdtable.py`; the four bands poleward of
  70° S for the budget, the five from 67.5° S for the temperature, model
  − reanalysis):

  | Run | `c`, `A`, `α_sheet`, `k` | Emission, annual | July | Transport, annual | T, annual | T, July | Scores (K) | Global (K) |
  | --- | --- | --- | --- | --- | --- | --- | --- | --- |
  | `base` | 0, 208.25, 0.72, 4.5 | +12.7 to +21.1 | +17.3 to +27.5 | +11.6 to +30.4 | −1.0 to +3.6 | −3.4 to +3.1 | 1.525 / 1.839 / 2.118 / 2.775 | +0.118 |
  | `e1` | 1, 208.25, 0.72, 4.5 | +7.4 to +10.0 | +9.9 to +14.7 | +6.0 to +16.6 | +1.3 to +5.5 | −0.1 to +6.1 | 1.774 / 1.797 / 2.409 / 2.907 | +0.414 |
  | `t7` | 1, 208.5, 0.72, 4.5 | +7.1 to +9.7 | +9.4 to +14.1 | +5.9 to +16.3 | +1.0 to +5.2 | −0.4 to +5.7 | 1.738 / 1.844 / 2.345 / 2.972 | +0.248 |
  | `e1k6` | 1, 208.25, 0.72, 6.0 | +2.8 to +7.4 | +4.1 to +11.5 | +4.1 to +11.9 | −0.9 to +4.3 | −2.9 to +4.5 | 1.754 / 1.829 / 2.419 / 2.753 | +0.450 |
  | `t9` | 1, 208.75, 0.72, 6.5 | +0.7 to +6.0 | +1.0 to +9.2 | +3.0 to +9.9 | −2.2 to +3.3 | −4.6 to +3.6 | 1.691 / 1.938 / 2.305 / 2.895 | +0.130 |
  | `t8` | 1, 208.75, 0.72, 7.0 | −0.9 to +5.3 | −1.0 to +8.2 | +2.1 to +8.3 | −2.9 to +3.4 | −5.5 to +3.7 | 1.692 / 1.948 / 2.317 / 2.877 | +0.142 |
  | `ta` | 1, 208.75, 0.7, 7.0 | +0.8 to +6.6 | −0.2 to +9.1 | +0.3 to +6.3 | −2.1 to +3.7 | −5.2 to +4.1 | 1.750 / 1.938 / 2.377 / 2.892 | +0.214 |
  | `e1k75` | 1, 208.25, 0.72, 7.5 | −1.9 to +5.4 | −2.0 to +8.8 | +1.6 to +7.1 | −3.2 to +4.0 | −5.7 to +4.7 | 1.762 / 1.867 / 2.463 / 2.677 | +0.482 |
  | `t3` | 1, 208.75, 0.72, 7.5 | −2.5 to +4.8 | −3.0 to +7.6 | +1.4 to +6.6 | −3.7 to +3.4 | −6.5 to +3.8 | 1.696 / 1.957 / 2.333 / 2.871 | +0.152 |
  | `t2` | 1, 209.0, 0.7, 7.5 | −1.1 to +5.8 | −2.9 to +7.9 | −0.4 to +4.5 | −3.2 to +3.5 | −6.5 to +3.7 | 1.737 / 2.009 / 2.340 / 2.979 | +0.057 |
  | `t1` | 1, 208.75, 0.68, 7.5 | +0.8 to +7.4 | −1.6 to +9.3 | −2.1 to +2.7 | −2.1 to +4.1 | −5.8 to +4.6 | 1.814 / 1.953 / 2.453 / 2.900 | +0.291 |
  | `t4` | 1, 209.0, 0.66, 7.0 | +3.7 to +8.9 | +0.7 to +10.2 | −3.2 to +2.1 | −0.9 to +4.6 | −4.8 to +4.4 | 1.853 / 2.020 / 2.440 / 3.045 | +0.184 |
  | `t5` | 1, 208.75, 0.65, 7.5 | +3.2 to +9.3 | −0.4 to +10.6 | −4.4 to −0.3 | −1.0 to +4.9 | −5.3 to +5.2 | 1.912 / 1.993 / 2.552 / 2.959 | +0.387 |
  | `t6` | 1, 209.0, 0.65, 7.5 | +2.9 to +9.0 | −1.0 to +9.9 | −4.5 to −0.5 | −1.2 to +4.7 | −5.6 to +4.7 | 1.881 / 2.039 / 2.482 / 3.039 | +0.224 |

  The 87.5° S band's July is the coldest error with the strongest
  inversion (19.6 K in July at `k` 7.5 K/km, 11.8 K now; observed above
  20 K on the plateau): the reanalysis's band is 220.5 K there, while the
  Amundsen–Scott station's July mean is about −60 °C, 213 K (AMRDC,
  "monthly means vary from −28 °C in December to −60 °C in July"; the
  model 214.0 K at 7.5 K/km, 214.9 K at 7.0). Greenland above 1.5 km by
  run (annual, model − reanalysis, K and W/m² of emission): `base`
  −10.3 and +1.9, `e1` −9.8 and −11.8, `t9` −13.2 and −18.5, `t8` −13.9
  and −20.0, `t3` −14.7 and −21.5.

## Scope

Found by M4-68 (its Result gives the numbers and the charts), on 40,000
cells against the NCEP/NCAR Reanalysis 1 (whose planet reflects too much,
D-16, so the absorbed sunlight is compared by its shape):

- Antarctica: since M4-62 the plateau's absorbed sunlight is within
  1.2 W/m² of the reanalysis at 72.5–82.5° S, but the caps emit 13–21 W/m²
  more poleward of 70° S in the annual mean (17–28 W/m² in July, in the
  dark), and take 12–30 W/m² more from the transport. The reported
  surface matches through the surface inversion (M4-62), which lowers
  only the 2 m air: the column that emits `A + B (T − T₀)` stays about
  10 K warmer than the reanalysis's emission implies.
- The Arctic: in July poleward of 72.5° N the model absorbs 29–83 W/m²
  more than the reanalysis (the global offset is about 17 W/m²), in
  January it emits 25–30 W/m² less; with M4-63 (the northern winter).

In (option 1):
- The cause on Earth's relief (Exploration), recorded in the Result with
  the budget and the temperature by height before and after.
- The emission of an ice sheet's surface in the energy balance and the
  budget's diagnostic (Implementation notes), with its source.
- `k`, `α_sheet` and `A` tuned again within their approved ranges; the
  scores of `kuniumi calibrate` before and after, every threshold of
  M4-60 met.
- World-breaking: golden values and the generated-world tests that move,
  the design's 気温 row and 較正 section, `CHANGELOG.md`.
- The Arctic's causes recorded (above): M4-70 (draft) added, a note in
  M4-63.

Out:
- The Arctic's summer sea ice (M4-70) and the northern winter, Greenland's
  cold included (M4-63).
- An inversion of the frozen sea (its surface node already emits at the
  ice's temperature, the two layers of M4-12).

## Implementation notes

### The emission of an ice sheet's surface (kuniumi-sim, energy_balance)

Budyko's law `A + B (T − T₀)` is North & Coakley's (1979) fit of the
emission to the surface temperature reduced to sea level (NCC81 Table 1);
the model's surface is `T − Γ z`. Under an ice sheet's inversion (M4-62)
the surface it reports lies `I = min(k z, ΔT_max) s f w` lower, and the
energy balance emits the law of that surface:

```text
OLR_i = A + B (T_i − I_i − T₀)     (W/m²; I_i in K, 0 without an ice sheet)
```

The column keeps the heat that the eddies bring above the inversion; the
cold surface emits as cold.

- `EnergyBalance::inversion_emission_w_m2(&self, sea_level_k: &[f64],
  absorbed_w_m2: &[f64]) -> Option<Vec<f64>>` (crate): `B I_i` of each
  cell at the sub-step's start, `I_i` =
  `EnergyBalanceParams::ice_sheet_inversion_k(z_i, s_i, f_i, S_i, E_i)`
  with the snow cover `f` of `T − Γ z`, the sub-step's absorbed sunlight
  `S` and the column's emission `E = A + B (T − T₀)` in the dark share `w`
  (as the reported surface and the winter inversion's shares take them;
  `E` stays the column's, so that `w` needs no iteration); `None` where
  `k` = 0 or no cell has an ice sheet, so that a model without them is
  bit for bit as before.
- The sub-steps add `a_i B I_i` to their right-hand side, explicit at the
  sub-step's start as the albedo and the inversion's shares: the energy
  balance's (`substep_from`), the single layer's sea surface (`step`) and
  the two layers' (`step_two_layer`, the land rows; an ocean cell has no
  ice sheet). The frozen seas' sub-steps have none. Each sub-step's
  `Budget` and `SeaSurfaceBudget` emits `A + B (T' − T₀) − B I`, so that
  its storage still closes.
- The balance step is unchanged: like the land's snow (M4-51), the
  emission's cut is each sub-step's own and does not depend on the step's
  shift `δ` (documented in "The step's snow and sea ice"); the warm
  start has no ice sheet.
- `month_surface_temperature_k` is unchanged: the reported surface is the
  one whose law the column emits (its inversion from the month's means,
  the energy balance's from each sub-step's start).
- Within the law's fitted range only (added with the owner, "The cold
  corners"): the cut is `r B I` with `r` =
  `EnergyBalanceParams::ice_sheet_emission_share(T)`, 1 from
  `ICE_SHEET_EMISSION_FULL_K` = 240 K, 0 at and below
  `ICE_SHEET_EMISSION_NONE_K` = 230 K, linear between; the budget's
  diagnostic takes the same `r` of the month's mean.
- Documentation: the energy balance's "Ice sheets" (the inversion no
  longer only in the reported surface) and "Limitations" (the winter
  inversion's bullet), the sea surface's constants and "Calibration",
  the design's 気温 row and 較正 section.

### The budget's diagnostic (kuniumi-cli, calibrate)

`model_budget` takes the reported surface temperatures too (one more
argument, `surface_k`) and emits the law at it: `OLR = A + B (T − T₀) −
B I` with `I = (T − Γ z) − T_s` on land, 0 bit for bit where nothing is
inverted (the same expression as the energy balance's
`surface_temperature_k`), so that the report's budget is the model's.

### Tuning (tools)

On 40,000 cells, since the 10,000-cell search's darker sheet does not
carry over (Exploration): `k` and `A` in steps of 0.5 K/km and 0.25 W/m²
around the table's best, `α_sheet` 0.72 unless a step of 0.02 scores
better, chosen by M4-60's objective (`tools/calibrate_search.py
--score`) among the runs that meet the target; the bounds tests' planets
(1,000 cells, seeds 1–3) settle as now (only corner 112 at seed 1
unsettled), or the owner is asked. `tools/calibrate_search.json` keeps
its ranges; its description and `tools/README.md` name M4-69.

### Tests (written first)

- Unit (energy balance): a sub-step of the octahedron without diffusion
  (`D` = 0, each cell alone), an ice sheet in the dark at 2,000 m under
  full snow: `T'` from `(C/Δt + B) T' = C T/Δt + S − A + B T₀ + B k z` by
  hand within 10⁻¹²; a cell without an ice sheet, and the model with
  `k` = 0, as before bit for bit; the sub-step's budget closes under ice
  sheets with the cut (`energy_is_conserved_under_ice_sheets`, now with
  emission `A + B (T' − T₀) − B I`, to 10⁻⁵ W/m²).
- Unit: the ramp `r` by hand (250, 240, 235, 230 and 225 K).
- Stage (`ice_sheets_cool_the_coupled_state_s_plateau`): the plateau's
  column warmer with the inversion than with `k` = 0 (it was the same bit
  for bit), its emission lower, and the dark July surface still `k z`
  below the column.
- CLI: `the_model_budget_is_that_of_the_energy_balance_by_hand` gains a
  cell whose reported surface lies 10 K below the column: `A + B (T − 10
  − T₀)`; the others unchanged.
- The Antarctic bands of the 40,000-cell calibration (the criterion) in
  the Result; golden values recorded again only after the other tests
  pass and the generated world's maps are viewed.

## Acceptance criteria

- [x] On 40,000 cells (seed 1, `kuniumi calibrate` without overrides):
      each of the four bands poleward of 70° S (72.5–87.5° S) within
      ±8 W/m² of the reanalysis's outgoing longwave radiation in the
      annual mean and ±10 W/m² in July, and within ±10 W/m² of its
      transport (OLR − ASR) in the annual mean (now +12.7 to +21.1,
      +17.3 to +27.5 and +11.6 to +30.4); the five Antarctic bands
      (67.5–87.5° S) within ±6 K of the reanalysis's temperature in the
      annual mean and in July; every threshold of M4-60 met; the charts
      and maps in `out/M4-69/` viewed and described.
- [x] The cause recorded: the model's budget and temperature by height
      over Antarctica and Greenland before and after, and the law at the
      observed surface against the reanalysis.
- [x] The emission of an ice sheet's surface in every sub-step and in the
      budget's diagnostic, cited; the tests above pass; `k`, `α_sheet`
      and `A` within their approved ranges.
- [x] M4-70 added as a draft; notes in M4-63; `CHANGELOG.md` (Changed,
      World-breaking); the design's 気温 row and 較正 section.
- [x] `mise run ci` passes.

## Verification

```sh
cargo run --release -p kuniumi-cli -- calibrate --data data/earth --out out/M4-69/40k
mise exec -- python tools/calibrate_search.py --config tools/calibrate_search.json \
    --score out/M4-69/40k/report.txt
```

Look at `out/M4-69/40k/zonal_budget_{annual,january,july}.png` and
`temperature_annual_difference.png`.

## Result

The owner chose option 1 of the refinement (2026-12-12): the ice sheets
emit Budyko's law at the surface they report, `k` and `A` tuned again
within their approved ranges, the target above, world-breaking, the
Arctic unchanged (M4-70 and a note in M4-63); and, when the coldest
corners of the bounds tests did not settle, the ramp of "The cold
corners" (above).

### What was done

- The emission of an ice sheet's surface (`energy_balance`, module
  documentation "Ice sheets", "Time stepping", "The step's snow and sea
  ice" and "Limitations"): `EnergyBalance::inversion_emission_w_m2`
  (crate), `r B I` of each cell at the sub-step's start, with `I`
  `EnergyBalanceParams::ice_sheet_inversion_k` of its snow cover,
  absorbed sunlight and column emission, and `r`
  `EnergyBalanceParams::ice_sheet_emission_share` of its sea-level
  temperature (1 from `ICE_SHEET_EMISSION_FULL_K` = 240 K, 0 at
  `ICE_SHEET_EMISSION_NONE_K` = 230 K; `None` without ice sheets or with
  `k` = 0). The energy balance's sub-step (`substep_from`), the single
  layer's sea surface (`step`) and the two layers' (`step_two_layer`, land
  rows) add `a r B I` to their right-hand side and their budgets emit
  `A + B (T' − T₀) − r B I`. The balance step, the warm start, the frozen
  seas' sub-steps and `month_surface_temperature_k` are unchanged.
- The tuned constants: `SeaSurfaceParams::EARTH_ICE_SHEET_INVERSION_K_M`
  6.5 K/km (4.5) and `EARTH_OLR_AT_FREEZING_W_M2` 209.0 W/m² (208.25),
  `α_sheet` 0.72 kept.
- `kuniumi calibrate`: `model_budget` takes the reported surface
  temperatures too and emits `A + B (T − r I − T₀)` with
  `I = (T − Γ z) − T_s`; the module documentation and the report's
  comment.
- Documents: the design's 気温 row and 較正 section, `CHANGELOG.md`
  (Changed, World-breaking), `tools/README.md` and the description of
  `tools/calibrate_search.json`, M4-70 (draft) in `docs/tickets/README.md`,
  notes in M4-63 and M4-67, the bounds tests' record in `lib.rs`, the sea
  surface's equations and "Calibration".
- Tests (written first; they failed to compile, or failed, before the
  implementation): `energy_balance::tests::an_ice_sheet_emits_as_its_reported_surface`
  (a sub-step of the octahedron without diffusion by hand, within
  10⁻⁶ K; the budget's emission the law at the surface),
  `an_ice_sheet_emits_its_surface_only_within_the_law_s_range` (the ramp
  by hand), `energy_is_conserved_under_ice_sheets` (the cut acts, up to
  more than 0.1 W/m² of the global emission, and the budget closes);
  `sea_surface::tests::the_budget_closes_in_every_substep` (the single
  layer's 48 sub-steps with an ice sheet's cut, the budget within
  10⁻⁵ W/m²); `stage_tests::ice_sheets_cool_the_coupled_state_s_plateau`
  (the plateau's column colder under the albedo, 4.59 K warmer with the
  inversion's emission than with `k` = 0, which it was bit for bit
  before, and its annual emission 149.14 W/m² against 169.32; the last
  two asserted since review round 1); `calibrate::tests::the_model_budget_is_that_of_the_energy_balance_by_hand`
  (a reported surface `k` K below the column in month `k`, and a column at
  236.15 K, `r` = 0.615) and `the_model_budget_needs_one_value_per_cell`.
  `sea_surface::tests::a_substep_matches_the_jacobi_solver`, whose hand
  system of a July sub-step failed with the cut (the southern ice sheets
  in the dark), takes it on its right-hand side; the hot water worlds'
  test takes corner 112 at seed 12 (Evidence 5).

### Deviations from the plan

- The ramp `r` (230–240 K), not in the approved plan: the approved
  emission left the bounds tests' coldest corners unsettled; the owner
  chose it ("The cold corners").
- `α_sheet` stayed 0.72 and `k` and `A` were tuned on 40,000 cells by
  `--set` runs, as the refined plan said; the 10,000-cell search's corner
  did not carry over.
- `A` is 209.0 W/m², not the 208.75 of the refinement's example, which
  scores nearly the same but leaves two hot water worlds unsettled at
  seed 1.
- The stage test checks the albedo's cooling of the column and the
  inversion's warming separately (the column under both is now only a
  little colder than without the ice sheets).
- `sea_surface::tests::year_budget` counts the sub-steps with an ice
  sheet's cut (not planned), so that the sea surface's budget test is
  seen to cover it.
- The hand sub-step is checked within 10⁻⁶ K, not 10⁻¹², and the other
  cells against the model with `k` = 0 within 10⁻⁶ K, not bit for bit:
  the conjugate gradient's tolerance of 10⁻¹⁰ (relative) bounds the solved
  step, as in `a_cell_alone_freezes_and_melts_with_its_latent_heat`. The
  CLI's hand budget puts the inversion `k` K below the column in month
  `k` (and a column at 236.15 K in July for the ramp) rather than one
  cell 10 K below.

### Evidence

1. The target on 40,000 cells (seed 1; `kuniumi calibrate --data
   data/earth --out out/M4-69/40k` without overrides, 2 min 39 s; energy
   balance 13 years, coupled loop 20, moisture 4, no warning), model −
   reanalysis (`out/M4-69/compare.py`):

   | Band | Emission annual | Emission July | Transport annual | T annual | T July |
   | --- | --- | --- | --- | --- | --- |
   | 87.5° S | +21.1 → +0.4 | +27.5 → +0.5 | +30.4 → +9.6 | −1.0 → −2.4 | −3.4 → −4.9 |
   | 82.5° S | +16.5 → +4.0 | +23.1 → +6.7 | +16.8 → +2.9 | +2.9 → +2.6 | +1.5 → +1.5 |
   | 77.5° S | +17.8 → +5.6 | +24.7 → +8.6 | +17.8 → +4.4 | +3.6 → +3.1 | +3.1 → +2.8 |
   | 72.5° S | +12.7 → +5.5 | +17.3 → +7.6 | +11.6 → +3.3 | +2.6 → +2.5 | +2.2 → +2.3 |
   | 67.5° S | (+5.9 → +6.8) | (+7.8 → +9.2) | (−2.0 → −2.3) | +2.2 → +3.0 | +1.7 → +3.1 |

   Every band within the target (emission ±8 W/m² annual, ±10 in July,
   transport ±10 annual, temperature ±6 K annual and July). M4-60's
   thresholds (`tools/calibrate_search.py --score`; before → after,
   threshold): temperature RMS annual 1.525 → 1.685 (2.5), January
   1.839 → 2.011 (2.5), July 2.118 → 2.265 (3.0), land 2.775 → 2.998
   (5.0), global mean +0.118 → −0.037 K (0.5); precipitation RMS
   1.125 → 1.115, 1.018 → 0.993, 1.179 → 1.183 (1.5), land 1.140 → 1.119
   (1.2), global 0.0 → −0.9 % (10 %); M4-60's objective 4.32 → 4.53. The
   global budget closes as before (`ASR − OLR` +0.237 W/m²).
2. The cause, before and after (the dumps of `out/M4-69/explore1.patch`,
   `out/M4-69/x/dump-base.txt` and `dump-final.txt`, the latter of the
   prototype at the final `k` and `A`, whose report is the
   implementation's line for line without the ramp; `byheight.py`,
   `summary.py`, `budyko.py`). Antarctica by height, annual emission
   error (W/m²) before → after: 1–1.5 km +9.6 → +6.5, 1.5–2 km +11.6 →
   −0.5, 2–2.5 km +18.8 → +1.3, 2.5–3 km +25.2 → +3.4, 3–3.5 km +33.4 →
   +7.1, 3.5–4 km +38.3 → +8.0, 4–4.5 km +40.2 → +8.3; the reported
   surface −1.0 to −4.2 K above 1.5 km (−2.0 to +0.7 before), the
   inversion 8.0–18.6 K there (5.7–13.4 before). The ice sheet above
   1.5 km: annual T +0.2 → −1.4 K, emission +25.1 → +3.8 W/m²,
   transport +39.1 → +17.5 W/m²; July emission +33.2 → +4.8 W/m². The
   model's emission is now the law at its reported surface (`budyko.py`:
   the two columns equal), and the law at the reanalysis's own 2 m
   temperature gives the reanalysis's emission within −2.2 to +4.7 W/m²
   in the four bands (the refinement). Greenland above 1.5 km: annual T
   −10.3 → −13.5 K, emission +1.9 → −18.8 W/m², January T −15.6 → −20.1
   K (recorded in M4-63). The Arctic bands' annual emission 72.5–77.5° N
   1.7–1.9 W/m² lower (Greenland), January 2.6–2.8 W/m² lower; July's
   absorption unchanged (M4-70). The inversion reaches its 25 K cap on
   nine Antarctic cells of 3.9–4.0 km at 80–82° S; 17.0 K in July at
   85–90° S (11.8 before; observed above 20 K).
3. The parameters and their tuning: `k` 6.5 K/km within 0–7.5 K/km and
   `A` 209.0 W/m² within 202–212 (both the approved ranges, cited in their
   constants), `α_sheet` 0.72 within 0.65–0.75. The 40,000-cell runs of
   the implementation (`out/M4-69/tune/`, `impl-t8`; `t9` the prototype,
   the same line for line; `out/M4-69/mdtable2.py`; target as above,
   objective M4-60's):

   | Run | `A`, `α_sheet`, `k` | Emission, annual | July | Transport, annual | T, annual | T, July | Scores (K) | Global (K) | Objective | Target |
   | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
   | `a8875_k60` | 208.75, 0.72, 6.0 | +2.3 to +6.8 | +3.0 to +10.3 | +4.0 to +11.4 | −1.4 to +3.7 | −3.6 to +3.7 | 1.693 / 1.930 / 2.295 / 2.922 | +0.118 | 4.5446 | missed |
   | `t9` | 208.75, 0.72, 6.5 | +0.7 to +6.0 | +1.0 to +9.2 | +3.0 to +9.9 | −2.2 to +3.3 | −4.6 to +3.6 | 1.691 / 1.938 / 2.305 / 2.895 | +0.130 | 4.5596 | met |
   | `a8875_k65_al74` | 208.75, 0.74, 6.5 | −0.9 to +4.7 | +0.3 to +8.3 | +4.7 to +11.8 | −2.9 to +3.0 | −4.9 to +3.1 | 1.636 / 1.966 / 2.250 / 2.886 | +0.053 | 4.4596 | missed |
   | `impl-t8` | 208.75, 0.72, 7.0 | −0.9 to +5.3 | −1.0 to +8.2 | +2.1 to +8.3 | −2.9 to +3.4 | −5.5 to +3.7 | 1.692 / 1.948 / 2.317 / 2.877 | +0.142 | 4.5828 | met |
   | `a9000_k65` | 209.0, 0.72, 6.5 | +0.4 to +5.6 | +0.5 to +8.6 | +2.9 to +9.6 | −2.4 to +3.1 | −4.9 to +3.1 | 1.685 / 2.011 / 2.265 / 2.998 | −0.037 | 4.5267 | met |
   | `a9000_k70` | 209.0, 0.72, 7.0 | −1.1 to +5.0 | −1.5 to +7.6 | +2.0 to +8.0 | −3.2 to +3.1 | −5.9 to +3.2 | 1.686 / 2.019 / 2.276 / 2.984 | −0.025 | 4.5304 | met |
   | `a9025_k65` | 209.25, 0.72, 6.5 | +0.2 to +5.3 | −0.0 to +7.9 | +2.8 to +9.4 | −2.7 to +2.8 | −5.3 to +2.7 | 1.698 / 2.098 / 2.243 / 3.109 | −0.205 | 4.7663 | met |

   Among the runs that meet the target, `A` 209.0 and `k` 6.5 score best
   (4.527; 4.530 at 7.0 K/km, whose 87.5° S July is −5.9 K, near the
   target's −6). The prototype's 10,000-cell search
   (`out/M4-69/search-e1.log`) had ended at `α_sheet` 0.655, which absorbs
   10–13 W/m² too much on the plateau on 40,000 cells (the refinement's
   table, `t5`, `t6`). The implementation reproduces the prototype: at
   `A` 208.75 and `k` 7.0 its report is the prototype's (`t8`) line for
   line, and at the final values the dump run's (`out/M4-69/x/final`)
   that of `out/M4-69/tune/a9000_k65`.
4. The bounds (the scratch scan `out/M4-69/m4_69_scan.rs`, from M4-62's,
   run as an example of `kuniumi-sim` and removed; `out/M4-69/scan/`):
   the 135 planets at seeds 1 to 3 on 1,000 cells all settle in every
   model with the ramp (`bounds-ramp.tsv`; 1,417, 1,353 and 1,342 years
   of coupled loop summed against `main`'s 1,434, 1,348 and 1,269, corner
   112 at seed 1 newly settled in 90 years, Earth's in 13, 14 and 14),
   every value finite, no warning; without the ramp corner 68 at seeds 1
   to 3 and corner 70 at seed 3 did not (`bounds.tsv`). The hot water
   corners 112–115 at seeds 1 to 3 settle at `A` 209.0 (corners 112 and
   114 at seed 1 do not at 208.75, `hot-a*.tsv`). Corners 112–127 at seeds
   1 to 10 (`cli-a209.0-k6.5.tsv`, no ice sheet on them): two loops not
   periodic after 100 years, corner 112 at seed 8 (0.93 K in its 100th
   year; the CLI's warnings test keeps it) and corner 114 at seed 5. Off
   the box (`offbox-ramp.tsv`, M4-38's 864 planets): 19 not periodic (18
   on `main`): corner 16 at 0°, e = 0.6, seed 3 and corner 48 at 0°,
   e = 0.0167, seed 1 newly, corner 16 at 0°, e = 0.3, seed 8 newly
   settled; every value finite (recorded with the owner's choice).
   On 10,000 cells (`hot10k-112-113.tsv`, `hot10k-114.tsv`; 11 min 37 s
   for corner 114 with six threads) 19 of the 36 loops of corners
   112–114 at seeds 1 to 12 are not periodic after 100 years (23 on
   `main`): corner 112 at seeds 2, 3, 5, 6 and 8–11, corner 113 at seeds
   10 and 12, corner 114 at every seed but 4, 6 and 9 (last changes
   0.0043 to 2.16 K), every value finite, the others settling in 41 to 99
   years (recorded in M4-67).
5. The tests of the world-breaking change (release, `out/M4-69/tests-release-1.log`,
   `-2.log`; debug for the 10,000-cell bound, `tests-debug-1.log`): the
   generated world's calibration (`earth_is_calibrated_with_its_coupled_climate`;
   40,000 cells 287.185 → 286.827 K, `P₂` −28.295 → −28.423 K, worst band
   2.61 → 2.64 K, 0.965 → 0.947 m/yr, 27.39 → 26.83 kg/m²; 10,000 cells
   288.033 → 287.558 K; the bounds 286.8 ± 0.3 K, −28.4 ± 0.5 K and
   287.6 ± 0.5 K, the margins of M4-61); the bounds tests at seed 3 (every loop settles, the
   lists empty); the other generated-world tests pass with their bounds;
   `the_hot_water_worlds_settle_on_finer_grids` takes corner 112 at seed
   12 (42 years) in place of corner 113 at seed 4 (74 now), corners 57
   and 59 in 14 and 12 years, corner 112 at seed 4 in 41;
   `sea_surface::tests::a_substep_matches_the_jacobi_solver` with the cut
   on its right-hand side; the CLI's warnings test as before (corner 112
   at seed 8 still warns).
6. The golden values recorded again only after every other test passed
   (release, `tests-release-1.log` then `-2.log`, and the debug
   calibration) and the generated world's maps were viewed
   (`kuniumi generate --seed 1 --cells 40000 --out out/M4-69/world`, 3 min
   6 s, no warning; `temperature_annual.png` against `out/M4-62/world`:
   the same pattern, a little cooler with the larger `A`, the high ranges
   as dark as before): the coupled mixed layer 0xCA77_9857_2D1F_97C2 (20
   years), the sea surface 0xD4D2_D9ED_97D1_C678 (14), the moisture
   0xA1D6_5D34_056E_83E2 (4), the stage's 30 fields and the CLI's 30
   climate fields (its 16 others unchanged); the golden tests pass in
   release (`tests-golden.log`). The images of the final calibration
   (`out/M4-69/40k/`, viewed): `zonal_budget_annual.png` the model's
   emission (light red) on the reanalysis's (grey) at the south pole,
   where it lay well above it before (`out/M4-68/40k-final`); the Arctic
   end below the grey as before; `zonal_budget_july.png` the Antarctic
   night's emission on the reanalysis's, the Arctic summer's absorption
   above it as before (M4-70); `temperature_annual_difference.png` as
   M4-62's, the plateau white to light blue, the ice shelves and the
   ring of sea ice red, Greenland deep blue; `zonal_temperature_july.png`
   the model on the reanalysis within a few kelvin, 4.9 K below it at the
   south pole.
7. `mise run ci` passed on the final tree (`a246519`, the review's
   fixes; only this line written after it): exit 0, 37 min 20 s with
   `RUST_TEST_THREADS=12` for the machine's memory
   (`out/M4-69/ci2.log`): fmt, clippy, rustdoc, the browser build's
   lints, 2,685 tests in debug and release (0 failed), MSRV 1.85.0,
   cargo-deny (advisories, bans, licences, sources ok). Before the
   review on `17eff0c` the same (38 min 33 s, `ci1.log`), and the
   reviewer's own run on it.

### Review

One round. Round 1 (a new `ticket-reviewer`; it reran `mise run ci`, the
40,000-cell calibration and the generated world, byte-identical, and
recomputed the bands, the scans' counts and the by-height errors):
APPROVE with four minor findings and four nits, all taken but one nit:

- R1-1 (minor): the design's 気温 row still gave M4-62's inversion
  (18 K, Karakoram 24.5 K below the cap): now both, the cap reached on
  nine Antarctic cells and 35 K on the Karakoram at 6.5 K/km.
- R1-2 (minor): `month_surface_temperature_k`'s doc and the report's
  comment did not name the ramp: both now say `r I` (240 K, 230 K).
- R1-3 (minor): inside the ramp the emission can still fall as the column
  warms where `I` exceeds 10 K (to −1.5 `B` at the cap): stated in
  "Ice sheets" and the constant's doc, with why it is accepted (a 10 K
  window, explicit as the snow's ramp, every bound planet settling).
- R1-4 (minor): the plan's "its emission lower" was not asserted: the
  plateau test now checks the plateau's annual emission (149.14 W/m²
  against 169.32 without the inversion) and the column's warming above
  2 K (4.59 K; 0.5 before).
- R1-5 (nit): corner 113 at seed 4 no longer in the finer-grid test: not
  taken, its 74 years on 10,000 cells would add a minute to every
  release run; it is recorded in the test, M4-67 and the scans, as M4-62
  did.
- R1-6 (nit): 27–45 W/m² at 186–195 K, not 30–45.
- R1-7 (nit): the long comment lines rewrapped (coupling test, M4-67's
  note).
- R1-8 (nit): the `Crates:` line names the tests, golden values and
  `lib.rs`.

### Follow-ups

- M4-70 (draft): the perennial sea ice of the Arctic.
- Recorded in existing drafts: the Arctic's January emission and
  Greenland's further cooling in M4-63; the unsettled hot water worlds and
  off-box planets that moved with `A` in M4-67.

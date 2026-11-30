# M4-48 Earth's coupled loop with the Ekman overturning on finer grids

- Status: draft
- Milestone: M4
- Depends on: M4-45
- Crates: kuniumi-sim (stages/climate: sea_surface, sea_surface/overturning, coupling)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

Earth's coupled loop with the Ekman overturning settles on the finer grids
of generated worlds (160,000 cells and the default 650,000), as it does on
10,000 and 40,000, so that the Climate stage can take the overturning
(M4-49).

## Scope

Found by M4-43's implementation (the owner's decisions, 2026-11-30; M4-43's
"The finding on finer grids" and Result give the numbers): with the
overturning in the stage's sea surface (`SeaSurfaceParams::earth()` with
`ekman_overturning` on, M4-40's `A` = 203.0 W/m² and `D⊕` = 0.400
W m⁻² K⁻¹), Earth's coupled loop (seed 1) settles in 46 years on 10,000
cells and 56 on 40,000, never relaxed, but on 160,000 cells it is not
periodic after its 100 years (5,854 s against 994 s and 19 years without
the overturning): its largest change stays at 15–26 K a year and its
residual at 7–12 K from year 3 to year 100 (23.9 and 10.2 K in the last),
the residual never reversing after year 2, so the loop is never relaxed or
accelerated, while its upwelling rises from 169 Sv in year 1 to
456–524 Sv in years 3 to 100 (on 40,000 cells 108 to 182 Sv, the residual
falling overall, with single-year rises, to 0.11 K in year 19). The trace
is `out/M4-43/branch/logs/trace_earth160k.txt` (M4-45's probe with its
hooks, the same loop). On 160,000 cells Earth's grid
resolves the equatorial frictional layer (`r = r_E`, M4-45), as it does on
40,000; the same behaviour as corners 57 and 59 on 10,000 cells (M4-46).

In:
- Why Earth's loop does not settle on finer grids: where its changes lie
  (the equator, the coasts, the frozen seas), how the upwelling grows with
  the resolution (10,000, 40,000, 80,000, 160,000 cells), whether `A` and
  `D` matter (M4-37's against M4-40's), and the coupling's modes
  (circulation, upwelling, deep water).
- A remedy within the design (for example in the overturning's transport
  on fine grids, in the drive's smoothing, or in the loop's relaxation and
  acceleration of a loop whose residual does not reverse), measured on
  Earth on 10,000 to 160,000 cells (650,000 once at least), and on the
  bounds tests' planets at seeds 1 to 3, which must keep settling.
- The model with the overturning as an option, as now: the Climate stage
  takes it in M4-49.

Out:
- The Climate stage with the overturning, `A` and `D` fitted again: M4-49.
- The hot water worlds on finer grids: M4-46 (the two may share a cause).
- The slow mode of Earth's loop on 10,000 and 40,000 cells: M4-47.

## Implementation notes

To be refined from M4-43's findings. M4-43's scratch tools are in the
git-ignored `out/M4-43/` (`branch/sync.sh` builds the implementation's
branch with the timing, memory and render probes; M4-45's prototype in
`out/M4-45/proto/` traces a loop year by year with `PROTO_TRACE`).

## Acceptance criteria

- [ ] Earth's coupled loop with the overturning (seed 1, M4-40's `A` and
      `D`) settles on 10,000, 40,000 and 160,000 cells within `MAX_YEARS`,
      and on 650,000 cells at least once (measured), every value finite.
- [ ] Every planet of the bounds tests settles at seeds 1 to 3 with the
      overturning, as since M4-45.
- [ ] With the remedy, Earth's coupled state with the overturning still
      meets M4-36's criteria on 40,000 and 160,000 cells: the large ocean's
      equator at least 2 K colder than its 5–10° N and S, the ocean's
      northward transport at least 1.3 PW at 10°, 15° and 20° N and as large
      southwards at 10–20° S (M4-43's implementation on 40,000 cells: 5.44
      and 6.33 K, 1.73–1.90 and 2.01–2.15 PW).
- [ ] Without the overturning nothing changes (every golden value).
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim coupling
```

## Result

_(filled in when the ticket is implemented)_

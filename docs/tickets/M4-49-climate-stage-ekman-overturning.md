# M4-49 The Climate stage with the Ekman overturning

- Status: draft
- Milestone: M4
- Depends on: M4-48
- Crates: kuniumi-sim (stages/climate: sea_surface, coupling, the stage's documentation, test_worlds and the tests of sea_surface, sea_surface/overturning, sea_surface/two_layer, coupling, moisture and the stage; the bounds tests' documentation in lib.rs), kuniumi-cli (tests: golden values, the warnings test's planet)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ; 気候モデル / 較正：地球を正解として使う
- Decisions: D-08, D-22

## Goal

The Climate stage runs the sea surface with the Ekman overturning of M4-36,
stabilised by M4-42, M4-44, M4-45 and M4-48, so that generated worlds have
its tropical ocean heat transport and cold equatorial band, with `A` and
`D` fitted again on its coupled state.

## Scope

M4-43's scope before the owner split it (2026-11-30; M4-43's "The owner's
decision on the mechanics"): M4-43 implemented it on a branch and found
Earth's coupled loop not periodic on 160,000 cells; the owner held the
integration until M4-48 makes that loop settle, and M4-43 landed as the
record of its findings. This ticket takes the overturning into the stage.

In: M4-43's "Scope" before the split (its implementation notes, "The plan
of the implementation (now M4-49's)", and its criteria before the split),
with the owner's decisions recorded in M4-43:
- the five bounds raised to what they measure, with a margin (Earth's loop
  within 70 years in both tests; the loop to 10⁻⁵ K relaxed only in the
  year it settles; the sea surface with the energy balance's winds within
  1 K of the mean, 4 K of `P₂` and 8 K in every band, debug 3 K and 1 K of
  the energy balance alone; the slow sea surfaces within 50 years; M4-44's
  hot water worlds within 95 years), and the frozen sub-step's precision
  bound 3 × 10⁻⁶ K;
- the stage's timing on 10,000, 40,000 and 160,000 cells, Earth's loop now
  settling on 160,000 (M4-48).

Out:
- The warm pool (M4-41), the hot water worlds on finer grids (M4-46), the
  slow mode of Earth's loop (M4-47).

## Implementation notes

**The implementation exists.** M4-43's branch at f092514 is kept as the
local branch `ticket/M4-49-climate-stage-ekman-overturning` (commits
0257078 to f092514 over M4-43's refine and decision commits): the
parameters (`earth()` with the overturning, `single_layer()` without it,
`A` = 203.0 W/m² and `D⊕` = 0.400 W m⁻² K⁻¹), the tests (`coastal()` and
its shared runs, the merges, the owner's bounds, the scenario tests moved
and each checked by its mutant), the golden values recorded on M4-45's
model, the documents (`sea_surface`, `coupling`, `climate.rs`, `lib.rs`,
`docs/design-ja.md`, `CHANGELOG.md`) and M4-43's ticket with its Result.
Resume it (the `implement-ticket` skill, phase 0): rebase it onto `main`
after M4-48 (its ticket file, M4-43's record and the README rows conflict:
keep `main`'s M4-43 and take this ticket's file; M4-47 is on `main`), then
measure again whatever M4-48 changes: the fit (refit `A` and `D` if the
coupled state moves off M4-17's targets), the tests' numbers and bounds,
the scenario tests and their mutants (`out/M4-43/mutants/sync.sh`), the
golden values (after the tests and the maps), the maps and the timing
(`out/M4-43/branch/sync.sh`: `render_m4_43`, `timing_m4_43`,
`memory_m4_43`), and the bounds planets' scan.

On resuming, the branch's references to "ticket M4-43" as the ticket in
which the Climate stage takes the overturning (about 100 added lines: code
and test comments, the golden values' records, the M4-43 entries of
`CHANGELOG.md`'s Changed and World-breaking sections, the design document)
become M4-49, M4-43 staying only where its findings are cited; its
`docs/tickets/M4-47-…` (depending on M4-43 there) yields to `main`'s.

**Until M4-48 lands, mind the kept branch** (the review of M4-43): it
matches `ticket/<ID>-*`, so an `implement-all-tickets` run whose target
includes M4-49 resumes it first and stops on its unmet dependency (M4-48),
and a run whose target excludes M4-49 stops at its preflight and asks.
Start M4-48 explicitly (`/implement-ticket M4-48`), or answer the
preflight's question by going on with M4-48 and leaving this branch.

## Acceptance criteria

M4-43's criteria before the split ("The criteria of the implementation"),
with:
- [ ] Earth's coupled loop in the stage settles on 160,000 cells (seed 1)
      within `MAX_YEARS`, the stage's timing on 10,000, 40,000 and 160,000
      cells recorded against `main`.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim climate
cargo test --release -p kuniumi-sim bounds
cargo test --release -p kuniumi-cli generate
```

## Result

_(filled in when the ticket is implemented)_

# Tickets

The work, as tickets of one commit each (D-20). A ticket is implemented with
the `implement-ticket` skill: it refines the ticket if needed, implements it on
a local branch, runs `mise run ci`, loops with the independent
`ticket-reviewer` subagent until it approves, and squashes the work into one
commit on the local `main` (D-21). `implement-all-tickets` runs tickets in the
order below, one after another, each in a fresh `ticket-implementer` subagent.

## Format

Every ticket starts with the same header lines:

| Line | Content |
| --- | --- |
| `- Status:` | `draft`, `ready`, `blocked` or `done` (see below) |
| `- Milestone:` | `M1` … `M8`, or `MV` for the viewer |
| `- Depends on:` | ticket IDs that must be `done` first, or `none` |
| `- Crates:` | crates the ticket touches or creates |
| `- Design:` | sections of `docs/design-ja.md` (`section / subsection`, `;`-separated) |
| `- Decisions:` | entries of `docs/decisions.md` (`D-NN`), or `none` |

Then: Goal, Scope, Implementation notes (required for `draft`), Acceptance
criteria (the last one is always "`mise run ci` passes."), Verification and
Result. Copy [TEMPLATE.md](TEMPLATE.md) for new tickets.

## Status

The status of a ticket lives in one place only: its `- Status:` line.

| Status | Meaning |
| --- | --- |
| `draft` | Goal and acceptance criteria are set; the plan is not. It is refined just before implementation, and the owner approves the plan before coding. |
| `ready` | Detailed enough to implement directly. |
| `blocked` | Waiting on a decision; the reason is written in the ticket. |
| `done` | On `main`; set in the ticket's own commit. |

Work in progress is visible as a local `ticket/<id>-*` branch.

```sh
grep -H "^- Status:" docs/tickets/M*.md
```

## Order

Tickets are listed in the recommended order. The next ticket is the first one
that is `ready` or `draft` and whose dependencies are all `done`. Tickets of
M1–M3 and MV-01 are `ready`, except follow-ups found along the way (such as
M3-06) and parts split off (such as M3-07 and M3-08); the rest are `draft`,
because they are best planned once the code they build on exists.

### M1 — Spherical grid and map rendering

| ID | Title | Depends on |
| --- | --- | --- |
| [M1-01](M1-01-det-math.md) | Deterministic math functions via libm | — |
| [M1-02](M1-02-sphere-coordinates.md) | Spherical coordinates, rotations and distances | M1-01 |
| [M1-03](M1-03-exact-orient3d.md) | Exact orient3d predicate | M1-01, M1-02 |
| [M1-04](M1-04-fibonacci-points.md) | Jittered Fibonacci point set | M1-02 |
| [M1-05](M1-05-spherical-delaunay.md) | Spherical Delaunay triangulation | M1-03, M1-04 |
| [M1-06](M1-06-voronoi-grid.md) | Voronoi dual and `SphereGrid::fibonacci` | M1-05 |
| [M1-07](M1-07-nearest-cell.md) | Nearest-cell lookup | M1-06 |
| [M1-08](M1-08-render-maps.md) | Colour maps and map rendering | M1-07 |
| [M1-09](M1-09-cli-grid.md) | Grid stage, `kuniumi grid` and golden tests | M1-08 |
| [M1-10](M1-10-exact-operations.md) | Exact operations in the determinism rules | — |
| [M1-11](M1-11-jitter-cell-shape.md) | Default jitter and the spread of cell areas | M1-06 |
| [M1-12](M1-12-survey-slope-test.md) | Slope normalisation test of the jitter survey | M1-11 |
| [M1-13](M1-13-validate-linear-time.md) | Grid validation in linear time for any input | MV-01 |
| [M1-14](M1-14-simple-rings.md) | Rings that turn once around their cell | M1-13 |
| [M1-15](M1-15-rings-form-one-sphere.md) | Rings that fit together into one sphere | M1-14 |

### M2 — One-shot plates and initial relief

| ID | Title | Depends on |
| --- | --- | --- |
| [M2-01](M2-01-pipeline-output.md) | Pipeline runner and world output | M1-09 |
| [M2-02](M2-02-plate-partition.md) | Plate partition and Euler poles | M2-01 |
| [M2-03](M2-03-continents-boundaries.md) | Continents and boundary classification | M2-02 |
| [M2-04](M2-04-one-shot-crust.md) | One-shot crust thickness, age and uplift | M2-03 |
| [M2-11](M2-11-ocean-age-margins-sea-level.md) | Ocean-floor age, passive margins and sea level | M2-04 |
| [M2-05](M2-05-isostasy-sea-level.md) | Elevation from crust and sea level | M2-04, M2-11 |
| [M2-06](M2-06-hypsometry-metrics.md) | Land fraction and hypsometry metrics | M2-05 |
| [M2-07](M2-07-settings-files.md) | Planet and generation settings from TOML files | M2-01 |
| [M2-08](M2-08-planet-param-bounds.md) | Physical bounds for the planet parameters | — |
| [M2-09](M2-09-rustdoc-warnings.md) | Rustdoc warnings | — |
| [M2-10](M2-10-enclosed-ocean-pockets.md) | Oceanic pockets enclosed by continents | M2-03 |
| [M2-12](M2-12-ridgeless-ocean-floor.md) | Ocean floor of plates without a ridge | M2-11 |
| [M2-13](M2-13-slow-ridge-seams.md) | Age steps around very slow ridge cells | M2-11 |
| [M2-14](M2-14-elevation-maps.md) | Elevation maps of `surface_height` in world directories | M2-05 |
| [M2-15](M2-15-chart-metrics-extremes.md) | Extreme inputs of the chart and the metrics | M2-06 |
| [M2-16](M2-16-workspace-lists.md) | Crate lists of the decisions and the design | M2-07 |
| [M2-17](M2-17-deep-water-worlds.md) | Sea level of deep water worlds | M2-08 |
| [M2-18](M2-18-histogram-span.md) | Elevation spans beyond the histogram in world directories | M2-15 |
| [M2-19](M2-19-reserved-field-names.md) | Field names that collide with the files of a world directory | MV-01 |

### MV — Viewer

Placed after M2 so there is relief to look at; it can also be worked on in
parallel with later milestones.

| ID | Title | Depends on |
| --- | --- | --- |
| [MV-01](MV-01-world-reader.md) | Read world directories back | M2-01 |
| [MV-02](MV-02-native-viewer.md) | Native globe viewer | MV-01, M2-06 |
| [MV-04](MV-04-cell-inspection.md) | Cell picking in the viewer | MV-02 |
| [MV-06](MV-06-cell-panel.md) | On-screen cell panel in the viewer | MV-04 |
| [MV-05](MV-05-relief-bound.md) | Relief exaggeration bounded by the deepest point | MV-02 |
| [MV-03](MV-03-web-viewer.md) | Viewer in the browser | MV-02, MV-04, MV-06 |
| [MV-07](MV-07-panel-height.md) | Panel height bounded by the window | MV-06 |

### M3 — Erosion and drainage

| ID | Title | Depends on |
| --- | --- | --- |
| [M3-01](M3-01-drainage-graph.md) | Drainage graph: receivers, stack, accumulation | M2-05 |
| [M3-02](M3-02-depression-routing.md) | Depression routing (Priority-Flood) | M3-01 |
| [M3-03](M3-03-stream-power.md) | Implicit stream-power erosion with uplift | M3-02 |
| [M3-04](M3-04-hillslope-diffusion.md) | Hillslope diffusion | M3-03 |
| [M3-07](M3-07-erosion-settings.md) | Erosion settings in `Settings`, `world.json` and settings files | M3-03, M3-04 |
| [M3-05](M3-05-erosion-stage.md) | Erosion stage and river maps | M3-04, M3-07, M2-06 |
| [M3-08](M3-08-drainage-metrics.md) | Drainage metrics: Hack's law and area exceedance | M3-05 |
| [M3-06](M3-06-convergent-flats.md) | Convergent flow across flats | M3-05, M3-08 |

### M4 — Climate

| ID | Title | Depends on |
| --- | --- | --- |
| [M4-01](M4-01-insolation.md) | Insolation by latitude and month | M2-01 |
| [M4-02](M4-02-energy-balance.md) | Energy-balance temperature model | M4-01 |
| [M4-03](M4-03-pressure-winds.md) | Pressure belts and surface winds | M4-02 |
| [M4-04](M4-04-ocean-gyres.md) | Ocean basins and wind-driven gyres | M4-03 |
| [M4-05](M4-05-sst-upwelling.md) | Sea-surface temperature transport and upwelling | M4-04 |
| [M4-06](M4-06-moisture-precipitation.md) | Moisture, precipitation and rain shadows | M4-05 |
| [M4-09](M4-09-climate-cost.md) | Multigrid for the climate model at 650,000 cells | M4-02 |
| [M4-14](M4-14-moisture-advection-cost.md) | The moisture's advection at 650,000 cells | M4-09 |
| [M4-07](M4-07-climate-stage.md) | Climate stage and monthly outputs | M4-06, M4-09, M4-14 |
| [M4-16](M4-16-stage-warnings.md) | Warnings of the stages in the world: an unconverged climate | M4-07 |
| [M4-15](M4-15-periodic-state-solver.md) | The periodic state of slowly converging planets | M4-09 |
| [M4-17](M4-17-coupled-climate.md) | The coupled periodic state of temperature, winds and currents | M4-07 |
| [M4-20](M4-20-extreme-coupled-climate.md) | The coupled climate of the extreme planets | M4-17 |
| [M4-21](M4-21-continuous-thermal-equator.md) | A continuous thermal equator | M4-20 |
| [M4-22](M4-22-dry-planet-moisture.md) | The periodic state of the moisture of the dry planets | M4-21 |
| [M4-23](M4-23-dry-planet-moisture-fine-grids.md) | The moisture of the dry planets on fine grids | M4-22 |
| [M4-10](M4-10-zenith-albedo.md) | Albedo by the solar zenith angle | M4-02 |
| [M4-24](M4-24-cycling-balance-step.md) | A balance step that does not cycle on bistable cells | M4-10 |
| [M4-25](M4-25-ocean-solver.md) | A robust solve of the currents of an ocean over the whole sphere | M4-10 |
| [M4-26](M4-26-hottest-orbit-coupling.md) | The coupled climate of the hottest orbit of the bounds tests | M4-10 |
| [M4-27](M4-27-fast-ocean-preconditioner.md) | A preconditioner for the currents of fast-rotating water worlds on fine grids | M4-25 |
| [M4-11](M4-11-sea-ice.md) | Sea ice in the energy balance | M4-05 |
| [M4-28](M4-28-polar-winter-inversion.md) | The polar winter: a seasonal range closer to the observed | M4-11 |
| [M4-29](M4-29-sea-ice-balance-step.md) | The balance step on sea-ice cells | M4-11, M4-28 |
| [M4-30](M4-30-sea-ice-cost.md) | The cost of the sea ice | M4-29 |
| [M4-31](M4-31-thin-fast-planets-sea-ice.md) | The thin, fast planets under sea ice | M4-29 |
| [M4-32](M4-32-ice-edge-retreat.md) | The retreat of the ice edge: partial years of the frozen seas | M4-31 |
| [M4-33](M4-33-sea-surface-partial-years.md) | Partial years of the sea surface's frozen seas | M4-32 |
| [M4-34](M4-34-partial-years-cost.md) | The cost of the partial years where the frozen seas are strongly coupled | M4-32, M4-33 |
| [M4-12](M4-12-mixed-layer.md) | Sea-surface fronts: a mixed layer under the atmosphere | M4-05 |
| [M4-35](M4-35-climate-mixed-layer.md) | The coupled loop on the mixed layer | M4-12 |
| [M4-37](M4-37-climate-stage-mixed-layer.md) | The Climate stage on the mixed layer | M4-35 |
| [M4-38](M4-38-mixed-layer-frozen-seas.md) | The frozen seas of the mixed layer on thin, fast and cold planets | M4-37 |
| [M4-39](M4-39-partial-years-safeguard.md) | Partial years that do not settle | M4-38 |
| [M4-36](M4-36-cold-tongue.md) | The cold tongue: Ekman overturning and equatorial upwelling | M4-37 |
| [M4-40](M4-40-climate-stage-overturning.md) | The Ekman overturning in the Climate stage: the fit and the bounds planets | M4-36 |
| [M4-42](M4-42-overturning-water-worlds.md) | The sea surface's solver fallbacks on the hot, fast water worlds | M4-36 |
| [M4-44](M4-44-overturning-upwelled-water.md) | The Ekman overturning on the hot, fast water worlds: the upwelled water and the coupling | M4-42 |
| [M4-45](M4-45-overturning-planets-left.md) | The Ekman overturning on the hot, fast water worlds: the planets left | M4-44 |
| [M4-43](M4-43-climate-stage-ekman-overturning.md) | The Climate stage with the Ekman overturning: the implementation's findings | M4-45 |
| [M4-48](M4-48-overturning-earth-fine-grids.md) | Earth's coupled loop with the Ekman overturning on finer grids | M4-45 |
| [M4-49](M4-49-climate-stage-ekman-overturning.md) | The Climate stage with the Ekman overturning | M4-48 |
| [M4-41](M4-41-warm-pool.md) | The warm pool: equatorial easterlies and a tilted thermocline | M4-49 |
| [M4-52](M4-52-climate-stage-warm-pool.md) | The Climate stage with the warm pool | M4-41 |
| [M4-46](M4-46-overturning-fine-grids.md) | The Ekman overturning on the hot, fast water worlds: finer grids | M4-45 |
| [M4-47](M4-47-overturning-slow-earth-loop.md) | The slow mode of Earth's coupled loop with the Ekman overturning | M4-49, M4-52 |
| [M4-50](M4-50-overturning-strength-other-worlds.md) | The Ekman overturning's strength on generated worlds | M4-49, M4-52 |
| [M4-51](M4-51-off-box-coupled-loops.md) | The coupled loops newly unsettled off the bounds tests' box | M4-49, M4-52 |
| [M4-56](M4-56-accelerated-loops-off-box.md) | The accelerated coupled loops off the box that the plain loop settles | M4-51 |
| [M4-57](M4-57-dry-planet-slow-land-mode.md) | The energy balance's slow land mode on the dry planet | M4-56 |
| [M4-53](M4-53-thermocline-bounds-hot-water-worlds.md) | The thermocline's bounds and the hot water worlds under the easterly | M4-52 |
| [M4-54](M4-54-hot-thick-water-worlds-fine-grids.md) | The hot 10-bar water worlds on finer grids: fronts and several periodic states | M4-53 |
| [M4-58](M4-58-upwelled-water-no-warmer-than-mixed-layer.md) | The upwelled water no warmer than the mixed layer | M4-53, M4-54 |
| [M4-59](M4-59-hot-water-worlds-stable-column.md) | The hot 10-bar water worlds on 10,000 cells under the stable column | M4-58 |
| [M4-13](M4-13-latent-heat.md) | Latent heat: evaporation paid by the energy balance | M4-06 |
| [M4-18](M4-18-climate-maps.md) | Climate maps on shared scales | M4-07 |
| [M4-08](M4-08-earth-calibration.md) | Earth calibration harness | M4-07 |
| [M4-60](M4-60-earth-tuned-climate.md) | Climate calibrated on Earth's topography | M4-08 |
| [M4-61](M4-61-earth-tuned-climate-default.md) | The Earth-tuned climate as the default | M4-60 |
| [M4-62](M4-62-antarctic-plateau.md) | The cold of the Antarctic plateau | M4-61 |
| [M4-68](M4-68-observed-toa-budget.md) | The observed top-of-atmosphere budget in the Earth calibration | M4-62 |
| [M4-69](M4-69-polar-cap-budget.md) | The top-of-atmosphere budget of the polar caps | M4-68 |
| [M4-70](M4-70-perennial-sea-ice.md) | Sea ice with a thickness | M4-69 |
| [M4-71](M4-71-perennial-sea-ice-earth.md) | The sea ice's thickness reaches a periodic state | M4-70 |
| [M4-72](M4-72-perennial-sea-ice-earth-on.md) | The perennial sea ice on Earth's relief | M4-71 |
| [M4-63](M4-63-continental-winter.md) | The winter of the northern continents | M4-61 |
| [M4-64](M4-64-rain-bands.md) | The equatorial rain band and the rain of the storm tracks | M4-61 |
| [M4-65](M4-65-asian-monsoon.md) | The Asian monsoon | M4-61 |
| [M4-66](M4-66-warm-pool-dry-subtropics.md) | The warm pool and the dry subtropical land under the Earth-tuned climate | M4-61 |
| [M4-67](M4-67-unsettled-loops-earth-tuned.md) | The coupled loops newly unsettled under the Earth-tuned climate | M4-61 |
| [M4-55](M4-55-tropical-transport-ekman.md) | The tropical ocean heat transport by the Ekman transport | M4-08, M4-50, M4-61 |
| [M4-19](M4-19-erosion-from-climate.md) | Erosion from the climate's precipitation | M4-07, M4-61 |

### M5 — Hydrology and biomes (first complete planet)

| ID | Title | Depends on |
| --- | --- | --- |
| [M5-01](M5-01-runoff.md) | Evapotranspiration and runoff | M4-07, M3-05 |
| [M5-02](M5-02-lakes.md) | Lakes by water balance | M5-01 |
| [M5-03](M5-03-rivers.md) | Rivers, seasonal rivers and vector export | M5-02 |
| [M5-04](M5-04-koppen.md) | Köppen–Geiger classification | M4-07, M4-08 |
| [M5-05](M5-05-biomes.md) | Biomes, NPP and special biomes | M5-04, M5-02 |
| [M5-06](M5-06-first-planet.md) | Full world export and validation report | M5-03, M5-05 |

### M6 — Plate tectonics through time

| ID | Title | Depends on |
| --- | --- | --- |
| [M6-01](M6-01-crust-samples.md) | Crust samples, plate rotation and resampling | M5-06 |
| [M6-02](M6-02-boundary-detection.md) | Boundary detection by overlap and gaps | M6-01 |
| [M6-03](M6-03-subduction.md) | Subduction, trenches and arcs | M6-02 |
| [M6-04](M6-04-ridge-spreading.md) | Ridge spreading and ocean-floor age | M6-02 |
| [M6-05](M6-05-collision.md) | Continental collision, suturing and plate merging | M6-03 |
| [M6-06](M6-06-rifting-forces-hotspots.md) | Rifting, plate speeds and hotspots | M6-04, M6-05 |
| [M6-07](M6-07-tectonics-switch.md) | Orogeny decay, uplift recording and pipeline switch | M6-06 |

### M7 — Coupling and extra processes

| ID | Title | Depends on |
| --- | --- | --- |
| [M7-01](M7-01-climate-erosion-loop.md) | Climate–erosion alternation | M6-07 |
| [M7-02](M7-02-deposition.md) | Sediment deposition and marine sedimentation | M7-01 |
| [M7-03](M7-03-isostatic-rebound.md) | Isostatic rebound | M7-02 |
| [M7-04](M7-04-lithology-glacial.md) | Lithology-dependent erodibility and glacial erosion | M7-03 |
| [M7-05](M7-05-calibration.md) | Calibration against the validation metrics | M7-04 |

### M8 — Refinement and output

| ID | Title | Depends on |
| --- | --- | --- |
| [M8-01](M8-01-regional-patch.md) | Regional patch extraction and boundary conditions | M7-05 |
| [M8-02](M8-02-regional-simulation.md) | Regional re-simulation and climate downscaling | M8-01 |
| [M8-03](M8-03-projections-export.md) | Projections and game-facing exports | M8-02 |
| [M8-04](M8-04-real-dem-detail.md) | Detail from real elevation data (optional) | M8-02 |

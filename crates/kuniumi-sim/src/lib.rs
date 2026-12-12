//! The kuniumi generation pipeline.
//!
//! [`generate`] turns [`PlanetParams`], [`Settings`] and a seed into a
//! [`World`]. It does no I/O, holds no global state and never reads the clock
//! or the machine's core count, so it can be embedded in a CLI, a game engine
//! or a test alike, and always returns the same world for the same inputs.
//!
//! Stages run in [`StageId::PIPELINE`] order, through the runner in
//! [`pipeline`]; each adds its outputs to the [`World`] as named fields in SI
//! units. The Climate stage runs once, before Erosion (ticket M4-07), whose
//! rivers still follow a uniform placeholder precipitation until ticket
//! M4-19 ([`stages::erosion`]); climate and erosion will alternate two or
//! three times (see the design document, "侵食と地形発達").
//!
//! [`drainage`] routes water over a surface, for erosion and hydrology
//! (design, "侵食と地形発達 / 1ステップの処理"). [`metrics`] measures
//! finished worlds against Earth (design, "検証方法").

use core::fmt;

use kuniumi_sphere::BuildError;
use kuniumi_world::{FieldError, ParamError, PlanetParams, Settings, World};

pub mod drainage;
pub mod metrics;
pub mod multigrid;
pub mod operators;
pub mod pipeline;
pub mod sparse;
pub mod stages;

/// The stages of the pipeline.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum StageId {
    /// Build the spherical cell grid (milestone 1).
    Grid,
    /// Plate tectonics (milestone 2 one-shot, milestone 6 time evolution).
    Tectonics,
    /// Crust to elevation: ocean depth from age, isostasy, sea level
    /// (milestone 2).
    Crust,
    /// Climate (milestone 4).
    Climate,
    /// Erosion and landscape evolution (milestone 3).
    Erosion,
    /// Rivers and lakes (milestone 5).
    Hydrology,
    /// Climate classes and biomes (milestone 5).
    Biomes,
}

impl StageId {
    /// Stages in execution order (before climate/erosion iteration).
    pub const PIPELINE: [Self; 7] = [
        Self::Grid,
        Self::Tectonics,
        Self::Crust,
        Self::Climate,
        Self::Erosion,
        Self::Hydrology,
        Self::Biomes,
    ];

    /// Stable name, used for the stage's random stream
    /// (`Rng::for_stream(seed, name)`) and in output metadata.
    ///
    /// These strings are part of the output contract: renaming one changes
    /// every world and is a world-breaking change.
    pub const fn name(self) -> &'static str {
        match self {
            Self::Grid => "grid",
            Self::Tectonics => "tectonics",
            Self::Crust => "crust",
            Self::Climate => "climate",
            Self::Erosion => "erosion",
            Self::Hydrology => "hydrology",
            Self::Biomes => "biomes",
        }
    }
}

/// Progress report passed to the caller's callback.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Progress {
    /// The running stage.
    pub stage: StageId,
    /// Completion of that stage, in `[0, 1]`.
    pub fraction: f64,
}

/// Why generation failed.
#[derive(Clone, Debug, PartialEq)]
pub enum SimError {
    /// The planet parameters or the settings are invalid, or ask for a
    /// feature that is not supported yet.
    Params(ParamError),
    /// The Grid stage could not build the grid; not expected for valid
    /// settings.
    Grid(BuildError),
    /// A stage produced an output that the world rejects (a bad name, a
    /// duplicate, a wrong length, a value that is not a class id); a bug in
    /// that stage.
    Field(FieldError),
    /// The stage has not been implemented yet.
    NotImplemented {
        /// The missing stage.
        stage: StageId,
    },
}

impl fmt::Display for SimError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Params(e) => write!(f, "invalid parameters: {e}"),
            Self::Grid(e) => write!(f, "cannot build the grid: {e}"),
            Self::Field(e) => write!(f, "invalid stage output: {e}"),
            Self::NotImplemented { stage } => {
                write!(f, "stage `{}` is not implemented yet", stage.name())
            }
        }
    }
}

impl std::error::Error for SimError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Params(e) => Some(e),
            Self::Grid(e) => Some(e),
            Self::Field(e) => Some(e),
            Self::NotImplemented { .. } => None,
        }
    }
}

impl From<ParamError> for SimError {
    fn from(e: ParamError) -> Self {
        Self::Params(e)
    }
}

impl From<FieldError> for SimError {
    fn from(e: FieldError) -> Self {
        Self::Field(e)
    }
}

/// Generates a world.
///
/// Checks `params` and `settings` first, then runs the stages in
/// [`StageId::PIPELINE`] order ([`pipeline::run`] with the stages that exist,
/// [`pipeline::implementation`]). `progress` is called as stages advance (at
/// fraction 0 when a stage starts and 1 when it ends); pass `&mut |_| {}`
/// to ignore it.
///
/// Implemented so far: the Grid stage ([`stages::grid`]), which starts the
/// world: the grid, its fields `cell_area` and `neighbor_count`, sea level
/// 0 m until the Crust stage; the Tectonics stage ([`stages::tectonics`]),
/// which adds the plates, continents, boundaries and crust: `plate_id`,
/// `plate_velocity_east`, `plate_velocity_north`, `crust_type`,
/// `boundary_type`, `convergence_rate`, `crust_thickness`, `crust_age`,
/// `uplift_rate` and `trench`; the Crust stage ([`stages::crust`]), which
/// turns the crust into relief, `surface_height`, and sets the sea level
/// that holds the planet's water; the Climate stage ([`stages::climate`],
/// ticket M4-07), which adds the monthly and annual-mean temperature and
/// precipitation, the annual-mean wind and the currents (`temperature_annual`,
/// `temperature_m01` … `temperature_m12`, `precipitation_annual`,
/// `precipitation_m01` … `precipitation_m12`, `wind_east`, `wind_north`,
/// `current_east`, `current_north`); and the Erosion stage
/// ([`stages::erosion`]), which erodes `surface_height` with the world's
/// [`Settings::erosion`] under a uniform placeholder precipitation (the
/// climate's from ticket M4-19) and adds the rivers: `drainage_area`,
/// `discharge` and `depression_depth`. The Climate stage also records a
/// warning ([`World::warnings`], ticket M4-16) for each of its models that
/// did not settle ([`stages::climate::Climate::warnings`]). With
/// [`Settings::allow_partial`] that world is returned when the next stage
/// turns out to be missing ([`next_stage`] names it); otherwise it is
/// dropped and the error names the stage.
///
/// # Errors
///
/// [`SimError::Params`] for invalid parameters or settings, before any
/// progress is reported; [`SimError::Grid`] if the grid cannot be built
/// (not expected); without [`Settings::allow_partial`],
/// [`SimError::NotImplemented`] naming the first stage that does not exist
/// yet, now always [`StageId::Hydrology`].
pub fn generate(
    params: &PlanetParams,
    settings: &Settings,
    seed: u64,
    progress: &mut dyn FnMut(Progress),
) -> Result<World, SimError> {
    pipeline::run(params, settings, seed, &pipeline::implementation, progress)
}

/// The first stage of [`StageId::PIPELINE`] that `world` has not run (whose
/// name is not in [`World::stages`]) and that the pipeline does not skip
/// ([`pipeline::next_stage`] with [`pipeline::implementation`]): the stage a
/// partial world stopped at, or `None` for a complete world. A world
/// generated now stops at [`StageId::Hydrology`].
pub fn next_stage(world: &World) -> Option<StageId> {
    pipeline::next_stage(world, &pipeline::implementation)
}

/// [`generate`] through the Crust stage only, for the tests that need the
/// relief before erosion: the pipeline's table with every stage after Crust
/// missing, so with [`Settings::allow_partial`] the world that the Crust
/// stage left.
#[cfg(test)]
pub(crate) fn generate_through_crust(
    params: &PlanetParams,
    settings: &Settings,
    seed: u64,
) -> Result<World, SimError> {
    let table = |stage: StageId| {
        if stage <= StageId::Crust {
            pipeline::implementation(stage)
        } else {
            pipeline::Implementation::Missing
        }
    };
    pipeline::run(params, settings, seed, &table, &mut |_| {})
}

/// [`generate`] with the Climate stage skipped, for the tests that need
/// eroded worlds but not their climate (whose cost in debug builds is
/// about a minute at 10,000 cells): the Erosion stage does not use the
/// climate yet (until ticket M4-19), so such a world is the world of
/// [`generate`] without the climate's fields and stage.
#[cfg(test)]
pub(crate) fn generate_without_climate(
    params: &PlanetParams,
    settings: &Settings,
    seed: u64,
) -> Result<World, SimError> {
    let table = |stage: StageId| match stage {
        StageId::Climate => pipeline::Implementation::Skipped,
        _ => pipeline::implementation(stage),
    };
    pipeline::run(params, settings, seed, &table, &mut |_| {})
}

#[cfg(test)]
mod tests {
    use kuniumi_world::FieldKind;

    use super::*;

    /// The settings with `cells` cells that stop with an error at a missing
    /// stage.
    fn settings(cells: u32) -> Settings {
        Settings {
            cells,
            allow_partial: false,
            ..Settings::default()
        }
    }

    #[test]
    fn stage_names_are_unique_and_stable() {
        let names: Vec<_> = StageId::PIPELINE.iter().map(|s| s.name()).collect();
        assert_eq!(
            names,
            [
                "grid",
                "tectonics",
                "crust",
                "climate",
                "erosion",
                "hydrology",
                "biomes"
            ]
        );
    }

    #[test]
    fn generate_validates_params_first() {
        let bad = PlanetParams {
            radius_m: 0.0,
            ..PlanetParams::earth()
        };
        let mut reports = 0;
        assert!(matches!(
            generate(&bad, &settings(1_000), 1, &mut |_| reports += 1),
            Err(SimError::Params(ParamError::OutOfRange {
                name: "radius_m",
                ..
            }))
        ));
        assert_eq!(reports, 0);
    }

    #[test]
    fn generate_validates_settings_before_any_stage() {
        for cells in [0, 999, Settings::MAX_CELLS + 1, u32::MAX] {
            let mut reports = 0;
            let result = generate(&PlanetParams::earth(), &settings(cells), 1, &mut |_| {
                reports += 1
            });
            assert_eq!(
                result.err(),
                Some(SimError::Params(ParamError::OutOfRange {
                    name: "cells",
                    value: f64::from(cells),
                })),
                "{cells}"
            );
            assert_eq!(reports, 0, "{cells}");
        }
    }

    /// The stages that run now: Grid, Tectonics, Crust, Climate and
    /// Erosion.
    const RUN: [StageId; 5] = [
        StageId::Grid,
        StageId::Tectonics,
        StageId::Crust,
        StageId::Climate,
        StageId::Erosion,
    ];

    /// The progress reports of a run of [`RUN`] with `steps` erosion steps:
    /// 0 and 1 for each stage, the climate's [`stages::climate::PROGRESS`],
    /// and `k / steps` after each erosion step.
    fn expected_reports(steps: u32) -> Vec<Progress> {
        RUN.into_iter()
            .flat_map(|stage| {
                let mut fractions = vec![0.0];
                if stage == StageId::Climate {
                    fractions.extend(stages::climate::PROGRESS);
                }
                if stage == StageId::Erosion {
                    fractions.extend((1..=steps).map(|k| f64::from(k) / f64::from(steps)));
                }
                fractions.push(1.0);
                fractions
                    .into_iter()
                    .map(move |fraction| Progress { stage, fraction })
            })
            .collect()
    }

    #[test]
    fn generate_runs_grid_tectonics_crust_climate_and_erosion_then_stops_at_hydrology() {
        let mut settings = settings(1_000);
        settings.erosion.steps = 3;
        let mut reports = Vec::new();
        let result = generate(&PlanetParams::earth(), &settings, 1, &mut |p| {
            reports.push(p)
        });
        assert!(
            matches!(
                result,
                Err(SimError::NotImplemented {
                    stage: StageId::Hydrology
                })
            ),
            "{:?}",
            result.err()
        );
        assert_eq!(reports, expected_reports(3));
    }

    #[test]
    fn generate_returns_the_partial_world_when_allowed() {
        let mut settings = Settings {
            cells: 1_000,
            allow_partial: true,
            ..Settings::default()
        };
        settings.erosion.steps = 2;
        let mut reports = Vec::new();
        let world = generate(&PlanetParams::earth(), &settings, 7, &mut |p| {
            reports.push(p)
        })
        .expect("a partial world");
        assert_eq!(
            world.stages,
            ["grid", "tectonics", "crust", "climate", "erosion"]
        );
        assert_eq!(next_stage(&world), Some(StageId::Hydrology));
        assert_eq!(
            (world.seed, &world.settings, &world.params),
            (7, &settings, &PlanetParams::earth())
        );
        assert_eq!(world.grid, stages::grid::run(&settings, 7).unwrap());
        let fields: Vec<_> = world
            .fields
            .iter()
            .map(|f| (f.name.as_str(), f.unit.as_str(), f.kind))
            .collect();
        let mut expected = vec![
            ("cell_area", "sr", FieldKind::Quantity),
            ("neighbor_count", "", FieldKind::Class),
            ("plate_id", "", FieldKind::Class),
            ("plate_velocity_east", "m/s", FieldKind::Quantity),
            ("plate_velocity_north", "m/s", FieldKind::Quantity),
            ("crust_type", "", FieldKind::Class),
            ("boundary_type", "", FieldKind::Class),
            ("convergence_rate", "m/s", FieldKind::Quantity),
            ("crust_thickness", "m", FieldKind::Quantity),
            ("crust_age", "s", FieldKind::Quantity),
            ("uplift_rate", "m/s", FieldKind::Quantity),
            ("trench", "", FieldKind::Class),
            ("surface_height", "m", FieldKind::Quantity),
            ("temperature_annual", "K", FieldKind::Quantity),
        ];
        let months = (1..=12).map(|k| format!("temperature_m{k:02}"));
        let names: Vec<String> = months
            .chain(["precipitation_annual".to_owned()])
            .chain((1..=12).map(|k| format!("precipitation_m{k:02}")))
            .collect();
        for name in &names {
            let unit = if name.starts_with("temperature") {
                "K"
            } else {
                "m/s"
            };
            expected.push((name.as_str(), unit, FieldKind::Quantity));
        }
        expected.extend([
            ("wind_east", "m/s", FieldKind::Quantity),
            ("wind_north", "m/s", FieldKind::Quantity),
            ("current_east", "m/s", FieldKind::Quantity),
            ("current_north", "m/s", FieldKind::Quantity),
            ("drainage_area", "m^2", FieldKind::Quantity),
            ("discharge", "m^3/s", FieldKind::Quantity),
            ("depression_depth", "m", FieldKind::Quantity),
        ]);
        assert_eq!(fields, expected);
        let plates = stages::tectonics::partition(&world.grid, 12, 7);
        let ids: Vec<f64> = plates.iter().map(|&p| f64::from(p)).collect();
        assert_eq!(world.fields[2].values, ids);
        // The sea level holds Earth's water over the surface of the Crust
        // stage; erosion changes the land, not the ocean or the sea level.
        let crust = generate_through_crust(&PlanetParams::earth(), &settings, 7)
            .expect("the world of the Crust stage");
        let uneroded = &crust.fields[12].values;
        let sea_level = stages::crust::sea_level_m(&world.grid, uneroded, 6_371_000.0, 1.335e18);
        assert_eq!(world.sea_level_m.to_bits(), sea_level.to_bits());
        assert_eq!(crust.sea_level_m.to_bits(), sea_level.to_bits());
        let heights = &world.fields[12].values;
        assert!(heights.iter().any(|&h| h > sea_level) && heights.iter().any(|&h| h < sea_level));
        for (h, u) in heights.iter().zip(uneroded) {
            if *u <= sea_level {
                assert_eq!(h.to_bits(), u.to_bits());
            } else {
                assert!(*h > sea_level);
            }
        }
        assert!(heights != uneroded, "the land is eroded");
        assert_eq!(reports, expected_reports(2));
    }

    #[test]
    fn the_climate_changes_no_other_field() {
        // Erosion keeps its uniform rain until ticket M4-19 (the owner's
        // choice in ticket M4-07): with or without the Climate stage, every
        // other field and the sea level are the same, bit for bit.
        let mut settings = settings(1_000);
        settings.allow_partial = true;
        settings.erosion.steps = 5;
        let with = generate(&PlanetParams::earth(), &settings, 2, &mut |_| {}).expect("a world");
        let without =
            generate_without_climate(&PlanetParams::earth(), &settings, 2).expect("a world");
        let mut stages = without.stages.clone();
        stages.insert(3, "climate".to_owned());
        assert_eq!(with.stages, stages);
        assert_eq!(with.sea_level_m.to_bits(), without.sea_level_m.to_bits());
        let others: Vec<&kuniumi_world::Field> = with
            .fields
            .iter()
            .filter(|f| without.field(&f.name).is_some())
            .collect();
        assert_eq!(others.len(), without.fields.len());
        assert_eq!(with.fields.len(), without.fields.len() + 30);
        for (a, b) in others.into_iter().zip(&without.fields) {
            assert_eq!((&a.name, &a.unit, a.kind), (&b.name, &b.unit, b.kind));
            let bits = |f: &kuniumi_world::Field| -> Vec<u64> {
                f.values.iter().map(|v| v.to_bits()).collect()
            };
            assert!(bits(a) == bits(b), "{}", a.name);
        }
    }

    /// Earth, and each of the 2⁷ corners of the box of the bounded fields
    /// (each at its lower or upper bound, the others Earth's; corner `c`
    /// takes the upper bound of field `k` where bit `k` of `c` is set, the
    /// radius first), with the gravity moved just inside the bulk density
    /// range where the corner's radius and gravity do not fit together
    /// (ticket M2-08): at 13,000 km, 1 m/s² becomes 10.9 m/s²
    /// (3,000 kg/m³); at 1,500 km, 1 m/s² becomes 1.26 and 40 m/s² 6.71
    /// (3,000 and 16,000 kg/m³). Earth is `None`, a corner `Some(c)`.
    fn bound_planets() -> Vec<(Option<u32>, PlanetParams)> {
        let earth = PlanetParams::earth();
        let bounds = [
            (PlanetParams::MIN_RADIUS_M, PlanetParams::MAX_RADIUS_M),
            (
                PlanetParams::MIN_SURFACE_GRAVITY_M_S2,
                PlanetParams::MAX_SURFACE_GRAVITY_M_S2,
            ),
            (
                PlanetParams::MIN_ROTATION_PERIOD_S,
                PlanetParams::MAX_ROTATION_PERIOD_S,
            ),
            (
                PlanetParams::MIN_ORBITAL_PERIOD_S,
                PlanetParams::MAX_ORBITAL_PERIOD_S,
            ),
            (
                PlanetParams::MIN_STELLAR_FLUX_W_M2,
                PlanetParams::MAX_STELLAR_FLUX_W_M2,
            ),
            (0.0, PlanetParams::MAX_OCEAN_VOLUME_M3),
            (
                PlanetParams::MIN_SURFACE_PRESSURE_PA,
                PlanetParams::MAX_SURFACE_PRESSURE_PA,
            ),
        ];
        let mut planets = vec![(None, earth.clone())];
        for corner in 0..1_u32 << bounds.len() {
            let [r, g, rotation, orbit, flux, ocean, pressure] = core::array::from_fn(|k| {
                let (lo, hi) = bounds[k];
                if corner >> k & 1 == 0 { lo } else { hi }
            });
            let mut p = PlanetParams {
                radius_m: r,
                surface_gravity_m_s2: g,
                rotation_period_s: rotation,
                orbital_period_s: orbit,
                stellar_flux_w_m2: flux,
                ocean_volume_m3: ocean,
                surface_pressure_pa: pressure,
                ..earth.clone()
            };
            // The density is proportional to the gravity at a fixed radius.
            let density = p.bulk_density_kg_m3();
            if density < PlanetParams::MIN_BULK_DENSITY_KG_M3 {
                p.surface_gravity_m_s2 *=
                    PlanetParams::MIN_BULK_DENSITY_KG_M3 / density * (1.0 + 1e-12);
            } else if density > PlanetParams::MAX_BULK_DENSITY_KG_M3 {
                p.surface_gravity_m_s2 *=
                    PlanetParams::MAX_BULK_DENSITY_KG_M3 / density * (1.0 - 1e-12);
            }
            assert_eq!(p.validate(), Ok(()), "{p:?}");
            planets.push((Some(corner), p));
        }
        planets
    }

    /// The settings of the bounds tests: 1,000 cells, the default 10 Myr of
    /// erosion in release builds and a tenth of it in debug builds.
    fn bounds_settings() -> Settings {
        let mut settings = Settings {
            cells: 1_000,
            allow_partial: true,
            ..Settings::default()
        };
        if cfg!(debug_assertions) {
            settings.erosion.steps = 100;
        }
        settings
    }

    /// The corners of [`bound_planets`] whose energy balance without
    /// currents is not periodic after its 100 years on 1,000 cells (seed 3):
    /// none since the balance step takes its sunlight at the sub-steps'
    /// mean temperatures (ticket M4-24); corner 16 from the zenith angle
    /// law of the albedo (ticket M4-10) until then, none from the balance
    /// step of ticket M4-15 until that (corners 56–59 before, which
    /// alternated between two years under the annual correction of ticket
    /// M4-02). This and the next four lists were measured by a scratch
    /// tool, in ticket M4-16 and again in tickets M4-15, M4-17 and M4-20,
    /// which ran `stages::climate::climate` on the worlds of the Crust
    /// stage and read each model's own flags: independent of the code of
    /// the warnings (and again in tickets M4-21, M4-22, M4-10, M4-24 and
    /// M4-25, whose tool also read every solve of the currents of every
    /// year, and M4-26, whose tool also hashed each planet's temperatures,
    /// winds and precipitation at seeds 1, 2 and 3).
    /// Every other model of every planet of the bounds tests settles, and
    /// every other solve converges.
    ///
    /// Corner 16 (1,500 km, 8-hour days, a 90-day year, 2,500 W/m², no
    /// ocean, 0.1 bar; `D` = `D⊕/91`): mountains of 7,500–8,600 m at
    /// 36–45° N enter the ramp of the snow's albedo in summer, where the
    /// feedback of the ramp, the summer's insolation of about 850 W/m²
    /// times `α_ice − α_free` ≈ 0.27 over the ramp's 10 K, is about
    /// 23 W m⁻² K⁻¹, eleven times `B`. The model's own years settle in 207
    /// years. With the step's sunlight at the monthly means, which put a
    /// whole month of 7.5 days into or out of the ramp at once, the step
    /// cycled (a monthly mean changing by 0.37 to 1.43 K a year for 400
    /// years), and its damping (ticket M4-15) did not catch the cycle; at
    /// the sub-steps' mean temperatures it is periodic in 10 years, at the
    /// years' own state (ticket M4-24; `energy_balance`, "The sub-steps'
    /// temperatures"). With the `P₂` form of the albedo it settled in 10
    /// years.
    ///
    /// The sea ice of ticket M4-11 keeps every list empty, measured again
    /// by a scratch tool of the ticket (which ran the energy balance and the
    /// coupled sea surface of every planet and read their flags): with the
    /// balance step weighing the drift of a freezing sea by its energy,
    /// corners 16–19 and 48–51 (8-hour days, a 90-day year, 2,500 W/m²,
    /// 0.1 bar) did not settle, the step throwing polar seas between open
    /// water and full ice from one year to the next (5 to 99 K a year); with
    /// the cells that freeze over held out of the step every planet settles
    /// (corner 16 in 44 years, 17–19 in 8 or 9 and 48–51 in 12 to 14;
    /// `energy_balance`, "The periodic state").
    ///
    /// The sea's ramp from its freezing point and the winter inversion of
    /// ticket M4-28, with `A` and `D` fitted again, keep every list empty,
    /// measured again by a scratch tool of the ticket (the energy balance
    /// and the coupled sea surface of Earth and the 128 corners at seeds 1
    /// to 3, their flags read; the bounds tests pass): at seed 3 every
    /// energy balance settles within 50 years (corner 96; corner 16 in 12)
    /// and every coupled loop within its 100, 18 corners relaxed.
    ///
    /// The extrapolation of the year's change of ticket M4-29 keeps every
    /// list empty, measured again by a scratch tool of the ticket (the same
    /// runs of Earth and the 128 corners at seeds 1 to 3, and on `main`):
    /// at seed 3 every energy balance within 50 years (corner 96; 64 in 38,
    /// every other within 13) and every coupled loop within 98 (corner 96,
    /// as before), 18 corners relaxed, 764 and 1,531 years summed (752 and
    /// 1,521 before).
    ///
    /// The mixed layer of ticket M4-37 in the Climate stage, with the winter
    /// inversion on land only and `A`, `D` and the gust speed changed, keeps
    /// every list empty: the bounds tests at seed 3 in release and debug
    /// builds, and a scratch scan of the coupled loops of the 135 planets
    /// (Earth, the corners and the orbits) at seeds 1 to 3, in which every
    /// loop settles with every value finite, in 1,686, 1,333 and 1,679 years
    /// summed, 12, 7 and 17 of them relaxed; the slowest is corner 96 (1,500
    /// km, 8-hour days, a 90-day year, 400 W/m², all ocean, 10 bar) in 90, 90
    /// and 89 years, near `MAX_YEARS`, whose frozen seas the mixed layer runs
    /// without partial years (10 years with the single layer's; follow-up
    /// M4-38); the energy balance without currents is unchanged.
    ///
    /// The partial years of the mixed layer's frozen seas of ticket M4-38
    /// keep every list empty: the bounds tests at seed 3 in release and debug
    /// builds, and a scratch scan of the coupled loops of the 135 planets at
    /// seeds 1 to 3, in which every loop settles with every value finite, in
    /// 1,479, 1,239 and 1,492 years summed, 11, 10 and 16 of them relaxed;
    /// corner 96 in 8, 10 and 8 years, the slowest corner 16 in 77 at seed
    /// 1, orbit 0 in 58 at seed 2 and corner 19 in 71 at seed 3. Off the
    /// box, corner 48 at obliquity 0° no longer settled at most seeds (the
    /// sea surface's limitation, accepted with the owner; follow-up M4-39).
    ///
    /// The swing of the partial years of ticket M4-39 (a run drops them once
    /// those of two counted years in a row do not settle and swing the cells
    /// back by as much; `energy_balance`, "The swing") keeps every list
    /// empty and every planet of the bounds tests as before: the bounds
    /// tests at seed 3 in release and debug builds, and a scratch scan of
    /// the coupled loops of the 135 planets at seeds 1 to 3, every loop the
    /// same as in ticket M4-38 (years, partial years and last changes; no
    /// run swings). Off the box, corner 48 at obliquity 0° settles again at
    /// each of the 23 of its 24 seeds and eccentricities that settled before
    /// ticket M4-38.
    ///
    /// The Ekman overturning of ticket M4-49 in the Climate stage (with the
    /// deep water, the acceleration, the friction of the grid and the stall
    /// of tickets M4-44, M4-45 and M4-48, and `A` and `D` fitted again)
    /// keeps every list empty: the bounds tests at seed 3 in release and
    /// debug builds, and a scratch scan of the stage's models (`climate`, as
    /// the stage runs them on the worlds of the Crust stage) of the 135
    /// planets at seeds 1 to 3, in which every model of every planet
    /// settles with every value finite and no warning, the coupled loops in
    /// 1,414, 1,408 and 1,397 years summed (ticket M4-48's scan at the same
    /// `A` and `D`, the same sums), the slowest corner 113 (13,000 km, the
    /// gravity of the smallest bulk density, 8-hour days, a 90-day year,
    /// 2,500 W/m², the most water, 10 bar) in 74 years at seed 2, every
    /// moisture within 7 years. Off the box, of the 864 planets of ticket
    /// M4-38's scan 37 warn (54 in ticket M4-39's scan): 34 coupled loops
    /// are not periodic after 100 years (51), 30 of them corner 16's (24;
    /// 8 newly unsettled and 2 newly settled, 7 of the 8 unsettled with
    /// these `A` and `D` without the overturning too: the refit, not the
    /// overturning), 2 corner 48's at obliquity 45° and 2 orbit 0's at
    /// obliquity 0°, at seed 4 the CLI's warnings test (corner 48's two
    /// and orbit 0's at seed 4 newly unsettled by the overturning: these
    /// `A` and `D` without it settle them in 20, 23 and 67 years); corner
    /// 48's 18 unsettled loops before (16 at 90°, one at 0° and one at
    /// 60°) all settle, 28 loops in all newly settle; corner 16's energy
    /// balance does not settle in 25 of its runs, as before (follow-up
    /// M4-51).
    ///
    /// The equatorial easterly and the thermocline of ticket M4-52 in the
    /// Climate stage (with `A`, `D` and the gust speed fitted again) keep
    /// every list empty: the bounds tests at seed 3 in release and debug
    /// builds, and a scratch scan of the stage's models of the 135 planets
    /// at seeds 1 to 3, in which every model of every planet at seed 3
    /// settles with every value finite and no warning, the slowest corner
    /// 114 (1,500 km, the gravity of the largest bulk density, 8-hour days,
    /// a 90-day year, 2,500 W/m², the most water, 10 bar) in 83 years. At
    /// seeds 1 and 2 two coupled loops are not periodic after 100 years,
    /// chaotic under the easterly: corner 112 (corner 114's gravity of the
    /// smallest bulk density) at seed 1, 0.561 K in its last year, and
    /// corner 123 (13,000 km, the largest gravity, 40 m/s²,
    /// 8-hour days, a 10-year orbit, 2,500 W/m², the most water, 10 bar) at
    /// seed 2, 0.083 K (ticket M4-53, below); the coupled loops take 1,455, 1,484
    /// and 1,412 years summed (with those two), every moisture within 7
    /// years, Earth 16, 15 and 17. Off the box, of the 864 planets of ticket
    /// M4-38's scan 37 warn, as before: 35 coupled loops are not periodic
    /// after 100 years (34), 9 newly unsettled (6 of corner 16's, corner 48
    /// at obliquity 45° and e = 0.3 at seeds 4 and 7, orbit 0 at obliquity
    /// 0° at seed 5) and 8 newly settled (4 of corner 16's, corner 48 at 45°
    /// at seeds 4 at e = 0.0167 and 6, orbit 0 at 0° at seeds 4 and 6, the
    /// CLI's warnings planet before).
    ///
    /// The balance step's sunlight without the land's snow feedback of
    /// ticket M4-51 keeps every list empty: the bounds tests at seed 3 in
    /// release and debug builds, and a scratch scan of the stage's models of
    /// the 135 planets at seeds 1 to 3 with the same two coupled loops not
    /// periodic after 100 years as before (corner 112 at seed 1, corner 123
    /// at seed 2), the energy balances in 778, 794 and 783 years summed
    /// (772, 785 and 775), corner 16's in 19, 25 and 19 (14, 17 and 12), the
    /// coupled loops in 1,460, 1,505 and 1,408 (1,455, 1,484 and 1,412),
    /// Earth's in 16, 15 and 17. Off the box, of the 864 planets of ticket
    /// M4-38's scan 10 coupled loops are not periodic after 100 years (35):
    /// 8 of corner 16's (32; 6 newly unsettled and 30 newly settled) and
    /// corner 48 at obliquity 45° and e = 0.3 at seeds 4 and 7, left
    /// unsettled by the loop's relaxation and acceleration, 9 of the 10
    /// settling relaxed by `β` alone or without the relaxation; orbit 0 at
    /// seed 5 settles; every energy balance settles (corner 16's did not in
    /// 25 runs).
    ///
    /// The land left out of the coupled loop's acceleration and the step's
    /// damping released once accelerated (ticket M4-56) keep every list
    /// empty: the bounds tests at seed 3 in release and debug builds, and a
    /// scratch scan of the stage's models of the 135 planets at seeds 1 to 3
    /// with the same two coupled loops not periodic after 100 years (corner
    /// 112 at seed 1, corner 123 at seed 2), the coupled loops in 1,480,
    /// 1,416 and 1,383 years summed (1,460, 1,505 and 1,408), corner 114 at
    /// seed 1 in 92 (48), Earth's in 16, 15 and 17. Off the box, of the 864
    /// planets of ticket M4-38's scan 1 coupled loop is not periodic after
    /// 100 years (10): corner 16 at seed 2, obliquity 90° and e = 0.3, the
    /// slow mode of its energy balance of the sea surface's `A` and `D`
    /// (follow-up M4-57).
    ///
    /// The extrapolation's slow mode of ticket M4-57 keeps every list
    /// empty: the bounds tests at seed 3 in release and debug builds, and a
    /// scratch scan of the stage's models of the 135 planets at seeds 1 to 3
    /// with every energy balance the same bit for bit (778, 794 and 783
    /// years summed; with the sea surface's `A` and `D` too) and the same two
    /// coupled loops not periodic after 100 years (corner 112 at seed 1,
    /// corner 123 at seed 2), the coupled loops in 1,477, 1,416 and 1,383
    /// years summed (1,480, 1,416 and 1,383), corners 84 and 86 at seed 1 a
    /// year and two sooner, Earth's in 16, 15 and 17. Off the box every
    /// energy balance and every coupled loop of the 864 planets of ticket
    /// M4-38's scan settles, corner 16's at seed 2, obliquity 90° and
    /// e = 0.3 in 50 years.
    ///
    /// The thermocline's depth bounded within the wind-driven layer and the
    /// equatorial easterly at least a mean spacing of the grid wide (ticket
    /// M4-53) keep every list empty: the bounds tests at seed 3 in release
    /// and debug builds, and a scratch scan of the stage's models of the 135
    /// planets at seeds 1 to 3 in which every model of every planet settles
    /// with every value finite and no warning, the coupled loops in 1,511,
    /// 1,375 and 1,390 years summed (1,477, 1,416 and 1,383), corner 123 at
    /// seed 2, whose band of 2.0° fell between these cells' rows, in 17,
    /// corner 112 at seed 1 in 88, and corner 114 at seed 3, the slowest, in
    /// 100 (57 before): the water worlds of 10 bar, 8-hour days and a 90-day
    /// year (corners 112 and 114) stay chaotic on 1,000 cells, every change
    /// of the model moving which of their seeds take more than 100 years
    /// (corner 112 at seeds 5 and 8 and corner 114 at seeds 6 and 7 of seeds
    /// 1 to 10). Earth's in 17, 15 and 17. Off the box every coupled loop of
    /// the 864 planets of ticket M4-38's scan settles.
    ///
    /// The lateral mixing of the sea surface's mixed layer, 3,000 m²/s
    /// (ticket M4-54), keeps this list empty (the sea surface's takes
    /// corner 114, below): a scratch scan of the stage's models of the 135
    /// planets at seeds 1 to 3 (the ticket's prototype, the branch's stage
    /// the same line for line) in which every energy balance settles, the
    /// coupled loops in 1,384, 1,328 and 1,332 years summed (1,511, 1,375
    /// and 1,390), all but corner 114 at seeds 2 and 3 (6.4 × 10⁻³ and
    /// 0.060 K in the 100th year; at seed 1 in 31 years), the slowest of the
    /// others corner 112 at seed 1 in 80, Earth's in 16, 15 and 19 (17, 15
    /// and 17); of corners 112–127 at seeds 1 to 10 three loops are not
    /// periodic after 100 years (corner 112 at seed 8 and corner 114 at seeds
    /// 2 and 3; 4 before), and off the box 11 of the 864 planets of ticket
    /// M4-38's scan (corner 48 at obliquity 0°; none before; none of them
    /// after 300 years either), accepted by the owner.
    ///
    /// The stable column of the sea surface (ticket M4-58, the owner's
    /// choice) keeps this list empty and empties the sea surface's: in the
    /// same scan (the ticket's prototype and the stage the same line for
    /// line) every energy balance settles, the coupled loops in 1,427,
    /// 1,312 and 1,292 years summed, all but corner 112 at seed 1 (1.74 K in
    /// its 100th year), corner 114 at seed 3 in 69, Earth's in 16, 15 and 19;
    /// of corners 112–127 at seeds 1 to 10 three loops are not periodic after
    /// 100 years (corner 112 at seeds 1 and 8, corner 114 at seed 8), and off
    /// the box the same 11 of the 864 planets as before.
    ///
    /// The values tuned on Earth's relief as the defaults of the coupled
    /// state's energy balance, the sea surface's `γ` and the moisture
    /// (ticket M4-61) keep every list empty: the bounds tests at seed 3 in
    /// release and debug builds, and a scratch scan of the stage's models of
    /// the 135 planets at seeds 1 to 3 (which ran the models of before too,
    /// with ticket M4-58's sums of years and unsettled loop) in which every
    /// energy balance and every moisture settles, every value finite, and every
    /// coupled loop but corner 112's at seed 1, as before (0.69 K in its
    /// 100th year; 1.74 K before), the coupled loops in 1,431, 1,310 and
    /// 1,266 years summed (1,427, 1,312 and 1,292), Earth's in 14, 14 and 14
    /// (16, 15 and 19). Of corners 112–127 at seeds 4 to 10 four loops are
    /// not periodic after 100 years (two before): corner 112 at seed 6 and
    /// corner 114 at seeds 6, 8 and 9 (corner 112 at seed 8 settles), and
    /// off the box 18 of the 864 planets of ticket M4-38's scan (11 before,
    /// all of them still): corner 48 at obliquity 0° at e = 0.0167 and 0.3
    /// at every seed (seeds 2 and 6 at e = 0.0167 and 2, 5 and 6 at e = 0.3
    /// newly) and corner 16 at obliquity 0° at seed 8 with e = 0.3 (58 K in
    /// its last year) and at seed 3 with e = 0.6 (1.07 K), newly; every
    /// value finite (`out/M4-61/scan-*.tsv`). The owner accepted the newly
    /// unsettled loops (follow-up M4-67).
    ///
    /// The ice sheets of the coupled state and its `A` of 208.25 W/m²
    /// (ticket M4-62) keep every list empty: the bounds tests at seed 3 in
    /// release and debug builds, and a scratch scan of the stage's models of
    /// the 135 planets at seeds 1 to 3 in which every energy balance and
    /// every moisture settles, every value finite, and every coupled loop
    /// but corner 112's at seed 1, as before (0.37 K in its 100th year;
    /// 0.69 K before), the coupled loops in 1,434, 1,348 and 1,269 years
    /// summed (1,431, 1,310 and 1,266), Earth's in 14, 15 and 13 (14, 14
    /// and 14). The search's `A` of 208.5 W/m² left corner 112 at seed 3 and
    /// corner 114 at seed 2 unsettled too, and 208.75 corner 114 at seed 1.
    /// Of corners 112–127 at seeds 1 to 10 two loops are not periodic after
    /// 100 years (five before): corner 112 at seeds 1 and 8; off the box 18
    /// of the 864 planets of ticket M4-38's scan, as before, corner 16 at
    /// obliquity 0° and e = 0.0167 at seeds 5 and 8 newly (7.6 and 13.2 K
    /// in their last year; the ice sheets of its poles at seed 5, the `A`
    /// too at seed 8) and corner 16 at 0° at seed 3 with e = 0.6 and corner
    /// 48 at 0° at seed 1 with e = 0.0167 newly settled; every value finite
    /// (`out/M4-62/scan-*.tsv`; follow-up M4-67).
    ///
    /// The ice sheets' emission at their reported surface within the linear
    /// law's range, their `k` of 6.5 K/km and the coupled state's `A` of
    /// 209.0 W/m² (ticket M4-69) keep every list empty: the bounds tests at
    /// seed 3 in release and debug builds, and a scratch scan of the stage's
    /// models of the 135 planets at seeds 1 to 3 in which every model of
    /// every planet settles, corner 112's loop at seed 1 too (90 years;
    /// unsettled before), every value finite and no warning, the coupled
    /// loops in 1,417, 1,353 and 1,342 years summed (1,434, 1,348 and
    /// 1,269), Earth's in 13, 14 and 14 (14, 15 and 13). With the whole cut
    /// at every column's temperature, the approved emission before the
    /// ramp, corner 68's loop at seeds 1 to 3 and corner 70's at seed 3 (the
    /// coldest corners, one ice sheet with columns of 186–195 K) were not
    /// periodic after 100 years (1,768, 1,739 and 1,663 years summed; the
    /// owner chose the ramp). The `A` of 208.75 W/m², which scores nearly
    /// the same on Earth's relief, left corners 112 and 114 at seed 1
    /// unsettled, and 209.25 W/m² corner 112 at seeds 1 and 2 and corner 114
    /// at seed 1. Of corners 112–127 at seeds 1 to 10 two loops are not
    /// periodic after 100 years: corner 112 at seed 8 (0.93 K in its 100th
    /// year) and corner 114 at seed 5 newly (corner 112 at seed 1 newly
    /// settled); off the box 19 of the 864 planets of ticket M4-38's scan
    /// (18 before; the owner accepted them): corner 16 at obliquity 0° and
    /// e = 0.6 at seed 3 and corner 48 at 0° and e = 0.0167 at seed 1 newly,
    /// the two that ticket M4-62 settled, and corner 16 at 0° and e = 0.3 at
    /// seed 8 newly settled; every value finite (`out/M4-69/scan/*.tsv`;
    /// follow-up M4-67).
    const UNSETTLED_ENERGY_BALANCE: [u32; 0] = [];

    /// The corners whose currents of the coupled state miss the solver's
    /// tolerance in a basin (the warning of the currents): none since the
    /// basins' BiCGSTAB is preconditioned by the multigrid (ticket M4-25;
    /// `ocean`, "Solver"), which solves every basin of every year of every
    /// planet of the bounds tests within 13 iterations on their 1,000 cells
    /// (on finer grids the basins of fast-rotating water worlds that its
    /// smoothed aggregation does not solve are solved by the W-cycle of the
    /// unsmoothed aggregation, ticket M4-27, before the Jacobi
    /// preconditioner as a last resort); corner 105 from the
    /// zenith angle law of the albedo (ticket M4-10) until then, none
    /// before. Corner 105 (13,000 km, 8-hour days, a 3,650-day year,
    /// 400 W/m², all ocean, 10 bar) is one basin over the whole sphere,
    /// whose BiCGSTAB with the Jacobi preconditioner needed 2,872
    /// iterations with the `P₂` form; with the winds of the zenith angle
    /// law the last three solves of its coupled loop stagnated at a
    /// relative residual of 2.1 × 10⁻³ after their 20,000 iterations,
    /// while with 400,000 they converged (after 20,842 to 31,181):
    /// BiCGSTAB's erratic convergence on that system, not an ill-posed
    /// one. With the multigrid every solve of its loop takes 11.
    const UNCONVERGED_CURRENTS: [u32; 0] = [];

    /// The corners whose sea surface coupled with its winds and currents is
    /// not periodic after its 100 years: none since the thermal equator is
    /// continuous (ticket M4-21). Ticket M4-17 left 23 corners whose loop
    /// swung from year to year, mostly the 10-bar atmospheres, the 8-hour
    /// days and the worlds without water; with the loop relaxed once it
    /// oscillates (ticket M4-20) all settled but 8 planets with 10 bar whose
    /// thermal equator, the warmest latitude, jumped between two latitudes
    /// from one year to the next: from one cap to the other in a month near
    /// an equinox on the 240-hour days of 68, 84, 86, 92 and 94, whose poles
    /// take turns as the warmest, and by 1–40° near the equator for 73, 75
    /// and 91. With the warm centre they settle: 68, 84, 86, 92 and 94 in 4
    /// or 5 years without relaxing, 73, 75 and 91 relaxed in 38 to 55.
    /// Before ticket M4-17 the sea surface, with the winds and currents of
    /// the energy balance alone, was periodic at every corner (since ticket
    /// M4-15).
    ///
    /// Corner 114 (1,500 km, the largest gravity, 8-hour days, a 90-day
    /// year, 2,500 W/m², the most water, 10 bar) from the lateral mixing of
    /// ticket M4-54 (the owner's decision) until the stable column of ticket
    /// M4-58: its loop, one of the water worlds of 10 bar, 8-hour days and a
    /// 90-day year that stay chaotic on these 1,000 cells (their subtropical
    /// fronts one cell wide, which the mixing widens on 10,000 cells but not
    /// here), changed by 0.060 K in its 100th year at seed 3 (it settled in
    /// exactly 100 before the mixing), while every other model of the planet
    /// settled; on 10,000 cells it settled in 64 years. With the stable
    /// column, whose upwelled water no longer warms its colder equatorial
    /// sea, it settles in 69 years at seed 3 and the list is empty again
    /// (the ticket's scan of the 135 planets at seeds 1 to 3: corner 112 at
    /// seed 1 the one loop not periodic after 100 years, 1.74 K in its last
    /// year; `main` had two, corner 114 at seeds 2 and 3).
    const UNSETTLED_SEA_SURFACE: [u32; 0] = [];

    /// The corners whose moisture is not periodic after its years (20 since
    /// ticket M4-23, 10 before): none since its periodic state starts from no
    /// vapour and steps each year's annual water budget (ticket M4-22, whose
    /// slowest corners, 85, 87 and 93, settled in 9 years and 21, 23, 83 and
    /// 95 in 10, corner 83 with a last change of 9.7 × 10⁻⁷ kg/m², just
    /// within the tolerance), and since that step preconditions a
    /// Newton–Krylov step of the year map (ticket M4-23) every one within 7
    /// years (87 and 93; 81, 83, 85, 95, 113 and 115 in 6). Before, 16 planets
    /// without water (whose only ocean is the cells at the sea level) at the
    /// largest radius did not: 5, 7, 17, 19, 21, 23, 69, 71, 77, 79, 81, 83,
    /// 85, 87, 93 and 95, with last changes from 1.8 × 10⁻⁶ to 61 kg/m²,
    /// their vapour draining from the start `r_c W_s` for decades where the
    /// air hardly moves (corner 93: a polar cell with winds below 1 mm/s;
    /// 231 years to the tolerance without the step).
    const UNSETTLED_MOISTURE: [u32; 0] = [];

    /// The planets of `the_orbits_at_their_bounds_generate_finite_worlds`
    /// (by their index there) whose coupled sea surface is not periodic
    /// after its 100 years: none since the circulation takes the sea-level
    /// temperatures bounded at the critical temperature of water, 647.096 K
    /// (ticket M4-26; `circulation`, "The temperature bound"). Until then
    /// (tickets M4-17, M4-20, M4-21, M4-10): Earth at e = 0.99, whose
    /// monthly winds reached about 700 m/s (last change 201 K), since ticket
    /// M4-17; and since the zenith angle law of the albedo (ticket M4-10) the
    /// thin, fast one at obliquity 90° and e = 0.99 under 2,500 W/m², whose
    /// month of periapsis spans 485 K to 14,000 K and whose winds reached
    /// 13,000 m/s: relaxed from year 4, it drifted for 70 years (the relaxed
    /// loop's `λ` 0.96 to 1.13, a mode of gain above 1 through the coastal
    /// upwelling of up to 3 × 10⁹ m³/s, whose heat returned about
    /// 4,000 W/m² to the ocean) and then wandered, changing by 65–105 K a
    /// year after 100 to 400 years (with the `P₂` form of the albedo it
    /// settled relaxed in 80 years, since the relaxation of ticket M4-20).
    /// Neither a factor of the relaxation nor a cap on the winds settled it
    /// at every seed; with the bound it settles in 18 years and Earth at
    /// e = 0.99 in 11, and no other planet of the bounds tests changes (no
    /// month above the bound reaches their circulation in any year at seeds
    /// 1–3, at most 572 K), measured by the scratch tools of ticket M4-26
    /// and its review. The thick, slow one at obliquity 90° and e = 0.99, whose
    /// thermal equator jumped from one cap to the other, settles since the
    /// continuous thermal equator of ticket M4-21.
    const UNSETTLED_ORBITS: [usize; 0] = [];

    /// Checks that the warnings of `world`, the planet `corner` of
    /// [`bound_planets`] (Earth, or another planet of the bounds tests, for
    /// `None`), are those of the Climate stage for the models that did not
    /// settle (ticket M4-16): in the stage's name, the energy balance's if
    /// the corner is in [`UNSETTLED_ENERGY_BALANCE`], then the currents',
    /// the sea surface's and the moisture's likewise, and no other.
    fn assert_warnings(corner: Option<u32>, world: &World) {
        let unsettled = |corners: &[u32]| corner.is_some_and(|c| corners.contains(&c));
        assert_warned(
            &format!("corner {corner:?}"),
            world,
            [
                unsettled(&UNSETTLED_ENERGY_BALANCE),
                unsettled(&UNCONVERGED_CURRENTS),
                unsettled(&UNSETTLED_SEA_SURFACE),
                unsettled(&UNSETTLED_MOISTURE),
            ],
        );
    }

    /// Checks that the warnings of `world` (the planet `what`) are those of
    /// the Climate stage for the models that did not settle, in the stage's
    /// name: the energy balance's, the currents' (a basin's solve), the sea
    /// surface's and the moisture's where `unsettled` says so, in that
    /// order, and no other.
    fn assert_warned(what: &str, world: &World, unsettled: [bool; 4]) {
        let expected: Vec<(&str, &str)> = [
            (unsettled[0], "the energy balance without currents"),
            (unsettled[1], "the currents"),
            (
                unsettled[2],
                "the sea surface coupled with its winds and currents",
            ),
            (unsettled[3], "the moisture"),
        ]
        .into_iter()
        .filter(|&(warned, _)| warned)
        .map(|(_, model)| ("climate", model))
        .collect();
        // The model a message names: its words before the verb ("the
        // currents" for the currents' "the currents of 1 of the 1 ocean
        // basins did not reach the solver's tolerance"); the whole message
        // for any other warning, which then fails the comparison.
        let warned: Vec<(&str, &str)> = world
            .warnings
            .iter()
            .map(|w| {
                let model = if w.message.starts_with("the currents of ")
                    && w.message.contains(" did not reach the solver's tolerance ")
                {
                    "the currents"
                } else {
                    w.message
                        .split(" did not reach its periodic state in ")
                        .next()
                        .unwrap_or(&w.message)
                };
                (w.stage.as_str(), model)
            })
            .collect();
        assert_eq!(warned, expected, "{what}: {:#?}", world.warnings);
    }

    /// Generates the planet `p` with `settings` (seed 3) and checks that the
    /// world runs to Hydrology with a finite sea level and finite fields;
    /// returns the world.
    fn assert_finite_world(p: &PlanetParams, settings: &Settings) -> World {
        let world = generate(p, settings, 3, &mut |_| {}).expect("a partial world");
        assert_eq!(
            world.stages,
            ["grid", "tectonics", "crust", "climate", "erosion"],
            "{p:?}"
        );
        // Checked here as well as by the runner's debug assertion, so that
        // release builds check it too.
        assert!(world.sea_level_m.is_finite(), "{p:?}");
        for field in &world.fields {
            assert!(
                field.values.iter().all(|v| v.is_finite()),
                "{}: {p:?}",
                field.name
            );
        }
        world
    }

    /// Generates the planets of [`bound_planets`] that `keep` keeps
    /// ([`assert_finite_world`]) and checks their warnings
    /// ([`assert_warnings`]). Release builds run every corner kept; debug
    /// builds, where the climate takes several seconds a planet (more for
    /// one whose coupled sea surface runs many years), the corners whose
    /// index halved is a multiple of 8 (8 of each radius; none of them warns
    /// of the coupled sea surface since ticket M4-20, which settled 17, 48,
    /// 64, 96 and 112, relaxed; since ticket M4-21 0, 16, 17, 48, 64, 65, 80
    /// and 81 relax, and 96 and 112 settle without; 17 and 81 warned of the
    /// moisture until ticket M4-22; 16 warned of the energy balance from
    /// ticket M4-10 to ticket M4-24; with the mixed layer of ticket M4-37 16,
    /// 17, 48, 49, 80 and 81 relax and 96 takes 89 years; with the Ekman
    /// overturning of ticket M4-49 16, 49, 80, 112 and 113 relax and 48 and
    /// 96 are accelerated from their stall, settling in 33 and 16 years, 79
    /// and 18 without it, a scratch scan of that ticket; with the equatorial
    /// easterly and the thermocline of ticket M4-52 48, 49, 64, 80, 96, 112
    /// and 113 relax, from years 6, 10, 13, 9, 6, 4 and 6, the slowest 112 in
    /// 41 years, that ticket's scratch probe) and Earth.
    fn assert_finite_worlds(keep: impl Fn(Option<u32>) -> bool) {
        let settings = bounds_settings();
        let debug = cfg!(debug_assertions);
        let mut ran = 0;
        for (corner, p) in bound_planets() {
            if !keep(corner) || (debug && corner.is_some_and(|c| (c >> 1) % 8 != 0)) {
                continue;
            }
            ran += 1;
            let world = assert_finite_world(&p, &settings);
            assert_warnings(corner, &world);
        }
        assert!(ran >= 8, "{ran} planets");
    }

    #[test]
    fn the_orbits_at_their_bounds_generate_finite_worlds() {
        // The parameters that the corners keep at Earth's values, at their
        // bounds, with the strongest seasons the Climate stage meets
        // (review of ticket M4-07): obliquity 90° and e = 0.99 under
        // 2,500 W/m² on a thin, fast planet (monthly means beyond
        // 10,000 K, tickets M4-02 and M4-06) and under 400 W/m² on a thick,
        // slow one; obliquity 180° and 0 with the perihelion at 270° and
        // e = 0.99; and no continental crust and only continental crust.
        let earth = PlanetParams::earth();
        let planets = [
            PlanetParams {
                obliquity_rad: core::f64::consts::FRAC_PI_2,
                orbital_eccentricity: 0.99,
                stellar_flux_w_m2: PlanetParams::MAX_STELLAR_FLUX_W_M2,
                rotation_period_s: PlanetParams::MIN_ROTATION_PERIOD_S,
                surface_pressure_pa: PlanetParams::MIN_SURFACE_PRESSURE_PA,
                ..earth.clone()
            },
            PlanetParams {
                obliquity_rad: core::f64::consts::FRAC_PI_2,
                orbital_eccentricity: 0.99,
                stellar_flux_w_m2: PlanetParams::MIN_STELLAR_FLUX_W_M2,
                rotation_period_s: PlanetParams::MAX_ROTATION_PERIOD_S,
                surface_pressure_pa: PlanetParams::MAX_SURFACE_PRESSURE_PA,
                ..earth.clone()
            },
            PlanetParams {
                obliquity_rad: core::f64::consts::PI,
                ..earth.clone()
            },
            PlanetParams {
                obliquity_rad: 0.0,
                orbital_eccentricity: 0.99,
                perihelion_longitude_rad: 1.5 * core::f64::consts::PI,
                ..earth.clone()
            },
            PlanetParams {
                continental_crust_fraction: 0.0,
                ..earth.clone()
            },
            PlanetParams {
                continental_crust_fraction: 1.0,
                ..earth.clone()
            },
        ];
        let settings = bounds_settings();
        for (k, p) in planets.iter().enumerate() {
            assert_eq!(p.validate(), Ok(()), "{p:?}");
            // Each settles (the scratch tools of tickets M4-16, M4-17,
            // M4-20, M4-21, M4-10, M4-24, M4-25 and M4-26; the energy
            // balance of the first cycled with the step's sunlight at the
            // sub-steps' starts, ticket M4-24; the coupled sea surface of the
            // first and the fourth did not settle until ticket M4-26).
            let world = assert_finite_world(p, &settings);
            assert_warned(
                &format!("orbit {k}"),
                &world,
                [false, false, UNSETTLED_ORBITS.contains(&k), false],
            );
        }
    }

    #[test]
    fn the_bounds_of_the_planet_parameters_generate_finite_worlds_at_the_lower_radius() {
        // Earth and the 64 corners at the lowest radius, 1,500 km.
        assert_finite_worlds(|corner| corner.is_none_or(|c| c & 1 == 0));
    }

    #[test]
    fn the_bounds_of_the_planet_parameters_generate_finite_worlds_at_the_upper_radius() {
        // The 64 corners at the largest radius, 13,000 km.
        assert_finite_worlds(|corner| corner.is_some_and(|c| c & 1 == 1));
    }

    #[test]
    fn next_stage_is_the_first_stage_not_run() {
        let mut world = generate_through_crust(
            &PlanetParams::earth(),
            &Settings {
                cells: 1_000,
                allow_partial: true,
                ..Settings::default()
            },
            1,
        )
        .expect("a partial world");
        // No stage is skipped since ticket M4-07: a world without its
        // climate goes on with Climate.
        for k in 0..StageId::PIPELINE.len() {
            world.stages = StageId::PIPELINE[..k]
                .iter()
                .map(|s| s.name().to_owned())
                .collect();
            assert_eq!(next_stage(&world), Some(StageId::PIPELINE[k]), "{k}");
        }
        world.stages = StageId::PIPELINE
            .iter()
            .map(|s| s.name().to_owned())
            .collect();
        assert_eq!(next_stage(&world), None);
        world.stages.retain(|s| s != "climate");
        assert_eq!(next_stage(&world), Some(StageId::Climate));
        world.stages = StageId::PIPELINE
            .iter()
            .map(|s| s.name().to_owned())
            .collect();
        // With climate and erosion repeated, as they will be (M7-01).
        world.stages.extend(["climate".into(), "erosion".into()]);
        assert_eq!(next_stage(&world), None);
        world.stages.retain(|s| s != "hydrology");
        assert_eq!(next_stage(&world), Some(StageId::Hydrology));
    }

    #[test]
    fn errors_display_and_chain() {
        use std::error::Error;

        let not_implemented = SimError::NotImplemented {
            stage: StageId::Tectonics,
        };
        assert_eq!(
            not_implemented.to_string(),
            "stage `tectonics` is not implemented yet"
        );
        assert!(not_implemented.source().is_none());

        let params = SimError::from(ParamError::OutOfRange {
            name: "cells",
            value: 999.0,
        });
        assert_eq!(
            params.to_string(),
            "invalid parameters: cells is out of range: 999"
        );
        assert!(params.source().is_some());

        let field = SimError::from(FieldError::Duplicate {
            name: "cell_area".into(),
        });
        assert_eq!(
            field.to_string(),
            "invalid stage output: the world already has a field `cell_area`"
        );
        assert!(field.source().is_some());

        let grid = SimError::Grid(BuildError::TooMany { n: 715_827_885 });
        assert_eq!(
            grid.to_string(),
            "cannot build the grid: a grid has at most 715827884 cells, got 715827885"
        );
        assert!(grid.source().is_some());
    }
}

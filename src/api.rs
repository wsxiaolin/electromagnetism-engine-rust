//! JSON request/response adapter for the data-only electromagnetism core.
//!
//! The request uses SI units and has this shape (all fields are optional):
//!
//! ```json
//! {
//!   "charges": [{
//!     "id": 1, "bodyId": 10, "modelId": "Positive Charge",
//!     "position": [0.0, 0.0, 0.0], "velocity": [0.0, 0.0, 0.0],
//!     "chargeC": 1e-7
//!   }],
//!   "barMagnets": [{
//!     "id": 20, "bodyId": 20, "position": [0.0, 0.0, 0.0],
//!     "axis": [0.0, 1.0, 0.0], "lengthM": 6.0,
//!     "strengthAm2": 1.0, "segmentCount": 10
//!   }],
//!   "compasses": [{
//!     "id": 30, "bodyId": 30, "position": [0.0, 0.0, 0.0],
//!     "direction": [0.0, 0.0, 1.0], "strengthAm2": 1.0
//!   }],
//!   "uniformElectricField": {"strengthVPerM": 1000.0, "angleDegrees": 0.0},
//!   "uniformMagneticField": {"strengthTesla": 1000.0, "direction": 1.0},
//!   "minimumDistanceM": 1e-6,
//!   "fieldQueries": [{"position": [1.0, 0.0, 0.0]}],
//!   "fieldLines": [{"field": "electric", "start": [0.0, 0.0, 0.0]}]
//! }
//! ```
//!
//! Omitted component/query/line arrays are empty. Omitted or `null` uniform
//! field objects disable that uniform field; an empty object enables it at its
//! documented defaults. Positions, lengths, velocities, line spacing, E, B,
//! charge, dipole moment, force and torque use SI units. Vector values are
//! three-number arrays in x/y/z order. IDs are non-negative JSON integers that
//! fit in `u64`; omitted `bodyId` defaults to the object's `id`.
//!
//! Charge `modelId` is case-sensitive and accepts exactly `Positive Charge`,
//! `Negative Charge`, `Positive Test Charge`, and `Negative Test Charge`. Their
//! default charges are +1e-7, -1e-7, +1e-12, and -1e-12 C respectively; an
//! explicit `chargeC` overrides that default. Unity's electric-field behavior
//! ignores source charges with `|q| <= 1e-10 C`, so the default test charges
//! still feel external fields (and receive qE force) but do not contribute to
//! electric-field queries or automatically seed lines. Field lines in this API
//! always start at the caller-provided `start` point.
//!
//! Bar magnets default to +Y axis, 6 m length, 1 A·m² total moment, and 10
//! segments. Their discretized dipoles share `bodyId`; the force response has
//! one `magneticDipole` sample per generated segment, not one aggregate sample.
//! Compasses are response-only probes, default to +Z direction and 1 A·m²
//! strength, and never contribute to source fields.
//!
//! `uniformElectricField` defaults to 1000 V/m and 0 degrees, yielding
//! `(E sin(theta), 0, E cos(theta))`. `uniformMagneticField` defaults to 1000 T
//! and direction +1, yielding `(0, -direction * B, 0)`. `fieldQueries` entries
//! contain `position` and optional `excludeBodyId`. `fieldLines` entries have
//! `field` (`electric` or `magnetic`), `start`, optional `direction` (+1 by
//! default), optional `excludeBodyId`, and optional `config`. A line config can
//! override `integrator` (`euler`, `midpoint`, or `rungeKutta4`/`rk4`),
//! `segmentLengthM`, `minStepFactor`, `maxStepFactor`, `errorToleranceFactor`,
//! `halfErrorToleranceFactor`, `maxSegments`, `segmentLimit`, `backTolerance`,
//! `stopTolerance`, and `bounds` (`{"min":[x,y,z],"max":[x,y,z]}`). Electric
//! lines use the desktop electric defaults; magnetic lines use
//! `FieldLineConfig::default()`.
//!
//! `minimumDistanceM` optionally overrides the softened point-source distance;
//! invalid values fall back to the core default. The response has
//! `engineVersion`, `fieldQueries`, `fieldLines`, and `forces`. Query vectors
//! are returned as `electricFieldVPerM` and `magneticFieldTesla`; line points
//! are arrays of xyz triples; force entries use `kind` (`charge`,
//! `magneticDipole`, or `compass`), IDs, `position`, `forceN`, `torqueNm`, and
//! `valid`. The default softened source distance is
//! `DEFAULT_MINIMUM_DISTANCE_M`.

use serde::{Deserialize, Serialize};

use crate::field_lines::{FieldLineBounds, FieldLineConfig, FieldLineIntegrator, trace_field_line};
use crate::math::Vec3;
use crate::physics::{
    BarMagnet, Charge, CompassProbe, DEFAULT_MINIMUM_DISTANCE_M, ForceSample, ForceTargetKind,
    UniformFields, World,
};

/// Process one JSON request and return its JSON response.
///
/// Parse and schema errors are returned with an `invalid request JSON/schema`
/// prefix; unsupported charge model IDs and invalid bar-magnet segment counts
/// are reported as request errors as well.
pub fn process_json(input: &str) -> Result<String, String> {
    let request: Request = serde_json::from_str(input)
        .map_err(|error| format!("invalid request JSON/schema: {error}"))?;

    let mut world = World::new();
    world.minimum_distance_m = request
        .minimum_distance_m
        .unwrap_or(DEFAULT_MINIMUM_DISTANCE_M);

    for charge in request.charges {
        let default_charge_c = default_charge_for_model(&charge.model_id).ok_or_else(|| {
            format!(
                "invalid request: unsupported charge modelId {:?}; expected exactly Positive Charge, Negative Charge, Positive Test Charge, or Negative Test Charge",
                charge.model_id
            )
        })?;
        let body_id = charge.body_id.unwrap_or(charge.id);
        world.add_charge(Charge::new(
            charge.id,
            body_id,
            vec3(charge.position),
            vec3(charge.velocity.unwrap_or([0.0; 3])),
            charge.charge_c.unwrap_or(default_charge_c),
        ));
    }

    for magnet in request.bar_magnets {
        let segment_count = magnet.segment_count;
        if segment_count == 0 {
            return Err(format!(
                "invalid request: barMagnets entry with id {} must have segmentCount greater than zero",
                magnet.id
            ));
        }
        world.add_bar_magnet(BarMagnet::new(
            magnet.id,
            magnet.body_id.unwrap_or(magnet.id),
            vec3(magnet.position),
            vec3(magnet.axis),
            magnet.length_m,
            magnet.strength_am2,
            segment_count,
        ));
    }

    for compass in request.compasses {
        world.add_compass(CompassProbe::new(
            compass.id,
            compass.body_id.unwrap_or(compass.id),
            vec3(compass.position),
            vec3(compass.direction),
            compass.strength_am2,
        ));
    }

    let mut uniform_fields = UniformFields::default();
    if let Some(field) = request.uniform_electric_field {
        let theta = field.angle_degrees.to_radians();
        uniform_fields.electric_v_per_m = Vec3::new(
            field.strength_v_per_m * theta.sin(),
            0.0,
            field.strength_v_per_m * theta.cos(),
        );
    }
    if let Some(field) = request.uniform_magnetic_field {
        uniform_fields.magnetic_tesla =
            Vec3::new(0.0, -field.direction * field.strength_tesla, 0.0);
    }
    world.uniform_fields = uniform_fields;

    let field_queries = request
        .field_queries
        .into_iter()
        .map(|query| {
            let position = vec3(query.position);
            FieldQueryResponse {
                position: query.position,
                electric_field_v_per_m: world
                    .electric_field_at(position, query.exclude_body_id)
                    .into(),
                magnetic_field_tesla: world
                    .magnetic_field_at(position, query.exclude_body_id)
                    .into(),
            }
        })
        .collect();

    let field_lines = request
        .field_lines
        .into_iter()
        .map(|line| {
            let config = line.config.unwrap_or_default().into_core_config(line.field);
            let start = vec3(line.start);
            let points = match line.field {
                FieldKind::Electric => trace_field_line(
                    |position| world.electric_field_at(position, line.exclude_body_id),
                    start,
                    line.direction,
                    config,
                ),
                FieldKind::Magnetic => trace_field_line(
                    |position| world.magnetic_field_at(position, line.exclude_body_id),
                    start,
                    line.direction,
                    config,
                ),
            };
            FieldLineResponse {
                field: line.field,
                direction: line.direction,
                points: points.into_iter().map(Into::into).collect(),
            }
        })
        .collect();

    let forces = world
        .force_samples()
        .into_iter()
        .map(ForceResponse::from)
        .collect();

    serde_json::to_string(&Response {
        engine_version: crate::ENGINE_VERSION,
        field_queries,
        field_lines,
        forces,
    })
    .map_err(|error| format!("failed to serialize response JSON: {error}"))
}

fn default_charge_for_model(model_id: &str) -> Option<f64> {
    match model_id {
        "Positive Charge" => Some(1.0e-7),
        "Negative Charge" => Some(-1.0e-7),
        "Positive Test Charge" => Some(1.0e-12),
        "Negative Test Charge" => Some(-1.0e-12),
        _ => None,
    }
}

#[inline]
fn vec3(value: [f64; 3]) -> Vec3 {
    Vec3::from(value)
}

#[derive(Debug, Default, Deserialize)]
#[serde(default, rename_all = "camelCase", deny_unknown_fields)]
struct Request {
    charges: Vec<ChargeRequest>,
    bar_magnets: Vec<BarMagnetRequest>,
    compasses: Vec<CompassRequest>,
    uniform_electric_field: Option<UniformElectricFieldRequest>,
    uniform_magnetic_field: Option<UniformMagneticFieldRequest>,
    field_queries: Vec<FieldQueryRequest>,
    field_lines: Vec<FieldLineRequest>,
    minimum_distance_m: Option<f64>,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
struct ChargeRequest {
    id: u64,
    model_id: String,
    position: [f64; 3],
    #[serde(default)]
    body_id: Option<u64>,
    #[serde(default)]
    velocity: Option<[f64; 3]>,
    #[serde(default)]
    charge_c: Option<f64>,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
struct BarMagnetRequest {
    id: u64,
    position: [f64; 3],
    #[serde(default = "default_bar_axis")]
    axis: [f64; 3],
    #[serde(default = "default_bar_length_m")]
    length_m: f64,
    #[serde(default = "default_bar_strength_am2")]
    strength_am2: f64,
    #[serde(default = "default_bar_segment_count")]
    segment_count: usize,
    #[serde(default)]
    body_id: Option<u64>,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
struct CompassRequest {
    id: u64,
    position: [f64; 3],
    #[serde(default = "default_compass_direction")]
    direction: [f64; 3],
    #[serde(default = "default_compass_strength_am2")]
    strength_am2: f64,
    #[serde(default)]
    body_id: Option<u64>,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
struct UniformElectricFieldRequest {
    #[serde(default = "default_electric_strength_v_per_m")]
    strength_v_per_m: f64,
    #[serde(default)]
    angle_degrees: f64,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
struct UniformMagneticFieldRequest {
    #[serde(default = "default_magnetic_strength_tesla")]
    strength_tesla: f64,
    #[serde(default = "default_magnetic_direction")]
    direction: f64,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
struct FieldQueryRequest {
    position: [f64; 3],
    #[serde(default)]
    exclude_body_id: Option<u64>,
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
struct FieldLineRequest {
    field: FieldKind,
    start: [f64; 3],
    #[serde(default = "default_line_direction")]
    direction: f64,
    #[serde(default)]
    exclude_body_id: Option<u64>,
    #[serde(default)]
    config: Option<FieldLineConfigRequest>,
}

#[derive(Clone, Copy, Debug, Deserialize, Serialize)]
#[serde(rename_all = "lowercase")]
enum FieldKind {
    Electric,
    Magnetic,
}

#[derive(Clone, Copy, Debug, Deserialize)]
#[serde(rename_all = "camelCase")]
enum IntegratorRequest {
    Euler,
    Midpoint,
    #[serde(alias = "rk4")]
    RungeKutta4,
}

impl From<IntegratorRequest> for FieldLineIntegrator {
    fn from(value: IntegratorRequest) -> Self {
        match value {
            IntegratorRequest::Euler => Self::Euler,
            IntegratorRequest::Midpoint => Self::Midpoint,
            IntegratorRequest::RungeKutta4 => Self::RungeKutta4,
        }
    }
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
struct FieldLineConfigRequest {
    #[serde(default)]
    integrator: Option<IntegratorRequest>,
    #[serde(default)]
    segment_length_m: Option<f64>,
    #[serde(default)]
    min_step_factor: Option<f64>,
    #[serde(default)]
    max_step_factor: Option<f64>,
    #[serde(default)]
    error_tolerance_factor: Option<f64>,
    #[serde(default)]
    half_error_tolerance_factor: Option<f64>,
    #[serde(default)]
    max_segments: Option<usize>,
    #[serde(default)]
    segment_limit: Option<f64>,
    #[serde(default)]
    back_tolerance: Option<f64>,
    #[serde(default)]
    stop_tolerance: Option<f64>,
    #[serde(default)]
    bounds: Option<FieldLineBoundsRequest>,
}

impl Default for FieldLineConfigRequest {
    fn default() -> Self {
        Self {
            integrator: None,
            segment_length_m: None,
            min_step_factor: None,
            max_step_factor: None,
            error_tolerance_factor: None,
            half_error_tolerance_factor: None,
            max_segments: None,
            segment_limit: None,
            back_tolerance: None,
            stop_tolerance: None,
            bounds: None,
        }
    }
}

impl FieldLineConfigRequest {
    fn into_core_config(self, field: FieldKind) -> FieldLineConfig {
        let defaults = match field {
            FieldKind::Electric => FieldLineConfig::electric(false),
            FieldKind::Magnetic => FieldLineConfig::default(),
        };
        FieldLineConfig {
            integrator: self
                .integrator
                .map(Into::into)
                .unwrap_or(defaults.integrator),
            segment_length: self.segment_length_m.unwrap_or(defaults.segment_length),
            min_step_factor: self.min_step_factor.unwrap_or(defaults.min_step_factor),
            max_step_factor: self.max_step_factor.unwrap_or(defaults.max_step_factor),
            error_tolerance_factor: self
                .error_tolerance_factor
                .unwrap_or(defaults.error_tolerance_factor),
            half_error_tolerance_factor: self
                .half_error_tolerance_factor
                .unwrap_or(defaults.half_error_tolerance_factor),
            max_segments: self.max_segments.unwrap_or(defaults.max_segments),
            segment_limit: self.segment_limit.unwrap_or(defaults.segment_limit),
            back_tolerance: self.back_tolerance.unwrap_or(defaults.back_tolerance),
            stop_tolerance: self.stop_tolerance.unwrap_or(defaults.stop_tolerance),
            bounds: self.bounds.map(Into::into).or(defaults.bounds),
        }
    }
}

#[derive(Debug, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
struct FieldLineBoundsRequest {
    min: [f64; 3],
    max: [f64; 3],
}

impl From<FieldLineBoundsRequest> for FieldLineBounds {
    fn from(value: FieldLineBoundsRequest) -> Self {
        Self::new(vec3(value.min), vec3(value.max))
    }
}

#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct Response {
    engine_version: &'static str,
    field_queries: Vec<FieldQueryResponse>,
    field_lines: Vec<FieldLineResponse>,
    forces: Vec<ForceResponse>,
}

#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct FieldQueryResponse {
    position: [f64; 3],
    electric_field_v_per_m: [f64; 3],
    magnetic_field_tesla: [f64; 3],
}

#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct FieldLineResponse {
    field: FieldKind,
    direction: f64,
    points: Vec<[f64; 3]>,
}

#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct ForceResponse {
    kind: &'static str,
    id: u64,
    body_id: u64,
    position: [f64; 3],
    force_n: [f64; 3],
    torque_nm: [f64; 3],
    valid: bool,
}

impl From<ForceSample> for ForceResponse {
    fn from(sample: ForceSample) -> Self {
        let kind = match sample.kind {
            ForceTargetKind::Charge => "charge",
            ForceTargetKind::MagneticDipole => "magneticDipole",
            ForceTargetKind::Compass => "compass",
        };
        Self {
            kind,
            id: sample.id,
            body_id: sample.body_id,
            position: sample.position_m.into(),
            force_n: sample.force_n.into(),
            torque_nm: sample.torque_nm.into(),
            valid: sample.valid,
        }
    }
}

const fn default_bar_axis() -> [f64; 3] {
    [0.0, 1.0, 0.0]
}

const fn default_bar_length_m() -> f64 {
    6.0
}

const fn default_bar_strength_am2() -> f64 {
    1.0
}

const fn default_bar_segment_count() -> usize {
    10
}

const fn default_compass_direction() -> [f64; 3] {
    [0.0, 0.0, 1.0]
}

const fn default_compass_strength_am2() -> f64 {
    1.0
}

const fn default_electric_strength_v_per_m() -> f64 {
    1000.0
}

const fn default_magnetic_strength_tesla() -> f64 {
    1000.0
}

const fn default_magnetic_direction() -> f64 {
    1.0
}

const fn default_line_direction() -> f64 {
    1.0
}

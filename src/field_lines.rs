//! Numerical tracing of electric and magnetic field lines.
//!
//! The module deliberately contains no rendering, transform, or threading code. A
//! caller supplies a field evaluator and receives the sampled points of one line.

use crate::math::Vec3;

/// The integration method used for one field-line step.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FieldLineIntegrator {
    /// First-order explicit Euler integration.
    Euler,
    /// Second-order midpoint integration.
    Midpoint,
    /// Classical fourth-order Runge-Kutta integration.
    RungeKutta4,
}

/// An axis-aligned box in field-space coordinates.
///
/// The lower and upper corners are inclusive. Both corners are public so a
/// caller can construct the bounds without an adapter type.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FieldLineBounds {
    pub min: Vec3,
    pub max: Vec3,
}

impl FieldLineBounds {
    /// Creates a box from its lower and upper corners.
    pub fn new(min: Vec3, max: Vec3) -> Self {
        Self { min, max }
    }

    fn contains(&self, point: Vec3) -> bool {
        point.is_finite()
            && self.min.is_finite()
            && self.max.is_finite()
            && self.min.x <= self.max.x
            && self.min.y <= self.max.y
            && self.min.z <= self.max.z
            && point.x >= self.min.x
            && point.x <= self.max.x
            && point.y >= self.min.y
            && point.y <= self.max.y
            && point.z >= self.min.z
            && point.z <= self.max.z
    }
}

/// Parameters for [`trace_field_line`].
///
/// The adaptive controller uses `segment_length` as its reference step. The
/// four factor fields express the Unity controller's `.2`, `3`, `.2`, and `.1`
/// multipliers respectively, so changing `segment_length` keeps the controller
/// scaled with the new line spacing.
///
/// `bounds` takes precedence over the compatibility `segment_limit`. When no
/// bounds are supplied, `segment_limit` limits the `x` and `z` displacement from
/// the seed point. This mirrors Unity's horizontal extent check while keeping
/// this API independent from a scene transform.
pub struct FieldLineConfig {
    /// One-step integration method. Midpoint is the Unity default.
    pub integrator: FieldLineIntegrator,
    /// Reference spacing between samples, in field-space units.
    pub segment_length: f64,
    /// Minimum adaptive step as a multiple of `segment_length`.
    pub min_step_factor: f64,
    /// Maximum adaptive step as a multiple of `segment_length`.
    pub max_step_factor: f64,
    /// Error threshold for reducing the next step, as a multiple of the
    /// reference segment length.
    pub error_tolerance_factor: f64,
    /// Error threshold for increasing the next step, as a multiple of the
    /// reference segment length.
    pub half_error_tolerance_factor: f64,
    /// Maximum number of accepted segments. The returned vector can therefore
    /// contain at most `max_segments + 1` points, including the seed.
    pub max_segments: usize,
    /// Horizontal extent used when `bounds` is `None`.
    pub segment_limit: f64,
    /// Stop when consecutive unit directions have a dot product below this
    /// value. The manager uses `0.5` for magnetic lines and `0.8` for electric
    /// lines.
    pub back_tolerance: f64,
    /// Stop when a new point is closer than this multiple of the minimum step
    /// to one of the last four points. Set it below zero to disable this check.
    pub stop_tolerance: f64,
    /// Optional explicit axis-aligned bounds for the trace.
    pub bounds: Option<FieldLineBounds>,
}

impl Default for FieldLineConfig {
    fn default() -> Self {
        Self {
            integrator: FieldLineIntegrator::Midpoint,
            // FieldlineManager's desktop and magnetic defaults both use .005.
            segment_length: 0.005,
            min_step_factor: 0.2,
            max_step_factor: 3.0,
            error_tolerance_factor: 0.2,
            half_error_tolerance_factor: 0.1,
            max_segments: 100,
            segment_limit: 1.1,
            back_tolerance: 0.5,
            stop_tolerance: 0.95,
            bounds: None,
        }
    }
}

impl FieldLineConfig {
    /// Returns the magnetic-line defaults used by `FieldlineManager`.
    pub fn magnetic() -> Self {
        Self::default()
    }

    /// Returns the electric-line defaults used by `FieldlineManager`.
    ///
    /// Desktop electric lines use a `.005` segment length. Unity uses `.01` on
    /// mobile devices to reduce the amount of work per frame.
    pub fn electric(mobile: bool) -> Self {
        Self {
            segment_length: if mobile { 0.01 } else { 0.005 },
            back_tolerance: 0.8,
            ..Self::default()
        }
    }
}

/// Traces one field line from `start`.
///
/// The differential equation is integrated as
/// `dx/ds = direction * field(x) / |field(x)|`. The default midpoint method is
/// followed by step doubling: one full step is compared with two half steps by
/// their L1 position error, and the refined two-half-step result is accepted.
/// The adaptive controller retains the Unity thresholds and multipliers.
///
/// A field value of zero, a non-finite field or position, a configured boundary,
/// a direction reversal, or a close return to one of the last four samples stops
/// the line. The seed is retained in the result even when no valid step can be
/// taken. The step-doubling implementation uses the actual trial step in the
/// midpoint and Runge-Kutta stages. This is mathematically consistent for an
/// adaptive step and preserves the intended Unity behavior while avoiding the
/// fixed-step stage evaluation that would otherwise make the error estimate
/// invalid.
pub fn trace_field_line<F>(
    field: F,
    start: Vec3,
    direction: f64,
    config: FieldLineConfig,
) -> Vec<Vec3>
where
    F: Fn(Vec3) -> Vec3,
{
    if !start.is_finite() {
        return Vec::new();
    }

    let mut points = Vec::with_capacity(config.max_segments.saturating_add(1));
    points.push(start);

    if !direction.is_finite() || direction == 0.0 || !within_trace_bounds(&config, start, start) {
        return points;
    }

    let base_step = config.segment_length.abs();
    if !base_step.is_finite() || base_step == 0.0 || config.max_segments == 0 {
        return points;
    }

    let min_factor = finite_positive_or(config.min_step_factor, 0.2);
    let max_factor = finite_positive_or(config.max_step_factor, 3.0);
    let tolerance_factor = finite_nonnegative_or(config.error_tolerance_factor, 0.2);
    let half_tolerance_factor = finite_nonnegative_or(config.half_error_tolerance_factor, 0.1);
    let minimum_step = (base_step * min_factor).min(base_step * max_factor);
    let maximum_step = (base_step * min_factor).max(base_step * max_factor);
    let error_tolerance = base_step * tolerance_factor;
    let half_error_tolerance = base_step * half_tolerance_factor;

    let mut step_size = base_step.clamp(minimum_step, maximum_step);
    let mut position = start;
    let mut last_direction: Option<Vec3> = None;

    for _ in 0..config.max_segments {
        let current_direction = match normalized_direction(&field, position, direction) {
            Some(value) => value,
            None => break,
        };

        if let Some(previous) = last_direction {
            if previous.dot(current_direction) < config.back_tolerance {
                break;
            }
        }

        let full_step = integrate_step(&field, position, direction, step_size, config.integrator);
        let half_step = integrate_step(
            &field,
            position,
            direction,
            step_size * 0.5,
            config.integrator,
        );
        let refined_step = match half_step {
            Some(first_half) => integrate_step(
                &field,
                first_half,
                direction,
                step_size * 0.5,
                config.integrator,
            ),
            None => None,
        };

        // A failed full trial is only an error-estimation failure. If the
        // refined path is valid, retain it. A failed refined path means the
        // field vanished on the path and terminates the line.
        let candidate = match (full_step, refined_step) {
            (Some(full), Some(refined)) => {
                let error = l1_distance(full, refined);
                if error.is_finite() {
                    if error >= error_tolerance {
                        step_size = (step_size * 0.75).max(minimum_step);
                    } else if error <= half_error_tolerance {
                        step_size = (step_size * 1.25).min(maximum_step);
                    }
                }
                refined
            }
            (None, Some(refined)) => refined,
            (None, None) | (Some(_), None) => break,
        };

        if !candidate.is_finite() || !within_trace_bounds(&config, start, candidate) {
            break;
        }

        position = candidate;
        points.push(position);
        last_direction = Some(current_direction);

        if config.stop_tolerance >= 0.0 {
            let threshold = config.stop_tolerance * minimum_step;
            if threshold.is_finite() && threshold >= 0.0 {
                let previous_start = points.len().saturating_sub(5);
                if points[previous_start..points.len() - 1]
                    .iter()
                    .any(|previous| (*previous - position).length() < threshold)
                {
                    break;
                }
            }
        }
    }

    points
}

fn integrate_step<F>(
    field: &F,
    position: Vec3,
    direction: f64,
    step_size: f64,
    integrator: FieldLineIntegrator,
) -> Option<Vec3>
where
    F: Fn(Vec3) -> Vec3,
{
    match integrator {
        FieldLineIntegrator::Euler => {
            let k1 = normalized_direction(field, position, direction)?;
            Some(position + k1 * step_size)
        }
        FieldLineIntegrator::Midpoint => {
            let k1 = normalized_direction(field, position, direction)?;
            let midpoint = position + k1 * (step_size * 0.5);
            let k2 = normalized_direction(field, midpoint, direction)?;
            Some(position + k2 * step_size)
        }
        FieldLineIntegrator::RungeKutta4 => {
            let k1 = normalized_direction(field, position, direction)?;
            let k2 = normalized_direction(field, position + k1 * (step_size * 0.5), direction)?;
            let k3 = normalized_direction(field, position + k2 * (step_size * 0.5), direction)?;
            let k4 = normalized_direction(field, position + k3 * step_size, direction)?;
            Some(
                position
                    + (k1 * (1.0 / 6.0) + k2 * (1.0 / 3.0) + k3 * (1.0 / 3.0) + k4 * (1.0 / 6.0))
                        * step_size,
            )
        }
    }
}

fn normalized_direction<F>(field: &F, position: Vec3, direction: f64) -> Option<Vec3>
where
    F: Fn(Vec3) -> Vec3,
{
    let value = field(position);
    if !value.is_finite() {
        return None;
    }

    let magnitude = value.length();
    if !magnitude.is_finite() || magnitude == 0.0 {
        return None;
    }

    let result = value.normalized() * direction;
    if result.is_finite() {
        Some(result)
    } else {
        None
    }
}

fn within_trace_bounds(config: &FieldLineConfig, start: Vec3, point: Vec3) -> bool {
    if let Some(bounds) = &config.bounds {
        return bounds.contains(point);
    }

    let limit = config.segment_limit;
    if !limit.is_finite() || limit < 0.0 {
        return true;
    }

    (point.x - start.x).abs() <= limit && (point.z - start.z).abs() <= limit
}

fn l1_distance(left: Vec3, right: Vec3) -> f64 {
    let delta = left - right;
    delta.x.abs() + delta.y.abs() + delta.z.abs()
}

fn finite_positive_or(value: f64, fallback: f64) -> f64 {
    if value.is_finite() && value > 0.0 {
        value
    } else {
        fallback
    }
}

fn finite_nonnegative_or(value: f64, fallback: f64) -> f64 {
    if value.is_finite() && value >= 0.0 {
        value
    } else {
        fallback
    }
}

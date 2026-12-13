//! SI electromagnetism primitives and deterministic force sampling.
//!
//! This module contains no renderer or rigid-body integration. The host owns
//! positions and velocities, calls the field and sampling methods, then applies
//! the returned forces and torques to its physics objects.

use crate::math::Vec3;

/// Vacuum permittivity in farads per metre.
pub const VACUUM_PERMITTIVITY_F_PER_M: f64 = 8.854_187_817_6e-12;
/// Coulomb constant in newton square metres per coulomb squared.
pub const COULOMB_CONSTANT_N_M2_PER_C2: f64 =
    1.0 / (4.0 * core::f64::consts::PI * VACUUM_PERMITTIVITY_F_PER_M);
/// Magnetic dipole field constant, equal to mu0 / (4 pi), in SI units.
pub const MAGNETIC_DIPOLE_CONSTANT_T_M3_PER_AM: f64 = 1.0e-7;
/// Default distance clamp used by field queries, in metres.
pub const DEFAULT_MINIMUM_DISTANCE_M: f64 = 1.0e-6;

const ABSOLUTE_MINIMUM_DISTANCE_M: f64 = 1.0e-9;
const ELECTRIC_FIELD_CHARGE_CUTOFF_C: f64 = 1.0e-10;
const MAX_BAR_MAGNET_SEGMENTS: usize = 4096;

/// Uniform electric and magnetic fields expressed in SI units.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct UniformFields {
    /// Electric field in volts per metre.
    pub electric_v_per_m: Vec3,
    /// Magnetic flux density in tesla.
    pub magnetic_tesla: Vec3,
}

/// A point charge. `body_id` identifies its rigid body and is used to suppress
/// self-interaction when the caller passes that ID to a field query.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Charge {
    pub id: u64,
    pub body_id: u64,
    pub position_m: Vec3,
    pub velocity_m_per_s: Vec3,
    pub charge_c: f64,
}

impl Charge {
    #[inline]
    pub const fn new(
        id: u64,
        body_id: u64,
        position_m: Vec3,
        velocity_m_per_s: Vec3,
        charge_c: f64,
    ) -> Self {
        Self {
            id,
            body_id,
            position_m,
            velocity_m_per_s,
            charge_c,
        }
    }
}

/// A magnetic dipole source or target. `moment_am2` is the magnetic dipole
/// moment vector in ampere square metres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MagneticDipole {
    pub id: u64,
    pub body_id: u64,
    pub position_m: Vec3,
    pub moment_am2: Vec3,
}

impl MagneticDipole {
    #[inline]
    pub const fn new(id: u64, body_id: u64, position_m: Vec3, moment_am2: Vec3) -> Self {
        Self {
            id,
            body_id,
            position_m,
            moment_am2,
        }
    }
}

/// A bar magnet represented by evenly spaced point dipoles along its axis.
/// `strength_am2` is the total moment distributed across the generated points.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BarMagnet {
    pub id: u64,
    pub body_id: u64,
    pub center_m: Vec3,
    pub axis: Vec3,
    pub length_m: f64,
    pub strength_am2: f64,
    pub segment_count: usize,
}

impl BarMagnet {
    pub const fn new(
        id: u64,
        body_id: u64,
        center_m: Vec3,
        axis: Vec3,
        length_m: f64,
        strength_am2: f64,
        segment_count: usize,
    ) -> Self {
        Self {
            id,
            body_id,
            center_m,
            axis,
            length_m,
            strength_am2,
            segment_count,
        }
    }

    /// Expands the bar magnet into point dipoles. Generated IDs start at `id`
    /// and increase by one; all points share `body_id` for self-field removal.
    pub fn to_dipoles(self) -> Vec<MagneticDipole> {
        if !self.center_m.is_finite()
            || !self.axis.is_finite()
            || !self.length_m.is_finite()
            || !self.strength_am2.is_finite()
        {
            return Vec::new();
        }
        let axis = match self.axis.try_normalized() {
            Some(axis) => axis,
            None => return Vec::new(),
        };
        if self.segment_count == 0 {
            return Vec::new();
        }
        let segment_count = self.segment_count.min(MAX_BAR_MAGNET_SEGMENTS);
        let length = self.length_m.abs();
        let segment_moment = axis * (self.strength_am2 / segment_count as f64);
        let mut dipoles = Vec::with_capacity(segment_count);

        for index in 0..segment_count {
            let offset = if segment_count == 1 {
                0.0
            } else {
                -0.5 * length + index as f64 * (length / (segment_count - 1) as f64)
            };
            let position_m = safe_add(self.center_m, safe_scale(axis, offset));
            if position_m.is_finite() {
                dipoles.push(MagneticDipole::new(
                    self.id.wrapping_add(index as u64),
                    self.body_id,
                    position_m,
                    segment_moment,
                ));
            }
        }
        dipoles
    }
}

/// A compass needle with a unit direction and configurable dipole-moment size.
/// Compasses are response-only probes: they are never included in source fields.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CompassProbe {
    pub id: u64,
    pub body_id: u64,
    pub position_m: Vec3,
    pub direction: Vec3,
    pub strength_am2: f64,
}

impl CompassProbe {
    #[inline]
    pub const fn new(
        id: u64,
        body_id: u64,
        position_m: Vec3,
        direction: Vec3,
        strength_am2: f64,
    ) -> Self {
        Self {
            id,
            body_id,
            position_m,
            direction,
            strength_am2,
        }
    }

    #[inline]
    pub fn moment_am2(self) -> Vec3 {
        if !self.strength_am2.is_finite() {
            return Vec3::ZERO;
        }
        safe_scale(self.direction.normalized(), self.strength_am2)
    }
}

/// The kind of object represented by a [`ForceSample`].
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ForceTargetKind {
    Charge,
    MagneticDipole,
    Compass,
}

/// Force and torque to apply to one physical object for the current state.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ForceSample {
    pub kind: ForceTargetKind,
    pub id: u64,
    pub body_id: u64,
    pub position_m: Vec3,
    pub force_n: Vec3,
    pub torque_nm: Vec3,
    /// False means the target had a non-finite or otherwise invalid state.
    pub valid: bool,
}

impl ForceSample {
    fn invalid(kind: ForceTargetKind, id: u64, body_id: u64) -> Self {
        Self {
            kind,
            id,
            body_id,
            position_m: Vec3::ZERO,
            force_n: Vec3::ZERO,
            torque_nm: Vec3::ZERO,
            valid: false,
        }
    }

    fn new(
        kind: ForceTargetKind,
        id: u64,
        body_id: u64,
        position_m: Vec3,
        force_n: Vec3,
        torque_nm: Vec3,
    ) -> Self {
        Self {
            kind,
            id,
            body_id,
            position_m,
            force_n,
            torque_nm,
            valid: true,
        }
    }
}

/// Complete field state for one independent simulation world.
#[derive(Clone, Debug, PartialEq)]
pub struct World {
    pub charges: Vec<Charge>,
    pub magnetic_dipoles: Vec<MagneticDipole>,
    pub compasses: Vec<CompassProbe>,
    pub uniform_fields: UniformFields,
    /// Softened radius for point-source fields, in metres.
    pub minimum_distance_m: f64,
}

impl Default for World {
    fn default() -> Self {
        Self {
            charges: Vec::new(),
            magnetic_dipoles: Vec::new(),
            compasses: Vec::new(),
            uniform_fields: UniformFields::default(),
            minimum_distance_m: DEFAULT_MINIMUM_DISTANCE_M,
        }
    }
}

impl World {
    #[inline]
    pub fn new() -> Self {
        Self::default()
    }

    #[inline]
    pub fn add_charge(&mut self, charge: Charge) {
        self.charges.push(charge);
    }

    #[inline]
    pub fn add_magnetic_dipole(&mut self, dipole: MagneticDipole) {
        self.magnetic_dipoles.push(dipole);
    }

    #[inline]
    pub fn add_compass(&mut self, compass: CompassProbe) {
        self.compasses.push(compass);
    }

    pub fn add_bar_magnet(&mut self, magnet: BarMagnet) {
        self.magnetic_dipoles.extend(magnet.to_dipoles());
    }

    /// Electric field in volts per metre at a world-space point. When supplied,
    /// `exclude_body_id` removes every point charge attached to that rigid body.
    pub fn electric_field_at(&self, position_m: Vec3, exclude_body_id: Option<u64>) -> Vec3 {
        if !position_m.is_finite() {
            return Vec3::ZERO;
        }
        let mut field = finite_or_zero(self.uniform_fields.electric_v_per_m);
        let minimum_distance = self.effective_minimum_distance_m();

        for charge in &self.charges {
            if exclude_body_id == Some(charge.body_id)
                || !charge.position_m.is_finite()
                || !charge.charge_c.is_finite()
                || charge.charge_c.abs() <= ELECTRIC_FIELD_CHARGE_CUTOFF_C
            {
                continue;
            }
            let displacement = position_m - charge.position_m;
            if !displacement.is_finite() {
                continue;
            }
            let distance = displacement.length();
            if !distance.is_finite() {
                continue;
            }
            let softened_distance = distance.max(minimum_distance);
            let inverse_distance = 1.0 / softened_distance;
            let inverse_distance_squared = inverse_distance * inverse_distance;
            let radial_softening = distance * inverse_distance;
            let scale = safe_mul(
                safe_mul(COULOMB_CONSTANT_N_M2_PER_C2, charge.charge_c),
                safe_mul(inverse_distance_squared, radial_softening),
            );
            let direction = if distance > 0.0 {
                displacement / distance
            } else {
                Vec3::ZERO
            };
            field = safe_add(field, safe_scale(direction, scale));
        }
        finite_or_zero(field)
    }

    /// Magnetic flux density in tesla at a world-space point. When supplied,
    /// `exclude_body_id` removes all point dipoles attached to that rigid body.
    /// Compass probes do not contribute to this field.
    pub fn magnetic_field_at(&self, position_m: Vec3, exclude_body_id: Option<u64>) -> Vec3 {
        if !position_m.is_finite() {
            return Vec3::ZERO;
        }
        let mut field = finite_or_zero(self.uniform_fields.magnetic_tesla);
        let minimum_distance = self.effective_minimum_distance_m();

        for dipole in &self.magnetic_dipoles {
            if exclude_body_id == Some(dipole.body_id)
                || !dipole.position_m.is_finite()
                || !dipole.moment_am2.is_finite()
            {
                continue;
            }
            let displacement = position_m - dipole.position_m;
            if !displacement.is_finite() {
                continue;
            }
            let distance = displacement.length();
            if !distance.is_finite() {
                continue;
            }
            let softened_distance = distance.max(minimum_distance);
            let inverse_distance = 1.0 / softened_distance;
            let inverse_distance_cubed = inverse_distance * inverse_distance * inverse_distance;
            let radial_softening = distance * inverse_distance;
            let direction = if distance > 0.0 {
                displacement / distance
            } else {
                Vec3::ZERO
            };
            let projection = safe_dot(dipole.moment_am2, direction);
            let directional_term = safe_scale(
                direction,
                safe_mul(3.0 * radial_softening * radial_softening, projection),
            );
            let shape = safe_sub(directional_term, dipole.moment_am2);
            let contribution = safe_scale(
                shape,
                safe_mul(MAGNETIC_DIPOLE_CONSTANT_T_M3_PER_AM, inverse_distance_cubed),
            );
            field = safe_add(field, contribution);
        }
        finite_or_zero(field)
    }

    /// Spatial derivative matrix for the magnetic field. The first index is
    /// the field component (x, y, z), and the second is the coordinate
    /// differentiated (x, y, z). Uniform fields contribute zero gradient.
    pub fn magnetic_field_gradient_at(
        &self,
        position_m: Vec3,
        exclude_body_id: Option<u64>,
    ) -> [[f64; 3]; 3] {
        if !position_m.is_finite() {
            return [[0.0; 3]; 3];
        }
        let minimum_distance = self.effective_minimum_distance_m();
        let mut gradient = [[0.0; 3]; 3];
        let axes = [Vec3::X, Vec3::Y, Vec3::Z];

        for dipole in &self.magnetic_dipoles {
            if exclude_body_id == Some(dipole.body_id)
                || !dipole.position_m.is_finite()
                || !dipole.moment_am2.is_finite()
            {
                continue;
            }
            let radius = position_m - dipole.position_m;
            if !radius.is_finite() {
                continue;
            }
            let distance = radius.length();
            if !distance.is_finite() {
                continue;
            }

            let softened_distance = distance.max(minimum_distance);
            let inverse_distance = 1.0 / softened_distance;
            let inverse_distance_cubed = inverse_distance * inverse_distance * inverse_distance;
            let inverse_distance_fifth =
                inverse_distance_cubed * inverse_distance * inverse_distance;
            let scale = safe_mul(
                3.0 * MAGNETIC_DIPOLE_CONSTANT_T_M3_PER_AM,
                inverse_distance_fifth,
            );
            let moment_dot_radius = safe_dot(dipole.moment_am2, radius);
            let moment_dot_direction = if distance > 0.0 {
                safe_dot(dipole.moment_am2, radius / distance)
            } else {
                0.0
            };

            for coordinate in 0..3 {
                let axis = axes[coordinate];
                let (moment_component, radius_component) = match coordinate {
                    0 => (dipole.moment_am2.x, radius.x),
                    1 => (dipole.moment_am2.y, radius.y),
                    _ => (dipole.moment_am2.z, radius.z),
                };
                let base_numerator = safe_add(
                    safe_scale(radius, moment_component),
                    safe_scale(axis, moment_dot_radius),
                );
                let numerator = if distance > minimum_distance {
                    let direction = radius / distance;
                    let unsoftened_terms = safe_add(
                        base_numerator,
                        safe_scale(dipole.moment_am2, radius_component),
                    );
                    let last_term_scale =
                        safe_mul(safe_mul(5.0, moment_dot_direction), radius_component);
                    safe_sub(unsoftened_terms, safe_scale(direction, last_term_scale))
                } else {
                    base_numerator
                };

                let derivative = safe_scale(numerator, scale);
                gradient[0][coordinate] = bounded_scalar(gradient[0][coordinate] + derivative.x);
                gradient[1][coordinate] = bounded_scalar(gradient[1][coordinate] + derivative.y);
                gradient[2][coordinate] = bounded_scalar(gradient[2][coordinate] + derivative.z);
            }
        }
        gradient
    }

    /// Computes Lorentz force `q * (E + v x B)` for one charge.
    pub fn force_on_charge(&self, charge: &Charge) -> ForceSample {
        if !charge.position_m.is_finite()
            || !charge.velocity_m_per_s.is_finite()
            || !charge.charge_c.is_finite()
        {
            return ForceSample::invalid(ForceTargetKind::Charge, charge.id, charge.body_id);
        }
        let electric = self.electric_field_at(charge.position_m, Some(charge.body_id));
        let magnetic = self.magnetic_field_at(charge.position_m, Some(charge.body_id));
        let magnetic_force_per_charge = safe_cross(charge.velocity_m_per_s, magnetic);
        let total_field = safe_add(electric, magnetic_force_per_charge);
        let force = safe_scale(total_field, charge.charge_c);
        ForceSample::new(
            ForceTargetKind::Charge,
            charge.id,
            charge.body_id,
            charge.position_m,
            force,
            Vec3::ZERO,
        )
    }

    /// Computes magnetic force and torque for one point dipole. Its own rigid
    /// body's field is excluded from both the field and its spatial gradient.
    pub fn force_on_magnetic_dipole(&self, dipole: &MagneticDipole) -> ForceSample {
        if !dipole.position_m.is_finite() || !dipole.moment_am2.is_finite() {
            return ForceSample::invalid(
                ForceTargetKind::MagneticDipole,
                dipole.id,
                dipole.body_id,
            );
        }
        let excluded_body = Some(dipole.body_id);
        let field = self.magnetic_field_at(dipole.position_m, excluded_body);
        let torque = safe_cross(dipole.moment_am2, field);
        let gradient = self.magnetic_field_gradient_at(dipole.position_m, excluded_body);
        let curl = Vec3::new(
            bounded_scalar(gradient[2][1] - gradient[1][2]),
            bounded_scalar(gradient[0][2] - gradient[2][0]),
            bounded_scalar(gradient[1][0] - gradient[0][1]),
        );
        let directional_derivative = Vec3::new(
            safe_dot(
                dipole.moment_am2,
                Vec3::new(gradient[0][0], gradient[0][1], gradient[0][2]),
            ),
            safe_dot(
                dipole.moment_am2,
                Vec3::new(gradient[1][0], gradient[1][1], gradient[1][2]),
            ),
            safe_dot(
                dipole.moment_am2,
                Vec3::new(gradient[2][0], gradient[2][1], gradient[2][2]),
            ),
        );
        let force = safe_add(safe_cross(dipole.moment_am2, curl), directional_derivative);
        ForceSample::new(
            ForceTargetKind::MagneticDipole,
            dipole.id,
            dipole.body_id,
            dipole.position_m,
            force,
            torque,
        )
    }

    /// Computes torque `m x B` for a compass. A compass has no translational
    /// force and is never treated as a field source.
    pub fn force_on_compass(&self, compass: &CompassProbe) -> ForceSample {
        if !compass.position_m.is_finite()
            || !compass.direction.is_finite()
            || !compass.strength_am2.is_finite()
        {
            return ForceSample::invalid(ForceTargetKind::Compass, compass.id, compass.body_id);
        }
        let moment = compass.moment_am2();
        let field = self.magnetic_field_at(compass.position_m, Some(compass.body_id));
        let torque = safe_cross(moment, field);
        ForceSample::new(
            ForceTargetKind::Compass,
            compass.id,
            compass.body_id,
            compass.position_m,
            Vec3::ZERO,
            torque,
        )
    }

    /// Computes one force sample for every charge, point dipole, and compass.
    pub fn force_samples(&self) -> Vec<ForceSample> {
        let mut samples = Vec::with_capacity(
            self.charges.len() + self.magnetic_dipoles.len() + self.compasses.len(),
        );
        samples.extend(
            self.charges
                .iter()
                .map(|charge| self.force_on_charge(charge)),
        );
        samples.extend(
            self.magnetic_dipoles
                .iter()
                .map(|dipole| self.force_on_magnetic_dipole(dipole)),
        );
        samples.extend(
            self.compasses
                .iter()
                .map(|compass| self.force_on_compass(compass)),
        );
        samples
    }

    /// Computes force samples for charges only.
    pub fn charge_force_samples(&self) -> Vec<ForceSample> {
        self.charges
            .iter()
            .map(|charge| self.force_on_charge(charge))
            .collect()
    }

    /// Computes force samples for magnetic dipoles only.
    pub fn magnetic_dipole_force_samples(&self) -> Vec<ForceSample> {
        self.magnetic_dipoles
            .iter()
            .map(|dipole| self.force_on_magnetic_dipole(dipole))
            .collect()
    }

    /// Computes torque samples for compasses only.
    pub fn compass_force_samples(&self) -> Vec<ForceSample> {
        self.compasses
            .iter()
            .map(|compass| self.force_on_compass(compass))
            .collect()
    }

    fn effective_minimum_distance_m(&self) -> f64 {
        if self.minimum_distance_m.is_finite() && self.minimum_distance_m > 0.0 {
            self.minimum_distance_m.max(ABSOLUTE_MINIMUM_DISTANCE_M)
        } else {
            DEFAULT_MINIMUM_DISTANCE_M
        }
    }
}

#[inline]
fn finite_or_zero(value: Vec3) -> Vec3 {
    Vec3::new(
        finite_scalar_or_zero(value.x),
        finite_scalar_or_zero(value.y),
        finite_scalar_or_zero(value.z),
    )
}

#[inline]
fn finite_scalar_or_zero(value: f64) -> f64 {
    if value.is_finite() { value } else { 0.0 }
}

#[inline]
fn bounded_scalar(value: f64) -> f64 {
    if value.is_finite() {
        value
    } else if value.is_nan() {
        0.0
    } else {
        f64::MAX.copysign(value)
    }
}

#[inline]
fn safe_add(lhs: Vec3, rhs: Vec3) -> Vec3 {
    Vec3::new(
        bounded_scalar(lhs.x + rhs.x),
        bounded_scalar(lhs.y + rhs.y),
        bounded_scalar(lhs.z + rhs.z),
    )
}

#[inline]
fn safe_sub(lhs: Vec3, rhs: Vec3) -> Vec3 {
    Vec3::new(
        bounded_scalar(lhs.x - rhs.x),
        bounded_scalar(lhs.y - rhs.y),
        bounded_scalar(lhs.z - rhs.z),
    )
}

#[inline]
fn safe_scale(value: Vec3, scale: f64) -> Vec3 {
    Vec3::new(
        bounded_scalar(value.x * scale),
        bounded_scalar(value.y * scale),
        bounded_scalar(value.z * scale),
    )
}

#[inline]
fn safe_mul(lhs: f64, rhs: f64) -> f64 {
    bounded_scalar(lhs * rhs)
}

#[inline]
fn safe_dot(lhs: Vec3, rhs: Vec3) -> f64 {
    bounded_scalar(
        bounded_scalar(lhs.x * rhs.x)
            + bounded_scalar(lhs.y * rhs.y)
            + bounded_scalar(lhs.z * rhs.z),
    )
}

#[inline]
fn safe_cross(lhs: Vec3, rhs: Vec3) -> Vec3 {
    Vec3::new(
        bounded_scalar(bounded_scalar(lhs.y * rhs.z) - bounded_scalar(lhs.z * rhs.y)),
        bounded_scalar(bounded_scalar(lhs.z * rhs.x) - bounded_scalar(lhs.x * rhs.z)),
        bounded_scalar(bounded_scalar(lhs.x * rhs.y) - bounded_scalar(lhs.y * rhs.x)),
    )
}

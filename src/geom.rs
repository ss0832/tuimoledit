// SPDX-License-Identifier: Apache-2.0
// Copyright 2026 ss0832
//! Small 3D vector and rotation helpers.

use std::ops::{Add, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

pub const fn v3(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3 { x, y, z }
}

impl Add for Vec3 {
    type Output = Vec3;
    fn add(self, o: Vec3) -> Vec3 {
        v3(self.x + o.x, self.y + o.y, self.z + o.z)
    }
}
impl Sub for Vec3 {
    type Output = Vec3;
    fn sub(self, o: Vec3) -> Vec3 {
        v3(self.x - o.x, self.y - o.y, self.z - o.z)
    }
}
impl Mul<f64> for Vec3 {
    type Output = Vec3;
    fn mul(self, s: f64) -> Vec3 {
        v3(self.x * s, self.y * s, self.z * s)
    }
}
impl Neg for Vec3 {
    type Output = Vec3;
    fn neg(self) -> Vec3 {
        self * -1.0
    }
}

impl Vec3 {
    pub fn dot(self, o: Vec3) -> f64 {
        self.x * o.x + self.y * o.y + self.z * o.z
    }
    pub fn cross(self, o: Vec3) -> Vec3 {
        v3(
            self.y * o.z - self.z * o.y,
            self.z * o.x - self.x * o.z,
            self.x * o.y - self.y * o.x,
        )
    }
    pub fn norm(self) -> f64 {
        self.dot(self).sqrt()
    }
    /// Unit vector, or `None` for a (nearly) zero vector.
    pub fn unit(self) -> Option<Vec3> {
        let n = self.norm();
        (n > 1e-8).then(|| self * (1.0 / n))
    }
    /// Some unit vector perpendicular to `self`.
    pub fn any_perpendicular(self) -> Vec3 {
        let trial = if self.x.abs() <= self.y.abs() && self.x.abs() <= self.z.abs() {
            v3(1.0, 0.0, 0.0)
        } else if self.y.abs() <= self.z.abs() {
            v3(0.0, 1.0, 0.0)
        } else {
            v3(0.0, 0.0, 1.0)
        };
        self.cross(trial).unit().unwrap_or(v3(0.0, 0.0, 1.0))
    }
}

/// Rodrigues rotation of `p` about the axis through `origin` along the unit vector `axis`.
pub fn rotate_about(p: Vec3, origin: Vec3, axis: Vec3, angle: f64) -> Vec3 {
    let v = p - origin;
    let (s, c) = angle.sin_cos();
    origin + v * c + axis.cross(v) * s + axis * (axis.dot(v) * (1.0 - c))
}

/// Angle between two vectors in radians.
pub fn angle_between(a: Vec3, b: Vec3) -> f64 {
    a.cross(b).norm().atan2(a.dot(b))
}

/// Angle a-b-c in degrees.
pub fn angle_deg(a: Vec3, b: Vec3, c: Vec3) -> f64 {
    angle_between(a - b, c - b).to_degrees()
}

/// IUPAC dihedral a-b-c-d in degrees, in (-180, 180].
pub fn dihedral_deg(a: Vec3, b: Vec3, c: Vec3, d: Vec3) -> f64 {
    let (b1, b2, b3) = (b - a, c - b, d - c);
    let n1 = b1.cross(b2);
    let n2 = b2.cross(b3);
    (b2.norm() * b1.dot(n2)).atan2(n1.dot(n2)).to_degrees()
}

/// Row-major 3x3 matrix (used for the view rotation).
#[derive(Clone, Copy, Debug)]
pub struct Mat3(pub [Vec3; 3]);

impl Mat3 {
    pub const IDENTITY: Mat3 = Mat3([v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0), v3(0.0, 0.0, 1.0)]);

    pub fn apply(&self, v: Vec3) -> Vec3 {
        v3(self.0[0].dot(v), self.0[1].dot(v), self.0[2].dot(v))
    }
    pub fn apply_transpose(&self, v: Vec3) -> Vec3 {
        self.0[0] * v.x + self.0[1] * v.y + self.0[2] * v.z
    }
    /// Rotate the view about a screen axis (applied after `self`).
    pub fn rotated(&self, axis: Vec3, angle: f64) -> Mat3 {
        let col = |v: Vec3| rotate_about(v, Vec3::default(), axis, angle);
        let c0 = col(v3(self.0[0].x, self.0[1].x, self.0[2].x));
        let c1 = col(v3(self.0[0].y, self.0[1].y, self.0[2].y));
        let c2 = col(v3(self.0[0].z, self.0[1].z, self.0[2].z));
        Mat3([
            v3(c0.x, c1.x, c2.x),
            v3(c0.y, c1.y, c2.y),
            v3(c0.z, c1.z, c2.z),
        ])
    }
}

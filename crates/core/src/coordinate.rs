// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Coordinate frames, vectors and points.
//!
//! The workspace uses SI throughout. [`Vector3`] and [`Point3`] are
//! plain newtypes around `[f64; 3]` (no `Deref`, no generics) so they
//! serialise as plain arrays and stay `Copy`.

use serde::{Deserialize, Serialize};

/// Marker enum used to distinguish body-relative from world-relative
/// quantities. Stored on a [`crate::Vehicle`] so downstream code knows
/// the default convention for that vehicle.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum CoordinateFrame {
    /// Body-fixed frame, attached to the vehicle.
    Body,
    /// World / inertial frame.
    #[default]
    World,
}

/// 3D vector with `f64` components.
///
/// Newtype around `[f64; 3]`. All arithmetic operates component-wise
/// and treats the wrapper as a free vector (no position semantics).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(transparent)]
pub struct Vector3(pub [f64; 3]);

/// 3D point with `f64` components.
///
/// Newtype around `[f64; 3]`. Unlike [`Vector3`] a point carries
/// position semantics: it can be translated by a [`Vector3`] but two
/// points cannot be added together meaningfully.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(transparent)]
pub struct Point3(pub [f64; 3]);

impl Vector3 {
    /// Construct from a raw `[f64; 3]`.
    pub const fn new(v: [f64; 3]) -> Self {
        Self(v)
    }

    /// Access the underlying array.
    pub const fn into_inner(self) -> [f64; 3] {
        self.0
    }

    /// Borrow the underlying array.
    pub const fn as_array(&self) -> &[f64; 3] {
        &self.0
    }

    /// Euclidean norm.
    pub fn norm(self) -> f64 {
        self.dot(self).sqrt()
    }

    /// Dot product.
    pub fn dot(self, rhs: Self) -> f64 {
        self.0[0] * rhs.0[0] + self.0[1] * rhs.0[1] + self.0[2] * rhs.0[2]
    }

    /// Cross product.
    pub fn cross(self, rhs: Self) -> Self {
        Self([
            self.0[1] * rhs.0[2] - self.0[2] * rhs.0[1],
            self.0[2] * rhs.0[0] - self.0[0] * rhs.0[2],
            self.0[0] * rhs.0[1] - self.0[1] * rhs.0[0],
        ])
    }
}

impl Point3 {
    /// Construct from a raw `[f64; 3]`.
    pub const fn new(v: [f64; 3]) -> Self {
        Self(v)
    }

    /// Access the underlying array.
    pub const fn into_inner(self) -> [f64; 3] {
        self.0
    }

    /// Borrow the underlying array.
    pub const fn as_array(&self) -> &[f64; 3] {
        &self.0
    }
}

impl Default for Vector3 {
    fn default() -> Self {
        Self([0.0, 0.0, 0.0])
    }
}

impl Default for Point3 {
    fn default() -> Self {
        Self([0.0, 0.0, 0.0])
    }
}

impl core::ops::Add for Vector3 {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self([
            self.0[0] + rhs.0[0],
            self.0[1] + rhs.0[1],
            self.0[2] + rhs.0[2],
        ])
    }
}

impl core::ops::Sub for Vector3 {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self([
            self.0[0] - rhs.0[0],
            self.0[1] - rhs.0[1],
            self.0[2] - rhs.0[2],
        ])
    }
}

impl core::ops::Neg for Vector3 {
    type Output = Self;
    fn neg(self) -> Self {
        Self([-self.0[0], -self.0[1], -self.0[2]])
    }
}

impl core::ops::Mul<f64> for Vector3 {
    type Output = Self;
    fn mul(self, rhs: f64) -> Self {
        Self([self.0[0] * rhs, self.0[1] * rhs, self.0[2] * rhs])
    }
}

impl core::ops::Mul<Vector3> for f64 {
    type Output = Vector3;
    fn mul(self, rhs: Vector3) -> Vector3 {
        rhs * self
    }
}

impl core::ops::Add<Vector3> for Point3 {
    type Output = Point3;
    fn add(self, rhs: Vector3) -> Point3 {
        Point3([
            self.0[0] + rhs.0[0],
            self.0[1] + rhs.0[1],
            self.0[2] + rhs.0[2],
        ])
    }
}

impl core::ops::Sub<Vector3> for Point3 {
    type Output = Point3;
    fn sub(self, rhs: Vector3) -> Point3 {
        Point3([
            self.0[0] - rhs.0[0],
            self.0[1] - rhs.0[1],
            self.0[2] - rhs.0[2],
        ])
    }
}

impl core::ops::Sub<Point3> for Point3 {
    type Output = Vector3;
    fn sub(self, rhs: Point3) -> Vector3 {
        Vector3([
            self.0[0] - rhs.0[0],
            self.0[1] - rhs.0[1],
            self.0[2] - rhs.0[2],
        ])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vector_add_sub() {
        let a = Vector3::new([1.0, 2.0, 3.0]);
        let b = Vector3::new([4.0, 5.0, 6.0]);
        assert_eq!((a + b).into_inner(), [5.0, 7.0, 9.0]);
        assert_eq!((b - a).into_inner(), [3.0, 3.0, 3.0]);
    }

    #[test]
    fn vector_dot_cross_norm() {
        let a = Vector3::new([1.0, 0.0, 0.0]);
        let b = Vector3::new([0.0, 1.0, 0.0]);
        assert_eq!(a.dot(b), 0.0);
        assert_eq!(a.cross(b).into_inner(), [0.0, 0.0, 1.0]);
        assert!((Vector3::new([3.0, 4.0, 0.0]).norm() - 5.0).abs() < 1e-12);
    }

    #[test]
    fn vector_scalar_mul() {
        let v = Vector3::new([1.0, -2.0, 3.0]);
        assert_eq!((v * 2.0).into_inner(), [2.0, -4.0, 6.0]);
        assert_eq!((2.0 * v).into_inner(), [2.0, -4.0, 6.0]);
    }

    #[test]
    fn point_translation() {
        let p = Point3::new([1.0, 2.0, 3.0]);
        let v = Vector3::new([10.0, 20.0, 30.0]);
        assert_eq!((p + v).into_inner(), [11.0, 22.0, 33.0]);
        assert_eq!((p - v).into_inner(), [-9.0, -18.0, -27.0]);
    }

    #[test]
    fn point_minus_point_is_vector() {
        let a = Point3::new([1.0, 2.0, 3.0]);
        let b = Point3::new([4.0, 6.0, 8.0]);
        let v = a - b;
        assert_eq!(v.into_inner(), [-3.0, -4.0, -5.0]);
    }

    #[test]
    fn frame_default_is_world() {
        assert_eq!(CoordinateFrame::default(), CoordinateFrame::World);
    }

    #[test]
    fn serde_round_trip() {
        let v = Vector3::new([0.5, 1.5, 2.5]);
        let json = serde_json::to_string(&v).unwrap();
        let back: Vector3 = serde_json::from_str(&json).unwrap();
        assert_eq!(v, back);
    }
}

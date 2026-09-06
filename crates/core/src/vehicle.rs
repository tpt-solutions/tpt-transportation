// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Vehicles and their mass properties.

use serde::{Deserialize, Serialize};

use crate::coordinate::{CoordinateFrame, Point3, Vector3};

/// Aggregate rigid-body mass properties of a vehicle or component.
///
/// `com` is the centre of mass expressed in the vehicle's body frame.
/// `inertia_tensor` is the 3×3 inertia tensor about `com`, in
/// kg·m². The tensor must be symmetric and positive-definite for
/// physical correctness; helpers below check symmetry.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct MassProperties {
    /// Total mass in kilograms.
    pub mass: f64,
    /// Centre of mass location (body frame).
    pub com: [f64; 3],
    /// 3×3 inertia tensor about `com`, in kg·m². Stored row-major.
    pub inertia_tensor: [[f64; 3]; 3],
}

impl MassProperties {
    /// Construct new mass properties. Performs no validation.
    pub const fn new(mass: f64, com: [f64; 3], inertia_tensor: [[f64; 3]; 3]) -> Self {
        Self {
            mass,
            com,
            inertia_tensor,
        }
    }

    /// Returns `true` if the inertia tensor is symmetric within
    /// `tol` (element-wise absolute tolerance).
    pub fn is_symmetric(&self, tol: f64) -> bool {
        let t = &self.inertia_tensor;
        for (i, row) in t.iter().enumerate() {
            for (j, &val) in row.iter().enumerate() {
                if (val - t[j][i]).abs() > tol {
                    return false;
                }
            }
        }
        true
    }

    /// Centre of mass as a [`Point3`].
    pub fn com_point(&self) -> Point3 {
        Point3::new(self.com)
    }

    /// Inertia diagonal (principal moments if tensor is diagonal).
    pub fn diagonal(&self) -> Vector3 {
        Vector3::new([
            self.inertia_tensor[0][0],
            self.inertia_tensor[1][1],
            self.inertia_tensor[2][2],
        ])
    }
}

/// Aerospace vehicle category.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum AerospaceCategory {
    /// Fixed-wing aeroplane.
    FixedWing,
    /// Rotorcraft (helicopter, tilt-rotor).
    Rotorcraft,
    /// Lighter-than-air (airship, balloon).
    LighterThanAir,
    /// Unmanned aerial system / drone.
    Uas,
    /// Other / unspecified.
    Other,
}

/// Automotive vehicle category.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum AutomotiveCategory {
    /// Passenger car.
    PassengerCar,
    /// Commercial truck.
    Truck,
    /// Bus or coach.
    Bus,
    /// Motorcycle.
    Motorcycle,
    /// Racing / track car.
    RaceCar,
    /// Other / unspecified.
    Other,
}

/// Maritime vehicle category.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum MaritimeCategory {
    /// Monohull displacement ship.
    Displacement,
    /// Planing / fast craft.
    Planing,
    /// Submarine.
    Submarine,
    /// Surface effect ship / hovercraft.
    SurfaceEffect,
    /// Other / unspecified.
    Other,
}

/// Rail vehicle category.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum RailCategory {
    /// Locomotive.
    Locomotive,
    /// Passenger coach.
    PassengerCoach,
    /// Freight wagon.
    FreightWagon,
    /// High-speed train set.
    HighSpeed,
    /// Light rail / tram.
    LightRail,
    /// Other / unspecified.
    Other,
}

/// Space vehicle category.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SpaceCategory {
    /// Satellite.
    Satellite,
    /// Launch vehicle.
    LaunchVehicle,
    /// Spacecraft / probe.
    Spacecraft,
    /// Space station module.
    SpaceStation,
    /// Other / unspecified.
    Other,
}

/// High-level vehicle type. The nested enum captures the per-domain
/// category detail.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum VehicleType {
    /// Aerospace vehicle.
    Aerospace(AerospaceCategory),
    /// Automotive vehicle.
    Automotive(AutomotiveCategory),
    /// Maritime vehicle.
    Maritime(MaritimeCategory),
    /// Rail vehicle.
    Rail(RailCategory),
    /// Space vehicle.
    Space(SpaceCategory),
}

impl VehicleType {
    /// Short domain tag suitable for tables / grouping.
    pub fn domain(&self) -> &'static str {
        match self {
            Self::Aerospace(_) => "aerospace",
            Self::Automotive(_) => "automotive",
            Self::Maritime(_) => "maritime",
            Self::Rail(_) => "rail",
            Self::Space(_) => "space",
        }
    }
}

/// A physical vehicle (airframe, car hull, ship, …).
///
/// Holds identifying metadata, a [`VehicleType`], the default
/// [`CoordinateFrame`] used to interpret positions/velocities stored
/// elsewhere, and a [`MassProperties`] aggregate.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Vehicle {
    /// Stable identifier (e.g. tail number, VIN, IMO number).
    pub id: String,
    /// Human-readable name.
    pub name: String,
    /// Vehicle type and category.
    pub kind: VehicleType,
    /// Default frame used when interpreting this vehicle's geometry.
    pub frame: CoordinateFrame,
    /// Aggregate mass properties.
    pub mass: MassProperties,
}

impl Vehicle {
    /// Convenience constructor for an aerospace vehicle in body frame.
    pub fn aerospace(
        id: impl Into<String>,
        name: impl Into<String>,
        category: AerospaceCategory,
        mass: MassProperties,
    ) -> Self {
        Self {
            id: id.into(),
            name: name.into(),
            kind: VehicleType::Aerospace(category),
            frame: CoordinateFrame::Body,
            mass,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sphere_inertia(mass: f64, radius: f64) -> [[f64; 3]; 3] {
        let i = 0.4 * mass * radius * radius;
        [[i, 0.0, 0.0], [0.0, i, 0.0], [0.0, 0.0, i]]
    }

    #[test]
    fn vehicle_construction() {
        let mp = MassProperties::new(1200.0, [0.0, 0.0, 0.0], sphere_inertia(1200.0, 2.5));
        let v = Vehicle::aerospace("N123AB", "Cessna 172", AerospaceCategory::FixedWing, mp);
        assert_eq!(v.id, "N123AB");
        assert_eq!(v.kind, VehicleType::Aerospace(AerospaceCategory::FixedWing));
        assert_eq!(v.kind.domain(), "aerospace");
        assert_eq!(v.frame, CoordinateFrame::Body);
    }

    #[test]
    fn mass_properties_symmetry() {
        let sym = MassProperties::new(
            1.0,
            [0.0; 3],
            [[1.0, 0.2, 0.3], [0.2, 2.0, 0.4], [0.3, 0.4, 3.0]],
        );
        assert!(sym.is_symmetric(1e-12));
        let bad = MassProperties::new(
            1.0,
            [0.0; 3],
            [[1.0, 0.2, 0.0], [0.3, 2.0, 0.0], [0.0, 0.0, 3.0]],
        );
        assert!(!bad.is_symmetric(1e-6));
    }

    #[test]
    fn diagonal_and_com_helpers() {
        let i = 0.4 * 2.0 * 1.0 * 1.0;
        let mp = MassProperties::new(
            2.0,
            [1.0, 2.0, 3.0],
            [[i, 0.0, 0.0], [0.0, i, 0.0], [0.0, 0.0, i]],
        );
        assert_eq!(mp.diagonal().into_inner(), [i, i, i]);
        assert_eq!(mp.com_point().into_inner(), [1.0, 2.0, 3.0]);
    }

    #[test]
    fn vehicle_type_serde_round_trip() {
        let mp = MassProperties::new(1.0, [0.0; 3], sphere_inertia(1.0, 1.0));
        let v = Vehicle {
            id: "IMO-123".into(),
            name: "Tanker".into(),
            kind: VehicleType::Maritime(MaritimeCategory::Displacement),
            frame: CoordinateFrame::World,
            mass: mp,
        };
        let json = serde_json::to_string(&v).unwrap();
        let back: Vehicle = serde_json::from_str(&json).unwrap();
        assert_eq!(v, back);
    }
}

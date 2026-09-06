// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Penalty-method contact definitions.
//!
//! The MVP provides [`ContactDefinition`] containers and a
//! [`penalty_force`] helper that converts a list of (slave, master)
//! penetration pairs into nodal forces suitable for assembly into an
//! explicit time step.

use serde::{Deserialize, Serialize};

/// Identifier for a node in a contact surface.
pub type NodeId = usize;

/// Contact formulation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ContactType {
    /// Bilateral surface-to-surface contact.
    SurfaceToSurface,
    /// Node-on-surface contact (typically cheaper, slightly less accurate).
    NodeToSurface,
    /// A surface colliding with itself (folds, etc.).
    SelfContact,
    /// Tied (no-separation) contact — kinematic constraint via penalty.
    TiedContact,
    /// Erosion contact: failed elements on the slave side are removed.
    ErosionContact,
}

/// A contact pair definition.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ContactDefinition {
    /// Node IDs on the master surface.
    pub master: Vec<NodeId>,
    /// Node IDs on the slave surface.
    pub slave: Vec<NodeId>,
    /// Contact formulation.
    pub contact_type: ContactType,
    /// Coulomb friction coefficient. `0.0` ⇒ frictionless.
    pub friction: f64,
    /// Penalty stiffness (force / unit penetration).
    pub penalty_stiffness: f64,
}

impl ContactDefinition {
    /// Convenience constructor for a frictionless, equal-stiffness pair.
    pub fn new(master: Vec<NodeId>, slave: Vec<NodeId>, contact_type: ContactType) -> Self {
        Self {
            master,
            slave,
            contact_type,
            friction: 0.0,
            penalty_stiffness: 1.0e6,
        }
    }
}

/// A candidate contact pair:
/// `(slave_node, master_node, slave_pos, master_pos, outward_normal)`.
pub type ContactPair = (usize, usize, [f64; 3], [f64; 3], [f64; 3]);

/// Compute penalty contact forces for a set of penetrating node pairs.
///
/// * `pairs` — list of ContactPairs. `normal` should point from the master
///   **outward** (away from the master surface).
/// * `k` — penalty stiffness.
///
/// The signed gap is `(master - slave) · normal`. A positive gap means
/// the slave is on the master side (no contact). A negative gap means
/// the slave has penetrated; the returned force pushes the slave back
/// along `normal`.
///
/// Returns a flat force vector indexed by `slave_node * 3 + component`.
pub fn penalty_force(pairs: &[ContactPair], k: f64) -> Vec<f64> {
    if pairs.is_empty() {
        return Vec::new();
    }
    let mut max_slave = 0usize;
    for p in pairs {
        if p.0 > max_slave {
            max_slave = p.0;
        }
    }
    let mut forces = vec![0.0; (max_slave + 1) * 3];
    for &(slave, _master, slave_pos, master_pos, n) in pairs {
        let gap = (master_pos[0] - slave_pos[0]) * n[0]
            + (master_pos[1] - slave_pos[1]) * n[1]
            + (master_pos[2] - slave_pos[2]) * n[2];
        if gap >= 0.0 {
            continue; // no penetration (slave is outside the master surface)
        }
        let pen = -gap; // positive penetration depth
        for c in 0..3 {
            forces[slave * 3 + c] -= k * pen * n[c];
        }
    }
    forces
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn no_penetration_yields_zero_force() {
        let pairs = vec![(
            0usize,
            1usize,
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        )];
        let f = penalty_force(&pairs, 1.0e6);
        // Gap is +1 along normal, no penetration → no force.
        assert!(f.iter().all(|x| *x == 0.0));
    }

    #[test]
    fn penetrating_pair_produces_penalty_force() {
        // Slave at (0, 1.5, 0), master at (0, 1.0, 0), normal (0, 1, 0).
        // Gap = (master - slave) · n = -0.5 → penetration 0.5 →
        // force on slave = -k * pen * n = -k * 0.5 * (0, 1, 0).
        let pairs = vec![(
            0usize,
            1usize,
            [0.0, 1.5, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        )];
        let k = 2.0e6;
        let f = penalty_force(&pairs, k);
        let expected = -k * 0.5; // applied to slave, opposing penetration
        assert!((f[1] - expected).abs() < 1.0e-9);
        assert_eq!(f[0], 0.0);
        assert_eq!(f[2], 0.0);
    }

    #[test]
    fn contact_type_variants_constructable() {
        let c1 = ContactDefinition::new(vec![0], vec![1], ContactType::SurfaceToSurface);
        let c2 = ContactDefinition::new(vec![0], vec![1], ContactType::TiedContact);
        assert_eq!(c1.contact_type, ContactType::SurfaceToSurface);
        assert_eq!(c2.contact_type, ContactType::TiedContact);
    }
}

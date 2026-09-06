// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Hierarchical component model.
//!
//! A [`Vehicle`] is decomposed into [`Component`]s forming a tree:
//! each component has an id, a human-readable name, an optional parent
//! id and a [`ComponentKind`] describing what it represents.

use std::collections::HashMap;

use serde::{Deserialize, Serialize};

/// Stable identifier for a [`Component`]. Wrapped in a newtype to
/// prevent accidental mixing with other `u64` ids in the workspace.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(transparent)]
pub struct ComponentId(pub u64);

impl ComponentId {
    /// Raw integer value.
    pub const fn get(self) -> u64 {
        self.0
    }
}

impl From<u64> for ComponentId {
    fn from(v: u64) -> Self {
        Self(v)
    }
}

/// What a component represents. Generic enough to cover every domain
/// in the workspace; finer-grained categories live in the domain
/// crates (aerospace, automotive, …).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "type", content = "detail")]
pub enum ComponentKind {
    /// Structural member (beam, panel, stiffener).
    Structural,
    /// Fluid volume or tank.
    Fluid,
    /// Propulsion element (engine, thruster, motor).
    Propulsion,
    /// Thermal element (heatsink, radiator).
    Thermal,
    /// Electrical element (battery, harness).
    Electrical,
    /// Control / sensor element.
    Control,
    /// Generic payload or equipment.
    Payload,
    /// Other / unspecified.
    Other(String),
}

/// A node in the vehicle's component tree.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Component {
    /// Unique id within the owning vehicle.
    pub id: ComponentId,
    /// Human-readable name.
    pub name: String,
    /// Parent component id, or `None` for a root component.
    pub parent: Option<ComponentId>,
    /// What kind of component this is.
    pub kind: ComponentKind,
}

/// A built component tree, with helpers for traversal.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct ComponentTree {
    /// Flat map from id → component.
    nodes: HashMap<ComponentId, Component>,
}

impl ComponentTree {
    /// Empty tree.
    pub fn new() -> Self {
        Self::default()
    }

    /// Insert a component. Returns the previous component with the
    /// same id, if any.
    pub fn insert(&mut self, comp: Component) -> Option<Component> {
        self.nodes.insert(comp.id, comp)
    }

    /// Look up a component by id.
    pub fn get(&self, id: ComponentId) -> Option<&Component> {
        self.nodes.get(&id)
    }

    /// Total number of components.
    pub fn len(&self) -> usize {
        self.nodes.len()
    }

    /// `true` when no components are stored.
    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }

    /// Direct children of `parent`.
    pub fn children(&self, parent: ComponentId) -> Vec<&Component> {
        self.nodes
            .values()
            .filter(|c| c.parent == Some(parent))
            .collect()
    }

    /// Root components (those with `parent == None`).
    pub fn roots(&self) -> Vec<&Component> {
        self.nodes.values().filter(|c| c.parent.is_none()).collect()
    }

    /// Validate that every `parent` reference points at an existing
    /// component. Returns the first dangling id encountered, if any.
    pub fn validate(&self) -> Result<(), ComponentId> {
        for c in self.nodes.values() {
            if let Some(p) = c.parent {
                if !self.nodes.contains_key(&p) {
                    return Err(p);
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn root() -> Component {
        Component {
            id: ComponentId(1),
            name: "Fuselage".into(),
            parent: None,
            kind: ComponentKind::Structural,
        }
    }

    fn wing() -> Component {
        Component {
            id: ComponentId(2),
            name: "Left Wing".into(),
            parent: Some(ComponentId(1)),
            kind: ComponentKind::Structural,
        }
    }

    fn engine() -> Component {
        Component {
            id: ComponentId(3),
            name: "Engine 1".into(),
            parent: Some(ComponentId(1)),
            kind: ComponentKind::Propulsion,
        }
    }

    #[test]
    fn tree_insert_and_lookup() {
        let mut t = ComponentTree::new();
        assert!(t.is_empty());
        t.insert(root());
        t.insert(wing());
        t.insert(engine());
        assert_eq!(t.len(), 3);
        assert_eq!(t.get(ComponentId(2)).unwrap().name, "Left Wing");
    }

    #[test]
    fn children_and_roots() {
        let mut t = ComponentTree::new();
        t.insert(root());
        t.insert(wing());
        t.insert(engine());
        assert_eq!(t.roots().len(), 1);
        let mut names: Vec<&str> = t
            .children(ComponentId(1))
            .iter()
            .map(|c| c.name.as_str())
            .collect();
        names.sort();
        assert_eq!(names, vec!["Engine 1", "Left Wing"]);
    }

    #[test]
    fn validate_catches_dangling_parent() {
        let mut t = ComponentTree::new();
        t.insert(Component {
            id: ComponentId(10),
            name: "Orphan".into(),
            parent: Some(ComponentId(99)),
            kind: ComponentKind::Other("?".into()),
        });
        assert_eq!(t.validate(), Err(ComponentId(99)));
    }

    #[test]
    fn validate_ok_when_consistent() {
        let mut t = ComponentTree::new();
        t.insert(root());
        t.insert(wing());
        assert!(t.validate().is_ok());
    }

    #[test]
    fn component_id_newtype() {
        let id: ComponentId = 42u64.into();
        assert_eq!(id.get(), 42);
        let json = serde_json::to_string(&id).unwrap();
        assert_eq!(json, "42");
    }
}

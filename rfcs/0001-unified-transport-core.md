# RFC 0001: Unified Transport Core

Status: **Accepted** · Tracking: spec §4

## Summary

All transport-domain crates in this workspace depend on a single, small core
crate (`tpt-tr-core`) that provides:

- Vehicle type taxonomy (Aerospace / Automotive / Maritime / Rail / Space).
- Mass properties (mass, center of mass, inertia tensor).
- Coordinate-system conventions (body frame, world frame, right-handed, Z-up).
- Component tree model used by every per-domain crate to identify parts.

## Motivation

Domain-specific crates (aerospace, automotive, …) all need the same primitive
"what is a vehicle" representation. Without a shared core we get inconsistent
units, duplicate enums, and impossible cross-domain MDO coupling.

## Proposal

`Vehicle`, `VehicleType`, `MassProperties`, and `ComponentId` live in
`tpt_tr_core` and are re-exported by every downstream crate. Domain crates
extend, never replace, the core taxonomy.
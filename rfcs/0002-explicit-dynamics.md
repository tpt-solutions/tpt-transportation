# RFC 0002: Explicit Dynamics

Status: **Accepted** · Tracking: spec §5

## Summary

`tpt-tr-structural::explicit` provides central-difference time integration
with an automatically computed stable time step (`dt_crit` derived from wave
speed `c = sqrt(E/ρ)` and the smallest element length).

## Proposal

- `ExplicitSolver` advances nodal displacements, velocities, accelerations.
- `EnergyBalance` reports kinetic, internal strain, hourglass, contact, total.
- Element erosion threshold (effective plastic strain / stress) drops failed
  elements from the active set.
- Verification: a 1-bar impact problem reproduces analytical energy
  conservation within 1% over the simulation duration.

## Out of scope

- Adaptive mesh refinement.
- Mass scaling for time-step boost (deferred; tracked separately).
# RFC 0003: Composite Failure Criteria

Status: **Accepted** · Tracking: spec §4

## Summary

`tpt-tr-aerospace::composites` exposes a uniform `CompositeFailureCriterion`
trait with first-class implementations of: MaxStress, MaxStrain, Tsai-Hill,
Tsai-Wu, Hashin, Puck, and LaRC05.

## Proposal

- Inputs: ply stresses (`σ_11, σ_22, τ_12`) and strengths.
- Output: a scalar `FailureIndex` per mode (fibre tensile/compressive,
  matrix tensile/compressive, inter-laminar shear) and a boolean `failed`.
- All criteria share a common entry point so structural solvers can iterate
  over criteria uniformly.

## Verification

ASTM D3039 tensile coupon result must agree with the analytical prediction
within 2% on the published reference data set.
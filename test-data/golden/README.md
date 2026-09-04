# Golden V&V Test Data

Verification & Validation (V&V) benchmark data per governing industry standards.
Each subdirectory holds golden reference values, tolerance bands, and provenance
information for per-crate V&V test cases.

## Directory layout

| Directory               | Standard(s)                          | Owner crate(s)                     |
|-------------------------|--------------------------------------|------------------------------------|
| `nafems/`               | NAFEMS (structural FEA benchmarks)   | `tpt-tr-structural`                |
| `astm/`                 | ASTM D3039 (composite tension)       | `tpt-tr-aerospace` (composites)    |
| `nasa-tmr/`             | NASA TMR (turbomachinery/CFD)        | `tpt-tr-fluid`, `tpt-tr-propulsion`|
| `rail-en/`              | EN 14363, UIC 518, EN 13979          | `tpt-tr-rail`                      |
| `maritime-imo/`         | IMO SOLAS, DNV GL, Lloyd's Register  | `tpt-tr-maritime`                  |
| `space-ecss/`           | ECSS, NASA-STD-5001                  | `tpt-tr-space`                     |
| `automotive-fmvss/`     | NCAP, FMVSS, ISO 26262, UN GTR 20    | `tpt-tr-automotive`                |

## File format

Each benchmark is a single `.toml` file. Schema:

```toml
[meta]
name        = "Short descriptive name"
source      = "Standard body / publication / paper"
reference   = "URL or DOI"
tolerance   = 0.02          # relative tolerance (0.02 = 2 %)
notes       = "Free-form notes"

[inputs]
# Problem-specific numerical inputs (free key/value floats/strings)

[reference_solution]
# Reference values reported in the source, with units in the key.
# Example: "displacement_tip_m" = 0.1234
```

V&V test code lives alongside the owning crate (e.g.
`crates/structural/tests/vv_nafems.rs`) and reads these TOML files via
`tpt-tr-core` test utilities. When a V&V case is added:

1. Drop the reference data TOML into the appropriate subdirectory.
2. Add a `#[test]` in the owning crate's `tests/` that loads the TOML,
   runs the analysis, and asserts the solution is within `meta.tolerance`
   of the reference values.
3. Cite the source in the test doc comment.

## Status

| Standard group | Files | V&V tests implemented |
|----------------|-------|------------------------|
| NAFEMS         | 0     | 0 |
| ASTM D3039     | 0     | 0 |
| NASA TMR       | 0     | 0 |
| EN 14363/UIC   | 0     | 0 |
| IMO SOLAS/DNV  | 0     | 0 |
| ECSS           | 0     | 0 |
| FMVSS/NCAP     | 0     | 0 |

Per-crate golden data is added incrementally as each physics capability
matures and as authoritative reference data is located.
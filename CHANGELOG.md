# Changelog

## Unreleased

### Fixed
- **LandscapeDisturbance-001**: Corrected Anderson (1982) Fuel Model 5 (`:brush`) fuel loads in `_ANDERSON_SPECS` from `(0.225, 0.112, 0.0, 0.0, 0.579)` to `(0.224, 0.112, 0.0, 0.0, 0.448)` kg/m² (matching Anderson 1982 GTR-INT-122 loads of 1.0 / 0.5 / 0 / 0 / 2.0 short tons/acre). Previously the overstated live woody load caused FM5 Rothermel rate of spread to be underestimated by ~3×.

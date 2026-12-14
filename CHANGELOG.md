# Changelog

All notable changes to mako-sgp4 are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the crate follows
[Semantic Versioning](https://semver.org/spec/v2.0.0.html). Before 1.0, a minor
version bump may break the API; breaking changes are marked **Breaking**.

## [0.4.0] - 2026-12-13

### Added
- GP element set fitting: `fit_gp` fits a GP element set to timestamped TEME
  states or positions by Levenberg-Marquardt batch least squares, with B*
  estimation, a B* prior, a measurement noise model, outlier rejection and
  the fit covariance. New helper `new_fit_observation` and types
  `FitObservation`, `FitMeasurement`, `FitStateNoise`, `FitPositionNoise`,
  `FitOptions`, `GpMetadata`, `FitResult`, `FitResidual` and `FitError`.
  Math spec Section 9 documents the method and its known limitations.
- `no_std` support: the crate needs only `alloc`, with math through `libm`.
  A new `std` feature, on by default, provides the `*_file` functions.
- `Display` and `core::error::Error` for `Sgp4Error`, `GpError`, `DateError`
  and `FitError`, and `Debug` and `PartialEq` on all public types.
- New error variants: `Sgp4Error::InvalidDeltaT`, and
  `GpError::InvalidTLEName`, `OmmJsonWrite`, `OmmCsvWrite`, `NonFiniteValue`,
  `InvalidOmmText` and `InvalidClassification`.
- WebAssembly bindings (`wasm/`, unpublished): GP fitting (`fitGp`,
  `Satellite.refit`) and TLE/OMM KVN export (`toTle`, `toOmmKvn`).

### Changed
- **Breaking:** public fields carry their units in their names.
  `StateVector`'s six scalar fields `r_x` ... `v_z` are now the arrays
  `position_km` and `velocity_km_per_s`. In `GenPerturbElementSet`, the
  angles end in `_deg` (`inclination_deg`,
  `right_ascension_of_ascending_node_deg`, `argument_of_perigee_deg`,
  `mean_anomaly_deg`), and the mean motion and its derivatives are
  `mean_motion_rev_per_day`, `first_derivative_of_mean_motion_rev_per_day2`
  and `second_derivative_of_mean_motion_rev_per_day3`. Units are unchanged:
  km, km/s, degrees and revolutions per day.
- **Breaking:** `to_omm_kvn_string`, `to_omm_xml_string`, `to_omm_json_string`
  and `to_omm_csv_string` return `Result<String, GpError>`. All writers reject
  non-finite values and text that would corrupt the output.
- **Breaking:** public enums are `#[non_exhaustive]`.
- **Breaking:** `Sgp4` now has a private `branches` field, so it cannot be
  constructed with a struct literal or destructured exhaustively outside the
  crate; use `init_sgp4`, a parser, `fit_gp` or `Default`.
- **Breaking:** `CoordinateFrame::J2000` and `Timezone::UT1` are removed; no
  function accepted them. `CoordinateFrame` defaults to `TEME`.
- **Breaking:** the minimum Rust version is 1.88.
- **Breaking:** the `*_file` functions need the `std` feature, and the `csv`
  feature turns it on. Default features are unchanged in effect.
- TLE and OMM parsing is stricter: non-finite fields, bad epochs, malformed
  names and columns, and malformed Alpha-5 catalog numbers (must be a letter
  and four digits) are errors. `init_sgp4` rejects non-finite or out-of-range
  epoch eccentricity and mean motion.
- The Gregorian calendar cutoff is 1582-10-15, not 1582-10-10.
- `sgp4_prop_delta` rejects non-finite or out-of-range `delta_t`.
- In `wasm/`, `Satellite.inclination` is renamed to `inclinationDeg`.

### Fixed
- OMM epoch rounding, OMM number formatting and TLE epoch rounding.
- Overflow in the TLE and OMM writers on extreme values.
- TLE and OMM KVN parsing edge cases: leading spaces in assumed-decimal
  columns, 3-line TLE names starting with `1`, leading KVN `COMMENT` lines,
  and preserving `[...]` in KVN names (such as `NOAA 19 [+]`).
- Division by zero in the Kepler solve output when perturbed eccentricity
  reaches `0`, by keeping `e cos(E)` and `e sin(E)` as products (Vallado's
  form).

## [0.3.0] - 2026-10-07

### Added
- `calc_theta_g`, Greenwich mean sidereal time from a split Julian date.
- `Wgs::flattening`, the Earth's flattening, in `WGS72` and `WGS84`.
- WebAssembly bindings crate (`wasm/`, unpublished) for TLE and OMM KVN
  parsing, propagation and geodetic ground tracks.

### Changed
- **Breaking:** `Wgs` has a new public field, so struct literals of `Wgs`
  must set `flattening`.

## [0.2.0] - 2026-10-06

### Added
- Verification against python-sgp4 on 16 more orbits, alongside the Vallado
  cases. Positions and velocities agree to within 1 mm and 1 mm/s.
- `validate_datetime`, which checks a calendar date and time of day.
- `GenPerturbElementSet::tle_checksum_valid`, the TLE checksum result. A bad
  checksum no longer prints a warning to stderr.
- New error variants `Sgp4Error::NonFiniteState`, and
  `DateError::InvalidCalendarDate` and `InvalidTimeOfDay`.
- The math specification, `docs/mathspec.md`.

### Changed
- **Breaking:** `GenPerturbElementSet` has a new public field, and the error
  enums have new variants.
- TLE lines must be ASCII and start with their line number. OMM epochs are
  validated.
- The Lyddane branch applies at inclinations strictly below 0.2 rad (previously
  0.2 rad or less), matching Vallado.

### Fixed
- Divide by zero in deep-space propagation at high inclination.
- Differences from Vallado's reference code: agreement on the Vallado cases
  improved from within 1 m to within 1 mm.
- The published package no longer includes files outside the crate.

## [0.1.0] - 2026-09-14

### Added
- SGP4/SDP4 propagation to minutes since epoch (`sgp4_prop_delta`) or a UTC
  datetime (`sgp4_prop_datetime`), verified against the Vallado test cases.
- TLE reading and writing, from strings, lines and files, with checksums.
- OMM reading and writing in KVN, and in XML, JSON and CSV behind the `xml`,
  `json` and `csv` features.
- WGS-72 and WGS-84 Earth models, and UTC to Julian date conversions.

[0.4.0]: https://github.com/markparal/mako-sgp4/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/markparal/mako-sgp4/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/markparal/mako-sgp4/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/markparal/mako-sgp4/releases/tag/v0.1.0

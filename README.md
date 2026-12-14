<p align="center">
  <img src="https://raw.githubusercontent.com/markparal/mako-sgp4/HEAD/assets/logo_dark.png" alt="mako-sgp4 logo" width="240">
</p>

# mako-sgp4

[![Build status](https://github.com/markparal/mako-sgp4/actions/workflows/ci.yml/badge.svg)](https://github.com/markparal/mako-sgp4/actions/workflows/ci.yml)
[![Crates.io](https://img.shields.io/crates/v/mako-sgp4.svg)](https://crates.io/crates/mako-sgp4)
[![Documentation](https://docs.rs/mako-sgp4/badge.svg)](https://docs.rs/mako-sgp4)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

A Rust crate to parse, propagate and fit General Perturbation Element Sets (GPs) using Simplified Perturbations Models (SGP4 / SDP4). Both Two-Line Elements (TLEs) and Orbit Mean-Elements Messages (OMMs) are supported, and a GP element set can be fitted to timestamped observations. This code is implemented using the theory and equations found in *History of Analytical Orbit Modeling in the U.S. Space Surveillance System* by Hoots et al. Practical implementation adjustments were made based on *Revisiting Spacetrack Report #3: Rev 3* by Vallado et al.

The name mako-sgp4 pays tribute to the Shortfin Mako Shark, the fastest shark species. The speed and efficiency of the SGP4 propagator make this an apt name.

## Accuracy

The SGP4 propagator is a mean orbital elements propagator. At any point in time, its accuracy to the true position of an orbiting body is typically on the order of hundreds of meters to kilometers. Thus, it is not intended for high-precision operations.

mako-sgp4 is verified against the standard Vallado test cases and additional test cases generated with [python-sgp4](https://github.com/brandon-rhodes/python-sgp4) (found in `test/`). In all propagation cases, mako-sgp4 agrees with both reference implementations to within 1 millimeter in position and 1 millimeter per second in velocity, per component. This is agreement with the reference SGP4 implementations, not with the true orbit.

The GP fit is tested on synthetic data and on three days of real precise ephemerides of Sentinel-1A (LEO), a GPS satellite and two QZSS satellites (inclined geosynchronous), found in `test/fit_real/`. Fits of 1 to 3 days of these orbits match them to 0.1 to 1.3 km RMS, which is SGP4's own model error. At the best arc length for each orbit class, the fitted element set predicts the next day to 0.2 to 1.5 km.

## Documentation

The full API is on [docs.rs](https://docs.rs/mako-sgp4). The crate requires Rust 1.88 or newer (`edition = "2024"`). The [math specification](docs/mathspec.md) documents every equation the crate implements, with references to the source code, the [style guide](docs/styleguide.md) covers contribution conventions, and the [changelog](CHANGELOG.md) records release history.

```bash
# Unit tests, doctests, and default features (XML / JSON / CSV)
cargo test

# TLE and OMM KVN only
cargo test --no-default-features

# Rustdoc
cargo doc --no-deps --open
```

## Usage

Add mako-sgp4 to your projects:

```bash
cargo add mako-sgp4
```

Propagate a TLE to its epoch with this example:

```rust
use mako_sgp4::{from_tle_string, sgp4_prop_delta};

fn main() {
    // Define the TLE string
    let tle_string = "\
    ISS (ZARYA)
    1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
    2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537
    ";

    // Parse the TLE string into an SGP4 propagator. Returns a vector of SGP4 propagators
    let tle_sgp4s = from_tle_string(tle_string).unwrap();

    // Propagate the TLE propagator to the epoch time. Returns a StateVector struct.
    let state = sgp4_prop_delta(&tle_sgp4s[0], 0.0).unwrap();

    // Print the result in TEME coordinates.
    println!(
        "{}\nr_TEME = {:.3?} km\nv_TEME = {:.3?} km/s",
        tle_sgp4s[0].gp.common_name, state.position_km, state.velocity_km_per_s
    );
}
```

SGP4 propagation is accomplished with one of the following functions:
- `sgp4_prop_delta` - Propagates delta_t minutes from epoch
- `sgp4_prop_datetime` - Propagates to a specified UTC datetime

### Fitting a GP element set

`fit_gp` fits a GP element set to timestamped observations, each with optional measurement noise. The supported observation types are TEME full states and TEME positions, which can be mixed freely in one fit. It returns the element set, ready to propagate or write as a TLE or OMM, with its residuals and covariance:

```rust
use mako_sgp4::{
    CoordinateFrame, FitMeasurement, FitOptions, FitStateNoise, fit_gp, new_fit_observation,
    to_tle_string,
};

// `states` holds (UTC datetime, TEME position [km], TEME velocity [km/s]) tuples
let observations: Vec<_> = states
    .iter()
    .map(|&(datetime, position_km, velocity_km_per_s)| {
        let measurement = FitMeasurement::State {
            frame: CoordinateFrame::TEME,
            position_km,
            velocity_km_per_s,
            noise: Some(FitStateNoise::Sigmas {
                position_km: 0.010,
                velocity_km_per_s: 1e-5,
            }),
        };
        new_fit_observation(datetime, measurement)
    })
    .collect();

let mut opts = FitOptions::default();
opts.metadata.catalog_number = Some(25544);
let result = fit_gp(&observations, &opts).unwrap();
println!("RMS {:.1} m", result.rms_position_km.unwrap() * 1000.0);
print!("{}", to_tle_string(&[result.sgp4]).unwrap());
```

The [`fit` module docs](https://docs.rs/mako-sgp4/latest/mako_sgp4/fit/) give measured arc lengths per orbit class and say how far to trust the covariance (not far: it assumes independent errors, and SGP4's model error is correlated in time). A complete program is in `examples/fit_gp.rs`.

Example code lives in [`examples/`](examples/) and can be run with:

```bash
cargo run --example propagate_tle
cargo run --release --example fit_gp
```

### Features

TLE and OMM KVN parsing are always available. XML, JSON, and CSV OMM support are optional Cargo features but **on by default**.

| Feature | Adds |
| --- | --- |
| *(none / core)* | TLE, OMM KVN, GP fitting |
| `std` | `*_file` functions that read and write files |
| `xml` | OMM XML |
| `json` | OMM JSON |
| `csv` | OMM CSV (turns on `std`) |

```bash
cargo add mako-sgp4                                           # TLE, KVN, XML, JSON, CSV, file functions
cargo add mako-sgp4 --no-default-features                     # TLE and KVN only, no_std, depends only on libm
cargo add mako-sgp4 --no-default-features --features json,csv # Exclude XML
```

#### no_std

mako-sgp4 is `#![no_std]` and needs only `alloc`, so it builds for bare-metal targets such as `thumbv7em-none-eabihf`. Turn off default features to drop `std`. The `xml` and `json` features also work without `std`. Only `csv` needs it. Floating-point math comes from [libm](https://crates.io/crates/libm) on every target, so results are bit-identical across platforms.

## WebAssembly

mako-sgp4 compiles to WebAssembly so it can run in a web browser. The [`wasm/`](wasm/) directory contains JavaScript bindings for TLE and OMM KVN parsing and writing, propagation, ground tracks, and GP fitting. Build them with wasm-pack:

```bash
cd wasm
wasm-pack build --target web --profile wasm-release
```

```js
import init, { Satellite, fitGp } from './mako_sgp4_wasm.js';
await init();

const sat = new Satellite(tleText);
const state = sat.propagate(60);               // [x, y, z, vx, vy, vz] 60 min after epoch, TEME [km, km/s]
const track = sat.trackGeodetic(0, 1440, 1);   // [lat, lon, alt, ...] for one day [deg, deg, km]
const fit = fitGp(times, states, 0.01, 1e-5);  // fit TEME states at Unix times [ms]
```

See the [wasm README](wasm/README.md) for setup and the full API.

## Future Work
- **GP fitting**
  - Additional observation types (such as angles and range), reference frames (such as ECEF for GPS receivers), and time scales
  - Covariance helpers: converting the equinoctial covariance to Kozai/classical elements and propagating a 6x6 TEME state covariance
  - Anisotropic (RIC) model-error weighting and optional estimated model-error scale (with a floor)
  - Analytic eccentricity gradient for the C3 branch edge on near-circular orbits
  - Post-fit maneuver helpers (subset-window RMS over residuals and split-arc fitting)
  - Optional Huber weighting and autocorrelation-consistent (Newey-West) covariance if real-world use motivates them
  - Real-data verification fixtures for a true geostationary orbit (e.g. CDDIS multi-GNSS QZS-3 or BeiDou GEO) and a 12-hour HEO / Molniya orbit, plus checking in the branch-edge and eccentricity-floor stress sweeps as `#[ignore]` tests
- **Bindings**
  - Python wrapper

## References
- [Revisiting Spacetrack Report #3: Rev 3 by Vallado et al](https://celestrak.org/publications/AIAA/2006-6753/AIAA-2006-6753-Rev3.pdf)
- [Fundamentals of Astrodynamics and Applications by Vallado](https://celestrak.org/software/vallado-sw.php)
- [Fundamentals of Astrodynamics GitHub Repository by Vallado](https://github.com/CelesTrak/fundamentals-of-astrodynamics?tab=readme-ov-file)
- [History of Analytical Orbit Modeling in the U.S. Space Surveillance System by Hoots et al](https://arc.aiaa.org/doi/abs/10.2514/1.9161?journalCode=jgcd)
- [Space-Track](https://www.space-track.org/auth/login)
- [Celestrak](https://celestrak.org/)
- [python-sgp4](https://github.com/brandon-rhodes/python-sgp4)
- [SGP4 Orbit Determination by Vallado and Crawford](https://celestrak.org/publications/AIAA/2008-6770/)

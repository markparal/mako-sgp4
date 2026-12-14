//! Example demonstrating how to fit a GP element set to TEME states using the mako-sgp4 crate.

// ------------------
// External Libraries
// ------------------

// ------------------
// Internal Libraries
// ------------------
use mako_sgp4::{
    CoordinateFrame, FitMeasurement, FitOptions, FitStateNoise, dayofyr2utc, fit_gp,
    from_tle_string, new_fit_observation, sgp4_prop_delta, to_tle_string,
};

// -------
// Structs
// -------

// -----
// Enums
// -----

// ------
// Traits
// ------

// ---------
// Constants
// ---------

// ---------
// Functions
// ---------
fn main() {
    // Define the TLE that stands in for the real orbit
    let tle_string = "\
    ISS (ZARYA)
    1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
    2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537
    ";
    let truth = &from_tle_string(tle_string).unwrap()[0];

    // Observe TEME states every 10 minutes for 2 days, as from a GPS receiver.
    // These states are exact; the stated 10 m and 1 cm/s noise sets their weight
    let mut observations = Vec::new();
    for k in 0..=288 {
        let minutes = 10.0 * k as f64;
        let datetime = dayofyr2utc(2008, 264.51782528 + minutes / 1440.0).unwrap();
        let state = sgp4_prop_delta(truth, minutes).unwrap();
        let measurement = FitMeasurement::State {
            frame: CoordinateFrame::TEME,
            position_km: state.position_km,
            velocity_km_per_s: state.velocity_km_per_s,
            noise: Some(FitStateNoise::Sigmas {
                position_km: 0.010,
                velocity_km_per_s: 1e-5,
            }),
        };
        observations.push(new_fit_observation(datetime, measurement));
    }

    // Fit with default options, naming the result. The epoch defaults to the
    // latest observation time
    let mut opts = FitOptions::default();
    opts.metadata.name = Some("ISS (FIT)".into());
    opts.metadata.catalog_number = Some(25544);
    let result = fit_gp(&observations, &opts).unwrap();

    // The residual RMS is the measure to trust, not the covariance
    println!(
        "RMS {:.3} m, {} Jacobian builds, {} rejected",
        result.rms_position_km.unwrap() * 1000.0,
        result.iterations,
        result.rejected.len()
    );

    // Write the fitted element set as a TLE
    let tle = to_tle_string(std::slice::from_ref(&result.sgp4)).unwrap();
    print!("{tle}");

    // Predict one day past the fit epoch, which is 2 days after the original
    // TLE's, and compare with the original TLE
    let fitted = sgp4_prop_delta(&result.sgp4, 1440.0).unwrap();
    let original = sgp4_prop_delta(truth, 3.0 * 1440.0).unwrap();
    let miss: f64 = (0..3)
        .map(|i| (fitted.position_km[i] - original.position_km[i]).powi(2))
        .sum::<f64>()
        .sqrt();
    println!("Position difference one day ahead: {:.3} m", miss * 1000.0);
}

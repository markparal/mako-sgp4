//! WebAssembly bindings for mako-sgp4
//!
//! Exposes a [`Satellite`] class to JavaScript that parses a GP element set, propagates it
//! with SGP4/SDP4 and writes it back out, and [`fit_gp`], which fits a new element set to
//! TEME states or positions.

// ------------------
// External Libraries
// ------------------
use wasm_bindgen::prelude::*;

// ------------------
// Internal Libraries
// ------------------
use mako_sgp4::{
    CoordinateFrame, DateTime, FitError, FitMeasurement, FitOptions, FitPositionNoise, FitResult,
    FitStateNoise, GenPerturbElementSet, Sgp4, Timezone, WGS84, calc_theta_g, from_omm_kvn_string,
    from_tle_string, new_fit_observation, sgp4_prop_delta, to_omm_kvn_string, to_tle_string,
};

// -------
// Structs
// -------

/// SGP4 propagator for a single satellite
///
/// Wraps an initialized [`Sgp4`] model for use from JavaScript. All times are minutes since
/// the element set epoch, and all positions are in kilometers.
///
/// # Examples
/// ```rust
/// use mako_sgp4_wasm::Satellite;
///
/// // Parse a TLE
/// let tle = "\
/// ISS (ZARYA)
/// 1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
/// 2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537";
/// let sat = Satellite::new(tle).ok().unwrap();
///
/// // Propagate one orbit at 1 minute steps
/// let track = sat.track_teme(0.0, 92.0, 1.0);
/// assert_eq!(track.len(), 93 * 3);
/// ```
#[wasm_bindgen]
pub struct Satellite {
    /// Initialized SGP4 model
    sgp4: Sgp4,

    /// Element set epoch as Unix time \[ms\]
    epoch_unix_ms: f64,
}

/// Result of a GP fit
///
/// Wraps a [`FitResult`] for use from JavaScript. Residuals and RMS values
/// come from the fitted element set, so they describe exactly what
/// [`Fit::satellite`] propagates.
///
/// # Examples
/// ```rust
/// use mako_sgp4_wasm::{Satellite, fit_gp};
///
/// // Sample states from a TLE every 10 minutes for 6 hours
/// let tle = "\
/// 1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
/// 2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537";
/// let sat = Satellite::new(tle).ok().unwrap();
/// let times: Vec<f64> = (0..37).map(|k| sat.epoch_unix_ms() + k as f64 * 600_000.0).collect();
/// let states: Vec<f64> = (0..37)
///     .flat_map(|k| sat.propagate(k as f64 * 10.0).ok().unwrap())
///     .collect();
///
/// // Fit them back with no stated noise
/// let fit = fit_gp(&times, &states, 0.0, 0.0).ok().unwrap();
/// assert!(fit.rms_position_km().unwrap() < 1e-3);
/// ```
#[wasm_bindgen]
pub struct Fit {
    /// The fit result
    result: FitResult,
}

// ---------
// Constants
// ---------

/// Maximum number of points in a track
///
/// Caps the memory a single track call can allocate, so a tiny step or a huge time span
/// cannot exhaust the browser's memory. One million points is about 24 MB.
const MAX_TRACK_POINTS: usize = 1_000_000;

/// Julian date of the Unix epoch, 1970-01-01 00:00:00 UTC
///
/// Split as mako-sgp4's `utc2jday` returns it.
const UNIX_EPOCH_JD: (f64, f64) = (2_440_587.5, 0.0);

// ---------
// Functions
// ---------

#[wasm_bindgen]
impl Satellite {
    /// Parse the first element set in a string
    ///
    /// Accepts a TLE (2 or 3 lines) or an OMM in KVN format. Text whose first
    /// line other than a KVN `COMMENT` starts with `CCSDS_OMM_VERS`, in any
    /// case, is parsed as OMM KVN, otherwise as TLE.
    ///
    /// # Arguments
    /// * `text` - Element set text
    ///
    /// # Returns
    /// * `Ok(Satellite)` - Initialized propagator for the first element set
    /// * `Err(JsError)` - If no element set could be parsed
    ///
    /// # Errors
    /// * If `text` is empty, cannot be parsed, or contains no element sets
    ///
    /// # Examples
    /// ```rust
    /// use mako_sgp4_wasm::Satellite;
    ///
    /// // Parse a TLE without a name line
    /// let tle = "\
    /// 1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
    /// 2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537";
    /// let sat = Satellite::new(tle).ok().unwrap();
    /// assert_eq!(sat.norad_id(), 25544);
    /// ```
    #[wasm_bindgen(constructor)]
    pub fn new(text: &str) -> Result<Satellite, JsError> {
        // Reject empty input
        let trimmed = text.trim();
        if trimmed.is_empty() {
            return Err(JsError::new("No element set provided"));
        }

        // Pick a parser from the header, the first line that isn't a KVN comment
        let is_kvn = trimmed
            .lines()
            .map(|line| line.trim().to_ascii_uppercase())
            .find(|line| !line.is_empty() && !line.starts_with("COMMENT"))
            .is_some_and(|line| line.starts_with("CCSDS_OMM_VERS"));
        let parsed = if is_kvn {
            from_omm_kvn_string(trimmed)
        } else {
            from_tle_string(trimmed)
        };

        // Keep the first element set
        let sgp4 = parsed
            .map_err(|e| JsError::new(&format!("Could not parse element set: {e}")))?
            .into_iter()
            .next()
            .ok_or_else(|| JsError::new("No element set found"))?;

        Ok(Satellite::from_sgp4(sgp4))
    }

    /// Write the element set as a TLE
    ///
    /// # Returns
    /// * `Ok(String)` - Two lines, or three with a name line
    /// * `Err(JsError)` - If a field doesn't fit the TLE format
    ///
    /// # Errors
    /// * If the TLE writer rejects the element set, for example a catalog
    ///   number above 339999
    ///
    /// # Examples
    /// ```rust
    /// use mako_sgp4_wasm::Satellite;
    ///
    /// // Parse a TLE
    /// let tle = "\
    /// 1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
    /// 2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537";
    /// let sat = Satellite::new(tle).ok().unwrap();
    ///
    /// // Write it back: the same two data lines
    /// let text = sat.to_tle().ok().unwrap();
    /// assert!(text.starts_with("1 25544U 98067A   08264.51782528"));
    /// ```
    #[wasm_bindgen(js_name = toTle)]
    pub fn to_tle(&self) -> Result<String, JsError> {
        to_tle_string(core::slice::from_ref(&self.sgp4))
            .map_err(|e| JsError::new(&format!("Could not write TLE: {e}")))
    }

    /// Write the element set as an OMM in KVN format
    ///
    /// # Returns
    /// * `Ok(String)` - One OMM record
    /// * `Err(JsError)` - If a field can't be written
    ///
    /// # Errors
    /// * If the OMM writer rejects the element set
    ///
    /// # Examples
    /// ```rust
    /// use mako_sgp4_wasm::Satellite;
    ///
    /// // Parse a TLE
    /// let tle = "\
    /// 1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
    /// 2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537";
    /// let sat = Satellite::new(tle).ok().unwrap();
    ///
    /// // Write it as OMM KVN
    /// let text = sat.to_omm_kvn().ok().unwrap();
    /// assert!(text.contains("NORAD_CAT_ID   = 25544"));
    /// ```
    #[wasm_bindgen(js_name = toOmmKvn)]
    pub fn to_omm_kvn(&self) -> Result<String, JsError> {
        to_omm_kvn_string(core::slice::from_ref(&self.sgp4))
            .map_err(|e| JsError::new(&format!("Could not write OMM: {e}")))
    }

    /// Fit a new element set, starting from this one
    ///
    /// As [`fit_gp`], with this element set as the initial guess. Its name,
    /// catalog number and other identifying fields carry over, as do ndot and
    /// nddot, and its B* centers the B* prior.
    ///
    /// # Arguments
    /// * `times_unix_ms` - Observation times, milliseconds since 1970-01-01 00:00:00 UTC \[ms\]
    /// * `data` - TEME states `[x, y, z, vx, vy, vz, ...]` \[km, km/s\] or positions
    ///   `[x, y, z, ...]` \[km\], one per time
    /// * `position_sigma` - One-sigma position noise \[km\], at least 0
    /// * `velocity_sigma` - One-sigma velocity noise \[km/s\], at least 0; unused for positions
    ///
    /// # Returns
    /// * `Ok(Fit)` - The converged fit
    /// * `Err(JsError)` - As for [`fit_gp`]
    ///
    /// # Errors
    /// * As for [`fit_gp`]
    ///
    /// # Examples
    /// ```rust
    /// use mako_sgp4_wasm::Satellite;
    ///
    /// // Positions every 10 minutes for 6 hours from a TLE
    /// let tle = "\
    /// 1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
    /// 2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537";
    /// let sat = Satellite::new(tle).ok().unwrap();
    /// let times: Vec<f64> = (0..37).map(|k| sat.epoch_unix_ms() + k as f64 * 600_000.0).collect();
    /// let positions: Vec<f64> = (0..37)
    ///     .flat_map(|k| sat.propagate(k as f64 * 10.0).ok().unwrap()[..3].to_vec())
    ///     .collect();
    ///
    /// // Refit from the TLE with 10 m noise; the catalog number carries over
    /// let fit = sat.refit(&times, &positions, 0.01, 0.0).ok().unwrap();
    /// assert_eq!(fit.satellite().norad_id(), 25544);
    /// ```
    pub fn refit(
        &self,
        times_unix_ms: &[f64],
        data: &[f64],
        position_sigma: f64,
        velocity_sigma: f64,
    ) -> Result<Fit, JsError> {
        run_fit(
            times_unix_ms,
            data,
            position_sigma,
            velocity_sigma,
            Some(&self.sgp4.gp),
        )
    }

    /// Object name
    ///
    /// # Returns
    /// * `name` - Object name, or an empty string if none was given
    #[wasm_bindgen(getter)]
    pub fn name(&self) -> String {
        self.sgp4.gp.common_name.clone()
    }

    /// NORAD satellite catalog number
    ///
    /// # Returns
    /// * `norad_id` - Catalog number
    #[wasm_bindgen(getter, js_name = noradId)]
    pub fn norad_id(&self) -> i32 {
        self.sgp4.gp.satellite_catalog_number
    }

    /// Element set epoch as Unix time
    ///
    /// Pass to `new Date()` in JavaScript.
    ///
    /// # Returns
    /// * `epoch_unix_ms` - Milliseconds since 1970-01-01 00:00:00 UTC \[ms\]
    #[wasm_bindgen(getter, js_name = epochUnixMs)]
    pub fn epoch_unix_ms(&self) -> f64 {
        self.epoch_unix_ms
    }

    /// Orbital inclination
    ///
    /// # Returns
    /// * `inclination_deg` - Inclination \[deg\]
    #[wasm_bindgen(getter, js_name = inclinationDeg)]
    pub fn inclination_deg(&self) -> f64 {
        self.sgp4.gp.inclination_deg
    }

    /// Orbital eccentricity
    ///
    /// # Returns
    /// * `eccentricity` - Eccentricity \[\]
    #[wasm_bindgen(getter)]
    pub fn eccentricity(&self) -> f64 {
        self.sgp4.gp.eccentricity
    }

    /// Orbital period from the element set mean motion
    ///
    /// # Returns
    /// * `period` - Period \[min\]
    #[wasm_bindgen(getter, js_name = periodMinutes)]
    pub fn period_minutes(&self) -> f64 {
        1440. / self.sgp4.gp.mean_motion_rev_per_day
    }

    /// Deep space flag
    ///
    /// # Returns
    /// * `deep_space` - True if propagated with SDP4 (period of 225 minutes or more)
    #[wasm_bindgen(getter, js_name = deepSpace)]
    pub fn deep_space(&self) -> bool {
        self.sgp4.deep_space
    }

    /// Convert Unix time to minutes since epoch
    ///
    /// # Arguments
    /// * `unix_ms` - Milliseconds since 1970-01-01 00:00:00 UTC, e.g. `Date.now()` \[ms\]
    ///
    /// # Returns
    /// * `t` - Minutes since epoch \[min\]
    ///
    /// # Examples
    /// ```rust
    /// use mako_sgp4_wasm::Satellite;
    ///
    /// // Parse a TLE
    /// let tle = "\
    /// 1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
    /// 2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537";
    /// let sat = Satellite::new(tle).ok().unwrap();
    ///
    /// // One hour after epoch is 60 minutes
    /// let t = sat.minutes_since_epoch(sat.epoch_unix_ms() + 3_600_000.0);
    /// assert!((t - 60.0).abs() < 1e-6);
    /// ```
    #[wasm_bindgen(js_name = minutesSinceEpoch)]
    pub fn minutes_since_epoch(&self, unix_ms: f64) -> f64 {
        (unix_ms - self.epoch_unix_ms()) / 60_000.
    }

    /// Greenwich mean sidereal time (GMST)
    ///
    /// Rotate an Earth model by this angle about its polar axis to align it with the TEME frame.
    ///
    /// # Arguments
    /// * `t` - Minutes since epoch \[min\]
    ///
    /// # Returns
    /// * `theta_g` - GMST \[rad\], wrapped to \[0, 2 * pi)
    ///
    /// # Examples
    /// ```rust
    /// use std::f64::consts::PI;
    /// use mako_sgp4_wasm::Satellite;
    ///
    /// // Parse a TLE
    /// let tle = "\
    /// 1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
    /// 2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537";
    /// let sat = Satellite::new(tle).ok().unwrap();
    ///
    /// // GMST is always within one revolution
    /// let theta_g = sat.gmst(0.0);
    /// assert!((0.0..2.0 * PI).contains(&theta_g));
    /// ```
    pub fn gmst(&self, t: f64) -> f64 {
        calc_theta_g(self.sgp4.jd0, self.sgp4.jdfrac0 + t / 1440.)
    }

    /// Propagate to a single time
    ///
    /// # Arguments
    /// * `t` - Minutes since epoch \[min\]
    ///
    /// # Returns
    /// * `Ok(state)` - `[x, y, z, vx, vy, vz]` in TEME \[km, km/s\]
    /// * `Err(JsError)` - If propagation fails
    ///
    /// # Errors
    /// * If intermediate orbital elements become non-physical (e.g. the satellite decays)
    ///
    /// # Examples
    /// ```rust
    /// use mako_sgp4_wasm::Satellite;
    ///
    /// // Parse a TLE
    /// let tle = "\
    /// 1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
    /// 2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537";
    /// let sat = Satellite::new(tle).ok().unwrap();
    ///
    /// // Propagate to epoch
    /// let state = sat.propagate(0.0).ok().unwrap();
    /// assert_eq!(state.len(), 6);
    /// ```
    pub fn propagate(&self, t: f64) -> Result<Vec<f64>, JsError> {
        let sv = sgp4_prop_delta(&self.sgp4, t)
            .map_err(|e| JsError::new(&format!("Propagation failed: {e}")))?;
        Ok([sv.position_km, sv.velocity_km_per_s].concat())
    }

    /// Propagate a TEME position track
    ///
    /// Stops early if propagation fails (e.g. the satellite decays) or after 1,000,000 points.
    ///
    /// # Arguments
    /// * `start` - First time, minutes since epoch \[min\]
    /// * `end` - Last time, minutes since epoch \[min\]
    /// * `step` - Time step \[min\]
    ///
    /// # Returns
    /// * `track` - `[x0, y0, z0, x1, y1, z1, ...]` in TEME \[km\], empty if `step` is not positive,
    ///   `end` is before `start`, or any input is not finite
    ///
    /// # Examples
    /// ```rust
    /// use mako_sgp4_wasm::Satellite;
    ///
    /// // Parse a TLE
    /// let tle = "\
    /// 1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
    /// 2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537";
    /// let sat = Satellite::new(tle).ok().unwrap();
    ///
    /// // Propagate 90 minutes at 1 minute steps (91 points)
    /// let track = sat.track_teme(0.0, 90.0, 1.0);
    /// assert_eq!(track.len(), 91 * 3);
    /// ```
    #[wasm_bindgen(js_name = trackTeme)]
    pub fn track_teme(&self, start: f64, end: f64, step: f64) -> Vec<f64> {
        let mut track = Vec::new();
        for t in sample_times(start, end, step) {
            match sgp4_prop_delta(&self.sgp4, t) {
                Ok(sv) => track.extend_from_slice(&sv.position_km),
                Err(_) => break,
            }
        }
        track
    }

    /// Propagate a geodetic ground track
    ///
    /// Positions are rotated into an Earth-fixed frame by GMST (neglecting polar motion) and
    /// converted to geodetic coordinates on the WGS-84 ellipsoid. Stops early if propagation
    /// fails (e.g. the satellite decays) or after 1,000,000 points.
    ///
    /// # Arguments
    /// * `start` - First time, minutes since epoch \[min\]
    /// * `end` - Last time, minutes since epoch \[min\]
    /// * `step` - Time step \[min\]
    ///
    /// # Returns
    /// * `track` - `[lat0, lon0, alt0, ...]` \[deg, deg, km\], empty if `step` is not positive,
    ///   `end` is before `start`, or any input is not finite
    ///
    /// # Examples
    /// ```rust
    /// use mako_sgp4_wasm::Satellite;
    ///
    /// // Parse a TLE
    /// let tle = "\
    /// 1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
    /// 2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537";
    /// let sat = Satellite::new(tle).ok().unwrap();
    ///
    /// // Altitude at epoch is a few hundred kilometers
    /// let track = sat.track_geodetic(0.0, 0.0, 1.0);
    /// assert!((300.0..450.0).contains(&track[2]));
    /// ```
    #[wasm_bindgen(js_name = trackGeodetic)]
    pub fn track_geodetic(&self, start: f64, end: f64, step: f64) -> Vec<f64> {
        let mut track = Vec::new();
        for t in sample_times(start, end, step) {
            match sgp4_prop_delta(&self.sgp4, t) {
                Ok(sv) => {
                    let (lat, lon, alt) = teme2geodetic(&sv.position_km, self.gmst(t));
                    track.extend_from_slice(&[lat, lon, alt]);
                }
                Err(_) => break,
            }
        }
        track
    }
}

impl Satellite {
    /// Wrap an initialized SGP4 model
    ///
    /// # Arguments
    /// * `sgp4` - The initialized model
    ///
    /// # Returns
    /// * `satellite` - The model with its epoch as Unix time
    fn from_sgp4(sgp4: Sgp4) -> Satellite {
        // Subtract whole days and day-fractions separately to limit rounding error
        let epoch_unix_ms =
            ((sgp4.jd0 - UNIX_EPOCH_JD.0) + (sgp4.jdfrac0 - UNIX_EPOCH_JD.1)) * 86_400_000.;
        Satellite {
            sgp4,
            epoch_unix_ms,
        }
    }
}

#[wasm_bindgen]
impl Fit {
    /// The fitted element set, ready to propagate or write out
    ///
    /// # Returns
    /// * `satellite` - A copy of the fitted element set
    pub fn satellite(&self) -> Satellite {
        Satellite::from_sgp4(self.result.sgp4.clone())
    }

    /// RMS of the 3D position residuals over kept observations
    ///
    /// # Returns
    /// * `rms` - Position RMS \[km\], or `undefined` if no kept observation has
    ///   a position, which can't happen with states or positions
    #[wasm_bindgen(getter, js_name = rmsPositionKm)]
    pub fn rms_position_km(&self) -> Option<f64> {
        self.result.rms_position_km
    }

    /// RMS of the 3D velocity residuals over kept observations
    ///
    /// # Returns
    /// * `rms` - Velocity RMS \[km/s\], or `undefined` for a position-only fit
    #[wasm_bindgen(getter, js_name = rmsVelocityKmPerS)]
    pub fn rms_velocity_km_per_s(&self) -> Option<f64> {
        self.result.rms_velocity_km_per_s
    }

    /// Variance factor of the fit
    ///
    /// # Returns
    /// * `factor` - The variance factor, or `undefined` for a single state
    #[wasm_bindgen(getter, js_name = varianceFactor)]
    pub fn variance_factor(&self) -> Option<f64> {
        self.result.variance_factor
    }

    /// Jacobian builds, summed over all outlier passes
    ///
    /// # Returns
    /// * `iterations` - Number of Jacobian builds
    #[wasm_bindgen(getter)]
    pub fn iterations(&self) -> usize {
        self.result.iterations
    }

    /// Indices of the rejected observations
    ///
    /// # Returns
    /// * `rejected` - Input indices, ascending
    #[wasm_bindgen(getter)]
    pub fn rejected(&self) -> Vec<u32> {
        self.result.rejected.iter().map(|&i| i as u32).collect()
    }

    /// Position residuals in radial, in-track and cross-track axes
    ///
    /// Observed minus computed, one per input observation, rejected ones
    /// included. An observation without a position would hold three NaNs, so
    /// the indices always match the input.
    ///
    /// # Returns
    /// * `residuals` - `[r0, i0, c0, r1, ...]` \[km\]
    #[wasm_bindgen(getter, js_name = residualsRic)]
    pub fn residuals_ric(&self) -> Vec<f64> {
        self.result
            .residuals
            .iter()
            .flat_map(|r| r.position_ric_km.unwrap_or([f64::NAN; 3]))
            .collect()
    }

    /// Covariance of the fitted unknowns
    ///
    /// Row-major 7 x 7 in the order n (Kozai) \[rad/min\], a_f, a_g, chi, psi
    /// \[\], lambda \[rad\], B* \[1/ER\]. a_f, a_g, chi, psi and lambda use
    /// the retrograde factor given by `retrogradeFactor`.
    ///
    /// # Returns
    /// * `covariance` - 49 values
    #[wasm_bindgen(getter)]
    pub fn covariance(&self) -> Vec<f64> {
        self.result.covariance.iter().flatten().copied().collect()
    }

    /// Retrograde factor of the covariance
    ///
    /// Defines a_f, a_g, chi, psi and lambda in `covariance`: +1 if the
    /// starting orbit is at or below 90 deg inclination, else -1, kept for
    /// the whole fit, so a fit near 90 deg can end on either side.
    ///
    /// # Returns
    /// * `factor` - +1 or -1
    #[wasm_bindgen(getter, js_name = retrogradeFactor)]
    pub fn retrograde_factor(&self) -> f64 {
        self.result.retrograde_factor
    }
}

/// Fit a GP element set to TEME states or positions
///
/// Runs mako-sgp4's `fit_gp` with default options. `data` holds 6 values per
/// time for states or 3 for positions. The fit epoch is the latest
/// observation time, rounded to the TLE epoch grid. Position-only data
/// usually needs a starting element set; use [`Satellite::refit`] for that.
///
/// # Arguments
/// * `times_unix_ms` - Observation times, milliseconds since 1970-01-01 00:00:00 UTC \[ms\]
/// * `data` - TEME states `[x, y, z, vx, vy, vz, ...]` \[km, km/s\] or positions
///   `[x, y, z, ...]` \[km\], one per time
/// * `position_sigma` - One-sigma position noise \[km\], at least 0
/// * `velocity_sigma` - One-sigma velocity noise \[km/s\], at least 0; unused for positions
///
/// # Returns
/// * `Ok(Fit)` - The converged fit
/// * `Err(JsError)` - If the input is malformed or the fit fails
///
/// # Errors
/// * If `data` isn't 3 or 6 values per time, or a time isn't finite
/// * If the fit rejects the input or doesn't converge; the message names the
///   reason, with the RMS for a fit that didn't converge
///
/// # Examples
/// ```rust
/// use mako_sgp4_wasm::{Satellite, fit_gp};
///
/// // States every 10 minutes for 6 hours from a TLE
/// let tle = "\
/// 1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
/// 2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537";
/// let sat = Satellite::new(tle).ok().unwrap();
/// let times: Vec<f64> = (0..37).map(|k| sat.epoch_unix_ms() + k as f64 * 600_000.0).collect();
/// let states: Vec<f64> = (0..37)
///     .flat_map(|k| sat.propagate(k as f64 * 10.0).ok().unwrap())
///     .collect();
///
/// // Fit with 10 m and 1 cm/s noise; nothing is rejected
/// let fit = fit_gp(&times, &states, 0.01, 1e-5).ok().unwrap();
/// assert!(fit.rejected().is_empty());
/// ```
#[wasm_bindgen(js_name = fitGp)]
pub fn fit_gp(
    times_unix_ms: &[f64],
    data: &[f64],
    position_sigma: f64,
    velocity_sigma: f64,
) -> Result<Fit, JsError> {
    run_fit(times_unix_ms, data, position_sigma, velocity_sigma, None)
}

/// Build observations and run the fit
///
/// # Arguments
/// * `times_unix_ms` - Observation times \[ms\]
/// * `data` - States or positions, 6 or 3 values per time \[km, km/s\]
/// * `position_sigma` - One-sigma position noise \[km\]
/// * `velocity_sigma` - One-sigma velocity noise \[km/s\]
/// * `initial` - Optional starting element set
///
/// # Returns
/// * `Ok(Fit)` - The converged fit
/// * `Err(JsError)` - If the input is malformed or the fit fails
fn run_fit(
    times_unix_ms: &[f64],
    data: &[f64],
    position_sigma: f64,
    velocity_sigma: f64,
    initial: Option<&GenPerturbElementSet>,
) -> Result<Fit, JsError> {
    // Values per observation: a state or a position
    let n = times_unix_ms.len();
    let width = match data.len() {
        len if n > 0 && len == 6 * n => 6,
        len if n > 0 && len == 3 * n => 3,
        _ => return Err(JsError::new("Data must hold 3 or 6 values per time")),
    };

    let mut observations = Vec::with_capacity(n);
    for (k, &ms) in times_unix_ms.iter().enumerate() {
        let datetime = unix_ms_to_utc(ms)
            .ok_or_else(|| JsError::new(&format!("Time {k} is not a valid Unix time")))?;
        let v = &data[width * k..width * (k + 1)];
        let measurement = if width == 6 {
            FitMeasurement::State {
                frame: CoordinateFrame::TEME,
                position_km: [v[0], v[1], v[2]],
                velocity_km_per_s: [v[3], v[4], v[5]],
                noise: Some(FitStateNoise::Sigmas {
                    position_km: position_sigma,
                    velocity_km_per_s: velocity_sigma,
                }),
            }
        } else {
            FitMeasurement::Position {
                frame: CoordinateFrame::TEME,
                position_km: [v[0], v[1], v[2]],
                noise: Some(FitPositionNoise::Sigma(position_sigma)),
            }
        };
        observations.push(new_fit_observation(datetime, measurement));
    }

    // Default options; an initial guess also supplies the metadata
    let mut opts = FitOptions::default();
    opts.initial_guess = initial.cloned();
    match mako_sgp4::fit_gp(&observations, &opts) {
        Ok(result) => Ok(Fit { result }),
        Err(FitError::NotConverged(result)) => Err(JsError::new(&match result.rms_position_km {
            Some(rms) => format!("Fit did not converge (position RMS {rms:.3} km)"),
            None => "Fit did not converge".to_string(),
        })),
        Err(e) => Err(JsError::new(&format!("Fit failed: {e}"))),
    }
}

/// Convert Unix time to a UTC datetime
///
/// Unix time has no leap seconds, so neither does the result.
///
/// # Arguments
/// * `unix_ms` - Milliseconds since 1970-01-01 00:00:00 UTC \[ms\]
///
/// # Returns
/// * `Some(DateTime)` - The UTC datetime
/// * `None` - If the time isn't finite or is more than about 7900 years from 1970
///
/// # References
/// - [Howard Hinnant, chrono-Compatible Low-Level Date Algorithms](https://howardhinnant.github.io/date_algorithms.html#civil_from_days)
fn unix_ms_to_utc(unix_ms: f64) -> Option<DateTime> {
    if !unix_ms.is_finite() || unix_ms.abs() > 2.5e14 {
        return None;
    }

    // Whole days since 1970-01-01 and the milliseconds into the day. A time
    // just before midnight can round up to a whole day, which belongs to the
    // next one
    let mut days = (unix_ms / 86_400_000.).floor();
    let mut ms_of_day = unix_ms - days * 86_400_000.;
    if ms_of_day >= 86_400_000. {
        days += 1.;
        ms_of_day = 0.;
    }

    // Civil date from days (Hinnant's civil_from_days)
    let z = days as i64 + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = yoe + era * 400 + i64::from(month <= 2);

    // Clock time in milliseconds, where the subtractions are exact; the
    // second keeps the sub-millisecond part
    let hour = (ms_of_day / 3_600_000.).floor();
    let ms_of_hour = ms_of_day - hour * 3_600_000.;
    let minute = (ms_of_hour / 60_000.).floor();
    let second = (ms_of_hour - minute * 60_000.) / 1000.;
    Some(DateTime {
        year: year as i32,
        month: month as i32,
        day: day as i32,
        hour: hour as i32,
        minute: minute as i32,
        second,
        timezone: Timezone::UTC,
    })
}

/// Generate evenly spaced sample times
///
/// The number of samples is capped at [`MAX_TRACK_POINTS`].
///
/// # Arguments
/// * `start` - First time \[min\]
/// * `end` - Last time, included if it falls on a step \[min\]
/// * `step` - Time step \[min\]
///
/// # Returns
/// * `times` - Iterator of times, empty if `step` is not positive, `end` is before `start`,
///   or any input is not finite
fn sample_times(start: f64, end: f64, step: f64) -> impl Iterator<Item = f64> {
    // Reject non-finite inputs, non-positive steps, and reversed spans (NaN fails every check)
    let span = end - start;
    let valid = step.is_finite() && step > 0. && span.is_finite() && span >= 0.;

    // Count samples from the span to avoid accumulating floating-point error.
    // A ratio within rounding of a whole number of steps keeps `end`
    let n = if valid {
        let ratio = span / step;
        let nearest = ratio.round();
        let steps = if (ratio - nearest).abs() <= 1e-9 * nearest.max(1.0) {
            nearest
        } else {
            ratio.floor()
        };
        (steps as usize).min(MAX_TRACK_POINTS - 1) + 1
    } else {
        0
    };
    (0..n).map(move |k| start + k as f64 * step)
}

/// Convert a TEME position to geodetic coordinates
///
/// Rotates about the polar axis by GMST into an Earth-fixed frame (neglecting polar motion),
/// then solves for geodetic latitude on the WGS-84 ellipsoid by fixed-point iteration.
///
/// # Arguments
/// * `position` - TEME position \[x, y, z\] \[km\]
/// * `theta_g` - Greenwich mean sidereal time \[rad\]
///
/// # Returns
/// * `(lat, lon, alt)` - Geodetic latitude \[deg\], longitude in \[-180, 180\] \[deg\], and altitude \[km\]
///
/// # References
/// - [Fundamentals of Astrodynamics and Applications by Vallado et al](https://celestrak.org/software/vallado-sw.php)
fn teme2geodetic(position: &[f64; 3], theta_g: f64) -> (f64, f64, f64) {
    let [x, y, z] = *position;

    // Rotate about Z by -GMST into the Earth-fixed frame
    let (s, c) = theta_g.sin_cos();
    let x_ef = c * x + s * y;
    let y_ef = -s * x + c * y;

    // Longitude and distance from the polar axis
    let lon = y_ef.atan2(x_ef);
    let p = x_ef.hypot(y_ef);

    // Iterate on geodetic latitude, starting from the spherical estimate
    let e2 = WGS84.flattening * (2. - WGS84.flattening);
    let mut lat = z.atan2(p * (1. - e2));
    let mut n = WGS84.r_earth_eq;
    for _ in 0..6 {
        n = WGS84.r_earth_eq / (1. - e2 * lat.sin().powi(2)).sqrt();
        lat = (z + n * e2 * lat.sin()).atan2(p);
    }

    // Altitude above the ellipsoid, using the polar form near the poles
    let alt = if lat.cos().abs() > 1e-10 {
        p / lat.cos() - n
    } else {
        z.abs() - n * (1. - e2)
    };

    (lat.to_degrees(), lon.to_degrees(), alt)
}

// ----------
// Unit Tests
// ----------

#[cfg(test)]
mod tests {
    use super::*;

    const ISS: &str = "\
ISS (ZARYA)
1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537
";

    #[test]
    fn parses_tle() {
        let sat = Satellite::new(ISS).ok().unwrap();
        assert_eq!(sat.norad_id(), 25544);
        assert_eq!(sat.name(), "ISS (ZARYA)");
        assert!(!sat.deep_space());
        assert!((sat.period_minutes() - 91.6).abs() < 0.1);
    }

    #[test]
    fn parses_omm_kvn() {
        let omm = "\
CCSDS_OMM_VERS = 2.0
OBJECT_NAME    = 2026-106A
OBJECT_ID      = 2026-106A
EPOCH          = 2026-06-14T15:07:48.259488
MEAN_MOTION    = 15.11169557
ECCENTRICITY   = .00147468
INCLINATION    = 97.5103
RA_OF_ASC_NODE = 247.7605
ARG_OF_PERICENTER = 169.6213
MEAN_ANOMALY   = 190.5325
EPHEMERIS_TYPE = 0
CLASSIFICATION_TYPE = U
NORAD_CAT_ID   = 69097
ELEMENT_SET_NO = 999
REV_AT_EPOCH   = 459
BSTAR          = .39221734E-3
MEAN_MOTION_DOT = .6535E-4
MEAN_MOTION_DDOT = 0
";
        let sat = Satellite::new(omm).ok().unwrap();
        assert_eq!(sat.norad_id(), 69097);
        assert_eq!(sat.name(), "2026-106A");
    }

    #[test]
    fn parses_omm_kvn_after_comment() {
        let tle = mako_sgp4::gp::from_tle_string(ISS).unwrap();
        let kvn = mako_sgp4::gp::to_omm_kvn_string(&tle).unwrap();
        let omm = format!(
            "COMMENT leading comment\n{}",
            kvn.replacen("CCSDS_OMM_VERS", "ccsds_omm_vers", 1)
        );
        let sat = Satellite::new(&omm).ok().unwrap();
        assert_eq!(sat.norad_id(), 25544);
    }

    #[test]
    fn epoch_matches_unix_time() {
        // 2008 day 264.51782528 = 2008-09-20 12:25:40.104 UTC
        let sat = Satellite::new(ISS).ok().unwrap();
        assert!((sat.epoch_unix_ms() - 1_221_913_540_104.0).abs() < 1.0);
    }

    #[test]
    fn empty_track_for_bad_step() {
        let sat = Satellite::new(ISS).ok().unwrap();
        assert!(sat.track_teme(0.0, 90.0, 0.0).is_empty());
        assert!(sat.track_teme(90.0, 0.0, 1.0).is_empty());
    }

    #[test]
    fn track_is_capped() {
        let sat = Satellite::new(ISS).ok().unwrap();
        assert_eq!(
            sat.track_teme(0.0, 1440.0, 1e-9).len(),
            MAX_TRACK_POINTS * 3
        );
    }

    #[test]
    fn unix_time_converts_to_utc() {
        // The ISS epoch: 2008 day 264.51782528 = 2008-09-20 12:25:40.104 UTC
        let sat = Satellite::new(ISS).ok().unwrap();
        let dt = unix_ms_to_utc(sat.epoch_unix_ms()).unwrap();
        assert_eq!((dt.year, dt.month, dt.day), (2008, 9, 20));
        assert_eq!((dt.hour, dt.minute), (12, 25));
        assert!((dt.second - 40.104192).abs() < 1e-6, "{}", dt.second);

        // Before 1970, a leap day, and non-finite input
        let dt = unix_ms_to_utc(-86_400_000.0 * 365.0).unwrap();
        assert_eq!((dt.year, dt.month, dt.day, dt.hour), (1969, 1, 1, 0));
        let dt = unix_ms_to_utc(951_782_400_000.0).unwrap();
        assert_eq!((dt.year, dt.month, dt.day), (2000, 2, 29));
        assert!(unix_ms_to_utc(f64::NAN).is_none());

        // A time just before 1970 that rounds to a whole day is midnight
        let dt = unix_ms_to_utc(-1e-10).unwrap();
        assert_eq!(
            (dt.year, dt.month, dt.day, dt.hour, dt.minute),
            (1970, 1, 1, 0, 0)
        );
        assert_eq!(dt.second, 0.0);
    }

    #[test]
    fn fits_states_and_positions() {
        // Six hours of states from the ISS TLE, every 10 minutes
        let sat = Satellite::new(ISS).ok().unwrap();
        let times: Vec<f64> = (0..37)
            .map(|k| sat.epoch_unix_ms() + k as f64 * 600_000.0)
            .collect();
        let states: Vec<f64> = (0..37)
            .flat_map(|k| sat.propagate(k as f64 * 10.0).ok().unwrap())
            .collect();
        let fit = fit_gp(&times, &states, 0.0, 0.0).ok().unwrap();
        let rms = fit.rms_position_km().unwrap();
        assert!(rms < 1e-3, "{rms}");
        assert!(fit.rms_velocity_km_per_s().is_some());
        assert!(fit.rejected().is_empty());
        assert_eq!(fit.residuals_ric().len(), 37 * 3);
        assert_eq!(fit.covariance().len(), 49);

        // The fitted set reproduces the last state and writes a TLE
        let fitted = fit.satellite();
        let t = fitted.minutes_since_epoch(times[36]);
        let r = fitted.propagate(t).ok().unwrap();
        assert!((0..3).all(|i| (r[i] - states[216 + i]).abs() < 1e-3));
        assert!(fitted.to_tle().ok().unwrap().lines().count() == 2);

        // Positions alone, starting from the TLE, keep its name and catalog
        let positions: Vec<f64> = states.chunks(6).flat_map(|s| [s[0], s[1], s[2]]).collect();
        let fit = sat.refit(&times, &positions, 0.01, 0.0).ok().unwrap();
        assert!(fit.rms_velocity_km_per_s().is_none());
        assert_eq!(fit.satellite().name(), "ISS (ZARYA)");
        assert_eq!(fit.satellite().norad_id(), 25544);
        assert!(
            fit.satellite()
                .to_omm_kvn()
                .ok()
                .unwrap()
                .contains("NORAD_CAT_ID")
        );
    }

    #[test]
    fn track_keeps_end_on_a_step() {
        // 0.3 / 0.1 is 2.9999999999999996, still three steps
        assert_eq!(sample_times(0.0, 0.3, 0.1).count(), 4);
        assert_eq!(sample_times(0.0, 0.35, 0.1).count(), 4);
    }

    #[test]
    fn empty_track_for_non_finite_inputs() {
        assert_eq!(sample_times(0.0, f64::INFINITY, 1.0).count(), 0);
        assert_eq!(sample_times(f64::NAN, 90.0, 1.0).count(), 0);
        assert_eq!(sample_times(0.0, 90.0, f64::NAN).count(), 0);
        assert_eq!(sample_times(0.0, 90.0, f64::INFINITY).count(), 0);
    }

    #[test]
    fn geodetic_track_is_plausible() {
        let sat = Satellite::new(ISS).ok().unwrap();
        let track = sat.track_geodetic(0.0, 1440.0, 5.0);
        assert_eq!(track.len(), 289 * 3);
        for p in track.chunks(3) {
            // Geodetic latitude can exceed the inclination by up to about 0.2 deg
            assert!(p[0].abs() <= 51.9, "latitude {}", p[0]);
            assert!((-180.0..=180.0).contains(&p[1]), "longitude {}", p[1]);
            assert!((300.0..450.0).contains(&p[2]), "altitude {}", p[2]);
        }
    }

    #[test]
    fn geodetic_on_equator() {
        let (lat, lon, alt) = teme2geodetic(&[WGS84.r_earth_eq + 400.0, 0.0, 0.0], 0.0);
        assert!(lat.abs() < 1e-9 && lon.abs() < 1e-9);
        assert!((alt - 400.0).abs() < 1e-9);
    }

    #[test]
    fn geodetic_on_pole() {
        let b = WGS84.r_earth_eq * (1.0 - WGS84.flattening);
        let (lat, _, alt) = teme2geodetic(&[0.0, 0.0, b + 400.0], 0.0);
        assert!((lat - 90.0).abs() < 1e-9);
        assert!((alt - 400.0).abs() < 1e-6);
    }
}

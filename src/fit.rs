//! Module for fitting a general perturbations element set to timestamped
//! observations.
//!
//! [`fit_gp`] fits a GP element set to timestamped observations. The public
//! types describe the fit's input and output: observations
//! ([`FitObservation`]) with optional measurement noise, options
//! ([`FitOptions`]), and the result ([`FitResult`]) or error ([`FitError`]).
//! Each observation pairs a time with a [`FitMeasurement`], so one fit can
//! mix kinds of measurement. The supported kinds are TEME full states and
//! TEME positions. Observations are built with
//! [`new_fit_observation`] and options from [`FitOptions::default`] with
//! fields assigned, because the fit structs are `#[non_exhaustive]`.
//!
//! The fit works in equinoctial elements, which stay well defined for
//! circular and equatorial orbits where the classical argument of perigee and
//! node are not. This module also holds the conversions between equinoctial
//! elements, the classical elements a TLE or OMM stores, and TEME states, the
//! time helpers that place observations relative to the fit epoch, the
//! validation of the input, the noise model, the starting guess (the
//! fixed-point loop and the candidates built from full states and from
//! Gibbs/Herrick-Gibbs triples of positions), the Levenberg-Marquardt
//! solve, which holds the branch choices SGP4 makes from the elements, slides
//! along an edge between branches it reaches, fits both sides of the edges
//! near its result, and certifies a result that stalls at SGP4's
//! eccentricity floor, the outlier rejection (a pre-screen of gross
//! errors before the first fit, then passes that reject and refit), and the
//! finish: the covariance, the output element set and the residuals.
//!
//! # Choosing the data
//!
//! The arc length that predicts best depends on the orbit. Measured on one
//! week of real ephemerides, the error of the next day's prediction stops
//! improving at about 2 to 3 days of data for LEO (0.6 to 0.9 km), 0.5 to 1
//! day for GPS (0.2 to 0.25 km, growing to 1.1 km at 5 days as SGP4's
//! lunisolar terms drift from the truth) and about 2 days for inclined
//! geosynchronous orbits (1.5 km). 12-hour HEO and geostationary orbits
//! were not measured. Sampling more densely than every few minutes mostly
//! costs time: it shrinks the covariance but not the actual error.
//!
//! - **A single state** fixes where the satellite is at its own time, so fit
//!   it at an epoch near that time, the default. One more than a day from
//!   `FitOptions::epoch` needs more data or a tighter B* prior, or the fit
//!   returns [`FitError::Underdetermined`].
//! - **B\* from little data.** A single state or a short arc says little
//!   about drag, so B\* stays near the prior center, 0 by default. A
//!   ballistic-coefficient estimate gives a better center:
//!   B\* = rho0 * B / 2, with B = C_d * A / m \[m^2/kg\] and
//!   rho0 = 0.157 kg/m^2/ER (Vallado), the 2.461e-8 kg/m^3 reference density
//!   times one Earth radius.
//! - **Sparse positions**, such as one or two optical points per night, never
//!   give three positions close enough to start from, so they need
//!   `FitOptions::initial_guess`; without it the fit returns
//!   [`FitError::StartingGuessFailed`].
//! - **Maneuvers.** One GP set can't describe the orbit before and after a
//!   burn, so a fit across one returns a compromise with a large
//!   `rms_position_km` and no error. With known maneuver times, split the
//!   observations at each one and fit each segment separately. Without them,
//!   an RMS well above what is typical for the orbit class is the warning
//!   sign, and a plot of in-track residuals against time shows a kink at the
//!   maneuver.
//! - **Leap seconds** are not handled: an arc that spans one is 1 s off after
//!   it, as SGP4 itself is.
//!
//! # Judging the result
//!
//! `rms_position_km` and the prediction error against held-out data are the
//! measures to trust. The covariance is the formal least-squares covariance,
//! which assumes independent errors; SGP4's model error is correlated in
//! time, so it is optimistic, more so the denser the sampling and the longer
//! the arc. On real orbits at a 10-minute spacing, the actual position error
//! inside the arc is about 11 times the formal sigma over 1 day and 25 times
//! over 5 days; one day of LEO states every 10 s is about 70 times
//! optimistic, every minute about 28 times and every 20 minutes about 7
//! times. No covariance describes prediction beyond the fit arc.
//!
//! A near-circular orbit's eccentricity below 1e-6 is resolved only to
//! SGP4's floor there, which SGP4 applies at each propagation time. Such a
//! fit is checked point by point around the floor, which can take up to
//! about 380 Jacobian builds in all instead of the usual handful.

// ------------------
// External Libraries
// ------------------
use alloc::boxed::Box;
use alloc::string::String;
use alloc::vec::Vec;
use core::f64::consts::PI;
use core::fmt;

// ------------------
// Internal Libraries
// ------------------
use crate::common::{CoordinateFrame, StateVector, WGS72, Wgs, deg2rad};
use crate::gp::GenPerturbElementSet;
use crate::linalg::{Svd, damped_step, householder_qr, jacobi_svd, solve_lower, svd_project};
use crate::math::{abs, atan2, cos, rem_euclid, round, sin, sqrt};
use crate::sgp4::{
    Branches, C3_E, DEEP_SPACE_PERIOD, HALF_DAY_BAND_E, HALF_DAY_E, HALF_DAY_N, RAAN_RATE_I,
    SIMPLIFIED_DRAG_HP, Sgp4, Sgp4Error, WHOLE_DAY_N, init_sgp4, init_sgp4_with_branches,
    sgp4_prop_datetime, sgp4_prop_delta,
};
use crate::time::{DateTime, Timezone, round_to_tle_epoch, utc2jday};

// -------
// Structs
// -------

/// One timestamped observation for the GP fit
///
/// A time and a [`FitMeasurement`]. Every kind of measurement goes through
/// this one type, so kinds can be mixed freely in one list, in any order,
/// with repeated times. Built with [`new_fit_observation`].
///
/// # Examples
/// ```rust
/// use mako_sgp4::{CoordinateFrame, DateTime, FitMeasurement, Timezone, new_fit_observation};
///
/// // A TEME state at 2024-03-01 12:00:00 UTC, with no measurement noise
/// let datetime = DateTime {
///     year: 2024,
///     month: 3,
///     day: 1,
///     hour: 12,
///     minute: 0,
///     second: 0.0,
///     timezone: Timezone::UTC,
/// };
/// let measurement = FitMeasurement::State {
///     frame: CoordinateFrame::TEME,
///     position_km: [6778.0, 0.0, 0.0],
///     velocity_km_per_s: [0.0, 4.8, 5.9],
///     noise: None,
/// };
/// let obs = new_fit_observation(datetime, measurement);
///
/// assert_eq!(obs.datetime, datetime);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct FitObservation {
    /// Observation time; UTC is the only time scale today
    pub datetime: DateTime,

    /// What was measured at that time
    pub measurement: FitMeasurement,
}

/// Identifying fields for the fitted element set
///
/// Each field that is set overrides the same field of the initial GP set, if
/// one is given; each field that is `None` comes from the initial GP set, or
/// else from the default: empty name and designator, catalog number 0,
/// classification `U`, and element set and rev numbers 0. The fit doesn't
/// check these against any output format; the TLE and OMM writers do.
///
/// # Examples
/// ```rust
/// use mako_sgp4::GpMetadata;
///
/// // Name the result and give it a catalog number; leave the rest unset
/// let mut metadata = GpMetadata::default();
/// metadata.name = Some("ISS (ZARYA)".into());
/// metadata.catalog_number = Some(25544);
///
/// assert_eq!(metadata.classification, None);
/// ```
#[derive(Debug, Default, Clone, PartialEq)]
#[non_exhaustive]
pub struct GpMetadata {
    /// Object name
    pub name: Option<String>,

    /// Satellite catalog number
    pub catalog_number: Option<i32>,

    /// International designator
    pub intl_designator: Option<String>,

    /// Classification, such as `U` for unclassified
    pub classification: Option<char>,

    /// Element set number; never incremented by the fit
    pub element_set_number: Option<i32>,

    /// Revolution number at the fit epoch, used as given
    pub rev_number: Option<i64>,
}

/// Options for the GP fit
///
/// Built from [`FitOptions::default`] with fields assigned. Every value is
/// checked before the fit starts, and the first one out of range is named in
/// [`FitError::InvalidOptions`]; the metadata is not checked.
///
/// # Examples
/// ```rust
/// use mako_sgp4::FitOptions;
///
/// // Center the B* prior on a ballistic-coefficient estimate and name the result
/// let mut opts = FitOptions::default();
/// opts.bstar_prior_center = Some(2.5e-4);
/// opts.metadata.catalog_number = Some(25544);
///
/// assert_eq!(opts.outlier_cutoff, Some(10.0));
/// ```
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct FitOptions {
    /// Fit epoch; `None` uses the latest observation time. Either way it is
    /// rounded to the nearest 1e-8 day, the TLE epoch resolution
    pub epoch: Option<DateTime>,

    /// Element set that gives the starting orbit, ndot and nddot, the prior
    /// center unless `bstar_prior_center` is set, and any metadata not set in
    /// `metadata`
    pub initial_guess: Option<GenPerturbElementSet>,

    /// Identifying fields for the result
    pub metadata: GpMetadata,

    /// Center of the B* prior \[1/ER\]; `None` uses the initial GP set's B*,
    /// or else 0. Must be finite if set. A ballistic-coefficient estimate is
    /// B* = rho0 * C_d * A / (2 m), with rho0 = 0.157 kg/m^2/ER
    pub bstar_prior_center: Option<f64>,

    /// One-sigma width of the B* prior \[1/ER\], finite and positive; default 1e-2
    pub bstar_prior_width: f64,

    /// Outlier cutoff as a multiple of the median normalized residual,
    /// finite and at least 3; default `Some(10.0)`, and `None` turns
    /// rejection off
    pub outlier_cutoff: Option<f64>,

    /// Largest fraction of the input observations that may be rejected,
    /// above 0 and below 0.5; default 0.25
    pub max_rejected_fraction: f64,

    /// Jacobian builds per Levenberg-Marquardt run, at least 1
    pub max_iterations: usize,

    /// Convergence threshold on the Gauss-Newton step, in units of its own
    /// one-sigma size, finite and positive
    pub tolerance: f64,

    /// Starting Levenberg-Marquardt damping, finite, positive and below
    /// `max_damping`; default 1e-3
    pub initial_damping: f64,

    /// Damping above which the fit is stuck, finite and positive, and must
    /// exceed `initial_damping`; default 1e10
    pub max_damping: f64,

    /// Earth model; `None` uses WGS-72
    pub wgs: Option<Wgs>,
}

/// Result of a GP fit
///
/// The fitted element set ready to propagate, its residuals against every
/// input observation, and its covariance. Residuals and RMS values come from
/// the returned `sgp4`, so they describe exactly what is propagated.
///
/// # Examples
/// ```rust
/// use mako_sgp4::FitResult;
///
/// // Summarize a fit: position RMS in meters and the number kept
/// fn summarize(result: &FitResult) -> (Option<f64>, usize) {
///     let kept = result.residuals.len() - result.rejected.len();
///     (result.rms_position_km.map(|rms| rms * 1000.0), kept)
/// }
/// ```
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct FitResult {
    /// The fitted element set, initialized and ready to propagate or write out
    pub sgp4: Sgp4,

    /// Unweighted RMS of the 3D position residuals over kept observations
    /// \[km\]; `None` if no kept observation has a position, which no current
    /// [`FitMeasurement`] kind allows
    pub rms_position_km: Option<f64>,

    /// Unweighted RMS of the 3D velocity residuals over kept observations
    /// \[km/s\]; `None` if no kept observation has a velocity
    pub rms_velocity_km_per_s: Option<f64>,

    /// One residual per input observation, in input order, including
    /// rejected ones
    pub residuals: Vec<FitResidual>,

    /// Input indices of the rejected observations, ascending
    pub rejected: Vec<usize>,

    /// Covariance of the fitted unknowns, with the data's information scaled
    /// by `variance_factor` and the B* prior's left as given (unscaled for a
    /// single state). It assumes independent errors, so on real data it is
    /// optimistic (see the [module docs](crate::fit)). Order and units:
    /// n (Kozai) \[rad/min\], a_f, a_g, chi, psi \[\], lambda \[rad\], B* \[1/ER\]
    pub covariance: [[f64; 7]; 7],

    /// Retrograde factor, which defines a_f, a_g, chi, psi and lambda in the
    /// covariance: +1 if the starting orbit is at or below 90 deg
    /// inclination, else -1, kept for the whole fit
    pub retrograde_factor: f64,

    /// Variance factor of the fit; `None` with no degrees of freedom (a
    /// single state)
    pub variance_factor: Option<f64>,

    /// Jacobian builds, summed over all outlier passes
    pub iterations: usize,
}

/// Residual of one observation against the fitted element set
///
/// Observed minus computed, from the returned [`Sgp4`]. The RIC axes come
/// from the fitted state at the observation time: radial along r, cross-track
/// along r x v, and in-track completing the frame.
///
/// # Examples
/// ```rust
/// use mako_sgp4::FitResidual;
///
/// // Radial position error of one observation, in meters
/// fn radial_meters(residual: &FitResidual) -> Option<f64> {
///     residual.position_ric_km.map(|ric| ric[0] * 1000.0)
/// }
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct FitResidual {
    /// Position residual in TEME \[km\]; `None` for an observation without a
    /// position, which no current [`FitMeasurement`] kind is
    pub position_km: Option<[f64; 3]>,

    /// Velocity residual in TEME \[km/s\]; `None` for an observation without a
    /// velocity
    pub velocity_km_per_s: Option<[f64; 3]>,

    /// Position residual in radial, in-track, cross-track axes \[km\]; `None`
    /// when `position_km` is
    pub position_ric_km: Option<[f64; 3]>,

    /// TEME velocity residual rotated into the RIC axes \[km/s\]; not the rate
    /// of change of the RIC position error. `None` when `velocity_km_per_s` is
    pub velocity_ric_km_per_s: Option<[f64; 3]>,
}

/// A validated observation, ready for the noise model
///
/// Built by [`validate_observation`]: the time as given and as a split Julian
/// date, the measurement in TEME, and a factor of the measurement noise (all
/// zero without noise).
#[derive(Debug, Clone, Copy, PartialEq)]
struct CheckedObservation {
    /// Time as given, used as the epoch of a starting candidate built here
    pub datetime: DateTime,

    /// Time as (Julian day, day fraction) from [`crate::utc2jday`]
    pub time: (f64, f64),

    /// Measurement and the factor of its measurement noise
    pub measurement: CheckedMeasurement,
}

/// Equinoctial orbital elements
///
/// The six orbital unknowns of the fit (Eqs. 9.1.1-9.1.4 of the math spec).
/// With retrograde factor f_r (+1 for inclination up to 90 degrees, -1
/// above), they relate to the classical elements by
///
/// - a_f = e*cos(w + f_r*O), a_g = e*sin(w + f_r*O)
/// - chi = tan(i/2)^f_r * sin(O), psi = tan(i/2)^f_r * cos(O)
/// - lambda = M + w + f_r*O
///
/// where w is the argument of perigee and O the right ascension of the
/// ascending node. For mean elements `n` is the Kozai mean motion; for an
/// osculating state it is the two-body mean motion.
///
/// # References
/// - D. A. Danielson et al., *Semianalytic Satellite Theory*, NPS-MA-95-002, 1995, Section 2.1
/// - [Fundamentals of Astrodynamics and Applications by Vallado et al](https://celestrak.org/software/vallado-sw.php)
#[derive(Debug, Clone, Copy, PartialEq)]
struct EquinoctialElements {
    /// Mean motion \[rad/min\]
    pub n: f64,

    /// Eccentricity vector component along the equinoctial f axis \[\]
    pub a_f: f64,

    /// Eccentricity vector component along the equinoctial g axis \[\]
    pub a_g: f64,

    /// Node vector component, tan(i/2)^f_r * sin(O) \[\]
    pub chi: f64,

    /// Node vector component, tan(i/2)^f_r * cos(O) \[\]
    pub psi: f64,

    /// Mean longitude, M + w + f_r*O \[rad\]
    pub lambda: f64,
}

/// Classical orbital elements in the units of a GP element set
///
/// Angles are in degrees in [0, 360) and the mean motion in revolutions per
/// day, as [`crate::GenPerturbElementSet`] stores them.
#[derive(Debug, Clone, Copy, PartialEq)]
struct ClassicalElements {
    /// Mean motion \[revs/day\]
    pub mean_motion_rev_per_day: f64,

    /// Eccentricity \[\]
    pub eccentricity: f64,

    /// Inclination \[degrees\]
    pub inclination_deg: f64,

    /// Right ascension of the ascending node \[degrees\]
    pub right_ascension_of_ascending_node_deg: f64,

    /// Argument of perigee \[degrees\]
    pub argument_of_perigee_deg: f64,

    /// Mean anomaly \[degrees\]
    pub mean_anomaly_deg: f64,
}

/// Result of the fixed-point loop
///
/// Mean elements whose SGP4 state at their epoch reproduces a target state,
/// with the propagator built from them.
#[derive(Clone)]
struct FixedPoint {
    /// Mean equinoctial elements at the epoch, n the Kozai mean motion
    pub elements: EquinoctialElements,

    /// Retrograde factor of the elements, chosen from the target state
    pub retrograde_factor: f64,

    /// SGP4 initialized from the elements at the epoch
    pub sgp4: Sgp4,

    /// Mismatch q of the kept iterate; below 1 when the loop converged
    pub mismatch: f64,
}

/// One starting candidate built from the data
///
/// A full state, or a state from a triple of positions, carried to the fit
/// epoch by the fixed-point loop.
#[derive(Clone)]
struct Candidate {
    /// Elements and propagator at the fit epoch
    pub guess: FixedPoint,

    /// Input index of the source: the full state, or the triple's middle point
    pub source: usize,

    /// Input indices of every observation the candidate used
    // Read only by the tests
    #[cfg_attr(not(test), allow(dead_code))]
    pub used: Vec<usize>,

    /// Distance of the source from the fit epoch \[min\]
    pub source_offset: f64,
}

/// Starting point of the Levenberg-Marquardt fit
///
/// The starting elements, B*0, held branches, and noise model fixed for the
/// fit (Sections 9.3, 9.4, and 9.7 of the math spec), before [`pre_screen`].
#[derive(Clone)]
struct StartingGuess {
    /// Mean equinoctial elements at the fit epoch, n the Kozai mean motion
    pub elements: EquinoctialElements,

    /// B*0, the starting B* and the center of the B* prior \[1/ER\]
    pub bstar: f64,

    /// Retrograde factor, held for the fit
    pub retrograde_factor: f64,

    /// Branch choices of the starting elements at the fit epoch, held by the
    /// first Levenberg-Marquardt run
    pub branches: Branches,

    /// Reference mean motion n0 of the noise model \[rad/min\]
    // Read only by the tests
    #[cfg_attr(not(test), allow(dead_code))]
    pub n0: f64,

    /// Noise factor L_j of every observation, in input order, built from n0
    pub noise: Vec<NoiseFactor>,

    /// SGP4 initialized from the starting elements at the fit epoch
    pub sgp4: Sgp4,

    /// Input index of the winning candidate's source; `None` with an
    /// initial GP set
    // Read only by the tests
    #[cfg_attr(not(test), allow(dead_code))]
    pub source: Option<usize>,

    /// Normalized residual rho_j of every observation against the winning
    /// candidate, in input order; `None` with an initial GP set, which is
    /// not scored
    pub scores: Option<Vec<f64>>,
}

/// Fixed data of a Levenberg-Marquardt run
///
/// Everything the fit holds constant while the unknowns change: the
/// observations and their noise factors, the time of each observation from
/// the epoch, the retrograde factor, the branch choices the run holds, and the
/// B* prior. The unknowns are x = (n, a_f, a_g, chi, psi, lambda, B*),
/// Eq. (9.1.1) of the math spec, with n the Kozai mean motion in rad/min.
struct LmProblem<'a> {
    /// The checked observations, in input order
    pub observations: &'a [CheckedObservation],

    /// Noise factor L_j of each observation, in input order
    pub noise: &'a [NoiseFactor],

    /// Time of each observation from the fit epoch, tau_j \[min\]
    pub taus: Vec<f64>,

    /// The fit epoch, on the TLE grid
    pub epoch: DateTime,

    /// Retrograde factor of the elements, held for the fit
    pub retrograde_factor: f64,

    /// Branch choices the run holds: residuals are evaluated with them forced,
    /// and an accepted point must choose the same live branches itself
    pub branches: Branches,

    /// Center of the B* prior, B*0 \[1/ER\]
    pub bstar_center: f64,

    /// One-sigma width of the B* prior \[1/ER\]
    pub bstar_width: f64,

    /// The Earth model
    pub wgs: Wgs,
}

/// Linearized least-squares problem at one iterate
///
/// Eqs. (9.5.6) and (9.6.1)-(9.6.2) of the math spec: the column-scaled
/// Jacobian A~ = A*D^-1 reduced by QR to its 7 x 7 triangle R and factored as
/// damped step, the Gauss-Newton test step and the gradient come from these
/// factors, so a rejected step costs no new factorization.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Linearization {
    /// SVD of the triangular factor R of A~
    pub svd: Svd<7>,

    /// c = U^T*Q^T*b, the right-hand side in the singular basis
    pub c: [f64; 7],

    /// g~ = A~^T*b = V*S*c, the scaled gradient
    pub gradient: [f64; 7],

    /// Column norms D_kk of A, 1 for a zero column
    pub scale: [f64; 7],
}

/// Outcome of a Levenberg-Marquardt run
///
/// The last accepted iterate, the edges it is held against, and why the run
/// stopped. Accepted steps lower the cost; only the moves that put the point
/// back at an active edge's target, a hair off the edge, can raise it, by a
/// negligible amount.
#[derive(Debug, Clone, PartialEq)]
struct LmRun {
    /// Unknowns x = (n, a_f, a_g, chi, psi, lambda, B*) of the last accepted
    /// iterate, n in rad/min and B* in 1/ER
    pub x: [f64; 7],

    /// Cost J(x), Eq. (9.5.1) of the math spec; infinite if the starting point
    /// couldn't be evaluated
    pub cost: f64,

    /// Jacobian builds in this run
    pub iterations: usize,

    /// Why the run stopped
    pub status: LmStatus,

    /// Edges the last iterate is held against, at most [`MAX_ACTIVE_EDGES`]
    pub active: Vec<ActiveEdge>,

    /// The linearization at the last iterate, if the run built one there
    /// (it stopped by the step test, the damping limit or [`LmStatus::Across`])
    pub linearization: Option<Linearization>,

    /// For [`LmStatus::Across`], the cost the slide along the edges is
    /// predicted to reach: J minus the predicted reduction of the undamped
    /// step along them
    pub slide_floor: Option<f64>,
}

/// An edge a Levenberg-Marquardt run is held against
///
/// The run slides along the edge, on its own side, until the Gauss-Newton
/// step leaves it.
#[derive(Debug, Clone, Copy, PartialEq)]
struct ActiveEdge {
    /// The edge
    pub edge: Edge,

    /// The run's side: the sign of the edge function, +1.0 or -1.0
    pub side: f64,
}

/// An active edge linearized at one iterate
///
/// In the column-scaled unknowns y = D*x of the linearization.
#[derive(Debug, Clone, Copy, PartialEq)]
struct EdgeRow {
    /// Gradient of the edge function with respect to y
    pub gradient: [f64; 7],

    /// Edge function value at the iterate
    pub value: f64,

    /// Value the step holds the edge function at, a hair on the run's side
    pub target: f64,
}

/// The parts of a constrained step that don't depend on the damping
///
/// In the column-scaled unknowns, for the active edges at one iterate: the
/// gradients factored as G = Q*R, the minimum-norm move onto the targets, and
/// the SVD of S*V^T*P, P = I - Q*Q^T, with the right-hand sides it needs.
#[derive(Debug, Clone, PartialEq)]
struct EdgeSolve {
    /// Orthonormal basis of the active edge gradients, one vector per edge
    pub q: Vec<[f64; 7]>,

    /// Upper-triangular R of the gradients in that basis, r\[l\]\[j\] for
    /// gradient j
    pub r: [[f64; MAX_ACTIVE_EDGES]; MAX_ACTIVE_EDGES],

    /// Minimum-norm move delta_p onto the targets
    pub move_p: [f64; 7],

    /// SVD of S*V^T*P
    pub svd: Svd<7>,

    /// c - S*V^T*delta_p in the singular basis of `svd`
    pub cb: [f64; 7],

    /// c in the singular basis of `svd`, for the step test along the edges
    pub tangent: [f64; 7],
}

/// Edges near the result of a run, and the linearization data to cross them
#[derive(Debug, Clone, PartialEq)]
struct EdgeScan {
    /// Live edges the run is held against or within [`EDGE_TRIGGER`] sigmas
    /// of, nearest first
    pub edges: Vec<Edge>,

    /// Finite-difference steps at the result
    pub steps: [f64; 7],

    /// Column scales of the linearization at the result
    pub scale: [f64; 7],

    /// Rows of b, the prior row included
    pub rows: usize,
}

/// Result of fitting both sides of the edges near a fit
///
/// The run with the lowest cost, the branch choices it held, and the
/// Jacobian builds of every run.
#[derive(Debug, Clone, PartialEq)]
struct SideFit {
    /// The chosen run
    pub run: LmRun,

    /// Branch choices the chosen run held
    pub branches: Branches,

    /// Jacobian builds summed over the first run and every run across an edge
    pub iterations: usize,
}

/// Result of the outlier passes
///
/// The chosen fit, the observations it leaves out, and the Jacobian builds
/// of every fit, the first included.
#[derive(Debug, Clone, PartialEq)]
struct OutlierFit {
    /// The chosen fit
    pub fit: SideFit,

    /// Input indices of the rejected observations, ascending
    pub rejected: Vec<usize>,

    /// Jacobian builds summed over the first fit and every refit
    pub iterations: usize,
}

// -----
// Enums
// -----

/// What an observation measured
///
/// A full state or a position only, each in a stated frame and with optional
/// measurement noise. The noise is added to the fit's internal model-error
/// term, so `None` (or a sigma of 0) still gives the observation a
/// well-defined weight. More kinds, such as angles or range, can be added as
/// new variants. The variants are built directly, as struct literals.
///
/// # Examples
/// ```rust
/// use mako_sgp4::{CoordinateFrame, FitMeasurement, FitPositionNoise, FitStateNoise};
///
/// // A GPS state with 10 m and 1 cm/s measurement noise
/// let state = FitMeasurement::State {
///     frame: CoordinateFrame::TEME,
///     position_km: [6778.0, 0.0, 0.0],
///     velocity_km_per_s: [0.0, 4.8, 5.9],
///     noise: Some(FitStateNoise::Sigmas {
///         position_km: 0.010,
///         velocity_km_per_s: 1e-5,
///     }),
/// };
///
/// // A radar position with 100 m isotropic measurement noise
/// let position = FitMeasurement::Position {
///     frame: CoordinateFrame::TEME,
///     position_km: [6778.0, 0.0, 0.0],
///     noise: Some(FitPositionNoise::Sigma(0.1)),
/// };
///
/// assert_ne!(state, position);
/// ```
// A covariance variant is about 0.3 kB against 16 bytes for the sigma forms;
// boxing it would cost an allocation per observation for no real saving
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum FitMeasurement {
    /// Position and velocity
    State {
        /// Frame of the position and velocity; TEME is the only frame today
        frame: CoordinateFrame,

        /// Position \[km\]
        position_km: [f64; 3],

        /// Velocity \[km/s\]
        velocity_km_per_s: [f64; 3],

        /// Measurement noise; `None` uses the model-error term only
        noise: Option<FitStateNoise>,
    },

    /// Position only, as from a sensor such as radar
    Position {
        /// Frame of the position; TEME is the only frame today
        frame: CoordinateFrame,

        /// Position \[km\]
        position_km: [f64; 3],

        /// Measurement noise; `None` uses the model-error term only
        noise: Option<FitPositionNoise>,
    },
}

/// Measurement noise of a full state
///
/// Added to the fit's model-error term, never replacing it, so a sigma of 0
/// or a singular covariance is accepted. A covariance need only be symmetric
/// to roundoff, so one rotated from RIC sigmas into TEME passes.
///
/// # Examples
/// ```rust
/// use mako_sgp4::FitStateNoise;
///
/// // 10 m position noise, 1 cm/s velocity noise, no correlation
/// let noise = FitStateNoise::Sigmas {
///     position_km: 0.010,
///     velocity_km_per_s: 1e-5,
/// };
///
/// assert!(matches!(noise, FitStateNoise::Sigmas { .. }));
/// ```
// A covariance variant is about 0.3 kB against 16 bytes for the sigma forms;
// boxing it would cost an allocation per observation for no real saving
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum FitStateNoise {
    /// Isotropic one-sigma noise, each finite and at least 0
    Sigmas {
        /// Position sigma \[km\]
        position_km: f64,

        /// Velocity sigma \[km/s\]
        velocity_km_per_s: f64,
    },

    /// Full covariance of position then velocity, including position-velocity
    /// correlation \[km^2, km^2/s, km^2/s^2\]; symmetric and positive semidefinite
    Covariance([[f64; 6]; 6]),
}

/// Measurement noise of a position
///
/// Added to the fit's model-error term, never replacing it, so a sigma of 0
/// or a singular covariance is accepted.
///
/// # Examples
/// ```rust
/// use mako_sgp4::FitPositionNoise;
///
/// // 10 m range noise along x, 5 km cross-range noise along y and z
/// let noise = FitPositionNoise::Covariance([
///     [1e-4, 0.0, 0.0],
///     [0.0, 25.0, 0.0],
///     [0.0, 0.0, 25.0],
/// ]);
///
/// assert!(matches!(noise, FitPositionNoise::Covariance(_)));
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum FitPositionNoise {
    /// Isotropic one-sigma noise \[km\], finite and at least 0
    Sigma(f64),

    /// Full covariance \[km^2\]; symmetric and positive semidefinite
    Covariance([[f64; 3]; 3]),
}

/// GP fit errors
///
/// Input errors are found before any propagation, in the order options,
/// observations, then the set as a whole.
///
/// # Examples
/// ```rust
/// use mako_sgp4::FitError;
///
/// // Name the failed option in a message
/// let err = FitError::InvalidOptions {
///     field: "bstar_prior_width",
/// };
///
/// assert!(err.to_string().contains("bstar_prior_width"));
/// ```
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum FitError {
    /// The observation at this index has a non-finite value, a time that is
    /// not a valid date, a negative or non-finite noise sigma, or a noise
    /// covariance that is not finite, not symmetric, or not positive
    /// semidefinite
    InvalidObservation {
        /// Index of the first invalid observation
        index: usize,
    },

    /// An option is out of range, or the epoch is not a valid date
    InvalidOptions {
        /// Name of the first invalid option, such as "epoch"
        field: &'static str,
    },

    /// No full state and fewer than 3 distinct position times. Outlier
    /// rejection never causes it
    TooFewObservations,

    /// No starting guess could be built: without an initial GP set, no
    /// candidate could be built from the data or SGP4 failed on every one;
    /// with one, the fixed-point loop at the epoch couldn't evaluate any
    /// iterate
    StartingGuessFailed,

    /// SGP4 rejected the initial GP set or the epoch
    Sgp4(Sgp4Error),

    /// The observations don't determine every unknown, so no covariance and
    /// no solution can be given
    Underdetermined,

    /// The fit hit the iteration cap or the damping ceiling, or SGP4 couldn't
    /// evaluate a Jacobian column on either side. Holds the best solution,
    /// with its covariance
    NotConverged(Box<FitResult>),
}

/// A validated measurement and the factor of its measurement noise
///
/// In TEME. The noise is kept as the factor F from [`checked_noise_factor`],
/// with F*F^T the measurement-noise covariance up to its roundoff; F is all
/// zero without measurement noise.
// A state is about 0.3 kB against 0.1 kB for a position; boxing it would
// cost an allocation per observation for no real saving
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone, Copy, PartialEq)]
enum CheckedMeasurement {
    /// Full state
    State {
        /// Position \[km\]
        position_km: [f64; 3],

        /// Velocity \[km/s\]
        velocity_km_per_s: [f64; 3],

        /// Factor of the measurement noise of position then velocity
        /// \[km, km/s\]
        sensor_factor: [[f64; 6]; 6],
    },

    /// Position only
    Position {
        /// Position \[km\]
        position_km: [f64; 3],

        /// Factor of the measurement noise \[km\]
        sensor_factor: [[f64; 3]; 3],
    },
}

/// Noise factor of one observation
///
/// Eqs. (9.3.1)-(9.3.3) of the math spec: the lower-triangular L_j, with a
/// positive diagonal, of the total noise covariance R_j = L_j*L_j^T. The variant
/// matches the observation's measurement: position then velocity for a full
/// state, position alone for a position.
// A state factor is 288 bytes against 72 for a position; boxing it would
// cost an allocation per observation for no real saving
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone, Copy, PartialEq)]
enum NoiseFactor {
    /// Full state, 6 x 6 \[km, km/s\]
    State([[f64; 6]; 6]),

    /// Position, 3 x 3 \[km\]
    Position([[f64; 3]; 3]),
}

/// Why a Levenberg-Marquardt run stopped
///
/// Only `Converged` is a solution; every other status keeps the last accepted
/// iterate as the best so far.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum LmStatus {
    /// The Gauss-Newton step passed the step test (Eq. 9.6.7 of the math spec)
    Converged,

    /// `max_iterations` Jacobian builds without passing the step test
    IterationLimit,

    /// The damping rose above `max_damping` without an accepted step
    DampingLimit,

    /// A Jacobian column couldn't be evaluated on either side
    JacobianFailed,

    /// SGP4 couldn't evaluate the starting point at every kept observation
    StartFailed,

    /// Stopped on its active edges, which hold back a Gauss-Newton step that
    /// is predicted to lower the cost by more than the tie margin of
    /// [`replaces_best`]: the optimum is across them. Only a run that may
    /// stop early ([`fit_sides`]' first run) stops this way
    Across,
}

/// Direction of a finite difference
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Difference {
    /// Central, from the points at -h and +h
    Central,

    /// 3-point one-sided, from the points at +h and +2h
    Forward,

    /// 3-point one-sided, from the points at -h and -2h
    Backward,
}

/// An edge of an SGP4 branch chosen from the elements
///
/// Each edge has a smooth edge function of the elements whose sign gives the
/// side, from the same Brouwer quantities SGP4 tests ([`edge_value`]). An
/// edge is live where crossing it changes the model ([`edge_live`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Edge {
    /// Deep space: period minus 225 minutes
    DeepSpace,

    /// Lower end of the whole day resonance window in Brouwer n
    WholeDayLow,

    /// Upper end of the whole day resonance window in Brouwer n
    WholeDayHigh,

    /// Lower end of the half day resonance window in Brouwer n
    HalfDayLow,

    /// Upper end of the half day resonance window in Brouwer n
    HalfDayHigh,

    /// Half day resonance eccentricity, e = 0.5
    HalfDayEccentricity,

    /// Simplified drag, perigee height 220 km
    SimplifiedDrag,

    /// C3 drag term, e = 1e-4
    C3,

    /// Lunisolar RAAN rate at an inclination of 3 deg
    RaanRateLow,

    /// Lunisolar RAAN rate at an inclination of 177 deg
    RaanRateHigh,

    /// Half day resonance coefficient band; the index into
    /// [`HALF_DAY_BAND_E`]
    HalfDayBand(usize),
}

/// Outcome of evaluating a trial point of a Levenberg-Marquardt run
// The propagator is boxed: it is far larger than the other variants
enum Trial {
    /// The point, moved onto its active edges' targets, and its residuals
    Evaluated([f64; 7], Vec<f64>),

    /// The point's elements choose other live branches: their propagator,
    /// and the point
    Crossed(Box<Sgp4>, [f64; 7]),

    /// SGP4 can't evaluate the point, or it can't be put on its targets
    Failed,
}

/// Outcome of a step cut at a newly blocking edge
enum Blocked {
    /// The cut point on the targets, its residuals and its predicted reduction
    Moved([f64; 7], Vec<f64>, f64),

    /// The current point is already at the edge: no room to move toward it
    AtEdge,

    /// The cut point can't be placed or evaluated
    Failed,
}

// ------
// Traits
// ------

/// Default fit options
///
/// No epoch override, initial GP set or metadata; a B* prior of width 1e-2
/// centered on the initial GP set's B* or 0; outlier rejection at 10 times the
/// median normalized residual, rejecting at most a quarter of the
/// observations; Levenberg-Marquardt damping from 1e-3 up to 1e10; WGS-72.
impl Default for FitOptions {
    fn default() -> Self {
        FitOptions {
            epoch: None,
            initial_guess: None,
            metadata: GpMetadata::default(),
            bstar_prior_center: None,
            bstar_prior_width: 1e-2,
            outlier_cutoff: Some(10.0),
            max_rejected_fraction: 0.25,
            max_iterations: DEFAULT_MAX_ITERATIONS,
            tolerance: DEFAULT_TOLERANCE,
            initial_damping: 1e-3,
            max_damping: 1e10,
            wgs: None,
        }
    }
}

/// Human-readable [`FitError`] messages
///
/// Messages start lowercase and have no trailing period, so they compose
/// into longer messages.
impl fmt::Display for FitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            FitError::InvalidObservation { index } => write!(
                f,
                "observation {index} has a non-finite value, an invalid time, or invalid measurement noise"
            ),
            FitError::InvalidOptions { field } => {
                write!(
                    f,
                    "fit option `{field}` is out of range or not a valid date"
                )
            }
            FitError::TooFewObservations => {
                f.write_str("too few observations: need a full state or 3 distinct position times")
            }
            FitError::StartingGuessFailed => f.write_str("no starting guess could be built"),
            FitError::Sgp4(_) => f.write_str("SGP4 rejected the initial GP set or the epoch"),
            FitError::Underdetermined => {
                f.write_str("the observations don't determine every element")
            }
            FitError::NotConverged(_) => f.write_str("the fit did not converge"),
        }
    }
}

/// [`FitError`] is a standard error, usable with `?` into `Box<dyn Error>`
impl core::error::Error for FitError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            FitError::Sgp4(err) => Some(err),
            _ => None,
        }
    }
}

// ---------
// Constants
// ---------

/// Minutes in a day
///
/// Converts day counts to the minutes SGP4 propagates in.
const MINUTES_PER_DAY: f64 = 1440.0;

/// Default Jacobian builds per Levenberg-Marquardt run
///
/// About twice the most the LM convergence tests need: noise-free fits started
/// from the data take up to 11 builds (position-only, deep space), noisy fits
/// at most 6.
const DEFAULT_MAX_ITERATIONS: usize = 25;

/// Default convergence threshold, in units of the step's own one sigma
///
/// A step a thousandth of its own sigma changes nothing a user can see; noisy
/// fits in the LM convergence tests reach it in at most 6 Jacobian builds.
const DEFAULT_TOLERANCE: f64 = 1e-3;

/// Smallest allowed outlier cutoff, as a multiple of the median normalized residual
///
/// Below about 3 the test starts rejecting good observations.
const MIN_OUTLIER_CUTOFF: f64 = 3.0;

/// Cutoff of the gross-outlier pre-screen, c_gross
///
/// Section 9.9 of the math spec: an observation whose normalized residual
/// against the starting candidate is above this multiple of max(median, 1)
/// is left out of the first Levenberg-Marquardt run.
const GROSS_OUTLIER_FACTOR: f64 = 100.0;

/// Most outlier passes of a fit
///
/// Section 9.9 of the math spec: a rejected set still changing after this
/// many refits is oscillating.
const MAX_OUTLIER_PASSES: usize = 10;

/// Position residual at or below which an observation is never rejected \[km\]
///
/// 1 mm, so roundoff in a noise-free fit is never flagged.
const OUTLIER_POSITION_FLOOR: f64 = 1e-6;

/// Velocity residual at or below which a state is never rejected \[km/s\]
///
/// 1 um/s. A state whose velocity is above it can be rejected with a good
/// position.
const OUTLIER_VELOCITY_FLOOR: f64 = 1e-9;

/// Relative tolerance on the asymmetry of a noise covariance
///
/// Entry (i, j) may differ from (j, i) by this times d_i*d_j, where d_i is
/// the square root of the mean variance of the 3-vector holding component i.
/// Measuring against each 3-vector's own scale keeps the test fair across
/// the position and velocity blocks of a state covariance, and passes a
/// covariance rotated from RIC sigmas into TEME, whose roundoff is about
/// 1e-16 of the largest variance in its block.
const SYMMETRY_TOLERANCE: f64 = 1e-12;

/// Tolerance of the positive-semidefinite test of a noise covariance
///
/// The covariance, scaled as for [`SYMMETRY_TOLERANCE`], must be reproduced
/// to this in every entry by the factor built from its non-negative
/// eigenvalues, so a singular covariance and one with a roundoff-sized
/// negative eigenvalue pass. Roundoff in a rotated covariance is about 1e-16
/// of its block's variance.
const PSD_TOLERANCE: f64 = 1e-12;

/// SGP4 model error \[km\]
///
/// The one-sigma position error every observation carries from SGP4 itself,
/// added to its measurement noise. An internal constant with no user option;
/// the velocity term is n0 times this.
const MODEL_ERROR_SIGMA: f64 = 1.0;

/// Seconds in a minute
///
/// Converts a mean motion in rad/min to the rad/s that scales a velocity
/// sigma in km/s.
const SECONDS_PER_MINUTE: f64 = 60.0;

/// Position tolerance of the fixed-point loop \[km\]
///
/// The loop has converged when the SGP4 state at the epoch matches the target
/// to within this in position and [`FIXED_POINT_TOL_VELOCITY`] in velocity.
/// 10 micrometers, about a thousand times the roundoff of a GEO position, so
/// the loop's own error is negligible against everything the fit later
/// resolves.
const FIXED_POINT_TOL_POSITION: f64 = 1e-8;

/// Velocity tolerance of the fixed-point loop \[km/s\]
///
/// 10 nm/s, about the position tolerance times a LEO mean motion.
const FIXED_POINT_TOL_VELOCITY: f64 = 1e-11;

/// Trial steps allowed in one fixed-point loop
///
/// Every trial counts, including rejected ones, so damping can't loop
/// forever. Where SGP4's periodic offset barely depends on the elements the
/// loop gains about three digits per step and needs well under 10.
const FIXED_POINT_MAX_TRIALS: usize = 50;

/// Smallest step scale before the fixed-point loop resets its Jacobian
///
/// Six halvings without progress mean the Broyden estimate points the wrong
/// way, as after a secant taken across an SGP4 branch switch; the loop then
/// restarts from the identity with a full step.
const FIXED_POINT_MIN_STEP_SCALE: f64 = 1.0 / 64.0;

/// Smallest ratio of singular values of the fixed-point Jacobian estimate
///
/// Below this the Broyden step is not trusted and the identity step is used.
const FIXED_POINT_MIN_CONDITION: f64 = 1e-10;

/// Most starting candidates built from the data
const MAX_CANDIDATES: usize = 3;

/// Separation below which a triple uses Herrick-Gibbs instead of Gibbs \[rad\]
///
/// 3 degrees. Gibbs loses accuracy as the three positions become collinear,
/// and Herrick-Gibbs, a Taylor series in time, as the arc grows.
const TRIPLE_SWITCH_ANGLE: f64 = 3.0 * PI / 180.0;

/// Largest total arc of a triple, theta_12 + theta_23 \[rad\]
///
/// 90 degrees, so each leg is below 45 degrees.
const TRIPLE_SPAN_CAP: f64 = PI / 2.0;

/// Coplanarity tolerance of a triple \[rad\]
///
/// 1 degree: the middle position must lie within this of the plane of the
/// outer two.
const TRIPLE_COPLANAR_TOLERANCE: f64 = PI / 180.0;

/// Timing factor of a triple's legs
///
/// Each leg's time must be within this factor of theta/sqrt(mu/r^3), its
/// circular-orbit estimate. The angular rate at apogee is 1/sqrt(1 - e) times
/// slower than that estimate, so a factor of 3 covers e up to about 0.89. On
/// a near-circular orbit a leg that wraps one orbit takes at least 5 times
/// its estimate, because each leg is below 45 degrees, but near the apogee of
/// a high-eccentricity orbit a wrapped leg can pass (2.7 times at e = 0.74).
/// This check only screens legs cheaply; [`kepler_times_ok`] rejects wraps.
const TRIPLE_TIMING_FACTOR: f64 = 3.0;

/// Largest ratio of the legs of a balanced triple
///
/// In the first, strict pass over the middle points, the widest usable leg
/// on one side must be within this factor of the widest on the other, so a
/// middle point too near an end of the data is skipped, and the chosen legs
/// must be within this factor of each other. The second pass, run only if
/// the first leaves too few candidates, drops both limits.
const TRIPLE_LEG_BALANCE: f64 = 2.0;

/// Leg pairs tried per middle point
///
/// If a pair fails a check in [`triple_velocity`], the next-best pair with
/// different outer points is tried, so one glitched outer point can't spoil
/// every middle point near it.
const TRIPLE_PAIRS_PER_MIDDLE: usize = 3;

/// Relative tolerance of a triple's Kepler time of flight
///
/// Each leg's time along the orbit reconstructed from the triple must be
/// within this fraction of the measured time. Noise-free SGP4 positions miss
/// by about 0.1% (J2), and a leg that wraps an orbit by a large fraction of
/// its measured time (18% for the closest wrap on an e = 0.74 orbit).
const TRIPLE_TIME_OF_FLIGHT_TOLERANCE: f64 = 0.1;

/// Bound on observed radii, as a multiple of their median, for the triple window
///
/// A gross radius error, such as a position in meters, would otherwise widen
/// the time window of every middle point. 20 times the median covers the
/// apogee of any orbit up to e = 0.9.
const TRIPLE_RADIUS_BOUND: f64 = 20.0;

/// Number of unknowns, p
///
/// The six equinoctial elements and B*.
const UNKNOWNS: usize = 7;

/// Index of B* in the unknowns
const BSTAR_INDEX: usize = 6;

/// Relative finite-difference step c for n, a_f, a_g and lambda
///
/// About the cube root of machine epsilon, which balances the O(h^2)
/// truncation error of a central difference against its roundoff. In the
/// step-halving test every such column agrees to 1e-6 or better, the worst
/// being a_f and a_g over 14 days of near-circular LEO.
const DIFFERENCE_STEP: f64 = 6e-6;

/// Relative finite-difference step for the node vector chi, psi
///
/// The step is this times the length of the node vector, tan(i/2)^f_r. In
/// deep space, SGP4's lunisolar periodics shift the node vector by an amount
/// that doesn't shrink with it, in axes turned by the node, so the curvature
/// grows like 1/|(chi, psi)|^2: a fixed step of 6e-6 gave relative errors of
/// 1e-4 to 1e-2 at near-equatorial GEO. Scaled to the node vector, the step
/// keeps the truncation error near this squared, and 1e-4 balances it
/// against roundoff, so the columns agree to about 1e-6 at i = 0.004 degrees.
const DIFFERENCE_STEP_NODE: f64 = 1e-4;

/// Smallest node-vector length used to scale the chi, psi steps
///
/// About i = 0.001 degrees. At i = 0 the deep-space periodics leave the node
/// undefined, and the step must not vanish with the node vector.
const NODE_STEP_FLOOR: f64 = 1e-5;

/// Relative finite-difference step c_B for B*
///
/// Position depends on B* through a low-order polynomial in time, so a large
/// step costs little accuracy and keeps the column clear of roundoff. In the
/// step-halving test the B* column agrees to 2e-7 or better in LEO and HEO;
/// in GEO and 12-hour orbits it is far below the prior row and at roundoff,
/// which leaves the B* covariance unchanged.
const DIFFERENCE_STEP_BSTAR: f64 = 1e-3;

/// B* scale of the B* finite-difference step, B*_ref \[1/ER\]
///
/// The B* step is c_B * max(|B*|, B*_ref), so it stays clear of roundoff at
/// B* = 0. A fixed scale, not the prior width: a step tied to the width would
/// be 1000 at a width of 1e6, which SGP4 can't propagate.
const BSTAR_STEP_SCALE: f64 = 1e-3;

/// Smallest ratio of singular values of the scaled Jacobian, kappa_tol
///
/// About 100 times the Jacobian's finite-difference error, so a direction
/// that differs from the others only by that error is never treated as
/// determined. Below it the step test is skipped. Degenerate synthetic cases
/// fall below it; real fits sit far above it, at 0.05 to 0.24 over 1 to 3
/// days and 0.03 for a 10-minute pass of positions.
const RANK_TOLERANCE: f64 = 1e-4;

/// Variance floor of the fit, s^2_floor
///
/// The squared whitened residual per row that roundoff can leave, about
/// (1 micrometer / sigma_model)^2. The step test's floor is this times the
/// number of rows ([`step_threshold`]): noise-free fits drive the cost to
/// SGP4's roundoff, which is smooth in time, so the step it leaves grows with
/// the rows, about 0.7 times the cost (5e-18 for 2 days of ISS states every
/// 10 minutes, 6e-17 for 5 days, about 1.5e-20 per row). It also floors the
/// variance factor that scales the covariance, and is the tie margin of a
/// single state.
const CONVERGENCE_FLOOR: f64 = 1e-18;

/// Roundoff of one whitened residual, s_eval
///
/// About 10 nm / sigma_model: double precision's relative roundoff, 2.2e-16,
/// times positions up to about 45,000 km, with margin. By Cauchy-Schwarz it
/// bounds the roundoff in the cost J at 2 * s_eval * sqrt(rows * J), which
/// is a term of the step test ([`step_threshold`]): the Gauss-Newton step
/// predicts a reduction of sum c_i^2, and one below that roundoff can't be
/// told from it, so no step is accepted. Fits that stall this way have
/// residuals of a meter or less, and sum c_i^2 within 3e-12 * sqrt(rows * J).
const RESIDUAL_ROUNDOFF: f64 = 1e-11;

/// Every edge of the branches SGP4 chooses from the elements
const EDGES: [Edge; 13] = [
    Edge::DeepSpace,
    Edge::WholeDayLow,
    Edge::WholeDayHigh,
    Edge::HalfDayLow,
    Edge::HalfDayHigh,
    Edge::HalfDayEccentricity,
    Edge::SimplifiedDrag,
    Edge::C3,
    Edge::RaanRateLow,
    Edge::RaanRateHigh,
    Edge::HalfDayBand(0),
    Edge::HalfDayBand(1),
    Edge::HalfDayBand(2),
];

/// Most edges a Levenberg-Marquardt run is held against at once
const MAX_ACTIVE_EDGES: usize = 3;

/// Offset of a held point from an active edge, in column-scaled units
///
/// The run holds the edge function at this distance along its gradient on
/// its own side, so the point's own branches stay those the run holds. With
/// the branches forced, finite differences may cross the edge, so the offset
/// can be far below a step: it changes the cost by a negligible amount.
const EDGE_OFFSET: f64 = 1e-6;

/// Newton moves that put a point back at its active edges' targets
const EDGE_PULL_MOVES: usize = 8;

/// Largest offset from an edge, in targets, at which a point is on it
///
/// A point held against an edge stays between a quarter of the target and
/// this, on the run's side. Farther out it is in the interior: it is moved
/// back to the target, the step test along the edge doesn't apply, and a
/// step that crosses the edge doesn't block at once.
const EDGE_HOLD_LIMIT: f64 = 1.5;

/// Fraction of a step below which an edge it crosses blocks it at once
///
/// A step that crosses an edge this early has no room to move toward it, so
/// the run slides along the edge instead of taking the cut step. Without it,
/// an edge released because the optimum lies a hair inside the run's side
/// is re-blocked at once by the next free step, and the run alternates
/// between the two with almost no progress.
const EDGE_BLOCK_FRACTION: f64 = 0.01;

/// Distance from an edge, in sigmas, within which the other side is also fit
///
/// Measured: where the other side won, a result in the interior was at most
/// 2.2 sigma from the edge.
const EDGE_TRIGGER: f64 = 3.0;

/// Smallest singular value of a constrained step, relative to the largest
///
/// Directions below it are the ones the active edges remove.
const EDGE_SINGULAR_FLOOR: f64 = 1e-12;

/// Radius of the eccentricity floor disk, in e
///
/// SGP4 replaces an eccentricity below 1e-6 by 1e-6 at each propagation
/// time, after the secular and lunisolar terms have moved it, so near e = 0
/// the cost has creases that a linearization with the 6e-6 finite-difference
/// step can't follow, and a run can stall at its optimum. A run that stalls
/// with |(a_f, a_g)| at or below this radius is certified at the floor
/// ([`floor_certificate`]). Measured on near-circular LEO and GEO truths
/// from e = 0 to 1e-5 with noise from 0 to 1 km, every stalled run was
/// within 2.0e-6.
const FLOOR_DISK: f64 = 3e-6;

/// Eccentricities of the probes outside the floor disk
///
/// One ring just outside the disk and one past the finite-difference step,
/// so a better point outside the disk is seen from either.
const FLOOR_PROBE_RADII: [f64; 2] = [4e-6, 1e-5];

/// Directions of the probes on each ring, and of the search inside the disk
///
/// Evenly spaced in the angle of (a_f, a_g). Inside the disk they start at
/// the current eccentricity vector's own direction, so one points straight
/// inward: the cost there is a narrow valley along that direction, because
/// turning the vector moves the floored perigee.
const FLOOR_PROBE_DIRECTIONS: usize = 8;

/// Most rounds of the floor certificate
///
/// Each round whose probes find a better point outside the disk continues
/// the fit from it.
const FLOOR_ROUNDS: usize = 4;

/// Smallest step of the search inside the floor disk, in e
///
/// The search halves its step from half the disk radius down to this.
const FLOOR_SEARCH_STEP: f64 = 1e-8;

/// Most moves of one search inside the floor disk
///
/// Each move refits at every probe direction, so the cap bounds the cost of
/// a long valley; a search that reaches it fails the certificate. The floor
/// certificate tests move at most 5 times.
const FLOOR_SEARCH_MOVES: usize = 32;

// ---------
// Functions
// ---------

/// Build an observation from a time and a measurement
///
/// # Arguments
/// * `datetime` - The observation time
/// * `measurement` - What was measured at that time
///
/// # Returns
/// * `obs` - The observation
///
/// # Examples
/// ```rust
/// use mako_sgp4::{CoordinateFrame, DateTime, FitMeasurement, FitPositionNoise, Timezone, new_fit_observation};
///
/// // A radar position with 100 m noise at 2024-03-01 12:00:00 UTC
/// let datetime = DateTime {
///     year: 2024,
///     month: 3,
///     day: 1,
///     hour: 12,
///     minute: 0,
///     second: 0.0,
///     timezone: Timezone::UTC,
/// };
/// let position = FitMeasurement::Position {
///     frame: CoordinateFrame::TEME,
///     position_km: [6778.0, 0.0, 0.0],
///     noise: Some(FitPositionNoise::Sigma(0.1)),
/// };
/// let obs = new_fit_observation(datetime, position);
///
/// assert_eq!(obs.measurement, position);
/// ```
pub fn new_fit_observation(datetime: DateTime, measurement: FitMeasurement) -> FitObservation {
    FitObservation {
        datetime,
        measurement,
    }
}

/// Fit a general perturbations element set to timestamped observations
///
/// Finds the GP element set whose SGP4 propagation best matches the
/// observations in weighted least squares. Any mix of the [`FitMeasurement`]
/// kinds is accepted, each weighted by SGP4's model error plus its own
/// measurement noise. The fit runs in equinoctial elements plus B*, starts from
/// `opts.initial_guess` or from the data, holds the SGP4 branches its start
/// chooses, and also fits the other side of any branch edge its result is
/// against or near, keeping the better side. Unless `opts.outlier_cutoff` is
/// `None`, observations far beyond the starting orbit are set aside before
/// the first fit, and after it converges, observations whose normalized
/// residual is above the cutoff times the median (or 1, if larger) are
/// rejected and the rest refit, until the rejected set settles; at most
/// `opts.max_rejected_fraction` of the observations are rejected, and the
/// rest must still hold a full state or 3 distinct position times. Rejected
/// observations keep their residuals but leave the cost, the RMS values and
/// the degrees of freedom. The epoch is `opts.epoch` or the latest
/// observation time, rounded to the TLE epoch resolution (1e-8 day), so the
/// result can be written as a TLE or OMM without moving the orbit.
///
/// Residuals and RMS values come from the returned `sgp4`, so they describe
/// exactly what is propagated. The covariance is the formal least-squares
/// covariance: it assumes independent errors, so it is optimistic for dense
/// data, because SGP4's model error is correlated in time. The residual RMS
/// and the prediction error against held-out data are better measures of a
/// GP set's accuracy. The [module docs](crate::fit) give measured arc lengths,
/// covariance optimism, and advice on single states, sparse data, maneuvers,
/// leap seconds and near-circular orbits.
///
/// # Arguments
/// * `observations` - The observations, in any order, repeated times allowed
/// * `opts` - The fit options
///
/// # Returns
/// * `result` - The fitted element set, its residuals and its covariance
///
/// # Errors
/// * [`FitError::InvalidOptions`] - If an option is out of range
/// * [`FitError::InvalidObservation`] - If an observation is invalid
/// * [`FitError::TooFewObservations`] - If there is no full state and fewer
///   than 3 distinct position times
/// * [`FitError::Sgp4`] - If SGP4 rejects the initial GP set, can't propagate
///   it to the epoch, rejects the fitted elements, or can't propagate them to
///   an observation time, rejected observations included, since every
///   observation gets a residual
/// * [`FitError::StartingGuessFailed`] - If no starting guess can be built,
///   or SGP4 can't evaluate the starting guess at every observation the
///   first fit keeps
/// * [`FitError::Underdetermined`] - If the observations don't determine
///   every unknown at the solution
/// * [`FitError::NotConverged`] - If the fit stopped at the iteration cap or
///   the damping ceiling, or SGP4 couldn't evaluate a Jacobian column; holds
///   the best solution, filled in as a normal result
///
/// # Examples
/// ```rust
/// use mako_sgp4::{
///     CoordinateFrame, FitMeasurement, FitOptions, FitPositionNoise, fit_gp, from_tle_lines,
///     new_fit_observation, sgp4_prop_datetime,
/// };
///
/// // Observe the ISS from its TLE: full states every 30 minutes for 6 hours,
/// // and positions with 100 m measurement noise in between
/// let line1 = "1 25544U 98067A   21035.14486477  .00001026  00000-0  26816-4 0  9998";
/// let line2 = "2 25544  51.6455 280.7636 0002243 335.6496 186.1723 15.48938788267977";
/// let truth = from_tle_lines(line1, line2, None).unwrap();
/// let mut observations = Vec::new();
/// for k in 0..24 {
///     let mut datetime = truth.gp.epoch_datetime;
///     datetime.minute += 15 * k;
///     datetime.hour += datetime.minute / 60;
///     datetime.minute %= 60;
///     let state = sgp4_prop_datetime(&truth, &datetime).unwrap();
///     let measurement = if k % 2 == 0 {
///         FitMeasurement::State {
///             frame: CoordinateFrame::TEME,
///             position_km: state.position_km,
///             velocity_km_per_s: state.velocity_km_per_s,
///             noise: None,
///         }
///     } else {
///         FitMeasurement::Position {
///             frame: CoordinateFrame::TEME,
///             position_km: state.position_km,
///             noise: Some(FitPositionNoise::Sigma(0.1)),
///         }
///     };
///     observations.push(new_fit_observation(datetime, measurement));
/// }
///
/// // Fit with the TLE's B* as the prior center, and name the result
/// let mut opts = FitOptions::default();
/// opts.bstar_prior_center = Some(truth.gp.bstar);
/// opts.metadata.catalog_number = Some(25544);
/// let result = fit_gp(&observations, &opts).unwrap();
///
/// // The fit reproduces the TLE's orbit to well under a meter
/// assert!(result.rms_position_km.unwrap() < 1e-3);
/// assert!(result.rms_velocity_km_per_s.unwrap() < 1e-6);
/// assert_eq!(result.sgp4.gp.satellite_catalog_number, 25544);
/// assert_eq!(result.residuals.len(), observations.len());
/// assert!(result.residuals[1].velocity_km_per_s.is_none());
/// assert!(result.residuals[0].position_ric_km.unwrap()[0].abs() < 1e-3);
/// assert!(result.residuals[0].velocity_ric_km_per_s.is_some());
/// assert!(result.rejected.is_empty());
/// assert!(result.covariance[0][0] > 0.0);
/// assert_eq!(result.retrograde_factor, 1.0);
/// assert!(result.variance_factor.is_some());
/// assert!(result.iterations >= 1);
/// ```
pub fn fit_gp(observations: &[FitObservation], opts: &FitOptions) -> Result<FitResult, FitError> {
    let checked = validate_input(observations, opts)?;
    let times: Vec<DateTime> = observations.iter().map(|obs| obs.datetime).collect();
    let epoch = fit_epoch(&times, opts.epoch.as_ref())
        .ok_or(FitError::InvalidOptions { field: "epoch" })?;
    let guess = starting_guess(&checked, &epoch, opts)?;
    let problem = lm_problem(&checked, &guess, opts);
    let set_aside = pre_screen(&checked, &guess, opts);
    let kept = kept_indices(checked.len(), &set_aside);
    let x0 = unknowns(&guess.elements, guess.bstar);
    let fit = fit_sides(&problem, &kept, &x0, opts);
    if fit.run.status == LmStatus::StartFailed {
        return Err(FitError::StartingGuessFailed);
    }
    let outcome = match opts.outlier_cutoff {
        Some(cutoff) if fit.run.status == LmStatus::Converged => {
            reject_outliers(&problem, fit, set_aside, cutoff, MAX_OUTLIER_PASSES, opts)
        }
        _ => OutlierFit {
            iterations: fit.iterations,
            fit,
            rejected: set_aside,
        },
    };
    let held = held_to(&problem, outcome.fit.branches);
    let kept = kept_indices(checked.len(), &outcome.rejected);
    let mut result = finish(&held, &kept, &outcome.fit.run.x, opts)?;
    result.rejected = outcome.rejected;
    result.iterations = outcome.iterations;
    if outcome.fit.run.status == LmStatus::Converged {
        Ok(result)
    } else {
        Err(FitError::NotConverged(Box::new(result)))
    }
}

/// Validate the fit input
///
/// Section 9.2 of the math spec: validates the options, then each observation
/// in order, then the set as a whole, stopping at the first failure.
///
/// # Arguments
/// * `observations` - The input observations
/// * `opts` - The fit options
///
/// # Returns
/// * `checked` - One checked observation per input observation, in input order
///
/// # Errors
/// * [`FitError::InvalidOptions`] - If an option is out of range
/// * [`FitError::InvalidObservation`] - If an observation is invalid
/// * [`FitError::TooFewObservations`] - If there is no full state and fewer
///   than 3 distinct position times
fn validate_input(
    observations: &[FitObservation],
    opts: &FitOptions,
) -> Result<Vec<CheckedObservation>, FitError> {
    validate_options(opts)?;
    let checked = observations
        .iter()
        .enumerate()
        .map(|(index, obs)| validate_observation(index, obs))
        .collect::<Result<Vec<_>, _>>()?;
    check_observation_count(&checked)?;
    Ok(checked)
}

/// Validate the fit options
///
/// Checks run in the order the fields are listed in [`FitOptions`], so with
/// two invalid fields the first is named. The metadata and the Earth model
/// are not checked.
///
/// # Arguments
/// * `opts` - The fit options
///
/// # Returns
/// * `()` - If every option is in range
///
/// # Errors
/// * [`FitError::InvalidOptions`] - Naming the first invalid field.
///   `initial_damping` at or above `max_damping` names `max_damping`
fn validate_options(opts: &FitOptions) -> Result<(), FitError> {
    let fraction = opts.max_rejected_fraction;
    let checks: [(bool, &'static str); 10] = [
        (!is_positive(opts.bstar_prior_width), "bstar_prior_width"),
        (
            opts.bstar_prior_center.is_some_and(|c| !c.is_finite()),
            "bstar_prior_center",
        ),
        (
            opts.outlier_cutoff
                .is_some_and(|c| !c.is_finite() || c < MIN_OUTLIER_CUTOFF),
            "outlier_cutoff",
        ),
        (
            !fraction.is_finite() || fraction <= 0.0 || fraction >= 0.5,
            "max_rejected_fraction",
        ),
        (opts.max_iterations == 0, "max_iterations"),
        (!is_positive(opts.tolerance), "tolerance"),
        (!is_positive(opts.initial_damping), "initial_damping"),
        (!is_positive(opts.max_damping), "max_damping"),
        (opts.initial_damping >= opts.max_damping, "max_damping"),
        (
            opts.epoch
                .as_ref()
                .is_some_and(|e| julian_date(e).is_none()),
            "epoch",
        ),
    ];
    match checks.iter().find(|(failed, _)| *failed) {
        Some((_, field)) => Err(FitError::InvalidOptions { field }),
        None => Ok(()),
    }
}

/// Validate one observation
///
/// The time must convert to a Julian date, the position and any velocity
/// must be finite, and any measurement noise must pass
/// [`checked_variance`] and [`checked_noise_factor`]; a sigma form is checked
/// and factored as the equivalent diagonal covariance. There is no range
/// check on magnitudes. The measurement is matched on its frame and the time
/// on its time scale exhaustively, so a new frame or scale forces a
/// conversion decision here.
///
/// # Arguments
/// * `index` - The observation's input index, reported on failure
/// * `obs` - The observation
///
/// # Returns
/// * `checked` - The time as a split Julian date and the TEME measurement,
///   with the factor of its measurement noise (all zero without noise)
///
/// # Errors
/// * [`FitError::InvalidObservation`] - With `index`, if any check fails
fn validate_observation(
    index: usize,
    obs: &FitObservation,
) -> Result<CheckedObservation, FitError> {
    let invalid = || FitError::InvalidObservation { index };
    let time = julian_date(&obs.datetime).ok_or_else(invalid)?;
    let measurement = match obs.measurement {
        FitMeasurement::State {
            frame,
            position_km: position,
            velocity_km_per_s: velocity,
            noise,
        } => {
            let (position, velocity) = match frame {
                CoordinateFrame::TEME => (position, velocity),
            };
            if !all_finite(&position) || !all_finite(&velocity) {
                return Err(invalid());
            }
            let cov = match noise {
                None => [[0.0; 6]; 6],
                Some(FitStateNoise::Sigmas {
                    position_km: sigma_r,
                    velocity_km_per_s: sigma_v,
                }) => {
                    let var_r = checked_variance(sigma_r).ok_or_else(invalid)?;
                    let var_v = checked_variance(sigma_v).ok_or_else(invalid)?;
                    diagonal(core::array::from_fn(|i| if i < 3 { var_r } else { var_v }))
                }
                Some(FitStateNoise::Covariance(cov)) => cov,
            };
            CheckedMeasurement::State {
                position_km: position,
                velocity_km_per_s: velocity,
                sensor_factor: checked_noise_factor(&cov).ok_or_else(invalid)?,
            }
        }
        FitMeasurement::Position {
            frame,
            position_km: position,
            noise,
        } => {
            let position = match frame {
                CoordinateFrame::TEME => position,
            };
            if !all_finite(&position) {
                return Err(invalid());
            }
            let cov = match noise {
                None => [[0.0; 3]; 3],
                Some(FitPositionNoise::Sigma(sigma)) => {
                    diagonal([checked_variance(sigma).ok_or_else(invalid)?; 3])
                }
                Some(FitPositionNoise::Covariance(cov)) => cov,
            };
            CheckedMeasurement::Position {
                position_km: position,
                sensor_factor: checked_noise_factor(&cov).ok_or_else(invalid)?,
            }
        }
    };
    Ok(CheckedObservation {
        datetime: obs.datetime,
        time,
        measurement,
    })
}

/// Check that the observations can support a fit
///
/// A fit needs at least one full state or 3 distinct position times; with
/// the B* prior row that always gives at least 7 rows. Positions at the same
/// time count once.
///
/// # Arguments
/// * `observations` - The checked observations
///
/// # Returns
/// * `()` - If there are enough observations
///
/// # Errors
/// * [`FitError::TooFewObservations`] - If there is no full state and fewer
///   than 3 distinct position times
fn check_observation_count(observations: &[CheckedObservation]) -> Result<(), FitError> {
    if enough_observations(observations) {
        Ok(())
    } else {
        Err(FitError::TooFewObservations)
    }
}

/// Whether a set of observations can be fit
///
/// It needs a full state or 3 distinct position times.
///
/// # Arguments
/// * `observations` - The checked observations of the set
///
/// # Returns
/// * `enough` - True if the set holds a full state or 3 distinct position
///   times
fn enough_observations<'a>(observations: impl IntoIterator<Item = &'a CheckedObservation>) -> bool {
    let mut distinct = [(0.0, 0.0); 3];
    let mut count = 0;
    for obs in observations {
        match obs.measurement {
            CheckedMeasurement::State { .. } => return true,
            CheckedMeasurement::Position { .. } => {
                let seen = distinct[..count]
                    .iter()
                    .any(|t| minutes_since_epoch(*t, obs.time) == 0.0);
                if !seen {
                    distinct[count] = obs.time;
                    count += 1;
                    if count == 3 {
                        return true;
                    }
                }
            }
        }
    }
    false
}

/// Variance of a measurement-noise sigma
///
/// # Arguments
/// * `sigma` - The one-sigma noise
///
/// # Returns
/// * `Some(variance)` - sigma^2, if sigma is finite, at least 0, and its
///   square is finite
/// * `None` - Otherwise
fn checked_variance(sigma: f64) -> Option<f64> {
    let variance = sigma * sigma;
    (sigma.is_finite() && sigma >= 0.0 && variance.is_finite()).then_some(variance)
}

/// Check and factor a measurement-noise covariance
///
/// The matrix holds one or two 3-vectors (a position, or a position then a
/// velocity). Each component i gets the scale d_i, the square root of the
/// mean variance of its 3-vector, so the position and velocity blocks of a
/// state covariance are each judged in their own units. The matrix must be
/// finite, have no negative variance, and be symmetric to
/// [`SYMMETRY_TOLERANCE`] times d_i*d_j. A block with zero scale must be
/// exactly zero, including its correlations, and then counts as no noise; an
/// all-zero matrix is accepted.
///
/// The symmetrized matrix, with each entry scaled by 1/(d_i*d_j), is
/// decomposed by [`jacobi_svd`]; for a symmetric matrix the singular values
/// are the absolute eigenvalues, and an eigenvalue is negative where its left
/// and right singular vectors point opposite ways. The factor keeps the
/// non-negative eigenvalues only, so F*F^T is the covariance projected onto
/// the positive semidefinite matrices. The matrix is positive semidefinite if
/// that projection reproduces it to [`PSD_TOLERANCE`] in every scaled entry.
/// Unlike a diagonal shift, the projection changes no direction by more than
/// the covariance's own roundoff, so an accurate axis beside a huge one keeps
/// its weight.
///
/// # Arguments
/// * `cov` - The covariance \[N x N\], with N = 3 or 6
///
/// # Returns
/// * `Some(f)` - A factor F, with F*F^T the symmetrized covariance up to its
///   roundoff; its rows are zero for a zero-scale block
/// * `None` - If any check fails
///
/// # Panics
/// * If N is not a multiple of 3
fn checked_noise_factor<const N: usize>(cov: &[[f64; N]; N]) -> Option<[[f64; N]; N]> {
    assert!(
        N.is_multiple_of(3),
        "covariance size must be a multiple of 3"
    );
    if cov.iter().flatten().any(|x| !x.is_finite()) {
        return None;
    }
    // A variance is never negative, even with roundoff in a rotated matrix
    if (0..N).any(|i| cov[i][i] < 0.0) {
        return None;
    }

    // Scale of each component: the root mean variance of its 3-vector
    let scale: [f64; N] = core::array::from_fn(|i| {
        let b = 3 * (i / 3);
        sqrt(cov[b][b] / 3.0 + cov[b + 1][b + 1] / 3.0 + cov[b + 2][b + 2] / 3.0)
    });

    // Symmetric to roundoff, then symmetrized and scaled
    let mut scaled = [[0.0; N]; N];
    for i in 0..N {
        for j in 0..N {
            let limit = SYMMETRY_TOLERANCE * scale[i] * scale[j];
            if abs(cov[i][j] - cov[j][i]) > limit {
                return None;
            }
            let sym = 0.5 * cov[i][j] + 0.5 * cov[j][i];
            if scale[i] > 0.0 && scale[j] > 0.0 {
                scaled[i][j] = sym / (scale[i] * scale[j]);
            } else if sym != 0.0 {
                // A zero-scale block must have no variance and no correlation
                return None;
            }
        }
    }

    // Keep the non-negative eigenvalues: column k of the scaled factor is
    // sqrt(sigma_k)*v_k where u_k and v_k agree
    let svd = jacobi_svd(&scaled);
    let mut factor = [[0.0; N]; N];
    for k in 0..N {
        let agree: f64 = (0..N).map(|i| svd.u[i][k] * svd.v[i][k]).sum();
        if agree > 0.0 {
            let root = sqrt(svd.sigma[k]);
            for (row, v_row) in factor.iter_mut().zip(&svd.v) {
                row[k] = root * v_row[k];
            }
        }
    }

    // Positive semidefinite if the projection reproduces the matrix
    for i in 0..N {
        for j in 0..N {
            let fft: f64 = (0..N).map(|k| factor[i][k] * factor[j][k]).sum();
            if abs(fft - scaled[i][j]) > PSD_TOLERANCE {
                return None;
            }
        }
    }
    Some(core::array::from_fn(|i| {
        core::array::from_fn(|j| scale[i] * factor[i][j])
    }))
}

/// Noise factor of one observation
///
/// Eqs. (9.3.1)-(9.3.3) of the math spec: L_j with L_j*L_j^T = R_j and
/// R_j = R_sensor,j + sigma_model^2 * M_j, where M_j = diag(I3, (n0 / 60)^2 * I3)
/// for a state and I3 for a position, and R_sensor,j = F*F^T from
/// [`checked_noise_factor`]. The velocity term (n0 / 60) * sigma_model keeps position
/// and velocity weights consistent in every orbit regime, because a position
/// error sigma on an orbit goes with about n * sigma of velocity error.
///
/// L_j comes from [`stacked_factor`], not from a Cholesky of the sum, which
/// can fail in floating point when the measurement noise is many orders of
/// magnitude above the model error. The model-error term has full rank, so
/// L_j exists for every observation that passed validation, whatever n0 is.
///
/// # Arguments
/// * `measurement` - The checked measurement, with its measurement noise
/// * `n0` - The reference mean motion fixed for the fit \[rad/min\]
///
/// # Returns
/// * `l` - The noise factor L_j
///
/// # Panics
/// * In debug builds, if `n0` is not finite and positive
fn noise_factor(measurement: &CheckedMeasurement, n0: f64) -> NoiseFactor {
    debug_assert!(n0.is_finite() && n0 > 0.0, "n0 must be finite and positive");
    let sigma_v = n0 / SECONDS_PER_MINUTE * MODEL_ERROR_SIGMA;
    match measurement {
        CheckedMeasurement::State { sensor_factor, .. } => {
            let model = core::array::from_fn(|i| if i < 3 { MODEL_ERROR_SIGMA } else { sigma_v });
            NoiseFactor::State(stacked_factor(sensor_factor, &model))
        }
        CheckedMeasurement::Position { sensor_factor, .. } => {
            NoiseFactor::Position(stacked_factor(sensor_factor, &[MODEL_ERROR_SIGMA; 3]))
        }
    }
}

/// Noise factors of every observation
///
/// Builds L_j for each observation once, for the n0 fixed at the start of the
/// fit, so the weights stay the same through every iteration and outlier
/// pass.
///
/// # Arguments
/// * `observations` - The checked observations
/// * `n0` - The reference mean motion fixed for the fit \[rad/min\]
///
/// # Returns
/// * `factors` - L_j for each observation, in input order
///
/// # Panics
/// * In debug builds, if `n0` is not finite and positive
fn noise_factors(observations: &[CheckedObservation], n0: f64) -> Vec<NoiseFactor> {
    observations
        .iter()
        .map(|obs| noise_factor(&obs.measurement, n0))
        .collect()
}

/// Normalized residual of one observation
///
/// Eq. (9.3.4) of the math spec: rho_j = |L_j^-1 * y_j| / sqrt(m_j), the
/// whitened residual's norm per measured component, so a full state and a
/// position with the same error in every component score the same.
///
/// # Arguments
/// * `l` - The noise factor L_j \[N x N\]
/// * `y` - The residual y_j, observed minus computed \[N\]
///
/// # Returns
/// * `rho` - The normalized residual
fn normalized_residual<const N: usize>(l: &[[f64; N]; N], y: &[f64; N]) -> f64 {
    let w = solve_lower(l, y);
    sqrt(w.iter().map(|x| x * x).sum::<f64>() / N as f64)
}

/// Factor of a factored covariance plus a positive diagonal
///
/// Finds the lower-triangular L, with a positive diagonal, such that
/// L*L^T = F*F^T + diag(m)^2. A Householder QR of the 2N x N matrix
/// [F^T; diag(m)] gives an upper-triangular U with U^T*U = F*F^T + diag(m)^2,
/// and L is U^T with each column's sign set to make the diagonal positive.
/// With every m_i positive the stacked matrix has full column rank, so the
/// factor always exists. The matrix is divided by its largest entry first, so
/// no square in the QR can overflow.
///
/// # Arguments
/// * `f` - Any factor F \[N x N\]
/// * `m` - The square roots of the added diagonal, each positive \[N\]
///
/// # Returns
/// * `l` - The lower-triangular factor L
///
/// # Panics
/// * If N is above 6
fn stacked_factor<const N: usize>(f: &[[f64; N]; N], m: &[f64; N]) -> [[f64; N]; N] {
    assert!(N <= 6, "noise factors are at most 6 x 6");
    let scale = f
        .iter()
        .flatten()
        .chain(m)
        .fold(0.0, |acc: f64, x| acc.max(abs(*x)));

    // Rows 0..N hold F^T and rows N..2N hold diag(m), both divided by scale
    let mut a = [[0.0; N]; 12];
    for k in 0..N {
        for j in 0..N {
            a[k][j] = f[j][k] / scale;
        }
        a[N + k][k] = m[k] / scale;
    }
    let mut b = [0.0; 12];
    let u = householder_qr(&mut a[..2 * N], &mut b[..2 * N]).r;

    // L = U^T, scaled back, with row j of U negated where its diagonal is
    core::array::from_fn(|i| {
        core::array::from_fn(|j| {
            if j > i {
                0.0
            } else if u[j][j] < 0.0 {
                -u[j][i] * scale
            } else {
                u[j][i] * scale
            }
        })
    })
}

/// Convert a time to a split Julian date
///
/// Matches on the time scale exhaustively, so adding a scale forces a
/// conversion decision here.
///
/// # Arguments
/// * `datetime` - The time
///
/// # Returns
/// * `Some((jd, frac))` - The Julian day and day fraction from [`crate::utc2jday`]
/// * `None` - If the time is not a valid date
fn julian_date(datetime: &DateTime) -> Option<(f64, f64)> {
    match datetime.timezone {
        Timezone::UTC => utc2jday(datetime).ok(),
    }
}

/// Convert equinoctial elements to classical elements
///
/// Implements Eqs. (9.1.11)-(9.1.14) of the math spec. The special cases are
/// exact zeros only: e = 0 sets the argument of perigee to 0, and chi = psi = 0
/// sets the node to 0, which covers both degenerate inclinations (i = 0 for f_r = +1,
/// i = 180 degrees for f_r = -1). A small nonzero value needs no threshold,
/// because any argument of perigee gives the same orbit when the mean anomaly
/// is consistent with it.
///
/// # Arguments
/// * `elements` - The equinoctial elements
/// * `f_r` - The retrograde factor the elements use, +1.0 or -1.0
///
/// # Returns
/// * `classical` - The classical elements, angles in degrees in [0, 360) and
///   mean motion in revolutions per day
fn equinoctial_to_classical(elements: &EquinoctialElements, f_r: f64) -> ClassicalElements {
    let e = sqrt(elements.a_f * elements.a_f + elements.a_g * elements.a_g);

    // Node and inclination from the node vector; atan2 of two zeros is not
    // reliably 0 for negative zeros, so the exact-zero case is set directly
    let node_norm = sqrt(elements.chi * elements.chi + elements.psi * elements.psi);
    let raan = if node_norm == 0.0 {
        0.0
    } else {
        atan2(elements.chi, elements.psi)
    };
    let half_angle = 2.0 * atan2(node_norm, 1.0);
    let i = if f_r > 0.0 {
        half_angle
    } else {
        PI - half_angle
    };

    // Argument of perigee from the longitude of perigee w + f_r*O
    let argp = if e == 0.0 {
        0.0
    } else {
        atan2(elements.a_g, elements.a_f) - f_r * raan
    };
    let ma = elements.lambda - argp - f_r * raan;

    let rad = 180.0 / PI;
    ClassicalElements {
        mean_motion_rev_per_day: elements.n * MINUTES_PER_DAY / (2.0 * PI),
        eccentricity: e,
        inclination_deg: i * rad,
        right_ascension_of_ascending_node_deg: wrap_degrees(raan * rad),
        argument_of_perigee_deg: wrap_degrees(argp * rad),
        mean_anomaly_deg: wrap_degrees(ma * rad),
    }
}

/// Retrograde factor for a state vector
///
/// Uses the sign of the angular momentum's z component, so an orbit counts as
/// prograde up to and including 90 degrees.
///
/// # Arguments
/// * `r` - The position \[km\]
/// * `v` - The velocity \[km/s\]
///
/// # Returns
/// * `f_r` - +1.0 for a prograde or polar orbit, -1.0 for a retrograde one
fn state_retrograde_factor(r: &[f64; 3], v: &[f64; 3]) -> f64 {
    if cross(r, v)[2] >= 0.0 { 1.0 } else { -1.0 }
}

/// Convert a state vector to osculating equinoctial elements
///
/// Computes the two-body elements of the state directly in equinoctial form,
/// without passing through the classical angles, so circular and equatorial
/// states convert without loss. The mean longitude comes from the eccentric
/// longitude F by Kepler's equation in equinoctial form,
/// lambda = F + a_g*cos(F) - a_f*sin(F).
///
/// # Arguments
/// * `r` - The position \[km\]
/// * `v` - The velocity \[km/s\]
/// * `mu` - The gravitational parameter \[km^3/s^2\]
/// * `f_r` - The retrograde factor to use, +1.0 or -1.0
///
/// # Returns
/// * `Some(elements)` - The osculating elements, with `n` the two-body mean
///   motion and `lambda` in [0, 2*pi)
/// * `None` - If the state isn't an ellipse (zero angular momentum, or a
///   parabolic or hyperbolic orbit), or lies exactly on the singular
///   inclination of `f_r`
///
/// # References
/// - R. A. Broucke and P. J. Cefola, "On the Equinoctial Orbit Elements,"
///   *Celestial Mechanics* 5, 1972
/// - D. A. Danielson et al., *Semianalytic Satellite Theory*, NPS-MA-95-002, 1995, Section 2.1
fn state_to_equinoctial(
    r: &[f64; 3],
    v: &[f64; 3],
    mu: f64,
    f_r: f64,
) -> Option<EquinoctialElements> {
    let r_norm = norm(r);
    let h = cross(r, v);
    let h_norm = norm(&h);
    if r_norm == 0.0 || h_norm == 0.0 {
        return None;
    }

    // Semi-major axis from the vis-viva equation; only ellipses have 1/a > 0
    let inv_a = 2.0 / r_norm - dot(v, v) / mu;
    if inv_a.is_nan() || inv_a <= 0.0 {
        return None;
    }
    let a = 1.0 / inv_a;

    // Node vector from the orbit normal w: chi = w_x/(1 + f_r*w_z),
    // psi = -w_y/(1 + f_r*w_z)
    let w = [h[0] / h_norm, h[1] / h_norm, h[2] / h_norm];
    let denom = 1.0 + f_r * w[2];
    if denom == 0.0 {
        return None;
    }
    let chi = w[0] / denom;
    let psi = -w[1] / denom;

    // Equinoctial frame axes f and g in the orbit plane
    let k = 1.0 / (1.0 + chi * chi + psi * psi);
    let f_hat = [
        k * (1.0 - chi * chi + psi * psi),
        k * 2.0 * chi * psi,
        k * -2.0 * f_r * chi,
    ];
    let g_hat = [
        k * 2.0 * f_r * chi * psi,
        k * f_r * (1.0 + chi * chi - psi * psi),
        k * 2.0 * psi,
    ];

    // Eccentricity vector (v x h)/mu - r/|r|, resolved on f and g
    let vxh = cross(v, &h);
    let e_vec = [
        vxh[0] / mu - r[0] / r_norm,
        vxh[1] / mu - r[1] / r_norm,
        vxh[2] / mu - r[2] / r_norm,
    ];
    let a_f = dot(&e_vec, &f_hat);
    let a_g = dot(&e_vec, &g_hat);

    // Eccentric longitude F from the position on f and g
    let x1 = dot(r, &f_hat);
    let y1 = dot(r, &g_hat);
    // Roundoff can push a near-parabolic state's eccentricity to 1 or above
    let one_minus_e_sq = 1.0 - a_f * a_f - a_g * a_g;
    if one_minus_e_sq.is_nan() || one_minus_e_sq <= 0.0 {
        return None;
    }
    let b = sqrt(one_minus_e_sq);
    let beta = 1.0 / (1.0 + b);
    let cos_f = a_f + ((1.0 - a_f * a_f * beta) * x1 - a_f * a_g * beta * y1) / (a * b);
    let sin_f = a_g + ((1.0 - a_g * a_g * beta) * y1 - a_f * a_g * beta * x1) / (a * b);
    let ecc_lon = atan2(sin_f, cos_f);
    let lambda = ecc_lon + a_g * cos(ecc_lon) - a_f * sin(ecc_lon);

    Some(EquinoctialElements {
        n: sqrt(mu * inv_a * inv_a * inv_a) * 60.0,
        a_f,
        a_g,
        chi,
        psi,
        lambda: rem_euclid(lambda, 2.0 * PI),
    })
}

/// Minutes from the fit epoch to a time, from split Julian dates
///
/// Implements tau = ((jd - jd0) + (frac - frac0)) * 1440. Subtracting the
/// whole days and the fractions separately keeps microsecond precision; a
/// single summed Julian date resolves only about 40 microseconds.
///
/// # Arguments
/// * `epoch` - The fit epoch as (Julian day, day fraction) from [`crate::utc2jday`]
/// * `time` - The time as (Julian day, day fraction) from [`crate::utc2jday`]
///
/// # Returns
/// * `tau` - Minutes from the epoch to the time, negative before the epoch \[min\]
fn minutes_since_epoch(epoch: (f64, f64), time: (f64, f64)) -> f64 {
    ((time.0 - epoch.0) + (time.1 - epoch.1)) * MINUTES_PER_DAY
}

/// Index of the latest of a set of times
///
/// The default fit epoch is the latest input observation time. Ties go to the
/// first of the equal times, so the choice is reproducible.
///
/// # Arguments
/// * `times` - The times as (Julian day, day fraction) from [`crate::utc2jday`]
///
/// # Returns
/// * `Some(index)` - The index of the latest time
/// * `None` - If `times` is empty
fn latest_time_index(times: &[(f64, f64)]) -> Option<usize> {
    let mut latest: Option<usize> = None;
    for (index, time) in times.iter().enumerate() {
        match latest {
            Some(best) if minutes_since_epoch(times[best], *time) <= 0.0 => {}
            _ => latest = Some(index),
        }
    }
    latest
}

/// Fit epoch from the options and the observation times
///
/// The epoch is the user's epoch if given, otherwise the latest observation
/// time, even if that observation is later rejected, so the epoch can't move
/// during a fit. Either way it is then rounded to the nearest TLE epoch tick
/// (1e-8 day, at most 0.43 ms away), so writing the result as a TLE doesn't
/// shift the orbit.
///
/// # Arguments
/// * `observation_times` - The observation times, each passing
///   [`crate::validate_datetime`]
/// * `epoch` - The user's epoch, if set
///
/// # Returns
/// * `Some(epoch)` - The fit epoch, on the TLE grid
/// * `None` - If there are no observations and no user epoch, a time can't be
///   converted to a Julian date, or rounding overflows the year
fn fit_epoch(observation_times: &[DateTime], epoch: Option<&DateTime>) -> Option<DateTime> {
    let chosen = match epoch {
        Some(user) => *user,
        None => {
            let jds = observation_times
                .iter()
                .map(utc2jday)
                .collect::<Result<Vec<_>, _>>()
                .ok()?;
            observation_times[latest_time_index(&jds)?]
        }
    };
    round_to_tle_epoch(&chosen)
}

/// Starting guess of the fit
///
/// Sections 9.3 and 9.4 of the math spec (without the pre-screen, which is in
/// [`pre_screen`]). With an initial GP set, its state at the fit epoch is the only
/// candidate. Without one, [`data_candidates`] builds up to 3 independent
/// candidates from the data, n0 is set from their mean motions, and the
/// candidate with the lowest median normalized residual over every
/// observation wins; on an exact tie the one whose source is nearer the
/// epoch wins. A candidate SGP4 fails on at most observation times is dropped
/// before n0 is set, since its median would be infinite whatever the weights.
/// The branch choices and retrograde factor are recorded from the winner at
/// the fit epoch.
///
/// # Arguments
/// * `observations` - The checked observations
/// * `epoch` - The fit epoch, on the TLE grid
/// * `opts` - The fit options
///
/// # Returns
/// * `guess` - The starting guess
///
/// # Errors
/// * [`FitError::Sgp4`] - If SGP4 rejects the initial GP set, can't propagate
///   it to the epoch, or the epoch is not a valid date
/// * [`FitError::StartingGuessFailed`] - If the fixed-point loop fails on the
///   initial GP set's state, or no usable candidate can be built from the data
fn starting_guess(
    observations: &[CheckedObservation],
    epoch: &DateTime,
    opts: &FitOptions,
) -> Result<StartingGuess, FitError> {
    let wgs = opts.wgs.unwrap_or(WGS72);
    let bstar = prior_center(opts);
    let epoch_jd = utc2jday(epoch).map_err(|e| FitError::Sgp4(Sgp4Error::InvalidDateTime(e)))?;

    // An initial GP set is the only candidate and isn't scored
    if let Some(initial) = &opts.initial_guess {
        let sgp4 = init_sgp4(initial, Some(&wgs)).map_err(FitError::Sgp4)?;
        let state = sgp4_prop_datetime(&sgp4, epoch).map_err(FitError::Sgp4)?;
        let guess = fixed_point(
            &state.position_km,
            &state.velocity_km_per_s,
            epoch,
            bstar,
            &wgs,
        )
        .ok_or(FitError::StartingGuessFailed)?;
        let n0 = guess.elements.n;
        return Ok(StartingGuess {
            elements: guess.elements,
            bstar,
            retrograde_factor: guess.retrograde_factor,
            branches: guess.sgp4.branches,
            n0,
            noise: noise_factors(observations, n0),
            sgp4: guess.sgp4,
            source: None,
            scores: None,
        });
    }

    // Propagate each candidate to every observation time, and drop those
    // SGP4 fails on at most of them: their median rho would be infinite
    // whatever n0 is, and LM can't start from them
    let propagated: Vec<(Candidate, Vec<Option<StateVector>>)> =
        data_candidates(observations, epoch, epoch_jd, bstar, &wgs)
            .into_iter()
            .map(|c| {
                let states = propagated_states(&c.guess.sgp4, observations);
                (c, states)
            })
            .filter(|(_, states)| mostly_propagated(states))
            .collect();
    if propagated.is_empty() {
        return Err(FitError::StartingGuessFailed);
    }

    // n0 from the remaining candidates, so all are scored with the same weights
    let motions: Vec<f64> = propagated.iter().map(|c| c.0.guess.elements.n).collect();
    let n0 = median(&motions);
    let noise = noise_factors(observations, n0);

    // Score each candidate by its median rho over every observation
    let scored: Vec<(Vec<f64>, f64, f64)> = propagated
        .iter()
        .map(|(c, states)| {
            let scores = state_scores(observations, &noise, states);
            let med = median(&scores);
            (scores, med, c.source_offset)
        })
        .collect();
    let ranking: Vec<(f64, f64)> = scored.iter().map(|s| (s.1, s.2)).collect();
    let best = best_candidate(&ranking).ok_or(FitError::StartingGuessFailed)?;

    let winner = &propagated[best].0;
    Ok(StartingGuess {
        elements: winner.guess.elements,
        bstar,
        retrograde_factor: winner.guess.retrograde_factor,
        branches: winner.guess.sgp4.branches,
        n0,
        noise,
        sgp4: winner.guess.sgp4.clone(),
        source: Some(winner.source),
        scores: Some(scored[best].0.clone()),
    })
}

/// Center of the B* prior, B*0
///
/// Section 9.5 of the math spec: `bstar_prior_center` if set, otherwise
/// the initial GP set's B*, otherwise 0. It is also the starting B* of every
/// candidate.
///
/// # Arguments
/// * `opts` - The fit options
///
/// # Returns
/// * `bstar0` - B*0 \[1/ER\]
fn prior_center(opts: &FitOptions) -> f64 {
    opts.bstar_prior_center
        .or(opts.initial_guess.as_ref().map(|gp| gp.bstar))
        .unwrap_or(0.0)
}

/// GP element set from mean equinoctial elements
///
/// Every field other than the epoch, B* and the orbital elements keeps its
/// default; SGP4 doesn't read them.
///
/// # Arguments
/// * `elements` - The mean equinoctial elements, n the Kozai mean motion
/// * `f_r` - The retrograde factor the elements use, +1.0 or -1.0
/// * `bstar` - B* \[1/ER\]
/// * `epoch` - The epoch
///
/// # Returns
/// * `gp` - The element set
fn element_set(
    elements: &EquinoctialElements,
    f_r: f64,
    bstar: f64,
    epoch: &DateTime,
) -> GenPerturbElementSet {
    let ce = equinoctial_to_classical(elements, f_r);
    GenPerturbElementSet {
        epoch_datetime: *epoch,
        bstar,
        inclination_deg: ce.inclination_deg,
        right_ascension_of_ascending_node_deg: ce.right_ascension_of_ascending_node_deg,
        eccentricity: ce.eccentricity,
        argument_of_perigee_deg: ce.argument_of_perigee_deg,
        mean_anomaly_deg: ce.mean_anomaly_deg,
        mean_motion_rev_per_day: ce.mean_motion_rev_per_day,
        classification: 'U',
        ..Default::default()
    }
}

/// Mean elements whose SGP4 state at an epoch matches a target state
///
/// Section 9.4 (Eqs. 9.4.7-9.4.11) of the math spec. The loop solves
/// e(x) = e_target, where e(x) is the osculating equinoctial elements of SGP4's
/// state at the epoch from mean elements x, by Broyden's method. Starting from
/// x_0 = e_target and a Jacobian estimate J = I, each step solves J*d = e_target - e(x_k) and
/// tries x_k + s*d. With J = I that is the classical fixed-point step, which
/// converges fast wherever SGP4's periodic offset barely depends on the
/// elements; every trial SGP4 can evaluate, accepted or not, then updates J
/// with its secant (rank one), so J learns where the offset does depend on
/// them, as for the node vector of a near-equatorial deep-space orbit. The
/// elements are scaled for J, n by the target's n, and the mean longitude
/// difference is wrapped into (-pi, pi].
///
/// The loop has converged when the mismatch q, the larger of the position and
/// velocity differences over [`FIXED_POINT_TOL_POSITION`] and
/// [`FIXED_POINT_TOL_VELOCITY`], is below 1; it is checked before the first
/// step. The step scale s halves after a trial that doesn't reduce q or that
/// SGP4 can't evaluate, and doubles back toward 1 after one that does. When
/// J is singular, or s falls below [`FIXED_POINT_MIN_STEP_SCALE`] after J has
/// been updated, J is reset to I and s to 1, so a secant taken across an SGP4
/// branch switch can't stall the loop; while J is still I, s keeps halving.
/// After [`FIXED_POINT_MAX_TRIALS`] trials the iterate with the smallest q is
/// kept. Each iterate uses whatever SGP4 branch its own elements select.
///
/// # Arguments
/// * `r` - The target position \[km\]
/// * `v` - The target velocity \[km/s\]
/// * `epoch` - The epoch of the target state and of the elements
/// * `bstar` - B* of every iterate \[1/ER\]
/// * `wgs` - The Earth model
///
/// # Returns
/// * `Some(result)` - The kept iterate, converged or not
/// * `None` - If the target isn't an elliptical orbit, or SGP4 can't evaluate
///   the starting iterate
///
/// # References
/// - C. G. Broyden, "A Class of Methods for Solving Nonlinear Simultaneous
///   Equations," *Mathematics of Computation* 19, 1965
fn fixed_point(
    r: &[f64; 3],
    v: &[f64; 3],
    epoch: &DateTime,
    bstar: f64,
    wgs: &Wgs,
) -> Option<FixedPoint> {
    let f_r = state_retrograde_factor(r, v);
    let target = state_to_equinoctial(r, v, wgs.mu, f_r)?;
    let scale = [target.n, 1.0, 1.0, 1.0, 1.0, 1.0];

    // Scaled difference a - b, with the mean longitude difference wrapped
    let difference = |a: &EquinoctialElements, b: &EquinoctialElements| -> [f64; 6] {
        let (a, b) = (element_vector(a), element_vector(b));
        core::array::from_fn(|k| {
            let d = a[k] - b[k];
            let d = if k == 5 { wrap_pi(d) } else { d };
            d / scale[k]
        })
    };

    // Initialize SGP4 from an iterate and compare its state with the target
    let evaluate = |x: EquinoctialElements| -> Option<(FixedPoint, EquinoctialElements)> {
        if element_vector(&x).iter().any(|c| !c.is_finite()) {
            return None;
        }
        let sgp4 = init_sgp4(&element_set(&x, f_r, bstar, epoch), Some(wgs)).ok()?;
        let state = sgp4_prop_delta(&sgp4, 0.0).ok()?;
        let osculating =
            state_to_equinoctial(&state.position_km, &state.velocity_km_per_s, wgs.mu, f_r)?;
        let dr = norm(&core::array::from_fn(|k| state.position_km[k] - r[k]));
        let dv = norm(&core::array::from_fn(|k| state.velocity_km_per_s[k] - v[k]));
        let mismatch = (dr / FIXED_POINT_TOL_POSITION).max(dv / FIXED_POINT_TOL_VELOCITY);
        let result = FixedPoint {
            elements: x,
            retrograde_factor: f_r,
            sgp4,
            mismatch,
        };
        Some((result, osculating))
    };

    let (mut best, mut osculating) = evaluate(target)?;
    let mut jacobian = diagonal([1.0; 6]);
    let mut learned = false;
    let mut step_scale = 1.0;
    for _ in 0..FIXED_POINT_MAX_TRIALS {
        if best.mismatch < 1.0 {
            break;
        }
        let gap = difference(&target, &osculating);
        let direction = match broyden_step(&jacobian, &gap) {
            Some(d) => d,
            None => {
                jacobian = diagonal([1.0; 6]);
                learned = false;
                step_scale = 1.0;
                gap
            }
        };

        // Trial step, scaled back to elements
        let dx: [f64; 6] = core::array::from_fn(|k| step_scale * direction[k]);
        let x = element_vector(&best.elements);
        let mut trial = vector_elements(&core::array::from_fn(|k| x[k] + dx[k] * scale[k]));
        trial.lambda = rem_euclid(trial.lambda, 2.0 * PI);

        match evaluate(trial) {
            Some((result, osc)) => {
                // Every evaluated trial measures how e responds to the step
                learned |= broyden_update(&mut jacobian, &dx, &difference(&osc, &osculating));
                if result.mismatch < best.mismatch {
                    best = result;
                    osculating = osc;
                    step_scale = (2.0 * step_scale).min(1.0);
                } else {
                    step_scale *= 0.5;
                }
            }
            None => step_scale *= 0.5,
        }
        // Restart from the identity only if J has learned something since
        // the last restart; otherwise keep damping the identity step
        if step_scale < FIXED_POINT_MIN_STEP_SCALE && learned {
            jacobian = diagonal([1.0; 6]);
            learned = false;
            step_scale = 1.0;
        }
    }
    Some(best)
}

/// Newton step from a Jacobian estimate
///
/// Solves J*d = g by [`jacobi_svd`].
///
/// # Arguments
/// * `jacobian` - The Jacobian estimate J
/// * `gap` - The right-hand side g
///
/// # Returns
/// * `Some(d)` - The step
/// * `None` - If J is singular to [`FIXED_POINT_MIN_CONDITION`] or the step
///   isn't finite
fn broyden_step(jacobian: &[[f64; 6]; 6], gap: &[f64; 6]) -> Option<[f64; 6]> {
    let svd = jacobi_svd(jacobian);
    // Written as a positive test so a NaN singular value also counts as singular
    let well_conditioned = svd.sigma[5] > FIXED_POINT_MIN_CONDITION * svd.sigma[0];
    if !well_conditioned {
        return None;
    }
    let step = damped_step(&svd, &svd_project(&svd, gap), 0.0);
    step.iter().all(|x| x.is_finite()).then_some(step)
}

/// Broyden's rank-one update of a Jacobian estimate
///
/// J <- J + (de - J*dx)*dx^T/(dx^T*dx), the smallest change to J that maps
/// the step dx to the observed change de. A zero or non-finite step, or an
/// update that would make any entry non-finite, leaves J unchanged.
///
/// # Arguments
/// * `jacobian` - The Jacobian estimate J, updated in place
/// * `dx` - The step taken
/// * `de` - The change it caused
///
/// # Returns
/// * `updated` - True if J was changed
fn broyden_update(jacobian: &mut [[f64; 6]; 6], dx: &[f64; 6], de: &[f64; 6]) -> bool {
    let dx_sq: f64 = dx.iter().map(|x| x * x).sum();
    if !dx_sq.is_finite() || dx_sq == 0.0 {
        return false;
    }
    let mut updated = *jacobian;
    for (row, de_i) in updated.iter_mut().zip(de) {
        let predicted: f64 = row.iter().zip(dx).map(|(j, x)| j * x).sum();
        let factor = (de_i - predicted) / dx_sq;
        for (j, x) in row.iter_mut().zip(dx) {
            *j += factor * x;
        }
    }
    if updated.iter().flatten().any(|x| !x.is_finite()) {
        return false;
    }
    *jacobian = updated;
    true
}

/// Equinoctial elements as a vector
///
/// # Arguments
/// * `elements` - The elements
///
/// # Returns
/// * `x` - (n, a_f, a_g, chi, psi, lambda)
fn element_vector(elements: &EquinoctialElements) -> [f64; 6] {
    [
        elements.n,
        elements.a_f,
        elements.a_g,
        elements.chi,
        elements.psi,
        elements.lambda,
    ]
}

/// Equinoctial elements from a vector
///
/// # Arguments
/// * `x` - (n, a_f, a_g, chi, psi, lambda)
///
/// # Returns
/// * `elements` - The elements
fn vector_elements(x: &[f64; 6]) -> EquinoctialElements {
    EquinoctialElements {
        n: x[0],
        a_f: x[1],
        a_g: x[2],
        chi: x[3],
        psi: x[4],
        lambda: x[5],
    }
}

/// Wrap an angle into (-pi, pi]
///
/// An angle already in range is returned as is, because the shift by pi
/// would round a small angle to a multiple of the spacing of floats near pi
/// (about 4e-16).
///
/// # Arguments
/// * `angle` - The angle \[rad\]
///
/// # Returns
/// * `wrapped` - The angle in (-pi, pi] \[rad\]
fn wrap_pi(angle: f64) -> f64 {
    if angle > -PI && angle <= PI {
        angle
    } else {
        PI - rem_euclid(PI - angle, 2.0 * PI)
    }
}

/// Fixed-point result at the fit epoch for a state at another time
///
/// Section 9.4 of the math spec, for a source state not at the epoch:
/// run [`fixed_point`] at the state's time, propagate the result to the
/// epoch, and run it again there. A state exactly at the epoch needs only
/// the second loop.
///
/// # Arguments
/// * `r` - The source position \[km\]
/// * `v` - The source velocity \[km/s\]
/// * `source` - The source time, as given
/// * `source_jd` - The source time as (Julian day, day fraction)
/// * `epoch` - The fit epoch
/// * `epoch_jd` - The fit epoch as (Julian day, day fraction)
/// * `bstar` - B*0 \[1/ER\]
/// * `wgs` - The Earth model
///
/// # Returns
/// * `Some(result)` - The fixed-point result at the fit epoch
/// * `None` - If either loop fails or SGP4 can't propagate to the epoch
#[allow(clippy::too_many_arguments)]
fn guess_at_epoch(
    r: &[f64; 3],
    v: &[f64; 3],
    source: &DateTime,
    source_jd: (f64, f64),
    epoch: &DateTime,
    epoch_jd: (f64, f64),
    bstar: f64,
    wgs: &Wgs,
) -> Option<FixedPoint> {
    if minutes_since_epoch(epoch_jd, source_jd) == 0.0 {
        return fixed_point(r, v, epoch, bstar, wgs);
    }
    let first = fixed_point(r, v, source, bstar, wgs)?;
    let state = sgp4_prop_datetime(&first.sgp4, epoch).ok()?;
    fixed_point(
        &state.position_km,
        &state.velocity_km_per_s,
        epoch,
        bstar,
        wgs,
    )
}

/// Starting candidates built from the data
///
/// Section 9.4 of the math spec, without an initial GP set.
/// Full states at distinct times come first, in the order of
/// [`state_order`]; then triples of positions from [`triple_options`] and
/// [`triple_velocity`], until there are [`MAX_CANDIDATES`]. Middle points are
/// tried with the least stated position noise first, then nearest the epoch:
/// first in a strict pass that wants wide, balanced legs, then, if that
/// leaves too few candidates, in a relaxed pass that takes any pair of legs
/// in the same method's range. Each middle point tries up to
/// [`TRIPLE_PAIRS_PER_MIDDLE`] pairs. Each source is carried to the epoch by
/// [`guess_at_epoch`]; a source whose loop fails is dropped and the next one
/// tried. No observation is used by more than one candidate, so one glitch
/// can spoil at most one.
///
/// # Arguments
/// * `observations` - The checked observations
/// * `epoch` - The fit epoch
/// * `epoch_jd` - The fit epoch as (Julian day, day fraction)
/// * `bstar` - B*0 \[1/ER\]
/// * `wgs` - The Earth model
///
/// # Returns
/// * `candidates` - Up to [`MAX_CANDIDATES`] candidates, possibly none
fn data_candidates(
    observations: &[CheckedObservation],
    epoch: &DateTime,
    epoch_jd: (f64, f64),
    bstar: f64,
    wgs: &Wgs,
) -> Vec<Candidate> {
    let mut candidates: Vec<Candidate> = Vec::new();
    let mut available = alloc::vec![true; observations.len()];
    let offset = |j: usize| abs(minutes_since_epoch(epoch_jd, observations[j].time));

    // Full states at distinct times
    for j in state_order(observations, epoch_jd) {
        if candidates.len() == MAX_CANDIDATES {
            return candidates;
        }
        let obs = &observations[j];
        let repeated = candidates
            .iter()
            .any(|c| minutes_since_epoch(observations[c.source].time, obs.time) == 0.0);
        let CheckedMeasurement::State {
            position_km: position,
            velocity_km_per_s: velocity,
            ..
        } = obs.measurement
        else {
            continue;
        };
        if repeated {
            continue;
        }
        let guess = guess_at_epoch(
            &position,
            &velocity,
            &obs.datetime,
            obs.time,
            epoch,
            epoch_jd,
            bstar,
            wgs,
        );
        if let Some(guess) = guess {
            available[j] = false;
            candidates.push(Candidate {
                guess,
                source: j,
                used: alloc::vec![j],
                source_offset: offset(j),
            });
        }
    }
    if candidates.len() == MAX_CANDIDATES || observations.is_empty() {
        return candidates;
    }

    // Triples of positions, middle points with the least stated position
    // noise first, then nearest the epoch
    let mut by_time: Vec<usize> = (0..observations.len()).collect();
    by_time.sort_by(|&a, &b| {
        minutes_since_epoch(observations[b].time, observations[a].time).total_cmp(&0.0)
    });
    let mut rank = alloc::vec![0; observations.len()];
    for (k, &j) in by_time.iter().enumerate() {
        rank[j] = k;
    }
    let mut middles: Vec<(f64, f64, usize)> = (0..observations.len())
        .map(|j| (position_noise(&observations[j].measurement), offset(j), j))
        .collect();
    middles.sort_by(|a, b| {
        a.0.total_cmp(&b.0)
            .then(a.1.total_cmp(&b.1))
            .then(a.2.cmp(&b.2))
    });
    let window = triple_window(observations, wgs.mu);

    // A strict pass for wide, balanced legs around central middle points,
    // then a relaxed one if that leaves too few candidates
    for balanced in [true, false] {
        for &(_, _, m) in &middles {
            if candidates.len() == MAX_CANDIDATES {
                return candidates;
            }
            if !available[m] {
                continue;
            }
            let options = triple_options(
                observations,
                &by_time,
                rank[m],
                &available,
                wgs.mu,
                window,
                balanced,
            );
            for triple in options {
                let Some(guess) = triple_guess(observations, triple, epoch, epoch_jd, bstar, wgs)
                else {
                    continue;
                };
                for j in triple {
                    available[j] = false;
                }
                candidates.push(Candidate {
                    guess,
                    source: m,
                    used: triple.to_vec(),
                    source_offset: offset(m),
                });
                break;
            }
        }
    }
    candidates
}

/// Fixed-point result at the fit epoch for a triple of positions
///
/// # Arguments
/// * `observations` - The checked observations
/// * `triple` - Input indices of the triple, in time order
/// * `epoch` - The fit epoch
/// * `epoch_jd` - The fit epoch as (Julian day, day fraction)
/// * `bstar` - B*0 \[1/ER\]
/// * `wgs` - The Earth model
///
/// # Returns
/// * `Some(result)` - The result from [`guess_at_epoch`] for the middle state
/// * `None` - If [`triple_velocity`] rejects the triple or the loop fails
fn triple_guess(
    observations: &[CheckedObservation],
    triple: [usize; 3],
    epoch: &DateTime,
    epoch_jd: (f64, f64),
    bstar: f64,
    wgs: &Wgs,
) -> Option<FixedPoint> {
    let [r1, r2, r3] = triple.map(|j| observed_position(&observations[j].measurement));
    let seconds = |a: usize, b: usize| {
        minutes_since_epoch(observations[a].time, observations[b].time) * SECONDS_PER_MINUTE
    };
    let v2 = triple_velocity(
        &r1,
        &r2,
        &r3,
        seconds(triple[0], triple[1]),
        seconds(triple[1], triple[2]),
        wgs.mu,
    )?;
    let middle = &observations[triple[1]];
    guess_at_epoch(
        &r2,
        &v2,
        &middle.datetime,
        middle.time,
        epoch,
        epoch_jd,
        bstar,
        wgs,
    )
}

/// Order in which full states become candidates
///
/// Least stated position noise first (the trace of the position block of the
/// measurement-noise covariance, 0 without noise), then nearest the epoch,
/// then input order (Section 9.4 of the math spec).
///
/// # Arguments
/// * `observations` - The checked observations
/// * `epoch_jd` - The fit epoch as (Julian day, day fraction)
///
/// # Returns
/// * `order` - Input indices of the full states, in candidate order
fn state_order(observations: &[CheckedObservation], epoch_jd: (f64, f64)) -> Vec<usize> {
    let mut keyed: Vec<(f64, f64, usize)> = observations
        .iter()
        .enumerate()
        .filter_map(|(j, obs)| match obs.measurement {
            CheckedMeasurement::State { .. } => Some((
                position_noise(&obs.measurement),
                abs(minutes_since_epoch(epoch_jd, obs.time)),
                j,
            )),
            CheckedMeasurement::Position { .. } => None,
        })
        .collect();
    keyed.sort_by(|a, b| {
        a.0.total_cmp(&b.0)
            .then(a.1.total_cmp(&b.1))
            .then(a.2.cmp(&b.2))
    });
    keyed.into_iter().map(|k| k.2).collect()
}

/// Stated position noise of a measurement
///
/// The trace of the position block of the measurement-noise covariance,
/// F*F^T, which orders candidate sources; 0 without measurement noise.
///
/// # Arguments
/// * `measurement` - The checked measurement
///
/// # Returns
/// * `trace` - The trace \[km^2\]
fn position_noise(measurement: &CheckedMeasurement) -> f64 {
    let rows: &[[f64; 6]] = match measurement {
        CheckedMeasurement::State { sensor_factor, .. } => &sensor_factor[..3],
        CheckedMeasurement::Position { sensor_factor, .. } => {
            return sensor_factor.iter().flatten().map(|f| f * f).sum();
        }
    };
    rows.iter().flatten().map(|f| f * f).sum()
}

/// Position of a measurement
///
/// # Arguments
/// * `measurement` - The checked measurement
///
/// # Returns
/// * `r` - Its position \[km\]
fn observed_position(measurement: &CheckedMeasurement) -> [f64; 3] {
    match measurement {
        CheckedMeasurement::State {
            position_km: position,
            ..
        }
        | CheckedMeasurement::Position {
            position_km: position,
            ..
        } => *position,
    }
}

/// Largest time between a triple's points that can pass the timing check
///
/// A leg below half the span cap at a mean radius of at most r passes
/// [`leg_timing_ok`] only within [`TRIPLE_TIMING_FACTOR`] times
/// (cap/2)/sqrt(mu/r^3), so points further apart in time need not be
/// examined. r is the largest observed radius, but at most
/// [`TRIPLE_RADIUS_BOUND`] times the median, so one gross radius error can't
/// make every middle point scan the whole data set.
///
/// # Arguments
/// * `observations` - The checked observations
/// * `mu` - The gravitational parameter \[km^3/s^2\]
///
/// # Returns
/// * `window` - The largest leg time \[min\]
fn triple_window(observations: &[CheckedObservation], mu: f64) -> f64 {
    let radii: Vec<f64> = observations
        .iter()
        .map(|obs| norm(&observed_position(&obs.measurement)))
        .collect();
    let r_max = radii.iter().copied().fold(0.0, f64::max);
    let r = r_max.min(TRIPLE_RADIUS_BOUND * median(&radii));
    let rate = sqrt(mu / (r * r * r));
    TRIPLE_TIMING_FACTOR * (TRIPLE_SPAN_CAP / 2.0) / rate / SECONDS_PER_MINUTE
}

/// Triples to try around a middle point, best first
///
/// The usable legs on each side are the available points within the time window
/// whose separation from the middle point is below half of [`TRIPLE_SPAN_CAP`]
/// and whose time passes [`leg_timing_ok`]. In the balanced pass, a middle point whose widest
/// usable leg on one side is more than [`TRIPLE_LEG_BALANCE`] times the
/// widest on the other sits too near an end of the data and gets no triple.
/// The pairs of legs come from [`leg_pairs`].
///
/// # Arguments
/// * `observations` - The checked observations
/// * `by_time` - Input indices sorted by time
/// * `rank` - Position of the middle point in `by_time`
/// * `available` - Whether each observation may still be used
/// * `mu` - The gravitational parameter \[km^3/s^2\]
/// * `window` - The largest leg time to examine, from [`triple_window`] \[min\]
/// * `balanced` - True for the strict pass
///
/// # Returns
/// * `triples` - Up to [`TRIPLE_PAIRS_PER_MIDDLE`] triples as input indices
///   [first, middle, last] in time order, best first; possibly none
///
/// # Panics
/// * If `rank` is outside `by_time`
fn triple_options(
    observations: &[CheckedObservation],
    by_time: &[usize],
    rank: usize,
    available: &[bool],
    mu: f64,
    window: f64,
    balanced: bool,
) -> Vec<[usize; 3]> {
    let middle = by_time[rank];
    let t2 = observations[middle].time;
    let r2 = observed_position(&observations[middle].measurement);

    // Usable legs on one side, scanning outward from the middle point
    let legs = |side: &mut dyn Iterator<Item = &usize>| -> Vec<(usize, f64)> {
        let mut found = Vec::new();
        for &j in side {
            let minutes = abs(minutes_since_epoch(t2, observations[j].time));
            if minutes > window {
                break;
            }
            if !available[j] || minutes == 0.0 {
                continue;
            }
            let r = observed_position(&observations[j].measurement);
            let theta = separation(&r, &r2);
            let seconds = minutes * SECONDS_PER_MINUTE;
            if theta < TRIPLE_SPAN_CAP / 2.0 && leg_timing_ok(&r, &r2, theta, seconds, mu) {
                found.push((j, theta));
            }
        }
        found
    };
    let left = legs(&mut by_time[..rank].iter().rev());
    let right = legs(&mut by_time[rank + 1..].iter());
    if left.is_empty() || right.is_empty() {
        return Vec::new();
    }
    if balanced {
        let widest = |side: &[(usize, f64)]| side.iter().map(|leg| leg.1).fold(0.0, f64::max);
        let (wide_left, wide_right) = (widest(&left), widest(&right));
        if wide_left.max(wide_right) > TRIPLE_LEG_BALANCE * wide_left.min(wide_right) {
            return Vec::new();
        }
    }
    leg_pairs(&left, &right, balanced)
        .into_iter()
        .map(|(first, last)| [first, middle, last])
        .collect()
}

/// Best pairs of legs around a middle point
///
/// A pair must have both legs in the same method's range (both at least
/// [`TRIPLE_SWITCH_ANGLE`] for Gibbs, or both below it for Herrick-Gibbs),
/// and, if balanced, legs within [`TRIPLE_LEG_BALANCE`] of each other. Pairs
/// are ranked by their shorter leg, longest first, because the wider spread
/// reduces the effect of noise; then by the ratio of their legs, nearest 1
/// first. Each left leg is paired with the right leg that ranks best with it,
/// found by binary search, and the chosen pairs have distinct outer points.
///
/// # Arguments
/// * `left` - Usable legs before the middle point, as (input index,
///   separation \[rad\]), nearest in time first
/// * `right` - Usable legs after it, likewise
/// * `balanced` - True to limit the ratio of the legs
///
/// # Returns
/// * `pairs` - Up to [`TRIPLE_PAIRS_PER_MIDDLE`] pairs (first, last) of input
///   indices, best first
fn leg_pairs(left: &[(usize, f64)], right: &[(usize, f64)], balanced: bool) -> Vec<(usize, usize)> {
    let limit = if balanced {
        TRIPLE_LEG_BALANCE
    } else {
        f64::INFINITY
    };

    // Right legs in each method's range, by separation; the sort is stable,
    // so equal separations stay nearest in time first
    let mut gibbs_legs: Vec<(usize, f64)> = Vec::new();
    let mut close_legs: Vec<(usize, f64)> = Vec::new();
    for &leg in right {
        if leg.1 >= TRIPLE_SWITCH_ANGLE {
            gibbs_legs.push(leg);
        } else {
            close_legs.push(leg);
        }
    }
    gibbs_legs.sort_by(|a, b| a.1.total_cmp(&b.1));
    close_legs.sort_by(|a, b| a.1.total_cmp(&b.1));

    // For each left leg: the shortest right leg at least as long, which keeps
    // the left leg as the shorter one; otherwise the longest right leg below it
    let mut ranked: Vec<(f64, f64, usize, usize, usize)> = Vec::new();
    for (order, &(first, theta_l)) in left.iter().enumerate() {
        let side = if theta_l >= TRIPLE_SWITCH_ANGLE {
            &gibbs_legs
        } else {
            &close_legs
        };
        let at = side.partition_point(|leg| leg.1 < theta_l);
        let longer = side.get(at).filter(|leg| leg.1 <= limit * theta_l);
        let shorter = at
            .checked_sub(1)
            .map(|k| &side[k])
            .filter(|leg| theta_l <= limit * leg.1);
        if let Some(&(last, theta_r)) = longer.or(shorter) {
            let (short, long) = (theta_l.min(theta_r), theta_l.max(theta_r));
            ranked.push((short, long / short, first, last, order));
        }
    }
    ranked.sort_by(|a, b| {
        b.0.total_cmp(&a.0)
            .then(a.1.total_cmp(&b.1))
            .then(a.4.cmp(&b.4))
    });

    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for (_, _, first, last, _) in ranked {
        if pairs.len() == TRIPLE_PAIRS_PER_MIDDLE {
            break;
        }
        if pairs.iter().all(|&(f, l)| f != first && l != last) {
            pairs.push((first, last));
        }
    }
    pairs
}

/// Velocity at the middle of three positions
///
/// Section 9.4 (Eqs. 9.4.1-9.4.6) of the math spec. The triple must pass four
/// checks: consistent direction (r1 x r2 and r2 x r3 point the same way),
/// coplanarity (r2 within [`TRIPLE_COPLANAR_TOLERANCE`] of the plane of r1
/// and r3), the span cap (theta_12 + theta_23 below [`TRIPLE_SPAN_CAP`]),
/// and timing ([`leg_timing_ok`] on each leg). Then Gibbs gives the velocity
/// if both legs are at least [`TRIPLE_SWITCH_ANGLE`], Herrick-Gibbs if both
/// are below it, and a triple with one leg on each side is skipped. Last,
/// the orbit through r2 with that velocity must reach r1 and r3 in the
/// measured times ([`kepler_times_ok`]), which rejects legs that wrap an
/// orbit.
///
/// # Arguments
/// * `r1` - The first position \[km\]
/// * `r2` - The middle position \[km\]
/// * `r3` - The last position \[km\]
/// * `dt21` - Time from the first to the middle position, positive \[s\]
/// * `dt32` - Time from the middle to the last position, positive \[s\]
/// * `mu` - The gravitational parameter \[km^3/s^2\]
///
/// # Returns
/// * `Some(v2)` - The velocity at r2 \[km/s\]
/// * `None` - If a check fails or the velocity isn't finite
fn triple_velocity(
    r1: &[f64; 3],
    r2: &[f64; 3],
    r3: &[f64; 3],
    dt21: f64,
    dt32: f64,
    mu: f64,
) -> Option<[f64; 3]> {
    if dot(&cross(r1, r2), &cross(r2, r3)) <= 0.0 {
        return None;
    }
    let n13 = cross(r1, r3);
    let n13_norm = norm(&n13);
    if n13_norm == 0.0 || abs(dot(&n13, r2)) >= sin(TRIPLE_COPLANAR_TOLERANCE) * n13_norm * norm(r2)
    {
        return None;
    }
    let theta12 = separation(r1, r2);
    let theta23 = separation(r2, r3);
    if theta12 + theta23 >= TRIPLE_SPAN_CAP
        || !leg_timing_ok(r1, r2, theta12, dt21, mu)
        || !leg_timing_ok(r2, r3, theta23, dt32, mu)
    {
        return None;
    }
    let v2 = if theta12 >= TRIPLE_SWITCH_ANGLE && theta23 >= TRIPLE_SWITCH_ANGLE {
        gibbs(r1, r2, r3, mu)?
    } else if theta12 < TRIPLE_SWITCH_ANGLE && theta23 < TRIPLE_SWITCH_ANGLE {
        herrick_gibbs(r1, r2, r3, dt21, dt32, mu)
    } else {
        return None;
    };
    (all_finite(&v2) && kepler_times_ok(r1, r2, r3, &v2, dt21, dt32, mu)).then_some(v2)
}

/// Angle between two positions
///
/// Uses atan2(|a x b|, a . b), which keeps precision at small angles, where
/// acos of the normalized dot product does not.
///
/// # Arguments
/// * `a` - The first position \[km\]
/// * `b` - The second position \[km\]
///
/// # Returns
/// * `theta` - The angle, in [0, pi] \[rad\]
fn separation(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    atan2(norm(&cross(a, b)), dot(a, b))
}

/// Whether a leg's time fits its separation
///
/// Eq. (9.4.6) of the math spec. Separations come from geometry
/// alone, so two positions one orbit plus 10 degrees apart look like
/// positions 10 degrees apart. The leg's time must be within
/// [`TRIPLE_TIMING_FACTOR`] of theta/sqrt(mu/r^3), with r the mean radius of
/// its two points.
///
/// # Arguments
/// * `a` - One end of the leg \[km\]
/// * `b` - The other end \[km\]
/// * `theta` - The separation of a and b \[rad\]
/// * `dt` - The time between them, positive \[s\]
/// * `mu` - The gravitational parameter \[km^3/s^2\]
///
/// # Returns
/// * `ok` - True if the time is within the factor of its estimate
fn leg_timing_ok(a: &[f64; 3], b: &[f64; 3], theta: f64, dt: f64, mu: f64) -> bool {
    let r_mean = 0.5 * (norm(a) + norm(b));
    let estimate = theta / sqrt(mu / (r_mean * r_mean * r_mean));
    dt > 0.0 && dt * TRIPLE_TIMING_FACTOR >= estimate && dt <= TRIPLE_TIMING_FACTOR * estimate
}

/// Whether a triple's legs take their measured times on its own orbit
///
/// The two-body orbit through r2 with velocity v2 is the triple's
/// reconstructed orbit. The mean anomaly of each position on it, from its
/// angle to the eccentricity vector in the orbit plane, gives the forward
/// time of flight from r1 to r2 and from r2 to r3, which must be within
/// [`TRIPLE_TIME_OF_FLIGHT_TOLERANCE`] of the measured times. A leg that
/// wraps an orbit differs by a large part of a period, even where its
/// separation and circular-orbit estimate pass [`leg_timing_ok`], and a
/// triple whose velocity points backward has times near a full period. For a
/// near-circular orbit the angles are measured from r2 instead of the
/// eccentricity vector, which changes nothing but the reference.
///
/// # Arguments
/// * `r1` - The first position \[km\]
/// * `r2` - The middle position \[km\]
/// * `r3` - The last position \[km\]
/// * `v2` - The velocity at r2 \[km/s\]
/// * `dt21` - Measured time from the first to the middle position \[s\]
/// * `dt32` - Measured time from the middle to the last position \[s\]
/// * `mu` - The gravitational parameter \[km^3/s^2\]
///
/// # Returns
/// * `ok` - True if the orbit is an ellipse and both times agree
fn kepler_times_ok(
    r1: &[f64; 3],
    r2: &[f64; 3],
    r3: &[f64; 3],
    v2: &[f64; 3],
    dt21: f64,
    dt32: f64,
    mu: f64,
) -> bool {
    let r2_norm = norm(r2);
    let inv_a = 2.0 / r2_norm - dot(v2, v2) / mu;
    let h = cross(r2, v2);
    let h_norm = norm(&h);
    // Written as positive tests so NaN also fails them
    let ellipse = inv_a > 0.0;
    if !ellipse || h_norm == 0.0 {
        return false;
    }
    let n = sqrt(mu * inv_a * inv_a * inv_a);

    // Reference direction in the plane: the eccentricity vector, or r2 for a
    // near-circular orbit
    let vxh = cross(v2, &h);
    let e_vec: [f64; 3] = core::array::from_fn(|k| vxh[k] / mu - r2[k] / r2_norm);
    let e = norm(&e_vec);
    let bound = e < 1.0;
    if !bound {
        return false;
    }
    let reference: [f64; 3] = if e > 1e-8 {
        core::array::from_fn(|k| e_vec[k] / e)
    } else {
        core::array::from_fn(|k| r2[k] / r2_norm)
    };
    let h_hat: [f64; 3] = core::array::from_fn(|k| h[k] / h_norm);
    let mean_anomaly = |r: &[f64; 3]| {
        let nu = atan2(dot(&cross(&reference, r), &h_hat), dot(&reference, r));
        let ea = 2.0 * atan2(sqrt(1.0 - e) * sin(nu / 2.0), sqrt(1.0 + e) * cos(nu / 2.0));
        ea - e * sin(ea)
    };
    let (m1, m2, m3) = (mean_anomaly(r1), mean_anomaly(r2), mean_anomaly(r3));
    let tof21 = rem_euclid(m2 - m1, 2.0 * PI) / n;
    let tof32 = rem_euclid(m3 - m2, 2.0 * PI) / n;
    abs(tof21 - dt21) <= TRIPLE_TIME_OF_FLIGHT_TOLERANCE * dt21
        && abs(tof32 - dt32) <= TRIPLE_TIME_OF_FLIGHT_TOLERANCE * dt32
}

/// Gibbs method: velocity at the middle of three coplanar positions
///
/// Exact for a two-body orbit, and accurate when the positions are well
/// separated. For three points on a conic with its focus at the origin,
/// N = p*D with p > 0, and D points along the orbit normal r1 x r2; if
/// either sign is wrong, as when a glitch puts r2 inside the chord from r1 to
/// r3, no such conic exists and the method returns nothing.
///
/// # Arguments
/// * `r1` - The first position \[km\]
/// * `r2` - The middle position \[km\]
/// * `r3` - The last position \[km\]
/// * `mu` - The gravitational parameter \[km^3/s^2\]
///
/// # Returns
/// * `Some(v2)` - The velocity at r2 \[km/s\]
/// * `None` - If the positions are degenerate (N or D is zero) or lie on no
///   conic about the origin (N . D or D . (r1 x r2) not positive)
///
/// # References
/// - [Fundamentals of Astrodynamics and Applications by Vallado et al](https://celestrak.org/software/vallado-sw.php), Algorithm 54
fn gibbs(r1: &[f64; 3], r2: &[f64; 3], r3: &[f64; 3], mu: f64) -> Option<[f64; 3]> {
    let (m1, m2, m3) = (norm(r1), norm(r2), norm(r3));
    let z12 = cross(r1, r2);
    let z23 = cross(r2, r3);
    let z31 = cross(r3, r1);
    let n: [f64; 3] = core::array::from_fn(|k| m1 * z23[k] + m2 * z31[k] + m3 * z12[k]);
    let d: [f64; 3] = core::array::from_fn(|k| z12[k] + z23[k] + z31[k]);
    let s: [f64; 3] =
        core::array::from_fn(|k| (m2 - m3) * r1[k] + (m3 - m1) * r2[k] + (m1 - m2) * r3[k]);
    let nd = norm(&n) * norm(&d);
    if nd == 0.0 || dot(&n, &d) <= 0.0 || dot(&d, &z12) <= 0.0 {
        return None;
    }
    let lg = sqrt(mu / nd);
    let b = cross(&d, r2);
    Some(core::array::from_fn(|k| lg / m2 * b[k] + lg * s[k]))
}

/// Herrick-Gibbs method: velocity at the middle of three close positions
///
/// A Taylor series in time, accurate for small separations, where Gibbs
/// loses precision.
///
/// # Arguments
/// * `r1` - The first position \[km\]
/// * `r2` - The middle position \[km\]
/// * `r3` - The last position \[km\]
/// * `dt21` - Time from the first to the middle position, positive \[s\]
/// * `dt32` - Time from the middle to the last position, positive \[s\]
/// * `mu` - The gravitational parameter \[km^3/s^2\]
///
/// # Returns
/// * `v2` - The velocity at r2 \[km/s\]
///
/// # References
/// - [Fundamentals of Astrodynamics and Applications by Vallado et al](https://celestrak.org/software/vallado-sw.php), Algorithm 55
fn herrick_gibbs(
    r1: &[f64; 3],
    r2: &[f64; 3],
    r3: &[f64; 3],
    dt21: f64,
    dt32: f64,
    mu: f64,
) -> [f64; 3] {
    let dt31 = dt21 + dt32;
    let cube = |r: &[f64; 3]| {
        let m = norm(r);
        m * m * m
    };
    let c1 = -dt32 * (1.0 / (dt21 * dt31) + mu / (12.0 * cube(r1)));
    let c2 = (dt32 - dt21) * (1.0 / (dt21 * dt32) + mu / (12.0 * cube(r2)));
    let c3 = dt21 * (1.0 / (dt32 * dt31) + mu / (12.0 * cube(r3)));
    core::array::from_fn(|k| c1 * r1[k] + c2 * r2[k] + c3 * r3[k])
}

/// SGP4 states at every observation time
///
/// # Arguments
/// * `sgp4` - The propagator, with its epoch at the fit epoch
/// * `observations` - The checked observations
///
/// # Returns
/// * `states` - The state at each observation time, in input order, or
///   `None` where SGP4 fails
fn propagated_states(sgp4: &Sgp4, observations: &[CheckedObservation]) -> Vec<Option<StateVector>> {
    observations
        .iter()
        .map(|obs| {
            let tau = minutes_since_epoch((sgp4.jd0, sgp4.jdfrac0), obs.time);
            sgp4_prop_delta(sgp4, tau).ok()
        })
        .collect()
}

/// Whether SGP4 succeeded at enough observation times for a finite median
///
/// The median of rho is infinite when SGP4 fails at the middle observation
/// once the scores are sorted, whatever the weights.
///
/// # Arguments
/// * `states` - The propagated states, `None` where SGP4 failed
///
/// # Returns
/// * `usable` - True if the median of rho over these states is finite
fn mostly_propagated(states: &[Option<StateVector>]) -> bool {
    let failed: Vec<f64> = states
        .iter()
        .map(|s| if s.is_some() { 0.0 } else { f64::INFINITY })
        .collect();
    median(&failed).is_finite()
}

/// Normalized residuals of every observation against propagated states
///
/// # Arguments
/// * `observations` - The checked observations
/// * `noise` - The noise factor of each observation, in the same order
/// * `states` - The propagated state at each observation time, `None` where
///   SGP4 failed
///
/// # Returns
/// * `scores` - rho_j for each observation, in input order; infinity where
///   SGP4 failed
///
/// # Panics
/// * If a noise factor's kind doesn't match its observation's measurement
fn state_scores(
    observations: &[CheckedObservation],
    noise: &[NoiseFactor],
    states: &[Option<StateVector>],
) -> Vec<f64> {
    observations
        .iter()
        .zip(noise)
        .zip(states)
        .map(|((obs, l), state)| match state {
            Some(state) => observation_score(&obs.measurement, l, state),
            None => f64::INFINITY,
        })
        .collect()
}

/// Normalized residual of one observation against a propagated state
///
/// # Arguments
/// * `measurement` - The checked measurement
/// * `l` - Its noise factor
/// * `state` - The propagated state at the observation time
///
/// # Returns
/// * `rho` - The normalized residual of observed minus computed; infinity if
///   it isn't finite, as from overflow with extreme values, so it can never
///   pass a cutoff test
///
/// # Panics
/// * If the noise factor's kind doesn't match the measurement
fn observation_score(
    measurement: &CheckedMeasurement,
    l: &NoiseFactor,
    state: &StateVector,
) -> f64 {
    let (y, rows) = observed_minus_computed(measurement, state);
    let rho = match (l, rows) {
        (NoiseFactor::State(l), 6) => normalized_residual(l, &y),
        (NoiseFactor::Position(l), 3) => normalized_residual(l, &[y[0], y[1], y[2]]),
        _ => panic!("a noise factor matches its measurement"),
    };
    if rho.is_finite() { rho } else { f64::INFINITY }
}

/// Whitened residual of one observation against a propagated state
///
/// L_j^-1 * y_j, with y_j observed minus computed: the observation's rows of
/// W^(1/2)*y in Eq. (9.5.4) of the math spec.
///
/// # Arguments
/// * `measurement` - The checked measurement
/// * `l` - Its noise factor
/// * `state` - The propagated state at the observation time
///
/// # Returns
/// * `(w, rows)` - The whitened residual in the first `rows` entries of `w`:
///   6 for a full state (position then velocity), 3 for a position
///
/// # Panics
/// * If the noise factor's kind doesn't match the measurement
fn whitened_residual(
    measurement: &CheckedMeasurement,
    l: &NoiseFactor,
    state: &StateVector,
) -> ([f64; 6], usize) {
    let (y, rows) = observed_minus_computed(measurement, state);
    match (l, rows) {
        (NoiseFactor::State(l), 6) => (solve_lower(l, &y), 6),
        (NoiseFactor::Position(l), 3) => {
            let w = solve_lower(l, &[y[0], y[1], y[2]]);
            ([w[0], w[1], w[2], 0.0, 0.0, 0.0], 3)
        }
        _ => panic!("a noise factor matches its measurement"),
    }
}

/// Observed minus computed for one observation
///
/// # Arguments
/// * `measurement` - The checked measurement
/// * `state` - The propagated state at the observation time
///
/// # Returns
/// * `(y, rows)` - The residual in the first `rows` entries of `y`: 6 for a
///   full state (position then velocity), 3 for a position
fn observed_minus_computed(
    measurement: &CheckedMeasurement,
    state: &StateVector,
) -> ([f64; 6], usize) {
    match measurement {
        CheckedMeasurement::State {
            position_km: position,
            velocity_km_per_s: velocity,
            ..
        } => {
            let y = core::array::from_fn(|k| {
                if k < 3 {
                    position[k] - state.position_km[k]
                } else {
                    velocity[k - 3] - state.velocity_km_per_s[k - 3]
                }
            });
            (y, 6)
        }
        CheckedMeasurement::Position {
            position_km: position,
            ..
        } => {
            let mut y = [0.0; 6];
            for k in 0..3 {
                y[k] = position[k] - state.position_km[k];
            }
            (y, 3)
        }
    }
}

/// Median of a list of values
///
/// The mean of the middle two for an even count. Infinities sort last, so a
/// few infinite values don't decide the median.
///
/// # Arguments
/// * `values` - The values, none NaN
///
/// # Returns
/// * `median` - The median, or infinity for an empty list
fn median(values: &[f64]) -> f64 {
    if values.is_empty() {
        return f64::INFINITY;
    }
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    let mid = sorted.len() / 2;
    if sorted.len() % 2 == 1 {
        sorted[mid]
    } else {
        0.5 * sorted[mid - 1] + 0.5 * sorted[mid]
    }
}

/// Index of the winning candidate
///
/// The lowest finite median rho wins; on an exact tie the source nearer the
/// epoch, then the earlier candidate, so results are reproducible.
///
/// # Arguments
/// * `ranking` - (median rho, source offset from the epoch) of each candidate
///
/// # Returns
/// * `Some(index)` - The winning candidate
/// * `None` - If no candidate has a finite median
fn best_candidate(ranking: &[(f64, f64)]) -> Option<usize> {
    ranking
        .iter()
        .enumerate()
        .filter(|(_, r)| r.0.is_finite())
        .min_by(|(_, a), (_, b)| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)))
        .map(|(index, _)| index)
}

/// Fixed data of the Levenberg-Marquardt runs from a starting guess
///
/// The guess's propagator has its epoch at the fit epoch, so the times of the
/// observations are measured from it.
///
/// # Arguments
/// * `observations` - The checked observations
/// * `guess` - The starting guess, which holds the noise factors
/// * `opts` - The fit options
///
/// # Returns
/// * `problem` - The fixed data of the fit
fn lm_problem<'a>(
    observations: &'a [CheckedObservation],
    guess: &'a StartingGuess,
    opts: &FitOptions,
) -> LmProblem<'a> {
    let epoch_jd = (guess.sgp4.jd0, guess.sgp4.jdfrac0);
    LmProblem {
        observations,
        noise: &guess.noise,
        taus: observations
            .iter()
            .map(|obs| minutes_since_epoch(epoch_jd, obs.time))
            .collect(),
        epoch: guess.sgp4.gp.epoch_datetime,
        retrograde_factor: guess.retrograde_factor,
        branches: guess.branches,
        bstar_center: guess.bstar,
        bstar_width: opts.bstar_prior_width,
        wgs: opts.wgs.unwrap_or(WGS72),
    }
}

/// Unknowns of the fit from elements and B*
///
/// # Arguments
/// * `elements` - The mean equinoctial elements, n the Kozai mean motion
/// * `bstar` - B* \[1/ER\]
///
/// # Returns
/// * `x` - (n, a_f, a_g, chi, psi, lambda, B*)
fn unknowns(elements: &EquinoctialElements, bstar: f64) -> [f64; UNKNOWNS] {
    let e = element_vector(elements);
    [e[0], e[1], e[2], e[3], e[4], e[5], bstar]
}

/// Element set for a point in the unknowns
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `x` - The unknowns
///
/// # Returns
/// * `Some(gp)` - The element set at the fit epoch
/// * `None` - If an unknown isn't finite
fn point_element_set(problem: &LmProblem, x: &[f64; UNKNOWNS]) -> Option<GenPerturbElementSet> {
    if x.iter().any(|c| !c.is_finite()) {
        return None;
    }
    let elements = vector_elements(&core::array::from_fn(|k| x[k]));
    Some(element_set(
        &elements,
        problem.retrograde_factor,
        x[BSTAR_INDEX],
        &problem.epoch,
    ))
}

/// Propagator for a point in the unknowns, with the held branches forced
///
/// SGP4 uses the run's branch choices wherever the point is, so the model is
/// smooth across the edges the run holds and finite differences may cross
/// them. Whether the point itself is on the held side is
/// [`on_held_side`].
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `x` - The unknowns
///
/// # Returns
/// * `Some(sgp4)` - SGP4 initialized from `x` at the fit epoch
/// * `None` - If an unknown isn't finite or SGP4 rejects the elements
fn held_propagator(problem: &LmProblem, x: &[f64; UNKNOWNS]) -> Option<Sgp4> {
    let gp = point_element_set(problem, x)?;
    init_sgp4_with_branches(&gp, Some(&problem.wgs), &problem.branches).ok()
}

/// Propagator for a point in the unknowns, with the branches its elements choose
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `x` - The unknowns
///
/// # Returns
/// * `Some(sgp4)` - SGP4 initialized from `x` at the fit epoch, as
///   [`init_sgp4`] does
/// * `None` - If an unknown isn't finite or SGP4 rejects the elements
fn natural_propagator(problem: &LmProblem, x: &[f64; UNKNOWNS]) -> Option<Sgp4> {
    let gp = point_element_set(problem, x)?;
    init_sgp4(&gp, Some(&problem.wgs)).ok()
}

/// Whether a point's elements choose the branches the run holds
///
/// Only live branches are compared ([`live_branches`]), so the forced model
/// and ordinary SGP4 agree at such a point.
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `x` - The unknowns
///
/// # Returns
/// * `on_side` - True if SGP4 initializes at `x` with the held live branches
fn on_held_side(problem: &LmProblem, x: &[f64; UNKNOWNS]) -> bool {
    natural_propagator(problem, x)
        .is_some_and(|s| live_branches(&s.branches) == live_branches(&problem.branches))
}

/// The branch choices that change the model
///
/// A choice that SGP4 doesn't read under the other choices is set to a fixed
/// value: simplified drag outside deep space only, the C3 terms only outside
/// deep space without simplified drag, the lunisolar RAAN rate only in deep
/// space, and the half day band only under half day resonance. Two element
/// sets with equal live branches use the same SGP4 formulas.
///
/// # Arguments
/// * `branches` - The branch choices
///
/// # Returns
/// * `live` - The choices, with those that don't change the model cleared
fn live_branches(branches: &Branches) -> Branches {
    let near = !branches.deep_space;
    let simplified = near && branches.simplified_drag;
    Branches {
        deep_space: branches.deep_space,
        whole_day_resonance: branches.whole_day_resonance,
        half_day_resonance: branches.half_day_resonance,
        simplified_drag: simplified,
        c3_terms: near && !simplified && branches.c3_terms,
        raan_rate: branches.deep_space && branches.raan_rate,
        half_day_band: if branches.half_day_resonance {
            branches.half_day_band
        } else {
            0
        },
    }
}

/// Whitened residuals and the B* prior row at a point
///
/// The vector b of Eq. (9.5.4) of the math spec: L_j^-1*(z_j - h_j(x)) for each
/// kept observation in the order given, then the prior row
/// (B*0 - B*)/sigma_B. Its squared norm is the cost J(x) of Eq. (9.5.1).
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `kept` - Input indices of the observations in the fit
/// * `x` - The unknowns
///
/// # Returns
/// * `Some(b)` - The residual vector, 3 or 6 rows per kept observation and
///   one prior row
/// * `None` - If [`held_propagator`] fails, SGP4 fails at a kept observation
///   time, or a residual isn't finite. The point needn't be on the held side;
///   the held branches are forced
fn whitened_residuals(
    problem: &LmProblem,
    kept: &[usize],
    x: &[f64; UNKNOWNS],
) -> Option<Vec<f64>> {
    let sgp4 = held_propagator(problem, x)?;
    let mut b = Vec::with_capacity(6 * kept.len() + 1);
    for &j in kept {
        let state = sgp4_prop_delta(&sgp4, problem.taus[j]).ok()?;
        let (w, rows) = whitened_residual(
            &problem.observations[j].measurement,
            &problem.noise[j],
            &state,
        );
        b.extend_from_slice(&w[..rows]);
    }
    b.push((problem.bstar_center - x[BSTAR_INDEX]) / problem.bstar_width);
    b.iter().all(|v| v.is_finite()).then_some(b)
}

/// Finite-difference steps for every unknown
///
/// Table 26 of the math spec: h_k = c*s_k from the current point. The scale
/// of n is min(|n|, 1/tau_max), so the phase step h_n*tau stays at most c on
/// long arcs; chi and psi have c_node times the node vector's length, held
/// between its floor and 1; a_f, a_g and lambda have scale 1; B* has
/// c_B*max(|B*|, B*_ref).
///
/// # Arguments
/// * `x` - The unknowns
/// * `tau_max` - The largest |tau_j| over the kept observations \[min\]
///
/// # Returns
/// * `h` - The step of each unknown, in its own units
fn difference_steps(x: &[f64; UNKNOWNS], tau_max: f64) -> [f64; UNKNOWNS] {
    let n_scale = if tau_max > 0.0 {
        abs(x[0]).min(1.0 / tau_max)
    } else {
        abs(x[0])
    };
    let bstar_scale = abs(x[BSTAR_INDEX]).max(BSTAR_STEP_SCALE);
    let node_scale = sqrt(x[3] * x[3] + x[4] * x[4]).clamp(NODE_STEP_FLOOR, 1.0);
    core::array::from_fn(|k| match k {
        0 => DIFFERENCE_STEP * n_scale,
        3 | 4 => DIFFERENCE_STEP_NODE * node_scale,
        BSTAR_INDEX => DIFFERENCE_STEP_BSTAR * bstar_scale,
        _ => DIFFERENCE_STEP,
    })
}

/// Jacobian of the whitened residuals by finite differences
///
/// Builds A of Eq. (9.5.4) of the math spec, A = -db/dx, one column per
/// unknown. Each column is a central difference with the held branches
/// forced, so a difference across an edge sees no jump; where SGP4 fails at
/// the point at -h or +h, the 3-point one-sided difference on the other side
/// is used instead, which keeps O(h^2) accuracy. The prior row is set
/// exactly: 1/sigma_B in the B* column and 0 elsewhere.
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `kept` - Input indices of the observations in the fit
/// * `x` - The current point, which evaluates
/// * `base` - The residuals b at `x`, from [`whitened_residuals`]
/// * `steps` - The step of each unknown, from [`difference_steps`]
///
/// # Returns
/// * `Some(a)` - The Jacobian, one row per entry of `base`
/// * `None` - If a column can't be evaluated on either side, or isn't finite
fn jacobian(
    problem: &LmProblem,
    kept: &[usize],
    x: &[f64; UNKNOWNS],
    base: &[f64],
    steps: &[f64; UNKNOWNS],
) -> Option<Vec<[f64; UNKNOWNS]>> {
    let mut a = alloc::vec![[0.0; UNKNOWNS]; base.len()];
    let prior = base.len() - 1;
    for k in 0..UNKNOWNS {
        let (column, _) = difference_column(problem, kept, x, base, k, steps[k], None)?;
        for (row, value) in a[..prior].iter_mut().zip(&column) {
            row[k] = *value;
        }
    }
    a[prior][BSTAR_INDEX] = 1.0 / problem.bstar_width;
    Some(a)
}

/// One column of the Jacobian by finite differences
///
/// Column k of A = -db/dx. The step is first rounded so that x_k + h is
/// exact, so the differences divide by the step actually taken. Without a
/// forced direction the central difference is used, falling back to the
/// 3-point one-sided difference on the side that evaluates. The data rows of
/// the result are meaningful; its prior row is not used.
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `kept` - Input indices of the observations in the fit
/// * `x` - The current point, which evaluates
/// * `base` - The residuals b at `x`
/// * `k` - The unknown to differentiate by
/// * `h` - Its step, positive
/// * `forced` - A direction to use, for testing; `None` chooses as above
///
/// # Returns
/// * `Some((column, direction))` - The column, one entry per entry of `base`,
///   and the difference used
/// * `None` - If neither side can be evaluated, the forced direction can't,
///   or the column isn't finite
fn difference_column(
    problem: &LmProblem,
    kept: &[usize],
    x: &[f64; UNKNOWNS],
    base: &[f64],
    k: usize,
    h: f64,
    forced: Option<Difference>,
) -> Option<(Vec<f64>, Difference)> {
    let h = (x[k] + h) - x[k];
    let at = |offset: f64| {
        let mut xp = *x;
        xp[k] += offset * h;
        whitened_residuals(problem, kept, &xp)
    };

    // A = -db/dx: central (b(-h) - b(+h))/2h; forward
    // (3*b(0) - 4*b(+h) + b(+2h))/2h; backward the mirror image
    let central = |minus: &[f64], plus: &[f64]| -> Vec<f64> {
        minus
            .iter()
            .zip(plus)
            .map(|(m, p)| (m - p) / (2.0 * h))
            .collect()
    };
    let one_sided = |near: &[f64], far: &[f64], sign: f64| -> Vec<f64> {
        base.iter()
            .zip(near)
            .zip(far)
            .map(|((b0, b1), b2)| sign * (3.0 * b0 - 4.0 * b1 + b2) / (2.0 * h))
            .collect()
    };
    // A side already evaluated is passed in rather than evaluated again
    let forward = |near: Option<Vec<f64>>| {
        let near = near.or_else(|| at(1.0))?;
        Some((one_sided(&near, &at(2.0)?, 1.0), Difference::Forward))
    };
    let backward = |near: Option<Vec<f64>>| {
        let near = near.or_else(|| at(-1.0))?;
        Some((one_sided(&near, &at(-2.0)?, -1.0), Difference::Backward))
    };

    let result = match forced {
        Some(Difference::Central) => Some((central(&at(-1.0)?, &at(1.0)?), Difference::Central)),
        Some(Difference::Forward) => forward(None),
        Some(Difference::Backward) => backward(None),
        None => match (at(-1.0), at(1.0)) {
            (Some(minus), Some(plus)) => Some((central(&minus, &plus), Difference::Central)),
            (None, Some(plus)) => forward(Some(plus)),
            (Some(minus), None) => backward(Some(minus)),
            (None, None) => None,
        },
    }?;
    result.0.iter().all(|v| v.is_finite()).then_some(result)
}

/// Linearize the least-squares problem at one iterate
///
/// Eqs. (9.5.6) and (9.6.1)-(9.6.2) of the math spec. Each column of A is scaled
/// to unit norm (a zero column keeps D_kk = 1, so no NaN enters the factorization),
/// the scaled A~ and b are reduced by Householder QR to the 7 x 7 R, and R is
/// factored by SVD. A~^T*A~ is never formed.
///
/// # Arguments
/// * `a` - The Jacobian A, one row per entry of `b`; overwritten
/// * `b` - The residuals at the iterate
///
/// # Returns
/// * `lin` - The factors, the projected right-hand side, the scaled gradient
///   and the column scales
fn linearize(a: &mut [[f64; UNKNOWNS]], b: &[f64]) -> Linearization {
    let mut scale = [0.0; UNKNOWNS];
    for (k, d) in scale.iter_mut().enumerate() {
        let norm = sqrt(a.iter().map(|row| row[k] * row[k]).sum());
        *d = if norm > 0.0 { norm } else { 1.0 };
    }
    for row in a.iter_mut() {
        for (v, d) in row.iter_mut().zip(&scale) {
            *v /= d;
        }
    }
    let mut rhs = b.to_vec();
    let qr = householder_qr(a, &mut rhs);
    let svd = jacobi_svd(&qr.r);
    let c = svd_project(&svd, &qr.qtb);

    // g~ = V*S*c
    let gradient = core::array::from_fn(|i| {
        (0..UNKNOWNS)
            .map(|j| svd.v[i][j] * svd.sigma[j] * c[j])
            .sum()
    });
    Linearization {
        svd,
        c,
        gradient,
        scale,
    }
}

/// Whether the scaled Jacobian determines every unknown
///
/// # Arguments
/// * `lin` - The linearization
///
/// # Returns
/// * `full_rank` - True if sigma_min/sigma_max is at least [`RANK_TOLERANCE`]
fn full_rank(lin: &Linearization) -> bool {
    // Written as a positive test so a NaN singular value counts as deficient
    lin.svd.sigma[UNKNOWNS - 1] >= RANK_TOLERANCE * lin.svd.sigma[0]
}

/// Step test of Eq. (9.6.7) of the math spec
///
/// The Gauss-Newton step's squared Mahalanobis length, sum of c_i^2, must be
/// at most [`step_threshold`]. It fails when the Jacobian is rank deficient,
/// and when the cost isn't finite, since inf <= inf would pass.
///
/// # Arguments
/// * `lin` - The linearization at the iterate
/// * `cost` - The cost J at the iterate
/// * `rows` - The number of rows of b, the prior row included
/// * `tolerance` - The `tolerance` option
///
/// # Returns
/// * `converged` - True if the iterate passes the test
fn step_converged(lin: &Linearization, cost: f64, rows: usize, tolerance: f64) -> bool {
    if !full_rank(lin) || !cost.is_finite() {
        return false;
    }
    let length_sq: f64 = lin.c.iter().map(|c| c * c).sum();
    length_sq <= step_threshold(cost, rows, tolerance)
}

/// Largest squared step length that passes the step test
///
/// max(tolerance^2 * J/max(rows - p, 1), rows * s^2_floor,
/// 2 * s_eval * sqrt(rows * J)), where rows counts the data rows and the
/// prior row. J/max(rows - p, 1) estimates the variance factor, so the first
/// term measures the step against the scaled covariance. The floor is per
/// row, because the roundoff a noise-free fit stops at is smooth in time and
/// the step it leaves grows with the rows ([`CONVERGENCE_FLOOR`]). The last
/// term is the roundoff in J ([`RESIDUAL_ROUNDOFF`]). It decides once the
/// RMS whitened residual is below 2e-5 * rows, 17 m for a day of states
/// every 10 minutes.
///
/// # Arguments
/// * `cost` - The cost J at the iterate
/// * `rows` - The number of rows of b, the prior row included
/// * `tolerance` - The `tolerance` option
///
/// # Returns
/// * `threshold` - The bound on the squared step length
fn step_threshold(cost: f64, rows: usize, tolerance: f64) -> f64 {
    let dof = rows.saturating_sub(UNKNOWNS).max(1) as f64;
    let roundoff = 2.0 * RESIDUAL_ROUNDOFF * sqrt(rows as f64 * cost);
    (tolerance * tolerance * cost / dof)
        .max(rows as f64 * CONVERGENCE_FLOOR)
        .max(roundoff)
}

/// Damping after an accepted step, by Nielsen's rule
///
/// mu * max(1/3, 1 - (2r - 1)^3), floored at the smallest positive double so
/// that a run of good steps can't drive it to 0, from which rejected steps
/// could never raise it.
///
/// # Arguments
/// * `mu` - The damping of the accepted step
/// * `gain` - Its gain ratio r, above 0
///
/// # Returns
/// * `mu` - The new damping
///
/// # References
/// - [H. B. Nielsen, "Damping Parameter in Marquardt's Method," IMM-REP-1999-05, Informatics and Mathematical Modelling, Technical University of Denmark, 1999](https://www2.imm.dtu.dk/pubdb/pubs/648-full.html)
fn damping_after_accept(mu: f64, gain: f64) -> f64 {
    let t = 2.0 * gain - 1.0;
    (mu * (1.0 - t * t * t).max(1.0 / 3.0)).max(f64::MIN_POSITIVE)
}

/// Levenberg-Marquardt fit of the unknowns to the kept observations
///
/// Sections 9.5-9.7 of the math spec, holding the branch choices of
/// `problem`. Each iteration builds the Jacobian at the current point with
/// the held branches forced, linearizes, and first tests the Gauss-Newton
/// step (Eq. 9.6.7); if it passes, the run has converged at the current
/// point. Otherwise damped steps from the same factors are tried, with mu
/// raised by nu (which doubles) after each rejection, until one lowers the
/// cost: a step is accepted if its gain ratio r, the actual over the
/// predicted reduction, is positive. A trial point SGP4 can't evaluate is
/// rejected like any other, as is a step whose predicted reduction isn't
/// positive. mu starts at `initial_damping` and nu at 2 in every run.
///
/// A trial point whose elements choose other live branches crossed at least
/// one edge. The step is cut where it crosses the first of them, the cut
/// point is put on that edge's target, a hair on the run's side, and it is
/// tested by the gain ratio like any step; if it is accepted, the edge
/// becomes active, up to [`MAX_ACTIVE_EDGES`]. Where the point is already on
/// the edge and there is no room to move toward it, the edge becomes active
/// at once, the step test along it is applied, and the same damping is
/// tried along it. An edge whose gradient depends on the active ones is not
/// activated. With active edges, each step holds every edge function at its
/// target ([`edge_step`]), and a trial point left in the interior by a
/// curved edge is moved back to it, so the run slides along the edge; a
/// point closer to an active edge than a quarter of its target is first
/// moved back to it, without the gain test. An edge is released, one per
/// iteration, when its multiplier says the undamped constrained step would
/// leave it into the run's side, and at once when it stops changing the
/// model. With active edges, the step test uses the step along the edges
/// ([`tangent_converged`]).
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `kept` - Input indices of the observations in the fit
/// * `x0` - The starting point
/// * `opts` - The fit options, for the iteration cap, tolerance and damping
///
/// # Returns
/// * `run` - The last accepted point, its cost, the Jacobian builds, the
///   edges it is held against and the reason the run stopped. `StartFailed`
///   if the starting point doesn't choose the held branches, SGP4 can't
///   evaluate it, or its cost isn't finite
fn levenberg_marquardt(
    problem: &LmProblem,
    kept: &[usize],
    x0: &[f64; UNKNOWNS],
    opts: &FitOptions,
) -> LmRun {
    lm_loop(problem, kept, x0, opts, false)
}

/// Levenberg-Marquardt, optionally stopping when the optimum is across an edge
///
/// [`levenberg_marquardt`], except that with `stop_across` the run stops
/// with [`LmStatus::Across`] at an iterate on its active edges, after the
/// step test along them fails and no edge is released, if the undamped
/// Gauss-Newton step is predicted to lower the cost by more than the
/// undamped step along the edges by more than the tie margin
/// ([`tie_margin`]). The edges then hold back a step the data wants by more
/// than a tie, so the optimum is across them, and sliding along a curved
/// edge to its constrained optimum can take many iterations that the run
/// across makes unnecessary.
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `kept` - Input indices of the observations in the fit
/// * `x0` - The starting point
/// * `opts` - The fit options, for the iteration cap, tolerance and damping
/// * `stop_across` - True to stop when the optimum is across the edges
///
/// # Returns
/// * `run` - As for [`levenberg_marquardt`], or `Across` with its
///   linearization and slide floor
fn lm_loop(
    problem: &LmProblem,
    kept: &[usize],
    x0: &[f64; UNKNOWNS],
    opts: &FitOptions,
    stop_across: bool,
) -> LmRun {
    let (mut run, start) = start_run(problem, kept, x0);
    let Some(mut b) = start else {
        return run;
    };
    let tau_max = kept_tau_max(problem, kept);

    let mut mu = opts.initial_damping;
    let mut nu = 2.0;
    'iterations: loop {
        if run.iterations == opts.max_iterations {
            run.status = LmStatus::IterationLimit;
            return run;
        }
        run.iterations += 1;
        let steps = difference_steps(&run.x, tau_max);
        let (Some(mut a), Some(here)) = (
            jacobian(problem, kept, &run.x, &b, &steps),
            natural_propagator(problem, &run.x),
        ) else {
            run.status = LmStatus::JacobianFailed;
            return run;
        };
        let lin = linearize(&mut a, &b);

        // Edges that no longer change the model, then one the step leaves
        run.active.retain(|held| edge_live(&here, held.edge));
        let Some(mut rows) = edge_rows(problem, &here, &run.x, &steps, &lin.scale, &run.active)
        else {
            run.status = LmStatus::JacobianFailed;
            run.linearization = Some(lin);
            return run;
        };
        let mut solve = edge_solve(&lin, &rows);
        if full_rank(&lin)
            && let Some(sv) = &solve
            && let Some(i) = edge_to_release(&lin, sv, &rows, &run.active)
        {
            run.active.remove(i);
            rows.remove(i);
            solve = edge_solve(&lin, &rows);
        }

        // Move back to the target of an edge held too closely; if that
        // can't be done here, the constrained step's own move does it
        if too_close(&rows, &run.active)
            && let Some((x, restored)) =
                restore_offsets(problem, kept, &run.x, &rows, &run.active, &lin.scale)
        {
            run.x = x;
            run.cost = sum_of_squares(&restored);
            b = restored;
            continue;
        }
        if !rows.is_empty() && solve.is_none() {
            // Dependent gradients: fall back to unconstrained steps
            run.active.clear();
            rows.clear();
        }

        // Step test, along the active edges if there are any
        if full_rank(&lin) {
            let passed = match &solve {
                None => step_converged(&lin, run.cost, b.len(), opts.tolerance),
                Some(sv) => tangent_converged(sv, &rows, run.cost, b.len(), opts.tolerance),
            };
            if passed {
                run.status = LmStatus::Converged;
                run.linearization = Some(lin);
                return run;
            }
        }

        // Stop on the edges if the optimum is across them
        if stop_across
            && full_rank(&lin)
            && rows.iter().all(row_on_edge)
            && let Some(sv) = &solve
            && let Some((_, held)) = edge_step(&lin, Some(sv), 0.0)
        {
            let free: f64 = lin.c.iter().map(|c| c * c).sum();
            if free - held > tie_margin(run.cost, b.len()) {
                run.status = LmStatus::Across;
                run.slide_floor = Some(run.cost - held);
                run.linearization = Some(lin);
                return run;
            }
        }

        // Damped steps from the same factors until one lowers the cost
        loop {
            if mu > opts.max_damping {
                run.status = LmStatus::DampingLimit;
                run.linearization = Some(lin);
                return run;
            }
            if let Some((delta, predicted)) = edge_step(&lin, solve.as_ref(), mu)
                && is_positive(predicted)
            {
                let trial: [f64; UNKNOWNS] =
                    core::array::from_fn(|k| run.x[k] + delta[k] / lin.scale[k]);
                match evaluate_trial(problem, kept, trial, &rows, &run.active, &lin.scale) {
                    Trial::Evaluated(x, trial_b) => {
                        let trial_cost = sum_of_squares(&trial_b);
                        let gain = (run.cost - trial_cost) / predicted;
                        if trial_cost.is_finite() && gain > 0.0 {
                            run.x = x;
                            run.cost = trial_cost;
                            b = trial_b;
                            mu = damping_after_accept(mu, gain);
                            nu = 2.0;
                            continue 'iterations;
                        }
                    }
                    Trial::Crossed(there, x_trial) => {
                        let blocking = first_crossed(&here, &there, &run.active);
                        if let Some((edge, side, fraction)) = blocking
                            && run.active.len() < MAX_ACTIVE_EDGES
                        {
                            let added = ActiveEdge { edge, side };
                            let mut proposed = run.active.clone();
                            proposed.push(added);
                            let new_rows = edge_row(
                                problem, &here, &run.x, &steps, &lin.scale, added,
                            )
                            .map(|row| {
                                let mut new_rows = rows.clone();
                                new_rows.push(row);
                                new_rows
                            });
                            let new_solve = new_rows.as_ref().and_then(|r| edge_solve(&lin, r));
                            if let (Some(new_rows), Some(new_solve)) = (new_rows, new_solve) {
                                match blocked_step(
                                    problem, kept, &lin, &run.x, &x_trial, fraction, &new_rows,
                                    &proposed, &new_solve,
                                ) {
                                    Blocked::Moved(x, cut_b, cut_predicted) => {
                                        let cut_cost = sum_of_squares(&cut_b);
                                        let gain = (run.cost - cut_cost) / cut_predicted;
                                        if cut_cost.is_finite() && gain > 0.0 {
                                            run.x = x;
                                            run.cost = cut_cost;
                                            b = cut_b;
                                            run.active = proposed;
                                            mu = damping_after_accept(mu, gain);
                                            nu = 2.0;
                                            continue 'iterations;
                                        }
                                    }
                                    Blocked::AtEdge => {
                                        // No room to move toward it: hold the
                                        // edge, test the step along it, and
                                        // try the same damping along it
                                        run.active = proposed;
                                        rows = new_rows;
                                        if too_close(&rows, &run.active)
                                            && let Some((x, restored)) = restore_offsets(
                                                problem,
                                                kept,
                                                &run.x,
                                                &rows,
                                                &run.active,
                                                &lin.scale,
                                            )
                                        {
                                            run.x = x;
                                            run.cost = sum_of_squares(&restored);
                                            b = restored;
                                            continue 'iterations;
                                        }
                                        if full_rank(&lin)
                                            && tangent_converged(
                                                &new_solve,
                                                &rows,
                                                run.cost,
                                                b.len(),
                                                opts.tolerance,
                                            )
                                        {
                                            run.status = LmStatus::Converged;
                                            run.linearization = Some(lin);
                                            return run;
                                        }
                                        solve = Some(new_solve);
                                        continue;
                                    }
                                    Blocked::Failed => {}
                                }
                            }
                        }
                    }
                    Trial::Failed => {}
                }
            }
            mu *= nu;
            nu *= 2.0;
        }
    }
}

/// The starting point of a Levenberg-Marquardt run
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `kept` - Input indices of the observations in the fit
/// * `x0` - The starting point
///
/// # Returns
/// * `(run, b)` - The run at `x0` with no builds and status `StartFailed`,
///   and the whitened residuals there. `b` is `None`, and the cost infinite,
///   if `x0` doesn't choose the held branches, SGP4 can't evaluate it, or its
///   cost isn't finite
fn start_run(
    problem: &LmProblem,
    kept: &[usize],
    x0: &[f64; UNKNOWNS],
) -> (LmRun, Option<Vec<f64>>) {
    let mut run = LmRun {
        x: *x0,
        cost: f64::INFINITY,
        iterations: 0,
        status: LmStatus::StartFailed,
        active: Vec::new(),
        linearization: None,
        slide_floor: None,
    };
    if !on_held_side(problem, x0) {
        return (run, None);
    }
    let Some(b) = whitened_residuals(problem, kept, x0) else {
        return (run, None);
    };
    let cost = sum_of_squares(&b);
    if !cost.is_finite() {
        return (run, None);
    }
    run.cost = cost;
    (run, Some(b))
}

/// Evaluate a trial point of a Levenberg-Marquardt run
///
/// The point is first moved back onto the targets of the active edges, then
/// checked against the held branches.
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `kept` - Input indices of the observations in the fit
/// * `trial` - The trial point
/// * `rows` - The active edges linearized at the current point
/// * `active` - The active edges
/// * `scale` - The column scales of the linearization
///
/// # Returns
/// * `trial` - The outcome
fn evaluate_trial(
    problem: &LmProblem,
    kept: &[usize],
    trial: [f64; UNKNOWNS],
    rows: &[EdgeRow],
    active: &[ActiveEdge],
    scale: &[f64; UNKNOWNS],
) -> Trial {
    let Some(x) = pull_onto_edges(problem, trial, rows, active, scale) else {
        return Trial::Failed;
    };
    let Some(there) = natural_propagator(problem, &x) else {
        return Trial::Failed;
    };
    if live_branches(&there.branches) != live_branches(&problem.branches) {
        return Trial::Crossed(Box::new(there), x);
    }
    match whitened_residuals(problem, kept, &x) {
        Some(b) => Trial::Evaluated(x, b),
        None => Trial::Failed,
    }
}

/// The step to a newly blocking edge
///
/// The trial step from x is cut at the fraction where it crosses the edge,
/// and the cut point is put on the targets of the active edges and the new
/// one. Its predicted reduction is that of its own displacement, so it is
/// tested by the gain ratio like any step, and it shrinks with the damping.
/// A step blocked within [`EDGE_BLOCK_FRACTION`] of its length, or whose cut
/// point predicts no reduction, has no room to move toward the edge; then
/// the run holds the edge and slides along it in the same iteration, which
/// also keeps a release and a re-block from alternating without progress.
/// It does so only if x is on the edge (within [`EDGE_HOLD_LIMIT`] of its
/// target) or the move onto the targets predicts a reduction: every held
/// step includes that move, undamped, so if it went uphill no damping could
/// make a held step pass. Otherwise the step fails, and the damping
/// shortens it.
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `kept` - Input indices of the observations in the fit
/// * `lin` - The linearization at x
/// * `x` - The current point
/// * `trial` - The trial point that crossed the edge
/// * `fraction` - Where along the step from x to `trial` it crosses, 0 to 1
/// * `rows` - The active edges and the new one last, linearized at x
/// * `active` - The active edges and the new one
/// * `solve` - The constrained factors of `rows`
///
/// # Returns
/// * `blocked` - The outcome
#[allow(clippy::too_many_arguments)]
fn blocked_step(
    problem: &LmProblem,
    kept: &[usize],
    lin: &Linearization,
    x: &[f64; UNKNOWNS],
    trial: &[f64; UNKNOWNS],
    fraction: f64,
    rows: &[EdgeRow],
    active: &[ActiveEdge],
    solve: &EdgeSolve,
) -> Blocked {
    let no_room = if rows.last().is_some_and(row_on_edge)
        || is_positive(model_reduction(lin, &solve.move_p))
    {
        Blocked::AtEdge
    } else {
        Blocked::Failed
    };
    if fraction < EDGE_BLOCK_FRACTION {
        return no_room;
    }
    let cut: [f64; UNKNOWNS] = core::array::from_fn(|k| x[k] + fraction * (trial[k] - x[k]));
    let Some(moved) = pull_onto_edges(problem, cut, rows, active, &lin.scale) else {
        return Blocked::Failed;
    };
    let delta: [f64; UNKNOWNS] = core::array::from_fn(|k| (moved[k] - x[k]) * lin.scale[k]);
    let predicted = model_reduction(lin, &delta);
    if !is_positive(predicted) {
        return no_room;
    }
    if !on_held_side(problem, &moved) {
        return Blocked::Failed;
    }
    match whitened_residuals(problem, kept, &moved) {
        Some(b) => Blocked::Moved(moved, b, predicted),
        None => Blocked::Failed,
    }
}

/// Edge function value at a propagator
///
/// A smooth function of the elements whose sign gives the side of the edge
/// (except exactly on it, see [`edge_side`]), from the same Brouwer
/// quantities SGP4 tests. It doesn't depend on the branch choices, so a
/// propagator with forced branches gives the same value.
///
/// # Arguments
/// * `sgp4` - The propagator
/// * `edge` - The edge
///
/// # Returns
/// * `g` - The edge function value: period \[min\], Brouwer n \[rad/min\],
///   perigee height \[km\], e, or inclination \[rad\], relative to the edge
fn edge_value(sgp4: &Sgp4, edge: Edge) -> f64 {
    let b = &sgp4.brouwer0;
    match edge {
        Edge::DeepSpace => b.period - DEEP_SPACE_PERIOD,
        Edge::WholeDayLow => b.n - WHOLE_DAY_N.0,
        Edge::WholeDayHigh => WHOLE_DAY_N.1 - b.n,
        Edge::HalfDayLow => b.n - HALF_DAY_N.0,
        Edge::HalfDayHigh => HALF_DAY_N.1 - b.n,
        Edge::HalfDayEccentricity => b.e - HALF_DAY_E,
        Edge::SimplifiedDrag => sgp4.atm_params.hp - SIMPLIFIED_DRAG_HP,
        Edge::C3 => b.e - C3_E,
        Edge::RaanRateLow => b.i - deg2rad(RAAN_RATE_I),
        Edge::RaanRateHigh => PI - deg2rad(RAAN_RATE_I) - b.i,
        Edge::HalfDayBand(k) => b.e - HALF_DAY_BAND_E[k],
    }
}

/// Side of an edge a propagator's elements are on
///
/// The sign of [`edge_value`], with a value of exactly 0 put on the side SGP4
/// puts it: the strict tests (C3 at e > 1e-4, the first half day band at
/// e > 0.65, the whole day window) leave it on the negative side, the others
/// on the positive side.
///
/// # Arguments
/// * `sgp4` - The propagator
/// * `edge` - The edge
///
/// # Returns
/// * `side` - +1.0 or -1.0
fn edge_side(sgp4: &Sgp4, edge: Edge) -> f64 {
    let g = edge_value(sgp4, edge);
    if g > 0.0 {
        1.0
    } else if g < 0.0 {
        -1.0
    } else {
        match edge {
            Edge::C3 | Edge::HalfDayBand(0) | Edge::WholeDayLow | Edge::WholeDayHigh => -1.0,
            _ => 1.0,
        }
    }
}

/// Size of the quantity an edge tests, for its floating-point floor
///
/// # Arguments
/// * `edge` - The edge
///
/// # Returns
/// * `scale` - The magnitude of the edge's threshold
fn edge_scale(edge: Edge) -> f64 {
    match edge {
        Edge::DeepSpace => DEEP_SPACE_PERIOD,
        Edge::WholeDayLow => WHOLE_DAY_N.0,
        Edge::WholeDayHigh => WHOLE_DAY_N.1,
        Edge::HalfDayLow => HALF_DAY_N.0,
        Edge::HalfDayHigh => HALF_DAY_N.1,
        Edge::HalfDayEccentricity => HALF_DAY_E,
        Edge::SimplifiedDrag => SIMPLIFIED_DRAG_HP,
        Edge::C3 => C3_E,
        Edge::RaanRateLow | Edge::RaanRateHigh => PI,
        Edge::HalfDayBand(k) => HALF_DAY_BAND_E[k],
    }
}

/// Whether crossing an edge changes the model at a point
///
/// # Arguments
/// * `sgp4` - The propagator of the point, with the branches its elements
///   choose
/// * `edge` - The edge
///
/// # Returns
/// * `live` - True if the branch on the other side uses other formulas
fn edge_live(sgp4: &Sgp4, edge: Edge) -> bool {
    let branches = &sgp4.branches;
    let near = !branches.deep_space;
    match edge {
        Edge::DeepSpace | Edge::WholeDayLow | Edge::WholeDayHigh => true,
        Edge::HalfDayLow | Edge::HalfDayHigh => sgp4.brouwer0.e >= HALF_DAY_E,
        Edge::HalfDayEccentricity => (HALF_DAY_N.0..=HALF_DAY_N.1).contains(&sgp4.brouwer0.n),
        Edge::SimplifiedDrag => near,
        Edge::C3 => near && !branches.simplified_drag,
        Edge::RaanRateLow | Edge::RaanRateHigh => branches.deep_space,
        Edge::HalfDayBand(_) => branches.half_day_resonance,
    }
}

/// The first live edge a step crosses
///
/// Among the live edges not already active whose side differs between the
/// two points, the one the straight line between them crosses first, by
/// linear interpolation of the edge functions.
///
/// # Arguments
/// * `here` - The propagator of the current point
/// * `there` - The propagator of the trial point
/// * `active` - The edges already active
///
/// # Returns
/// * `Some((edge, side, fraction))` - The edge, the current point's side and
///   the fraction of the step where it is crossed, 0 to 1
/// * `None` - If no such edge changed side
fn first_crossed(here: &Sgp4, there: &Sgp4, active: &[ActiveEdge]) -> Option<(Edge, f64, f64)> {
    EDGES
        .iter()
        .filter(|&&edge| {
            edge_live(here, edge)
                && !active.iter().any(|a| a.edge == edge)
                && edge_side(here, edge) != edge_side(there, edge)
        })
        .map(|&edge| {
            let (g0, g1) = (edge_value(here, edge), edge_value(there, edge));
            let fraction = if g0 == g1 { 0.0 } else { g0 / (g0 - g1) };
            (edge, edge_side(here, edge), fraction.clamp(0.0, 1.0))
        })
        .min_by(|p, q| p.2.total_cmp(&q.2))
}

/// Gradient of an edge function in the column-scaled unknowns
///
/// Central differences with the steps of the Jacobian, falling back to the
/// 3-point one-sided difference where SGP4 fails on one side; the edge
/// function has no jump, so the differences may cross the edge. No edge
/// function depends on lambda or B*, so those entries are 0.
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `x` - The point
/// * `g0` - The edge function at the point
/// * `steps` - The finite-difference steps, from [`difference_steps`]
/// * `scale` - The column scales of the linearization
/// * `edge` - The edge
///
/// # Returns
/// * `Some(gradient)` - dg/dy, with y = D*x
/// * `None` - If SGP4 fails on both sides of a step
fn edge_gradient(
    problem: &LmProblem,
    x: &[f64; UNKNOWNS],
    g0: f64,
    steps: &[f64; UNKNOWNS],
    scale: &[f64; UNKNOWNS],
    edge: Edge,
) -> Option<[f64; UNKNOWNS]> {
    let mut gradient = [0.0; UNKNOWNS];
    // n, a_f, a_g, chi and psi; lambda and B* don't enter any edge function
    for k in 0..5 {
        let h = (x[k] + steps[k]) - x[k];
        let at = |offset: f64| {
            let mut xp = *x;
            xp[k] += offset * h;
            held_propagator(problem, &xp).map(|s| edge_value(&s, edge))
        };
        let derivative = match (at(-1.0), at(1.0)) {
            (Some(minus), Some(plus)) => (plus - minus) / (2.0 * h),
            (None, Some(plus)) => (-3.0 * g0 + 4.0 * plus - at(2.0)?) / (2.0 * h),
            (Some(minus), None) => (3.0 * g0 - 4.0 * minus + at(-2.0)?) / (2.0 * h),
            (None, None) => return None,
        };
        gradient[k] = derivative / scale[k];
    }
    gradient.iter().all(|g| g.is_finite()).then_some(gradient)
}

/// Linearize one edge at a point
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `here` - A propagator of the point, with any branch choices, since the
///   edge function doesn't depend on them
/// * `x` - The point
/// * `steps` - The finite-difference steps, from [`difference_steps`]
/// * `scale` - The column scales of the linearization
/// * `held` - The edge and the run's side of it
///
/// # Returns
/// * `Some(row)` - The edge's row. Its target is [`EDGE_OFFSET`] along the
///   gradient on the run's side, and at least 16 ulps of the edge's
///   threshold, so it stays representable when the column scales are large
///   (dense multi-day data)
/// * `None` - If SGP4 fails at a difference point
fn edge_row(
    problem: &LmProblem,
    here: &Sgp4,
    x: &[f64; UNKNOWNS],
    steps: &[f64; UNKNOWNS],
    scale: &[f64; UNKNOWNS],
    held: ActiveEdge,
) -> Option<EdgeRow> {
    let value = edge_value(here, held.edge);
    let gradient = edge_gradient(problem, x, value, steps, scale, held.edge)?;
    let offset = (EDGE_OFFSET * sqrt(dot_unknowns(&gradient, &gradient)))
        .max(16.0 * f64::EPSILON * edge_scale(held.edge));
    Some(EdgeRow {
        gradient,
        value,
        target: held.side * offset,
    })
}

/// Linearize the active edges at a point
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `here` - A propagator of the point, with any branch choices
/// * `x` - The point
/// * `steps` - The finite-difference steps, from [`difference_steps`]
/// * `scale` - The column scales of the linearization
/// * `active` - The active edges
///
/// # Returns
/// * `Some(rows)` - One row per active edge, from [`edge_row`]
/// * `None` - If SGP4 fails at a difference point
fn edge_rows(
    problem: &LmProblem,
    here: &Sgp4,
    x: &[f64; UNKNOWNS],
    steps: &[f64; UNKNOWNS],
    scale: &[f64; UNKNOWNS],
    active: &[ActiveEdge],
) -> Option<Vec<EdgeRow>> {
    active
        .iter()
        .map(|&held| edge_row(problem, here, x, steps, scale, held))
        .collect()
}

/// Orthonormal basis of the edge gradients and the move onto the targets
///
/// Modified Gram-Schmidt on the gradients, G = Q*R, then the minimum-norm move
/// delta_p with g_i^T*delta_p = d_i for every edge.
///
/// # Arguments
/// * `rows` - The active edges, at most [`MAX_ACTIVE_EDGES`]
/// * `d` - The change wanted in each edge function
///
/// # Returns
/// * `Some((q, r, delta_p))` - The basis vectors, the triangle R and the move
/// * `None` - If the gradients are linearly dependent or there are too many
#[allow(clippy::type_complexity)]
fn edge_basis(
    rows: &[EdgeRow],
    d: &[f64],
) -> Option<(
    Vec<[f64; UNKNOWNS]>,
    [[f64; MAX_ACTIVE_EDGES]; MAX_ACTIVE_EDGES],
    [f64; UNKNOWNS],
)> {
    if rows.len() > MAX_ACTIVE_EDGES {
        return None;
    }
    let mut q: Vec<[f64; UNKNOWNS]> = Vec::with_capacity(rows.len());
    let mut r = [[0.0; MAX_ACTIVE_EDGES]; MAX_ACTIVE_EDGES];
    for (j, row) in rows.iter().enumerate() {
        let mut w = row.gradient;
        for (l, ql) in q.iter().enumerate() {
            let c = dot_unknowns(ql, &w);
            r[l][j] = c;
            for (wt, qt) in w.iter_mut().zip(ql) {
                *wt -= c * qt;
            }
        }
        let length = sqrt(dot_unknowns(&w, &w));
        // A NaN length counts as dependent
        if length.is_nan() || length <= 1e-9 * sqrt(dot_unknowns(&row.gradient, &row.gradient)) {
            return None;
        }
        r[j][j] = length;
        q.push(core::array::from_fn(|t| w[t] / length));
    }

    // G = Q*R, so G^T*delta = d gives R^T*(Q^T*delta) = d
    let mut z = [0.0; MAX_ACTIVE_EDGES];
    for j in 0..rows.len() {
        let s: f64 = (0..j).map(|l| r[l][j] * z[l]).sum();
        z[j] = (d[j] - s) / r[j][j];
    }
    let move_p = core::array::from_fn(|t| (0..rows.len()).map(|j| q[j][t] * z[j]).sum());
    Some((q, r, move_p))
}

/// Project a vector onto the complement of the active edge gradients
///
/// # Arguments
/// * `q` - Orthonormal basis of the gradients
/// * `v` - The vector
///
/// # Returns
/// * `p_v` - (I - Q*Q^T)*v
fn project_out(q: &[[f64; UNKNOWNS]], v: &[f64; UNKNOWNS]) -> [f64; UNKNOWNS] {
    let mut out = *v;
    for ql in q {
        let c = dot_unknowns(ql, v);
        for (o, qt) in out.iter_mut().zip(ql) {
            *o -= c * qt;
        }
    }
    out
}

/// The rows of S*V^T, which map a scaled step to its model change
///
/// # Arguments
/// * `lin` - The linearization
///
/// # Returns
/// * `m` - S*V^T, so the model cost of delta is ||m*delta - c||^2
fn model_matrix(lin: &Linearization) -> [[f64; UNKNOWNS]; UNKNOWNS] {
    core::array::from_fn(|i| core::array::from_fn(|k| lin.svd.sigma[i] * lin.svd.v[k][i]))
}

/// Predicted reduction of the cost for a scaled step
///
/// ||c||^2 - ||u - c||^2 with u = S*V^T*delta, computed as u^T*(2c - u),
/// which has no cancellation when the step is small.
///
/// # Arguments
/// * `lin` - The linearization
/// * `delta` - The step in the column-scaled unknowns
///
/// # Returns
/// * `predicted` - The reduction the linear model predicts
fn model_reduction(lin: &Linearization, delta: &[f64; UNKNOWNS]) -> f64 {
    let m = model_matrix(lin);
    (0..UNKNOWNS)
        .map(|i| {
            let u = dot_unknowns(&m[i], delta);
            u * (2.0 * lin.c[i] - u)
        })
        .sum()
}

/// The parts of the constrained step that don't depend on the damping
///
/// With Q an orthonormal basis of the active edge gradients and
/// P = I - Q*Q^T: the minimum-norm move delta_p, and the SVD of the 7 x 7
/// S*V^T*P with c - S*V^T*delta_p and c in its singular basis. delta_p moves
/// each edge function beyond its target back to it, and one closer to the
/// edge than a quarter of its target ([`too_close`]) out to it; one between
/// the two is held where it is.
///
/// # Arguments
/// * `lin` - The linearization at the current point
/// * `rows` - The active edges linearized at the current point
///
/// # Returns
/// * `Some(solve)` - The factors; `None` with no active edges, or if their
///   gradients are dependent
fn edge_solve(lin: &Linearization, rows: &[EdgeRow]) -> Option<EdgeSolve> {
    if rows.is_empty() {
        return None;
    }
    // Move each edge function to its target if it lies beyond it, which for
    // a binding edge is downhill; hold it where it is inside the target, since
    // a move out to the target goes uphill and could make every predicted
    // reduction negative; move out only from closer than a quarter of the
    // target, where the point must be put back on the run's side
    let d: Vec<f64> = rows
        .iter()
        .map(|r| {
            let beyond = r.target.signum() * (r.value - r.target) > 0.0;
            if beyond || row_too_close(r) {
                r.target - r.value
            } else {
                0.0
            }
        })
        .collect();
    let (q, r, move_p) = edge_basis(rows, &d)?;
    let m = model_matrix(lin);
    let mut b = [[0.0; UNKNOWNS]; UNKNOWNS];
    for col in 0..UNKNOWNS {
        let mut e = [0.0; UNKNOWNS];
        e[col] = 1.0;
        let pe = project_out(&q, &e);
        for (i, row) in b.iter_mut().enumerate() {
            row[col] = dot_unknowns(&m[i], &pe);
        }
    }
    let rhs: [f64; UNKNOWNS] = core::array::from_fn(|i| lin.c[i] - dot_unknowns(&m[i], &move_p));
    let svd = jacobi_svd(&b);
    let cb = svd_project(&svd, &rhs);
    let tangent = svd_project(&svd, &lin.c);
    Some(EdgeSolve {
        q,
        r,
        move_p,
        svd,
        cb,
        tangent,
    })
}

/// Whether a singular value of S*V^T*P is one the active edges remove
///
/// # Arguments
/// * `svd` - The SVD of S*V^T*P
/// * `j` - The index of the singular value
///
/// # Returns
/// * `removed` - True if it is below [`EDGE_SINGULAR_FLOOR`] of the largest
fn removed_direction(svd: &Svd<UNKNOWNS>, j: usize) -> bool {
    let s = svd.sigma[j];
    s.is_nan() || s <= EDGE_SINGULAR_FLOOR * svd.sigma[0]
}

/// Damped step, held to the active edges' targets if there are any
///
/// With no active edges this is the ordinary damped step, and its predicted
/// reduction is delta~^T*(mu*delta~ + g~) (Eq. 9.6.4 of the math spec), which
/// has no cancellation. With active edges the step is delta_p + P*w, w the damped
/// least-squares solution of S*V^T*P*w = c - S*V^T*delta_p, skipping the
/// directions the edges remove ([`removed_direction`]); its predicted
/// reduction is [`model_reduction`].
///
/// # Arguments
/// * `lin` - The linearization at the current point
/// * `solve` - The constrained factors, `None` with no active edges
/// * `mu` - The damping parameter, 0 or greater
///
/// # Returns
/// * `Some((delta, predicted))` - The step in the column-scaled unknowns and
///   its predicted reduction
/// * `None` - If the step isn't finite
fn edge_step(
    lin: &Linearization,
    solve: Option<&EdgeSolve>,
    mu: f64,
) -> Option<([f64; UNKNOWNS], f64)> {
    let (delta, predicted) = match solve {
        None => {
            let delta = damped_step(&lin.svd, &lin.c, mu);
            let predicted = delta
                .iter()
                .zip(&lin.gradient)
                .map(|(d, g)| d * (mu * d + g))
                .sum();
            (delta, predicted)
        }
        Some(sv) => {
            let mut w = [0.0; UNKNOWNS];
            for j in 0..UNKNOWNS {
                if removed_direction(&sv.svd, j) {
                    continue;
                }
                let s = sv.svd.sigma[j];
                let weight = s / (s * s + mu) * sv.cb[j];
                for (wt, vrow) in w.iter_mut().zip(&sv.svd.v) {
                    *wt += weight * vrow[j];
                }
            }
            let pw = project_out(&sv.q, &w);
            let delta: [f64; UNKNOWNS] = core::array::from_fn(|t| sv.move_p[t] + pw[t]);
            (delta, model_reduction(lin, &delta))
        }
    };
    (delta.iter().all(|v| v.is_finite()) && predicted.is_finite()).then_some((delta, predicted))
}

/// Step test along the active edges
///
/// Eq. (9.6.7) of the math spec for the Gauss-Newton step confined to the edges,
/// from the current point and without the move onto the targets: the squared length
/// sum of tangent_j^2 over the directions the edges keep. The move onto the
/// targets is left out because it goes uphill, away from an optimum across
/// the edge, which would make the test pass too early. The test fails while
/// the point is in the interior, farther than [`EDGE_HOLD_LIMIT`] targets
/// from an active edge: there the move back to the edge goes downhill, and
/// the step along the edge says nothing about it.
///
/// # Arguments
/// * `solve` - The constrained factors at the iterate
/// * `rows` - The active edges linearized at the iterate
/// * `cost` - The cost J at the iterate
/// * `rows_b` - The number of rows of b, the prior row included
/// * `tolerance` - The `tolerance` option
///
/// # Returns
/// * `converged` - True if the iterate passes the test
fn tangent_converged(
    solve: &EdgeSolve,
    rows: &[EdgeRow],
    cost: f64,
    rows_b: usize,
    tolerance: f64,
) -> bool {
    if !cost.is_finite() || !rows.iter().all(row_on_edge) {
        return false;
    }
    let threshold = step_threshold(cost, rows_b, tolerance);
    let length_sq: f64 = (0..UNKNOWNS)
        .filter(|&j| !removed_direction(&solve.svd, j))
        .map(|j| solve.tangent[j] * solve.tangent[j])
        .sum();
    length_sq <= threshold
}

/// The active edge whose multiplier says to release it
///
/// At the undamped constrained step delta*, the model gradient
/// r = 2*(S*V^T)^T*(S*V^T*delta* - c) is a combination of the edge gradients,
/// r = G*lambda, from R*lambda = Q^T*r. An edge holds the run back while
/// side_i*lambda_i >= 0; the most negative one is released, alone, since
/// releasing one changes the others' multipliers. They are compared as the
/// multipliers of the unit-length gradients, lambda_i*|g_i|, since lambda_i
/// is in cost per unit of its edge function, and the edge functions' units
/// differ by orders of magnitude.
///
/// # Arguments
/// * `lin` - The linearization at the current point, of full rank
/// * `solve` - The constrained factors of `rows`
/// * `rows` - The active edges linearized at the current point
/// * `active` - The active edges
///
/// # Returns
/// * `Some(i)` - The index of the edge to release
/// * `None` - If every edge holds, or there are none
fn edge_to_release(
    lin: &Linearization,
    solve: &EdgeSolve,
    rows: &[EdgeRow],
    active: &[ActiveEdge],
) -> Option<usize> {
    let (delta, _) = edge_step(lin, Some(solve), 0.0)?;
    let m = model_matrix(lin);
    let residual: [f64; UNKNOWNS] =
        core::array::from_fn(|i| dot_unknowns(&m[i], &delta) - lin.c[i]);
    let r_vec: [f64; UNKNOWNS] =
        core::array::from_fn(|k| 2.0 * (0..UNKNOWNS).map(|i| m[i][k] * residual[i]).sum::<f64>());
    let k = rows.len();
    let qtr: Vec<f64> = solve.q.iter().map(|ql| dot_unknowns(ql, &r_vec)).collect();
    let mut lambda = [0.0; MAX_ACTIVE_EDGES];
    for j in (0..k).rev() {
        let s: f64 = (j + 1..k).map(|l| solve.r[j][l] * lambda[l]).sum();
        lambda[j] = (qtr[j] - s) / solve.r[j][j];
    }
    (0..k)
        .map(|i| {
            let length = sqrt(dot_unknowns(&rows[i].gradient, &rows[i].gradient));
            (i, active[i].side * lambda[i] * length)
        })
        .filter(|(_, held)| *held < 0.0)
        .min_by(|p, q| p.1.total_cmp(&q.1))
        .map(|(i, _)| i)
}

/// Whether the current point is closer to an active edge than its targets allow
///
/// A quarter of the target, below the half that [`pull_onto_edges`] places a
/// moved point within, so a point just placed isn't moved again on the next
/// iteration.
///
/// # Arguments
/// * `rows` - The active edges linearized at the point
/// * `active` - The active edges
///
/// # Returns
/// * `close` - True if any edge function is below a quarter of its target
///   on the run's side
fn too_close(rows: &[EdgeRow], active: &[ActiveEdge]) -> bool {
    rows.iter().zip(active).any(|(row, held)| {
        let offset = held.side * row.value;
        offset.is_nan() || offset < 0.25 * abs(row.target)
    })
}

/// Whether one active edge is closer than a quarter of its target
///
/// The side is the sign of the target.
///
/// # Arguments
/// * `row` - The edge linearized at the point
///
/// # Returns
/// * `close` - True if the edge function is below a quarter of its target on
///   the target's side
fn row_too_close(row: &EdgeRow) -> bool {
    let offset = row.target.signum() * row.value;
    offset.is_nan() || offset < 0.25 * abs(row.target)
}

/// Whether a point is on an active edge rather than in the interior
///
/// The side is the sign of the target.
///
/// # Arguments
/// * `row` - The edge linearized at the point
///
/// # Returns
/// * `on` - True if the edge function is at most [`EDGE_HOLD_LIMIT`] targets
///   from the edge on the target's side, or across it
fn row_on_edge(row: &EdgeRow) -> bool {
    row.target.signum() * row.value <= EDGE_HOLD_LIMIT * abs(row.target)
}

/// Whether an edge function is in the band a held point is kept in
///
/// # Arguments
/// * `g` - The edge function at the point
/// * `side` - The run's side, +1.0 or -1.0
/// * `target` - The target of the edge
///
/// # Returns
/// * `held` - True if side*g is from a quarter of |target| to
///   [`EDGE_HOLD_LIMIT`] times it
fn in_hold_band(g: f64, side: f64, target: f64) -> bool {
    let offset = side * g;
    offset >= 0.25 * abs(target) && offset <= EDGE_HOLD_LIMIT * abs(target)
}

/// Newton moves along the edge gradients onto the active edges' targets
///
/// A point already in the hold band of every edge ([`in_hold_band`]) isn't
/// moved: closer in, a move out to the target goes uphill, and the band keeps
/// a point just placed from being moved again. Otherwise each move is the
/// minimum-norm change, in the column-scaled unknowns, that puts every
/// linearized edge function at its target, until each is on the run's side
/// within half its target of it. This pulls back a point that a step along
/// a curved edge, or a cut across one, left in the interior.
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `x` - The point
/// * `rows` - The active edges linearized at the current point
/// * `active` - The active edges
/// * `scale` - The column scales of the linearization
///
/// # Returns
/// * `Some(x)` - The moved point
/// * `None` - If SGP4 fails or the moves don't reach the hold band
fn pull_onto_edges(
    problem: &LmProblem,
    mut x: [f64; UNKNOWNS],
    rows: &[EdgeRow],
    active: &[ActiveEdge],
    scale: &[f64; UNKNOWNS],
) -> Option<[f64; UNKNOWNS]> {
    if rows.is_empty() {
        return Some(x);
    }
    let in_band =
        |x: &[f64; UNKNOWNS]| {
            let sgp4 = held_propagator(problem, x)?;
            Some(active.iter().zip(rows).all(|(held, row)| {
                in_hold_band(edge_value(&sgp4, held.edge), held.side, row.target)
            }))
        };
    if in_band(&x)? {
        return Some(x);
    }
    for _ in 0..EDGE_PULL_MOVES {
        let sgp4 = held_propagator(problem, &x)?;
        let values: Vec<f64> = active.iter().map(|a| edge_value(&sgp4, a.edge)).collect();
        let placed = rows
            .iter()
            .zip(active)
            .zip(&values)
            .all(|((row, held), g)| {
                held.side * g > 0.0 && abs(row.target - g) <= 0.5 * abs(row.target)
            });
        if placed {
            return Some(x);
        }
        let d: Vec<f64> = rows
            .iter()
            .zip(&values)
            .map(|(row, g)| row.target - g)
            .collect();
        let (_, _, delta) = edge_basis(rows, &d)?;
        for k in 0..UNKNOWNS {
            x[k] += delta[k] / scale[k];
        }
    }
    in_band(&x)?.then_some(x)
}

/// Move the current point back to its active edges' targets
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `kept` - Input indices of the observations in the fit
/// * `x` - The current point
/// * `rows` - The active edges linearized at the point
/// * `active` - The active edges
/// * `scale` - The column scales of the linearization
///
/// # Returns
/// * `Some((x, b))` - The moved point, on the held side, and its residuals
/// * `None` - If the point can't be moved, crosses another edge, or can't be
///   evaluated
fn restore_offsets(
    problem: &LmProblem,
    kept: &[usize],
    x: &[f64; UNKNOWNS],
    rows: &[EdgeRow],
    active: &[ActiveEdge],
    scale: &[f64; UNKNOWNS],
) -> Option<([f64; UNKNOWNS], Vec<f64>)> {
    let moved = pull_onto_edges(problem, *x, rows, active, scale)?;
    if !on_held_side(problem, &moved) {
        return None;
    }
    let b = whitened_residuals(problem, kept, &moved)?;
    sum_of_squares(&b).is_finite().then_some((moved, b))
}

/// Distance of a point from an edge, in sigmas
///
/// |g| over the standard deviation of g under the scaled covariance
/// s^2*(A~^T*A~)^-1, s^2 = J/max(rows - p, 1). A direction the data don't
/// determine gives distance 0; a zero gradient (e = 0 for an eccentricity
/// edge, where e has a corner) gives an infinite distance.
///
/// # Arguments
/// * `lin` - The linearization at the point
/// * `row` - The edge linearized at the point
/// * `cost` - The cost J at the point
/// * `rows_b` - The number of rows of b, the prior row included
///
/// # Returns
/// * `distance` - The distance from the edge \[sigma\]
fn edge_distance(lin: &Linearization, row: &EdgeRow, cost: f64, rows_b: usize) -> f64 {
    let dof = rows_b.saturating_sub(UNKNOWNS).max(1) as f64;
    let variance: f64 = (0..UNKNOWNS)
        .map(|j| {
            let p: f64 = (0..UNKNOWNS)
                .map(|k| lin.svd.v[k][j] * row.gradient[k])
                .sum();
            if p == 0.0 {
                return 0.0;
            }
            let ratio = p / lin.svd.sigma[j];
            ratio * ratio
        })
        .sum();
    let distance = abs(row.value) / sqrt(variance * cost / dof);
    if distance.is_nan() { 0.0 } else { distance }
}

/// Number of rows of b for a set of kept observations
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `kept` - Input indices of the observations in the fit
///
/// # Returns
/// * `rows` - 6 per full state, 3 per position, and the prior row
fn residual_rows(problem: &LmProblem, kept: &[usize]) -> usize {
    kept.iter()
        .map(|&j| match problem.observations[j].measurement {
            CheckedMeasurement::State { .. } => 6,
            CheckedMeasurement::Position { .. } => 3,
        })
        .sum::<usize>()
        + 1
}

/// Edges near the result of a run, for a fit on their other side
///
/// Uses the run's own linearization when it ended at its last iterate,
/// otherwise builds one there. An edge whose gradient can't be evaluated is
/// skipped, unless the run is held against it.
///
/// # Arguments
/// * `problem` - The fixed data of the run
/// * `kept` - Input indices of the observations in the fit
/// * `run` - The run
///
/// # Returns
/// * `Some(scan)` - The nearby edges, nearest first, and the steps, column
///   scales and rows at the result
/// * `None` - If the result can't be linearized
fn nearby_edges(problem: &LmProblem, kept: &[usize], run: &LmRun) -> Option<EdgeScan> {
    let steps = difference_steps(&run.x, kept_tau_max(problem, kept));
    let rows_b = residual_rows(problem, kept);
    let lin = match run.linearization {
        Some(lin) => lin,
        None => {
            let b = whitened_residuals(problem, kept, &run.x)?;
            let mut a = jacobian(problem, kept, &run.x, &b, &steps)?;
            linearize(&mut a, &b)
        }
    };
    let here = natural_propagator(problem, &run.x)?;
    let mut near: Vec<(f64, Edge)> = Vec::new();
    for edge in EDGES {
        if !edge_live(&here, edge) {
            continue;
        }
        let distance = if run.active.iter().any(|a| a.edge == edge) {
            0.0
        } else {
            let held = ActiveEdge {
                edge,
                side: edge_side(&here, edge),
            };
            let Some(row) = edge_row(problem, &here, &run.x, &steps, &lin.scale, held) else {
                continue;
            };
            edge_distance(&lin, &row, run.cost, rows_b)
        };
        if distance <= EDGE_TRIGGER {
            near.push((distance, edge));
        }
    }
    near.sort_by(|p, q| p.0.total_cmp(&q.0));
    Some(EdgeScan {
        edges: near.into_iter().map(|(_, edge)| edge).collect(),
        steps,
        scale: lin.scale,
        rows: rows_b,
    })
}

/// A starting point a hair across an edge, and the branches it chooses
///
/// # Arguments
/// * `problem` - The fixed data of the run
/// * `x` - The point to cross from
/// * `steps` - The finite-difference steps at `x`
/// * `scale` - The column scales of the linearization at `x`
/// * `edge` - The edge
///
/// # Returns
/// * `Some((start, branches))` - The point and its branch choices
/// * `None` - If SGP4 fails, the point can't be placed, or it chooses the
///   same live branches
fn across_edge(
    problem: &LmProblem,
    x: &[f64; UNKNOWNS],
    steps: &[f64; UNKNOWNS],
    scale: &[f64; UNKNOWNS],
    edge: Edge,
) -> Option<([f64; UNKNOWNS], Branches)> {
    let here = natural_propagator(problem, x)?;
    let held = [ActiveEdge {
        edge,
        side: -edge_side(&here, edge),
    }];
    let rows = edge_rows(problem, &here, x, steps, scale, &held)?;
    let start = pull_onto_edges(problem, *x, &rows, &held, scale)?;
    let there = natural_propagator(problem, &start)?;
    (live_branches(&there.branches) != live_branches(&problem.branches))
        .then_some((start, there.branches))
}

/// Whether a run's result replaces the best so far
///
/// By cost, with the tie margin of the best ([`tie_margin`]). Outside the
/// margin the lower cost wins. Within it the side fit first is kept,
/// because the data can't tell the sides apart, unless only the new run
/// converged.
///
/// # Arguments
/// * `best` - The best run so far
/// * `other` - The new run
/// * `rows_b` - The number of rows of b, the prior row included
///
/// # Returns
/// * `replaces` - True if `other` is the better result
fn replaces_best(best: &LmRun, other: &LmRun, rows_b: usize) -> bool {
    if other.status == LmStatus::StartFailed || !other.cost.is_finite() {
        return false;
    }
    let margin = tie_margin(best.cost, rows_b);
    if other.cost < best.cost - margin {
        return true;
    }
    let only_other_converged =
        other.status == LmStatus::Converged && best.status != LmStatus::Converged;
    only_other_converged && other.cost <= best.cost + margin
}

/// Tie margin between the costs of two runs
///
/// The variance factor s^2 = J/(rows - p) at the cost J, or
/// [`CONVERGENCE_FLOOR`] for a single state, where there are no degrees of
/// freedom and both sides can fit exactly.
///
/// # Arguments
/// * `cost` - The cost J
/// * `rows_b` - The number of rows of b, the prior row included
///
/// # Returns
/// * `margin` - The margin
fn tie_margin(cost: f64, rows_b: usize) -> f64 {
    let dof = rows_b.saturating_sub(UNKNOWNS);
    if dof == 0 {
        CONVERGENCE_FLOOR
    } else {
        cost / dof as f64
    }
}

/// Fit on both sides of the edges near a result
///
/// Runs Levenberg-Marquardt from `x0` with the branches of `problem`. Then,
/// for each live edge the result is held against or lies within
/// [`EDGE_TRIGGER`] sigmas of, nearest first, a second run starts a hair
/// across that edge and holds the branches it chooses there. The result is
/// the best run by [`replaces_best`]. A second run's result isn't checked for
/// further edges, and two edges aren't crossed at once.
///
/// The first run stops early on its edges when the optimum is across them
/// ([`LmStatus::Across`]), rather than slide along them to their constrained
/// optimum. The result across stands if it converged and its cost is below
/// the first run's slide floor by more than the tie margin: the slide is
/// then predicted to lose. Otherwise the first run resumes from where it
/// stopped, with its own iteration cap and without stopping early, and the
/// sides are fit again from its result.
///
/// A chosen run that stalls inside the eccentricity floor disk is then
/// certified there or left as it is ([`certify_at_floor`]).
///
/// # Arguments
/// * `problem` - The fixed data of the fit, holding the starting branches
/// * `kept` - Input indices of the observations in the fit
/// * `x0` - The starting point
/// * `opts` - The fit options
///
/// # Returns
/// * `fit` - The chosen run, the branches it held and the builds of every
///   run, the certificate's included
fn fit_sides(
    problem: &LmProblem,
    kept: &[usize],
    x0: &[f64; UNKNOWNS],
    opts: &FitOptions,
) -> SideFit {
    let fit = edge_sides(problem, kept, x0, opts);
    certify_at_floor(problem, kept, fit, opts)
}

/// Fit on both sides of the edges near a result, without the floor certificate
///
/// The body of [`fit_sides`] before the floor certificate.
///
/// # Arguments
/// * `problem` - The fixed data of the fit, holding the starting branches
/// * `kept` - Input indices of the observations in the fit
/// * `x0` - The starting point
/// * `opts` - The fit options
///
/// # Returns
/// * `fit` - The chosen run, the branches it held and the builds of every run
fn edge_sides(
    problem: &LmProblem,
    kept: &[usize],
    x0: &[f64; UNKNOWNS],
    opts: &FitOptions,
) -> SideFit {
    let first = lm_loop(problem, kept, x0, opts, true);
    let Some(floor) = first.slide_floor else {
        return both_sides(problem, kept, first, opts);
    };
    let early = both_sides(problem, kept, first.clone(), opts);
    if across_stands(
        &early,
        &problem.branches,
        floor,
        residual_rows(problem, kept),
    ) {
        return early;
    }
    let resumed = levenberg_marquardt(problem, kept, &first.x, opts);
    let mut fit = both_sides(problem, kept, resumed, opts);
    fit.iterations += early.iterations;
    fit
}

/// Whether the result across stands after an early stop
///
/// It must hold other branches than the first run, have converged, and cost
/// less than the first run's slide floor by more than the tie margin
/// ([`tie_margin`]), so the slide along the edges is predicted to lose.
///
/// # Arguments
/// * `early` - The fit from the first run's early stop
/// * `first` - The branch choices the first run held
/// * `floor` - The first run's slide floor
/// * `rows_b` - The number of rows of b, the prior row included
///
/// # Returns
/// * `stands` - True if the first run needn't resume
fn across_stands(early: &SideFit, first: &Branches, floor: f64, rows_b: usize) -> bool {
    early.branches != *first
        && early.run.status == LmStatus::Converged
        && early.run.cost < floor - tie_margin(floor, rows_b)
}

/// Runs across the edges near a first run's result
///
/// The body of [`fit_sides`] after its first run: the runs across each
/// nearby edge, nearest first, and the best of them and the first run by
/// [`replaces_best`].
///
/// # Arguments
/// * `problem` - The fixed data of the fit, holding the first run's branches
/// * `kept` - Input indices of the observations in the fit
/// * `first` - The first run
/// * `opts` - The fit options
///
/// # Returns
/// * `fit` - The chosen run, the branches it held and the builds of every
///   run, the first included
fn both_sides(problem: &LmProblem, kept: &[usize], first: LmRun, opts: &FitOptions) -> SideFit {
    let mut best = SideFit {
        run: first.clone(),
        branches: problem.branches,
        iterations: first.iterations,
    };
    if first.status == LmStatus::StartFailed {
        return best;
    }
    let Some(scan) = nearby_edges(problem, kept, &first) else {
        return best;
    };
    for &edge in &scan.edges {
        let Some((start, branches)) =
            across_edge(problem, &first.x, &scan.steps, &scan.scale, edge)
        else {
            continue;
        };
        let other = held_to(problem, branches);
        let run = levenberg_marquardt(&other, kept, &start, opts);
        best.iterations += run.iterations;
        if replaces_best(&best.run, &run, scan.rows) {
            best.run = run;
            best.branches = branches;
        }
    }
    best
}

/// The same problem holding other branch choices
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `branches` - The branch choices to hold
///
/// # Returns
/// * `problem` - A copy holding `branches`
fn held_to<'a>(problem: &LmProblem<'a>, branches: Branches) -> LmProblem<'a> {
    LmProblem {
        observations: problem.observations,
        noise: problem.noise,
        taus: problem.taus.clone(),
        epoch: problem.epoch,
        retrograde_factor: problem.retrograde_factor,
        branches,
        bstar_center: problem.bstar_center,
        bstar_width: problem.bstar_width,
        wgs: problem.wgs,
    }
}

/// Certify a fit that stalled inside the eccentricity floor disk
///
/// A chosen run that didn't converge, with |(a_f, a_g)| at or below
/// [`FLOOR_DISK`], goes to [`floor_certificate`] with the branches it held.
/// If the certificate passes, its run replaces the chosen one; otherwise the
/// chosen run stands. Either way the certificate's builds are added.
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `kept` - Input indices of the observations in the fit
/// * `fit` - The fit on both sides of the edges
/// * `opts` - The fit options
///
/// # Returns
/// * `fit` - The fit, its run certified if the certificate passed
fn certify_at_floor(
    problem: &LmProblem,
    kept: &[usize],
    mut fit: SideFit,
    opts: &FitOptions,
) -> SideFit {
    let stalled = !matches!(fit.run.status, LmStatus::Converged | LmStatus::StartFailed);
    if !stalled || eccentricity(&fit.run.x) > FLOOR_DISK {
        return fit;
    }
    let held = held_to(problem, fit.branches);
    let (certified, builds) = floor_certificate(&held, kept, &fit.run.x, opts);
    fit.iterations += builds;
    if let Some(run) = certified {
        fit.run = run;
    }
    fit
}

/// Certificate of an optimum at SGP4's eccentricity floor
///
/// Inside the floor disk the linearization can't follow the cost, so the
/// step test can't certify a point there; this certifies it directly, in
/// rounds. A round from a point inside the disk:
/// 1. Holds (a_f, a_g) and fits the other five unknowns
///    ([`held_eccentricity_run`]); they must pass the step test.
/// 2. Searches inside the disk for a lower point ([`disk_search`]); a
///    search that reaches its move cap fails the certificate.
/// 3. Probes outside the disk: from the search's result with (a_f, a_g)
///    moved to each of [`FLOOR_PROBE_DIRECTIONS`] directions on each ring of
///    [`FLOOR_PROBE_RADII`], the other five refit with (a_f, a_g) held.
/// 4. If no probe's cost is below the search's result by more than the step
///    test's threshold ([`step_threshold`]), that result is certified,
///    provided at least one probe had a finite cost. Otherwise the next
///    round starts from the lowest probe.
///
/// A round from a point outside the disk runs Levenberg-Marquardt from it;
/// its result is certified if it converges, goes to the next round if it
/// stalls inside the disk, and fails the certificate otherwise. At most
/// [`FLOOR_ROUNDS`] rounds are run.
///
/// # Arguments
/// * `problem` - The fixed data of the fit, holding the stalled run's
///   branches
/// * `kept` - Input indices of the observations in the fit
/// * `x0` - The stalled point
/// * `opts` - The fit options
///
/// # Returns
/// * `(certified, builds)` - The certified run with status
///   [`LmStatus::Converged`], or `None` if the certificate fails; and the
///   Jacobian builds of every run it made
fn floor_certificate(
    problem: &LmProblem,
    kept: &[usize],
    x0: &[f64; UNKNOWNS],
    opts: &FitOptions,
) -> (Option<LmRun>, usize) {
    let rows_b = residual_rows(problem, kept);
    let mut x = *x0;
    let mut builds = 0;
    for _ in 0..FLOOR_ROUNDS {
        if eccentricity(&x) > FLOOR_DISK {
            let run = levenberg_marquardt(problem, kept, &x, opts);
            builds += run.iterations;
            if run.status == LmStatus::Converged {
                return (Some(run), builds);
            }
            if !run.cost.is_finite() || eccentricity(&run.x) > FLOOR_DISK {
                return (None, builds);
            }
            x = run.x;
            continue;
        }
        let held = held_eccentricity_run(problem, kept, &x, opts);
        builds += held.iterations;
        if held.status != LmStatus::Converged {
            return (None, builds);
        }
        let (searched, search_builds) = disk_search(problem, kept, held, opts);
        builds += search_builds;
        let Some(held) = searched else {
            return (None, builds);
        };
        let threshold = step_threshold(held.cost, rows_b, opts.tolerance);
        let mut better: Option<LmRun> = None;
        let mut evaluated = false;
        for radius in FLOOR_PROBE_RADII {
            for k in 0..FLOOR_PROBE_DIRECTIONS {
                let angle = 2.0 * PI * k as f64 / FLOOR_PROBE_DIRECTIONS as f64;
                let mut start = held.x;
                start[1] = radius * cos(angle);
                start[2] = radius * sin(angle);
                let probe = held_eccentricity_run(problem, kept, &start, opts);
                builds += probe.iterations;
                evaluated |= probe.cost.is_finite();
                let lower = probe.cost < held.cost - threshold;
                if lower && better.as_ref().is_none_or(|b| probe.cost < b.cost) {
                    better = Some(probe);
                }
            }
        }
        // With no probe evaluated, as when every ring crosses a branch edge,
        // nothing outside the disk was compared
        match better {
            None if !evaluated => return (None, builds),
            None => return (Some(held), builds),
            Some(probe) => x = probe.x,
        }
    }
    (None, builds)
}

/// Search for the eccentricity vector inside the floor disk
///
/// A compass search in (a_f, a_g) with the other five unknowns refit at each
/// probe ([`held_eccentricity_run`]). From the current point it probes
/// [`FLOOR_PROBE_DIRECTIONS`] directions at the current step, the first
/// along the current eccentricity vector, skipping probes outside
/// [`FLOOR_DISK`]. It moves to the lowest probe that converged and lowers
/// the cost by more than the step test's threshold ([`step_threshold`]) at
/// the current point, and otherwise halves the step, from half the disk
/// radius down to [`FLOOR_SEARCH_STEP`]. It gives up after
/// [`FLOOR_SEARCH_MOVES`] moves, since the search hasn't finished there.
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `kept` - Input indices of the observations in the fit
/// * `start` - The converged held run to start from, inside the disk
/// * `opts` - The fit options
///
/// # Returns
/// * `(best, builds)` - The lowest converged held run found, `start` if none
///   is lower, or `None` if the move cap was reached first; and the
///   Jacobian builds of every probe
fn disk_search(
    problem: &LmProblem,
    kept: &[usize],
    start: LmRun,
    opts: &FitOptions,
) -> (Option<LmRun>, usize) {
    let rows_b = residual_rows(problem, kept);
    let mut best = start;
    let mut builds = 0;
    let mut step = FLOOR_DISK / 2.0;
    let mut moves = 0;
    while step >= FLOOR_SEARCH_STEP && moves < FLOOR_SEARCH_MOVES {
        let threshold = step_threshold(best.cost, rows_b, opts.tolerance);
        let mut moved: Option<LmRun> = None;
        let heading = atan2(best.x[2], best.x[1]);
        for k in 0..FLOOR_PROBE_DIRECTIONS {
            let angle = heading + 2.0 * PI * k as f64 / FLOOR_PROBE_DIRECTIONS as f64;
            let mut x = best.x;
            x[1] += step * cos(angle);
            x[2] += step * sin(angle);
            if eccentricity(&x) > FLOOR_DISK {
                continue;
            }
            let probe = held_eccentricity_run(problem, kept, &x, opts);
            builds += probe.iterations;
            if probe.status == LmStatus::Converged
                && probe.cost < best.cost - threshold
                && moved.as_ref().is_none_or(|m| probe.cost < m.cost)
            {
                moved = Some(probe);
            }
        }
        match moved {
            Some(run) => {
                best = run;
                moves += 1;
            }
            None => step /= 2.0,
        }
    }
    let finished = step < FLOOR_SEARCH_STEP;
    (finished.then_some(best), builds)
}

/// Levenberg-Marquardt with the eccentricity vector held
///
/// Fits n, chi, psi, lambda and B* with (a_f, a_g) held at their values in
/// `x0`, holding the branches of `problem`. Each iteration builds the full
/// Jacobian and holds a_f and a_g by two constant rows in the constrained
/// step of the edges ([`edge_solve`]), so the step test is the one along
/// them ([`tangent_converged`]) and the damping is that of
/// [`levenberg_marquardt`]. A trial point whose own branches aren't the held
/// ones is rejected like a step that raises the cost. Branch edges aren't
/// activated: the certificate only runs inside the floor disk.
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `kept` - Input indices of the observations in the fit
/// * `x0` - The starting point, with the eccentricity vector to hold
/// * `opts` - The fit options, for the iteration cap, tolerance and damping
///
/// # Returns
/// * `run` - As for [`levenberg_marquardt`], with no active edges
fn held_eccentricity_run(
    problem: &LmProblem,
    kept: &[usize],
    x0: &[f64; UNKNOWNS],
    opts: &FitOptions,
) -> LmRun {
    let (mut run, start) = start_run(problem, kept, x0);
    let Some(mut b) = start else {
        return run;
    };
    let tau_max = kept_tau_max(problem, kept);
    let mut mu = opts.initial_damping;
    let mut nu = 2.0;
    'iterations: loop {
        if run.iterations == opts.max_iterations {
            run.status = LmStatus::IterationLimit;
            return run;
        }
        run.iterations += 1;
        let steps = difference_steps(&run.x, tau_max);
        let Some(mut a) = jacobian(problem, kept, &run.x, &b, &steps) else {
            run.status = LmStatus::JacobianFailed;
            return run;
        };
        let lin = linearize(&mut a, &b);
        let rows: Vec<EdgeRow> = [1, 2]
            .iter()
            .map(|&k| {
                let mut gradient = [0.0; UNKNOWNS];
                gradient[k] = 1.0 / lin.scale[k];
                EdgeRow {
                    gradient,
                    value: 1.0,
                    target: 1.0,
                }
            })
            .collect();
        let Some(solve) = edge_solve(&lin, &rows) else {
            run.status = LmStatus::JacobianFailed;
            run.linearization = Some(lin);
            return run;
        };

        // As full_rank asks of all seven unknowns, the five free ones must be
        // determined; the held pair takes the two smallest singular values
        let free_rank = solve.svd.sigma[UNKNOWNS - 3] >= RANK_TOLERANCE * solve.svd.sigma[0];
        if free_rank && tangent_converged(&solve, &rows, run.cost, b.len(), opts.tolerance) {
            run.status = LmStatus::Converged;
            run.linearization = Some(lin);
            return run;
        }

        // Damped steps along the held pair until one lowers the cost
        loop {
            if mu > opts.max_damping {
                run.status = LmStatus::DampingLimit;
                run.linearization = Some(lin);
                return run;
            }
            if let Some((delta, predicted)) = edge_step(&lin, Some(&solve), mu)
                && is_positive(predicted)
            {
                let mut trial: [f64; UNKNOWNS] =
                    core::array::from_fn(|k| run.x[k] + delta[k] / lin.scale[k]);
                trial[1] = run.x[1];
                trial[2] = run.x[2];
                if on_held_side(problem, &trial)
                    && let Some(trial_b) = whitened_residuals(problem, kept, &trial)
                {
                    let trial_cost = sum_of_squares(&trial_b);
                    let gain = (run.cost - trial_cost) / predicted;
                    if trial_cost.is_finite() && gain > 0.0 {
                        run.x = trial;
                        run.cost = trial_cost;
                        b = trial_b;
                        mu = damping_after_accept(mu, gain);
                        nu = 2.0;
                        continue 'iterations;
                    }
                }
            }
            mu *= nu;
            nu *= 2.0;
        }
    }
}

/// Eccentricity of a point
///
/// # Arguments
/// * `x` - The unknowns
///
/// # Returns
/// * `e` - |(a_f, a_g)|
fn eccentricity(x: &[f64; UNKNOWNS]) -> f64 {
    sqrt(x[1] * x[1] + x[2] * x[2])
}

/// Gross outliers set aside before the first fit
///
/// Section 9.9 of the math spec. With rejection on, every observation
/// whose normalized residual against the starting candidate is above
/// [`GROSS_OUTLIER_FACTOR`] times max(median, 1) is set aside, or above the
/// cutoff if that is larger, so the pre-screen is never stricter than the
/// passes that recheck it. If that would break the rejection limits
/// ([`rejection_allowed`]), none is set aside. The residuals are the candidate's scores, or one propagation of
/// an initial GP set, which isn't scored.
///
/// # Arguments
/// * `observations` - The checked observations
/// * `guess` - The starting guess
/// * `opts` - The fit options
///
/// # Returns
/// * `set_aside` - Input indices of the observations set aside, ascending
fn pre_screen(
    observations: &[CheckedObservation],
    guess: &StartingGuess,
    opts: &FitOptions,
) -> Vec<usize> {
    let Some(cutoff) = opts.outlier_cutoff else {
        return Vec::new();
    };
    let computed;
    let scores: &[f64] = match &guess.scores {
        Some(scores) => scores,
        None => {
            computed = state_scores(
                observations,
                &guess.noise,
                &propagated_states(&guess.sgp4, observations),
            );
            &computed
        }
    };
    let limit = outlier_limit(median(scores), GROSS_OUTLIER_FACTOR.max(cutoff));
    let set_aside: Vec<usize> = (0..scores.len()).filter(|&j| scores[j] > limit).collect();
    if rejection_allowed(observations, &set_aside, opts.max_rejected_fraction) {
        set_aside
    } else {
        Vec::new()
    }
}

/// Outlier passes after a converged fit
///
/// Section 9.9 (Eq. 9.9.1) of the math spec. Each pass scores every input
/// observation against the current fit ([`outlier_scores`]) and flags those
/// above `cutoff` times max(median, 1) whose residual is above numerical
/// noise. The passes stop, keeping the current fit, when the flagged set is
/// the current rejected set, breaks the rejection limits
/// ([`rejection_allowed`]), or can't be scored. Otherwise the kept
/// observations are refit on both sides of nearby edges ([`fit_sides`]),
/// from the current solution and holding its branches; a refit that doesn't
/// converge is discarded and the passes stop. If the set would still change
/// after `passes` refits, it is oscillating, and the fit with the lowest
/// median score over all input observations is kept, the first of equals;
/// with `passes` 0 the first fit is kept unscored.
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `first` - The first fit, which converged
/// * `rejected` - Input indices of the observations the first fit left out,
///   ascending
/// * `cutoff` - The `outlier_cutoff` option
/// * `passes` - The most refits, [`MAX_OUTLIER_PASSES`] in a fit
/// * `opts` - The fit options
///
/// # Returns
/// * `outcome` - The chosen fit, its rejected set and the builds of every fit
fn reject_outliers(
    problem: &LmProblem,
    first: SideFit,
    rejected: Vec<usize>,
    cutoff: f64,
    passes: usize,
    opts: &FitOptions,
) -> OutlierFit {
    let n = problem.observations.len();
    let mut iterations = first.iterations;
    let mut current = (first, rejected);
    let mut lowest: Option<(f64, SideFit, Vec<usize>)> = None;
    let done = |(fit, rejected): (SideFit, Vec<usize>), iterations| OutlierFit {
        fit,
        rejected,
        iterations,
    };
    if passes == 0 {
        return done(current, iterations);
    }
    for pass in 0..=passes {
        let held = held_to(problem, current.0.branches);
        let Some((scores, noisy)) = outlier_scores(&held, &current.0.run.x) else {
            return done(current, iterations);
        };
        let med = median(&scores);
        if lowest.as_ref().is_none_or(|(m, _, _)| med < *m) {
            lowest = Some((med, current.0.clone(), current.1.clone()));
        }
        let limit = outlier_limit(med, cutoff);
        let flagged: Vec<usize> = (0..n).filter(|&j| scores[j] > limit && noisy[j]).collect();
        if flagged == current.1
            || !rejection_allowed(problem.observations, &flagged, opts.max_rejected_fraction)
        {
            return done(current, iterations);
        }
        if pass == passes {
            break;
        }
        let kept = kept_indices(n, &flagged);
        let refit = fit_sides(&held, &kept, &current.0.run.x, opts);
        iterations += refit.iterations;
        if refit.run.status != LmStatus::Converged {
            return done(current, iterations);
        }
        current = (refit, flagged);
    }

    // Still changing after the last refit: the set is oscillating, so keep
    // the fit with the lowest median score
    match lowest {
        Some((_, fit, rejected)) => done((fit, rejected), iterations),
        None => done(current, iterations),
    }
}

/// Normalized residuals of every input observation against a fit
///
/// rho_j of each observation, with SGP4 holding the fit's branches as in the
/// fit itself, and whether its residual is above numerical noise: a position
/// error above [`OUTLIER_POSITION_FLOOR`] or a velocity error above
/// [`OUTLIER_VELOCITY_FLOOR`]. Where SGP4 fails, rho_j is infinite and the
/// residual counts as above noise.
///
/// # Arguments
/// * `problem` - The fixed data of the fit, holding the fit's branches
/// * `x` - The fit's unknowns
///
/// # Returns
/// * `Some((scores, noisy))` - rho_j and the noise test of each observation,
///   in input order
/// * `None` - If SGP4 can't be initialized at `x`
fn outlier_scores(problem: &LmProblem, x: &[f64; UNKNOWNS]) -> Option<(Vec<f64>, Vec<bool>)> {
    let sgp4 = held_propagator(problem, x)?;
    let (scores, noisy) = problem
        .observations
        .iter()
        .zip(problem.noise)
        .zip(&problem.taus)
        .map(|((obs, l), &tau)| match sgp4_prop_delta(&sgp4, tau) {
            Ok(state) => (
                observation_score(&obs.measurement, l, &state),
                above_noise(&obs.measurement, &state),
            ),
            Err(_) => (f64::INFINITY, true),
        })
        .unzip();
    Some((scores, noisy))
}

/// Whether an observation's residual is above numerical noise
///
/// # Arguments
/// * `measurement` - The checked measurement
/// * `state` - The fitted state at the observation time
///
/// # Returns
/// * `noisy` - True if the position error is above
///   [`OUTLIER_POSITION_FLOOR`], or the velocity error of a state above
///   [`OUTLIER_VELOCITY_FLOOR`]; true if either isn't finite
fn above_noise(measurement: &CheckedMeasurement, state: &StateVector) -> bool {
    let error = |observed: &[f64; 3], computed: &[f64; 3]| {
        norm(&core::array::from_fn(|k| observed[k] - computed[k]))
    };
    let (dr, dv) = match measurement {
        CheckedMeasurement::State {
            position_km: position,
            velocity_km_per_s: velocity,
            ..
        } => (
            error(position, &state.position_km),
            error(velocity, &state.velocity_km_per_s),
        ),
        CheckedMeasurement::Position {
            position_km: position,
            ..
        } => (error(position, &state.position_km), 0.0),
    };
    !(dr <= OUTLIER_POSITION_FLOOR && dv <= OUTLIER_VELOCITY_FLOOR)
}

/// Score above which an observation is an outlier
///
/// factor * max(median, 1): the median of the scores sets the scale, and the
/// floor of 1, the noise model's own scale, keeps an observation within
/// `factor` sigmas of its stated noise from being rejected when the data is
/// much cleaner than the model error.
///
/// # Arguments
/// * `med` - The median of rho_j over every input observation
/// * `factor` - The cutoff, as a multiple of the scale
///
/// # Returns
/// * `limit` - The score above which an observation is flagged
fn outlier_limit(med: f64, factor: f64) -> f64 {
    factor * med.max(1.0)
}

/// Whether a set of observations may be rejected
///
/// At most floor(`fraction` * N) of the N input observations, and the rest
/// must still hold a full state or 3 distinct position times.
///
/// # Arguments
/// * `observations` - The checked observations
/// * `rejected` - Input indices of the observations to reject, ascending
/// * `fraction` - The `max_rejected_fraction` option
///
/// # Returns
/// * `allowed` - True if the set may be rejected
fn rejection_allowed(
    observations: &[CheckedObservation],
    rejected: &[usize],
    fraction: f64,
) -> bool {
    let cap = (fraction * observations.len() as f64) as usize;
    let kept = kept_indices(observations.len(), rejected);
    rejected.len() <= cap && enough_observations(kept.iter().map(|&j| &observations[j]))
}

/// Input indices of the observations not rejected
///
/// # Arguments
/// * `count` - The number of input observations
/// * `rejected` - Input indices of the rejected observations, ascending
///
/// # Returns
/// * `kept` - The other indices, ascending
fn kept_indices(count: usize, rejected: &[usize]) -> Vec<usize> {
    (0..count)
        .filter(|j| rejected.binary_search(j).is_err())
        .collect()
}

/// Finish a fit at its solution
///
/// Section 9.10 of the math spec, except the status: the covariance and
/// rank test ([`fit_covariance`]), the output element set
/// ([`output_element_set`]), the returned propagator, and every residual and
/// RMS value from that propagator. `rejected` is empty and `iterations` is 0;
/// the caller fills them in.
///
/// # Arguments
/// * `problem` - The fixed data of the fit, holding the solution's branches
/// * `kept` - Input indices of the observations in the fit
/// * `x` - The solution
/// * `opts` - The fit options
///
/// # Returns
/// * `result` - The result at `x`
///
/// # Errors
/// * [`FitError::Underdetermined`] - If the covariance can't be computed
/// * [`FitError::Sgp4`] - If SGP4 rejects the output elements or can't
///   propagate them to an observation time
fn finish(
    problem: &LmProblem,
    kept: &[usize],
    x: &[f64; UNKNOWNS],
    opts: &FitOptions,
) -> Result<FitResult, FitError> {
    let (covariance, variance_factor) = fit_covariance(problem, kept, x)?;
    let gp = output_element_set(problem, x, opts);
    let sgp4 = init_sgp4(&gp, Some(&problem.wgs)).map_err(FitError::Sgp4)?;
    let residuals = problem
        .observations
        .iter()
        .map(|obs| fit_residual(&sgp4, obs))
        .collect::<Result<Vec<_>, _>>()?;

    // Unweighted RMS values over the kept observations
    let rms = |part: fn(&FitResidual) -> Option<[f64; 3]>| {
        let squares: Vec<f64> = kept
            .iter()
            .filter_map(|&j| part(&residuals[j]).map(|d| dot(&d, &d)))
            .collect();
        (!squares.is_empty()).then(|| sqrt(squares.iter().sum::<f64>() / squares.len() as f64))
    };
    let rms_position = rms(|res| res.position_km);
    let rms_velocity = rms(|res| res.velocity_km_per_s);
    Ok(FitResult {
        sgp4,
        rms_position_km: rms_position,
        rms_velocity_km_per_s: rms_velocity,
        residuals,
        rejected: Vec::new(),
        covariance,
        retrograde_factor: problem.retrograde_factor,
        variance_factor,
        iterations: 0,
    })
}

/// Covariance of the unknowns at a solution
///
/// Section 9.10 (Eqs. 9.10.1-9.10.2) of the math spec, from a fresh
/// Jacobian at the solution with the held branches forced. The rank test is
/// the one of the LM loop ([`full_rank`]). sigma_0^2 = J/(rows - p), with the
/// prior row counted; the returned covariance is
/// C = (H^T*W*H/s^2 + e_B*e_B^T/sigma_B^2)^-1, s^2 = max(sigma_0^2, s^2_floor),
/// from a second factorization of A with its data rows divided by s, so the
/// data's information is scaled and the prior's isn't. With no degrees of
/// freedom (a single state) it is P, unscaled.
///
/// # Arguments
/// * `problem` - The fixed data of the fit, holding the solution's branches
/// * `kept` - Input indices of the observations in the fit
/// * `x` - The solution
///
/// # Returns
/// * `(covariance, variance_factor)` - C, and sigma_0^2 (`None` with no
///   degrees of freedom)
///
/// # Errors
/// * [`FitError::Underdetermined`] - If the Jacobian can't be built or either
///   factorization fails the rank test
fn fit_covariance(
    problem: &LmProblem,
    kept: &[usize],
    x: &[f64; UNKNOWNS],
) -> Result<([[f64; UNKNOWNS]; UNKNOWNS], Option<f64>), FitError> {
    let b = whitened_residuals(problem, kept, x).ok_or(FitError::Underdetermined)?;
    let steps = difference_steps(x, kept_tau_max(problem, kept));
    let a = jacobian(problem, kept, x, &b, &steps).ok_or(FitError::Underdetermined)?;
    let mut scaled = a.clone();
    let lin = linearize(&mut scaled, &b);
    if !full_rank(&lin) {
        return Err(FitError::Underdetermined);
    }
    let dof = b.len() - UNKNOWNS;
    if dof == 0 {
        return Ok((inverse_information(&lin), None));
    }
    let variance = sum_of_squares(&b) / dof as f64;
    let s = sqrt(variance.max(CONVERGENCE_FLOOR));

    // Divide the data rows, not the prior row, by s
    let prior = b.len() - 1;
    let mut a_data = a;
    let mut b_data = b;
    for (row, value) in a_data[..prior].iter_mut().zip(&mut b_data[..prior]) {
        for entry in row.iter_mut() {
            *entry /= s;
        }
        *value /= s;
    }
    let lin_data = linearize(&mut a_data, &b_data);
    if !full_rank(&lin_data) {
        return Err(FitError::Underdetermined);
    }
    Ok((inverse_information(&lin_data), Some(variance)))
}

/// Inverse of the information matrix from a linearization
///
/// (A^T*A)^-1 = D^-1*V*S^-2*V^T*D^-1, from the SVD of the column-scaled
/// triangle (Section 9.10 of the math spec).
///
/// # Arguments
/// * `lin` - The linearization, of full rank
///
/// # Returns
/// * `p` - The inverse, in the units of the unknowns
fn inverse_information(lin: &Linearization) -> [[f64; UNKNOWNS]; UNKNOWNS] {
    let v = &lin.svd.v;
    let sigma = &lin.svd.sigma;
    core::array::from_fn(|i| {
        core::array::from_fn(|j| {
            let sum: f64 = (0..UNKNOWNS)
                .map(|k| v[i][k] * v[j][k] / (sigma[k] * sigma[k]))
                .sum();
            sum / (lin.scale[i] * lin.scale[j])
        })
    })
}

/// Output element set at a solution
///
/// Section 9.10 of the math spec: the classical elements
/// (Eqs. 9.1.11-9.1.14) and B* at the fit epoch; ndot/2 and nddot/6 from the initial
/// GP set, or 0; each metadata field from `opts.metadata`, else the initial
/// GP set, else the default (empty name and designator, catalog number 0,
/// classification `U`, element set and rev numbers 0). A rev number from the
/// initial GP set is carried to the fit epoch ([`advanced_rev_number`]); one
/// from `opts.metadata` is used as given. The ephemeris type is 0 and the
/// TLE checksum flag is `None`.
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `x` - The solution
/// * `opts` - The fit options
///
/// # Returns
/// * `gp` - The element set
fn output_element_set(
    problem: &LmProblem,
    x: &[f64; UNKNOWNS],
    opts: &FitOptions,
) -> GenPerturbElementSet {
    let elements = vector_elements(&core::array::from_fn(|k| x[k]));
    let mut gp = element_set(
        &elements,
        problem.retrograde_factor,
        x[BSTAR_INDEX],
        &problem.epoch,
    );
    let initial = opts.initial_guess.as_ref();
    let meta = &opts.metadata;
    gp.first_derivative_of_mean_motion_rev_per_day2 =
        initial.map_or(0.0, |g| g.first_derivative_of_mean_motion_rev_per_day2);
    gp.second_derivative_of_mean_motion_rev_per_day3 =
        initial.map_or(0.0, |g| g.second_derivative_of_mean_motion_rev_per_day3);
    gp.common_name = meta
        .name
        .clone()
        .or_else(|| initial.map(|g| g.common_name.clone()))
        .unwrap_or_default();
    gp.satellite_catalog_number = meta
        .catalog_number
        .or(initial.map(|g| g.satellite_catalog_number))
        .unwrap_or(0);
    gp.international_designator = meta
        .intl_designator
        .clone()
        .or_else(|| initial.map(|g| g.international_designator.clone()))
        .unwrap_or_default();
    gp.classification = meta
        .classification
        .or(initial.map(|g| g.classification))
        .unwrap_or('U');
    gp.element_set_number = meta
        .element_set_number
        .or(initial.map(|g| g.element_set_number))
        .unwrap_or(0);
    gp.revolution_number_at_epoch = meta
        .rev_number
        .or_else(|| initial.map(|g| advanced_rev_number(g, &gp)))
        .unwrap_or(0);
    gp.ephemeris_type = 0;
    gp.tle_checksum_valid = None;
    gp
}

/// Rev number of an element set carried to another epoch
///
/// Eq. (9.10.3) of the math spec: with u = w + M the mean argument of latitude
/// of each set in [0, 2*pi), k = round((n_bar*dt - (u1 - u0))/(2*pi))
/// ascending-node passages between the epochs, forward or back, where n_bar
/// is the mean of the two mean motions and dt the time from the first epoch
/// to the second. Rounding needs n_bar*dt to within pi of the phase
/// travelled.
///
/// # Arguments
/// * `from` - The element set whose rev number is carried
/// * `to` - The element set at the new epoch
///
/// # Returns
/// * `rev` - The rev number at `to`'s epoch; `from`'s if either epoch can't
///   be converted to a Julian date
fn advanced_rev_number(from: &GenPerturbElementSet, to: &GenPerturbElementSet) -> i64 {
    let (Ok(jd0), Ok(jd1)) = (utc2jday(&from.epoch_datetime), utc2jday(&to.epoch_datetime)) else {
        return from.revolution_number_at_epoch;
    };
    let dt = minutes_since_epoch(jd0, jd1);
    let rad_per_min = 2.0 * PI / MINUTES_PER_DAY;
    let n_bar = 0.5 * (from.mean_motion_rev_per_day + to.mean_motion_rev_per_day) * rad_per_min;
    let u = |gp: &GenPerturbElementSet| {
        rem_euclid(
            deg2rad(gp.argument_of_perigee_deg + gp.mean_anomaly_deg),
            2.0 * PI,
        )
    };
    let k = round((n_bar * dt - (u(to) - u(from))) / (2.0 * PI));
    from.revolution_number_at_epoch.saturating_add(k as i64)
}

/// Residual of one observation against the fitted propagator
///
/// Eq. (9.10.4) of the math spec: observed minus computed in TEME, and
/// rotated into the RIC axes of the fitted state, R = r/|r|,
/// C = (r x v)/|r x v|, I = C x R.
///
/// # Arguments
/// * `sgp4` - The fitted propagator
/// * `obs` - The observation
///
/// # Returns
/// * `residual` - The residual
///
/// # Errors
/// * [`FitError::Sgp4`] - If SGP4 can't propagate to the observation time
fn fit_residual(sgp4: &Sgp4, obs: &CheckedObservation) -> Result<FitResidual, FitError> {
    let state = sgp4_prop_datetime(sgp4, &obs.datetime).map_err(FitError::Sgp4)?;
    let (r, v) = (&state.position_km, &state.velocity_km_per_s);
    let radial = unit(r);
    let cross_track = unit(&cross(r, v));
    let in_track = cross(&cross_track, &radial);
    let ric = |d: &[f64; 3]| [dot(d, &radial), dot(d, &in_track), dot(d, &cross_track)];
    let (position, velocity) = match &obs.measurement {
        CheckedMeasurement::State {
            position_km: position,
            velocity_km_per_s: velocity,
            ..
        } => {
            let dv: [f64; 3] = core::array::from_fn(|k| velocity[k] - v[k]);
            (Some(*position), Some(dv))
        }
        CheckedMeasurement::Position {
            position_km: position,
            ..
        } => (Some(*position), None),
    };
    let dr = position.map(|p| core::array::from_fn(|k| p[k] - r[k]));
    Ok(FitResidual {
        position_km: dr,
        velocity_km_per_s: velocity,
        position_ric_km: dr.map(|d| ric(&d)),
        velocity_ric_km_per_s: velocity.map(|dv| ric(&dv)),
    })
}

/// Largest |tau_j| over the kept observations
///
/// # Arguments
/// * `problem` - The fixed data of the fit
/// * `kept` - Input indices of the observations in the fit
///
/// # Returns
/// * `tau_max` - The largest time from the epoch \[min\]
fn kept_tau_max(problem: &LmProblem, kept: &[usize]) -> f64 {
    kept.iter()
        .map(|&j| abs(problem.taus[j]))
        .fold(0.0, f64::max)
}

/// Dot product of two vectors of unknowns
///
/// # Arguments
/// * `a` - The first vector
/// * `b` - The second vector
///
/// # Returns
/// * `dot` - The sum of the products of the entries
fn dot_unknowns(a: &[f64; UNKNOWNS], b: &[f64; UNKNOWNS]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Sum of squares of a vector
///
/// # Arguments
/// * `v` - The vector
///
/// # Returns
/// * `s` - The sum of the squared entries
fn sum_of_squares(v: &[f64]) -> f64 {
    v.iter().map(|x| x * x).sum()
}

/// Wrap an angle into [0, 360)
///
/// A tiny negative angle wraps to 360 in floating point, so that case is
/// folded back to 0.
///
/// # Arguments
/// * `angle` - The angle \[degrees\]
///
/// # Returns
/// * `wrapped` - The angle in [0, 360) \[degrees\]
fn wrap_degrees(angle: f64) -> f64 {
    let wrapped = rem_euclid(angle, 360.0);
    if wrapped >= 360.0 { 0.0 } else { wrapped }
}

/// Whether a value is finite and positive
///
/// # Arguments
/// * `x` - The value
///
/// # Returns
/// * `positive` - True if x is finite and above 0
fn is_positive(x: f64) -> bool {
    x.is_finite() && x > 0.0
}

/// Whether every component of a 3-vector is finite
///
/// # Arguments
/// * `a` - The vector
///
/// # Returns
/// * `finite` - True if no component is NaN or infinite
fn all_finite(a: &[f64; 3]) -> bool {
    a.iter().all(|x| x.is_finite())
}

/// Diagonal matrix from its diagonal
///
/// # Arguments
/// * `d` - The diagonal entries
///
/// # Returns
/// * `m` - The N x N matrix with `d` on the diagonal and zeros elsewhere
fn diagonal<const N: usize>(d: [f64; N]) -> [[f64; N]; N] {
    core::array::from_fn(|i| core::array::from_fn(|j| if i == j { d[i] } else { 0.0 }))
}

/// Dot product of two 3-vectors
///
/// # Arguments
/// * `a` - The first vector
/// * `b` - The second vector
///
/// # Returns
/// * `d` - The dot product
fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Cross product of two 3-vectors
///
/// # Arguments
/// * `a` - The first vector
/// * `b` - The second vector
///
/// # Returns
/// * `c` - The cross product a x b
fn cross(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Euclidean norm of a 3-vector
///
/// # Arguments
/// * `a` - The vector
///
/// # Returns
/// * `n` - The norm
fn norm(a: &[f64; 3]) -> f64 {
    sqrt(dot(a, a))
}

/// Unit vector along a vector
///
/// # Arguments
/// * `a` - The vector, nonzero
///
/// # Returns
/// * `u` - a/|a|
fn unit(a: &[f64; 3]) -> [f64; 3] {
    let length = norm(a);
    core::array::from_fn(|k| a[k] / length)
}

// ----------
// Unit Tests
// ----------

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::WGS72;
    use crate::math::{abs, powf};

    /// Retrograde factor for an inclination
    ///
    /// The equinoctial node vector is singular at one inclination: i = 180 degrees
    /// for f_r = +1 and i = 0 for f_r = -1. Choosing f_r = +1 up to 90 degrees and
    /// -1 above keeps every orbit at least 90 degrees from its singularity.
    ///
    /// # Arguments
    /// * `inclination` - The inclination \[rad\]
    ///
    /// # Returns
    /// * `f_r` - +1.0 for an inclination up to 90 degrees, -1.0 above
    fn retrograde_factor(inclination: f64) -> f64 {
        if inclination <= PI / 2.0 { 1.0 } else { -1.0 }
    }

    /// Convert classical elements to equinoctial elements
    ///
    /// Chooses the retrograde factor from the inclination with
    /// [`retrograde_factor`].
    ///
    /// # Arguments
    /// * `classical` - The classical elements, in GP units
    ///
    /// # Returns
    /// * `(elements, f_r)` - The equinoctial elements and the retrograde factor
    ///   they use
    fn classical_to_equinoctial(classical: &ClassicalElements) -> (EquinoctialElements, f64) {
        let deg = PI / 180.0;
        let i = classical.inclination_deg * deg;
        let raan = classical.right_ascension_of_ascending_node_deg * deg;
        let argp = classical.argument_of_perigee_deg * deg;
        let ma = classical.mean_anomaly_deg * deg;
        let f_r = retrograde_factor(i);

        // tan(i/2) = sin(i)/(1 + cos(i)), and its reciprocal sin(i)/(1 - cos(i)),
        // stay finite at both ends of the range
        let tan_half = if f_r > 0.0 {
            sin(i) / (1.0 + cos(i))
        } else {
            sin(i) / (1.0 - cos(i))
        };
        let lon_peri = argp + f_r * raan;
        let e = classical.eccentricity;

        let elements = EquinoctialElements {
            n: classical.mean_motion_rev_per_day * 2.0 * PI / MINUTES_PER_DAY,
            a_f: e * cos(lon_peri),
            a_g: e * sin(lon_peri),
            chi: tan_half * sin(raan),
            psi: tan_half * cos(raan),
            lambda: rem_euclid(ma + lon_peri, 2.0 * PI),
        };
        (elements, f_r)
    }

    /// Classical elements in GP units
    ///
    /// # Arguments
    /// * `n` - Mean motion \[revs/day\]
    /// * `e` - Eccentricity
    /// * `i` - Inclination \[degrees\]
    /// * `raan` - Right ascension of the ascending node \[degrees\]
    /// * `argp` - Argument of perigee \[degrees\]
    /// * `ma` - Mean anomaly \[degrees\]
    ///
    /// # Returns
    /// * `classical` - The elements
    fn classical(n: f64, e: f64, i: f64, raan: f64, argp: f64, ma: f64) -> ClassicalElements {
        ClassicalElements {
            mean_motion_rev_per_day: n,
            eccentricity: e,
            inclination_deg: i,
            right_ascension_of_ascending_node_deg: raan,
            argument_of_perigee_deg: argp,
            mean_anomaly_deg: ma,
        }
    }

    /// Smallest difference between two angles, allowing for the 360-degree wrap
    ///
    /// # Arguments
    /// * `a` - The first angle \[degrees\]
    /// * `b` - The second angle \[degrees\]
    ///
    /// # Returns
    /// * `d` - The absolute difference, at most 180 \[degrees\]
    fn angle_diff(a: f64, b: f64) -> f64 {
        let d = rem_euclid(a - b, 360.0);
        if d > 180.0 { 360.0 - d } else { d }
    }

    /// Two-body TEME state from classical elements, by the perifocal frame
    ///
    /// # Arguments
    /// * `ce` - The elements; the mean motion sets the semi-major axis
    /// * `mu` - The gravitational parameter \[km^3/s^2\]
    ///
    /// # Returns
    /// * `(r, v)` - The position \[km\] and velocity \[km/s\]
    fn two_body_state(ce: &ClassicalElements, mu: f64) -> ([f64; 3], [f64; 3]) {
        let deg = PI / 180.0;
        let n = ce.mean_motion_rev_per_day * 2.0 * PI / 86400.0;
        let a = powf(mu / (n * n), 1.0 / 3.0);
        let e = ce.eccentricity;
        let (i, raan, argp) = (
            ce.inclination_deg * deg,
            ce.right_ascension_of_ascending_node_deg * deg,
            ce.argument_of_perigee_deg * deg,
        );

        // Solve Kepler's equation for the eccentric anomaly
        let ma = ce.mean_anomaly_deg * deg;
        let mut ea = ma;
        for _ in 0..50 {
            ea -= (ea - e * sin(ea) - ma) / (1.0 - e * cos(ea));
        }
        let nu = 2.0 * atan2(sqrt(1.0 + e) * sin(ea / 2.0), sqrt(1.0 - e) * cos(ea / 2.0));

        // Perifocal position and velocity, then rotate by O, i and w
        let p = a * (1.0 - e * e);
        let r_pf = [
            p * cos(nu) / (1.0 + e * cos(nu)),
            p * sin(nu) / (1.0 + e * cos(nu)),
            0.0,
        ];
        let v_pf = [-sqrt(mu / p) * sin(nu), sqrt(mu / p) * (e + cos(nu)), 0.0];
        let (co, so, ci, si, cw, sw) = (cos(raan), sin(raan), cos(i), sin(i), cos(argp), sin(argp));
        let rot = [
            [co * cw - so * sw * ci, -co * sw - so * cw * ci, so * si],
            [so * cw + co * sw * ci, -so * sw + co * cw * ci, -co * si],
            [sw * si, cw * si, ci],
        ];
        let apply = |x: &[f64; 3]| -> [f64; 3] {
            core::array::from_fn(|row| (0..3).map(|k| rot[row][k] * x[k]).sum())
        };
        (apply(&r_pf), apply(&v_pf))
    }

    /// Prograde and retrograde orbits covering near-circular, near-equatorial and polar cases
    const CASES: [(f64, f64, f64, f64, f64, f64); 8] = [
        (15.5, 0.0005, 51.6, 247.4, 130.5, 325.0),
        (15.1, 0.0021, 2.47, 183.9, 236.4, 60.4),
        (1.0027, 0.0005, 0.057, 356.8, 344.5, 218.8),
        (2.006, 0.74, 63.4, 10.0, 270.0, 5.0),
        (14.2, 0.01, 90.0, 120.0, 45.0, 300.0),
        (14.6, 0.002, 98.7, 30.0, 80.0, 200.0),
        (13.0, 0.05, 140.0, 300.0, 10.0, 100.0),
        (15.0, 0.001, 179.9, 75.0, 200.0, 20.0),
    ];

    /// The retrograde factor is +1 up to 90 degrees and -1 above, for elements and states
    ///
    /// # Panics
    /// * If a factor has the wrong sign
    #[test]
    fn test_retrograde_factor() {
        let deg = PI / 180.0;
        assert_eq!(retrograde_factor(0.0), 1.0);
        assert_eq!(retrograde_factor(90.0 * deg), 1.0);
        assert_eq!(retrograde_factor(90.0001 * deg), -1.0);
        assert_eq!(retrograde_factor(PI), -1.0);
        for case in CASES {
            let ce = classical(case.0, case.1, case.2, case.3, case.4, case.5);
            let (r, v) = two_body_state(&ce, WGS72.mu);
            let expected = if case.2 <= 90.0 { 1.0 } else { -1.0 };
            assert_eq!(state_retrograde_factor(&r, &v), expected, "i = {}", case.2);
        }
    }

    /// Classical -> equinoctial -> classical and equinoctial -> classical ->
    /// equinoctial both round-trip to roundoff, prograde and retrograde
    ///
    /// # Panics
    /// * If an element or the retrograde factor isn't recovered
    #[test]
    fn test_classical_equinoctial_round_trip() {
        for case in CASES {
            let ce = classical(case.0, case.1, case.2, case.3, case.4, case.5);
            let (eq, f_r) = classical_to_equinoctial(&ce);
            assert_eq!(f_r, if case.2 <= 90.0 { 1.0 } else { -1.0 });

            let back = equinoctial_to_classical(&eq, f_r);
            assert!(
                abs(back.mean_motion_rev_per_day - ce.mean_motion_rev_per_day)
                    < 1e-13 * ce.mean_motion_rev_per_day
            );
            assert!(abs(back.eccentricity - ce.eccentricity) < 1e-15);
            assert!(
                abs(back.inclination_deg - ce.inclination_deg) < 1e-11,
                "i = {}",
                case.2
            );
            assert!(
                angle_diff(
                    back.right_ascension_of_ascending_node_deg,
                    ce.right_ascension_of_ascending_node_deg
                ) < 1e-10
            );
            assert!(angle_diff(back.argument_of_perigee_deg, ce.argument_of_perigee_deg) < 1e-8);
            assert!(angle_diff(back.mean_anomaly_deg, ce.mean_anomaly_deg) < 1e-8);

            let again = classical_to_equinoctial(&back).0;
            for (x, y) in [
                (again.n, eq.n),
                (again.a_f, eq.a_f),
                (again.a_g, eq.a_g),
                (again.chi, eq.chi),
                (again.psi, eq.psi),
            ] {
                assert!(
                    abs(x - y) < 1e-14 * (1.0 + abs(y)),
                    "i = {}: {x} vs {y}",
                    case.2
                );
            }
            assert!(abs(rem_euclid(again.lambda - eq.lambda + PI, 2.0 * PI) - PI) < 1e-13);
        }
    }

    /// Exact zeros give w = 0 and O = 0, for i = 0 with f_r = +1 and i = 180 with f_r = -1
    ///
    /// # Panics
    /// * If an angle isn't exactly zero or the mean anomaly isn't the mean longitude
    #[test]
    fn test_exact_zero_special_cases() {
        for (f_r, inclination) in [(1.0, 0.0), (-1.0, 180.0)] {
            for (a_f, a_g, chi, psi) in [(0.0, 0.0, 0.0, 0.0), (-0.0, -0.0, -0.0, -0.0)] {
                let eq = EquinoctialElements {
                    n: 0.06,
                    a_f,
                    a_g,
                    chi,
                    psi,
                    lambda: 1.0,
                };
                let ce = equinoctial_to_classical(&eq, f_r);
                assert_eq!(ce.eccentricity, 0.0);
                assert_eq!(ce.inclination_deg, inclination);
                assert_eq!(ce.argument_of_perigee_deg, 0.0);
                assert_eq!(ce.right_ascension_of_ascending_node_deg, 0.0);
                assert!(abs(ce.mean_anomaly_deg - 180.0 / PI) < 1e-12);
            }
        }

        // e = 0 with a node: w = 0 and M takes up the rest of the longitude
        let eq = EquinoctialElements {
            n: 0.06,
            a_f: 0.0,
            a_g: 0.0,
            chi: 0.3,
            psi: 0.4,
            lambda: 2.0,
        };
        let ce = equinoctial_to_classical(&eq, 1.0);
        assert_eq!(ce.argument_of_perigee_deg, 0.0);
        let raan = atan2(0.3, 0.4);
        assert!(abs(ce.mean_anomaly_deg - wrap_degrees((2.0 - raan) * 180.0 / PI)) < 1e-12);
    }

    /// Exact-zero elements propagate as the conversion intends
    ///
    /// With chi = psi = 0 the node is set to 0 and the longitude of perigee
    /// w + f_r*O is kept, so any other node with the same longitude of perigee
    /// gives the same orbit. With e = 0, w = 0 is a convention: SGP4 floors the
    /// eccentricity at 1e-6 along w, so a different w moves the orbit by up to
    /// about 2*a*1e-6.
    ///
    /// # Panics
    /// * If a node split moves the orbit by 1 mm or more, or a perigee split at
    ///   e = 0 moves it by more than the eccentricity floor allows
    #[test]
    fn test_exact_zero_propagation() {
        use crate::gp::GenPerturbElementSet;
        use crate::sgp4::{init_sgp4, sgp4_prop_delta};
        use crate::time::{DateTime, Timezone};

        let epoch = DateTime {
            year: 2024,
            month: 3,
            day: 1,
            hour: 0,
            minute: 0,
            second: 0.0,
            timezone: Timezone::UTC,
        };
        let build = |ce: &ClassicalElements, raan: f64, argp: f64, ma: f64| {
            let gp = GenPerturbElementSet {
                epoch_datetime: epoch,
                inclination_deg: ce.inclination_deg,
                right_ascension_of_ascending_node_deg: wrap_degrees(raan),
                eccentricity: ce.eccentricity,
                argument_of_perigee_deg: wrap_degrees(argp),
                mean_anomaly_deg: wrap_degrees(ma),
                mean_motion_rev_per_day: ce.mean_motion_rev_per_day,
                bstar: 1e-4,
                classification: 'U',
                ..Default::default()
            };
            init_sgp4(&gp, None).expect("valid elements")
        };
        let distance = |a: &crate::sgp4::Sgp4, b: &crate::sgp4::Sgp4, tsince: f64| {
            let s1 = sgp4_prop_delta(a, tsince).expect("propagates");
            let s2 = sgp4_prop_delta(b, tsince).expect("propagates");
            norm(&core::array::from_fn(|k| {
                s1.position_km[k] - s2.position_km[k]
            }))
        };
        let n = 15.2 * 2.0 * PI / MINUTES_PER_DAY;

        for (f_r, inclination) in [(1.0, 0.0), (-1.0, 180.0)] {
            // chi = psi = 0 with e = 0.001: O = 0, and moving O by 50 degrees
            // with w moved to keep w + f_r*O gives the same orbit
            let eq = EquinoctialElements {
                n,
                a_f: 0.0008,
                a_g: 0.0006,
                chi: 0.0,
                psi: 0.0,
                lambda: 1.0,
            };
            let ce = equinoctial_to_classical(&eq, f_r);
            assert_eq!(ce.inclination_deg, inclination);
            assert_eq!(ce.right_ascension_of_ascending_node_deg, 0.0);
            let zeroed = build(&ce, 0.0, ce.argument_of_perigee_deg, ce.mean_anomaly_deg);
            let node_split = build(
                &ce,
                50.0,
                ce.argument_of_perigee_deg - f_r * 50.0,
                ce.mean_anomaly_deg,
            );
            for tsince in [0.0, 45.0, 720.0, 1440.0] {
                let d = distance(&zeroed, &node_split, tsince);
                assert!(
                    d < 1e-6,
                    "i = {inclination}, t = {tsince}: node split {d} km"
                );
            }

            // e = 0: w = 0, and any other w differs only through the 1e-6 floor
            let eq = EquinoctialElements {
                a_f: 0.0,
                a_g: 0.0,
                ..eq
            };
            let ce = equinoctial_to_classical(&eq, f_r);
            assert_eq!(ce.argument_of_perigee_deg, 0.0);
            let zeroed = build(&ce, 0.0, 0.0, ce.mean_anomaly_deg);
            let perigee_split = build(&ce, 0.0, 37.0, ce.mean_anomaly_deg - 37.0);
            let a_km = powf(WGS72.mu / (n / 60.0 * n / 60.0), 1.0 / 3.0);
            let d = distance(&zeroed, &perigee_split, 0.0);
            assert!(
                d < 2.2 * a_km * 1e-6,
                "i = {inclination}: perigee split {d} km"
            );
        }
    }

    /// The state conversion matches the classical conversion on two-body states
    ///
    /// # Panics
    /// * If an equinoctial element from the state differs from the one from the
    ///   classical elements
    #[test]
    fn test_state_to_equinoctial() {
        for case in CASES {
            let ce = classical(case.0, case.1, case.2, case.3, case.4, case.5);
            let (expected, f_r) = classical_to_equinoctial(&ce);
            let (r, v) = two_body_state(&ce, WGS72.mu);
            let got = state_to_equinoctial(&r, &v, WGS72.mu, f_r).expect("elliptical state");

            assert!(
                abs(got.n - expected.n) < 1e-12 * expected.n,
                "i = {}: n",
                case.2
            );
            for (name, x, y) in [
                ("a_f", got.a_f, expected.a_f),
                ("a_g", got.a_g, expected.a_g),
                ("chi", got.chi, expected.chi),
                ("psi", got.psi, expected.psi),
            ] {
                assert!(
                    abs(x - y) < 1e-11 * (1.0 + abs(y)),
                    "i = {}: {name} {x} vs {y}",
                    case.2
                );
            }
            let dl = abs(rem_euclid(got.lambda - expected.lambda + PI, 2.0 * PI) - PI);
            assert!(dl < 1e-10, "i = {}: lambda off by {dl}", case.2);
        }
    }

    /// Non-elliptical and degenerate states are rejected
    ///
    /// # Panics
    /// * If a hyperbolic, parabolic, radial, zero or singular state converts
    #[test]
    fn test_state_to_equinoctial_rejects() {
        let mu = WGS72.mu;
        let r = [7000.0, 0.0, 0.0];
        let v_esc = sqrt(2.0 * mu / 7000.0);
        assert!(state_to_equinoctial(&r, &[0.0, v_esc * 1.1, 0.0], mu, 1.0).is_none());
        assert!(state_to_equinoctial(&r, &[0.0, v_esc, 0.0], mu, 1.0).is_none());
        assert!(state_to_equinoctial(&r, &[3.0, 0.0, 0.0], mu, 1.0).is_none());
        // Nearly radial and bound: e^2 = 1 - 1e-20 rounds to 1
        assert!(state_to_equinoctial(&r, &[5.0, 1e-9, 0.0], mu, 1.0).is_none());
        assert!(state_to_equinoctial(&[0.0; 3], &[0.0, 7.5, 0.0], mu, 1.0).is_none());
        // Exactly retrograde equatorial with f_r = +1 is the singular inclination
        assert!(state_to_equinoctial(&r, &[0.0, -7.5, 0.0], mu, 1.0).is_none());
        assert!(state_to_equinoctial(&r, &[0.0, -7.5, 0.0], mu, -1.0).is_some());
    }

    /// Minutes from the epoch keep microsecond precision, and the latest time is found
    ///
    /// # Panics
    /// * If a 1-microsecond offset isn't resolved, or the wrong index is chosen
    #[test]
    fn test_minutes_since_epoch_and_latest() {
        use crate::time::{DateTime, Timezone, utc2jday};
        let t = |second: f64| {
            utc2jday(&DateTime {
                year: 2025,
                month: 6,
                day: 30,
                hour: 23,
                minute: 59,
                second,
                timezone: Timezone::UTC,
            })
            .expect("valid date")
        };
        let epoch = t(10.0);
        let later = t(10.000001);
        let tau = minutes_since_epoch(epoch, later);
        assert!(
            abs(tau * 60.0 - 1e-6) < 1e-10,
            "1 us came out as {} s",
            tau * 60.0
        );
        assert_eq!(minutes_since_epoch(later, epoch), -tau);

        assert_eq!(latest_time_index(&[]), None);
        assert_eq!(latest_time_index(&[t(5.0), later, t(1.0), epoch]), Some(1));
        // Equal times: the first one wins
        assert_eq!(latest_time_index(&[t(1.0), later, later]), Some(1));
    }

    /// The fit epoch is the user's epoch or the latest observation, rounded to the TLE grid
    ///
    /// # Panics
    /// * If the wrong time is chosen, the result isn't on the grid, or a
    ///   missing epoch isn't reported
    #[test]
    fn test_fit_epoch() {
        use crate::time::{DateTime, Timezone};
        let dt = |hour, second| DateTime {
            year: 2025,
            month: 6,
            day: 30,
            hour,
            minute: 0,
            second,
            timezone: Timezone::UTC,
        };
        let times = [dt(3, 1.0), dt(9, 0.0001), dt(6, 0.0)];

        // Default: the latest observation, 09:00:00.0001 rounds to 09:00:00
        let epoch = fit_epoch(&times, None).expect("an epoch");
        assert_eq!((epoch.hour, epoch.minute, epoch.second), (9, 0, 0.0));

        // A user epoch wins, even outside the observation span, and is rounded
        // to the nearest tick: 23:00:59.9997 is 95,902,777.43 ticks, so tick
        // 95,902,777 at 23:00:59.999328
        let user = dt(23, 59.9997);
        let epoch = fit_epoch(&times, Some(&user)).expect("an epoch");
        assert_eq!((epoch.day, epoch.hour, epoch.minute), (30, 23, 0));
        assert!(
            abs(epoch.second - 59.999328) < 1e-9,
            "second {}",
            epoch.second
        );

        // No observations and no user epoch
        assert!(fit_epoch(&[], None).is_none());
        assert!(fit_epoch(&[], Some(&user)).is_some());
    }

    /// A UTC time on 2024-03-01 during the 12:00 hour
    ///
    /// # Arguments
    /// * `minute` - The minute
    /// * `second` - The second
    ///
    /// # Returns
    /// * `datetime` - The time
    fn time_at(minute: i32, second: f64) -> DateTime {
        DateTime {
            year: 2024,
            month: 3,
            day: 1,
            hour: 12,
            minute,
            second,
            timezone: Timezone::UTC,
        }
    }

    /// A LEO-like TEME state observation with the given noise
    ///
    /// # Arguments
    /// * `minute` - The minute of the observation time
    /// * `noise` - The measurement noise
    ///
    /// # Returns
    /// * `obs` - The observation
    fn state_at(minute: i32, noise: Option<FitStateNoise>) -> FitObservation {
        new_fit_observation(
            time_at(minute, 0.0),
            FitMeasurement::State {
                frame: CoordinateFrame::TEME,
                position_km: [6778.0, 0.0, 0.0],
                velocity_km_per_s: [0.0, 4.8, 5.9],
                noise,
            },
        )
    }

    /// A LEO-like TEME position observation with the given noise
    ///
    /// # Arguments
    /// * `minute` - The minute of the observation time
    /// * `noise` - The measurement noise
    ///
    /// # Returns
    /// * `obs` - The observation
    fn position_at(minute: i32, noise: Option<FitPositionNoise>) -> FitObservation {
        new_fit_observation(
            time_at(minute, 0.0),
            FitMeasurement::Position {
                frame: CoordinateFrame::TEME,
                position_km: [6778.0, 0.0, 0.0],
                noise,
            },
        )
    }

    /// A rotation matrix from three angles
    ///
    /// # Arguments
    /// * `a` - Rotation about z \[rad\]
    /// * `b` - Rotation about x \[rad\]
    /// * `c` - Rotation about z \[rad\]
    ///
    /// # Returns
    /// * `rot` - Rz(a)*Rx(b)*Rz(c)
    fn rotation(a: f64, b: f64, c: f64) -> [[f64; 3]; 3] {
        let (ca, sa, cb, sb, cc, sc) = (cos(a), sin(a), cos(b), sin(b), cos(c), sin(c));
        [
            [ca * cc - sa * cb * sc, -ca * sc - sa * cb * cc, sa * sb],
            [sa * cc + ca * cb * sc, -sa * sc + ca * cb * cc, -ca * sb],
            [sb * sc, sb * cc, cb],
        ]
    }

    /// Rotate a diagonal covariance: rot * diag(variances) * rot^T
    ///
    /// # Arguments
    /// * `rot` - The rotation matrix
    /// * `variances` - The variances along the rotated axes
    ///
    /// # Returns
    /// * `cov` - The rotated covariance, symmetric only to roundoff
    fn rotate_covariance(rot: &[[f64; 3]; 3], variances: [f64; 3]) -> [[f64; 3]; 3] {
        core::array::from_fn(|i| {
            core::array::from_fn(|j| (0..3).map(|k| rot[i][k] * variances[k] * rot[j][k]).sum())
        })
    }

    /// Check that a factor reproduces a covariance
    ///
    /// Entry (i, j) of F*F^T must match the covariance to 1e-13 times d_i*d_j,
    /// with d_i the root mean variance of the 3-vector holding component i,
    /// which covers roundoff in every block.
    ///
    /// # Arguments
    /// * `f` - The factor \[N x N\]
    /// * `cov` - The covariance it should reproduce \[N x N\]
    ///
    /// # Panics
    /// * If F*F^T differs from `cov`
    fn assert_factor<const N: usize>(f: &[[f64; N]; N], cov: &[[f64; N]; N]) {
        let scale: [f64; N] = core::array::from_fn(|i| {
            let b = 3 * (i / 3);
            sqrt((cov[b][b] + cov[b + 1][b + 1] + cov[b + 2][b + 2]) / 3.0)
        });
        for i in 0..N {
            for j in 0..N {
                let fft: f64 = (0..N).map(|k| f[i][k] * f[j][k]).sum();
                let tol = 1e-13 * scale[i] * scale[j];
                assert!(
                    abs(fft - cov[i][j]) <= tol,
                    "entry ({i}, {j}): {fft} against {}",
                    cov[i][j]
                );
            }
        }
    }

    /// The default options have the documented values and validate
    ///
    /// # Panics
    /// * If a default differs from the documented value or fails validation
    #[test]
    fn test_default_options() {
        let opts = FitOptions::default();
        assert!(opts.epoch.is_none());
        assert!(opts.initial_guess.is_none());
        assert_eq!(opts.metadata, GpMetadata::default());
        assert_eq!(opts.metadata.name, None);
        assert_eq!(opts.bstar_prior_center, None);
        assert_eq!(opts.bstar_prior_width, 1e-2);
        assert_eq!(opts.outlier_cutoff, Some(10.0));
        assert_eq!(opts.max_rejected_fraction, 0.25);
        assert!(opts.max_iterations >= 1);
        assert_eq!(opts.tolerance, 1e-3);
        assert_eq!(opts.initial_damping, 1e-3);
        assert_eq!(opts.max_damping, 1e10);
        assert!(opts.wgs.is_none());
        assert!(validate_options(&opts).is_ok());
    }

    /// Each out-of-range option is named, and the first in order wins
    ///
    /// # Panics
    /// * If an invalid option passes or the wrong field is named
    #[test]
    fn test_invalid_options() {
        type Mutate = fn(&mut FitOptions);
        let cases: [(Mutate, &str); 25] = [
            (|o| o.bstar_prior_width = 0.0, "bstar_prior_width"),
            (|o| o.bstar_prior_width = -1e-3, "bstar_prior_width"),
            (|o| o.bstar_prior_width = f64::NAN, "bstar_prior_width"),
            (|o| o.bstar_prior_width = f64::INFINITY, "bstar_prior_width"),
            (
                |o| o.bstar_prior_center = Some(f64::NAN),
                "bstar_prior_center",
            ),
            (
                |o| o.bstar_prior_center = Some(f64::NEG_INFINITY),
                "bstar_prior_center",
            ),
            (|o| o.outlier_cutoff = Some(2.99), "outlier_cutoff"),
            (|o| o.outlier_cutoff = Some(f64::NAN), "outlier_cutoff"),
            (|o| o.outlier_cutoff = Some(f64::INFINITY), "outlier_cutoff"),
            (|o| o.max_rejected_fraction = 0.0, "max_rejected_fraction"),
            (|o| o.max_rejected_fraction = 0.5, "max_rejected_fraction"),
            (
                |o| o.max_rejected_fraction = f64::NAN,
                "max_rejected_fraction",
            ),
            (|o| o.max_iterations = 0, "max_iterations"),
            (|o| o.tolerance = 0.0, "tolerance"),
            (|o| o.tolerance = f64::INFINITY, "tolerance"),
            (|o| o.initial_damping = 0.0, "initial_damping"),
            (|o| o.initial_damping = f64::NAN, "initial_damping"),
            (|o| o.max_damping = -1.0, "max_damping"),
            (|o| o.max_damping = f64::INFINITY, "max_damping"),
            (|o| o.initial_damping = 1e10, "max_damping"),
            (|o| o.initial_damping = 1e11, "max_damping"),
            (|o| o.epoch = Some(time_at(60, 0.0)), "epoch"),
            (|o| o.epoch = Some(time_at(0, 61.0)), "epoch"),
            (
                |o| {
                    let mut early = time_at(0, 0.0);
                    early.year = 1500;
                    o.epoch = Some(early)
                },
                "epoch",
            ),
            (
                |o| {
                    o.bstar_prior_width = 0.0;
                    o.epoch = Some(time_at(60, 0.0))
                },
                "bstar_prior_width",
            ),
        ];
        for (mutate, expected) in cases {
            let mut opts = FitOptions::default();
            mutate(&mut opts);
            match validate_options(&opts) {
                Err(FitError::InvalidOptions { field }) => assert_eq!(field, expected),
                other => panic!("{expected}: got {other:?}"),
            }
        }

        // Legal edge values pass: negative B*, the minimum cutoff, rejection off
        let mut opts = FitOptions {
            bstar_prior_center: Some(-1e-3),
            outlier_cutoff: Some(3.0),
            max_rejected_fraction: 0.499,
            max_iterations: 1,
            epoch: Some(time_at(0, 60.5)),
            ..FitOptions::default()
        };
        assert!(validate_options(&opts).is_ok());
        opts.outlier_cutoff = None;
        assert!(validate_options(&opts).is_ok());
    }

    /// Invalid values, times and noise give `InvalidObservation` with the right index
    ///
    /// # Panics
    /// * If an invalid observation passes or the wrong index is reported
    #[test]
    fn test_invalid_observation() {
        let nan = f64::NAN;
        let mut bad: Vec<FitObservation> = Vec::new();

        // Non-finite position or velocity
        let mut obs = state_at(0, None);
        if let FitMeasurement::State {
            position_km: position,
            ..
        } = &mut obs.measurement
        {
            position[1] = nan;
        }
        bad.push(obs);
        let mut obs = state_at(0, None);
        if let FitMeasurement::State {
            velocity_km_per_s: velocity,
            ..
        } = &mut obs.measurement
        {
            velocity[2] = f64::INFINITY;
        }
        bad.push(obs);
        let mut obs = position_at(0, None);
        if let FitMeasurement::Position {
            position_km: position,
            ..
        } = &mut obs.measurement
        {
            position[0] = f64::NEG_INFINITY;
        }
        bad.push(obs);

        // Invalid times: month 13, second 61, NaN second, before the Gregorian calendar
        for change in [
            |t: &mut DateTime| t.month = 13,
            |t: &mut DateTime| t.second = 61.0,
            |t: &mut DateTime| t.second = f64::NAN,
            |t: &mut DateTime| t.year = 1500,
        ] {
            let mut obs = position_at(0, None);
            change(&mut obs.datetime);
            bad.push(obs);
        }

        // Invalid sigmas: negative, NaN, infinite, and one whose square overflows
        for sigma in [-1e-3, nan, f64::INFINITY, 1e200] {
            bad.push(position_at(0, Some(FitPositionNoise::Sigma(sigma))));
            bad.push(state_at(
                0,
                Some(FitStateNoise::Sigmas {
                    position_km: 0.01,
                    velocity_km_per_s: sigma,
                }),
            ));
            bad.push(state_at(
                0,
                Some(FitStateNoise::Sigmas {
                    position_km: sigma,
                    velocity_km_per_s: 1e-5,
                }),
            ));
        }

        // Invalid position covariances: non-finite, asymmetric beyond the
        // tolerance, a negative eigenvalue, and a zero block with a nonzero
        // entry
        let id = diagonal([1.0; 3]);
        let mut non_finite = id;
        non_finite[0][2] = nan;
        let mut asymmetric = id;
        asymmetric[0][1] = 1e-9;
        let indefinite = [[1.0, 2.0, 0.0], [2.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let cancelling = diagonal([1.0, -1.0, 0.0]);
        for cov in [
            non_finite,
            asymmetric,
            indefinite,
            cancelling,
            diagonal([-1.0; 3]),
        ] {
            bad.push(position_at(0, Some(FitPositionNoise::Covariance(cov))));
        }

        // A negative variance inside the tolerance of a huge block is still
        // rejected
        bad.push(position_at(
            0,
            Some(FitPositionNoise::Covariance(diagonal([
                -2.5, 4.5e12, 4.5e12,
            ]))),
        ));

        // Invalid state covariances. A negative eigenvalue confined to the
        // velocity block is caught although it is tiny beside the position
        // variances; a test against the whole trace would hide it
        let mut velocity_indefinite = diagonal([1.0, 1.0, 1.0, 1e-6, 1e-6, 1e-6]);
        velocity_indefinite[3][4] = 2e-6;
        velocity_indefinite[4][3] = 2e-6;
        let mut zero_velocity_correlated = diagonal([1.0, 1.0, 1.0, 0.0, 0.0, 0.0]);
        zero_velocity_correlated[0][3] = 1e-3;
        zero_velocity_correlated[3][0] = 1e-3;
        let mut rv_asymmetric = diagonal([1.0, 1.0, 1.0, 1e-6, 1e-6, 1e-6]);
        rv_asymmetric[1][4] = 1e-4;
        rv_asymmetric[4][1] = 1e-4 + 1e-14;
        for cov in [velocity_indefinite, zero_velocity_correlated, rv_asymmetric] {
            bad.push(state_at(0, Some(FitStateNoise::Covariance(cov))));
        }

        // Each bad observation, placed second, is reported at index 1
        for (case, obs) in bad.iter().enumerate() {
            let observations = [state_at(1, None), *obs, state_at(2, None)];
            match validate_input(&observations, &FitOptions::default()) {
                Err(FitError::InvalidObservation { index }) => assert_eq!(index, 1, "case {case}"),
                other => panic!("case {case}: got {other:?}"),
            }
        }
    }

    /// Valid noise forms are accepted, factored and equal where equivalent
    ///
    /// # Panics
    /// * If valid noise is rejected or equivalent forms differ
    #[test]
    fn test_noise_accepted() {
        let checked_noise = |obs: &FitObservation| -> CheckedMeasurement {
            validate_observation(0, obs).expect("valid").measurement
        };

        // A sigma of 0 and an all-zero covariance equal no noise
        let none = checked_noise(&position_at(0, None));
        assert_eq!(
            none,
            checked_noise(&position_at(0, Some(FitPositionNoise::Sigma(0.0))))
        );
        assert_eq!(
            none,
            checked_noise(&position_at(
                0,
                Some(FitPositionNoise::Covariance([[0.0; 3]; 3]))
            ))
        );
        let none = checked_noise(&state_at(0, None));
        let zero_sigmas = FitStateNoise::Sigmas {
            position_km: 0.0,
            velocity_km_per_s: -0.0,
        };
        assert_eq!(none, checked_noise(&state_at(0, Some(zero_sigmas))));

        // A diagonal covariance equals the sigma form
        assert_eq!(
            checked_noise(&position_at(0, Some(FitPositionNoise::Sigma(0.1)))),
            checked_noise(&position_at(
                0,
                Some(FitPositionNoise::Covariance(diagonal([0.1 * 0.1; 3])))
            ))
        );
        let sigmas = FitStateNoise::Sigmas {
            position_km: 0.01,
            velocity_km_per_s: 1e-5,
        };
        let diag = FitStateNoise::Covariance(diagonal(core::array::from_fn(|i| {
            if i < 3 { 0.01 * 0.01 } else { 1e-5 * 1e-5 }
        })));
        assert_eq!(
            checked_noise(&state_at(0, Some(sigmas))),
            checked_noise(&state_at(0, Some(diag)))
        );

        // Rotated from RIC sigmas into TEME: anisotropic (10 m against 10 km)
        // and singular (one zero sigma), asymmetric at roundoff. All pass, and
        // the factor reproduces the covariance up to the shift
        let rot = rotation(0.7, 1.1, -2.3);
        for variances in [[1e-4, 100.0, 100.0], [0.0, 1.0, 1.0], [0.0, 0.0, 4.0]] {
            let cov = rotate_covariance(&rot, variances);
            let CheckedMeasurement::Position { sensor_factor, .. } =
                checked_noise(&position_at(0, Some(FitPositionNoise::Covariance(cov))))
            else {
                panic!("expected a position")
            };
            assert_factor(&sensor_factor, &cov);
        }

        // A state covariance with position-velocity correlation, the velocity
        // block in its own units, and a zero velocity block
        let mut correlated = diagonal([1.0, 1.0, 1.0, 1e-6, 1e-6, 1e-6]);
        correlated[0][3] = 0.9e-3;
        correlated[3][0] = 0.9e-3;
        let zero_velocity = diagonal([1.0, 1.0, 1.0, 0.0, 0.0, 0.0]);
        for cov in [correlated, zero_velocity] {
            let CheckedMeasurement::State { sensor_factor, .. } =
                checked_noise(&state_at(0, Some(FitStateNoise::Covariance(cov))))
            else {
                panic!("expected a state")
            };
            assert_factor(&sensor_factor, &cov);
        }
    }

    /// The set needs a full state or 3 distinct position times
    ///
    /// # Panics
    /// * If a set with too few observations passes or a sufficient one fails
    #[test]
    fn test_too_few_observations() {
        let too_few: [&[FitObservation]; 4] = [
            &[],
            &[position_at(0, None), position_at(1, None)],
            &[
                position_at(0, None),
                position_at(0, None),
                position_at(0, None),
            ],
            &[
                position_at(0, None),
                position_at(1, None),
                position_at(0, None),
            ],
        ];
        for (case, observations) in too_few.iter().enumerate() {
            assert!(
                matches!(
                    validate_input(observations, &FitOptions::default()),
                    Err(FitError::TooFewObservations)
                ),
                "case {case}"
            );
        }

        let enough: [&[FitObservation]; 5] = [
            &[state_at(0, None)],
            &[
                position_at(0, None),
                position_at(1, None),
                position_at(2, None),
            ],
            &[
                position_at(0, None),
                position_at(0, None),
                position_at(1, None),
                position_at(2, None),
            ],
            &[state_at(0, None), position_at(1, None)],
            &[state_at(0, None), state_at(0, None)],
        ];
        for (case, observations) in enough.iter().enumerate() {
            let checked = validate_input(observations, &FitOptions::default()).expect("enough");
            assert_eq!(checked.len(), observations.len(), "case {case}");
        }

        // Positions 1 microsecond apart are distinct times
        let mut close = [
            position_at(0, None),
            position_at(0, None),
            position_at(0, None),
        ];
        close[1].datetime.second = 1e-6;
        close[2].datetime.second = 2e-6;
        assert!(validate_input(&close, &FitOptions::default()).is_ok());

        // Options are checked first, then observations, then the count
        let opts = FitOptions {
            max_iterations: 0,
            ..FitOptions::default()
        };
        assert!(matches!(
            validate_input(&[], &opts),
            Err(FitError::InvalidOptions {
                field: "max_iterations"
            })
        ));
        let mut invalid = position_at(0, None);
        invalid.datetime.month = 0;
        assert!(matches!(
            validate_input(&[invalid], &FitOptions::default()),
            Err(FitError::InvalidObservation { index: 0 })
        ));
    }

    /// A mixed list of measurement kinds validates in input order, values kept
    ///
    /// # Panics
    /// * If a kind, value, time or the order is not kept
    #[test]
    fn test_mixed_measurements() {
        let sigma = FitPositionNoise::Sigma(0.1);
        let observations = [
            position_at(3, Some(sigma)),
            state_at(1, None),
            position_at(2, None),
        ];
        let checked = validate_input(&observations, &FitOptions::default()).expect("valid");

        assert_eq!(checked.len(), 3);
        for (obs, check) in observations.iter().zip(&checked) {
            assert_eq!(check.time, utc2jday(&obs.datetime).unwrap());
        }
        assert_eq!(
            checked[0].measurement,
            CheckedMeasurement::Position {
                position_km: [6778.0, 0.0, 0.0],
                sensor_factor: checked_noise_factor(&diagonal([0.1 * 0.1; 3])).unwrap(),
            }
        );
        assert_eq!(
            checked[1].measurement,
            CheckedMeasurement::State {
                position_km: [6778.0, 0.0, 0.0],
                velocity_km_per_s: [0.0, 4.8, 5.9],
                sensor_factor: [[0.0; 6]; 6],
            }
        );
        assert!(matches!(
            checked[2].measurement,
            CheckedMeasurement::Position { .. }
        ));
    }

    /// Error messages, the hand-written Debug and the error source
    ///
    /// # Panics
    /// * If a message, Debug output or source is wrong
    #[test]
    fn test_fit_error_traits() {
        use alloc::format;
        use alloc::string::ToString;
        use core::error::Error;

        let err = FitError::InvalidObservation { index: 4 };
        assert!(err.to_string().starts_with("observation 4 "));
        assert_eq!(format!("{err:?}"), "InvalidObservation { index: 4 }");
        assert!(err.source().is_none());

        let err = FitError::InvalidOptions { field: "epoch" };
        assert!(err.to_string().contains("`epoch`"));

        let err = FitError::Sgp4(Sgp4Error::SatelliteDecayed);
        assert_eq!(format!("{err:?}"), "Sgp4(SatelliteDecayed)");
        assert!(err.source().is_some());

        for err in [
            FitError::TooFewObservations,
            FitError::StartingGuessFailed,
            FitError::Underdetermined,
        ] {
            let message = err.to_string();
            assert!(
                message.starts_with(|c: char| c.is_ascii_lowercase()),
                "{message}"
            );
            assert!(!message.ends_with('.'), "{message}");
        }
    }

    /// Mean motion in rad/min from rev/day
    ///
    /// # Arguments
    /// * `revs_per_day` - The mean motion \[revs/day\]
    ///
    /// # Returns
    /// * `n` - The mean motion \[rad/min\]
    fn rad_per_min(revs_per_day: f64) -> f64 {
        revs_per_day * 2.0 * PI / MINUTES_PER_DAY
    }

    /// The checked form of an observation that must validate
    ///
    /// # Arguments
    /// * `obs` - The observation
    ///
    /// # Returns
    /// * `checked` - The checked observation
    ///
    /// # Panics
    /// * If the observation fails validation
    fn checked(obs: &FitObservation) -> CheckedObservation {
        validate_observation(0, obs).expect("valid observation")
    }

    /// L_j reproduces the measurement noise plus the model-error term
    ///
    /// # Panics
    /// * If L_j*L_j^T differs from Eqs. (9.3.1)-(9.3.2) of the math spec or a velocity sigma is off
    #[test]
    fn test_noise_factor_model() {
        // No measurement noise: velocity sigma n0 * sigma_model, about 1.1 m/s
        // in LEO and 0.07 m/s at GEO
        for (revs_per_day, sigma_v) in [(15.5, 1.127e-3), (1.0027, 7.29e-5)] {
            let n0 = rad_per_min(revs_per_day);
            let NoiseFactor::State(l) = noise_factor(&checked(&state_at(0, None)).measurement, n0)
            else {
                panic!("expected a state")
            };
            let var_v = (n0 / 60.0) * (n0 / 60.0);
            assert_lower_positive(&l);
            assert_factor(&l, &diagonal([1.0, 1.0, 1.0, var_v, var_v, var_v]));
            assert!(abs(l[3][3] / sigma_v - 1.0) < 1e-3);
        }

        // A position's factor doesn't depend on n0
        let position = checked(&position_at(0, None)).measurement;
        let NoiseFactor::Position(l) = noise_factor(&position, rad_per_min(15.5)) else {
            panic!("expected a position")
        };
        assert_factor(&l, &diagonal([1.0; 3]));
        assert_eq!(
            noise_factor(&position, rad_per_min(1.0)),
            NoiseFactor::Position(l)
        );

        // Measurement noise is added to the model term, correlations included
        let n0 = rad_per_min(15.5);
        let var_v = (n0 / 60.0) * (n0 / 60.0);
        let mut cov = diagonal([0.04, 0.04, 0.04, 1e-8, 1e-8, 1e-8]);
        cov[1][4] = 1e-5;
        cov[4][1] = 1e-5;
        let obs = checked(&state_at(0, Some(FitStateNoise::Covariance(cov))));
        let NoiseFactor::State(l) = noise_factor(&obs.measurement, n0) else {
            panic!("expected a state")
        };
        let mut total = cov;
        for (i, row) in total.iter_mut().enumerate() {
            row[i] += if i < 3 { 1.0 } else { var_v };
        }
        assert_lower_positive(&l);
        assert_factor(&l, &total);
    }

    /// Equivalent noise forms give the same L_j, and L_j whitens
    ///
    /// # Panics
    /// * If equivalent forms differ or a whitened norm differs from the
    ///   rotated weights
    #[test]
    fn test_noise_forms_agree() {
        let n0 = rad_per_min(15.5);
        let model = |obs: &FitObservation| noise_factor(&checked(obs).measurement, n0);

        // Sigma, diagonal covariance, and zero noise against none
        let sigma = model(&position_at(0, Some(FitPositionNoise::Sigma(0.3))));
        let cov = FitPositionNoise::Covariance(diagonal([0.3 * 0.3; 3]));
        assert_eq!(sigma, model(&position_at(0, Some(cov))));
        assert_eq!(
            model(&position_at(0, None)),
            model(&position_at(0, Some(FitPositionNoise::Sigma(0.0))))
        );
        let sigmas = FitStateNoise::Sigmas {
            position_km: 0.3,
            velocity_km_per_s: 2e-4,
        };
        let cov = FitStateNoise::Covariance(diagonal(core::array::from_fn(|i| {
            if i < 3 { 0.3 * 0.3 } else { 2e-4 * 2e-4 }
        })));
        assert_eq!(
            model(&state_at(0, Some(sigmas))),
            model(&state_at(0, Some(cov)))
        );
        let zero = FitStateNoise::Sigmas {
            position_km: 0.0,
            velocity_km_per_s: 0.0,
        };
        assert_eq!(model(&state_at(0, None)), model(&state_at(0, Some(zero))));

        // A rotated, anisotropic covariance (10 m against 10 km) and a
        // singular one: |L^-1*y|^2 = sum_k (rot^T*y)_k^2 / (variance_k + 1),
        // up to the shift of about 1e-12 of the mean variance
        let rot = rotation(0.7, 1.1, -2.3);
        let y = [1.3, -0.4, 2.2];
        for variances in [[1e-4, 100.0, 100.0], [0.0, 0.0, 4.0]] {
            let noise = FitPositionNoise::Covariance(rotate_covariance(&rot, variances));
            let NoiseFactor::Position(l) = model(&position_at(0, Some(noise))) else {
                panic!("expected a position")
            };
            let expected: f64 = (0..3)
                .map(|k| {
                    let along: f64 = (0..3).map(|i| rot[i][k] * y[i]).sum();
                    along * along / (variances[k] + 1.0)
                })
                .sum();
            let rho = normalized_residual(&l, &y);
            assert!(abs(3.0 * rho * rho / expected - 1.0) < 1e-10);
        }
    }

    /// The same error in every component scores the same rho for a position
    /// and a state
    ///
    /// # Panics
    /// * If the two normalized residuals differ
    #[test]
    fn test_outlier_normalization() {
        let n0 = rad_per_min(15.5);
        let sigma_v = n0 / 60.0;
        let factors = noise_factors(
            &[checked(&position_at(0, None)), checked(&state_at(0, None))],
            n0,
        );
        let (NoiseFactor::Position(l_pos), NoiseFactor::State(l_state)) = (factors[0], factors[1])
        else {
            panic!("expected a position then a state")
        };

        // A 40 km glitch in every component, velocity in its own sigma units
        let glitch = 40.0;
        let y_pos = [glitch; 3];
        let y_state: [f64; 6] =
            core::array::from_fn(|i| if i < 3 { glitch } else { glitch * sigma_v });
        let rho_pos = normalized_residual(&l_pos, &y_pos);
        let rho_state = normalized_residual(&l_state, &y_state);
        assert!(abs(rho_pos / glitch - 1.0) < 1e-12);
        assert!(abs(rho_state / rho_pos - 1.0) < 1e-12);

        // Without the sqrt(m_j) normalization the state would score sqrt(2) higher
        let raw = |rho: f64, m: f64| rho * sqrt(m);
        assert!(abs(raw(rho_state, 6.0) / raw(rho_pos, 3.0) - sqrt(2.0)) < 1e-12);
    }

    /// Every observation that passes validation has a usable noise factor
    ///
    /// # Panics
    /// * If a factor is not finite or not lower triangular with a positive
    ///   diagonal, or an accurate axis loses its weight
    #[test]
    fn test_noise_factor_extremes() {
        let n0 = rad_per_min(1.0027);
        let position_factor = |cov: [[f64; 3]; 3]| {
            let obs = checked(&position_at(0, Some(FitPositionNoise::Covariance(cov))));
            let NoiseFactor::Position(l) = noise_factor(&obs.measurement, n0) else {
                panic!("expected a position")
            };
            assert!(l.iter().flatten().all(|x| x.is_finite()));
            assert_lower_positive(&l);
            l
        };

        // A 10 m range axis beside 1e6 km cross-range axes, rotated into
        // TEME: the range axis keeps its weight, 1/(1e-4 + 1) per km^2. A
        // diagonal shift of 1e-12 of the mean variance would have added
        // about 0.7 km^2 to it
        let rot = rotation(0.7, 1.1, -2.3);
        let l = position_factor(rotate_covariance(&rot, [1e-4, 1e12, 1e12]));
        let range_axis = [rot[0][0], rot[1][0], rot[2][0]];
        let rho = normalized_residual(&l, &range_axis);
        assert!(abs(3.0 * rho * rho * (1e-4 + 1.0) - 1.0) < 1e-3);

        // Variances near the top of the f64 range don't overflow, including
        // a singular, rotated one
        let l = position_factor(diagonal([1e300; 3]));
        assert!(abs(l[0][0] / 1e150 - 1.0) < 1e-12);
        position_factor(rotate_covariance(&rot, [0.0, 1e300, 1e300]));
    }

    /// Check that a factor is lower triangular with a positive diagonal
    ///
    /// # Arguments
    /// * `l` - The factor \[N x N\]
    ///
    /// # Panics
    /// * If an entry above the diagonal is nonzero or a diagonal entry is not
    ///   positive
    fn assert_lower_positive<const N: usize>(l: &[[f64; N]; N]) {
        for (i, row) in l.iter().enumerate() {
            assert!(row[i] > 0.0, "diagonal entry {i} is {}", row[i]);
            for (j, x) in row.iter().enumerate().skip(i + 1) {
                assert_eq!(*x, 0.0, "entry ({i}, {j}) above the diagonal");
            }
        }
    }

    /// Orekit cross-check TLEs O1 to O5 (Section 9.11 of the math spec)
    ///
    /// The element sets of Orekit's TLE generation tests, used as data only;
    /// no Orekit code is used.
    ///
    /// # References
    /// - [Orekit](https://www.orekit.org), Apache License 2.0:
    ///   `FixedPointTleGenerationAlgorithmTest` and
    ///   `LeastSquaresTleGenerationAlgorithmTest`
    const OREKIT_TLES: [(&str, &str); 5] = [
        (
            "1 31135U 07013A   11003.00000000  .00000816  00000+0  47577-4 0    11",
            "2 31135   2.4656 183.9084 0021119 236.4164  60.4567 15.10546832    15",
        ),
        (
            "1 27508U 02040A   12021.25695307 -.00000113  00000-0  10000-3 0  7326",
            "2 27508   0.0571 356.7800 0005033 344.4621 218.7816  1.00271798 34501",
        ),
        (
            "1 25544U 98067A   21035.14486477  .00001026  00000-0  26816-4 0  9998",
            "2 25544  51.6455 280.7636 0002243 335.6496 186.1723 15.48938788267977",
        ),
        (
            "1 05709U 71116A   21105.62692147  .00000088  00000-0  00000-0 0  9999",
            "2 05709  10.8207 310.3659 0014139  71.9531 277.0561  0.99618926100056",
        ),
        (
            "1 33153U 08034A   21327.46310733 -.00000207  00000+0  00000+0 0  9990",
            "2 33153   0.0042  20.7353 0003042 213.9370 323.2156  1.00270917 48929",
        ),
    ];

    /// Day of year in 2024 at which every synthetic truth has its epoch (1 March, 12:00)
    const TRUTH_DAY: f64 = 61.5;

    /// A time in 2024 from a fractional day of year
    ///
    /// # Arguments
    /// * `doy` - The day of year, 1.0 at the start of 1 January
    ///
    /// # Returns
    /// * `datetime` - The UTC time
    ///
    /// # Panics
    /// * If the day is out of range
    fn day(doy: f64) -> DateTime {
        crate::time::dayofyr2utc(2024, doy).expect("valid day of year")
    }

    /// Truth propagator from an Orekit TLE, with its epoch moved to [`TRUTH_DAY`]
    ///
    /// # Arguments
    /// * `case` - Index into [`OREKIT_TLES`]
    ///
    /// # Returns
    /// * `truth` - The propagator
    ///
    /// # Panics
    /// * If the TLE doesn't parse or initialize
    fn truth(case: usize) -> Sgp4 {
        let (line1, line2) = OREKIT_TLES[case];
        let mut gp = crate::gp::from_tle_lines(line1, line2, None)
            .expect("valid TLE")
            .gp;
        gp.epoch_datetime = day(TRUTH_DAY);
        init_sgp4(&gp, None).expect("valid elements")
    }

    /// Molniya-type truth at [`TRUTH_DAY`]: 12-hour, e = 0.74, half-day resonant
    ///
    /// # Returns
    /// * `truth` - The propagator
    ///
    /// # Panics
    /// * If the elements don't initialize
    fn molniya() -> Sgp4 {
        let gp = GenPerturbElementSet {
            epoch_datetime: day(TRUTH_DAY),
            mean_motion_rev_per_day: 2.006,
            eccentricity: 0.74,
            inclination_deg: 63.4,
            right_ascension_of_ascending_node_deg: 10.0,
            argument_of_perigee_deg: 270.0,
            mean_anomaly_deg: 5.0,
            bstar: 1e-4,
            classification: 'U',
            ..Default::default()
        };
        init_sgp4(&gp, None).expect("valid elements")
    }

    /// Observation of a truth propagator at a time
    ///
    /// # Arguments
    /// * `truth` - The truth propagator
    /// * `doy` - The observation time, as a 2024 day of year
    /// * `with_velocity` - True for a full state, false for a position
    ///
    /// # Returns
    /// * `obs` - The noise-free observation
    ///
    /// # Panics
    /// * If SGP4 can't propagate to the time
    fn observe(truth: &Sgp4, doy: f64, with_velocity: bool) -> FitObservation {
        let datetime = day(doy);
        let state = sgp4_prop_datetime(truth, &datetime).expect("propagates");
        let measurement = if with_velocity {
            FitMeasurement::State {
                frame: CoordinateFrame::TEME,
                position_km: state.position_km,
                velocity_km_per_s: state.velocity_km_per_s,
                noise: None,
            }
        } else {
            FitMeasurement::Position {
                frame: CoordinateFrame::TEME,
                position_km: state.position_km,
                noise: None,
            }
        };
        new_fit_observation(datetime, measurement)
    }

    /// Observations of a truth every `step` minutes from a start time
    ///
    /// # Arguments
    /// * `truth` - The truth propagator
    /// * `start` - The first time, as a 2024 day of year
    /// * `step` - Minutes between observations
    /// * `count` - The number of observations
    /// * `with_velocity` - True for full states, false for positions
    ///
    /// # Returns
    /// * `observations` - The noise-free observations, in time order
    fn observe_every(
        truth: &Sgp4,
        start: f64,
        step: f64,
        count: usize,
        with_velocity: bool,
    ) -> Vec<FitObservation> {
        (0..count)
            .map(|k| {
                observe(
                    truth,
                    start + k as f64 * step / MINUTES_PER_DAY,
                    with_velocity,
                )
            })
            .collect()
    }

    /// Add an offset to an observation's position
    ///
    /// # Arguments
    /// * `obs` - The observation
    /// * `dr` - The offset \[km\]
    fn glitch_position(obs: &mut FitObservation, dr: [f64; 3]) {
        match &mut obs.measurement {
            FitMeasurement::State {
                position_km: position,
                ..
            }
            | FitMeasurement::Position {
                position_km: position,
                ..
            } => {
                for k in 0..3 {
                    position[k] += dr[k];
                }
            }
        }
    }

    /// Fit epoch and checked observations, as `fit_gp` will build them
    ///
    /// # Arguments
    /// * `observations` - The observations
    /// * `opts` - The fit options
    ///
    /// # Returns
    /// * `(checked, epoch, epoch_jd)` - The checked observations and the fit epoch
    ///
    /// # Panics
    /// * If the input is invalid
    fn prepare(
        observations: &[FitObservation],
        opts: &FitOptions,
    ) -> (Vec<CheckedObservation>, DateTime, (f64, f64)) {
        let checked = validate_input(observations, opts).expect("valid input");
        let times: Vec<DateTime> = observations.iter().map(|obs| obs.datetime).collect();
        let epoch = fit_epoch(&times, opts.epoch.as_ref()).expect("valid epoch");
        (checked, epoch, utc2jday(&epoch).unwrap())
    }

    /// Starting guess for a set of observations
    ///
    /// # Arguments
    /// * `observations` - The observations
    /// * `opts` - The fit options
    ///
    /// # Returns
    /// * `result` - The starting guess or its error
    fn guess(
        observations: &[FitObservation],
        opts: &FitOptions,
    ) -> Result<StartingGuess, FitError> {
        let (checked, epoch, _) = prepare(observations, opts);
        starting_guess(&checked, &epoch, opts)
    }

    /// Starting candidates built from a set of observations
    ///
    /// # Arguments
    /// * `observations` - The observations
    /// * `opts` - The fit options
    ///
    /// # Returns
    /// * `candidates` - The candidates from [`data_candidates`]
    fn candidates(observations: &[FitObservation], opts: &FitOptions) -> Vec<Candidate> {
        let (checked, epoch, epoch_jd) = prepare(observations, opts);
        data_candidates(&checked, &epoch, epoch_jd, prior_center(opts), &WGS72)
    }

    /// Options with a user epoch
    ///
    /// # Arguments
    /// * `doy` - The epoch, as a 2024 day of year
    ///
    /// # Returns
    /// * `opts` - Default options with the epoch set
    fn epoch_opts(doy: f64) -> FitOptions {
        FitOptions {
            epoch: Some(day(doy)),
            ..FitOptions::default()
        }
    }

    /// Distance between the positions of two propagators at a time
    ///
    /// # Arguments
    /// * `a` - The first propagator
    /// * `b` - The second propagator
    /// * `datetime` - The time
    ///
    /// # Returns
    /// * `d` - The position difference \[km\]
    ///
    /// # Panics
    /// * If either can't propagate
    fn distance(a: &Sgp4, b: &Sgp4, datetime: &DateTime) -> f64 {
        let sa = sgp4_prop_datetime(a, datetime).expect("propagates");
        let sb = sgp4_prop_datetime(b, datetime).expect("propagates");
        norm(&core::array::from_fn(|k| {
            sa.position_km[k] - sb.position_km[k]
        }))
    }

    /// The fixed-point loop recovers the Orekit cases
    ///
    /// O1 to O4 come back from their state at epoch within the Orekit
    /// fixed-point tolerances, and the hard case O5 converges to the same root
    /// as its TLE.
    ///
    /// # Panics
    /// * If an element is off by more than the tolerance, or O5 doesn't
    ///   converge to its TLE's elements
    #[test]
    fn test_fixed_point_orekit() {
        // Orekit's relative tolerances for O1 and O2; O3 and O4 reproduce
        // their TLE lines in Orekit, which the 1e-8 here is well inside
        let tolerances = [5.2e-9, 9.2e-8, 1e-8, 1e-8];
        for (case, tol) in tolerances.iter().enumerate() {
            let (line1, line2) = OREKIT_TLES[case];
            let tle = crate::gp::from_tle_lines(line1, line2, None).unwrap();
            let epoch = tle.gp.epoch_datetime;
            let state = sgp4_prop_delta(&tle, 0.0).unwrap();
            let fp = fixed_point(
                &state.position_km,
                &state.velocity_km_per_s,
                &epoch,
                0.0,
                &WGS72,
            )
            .expect("loop runs");
            assert!(fp.mismatch < 1.0, "O{}: q = {}", case + 1, fp.mismatch);
            assert_eq!(fp.sgp4.branches, tle.branches);

            let gp = element_set(&fp.elements, fp.retrograde_factor, 0.0, &epoch);
            let pairs = [
                (gp.mean_motion_rev_per_day, tle.gp.mean_motion_rev_per_day),
                (gp.eccentricity, tle.gp.eccentricity),
                (gp.inclination_deg, tle.gp.inclination_deg),
                (
                    gp.right_ascension_of_ascending_node_deg,
                    tle.gp.right_ascension_of_ascending_node_deg,
                ),
                (gp.argument_of_perigee_deg, tle.gp.argument_of_perigee_deg),
                (gp.mean_anomaly_deg, tle.gp.mean_anomaly_deg),
            ];
            for (k, (got, want)) in pairs.iter().enumerate() {
                let rel = abs(got - want) / abs(*want);
                assert!(
                    rel < *tol,
                    "O{} element {k}: relative error {rel}",
                    case + 1
                );
            }
        }

        // O5 (i = 0.0042 degrees), Orekit's hard case: the lunisolar
        // periodics move the node vector by more than its own length, and the
        // identity step alone stalls about 13 m short; Broyden converges
        let (line1, line2) = OREKIT_TLES[4];
        let tle = crate::gp::from_tle_lines(line1, line2, None).unwrap();
        let state = sgp4_prop_delta(&tle, 0.0).unwrap();
        let fp = fixed_point(
            &state.position_km,
            &state.velocity_km_per_s,
            &tle.gp.epoch_datetime,
            0.0,
            &WGS72,
        )
        .expect("loop runs");
        assert!(fp.mismatch < 1.0, "O5: q = {}", fp.mismatch);
        assert_eq!(fp.sgp4.branches, tle.branches);

        // Same root as the TLE, compared in equinoctial elements because the
        // node of a 0.0042-degree orbit is poorly defined
        let ce = classical(
            tle.gp.mean_motion_rev_per_day,
            tle.gp.eccentricity,
            tle.gp.inclination_deg,
            tle.gp.right_ascension_of_ascending_node_deg,
            tle.gp.argument_of_perigee_deg,
            tle.gp.mean_anomaly_deg,
        );
        let (want, f_r) = classical_to_equinoctial(&ce);
        assert_eq!(fp.retrograde_factor, f_r);
        let got = element_vector(&fp.elements);
        let want_v = element_vector(&want);
        assert!(abs(got[0] / want_v[0] - 1.0) < 1e-10, "O5 n");
        for k in 1..5 {
            assert!(
                abs(got[k] - want_v[k]) < 1e-10,
                "O5 element {k}: {} against {}",
                got[k],
                want_v[k]
            );
        }
        assert!(abs(wrap_pi(got[5] - want_v[5])) < 1e-9, "O5 lambda");
    }

    /// A target that isn't an ellipse gives no fixed point
    ///
    /// # Panics
    /// * If a hyperbolic state yields a result
    #[test]
    fn test_fixed_point_rejects_hyperbolic() {
        let epoch = day(TRUTH_DAY);
        let r = [7000.0, 0.0, 0.0];
        assert!(fixed_point(&r, &[0.0, 12.0, 0.0], &epoch, 0.0, &WGS72).is_none());
    }

    /// The two-loop path reproduces the propagated source state
    ///
    /// The guess matches SGP4's source state propagated to the epoch for a
    /// 0.43 ms offset, several hours, an epoch outside the observation span,
    /// and deep-space orbits, and the branch choices are recorded at the epoch.
    ///
    /// # Panics
    /// * If a guess misses its target or records the wrong flags
    #[test]
    fn test_two_loop_paths() {
        // 0.43 ms offset: the default epoch rounds 12:00:00.000431 down to
        // 12:00:00, and the guess matches the single loop at the epoch
        let iss = truth(2);
        let mut source = day(TRUTH_DAY);
        source.second = 0.000431;
        let state = sgp4_prop_datetime(&iss, &source).unwrap();
        let obs = new_fit_observation(
            source,
            FitMeasurement::State {
                frame: CoordinateFrame::TEME,
                position_km: state.position_km,
                velocity_km_per_s: state.velocity_km_per_s,
                noise: None,
            },
        );
        let g = guess(&[obs], &FitOptions::default()).expect("guess");
        let epoch = day(TRUTH_DAY);
        let at_epoch = sgp4_prop_datetime(&iss, &epoch).unwrap();
        let single = fixed_point(
            &at_epoch.position_km,
            &at_epoch.velocity_km_per_s,
            &epoch,
            0.0,
            &WGS72,
        )
        .expect("loop runs");
        for minutes in [0.0, -60.0] {
            let d = distance(
                &g.sgp4,
                &single.sgp4,
                &day(TRUTH_DAY + minutes / MINUTES_PER_DAY),
            );
            assert!(d < 1e-6, "0.43 ms offset: {d} km at {minutes} min");
        }

        // Several hours, epochs outside the span, and deep space: the guess
        // reproduces the first loop's state propagated to the epoch
        // The GEO truth (i = 0.057 degrees) is near-equatorial, as O5 is
        let cases = [
            (truth(2), TRUTH_DAY - 0.25, TRUTH_DAY, 1e-7),
            (truth(2), TRUTH_DAY, TRUTH_DAY + 3.0, 1e-7),
            (truth(2), TRUTH_DAY, TRUTH_DAY - 3.0, 1e-7),
            (truth(1), TRUTH_DAY - 0.5, TRUTH_DAY, 1e-7),
            (molniya(), TRUTH_DAY - 0.5, TRUTH_DAY, 1e-7),
        ];
        for (truth, source_day, epoch_day, tol) in cases {
            let obs = observe(&truth, source_day, true);
            let g = guess(&[obs], &epoch_opts(epoch_day)).expect("guess");
            let FitMeasurement::State {
                position_km: position,
                velocity_km_per_s: velocity,
                ..
            } = obs.measurement
            else {
                unreachable!()
            };
            let first = fixed_point(&position, &velocity, &obs.datetime, 0.0, &WGS72).unwrap();
            let epoch = day(epoch_day);
            let target = sgp4_prop_datetime(&first.sgp4, &epoch).unwrap();
            let got = sgp4_prop_delta(&g.sgp4, 0.0).unwrap();
            let dr = norm(&core::array::from_fn(|k| {
                got.position_km[k] - target.position_km[k]
            }));
            assert!(dr < tol, "source {source_day}, epoch {epoch_day}: {dr} km");
            assert_eq!(live_branches(&g.branches), live_branches(&truth.branches));
            assert_eq!(g.retrograde_factor, 1.0);
            assert_eq!(g.source, Some(0));
            assert_eq!(g.bstar, 0.0);

            // B*0 = 0 against the truth's B*: visible, but small
            let d = distance(&g.sgp4, &truth, &epoch);
            assert!(
                d < 20.0,
                "source {source_day}, epoch {epoch_day}: {d} km from truth"
            );
        }
        assert!(molniya().half_day_resonance && truth(1).whole_day_resonance);
    }

    /// An initial GP set is the only candidate
    ///
    /// Its state at the epoch starts the fit, and SGP4 errors on it are
    /// reported.
    ///
    /// # Panics
    /// * If the guess doesn't come from the initial GP set or an error is wrong
    #[test]
    fn test_initial_guess_start() {
        let iss = truth(2);
        let observations = observe_every(&iss, TRUTH_DAY + 0.1, 10.0, 5, false);
        let mut opts = FitOptions {
            initial_guess: Some(iss.gp.clone()),
            ..FitOptions::default()
        };
        let g = guess(&observations, &opts).expect("guess");
        let epoch = day(TRUTH_DAY + 0.1 + 40.0 / MINUTES_PER_DAY);
        assert!(distance(&g.sgp4, &iss, &epoch) < 1e-7);
        assert_eq!(g.source, None);
        assert_eq!(g.scores, None);
        assert_eq!(g.n0, g.elements.n);
        assert_eq!(g.bstar, iss.gp.bstar);

        let mut bad = iss.gp.clone();
        bad.mean_motion_rev_per_day = 0.0;
        opts.initial_guess = Some(bad);
        assert!(matches!(
            guess(&observations, &opts),
            Err(FitError::Sgp4(Sgp4Error::InvalidMeanMotion))
        ));
    }

    /// B*0 is the prior center if set, else the initial GP set's B*, else 0
    ///
    /// # Panics
    /// * If the precedence is wrong
    #[test]
    fn test_prior_center() {
        let mut opts = FitOptions::default();
        assert_eq!(prior_center(&opts), 0.0);
        let gp = truth(2).gp;
        let bstar = gp.bstar;
        opts.initial_guess = Some(gp);
        assert_eq!(prior_center(&opts), bstar);
        opts.bstar_prior_center = Some(-3e-4);
        assert_eq!(prior_center(&opts), -3e-4);
    }

    /// Full states become candidates in order
    ///
    /// Least stated noise first, then nearest the epoch, one per distinct
    /// time.
    ///
    /// # Panics
    /// * If the candidate order or the distinct-time rule is wrong
    #[test]
    fn test_state_candidates() {
        // The three states nearest the epoch carry 1 km of stated noise, so
        // the accurate ones further out are the candidates
        let iss = truth(2);
        let mut observations = observe_every(&iss, TRUTH_DAY, 10.0, 6, true);
        for obs in &mut observations[3..] {
            if let FitMeasurement::State { noise, .. } = &mut obs.measurement {
                *noise = Some(FitStateNoise::Sigmas {
                    position_km: 1.0,
                    velocity_km_per_s: 1e-3,
                });
            }
        }
        let (checked, _, epoch_jd) = prepare(&observations, &FitOptions::default());
        assert_eq!(state_order(&checked, epoch_jd), [2, 1, 0, 5, 4, 3]);
        let sources: Vec<usize> = candidates(&observations, &FitOptions::default())
            .iter()
            .map(|c| c.source)
            .collect();
        assert_eq!(sources, [2, 1, 0]);

        // Two states at the same time give one candidate
        let observations = [
            observe(&iss, TRUTH_DAY, true),
            observe(&iss, TRUTH_DAY, true),
            observe(&iss, TRUTH_DAY - 0.01, true),
        ];
        let sources: Vec<usize> = candidates(&observations, &FitOptions::default())
            .iter()
            .map(|c| c.source)
            .collect();
        assert_eq!(sources, [0, 2]);
    }

    /// A glitch on the nearest state, or on the two nearest, loses the scoring
    ///
    /// # Panics
    /// * If a glitched candidate wins
    #[test]
    fn test_glitched_states_lose() {
        let iss = truth(2);
        let clean = observe_every(&iss, TRUTH_DAY, 10.0, 36, true);
        let last = clean.len() - 1;

        // Clean data: the three nearest states score almost alike
        let g = guess(&clean, &FitOptions::default()).expect("guess");
        assert!(g.source >= Some(last - 2));

        let mut observations = clean.clone();
        glitch_position(&mut observations[last], [100.0, 0.0, 0.0]);
        let g = guess(&observations, &FitOptions::default()).expect("guess");
        assert!(g.source == Some(last - 1) || g.source == Some(last - 2));
        let scores = g.scores.expect("scored");
        assert!(scores[last] > 10.0 && median(&scores) < 0.1);

        glitch_position(&mut observations[last - 1], [0.0, -50.0, 20.0]);
        let g = guess(&observations, &FitOptions::default()).expect("guess");
        assert_eq!(g.source, Some(last - 2));
    }

    /// The velocity term uses n0, the median candidate mean motion
    ///
    /// The velocity sigma is n0*sigma_model in LEO and at GEO, and a velocity
    /// glitch on one of the 3 nearest states keeps n0 within the other two.
    ///
    /// # Panics
    /// * If n0 or a velocity sigma is off
    #[test]
    fn test_n0_velocity_term() {
        for case in [2, 1] {
            let truth = truth(case);
            let observations = observe_every(&truth, TRUTH_DAY, 30.0, 4, true);
            let opts = FitOptions::default();
            let g = guess(&observations, &opts).expect("guess");
            let motions: Vec<f64> = candidates(&observations, &opts)
                .iter()
                .map(|c| c.guess.elements.n)
                .collect();
            assert_eq!(motions.len(), 3);
            assert_eq!(g.n0, median(&motions));
            let kozai = rad_per_min(truth.gp.mean_motion_rev_per_day);
            assert!(
                abs(g.n0 / kozai - 1.0) < 1e-6,
                "n0 {} against {kozai}",
                g.n0
            );
            for l in &g.noise {
                let NoiseFactor::State(l) = l else {
                    panic!("expected a state")
                };
                assert!(abs(l[3][3] / (g.n0 / 60.0 * MODEL_ERROR_SIGMA) - 1.0) < 1e-12);
            }
        }

        // A 3% (about 230 m/s) along-track velocity glitch on the
        // second-nearest state, which raises its apogee
        let iss = truth(2);
        let mut observations = observe_every(&iss, TRUTH_DAY, 30.0, 3, true);
        if let FitMeasurement::State {
            velocity_km_per_s: velocity,
            ..
        } = &mut observations[1].measurement
        {
            for v in velocity.iter_mut() {
                *v *= 1.03;
            }
        }
        let opts = FitOptions::default();
        let motions: Vec<f64> = candidates(&observations, &opts)
            .iter()
            .map(|c| c.guess.elements.n)
            .collect();
        assert_eq!(motions.len(), 3);
        let g = guess(&observations, &opts).expect("guess");
        let (lo, hi) = (motions[0].min(motions[2]), motions[0].max(motions[2]));
        assert!(abs(motions[1] - motions[0]) > 100.0 * (hi - lo));
        assert!(g.n0 >= lo && g.n0 <= hi);
    }

    /// The median and the winner rule, including exact ties
    ///
    /// # Panics
    /// * If a median or a winner is wrong
    #[test]
    fn test_median_and_best_candidate() {
        assert_eq!(median(&[3.0, 1.0, 2.0]), 2.0);
        assert_eq!(median(&[4.0, 1.0, 2.0, 3.0]), 2.5);
        assert_eq!(median(&[f64::INFINITY, 1.0, 2.0]), 2.0);
        assert_eq!(median(&[]), f64::INFINITY);

        // Lowest median, then source nearer the epoch, then the earlier candidate
        assert_eq!(
            best_candidate(&[(2.0, 0.0), (1.0, 5.0), (1.0, 2.0)]),
            Some(2)
        );
        assert_eq!(best_candidate(&[(1.0, 2.0), (1.0, 2.0)]), Some(0));
        assert_eq!(best_candidate(&[(f64::INFINITY, 0.0), (3.0, 9.0)]), Some(1));
        assert_eq!(best_candidate(&[(f64::INFINITY, 0.0)]), None);
        assert_eq!(best_candidate(&[]), None);
    }

    /// Gibbs and Herrick-Gibbs velocities
    ///
    /// Gibbs is exact on two-body positions, and Herrick-Gibbs accurate on
    /// close ones.
    ///
    /// # Panics
    /// * If a velocity is off
    #[test]
    fn test_gibbs_and_herrick_gibbs() {
        let mu = WGS72.mu;
        // Herrick-Gibbs on 0.5 degrees of mean anomaly, about 4 degrees of
        // true anomaly near the HEO perigee
        for (case, spacing) in [(CASES[0], 20.0), (CASES[3], 10.0), (CASES[6], 30.0)] {
            let at = |dm: f64| {
                let ce = classical(case.0, case.1, case.2, case.3, case.4, case.5 + dm);
                two_body_state(&ce, mu)
            };
            let seconds = |dm: f64| dm / 360.0 * 86400.0 / case.0;
            let (r1, _) = at(-spacing);
            let (r2, v2) = at(0.0);
            let (r3, _) = at(spacing);
            let v = gibbs(&r1, &r2, &r3, mu).expect("not degenerate");
            let err = norm(&core::array::from_fn(|k| v[k] - v2[k]));
            assert!(err < 1e-10, "Gibbs: {err} km/s");

            let (r1, _) = at(-0.5);
            let (r3, _) = at(0.5);
            let v = herrick_gibbs(&r1, &r2, &r3, seconds(0.5), seconds(0.5), mu);
            let err = norm(&core::array::from_fn(|k| v[k] - v2[k])) / norm(&v2);
            assert!(err < 1e-5, "Herrick-Gibbs: relative error {err}");
        }
        assert!(
            gibbs(
                &[7000.0, 0.0, 0.0],
                &[7000.0, 0.0, 0.0],
                &[7000.0, 0.0, 0.0],
                mu
            )
            .is_none()
        );
    }

    /// The triple checks and the method switch
    ///
    /// Direction, coplanarity, span cap, timing and the switch between Gibbs
    /// and Herrick-Gibbs, and the timing check on an e = 0.74 orbit near
    /// perigee and near apogee.
    ///
    /// # Panics
    /// * If a check accepts a bad triple or rejects a good one
    #[test]
    fn test_triple_checks() {
        let mu = WGS72.mu;
        let leo = CASES[0];
        let at = |ce: (f64, f64, f64, f64, f64, f64), dm: f64| {
            two_body_state(&classical(ce.0, ce.1, ce.2, ce.3, ce.4, ce.5 + dm), mu).0
        };
        let seconds = |n: f64, dm: f64| dm / 360.0 * 86400.0 / n;
        let dt = seconds(leo.0, 20.0);
        let (r1, r2, r3) = (at(leo, -20.0), at(leo, 0.0), at(leo, 20.0));
        assert!(triple_velocity(&r1, &r2, &r3, dt, dt, mu).is_some());

        // Direction: r3 between r1 and r2
        let r_back = at(leo, -10.0);
        assert!(triple_velocity(&r1, &r2, &r_back, dt, dt, mu).is_none());

        // Coplanarity: r2 tilted 2 degrees out of the plane fails, 0.5 passes
        let normal = cross(&r1, &r3);
        let tilt = |degrees: f64| -> [f64; 3] {
            let a = degrees * PI / 180.0;
            let (rn, nn) = (norm(&r2), norm(&normal));
            core::array::from_fn(|k| cos(a) * r2[k] + sin(a) * rn * normal[k] / nn)
        };
        assert!(triple_velocity(&r1, &tilt(2.0), &r3, dt, dt, mu).is_none());
        assert!(triple_velocity(&r1, &tilt(0.5), &r3, dt, dt, mu).is_some());

        // Span cap: legs of 50 degrees
        let dt50 = seconds(leo.0, 50.0);
        assert!(triple_velocity(&at(leo, -50.0), &r2, &at(leo, 50.0), dt50, dt50, mu).is_none());

        // Timing: the same geometry one orbit later
        let orbit = 86400.0 / leo.0;
        assert!(triple_velocity(&r1, &r2, &r3, dt + orbit, dt, mu).is_none());

        // Method switch: one leg each side of 3 degrees
        let (r_a, r_b) = (at(leo, -2.0), at(leo, 5.0));
        let (dt_a, dt_b) = (seconds(leo.0, 2.0), seconds(leo.0, 5.0));
        assert!(triple_velocity(&r_a, &r2, &r_b, dt_a, dt_b, mu).is_none());
        let r_c = at(leo, 2.0);
        assert!(triple_velocity(&r_a, &r2, &r_c, dt_a, dt_a, mu).is_some());

        // HEO, e = 0.74: near perigee and near apogee the timing check passes
        // with margin
        let heo = CASES[3];
        for (center, dm) in [(-5.0, 1.0), (175.0, 12.0)] {
            let ra = at(heo, center - dm);
            let rb = at(heo, center);
            let rc = at(heo, center + dm);
            let dt = seconds(heo.0, dm);
            for (p, q) in [(&ra, &rb), (&rb, &rc)] {
                let theta = separation(p, q);
                let r_mean = 0.5 * (norm(p) + norm(q));
                let ratio = dt / (theta / sqrt(mu / (r_mean * r_mean * r_mean)));
                assert!(
                    ratio > 1.0 / 2.5 && ratio < 2.5,
                    "M = {center}: timing ratio {ratio}, leg {} degrees",
                    theta * 180.0 / PI
                );
            }
            assert!(
                triple_velocity(&ra, &rb, &rc, dt, dt, mu).is_some(),
                "M = {center}"
            );
        }
    }

    /// Triples from positions only
    ///
    /// Three independent triples with balanced legs, the second-to-last
    /// position skipped as a middle point at the default epoch, and a start
    /// near the truth.
    ///
    /// # Panics
    /// * If the triples overlap, are unbalanced, or start far from the truth
    #[test]
    fn test_triples_from_positions() {
        let iss = truth(2);
        let observations = observe_every(&iss, TRUTH_DAY, 1.0, 100, false);
        let (checked, _, _) = prepare(&observations, &FitOptions::default());
        let found = candidates(&observations, &FitOptions::default());
        assert_eq!(found.len(), 3);
        let mut seen = alloc::vec![false; observations.len()];
        for c in &found {
            assert_eq!(c.used.len(), 3);
            assert_eq!(c.used[1], c.source);
            assert!(c.source < observations.len() - 2);
            for &j in &c.used {
                assert!(!seen[j], "observation {j} used twice");
                seen[j] = true;
            }
            let [r1, r2, r3] =
                [0, 1, 2].map(|k| observed_position(&checked[c.used[k]].measurement));
            let (t12, t23) = (separation(&r1, &r2), separation(&r2, &r3));
            assert!(t12.max(t23) <= TRIPLE_LEG_BALANCE * t12.min(t23));
            assert!(t12 + t23 < TRIPLE_SPAN_CAP);
        }

        let g = guess(&observations, &FitOptions::default()).expect("guess");
        let epoch = observations[99].datetime;
        let d = distance(&g.sgp4, &iss, &epoch);
        assert!(d < 50.0, "triple start {d} km from truth");
        assert!(median(&g.scores.unwrap()) < 50.0);
    }

    /// States far from the epoch come first, and triples near it top them up
    ///
    /// # Panics
    /// * If the candidate sources are wrong
    #[test]
    fn test_states_then_triples() {
        let iss = truth(2);
        let mut observations = alloc::vec![
            observe(&iss, TRUTH_DAY - 2.0, true),
            observe(&iss, TRUTH_DAY - 1.9, true),
        ];
        observations.extend(observe_every(&iss, TRUTH_DAY, 1.0, 60, false));
        let found = candidates(&observations, &FitOptions::default());
        let sources: Vec<usize> = found.iter().map(|c| c.source).collect();
        assert_eq!(sources[..2], [1, 0]);
        assert_eq!(found.len(), 3);
        assert_eq!(found[2].used.len(), 3);
        assert!(guess(&observations, &FitOptions::default()).is_ok());
    }

    /// The nearest middle point failing coplanarity is skipped for the next
    ///
    /// # Panics
    /// * If the glitched middle point is used as a source
    #[test]
    fn test_triple_coplanarity_skip() {
        let iss = truth(2);
        let mut observations = observe_every(&iss, TRUTH_DAY, 1.0, 100, false);

        // 500 km along the orbit normal, about 4 degrees out of the plane
        let state = sgp4_prop_datetime(&iss, &observations[50].datetime).unwrap();
        let h = cross(&state.position_km, &state.velocity_km_per_s);
        let hn = norm(&h);
        glitch_position(
            &mut observations[50],
            core::array::from_fn(|k| 500.0 * h[k] / hn),
        );
        let opts = epoch_opts(TRUTH_DAY + 50.0 / MINUTES_PER_DAY);
        let found = candidates(&observations, &opts);
        assert_eq!(found[0].source, 49);
        assert!(found.iter().all(|c| !c.used.contains(&50)));
    }

    /// Positions from several passes: every triple comes from one pass
    ///
    /// # Panics
    /// * If a triple straddles two passes
    #[test]
    fn test_triples_from_passes() {
        let iss = truth(2);
        let mut observations = Vec::new();
        for start in [0.0, 100.0, 200.0] {
            observations.extend(observe_every(
                &iss,
                TRUTH_DAY + start / MINUTES_PER_DAY,
                1.0,
                11,
                false,
            ));
        }
        let found = candidates(&observations, &FitOptions::default());
        assert!(!found.is_empty());
        for c in &found {
            let pass = |j: usize| j / 11;
            assert!(
                c.used.iter().all(|&j| pass(j) == pass(c.source)),
                "{:?}",
                c.used
            );
        }
        assert!(guess(&observations, &FitOptions::default()).is_ok());
    }

    /// Glitched triples lose the scoring
    ///
    /// A glitched position spoils at most one triple, and a glitched single
    /// state among many positions loses to a triple.
    ///
    /// # Panics
    /// * If a glitched candidate wins
    #[test]
    fn test_glitched_triples_lose() {
        let iss = truth(2);
        let clean = observe_every(&iss, TRUTH_DAY, 1.0, 100, false);

        // The glitch lands in the first triple, whose start then scores worst
        let first = candidates(&clean, &FitOptions::default())[0].used.clone();
        let mut observations = clean.clone();
        glitch_position(&mut observations[first[1]], [0.0, 0.0, 30.0]);
        let found = candidates(&observations, &FitOptions::default());
        let spoiled = found.iter().filter(|c| c.used.contains(&first[1])).count();
        assert!(spoiled <= 1);
        let g = guess(&observations, &FitOptions::default()).expect("guess");
        let winner = found.iter().find(|c| Some(c.source) == g.source).unwrap();
        assert!(!winner.used.contains(&first[1]));

        // A single state with a 100 km glitch
        let mut observations = clean;
        let mut state = observe(&iss, TRUTH_DAY + 99.5 / MINUTES_PER_DAY, true);
        glitch_position(&mut state, [100.0, 0.0, 0.0]);
        observations.push(state);
        let g = guess(&observations, &FitOptions::default()).expect("guess");
        assert_eq!(
            candidates(&observations, &FitOptions::default())[0].source,
            100
        );
        assert_ne!(g.source, Some(100));
    }

    /// Fewer triples, or none
    ///
    /// Too few positions for 3 triples give fewer candidates, and positions
    /// with no passing triple and no state give StartingGuessFailed.
    ///
    /// # Panics
    /// * If the candidate count or the error is wrong
    #[test]
    fn test_few_triples() {
        let iss = truth(2);
        let observations = observe_every(&iss, TRUTH_DAY, 5.0, 5, false);
        assert_eq!(candidates(&observations, &FitOptions::default()).len(), 1);
        assert!(guess(&observations, &FitOptions::default()).is_ok());

        // One position per orbit: every leg fails the timing check
        let observations = observe_every(&iss, TRUTH_DAY, 100.0, 4, false);
        assert!(candidates(&observations, &FitOptions::default()).is_empty());
        assert!(matches!(
            guess(&observations, &FitOptions::default()),
            Err(FitError::StartingGuessFailed)
        ));

        // A hyperbolic state and no positions
        let obs = new_fit_observation(
            day(TRUTH_DAY),
            FitMeasurement::State {
                frame: CoordinateFrame::TEME,
                position_km: [7000.0, 0.0, 0.0],
                velocity_km_per_s: [0.0, 12.0, 0.0],
                noise: None,
            },
        );
        assert!(matches!(
            guess(&[obs], &FitOptions::default()),
            Err(FitError::StartingGuessFailed)
        ));
    }

    /// Sun-synchronous truth at [`TRUTH_DAY`]: retrograde, i = 98.7 degrees
    ///
    /// # Returns
    /// * `truth` - The propagator
    ///
    /// # Panics
    /// * If the elements don't initialize
    fn sun_synchronous() -> Sgp4 {
        let gp = GenPerturbElementSet {
            epoch_datetime: day(TRUTH_DAY),
            mean_motion_rev_per_day: 14.6,
            eccentricity: 0.002,
            inclination_deg: 98.7,
            right_ascension_of_ascending_node_deg: 30.0,
            argument_of_perigee_deg: 80.0,
            mean_anomaly_deg: 200.0,
            bstar: 5e-5,
            classification: 'U',
            ..Default::default()
        };
        init_sgp4(&gp, None).expect("valid elements")
    }

    /// Minimal sets of positions give a start
    ///
    /// Three or four positions in one pass, evenly or unevenly spaced, because
    /// a triple needs legs in the same method's range, not balanced ones.
    ///
    /// # Panics
    /// * If a set gives no start or a start far from the truth
    #[test]
    fn test_minimal_position_sets() {
        let iss = truth(2);
        for minutes in [
            alloc::vec![0.0, 5.0, 10.0],
            alloc::vec![0.0, 3.0, 10.0],
            alloc::vec![0.0, 8.5, 10.5, 12.5],
        ] {
            let observations: Vec<FitObservation> = minutes
                .iter()
                .map(|m| observe(&iss, TRUTH_DAY + m / MINUTES_PER_DAY, false))
                .collect();
            let g = guess(&observations, &FitOptions::default())
                .unwrap_or_else(|e| panic!("{minutes:?}: {e:?}"));
            let last = observations.last().unwrap().datetime;
            let d = distance(&g.sgp4, &iss, &last);
            assert!(d < 50.0, "{minutes:?}: start {d} km from truth");
        }
    }

    /// Pairing of a triple's legs
    ///
    /// Widest shorter leg, matched by ratio, in one method's range, balanced
    /// in the strict pass, with distinct outer points.
    ///
    /// # Panics
    /// * If a pair is wrong
    #[test]
    fn test_leg_pairs() {
        let deg = PI / 180.0;
        let legs = |list: &[(usize, f64)]| -> Vec<(usize, f64)> {
            list.iter().map(|&(j, t)| (j, t * deg)).collect()
        };

        // 1 degree is nearer 20 by difference, but in the other method's range
        let pairs = leg_pairs(&legs(&[(0, 20.0)]), &legs(&[(1, 1.0), (2, 40.0)]), true);
        assert_eq!(pairs, [(0, 2)]);

        // 37 degrees (ratio 1.85) beats 4 (ratio 5)
        let pairs = leg_pairs(&legs(&[(0, 20.0)]), &legs(&[(1, 4.0), (2, 37.0)]), true);
        assert_eq!(pairs, [(0, 2)]);

        // A ratio of 3 passes only in the relaxed pass
        let (left, right) = (legs(&[(0, 10.0)]), legs(&[(1, 30.0)]));
        assert!(leg_pairs(&left, &right, true).is_empty());
        assert_eq!(leg_pairs(&left, &right, false), [(0, 1)]);

        // Legs on either side of the switch angle never pair
        assert!(leg_pairs(&legs(&[(0, 2.0)]), &legs(&[(1, 10.0)]), false).is_empty());

        // Ranked by the shorter leg, with distinct outer points
        let left = legs(&[(0, 20.0), (3, 19.0), (4, 10.0)]);
        let right = legs(&[(1, 20.0), (2, 12.0)]);
        assert_eq!(leg_pairs(&left, &right, true), [(0, 1), (4, 2)]);
    }

    /// A glitched last position doesn't spoil the middle points near it
    ///
    /// # Panics
    /// * If no triple is found or the glitched point is used
    #[test]
    fn test_glitched_endpoint() {
        let iss = truth(2);
        let mut observations = observe_every(&iss, TRUTH_DAY, 1.0, 21, false);
        let last = observations.len() - 1;
        let state = sgp4_prop_datetime(&iss, &observations[last].datetime).unwrap();
        let h = cross(&state.position_km, &state.velocity_km_per_s);
        let hn = norm(&h);
        glitch_position(
            &mut observations[last],
            core::array::from_fn(|k| 500.0 * h[k] / hn),
        );
        let found = candidates(&observations, &FitOptions::default());
        assert!(!found.is_empty());
        assert!(found.iter().all(|c| !c.used.contains(&last)));
    }

    /// Middle points with the least stated position noise come first
    ///
    /// # Panics
    /// * If a noisy point is used as a middle point while accurate ones remain
    #[test]
    fn test_triple_noise_order() {
        let iss = truth(2);
        let mut observations = observe_every(&iss, TRUTH_DAY, 1.0, 100, false);
        for obs in &mut observations[70..] {
            if let FitMeasurement::Position { noise, .. } = &mut obs.measurement {
                *noise = Some(FitPositionNoise::Sigma(50.0));
            }
        }
        let found = candidates(&observations, &FitOptions::default());
        assert_eq!(found.len(), 3);
        assert!(
            found.iter().all(|c| c.source < 70),
            "{:?}",
            found.iter().map(|c| c.source).collect::<Vec<_>>()
        );
    }

    /// Gibbs returns nothing for points on no conic about the origin
    ///
    /// # Panics
    /// * If an inward glitch on the middle point gives a velocity
    #[test]
    fn test_gibbs_sign_checks() {
        let deg = PI / 180.0;
        let at = |r: f64, angle: f64| [r * cos(angle * deg), r * sin(angle * deg), 0.0];
        let (r1, r3) = (at(7000.0, 0.0), at(7000.0, 10.0));
        assert!(gibbs(&r1, &at(7000.0, 5.0), &r3, WGS72.mu).is_some());
        assert!(gibbs(&r1, &at(6950.0, 5.0), &r3, WGS72.mu).is_none());
    }

    /// The Kepler time-of-flight check
    ///
    /// Accepts a real triple and rejects one whose leg wraps an orbit,
    /// including a wrap near an e = 0.74 apogee that passes the
    /// circular-orbit timing screen.
    ///
    /// # Panics
    /// * If the check is wrong
    #[test]
    fn test_kepler_times() {
        let mu = WGS72.mu;
        let deg = PI / 180.0;
        let (n, e) = (2.006, 0.74);
        let period = 86400.0 / n;
        let mean_anomaly = |nu_deg: f64| {
            let nu = nu_deg * deg;
            let ea = 2.0 * atan2(sqrt(1.0 - e) * sin(nu / 2.0), sqrt(1.0 + e) * cos(nu / 2.0));
            rem_euclid(ea - e * sin(ea), 2.0 * PI) / deg
        };
        let at =
            |nu: f64| two_body_state(&classical(n, e, 63.4, 10.0, 270.0, mean_anomaly(nu)), mu).0;
        let time = |nu: f64| mean_anomaly(nu) / 360.0 * period;

        // A real triple across apogee
        let (r1, r2, r3) = (at(160.0), at(180.0), at(200.0));
        let (dt21, dt32) = (time(180.0) - time(160.0), time(200.0) - time(180.0));
        let v2 = gibbs(&r1, &r2, &r3, mu).unwrap();
        assert!(kepler_times_ok(&r1, &r2, &r3, &v2, dt21, dt32, mu));
        assert!(!kepler_times_ok(
            &r1,
            &r2,
            &r3,
            &v2,
            dt21 + period,
            dt32,
            mu
        ));

        // The review's wrap: 200 degrees, then 160 degrees one orbit later,
        // passes the timing screen but not the time of flight
        let (ra, rb) = (at(200.0), at(160.0));
        let dt = period - (time(200.0) - time(160.0));
        assert!(leg_timing_ok(&ra, &rb, separation(&ra, &rb), dt, mu));
        let rc = at(120.0);
        let dt_c = period - (time(160.0) - time(120.0));
        let v = gibbs(&ra, &rb, &rc, mu).unwrap();
        assert!(!kepler_times_ok(&ra, &rb, &rc, &v, dt, dt_c, mu));
    }

    /// The Broyden helpers and `wrap_pi`
    ///
    /// The step solves J*d = g, and a singular or non-finite J gives none; the
    /// update maps the step to the observed change and skips zero, tiny and
    /// non-finite inputs; `wrap_pi` keeps small angles exact.
    ///
    /// # Panics
    /// * If a helper is wrong
    #[test]
    fn test_broyden_helpers() {
        let gap = [1.0, -2.0, 3.0, 0.5, -0.25, 1e-3];
        let step = broyden_step(&diagonal([1.0; 6]), &gap).unwrap();
        for k in 0..6 {
            assert!(abs(step[k] - gap[k]) < 1e-15);
        }
        let mut singular = diagonal([1.0; 6]);
        singular[5][5] = 0.0;
        assert!(broyden_step(&singular, &gap).is_none());
        singular[5][5] = f64::NAN;
        assert!(broyden_step(&singular, &gap).is_none());

        let mut j = diagonal([1.0; 6]);
        let dx = [1e-3, 0.0, 2e-3, 0.0, 0.0, -1e-3];
        let de = [3e-3, 1e-3, 0.0, 0.0, 5e-4, -1e-3];
        assert!(broyden_update(&mut j, &dx, &de));
        for (row, de_i) in j.iter().zip(&de) {
            let mapped: f64 = row.iter().zip(&dx).map(|(a, b)| a * b).sum();
            assert!(abs(mapped - de_i) < 1e-15);
        }
        let before = j;
        assert!(!broyden_update(&mut j, &[0.0; 6], &de));
        assert!(!broyden_update(&mut j, &[1e-200; 6], &de));
        assert!(!broyden_update(&mut j, &dx, &[f64::INFINITY; 6]));
        assert_eq!(j, before);

        assert_eq!(wrap_pi(1e-15), 1e-15);
        assert_eq!(wrap_pi(-2e-16), -2e-16);
        assert_eq!(wrap_pi(-PI), PI);
        assert!(abs(wrap_pi(1.5 * PI) + 0.5 * PI) < 1e-15);
    }

    /// A candidate is usable only if SGP4 succeeds at most observation times
    ///
    /// # Panics
    /// * If the rule is wrong
    #[test]
    fn test_mostly_propagated() {
        let ok = Some(StateVector::default());
        assert!(mostly_propagated(&[ok, ok, None]));
        assert!(!mostly_propagated(&[ok, None, None]));
        assert!(!mostly_propagated(&[ok, None]));
        assert!(!mostly_propagated(&[ok, ok, None, None]));
        assert!(mostly_propagated(&[ok, ok, ok, None]));
    }

    /// A full state whose loop fails is replaced by the next one
    ///
    /// # Panics
    /// * If the candidate count or sources are wrong
    #[test]
    fn test_failed_state_replaced() {
        let iss = truth(2);
        let mut observations = observe_every(&iss, TRUTH_DAY, 10.0, 4, true);
        if let FitMeasurement::State {
            velocity_km_per_s: velocity,
            ..
        } = &mut observations[3].measurement
        {
            for v in velocity.iter_mut() {
                *v *= 2.0;
            }
        }
        let sources: Vec<usize> = candidates(&observations, &FitOptions::default())
            .iter()
            .map(|c| c.source)
            .collect();
        assert_eq!(sources, [2, 1, 0]);
    }

    /// Starts on a retrograde orbit (f_r = -1)
    ///
    /// The two-loop path from a state, and a start from positions only.
    ///
    /// # Panics
    /// * If a start is wrong
    #[test]
    fn test_retrograde_start() {
        let sso = sun_synchronous();
        let obs = observe(&sso, TRUTH_DAY - 0.25, true);
        let g = guess(&[obs], &epoch_opts(TRUTH_DAY)).expect("guess");
        assert_eq!(g.retrograde_factor, -1.0);
        let FitMeasurement::State {
            position_km: position,
            velocity_km_per_s: velocity,
            ..
        } = obs.measurement
        else {
            unreachable!()
        };
        let first = fixed_point(&position, &velocity, &obs.datetime, 0.0, &WGS72).unwrap();
        assert!(first.mismatch < 1.0);
        let epoch = day(TRUTH_DAY);
        assert!(distance(&g.sgp4, &first.sgp4, &epoch) < 1e-7);

        let observations = observe_every(&sso, TRUTH_DAY, 1.0, 60, false);
        let g = guess(&observations, &FitOptions::default()).expect("guess");
        assert_eq!(g.retrograde_factor, -1.0);
        let d = distance(&g.sgp4, &sso, &observations[59].datetime);
        assert!(d < 50.0, "start {d} km from truth");
    }

    /// Close positions use Herrick-Gibbs end to end
    ///
    /// # Panics
    /// * If the triples don't use Herrick-Gibbs or the start is far off
    #[test]
    fn test_herrick_gibbs_start() {
        let iss = truth(2);
        let observations = observe_every(&iss, TRUTH_DAY, 5.0 / 60.0, 13, false);
        let (checked, _, _) = prepare(&observations, &FitOptions::default());
        let found = candidates(&observations, &FitOptions::default());
        assert!(!found.is_empty());
        for c in &found {
            let [r1, r2, r3] =
                [0, 1, 2].map(|k| observed_position(&checked[c.used[k]].measurement));
            assert!(separation(&r1, &r2) < TRIPLE_SWITCH_ANGLE);
            assert!(separation(&r2, &r3) < TRIPLE_SWITCH_ANGLE);
        }
        let g = guess(&observations, &FitOptions::default()).expect("guess");
        assert!(distance(&g.sgp4, &iss, &observations[12].datetime) < 0.01);
    }

    /// Unsorted input gives the same start, with indices into the input
    ///
    /// # Panics
    /// * If the start or the source index differs
    #[test]
    fn test_unsorted_input() {
        let iss = truth(2);
        let sorted = observe_every(&iss, TRUTH_DAY, 1.0, 100, false);
        let order: Vec<usize> = (0..100).map(|k| (k * 37) % 100).collect();
        let shuffled: Vec<FitObservation> = order.iter().map(|&k| sorted[k]).collect();
        let a = guess(&sorted, &FitOptions::default()).expect("guess");
        let b = guess(&shuffled, &FitOptions::default()).expect("guess");
        assert_eq!(order[b.source.unwrap()], a.source.unwrap());
        assert!(distance(&a.sgp4, &b.sgp4, &sorted[99].datetime) < 1e-9);
        let (sa, sb) = (a.scores.unwrap(), b.scores.unwrap());
        for (k, &j) in order.iter().enumerate() {
            assert_eq!(sb[k], sa[j]);
        }
    }

    /// WGS-84 is used throughout the loops when set
    ///
    /// # Panics
    /// * If the guess doesn't reproduce the WGS-84 target
    #[test]
    fn test_wgs84_start() {
        use crate::common::WGS84;
        let iss = truth(2);
        let obs = observe(&iss, TRUTH_DAY - 0.25, true);
        let opts = FitOptions {
            wgs: Some(WGS84),
            ..epoch_opts(TRUTH_DAY)
        };
        let g = guess(&[obs], &opts).expect("guess");
        let FitMeasurement::State {
            position_km: position,
            velocity_km_per_s: velocity,
            ..
        } = obs.measurement
        else {
            unreachable!()
        };
        let first = fixed_point(&position, &velocity, &obs.datetime, 0.0, &WGS84).unwrap();
        let epoch = day(TRUTH_DAY);
        let target = sgp4_prop_datetime(&first.sgp4, &epoch).unwrap();
        let got = sgp4_prop_delta(&g.sgp4, 0.0).unwrap();
        let dr = norm(&core::array::from_fn(|k| {
            got.position_km[k] - target.position_km[k]
        }));
        assert!(dr < 1e-7, "{dr} km");
        assert_eq!(g.sgp4.wgs.mu, WGS84.mu);
    }

    /// The branch choices are recorded at the fit epoch
    ///
    /// They come from the start at the fit epoch, not from the initial GP set
    /// at its own epoch: drag carries a 225.1-minute orbit below the
    /// deep-space boundary within 5 days.
    ///
    /// # Panics
    /// * If the flags are taken from the initial GP set
    #[test]
    fn test_flags_at_fit_epoch() {
        let gp = GenPerturbElementSet {
            epoch_datetime: day(TRUTH_DAY),
            mean_motion_rev_per_day: 6.4005,
            eccentricity: 0.45,
            inclination_deg: 30.0,
            right_ascension_of_ascending_node_deg: 10.0,
            argument_of_perigee_deg: 90.0,
            mean_anomaly_deg: 0.0,
            bstar: 0.01,
            classification: 'U',
            ..Default::default()
        };
        let initial = init_sgp4(&gp, None).unwrap();
        assert!(initial.deep_space);
        let obs = observe(&initial, TRUTH_DAY + 5.0, true);
        let opts = FitOptions {
            initial_guess: Some(gp),
            ..FitOptions::default()
        };
        let g = guess(&[obs], &opts).expect("guess");
        assert!(!g.branches.deep_space);
        assert_eq!(g.branches, g.sgp4.branches);
    }

    /// Unknowns of a truth propagator's element set
    ///
    /// # Arguments
    /// * `truth` - The truth propagator
    ///
    /// # Returns
    /// * `(x, f_r)` - The unknowns and the retrograde factor they use
    fn truth_unknowns(truth: &Sgp4) -> ([f64; UNKNOWNS], f64) {
        let gp = &truth.gp;
        let ce = classical(
            gp.mean_motion_rev_per_day,
            gp.eccentricity,
            gp.inclination_deg,
            gp.right_ascension_of_ascending_node_deg,
            gp.argument_of_perigee_deg,
            gp.mean_anomaly_deg,
        );
        let (elements, f_r) = classical_to_equinoctial(&ce);
        (unknowns(&elements, gp.bstar), f_r)
    }

    /// Run Levenberg-Marquardt on every observation from the starting guess
    ///
    /// # Arguments
    /// * `observations` - The observations
    /// * `opts` - The fit options
    ///
    /// # Returns
    /// * `(run, guess)` - The run and the starting guess it began from
    ///
    /// # Panics
    /// * If the input is invalid or no starting guess can be built
    fn run_lm(observations: &[FitObservation], opts: &FitOptions) -> (LmRun, StartingGuess) {
        let (checked, epoch, _) = prepare(observations, opts);
        let g = starting_guess(&checked, &epoch, opts).expect("guess");
        let problem = lm_problem(&checked, &g, opts);
        let kept: Vec<usize> = (0..checked.len()).collect();
        let run = levenberg_marquardt(&problem, &kept, &unknowns(&g.elements, g.bstar), opts);
        (run, g)
    }

    /// RMS position difference between a fitted point and a truth
    ///
    /// # Arguments
    /// * `x` - The fitted unknowns
    /// * `guess` - The starting guess of the fit, for its epoch and flags
    /// * `truth` - The truth propagator
    /// * `observations` - The observations, whose times are compared
    ///
    /// # Returns
    /// * `rms` - The RMS of the 3D position differences \[km\]
    ///
    /// # Panics
    /// * If either propagator fails
    fn rms_against(
        x: &[f64; UNKNOWNS],
        guess: &StartingGuess,
        truth: &Sgp4,
        observations: &[FitObservation],
    ) -> f64 {
        let fitted = init_sgp4(
            &element_set(
                &vector_elements(&core::array::from_fn(|k| x[k])),
                guess.retrograde_factor,
                x[BSTAR_INDEX],
                &guess.sgp4.gp.epoch_datetime,
            ),
            None,
        )
        .expect("fitted elements initialize");
        let sum: f64 = observations
            .iter()
            .map(|obs| {
                let d = distance(&fitted, truth, &obs.datetime);
                d * d
            })
            .sum();
        sqrt(sum / observations.len() as f64)
    }

    /// 12-hour truth at [`TRUTH_DAY`]: GPS-like, e = 0.01, not resonant
    ///
    /// # Returns
    /// * `truth` - The propagator
    fn twelve_hour() -> Sgp4 {
        let gp = GenPerturbElementSet {
            epoch_datetime: day(TRUTH_DAY),
            mean_motion_rev_per_day: 2.0056,
            eccentricity: 0.01,
            inclination_deg: 55.0,
            right_ascension_of_ascending_node_deg: 120.0,
            argument_of_perigee_deg: 30.0,
            mean_anomaly_deg: 200.0,
            bstar: 1e-4,
            classification: 'U',
            ..Default::default()
        };
        init_sgp4(&gp, None).expect("valid elements")
    }

    /// Value of one element where a branch choice switches, by bisection
    ///
    /// # Arguments
    /// * `base` - The element set; every other element stays as given
    /// * `set` - Writes the element's value into an element set
    /// * `flag` - Reads the flag from a propagator
    /// * `lo` - A value on one side of the switch
    /// * `hi` - A value on the other side
    ///
    /// # Returns
    /// * `(lo, hi)` - Adjacent doubles on either side of the switch, `lo`
    ///   with the flag of the original `lo`
    ///
    /// # Panics
    /// * If the flag is the same at both ends, or SGP4 fails
    fn gate(
        base: &GenPerturbElementSet,
        set: fn(&mut GenPerturbElementSet, f64),
        flag: fn(&Sgp4) -> bool,
        mut lo: f64,
        mut hi: f64,
    ) -> (f64, f64) {
        let at = |v: f64| {
            let mut gp = base.clone();
            set(&mut gp, v);
            flag(&init_sgp4(&gp, None).expect("initializes"))
        };
        let f_lo = at(lo);
        assert_ne!(f_lo, at(hi), "the flag switches between the ends");
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if mid == lo || mid == hi {
                break;
            }
            if at(mid) == f_lo { lo = mid } else { hi = mid }
        }
        (lo, hi)
    }

    /// Problem data for Levenberg-Marquardt tests
    ///
    /// Owns what an [`LmProblem`] borrows.
    struct LmSetup {
        /// The checked observations
        checked: Vec<CheckedObservation>,

        /// The starting guess
        guess: StartingGuess,

        /// The fit options
        opts: FitOptions,
    }

    /// Validate observations and build the starting guess
    ///
    /// # Arguments
    /// * `observations` - The observations
    /// * `opts` - The fit options
    ///
    /// # Returns
    /// * `setup` - The checked observations, guess and options
    ///
    /// # Panics
    /// * If the input is invalid or no starting guess can be built
    fn lm_setup(observations: &[FitObservation], opts: &FitOptions) -> LmSetup {
        let (checked, epoch, _) = prepare(observations, opts);
        let guess = starting_guess(&checked, &epoch, opts).expect("guess");
        LmSetup {
            checked,
            guess,
            opts: opts.clone(),
        }
    }

    /// Fixed data of the fit for a setup
    ///
    /// # Arguments
    /// * `setup` - The setup
    ///
    /// # Returns
    /// * `problem` - The problem, borrowing from the setup
    fn setup_problem(setup: &LmSetup) -> LmProblem<'_> {
        lm_problem(&setup.checked, &setup.guess, &setup.opts)
    }

    /// Input indices of every observation
    ///
    /// # Arguments
    /// * `setup` - The setup
    ///
    /// # Returns
    /// * `kept` - 0 to N - 1
    fn all_kept(setup: &LmSetup) -> Vec<usize> {
        (0..setup.checked.len()).collect()
    }

    /// The problem, kept observations and starting point of a setup
    ///
    /// # Arguments
    /// * `setup` - The setup
    ///
    /// # Returns
    /// * `(problem, kept, x0)` - The problem, every observation kept, and the
    ///   starting guess's unknowns
    fn setup_start(setup: &LmSetup) -> (LmProblem<'_>, Vec<usize>, [f64; UNKNOWNS]) {
        let x0 = unknowns(&setup.guess.elements, setup.guess.bstar);
        (setup_problem(setup), all_kept(setup), x0)
    }

    /// Largest |tau_j| of a problem
    ///
    /// # Arguments
    /// * `problem` - The problem
    ///
    /// # Returns
    /// * `tau_max` - The largest time from the epoch \[min\]
    fn max_tau(problem: &LmProblem) -> f64 {
        problem
            .taus
            .iter()
            .fold(0.0, |acc: f64, t| acc.max(abs(*t)))
    }

    /// Relative difference of two vectors, |a - b|/|b|
    ///
    /// # Arguments
    /// * `a` - The first vector
    /// * `b` - The reference vector, nonzero
    ///
    /// # Returns
    /// * `d` - The relative difference
    fn relative_difference(a: &[f64], b: &[f64]) -> f64 {
        let diff: f64 = a.iter().zip(b).map(|(x, y)| (x - y) * (x - y)).sum();
        sqrt(diff / sum_of_squares(b))
    }

    /// Column k of the data rows of a Jacobian
    ///
    /// # Arguments
    /// * `a` - The Jacobian, prior row last
    /// * `k` - The column
    ///
    /// # Returns
    /// * `column` - Its data rows
    fn data_column(a: &[[f64; UNKNOWNS]], k: usize) -> Vec<f64> {
        a[..a.len() - 1].iter().map(|row| row[k]).collect()
    }

    /// Covariance P of a linearization, D^-1*V*S^-2*V^T*D^-1
    ///
    /// # Arguments
    /// * `lin` - The linearization
    ///
    /// # Returns
    /// * `p` - The 7 x 7 covariance
    fn lin_covariance(lin: &Linearization) -> [[f64; UNKNOWNS]; UNKNOWNS] {
        core::array::from_fn(|i| {
            core::array::from_fn(|j| {
                let s: f64 = (0..UNKNOWNS)
                    .map(|k| {
                        lin.svd.v[i][k] * lin.svd.v[j][k] / (lin.svd.sigma[k] * lin.svd.sigma[k])
                    })
                    .sum();
                s / (lin.scale[i] * lin.scale[j])
            })
        })
    }

    /// Standard normal value by Box-Muller from a SplitMix64 generator
    ///
    /// A fixed generator in the test module keeps fixtures from shifting with
    /// a crate version.
    ///
    /// # Arguments
    /// * `state` - The generator state; advanced
    ///
    /// # Returns
    /// * `x` - A draw from N(0, 1)
    fn gaussian(state: &mut u64) -> f64 {
        let mut next = || {
            *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = *state;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^= z >> 31;
            (z >> 11) as f64 / (1u64 << 53) as f64
        };
        // u1 in (0, 1], so its log is finite
        let u1 = 1.0 - next();
        let u2 = next();
        sqrt(-2.0 * libm::log(u1)) * cos(2.0 * PI * u2)
    }

    /// Add Gaussian noise to an observation
    ///
    /// # Arguments
    /// * `obs` - The observation
    /// * `sigma_r` - Position sigma per component \[km\]
    /// * `sigma_v` - Velocity sigma per component \[km/s\]
    /// * `rng` - The generator state
    fn add_noise(obs: &mut FitObservation, sigma_r: f64, sigma_v: f64, rng: &mut u64) {
        match &mut obs.measurement {
            FitMeasurement::State {
                position_km: position,
                velocity_km_per_s: velocity,
                ..
            } => {
                for k in 0..3 {
                    position[k] += sigma_r * gaussian(rng);
                    velocity[k] += sigma_v * gaussian(rng);
                }
            }
            FitMeasurement::Position {
                position_km: position,
                ..
            } => {
                for p in position.iter_mut() {
                    *p += sigma_r * gaussian(rng);
                }
            }
        }
    }

    /// Whitened residuals hold one row per measured component and the prior
    ///
    /// At the truth every data row is at roundoff; a 1 km offset in one
    /// position component shows as a whitened residual of 1 in that row; the
    /// prior row is (B*0 - B*)/sigma_B; and a point across a held mode
    /// boundary evaluates with the held branches forced but isn't on the
    /// held side.
    ///
    /// # Panics
    /// * If a row is misplaced or wrongly scaled
    #[test]
    fn test_whitened_residuals() {
        let t = truth(2);
        let mut obs = observe_every(&t, TRUTH_DAY, 10.0, 4, true);
        obs.push(observe(&t, TRUTH_DAY + 0.05, false));
        glitch_position(&mut obs[1], [1.0, 0.0, 0.0]);
        let mut opts = epoch_opts(TRUTH_DAY);
        opts.bstar_prior_center = Some(t.gp.bstar);
        opts.initial_guess = Some(t.gp.clone());
        let setup = lm_setup(&obs, &opts);
        let problem = setup_problem(&setup);
        let kept = all_kept(&setup);
        let (x, _) = truth_unknowns(&t);

        let b = whitened_residuals(&problem, &kept, &x).expect("truth evaluates");
        assert_eq!(b.len(), 4 * 6 + 3 + 1);
        for (row, value) in b.iter().enumerate() {
            let expected = if row == 6 { 1.0 } else { 0.0 };
            assert!(abs(value - expected) < 1e-9, "row {row}: {value}");
        }

        // Prior row, and only the kept observations
        let mut shifted = x;
        shifted[BSTAR_INDEX] += 0.02;
        let b = whitened_residuals(&problem, &[4], &shifted).expect("evaluates");
        assert_eq!(b.len(), 4);
        assert!(abs(b[3] - (-0.02 / opts.bstar_prior_width)) < 1e-12);

        // Across the deep-space boundary from the held near-Earth branches:
        // evaluated with them forced, but not on the held side
        let mut deep = x;
        deep[0] = rad_per_min(1.0);
        assert!(whitened_residuals(&problem, &kept, &deep).is_some());
        assert!(!on_held_side(&problem, &deep));
        assert!(on_held_side(&problem, &x));
    }

    /// Finite-difference steps follow Table 26 of the math spec
    ///
    /// # Panics
    /// * If a step has the wrong scale
    #[test]
    fn test_difference_steps() {
        let x = [0.06, 0.001, 0.0, 0.3, 0.4, 1.0, 0.0];
        let h = difference_steps(&x, 1440.0);
        assert_eq!(h[0], DIFFERENCE_STEP / 1440.0);
        assert_eq!(h[1], DIFFERENCE_STEP);
        assert_eq!(h[5], DIFFERENCE_STEP);
        assert!(abs(h[3] - DIFFERENCE_STEP_NODE * 0.5) < 1e-20);
        assert_eq!(h[3], h[4]);
        assert_eq!(h[BSTAR_INDEX], DIFFERENCE_STEP_BSTAR * BSTAR_STEP_SCALE);

        // A single state at the epoch, a large B* and an equatorial orbit
        let x = [0.06, 0.001, 0.0, 0.0, 0.0, 1.0, -0.05];
        let h = difference_steps(&x, 0.0);
        assert_eq!(h[0], DIFFERENCE_STEP * 0.06);
        assert_eq!(h[3], DIFFERENCE_STEP_NODE * NODE_STEP_FLOOR);
        assert_eq!(h[BSTAR_INDEX], DIFFERENCE_STEP_BSTAR * 0.05);
    }

    /// Jacobian columns agree when the steps are halved or doubled
    ///
    /// The step-halving test that sets c, c_B and the node-vector step. At
    /// LEO, near-circular LEO over 14 days, near-equatorial GEO, the 24-hour
    /// resonance, HEO and a 12-hour orbit, every column built with steps h/2
    /// and 2h agrees with the column at h. Where the B* column is far below
    /// the prior row (GEO and 12-hour orbits), its finite difference is at
    /// roundoff, which is harmless: the B* entries of P agree instead.
    ///
    /// # Panics
    /// * If a column or the B* covariance disagrees beyond the tolerance
    #[test]
    fn test_difference_step_halving() {
        let fixtures: [(&str, Sgp4, f64, f64); 9] = [
            ("LEO", truth(2), 1.0, 10.0),
            ("near-circular LEO, 14 days", truth(2), 14.0, 60.0),
            ("near-equatorial LEO", truth(0), 1.0, 10.0),
            ("GEO, 6 hours", truth(1), 0.25, 10.0),
            ("GEO, 10 days", truth(1), 10.0, 60.0),
            ("GEO i = 0.004 deg, 10 days", truth(4), 10.0, 60.0),
            ("24-hour resonance", truth(3), 10.0, 60.0),
            ("HEO", molniya(), 2.0, 30.0),
            ("12-hour", twelve_hour(), 2.0, 30.0),
        ];
        for (name, t, days, step) in &fixtures {
            let count = (days * MINUTES_PER_DAY / step) as usize + 1;
            let obs = observe_every(t, TRUTH_DAY, *step, count, true);
            let mut opts = epoch_opts(TRUTH_DAY);
            opts.initial_guess = Some(t.gp.clone());
            let setup = lm_setup(&obs, &opts);
            let problem = setup_problem(&setup);
            let kept = all_kept(&setup);
            let (x, _) = truth_unknowns(t);
            let b = whitened_residuals(&problem, &kept, &x).expect("truth evaluates");
            let h = difference_steps(&x, max_tau(&problem));
            let build = |factor: f64| {
                let steps = core::array::from_fn(|k| h[k] * factor);
                jacobian(&problem, &kept, &x, &b, &steps).expect("columns evaluate")
            };
            let (half, base, double) = (build(0.5), build(1.0), build(2.0));

            for k in 0..UNKNOWNS {
                let column = data_column(&base, k);
                if k == BSTAR_INDEX && sqrt(sum_of_squares(&column)) < 1.0 / opts.bstar_prior_width
                {
                    // The prior sets the B* covariance
                    let p = |mut a: Vec<[f64; UNKNOWNS]>| {
                        lin_covariance(&linearize(&mut a, &b))[BSTAR_INDEX][BSTAR_INDEX]
                    };
                    let (ph, p1, p2) = (p(half.clone()), p(base.clone()), p(double.clone()));
                    assert!(abs(ph - p1) < 1e-6 * p1, "{name}: P_BB {ph:e} vs {p1:e}");
                    assert!(abs(p2 - p1) < 1e-6 * p1, "{name}: P_BB {p2:e} vs {p1:e}");
                    continue;
                }
                let d_half = relative_difference(&data_column(&half, k), &column);
                let d_double = relative_difference(&data_column(&double, k), &column);
                assert!(
                    d_half < 2e-6,
                    "{name}, column {k}: h/2 differs by {d_half:e}"
                );
                assert!(
                    d_double < 5e-6,
                    "{name}, column {k}: 2h differs by {d_double:e}"
                );
            }
        }
    }

    /// Elements near the 225-minute deep-space gate at [`TRUTH_DAY`]
    ///
    /// 6.4 revs/day, about 225 minutes, e = 0.1 and i = 30 degrees, for the
    /// tests that move one element across a gate.
    ///
    /// # Returns
    /// * `gp` - The element set
    fn gate_base() -> GenPerturbElementSet {
        GenPerturbElementSet {
            epoch_datetime: day(TRUTH_DAY),
            mean_motion_rev_per_day: 6.4,
            eccentricity: 0.1,
            inclination_deg: 30.0,
            right_ascension_of_ascending_node_deg: 10.0,
            argument_of_perigee_deg: 90.0,
            mean_anomaly_deg: 0.0,
            bstar: 1e-4,
            classification: 'U',
            ..Default::default()
        }
    }

    /// Finite differences beside an edge cross it with the held branches forced
    ///
    /// With the truth just inside the 225-minute gate (in n) and the e = 0.5
    /// half-day gate (in a_g), the column whose difference points straddle the
    /// gate is central and matches both one-sided columns, with no spike from
    /// the jump across the gate. A point across the gate still evaluates, with
    /// the held branches, but isn't on the held side.
    ///
    /// # Panics
    /// * If a column isn't central or disagrees, or the held side is wrong
    #[test]
    fn test_forced_differences_beside_gate() {
        let base = gate_base();
        let (deep, _) = gate(
            &base,
            |gp, v| gp.mean_motion_rev_per_day = v,
            |s| s.deep_space,
            6.3,
            6.5,
        );
        let mut deep_gp = base.clone();
        deep_gp.mean_motion_rev_per_day = deep * (1.0 - 3e-8);

        let mut half_gp = GenPerturbElementSet {
            mean_motion_rev_per_day: 2.006,
            eccentricity: 0.7,
            inclination_deg: 63.4,
            argument_of_perigee_deg: 270.0,
            ..base.clone()
        };
        let (_, e_in) = gate(
            &half_gp,
            |gp, v| gp.eccentricity = v,
            |s| s.half_day_resonance,
            0.45,
            0.55,
        );
        half_gp.eccentricity = e_in + 2e-6;

        // (truth, unknown, direction toward the gate)
        let cases = [(deep_gp, 0, 1.0), (half_gp, 2, 1.0)];
        for (gp, k, outward) in &cases {
            let t = init_sgp4(gp, None).expect("initializes");
            let obs = observe_every(&t, TRUTH_DAY, 30.0, 49, true);
            let mut opts = epoch_opts(TRUTH_DAY);
            opts.initial_guess = Some(gp.clone());
            let setup = lm_setup(&obs, &opts);
            assert_eq!(
                live_branches(&setup.guess.branches),
                live_branches(&t.branches)
            );
            let problem = setup_problem(&setup);
            let kept = all_kept(&setup);
            let (x, _) = truth_unknowns(&t);
            assert!(on_held_side(&problem, &x));
            let h = difference_steps(&x, max_tau(&problem))[*k];
            let b = whitened_residuals(&problem, &kept, &x).expect("truth evaluates");

            // The point a step across the gate evaluates with the held branches
            let mut across = x;
            across[*k] += outward * 2.0 * h;
            assert!(!on_held_side(&problem, &across), "column {k}");
            assert!(whitened_residuals(&problem, &kept, &across).is_some());

            // Central beside the gate, and every form agrees
            let (central, direction) =
                difference_column(&problem, &kept, &x, &b, *k, h, None).expect("evaluates");
            assert_eq!(direction, Difference::Central, "column {k}");
            for d in [Difference::Forward, Difference::Backward] {
                let column = difference_column(&problem, &kept, &x, &b, *k, h, Some(d))
                    .expect("evaluates")
                    .0;
                let diff = relative_difference(&column, &central);
                assert!(diff < 1e-6, "column {k}, {d:?}: {diff:e}");
            }
        }
    }

    /// Linearization scales columns, survives a zero column, and solves the damped system
    ///
    /// # Panics
    /// * If the scaling, gradient or damped step is wrong
    #[test]
    fn test_linearize() {
        let mut rng = 7u64;
        let rows = 12;
        let mut a: Vec<[f64; UNKNOWNS]> = (0..rows)
            .map(|_| core::array::from_fn(|_| gaussian(&mut rng)))
            .collect();
        for (i, row) in a.iter_mut().enumerate() {
            row[2] *= 1e6;
            row[4] = 0.0;
            row[5] *= 1e-6 * (i as f64 + 1.0);
        }
        let b: Vec<f64> = (0..rows).map(|_| gaussian(&mut rng)).collect();
        let original = a.clone();
        let lin = linearize(&mut a, &b);

        // Column norms, with 1 for the zero column
        for k in 0..UNKNOWNS {
            let norm = sqrt(sum_of_squares(&data_column_all(&original, k)));
            let expected = if k == 4 { 1.0 } else { norm };
            assert!(
                abs(lin.scale[k] - expected) <= 1e-15 * expected,
                "scale {k}"
            );
        }
        assert!(lin.svd.sigma.iter().all(|s| s.is_finite()));
        assert_eq!(lin.svd.sigma[UNKNOWNS - 1], 0.0);
        assert!(!full_rank(&lin));
        assert!(!step_converged(&lin, 1.0, rows, 1e-3));

        // g~ = A~^T*b, and the damped step solves (A~^T*A~ + mu*I)*d = g~
        let scaled: Vec<[f64; UNKNOWNS]> = original
            .iter()
            .map(|row| core::array::from_fn(|k| row[k] / lin.scale[k]))
            .collect();
        let mu = 0.3;
        let d = damped_step(&lin.svd, &lin.c, mu);
        for i in 0..UNKNOWNS {
            let g: f64 = scaled.iter().zip(&b).map(|(row, bi)| row[i] * bi).sum();
            assert!(abs(lin.gradient[i] - g) < 1e-12, "gradient {i}");
            let lhs: f64 = (0..UNKNOWNS)
                .map(|j| scaled.iter().map(|row| row[i] * row[j]).sum::<f64>() * d[j])
                .sum::<f64>()
                + mu * d[i];
            assert!(abs(lhs - g) < 1e-12, "damped system row {i}");
        }
    }

    /// Every column of a matrix, prior row included
    ///
    /// # Arguments
    /// * `a` - The matrix
    /// * `k` - The column
    ///
    /// # Returns
    /// * `column` - Its entries
    fn data_column_all(a: &[[f64; UNKNOWNS]], k: usize) -> Vec<f64> {
        a.iter().map(|row| row[k]).collect()
    }

    /// The step test passes on its relative bound or its floor
    ///
    /// The floor is s^2_floor per row: a squared step of 4e-18 passes with
    /// 10 rows (floor 1e-17) and fails with 3 (floor 3e-18).
    ///
    /// # Panics
    /// * If the test uses the wrong bound
    #[test]
    fn test_step_converged() {
        let mut a: Vec<[f64; UNKNOWNS]> = (0..UNKNOWNS + 3)
            .map(|i| core::array::from_fn(|k| if i == k { 1.0 } else { 0.0 }))
            .collect();
        let mut b = alloc::vec![0.0; UNKNOWNS + 3];
        b[0] = 1e-4;
        b[UNKNOWNS] = 10.0;
        let lin = linearize(&mut a.clone(), &b);
        // sum c^2 = 1e-8 against tolerance^2 * 100/3: 3.3e-5 passes, 3.3e-9 doesn't
        assert!(step_converged(&lin, 100.0, b.len(), 1e-3));
        assert!(!step_converged(&lin, 100.0, b.len(), 1e-5));

        // On a noise-free cost the floor decides, per row
        b[0] = 2e-9;
        b[UNKNOWNS] = 0.0;
        let lin = linearize(&mut a.clone(), &b);
        assert!(step_converged(&lin, 4e-18, b.len(), 1e-3));
        assert!(!step_converged(&lin, 4e-18, 3, 1e-3));

        // With a tight tolerance the roundoff in J decides, 2e-11*sqrt(rows*J):
        // sum c^2 = 2.5e-11 passes at J = 1 (6.3e-11) and fails at J = 0.1 (2e-11)
        b[0] = 5e-6;
        let lin = linearize(&mut a, &b);
        assert!(step_converged(&lin, 1.0, b.len(), 1e-6));
        assert!(!step_converged(&lin, 0.1, b.len(), 1e-6));
    }

    /// Fits to residuals of a meter or less stop by the step test
    ///
    /// Noise-free states every 10 minutes, fit at the last one, of orbits
    /// whose fits stalled with steps a few times the relative bound but
    /// below the roundoff in J, and stopped at the damping limit before
    /// [`RESIDUAL_ROUNDOFF`]. Moving the epoch leaves residuals of 0.2 to 2 m.
    ///
    /// # Panics
    /// * If a fit doesn't converge
    #[test]
    fn test_fit_roundoff_stall() {
        // Mean motion, eccentricity, inclination, RAAN, argument of perigee,
        // mean anomaly, B* and days of states
        let cases = [
            (
                "MEO",
                [
                    2.05307733796487,
                    0.012326821882994976,
                    60.00832077027318,
                    300.66322123182414,
                    22.89126110420318,
                    42.722684454115566,
                    0.0,
                ],
                2,
            ),
            (
                "GPS",
                [
                    2.0011568046811705,
                    0.008149325120498518,
                    55.86155783285754,
                    285.98640277253537,
                    186.61021190036166,
                    0.5129757895719811,
                    0.0,
                ],
                1,
            ),
            (
                "MID",
                [
                    6.342320864560907,
                    0.07840164759472573,
                    119.67585311550783,
                    139.51035616303346,
                    69.86022310325718,
                    331.0311315259411,
                    0.0,
                ],
                1,
            ),
            (
                "LEO",
                [
                    15.501838758880737,
                    0.001462414696152613,
                    15.48890808801806,
                    262.7885521533106,
                    165.57213175848304,
                    161.70209225302003,
                    1e-4,
                ],
                2,
            ),
        ];
        let (line1, line2) = OREKIT_TLES[2];
        let base = crate::gp::from_tle_lines(line1, line2, None)
            .expect("valid TLE")
            .gp;
        for (name, [n, e, i, raan, argp, ma, bstar], days) in cases {
            let gp = GenPerturbElementSet {
                mean_motion_rev_per_day: n,
                eccentricity: e,
                inclination_deg: i,
                right_ascension_of_ascending_node_deg: raan,
                argument_of_perigee_deg: argp,
                mean_anomaly_deg: ma,
                bstar,
                ..base.clone()
            };
            let t = init_sgp4(&gp, None).expect("valid elements");
            let obs: Vec<FitObservation> = (0..days * 144)
                .map(|k| {
                    // The epoch plus 10*k minutes, within its month
                    let mut datetime = gp.epoch_datetime;
                    let minutes = datetime.hour * 60 + datetime.minute + 10 * k;
                    datetime.day += minutes / 1440;
                    datetime.hour = minutes % 1440 / 60;
                    datetime.minute = minutes % 60;
                    let state = sgp4_prop_datetime(&t, &datetime).expect("propagates");
                    new_fit_observation(
                        datetime,
                        FitMeasurement::State {
                            frame: CoordinateFrame::TEME,
                            position_km: state.position_km,
                            velocity_km_per_s: state.velocity_km_per_s,
                            noise: None,
                        },
                    )
                })
                .collect();
            let result = fit_gp(&obs, &FitOptions::default())
                .unwrap_or_else(|err| panic!("{name}: {err:?}"));
            let rms = result.rms_position_km.expect("states have positions");
            assert!(rms < 3e-3, "{name}: {rms} km");
        }
    }

    /// Noise-free LEO fits over days stop by the step test
    ///
    /// ISS states every 10 minutes over 2, 3 and 5 days: SGP4's roundoff
    /// leaves a cost of 5e-18 to 6e-17, which a fixed floor of 1e-18 would
    /// never pass; with the floor per row, each converges to under 1 mm.
    ///
    /// # Panics
    /// * If a fit doesn't converge
    #[test]
    fn test_fit_long_noise_free() {
        let t = truth(2);
        let opts = FitOptions {
            bstar_prior_center: Some(t.gp.bstar),
            ..epoch_opts(TRUTH_DAY)
        };
        for days in [2.0, 3.0, 5.0] {
            let count = (days * MINUTES_PER_DAY / 10.0) as usize + 1;
            let obs = observe_every(&t, TRUTH_DAY - days / 2.0, 10.0, count, true);
            let result = match fit_gp(&obs, &opts) {
                Ok(result) => result,
                Err(err) => panic!("{days} days: {err:?}"),
            };
            assert!(
                result.rms_position_km.expect("positions") < 1e-6,
                "{days} days: {}",
                result.rms_position_km.expect("positions")
            );
            assert!(result.rejected.is_empty());
        }
    }

    /// Nielsen's damping update
    ///
    /// # Panics
    /// * If the factor or floor is wrong
    #[test]
    fn test_damping_after_accept() {
        assert!(abs(damping_after_accept(1.0, 1.0) - 1.0 / 3.0) < 1e-15);
        assert!(abs(damping_after_accept(1.0, 0.5) - 1.0) < 1e-15);
        assert!(abs(damping_after_accept(1.0, 1e-9) - 2.0) < 1e-6);
        assert_eq!(
            damping_after_accept(f64::MIN_POSITIVE, 1.0),
            f64::MIN_POSITIVE
        );
    }

    /// Noise-free fits recover the truth's elements to roundoff
    ///
    /// For LEO, near-equatorial LEO and GEO, the 24-hour resonance, the hard
    /// case O5 and HEO, states and positions alone, LM started from the data
    /// stops by the step test with the truth's branch choices, its unknowns at
    /// roundoff from the truth and its RMS far below 1 mm.
    ///
    /// # Panics
    /// * If a fit doesn't converge or misses the truth
    #[test]
    fn test_noise_free_recovery() {
        let truths: [(&str, Sgp4, f64, f64); 6] = [
            ("O1", truth(0), 1.0, 10.0),
            ("O2", truth(1), 3.0, 60.0),
            ("O3", truth(2), 1.0, 10.0),
            ("O4", truth(3), 3.0, 60.0),
            ("O5", truth(4), 3.0, 60.0),
            ("Molniya", molniya(), 2.0, 30.0),
        ];
        for (name, t, days, step) in &truths {
            for with_velocity in [true, false] {
                let count = (days * MINUTES_PER_DAY / step) as usize + 1;
                let obs = observe_every(t, TRUTH_DAY, *step, count, with_velocity);
                let mut opts = epoch_opts(TRUTH_DAY);
                opts.bstar_prior_center = Some(t.gp.bstar);
                let (run, g) = run_lm(&obs, &opts);
                let label = std::format!("{name}, velocity {with_velocity}");
                assert_eq!(run.status, LmStatus::Converged, "{label}");
                assert!(run.iterations <= 12, "{label}: {} builds", run.iterations);
                assert_eq!(
                    live_branches(&g.branches),
                    live_branches(&t.branches),
                    "{label}"
                );
                let (x_true, f_r) = truth_unknowns(t);
                assert_eq!(g.retrograde_factor, f_r);
                for (k, (fit, want)) in run.x.iter().zip(&x_true).enumerate().take(BSTAR_INDEX) {
                    assert!(abs(fit - want) < 1e-12, "{label}: unknown {k}");
                }
                assert!(
                    abs(run.x[BSTAR_INDEX] - x_true[BSTAR_INDEX]) < 1e-11,
                    "{label}: B*"
                );
                let rms = rms_against(&run.x, &g, t, &obs);
                assert!(rms < 1e-8, "{label}: RMS {rms:e} km");
            }
        }
    }

    /// The Orekit cases fit from their single state at epoch
    ///
    /// Each case is a square system: 6 state rows and the prior row. LM
    /// starts from the fixed-point guess and stops by the step test at the
    /// TLE's elements: after 1 Jacobian build in LEO, and within 3 at GEO,
    /// where the fixed-point velocity tolerance is looser than the step
    /// test's floor. At the epoch the state doesn't
    /// depend on B*, so without a prior center B* stays at 0.
    ///
    /// # Panics
    /// * If a case doesn't converge, misses its elements, or moves B*
    #[test]
    fn test_orekit_single_state() {
        for (case, (line1, line2)) in OREKIT_TLES.iter().enumerate() {
            let tle = crate::gp::from_tle_lines(line1, line2, None).unwrap();
            let state = sgp4_prop_delta(&tle, 0.0).unwrap();
            let obs = new_fit_observation(
                tle.gp.epoch_datetime,
                FitMeasurement::State {
                    frame: CoordinateFrame::TEME,
                    position_km: state.position_km,
                    velocity_km_per_s: state.velocity_km_per_s,
                    noise: None,
                },
            );
            let (run, _) = run_lm(&[obs], &FitOptions::default());
            assert_eq!(run.status, LmStatus::Converged, "O{}", case + 1);
            assert!(
                run.iterations <= 3,
                "O{}: {} builds",
                case + 1,
                run.iterations
            );
            assert!(
                abs(run.x[BSTAR_INDEX]) < 1e-15,
                "O{}: B* {}",
                case + 1,
                run.x[BSTAR_INDEX]
            );
            let (x_true, _) = truth_unknowns(&tle);
            assert!(abs(run.x[0] / x_true[0] - 1.0) < 1e-10, "O{}: n", case + 1);
            for (k, (fit, want)) in run
                .x
                .iter()
                .zip(&x_true)
                .enumerate()
                .take(BSTAR_INDEX)
                .skip(1)
            {
                let d = if k == 5 {
                    wrap_pi(fit - want)
                } else {
                    fit - want
                };
                assert!(abs(d) < 1e-9, "O{}: unknown {k} off by {d:e}", case + 1);
            }
        }
    }

    /// Noisy fits stop by the step test in a few iterations
    ///
    /// Gaussian noise at the model error, sigma_model in position and
    /// n0*sigma_model in velocity, on 2 days of ISS states and of ISS
    /// positions. Each fit stops by the step test well below the iteration
    /// cap, with J/(m + 1 - p) near 1, as the noise model says.
    ///
    /// # Panics
    /// * If a fit doesn't converge, takes too many builds, or has the wrong
    ///   cost
    #[test]
    fn test_noisy_convergence() {
        let t = truth(2);
        let sigma_v =
            rad_per_min(t.gp.mean_motion_rev_per_day) / SECONDS_PER_MINUTE * MODEL_ERROR_SIGMA;
        for (with_velocity, step) in [(true, 20.0), (false, 10.0)] {
            let mut rng = 2024u64;
            let count = (2.0 * MINUTES_PER_DAY / step) as usize + 1;
            let mut obs = observe_every(&t, TRUTH_DAY, step, count, with_velocity);
            for o in obs.iter_mut() {
                add_noise(o, MODEL_ERROR_SIGMA, sigma_v, &mut rng);
            }
            let opts = epoch_opts(TRUTH_DAY + 1.0);
            let (run, _) = run_lm(&obs, &opts);
            assert_eq!(run.status, LmStatus::Converged, "velocity {with_velocity}");
            assert!(
                run.iterations <= 6,
                "velocity {with_velocity}: {} builds",
                run.iterations
            );
            let rows = count * if with_velocity { 6 } else { 3 } + 1;
            let variance = run.cost / (rows - UNKNOWNS) as f64;
            assert!(
                (0.85..1.15).contains(&variance),
                "velocity {with_velocity}: {variance}"
            );
        }
    }

    /// A run holds its side of a stored-flag gate; the fit on both sides crosses it
    ///
    /// With the truth just inside the 225-minute gate (from either side), the
    /// whole-day resonance window, the half-day window in n and the half-day
    /// e = 0.5 gate, a run started just across the gate keeps the starting
    /// branches, slides to the gate and converges there with the gate active.
    /// Restarted from that result, a run is blocked by the gate at once and
    /// converges in the same iteration, at the same cost. The fit on both sides
    /// then crosses and converges to the truth. Started on the truth's side, a
    /// run converges to the truth.
    ///
    /// # Panics
    /// * If a run crosses a gate, or a fit ends away from the truth
    #[test]
    fn test_held_flags() {
        let base = gate_base();
        let whole = GenPerturbElementSet {
            eccentricity: 0.01,
            ..base.clone()
        };
        // e = 0.69, away from the half-day coefficient bands at 0.65 and 0.70
        let half = GenPerturbElementSet {
            mean_motion_rev_per_day: 2.006,
            eccentricity: 0.69,
            inclination_deg: 63.4,
            argument_of_perigee_deg: 270.0,
            ..base.clone()
        };
        let n_set: fn(&mut GenPerturbElementSet, f64) = |gp, v| gp.mean_motion_rev_per_day = v;
        let e_set: fn(&mut GenPerturbElementSet, f64) = |gp, v| gp.eccentricity = v;
        let (deep, near) = gate(&base, n_set, |s| s.deep_space, 6.3, 6.5);
        let (w_in, w_out) = gate(&whole, n_set, |s| s.whole_day_resonance, 1.1, 1.3);
        let (h_out, h_in) = gate(&half, n_set, |s| s.half_day_resonance, 1.8, 2.0);
        let (e_out, e_in) = gate(&half, e_set, |s| s.half_day_resonance, 0.45, 0.55);

        // (gate, truth, start across the gate)
        let cases = [
            (
                "225 min, deep truth",
                with_value(&base, n_set, deep * (1.0 - 1e-6)),
                with_value(&base, n_set, near * (1.0 + 1e-6)),
            ),
            (
                "225 min, near-Earth truth",
                with_value(&base, n_set, near * (1.0 + 1e-6)),
                with_value(&base, n_set, deep * (1.0 - 1e-6)),
            ),
            (
                "whole-day",
                with_value(&whole, n_set, w_in * (1.0 - 1e-6)),
                with_value(&whole, n_set, w_out * (1.0 + 1e-6)),
            ),
            (
                "half-day n",
                with_value(&half, n_set, h_in * (1.0 + 1e-6)),
                with_value(&half, n_set, h_out * (1.0 - 1e-6)),
            ),
            (
                "half-day e",
                with_value(&half, e_set, e_in + 1e-6),
                with_value(&half, e_set, e_out - 1e-6),
            ),
        ];
        for (name, truth_gp, start_gp) in &cases {
            let t = init_sgp4(truth_gp, None).expect("initializes");
            let obs = observe_every(&t, TRUTH_DAY, 30.0, 49, true);
            let mut opts = epoch_opts(TRUTH_DAY);
            opts.initial_guess = Some(start_gp.clone());
            let setup = lm_setup(&obs, &opts);
            assert_ne!(
                live_branches(&setup.guess.branches),
                live_branches(&t.branches),
                "{name}: start across the gate"
            );
            let (problem, kept, x0) = setup_start(&setup);

            // One run holds its side and ends against the gate
            let run = levenberg_marquardt(&problem, &kept, &x0, &opts);
            assert!(on_held_side(&problem, &run.x), "{name}");
            assert_eq!(run.status, LmStatus::Converged, "{name}: held side");
            assert!(!run.active.is_empty(), "{name}: against the gate");

            // A restart from its own result is blocked by the edge at once and
            // passes the step test along it in the same iteration
            let again = levenberg_marquardt(&problem, &kept, &run.x, &opts);
            assert_eq!(again.status, LmStatus::Converged, "{name}: restart");
            assert_eq!(again.iterations, 1, "{name}: restart");
            assert_eq!(again.cost, run.cost, "{name}: restart");

            // Both sides: the other side wins and reaches the truth
            let fit = fit_sides(&problem, &kept, &x0, &opts);
            assert_eq!(fit.run.status, LmStatus::Converged, "{name}: both sides");
            assert_eq!(
                live_branches(&fit.branches),
                live_branches(&t.branches),
                "{name}"
            );
            let rms = rms_against(&fit.run.x, &setup.guess, &t, &obs);
            assert!(rms < 1e-6, "{name}: both sides, {rms:e} km");

            opts.initial_guess = Some(truth_gp.clone());
            let (run, g) = run_lm(&obs, &opts);
            assert_eq!(
                live_branches(&g.branches),
                live_branches(&t.branches),
                "{name}"
            );
            assert_eq!(run.status, LmStatus::Converged, "{name}: own side");
            assert!(rms_against(&run.x, &g, &t, &obs) < 1e-8, "{name}: own side");
        }
    }

    /// Element set with one element changed
    ///
    /// # Arguments
    /// * `gp` - The element set
    /// * `set` - Writes the element's value into an element set
    /// * `v` - The value
    ///
    /// # Returns
    /// * `gp` - A copy with the element set to `v`
    fn with_value(
        gp: &GenPerturbElementSet,
        set: fn(&mut GenPerturbElementSet, f64),
        v: f64,
    ) -> GenPerturbElementSet {
        let mut out = gp.clone();
        set(&mut out, v);
        out
    }

    /// The fit on both sides crosses each element-level edge
    ///
    /// Noise-free data from a truth just inside one side of the perigee
    /// 220 km, e = 1e-4, 3-deg and 177-deg (retrograde) RAAN-rate and
    /// e = 0.70 half-day band edges, and
    /// a start just across: the first run converges on its own side within
    /// the trigger distance of the edge and converges again when restarted
    /// from its result, and the fit on both sides reaches the truth on its
    /// side.
    ///
    /// # Panics
    /// * If a fit doesn't converge to the truth on its side
    #[test]
    fn test_element_edges_both_sides() {
        let leo = GenPerturbElementSet {
            epoch_datetime: day(TRUTH_DAY),
            mean_motion_rev_per_day: 15.5,
            eccentricity: 0.01,
            inclination_deg: 51.6,
            right_ascension_of_ascending_node_deg: 10.0,
            argument_of_perigee_deg: 0.0,
            mean_anomaly_deg: 0.0,
            bstar: 1e-3,
            classification: 'U',
            ..Default::default()
        };
        let geo = GenPerturbElementSet {
            mean_motion_rev_per_day: 1.0027,
            eccentricity: 3e-4,
            inclination_deg: 3.0,
            right_ascension_of_ascending_node_deg: 80.0,
            bstar: 1e-4,
            ..leo.clone()
        };
        let heo = GenPerturbElementSet {
            mean_motion_rev_per_day: 2.006,
            eccentricity: 0.7,
            inclination_deg: 63.4,
            argument_of_perigee_deg: 270.0,
            bstar: 1e-4,
            ..leo.clone()
        };
        let n_set: fn(&mut GenPerturbElementSet, f64) = |gp, v| gp.mean_motion_rev_per_day = v;
        let e_set: fn(&mut GenPerturbElementSet, f64) = |gp, v| gp.eccentricity = v;
        let i_set: fn(&mut GenPerturbElementSet, f64) = |gp, v| gp.inclination_deg = v;
        let c3 = GenPerturbElementSet {
            eccentricity: 1e-4,
            ..leo.clone()
        };
        // (name, base, element, branch flag, bracket, step [min], edge)
        type Case = (
            &'static str,
            GenPerturbElementSet,
            fn(&mut GenPerturbElementSet, f64),
            fn(&Sgp4) -> bool,
            (f64, f64),
            f64,
            Edge,
        );
        let cases: [Case; 5] = [
            (
                "perigee",
                leo.clone(),
                n_set,
                |s| s.branches.simplified_drag,
                (15.5, 16.3),
                10.0,
                Edge::SimplifiedDrag,
            ),
            (
                "C3",
                c3,
                e_set,
                |s| s.branches.c3_terms,
                (0.5e-4, 2e-4),
                10.0,
                Edge::C3,
            ),
            (
                "RAAN rate",
                geo.clone(),
                i_set,
                |s| s.branches.raan_rate,
                (2.9, 3.1),
                30.0,
                Edge::RaanRateLow,
            ),
            // Retrograde: f_r = -1
            (
                "RAAN rate, 177 deg",
                geo,
                i_set,
                |s| s.branches.raan_rate,
                (177.1, 176.9),
                30.0,
                Edge::RaanRateHigh,
            ),
            (
                "half-day band",
                heo,
                e_set,
                |s| s.branches.half_day_band >= 2,
                (0.68, 0.71),
                30.0,
                Edge::HalfDayBand(1),
            ),
        ];
        for (name, base, set, flag, (lo, hi), step, edge) in &cases {
            let (v_lo, v_hi) = gate(base, *set, *flag, *lo, *hi);
            for (truth_v, start_v) in [
                (v_lo + (lo - v_lo) * 1e-9, v_hi + (hi - v_hi) * 1e-6),
                (v_hi + (hi - v_hi) * 1e-9, v_lo + (lo - v_lo) * 1e-6),
            ] {
                let t = init_sgp4(&with_value(base, *set, truth_v), None).expect("initializes");
                let obs = observe_every(
                    &t,
                    TRUTH_DAY,
                    *step,
                    (MINUTES_PER_DAY / step) as usize + 1,
                    true,
                );
                let mut opts = epoch_opts(TRUTH_DAY);
                opts.initial_guess = Some(with_value(base, *set, start_v));
                opts.bstar_prior_center = Some(base.bstar);
                let setup = lm_setup(&obs, &opts);
                let (problem, kept, x0) = setup_start(&setup);
                let run = levenberg_marquardt(&problem, &kept, &x0, &opts);
                assert_eq!(run.status, LmStatus::Converged, "{name}: held side");
                assert!(on_held_side(&problem, &run.x), "{name}");
                let scan = nearby_edges(&problem, &kept, &run).expect("linearizes");
                assert!(scan.edges.contains(edge), "{name}: {:?}", scan.edges);

                // A restart from its own result converges again
                let again = levenberg_marquardt(&problem, &kept, &run.x, &opts);
                assert_eq!(again.status, LmStatus::Converged, "{name}: restart");

                let fit = fit_sides(&problem, &kept, &x0, &opts);
                assert_eq!(fit.run.status, LmStatus::Converged, "{name}");
                assert_eq!(
                    live_branches(&fit.branches),
                    live_branches(&t.branches),
                    "{name}"
                );
                let rms = rms_against(&fit.run.x, &setup.guess, &t, &obs);
                assert!(rms < 1e-6, "{name}: {rms:e} km");
            }
        }
    }

    /// Live branches clear the choices SGP4 doesn't read
    ///
    /// # Panics
    /// * If a choice that doesn't change the model survives, or one that does
    ///   is cleared
    #[test]
    fn test_live_branches() {
        let all = Branches {
            deep_space: false,
            whole_day_resonance: false,
            half_day_resonance: false,
            simplified_drag: true,
            c3_terms: true,
            raan_rate: true,
            half_day_band: 2,
        };
        let near = live_branches(&all);
        assert!(near.simplified_drag && !near.c3_terms && !near.raan_rate);
        assert_eq!(near.half_day_band, 0);
        let full_drag = live_branches(&Branches {
            simplified_drag: false,
            ..all
        });
        assert!(full_drag.c3_terms);
        let deep = live_branches(&Branches {
            deep_space: true,
            half_day_resonance: true,
            ..all
        });
        assert!(!deep.simplified_drag && !deep.c3_terms && deep.raan_rate);
        assert_eq!(deep.half_day_band, 2);
    }

    /// Edge functions change sign where SGP4 changes branch
    ///
    /// Each edge is found by bisection to adjacent doubles in one element; the
    /// edge function is on opposite sides there, live on both, and the
    /// elements' live branches differ.
    ///
    /// # Panics
    /// * If an edge function's sign or liveness disagrees with SGP4
    #[test]
    fn test_edge_values() {
        let leo = GenPerturbElementSet {
            epoch_datetime: day(TRUTH_DAY),
            mean_motion_rev_per_day: 15.5,
            eccentricity: 0.01,
            inclination_deg: 51.6,
            right_ascension_of_ascending_node_deg: 10.0,
            argument_of_perigee_deg: 0.0,
            mean_anomaly_deg: 0.0,
            bstar: 1e-4,
            classification: 'U',
            ..Default::default()
        };
        let geo = GenPerturbElementSet {
            mean_motion_rev_per_day: 1.0027,
            eccentricity: 3e-4,
            inclination_deg: 3.0,
            ..leo.clone()
        };
        let heo = GenPerturbElementSet {
            mean_motion_rev_per_day: 2.006,
            eccentricity: 0.7,
            inclination_deg: 63.4,
            argument_of_perigee_deg: 270.0,
            ..leo.clone()
        };
        let n_set: fn(&mut GenPerturbElementSet, f64) = |gp, v| gp.mean_motion_rev_per_day = v;
        let e_set: fn(&mut GenPerturbElementSet, f64) = |gp, v| gp.eccentricity = v;
        let i_set: fn(&mut GenPerturbElementSet, f64) = |gp, v| gp.inclination_deg = v;
        let c3 = GenPerturbElementSet {
            eccentricity: 1e-4,
            ..leo.clone()
        };
        // (base, element, bracket, edge)
        type Case = (
            GenPerturbElementSet,
            fn(&mut GenPerturbElementSet, f64),
            f64,
            f64,
            Edge,
        );
        let cases: [Case; 13] = [
            (
                GenPerturbElementSet {
                    eccentricity: 0.1,
                    ..leo.clone()
                },
                n_set,
                6.3,
                6.5,
                Edge::DeepSpace,
            ),
            (
                GenPerturbElementSet {
                    eccentricity: 0.01,
                    ..leo.clone()
                },
                n_set,
                0.7,
                0.9,
                Edge::WholeDayLow,
            ),
            (
                GenPerturbElementSet {
                    eccentricity: 0.01,
                    ..leo.clone()
                },
                n_set,
                1.1,
                1.3,
                Edge::WholeDayHigh,
            ),
            (heo.clone(), n_set, 1.8, 2.0, Edge::HalfDayLow),
            (heo.clone(), n_set, 2.0, 2.2, Edge::HalfDayHigh),
            (heo.clone(), e_set, 0.45, 0.55, Edge::HalfDayEccentricity),
            (leo.clone(), n_set, 15.5, 16.3, Edge::SimplifiedDrag),
            (c3, e_set, 0.5e-4, 2e-4, Edge::C3),
            (geo.clone(), i_set, 2.9, 3.1, Edge::RaanRateLow),
            (geo.clone(), i_set, 176.9, 177.1, Edge::RaanRateHigh),
            (heo.clone(), e_set, 0.6, 0.68, Edge::HalfDayBand(0)),
            (heo.clone(), e_set, 0.68, 0.71, Edge::HalfDayBand(1)),
            (heo.clone(), e_set, 0.71, 0.72, Edge::HalfDayBand(2)),
        ];
        for (base, set, lo, hi, edge) in &cases {
            let at = |v: f64| init_sgp4(&with_value(base, *set, v), None).expect("initializes");
            let live = |v: f64| live_branches(&at(v).branches);
            assert_ne!(live(*lo), live(*hi), "{edge:?}: the bracket spans the edge");
            // Bisect SGP4's own branch change, then compare the edge function
            let (mut l, mut h) = (*lo, *hi);
            let b_lo = live(l);
            for _ in 0..200 {
                let m = 0.5 * (l + h);
                if m == l || m == h {
                    break;
                }
                if live(m) == b_lo { l = m } else { h = m }
            }
            let (sl, sh) = (at(l), at(h));
            assert!(edge_live(&sl, *edge) && edge_live(&sh, *edge), "{edge:?}");
            let (gl, gh) = (edge_value(&sl, *edge), edge_value(&sh, *edge));
            assert!(gl * gh <= 0.0, "{edge:?}: {gl:e} and {gh:e} on one side");
            let scale = abs(edge_value(&at(*lo), *edge)) + abs(edge_value(&at(*hi), *edge));
            assert!(
                abs(gl) + abs(gh) < 1e-12 * scale,
                "{edge:?}: {gl:e}, {gh:e}"
            );
        }
    }

    /// The constrained step holds the edges and reduces to the damped step
    ///
    /// With no edges the step is the damped step, and its predicted reduction
    /// matches the model reduction. With two edges every step moves the one
    /// beyond its target back to it and the one too close out to it, and one
    /// between the two is held where it is; the damped step predicts no more
    /// than the free one.
    ///
    /// # Panics
    /// * If the step misses a target, or differs from the damped step with
    ///   no edges
    #[test]
    fn test_constrained_step() {
        let t = truth(0);
        let obs = observe_every(&t, TRUTH_DAY, 30.0, 49, true);
        let setup = lm_setup(&obs, &epoch_opts(TRUTH_DAY));
        let problem = setup_problem(&setup);
        let kept = all_kept(&setup);
        let mut x = unknowns(&setup.guess.elements, setup.guess.bstar);
        x[0] *= 1.0 + 1e-6;
        let b = whitened_residuals(&problem, &kept, &x).expect("evaluates");
        let steps = difference_steps(&x, max_tau(&problem));
        let mut a = jacobian(&problem, &kept, &x, &b, &steps).expect("evaluates");
        let lin = linearize(&mut a, &b);
        for mu in [0.0, 1e-3, 1.0, 1e8] {
            let (delta, predicted) = edge_step(&lin, None, mu).expect("finite");
            assert_eq!(delta, damped_step(&lin.svd, &lin.c, mu));
            let reduction = model_reduction(&lin, &delta);
            assert!(predicted > 0.0);
            assert!(abs(predicted - reduction) <= 1e-9 * predicted, "mu {mu}");
        }
        let rows = [
            EdgeRow {
                gradient: [1.0, 0.5, -0.2, 0.0, 0.3, 0.0, 0.0],
                value: 2e-3,
                target: 1e-6,
            },
            EdgeRow {
                gradient: [0.0, 1.0, 1.0, 0.2, 0.0, -0.4, 0.0],
                value: -1e-9,
                target: -1e-6,
            },
        ];
        // The first lies beyond its target and moves back to it; the second is
        // closer than a quarter of its target and moves out to it
        let wanted = [rows[0].target, rows[1].target];
        let solve = edge_solve(&lin, &rows).expect("independent");
        let (_, free_predicted) = edge_step(&lin, None, 1e-3).expect("finite");
        for mu in [0.0, 1e-3, 1.0] {
            let (delta, predicted) = edge_step(&lin, Some(&solve), mu).expect("finite");
            for (row, want) in rows.iter().zip(wanted) {
                let moved = row.value + dot_unknowns(&row.gradient, &delta);
                assert!(abs(moved - want) < 1e-12, "{moved:e} vs {want:e}");
            }
            if mu == 1e-3 {
                assert!(predicted <= free_predicted * (1.0 + 1e-12));
            }
        }

        // Between a quarter of the target and the target: held where it is
        let held = [EdgeRow {
            value: 0.5e-6,
            ..rows[0]
        }];
        let solve = edge_solve(&lin, &held).expect("one edge");
        let (delta, _) = edge_step(&lin, Some(&solve), 1e-3).expect("finite");
        let moved = held[0].value + dot_unknowns(&held[0].gradient, &delta);
        assert!(abs(moved - held[0].value) < 1e-15, "{moved:e}");

        // Dependent gradients are refused
        let parallel = [
            rows[0],
            EdgeRow {
                value: 0.0,
                ..rows[0]
            },
        ];
        assert!(edge_solve(&lin, &parallel).is_none());
    }

    /// An edge is released only when its multiplier says the step leaves it
    ///
    /// With A = I, the unconstrained minimum is at delta = b. An edge on the
    /// first unknown, held on its positive side, is released when b points
    /// into that side and kept when b points across.
    ///
    /// # Panics
    /// * If the edge is released or kept wrongly
    #[test]
    fn test_edge_release() {
        let active = [ActiveEdge {
            edge: Edge::C3,
            side: 1.0,
        }];
        let row = EdgeRow {
            gradient: [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            value: 1e-6,
            target: 1e-6,
        };
        for (b0, released) in [(1.0, true), (-1.0, false)] {
            let mut a: Vec<[f64; UNKNOWNS]> = (0..UNKNOWNS)
                .map(|i| core::array::from_fn(|k| if i == k { 1.0 } else { 0.0 }))
                .collect();
            let b: Vec<f64> = (0..UNKNOWNS)
                .map(|i| if i == 0 { b0 } else { 0.1 * i as f64 })
                .collect();
            let lin = linearize(&mut a, &b);
            let solve = edge_solve(&lin, &[row]).expect("one edge");
            assert_eq!(
                edge_to_release(&lin, &solve, &[row], &active).is_some(),
                released,
                "b0 {b0}"
            );
        }
    }

    /// The multiplier test releases the right edge of two
    ///
    /// With A = I and two edges held at their targets on the first two
    /// unknowns, both pulled into the run's side, the edge whose unit-length
    /// multiplier is more negative is released, however the gradients are
    /// scaled. With A coupling the two unknowns, the unconstrained step leaves
    /// the first edge while its multiplier holds it, and nothing is released.
    ///
    /// # Panics
    /// * If the wrong edge is released
    #[test]
    fn test_edge_release_two_edges() {
        let active = [
            ActiveEdge {
                edge: Edge::C3,
                side: 1.0,
            },
            ActiveEdge {
                edge: Edge::SimplifiedDrag,
                side: 1.0,
            },
        ];
        let identity: Vec<[f64; UNKNOWNS]> = (0..UNKNOWNS)
            .map(|i| core::array::from_fn(|k| if i == k { 1.0 } else { 0.0 }))
            .collect();
        let rows_for = |s0: f64, s1: f64| {
            let row = |k: usize, s: f64| EdgeRow {
                gradient: core::array::from_fn(|j| if j == k { s } else { 0.0 }),
                value: 1e-6 * s,
                target: 1e-6 * s,
            };
            [row(0, s0), row(1, s1)]
        };
        let b: Vec<f64> = (0..UNKNOWNS)
            .map(|i| match i {
                0 => 1.0,
                1 => 2.0,
                _ => 0.1 * i as f64,
            })
            .collect();
        for (s0, s1) in [(1.0, 1.0), (1e-3, 1.0), (1.0, 1e-3)] {
            let mut a = identity.clone();
            let lin = linearize(&mut a, &b);
            let rows = rows_for(s0, s1);
            let solve = edge_solve(&lin, &rows).expect("independent");
            assert_eq!(
                edge_to_release(&lin, &solve, &rows, &active),
                Some(1),
                "scales {s0}, {s1}"
            );
        }

        // Rows 0 and 1 of A are [1, 0] and [2, 1]: A^T*b = [-1, -1] holds
        // both edges, though the free step A^-1*b = [1, -3] leaves the first
        let mut a = identity.clone();
        a[1][0] = 2.0;
        let b: Vec<f64> = (0..UNKNOWNS)
            .map(|i| match i {
                0 => 1.0,
                1 => -1.0,
                _ => 0.1 * i as f64,
            })
            .collect();
        let lin = linearize(&mut a, &b);
        let free = damped_step(&lin.svd, &lin.c, 0.0);
        assert!(free[0] > 0.0, "the free step leaves the first edge");
        let rows = rows_for(1.0 / lin.scale[0], 1.0 / lin.scale[1]);
        let solve = edge_solve(&lin, &rows).expect("independent");
        assert_eq!(edge_to_release(&lin, &solve, &rows, &active), None);
    }

    /// Linearization, steps and rows near the C3 edge
    ///
    /// Noise-free LEO data with e = 2e-4, the C3 edge at e = 1e-4 held on its
    /// side, and a starting point 1e-6 off in n, so the model has a gradient.
    ///
    /// # Returns
    /// * `(setup, x, lin, steps, held)` - The setup, the starting point, its
    ///   linearization and steps, and the held edge
    ///
    /// # Panics
    /// * If SGP4 fails
    fn near_c3() -> (
        LmSetup,
        [f64; UNKNOWNS],
        Linearization,
        [f64; UNKNOWNS],
        ActiveEdge,
    ) {
        let gp = GenPerturbElementSet {
            epoch_datetime: day(TRUTH_DAY),
            mean_motion_rev_per_day: 15.5,
            eccentricity: 2e-4,
            inclination_deg: 51.6,
            right_ascension_of_ascending_node_deg: 10.0,
            argument_of_perigee_deg: 0.0,
            mean_anomaly_deg: 0.0,
            bstar: 1e-3,
            classification: 'U',
            ..Default::default()
        };
        let t = init_sgp4(&gp, None).expect("initializes");
        let obs = observe_every(&t, TRUTH_DAY, 10.0, 145, true);
        let mut opts = epoch_opts(TRUTH_DAY);
        opts.initial_guess = Some(gp);
        let setup = lm_setup(&obs, &opts);
        let (lin, x, steps, held) = {
            let problem = setup_problem(&setup);
            let kept = all_kept(&setup);
            let mut x = unknowns(&setup.guess.elements, setup.guess.bstar);
            x[0] *= 1.0 + 1e-6;
            let b = whitened_residuals(&problem, &kept, &x).expect("evaluates");
            let steps = difference_steps(&x, max_tau(&problem));
            let mut a = jacobian(&problem, &kept, &x, &b, &steps).expect("evaluates");
            let here = natural_propagator(&problem, &x).expect("initializes");
            let held = ActiveEdge {
                edge: Edge::C3,
                side: edge_side(&here, Edge::C3),
            };
            (linearize(&mut a, &b), x, steps, held)
        };
        (setup, x, lin, steps, held)
    }

    /// A point left in the interior is pulled back onto a curved edge
    ///
    /// At e = 2e-4, far inside the C3 edge's side, the point is moved into
    /// the hold band of the edge; a point already in it isn't moved.
    ///
    /// # Panics
    /// * If the point stays in the interior or a placed point moves
    #[test]
    fn test_pull_from_interior() {
        let (setup, x, lin, steps, held) = near_c3();
        let problem = setup_problem(&setup);
        let here = natural_propagator(&problem, &x).expect("initializes");
        let rows = edge_rows(&problem, &here, &x, &steps, &lin.scale, &[held]).expect("rows");
        assert!(!row_on_edge(&rows[0]), "starts in the interior");
        let moved = pull_onto_edges(&problem, x, &rows, &[held], &lin.scale).expect("placed");
        let there = natural_propagator(&problem, &moved).expect("initializes");
        let g = edge_value(&there, Edge::C3);
        assert!(in_hold_band(g, held.side, rows[0].target), "{g:e}");
        assert_eq!(
            pull_onto_edges(&problem, moved, &rows, &[held], &lin.scale),
            Some(moved)
        );
    }

    /// The step test along an edge fails in the interior
    ///
    /// At a converged point with no edge, the step test along an edge passes
    /// when the point is at the edge's target and fails when it is far
    /// beyond it.
    ///
    /// # Panics
    /// * If the test passes in the interior or fails at the target
    #[test]
    fn test_tangent_converged_on_edge() {
        let (setup, x, _, _, _) = near_c3();
        let problem = setup_problem(&setup);
        let kept = all_kept(&setup);
        let run = levenberg_marquardt(&problem, &kept, &x, &setup.opts);
        assert_eq!(run.status, LmStatus::Converged);
        let lin = run.linearization.expect("linearized");
        let rows_b = residual_rows(&problem, &kept);
        let at = EdgeRow {
            gradient: [1.0, 0.5, -0.2, 0.0, 0.3, 0.0, 0.0],
            value: 1e-6,
            target: 1e-6,
        };
        let far = EdgeRow { value: 1e-3, ..at };
        let tol = setup.opts.tolerance;
        let solve = edge_solve(&lin, &[at]).expect("one edge");
        assert!(tangent_converged(&solve, &[at], run.cost, rows_b, tol));
        let solve = edge_solve(&lin, &[far]).expect("one edge");
        assert!(!tangent_converged(&solve, &[far], run.cost, rows_b, tol));
    }

    /// A step blocked at once holds the edge only where it can slide
    ///
    /// A step that crosses a new edge within [`EDGE_BLOCK_FRACTION`] of its
    /// length holds the edge when the point is at its target. From far
    /// inside, it holds the edge when the move onto the target is downhill,
    /// and fails, to be damped, when that move is uphill; flipping the
    /// gradient gives one of each.
    ///
    /// # Panics
    /// * If the outcome is wrong
    #[test]
    fn test_blocked_from_interior() {
        let (setup, x, lin, _, held) = near_c3();
        let problem = setup_problem(&setup);
        let kept = all_kept(&setup);
        let blocked = |row: EdgeRow| {
            let solve = edge_solve(&lin, &[row]).expect("one edge");
            let downhill = is_positive(model_reduction(&lin, &solve.move_p));
            let outcome = blocked_step(
                &problem,
                &kept,
                &lin,
                &x,
                &x,
                0.5 * EDGE_BLOCK_FRACTION,
                &[row],
                &[held],
                &solve,
            );
            (outcome, downhill)
        };
        let gradient = [1.0, 0.5, -0.2, 0.0, 0.3, 0.0, 0.0];
        let at = EdgeRow {
            gradient,
            value: 1e-6 * held.side,
            target: 1e-6 * held.side,
        };
        assert!(matches!(blocked(at).0, Blocked::AtEdge));
        let mut uphill = 0;
        for sign in [1.0, -1.0] {
            let far = EdgeRow {
                gradient: core::array::from_fn(|k| sign * gradient[k]),
                value: 1e-5 * held.side,
                ..at
            };
            match blocked(far) {
                (Blocked::AtEdge, true) => {}
                (Blocked::Failed, false) => uphill += 1,
                _ => panic!("sign {sign}: wrong outcome"),
            }
        }
        assert_eq!(uphill, 1);
    }

    /// The first edge a step crosses is the nearest along it
    ///
    /// A step from e = 0.69 to e = 0.72 under half-day resonance crosses the
    /// 0.70 and 0.715 bands, whose gradients are parallel; only the 0.70 one
    /// is returned, a third of the way along.
    ///
    /// # Panics
    /// * If another edge or fraction is returned
    #[test]
    fn test_first_crossed() {
        let heo = GenPerturbElementSet {
            epoch_datetime: day(TRUTH_DAY),
            mean_motion_rev_per_day: 2.006,
            eccentricity: 0.69,
            inclination_deg: 63.4,
            argument_of_perigee_deg: 270.0,
            bstar: 1e-4,
            classification: 'U',
            ..Default::default()
        };
        let here = init_sgp4(&heo, None).expect("initializes");
        let there = init_sgp4(
            &GenPerturbElementSet {
                eccentricity: 0.72,
                ..heo
            },
            None,
        )
        .expect("initializes");
        let (edge, side, fraction) = first_crossed(&here, &there, &[]).expect("crosses");
        assert_eq!(edge, Edge::HalfDayBand(1));
        assert_eq!(side, -1.0);
        assert!(abs(fraction - 1.0 / 3.0) < 1e-9, "{fraction}");
        let held = [ActiveEdge { edge, side }];
        let (next, ..) = first_crossed(&here, &there, &held).expect("crosses");
        assert_eq!(next, Edge::HalfDayBand(2));
    }

    /// Exactly on a threshold, the side is SGP4's
    ///
    /// # Panics
    /// * If [`edge_side`] disagrees with SGP4's branch at e = 1e-4, 0.5,
    ///   0.65 or 0.70
    #[test]
    fn test_edge_side_on_threshold() {
        let leo = GenPerturbElementSet {
            epoch_datetime: day(TRUTH_DAY),
            mean_motion_rev_per_day: 15.5,
            eccentricity: C3_E,
            inclination_deg: 51.6,
            bstar: 1e-4,
            classification: 'U',
            ..Default::default()
        };
        let s = init_sgp4(&leo, None).expect("initializes");
        assert_eq!(edge_value(&s, Edge::C3), 0.0);
        assert!(!s.branches.c3_terms);
        assert_eq!(edge_side(&s, Edge::C3), -1.0);

        let heo = GenPerturbElementSet {
            mean_motion_rev_per_day: 2.006,
            inclination_deg: 63.4,
            argument_of_perigee_deg: 270.0,
            ..leo
        };
        let at = |e: f64| {
            init_sgp4(
                &GenPerturbElementSet {
                    eccentricity: e,
                    ..heo.clone()
                },
                None,
            )
            .expect("initializes")
        };
        let s = at(HALF_DAY_E);
        assert!(s.half_day_resonance);
        assert_eq!(edge_side(&s, Edge::HalfDayEccentricity), 1.0);
        let s = at(HALF_DAY_BAND_E[0]);
        assert_eq!(s.branches.half_day_band, 0);
        assert_eq!(edge_side(&s, Edge::HalfDayBand(0)), -1.0);
        let s = at(HALF_DAY_BAND_E[1]);
        assert_eq!(s.branches.half_day_band, 2);
        assert_eq!(edge_side(&s, Edge::HalfDayBand(1)), 1.0);
    }

    /// A run that steps across two half-day bands at once slides along the first
    ///
    /// Noise-free data from e = 0.72 and a start at e = 0.69: the run held at
    /// band 1 converges against the 0.70 band edge instead of stopping at the
    /// damping limit.
    ///
    /// # Panics
    /// * If the run doesn't converge against the 0.70 edge on its side
    #[test]
    fn test_band_crossing_run() {
        let heo = GenPerturbElementSet {
            epoch_datetime: day(TRUTH_DAY),
            mean_motion_rev_per_day: 2.006,
            eccentricity: 0.72,
            inclination_deg: 63.4,
            argument_of_perigee_deg: 270.0,
            bstar: 1e-4,
            classification: 'U',
            ..Default::default()
        };
        let t = init_sgp4(&heo, None).expect("initializes");
        let obs = observe_every(&t, TRUTH_DAY, 30.0, 97, true);
        let mut opts = epoch_opts(TRUTH_DAY);
        opts.initial_guess = Some(GenPerturbElementSet {
            eccentricity: 0.69,
            ..heo
        });
        let setup = lm_setup(&obs, &opts);
        let (problem, kept, x0) = setup_start(&setup);
        let run = levenberg_marquardt(&problem, &kept, &x0, &opts);
        assert_eq!(run.status, LmStatus::Converged, "{run:?}");
        assert!(on_held_side(&problem, &run.x));
        assert!(
            run.active.iter().any(|a| a.edge == Edge::HalfDayBand(1)),
            "{:?}",
            run.active
        );
    }

    /// A start whose elements don't choose the held branches fails at once
    ///
    /// # Panics
    /// * If the run doesn't stop with `StartFailed`
    #[test]
    fn test_start_off_held_side() {
        let t = truth(0);
        let obs = observe_every(&t, TRUTH_DAY, 30.0, 49, true);
        let setup = lm_setup(&obs, &epoch_opts(TRUTH_DAY));
        let problem = setup_problem(&setup);
        let mut other = problem.branches;
        other.deep_space = !other.deep_space;
        let held = held_to(&problem, other);
        let x0 = unknowns(&setup.guess.elements, setup.guess.bstar);
        let run = levenberg_marquardt(&held, &all_kept(&setup), &x0, &setup.opts);
        assert_eq!(run.status, LmStatus::StartFailed);
        assert_eq!(run.iterations, 0);
    }

    /// The result across stands only if it is clearly below the slide floor
    ///
    /// It must hold other branches, have converged and cost less than the
    /// floor by more than the floor's tie margin; otherwise the first run
    /// resumes.
    ///
    /// # Panics
    /// * If the rule is wrong
    #[test]
    fn test_across_stands() {
        let first = Branches {
            c3_terms: false,
            ..Branches::default()
        };
        let across = Branches {
            c3_terms: true,
            ..Branches::default()
        };
        let fit = |cost: f64, status: LmStatus, branches: Branches| SideFit {
            run: LmRun {
                x: [0.0; UNKNOWNS],
                cost,
                iterations: 1,
                status,
                active: Vec::new(),
                linearization: None,
                slide_floor: None,
            },
            branches,
            iterations: 1,
        };
        // 107 rows: 100 degrees of freedom, margin 1.0 at a floor of 100
        let stands = |f: &SideFit| across_stands(f, &first, 100.0, 107);
        assert!(stands(&fit(98.9, LmStatus::Converged, across)));
        assert!(!stands(&fit(99.1, LmStatus::Converged, across)));
        assert!(!stands(&fit(50.0, LmStatus::IterationLimit, across)));
        assert!(!stands(&fit(50.0, LmStatus::Converged, first)));
    }

    /// The first run stops on the C3 edge when the optimum is across it
    ///
    /// A noisy 3-day ISS fit whose start lies inside e = 1e-4, which took 24
    /// builds sliding along the edge: the run stops on the edge within 10
    /// builds, below its slide floor's reach of the result across, and the
    /// fit across converges in 12 builds in all. Resumed, the first run
    /// ends above the result across.
    ///
    /// # Panics
    /// * If the run doesn't stop early or the fit picks the wrong side
    #[test]
    fn test_fit_slide_stops_across() {
        let t = truth(2);
        let opts = FitOptions {
            bstar_prior_center: Some(t.gp.bstar),
            ..epoch_opts(TRUTH_DAY)
        };
        let setup = lm_setup(&noisy_states(&t, 24), &opts);
        let (problem, kept, x0) = setup_start(&setup);
        assert!(!setup.guess.branches.c3_terms, "start inside e = 1e-4");

        let first = lm_loop(&problem, &kept, &x0, &opts, true);
        assert_eq!(first.status, LmStatus::Across);
        assert!(first.iterations <= 10, "{}", first.iterations);
        assert!(!first.active.is_empty());
        let floor = first.slide_floor.expect("slide floor");
        assert!(floor < first.cost);

        let fit = fit_sides(&problem, &kept, &x0, &opts);
        assert_eq!(fit.run.status, LmStatus::Converged);
        assert!(fit.branches.c3_terms);
        assert!(fit.iterations <= 12, "{}", fit.iterations);
        let rows_b = residual_rows(&problem, &kept);
        assert!(fit.run.cost < floor - tie_margin(floor, rows_b));

        let resumed = levenberg_marquardt(&problem, &kept, &first.x, &opts);
        assert!(resumed.cost > fit.run.cost + tie_margin(fit.run.cost, rows_b));
    }

    /// The near-tie rule keeps the side fit first, with two exceptions
    ///
    /// With degrees of freedom the margin is the variance factor of the best.
    /// A single state has none, and any clearly lower cost wins. Within the
    /// margin, a converged run replaces one that didn't converge.
    ///
    /// # Panics
    /// * If a run replaces the best wrongly
    #[test]
    fn test_replaces_best() {
        let run = |cost: f64, status: LmStatus| LmRun {
            x: [0.0; UNKNOWNS],
            cost,
            iterations: 1,
            status,
            active: Vec::new(),
            linearization: None,
            slide_floor: None,
        };
        // 107 rows: 100 degrees of freedom, variance factor 1.0 at J = 100
        let best = run(100.0, LmStatus::Converged);
        assert!(!replaces_best(&best, &run(99.5, LmStatus::Converged), 107));
        assert!(!replaces_best(&best, &run(99.0, LmStatus::Converged), 107));
        assert!(replaces_best(&best, &run(98.9, LmStatus::Converged), 107));
        assert!(replaces_best(
            &best,
            &run(50.0, LmStatus::DampingLimit),
            107
        ));
        assert!(!replaces_best(
            &best,
            &run(50.0, LmStatus::StartFailed),
            107
        ));
        assert!(!replaces_best(
            &best,
            &run(f64::INFINITY, LmStatus::Converged),
            107
        ));

        // A converged run beats an unconverged one within the margin
        let stuck = run(100.0, LmStatus::IterationLimit);
        assert!(replaces_best(&stuck, &run(100.5, LmStatus::Converged), 107));
        assert!(!replaces_best(
            &stuck,
            &run(101.5, LmStatus::Converged),
            107
        ));
        assert!(!replaces_best(
            &stuck,
            &run(100.5, LmStatus::DampingLimit),
            107
        ));

        // A single state: 7 rows, no degrees of freedom
        let wrong_side = run(1e4, LmStatus::Converged);
        assert!(replaces_best(
            &wrong_side,
            &run(1e-24, LmStatus::Converged),
            7
        ));
        let exact = run(1e-24, LmStatus::Converged);
        assert!(!replaces_best(&exact, &run(1e-25, LmStatus::Converged), 7));
    }

    /// Noisy fits near an edge choose the truth's side, also from the interior
    ///
    /// The truth a hair inside each side of e = 1e-4 (LEO, B* 1e-3, 1 day of
    /// states every 10 minutes, 10 m noise, 6 seeds each): every fit on both
    /// sides converges on the truth's side, and in some the first run ended in
    /// the interior, within the trigger distance, on the other side.
    ///
    /// # Panics
    /// * If a fit doesn't converge or chooses the other side, or no interior
    ///   result triggered the other side
    #[test]
    fn test_noisy_both_sides() {
        let leo = GenPerturbElementSet {
            epoch_datetime: day(TRUTH_DAY),
            mean_motion_rev_per_day: 15.5,
            eccentricity: 1e-4,
            inclination_deg: 51.6,
            right_ascension_of_ascending_node_deg: 10.0,
            bstar: 1e-3,
            classification: 'U',
            ..Default::default()
        };
        let e_set: fn(&mut GenPerturbElementSet, f64) = |gp, v| gp.eccentricity = v;
        let (v_lo, v_hi) = gate(&leo, e_set, |s| s.branches.c3_terms, 0.5e-4, 2e-4);
        let sigma = 0.01;
        let mut interior_switches = 0;
        for v in [v_lo + (0.5e-4 - v_lo) * 1e-9, v_hi + (2e-4 - v_hi) * 1e-9] {
            let t = init_sgp4(&with_value(&leo, e_set, v), None).expect("initializes");
            for seed in 1..=6u64 {
                let mut rng = 2024 + seed;
                let mut obs = observe_every(&t, TRUTH_DAY, 10.0, 145, true);
                let sigma_v = rad_per_min(leo.mean_motion_rev_per_day) / SECONDS_PER_MINUTE * sigma;
                for ob in obs.iter_mut() {
                    add_noise(ob, sigma, sigma_v, &mut rng);
                }
                let mut opts = epoch_opts(TRUTH_DAY);
                opts.bstar_prior_center = Some(leo.bstar);
                let setup = lm_setup(&obs, &opts);
                let (problem, kept, x0) = setup_start(&setup);
                let first = levenberg_marquardt(&problem, &kept, &x0, &opts);
                let fit = fit_sides(&problem, &kept, &x0, &opts);
                assert_eq!(fit.run.status, LmStatus::Converged, "seed {seed}");
                assert_eq!(
                    live_branches(&fit.branches),
                    live_branches(&t.branches),
                    "seed {seed}"
                );
                if first.active.is_empty() && fit.branches != problem.branches {
                    interior_switches += 1;
                }
            }
        }
        assert!(interior_switches > 0);
    }

    /// LM fits with WGS-84 as with WGS-72
    ///
    /// # Panics
    /// * If a noise-free WGS-84 fit doesn't converge to its truth
    #[test]
    fn test_lm_wgs84() {
        use crate::common::WGS84;
        let gp = truth(0).gp;
        let t = init_sgp4(&gp, Some(&WGS84)).expect("initializes");
        let obs = observe_every(&t, TRUTH_DAY, 30.0, 49, true);
        let mut opts = epoch_opts(TRUTH_DAY);
        opts.wgs = Some(WGS84);
        opts.bstar_prior_center = Some(gp.bstar);
        let setup = lm_setup(&obs, &opts);
        let (problem, kept, x0) = setup_start(&setup);
        let run = levenberg_marquardt(&problem, &kept, &x0, &opts);
        assert_eq!(run.status, LmStatus::Converged);
        let fitted = held_propagator(&problem, &run.x).expect("initializes");
        for &j in &kept {
            let a = sgp4_prop_delta(&fitted, problem.taus[j]).expect("propagates");
            let b = sgp4_prop_delta(&t, problem.taus[j]).expect("propagates");
            let d: [f64; 3] = core::array::from_fn(|c| a.position_km[c] - b.position_km[c]);
            assert!(norm(&d) < 1e-6, "{} km at {}", norm(&d), problem.taus[j]);
        }
    }

    /// A column falls back to the one-sided difference where SGP4 fails on one side
    ///
    /// B* is set just below the value at which the orbit decays before the
    /// last observation, so a step up in B* fails SGP4 there: the B* column is
    /// the backward difference, built without evaluating the failed side
    /// twice, and it matches the forced backward column.
    ///
    /// # Panics
    /// * If the column isn't backward, or differs from the forced one
    #[test]
    fn test_one_sided_where_sgp4_fails() {
        let base = GenPerturbElementSet {
            epoch_datetime: day(TRUTH_DAY),
            mean_motion_rev_per_day: 16.3,
            eccentricity: 1e-3,
            inclination_deg: 51.6,
            bstar: 1e-3,
            classification: 'U',
            ..Default::default()
        };
        let tau_last = 1440.0;
        let decays = |bstar: f64| {
            let s = init_sgp4(&with_value(&base, |gp, v| gp.bstar = v, bstar), None)
                .expect("initializes");
            sgp4_prop_delta(&s, tau_last).is_err()
        };
        let (mut lo, mut hi) = (1e-3, 10.0);
        assert!(!decays(lo) && decays(hi));
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if mid == lo || mid == hi {
                break;
            }
            if decays(mid) { hi = mid } else { lo = mid }
        }
        let bstar = lo * (1.0 - 2e-4);
        let gp = with_value(&base, |gp, v| gp.bstar = v, bstar);
        let t = init_sgp4(&gp, None).expect("initializes");
        let obs = observe_every(&t, TRUTH_DAY, tau_last / 8.0, 9, true);
        let mut opts = epoch_opts(TRUTH_DAY);
        opts.initial_guess = Some(gp.clone());
        opts.bstar_prior_center = Some(bstar);
        let setup = lm_setup(&obs, &opts);
        let problem = setup_problem(&setup);
        let kept = all_kept(&setup);
        let (x, _) = truth_unknowns(&t);
        let b = whitened_residuals(&problem, &kept, &x).expect("evaluates");
        let h = difference_steps(&x, max_tau(&problem))[BSTAR_INDEX];
        let mut up = x;
        up[BSTAR_INDEX] += h;
        assert!(whitened_residuals(&problem, &kept, &up).is_none());
        let (column, direction) =
            difference_column(&problem, &kept, &x, &b, BSTAR_INDEX, h, None).expect("one side");
        assert_eq!(direction, Difference::Backward);
        let (forced, _) = difference_column(
            &problem,
            &kept,
            &x,
            &b,
            BSTAR_INDEX,
            h,
            Some(Difference::Backward),
        )
        .expect("backward");
        assert_eq!(column, forced);
    }

    /// The step tests fail on a cost that isn't finite
    ///
    /// A step that passes both tests at a finite cost fails them at an
    /// infinite or NaN cost, since inf <= inf would pass.
    ///
    /// # Panics
    /// * If a test passes at a cost that isn't finite
    #[test]
    fn test_step_tests_infinite_cost() {
        let mut a: Vec<[f64; UNKNOWNS]> = (0..UNKNOWNS + 3)
            .map(|i| core::array::from_fn(|k| if i == k { 1.0 } else { 0.0 }))
            .collect();
        let mut b = alloc::vec![0.0; UNKNOWNS + 3];
        b[0] = 1e-4;
        b[UNKNOWNS] = 10.0;
        let lin = linearize(&mut a, &b);
        let row = EdgeRow {
            gradient: [0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            value: 1e-6,
            target: 1e-6,
        };
        let solve = edge_solve(&lin, &[row]).expect("one edge");
        assert!(step_converged(&lin, 100.0, b.len(), 1e-3));
        assert!(tangent_converged(&solve, &[row], 100.0, b.len(), 1e-3));
        for cost in [f64::INFINITY, f64::NAN] {
            assert!(!step_converged(&lin, cost, b.len(), 1e-3), "{cost}");
            assert!(
                !tangent_converged(&solve, &[row], cost, b.len(), 1e-3),
                "{cost}"
            );
        }
    }

    /// A point too close to an active edge is moved back to its target
    ///
    /// Closer than a quarter of the target on the run's side, beyond the
    /// edge, or NaN is too close; within the hold band isn't. A point placed
    /// at a tenth of the C3 edge's target is moved into the hold band, on the
    /// held side, with its residuals.
    ///
    /// # Panics
    /// * If a point is misjudged or isn't restored
    #[test]
    fn test_restore_offsets() {
        let row = |value: f64| EdgeRow {
            gradient: [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            value,
            target: 1e-6,
        };
        let held = [ActiveEdge {
            edge: Edge::C3,
            side: 1.0,
        }];
        assert!(too_close(&[row(0.1e-6)], &held));
        assert!(too_close(&[row(-0.5e-6)], &held));
        assert!(too_close(&[row(f64::NAN)], &held));
        assert!(!too_close(&[row(0.5e-6)], &held));
        assert!(!too_close(&[row(1.5e-6)], &held));

        let (setup, x, lin, steps, held) = near_c3();
        let problem = setup_problem(&setup);
        let kept = all_kept(&setup);
        let here = natural_propagator(&problem, &x).expect("initializes");
        let rows = edge_rows(&problem, &here, &x, &steps, &lin.scale, &[held]).expect("rows");

        // Place the point at a tenth of the target
        let tenth: Vec<EdgeRow> = rows
            .iter()
            .map(|r| EdgeRow {
                target: 0.1 * r.target,
                ..*r
            })
            .collect();
        let close = pull_onto_edges(&problem, x, &tenth, &[held], &lin.scale).expect("placed");
        let at_close = natural_propagator(&problem, &close).expect("initializes");
        let steps_close = difference_steps(&close, max_tau(&problem));
        let rows_close = edge_rows(
            &problem,
            &at_close,
            &close,
            &steps_close,
            &lin.scale,
            &[held],
        )
        .expect("rows");
        assert!(too_close(&rows_close, &[held]));

        let (moved, b) = restore_offsets(&problem, &kept, &close, &rows_close, &[held], &lin.scale)
            .expect("restored");
        assert!(on_held_side(&problem, &moved));
        let there = natural_propagator(&problem, &moved).expect("initializes");
        let g = edge_value(&there, Edge::C3);
        assert!(in_hold_band(g, held.side, rows_close[0].target), "{g:e}");
        assert_eq!(Some(b), whitened_residuals(&problem, &kept, &moved));
    }

    /// The damping limit keeps the start and its linearization
    ///
    /// A stale guess half a rev/day off 3 days of ISS data, with
    /// `max_damping` just above `initial_damping`: the first damped step is
    /// rejected, the damping passes its limit, and the run stops after one
    /// build at the start, with the linearization there. `fit_gp` returns
    /// `NotConverged` with the bad fit filled in.
    ///
    /// # Panics
    /// * If the run doesn't stop on the damping limit at the start
    #[test]
    fn test_lm_damping_limit() {
        let t = truth(2);
        let mut burned = t.gp.clone();
        burned.mean_motion_rev_per_day += 0.5;
        let after = init_sgp4(&burned, None).expect("initializes");
        let obs = observe_every(&after, TRUTH_DAY, 30.0, 145, true);
        let mut opts = epoch_opts(TRUTH_DAY);
        opts.initial_guess = Some(t.gp.clone());
        opts.max_damping = 1.5 * opts.initial_damping;
        let setup = lm_setup(&obs, &opts);
        let (problem, kept, x0) = setup_start(&setup);
        let start_cost = sum_of_squares(&whitened_residuals(&problem, &kept, &x0).unwrap());
        let run = levenberg_marquardt(&problem, &kept, &x0, &opts);
        assert_eq!(run.status, LmStatus::DampingLimit);
        assert_eq!(run.iterations, 1);
        assert_eq!(run.x, x0);
        assert_eq!(run.cost, start_cost);
        assert!(run.linearization.is_some());

        match fit_gp(&obs, &opts) {
            Err(FitError::NotConverged(result)) => {
                assert!(result.iterations >= 1);
                assert!(
                    result.rms_position_km.expect("positions") > 100.0,
                    "{}",
                    result.rms_position_km.expect("positions")
                );
            }
            Ok(result) => panic!(
                "converged, RMS {} km",
                result.rms_position_km.expect("positions")
            ),
            Err(err) => panic!("{err:?}"),
        }
    }

    /// A single state fits across an edge
    ///
    /// One state 6 hours after the epoch of an orbit just inside the 225-minute
    /// deep-space gate, with an initial guess just outside it: the first run
    /// holds the near-Earth branches and ends short of the state, and the run
    /// across, with no degrees of freedom and so the s^2_floor margin, wins
    /// and fits the state. `fit_gp` returns the deep-space fit.
    ///
    /// # Panics
    /// * If the fit stays on the starting side or misses the state
    #[test]
    fn test_single_state_across_edge() {
        let base = gate_base();
        let n_set: fn(&mut GenPerturbElementSet, f64) = |gp, v| gp.mean_motion_rev_per_day = v;
        let (deep, near) = gate(&base, n_set, |s| s.deep_space, 6.3, 6.5);
        let truth_gp = with_value(&base, n_set, deep * (1.0 - 1e-6));
        let t = init_sgp4(&truth_gp, None).expect("initializes");
        assert!(t.deep_space);
        let obs = [observe(&t, TRUTH_DAY + 0.25, true)];
        let opts = FitOptions {
            initial_guess: Some(with_value(&base, n_set, near * (1.0 + 1e-6))),
            bstar_prior_center: Some(truth_gp.bstar),
            ..epoch_opts(TRUTH_DAY)
        };
        let setup = lm_setup(&obs, &opts);
        assert!(!setup.guess.branches.deep_space, "start across the gate");
        let problem = setup_problem(&setup);
        let kept = all_kept(&setup);
        assert_eq!(residual_rows(&problem, &kept), UNKNOWNS);
        let x0 = unknowns(&setup.guess.elements, setup.guess.bstar);

        let first = levenberg_marquardt(&problem, &kept, &x0, &opts);
        assert!(on_held_side(&problem, &first.x));
        assert!(first.cost > CONVERGENCE_FLOOR, "{}", first.cost);
        let fit = fit_sides(&problem, &kept, &x0, &opts);
        assert_eq!(fit.run.status, LmStatus::Converged);
        assert!(fit.branches.deep_space);
        assert!(fit.run.cost < first.cost - CONVERGENCE_FLOOR);

        let result = fit_gp(&obs, &opts).expect("fits");
        assert!(result.sgp4.deep_space);
        assert!(
            result.rms_position_km.expect("positions") < 1e-6,
            "{}",
            result.rms_position_km.expect("positions")
        );
        assert_eq!(result.variance_factor, None);
    }

    /// A starting point SGP4 can't evaluate ends the run at once
    ///
    /// # Panics
    /// * If the run doesn't stop with `StartFailed`
    #[test]
    fn test_lm_start_failed() {
        let t = truth(2);
        let obs = observe_every(&t, TRUTH_DAY, 10.0, 10, true);
        let setup = lm_setup(&obs, &epoch_opts(TRUTH_DAY));
        let problem = setup_problem(&setup);
        let mut x0 = unknowns(&setup.guess.elements, setup.guess.bstar);
        x0[1] = 2.0;
        let run = levenberg_marquardt(&problem, &all_kept(&setup), &x0, &setup.opts);
        assert_eq!(run.status, LmStatus::StartFailed);
        assert_eq!(run.iterations, 0);
        assert_eq!(run.x, x0);
        assert!(run.cost.is_infinite());
    }

    /// The iteration cap keeps the last accepted point
    ///
    /// One Jacobian build from a start 1 km off takes one step, which lowers
    /// the cost, and stops at the cap without a second build to test it.
    ///
    /// # Panics
    /// * If the run doesn't stop at the cap with a lower cost
    #[test]
    fn test_lm_iteration_limit() {
        let t = truth(2);
        let obs = observe_every(&t, TRUTH_DAY, 10.0, 145, true);
        let mut opts = epoch_opts(TRUTH_DAY);
        opts.initial_guess = Some(t.gp.clone());
        opts.max_iterations = 1;
        let setup = lm_setup(&obs, &opts);
        let problem = setup_problem(&setup);
        let kept = all_kept(&setup);
        let mut x0 = unknowns(&setup.guess.elements, setup.guess.bstar);
        x0[5] += 1.0 / 6778.0;
        let start_cost = sum_of_squares(&whitened_residuals(&problem, &kept, &x0).unwrap());
        let run = levenberg_marquardt(&problem, &kept, &x0, &opts);
        assert_eq!(run.status, LmStatus::IterationLimit);
        assert_eq!(run.iterations, 1);
        assert!(run.cost < 1e-3 * start_cost, "{} vs {start_cost}", run.cost);
    }

    /// Full state of a TLE at minutes from its epoch
    ///
    /// The time comes from the epoch field of line 1, so it is exact on the
    /// TLE grid at the epoch.
    ///
    /// # Arguments
    /// * `case` - Index into [`OREKIT_TLES`]
    /// * `minutes` - Minutes from the TLE epoch
    ///
    /// # Returns
    /// * `(tle, obs)` - The TLE's propagator and the noise-free state
    ///
    /// # Panics
    /// * If the TLE doesn't parse or SGP4 fails
    fn tle_state(case: usize, minutes: f64) -> (Sgp4, FitObservation) {
        let (line1, line2) = OREKIT_TLES[case];
        let tle = crate::gp::from_tle_lines(line1, line2, None).expect("valid TLE");
        let year: i32 = line1[18..20].parse().expect("year");
        let doy: f64 = line1[20..32].parse().expect("day of year");
        let year = if year < 57 { 2000 + year } else { 1900 + year };
        let datetime = if minutes == 0.0 {
            tle.gp.epoch_datetime
        } else {
            crate::time::dayofyr2utc(year, doy + minutes / MINUTES_PER_DAY).expect("valid time")
        };
        let state = sgp4_prop_datetime(&tle, &datetime).expect("propagates");
        let obs = new_fit_observation(
            datetime,
            FitMeasurement::State {
                frame: CoordinateFrame::TEME,
                position_km: state.position_km,
                velocity_km_per_s: state.velocity_km_per_s,
                noise: None,
            },
        );
        (tle, obs)
    }

    /// Metadata copied from an element set
    ///
    /// # Arguments
    /// * `gp` - The element set
    ///
    /// # Returns
    /// * `metadata` - Every field set from `gp`
    fn metadata_of(gp: &GenPerturbElementSet) -> GpMetadata {
        GpMetadata {
            name: Some(gp.common_name.clone()),
            catalog_number: Some(gp.satellite_catalog_number),
            intl_designator: Some(gp.international_designator.clone()),
            classification: Some(gp.classification),
            element_set_number: Some(gp.element_set_number),
            rev_number: Some(gp.revolution_number_at_epoch),
        }
    }

    /// Orekit cases O1 and O2: the elements come back from a single state
    ///
    /// The TEME state at each TLE epoch, with no initial GP set, gives back
    /// n, e, i, the node, the argument of perigee and the mean anomaly within
    /// Orekit's fixed-point tolerances. B* is 0 without a prior center, since
    /// the state at the epoch doesn't depend on it, and exactly the center
    /// with one.
    ///
    /// # Panics
    /// * If an element is off by more than the tolerance, or B* isn't as set
    #[test]
    fn test_fit_orekit_elements() {
        for (case, tol) in [(0, 5.2e-9), (1, 9.2e-8)] {
            let (tle, obs) = tle_state(case, 0.0);
            for center in [None, Some(tle.gp.bstar)] {
                let opts = FitOptions {
                    bstar_prior_center: center,
                    ..FitOptions::default()
                };
                let result = fit_gp(&[obs], &opts).expect("fits");
                let (g, t) = (&result.sgp4.gp, &tle.gp);
                for (name, fit, want) in [
                    ("n", g.mean_motion_rev_per_day, t.mean_motion_rev_per_day),
                    ("e", g.eccentricity, t.eccentricity),
                    ("i", g.inclination_deg, t.inclination_deg),
                    (
                        "node",
                        g.right_ascension_of_ascending_node_deg,
                        t.right_ascension_of_ascending_node_deg,
                    ),
                    ("argp", g.argument_of_perigee_deg, t.argument_of_perigee_deg),
                    ("M", g.mean_anomaly_deg, t.mean_anomaly_deg),
                ] {
                    let rel = abs(fit - want) / abs(want);
                    assert!(rel <= tol, "O{} {name}: {rel:e}", case + 1);
                }
                assert_eq!(g.bstar, center.unwrap_or(0.0), "O{}", case + 1);
                assert_eq!(result.variance_factor, None);
            }
        }
    }

    /// Orekit cases O1, O3, O4 and O5: the TLE text comes back
    ///
    /// The state at each TLE epoch, with the TLE's B* as the prior center (O5
    /// with default options, the hard case), its metadata in `metadata`, and
    /// ndot and nddot copied on, writes the same TLE text as the parsed TLE.
    /// O1, whose zero fields the writer formats as the original does, gives
    /// back both lines character for character.
    ///
    /// # Panics
    /// * If a fit fails or its text differs
    #[test]
    fn test_fit_orekit_text() {
        for case in [0, 2, 3, 4] {
            let (tle, obs) = tle_state(case, 0.0);
            let mut opts = FitOptions::default();
            if case != 4 {
                opts.bstar_prior_center = Some(tle.gp.bstar);
            }
            opts.metadata = metadata_of(&tle.gp);
            let result = fit_gp(&[obs], &opts).expect("fits");
            let mut fitted = result.sgp4;
            fitted.gp.first_derivative_of_mean_motion_rev_per_day2 =
                tle.gp.first_derivative_of_mean_motion_rev_per_day2;
            fitted.gp.second_derivative_of_mean_motion_rev_per_day3 =
                tle.gp.second_derivative_of_mean_motion_rev_per_day3;
            let text = crate::gp::to_tle_string(&[fitted]).expect("writes");
            let want = crate::gp::to_tle_string(&[tle]).expect("writes");
            assert_eq!(text, want, "O{}", case + 1);
            if case == 0 {
                let (line1, line2) = OREKIT_TLES[0];
                assert!(text.contains(line1) && text.contains(line2), "{text}");
            }
        }
    }

    /// Metadata comes from the initial GP set unless `metadata` sets it
    ///
    /// The ISS state at its TLE epoch with the TLE as the initial GP set
    /// carries its name, catalog number, classification, designator,
    /// element set number and rev number exactly; a catalog number and name
    /// set in `metadata` override those, and the rest still come from the
    /// initial GP set. With neither, the defaults apply.
    ///
    /// # Panics
    /// * If a field doesn't come from the right place
    #[test]
    fn test_fit_metadata() {
        let (tle, obs) = tle_state(2, 0.0);
        let mut initial = tle.gp.clone();
        initial.common_name = String::from("ISS (ZARYA)");
        initial.classification = 'C';
        let mut opts = FitOptions {
            initial_guess: Some(initial.clone()),
            ..FitOptions::default()
        };
        let gp = fit_gp(&[obs], &opts).expect("fits").sgp4.gp;
        assert_eq!(gp.common_name, initial.common_name);
        assert_eq!(
            gp.satellite_catalog_number,
            initial.satellite_catalog_number
        );
        assert_eq!(gp.classification, 'C');
        assert_eq!(
            gp.international_designator,
            initial.international_designator
        );
        assert_eq!(gp.element_set_number, initial.element_set_number);
        assert_eq!(
            gp.revolution_number_at_epoch,
            initial.revolution_number_at_epoch
        );
        assert_eq!(
            gp.first_derivative_of_mean_motion_rev_per_day2,
            initial.first_derivative_of_mean_motion_rev_per_day2
        );
        assert_eq!(gp.ephemeris_type, 0);
        assert_eq!(gp.tle_checksum_valid, None);

        opts.metadata.catalog_number = Some(99999);
        opts.metadata.name = Some(String::from("OTHER"));
        let gp = fit_gp(&[obs], &opts).expect("fits").sgp4.gp;
        assert_eq!(gp.satellite_catalog_number, 99999);
        assert_eq!(gp.common_name, "OTHER");
        assert_eq!(
            gp.international_designator,
            initial.international_designator
        );

        let gp = fit_gp(&[obs], &FitOptions::default())
            .expect("fits")
            .sgp4
            .gp;
        assert_eq!(gp.common_name, "");
        assert_eq!(gp.satellite_catalog_number, 0);
        assert_eq!(gp.classification, 'U');
        assert_eq!(gp.international_designator, "");
        assert_eq!(gp.element_set_number, 0);
        assert_eq!(gp.revolution_number_at_epoch, 0);
        assert_eq!(gp.first_derivative_of_mean_motion_rev_per_day2, 0.0);
    }

    /// The rev number follows the ascending-node passages to the fit epoch
    ///
    /// With the ISS TLE as the initial GP set, a state one period after or
    /// before its epoch moves the rev number by one either way; a fit epoch a
    /// minute after the next ascending node counts that passage, and one a
    /// minute before doesn't. A rev number set in `metadata` is used as
    /// given, and one carried from `i64::MAX` saturates.
    ///
    /// # Panics
    /// * If a rev number is off
    #[test]
    fn test_fit_rev_number() {
        let (tle, _) = tle_state(2, 0.0);
        let rev0 = tle.gp.revolution_number_at_epoch;
        let period = MINUTES_PER_DAY / tle.gp.mean_motion_rev_per_day;
        let u0 = rem_euclid(
            tle.gp.argument_of_perigee_deg + tle.gp.mean_anomaly_deg,
            360.0,
        );
        let to_node = (360.0 - u0) / 360.0 * period;
        for (minutes, want) in [
            (period, rev0 + 1),
            (-period, rev0 - 1),
            (to_node + 1.0, rev0 + 1),
            (to_node - 1.0, rev0),
        ] {
            let (_, obs) = tle_state(2, minutes);
            let opts = FitOptions {
                initial_guess: Some(tle.gp.clone()),
                ..FitOptions::default()
            };
            let gp = fit_gp(&[obs], &opts).expect("fits").sgp4.gp;
            assert_eq!(gp.revolution_number_at_epoch, want, "{minutes} min");
        }
        let (_, obs) = tle_state(2, period);
        let mut opts = FitOptions {
            initial_guess: Some(tle.gp.clone()),
            ..FitOptions::default()
        };
        opts.metadata.rev_number = Some(42);
        let gp = fit_gp(&[obs], &opts).expect("fits").sgp4.gp;
        assert_eq!(gp.revolution_number_at_epoch, 42);
        // A carried rev number saturates instead of overflowing
        let mut from = tle.gp.clone();
        from.revolution_number_at_epoch = i64::MAX;
        from.epoch_datetime.month = 1;
        from.epoch_datetime.day = 1;
        let mut to = from.clone();
        to.epoch_datetime.day = 2;
        assert_eq!(advanced_rev_number(&from, &to), i64::MAX);
    }

    /// A stale initial GP set is still the start, and the bad fit shows
    ///
    /// Three days of states from the ISS after a burn of 0.5 rev/day in n,
    /// with the pre-burn TLE as the initial GP set: the fit starts there and
    /// ends `NotConverged` with a large RMS and variance factor. Started from
    /// the data, the same fit converges.
    ///
    /// # Panics
    /// * If the stale fit is reported as converged, or the fit from the data
    ///   isn't
    #[test]
    fn test_fit_stale_guess() {
        let t = truth(2);
        let mut burned = t.gp.clone();
        burned.mean_motion_rev_per_day += 0.5;
        let after = init_sgp4(&burned, None).expect("initializes");
        let obs = observe_every(&after, TRUTH_DAY, 30.0, 145, true);
        let mut opts = epoch_opts(TRUTH_DAY);
        opts.initial_guess = Some(t.gp.clone());
        match fit_gp(&obs, &opts) {
            Err(FitError::NotConverged(result)) => {
                assert!(
                    result.rms_position_km.expect("positions") > 100.0,
                    "{}",
                    result.rms_position_km.expect("positions")
                );
                assert!(result.variance_factor.expect("dof") > 1e3);
            }
            Ok(result) => panic!(
                "converged, RMS {} km",
                result.rms_position_km.expect("positions")
            ),
            Err(err) => panic!("{err:?}"),
        }
        opts.initial_guess = None;
        let result = fit_gp(&obs, &opts).expect("fits from the data");
        assert!(
            result.rms_position_km.expect("positions") < 1e-6,
            "{}",
            result.rms_position_km.expect("positions")
        );
    }

    /// Residuals and RMS values come from the returned propagator
    ///
    /// Noise-free ISS-like states and positions over a day, one of them moved
    /// 1 km radially: propagating the returned `sgp4` to each observation
    /// time and subtracting reproduces every residual exactly; the moved
    /// observation's residual is about +1 km radial; position-only
    /// observations have no velocity residual; the RMS values are those of
    /// the residuals.
    ///
    /// # Panics
    /// * If a residual or RMS value doesn't match
    #[test]
    fn test_fit_residuals() {
        let t = truth(2);
        let mut obs = observe_every(&t, TRUTH_DAY, 10.0, 145, true);
        for (k, o) in obs.iter_mut().enumerate() {
            if k % 3 == 1 {
                *o = observe(&t, TRUTH_DAY + k as f64 * 10.0 / MINUTES_PER_DAY, false);
            }
        }
        let moved = 40;
        let state = sgp4_prop_datetime(&t, &obs[moved].datetime).expect("propagates");
        let radial = unit(&state.position_km);
        glitch_position(&mut obs[moved], radial);
        let opts = FitOptions {
            outlier_cutoff: None,
            ..epoch_opts(TRUTH_DAY)
        };
        let result = fit_gp(&obs, &opts).expect("fits");
        assert_eq!(result.residuals.len(), obs.len());
        let (mut sum_r, mut sum_v, mut count_v) = (0.0, 0.0, 0);
        for (o, res) in obs.iter().zip(&result.residuals) {
            let fitted = sgp4_prop_datetime(&result.sgp4, &o.datetime).expect("propagates");
            match o.measurement {
                FitMeasurement::State {
                    position_km: position,
                    velocity_km_per_s: velocity,
                    ..
                } => {
                    let dr: [f64; 3] =
                        core::array::from_fn(|k| position[k] - fitted.position_km[k]);
                    let dv: [f64; 3] =
                        core::array::from_fn(|k| velocity[k] - fitted.velocity_km_per_s[k]);
                    assert_eq!(res.position_km, Some(dr));
                    assert_eq!(res.velocity_km_per_s, Some(dv));
                    sum_v += dot(&dv, &dv);
                    count_v += 1;
                }
                FitMeasurement::Position {
                    position_km: position,
                    ..
                } => {
                    let dr: [f64; 3] =
                        core::array::from_fn(|k| position[k] - fitted.position_km[k]);
                    assert_eq!(res.position_km, Some(dr));
                    assert_eq!(res.velocity_km_per_s, None);
                    assert_eq!(res.velocity_ric_km_per_s, None);
                }
            }
            let position = res.position_km.expect("position");
            let position_ric = res.position_ric_km.expect("position");
            sum_r += dot(&position, &position);
            assert!(abs(norm(&position_ric) - norm(&position)) < 1e-12);
        }
        let ric = result.residuals[moved].position_ric_km.expect("position");
        assert!(abs(ric[0] - 1.0) < 0.05, "{ric:?}");
        assert!(abs(ric[1]) < 0.05 && abs(ric[2]) < 0.05, "{ric:?}");
        let rms_r = sqrt(sum_r / obs.len() as f64);
        let rms_v = sqrt(sum_v / count_v as f64);
        assert!(abs(result.rms_position_km.expect("positions") - rms_r) <= 1e-14 * rms_r);
        assert!(abs(result.rms_velocity_km_per_s.expect("states") - rms_v) <= 1e-14 * rms_v);
        assert!(result.rejected.is_empty());
    }

    /// A fit that doesn't converge returns its best solution filled in
    ///
    /// Capped at one Jacobian build from a start far off in n, the fit
    /// returns `NotConverged` with every field filled: residuals from its
    /// own propagator, a covariance and a variance factor.
    ///
    /// # Panics
    /// * If the fit converges, or a field isn't filled
    #[test]
    fn test_fit_not_converged() {
        let t = truth(2);
        let obs = observe_every(&t, TRUTH_DAY, 30.0, 49, true);
        let mut start = t.gp.clone();
        start.mean_motion_rev_per_day += 0.05;
        let opts = FitOptions {
            initial_guess: Some(start),
            max_iterations: 1,
            ..epoch_opts(TRUTH_DAY)
        };
        let Err(FitError::NotConverged(result)) = fit_gp(&obs, &opts) else {
            panic!("expected NotConverged");
        };
        // One build per run: the first, and any across an edge near its end
        assert!(result.iterations >= 1);
        assert_eq!(result.residuals.len(), obs.len());
        assert!(result.rejected.is_empty());
        assert!(result.variance_factor.is_some_and(|v| v > 0.0));
        for (k, row) in result.covariance.iter().enumerate() {
            assert!(row[k] > 0.0 && row.iter().all(|v| v.is_finite()));
        }
        for (o, res) in obs.iter().zip(&result.residuals) {
            let fitted = sgp4_prop_datetime(&result.sgp4, &o.datetime).expect("propagates");
            let FitMeasurement::State {
                position_km: position,
                ..
            } = o.measurement
            else {
                panic!("states only");
            };
            let dr: [f64; 3] = core::array::from_fn(|k| position[k] - fitted.position_km[k]);
            assert_eq!(res.position_km, Some(dr));
        }
        assert!(result.rms_position_km.expect("positions") > 1.0);
    }

    /// The edge cases of the observation count
    ///
    /// No observations, 2 positions and 3 positions at one time are too
    /// few. A single state fits with no variance factor and the unscaled P,
    /// whose B* variance is the prior's; 3 positions, a state and a
    /// position, and 2 states at one time fit; 3 positions microseconds apart
    /// with an initial GP set are underdetermined.
    ///
    /// # Panics
    /// * If an edge case has an unexpected outcome
    #[test]
    fn test_fit_edge_cases() {
        let t = truth(2);
        let opts = FitOptions::default();
        let too_few = |obs: &[FitObservation]| {
            matches!(fit_gp(obs, &opts), Err(FitError::TooFewObservations))
        };
        assert!(too_few(&[]));
        assert!(too_few(&observe_every(&t, TRUTH_DAY, 5.0, 2, false)));
        let p = observe(&t, TRUTH_DAY, false);
        assert!(too_few(&[p, p, p]));

        let s = observe(&t, TRUTH_DAY, true);
        let single = fit_gp(&[s], &opts).expect("a single state fits");
        assert_eq!(single.variance_factor, None);
        let width = opts.bstar_prior_width;
        assert!(abs(single.covariance[6][6] - width * width) <= 1e-12 * width * width);

        let three = observe_every(&t, TRUTH_DAY, 5.0, 3, false);
        let fitted = fit_gp(&three, &opts).expect("3 positions fit");
        assert!(fitted.variance_factor.is_some());
        assert!(fit_gp(&[s, three[1]], &opts).is_ok());
        let pair = fit_gp(&[s, s], &opts).expect("2 states at one time fit");
        assert!(pair.variance_factor.is_some());
        assert!(pair.covariance[0][0] > 0.0);

        let microsecond = 1e-6 / 86400.0;
        let close: Vec<FitObservation> = (0..3)
            .map(|k| observe(&t, TRUTH_DAY + k as f64 * microsecond, false))
            .collect();
        let guided = FitOptions {
            initial_guess: Some(t.gp.clone()),
            ..FitOptions::default()
        };
        assert!(matches!(
            fit_gp(&close, &guided),
            Err(FitError::Underdetermined)
        ));
    }

    /// The shortest legitimate arc passes the rank test
    ///
    /// A single 10-minute LEO pass of positions, one a minute, fits without
    /// initial GP set, noise-free and with 100 m measurement noise stated.
    /// Noise-free it recovers the pass to the millimeter.
    ///
    /// # Panics
    /// * If either fit fails
    #[test]
    fn test_fit_short_pass() {
        let t = truth(2);
        let clean = observe_every(&t, TRUTH_DAY, 1.0, 11, false);
        let result = fit_gp(&clean, &FitOptions::default()).expect("noise-free pass");
        assert!(
            result.rms_position_km.expect("positions") < 1e-6,
            "{}",
            result.rms_position_km.expect("positions")
        );
        let mut noisy = clean.clone();
        let mut rng = 7;
        for o in noisy.iter_mut() {
            add_noise(o, 0.1, 0.0, &mut rng);
            if let FitMeasurement::Position { noise, .. } = &mut o.measurement {
                *noise = Some(FitPositionNoise::Sigma(0.1));
            }
        }
        let result = fit_gp(&noisy, &FitOptions::default()).expect("noisy pass");
        assert!(
            result.rms_position_km.expect("positions") < 0.3,
            "{}",
            result.rms_position_km.expect("positions")
        );
    }

    /// Inverse of the unscaled information matrix at a point, (A^T*A)^-1
    ///
    /// From a fresh Jacobian at `x` with the noise model the starting guess
    /// sets, unscaled by the variance factor.
    ///
    /// # Arguments
    /// * `obs` - The observations
    /// * `opts` - The fit options
    /// * `x` - The unknowns
    ///
    /// # Returns
    /// * `p` - P at `x`
    ///
    /// # Panics
    /// * If the setup, residuals or Jacobian fail, or the rank test fails
    fn information_inverse(
        obs: &[FitObservation],
        opts: &FitOptions,
        x: &[f64; UNKNOWNS],
    ) -> [[f64; UNKNOWNS]; UNKNOWNS] {
        let setup = lm_setup(obs, opts);
        let problem = setup_problem(&setup);
        let kept = all_kept(&setup);
        let b = whitened_residuals(&problem, &kept, x).expect("evaluates");
        let steps = difference_steps(x, max_tau(&problem));
        let mut a = jacobian(&problem, &kept, x, &b, &steps).expect("evaluates");
        let lin = linearize(&mut a, &b);
        assert!(full_rank(&lin));
        inverse_information(&lin)
    }

    /// Whether a symmetric matrix is positive semidefinite, to a tolerance
    ///
    /// Scales `m` by the diagonal of `reference` and tries a Cholesky
    /// factorization of the result plus `tol` times the identity.
    ///
    /// # Arguments
    /// * `m` - The symmetric matrix
    /// * `reference` - A matrix with a positive diagonal setting the scale
    /// * `tol` - The tolerance, relative to the scale
    ///
    /// # Returns
    /// * `psd` - True if the shifted, scaled matrix factors
    fn semidefinite(
        m: &[[f64; UNKNOWNS]; UNKNOWNS],
        reference: &[[f64; UNKNOWNS]; UNKNOWNS],
        tol: f64,
    ) -> bool {
        let s: [f64; UNKNOWNS] = core::array::from_fn(|i| 1.0 / sqrt(reference[i][i]));
        let shifted: [[f64; UNKNOWNS]; UNKNOWNS] = core::array::from_fn(|i| {
            core::array::from_fn(|j| m[i][j] * s[i] * s[j] + if i == j { tol } else { 0.0 })
        });
        crate::linalg::cholesky(&shifted).is_some()
    }

    /// The B* prior: a tight width holds B* at the center, a loose one doesn't matter
    ///
    /// On a noise-free 1-day ISS arc, B* follows the bias formula
    /// B* = (B*_data/s_m^2 + B*0/s_B^2)/(1/s_m^2 + 1/s_B^2), s_m the data's
    /// marginal sigma: a width of 1e-6 around a center off the truth gives
    /// that value, and widths 1e-2 and 1e6 give the same B*. A 6-hour and a
    /// 1-day GEO fit, noise-free and noisy, keep B* at the center 0; each
    /// reports the prior width as its sigma, except the noise-free 1-day fit,
    /// whose B* column is roundoff that the floored variance factor can turn
    /// into information.
    ///
    /// # Panics
    /// * If B* or its sigma is off
    #[test]
    fn test_fit_bstar_prior() {
        let t = truth(2);
        let obs = observe_every(&t, TRUTH_DAY - 0.5, 30.0, 49, true);
        let (x_true, _) = truth_unknowns(&t);
        let b_true = t.gp.bstar;
        let center = 1e-4;
        let loose = FitOptions {
            bstar_prior_center: Some(center),
            bstar_prior_width: 1e6,
            ..epoch_opts(TRUTH_DAY)
        };
        let s_m2 = information_inverse(&obs, &loose, &x_true)[6][6];
        let b_loose = fit_gp(&obs, &loose).expect("fits").sgp4.gp.bstar;
        let medium = FitOptions {
            bstar_prior_width: 1e-2,
            ..loose.clone()
        };
        let b_medium = fit_gp(&obs, &medium).expect("fits").sgp4.gp.bstar;
        let bias = s_m2 / 1e-4 * abs(center - b_true);
        assert!(
            abs(b_loose - b_medium) <= 2.0 * bias + 1e-12,
            "{b_loose:e} {b_medium:e}"
        );
        assert!(abs(b_loose - b_true) < 1e-9, "{b_loose:e}");

        let width = 1e-6;
        let tight = FitOptions {
            bstar_prior_width: width,
            ..loose.clone()
        };
        let b_tight = fit_gp(&obs, &tight).expect("fits").sgp4.gp.bstar;
        let w2 = width * width;
        let want = (b_true / s_m2 + center / w2) / (1.0 / s_m2 + 1.0 / w2);
        assert!(
            abs(b_tight - want) <= 0.01 * abs(center - b_true),
            "{b_tight:e} vs {want:e}"
        );

        let geo = truth(1);
        let n_geo = rad_per_min(geo.gp.mean_motion_rev_per_day);
        for days in [0.25, 1.0] {
            for sigma in [0.0, 1.0] {
                let count = (days * 48.0) as usize + 1;
                let mut obs = observe_every(&geo, TRUTH_DAY - days / 2.0, 30.0, count, true);
                let mut rng = 11;
                if sigma > 0.0 {
                    for o in obs.iter_mut() {
                        add_noise(o, sigma, n_geo / SECONDS_PER_MINUTE * sigma, &mut rng);
                    }
                }
                let result = fit_gp(&obs, &epoch_opts(TRUTH_DAY)).expect("fits");
                let sd = sqrt(result.covariance[6][6]);
                assert!(abs(result.sgp4.gp.bstar) < 1e-9, "GEO {days} d");
                if days < 1.0 || sigma > 0.0 {
                    assert!(abs(sd - 1e-2) < 1e-6, "GEO {days} d, sigma {sigma}: {sd:e}");
                }
            }
        }
    }

    /// The two-loop start reaches the source state
    ///
    /// A single state 6 hours before the epoch (ISS), and 12 hours before it
    /// for GEO and a Molniya orbit: the fit goes through the two-loop start
    /// and reproduces the state.
    ///
    /// # Panics
    /// * If a fit fails or misses the state
    #[test]
    fn test_fit_two_loop() {
        for (t, source) in [
            (truth(2), TRUTH_DAY - 0.25),
            (truth(1), TRUTH_DAY - 0.5),
            (molniya(), TRUTH_DAY - 0.5),
        ] {
            let obs = observe(&t, source, true);
            let result = fit_gp(&[obs], &epoch_opts(TRUTH_DAY)).expect("fits");
            assert!(
                result.rms_position_km.expect("positions") < 1e-6,
                "{}",
                result.rms_position_km.expect("positions")
            );
            assert_eq!(result.variance_factor, None);
        }
    }

    /// Mixed sets of states and positions recover the same orbit
    ///
    /// Noise-free ISS data every 10 minutes for a day, as all states, all
    /// positions, alternating, a pseudo-random mix, a block of states at the
    /// start or the end, and a single state among positions: every fit
    /// recovers the truth to 1 mm and agrees with the all-states fit, and
    /// positions have no velocity residual.
    ///
    /// # Panics
    /// * If a fit fails or misses the truth
    #[test]
    fn test_fit_bookkeeping() {
        let t = truth(2);
        let count = 145;
        let states = observe_every(&t, TRUTH_DAY - 0.5, 10.0, count, true);
        let positions = observe_every(&t, TRUTH_DAY - 0.5, 10.0, count, false);
        let mut rng = 5;
        let random: Vec<bool> = (0..count).map(|_| gaussian(&mut rng) > 0.0).collect();
        let patterns: [(&str, &dyn Fn(usize) -> bool); 7] = [
            ("all states", &|_| true),
            ("all positions", &|_| false),
            ("alternating", &|k| k % 2 == 0),
            ("random", &|k| random[k]),
            ("states first", &|k| k < 10),
            ("states last", &|k| k >= count - 10),
            ("one state", &|k| k == count / 2),
        ];
        let opts = FitOptions {
            bstar_prior_center: Some(t.gp.bstar),
            ..epoch_opts(TRUTH_DAY)
        };
        let mut reference: Option<Sgp4> = None;
        for (name, is_state) in patterns {
            let obs: Vec<FitObservation> = (0..count)
                .map(|k| if is_state(k) { states[k] } else { positions[k] })
                .collect();
            let result = fit_gp(&obs, &opts).expect(name);
            assert!(result.rejected.is_empty(), "{name}: {:?}", result.rejected);
            assert!(
                result.rms_position_km.expect("positions") < 1e-6,
                "{name}: {}",
                result.rms_position_km.expect("positions")
            );
            for (k, res) in result.residuals.iter().enumerate() {
                assert_eq!(res.velocity_km_per_s.is_some(), is_state(k), "{name}");
            }
            match &reference {
                None => reference = Some(result.sgp4),
                Some(first) => {
                    for o in &obs {
                        let d = distance(&result.sgp4, first, &o.datetime);
                        assert!(d < 1e-6, "{name}: {d} km from the all-states fit");
                    }
                }
            }
        }
    }

    /// Full states add information
    ///
    /// With the states of a day of ISS data replaced by positions in nested
    /// steps, every variance in P grows as states are removed, and
    /// P_positions - P_mixed is positive semidefinite. With a huge stated
    /// velocity noise, the states give the position-only P and fit.
    ///
    /// # Panics
    /// * If information is lost by adding states, or huge velocity noise
    ///   doesn't reduce states to positions
    #[test]
    fn test_fit_information() {
        let t = truth(2);
        let (x, _) = truth_unknowns(&t);
        let count = 145;
        let states = observe_every(&t, TRUTH_DAY - 0.5, 10.0, count, true);
        let positions = observe_every(&t, TRUTH_DAY - 0.5, 10.0, count, false);
        let opts = epoch_opts(TRUTH_DAY);
        let mix = |m: usize| -> Vec<FitObservation> {
            (0..count)
                .map(|k| if k % 4 < m { states[k] } else { positions[k] })
                .collect()
        };
        let ps: Vec<[[f64; UNKNOWNS]; UNKNOWNS]> = (0..=4)
            .map(|m| information_inverse(&mix(m), &opts, &x))
            .collect();
        for (m, pair) in ps.windows(2).enumerate() {
            for (i, (fewer, more)) in pair[0].iter().zip(&pair[1]).enumerate() {
                assert!(
                    more[i] <= fewer[i] * (1.0 + 1e-9),
                    "{} states in 4, entry {i}",
                    m + 1
                );
            }
        }
        let diff: [[f64; UNKNOWNS]; UNKNOWNS] =
            core::array::from_fn(|i| core::array::from_fn(|j| ps[0][i][j] - ps[2][i][j]));
        assert!(semidefinite(&diff, &ps[0], 1e-9));

        let mut noisy_v = states.clone();
        for o in noisy_v.iter_mut() {
            if let FitMeasurement::State { noise, .. } = &mut o.measurement {
                *noise = Some(FitStateNoise::Sigmas {
                    position_km: 0.0,
                    velocity_km_per_s: 1e6,
                });
            }
        }
        let p_v = information_inverse(&noisy_v, &opts, &x);
        for i in 0..UNKNOWNS {
            assert!(abs(p_v[i][i] / ps[0][i][i] - 1.0) < 1e-6, "entry {i}");
        }
        let a = fit_gp(&noisy_v, &opts).expect("fits");
        let b = fit_gp(&positions, &opts).expect("fits");
        for o in &positions {
            assert!(distance(&a.sgp4, &b.sgp4, &o.datetime) < 1e-6);
        }
    }

    /// Equivalent noise forms give the same fit
    ///
    /// Positions with `Sigma(0.1)` and with the diagonal covariance, and
    /// states with `Sigmas` and with the diagonal covariance, give the same
    /// elements and covariance; a sigma of 0 gives exactly the fit with no
    /// noise. A covariance rotated from RIC sigmas, asymmetric at roundoff,
    /// and a singular covariance are accepted.
    ///
    /// # Panics
    /// * If equivalent forms differ or a valid covariance is refused
    #[test]
    fn test_fit_noise_forms() {
        let t = truth(2);
        let opts = FitOptions {
            bstar_prior_center: Some(t.gp.bstar),
            ..epoch_opts(TRUTH_DAY)
        };
        let with_noise = |obs: &[FitObservation], f: &dyn Fn(&mut FitMeasurement)| {
            let mut out = obs.to_vec();
            for o in out.iter_mut() {
                f(&mut o.measurement);
            }
            fit_gp(&out, &opts).expect("fits")
        };
        let same = |a: &FitResult, b: &FitResult, tol: f64| {
            let (xa, _) = truth_unknowns(&a.sgp4);
            let (xb, _) = truth_unknowns(&b.sgp4);
            for k in 0..UNKNOWNS {
                assert!(abs(xa[k] - xb[k]) <= tol * abs(xb[k]).max(1e-6), "x[{k}]");
                for j in 0..UNKNOWNS {
                    let (ca, cb) = (a.covariance[k][j], b.covariance[k][j]);
                    let scale = sqrt(b.covariance[k][k] * b.covariance[j][j]);
                    assert!(abs(ca - cb) <= 1e-8 * scale, "C[{k}][{j}]");
                }
            }
        };
        let positions = observe_every(&t, TRUTH_DAY - 0.5, 10.0, 145, false);
        let sigma = with_noise(&positions, &|m| {
            if let FitMeasurement::Position { noise, .. } = m {
                *noise = Some(FitPositionNoise::Sigma(0.1));
            }
        });
        let cov = with_noise(&positions, &|m| {
            if let FitMeasurement::Position { noise, .. } = m {
                *noise = Some(FitPositionNoise::Covariance(diagonal([0.01; 3])));
            }
        });
        same(&sigma, &cov, 1e-12);

        let states = observe_every(&t, TRUTH_DAY - 0.5, 30.0, 49, true);
        let sigmas = with_noise(&states, &|m| {
            if let FitMeasurement::State { noise, .. } = m {
                *noise = Some(FitStateNoise::Sigmas {
                    position_km: 0.01,
                    velocity_km_per_s: 1e-5,
                });
            }
        });
        let cov = with_noise(&states, &|m| {
            if let FitMeasurement::State { noise, .. } = m {
                *noise = Some(FitStateNoise::Covariance(diagonal([
                    1e-4, 1e-4, 1e-4, 1e-10, 1e-10, 1e-10,
                ])));
            }
        });
        same(&sigmas, &cov, 1e-12);

        let zero = with_noise(&states, &|m| {
            if let FitMeasurement::State { noise, .. } = m {
                *noise = Some(FitStateNoise::Sigmas {
                    position_km: 0.0,
                    velocity_km_per_s: 0.0,
                });
            }
        });
        let none = fit_gp(&states, &opts).expect("fits");
        assert_eq!(zero.covariance, none.covariance);
        assert_eq!(
            zero.sgp4.gp.mean_motion_rev_per_day,
            none.sgp4.gp.mean_motion_rev_per_day
        );
        assert_eq!(zero.residuals, none.residuals);

        // RIC sigmas rotated into TEME at each position, and a singular one
        let mut rotated = positions.clone();
        for o in rotated.iter_mut() {
            let state = sgp4_prop_datetime(&t, &o.datetime).expect("propagates");
            let r = unit(&state.position_km);
            let c = unit(&cross(&state.position_km, &state.velocity_km_per_s));
            let i = cross(&c, &r);
            let axes = [r, i, c];
            let sig2 = [0.01, 1.0, 0.04];
            let m: [[f64; 3]; 3] = core::array::from_fn(|a| {
                core::array::from_fn(|b| (0..3).map(|k| axes[k][a] * sig2[k] * axes[k][b]).sum())
            });
            if let FitMeasurement::Position { noise, .. } = &mut o.measurement {
                *noise = Some(FitPositionNoise::Covariance(m));
            }
        }
        assert!(fit_gp(&rotated, &opts).is_ok());
        let singular = with_noise(&positions, &|m| {
            if let FitMeasurement::Position { noise, .. } = m {
                *noise = Some(FitPositionNoise::Covariance(diagonal([0.01, 0.01, 0.0])));
            }
        });
        assert!(
            singular.rms_position_km.expect("positions") < 1e-6,
            "{}",
            singular.rms_position_km.expect("positions")
        );
    }

    /// Measurement noise below the model error changes little; far above, it down-weights
    ///
    /// States with 10 m and 1 cm/s of stated noise give the same P as with
    /// none, within 0.01%. With 10 times the model error stated on every
    /// state, the data's information falls about 101 times.
    ///
    /// # Panics
    /// * If P doesn't scale as the noise model says
    #[test]
    fn test_fit_noise_level() {
        let t = truth(2);
        let (x, _) = truth_unknowns(&t);
        let opts = epoch_opts(TRUTH_DAY);
        let states = observe_every(&t, TRUTH_DAY - 0.5, 30.0, 49, true);
        let n0 = lm_setup(&states, &opts).guess.n0;
        let with = |position: f64, velocity: f64| -> Vec<FitObservation> {
            let mut out = states.clone();
            for o in out.iter_mut() {
                if let FitMeasurement::State { noise, .. } = &mut o.measurement {
                    *noise = Some(FitStateNoise::Sigmas {
                        position_km: position,
                        velocity_km_per_s: velocity,
                    });
                }
            }
            out
        };
        let p_none = information_inverse(&states, &opts, &x);
        let p_small = information_inverse(&with(0.01, 1e-5), &opts, &x);
        for i in 0..UNKNOWNS {
            assert!(abs(p_small[i][i] / p_none[i][i] - 1.0) < 1e-4, "entry {i}");
        }
        let big = 10.0 * MODEL_ERROR_SIGMA;
        let p_big = information_inverse(&with(big, n0 / SECONDS_PER_MINUTE * big), &opts, &x);
        for i in 0..6 {
            let ratio = p_big[i][i] / p_none[i][i];
            assert!(abs(ratio / 101.0 - 1.0) < 0.02, "entry {i}: {ratio}");
        }
    }

    /// Observations without some of them
    ///
    /// # Arguments
    /// * `obs` - The observations
    /// * `drop` - Input indices to leave out
    ///
    /// # Returns
    /// * `kept` - The other observations, in order
    fn without(obs: &[FitObservation], drop: &[usize]) -> Vec<FitObservation> {
        obs.iter()
            .enumerate()
            .filter(|(j, _)| !drop.contains(j))
            .map(|(_, o)| *o)
            .collect()
    }

    /// Largest difference between two fits' unknowns, in standard deviations
    ///
    /// # Arguments
    /// * `a` - The fit whose covariance sets the scale
    /// * `b` - The other fit
    ///
    /// # Returns
    /// * `apart` - max_i |x_a,i - x_b,i| / sigma_a,i, with lambda wrapped
    fn sigmas_apart(a: &FitResult, b: &FitResult) -> f64 {
        let (xa, _) = truth_unknowns(&a.sgp4);
        let (xb, _) = truth_unknowns(&b.sgp4);
        (0..UNKNOWNS)
            .map(|i| {
                let d = if i == 5 {
                    wrap_pi(xa[i] - xb[i])
                } else {
                    xa[i] - xb[i]
                };
                abs(d) / sqrt(a.covariance[i][i])
            })
            .fold(0.0, f64::max)
    }

    /// Add an offset to a state's velocity
    ///
    /// # Arguments
    /// * `obs` - The observation, a full state
    /// * `dv` - The offset \[km/s\]
    ///
    /// # Panics
    /// * If the observation is a position
    fn glitch_velocity(obs: &mut FitObservation, dv: [f64; 3]) {
        match &mut obs.measurement {
            FitMeasurement::State {
                velocity_km_per_s: velocity,
                ..
            } => {
                for k in 0..3 {
                    velocity[k] += dv[k];
                }
            }
            FitMeasurement::Position { .. } => panic!("a state"),
        }
    }

    /// Options for the outlier tests on the ISS truth
    ///
    /// # Arguments
    /// * `t` - The truth
    ///
    /// # Returns
    /// * `opts` - The epoch at [`TRUTH_DAY`] and the truth's B* as the prior center
    fn iss_opts(t: &Sgp4) -> FitOptions {
        FitOptions {
            bstar_prior_center: Some(t.gp.bstar),
            ..epoch_opts(TRUTH_DAY)
        }
    }

    /// One or two glitches are rejected, and the fit matches one without them
    ///
    /// Noisy ISS states over 3 days with a 60 km glitch, then two: exactly the
    /// glitches are rejected, by the outlier passes (the pre-screen leaves
    /// them in), and the result is within 0.01 sigma of a fit with them
    /// removed, which rejects nothing.
    ///
    /// # Panics
    /// * If the rejected set or the result is wrong
    #[test]
    fn test_outliers_glitches() {
        let t = truth(2);
        let opts = iss_opts(&t);
        let offsets = [(40, [60.0, 0.0, 0.0]), (90, [0.0, 0.0, -60.0])];
        for count in [1, 2] {
            let mut obs = noisy_states(&t, 7);
            for &(j, dr) in &offsets[..count] {
                glitch_position(&mut obs[j], dr);
            }
            let glitches: Vec<usize> = offsets[..count].iter().map(|o| o.0).collect();
            let setup = lm_setup(&obs, &opts);
            assert!(pre_screen(&setup.checked, &setup.guess, &opts).is_empty());

            let result = fit_gp(&obs, &opts).expect("fits");
            assert_eq!(result.rejected, glitches);
            assert_eq!(result.residuals.len(), obs.len());
            let clean = fit_gp(&without(&obs, &glitches), &opts).expect("fits");
            assert!(clean.rejected.is_empty());
            let apart = sigmas_apart(&clean, &result);
            assert!(apart < 0.01, "{count} glitches: {apart} sigma");
        }
    }

    /// The pre-screen sets aside a unit error, and it stays rejected
    ///
    /// A position in meters read as kilometers among noisy ISS states, 3
    /// days of them, is set aside before the
    /// first fit, stays rejected, and the result matches a fit without it.
    /// When the first fit can't converge, `NotConverged` lists it as
    /// rejected.
    ///
    /// # Panics
    /// * If the glitch isn't set aside or rejected
    #[test]
    fn test_outliers_unit_error() {
        let t = truth(2);
        let mut opts = iss_opts(&t);
        let mut obs = noisy_states(&t, 8);
        if let FitMeasurement::State {
            position_km: position,
            ..
        } = &mut obs[70].measurement
        {
            for p in position.iter_mut() {
                *p *= 1000.0;
            }
        }
        let setup = lm_setup(&obs, &opts);
        assert_eq!(pre_screen(&setup.checked, &setup.guess, &opts), [70]);

        let result = fit_gp(&obs, &opts).expect("fits");
        assert_eq!(result.rejected, [70]);
        let clean = fit_gp(&without(&obs, &[70]), &opts).expect("fits");
        let apart = sigmas_apart(&clean, &result);
        assert!(apart < 0.01, "{apart} sigma");

        opts.max_iterations = 1;
        match fit_gp(&obs, &opts) {
            Err(FitError::NotConverged(result)) => assert_eq!(result.rejected, [70]),
            Ok(_) => panic!("converged in one build"),
            Err(err) => panic!("{err:?}"),
        }
    }

    /// An observation the pre-screen set aside returns when it fits
    ///
    /// An hour of ISS states before the epoch and one state 8 days earlier,
    /// with an initial guess 0.001 rev/day off: against the guess, the early
    /// state is about 340 km off and set aside, while the hour of data is
    /// within 1 km. The first fit reproduces the orbit, the first outlier
    /// pass finds that the early state fits, and the refit over all 8 days
    /// converges and keeps every observation.
    ///
    /// # Panics
    /// * If the state isn't set aside, or doesn't return
    #[test]
    fn test_pre_screen_returns() {
        let t = truth(2);
        let mut obs = alloc::vec![observe(&t, TRUTH_DAY - 8.0, true)];
        obs.extend(observe_every(&t, TRUTH_DAY - 1.0 / 24.0, 5.0, 13, true));
        let mut stale = t.gp.clone();
        stale.mean_motion_rev_per_day += 0.001;
        let opts = FitOptions {
            initial_guess: Some(stale),
            ..epoch_opts(TRUTH_DAY)
        };
        let setup = lm_setup(&obs, &opts);
        assert_eq!(pre_screen(&setup.checked, &setup.guess, &opts), [0]);
        let result = fit_gp(&obs, &opts).expect("fits");
        assert!(result.rejected.is_empty(), "{:?}", result.rejected);
        assert!(
            result.rms_position_km.expect("positions") < 1e-6,
            "{}",
            result.rms_position_km.expect("positions")
        );
    }

    /// The pre-screen respects the rejection limits and the switch
    ///
    /// Five states scored against the truth: one 10,000 km glitch is set
    /// aside, two aren't (the cap is floor(0.25*5) = 1), and none is with
    /// rejection off. A glitched state among positions at 2 distinct times
    /// isn't set aside, since the rest couldn't be fit.
    ///
    /// # Panics
    /// * If the pre-screen sets aside the wrong observations
    #[test]
    fn test_pre_screen_limits() {
        let t = truth(2);
        let opts = FitOptions {
            initial_guess: Some(t.gp.clone()),
            ..epoch_opts(TRUTH_DAY)
        };
        let screened = |obs: &[FitObservation], opts: &FitOptions| {
            let setup = lm_setup(obs, opts);
            pre_screen(&setup.checked, &setup.guess, opts)
        };
        let gross = [10000.0, 0.0, 0.0];
        let mut obs = observe_every(&t, TRUTH_DAY - 0.1, 30.0, 5, true);
        glitch_position(&mut obs[1], gross);
        assert_eq!(screened(&obs, &opts), [1]);
        let off = FitOptions {
            outlier_cutoff: None,
            ..opts.clone()
        };
        assert!(screened(&obs, &off).is_empty());
        glitch_position(&mut obs[3], gross);
        assert!(screened(&obs, &opts).is_empty());

        // The state is the only way to fit: positions at 2 distinct times
        let mut state = observe(&t, TRUTH_DAY - 0.05, true);
        glitch_position(&mut state, gross);
        let obs = [
            state,
            observe(&t, TRUTH_DAY - 0.04, false),
            observe(&t, TRUTH_DAY - 0.04, false),
            observe(&t, TRUTH_DAY - 0.02, false),
        ];
        assert!(screened(&obs, &opts).is_empty());
    }

    /// Honest large stated noise isn't rejected when the data is clean
    ///
    /// GPS-like states with 50 m noise, far below the model error, and 20%
    /// radar positions with 50 km noise, stated honestly: the median score
    /// is far below 1, and the floor keeps every radar observation.
    ///
    /// # Panics
    /// * If any observation is rejected
    #[test]
    fn test_outliers_floor() {
        let t = truth(2);
        let mut rng = 77;
        let mut obs = observe_every(&t, TRUTH_DAY - 1.0, 10.0, 145, true);
        for o in obs.iter_mut() {
            add_noise(o, 0.05, 5e-5, &mut rng);
            if let FitMeasurement::State { noise, .. } = &mut o.measurement {
                *noise = Some(FitStateNoise::Sigmas {
                    position_km: 0.05,
                    velocity_km_per_s: 5e-5,
                });
            }
        }
        let start = TRUTH_DAY - 1.0 + 5.0 / MINUTES_PER_DAY;
        let mut radar = observe_every(&t, start, 40.0, 36, false);
        for o in radar.iter_mut() {
            add_noise(o, 50.0, 0.0, &mut rng);
            if let FitMeasurement::Position { noise, .. } = &mut o.measurement {
                *noise = Some(FitPositionNoise::Sigma(50.0));
            }
        }
        obs.extend(radar);
        let result = fit_gp(&obs, &iss_opts(&t)).expect("fits");
        assert!(result.rejected.is_empty(), "{:?}", result.rejected);
        assert!(result.variance_factor.expect("dof") < 0.2);
    }

    /// The rejected set doesn't depend on the noise level
    ///
    /// ISS states over 3 days with noise 0.01, 1 and 100 times the model
    /// error, and glitches on the same two states, sized 60 km or 60 times
    /// the noise: the same two are rejected each time.
    ///
    /// # Panics
    /// * If the rejected set changes
    #[test]
    fn test_outliers_noise_scale() {
        let t = truth(2);
        let n = rad_per_min(t.gp.mean_motion_rev_per_day);
        for scale in [0.01, 1.0, 100.0] {
            let sigma = scale * MODEL_ERROR_SIGMA;
            let mut rng = 31;
            let mut obs = observe_every(&t, TRUTH_DAY - 1.5, 30.0, 145, true);
            for o in obs.iter_mut() {
                add_noise(o, sigma, n / SECONDS_PER_MINUTE * sigma, &mut rng);
            }
            let size = 60.0 * scale.max(1.0);
            glitch_position(&mut obs[40], [size, 0.0, 0.0]);
            glitch_position(&mut obs[90], [0.0, 0.0, -size]);
            let result = match fit_gp(&obs, &iss_opts(&t)) {
                Ok(result) => result,
                Err(err) => panic!("noise {scale}: {err:?}"),
            };
            assert_eq!(result.rejected, [40, 90], "noise {scale}");
        }
    }

    /// A state with a good position and a bad velocity is rejected
    ///
    /// Noise-free ISS states over a day, one with 100 m/s added to its
    /// velocity_km_per_s: it is rejected, and its position fits to well under 1 mm.
    /// From a fit without it, the first pass keeps it out with no refit: only
    /// the velocity floor flags it there.
    ///
    /// # Panics
    /// * If the state isn't rejected
    #[test]
    fn test_outliers_velocity_glitch() {
        let t = truth(2);
        let mut obs = observe_every(&t, TRUTH_DAY - 0.5, 10.0, 145, true);
        glitch_velocity(&mut obs[50], [0.1, 0.0, 0.0]);
        let result = fit_gp(&obs, &iss_opts(&t)).expect("fits");
        assert_eq!(result.rejected, [50]);
        let residual = &result.residuals[50];
        let position = residual.position_km.expect("position");
        assert!(norm(&position) < 1e-6, "{position:?}");
        let dv = norm(&residual.velocity_km_per_s.expect("a state"));
        assert!(abs(dv - 0.1) < 1e-6, "{dv}");

        let setup = lm_setup(&obs, &iss_opts(&t));
        let problem = setup_problem(&setup);
        let x0 = unknowns(&setup.guess.elements, setup.guess.bstar);
        let rejected = alloc::vec![50];
        let first = fit_sides(
            &problem,
            &kept_indices(obs.len(), &rejected),
            &x0,
            &setup.opts,
        );
        let outcome = reject_outliers(&problem, first.clone(), rejected, 10.0, 1, &setup.opts);
        assert_eq!(outcome.rejected, [50]);
        assert_eq!(outcome.fit, first);
        assert_eq!(outcome.iterations, first.iterations);
    }

    /// The same outlier in a position and in a state is rejected in both
    ///
    /// Noisy ISS states over 3 days, every other one turned into a position;
    /// one position and one state get 30 sigma in every measured component,
    /// so both score about 30, and both are rejected.
    ///
    /// # Panics
    /// * If either isn't rejected
    #[test]
    fn test_outliers_normalization() {
        let t = truth(2);
        let n = rad_per_min(t.gp.mean_motion_rev_per_day);
        let sigma_v = n / SECONDS_PER_MINUTE * MODEL_ERROR_SIGMA;
        let mut obs = noisy_states(&t, 9);
        for o in obs.iter_mut().skip(1).step_by(2) {
            if let FitMeasurement::State {
                position_km: position,
                ..
            } = o.measurement
            {
                *o = new_fit_observation(
                    o.datetime,
                    FitMeasurement::Position {
                        frame: CoordinateFrame::TEME,
                        position_km: position,
                        noise: None,
                    },
                );
            }
        }
        glitch_position(&mut obs[61], [30.0, 30.0, 30.0]);
        glitch_position(&mut obs[100], [30.0, -30.0, 30.0]);
        glitch_velocity(
            &mut obs[100],
            [30.0 * sigma_v, 30.0 * sigma_v, -30.0 * sigma_v],
        );
        let result = fit_gp(&obs, &iss_opts(&t)).expect("fits");
        assert_eq!(result.rejected, [61, 100]);
    }

    /// A wrongly rejected observation returns once the fit improves
    ///
    /// From a fit that left out a good state as well as a 60 km glitch, as an
    /// early pass on a poor fit might, the next pass finds that the good
    /// state fits and keeps it, and the glitch stays rejected.
    ///
    /// # Panics
    /// * If the good state stays rejected
    #[test]
    fn test_outliers_wrongly_flagged() {
        let t = truth(2);
        let opts = iss_opts(&t);
        let mut obs = noisy_states(&t, 10);
        glitch_position(&mut obs[90], [0.0, 60.0, 0.0]);
        let setup = lm_setup(&obs, &opts);
        let problem = setup_problem(&setup);
        let x0 = unknowns(&setup.guess.elements, setup.guess.bstar);
        let early = alloc::vec![41, 90];
        let first = fit_sides(&problem, &kept_indices(obs.len(), &early), &x0, &opts);
        assert_eq!(first.run.status, LmStatus::Converged);
        let outcome = reject_outliers(&problem, first, early, 10.0, MAX_OUTLIER_PASSES, &opts);
        assert_eq!(outcome.rejected, [90]);
        assert_eq!(outcome.fit.run.status, LmStatus::Converged);
    }

    /// The first fit of an outlier test: a 60 km glitch kept in
    ///
    /// # Arguments
    /// * `t` - The ISS truth
    /// * `setup` - Its setup, from [`noisy_states`] with the glitch on state 90
    ///
    /// # Returns
    /// * `first` - The fit on every observation
    fn glitched_first_fit(setup: &LmSetup) -> SideFit {
        let problem = setup_problem(setup);
        let x0 = unknowns(&setup.guess.elements, setup.guess.bstar);
        fit_sides(&problem, &all_kept(setup), &x0, &setup.opts)
    }

    /// Setup for the pass-limit and refit tests
    ///
    /// # Arguments
    /// * `t` - The ISS truth
    ///
    /// # Returns
    /// * `setup` - Noisy states with a 60 km glitch on state 90
    fn glitched_setup(t: &Sgp4) -> LmSetup {
        let mut obs = noisy_states(t, 12);
        glitch_position(&mut obs[90], [0.0, 60.0, 0.0]);
        lm_setup(&obs, &iss_opts(t))
    }

    /// The pass limit keeps the fit with the lowest median score
    ///
    /// With one pass allowed, from a fit that kept a 60 km glitch, the pass
    /// flags it and refits; the limit is then reached, and the refit, whose
    /// median score is lower, is kept with its rejected set. With none
    /// allowed, the first fit is kept.
    ///
    /// # Panics
    /// * If the wrong fit is kept
    #[test]
    fn test_outliers_pass_limit() {
        let t = truth(2);
        let setup = glitched_setup(&t);
        let problem = setup_problem(&setup);
        let first = glitched_first_fit(&setup);
        let opts = &setup.opts;
        let none = reject_outliers(&problem, first.clone(), Vec::new(), 10.0, 0, opts);
        assert_eq!(none.fit, first);
        assert!(none.rejected.is_empty());
        let one = reject_outliers(&problem, first.clone(), Vec::new(), 10.0, 1, opts);
        assert_eq!(one.rejected, [90]);
        assert_ne!(one.fit.run.x, first.run.x);
        assert_eq!(one.iterations, first.iterations + one.fit.iterations);
    }

    /// A refit that doesn't converge is discarded
    ///
    /// From a fit that kept a 60 km glitch, a refit limited to one build
    /// can't converge, so the first fit and its empty rejected set are kept,
    /// with the refit's builds counted.
    ///
    /// # Panics
    /// * If the refit is kept
    #[test]
    fn test_outliers_refit_fails() {
        let t = truth(2);
        let setup = glitched_setup(&t);
        let problem = setup_problem(&setup);
        let first = glitched_first_fit(&setup);
        let mut opts = setup.opts.clone();
        opts.max_iterations = 1;
        let outcome = reject_outliers(
            &problem,
            first.clone(),
            Vec::new(),
            10.0,
            MAX_OUTLIER_PASSES,
            &opts,
        );
        assert_eq!(outcome.fit, first);
        assert!(outcome.rejected.is_empty());
        assert!(outcome.iterations > first.iterations);
    }

    /// Nothing is rejected from 3 observations
    ///
    /// floor(0.25*3) = 0, so a 100 km glitch on one of 3 states stays in.
    ///
    /// # Panics
    /// * If anything is rejected
    #[test]
    fn test_outliers_three_observations() {
        let t = truth(2);
        let mut obs = observe_every(&t, TRUTH_DAY - 0.1, 30.0, 3, true);
        glitch_position(&mut obs[1], [100.0, 0.0, 0.0]);
        let result = match fit_gp(&obs, &epoch_opts(TRUTH_DAY)) {
            Ok(result) => result,
            Err(FitError::NotConverged(result)) => *result,
            Err(err) => panic!("{err:?}"),
        };
        assert!(result.rejected.is_empty());
    }

    /// A glitched nearest state loses the start and is rejected
    ///
    /// Noise-free ISS states over half a day up to the epoch: with a glitch
    /// on the last state, or on the last two, another candidate starts the
    /// fit, the glitches are rejected, and the fit matches one with them
    /// removed to 1 mm.
    ///
    /// # Panics
    /// * If a glitch wins the start, isn't rejected, or moves the fit
    #[test]
    fn test_glitched_start_fit() {
        let t = truth(2);
        let clean = observe_every(&t, TRUTH_DAY - 0.5, 10.0, 73, true);
        let last = clean.len() - 1;
        let opts = iss_opts(&t);
        let glitches = [(last, [100.0, 0.0, 0.0]), (last - 1, [0.0, -50.0, 20.0])];
        for count in [1, 2] {
            let mut obs = clean.clone();
            for &(j, dr) in &glitches[..count] {
                glitch_position(&mut obs[j], dr);
            }
            let mut dropped: Vec<usize> = glitches[..count].iter().map(|g| g.0).collect();
            dropped.sort_unstable();
            let g = guess(&obs, &opts).expect("guess");
            assert!(!dropped.contains(&g.source.expect("data")));
            let result = fit_gp(&obs, &opts).expect("fits");
            assert_eq!(result.rejected, dropped);
            let removed = fit_gp(&without(&obs, &dropped), &opts).expect("fits");
            for o in &clean {
                let d = distance(&result.sgp4, &removed.sgp4, &o.datetime);
                assert!(d < 1e-6, "{count} glitches: {d} km");
            }
        }
    }

    /// The rejection limits keep the previous rejected set in the passes
    ///
    /// Two 60 km glitches among noisy ISS states, with at most 1 observation
    /// rejected: from a fit that already rejects one glitch, a pass that
    /// flags both breaks the cap, so the fit and its rejected set are kept
    /// with no refit. Through `fit_gp`, the first pass breaks the cap and
    /// nothing is rejected.
    ///
    /// # Panics
    /// * If the passes reject past the cap
    #[test]
    fn test_outliers_cap_keeps_previous() {
        let t = truth(2);
        let opts = FitOptions {
            max_rejected_fraction: 0.01,
            ..iss_opts(&t)
        };
        let mut obs = noisy_states(&t, 13);
        glitch_position(&mut obs[40], [60.0, 0.0, 0.0]);
        glitch_position(&mut obs[90], [0.0, 0.0, -60.0]);
        let setup = lm_setup(&obs, &opts);
        let problem = setup_problem(&setup);
        let x0 = unknowns(&setup.guess.elements, setup.guess.bstar);
        let rejected = alloc::vec![90];
        let first = fit_sides(&problem, &kept_indices(obs.len(), &rejected), &x0, &opts);
        let outcome = reject_outliers(&problem, first.clone(), rejected, 10.0, 10, &opts);
        assert_eq!(outcome.rejected, [90]);
        assert_eq!(outcome.fit, first);
        assert_eq!(outcome.iterations, first.iterations);

        let result = fit_gp(&obs, &opts).expect("fits");
        assert!(result.rejected.is_empty(), "{:?}", result.rejected);
    }

    /// The rejection limits: the cap and a set that can still be fit
    ///
    /// A state and positions at 3 distinct times: rejecting the state leaves
    /// a set that can be fit, but not once a position time is rejected too,
    /// or when two positions share a time; the cap is floor(fraction * N).
    ///
    /// # Panics
    /// * If a limit is misjudged
    #[test]
    fn test_rejection_allowed() {
        let t = truth(2);
        let obs = [
            observe(&t, TRUTH_DAY - 0.05, true),
            observe(&t, TRUTH_DAY - 0.04, false),
            observe(&t, TRUTH_DAY - 0.03, false),
            observe(&t, TRUTH_DAY - 0.02, false),
        ];
        let (checked, _, _) = prepare(&obs, &epoch_opts(TRUTH_DAY));
        assert!(rejection_allowed(&checked, &[0], 0.25));
        assert!(!rejection_allowed(&checked, &[0, 1], 0.49));
        assert!(!rejection_allowed(&checked, &[0], 0.2));
        assert!(rejection_allowed(&checked, &[], 0.2));

        let same_time = [obs[0], obs[1], obs[1], obs[3]];
        let (checked, _, _) = prepare(&same_time, &epoch_opts(TRUTH_DAY));
        assert!(!rejection_allowed(&checked, &[0], 0.25));
        assert!(rejection_allowed(&checked, &[1], 0.25));
    }

    /// With rejection off, nothing is set aside or rejected
    ///
    /// A 60 km glitch among noisy ISS states stays in, and the fit's RMS is
    /// above that of the fit that rejects it.
    ///
    /// # Panics
    /// * If anything is rejected
    #[test]
    fn test_outliers_off() {
        let t = truth(2);
        let mut obs = noisy_states(&t, 14);
        glitch_position(&mut obs[90], [0.0, 60.0, 0.0]);
        let on = fit_gp(&obs, &iss_opts(&t)).expect("fits");
        assert_eq!(on.rejected, [90]);
        let off = FitOptions {
            outlier_cutoff: None,
            ..iss_opts(&t)
        };
        let result = fit_gp(&obs, &off).expect("fits");
        assert!(result.rejected.is_empty());
        assert!(
            result.rms_position_km.expect("positions") > on.rms_position_km.expect("positions")
        );
    }

    /// The pre-screen is never stricter than the cutoff
    ///
    /// Five states scored against the truth, one 370 km off, which scores
    /// about 150: set aside at the default cutoff, where the pre-screen uses
    /// 100, and kept with a cutoff of 200.
    ///
    /// # Panics
    /// * If the pre-screen uses the wrong factor
    #[test]
    fn test_pre_screen_high_cutoff() {
        let t = truth(2);
        let mut obs = observe_every(&t, TRUTH_DAY - 0.1, 30.0, 5, true);
        glitch_position(&mut obs[1], [370.0, 0.0, 0.0]);
        let opts = FitOptions {
            initial_guess: Some(t.gp.clone()),
            ..epoch_opts(TRUTH_DAY)
        };
        let setup = lm_setup(&obs, &opts);
        assert_eq!(pre_screen(&setup.checked, &setup.guess, &opts), [1]);
        let high = FitOptions {
            outlier_cutoff: Some(200.0),
            ..opts
        };
        assert!(pre_screen(&setup.checked, &setup.guess, &high).is_empty());
    }

    /// An observation SGP4 can't reach is set aside, but fails the finish
    ///
    /// ISS states over a day and one dated 101 years later: SGP4 can't
    /// propagate to it, so it scores infinity and the pre-screen sets it
    /// aside; the fit converges without it, but every observation needs a
    /// residual, so `fit_gp` returns the SGP4 error.
    ///
    /// # Panics
    /// * If the error is wrong
    #[test]
    fn test_outliers_unreachable_time() {
        let t = truth(2);
        let mut obs = observe_every(&t, TRUTH_DAY - 0.5, 30.0, 49, true);
        let mut far = obs[10];
        far.datetime.year += 101;
        obs.push(far);
        let opts = iss_opts(&t);
        let setup = lm_setup(&obs, &opts);
        assert_eq!(pre_screen(&setup.checked, &setup.guess, &opts), [49]);
        match fit_gp(&obs, &opts) {
            Err(FitError::Sgp4(Sgp4Error::InvalidDeltaT)) => {}
            Ok(_) => panic!("fitted"),
            Err(err) => panic!("{err:?}"),
        }
    }

    /// The real-data fixtures: file, name and position RMS bounds
    ///
    /// Each file in `test/fit_real` holds 3 days of a real orbit every 10
    /// minutes, converted to TEME (see `test/TEST.md`). The bounds are the
    /// largest full-state RMS expected over 1 and 3 days \[km\], about 1.5
    /// times the measured values.
    const REAL_FIXTURES: [(&str, f64, f64); 4] = [
        ("s1a", 0.9, 0.95),
        ("gps_g05", 0.2, 0.45),
        ("qzss_j02", 1.3, 1.9),
        ("qzss_j03", 1.4, 1.9),
    ];

    /// Read a real-data fixture
    ///
    /// # Arguments
    /// * `name` - The file name in `test/fit_real`, without `.csv`
    ///
    /// # Returns
    /// * `rows` - The UTC time and TEME state (km, km/s) of each line
    ///
    /// # Panics
    /// * If the file can't be read or a line doesn't parse
    fn real_fixture(name: &str) -> Vec<(DateTime, [f64; 6])> {
        let path = std::format!("test/fit_real/{name}.csv");
        let text = std::fs::read_to_string(&path).expect("fixture file");
        text.lines()
            .filter(|line| !line.is_empty() && !line.starts_with('#'))
            .map(|line| {
                let fields: Vec<&str> = line.split(',').collect();
                assert_eq!(fields.len(), 7, "{name}: {line}");
                let t = fields[0].trim_end_matches('Z');
                let datetime = DateTime {
                    year: t[0..4].parse().expect("year"),
                    month: t[5..7].parse().expect("month"),
                    day: t[8..10].parse().expect("day"),
                    hour: t[11..13].parse().expect("hour"),
                    minute: t[14..16].parse().expect("minute"),
                    second: t[17..].parse().expect("second"),
                    timezone: Timezone::UTC,
                };
                let state = core::array::from_fn(|k| fields[k + 1].parse().expect("number"));
                (datetime, state)
            })
            .collect()
    }

    /// Observations from fixture rows, a day at a time
    ///
    /// # Arguments
    /// * `rows` - The fixture rows, every 10 minutes
    /// * `start_day` - The first day to use, from the start of the fixture
    /// * `days` - The number of days
    /// * `with_velocity` - True for full states, false for positions
    ///
    /// # Returns
    /// * `obs` - The observations, ends included
    fn real_obs(
        rows: &[(DateTime, [f64; 6])],
        start_day: usize,
        days: usize,
        with_velocity: bool,
    ) -> Vec<FitObservation> {
        rows[144 * start_day..=144 * (start_day + days)]
            .iter()
            .map(|(datetime, s)| {
                let position = [s[0], s[1], s[2]];
                let measurement = if with_velocity {
                    FitMeasurement::State {
                        frame: CoordinateFrame::TEME,
                        position_km: position,
                        velocity_km_per_s: [s[3], s[4], s[5]],
                        noise: None,
                    }
                } else {
                    FitMeasurement::Position {
                        frame: CoordinateFrame::TEME,
                        position_km: position,
                        noise: None,
                    }
                };
                new_fit_observation(*datetime, measurement)
            })
            .collect()
    }

    /// Real orbits fit with default options and reject nothing
    ///
    /// Sentinel-1A, GPS G05 and QZSS J02 and J03, full states over 1 and 3
    /// days: each fit converges within 10 builds, rejects no observation,
    /// stays under its RMS bound, and reports a variance factor below 1,
    /// since SGP4's error on these orbits is under the 1 km model error. Each
    /// takes its intended SGP4 path: Sentinel-1A near-Earth and retrograde,
    /// with drag (B* above 0); GPS deep space without resonance; QZSS the
    /// whole-day resonance.
    ///
    /// # Panics
    /// * If a fit fails, rejects, or misses its bound
    #[test]
    fn test_real_full_states() {
        for (name, bound_1, bound_3) in REAL_FIXTURES {
            let rows = real_fixture(name);
            assert_eq!(rows.len(), 433, "{name}");
            for (days, bound) in [(1, bound_1), (3, bound_3)] {
                let obs = real_obs(&rows, 0, days, true);
                let result = match fit_gp(&obs, &FitOptions::default()) {
                    Ok(result) => result,
                    Err(err) => panic!("{name} {days} d: {err:?}"),
                };
                assert!(
                    result.rejected.is_empty(),
                    "{name} {days} d: {:?}",
                    result.rejected
                );
                assert!(
                    result.iterations <= 10,
                    "{name} {days} d: {}",
                    result.iterations
                );
                assert!(
                    result.rms_position_km.expect("positions") < bound,
                    "{name} {days} d: {}",
                    result.rms_position_km.expect("positions")
                );
                let factor = result.variance_factor.expect("dof");
                assert!(factor < 1.0, "{name} {days} d: {factor}");
                let sgp4 = &result.sgp4;
                let resonant = (
                    sgp4.branches.whole_day_resonance,
                    sgp4.branches.half_day_resonance,
                );
                match name {
                    "s1a" => {
                        assert!(!sgp4.deep_space, "{name}");
                        assert_eq!(result.retrograde_factor, -1.0, "{name}");
                        assert!(sgp4.gp.bstar > 0.0, "{name} {days} d: {}", sgp4.gp.bstar);
                    }
                    "gps_g05" => {
                        assert!(sgp4.deep_space, "{name}");
                        assert_eq!(resonant, (false, false), "{name}");
                        assert_eq!(result.retrograde_factor, 1.0, "{name}");
                    }
                    _ => {
                        assert!(sgp4.deep_space, "{name}");
                        assert_eq!(resonant, (true, false), "{name}");
                        assert_eq!(result.retrograde_factor, 1.0, "{name}");
                    }
                }
            }
        }
    }

    /// Real orbits predict the next day within bounds
    ///
    /// Each fixture fit over its first 2 days, full states, then propagated
    /// over the third: the RMS position error against the real orbit stays
    /// under a bound about twice the measured value (Sentinel-1A 0.64 km,
    /// GPS 0.52 km, QZSS 1.46-1.51 km), so a regression in
    /// prediction (B*, the resonance terms) shows even when the fit itself
    /// looks fine.
    ///
    /// # Panics
    /// * If a prediction misses its bound
    #[test]
    fn test_real_prediction() {
        for (name, bound) in [
            ("s1a", 1.3),
            ("gps_g05", 1.0),
            ("qzss_j02", 3.0),
            ("qzss_j03", 3.0),
        ] {
            let rows = real_fixture(name);
            let result =
                fit_gp(&real_obs(&rows, 0, 2, true), &FitOptions::default()).expect("fits");
            let third = &rows[288..];
            let sum: f64 = third
                .iter()
                .map(|(datetime, s)| {
                    let p = sgp4_prop_datetime(&result.sgp4, datetime)
                        .expect("propagates")
                        .position_km;
                    (0..3).map(|k| (p[k] - s[k]) * (p[k] - s[k])).sum::<f64>()
                })
                .sum();
            let rms = sqrt(sum / third.len() as f64);
            assert!(rms < bound, "{name}: {rms} km");
        }
    }

    /// The variance factor is stable across neighbouring arcs
    ///
    /// Of three consecutive 1-day arcs of each fixture, neighbours give
    /// variance factors within a factor of 2. Sentinel-1A varies by about 4%;
    /// GPS and QZSS drift over the days (GPS doubles in 3), with the Moon and
    /// Sun geometry that SGP4's lunisolar terms only approximate.
    ///
    /// # Panics
    /// * If the variance factors spread too far
    #[test]
    fn test_real_variance_stable() {
        for (name, _, _) in REAL_FIXTURES {
            let rows = real_fixture(name);
            let factors: Vec<f64> = (0..3)
                .map(|day| {
                    let obs = real_obs(&rows, day, 1, true);
                    let result = fit_gp(&obs, &FitOptions::default()).expect("fits");
                    assert!(result.rejected.is_empty(), "{name} day {day}");
                    result.variance_factor.expect("dof")
                })
                .collect();
            for pair in factors.windows(2) {
                let ratio = pair[0].max(pair[1]) / pair[0].min(pair[1]);
                assert!(ratio < 2.0, "{name}: {factors:?}");
            }
        }
    }

    /// Positions alone give the full-state orbit on real data
    ///
    /// Each fixture over 1 and 3 days with its velocities dropped: the fit
    /// starts from Gibbs/Herrick-Gibbs triples, converges with default
    /// options, rejects nothing, and its positions along the arc stay within
    /// the full-state fit's `rms_position_km` of that fit's.
    ///
    /// # Panics
    /// * If a position-only fit fails or strays from the full-state fit
    #[test]
    fn test_real_positions_only() {
        for (name, _, _) in REAL_FIXTURES {
            let rows = real_fixture(name);
            for days in [1, 3] {
                let full = fit_gp(&real_obs(&rows, 0, days, true), &FitOptions::default())
                    .expect("full states fit");
                let obs = real_obs(&rows, 0, days, false);
                let result = match fit_gp(&obs, &FitOptions::default()) {
                    Ok(result) => result,
                    Err(err) => panic!("{name} {days} d: {err:?}"),
                };
                assert!(result.rejected.is_empty(), "{name} {days} d");
                assert!(result.rms_velocity_km_per_s.is_none(), "{name} {days} d");
                assert!(
                    result.iterations <= 10,
                    "{name} {days} d: {}",
                    result.iterations
                );
                let apart = obs
                    .iter()
                    .map(|o| distance(&result.sgp4, &full.sgp4, &o.datetime))
                    .fold(0.0, f64::max);
                assert!(
                    apart < full.rms_position_km.expect("positions"),
                    "{name} {days} d: {apart} vs {}",
                    full.rms_position_km.expect("positions")
                );
            }
        }
    }

    /// Stated measurement noise well below the model error changes little
    ///
    /// Each fixture's positions over 3 days with 100 m Gaussian noise added
    /// and stated: the elements stay within 1.5 sigma of the clean
    /// position-only fit, by the noisy fit's covariance, and the variance
    /// factor grows by less than half. The 1.5 sigma holds for this seed; it
    /// is a regression check, not a bound, since a 2 sigma draw in one of 7
    /// unknowns is ordinary.
    ///
    /// # Panics
    /// * If the noisy fit moves too far
    #[test]
    fn test_real_position_noise() {
        for (name, _, _) in REAL_FIXTURES {
            let rows = real_fixture(name);
            let clean_obs = real_obs(&rows, 0, 3, false);
            let clean = fit_gp(&clean_obs, &FitOptions::default()).expect("fits");
            let mut obs = clean_obs;
            let mut rng = 21;
            for o in obs.iter_mut() {
                add_noise(o, 0.1, 0.0, &mut rng);
                if let FitMeasurement::Position { noise, .. } = &mut o.measurement {
                    *noise = Some(FitPositionNoise::Sigma(0.1));
                }
            }
            let noisy = fit_gp(&obs, &FitOptions::default()).expect("fits");
            assert!(noisy.rejected.is_empty(), "{name}");
            let apart = sigmas_apart(&noisy, &clean);
            assert!(apart < 1.5, "{name}: {apart} sigma");
            let growth = noisy.variance_factor.expect("dof") / clean.variance_factor.expect("dof");
            assert!(growth < 1.5, "{name}: variance factor x{growth}");
        }
    }

    /// Monte Carlo statistics of a fit with K noisy data sets
    ///
    /// # Arguments
    /// * `make` - Builds the observations for a seed
    /// * `opts` - The fit options
    /// * `truth` - The truth propagator
    /// * `k` - The number of fits
    ///
    /// # Returns
    /// * `(mean_nees, variance_factors, z)` - The mean NEES with the returned
    ///   covariance, each fit's variance factor, and the mean error of each
    ///   unknown over its standard error
    ///
    /// # Panics
    /// * If a fit fails, takes more than 15 builds, rejects an observation, or
    ///   its covariance isn't positive definite
    fn monte_carlo(
        make: &dyn Fn(u64) -> Vec<FitObservation>,
        opts: &FitOptions,
        truth: &Sgp4,
        k: usize,
    ) -> (f64, Vec<f64>, [f64; UNKNOWNS]) {
        let (x_true, _) = truth_unknowns(truth);
        let mut nees = 0.0;
        let mut factors = Vec::new();
        let mut sum = [0.0; UNKNOWNS];
        let mut sum_sq = [0.0; UNKNOWNS];
        for seed in 0..k {
            let result = fit_gp(&make(seed as u64), opts).expect("fits");
            assert!(
                result.iterations <= 15,
                "seed {seed}: {} builds",
                result.iterations
            );
            assert!(
                result.rejected.is_empty(),
                "seed {seed}: {:?}",
                result.rejected
            );
            let (x, _) = truth_unknowns(&result.sgp4);
            let mut d: [f64; UNKNOWNS] = core::array::from_fn(|i| x[i] - x_true[i]);
            d[5] = wrap_pi(d[5]);
            let l = crate::linalg::cholesky(&result.covariance).expect("positive definite");
            let y = solve_lower(&l, &d);
            nees += y.iter().map(|v| v * v).sum::<f64>();
            factors.push(result.variance_factor.expect("degrees of freedom"));
            for i in 0..UNKNOWNS {
                sum[i] += d[i];
                sum_sq[i] += d[i] * d[i];
            }
        }
        let kf = k as f64;
        let z = core::array::from_fn(|i| {
            let mean = sum[i] / kf;
            let sd = sqrt(sum_sq[i] / kf - mean * mean);
            mean / (sd / sqrt(kf))
        });
        (nees / kf, factors, z)
    }

    /// Check Monte Carlo statistics against their expected distributions
    ///
    /// The mean NEES is within the 99% bounds of chi^2(K*p)/K, each mean
    /// error within 3.5 standard errors of 0, the mean variance factor within
    /// 4 standard errors of 1, and the sample sigma of the variance factors
    /// within 40% of sqrt(2/dof).
    ///
    /// # Arguments
    /// * `name` - The case, for messages
    /// * `stats` - The result of [`monte_carlo`]
    /// * `dof` - Degrees of freedom of each fit, rows - p
    ///
    /// # Panics
    /// * If a statistic is out of bounds
    fn check_monte_carlo(name: &str, stats: &(f64, Vec<f64>, [f64; UNKNOWNS]), dof: f64) {
        let (nees, factors, z) = stats;
        let kf = factors.len() as f64;
        let p = UNKNOWNS as f64;
        let nees_sd = sqrt(2.0 * p / kf);
        assert!(abs(nees - p) < 2.6 * nees_sd, "{name}: NEES {nees}");
        for (i, zi) in z.iter().enumerate() {
            assert!(abs(*zi) < 3.5, "{name}: unknown {i} biased, z = {zi}");
        }
        let mean = factors.iter().sum::<f64>() / kf;
        let sd = sqrt(factors.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / (kf - 1.0));
        let expected = sqrt(2.0 / dof);
        assert!(
            abs(mean - 1.0) < 4.0 * expected / sqrt(kf),
            "{name}: mean {mean}"
        );
        assert!(
            abs(sd / expected - 1.0) < 0.4,
            "{name}: sd {sd} vs {expected}"
        );
    }

    /// Noisy ISS states over 3 days, for the Monte Carlo
    ///
    /// # Arguments
    /// * `t` - The truth
    /// * `seed` - The noise seed
    ///
    /// # Returns
    /// * `obs` - 145 states every 30 minutes around the epoch, with noise of
    ///   exactly the model error
    fn noisy_states(t: &Sgp4, seed: u64) -> Vec<FitObservation> {
        let n = rad_per_min(t.gp.mean_motion_rev_per_day);
        let mut rng = 1000 + seed;
        let mut obs = observe_every(t, TRUTH_DAY - 1.5, 30.0, 145, true);
        for o in obs.iter_mut() {
            add_noise(
                o,
                MODEL_ERROR_SIGMA,
                n / SECONDS_PER_MINUTE * MODEL_ERROR_SIGMA,
                &mut rng,
            );
        }
        obs
    }

    /// Monte Carlo: the fit is unbiased and its covariance and variance factor are right
    ///
    /// 50 fits of 3 days of ISS states with noise of exactly the model
    /// error: no unknown is biased, the mean NEES with the returned
    /// covariance is about p, and the variance factor follows
    /// chi^2(dof)/dof.
    ///
    /// # Panics
    /// * If a statistic is out of bounds
    #[test]
    fn test_fit_monte_carlo() {
        let t = truth(2);
        let opts = FitOptions {
            bstar_prior_center: Some(t.gp.bstar),
            ..epoch_opts(TRUTH_DAY)
        };
        let stats = monte_carlo(&|seed| noisy_states(&t, seed), &opts, &t, 50);
        check_monte_carlo("ISS states", &stats, (145 * 6 + 1 - UNKNOWNS) as f64);
    }

    /// Monte Carlo at K = 500, run by hand
    ///
    /// # Panics
    /// * If a statistic is out of bounds
    #[test]
    #[ignore]
    fn test_fit_monte_carlo_large() {
        let t = truth(2);
        let opts = FitOptions {
            bstar_prior_center: Some(t.gp.bstar),
            ..epoch_opts(TRUTH_DAY)
        };
        let stats = monte_carlo(&|seed| noisy_states(&t, seed), &opts, &t, 500);
        check_monte_carlo(
            "ISS states, K = 500",
            &stats,
            (145 * 6 + 1 - UNKNOWNS) as f64,
        );
    }

    /// Two sensors: GPS-like states and radar-like positions beat either alone
    ///
    /// GPS-like states every 10 minutes (10 m, 1 cm/s) and radar-like
    /// positions between them (100 m) over a day, each with the model error
    /// added: the combined P is below each sensor's alone in every variance,
    /// and over 50 noisy fits the mean NEES is about p and the variance
    /// factor about 1.
    ///
    /// # Panics
    /// * If combining loses information or a statistic is out of bounds
    #[test]
    fn test_fit_two_sensors() {
        let t = truth(2);
        let n = rad_per_min(t.gp.mean_motion_rev_per_day);
        let opts = FitOptions {
            bstar_prior_center: Some(t.gp.bstar),
            ..epoch_opts(TRUTH_DAY)
        };
        let count = 145;
        let sensors = |seed: Option<u64>| -> (Vec<FitObservation>, Vec<FitObservation>) {
            let mut gps = observe_every(&t, TRUTH_DAY - 0.5, 10.0, count, true);
            let mut radar = observe_every(
                &t,
                TRUTH_DAY - 0.5 + 5.0 / MINUTES_PER_DAY,
                10.0,
                count - 1,
                false,
            );
            let model_v = n / SECONDS_PER_MINUTE * MODEL_ERROR_SIGMA;
            if let Some(seed) = seed {
                let mut rng = 500 + seed;
                for o in gps.iter_mut() {
                    add_noise(o, MODEL_ERROR_SIGMA, model_v, &mut rng);
                    add_noise(o, 0.01, 1e-5, &mut rng);
                }
                for o in radar.iter_mut() {
                    add_noise(o, MODEL_ERROR_SIGMA, 0.0, &mut rng);
                    add_noise(o, 0.1, 0.0, &mut rng);
                }
            }
            for o in gps.iter_mut() {
                if let FitMeasurement::State { noise, .. } = &mut o.measurement {
                    *noise = Some(FitStateNoise::Sigmas {
                        position_km: 0.01,
                        velocity_km_per_s: 1e-5,
                    });
                }
            }
            for o in radar.iter_mut() {
                if let FitMeasurement::Position { noise, .. } = &mut o.measurement {
                    *noise = Some(FitPositionNoise::Sigma(0.1));
                }
            }
            (gps, radar)
        };
        let (x, _) = truth_unknowns(&t);
        let (gps, radar) = sensors(None);
        let both: Vec<FitObservation> = gps.iter().chain(&radar).copied().collect();
        let p_gps = information_inverse(&gps, &opts, &x);
        let p_radar = information_inverse(&radar, &opts, &x);
        let p_both = information_inverse(&both, &opts, &x);
        for i in 0..UNKNOWNS {
            assert!(
                p_both[i][i] < p_gps[i][i] && p_both[i][i] < p_radar[i][i],
                "entry {i}"
            );
        }
        let make = |seed: u64| {
            let (gps, radar) = sensors(Some(seed));
            gps.into_iter().chain(radar).collect()
        };
        let stats = monte_carlo(&make, &opts, &t, 50);
        let dof = (count * 6 + (count - 1) * 3 + 1 - UNKNOWNS) as f64;
        check_monte_carlo("two sensors", &stats, dof);
    }

    /// A truth with another eccentricity
    ///
    /// # Arguments
    /// * `base` - The truth to copy
    /// * `e` - The eccentricity
    ///
    /// # Returns
    /// * `truth` - The propagator
    ///
    /// # Panics
    /// * If the elements don't initialize
    fn with_eccentricity(base: &Sgp4, e: f64) -> Sgp4 {
        let mut gp = base.gp.clone();
        gp.eccentricity = e;
        init_sgp4(&gp, None).expect("valid elements")
    }

    /// Near-circular arcs of the floor certificate tests
    ///
    /// 1 day of ISS-type LEO every 10 minutes and 3 days of GEO every 30
    /// minutes, centered on the epoch.
    ///
    /// # Returns
    /// * `arcs` - Name, truth, arc length \[days\] and spacing \[min\] of each
    fn floor_arcs() -> [(&'static str, Sgp4, f64, f64); 2] {
        [("LEO", truth(2), 1.0, 10.0), ("GEO", truth(1), 3.0, 30.0)]
    }

    /// Observations of a near-circular arc
    ///
    /// # Arguments
    /// * `t` - The truth
    /// * `days` - The arc length, centered on [`TRUTH_DAY`] \[days\]
    /// * `step` - The spacing \[min\]
    /// * `with_velocity` - True for full states, false for positions
    /// * `sigma` - Position noise per component \[km\], 0 for none; the
    ///   velocity noise is sigma times the mean motion
    /// * `seed` - The noise seed
    ///
    /// # Returns
    /// * `observations` - The observations, in time order
    fn floor_arc(
        t: &Sgp4,
        days: f64,
        step: f64,
        with_velocity: bool,
        sigma: f64,
        seed: u64,
    ) -> Vec<FitObservation> {
        let count = (days * MINUTES_PER_DAY / step) as usize + 1;
        let mut obs = observe_every(t, TRUTH_DAY - days / 2.0, step, count, with_velocity);
        if sigma > 0.0 {
            let n = rad_per_min(t.gp.mean_motion_rev_per_day);
            let mut rng = 900 + seed;
            for o in obs.iter_mut() {
                add_noise(o, sigma, n / SECONDS_PER_MINUTE * sigma, &mut rng);
            }
        }
        obs
    }

    /// Noise-free near-circular fits converge at SGP4's eccentricity floor
    ///
    /// Truths at e = 0, 1e-7 and 5e-7, inside the floor, from states and
    /// positions. The fit on both sides of the edges stalls on the 1-day LEO
    /// arc of states at e = 0; with the certificate every fit converges, and
    /// stays within 0.2 mm of the truth over the arc on LEO (0.07 mm
    /// measured) and 2 cm on GEO (7 mm measured, from positions).
    ///
    /// # Panics
    /// * If the first fit converges without the certificate, a fit doesn't
    ///   converge, or one is farther from the truth
    #[test]
    fn test_floor_certificate_noise_free() {
        let (_, leo, days, step) = floor_arcs()[0].clone();
        let t = with_eccentricity(&leo, 0.0);
        let obs = floor_arc(&t, days, step, true, 0.0, 0);
        let opts = FitOptions {
            bstar_prior_center: Some(t.gp.bstar),
            ..epoch_opts(TRUTH_DAY)
        };
        let setup = lm_setup(&obs, &opts);
        let (problem, kept, x0) = setup_start(&setup);
        let stalled = edge_sides(&problem, &kept, &x0, &opts);
        assert_ne!(stalled.run.status, LmStatus::Converged);
        assert!(eccentricity(&stalled.run.x) <= FLOOR_DISK);

        for (name, base, days, step) in floor_arcs() {
            let bound = if name == "LEO" { 2e-7 } else { 2e-5 };
            for e in [0.0, 1e-7, 5e-7] {
                for with_velocity in [true, false] {
                    let t = with_eccentricity(&base, e);
                    let obs = floor_arc(&t, days, step, with_velocity, 0.0, 0);
                    let opts = FitOptions {
                        bstar_prior_center: Some(t.gp.bstar),
                        ..epoch_opts(TRUTH_DAY)
                    };
                    let result =
                        fit_gp(&obs, &opts).unwrap_or_else(|err| panic!("{name} e = {e}: {err:?}"));
                    let hours = (days * 24.0) as usize;
                    let worst = (0..=hours)
                        .map(|k| {
                            let at = day(TRUTH_DAY - days / 2.0 + k as f64 / 24.0);
                            distance(&result.sgp4, &t, &at)
                        })
                        .fold(0.0, f64::max);
                    assert!(worst < bound, "{name} e = {e}: {worst} km");
                }
            }
        }
    }

    /// Noisy near-circular fits converge as well as at the true eccentricity
    ///
    /// Truths at e = 0, 1e-7, 5e-7 and 2e-6 with 10 m of noise, from states
    /// and positions. Every fit converges, and where the first fit stalls,
    /// the certified cost is within the tie margin ([`tie_margin`]) of the
    /// five other unknowns refit at the truth's eccentricity vector: the
    /// data can't tell them apart.
    ///
    /// # Panics
    /// * If a fit doesn't converge, no first fit stalls, or a certified fit
    ///   costs more than the tie margin above the truth's
    #[test]
    fn test_floor_certificate_noisy() {
        let mut certified = 0;
        for (name, base, days, step) in floor_arcs() {
            for e in [0.0, 1e-7, 5e-7, 2e-6] {
                for with_velocity in [true, false] {
                    let t = with_eccentricity(&base, e);
                    let obs = floor_arc(&t, days, step, with_velocity, 1e-2, 1);
                    let opts = FitOptions {
                        bstar_prior_center: Some(t.gp.bstar),
                        ..epoch_opts(TRUTH_DAY)
                    };
                    let label = std::format!("{name} e = {e}, states {with_velocity}");
                    assert!(fit_gp(&obs, &opts).is_ok(), "{label}");

                    let setup = lm_setup(&obs, &opts);
                    let (problem, kept, x0) = setup_start(&setup);
                    let fit = edge_sides(&problem, &kept, &x0, &opts);
                    if fit.run.status == LmStatus::Converged || e == 0.0 {
                        // At e = 0 the truth's unknowns lose its argument of
                        // perigee, which the floor still uses
                        continue;
                    }
                    let held = held_to(&problem, fit.branches);
                    let fit = certify_at_floor(&problem, &kept, fit, &opts);
                    assert_eq!(fit.run.status, LmStatus::Converged, "{label}");
                    certified += 1;
                    let (xt, _) = truth_unknowns(&t);
                    let mut at_truth = fit.run.x;
                    at_truth[1] = xt[1];
                    at_truth[2] = xt[2];
                    let truth_run = held_eccentricity_run(&held, &kept, &at_truth, &opts);
                    let rows_b = residual_rows(&held, &kept);
                    let margin = tie_margin(fit.run.cost.max(truth_run.cost), rows_b);
                    assert!(
                        fit.run.cost <= truth_run.cost + margin,
                        "{label}: {} against {}",
                        fit.run.cost,
                        truth_run.cost
                    );
                }
            }
        }
        assert!(certified > 0);
    }

    /// The certificate leaves the disk when the optimum is outside it
    ///
    /// Noise-free LEO states from e = 1e-5, started from the truth with its
    /// eccentricity vector set to 0: a probe outside the disk is lower, and
    /// the fit from it converges at the truth's eccentricity.
    ///
    /// # Panics
    /// * If the certificate fails or ends away from the truth's eccentricity
    #[test]
    fn test_floor_certificate_moves_out() {
        let (_, leo, days, step) = floor_arcs()[0].clone();
        let t = with_eccentricity(&leo, 1e-5);
        let obs = floor_arc(&t, days, step, true, 0.0, 0);
        let opts = FitOptions {
            bstar_prior_center: Some(t.gp.bstar),
            ..epoch_opts(TRUTH_DAY)
        };
        let setup = lm_setup(&obs, &opts);
        let problem = setup_problem(&setup);
        let kept = all_kept(&setup);
        let (mut x0, _) = truth_unknowns(&t);
        x0[1] = 0.0;
        x0[2] = 0.0;
        let (run, builds) = floor_certificate(&problem, &kept, &x0, &opts);
        let run = run.expect("certified");
        assert_eq!(run.status, LmStatus::Converged);
        assert!(builds > 0);
        let e = eccentricity(&run.x);
        assert!(abs(e - 1e-5) < 1e-8, "e = {e}");
    }

    /// The certificate leaves a converged fit and one stalled outside the disk
    ///
    /// # Panics
    /// * If either fit changes
    #[test]
    fn test_floor_certificate_skips() {
        let t = truth(2);
        let obs = observe_every(&t, TRUTH_DAY, 30.0, 49, true);
        let opts = epoch_opts(TRUTH_DAY);
        let setup = lm_setup(&obs, &opts);
        let (problem, kept, x0) = setup_start(&setup);
        let converged = edge_sides(&problem, &kept, &x0, &opts);
        assert_eq!(converged.run.status, LmStatus::Converged);
        assert_eq!(
            certify_at_floor(&problem, &kept, converged.clone(), &opts),
            converged
        );

        let capped = FitOptions {
            max_iterations: 1,
            ..opts.clone()
        };
        let stalled = edge_sides(&problem, &kept, &x0, &capped);
        assert_ne!(stalled.run.status, LmStatus::Converged);
        assert!(eccentricity(&stalled.run.x) > FLOOR_DISK);
        assert_eq!(
            certify_at_floor(&problem, &kept, stalled.clone(), &capped),
            stalled
        );
    }
}

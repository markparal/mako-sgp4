//! Module for fitting a general perturbations element set to timestamped
//! states and positions.
//!
//! The public types describe the fit's input and output: observations
//! ([`FitObservation`]) with optional measurement noise, options
//! ([`FitOptions`]), and the result ([`FitResult`]) or error ([`FitError`]).
//! Each observation pairs a time with a [`FitMeasurement`], so one fit can
//! mix kinds of measurement. Observations are built with
//! [`new_fit_observation`] and options from [`FitOptions::default`] with
//! fields assigned, because the fit structs are `#[non_exhaustive]`.
//!
//! The fit works in equinoctial elements, which stay well defined for
//! circular and equatorial orbits where the classical argument of perigee and
//! node are not. This module also holds the conversions between equinoctial
//! elements, the classical elements a TLE or OMM stores, and TEME states, the
//! time helpers that place observations relative to the fit epoch, the
//! validation of the input, the noise model, and the starting guess: the
//! fixed-point loop and the candidates built from full states and from
//! Gibbs/Herrick-Gibbs triples of positions.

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
use crate::common::{CoordinateFrame, StateVector, WGS72, Wgs};
use crate::gp::GenPerturbElementSet;
use crate::linalg::{damped_step, householder_qr, jacobi_svd, solve_lower, svd_project};
use crate::math::{abs, atan2, cos, rem_euclid, sin, sqrt};
use crate::sgp4::{Sgp4, Sgp4Error, init_sgp4, sgp4_prop_datetime, sgp4_prop_delta};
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
///     position: [6778.0, 0.0, 0.0],
///     velocity: [0.0, 4.8, 5.9],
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
#[derive(Clone)]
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
    /// or else 0. Must be finite if set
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
/// fn summarize(result: &FitResult) -> (f64, usize) {
///     let kept = result.residuals.len() - result.rejected.len();
///     (result.rms_position * 1000.0, kept)
/// }
/// ```
#[derive(Clone)]
#[non_exhaustive]
pub struct FitResult {
    /// The fitted element set, initialized and ready to propagate or write out
    pub sgp4: Sgp4,

    /// Unweighted RMS of the 3D position residuals over kept observations \[km\]
    pub rms_position: f64,

    /// Unweighted RMS of the 3D velocity residuals over kept observations
    /// \[km/s\]; `None` if no kept observation has a velocity
    pub rms_velocity: Option<f64>,

    /// One residual per input observation, in input order, including
    /// rejected ones
    pub residuals: Vec<FitResidual>,

    /// Input indices of the rejected observations, ascending
    pub rejected: Vec<usize>,

    /// Covariance of the fitted unknowns, with the data's information scaled
    /// by `variance_factor` and the B* prior's left as given (unscaled for a
    /// single state). Order and units:
    /// n (Kozai) \[rad/min\], a_f, a_g, chi, psi \[\], lambda \[rad\], B* \[1/ER\]
    pub covariance: [[f64; 7]; 7],

    /// Retrograde factor, +1 or -1, which defines a_f, a_g, chi and psi in
    /// the covariance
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
/// fn radial_meters(residual: &FitResidual) -> f64 {
///     residual.position_ric[0] * 1000.0
/// }
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct FitResidual {
    /// Position residual in TEME \[km\]
    pub position: [f64; 3],

    /// Velocity residual in TEME \[km/s\]; `None` for a position-only observation
    pub velocity: Option<[f64; 3]>,

    /// Position residual in radial, in-track, cross-track axes \[km\]
    pub position_ric: [f64; 3],

    /// TEME velocity residual rotated into the RIC axes \[km/s\]; not the rate
    /// of change of the RIC position error. `None` for a position-only
    /// observation
    pub velocity_ric: Option<[f64; 3]>,
}

/// A validated observation, ready for the noise model
///
/// Built by [`validate_observation`]: the time as given and as a split Julian
/// date, the measurement in TEME, and a factor of the measurement noise (all
/// zero without noise).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct CheckedObservation {
    /// Time as given, used as the epoch of a starting candidate built here
    pub datetime: DateTime,

    /// Time as (Julian day, day fraction) from [`crate::utc2jday`]
    pub time: (f64, f64),

    /// Measurement and the factor of its measurement noise
    pub measurement: CheckedMeasurement,
}

/// Equinoctial orbital elements
///
/// The six orbital unknowns of the fit, in the form of equation 1 of the fit
/// plan. With retrograde factor f_r (+1 for inclination up to 90 degrees, -1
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
pub(crate) struct EquinoctialElements {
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
pub(crate) struct ClassicalElements {
    /// Mean motion \[revs/day\]
    pub mean_motion: f64,

    /// Eccentricity \[\]
    pub eccentricity: f64,

    /// Inclination \[degrees\]
    pub inclination: f64,

    /// Right ascension of the ascending node \[degrees\]
    pub right_ascension_of_ascending_node: f64,

    /// Argument of perigee \[degrees\]
    pub argument_of_perigee: f64,

    /// Mean anomaly \[degrees\]
    pub mean_anomaly: f64,
}

/// SGP4 mode flags held for the fit
///
/// The three flags an element set stores that switch SGP4 between branches.
/// Algorithm step 3 of the fit plan records them from the starting guess at
/// the fit epoch, and every iterate is held to them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct ModeFlags {
    /// Deep space (period of 225 minutes or more)
    pub deep_space: bool,

    /// Whole-day resonance
    pub whole_day_resonance: bool,

    /// Half-day resonance
    pub half_day_resonance: bool,
}

/// Result of the fixed-point loop
///
/// Mean elements whose SGP4 state at their epoch reproduces a target state,
/// with the propagator built from them.
#[derive(Clone)]
pub(crate) struct FixedPoint {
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
pub(crate) struct Candidate {
    /// Elements and propagator at the fit epoch
    pub guess: FixedPoint,

    /// Input index of the source: the full state, or the triple's middle point
    pub source: usize,

    /// Input indices of every observation the candidate used
    pub used: Vec<usize>,

    /// Distance of the source from the fit epoch \[min\]
    pub source_offset: f64,
}

/// Starting point of the Levenberg-Marquardt fit
///
/// The result of algorithm steps 2 and 3 of the fit plan, except the
/// pre-screen of step 2.7: the starting elements, B*0, the held flags, and the
/// noise model fixed for the fit.
#[derive(Clone)]
pub(crate) struct StartingGuess {
    /// Mean equinoctial elements at the fit epoch, n the Kozai mean motion
    pub elements: EquinoctialElements,

    /// B*0, the starting B* and the center of the B* prior \[1/ER\]
    pub bstar: f64,

    /// Retrograde factor, held for the fit
    pub retrograde_factor: f64,

    /// Mode flags of the starting elements at the fit epoch, held for the fit
    pub mode: ModeFlags,

    /// Reference mean motion n0 of the noise model \[rad/min\]
    pub n0: f64,

    /// Noise factor L_j of every observation, in input order, built from n0
    pub noise: Vec<NoiseFactor>,

    /// SGP4 initialized from the starting elements at the fit epoch
    pub sgp4: Sgp4,

    /// Input index of the winning candidate's source; `None` with an
    /// initial GP set
    pub source: Option<usize>,

    /// Normalized residual rho_j of every observation against the winning
    /// candidate, in input order; `None` with an initial GP set, which is
    /// not scored
    pub scores: Option<Vec<f64>>,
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
///     position: [6778.0, 0.0, 0.0],
///     velocity: [0.0, 4.8, 5.9],
///     noise: Some(FitStateNoise::Sigmas {
///         position: 0.010,
///         velocity: 1e-5,
///     }),
/// };
///
/// // A radar position with 100 m isotropic measurement noise
/// let position = FitMeasurement::Position {
///     frame: CoordinateFrame::TEME,
///     position: [6778.0, 0.0, 0.0],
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
        position: [f64; 3],

        /// Velocity \[km/s\]
        velocity: [f64; 3],

        /// Measurement noise; `None` uses the model-error term only
        noise: Option<FitStateNoise>,
    },

    /// Position only, as from a sensor such as radar
    Position {
        /// Frame of the position; TEME is the only frame today
        frame: CoordinateFrame,

        /// Position \[km\]
        position: [f64; 3],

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
///     position: 0.010,
///     velocity: 1e-5,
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
        position: f64,

        /// Velocity sigma \[km/s\]
        velocity: f64,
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
#[derive(Clone)]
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
pub(crate) enum CheckedMeasurement {
    /// Full state
    State {
        /// Position \[km\]
        position: [f64; 3],

        /// Velocity \[km/s\]
        velocity: [f64; 3],

        /// Factor of the measurement noise of position then velocity
        /// \[km, km/s\]
        sensor_factor: [[f64; 6]; 6],
    },

    /// Position only
    Position {
        /// Position \[km\]
        position: [f64; 3],

        /// Factor of the measurement noise \[km\]
        sensor_factor: [[f64; 3]; 3],
    },
}

/// Noise factor of one observation
///
/// Equation 3 of the fit plan: the lower-triangular L_j, with a positive
/// diagonal, of the total noise covariance R_j = L_j*L_j^T. The variant
/// matches the observation's measurement: position then velocity for a full
/// state, position alone for a position.
// A state factor is 288 bytes against 72 for a position; boxing it would
// cost an allocation per observation for no real saving
#[allow(clippy::large_enum_variant)]
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum NoiseFactor {
    /// Full state, 6 x 6 \[km, km/s\]
    State([[f64; 6]; 6]),

    /// Position, 3 x 3 \[km\]
    Position([[f64; 3]; 3]),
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

/// Debug output for [`FitError`]
///
/// Written by hand because [`FitResult`] holds an [`Sgp4`], which has no
/// `Debug`; `NotConverged` prints without its result.
impl fmt::Debug for FitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            FitError::InvalidObservation { index } => f
                .debug_struct("InvalidObservation")
                .field("index", index)
                .finish(),
            FitError::InvalidOptions { field } => f
                .debug_struct("InvalidOptions")
                .field("field", field)
                .finish(),
            FitError::TooFewObservations => f.write_str("TooFewObservations"),
            FitError::StartingGuessFailed => f.write_str("StartingGuessFailed"),
            FitError::Sgp4(err) => f.debug_tuple("Sgp4").field(err).finish(),
            FitError::Underdetermined => f.write_str("Underdetermined"),
            FitError::NotConverged(_) => f.write_str("NotConverged(..)"),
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
/// Provisional; set by the LM convergence tests (implementation step 6).
const DEFAULT_MAX_ITERATIONS: usize = 25;

/// Default convergence threshold, in units of the step's own one sigma
///
/// Provisional; set by the LM convergence tests (implementation step 6).
const DEFAULT_TOLERANCE: f64 = 1e-3;

/// Smallest allowed outlier cutoff, as a multiple of the median normalized residual
///
/// Below about 3 the test starts rejecting good observations.
const MIN_OUTLIER_CUTOFF: f64 = 3.0;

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
/// 10 micrometers, a few hundred times the roundoff of a GEO position, so the
/// loop's own error is negligible against everything the fit later resolves.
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
///     position: [6778.0, 0.0, 0.0],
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

/// Validate the fit input
///
/// Algorithm step 1 of the fit plan: the options, then each observation in
/// order, then the set as a whole, stopping at the first failure.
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
pub(crate) fn validate_input(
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
pub(crate) fn validate_options(opts: &FitOptions) -> Result<(), FitError> {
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
/// and factored as the equivalent diagonal covariance. There is no range check on
/// magnitudes. The measurement is matched on its frame and the time on its
/// time scale exhaustively, so a new frame or scale forces a conversion
/// decision here.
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
pub(crate) fn validate_observation(
    index: usize,
    obs: &FitObservation,
) -> Result<CheckedObservation, FitError> {
    let invalid = || FitError::InvalidObservation { index };
    let time = julian_date(&obs.datetime).ok_or_else(invalid)?;
    let measurement = match obs.measurement {
        FitMeasurement::State {
            frame,
            position,
            velocity,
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
                    position: sigma_r,
                    velocity: sigma_v,
                }) => {
                    let var_r = checked_variance(sigma_r).ok_or_else(invalid)?;
                    let var_v = checked_variance(sigma_v).ok_or_else(invalid)?;
                    diagonal(core::array::from_fn(|i| if i < 3 { var_r } else { var_v }))
                }
                Some(FitStateNoise::Covariance(cov)) => cov,
            };
            CheckedMeasurement::State {
                position,
                velocity,
                sensor_factor: checked_noise_factor(&cov).ok_or_else(invalid)?,
            }
        }
        FitMeasurement::Position {
            frame,
            position,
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
                position,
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
pub(crate) fn check_observation_count(observations: &[CheckedObservation]) -> Result<(), FitError> {
    let mut distinct = [(0.0, 0.0); 3];
    let mut count = 0;
    for obs in observations {
        match obs.measurement {
            CheckedMeasurement::State { .. } => return Ok(()),
            CheckedMeasurement::Position { .. } => {
                let seen = distinct[..count]
                    .iter()
                    .any(|t| minutes_since_epoch(*t, obs.time) == 0.0);
                if !seen && count < 3 {
                    distinct[count] = obs.time;
                    count += 1;
                }
            }
        }
    }
    if count == 3 {
        Ok(())
    } else {
        Err(FitError::TooFewObservations)
    }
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
pub(crate) fn checked_variance(sigma: f64) -> Option<f64> {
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
pub(crate) fn checked_noise_factor<const N: usize>(cov: &[[f64; N]; N]) -> Option<[[f64; N]; N]> {
    assert!(N % 3 == 0, "covariance size must be a multiple of 3");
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
/// Equation 3 of the fit plan: L_j with L_j*L_j^T = R_j = R_sensor,j +
/// sigma_model^2 * M_j, where M_j = diag(I3, n0^2 * I3) for a state and I3
/// for a position, and R_sensor,j = F*F^T from [`checked_noise_factor`]. The
/// velocity term n0 * sigma_model keeps position and velocity weights
/// consistent in every orbit regime, because a position error sigma on an
/// orbit goes with about n * sigma of velocity error.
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
pub(crate) fn noise_factor(measurement: &CheckedMeasurement, n0: f64) -> NoiseFactor {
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
pub(crate) fn noise_factors(observations: &[CheckedObservation], n0: f64) -> Vec<NoiseFactor> {
    observations
        .iter()
        .map(|obs| noise_factor(&obs.measurement, n0))
        .collect()
}

/// Normalized residual of one observation
///
/// Equation 3 of the fit plan: rho_j = |L_j^-1 * y_j| / sqrt(m_j), the
/// whitened residual's norm per measured component, so a full state and a
/// position with the same error in every component score the same.
///
/// # Arguments
/// * `l` - The noise factor L_j \[N x N\]
/// * `y` - The residual y_j, observed minus computed \[N\]
///
/// # Returns
/// * `rho` - The normalized residual
pub(crate) fn normalized_residual<const N: usize>(l: &[[f64; N]; N], y: &[f64; N]) -> f64 {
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
pub(crate) fn julian_date(datetime: &DateTime) -> Option<(f64, f64)> {
    match datetime.timezone {
        Timezone::UTC => utc2jday(datetime).ok(),
    }
}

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
pub(crate) fn retrograde_factor(inclination: f64) -> f64 {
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
pub(crate) fn classical_to_equinoctial(
    classical: &ClassicalElements,
) -> (EquinoctialElements, f64) {
    let deg = PI / 180.0;
    let i = classical.inclination * deg;
    let raan = classical.right_ascension_of_ascending_node * deg;
    let argp = classical.argument_of_perigee * deg;
    let ma = classical.mean_anomaly * deg;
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
        n: classical.mean_motion * 2.0 * PI / MINUTES_PER_DAY,
        a_f: e * cos(lon_peri),
        a_g: e * sin(lon_peri),
        chi: tan_half * sin(raan),
        psi: tan_half * cos(raan),
        lambda: rem_euclid(ma + lon_peri, 2.0 * PI),
    };
    (elements, f_r)
}

/// Convert equinoctial elements to classical elements
///
/// Implements equation 9 of the fit plan. The special cases are exact zeros
/// only: e = 0 sets the argument of perigee to 0, and chi = psi = 0 sets the
/// node to 0, which covers both degenerate inclinations (i = 0 for f_r = +1,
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
pub(crate) fn equinoctial_to_classical(
    elements: &EquinoctialElements,
    f_r: f64,
) -> ClassicalElements {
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
        mean_motion: elements.n * MINUTES_PER_DAY / (2.0 * PI),
        eccentricity: e,
        inclination: i * rad,
        right_ascension_of_ascending_node: wrap_degrees(raan * rad),
        argument_of_perigee: wrap_degrees(argp * rad),
        mean_anomaly: wrap_degrees(ma * rad),
    }
}

/// Retrograde factor for a state vector
///
/// Uses the sign of the angular momentum's z component, so an orbit counts as
/// prograde up to and including 90 degrees, as in [`retrograde_factor`].
///
/// # Arguments
/// * `r` - The position \[km\]
/// * `v` - The velocity \[km/s\]
///
/// # Returns
/// * `f_r` - +1.0 for a prograde or polar orbit, -1.0 for a retrograde one
pub(crate) fn state_retrograde_factor(r: &[f64; 3], v: &[f64; 3]) -> f64 {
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
pub(crate) fn state_to_equinoctial(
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
pub(crate) fn minutes_since_epoch(epoch: (f64, f64), time: (f64, f64)) -> f64 {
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
pub(crate) fn latest_time_index(times: &[(f64, f64)]) -> Option<usize> {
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
pub(crate) fn fit_epoch(
    observation_times: &[DateTime],
    epoch: Option<&DateTime>,
) -> Option<DateTime> {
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
/// Algorithm steps 2 and 3 of the fit plan, except the pre-screen of step
/// 2.7. With an initial GP set, its state at the fit epoch is the only
/// candidate. Without one, [`data_candidates`] builds up to 3 independent
/// candidates from the data, n0 is set from their mean motions, and the
/// candidate with the lowest median normalized residual over every
/// observation wins; on an exact tie the one whose source is nearer the
/// epoch wins. A candidate SGP4 fails on at most observation times is dropped
/// before n0 is set, since its median would be infinite whatever the weights.
/// The mode flags and retrograde factor are recorded from the winner at the
/// fit epoch.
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
pub(crate) fn starting_guess(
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
        let guess = fixed_point(&state.position, &state.velocity, epoch, bstar, &wgs)
            .ok_or(FitError::StartingGuessFailed)?;
        let n0 = guess.elements.n;
        return Ok(StartingGuess {
            elements: guess.elements,
            bstar,
            retrograde_factor: guess.retrograde_factor,
            mode: mode_flags(&guess.sgp4),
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
        mode: mode_flags(&winner.guess.sgp4),
        n0,
        noise,
        sgp4: winner.guess.sgp4.clone(),
        source: Some(winner.source),
        scores: Some(scored[best].0.clone()),
    })
}

/// Center of the B* prior, B*0
///
/// Algorithm step 2.1 of the fit plan: `bstar_prior_center` if set, otherwise
/// the initial GP set's B*, otherwise 0. It is also the starting B* of every
/// candidate.
///
/// # Arguments
/// * `opts` - The fit options
///
/// # Returns
/// * `bstar0` - B*0 \[1/ER\]
pub(crate) fn prior_center(opts: &FitOptions) -> f64 {
    opts.bstar_prior_center
        .or(opts.initial_guess.as_ref().map(|gp| gp.bstar))
        .unwrap_or(0.0)
}

/// Mode flags of an initialized propagator
///
/// # Arguments
/// * `sgp4` - The propagator
///
/// # Returns
/// * `mode` - Its deep-space, whole-day and half-day resonance flags
pub(crate) fn mode_flags(sgp4: &Sgp4) -> ModeFlags {
    ModeFlags {
        deep_space: sgp4.deep_space,
        whole_day_resonance: sgp4.whole_day_resonance,
        half_day_resonance: sgp4.half_day_resonance,
    }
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
pub(crate) fn element_set(
    elements: &EquinoctialElements,
    f_r: f64,
    bstar: f64,
    epoch: &DateTime,
) -> GenPerturbElementSet {
    let ce = equinoctial_to_classical(elements, f_r);
    GenPerturbElementSet {
        epoch_datetime: *epoch,
        bstar,
        inclination: ce.inclination,
        right_ascension_of_ascending_node: ce.right_ascension_of_ascending_node,
        eccentricity: ce.eccentricity,
        argument_of_perigee: ce.argument_of_perigee,
        mean_anomaly: ce.mean_anomaly,
        mean_motion: ce.mean_motion,
        classification: 'U',
        ..Default::default()
    }
}

/// Mean elements whose SGP4 state at an epoch matches a target state
///
/// Algorithm step 2.4 of the fit plan. The loop solves e(x) = e_target, where
/// e(x) is the osculating equinoctial elements of SGP4's state at the epoch
/// from mean elements x, by Broyden's method. Starting from x_0 = e_target and
/// a Jacobian estimate J = I, each step solves J*d = e_target - e(x_k) and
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
/// branch switch can't stall the loop; while J is still I, s keeps halving. After [`FIXED_POINT_MAX_TRIALS`] trials the iterate with the
/// smallest q is kept. Each iterate uses whatever SGP4 branch its own elements
/// select.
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
pub(crate) fn fixed_point(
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
        let osculating = state_to_equinoctial(&state.position, &state.velocity, wgs.mu, f_r)?;
        let dr = norm(&core::array::from_fn(|k| state.position[k] - r[k]));
        let dv = norm(&core::array::from_fn(|k| state.velocity[k] - v[k]));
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
/// Algorithm step 2.4 of the fit plan, for a source state not at the epoch:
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
pub(crate) fn guess_at_epoch(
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
    fixed_point(&state.position, &state.velocity, epoch, bstar, wgs)
}

/// Starting candidates built from the data
///
/// Algorithm steps 2.2 and 2.3 of the fit plan, without an initial GP set.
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
pub(crate) fn data_candidates(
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
            position, velocity, ..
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
/// Algorithm step 2.2 of the fit plan: least stated position noise first (the
/// trace of the position block of the measurement-noise covariance, 0
/// without noise), then nearest the epoch, then input order.
///
/// # Arguments
/// * `observations` - The checked observations
/// * `epoch_jd` - The fit epoch as (Julian day, day fraction)
///
/// # Returns
/// * `order` - Input indices of the full states, in candidate order
pub(crate) fn state_order(observations: &[CheckedObservation], epoch_jd: (f64, f64)) -> Vec<usize> {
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
        CheckedMeasurement::State { position, .. }
        | CheckedMeasurement::Position { position, .. } => *position,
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
/// Algorithm step 2.3.1 of the fit plan. The usable legs on each side are the
/// available points within the time window whose separation from the middle
/// point is below half of [`TRIPLE_SPAN_CAP`] and whose time passes
/// [`leg_timing_ok`]. In the balanced pass, a middle point whose widest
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
pub(crate) fn triple_options(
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
/// Algorithm steps 2.3.2 to 2.3.5 of the fit plan. The triple must pass four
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
pub(crate) fn triple_velocity(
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
/// Algorithm step 2.3.4 of the fit plan. Separations come from geometry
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
pub(crate) fn propagated_states(
    sgp4: &Sgp4,
    observations: &[CheckedObservation],
) -> Vec<Option<StateVector>> {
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
    let rho = match (measurement, l) {
        (
            CheckedMeasurement::State {
                position, velocity, ..
            },
            NoiseFactor::State(l),
        ) => {
            let y: [f64; 6] = core::array::from_fn(|k| {
                if k < 3 {
                    position[k] - state.position[k]
                } else {
                    velocity[k - 3] - state.velocity[k - 3]
                }
            });
            normalized_residual(l, &y)
        }
        (CheckedMeasurement::Position { position, .. }, NoiseFactor::Position(l)) => {
            let y: [f64; 3] = core::array::from_fn(|k| position[k] - state.position[k]);
            normalized_residual(l, &y)
        }
        _ => panic!("a noise factor matches its measurement"),
    };
    if rho.is_finite() { rho } else { f64::INFINITY }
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
pub(crate) fn median(values: &[f64]) -> f64 {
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
pub(crate) fn best_candidate(ranking: &[(f64, f64)]) -> Option<usize> {
    ranking
        .iter()
        .enumerate()
        .filter(|(_, r)| r.0.is_finite())
        .min_by(|(_, a), (_, b)| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)))
        .map(|(index, _)| index)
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

// ----------
// Unit Tests
// ----------

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::WGS72;
    use crate::math::{abs, powf};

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
            mean_motion: n,
            eccentricity: e,
            inclination: i,
            right_ascension_of_ascending_node: raan,
            argument_of_perigee: argp,
            mean_anomaly: ma,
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
        let n = ce.mean_motion * 2.0 * PI / 86400.0;
        let a = powf(mu / (n * n), 1.0 / 3.0);
        let e = ce.eccentricity;
        let (i, raan, argp) = (
            ce.inclination * deg,
            ce.right_ascension_of_ascending_node * deg,
            ce.argument_of_perigee * deg,
        );

        // Solve Kepler's equation for the eccentric anomaly
        let ma = ce.mean_anomaly * deg;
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
            assert!(abs(back.mean_motion - ce.mean_motion) < 1e-13 * ce.mean_motion);
            assert!(abs(back.eccentricity - ce.eccentricity) < 1e-15);
            assert!(
                abs(back.inclination - ce.inclination) < 1e-11,
                "i = {}",
                case.2
            );
            assert!(
                angle_diff(
                    back.right_ascension_of_ascending_node,
                    ce.right_ascension_of_ascending_node
                ) < 1e-10
            );
            assert!(angle_diff(back.argument_of_perigee, ce.argument_of_perigee) < 1e-8);
            assert!(angle_diff(back.mean_anomaly, ce.mean_anomaly) < 1e-8);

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
                assert_eq!(ce.inclination, inclination);
                assert_eq!(ce.argument_of_perigee, 0.0);
                assert_eq!(ce.right_ascension_of_ascending_node, 0.0);
                assert!(abs(ce.mean_anomaly - 180.0 / PI) < 1e-12);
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
        assert_eq!(ce.argument_of_perigee, 0.0);
        let raan = atan2(0.3, 0.4);
        assert!(abs(ce.mean_anomaly - wrap_degrees((2.0 - raan) * 180.0 / PI)) < 1e-12);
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
                inclination: ce.inclination,
                right_ascension_of_ascending_node: wrap_degrees(raan),
                eccentricity: ce.eccentricity,
                argument_of_perigee: wrap_degrees(argp),
                mean_anomaly: wrap_degrees(ma),
                mean_motion: ce.mean_motion,
                bstar: 1e-4,
                classification: 'U',
                ..Default::default()
            };
            init_sgp4(&gp, None).expect("valid elements")
        };
        let distance = |a: &crate::sgp4::Sgp4, b: &crate::sgp4::Sgp4, tsince: f64| {
            let s1 = sgp4_prop_delta(a, tsince).expect("propagates");
            let s2 = sgp4_prop_delta(b, tsince).expect("propagates");
            norm(&core::array::from_fn(|k| s1.position[k] - s2.position[k]))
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
            assert_eq!(ce.inclination, inclination);
            assert_eq!(ce.right_ascension_of_ascending_node, 0.0);
            let zeroed = build(&ce, 0.0, ce.argument_of_perigee, ce.mean_anomaly);
            let node_split = build(
                &ce,
                50.0,
                ce.argument_of_perigee - f_r * 50.0,
                ce.mean_anomaly,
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
            assert_eq!(ce.argument_of_perigee, 0.0);
            let zeroed = build(&ce, 0.0, 0.0, ce.mean_anomaly);
            let perigee_split = build(&ce, 0.0, 37.0, ce.mean_anomaly - 37.0);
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
                position: [6778.0, 0.0, 0.0],
                velocity: [0.0, 4.8, 5.9],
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
                position: [6778.0, 0.0, 0.0],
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
    /// * If a default differs from the plan or fails validation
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
        if let FitMeasurement::State { position, .. } = &mut obs.measurement {
            position[1] = nan;
        }
        bad.push(obs);
        let mut obs = state_at(0, None);
        if let FitMeasurement::State { velocity, .. } = &mut obs.measurement {
            velocity[2] = f64::INFINITY;
        }
        bad.push(obs);
        let mut obs = position_at(0, None);
        if let FitMeasurement::Position { position, .. } = &mut obs.measurement {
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
                    position: 0.01,
                    velocity: sigma,
                }),
            ));
            bad.push(state_at(
                0,
                Some(FitStateNoise::Sigmas {
                    position: sigma,
                    velocity: 1e-5,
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
            position: 0.0,
            velocity: -0.0,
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
            position: 0.01,
            velocity: 1e-5,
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
                position: [6778.0, 0.0, 0.0],
                sensor_factor: checked_noise_factor(&diagonal([0.1 * 0.1; 3])).unwrap(),
            }
        );
        assert_eq!(
            checked[1].measurement,
            CheckedMeasurement::State {
                position: [6778.0, 0.0, 0.0],
                velocity: [0.0, 4.8, 5.9],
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
    /// * If L_j*L_j^T differs from equation 3 or a velocity sigma is off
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
            position: 0.3,
            velocity: 2e-4,
        };
        let cov = FitStateNoise::Covariance(diagonal(core::array::from_fn(|i| {
            if i < 3 { 0.3 * 0.3 } else { 2e-4 * 2e-4 }
        })));
        assert_eq!(
            model(&state_at(0, Some(sigmas))),
            model(&state_at(0, Some(cov)))
        );
        let zero = FitStateNoise::Sigmas {
            position: 0.0,
            velocity: 0.0,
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

    /// Orekit cross-check TLEs O1 to O5 (fit plan, Validation)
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
            mean_motion: 2.006,
            eccentricity: 0.74,
            inclination: 63.4,
            right_ascension_of_ascending_node: 10.0,
            argument_of_perigee: 270.0,
            mean_anomaly: 5.0,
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
                position: state.position,
                velocity: state.velocity,
                noise: None,
            }
        } else {
            FitMeasurement::Position {
                frame: CoordinateFrame::TEME,
                position: state.position,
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
            FitMeasurement::State { position, .. } | FitMeasurement::Position { position, .. } => {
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
        norm(&core::array::from_fn(|k| sa.position[k] - sb.position[k]))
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
            let fp = fixed_point(&state.position, &state.velocity, &epoch, 0.0, &WGS72)
                .expect("loop runs");
            assert!(fp.mismatch < 1.0, "O{}: q = {}", case + 1, fp.mismatch);
            assert_eq!(mode_flags(&fp.sgp4), mode_flags(&tle));

            let gp = element_set(&fp.elements, fp.retrograde_factor, 0.0, &epoch);
            let pairs = [
                (gp.mean_motion, tle.gp.mean_motion),
                (gp.eccentricity, tle.gp.eccentricity),
                (gp.inclination, tle.gp.inclination),
                (
                    gp.right_ascension_of_ascending_node,
                    tle.gp.right_ascension_of_ascending_node,
                ),
                (gp.argument_of_perigee, tle.gp.argument_of_perigee),
                (gp.mean_anomaly, tle.gp.mean_anomaly),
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
            &state.position,
            &state.velocity,
            &tle.gp.epoch_datetime,
            0.0,
            &WGS72,
        )
        .expect("loop runs");
        assert!(fp.mismatch < 1.0, "O5: q = {}", fp.mismatch);
        assert_eq!(mode_flags(&fp.sgp4), mode_flags(&tle));

        // Same root as the TLE, compared in equinoctial elements because the
        // node of a 0.0042-degree orbit is poorly defined
        let ce = classical(
            tle.gp.mean_motion,
            tle.gp.eccentricity,
            tle.gp.inclination,
            tle.gp.right_ascension_of_ascending_node,
            tle.gp.argument_of_perigee,
            tle.gp.mean_anomaly,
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
    /// and deep-space orbits, and the mode flags are recorded at the epoch.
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
                position: state.position,
                velocity: state.velocity,
                noise: None,
            },
        );
        let g = guess(&[obs], &FitOptions::default()).expect("guess");
        let epoch = day(TRUTH_DAY);
        let at_epoch = sgp4_prop_datetime(&iss, &epoch).unwrap();
        let single = fixed_point(&at_epoch.position, &at_epoch.velocity, &epoch, 0.0, &WGS72)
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
                position, velocity, ..
            } = obs.measurement
            else {
                unreachable!()
            };
            let first = fixed_point(&position, &velocity, &obs.datetime, 0.0, &WGS72).unwrap();
            let epoch = day(epoch_day);
            let target = sgp4_prop_datetime(&first.sgp4, &epoch).unwrap();
            let got = sgp4_prop_delta(&g.sgp4, 0.0).unwrap();
            let dr = norm(&core::array::from_fn(|k| {
                got.position[k] - target.position[k]
            }));
            assert!(dr < tol, "source {source_day}, epoch {epoch_day}: {dr} km");
            assert_eq!(g.mode, mode_flags(&truth));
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
        bad.mean_motion = 0.0;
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
                    position: 1.0,
                    velocity: 1e-3,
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
            let kozai = rad_per_min(truth.gp.mean_motion);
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
        if let FitMeasurement::State { velocity, .. } = &mut observations[1].measurement {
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
        let h = cross(&state.position, &state.velocity);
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
                position: [7000.0, 0.0, 0.0],
                velocity: [0.0, 12.0, 0.0],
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
            mean_motion: 14.6,
            eccentricity: 0.002,
            inclination: 98.7,
            right_ascension_of_ascending_node: 30.0,
            argument_of_perigee: 80.0,
            mean_anomaly: 200.0,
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
        let h = cross(&state.position, &state.velocity);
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
        if let FitMeasurement::State { velocity, .. } = &mut observations[3].measurement {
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
            position, velocity, ..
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
            position, velocity, ..
        } = obs.measurement
        else {
            unreachable!()
        };
        let first = fixed_point(&position, &velocity, &obs.datetime, 0.0, &WGS84).unwrap();
        let epoch = day(TRUTH_DAY);
        let target = sgp4_prop_datetime(&first.sgp4, &epoch).unwrap();
        let got = sgp4_prop_delta(&g.sgp4, 0.0).unwrap();
        let dr = norm(&core::array::from_fn(|k| {
            got.position[k] - target.position[k]
        }));
        assert!(dr < 1e-7, "{dr} km");
        assert_eq!(g.sgp4.wgs.mu, WGS84.mu);
    }

    /// The mode flags are recorded at the fit epoch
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
            mean_motion: 6.4005,
            eccentricity: 0.45,
            inclination: 30.0,
            right_ascension_of_ascending_node: 10.0,
            argument_of_perigee: 90.0,
            mean_anomaly: 0.0,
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
        assert!(!g.mode.deep_space);
        assert_eq!(g.mode, mode_flags(&g.sgp4));
    }
}

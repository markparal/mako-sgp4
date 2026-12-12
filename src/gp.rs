//! Module to handle the input and processing of GP (General Perturbation)
//! elements. Element sets can be parsed from TLE (including Alpha-5 catalog
//! numbers) and OMM formats, and written back to TLE and OMM KVN, XML, JSON,
//! and CSV.

// ------------------
// External Libraries
// ------------------
use core::fmt;
#[cfg(feature = "std")]
use std::fs;

use alloc::format;
use alloc::string::{String, ToString};
use alloc::vec;
use alloc::vec::Vec;

#[cfg(any(feature = "xml", feature = "json", feature = "csv"))]
use alloc::collections::BTreeMap;

#[cfg(feature = "xml")]
use roxmltree::{Document, Node};

#[cfg(feature = "json")]
use serde_json::Value;

#[cfg(feature = "csv")]
use csv::{ReaderBuilder, WriterBuilder};

// ------------------
// Internal Libraries
// ------------------
use crate::math::{abs, floor, log10, powi, round};
use crate::sgp4::{Sgp4, Sgp4Error, init_sgp4};
use crate::time::{
    DateTime, TLE_TICK_MICROS, Timezone, dayofyr2utc, days_in_month, round_to_microseconds,
    round_to_tle_epoch, validate_datetime,
};

// -------
// Structs
// -------

/// General Perturbation Element Set for an Earth-orbiting satellite.
///
/// This struct represents the parsed contents of a standard General Perturbation Element Set.
/// The General Perturbation Element Set is the standard set of orbital elements used with the
/// SGP4 propagator. Elements are commonly distributed as Two-Line Elements (TLEs) or Orbit
/// Mean-Elements Messages (OMMs).
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::from_tle_lines;
///
/// // Parse a TLE; the GP element set is stored on the SGP4 struct
/// let line0 = "ISS (ZARYA)";
/// let line1 = "1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921";
/// let line2 = "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537";
/// let sgp4 = from_tle_lines(line1, line2, Some(line0)).unwrap();
///
/// assert_eq!(sgp4.gp.satellite_catalog_number, 25544);
/// assert_eq!(sgp4.gp.common_name, "ISS (ZARYA)");
/// assert!((sgp4.gp.inclination_deg - 51.6416).abs() < 1e-4);
/// ```
///
/// # References
/// - [Celestrak TLE Format](https://celestrak.org/columns/v04n03/#FAQ01)
#[derive(Debug, Default, Clone, PartialEq)]
pub struct GenPerturbElementSet {
    /// Common name of the satellite (e.g., "ISS (ZARYA)")
    pub common_name: String,

    /// NORAD satellite catalog number
    pub satellite_catalog_number: i32,

    /// Classification (`U` = Unclassified, `C` = Classified, `S` = Secret)
    pub classification: char,

    /// International designator in `Y-NP` form (launch year (4+ digits), launch number (3+ digits), piece (1+ characters))
    pub international_designator: String,

    /// Epoch UTC datetime
    pub epoch_datetime: DateTime,

    /// First time derivative of mean motion \[revs/day^2\]
    pub first_derivative_of_mean_motion_rev_per_day2: f64,

    /// Second time derivative of mean motion \[revs/day^3\]
    pub second_derivative_of_mean_motion_rev_per_day3: f64,

    /// B* drag term \[1/Earth radii\]
    pub bstar: f64,

    /// Ephemeris type (always zero)
    pub ephemeris_type: i32,

    /// Element set number
    pub element_set_number: i32,

    /// Orbital inclination \[degrees\]
    pub inclination_deg: f64,

    /// Right ascension of the ascending node (RAAN) \[degrees\]
    pub right_ascension_of_ascending_node_deg: f64,

    /// Orbital eccentricity \[\]
    pub eccentricity: f64,

    /// Argument of perigee \[degrees\]
    pub argument_of_perigee_deg: f64,

    /// Mean anomaly \[degrees\]
    pub mean_anomaly_deg: f64,

    /// Mean motion \[revs/day\]
    pub mean_motion_rev_per_day: f64,

    /// Revolution number at epoch \[revs\]
    pub revolution_number_at_epoch: i64,

    /// TLE checksum result
    pub tle_checksum_valid: Option<bool>,
}

// -----
// Enums
// -----

/// GP errors
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum GpError {
    /// TLE line 0 is invalid
    InvalidTleLine0,

    /// TLE line 1 is invalid
    InvalidTleLine1,

    /// TLE line 2 is invalid
    InvalidTleLine2,

    /// TLE epoch is invalid
    InvalidTleEpoch,

    /// TLE line 1 and line 2 have different NORAD catalog numbers
    MismatchedTleCatalog,

    /// A file could not be read or written
    Io(String),

    /// TLE catalog number is negative or outside the Alpha-5 range
    InvalidTLECatalogNumber,

    /// TLE epoch datetime is before 1957, after 2056, or not a valid date and time
    InvalidTLEDateTime,

    /// A TLE data line is not 68 characters before the checksum
    InvalidTLELine,

    /// TLE international designator year is not a number, launch number or piece exceeds 3 characters, or the designator is not printable ASCII
    InvalidTLEInternationalDesignator,

    /// TLE name contains a character that is not printable ASCII
    InvalidTLEName,

    /// An OMM field cannot be parsed as the requested type
    InvalidOmmField,

    /// OMM EPOCH cannot be parsed or written as a valid UTC datetime
    InvalidOmmEpoch,

    /// OMM XML document cannot be parsed
    InvalidOmmXml,

    /// OMM JSON cannot be parsed or is not an object or array of objects
    InvalidOmmJson,

    /// OMM CSV cannot be parsed
    InvalidOmmCsv,

    /// OMM JSON cannot be written
    OmmJsonWrite,

    /// OMM CSV cannot be written
    OmmCsvWrite,

    /// A floating-point GP field to be written is NaN or infinite
    NonFiniteValue,

    /// OMM OBJECT_NAME or OBJECT_ID contains a control character
    InvalidOmmText,

    /// Classification is not a printable ASCII character
    InvalidClassification,

    /// SGP4 initialization failed
    Sgp4(Sgp4Error),
}

// ------
// Traits
// ------

/// Human-readable [`GpError`] messages
///
/// Messages start lowercase and have no trailing period, so they compose
/// into longer messages. A wrapped [`Sgp4Error`] is available through
/// [`core::error::Error::source`].
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::{GpError, from_tle_lines};
///
/// // GpError converts into Box<dyn Error> with `?`
/// fn parse(line1: &str, line2: &str) -> Result<i32, Box<dyn std::error::Error>> {
///     Ok(from_tle_lines(line1, line2, None)?.gp.satellite_catalog_number)
/// }
///
/// // A short line 1 is rejected with a readable message
/// let err = parse("1 25544U", "2 25544").unwrap_err();
/// assert_eq!(err.to_string(), "TLE line 1 is invalid");
/// assert_eq!(GpError::InvalidTleLine1.to_string(), "TLE line 1 is invalid");
/// ```
impl fmt::Display for GpError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            GpError::InvalidTleLine0 => f.write_str("TLE line 0 is invalid"),
            GpError::InvalidTleLine1 => f.write_str("TLE line 1 is invalid"),
            GpError::InvalidTleLine2 => f.write_str("TLE line 2 is invalid"),
            GpError::InvalidTleEpoch => f.write_str("TLE epoch is invalid"),
            GpError::MismatchedTleCatalog => {
                f.write_str("TLE line 1 and line 2 have different NORAD catalog numbers")
            }
            GpError::Io(message) => write!(f, "a file could not be read or written: {message}"),
            GpError::InvalidTLECatalogNumber => {
                f.write_str("TLE catalog number is negative or outside the Alpha-5 range")
            }
            GpError::InvalidTLEDateTime => f.write_str(
                "TLE epoch datetime is before 1957, after 2056, or not a valid date and time",
            ),
            GpError::InvalidTLELine => {
                f.write_str("a TLE data line is not 68 characters before the checksum")
            }
            GpError::InvalidTLEInternationalDesignator => f.write_str(
                "TLE international designator year is not a number, launch number or piece exceeds 3 characters, or the designator is not printable ASCII",
            ),
            GpError::InvalidTLEName => {
                f.write_str("TLE name contains a character that is not printable ASCII")
            }
            GpError::InvalidOmmField => {
                f.write_str("an OMM field cannot be parsed as the requested type")
            }
            GpError::InvalidOmmEpoch => {
                f.write_str("OMM EPOCH cannot be parsed or written as a valid UTC datetime")
            }
            GpError::InvalidOmmXml => f.write_str("OMM XML document cannot be parsed"),
            GpError::InvalidOmmJson => {
                f.write_str("OMM JSON cannot be parsed or is not an object or array of objects")
            }
            GpError::InvalidOmmCsv => f.write_str("OMM CSV cannot be parsed"),
            GpError::OmmJsonWrite => f.write_str("OMM JSON cannot be written"),
            GpError::OmmCsvWrite => f.write_str("OMM CSV cannot be written"),
            GpError::NonFiniteValue => {
                f.write_str("a floating-point GP field to be written is NaN or infinite")
            }
            GpError::InvalidOmmText => {
                f.write_str("OMM OBJECT_NAME or OBJECT_ID contains a control character")
            }
            GpError::InvalidClassification => {
                f.write_str("classification is not a printable ASCII character")
            }
            GpError::Sgp4(_) => f.write_str("SGP4 initialization failed"),
        }
    }
}

/// [`GpError`] is a standard error, usable with `?` into `Box<dyn Error>`
impl core::error::Error for GpError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            GpError::Sgp4(err) => Some(err),
            _ => None,
        }
    }
}

/// Convert an OMM field value into a typed GP field
///
/// Used by KVN and XML OMM parsing to turn a present field string into String,
/// char, integer, floating-point, or DateTime values, and to supply defaults
/// when a field is missing or empty.
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::from_omm_kvn_string;
///
/// // OMM numbers may use Fortran D exponents; missing classification is U
/// let omm = "\
/// CCSDS_OMM_VERS = 2.0
/// EPOCH          = 2026-06-14T15:07:48.259488
/// MEAN_MOTION    = 15.11169557
/// INCLINATION    = 97.5103
/// NORAD_CAT_ID   = 69097
/// BSTAR          = .39221734D-3
/// ";
/// let sgp4 = &from_omm_kvn_string(omm).unwrap()[0];
///
/// // Assert typed field conversion and the unclassified default
/// assert_eq!(sgp4.gp.satellite_catalog_number, 69097);
/// assert_eq!(sgp4.gp.classification, 'U');
/// assert!((sgp4.gp.bstar - 0.00039221734).abs() < 1e-12);
/// ```
trait FromOmm: Sized {
    /// Default used when the OMM field is missing or empty
    ///
    /// # Returns
    /// * `value` - The default value
    fn omm_default() -> Self;

    /// Parse a present, non-empty OMM field value
    ///
    /// # Arguments
    /// * `field` - The OMM keyword, for the error
    /// * `value` - The field's text
    ///
    /// # Returns
    /// * `Ok(value)` - The parsed value
    /// * `Err(GpError)` - If the text can't be parsed as this type
    fn from_omm(field: &str, value: &str) -> Result<Self, GpError>;
}

impl FromOmm for String {
    fn omm_default() -> Self {
        String::new()
    }

    fn from_omm(_field: &str, value: &str) -> Result<Self, GpError> {
        Ok(value.to_string())
    }
}

impl FromOmm for char {
    fn omm_default() -> Self {
        'U'
    }

    fn from_omm(_field: &str, value: &str) -> Result<Self, GpError> {
        Ok(value.chars().next().unwrap_or('U'))
    }
}

impl FromOmm for f64 {
    fn omm_default() -> Self {
        0.0
    }

    fn from_omm(_field: &str, value: &str) -> Result<Self, GpError> {
        let normalized = strip_kvn_units(value).replace(['D', 'd'], "E");
        normalized
            .parse::<f64>()
            .ok()
            .filter(|v| v.is_finite())
            .ok_or(GpError::InvalidOmmField)
    }
}

impl FromOmm for i32 {
    fn omm_default() -> Self {
        0
    }

    fn from_omm(_field: &str, value: &str) -> Result<Self, GpError> {
        strip_kvn_units(value)
            .parse::<i32>()
            .map_err(|_| GpError::InvalidOmmField)
    }
}

impl FromOmm for i64 {
    fn omm_default() -> Self {
        0
    }

    fn from_omm(_field: &str, value: &str) -> Result<Self, GpError> {
        strip_kvn_units(value)
            .parse::<i64>()
            .map_err(|_| GpError::InvalidOmmField)
    }
}

impl FromOmm for DateTime {
    fn omm_default() -> Self {
        DateTime::default()
    }

    fn from_omm(_field: &str, value: &str) -> Result<Self, GpError> {
        parse_omm_epoch(value)
    }
}

// ---------
// Constants
// ---------

/// Celestrak GP CSV column order
///
/// Header names written by [`to_omm_csv_string`] and [`to_omm_csv_file`],
/// matching Celestrak GP CSV.
///
/// # References
/// - [Celestrak GP Data Formats](https://celestrak.org/NORAD/documentation/gp-data-formats.php)
#[cfg(feature = "csv")]
const OMM_CSV_HEADERS: [&str; 17] = [
    "OBJECT_NAME",
    "OBJECT_ID",
    "EPOCH",
    "MEAN_MOTION",
    "ECCENTRICITY",
    "INCLINATION",
    "RA_OF_ASC_NODE",
    "ARG_OF_PERICENTER",
    "MEAN_ANOMALY",
    "EPHEMERIS_TYPE",
    "CLASSIFICATION_TYPE",
    "NORAD_CAT_ID",
    "ELEMENT_SET_NO",
    "REV_AT_EPOCH",
    "BSTAR",
    "MEAN_MOTION_DOT",
    "MEAN_MOTION_DDOT",
];

// ---------
// Functions
// ---------

/// Builds a [`Sgp4`] struct from the lines of a Two-Line Element (TLE) set.
///
/// Given the two required TLE lines (line 1 and line 2), and an optional
/// name line (line 0), this function parses the input into a [`Sgp4`] struct.
///
/// # Arguments
/// * `line1` - The first TLE data line (TLE line 1)
/// * `line2` - The second TLE data line (TLE line 2)
/// * `line0` - Optional name line (TLE line 0)
///
/// # Returns
/// * `Ok(Sgp4)` - Struct containing the parsed SGP4 parameters
/// * `Err(GpError)` - If a TLE line or field cannot be parsed, or SGP4 initialization fails
///
/// # Errors
/// * [`GpError::InvalidTleLine0`] - If the optional name line is empty or longer than 24 characters
/// * [`GpError::InvalidTleLine1`] - If line 1 is not 69 ASCII characters, does not start with `1 `, or a field cannot be parsed
/// * [`GpError::InvalidTleLine2`] - If line 2 is not 69 ASCII characters, does not start with `2 `, or a field cannot be parsed
/// * [`GpError::InvalidTleEpoch`] - If the epoch cannot be converted to a UTC datetime
/// * [`GpError::MismatchedTleCatalog`] - If line 1 and line 2 have different NORAD catalog numbers
/// * [`GpError::Sgp4`] - If SGP4 initialization fails
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::from_tle_lines;
///
/// // Define a 3-line TLE (optional name, then line 1 and line 2)
/// let line0 = "ISS (ZARYA)";
/// let line1 = "1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921";
/// let line2 = "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537";
///
/// // Parse the TLE lines into an SGP4 propagator
/// let sgp4 = from_tle_lines(line1, line2, Some(line0)).unwrap();
///
/// // Assert the catalog number and name
/// assert_eq!(sgp4.gp.satellite_catalog_number, 25544);
/// assert_eq!(sgp4.gp.common_name, "ISS (ZARYA)");
/// ```
///
/// # References
/// - [Celestrak TLE Format](https://celestrak.org/columns/v04n03/#FAQ01)
pub fn from_tle_lines(line1: &str, line2: &str, line0: Option<&str>) -> Result<Sgp4, GpError> {
    let mut gp = GenPerturbElementSet::default();

    // Extract the common name of the satellite from line 0
    if let Some(name_line) = line0 {
        if name_line.is_empty() || name_line.len() > 24 {
            return Err(GpError::InvalidTleLine0);
        }
        gp.common_name = name_line.to_string();
    }

    // Line 1 must be 69 ASCII characters, starting with '1 ', before field slices or checksum
    if line1.len() != 69 || !line1.is_ascii() || !line1.starts_with("1 ") {
        return Err(GpError::InvalidTleLine1);
    }

    // Line 2 must be 69 ASCII characters, starting with '2 ', before field slices or checksum
    if line2.len() != 69 || !line2.is_ascii() || !line2.starts_with("2 ") {
        return Err(GpError::InvalidTleLine2);
    }

    // Validate the TLE checksum. A mismatch is a warning, not an error, and is reported
    // through `tle_checksum_valid`
    gp.tle_checksum_valid = Some(tle_checksum(line1) && tle_checksum(line2));

    // Satellite catalog number from line 1
    gp.satellite_catalog_number =
        parse_tle_catalog(&line1[2..7]).ok_or(GpError::InvalidTleLine1)?;

    // Line 2 must carry the same NORAD catalog number
    let catalog2 = parse_tle_catalog(&line2[2..7]).ok_or(GpError::InvalidTleLine2)?;
    if catalog2 != gp.satellite_catalog_number {
        return Err(GpError::MismatchedTleCatalog);
    }

    // Classification
    gp.classification = line1[7..8]
        .trim()
        .parse::<char>()
        .map_err(|_| GpError::InvalidTleLine1)?;

    // International designator (COSPAR YYYY-NNNP)
    let intl_des = line1[9..17].trim();
    if intl_des.is_empty() {
        // Handle case where international designator is not present
        gp.international_designator = String::new();
    } else {
        // Expand two-digit launch year and insert the COSPAR dash
        let launch_year = intl_des
            .get(..2)
            .and_then(parse_tle_digits)
            .ok_or(GpError::InvalidTleLine1)?;
        gp.international_designator = format!("{}-{}", tle_full_year(launch_year), &intl_des[2..]);
    }

    // Epoch year (last two numbers)
    let yr_two_digit = parse_tle_digits(line1[18..20].trim()).ok_or(GpError::InvalidTleLine1)?;
    let epoch_year = tle_full_year(yr_two_digit);

    // Epoch day of year
    let epoch_day = parse_tle_float(&line1[20..32]).ok_or(GpError::InvalidTleLine1)?;

    // Epoch UTC datetime
    gp.epoch_datetime = dayofyr2utc(epoch_year, epoch_day).map_err(|_| GpError::InvalidTleEpoch)?;

    // 1st derivative of mean motion [revs/day^2]
    gp.first_derivative_of_mean_motion_rev_per_day2 = parse_tle_float(&line1[33..43])
        .map(|v| v * 2.0)
        .filter(|v| v.is_finite())
        .ok_or(GpError::InvalidTleLine1)?;

    // 2nd derivative of mean motion [revs/days^3]
    gp.second_derivative_of_mean_motion_rev_per_day3 =
        parse_tle_exp_field(&line1[44..52]).ok_or(GpError::InvalidTleLine1)? * 6.0;

    // B* [1/Earth Radii]
    gp.bstar = parse_tle_exp_field(&line1[53..61]).ok_or(GpError::InvalidTleLine1)?;

    // Ephemeris type
    if line1[62..63].trim().is_empty() {
        // Handle case where ephemeris type is not present
        gp.ephemeris_type = 0;
    } else {
        gp.ephemeris_type = line1[62..63]
            .parse()
            .map_err(|_| GpError::InvalidTleLine1)?;
    }

    // Element set number
    gp.element_set_number =
        parse_tle_digits(line1[64..68].trim()).ok_or(GpError::InvalidTleLine1)?;

    // Inclination [degs]
    gp.inclination_deg = parse_tle_float(&line2[8..16]).ok_or(GpError::InvalidTleLine2)?;

    // Right ascension of ascending node [degs]
    gp.right_ascension_of_ascending_node_deg =
        parse_tle_float(&line2[17..25]).ok_or(GpError::InvalidTleLine2)?;

    // Eccentricity, with the decimal point assumed
    gp.eccentricity = parse_tle_implied_decimal(&line2[26..33]).ok_or(GpError::InvalidTleLine2)?;

    // Argument of perigee [degs]
    gp.argument_of_perigee_deg = parse_tle_float(&line2[34..42]).ok_or(GpError::InvalidTleLine2)?;

    // Mean anomaly [degs]
    gp.mean_anomaly_deg = parse_tle_float(&line2[43..51]).ok_or(GpError::InvalidTleLine2)?;

    // Mean motion [revs/day]
    gp.mean_motion_rev_per_day = parse_tle_float(&line2[52..63]).ok_or(GpError::InvalidTleLine2)?;

    // Revolution number at epoch
    gp.revolution_number_at_epoch = parse_tle_digits(line2[63..68].trim())
        .map(i64::from)
        .ok_or(GpError::InvalidTleLine2)?;

    init_sgp4(&gp, None).map_err(GpError::Sgp4)
}

/// Builds a vector of [`Sgp4`] structs from a string containing Two-Line Element (TLE) sets.
///
/// This function parses a string containing one or more TLEs in either
/// 2-line or 3-line (name + 2 lines) format and returns all successfully
/// parsed entries.
///
/// # Arguments
/// * `tle_string` - A string containing one or more Two-Line Element (TLE) sets
///
/// # Returns
/// * `Ok(Vec<Sgp4>)` - All successfully parsed SGP4 parameters
/// * `Err(GpError)` - If a TLE in the string cannot be parsed or SGP4 initialization fails
///
/// # Errors
/// * [`GpError::InvalidTleLine0`] - If an optional name line is empty or longer than 24 characters
/// * [`GpError::InvalidTleLine1`] - If a line 1 is not 69 characters or a field cannot be parsed
/// * [`GpError::InvalidTleLine2`] - If a line 2 is not 69 characters or a field cannot be parsed
/// * [`GpError::InvalidTleEpoch`] - If an epoch cannot be converted to a UTC datetime
/// * [`GpError::MismatchedTleCatalog`] - If a TLE has different NORAD catalog numbers on line 1 and line 2
/// * [`GpError::Sgp4`] - If SGP4 initialization fails
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::from_tle_string;
///
/// // Define one or more 2-line or 3-line TLEs, separated by newlines
/// let tle = "\
/// ISS (ZARYA)
/// 1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
/// 2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537
/// ";
///
/// // Parse the TLE string into SGP4 propagators
/// let sgp4s = from_tle_string(tle).unwrap();
///
/// // Assert the catalog number and name
/// assert_eq!(sgp4s.len(), 1);
/// assert_eq!(sgp4s[0].gp.satellite_catalog_number, 25544);
/// assert_eq!(sgp4s[0].gp.common_name, "ISS (ZARYA)");
/// ```
///
/// # References
/// - [Celestrak TLE Format](https://celestrak.org/columns/v04n03/#FAQ01)
pub fn from_tle_string(tle_string: &str) -> Result<Vec<Sgp4>, GpError> {
    let lines: Vec<&str> = tle_string
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty())
        .collect();

    let mut sgp4s = Vec::new();
    let mut i = 0;

    while i < lines.len() {
        // A 2-line entry is a '1' line followed by a '2' line. Testing that pair
        // first keeps a name such as 1KUNS-PF from being read as line 1
        if i + 1 < lines.len() && lines[i].starts_with('1') && lines[i + 1].starts_with('2') {
            sgp4s.push(from_tle_lines(lines[i], lines[i + 1], None)?);
            i += 2;
        } else if i + 2 < lines.len()
            && lines[i + 1].starts_with('1')
            && lines[i + 2].starts_with('2')
        {
            sgp4s.push(from_tle_lines(lines[i + 1], lines[i + 2], Some(lines[i]))?);
            i += 3;
        } else {
            i += 1;
        }
    }
    Ok(sgp4s)
}

/// Builds a vector of [`Sgp4`] structs from a file containing Two-Line Element (TLE) sets.
///
/// This function parses a file containing one or more TLEs in either
/// 2-line or 3-line (name + 2 lines) format and returns all successfully
/// parsed entries.
///
/// # Arguments
/// * `file_path` - A path to a file containing one or more Two-Line Element (TLE) sets
///
/// # Returns
/// * `Ok(Vec<Sgp4>)` - All successfully parsed SGP4 structs
/// * `Err(GpError)` - If the file cannot be read, a TLE cannot be parsed, or SGP4 initialization fails
///
/// # Errors
/// * [`GpError::Io`] - If the file cannot be read
/// * [`GpError::InvalidTleLine0`] - If an optional name line is empty or longer than 24 characters
/// * [`GpError::InvalidTleLine1`] - If a line 1 is not 69 characters or a field cannot be parsed
/// * [`GpError::InvalidTleLine2`] - If a line 2 is not 69 characters or a field cannot be parsed
/// * [`GpError::InvalidTleEpoch`] - If an epoch cannot be converted to a UTC datetime
/// * [`GpError::MismatchedTleCatalog`] - If a TLE has different NORAD catalog numbers on line 1 and line 2
/// * [`GpError::Sgp4`] - If SGP4 initialization fails
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::from_tle_file;
///
/// // Define a 3-line TLE
/// let tle = "\
/// ISS (ZARYA)
/// 1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
/// 2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537
/// ";
///
/// // Write the TLE to a temporary file
/// let path = std::env::temp_dir().join("mako_sgp4_from_tle_file.tle");
/// std::fs::write(&path, tle).unwrap();
///
/// // Parse the TLE file into SGP4 propagators
/// let sgp4s = from_tle_file(path.to_str().unwrap()).unwrap();
///
/// // Remove the temporary file
/// let _ = std::fs::remove_file(&path);
///
/// // Assert the catalog number and name
/// assert_eq!(sgp4s.len(), 1);
/// assert_eq!(sgp4s[0].gp.satellite_catalog_number, 25544);
/// assert_eq!(sgp4s[0].gp.common_name, "ISS (ZARYA)");
/// ```
///
/// # References
/// - [Celestrak TLE Format](https://celestrak.org/columns/v04n03/#FAQ01)
#[cfg(feature = "std")]
pub fn from_tle_file(file_path: &str) -> Result<Vec<Sgp4>, GpError> {
    let tle_string = fs::read_to_string(file_path).map_err(|err| GpError::Io(err.to_string()))?;

    from_tle_string(&tle_string)
}

/// Calculate the checksum of the Two-Line Element (TLE) line.
///
/// Given a TLE line, calculate the checksum of that line. Follow the following rules:
/// - Ignore alpha characters
/// - Sum digits 0-9 as integer values
/// - '-' is treated as 1
/// - Return checksum % 10
///
/// # Arguments
/// * `line` - The TLE line to calculate the checksum of
///
/// # Returns
/// * `checksum` - The checksum of the TLE line (integer 0-9)
fn calc_checksum(line: &str) -> i32 {
    let mut checksum = 0;

    for c in line.chars().take(68) {
        match c {
            '0'..='9' => checksum += (c as u8 - b'0') as i32,
            '-' => checksum += 1,
            _ => {}
        }
    }

    checksum %= 10;

    checksum
}

/// Check if the TLE line has been corrupted by running a checksum test.
///
/// Given a TLE line, check if the checksum of that line is valid.
///
/// # Arguments
/// * `line` - The TLE line to check the checksum of
///
/// # Returns
/// * `bool` - True if the checksum of the line is valid, false if otherwise
fn tle_checksum(line: &str) -> bool {
    // The checksum digit is the 69th character
    if line.len() < 69 {
        return false;
    }

    let Ok(digit) = line[68..69].parse::<i32>() else {
        return false;
    };
    calc_checksum(line) == digit
}

/// Convert a two-digit TLE year to a four-digit Gregorian year.
///
/// TLE years follow the convention that 57-99 map to 1957-1999 and 00-56 map
/// to 2000-2056, matching the original SGP4 epoch encoding.
///
/// # Arguments
/// * `two_digit_year` - Year modulo 100 as stored in a TLE
///
/// # Returns
/// * Four-digit year in the range 1957-2056
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::from_tle_lines;
///
/// // Two-digit TLE year 08 maps to 2008 (00-56 -> 2000-2056)
/// let tle_line1 = "1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921";
/// let tle_line2 = "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537";
/// let sgp4 = from_tle_lines(tle_line1, tle_line2, None).unwrap();
///
/// // Assert the epoch year is the four-digit Gregorian year
/// assert_eq!(sgp4.gp.epoch_datetime.year, 2008);
/// ```
fn tle_full_year(two_digit_year: i32) -> i32 {
    if two_digit_year < 57 {
        2000 + two_digit_year
    } else {
        1900 + two_digit_year
    }
}

/// Parse a TLE NORAD catalog field (numeric or Alpha-5).
///
/// # Arguments
/// * `field` - Five-character catalog substring from TLE line 1 or line 2
///
/// # Returns
/// * `Some(n)` - The catalog number
/// * `None` - If the field is empty or not a valid catalog number
fn parse_tle_catalog(field: &str) -> Option<i32> {
    let catalog = field.trim();
    let first_char = catalog.chars().next()?;
    if first_char.is_ascii_digit() {
        // This is a classic numeric catalog number
        parse_tle_digits(catalog)
    } else if first_char.is_ascii_alphabetic() {
        // This is an Alpha-5 catalog number: a letter and exactly four digits
        let alpha = alpha5_digit(first_char)?;
        let rest = &catalog[1..];
        if rest.len() != 4 {
            return None;
        }
        Some(alpha * 10000 + parse_tle_digits(rest)?)
    } else {
        None
    }
}

/// Parse a TLE field of decimal digits only
///
/// Rejects signs, spaces and anything else that `str::parse` would accept,
/// so a field such as `-5` cannot stand in for a two-digit year.
///
/// # Arguments
/// * `field` - The trimmed field text
///
/// # Returns
/// * `Some(n)` - The field value
/// * `None` - If the field is empty, holds a non-digit, or overflows
fn parse_tle_digits(field: &str) -> Option<i32> {
    if field.is_empty() || !field.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    field.parse().ok()
}

/// Parse a TLE decimal field as a finite number
///
/// # Arguments
/// * `field` - The field text, possibly padded with spaces
///
/// # Returns
/// * `Some(value)` - The field value
/// * `None` - If the field does not parse or is NaN or infinite
fn parse_tle_float(field: &str) -> Option<f64> {
    field.trim().parse::<f64>().ok().filter(|v| v.is_finite())
}

/// Parse a TLE field with an assumed leading decimal point
///
/// Spaces count as zeros, as in python-sgp4, so ` 1234` is 0.01234 and the
/// digits keep their column positions.
///
/// # Arguments
/// * `field` - The digit columns, for example `0006703` for 0.0006703
///
/// # Returns
/// * `Some(value)` - The value in 0 to 1
/// * `None` - If a column holds anything other than a digit or space
fn parse_tle_implied_decimal(field: &str) -> Option<f64> {
    if !field.bytes().all(|b| b.is_ascii_digit() || b == b' ') {
        return None;
    }
    format!("0.{}", field.replace(' ', "0")).parse().ok()
}

/// Parse a TLE exponential field (second derivative of mean motion or BSTAR)
///
/// The 8 columns are a sign, five digits after an assumed decimal point, an
/// exponent sign and one exponent digit, so `-11606-4` is -0.11606e-4. A sign
/// column holds a space, `+` or `-`.
///
/// # Arguments
/// * `field` - The 8-column field
///
/// # Returns
/// * `Some(value)` - The field value
/// * `None` - If a column holds an unexpected character
fn parse_tle_exp_field(field: &str) -> Option<f64> {
    let sign_of = |b: u8| match b {
        b' ' | b'+' => Some(1),
        b'-' => Some(-1),
        _ => None,
    };
    let bytes = field.as_bytes();
    if bytes.len() != 8 || !bytes[7].is_ascii_digit() {
        return None;
    }
    let mantissa = parse_tle_implied_decimal(&field[1..6])?;
    let exponent = sign_of(bytes[6])? * i32::from(bytes[7] - b'0');
    Some(f64::from(sign_of(bytes[0])?) * mantissa * powi(10.0, exponent))
}

/// Converts an Alpha-5 digit to an integer
///
/// Given a character, map it to the corresponding integer value as defined in the Alpha-5 standard.
///
/// # Arguments
/// * `c` - The character to convert
///
/// # Returns
/// * `Some(i)` - The integer value of the character
/// * `None` - If the character is not a valid Alpha-5 digit
///
/// # References
/// - [Alpha-5 Standard](https://www.space-track.org/documentation#tle-alpha5)
fn alpha5_digit(c: char) -> Option<i32> {
    let c_upper = c.to_ascii_uppercase();

    match c_upper {
        'A'..='H' => Some((c_upper as i32) - ('A' as i32) + 10),
        'J'..='N' => Some((c_upper as i32) - ('J' as i32) + 18),
        'P'..='Z' => Some((c_upper as i32) - ('P' as i32) + 23),
        _ => None, // Standard skips 'I' and 'O'
    }
}

/// Converts an integer to an Alpha-5 digit
///
/// Inverse of [`alpha5_digit`]. Integers 10-17 map to A-H, 18-22 to J-N,
/// and 23-33 to P-Z. The letters I and O are skipped.
///
/// # Arguments
/// * `digit` - The integer value to convert
///
/// # Returns
/// * `Some(c)` - The Alpha-5 character
/// * `None` - If the integer is outside 10-33 or would map to I or O
///
/// # References
/// - [Alpha-5 Standard](https://www.space-track.org/documentation#tle-alpha5)
fn alpha5_letter(digit: i32) -> Option<char> {
    match digit {
        10..=17 => Some((b'A' + (digit as u8 - 10)) as char),
        18..=22 => Some((b'J' + (digit as u8 - 18)) as char),
        23..=33 => Some((b'P' + (digit as u8 - 23)) as char),
        _ => None, // Standard skips 'I' and 'O'
    }
}

/// Format a NORAD catalog number for a TLE
///
/// Numbers below 100000 are written as a 5-character right-justified
/// field. Numbers 100000-339999 use Alpha-5 encoding.
///
/// # Arguments
/// * `catalog` - The NORAD catalog number
///
/// # Returns
/// * `Ok(String)` - A 5-character catalog field
/// * `Err(GpError)` - If the catalog number cannot be written as a TLE field
///
/// # Errors
/// * [`GpError::InvalidTLECatalogNumber`] - If the catalog number is negative or greater than 339999
///
/// # References
/// - [Alpha-5 Standard](https://www.space-track.org/documentation#tle-alpha5)
fn format_tle_catalog_number(catalog: i32) -> Result<String, GpError> {
    // Reject negative catalog numbers
    if catalog < 0 {
        return Err(GpError::InvalidTLECatalogNumber);
    }

    if catalog < 100000 {
        // This is a classic numeric catalog number
        return Ok(format!("{:>5}", catalog));
    }

    // This is an Alpha-5 catalog number
    let first = catalog / 10000;
    let rest = catalog % 10000;
    let Some(letter) = alpha5_letter(first) else {
        return Err(GpError::InvalidTLECatalogNumber);
    };
    Ok(format!("{}{:04}", letter, rest))
}

/// Format an international designator for a TLE
///
/// Converts YYYY-NNNP form back to the 8-character TLE field YYNNNPPP.
/// Missing designators are written as eight spaces. The TLE field allows
/// a 3-digit launch number and a 3-character piece; longer values stored
/// on the GP cannot be written as a TLE.
///
/// # Arguments
/// * `intl` - The international designator stored on the GP
///
/// # Returns
/// * `Ok(String)` - An 8-character international designator field
/// * `Err(GpError)` - If the designator cannot be written as a TLE field
///
/// # Errors
/// * [`GpError::InvalidTLEInternationalDesignator`] - If the year is not a number, the launch number or piece exceeds 3 characters, or the designator is not printable ASCII
fn format_tle_intl_des(intl: &str) -> Result<String, GpError> {
    let intl = intl.trim();
    if intl.is_empty() {
        // Handle case where international designator is not present
        return Ok("        ".to_string());
    }

    // TLE fields are ASCII; lengths below are counted in bytes
    if !intl.chars().all(|c| c.is_ascii_graphic()) {
        return Err(GpError::InvalidTLEInternationalDesignator);
    }

    // Collapse YYYY-NNNP back to the two-digit TLE year plus the launch piece
    let field = if let Some((year_str, rest)) = intl.split_once('-') {
        // TLE allows 3 launch-number digits and 3 piece characters
        let launch_len = rest.bytes().take_while(u8::is_ascii_digit).count();
        let part_code = &rest[launch_len..];
        if launch_len > 3 || part_code.len() > 3 {
            return Err(GpError::InvalidTLEInternationalDesignator);
        }

        let year = year_str
            .parse::<i32>()
            .map_err(|_| GpError::InvalidTLEInternationalDesignator)?;
        let yy = ((year % 100) + 100) % 100;
        format!("{:02}{}", yy, rest)
    } else if intl.len() > 8 {
        return Err(GpError::InvalidTLEInternationalDesignator);
    } else {
        intl.to_string()
    };

    // TLE international designator field is 8 characters, left-justified
    Ok(format!("{:<8}", field))
}

/// Format a TLE epoch from a UTC datetime
///
/// Writes YYDDD.DDDDDDDD: two-digit year and day of year with eight
/// fractional digits. The epoch is first rounded to that 1e-8 day grid, so a
/// time just before midnight or inside a leap second moves to the next day.
///
/// # Arguments
/// * `epoch` - The epoch datetime
///
/// # Returns
/// * `Ok(String)` - A 14-character TLE epoch field
/// * `Err(GpError)` - If the datetime cannot be written as a TLE epoch
///
/// # Errors
/// * [`GpError::InvalidTLEDateTime`] - If the calendar date or time of day is invalid, or the rounded year is before 1957 or after 2056
fn format_tle_epoch(epoch: &DateTime) -> Result<String, GpError> {
    // Round onto the TLE grid, so the written day of year always parses back
    validate_datetime(epoch).map_err(|_| GpError::InvalidTLEDateTime)?;
    let rounded = round_to_tle_epoch(epoch).ok_or(GpError::InvalidTLEDateTime)?;

    // TLE two-digit years cover 1957-2056
    if !(1957..=2056).contains(&rounded.year) {
        return Err(GpError::InvalidTLEDateTime);
    }
    let two_digit_year = rounded.year % 100;

    // Sum complete months to get the integer day of year
    let day_int: i32 = rounded.day
        + (1..rounded.month)
            .map(|m| days_in_month(rounded.year, m))
            .sum::<i32>();

    // The rounded time of day is a whole number of 1e-8 day ticks
    let micros_of_day = (rounded.hour as i64 * 3600 + rounded.minute as i64 * 60) * 1_000_000
        + round(rounded.second * 1e6) as i64;
    let ticks = micros_of_day / TLE_TICK_MICROS;

    Ok(format!("{:02}{:03}.{:08}", two_digit_year, day_int, ticks))
}

/// Format the TLE-printed first derivative of mean motion
///
/// Writes the 10-character field as a signed decimal without a leading
/// zero, for example `-.00002182` or ` .00000234`.
///
/// # Arguments
/// * `value` - The TLE-printed first derivative (stored value divided by 2) \[revs/day^2\]
///
/// # Returns
/// * A 10-character mean-motion-dot field
fn format_tle_ndot(value: f64) -> String {
    // Eight digits after the implied 0. prefix
    let mut digits = round(abs(value) * 1e8) as i64;
    if digits > 99999999 {
        digits = 99999999;
    }

    // Negative values use '-', positive values use a leading space
    if value < 0.0 && digits != 0 {
        return format!("-.{:08}", digits);
    }
    format!(" .{:08}", digits)
}

/// Format a TLE exponential field (second derivative of mean motion or BSTAR)
///
/// Writes the 8-character assumed-decimal form, for example `-11606-4`
/// meaning -0.11606 times 10 to the -4. Zero is written as ` 00000+0`.
///
/// # Arguments
/// * `value` - The TLE-printed value
///
/// # Returns
/// * An 8-character TLE exponential field
fn format_tle_exp(value: f64) -> String {
    if !value.is_finite() || value == 0.0 {
        return " 00000+0".to_string();
    }

    let sign = if value < 0.0 { '-' } else { ' ' };
    let magnitude = abs(value);

    // Mantissa in [0.1, 1) so the five digits sit after an implied decimal.
    // Clamp the exponent first so the power of ten cannot overflow or underflow
    let mut exp = floor(log10(magnitude)) as i32 + 1;
    if exp > 10 {
        return format!("{}99999+9", sign);
    } else if exp < -10 {
        return " 00000+0".to_string();
    }
    let mantissa = magnitude / powi(10f64, exp);
    let mut digits = round(mantissa * 100000.0) as i32;

    if digits >= 100000 {
        digits = 10000;
        exp += 1;
    }
    if digits == 0 {
        return " 00000+0".to_string();
    }

    // TLE exponent is a single digit
    if exp > 9 {
        exp = 9;
        digits = 99999;
    } else if exp < -9 {
        return " 00000+0".to_string();
    }

    let exp_sign = if exp >= 0 { '+' } else { '-' };
    format!("{}{:05}{}{}", sign, digits, exp_sign, exp.abs())
}

/// Format eccentricity for a TLE
///
/// Writes seven digits with the decimal point assumed. For example,
/// 0.0006703 becomes `0006703`.
///
/// # Arguments
/// * `eccentricity` - Orbital eccentricity
///
/// # Returns
/// * A 7-character eccentricity field
fn format_tle_eccentricity(eccentricity: f64) -> String {
    // Seven digits after the implied 0. prefix
    let mut digits = round(abs(eccentricity) * 1e7) as i64;
    digits = digits.clamp(0, 9999999);
    format!("{:07}", digits)
}

/// Append a TLE checksum digit to a 68-character line
///
/// Computes the checksum of the first 68 characters with [`calc_checksum`]
/// and appends it so the returned line is 69 characters.
///
/// # Arguments
/// * `line68` - The first 68 characters of a TLE data line
///
/// # Returns
/// * `Ok(String)` - A 69-character TLE line including checksum
/// * `Err(GpError)` - If `line68` is not exactly 68 characters
///
/// # Errors
/// * [`GpError::InvalidTLELine`] - If `line68` is not exactly 68 characters
fn tle_line_with_checksum(line68: &str) -> Result<String, GpError> {
    if line68.len() != 68 {
        return Err(GpError::InvalidTLELine);
    }

    // Append checksum as the 69th character
    Ok(format!("{}{}", line68, calc_checksum(line68)))
}

/// Build TLE line 1 from a general perturbation element set
///
/// MEAN_MOTION_DOT and MEAN_MOTION_DDOT are written as the TLE-printed
/// values (stored derivatives divided by 2 and 6).
///
/// # Arguments
/// * `gp` - The element set to serialize
///
/// # Returns
/// * `Ok(String)` - TLE line 1, including checksum
/// * `Err(GpError)` - If a TLE field cannot be written
fn format_tle_line1(gp: &GenPerturbElementSet) -> Result<String, GpError> {
    // Line 1
    // Satellite catalog number
    let catalog = format_tle_catalog_number(gp.satellite_catalog_number)?;

    // Classification
    if !gp.classification.is_ascii_graphic() {
        return Err(GpError::InvalidClassification);
    }
    let classification = gp.classification;

    // International designator
    let intl_des = format_tle_intl_des(&gp.international_designator)?;

    // Epoch year and day of year
    let epoch = format_tle_epoch(&gp.epoch_datetime)?;

    // 1st derivative of mean motion (TLE prints the stored value divided by 2)
    let ndot = format_tle_ndot(gp.first_derivative_of_mean_motion_rev_per_day2 / 2.0);

    // 2nd derivative of mean motion (TLE prints the stored value divided by 6)
    let nddot = format_tle_exp(gp.second_derivative_of_mean_motion_rev_per_day3 / 6.0);

    // BSTAR drag term
    let bstar = format_tle_exp(gp.bstar);

    // Ephemeris type
    let ephem_type = if (0..=9).contains(&gp.ephemeris_type) {
        gp.ephemeris_type
    } else {
        0
    };

    // Element set number (4 digits)
    let elset = gp.element_set_number.rem_euclid(10000);

    let line68 = format!(
        "1 {}{} {} {} {} {} {} {} {:>4}",
        catalog, classification, intl_des, epoch, ndot, nddot, bstar, ephem_type, elset
    );
    tle_line_with_checksum(&line68)
}

/// Build TLE line 2 from a general perturbation element set
///
/// Writes inclination, RAAN, eccentricity, argument of perigee, mean
/// anomaly, mean motion, and revolution number in TLE column layout.
///
/// # Arguments
/// * `gp` - The element set to serialize
///
/// # Returns
/// * `Ok(String)` - TLE line 2, including checksum
/// * `Err(GpError)` - If a TLE field cannot be written
fn format_tle_line2(gp: &GenPerturbElementSet) -> Result<String, GpError> {
    // Line 2
    // Satellite catalog number
    let catalog = format_tle_catalog_number(gp.satellite_catalog_number)?;

    // Inclination [degs]
    let inclination = format!("{:8.4}", gp.inclination_deg);

    // Right ascension of ascending node [degs]
    let right_ascension_of_ascending_node =
        format!("{:8.4}", gp.right_ascension_of_ascending_node_deg);

    // Eccentricity (decimal point assumed)
    let ecc = format_tle_eccentricity(gp.eccentricity);

    // Argument of perigee [degs]
    let argument_of_perigee = format!("{:8.4}", gp.argument_of_perigee_deg);

    // Mean anomaly [degs]
    let mean_anomaly = format!("{:8.4}", gp.mean_anomaly_deg);

    // Mean motion [revs/day]
    let mean_motion = format!("{:11.8}", gp.mean_motion_rev_per_day);

    // Revolution number at epoch (5 digits)
    let rev = format!("{:>5}", gp.revolution_number_at_epoch.rem_euclid(100000));

    let line68 = format!(
        "2 {} {} {} {} {} {} {}{}",
        catalog,
        inclination,
        right_ascension_of_ascending_node,
        ecc,
        argument_of_perigee,
        mean_anomaly,
        mean_motion,
        rev
    );
    tle_line_with_checksum(&line68)
}

/// Check that every floating-point GP field is finite before writing it
///
/// # Arguments
/// * `gp` - The element set to check
///
/// # Returns
/// * `Ok(())` - If every floating-point field is finite
/// * `Err(GpError)` - If a field is NaN or infinite
///
/// # Errors
/// * [`GpError::NonFiniteValue`] - If a floating-point field is NaN or infinite
fn check_gp_finite(gp: &GenPerturbElementSet) -> Result<(), GpError> {
    let values = [
        gp.first_derivative_of_mean_motion_rev_per_day2,
        gp.second_derivative_of_mean_motion_rev_per_day3,
        gp.bstar,
        gp.inclination_deg,
        gp.right_ascension_of_ascending_node_deg,
        gp.eccentricity,
        gp.argument_of_perigee_deg,
        gp.mean_anomaly_deg,
        gp.mean_motion_rev_per_day,
    ];
    if values.iter().all(|value| value.is_finite()) {
        Ok(())
    } else {
        Err(GpError::NonFiniteValue)
    }
}

/// Build one TLE from a general perturbation element set
///
/// A name line (line 0) is written when [`GenPerturbElementSet::common_name`]
/// is non-empty. Names must be printable ASCII, and names longer than 24
/// characters are truncated. MEAN_MOTION
/// derivatives are written as the TLE-printed values (stored derivatives
/// divided by 2 and 6).
///
/// # Arguments
/// * `gp` - The element set to serialize
///
/// # Returns
/// * `Ok(String)` - One TLE in 2-line or 3-line format, including a trailing newline
/// * `Err(GpError)` - If a TLE field cannot be written
fn gp_to_tle(gp: &GenPerturbElementSet) -> Result<String, GpError> {
    check_gp_finite(gp)?;
    let mut tle = String::new();

    // Optional name line (TLE line 0), which must be printable ASCII
    let name = gp.common_name.trim();
    if !name.chars().all(|c| (' '..='~').contains(&c)) {
        return Err(GpError::InvalidTLEName);
    }
    if !name.is_empty() {
        let mut name = name.to_string();
        if name.len() > 24 {
            name.truncate(24);
        }
        tle.push_str(&name);
        tle.push('\n');
    }

    // TLE line 1 and line 2
    tle.push_str(&format_tle_line1(gp)?);
    tle.push('\n');
    tle.push_str(&format_tle_line2(gp)?);
    tle.push('\n');
    Ok(tle)
}

/// Builds a Two-Line Element (TLE) string from a slice of [`Sgp4`] structs.
///
/// Each element set is written as a 2-line TLE, or a 3-line TLE when a
/// common name is present. Catalog numbers of 100000 and above use
/// Alpha-5 encoding. MEAN_MOTION_DOT and MEAN_MOTION_DDOT are the
/// TLE-printed values (the stored derivatives divided by 2 and 6).
///
/// An empty slice produces an empty string.
///
/// # Arguments
/// * `sgp4s` - The SGP4 structs to export
///
/// # Returns
/// * `Ok(String)` - One or more TLEs
/// * `Err(GpError)` - If a TLE field cannot be written
///
/// # Errors
/// * [`GpError::NonFiniteValue`] - If a floating-point field is NaN or infinite
/// * [`GpError::InvalidTLEName`] - If a name contains a character that is not printable ASCII
/// * [`GpError::InvalidClassification`] - If a classification is not a printable ASCII character
/// * [`GpError::InvalidTLECatalogNumber`] - If a catalog number is negative or greater than 339999
/// * [`GpError::InvalidTLEDateTime`] - If an epoch calendar date or time of day is invalid, or its rounded year is before 1957 or after 2056
/// * [`GpError::InvalidTLEInternationalDesignator`] - If a designator year is not a number, a launch number or piece exceeds 3 characters, or a designator is not printable ASCII
/// * [`GpError::InvalidTLELine`] - If a formatted TLE data line is not 68 characters before the checksum
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::{from_tle_string, to_tle_string};
///
/// // Define a 3-line TLE
/// let tle = "\
/// ISS (ZARYA)
/// 1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
/// 2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537
/// ";
///
/// // Parse, export, and parse again
/// let sgp4s = from_tle_string(tle).unwrap();
/// let exported = to_tle_string(&sgp4s).unwrap();
/// let reparsed = from_tle_string(&exported).unwrap();
///
/// // Assert the round-trip catalog number and name
/// assert_eq!(reparsed.len(), 1);
/// assert_eq!(reparsed[0].gp.satellite_catalog_number, 25544);
/// assert_eq!(reparsed[0].gp.common_name, "ISS (ZARYA)");
/// ```
///
/// # References
/// - [Celestrak TLE Format](https://celestrak.org/columns/v04n03/#FAQ01)
/// - [Alpha-5 Standard](https://www.space-track.org/documentation#tle-alpha5)
pub fn to_tle_string(sgp4s: &[Sgp4]) -> Result<String, GpError> {
    let mut records = String::new();
    for sgp4 in sgp4s {
        records.push_str(&gp_to_tle(&sgp4.gp)?);
    }

    Ok(records)
}

/// Writes a Two-Line Element (TLE) file from a slice of [`Sgp4`] structs.
///
/// This function serializes the provided element sets with
/// [`to_tle_string`] and writes the result to `tle_file_path`.
///
/// # Arguments
/// * `sgp4s` - The SGP4 structs to export
/// * `tle_file_path` - Destination path for the TLE file
///
/// # Returns
/// * `Ok(())` - If the file was written
/// * `Err(GpError)` - If a TLE field cannot be written or the file cannot be written
///
/// # Errors
/// * [`GpError::NonFiniteValue`] - If a floating-point field is NaN or infinite
/// * [`GpError::InvalidTLEName`] - If a name contains a character that is not printable ASCII
/// * [`GpError::InvalidClassification`] - If a classification is not a printable ASCII character
/// * [`GpError::InvalidTLECatalogNumber`] - If a catalog number is negative or greater than 339999
/// * [`GpError::InvalidTLEDateTime`] - If an epoch calendar date or time of day is invalid, or its rounded year is before 1957 or after 2056
/// * [`GpError::InvalidTLEInternationalDesignator`] - If a designator year is not a number, a launch number or piece exceeds 3 characters, or a designator is not printable ASCII
/// * [`GpError::InvalidTLELine`] - If a formatted TLE data line is not 68 characters before the checksum
/// * [`GpError::Io`] - If the file cannot be written
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::{from_tle_file, from_tle_string, to_tle_file};
///
/// // Define a 3-line TLE and parse it
/// let tle = "\
/// ISS (ZARYA)
/// 1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
/// 2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537
/// ";
/// let sgp4s = from_tle_string(tle).unwrap();
///
/// // Write the element sets to a temporary TLE file
/// let path = std::env::temp_dir().join("mako_sgp4_to_tle_file.tle");
/// let path_str = path.to_str().unwrap();
/// to_tle_file(&sgp4s, path_str).unwrap();
///
/// // Parse the written file
/// let reparsed = from_tle_file(path_str).unwrap();
///
/// // Remove the temporary file
/// let _ = std::fs::remove_file(&path);
///
/// // Assert the round-trip catalog number and name
/// assert_eq!(reparsed.len(), 1);
/// assert_eq!(reparsed[0].gp.satellite_catalog_number, 25544);
/// assert_eq!(reparsed[0].gp.common_name, "ISS (ZARYA)");
/// ```
///
/// # References
/// - [Celestrak TLE Format](https://celestrak.org/columns/v04n03/#FAQ01)
/// - [Alpha-5 Standard](https://www.space-track.org/documentation#tle-alpha5)
#[cfg(feature = "std")]
pub fn to_tle_file(sgp4s: &[Sgp4], tle_file_path: &str) -> Result<(), GpError> {
    let tle_string = to_tle_string(sgp4s)?;
    fs::write(tle_file_path, tle_string).map_err(|err| GpError::Io(err.to_string()))?;
    Ok(())
}

/// Builds a [`Sgp4`] struct from the lines of a single OMM KVN record.
///
/// Given the key-value lines of one Orbit Mean-Elements Message, this function
/// parses the input into a [`GenPerturbElementSet`] and initializes SGP4,
/// matching [`from_tle_lines`]. Missing numeric fields default to 0 and missing
/// string fields default to an empty string.
///
/// # Arguments
/// * `lines` - The KVN key-value lines of one OMM record
///
/// # Returns
/// * `Ok(Sgp4)` - Struct containing the parsed SGP4 parameters
/// * `Err(GpError)` - If a field cannot be parsed or SGP4 initialization fails
///
/// # Errors
/// * [`GpError::InvalidOmmField`] - If a present field cannot be parsed as the requested type
/// * [`GpError::InvalidOmmEpoch`] - If EPOCH cannot be parsed as a UTC datetime
/// * [`GpError::Sgp4`] - If SGP4 initialization fails
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::from_omm_kvn_lines;
///
/// // Define one OMM record as key-value lines (missing fields use defaults)
/// let omm = "\
/// OBJECT_NAME    = 2026-106A
/// OBJECT_ID      = 2026-106A
/// EPOCH          = 2026-06-14T15:07:48.259488
/// MEAN_MOTION    = 15.11169557
/// ECCENTRICITY   = .00147468
/// INCLINATION    = 97.5103
/// RA_OF_ASC_NODE = 247.7605
/// ARG_OF_PERICENTER = 169.6213
/// MEAN_ANOMALY   = 190.5325
/// NORAD_CAT_ID   = 69097
/// BSTAR          = .39221734E-3
/// MEAN_MOTION_DOT = .6535E-4
/// MEAN_MOTION_DDOT = 0
/// ";
///
/// // Split the record into trimmed, non-empty lines
/// let lines: Vec<&str> = omm.lines().map(str::trim).filter(|l| !l.is_empty()).collect();
///
/// // Parse the OMM lines into an SGP4 propagator
/// let sgp4 = from_omm_kvn_lines(&lines).unwrap();
///
/// // Assert the catalog number and name
/// assert_eq!(sgp4.gp.satellite_catalog_number, 69097);
/// assert_eq!(sgp4.gp.common_name, "2026-106A");
/// ```
///
/// # References
/// - [CCSDS Orbit Data Messages Specification](https://ccsds.org/Pubs/502x0b3e1.pdf)
/// - [CCSDS XML Specification for Navigation Data Messages](https://ccsds.org/Pubs/505x0b3e2.pdf)
/// - [Celestrak GP Data Formats](https://celestrak.org/NORAD/documentation/gp-data-formats.php)
pub fn from_omm_kvn_lines(lines: &[&str]) -> Result<Sgp4, GpError> {
    sgp4_from_omm_lookup(|field| kvn_lookup(lines, field))
}

/// Builds a vector of [`Sgp4`] structs from a string containing Orbit Mean-Elements Message
/// (OMM) sets in CCSDS KVN (key-value notation) format.
///
/// This function parses a string containing one or more OMM records. A new record
/// starts at each CCSDS_OMM_VERS line. Each record is parsed by
/// [`from_omm_kvn_lines`].
///
/// # Arguments
/// * `omm_kvn_string` - A string containing one or more OMM records in KVN format
///
/// # Returns
/// * `Ok(Vec<Sgp4>)` - All successfully parsed SGP4 parameters
/// * `Err(GpError)` - If a field cannot be parsed or SGP4 initialization fails
///
/// # Errors
/// * [`GpError::InvalidOmmField`] - If a present field cannot be parsed as the requested type
/// * [`GpError::InvalidOmmEpoch`] - If EPOCH cannot be parsed as a UTC datetime
/// * [`GpError::Sgp4`] - If SGP4 initialization fails
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::from_omm_kvn_string;
///
/// // Define an OMM KVN record. Concatenated records start at each CCSDS_OMM_VERS line
/// let omm = "\
/// CCSDS_OMM_VERS = 2.0
/// OBJECT_NAME    = 2026-106A
/// OBJECT_ID      = 2026-106A
/// EPOCH          = 2026-06-14T15:07:48.259488
/// MEAN_MOTION    = 15.11169557
/// ECCENTRICITY   = .00147468
/// INCLINATION    = 97.5103
/// RA_OF_ASC_NODE = 247.7605
/// ARG_OF_PERICENTER = 169.6213
/// MEAN_ANOMALY   = 190.5325
/// EPHEMERIS_TYPE = 0
/// CLASSIFICATION_TYPE = U
/// NORAD_CAT_ID   = 69097
/// ELEMENT_SET_NO = 999
/// REV_AT_EPOCH   = 459
/// BSTAR          = .39221734E-3
/// MEAN_MOTION_DOT = .6535E-4
/// MEAN_MOTION_DDOT = 0
/// ";
///
/// // Parse the OMM string into SGP4 propagators
/// let sgp4s = from_omm_kvn_string(omm).unwrap();
///
/// // Assert the catalog number and name
/// assert_eq!(sgp4s.len(), 1);
/// assert_eq!(sgp4s[0].gp.satellite_catalog_number, 69097);
/// assert_eq!(sgp4s[0].gp.common_name, "2026-106A");
/// ```
///
/// # References
/// - [CCSDS Orbit Data Messages Specification](https://ccsds.org/Pubs/502x0b3e1.pdf)
/// - [CCSDS XML Specification for Navigation Data Messages](https://ccsds.org/Pubs/505x0b3e2.pdf)
/// - [Celestrak GP Data Formats](https://celestrak.org/NORAD/documentation/gp-data-formats.php)
pub fn from_omm_kvn_string(omm_kvn_string: &str) -> Result<Vec<Sgp4>, GpError> {
    // Split the string into individual OMM records
    let mut sgp4s = Vec::new();
    let mut current_lines: Vec<&str> = Vec::new();

    // Iterate through the lines, starting a new record at each CCSDS_OMM_VERS
    for line in omm_kvn_string.lines() {
        let trimmed = line.trim();

        // COMMENT lines carry no fields, and a leading one must not become its own record
        if trimmed.is_empty() || trimmed.to_ascii_uppercase().starts_with("COMMENT") {
            continue;
        }

        // A new CCSDS_OMM_VERS line starts the next concatenated record
        if trimmed.to_ascii_uppercase().starts_with("CCSDS_OMM_VERS") && !current_lines.is_empty() {
            let sgp4 = from_omm_kvn_lines(&current_lines)?;
            sgp4s.push(sgp4);
            current_lines.clear();
        }

        current_lines.push(trimmed);
    }

    // Parse the final record
    if !current_lines.is_empty() {
        let sgp4 = from_omm_kvn_lines(&current_lines)?;
        sgp4s.push(sgp4);
    }

    Ok(sgp4s)
}

/// Builds a vector of [`Sgp4`] structs from a file containing Orbit Mean-Elements Message
/// (OMM) sets in CCSDS KVN format.
///
/// This function parses a file containing one or more OMM records in KVN
/// format and returns all successfully parsed entries.
///
/// # Arguments
/// * `omm_kvn_file_path` - A path to a file containing one or more OMM records in KVN format
///
/// # Returns
/// * `Ok(Vec<Sgp4>)` - All successfully parsed SGP4 structs
/// * `Err(GpError)` - If the file cannot be read or an OMM cannot be parsed
///
/// # Errors
/// * [`GpError::Io`] - If the file cannot be read
/// * [`GpError::InvalidOmmField`] - If a present field cannot be parsed as the requested type
/// * [`GpError::InvalidOmmEpoch`] - If EPOCH cannot be parsed as a UTC datetime
/// * [`GpError::Sgp4`] - If SGP4 initialization fails
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::from_omm_kvn_file;
///
/// // Define an OMM KVN record
/// let omm = "\
/// CCSDS_OMM_VERS = 2.0
/// OBJECT_NAME    = 2026-106A
/// OBJECT_ID      = 2026-106A
/// EPOCH          = 2026-06-14T15:07:48.259488
/// MEAN_MOTION    = 15.11169557
/// ECCENTRICITY   = .00147468
/// INCLINATION    = 97.5103
/// RA_OF_ASC_NODE = 247.7605
/// ARG_OF_PERICENTER = 169.6213
/// MEAN_ANOMALY   = 190.5325
/// NORAD_CAT_ID   = 69097
/// BSTAR          = .39221734E-3
/// MEAN_MOTION_DOT = .6535E-4
/// MEAN_MOTION_DDOT = 0
/// ";
///
/// // Write the OMM to a temporary file
/// let path = std::env::temp_dir().join("mako_sgp4_from_omm_kvn_file.txt");
/// std::fs::write(&path, omm).unwrap();
///
/// // Parse the OMM file into SGP4 propagators
/// let sgp4s = from_omm_kvn_file(path.to_str().unwrap()).unwrap();
///
/// // Remove the temporary file
/// let _ = std::fs::remove_file(&path);
///
/// // Assert the catalog number and name
/// assert_eq!(sgp4s.len(), 1);
/// assert_eq!(sgp4s[0].gp.satellite_catalog_number, 69097);
/// assert_eq!(sgp4s[0].gp.common_name, "2026-106A");
/// ```
///
/// # References
/// - [CCSDS Orbit Data Messages Specification](https://ccsds.org/Pubs/502x0b3e1.pdf)
/// - [CCSDS XML Specification for Navigation Data Messages](https://ccsds.org/Pubs/505x0b3e2.pdf)
/// - [Celestrak GP Data Formats](https://celestrak.org/NORAD/documentation/gp-data-formats.php)
#[cfg(feature = "std")]
pub fn from_omm_kvn_file(omm_kvn_file_path: &str) -> Result<Vec<Sgp4>, GpError> {
    let omm_kvn_string =
        fs::read_to_string(omm_kvn_file_path).map_err(|err| GpError::Io(err.to_string()))?;

    from_omm_kvn_string(&omm_kvn_string)
}

/// Look up a KVN keyword and return the cleaned value, if present
///
/// # Arguments
/// * `lines` - The KVN lines of one OMM record
/// * `field` - The KVN keyword to look up
///
/// # Returns
/// * `Some(value)` - The cleaned field value
/// * `None` - If the field is not present
fn kvn_lookup(lines: &[&str], field: &str) -> Option<String> {
    for line in lines {
        let line = line.trim();

        // Skip empty lines and COMMENT lines
        if line.is_empty() || line.to_ascii_uppercase().starts_with("COMMENT") {
            continue;
        }

        let Some((keyword, value)) = line.split_once('=') else {
            continue;
        };
        if !keyword.trim().eq_ignore_ascii_case(field) {
            continue;
        }

        return Some(clean_kvn_value(value));
    }

    None
}

/// Convert an optional OMM field string into type T
///
/// Missing or empty values use the type default.
///
/// # Arguments
/// * `value` - The raw field text, if the keyword was present
/// * `field` - The OMM keyword name, used in parse error messages
///
/// # Returns
/// * `Ok(T)` - The parsed value as the requested type
/// * `Err(GpError)` - If a present field cannot be parsed
fn omm_typed_value<T: FromOmm>(value: Option<String>, field: &str) -> Result<T, GpError> {
    match value {
        Some(v) if !v.is_empty() => T::from_omm(field, &v),
        _ => Ok(T::omm_default()),
    }
}

/// Build an [`Sgp4`] struct from an OMM field lookup
///
/// Shared by KVN and XML parsers. Missing numeric fields default to 0 and
/// missing string fields default to an empty string. OMM MEAN_MOTION_DOT and
/// MEAN_MOTION_DDOT are the TLE-printed values (already divided by 2 and 6)
/// and are scaled so [`GenPerturbElementSet`] stores the true derivatives.
///
/// # Arguments
/// * `lookup` - Returns the text of one OMM keyword, if present
///
/// # Returns
/// * `Ok(Sgp4)` - Struct containing the parsed SGP4 parameters
/// * `Err(GpError)` - If a field cannot be parsed or SGP4 initialization fails
fn sgp4_from_omm_lookup<F>(lookup: F) -> Result<Sgp4, GpError>
where
    F: Fn(&str) -> Option<String>,
{
    let gp = GenPerturbElementSet {
        common_name: omm_typed_value(lookup("OBJECT_NAME"), "OBJECT_NAME")?,
        satellite_catalog_number: omm_typed_value(lookup("NORAD_CAT_ID"), "NORAD_CAT_ID")?,
        classification: omm_typed_value(lookup("CLASSIFICATION_TYPE"), "CLASSIFICATION_TYPE")?,
        international_designator: omm_typed_value(lookup("OBJECT_ID"), "OBJECT_ID")?,
        epoch_datetime: omm_typed_value(lookup("EPOCH"), "EPOCH")?,
        first_derivative_of_mean_motion_rev_per_day2: omm_typed_value::<f64>(
            lookup("MEAN_MOTION_DOT"),
            "MEAN_MOTION_DOT",
        )? * 2.0,
        second_derivative_of_mean_motion_rev_per_day3: omm_typed_value::<f64>(
            lookup("MEAN_MOTION_DDOT"),
            "MEAN_MOTION_DDOT",
        )? * 6.0,
        bstar: omm_typed_value(lookup("BSTAR"), "BSTAR")?,
        ephemeris_type: omm_typed_value(lookup("EPHEMERIS_TYPE"), "EPHEMERIS_TYPE")?,
        element_set_number: omm_typed_value(lookup("ELEMENT_SET_NO"), "ELEMENT_SET_NO")?,
        inclination_deg: omm_typed_value(lookup("INCLINATION"), "INCLINATION")?,
        right_ascension_of_ascending_node_deg: omm_typed_value(
            lookup("RA_OF_ASC_NODE"),
            "RA_OF_ASC_NODE",
        )?,
        eccentricity: omm_typed_value(lookup("ECCENTRICITY"), "ECCENTRICITY")?,
        argument_of_perigee_deg: omm_typed_value(lookup("ARG_OF_PERICENTER"), "ARG_OF_PERICENTER")?,
        mean_anomaly_deg: omm_typed_value(lookup("MEAN_ANOMALY"), "MEAN_ANOMALY")?,
        mean_motion_rev_per_day: omm_typed_value(lookup("MEAN_MOTION"), "MEAN_MOTION")?,
        revolution_number_at_epoch: omm_typed_value(lookup("REV_AT_EPOCH"), "REV_AT_EPOCH")?,
        tle_checksum_valid: None,
    };

    // A finite field can still overflow when scaled by 2 or 6
    if !gp.first_derivative_of_mean_motion_rev_per_day2.is_finite()
        || !gp.second_derivative_of_mean_motion_rev_per_day3.is_finite()
    {
        return Err(GpError::InvalidOmmField);
    }

    init_sgp4(&gp, None).map_err(GpError::Sgp4)
}

/// Clean a KVN value string
///
/// Trim whitespace and strip matching double quotes. Trailing units in square
/// brackets are left for the numeric parsers, so a name such as `NOAA 19 [+]`
/// keeps its brackets.
///
/// # Arguments
/// * `value` - The raw value text to the right of the equals sign
///
/// # Returns
/// * The cleaned value string
fn clean_kvn_value(value: &str) -> String {
    let mut v = value.trim();

    // Strip matching double quotes
    if v.len() >= 2 && v.starts_with('"') && v.ends_with('"') {
        v = &v[1..v.len() - 1];
        v = v.trim();
    }

    v.to_string()
}

/// Strip optional trailing KVN units from a numeric value
///
/// # Arguments
/// * `value` - A cleaned value, for example `15.5 [rev/day]`
///
/// # Returns
/// * The value without a trailing bracketed unit, for example `15.5`
fn strip_kvn_units(value: &str) -> &str {
    match value.rfind('[') {
        Some(idx) if value.ends_with(']') => value[..idx].trim(),
        _ => value,
    }
}

/// Format one CCSDS KVN keyword and value line
///
/// Keywords of 14 characters or fewer are padded so the equals sign aligns
/// with Celestrak OMM KVN files.
///
/// # Arguments
/// * `keyword` - The KVN keyword
/// * `value` - The KVN value
///
/// # Returns
/// * One `KEYWORD = VALUE` line
fn format_kvn_line(keyword: &str, value: &str) -> String {
    if keyword.len() >= 14 {
        format!("{} = {}", keyword, value)
    } else {
        format!("{:<14} = {}", keyword, value)
    }
}

/// Trim trailing zeros from a decimal string
///
/// # Arguments
/// * `value` - A decimal number already formatted as text
///
/// # Returns
/// * The number text without trailing fractional zeros
fn trim_decimal_zeros(value: &str) -> String {
    if !value.contains('.') {
        return value.to_string();
    }

    let trimmed = value.trim_end_matches('0');
    if trimmed.ends_with('.') {
        return trimmed.trim_end_matches('.').to_string();
    }
    trimmed.to_string()
}

/// Format an OMM decimal number
///
/// Rounds to 12 decimal places to suppress binary float noise, then drops
/// trailing zeros. Values between -1 and 1 keep their leading zero
/// (`0.###`). Zero, and anything that rounds to it, is written as `0`.
///
/// # Arguments
/// * `value` - The number to format
///
/// # Returns
/// * Decimal text suitable for a KVN, XML, or CSV value
fn format_omm_decimal(value: f64) -> String {
    // Exact decimal formatting rounds without scaling, so huge values cannot overflow
    let text = trim_decimal_zeros(&format!("{:.12}", value));
    if text == "-0" {
        return "0".to_string();
    }
    text
}

/// Format an OMM scientific-notation number
///
/// Writes a mantissa in [0.1, 1) with up to 10 significant digits and an
/// explicit exponent sign, for example `0.39221734E-3`. Digits come from
/// exact decimal formatting, so values of any magnitude round correctly.
/// Zero is written as `0`.
///
/// # Arguments
/// * `value` - The number to format
///
/// # Returns
/// * Scientific-notation text suitable for BSTAR, MEAN_MOTION_DOT, and
///   MEAN_MOTION_DDOT
fn format_omm_sci(value: f64) -> String {
    if value == 0.0 {
        return "0".to_string();
    }

    // Exact formatting with 10 significant digits, e.g. "3.922173400e-4"
    let sign = if value < 0.0 { "-" } else { "" };
    let text = format!("{:.9e}", abs(value));
    let (mantissa, exponent) = text.split_once('e').unwrap_or((text.as_str(), "0"));

    // Shift from a d.ddd mantissa to a 0.dddd mantissa
    let exponent = exponent.parse::<i32>().unwrap_or(0) + 1;
    let digits: String = mantissa.chars().filter(char::is_ascii_digit).collect();
    let digits = digits.trim_end_matches('0');
    let digits = if digits.is_empty() { "0" } else { digits };

    let exp_sign = if exponent >= 0 { "+" } else { "-" };
    format!("{sign}0.{digits}E{exp_sign}{}", exponent.unsigned_abs())
}

/// Format an OMM EPOCH string from a UTC datetime
///
/// Writes `YYYY-MM-DDTHH:MM:SS.ssssss` with six fractional-second digits.
/// Seconds are rounded to the microsecond, and a second that rounds up to 60
/// carries into the next minute. A leap second is written as second 60.
///
/// # Arguments
/// * `epoch` - The epoch datetime
///
/// # Returns
/// * `Ok(String)` - The EPOCH value in CCSDS calendar form
/// * `Err(GpError)` - If the epoch is not a valid datetime
///
/// # Errors
/// * [`GpError::InvalidOmmEpoch`] - If the calendar date or time of day is invalid
fn format_omm_epoch(epoch: &DateTime) -> Result<String, GpError> {
    validate_datetime(epoch).map_err(|_| GpError::InvalidOmmEpoch)?;
    let (rounded, micros) = round_to_microseconds(epoch).ok_or(GpError::InvalidOmmEpoch)?;

    Ok(format!(
        "{:04}-{:02}-{:02}T{:02}:{:02}:{:02}.{:06}",
        rounded.year,
        rounded.month,
        rounded.day,
        rounded.hour,
        rounded.minute,
        rounded.second as i64,
        micros
    ))
}

/// Format a classification character for OMM export
///
/// # Arguments
/// * `classification` - The GP classification character
///
/// # Returns
/// * `Ok(String)` - A single-character CLASSIFICATION_TYPE value
/// * `Err(GpError)` - If the classification is not printable ASCII
///
/// # Errors
/// * [`GpError::InvalidClassification`] - If the classification is not a printable ASCII character
fn format_omm_classification(classification: char) -> Result<String, GpError> {
    if !classification.is_ascii_graphic() {
        return Err(GpError::InvalidClassification);
    }
    Ok(classification.to_string())
}

/// Check that the OMM text fields contain no control characters
///
/// A line break in OBJECT_NAME or OBJECT_ID would split a KVN record and
/// could add a keyword, so every OMM writer rejects control characters.
///
/// # Arguments
/// * `gp` - The element set to check
///
/// # Returns
/// * `Ok(())` - If OBJECT_NAME and OBJECT_ID contain no control characters
/// * `Err(GpError)` - If either contains a control character
///
/// # Errors
/// * [`GpError::InvalidOmmText`] - If OBJECT_NAME or OBJECT_ID contains a control character
fn check_omm_text(gp: &GenPerturbElementSet) -> Result<(), GpError> {
    let fields = [
        gp.common_name.as_str(),
        gp.international_designator.as_str(),
    ];
    if fields
        .iter()
        .any(|field| field.chars().any(char::is_control))
    {
        return Err(GpError::InvalidOmmText);
    }
    Ok(())
}

/// Build one OMM KVN record from a general perturbation element set
///
/// Metadata that is not stored on [`GenPerturbElementSet`] is filled with
/// SGP4 defaults. MEAN_MOTION_DOT and MEAN_MOTION_DDOT are written as the
/// TLE-printed values (stored derivatives divided by 2 and 6).
///
/// # Arguments
/// * `gp` - The element set to serialize
///
/// # Returns
/// * `Ok(String)` - One OMM record in KVN format, including a trailing newline
/// * `Err(GpError)` - If a field cannot be written
///
/// # Errors
/// * [`GpError::NonFiniteValue`] - If a floating-point field is NaN or infinite
/// * [`GpError::InvalidOmmText`] - If OBJECT_NAME or OBJECT_ID contains a control character
/// * [`GpError::InvalidClassification`] - If a classification is not a printable ASCII character
/// * [`GpError::InvalidOmmEpoch`] - If the epoch is not a valid datetime
fn gp_to_omm_kvn(gp: &GenPerturbElementSet) -> Result<String, GpError> {
    check_gp_finite(gp)?;
    check_omm_text(gp)?;

    // OMM MEAN_MOTION_DOT and MEAN_MOTION_DDOT are the TLE-printed values
    let mean_motion_dot = gp.first_derivative_of_mean_motion_rev_per_day2 / 2.0;
    let mean_motion_ddot = gp.second_derivative_of_mean_motion_rev_per_day3 / 6.0;

    Ok(vec![
        // Header
        format_kvn_line("CCSDS_OMM_VERS", "2.0"),
        format_kvn_line("CREATION_DATE", ""),
        format_kvn_line("ORIGINATOR", ""),
        String::new(),
        // Metadata
        format_kvn_line("OBJECT_NAME", &gp.common_name),
        format_kvn_line("OBJECT_ID", &gp.international_designator),
        format_kvn_line("CENTER_NAME", "EARTH"),
        format_kvn_line("REF_FRAME", "TEME"),
        format_kvn_line("TIME_SYSTEM", "UTC"),
        format_kvn_line("MEAN_ELEMENT_THEORY", "SGP4"),
        String::new(),
        // Mean elements
        format_kvn_line("EPOCH", &format_omm_epoch(&gp.epoch_datetime)?),
        format_kvn_line(
            "MEAN_MOTION",
            &format_omm_decimal(gp.mean_motion_rev_per_day),
        ),
        format_kvn_line("ECCENTRICITY", &format_omm_decimal(gp.eccentricity)),
        format_kvn_line("INCLINATION", &format_omm_decimal(gp.inclination_deg)),
        format_kvn_line(
            "RA_OF_ASC_NODE",
            &format_omm_decimal(gp.right_ascension_of_ascending_node_deg),
        ),
        format_kvn_line(
            "ARG_OF_PERICENTER",
            &format_omm_decimal(gp.argument_of_perigee_deg),
        ),
        format_kvn_line("MEAN_ANOMALY", &format_omm_decimal(gp.mean_anomaly_deg)),
        String::new(),
        // TLE / SGP4 parameters
        format_kvn_line("EPHEMERIS_TYPE", &gp.ephemeris_type.to_string()),
        format_kvn_line(
            "CLASSIFICATION_TYPE",
            &format_omm_classification(gp.classification)?,
        ),
        format_kvn_line("NORAD_CAT_ID", &gp.satellite_catalog_number.to_string()),
        format_kvn_line("ELEMENT_SET_NO", &gp.element_set_number.to_string()),
        format_kvn_line("REV_AT_EPOCH", &gp.revolution_number_at_epoch.to_string()),
        format_kvn_line("BSTAR", &format_omm_sci(gp.bstar)),
        format_kvn_line("MEAN_MOTION_DOT", &format_omm_sci(mean_motion_dot)),
        format_kvn_line("MEAN_MOTION_DDOT", &format_omm_sci(mean_motion_ddot)),
        // Trailing newline so concatenated records split on CCSDS_OMM_VERS
        String::new(),
    ]
    .join("\n"))
}

/// Builds a CCSDS KVN OMM string from a slice of [`Sgp4`] structs.
///
/// Each element set is written as one OMM record starting with
/// `CCSDS_OMM_VERS`. Metadata fields that are not stored on
/// [`GenPerturbElementSet`] are filled with SGP4 defaults: Earth-centered,
/// TEME, UTC, and SGP4. CREATION_DATE and ORIGINATOR are left empty.
/// OMM MEAN_MOTION_DOT and MEAN_MOTION_DDOT are the TLE-printed values
/// (the stored derivatives divided by 2 and 6).
///
/// An empty slice produces an empty string.
///
/// # Arguments
/// * `sgp4s` - The SGP4 structs to export
///
/// # Returns
/// * `Ok(String)` - One or more OMM records in KVN format
/// * `Err(GpError)` - If a field cannot be written
///
/// # Errors
/// * [`GpError::NonFiniteValue`] - If a floating-point field is NaN or infinite
/// * [`GpError::InvalidOmmText`] - If OBJECT_NAME or OBJECT_ID contains a control character
/// * [`GpError::InvalidClassification`] - If a classification is not a printable ASCII character
/// * [`GpError::InvalidOmmEpoch`] - If an epoch calendar date or time of day is invalid
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::{from_omm_kvn_string, to_omm_kvn_string};
///
/// // Define an OMM KVN record
/// let omm = "\
/// CCSDS_OMM_VERS = 2.0
/// OBJECT_NAME    = 2026-106A
/// OBJECT_ID      = 2026-106A
/// EPOCH          = 2026-06-14T15:07:48.259488
/// MEAN_MOTION    = 15.11169557
/// ECCENTRICITY   = .00147468
/// INCLINATION    = 97.5103
/// RA_OF_ASC_NODE = 247.7605
/// ARG_OF_PERICENTER = 169.6213
/// MEAN_ANOMALY   = 190.5325
/// NORAD_CAT_ID   = 69097
/// BSTAR          = .39221734E-3
/// MEAN_MOTION_DOT = .6535E-4
/// MEAN_MOTION_DDOT = 0
/// ";
///
/// // Parse, export, and parse again
/// let sgp4s = from_omm_kvn_string(omm).unwrap();
/// let exported = to_omm_kvn_string(&sgp4s).unwrap();
/// let reparsed = from_omm_kvn_string(&exported).unwrap();
///
/// // Assert the round-trip catalog number and name
/// assert_eq!(reparsed.len(), 1);
/// assert_eq!(reparsed[0].gp.satellite_catalog_number, 69097);
/// assert_eq!(reparsed[0].gp.common_name, "2026-106A");
/// ```
///
/// # References
/// - [CCSDS Orbit Data Messages Specification](https://ccsds.org/Pubs/502x0b3e1.pdf)
/// - [CCSDS XML Specification for Navigation Data Messages](https://ccsds.org/Pubs/505x0b3e2.pdf)
/// - [Celestrak GP Data Formats](https://celestrak.org/NORAD/documentation/gp-data-formats.php)
pub fn to_omm_kvn_string(sgp4s: &[Sgp4]) -> Result<String, GpError> {
    let mut records = String::new();
    for sgp4 in sgp4s {
        records.push_str(&gp_to_omm_kvn(&sgp4.gp)?);
    }

    Ok(records)
}

/// Writes a CCSDS KVN OMM file from a slice of [`Sgp4`] structs.
///
/// This function serializes the provided element sets with
/// [`to_omm_kvn_string`] and writes the result to `omm_kvn_file_path`.
///
/// # Arguments
/// * `sgp4s` - The SGP4 structs to export
/// * `omm_kvn_file_path` - Destination path for the KVN file
///
/// # Returns
/// * `Ok(())` - If the file is written
/// * `Err(GpError)` - If a field cannot be written or the file cannot be written
///
/// # Errors
/// * [`GpError::NonFiniteValue`] - If a floating-point field is NaN or infinite
/// * [`GpError::InvalidOmmText`] - If OBJECT_NAME or OBJECT_ID contains a control character
/// * [`GpError::InvalidClassification`] - If a classification is not a printable ASCII character
/// * [`GpError::InvalidOmmEpoch`] - If an epoch calendar date or time of day is invalid
/// * [`GpError::Io`] - If the file cannot be written
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::{from_omm_kvn_file, from_omm_kvn_string, to_omm_kvn_file};
///
/// // Define an OMM KVN record and parse it
/// let omm = "\
/// CCSDS_OMM_VERS = 2.0
/// OBJECT_NAME    = 2026-106A
/// OBJECT_ID      = 2026-106A
/// EPOCH          = 2026-06-14T15:07:48.259488
/// MEAN_MOTION    = 15.11169557
/// ECCENTRICITY   = .00147468
/// INCLINATION    = 97.5103
/// RA_OF_ASC_NODE = 247.7605
/// ARG_OF_PERICENTER = 169.6213
/// MEAN_ANOMALY   = 190.5325
/// NORAD_CAT_ID   = 69097
/// BSTAR          = .39221734E-3
/// MEAN_MOTION_DOT = .6535E-4
/// MEAN_MOTION_DDOT = 0
/// ";
/// let sgp4s = from_omm_kvn_string(omm).unwrap();
///
/// // Write the element sets to a temporary KVN file
/// let path = std::env::temp_dir().join("mako_sgp4_to_omm_kvn_file.txt");
/// let path_str = path.to_str().unwrap();
/// to_omm_kvn_file(&sgp4s, path_str).unwrap();
///
/// // Parse the written file
/// let reparsed = from_omm_kvn_file(path_str).unwrap();
///
/// // Remove the temporary file
/// let _ = std::fs::remove_file(&path);
///
/// // Assert the round-trip catalog number and name
/// assert_eq!(reparsed.len(), 1);
/// assert_eq!(reparsed[0].gp.satellite_catalog_number, 69097);
/// assert_eq!(reparsed[0].gp.common_name, "2026-106A");
/// ```
///
/// # References
/// - [CCSDS Orbit Data Messages Specification](https://ccsds.org/Pubs/502x0b3e1.pdf)
/// - [CCSDS XML Specification for Navigation Data Messages](https://ccsds.org/Pubs/505x0b3e2.pdf)
/// - [Celestrak GP Data Formats](https://celestrak.org/NORAD/documentation/gp-data-formats.php)
#[cfg(feature = "std")]
pub fn to_omm_kvn_file(sgp4s: &[Sgp4], omm_kvn_file_path: &str) -> Result<(), GpError> {
    let omm_kvn_string = to_omm_kvn_string(sgp4s)?;
    fs::write(omm_kvn_file_path, omm_kvn_string).map_err(|err| GpError::Io(err.to_string()))?;
    Ok(())
}

/// Collect leaf OMM keyword values from one XML omm element
///
/// Wrapper tags (metadata, meanElements, tleParameters) and COMMENT elements
/// are skipped. Keys are stored in uppercase so lookup is case-insensitive.
///
/// # Arguments
/// * `omm` - The omm element to flatten
///
/// # Returns
/// * A map of OMM keyword to text value
#[cfg(feature = "xml")]
fn xml_omm_fields(omm: Node) -> BTreeMap<String, String> {
    let mut fields = BTreeMap::new();

    for node in omm.descendants() {
        if !node.is_element() {
            continue;
        }

        let name = node.tag_name().name();

        // Skip the record root, comments, and wrapper elements with children
        if name.eq_ignore_ascii_case("omm") || name.eq_ignore_ascii_case("COMMENT") {
            continue;
        }
        if node.children().any(|child| child.is_element()) {
            continue;
        }

        let text = node.text().unwrap_or("").trim();
        fields.insert(name.to_ascii_uppercase(), text.to_string());
    }

    fields
}

/// Builds a vector of [`Sgp4`] structs from a string containing Orbit Mean-Elements Message
/// (OMM) sets in CCSDS XML format.
///
/// This function parses a string containing one or more OMM records. Each
/// omm element is flattened to keyword and value pairs by local tag name, then
/// initialized with the same GP mapping as [`from_omm_kvn_lines`]. COMMENT
/// elements and wrapper tags are ignored. Empty tags use the same defaults
/// as missing KVN fields.
///
/// # Arguments
/// * `omm_xml_string` - A string containing one or more OMM records in XML format
///
/// # Returns
/// * `Ok(Vec<Sgp4>)` - All successfully parsed SGP4 parameters
/// * `Err(GpError)` - If the XML document or a field cannot be parsed
///
/// # Errors
/// * [`GpError::InvalidOmmXml`] - If the XML document cannot be parsed
/// * [`GpError::InvalidOmmField`] - If a present field cannot be parsed as the requested type
/// * [`GpError::InvalidOmmEpoch`] - If EPOCH cannot be parsed as a UTC datetime
/// * [`GpError::Sgp4`] - If SGP4 initialization fails
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::from_omm_xml_string;
///
/// // Define an OMM XML document with one omm record
/// let omm = r#"<ndm>
/// <omm id="CCSDS_OMM_VERS" version="2.0">
/// <body><segment>
/// <metadata>
/// <OBJECT_NAME>2026-106A</OBJECT_NAME>
/// <OBJECT_ID>2026-106A</OBJECT_ID>
/// </metadata>
/// <data><meanElements>
/// <EPOCH>2026-06-14T15:07:48.259488</EPOCH>
/// <MEAN_MOTION>15.11169557</MEAN_MOTION>
/// <ECCENTRICITY>.00147468</ECCENTRICITY>
/// <INCLINATION>97.5103</INCLINATION>
/// <RA_OF_ASC_NODE>247.7605</RA_OF_ASC_NODE>
/// <ARG_OF_PERICENTER>169.6213</ARG_OF_PERICENTER>
/// <MEAN_ANOMALY>190.5325</MEAN_ANOMALY>
/// </meanElements><tleParameters>
/// <EPHEMERIS_TYPE>0</EPHEMERIS_TYPE>
/// <CLASSIFICATION_TYPE>U</CLASSIFICATION_TYPE>
/// <NORAD_CAT_ID>69097</NORAD_CAT_ID>
/// <ELEMENT_SET_NO>999</ELEMENT_SET_NO>
/// <REV_AT_EPOCH>459</REV_AT_EPOCH>
/// <BSTAR>.39221734E-3</BSTAR>
/// <MEAN_MOTION_DOT>.6535E-4</MEAN_MOTION_DOT>
/// <MEAN_MOTION_DDOT>0</MEAN_MOTION_DDOT>
/// </tleParameters></data>
/// </segment></body></omm></ndm>"#;
///
/// // Parse the OMM XML into SGP4 propagators
/// let sgp4s = from_omm_xml_string(omm).unwrap();
///
/// // Assert the catalog number and name
/// assert_eq!(sgp4s.len(), 1);
/// assert_eq!(sgp4s[0].gp.satellite_catalog_number, 69097);
/// assert_eq!(sgp4s[0].gp.common_name, "2026-106A");
/// ```
///
/// # References
/// - [CCSDS Orbit Data Messages Specification](https://ccsds.org/Pubs/502x0b3e1.pdf)
/// - [CCSDS XML Specification for Navigation Data Messages](https://ccsds.org/Pubs/505x0b3e2.pdf)
/// - [Celestrak GP Data Formats](https://celestrak.org/NORAD/documentation/gp-data-formats.php)
#[cfg(feature = "xml")]
pub fn from_omm_xml_string(omm_xml_string: &str) -> Result<Vec<Sgp4>, GpError> {
    let doc = Document::parse(omm_xml_string).map_err(|_| GpError::InvalidOmmXml)?;

    // Each omm element is one GP record
    let mut sgp4s = Vec::new();
    for node in doc.descendants() {
        if !node.is_element() {
            continue;
        }
        if !node.tag_name().name().eq_ignore_ascii_case("omm") {
            continue;
        }

        let fields = xml_omm_fields(node);
        let sgp4 = sgp4_from_omm_lookup(|field| fields.get(&field.to_ascii_uppercase()).cloned())?;
        sgp4s.push(sgp4);
    }

    Ok(sgp4s)
}

/// Builds a vector of [`Sgp4`] structs from a file containing Orbit Mean-Elements Message
/// (OMM) sets in CCSDS XML format.
///
/// This function parses a file containing one or more OMM records in XML
/// format and returns all successfully parsed entries.
///
/// # Arguments
/// * `omm_xml_file_path` - A path to a file containing one or more OMM records in XML format
///
/// # Returns
/// * `Ok(Vec<Sgp4>)` - All successfully parsed SGP4 structs
/// * `Err(GpError)` - If the file cannot be read or the XML cannot be parsed
///
/// # Errors
/// * [`GpError::Io`] - If the file cannot be read
/// * [`GpError::InvalidOmmXml`] - If the XML document cannot be parsed
/// * [`GpError::InvalidOmmField`] - If a present field cannot be parsed as the requested type
/// * [`GpError::InvalidOmmEpoch`] - If EPOCH cannot be parsed as a UTC datetime
/// * [`GpError::Sgp4`] - If SGP4 initialization fails
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::from_omm_xml_file;
///
/// // Define an OMM XML document with one omm record
/// let omm = r#"<ndm>
/// <omm id="CCSDS_OMM_VERS" version="2.0">
/// <body><segment>
/// <metadata>
/// <OBJECT_NAME>2026-106A</OBJECT_NAME>
/// <OBJECT_ID>2026-106A</OBJECT_ID>
/// </metadata>
/// <data><meanElements>
/// <EPOCH>2026-06-14T15:07:48.259488</EPOCH>
/// <MEAN_MOTION>15.11169557</MEAN_MOTION>
/// <ECCENTRICITY>.00147468</ECCENTRICITY>
/// <INCLINATION>97.5103</INCLINATION>
/// <RA_OF_ASC_NODE>247.7605</RA_OF_ASC_NODE>
/// <ARG_OF_PERICENTER>169.6213</ARG_OF_PERICENTER>
/// <MEAN_ANOMALY>190.5325</MEAN_ANOMALY>
/// </meanElements><tleParameters>
/// <NORAD_CAT_ID>69097</NORAD_CAT_ID>
/// <BSTAR>.39221734E-3</BSTAR>
/// <MEAN_MOTION_DOT>.6535E-4</MEAN_MOTION_DOT>
/// <MEAN_MOTION_DDOT>0</MEAN_MOTION_DDOT>
/// </tleParameters></data>
/// </segment></body></omm></ndm>"#;
///
/// // Write the OMM to a temporary file
/// let path = std::env::temp_dir().join("mako_sgp4_from_omm_xml_file.xml");
/// std::fs::write(&path, omm).unwrap();
///
/// // Parse the OMM file into SGP4 propagators
/// let sgp4s = from_omm_xml_file(path.to_str().unwrap()).unwrap();
///
/// // Remove the temporary file
/// let _ = std::fs::remove_file(&path);
///
/// // Assert the catalog number and name
/// assert_eq!(sgp4s.len(), 1);
/// assert_eq!(sgp4s[0].gp.satellite_catalog_number, 69097);
/// assert_eq!(sgp4s[0].gp.common_name, "2026-106A");
/// ```
///
/// # References
/// - [CCSDS Orbit Data Messages Specification](https://ccsds.org/Pubs/502x0b3e1.pdf)
/// - [CCSDS XML Specification for Navigation Data Messages](https://ccsds.org/Pubs/505x0b3e2.pdf)
/// - [Celestrak GP Data Formats](https://celestrak.org/NORAD/documentation/gp-data-formats.php)
#[cfg(all(feature = "xml", feature = "std"))]
pub fn from_omm_xml_file(omm_xml_file_path: &str) -> Result<Vec<Sgp4>, GpError> {
    let omm_xml_string =
        fs::read_to_string(omm_xml_file_path).map_err(|err| GpError::Io(err.to_string()))?;

    from_omm_xml_string(&omm_xml_string)
}

/// Escape text for inclusion in an XML element
///
/// Replaces the five XML markup characters so satellite names and other
/// free-text fields remain well-formed.
///
/// # Arguments
/// * `value` - The raw text to escape
///
/// # Returns
/// * The escaped text
#[cfg(feature = "xml")]
fn escape_xml_text(value: &str) -> String {
    let mut escaped = String::with_capacity(value.len());
    for c in value.chars() {
        match c {
            '&' => escaped.push_str("&amp;"),
            '<' => escaped.push_str("&lt;"),
            '>' => escaped.push_str("&gt;"),
            '"' => escaped.push_str("&quot;"),
            '\'' => escaped.push_str("&apos;"),
            _ => escaped.push(c),
        }
    }
    escaped
}

/// Format one XML element from a keyword and value
///
/// Empty values are written as a self-closing tag, matching Celestrak OMM XML.
///
/// # Arguments
/// * `name` - The XML element name
/// * `value` - The element text
///
/// # Returns
/// * One XML element
#[cfg(feature = "xml")]
fn format_xml_tag(name: &str, value: &str) -> String {
    if value.is_empty() {
        format!("<{} />", name)
    } else {
        format!("<{}>{}</{}>", name, escape_xml_text(value), name)
    }
}

/// Build one OMM XML record from a general perturbation element set
///
/// Metadata that is not stored on [`GenPerturbElementSet`] is filled with
/// SGP4 defaults. MEAN_MOTION_DOT and MEAN_MOTION_DDOT are written as the
/// TLE-printed values (stored derivatives divided by 2 and 6). Layout matches
/// Celestrak: the `omm` opening tag on its own line, then the record body
/// packed onto the next line.
///
/// # Arguments
/// * `gp` - The element set to serialize
///
/// # Returns
/// * `Ok(String)` - One `omm` element, including a trailing newline
/// * `Err(GpError)` - If a field cannot be written
///
/// # Errors
/// * [`GpError::NonFiniteValue`] - If a floating-point field is NaN or infinite
/// * [`GpError::InvalidOmmText`] - If OBJECT_NAME or OBJECT_ID contains a control character
/// * [`GpError::InvalidClassification`] - If a classification is not a printable ASCII character
/// * [`GpError::InvalidOmmEpoch`] - If the epoch is not a valid datetime
#[cfg(feature = "xml")]
fn gp_to_omm_xml(gp: &GenPerturbElementSet) -> Result<String, GpError> {
    check_gp_finite(gp)?;
    check_omm_text(gp)?;

    // OMM MEAN_MOTION_DOT and MEAN_MOTION_DDOT are the TLE-printed values
    let mean_motion_dot = gp.first_derivative_of_mean_motion_rev_per_day2 / 2.0;
    let mean_motion_ddot = gp.second_derivative_of_mean_motion_rev_per_day3 / 6.0;

    let mut xml = String::from("<omm id=\"CCSDS_OMM_VERS\" version=\"2.0\">\n");
    xml.push_str("<header><CREATION_DATE /><ORIGINATOR /></header>");
    xml.push_str("<body><segment><metadata>");
    xml.push_str(&format_xml_tag("OBJECT_NAME", &gp.common_name));
    xml.push_str(&format_xml_tag("OBJECT_ID", &gp.international_designator));
    xml.push_str(&format_xml_tag("CENTER_NAME", "EARTH"));
    xml.push_str(&format_xml_tag("REF_FRAME", "TEME"));
    xml.push_str(&format_xml_tag("TIME_SYSTEM", "UTC"));
    xml.push_str(&format_xml_tag("MEAN_ELEMENT_THEORY", "SGP4"));
    xml.push_str("</metadata><data><meanElements>");
    xml.push_str(&format_xml_tag(
        "EPOCH",
        &format_omm_epoch(&gp.epoch_datetime)?,
    ));
    xml.push_str(&format_xml_tag(
        "MEAN_MOTION",
        &format_omm_decimal(gp.mean_motion_rev_per_day),
    ));
    xml.push_str(&format_xml_tag(
        "ECCENTRICITY",
        &format_omm_decimal(gp.eccentricity),
    ));
    xml.push_str(&format_xml_tag(
        "INCLINATION",
        &format_omm_decimal(gp.inclination_deg),
    ));
    xml.push_str(&format_xml_tag(
        "RA_OF_ASC_NODE",
        &format_omm_decimal(gp.right_ascension_of_ascending_node_deg),
    ));
    xml.push_str(&format_xml_tag(
        "ARG_OF_PERICENTER",
        &format_omm_decimal(gp.argument_of_perigee_deg),
    ));
    xml.push_str(&format_xml_tag(
        "MEAN_ANOMALY",
        &format_omm_decimal(gp.mean_anomaly_deg),
    ));
    xml.push_str("</meanElements><tleParameters>");
    xml.push_str(&format_xml_tag(
        "EPHEMERIS_TYPE",
        &gp.ephemeris_type.to_string(),
    ));
    xml.push_str(&format_xml_tag(
        "CLASSIFICATION_TYPE",
        &format_omm_classification(gp.classification)?,
    ));
    xml.push_str(&format_xml_tag(
        "NORAD_CAT_ID",
        &gp.satellite_catalog_number.to_string(),
    ));
    xml.push_str(&format_xml_tag(
        "ELEMENT_SET_NO",
        &gp.element_set_number.to_string(),
    ));
    xml.push_str(&format_xml_tag(
        "REV_AT_EPOCH",
        &gp.revolution_number_at_epoch.to_string(),
    ));
    xml.push_str(&format_xml_tag("BSTAR", &format_omm_sci(gp.bstar)));
    xml.push_str(&format_xml_tag(
        "MEAN_MOTION_DOT",
        &format_omm_sci(mean_motion_dot),
    ));
    xml.push_str(&format_xml_tag(
        "MEAN_MOTION_DDOT",
        &format_omm_sci(mean_motion_ddot),
    ));
    xml.push_str("</tleParameters></data></segment></body></omm>\n");

    Ok(xml)
}

/// Builds a CCSDS XML OMM string from a slice of [`Sgp4`] structs.
///
/// Each element set is written as one `omm` record inside an `ndm` document.
/// The `ndm` root includes the CCSDS NDM XML schema location used by
/// Celestrak. Metadata fields that are not stored on
/// [`GenPerturbElementSet`] are filled with SGP4 defaults: Earth-centered,
/// TEME, UTC, and SGP4. CREATION_DATE and ORIGINATOR are left empty.
/// OMM MEAN_MOTION_DOT and MEAN_MOTION_DDOT are the TLE-printed values
/// (the stored derivatives divided by 2 and 6).
///
/// An empty slice produces an `ndm` document with no `omm` records.
///
/// # Arguments
/// * `sgp4s` - The SGP4 structs to export
///
/// # Returns
/// * `Ok(String)` - An NDM XML document containing one or more OMM records
/// * `Err(GpError)` - If a field cannot be written
///
/// # Errors
/// * [`GpError::NonFiniteValue`] - If a floating-point field is NaN or infinite
/// * [`GpError::InvalidOmmText`] - If OBJECT_NAME or OBJECT_ID contains a control character
/// * [`GpError::InvalidClassification`] - If a classification is not a printable ASCII character
/// * [`GpError::InvalidOmmEpoch`] - If an epoch calendar date or time of day is invalid
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::{from_omm_xml_string, to_omm_xml_string};
///
/// // Define an OMM XML document with one omm record
/// let omm = r#"<ndm>
/// <omm id="CCSDS_OMM_VERS" version="2.0">
/// <body><segment>
/// <metadata>
/// <OBJECT_NAME>2026-106A</OBJECT_NAME>
/// <OBJECT_ID>2026-106A</OBJECT_ID>
/// </metadata>
/// <data><meanElements>
/// <EPOCH>2026-06-14T15:07:48.259488</EPOCH>
/// <MEAN_MOTION>15.11169557</MEAN_MOTION>
/// <ECCENTRICITY>.00147468</ECCENTRICITY>
/// <INCLINATION>97.5103</INCLINATION>
/// <RA_OF_ASC_NODE>247.7605</RA_OF_ASC_NODE>
/// <ARG_OF_PERICENTER>169.6213</ARG_OF_PERICENTER>
/// <MEAN_ANOMALY>190.5325</MEAN_ANOMALY>
/// </meanElements><tleParameters>
/// <NORAD_CAT_ID>69097</NORAD_CAT_ID>
/// <BSTAR>.39221734E-3</BSTAR>
/// <MEAN_MOTION_DOT>.6535E-4</MEAN_MOTION_DOT>
/// <MEAN_MOTION_DDOT>0</MEAN_MOTION_DDOT>
/// </tleParameters></data>
/// </segment></body></omm></ndm>"#;
///
/// // Parse, export, and parse again
/// let sgp4s = from_omm_xml_string(omm).unwrap();
/// let exported = to_omm_xml_string(&sgp4s).unwrap();
/// let reparsed = from_omm_xml_string(&exported).unwrap();
///
/// // Assert the round-trip catalog number and name
/// assert_eq!(reparsed.len(), 1);
/// assert_eq!(reparsed[0].gp.satellite_catalog_number, 69097);
/// assert_eq!(reparsed[0].gp.common_name, "2026-106A");
/// ```
///
/// # References
/// - [CCSDS Orbit Data Messages Specification](https://ccsds.org/Pubs/502x0b3e1.pdf)
/// - [CCSDS XML Specification for Navigation Data Messages](https://ccsds.org/Pubs/505x0b3e2.pdf)
/// - [Celestrak GP Data Formats](https://celestrak.org/NORAD/documentation/gp-data-formats.php)
#[cfg(feature = "xml")]
pub fn to_omm_xml_string(sgp4s: &[Sgp4]) -> Result<String, GpError> {
    // Wrap all records in an NDM document with the CCSDS schema location
    let mut xml = String::from(
        "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n\
         <ndm xmlns:xsi=\"http://www.w3.org/2001/XMLSchema-instance\" \
         xsi:noNamespaceSchemaLocation=\"https://sanaregistry.org/r/ndmxml_unqualified/ndmxml-2.0.0-master-2.0.xsd\">\n",
    );
    for sgp4 in sgp4s {
        xml.push_str(&gp_to_omm_xml(&sgp4.gp)?);
    }
    xml.push_str("</ndm>\n");

    Ok(xml)
}

/// Writes a CCSDS XML OMM file from a slice of [`Sgp4`] structs.
///
/// This function serializes the provided element sets with
/// [`to_omm_xml_string`] and writes the result to `omm_xml_file_path`.
///
/// # Arguments
/// * `sgp4s` - The SGP4 structs to export
/// * `omm_xml_file_path` - Destination path for the XML file
///
/// # Returns
/// * `Ok(())` - If the file is written
/// * `Err(GpError)` - If a field cannot be written or the file cannot be written
///
/// # Errors
/// * [`GpError::NonFiniteValue`] - If a floating-point field is NaN or infinite
/// * [`GpError::InvalidOmmText`] - If OBJECT_NAME or OBJECT_ID contains a control character
/// * [`GpError::InvalidClassification`] - If a classification is not a printable ASCII character
/// * [`GpError::InvalidOmmEpoch`] - If an epoch calendar date or time of day is invalid
/// * [`GpError::Io`] - If the file cannot be written
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::{from_omm_xml_file, from_omm_xml_string, to_omm_xml_file};
///
/// // Define an OMM XML document and parse it
/// let omm = r#"<ndm>
/// <omm id="CCSDS_OMM_VERS" version="2.0">
/// <body><segment>
/// <metadata>
/// <OBJECT_NAME>2026-106A</OBJECT_NAME>
/// <OBJECT_ID>2026-106A</OBJECT_ID>
/// </metadata>
/// <data><meanElements>
/// <EPOCH>2026-06-14T15:07:48.259488</EPOCH>
/// <MEAN_MOTION>15.11169557</MEAN_MOTION>
/// <ECCENTRICITY>.00147468</ECCENTRICITY>
/// <INCLINATION>97.5103</INCLINATION>
/// <RA_OF_ASC_NODE>247.7605</RA_OF_ASC_NODE>
/// <ARG_OF_PERICENTER>169.6213</ARG_OF_PERICENTER>
/// <MEAN_ANOMALY>190.5325</MEAN_ANOMALY>
/// </meanElements><tleParameters>
/// <NORAD_CAT_ID>69097</NORAD_CAT_ID>
/// <BSTAR>.39221734E-3</BSTAR>
/// <MEAN_MOTION_DOT>.6535E-4</MEAN_MOTION_DOT>
/// <MEAN_MOTION_DDOT>0</MEAN_MOTION_DDOT>
/// </tleParameters></data>
/// </segment></body></omm></ndm>"#;
/// let sgp4s = from_omm_xml_string(omm).unwrap();
///
/// // Write the element sets to a temporary XML file
/// let path = std::env::temp_dir().join("mako_sgp4_to_omm_xml_file.xml");
/// let path_str = path.to_str().unwrap();
/// to_omm_xml_file(&sgp4s, path_str).unwrap();
///
/// // Parse the written file
/// let reparsed = from_omm_xml_file(path_str).unwrap();
///
/// // Remove the temporary file
/// let _ = std::fs::remove_file(&path);
///
/// // Assert the round-trip catalog number and name
/// assert_eq!(reparsed.len(), 1);
/// assert_eq!(reparsed[0].gp.satellite_catalog_number, 69097);
/// assert_eq!(reparsed[0].gp.common_name, "2026-106A");
/// ```
///
/// # References
/// - [CCSDS Orbit Data Messages Specification](https://ccsds.org/Pubs/502x0b3e1.pdf)
/// - [CCSDS XML Specification for Navigation Data Messages](https://ccsds.org/Pubs/505x0b3e2.pdf)
/// - [Celestrak GP Data Formats](https://celestrak.org/NORAD/documentation/gp-data-formats.php)
#[cfg(all(feature = "xml", feature = "std"))]
pub fn to_omm_xml_file(sgp4s: &[Sgp4], omm_xml_file_path: &str) -> Result<(), GpError> {
    let omm_xml_string = to_omm_xml_string(sgp4s)?;
    fs::write(omm_xml_file_path, omm_xml_string).map_err(|err| GpError::Io(err.to_string()))?;
    Ok(())
}

/// Build an [`Sgp4`] struct from one JSON OMM object
///
/// # Arguments
/// * `record` - One OMM record as a JSON object
///
/// # Returns
/// * `Ok(Sgp4)` - Struct containing the parsed SGP4 parameters
/// * `Err(GpError)` - If the JSON value is not an object or a field cannot be parsed
#[cfg(feature = "json")]
fn sgp4_from_json_record(record: &Value) -> Result<Sgp4, GpError> {
    let fields = json_omm_fields(record)?;
    sgp4_from_omm_lookup(|field| fields.get(&field.to_ascii_uppercase()).cloned())
}

/// Builds a vector of [`Sgp4`] structs from a string containing Orbit Mean-Elements Message
/// (OMM) sets in JSON format.
///
/// This function parses a string containing one OMM object or an array of OMM
/// objects. Each object is flattened to keyword and value pairs, then
/// initialized with the same GP mapping as [`from_omm_kvn_lines`]. JSON numbers
/// are converted to text. Null, missing, and empty string fields use the same
/// defaults as missing KVN fields.
///
/// # Arguments
/// * `omm_json_string` - A string containing one or more OMM records in JSON format
///
/// # Returns
/// * `Ok(Vec<Sgp4>)` - All successfully parsed SGP4 parameters
/// * `Err(GpError)` - If the JSON document or a field cannot be parsed
///
/// # Errors
/// * [`GpError::InvalidOmmJson`] - If the JSON cannot be parsed or is not an object or array of objects
/// * [`GpError::InvalidOmmField`] - If a present field cannot be parsed as the requested type
/// * [`GpError::InvalidOmmEpoch`] - If EPOCH cannot be parsed as a UTC datetime
/// * [`GpError::Sgp4`] - If SGP4 initialization fails
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::from_omm_json_string;
///
/// // Define OMM JSON as an array of objects (a single object is also accepted)
/// let omm = r#"[
/// {
/// "OBJECT_NAME": "2026-106A",
/// "OBJECT_ID": "2026-106A",
/// "EPOCH": "2026-06-14T15:07:48.259488",
/// "MEAN_MOTION": 15.11169557,
/// "ECCENTRICITY": 0.00147468,
/// "INCLINATION": 97.5103,
/// "RA_OF_ASC_NODE": 247.7605,
/// "ARG_OF_PERICENTER": 169.6213,
/// "MEAN_ANOMALY": 190.5325,
/// "EPHEMERIS_TYPE": 0,
/// "CLASSIFICATION_TYPE": "U",
/// "NORAD_CAT_ID": 69097,
/// "ELEMENT_SET_NO": 999,
/// "REV_AT_EPOCH": 459,
/// "BSTAR": 0.00039221734,
/// "MEAN_MOTION_DOT": 6.535e-05,
/// "MEAN_MOTION_DDOT": 0
/// }
/// ]"#;
///
/// // Parse the OMM JSON into SGP4 propagators
/// let sgp4s = from_omm_json_string(omm).unwrap();
///
/// // Assert the catalog number and name
/// assert_eq!(sgp4s.len(), 1);
/// assert_eq!(sgp4s[0].gp.satellite_catalog_number, 69097);
/// assert_eq!(sgp4s[0].gp.common_name, "2026-106A");
/// ```
///
/// # References
/// - [CCSDS Orbit Data Messages Specification](https://ccsds.org/Pubs/502x0b3e1.pdf)
/// - [CCSDS XML Specification for Navigation Data Messages](https://ccsds.org/Pubs/505x0b3e2.pdf)
/// - [Celestrak GP Data Formats](https://celestrak.org/NORAD/documentation/gp-data-formats.php)
#[cfg(feature = "json")]
pub fn from_omm_json_string(omm_json_string: &str) -> Result<Vec<Sgp4>, GpError> {
    let value: Value =
        serde_json::from_str(omm_json_string).map_err(|_| GpError::InvalidOmmJson)?;

    // A file may be one object or an array of objects
    let mut sgp4s = Vec::new();
    match &value {
        Value::Array(records) => {
            for record in records {
                sgp4s.push(sgp4_from_json_record(record)?);
            }
        }
        Value::Object(_) => {
            sgp4s.push(sgp4_from_json_record(&value)?);
        }
        _ => return Err(GpError::InvalidOmmJson),
    }

    Ok(sgp4s)
}

/// Collect OMM keyword values from one JSON object
///
/// Keys are stored in uppercase so lookup is case-insensitive. Strings are
/// used as-is, numbers are converted to text, and null becomes an empty
/// string. Nested arrays and objects are ignored.
///
/// # Arguments
/// * `record` - The JSON object to flatten
///
/// # Returns
/// * `Ok(BTreeMap)` - A map of OMM keyword to text value
/// * `Err(GpError)` - If the JSON value is not an object
#[cfg(feature = "json")]
fn json_omm_fields(record: &Value) -> Result<BTreeMap<String, String>, GpError> {
    let Some(object) = record.as_object() else {
        return Err(GpError::InvalidOmmJson);
    };

    let mut fields = BTreeMap::new();
    for (key, value) in object {
        if key.eq_ignore_ascii_case("COMMENT") {
            continue;
        }

        // Convert JSON scalars to the same text form used by KVN and XML
        let text = match value {
            Value::Null => String::new(),
            Value::String(s) => s.trim().to_string(),
            Value::Number(n) => n.to_string(),
            Value::Bool(b) => b.to_string(),
            Value::Array(_) | Value::Object(_) => continue,
        };
        fields.insert(key.to_ascii_uppercase(), text);
    }

    Ok(fields)
}

/// Builds a vector of [`Sgp4`] structs from a file containing Orbit Mean-Elements Message
/// (OMM) sets in JSON format.
///
/// This function parses a file containing one OMM object or an array of OMM
/// objects in JSON format and returns all successfully parsed entries.
///
/// # Arguments
/// * `omm_json_file_path` - A path to a file containing one or more OMM records in JSON format
///
/// # Returns
/// * `Ok(Vec<Sgp4>)` - All successfully parsed SGP4 structs
/// * `Err(GpError)` - If the file cannot be read or the JSON cannot be parsed
///
/// # Errors
/// * [`GpError::Io`] - If the file cannot be read
/// * [`GpError::InvalidOmmJson`] - If the JSON cannot be parsed or is not an object or array of objects
/// * [`GpError::InvalidOmmField`] - If a present field cannot be parsed as the requested type
/// * [`GpError::InvalidOmmEpoch`] - If EPOCH cannot be parsed as a UTC datetime
/// * [`GpError::Sgp4`] - If SGP4 initialization fails
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::from_omm_json_file;
///
/// // Define OMM JSON as an array of objects
/// let omm = r#"[
/// {
/// "OBJECT_NAME": "2026-106A",
/// "OBJECT_ID": "2026-106A",
/// "EPOCH": "2026-06-14T15:07:48.259488",
/// "MEAN_MOTION": 15.11169557,
/// "ECCENTRICITY": 0.00147468,
/// "INCLINATION": 97.5103,
/// "RA_OF_ASC_NODE": 247.7605,
/// "ARG_OF_PERICENTER": 169.6213,
/// "MEAN_ANOMALY": 190.5325,
/// "NORAD_CAT_ID": 69097,
/// "BSTAR": 0.00039221734,
/// "MEAN_MOTION_DOT": 6.535e-05,
/// "MEAN_MOTION_DDOT": 0
/// }
/// ]"#;
///
/// // Write the OMM to a temporary file
/// let path = std::env::temp_dir().join("mako_sgp4_from_omm_json_file.json");
/// std::fs::write(&path, omm).unwrap();
///
/// // Parse the OMM file into SGP4 propagators
/// let sgp4s = from_omm_json_file(path.to_str().unwrap()).unwrap();
///
/// // Remove the temporary file
/// let _ = std::fs::remove_file(&path);
///
/// // Assert the catalog number and name
/// assert_eq!(sgp4s.len(), 1);
/// assert_eq!(sgp4s[0].gp.satellite_catalog_number, 69097);
/// assert_eq!(sgp4s[0].gp.common_name, "2026-106A");
/// ```
///
/// # References
/// - [CCSDS Orbit Data Messages Specification](https://ccsds.org/Pubs/502x0b3e1.pdf)
/// - [CCSDS XML Specification for Navigation Data Messages](https://ccsds.org/Pubs/505x0b3e2.pdf)
/// - [Celestrak GP Data Formats](https://celestrak.org/NORAD/documentation/gp-data-formats.php)
#[cfg(all(feature = "json", feature = "std"))]
pub fn from_omm_json_file(omm_json_file_path: &str) -> Result<Vec<Sgp4>, GpError> {
    let omm_json_string =
        fs::read_to_string(omm_json_file_path).map_err(|err| GpError::Io(err.to_string()))?;

    from_omm_json_string(&omm_json_string)
}

/// Format an OMM number as a JSON numeric literal
///
/// Rounds to 12 significant digits to suppress binary float noise without
/// losing digits on small values, then writes the shortest JSON number that
/// round-trips. Zero is written as `0`.
///
/// # Arguments
/// * `value` - The number to format
///
/// # Returns
/// * `Ok(String)` - A JSON number literal
/// * `Err(GpError)` - If the value is NaN or infinite
///
/// # Errors
/// * [`GpError::NonFiniteValue`] - If the value is NaN or infinite
#[cfg(feature = "json")]
fn format_omm_json_number(value: f64) -> Result<String, GpError> {
    if value == 0.0 {
        return Ok("0".to_string());
    }

    let rounded: f64 = format!("{:.11e}", value)
        .parse()
        .map_err(|_| GpError::NonFiniteValue)?;
    serde_json::Number::from_f64(rounded)
        .map(|n| n.to_string())
        .ok_or(GpError::NonFiniteValue)
}

/// Build one OMM JSON object from a general perturbation element set
///
/// Field names and types match Celestrak GP JSON: strings for names, epoch,
/// and classification; numbers for the remaining GP fields. MEAN_MOTION_DOT
/// and MEAN_MOTION_DDOT are the TLE-printed values (stored derivatives
/// divided by 2 and 6).
///
/// # Arguments
/// * `gp` - The element set to serialize
///
/// # Returns
/// * `Ok(String)` - One pretty-printed JSON object
/// * `Err(GpError)` - If a string field cannot be serialized
///
/// # Errors
/// * [`GpError::NonFiniteValue`] - If a floating-point field is NaN or infinite
/// * [`GpError::InvalidOmmText`] - If OBJECT_NAME or OBJECT_ID contains a control character
/// * [`GpError::InvalidClassification`] - If a classification is not a printable ASCII character
/// * [`GpError::InvalidOmmEpoch`] - If the epoch is not a valid datetime
/// * [`GpError::OmmJsonWrite`] - If a string field cannot be serialized
#[cfg(feature = "json")]
fn gp_to_omm_json(gp: &GenPerturbElementSet) -> Result<String, GpError> {
    check_gp_finite(gp)?;
    check_omm_text(gp)?;

    // OMM MEAN_MOTION_DOT and MEAN_MOTION_DDOT are the TLE-printed values
    let mean_motion_dot = gp.first_derivative_of_mean_motion_rev_per_day2 / 2.0;
    let mean_motion_ddot = gp.second_derivative_of_mean_motion_rev_per_day3 / 6.0;

    let fields = [
        format!(
            "        \"OBJECT_NAME\": {}",
            serde_json::to_string(&gp.common_name).map_err(|_| GpError::OmmJsonWrite)?
        ),
        format!(
            "        \"OBJECT_ID\": {}",
            serde_json::to_string(&gp.international_designator)
                .map_err(|_| GpError::OmmJsonWrite)?
        ),
        format!(
            "        \"EPOCH\": {}",
            serde_json::to_string(&format_omm_epoch(&gp.epoch_datetime)?)
                .map_err(|_| GpError::OmmJsonWrite)?
        ),
        format!(
            "        \"MEAN_MOTION\": {}",
            format_omm_json_number(gp.mean_motion_rev_per_day)?
        ),
        format!(
            "        \"ECCENTRICITY\": {}",
            format_omm_json_number(gp.eccentricity)?
        ),
        format!(
            "        \"INCLINATION\": {}",
            format_omm_json_number(gp.inclination_deg)?
        ),
        format!(
            "        \"RA_OF_ASC_NODE\": {}",
            format_omm_json_number(gp.right_ascension_of_ascending_node_deg)?
        ),
        format!(
            "        \"ARG_OF_PERICENTER\": {}",
            format_omm_json_number(gp.argument_of_perigee_deg)?
        ),
        format!(
            "        \"MEAN_ANOMALY\": {}",
            format_omm_json_number(gp.mean_anomaly_deg)?
        ),
        format!("        \"EPHEMERIS_TYPE\": {}", gp.ephemeris_type),
        format!(
            "        \"CLASSIFICATION_TYPE\": {}",
            serde_json::to_string(&format_omm_classification(gp.classification)?)
                .map_err(|_| GpError::OmmJsonWrite)?
        ),
        format!("        \"NORAD_CAT_ID\": {}", gp.satellite_catalog_number),
        format!("        \"ELEMENT_SET_NO\": {}", gp.element_set_number),
        format!(
            "        \"REV_AT_EPOCH\": {}",
            gp.revolution_number_at_epoch
        ),
        format!("        \"BSTAR\": {}", format_omm_json_number(gp.bstar)?),
        format!(
            "        \"MEAN_MOTION_DOT\": {}",
            format_omm_json_number(mean_motion_dot)?
        ),
        format!(
            "        \"MEAN_MOTION_DDOT\": {}",
            format_omm_json_number(mean_motion_ddot)?
        ),
    ];

    Ok(format!("    {{\n{}\n    }}", fields.join(",\n")))
}

/// Builds a Celestrak-style JSON OMM string from a slice of [`Sgp4`] structs.
///
/// Each element set is written as one JSON object in a top-level array.
/// Strings are used for OBJECT_NAME, OBJECT_ID, EPOCH, and
/// CLASSIFICATION_TYPE. Numeric GP fields are JSON numbers.
/// OMM MEAN_MOTION_DOT and MEAN_MOTION_DDOT are the TLE-printed values
/// (the stored derivatives divided by 2 and 6).
///
/// An empty slice produces `[]`.
///
/// # Arguments
/// * `sgp4s` - The SGP4 structs to export
///
/// # Returns
/// * `Ok(String)` - A JSON array of OMM objects
/// * `Err(GpError)` - If a field cannot be written
///
/// # Errors
/// * [`GpError::NonFiniteValue`] - If a floating-point field is NaN or infinite
/// * [`GpError::InvalidOmmText`] - If OBJECT_NAME or OBJECT_ID contains a control character
/// * [`GpError::InvalidClassification`] - If a classification is not a printable ASCII character
/// * [`GpError::InvalidOmmEpoch`] - If an epoch calendar date or time of day is invalid
/// * [`GpError::OmmJsonWrite`] - If a string field cannot be serialized
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::{from_omm_json_string, to_omm_json_string};
///
/// // Define OMM JSON as an array of objects
/// let omm = r#"[
/// {
/// "OBJECT_NAME": "2026-106A",
/// "OBJECT_ID": "2026-106A",
/// "EPOCH": "2026-06-14T15:07:48.259488",
/// "MEAN_MOTION": 15.11169557,
/// "ECCENTRICITY": 0.00147468,
/// "INCLINATION": 97.5103,
/// "RA_OF_ASC_NODE": 247.7605,
/// "ARG_OF_PERICENTER": 169.6213,
/// "MEAN_ANOMALY": 190.5325,
/// "NORAD_CAT_ID": 69097,
/// "BSTAR": 0.00039221734,
/// "MEAN_MOTION_DOT": 6.535e-05,
/// "MEAN_MOTION_DDOT": 0
/// }
/// ]"#;
///
/// // Parse, export, and parse again
/// let sgp4s = from_omm_json_string(omm).unwrap();
/// let exported = to_omm_json_string(&sgp4s).unwrap();
/// let reparsed = from_omm_json_string(&exported).unwrap();
///
/// // Assert the round-trip catalog number and name
/// assert_eq!(reparsed.len(), 1);
/// assert_eq!(reparsed[0].gp.satellite_catalog_number, 69097);
/// assert_eq!(reparsed[0].gp.common_name, "2026-106A");
/// ```
///
/// # References
/// - [CCSDS Orbit Data Messages Specification](https://ccsds.org/Pubs/502x0b3e1.pdf)
/// - [CCSDS XML Specification for Navigation Data Messages](https://ccsds.org/Pubs/505x0b3e2.pdf)
/// - [Celestrak GP Data Formats](https://celestrak.org/NORAD/documentation/gp-data-formats.php)
#[cfg(feature = "json")]
pub fn to_omm_json_string(sgp4s: &[Sgp4]) -> Result<String, GpError> {
    // An empty slice is an empty JSON array
    if sgp4s.is_empty() {
        return Ok("[]\n".to_string());
    }

    let mut objects = Vec::new();
    for sgp4 in sgp4s {
        objects.push(gp_to_omm_json(&sgp4.gp)?);
    }

    Ok(format!("[\n{}\n]\n", objects.join(",\n")))
}

/// Writes a Celestrak-style JSON OMM file from a slice of [`Sgp4`] structs.
///
/// This function serializes the provided element sets with
/// [`to_omm_json_string`] and writes the result to `omm_json_file_path`.
///
/// # Arguments
/// * `sgp4s` - The SGP4 structs to export
/// * `omm_json_file_path` - Destination path for the JSON file
///
/// # Returns
/// * `Ok(())` - If the file is written
/// * `Err(GpError)` - If a field cannot be written or the file cannot be written
///
/// # Errors
/// * [`GpError::NonFiniteValue`] - If a floating-point field is NaN or infinite
/// * [`GpError::InvalidOmmText`] - If OBJECT_NAME or OBJECT_ID contains a control character
/// * [`GpError::InvalidClassification`] - If a classification is not a printable ASCII character
/// * [`GpError::InvalidOmmEpoch`] - If an epoch calendar date or time of day is invalid
/// * [`GpError::OmmJsonWrite`] - If a string field cannot be serialized
/// * [`GpError::Io`] - If the file cannot be written
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::{from_omm_json_file, from_omm_json_string, to_omm_json_file};
///
/// // Define OMM JSON and parse it
/// let omm = r#"[
/// {
/// "OBJECT_NAME": "2026-106A",
/// "OBJECT_ID": "2026-106A",
/// "EPOCH": "2026-06-14T15:07:48.259488",
/// "MEAN_MOTION": 15.11169557,
/// "ECCENTRICITY": 0.00147468,
/// "INCLINATION": 97.5103,
/// "RA_OF_ASC_NODE": 247.7605,
/// "ARG_OF_PERICENTER": 169.6213,
/// "MEAN_ANOMALY": 190.5325,
/// "NORAD_CAT_ID": 69097,
/// "BSTAR": 0.00039221734,
/// "MEAN_MOTION_DOT": 6.535e-05,
/// "MEAN_MOTION_DDOT": 0
/// }
/// ]"#;
/// let sgp4s = from_omm_json_string(omm).unwrap();
///
/// // Write the element sets to a temporary JSON file
/// let path = std::env::temp_dir().join("mako_sgp4_to_omm_json_file.json");
/// let path_str = path.to_str().unwrap();
/// to_omm_json_file(&sgp4s, path_str).unwrap();
///
/// // Parse the written file
/// let reparsed = from_omm_json_file(path_str).unwrap();
///
/// // Remove the temporary file
/// let _ = std::fs::remove_file(&path);
///
/// // Assert the round-trip catalog number and name
/// assert_eq!(reparsed.len(), 1);
/// assert_eq!(reparsed[0].gp.satellite_catalog_number, 69097);
/// assert_eq!(reparsed[0].gp.common_name, "2026-106A");
/// ```
///
/// # References
/// - [CCSDS Orbit Data Messages Specification](https://ccsds.org/Pubs/502x0b3e1.pdf)
/// - [CCSDS XML Specification for Navigation Data Messages](https://ccsds.org/Pubs/505x0b3e2.pdf)
/// - [Celestrak GP Data Formats](https://celestrak.org/NORAD/documentation/gp-data-formats.php)
#[cfg(all(feature = "json", feature = "std"))]
pub fn to_omm_json_file(sgp4s: &[Sgp4], omm_json_file_path: &str) -> Result<(), GpError> {
    let omm_json_string = to_omm_json_string(sgp4s)?;
    fs::write(omm_json_file_path, omm_json_string).map_err(|err| GpError::Io(err.to_string()))?;
    Ok(())
}

/// Build an [`Sgp4`] struct from one CSV OMM row
///
/// # Arguments
/// * `headers` - Uppercase OMM keywords from the CSV header row
/// * `record` - One OMM data row
///
/// # Returns
/// * `Ok(Sgp4)` - Struct containing the parsed SGP4 parameters
/// * `Err(GpError)` - If a field cannot be parsed
#[cfg(feature = "csv")]
fn sgp4_from_csv_record(headers: &[String], record: &csv::StringRecord) -> Result<Sgp4, GpError> {
    let fields = csv_omm_fields(headers, record);
    sgp4_from_omm_lookup(|field| fields.get(&field.to_ascii_uppercase()).cloned())
}

/// Builds a vector of [`Sgp4`] structs from a string containing Orbit Mean-Elements Message
/// (OMM) sets in CSV format.
///
/// This function parses a string containing a header row of OMM keywords and
/// one data row per record. Each row is flattened to keyword and value pairs,
/// then initialized with the same GP mapping as [`from_omm_kvn_lines`]. Empty
/// cells use the same defaults as missing KVN fields.
///
/// # Arguments
/// * `omm_csv_string` - A string containing one or more OMM records in CSV format
///
/// # Returns
/// * `Ok(Vec<Sgp4>)` - All successfully parsed SGP4 parameters
/// * `Err(GpError)` - If the CSV document or a field cannot be parsed
///
/// # Errors
/// * [`GpError::InvalidOmmCsv`] - If the CSV document cannot be parsed
/// * [`GpError::InvalidOmmField`] - If a present field cannot be parsed as the requested type
/// * [`GpError::InvalidOmmEpoch`] - If EPOCH cannot be parsed as a UTC datetime
/// * [`GpError::Sgp4`] - If SGP4 initialization fails
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::from_omm_csv_string;
///
/// // Define an OMM CSV with a header row and one data row
/// let omm = "\
/// OBJECT_NAME,OBJECT_ID,EPOCH,MEAN_MOTION,ECCENTRICITY,INCLINATION,RA_OF_ASC_NODE,ARG_OF_PERICENTER,MEAN_ANOMALY,EPHEMERIS_TYPE,CLASSIFICATION_TYPE,NORAD_CAT_ID,ELEMENT_SET_NO,REV_AT_EPOCH,BSTAR,MEAN_MOTION_DOT,MEAN_MOTION_DDOT
/// 2026-106A,2026-106A,2026-06-14T15:07:48.259488,15.11169557,.00147468,97.5103,247.7605,169.6213,190.5325,0,U,69097,999,459,.39221734E-3,.6535E-4,0
/// ";
///
/// // Parse the OMM CSV into SGP4 propagators
/// let sgp4s = from_omm_csv_string(omm).unwrap();
///
/// // Assert the catalog number and name
/// assert_eq!(sgp4s.len(), 1);
/// assert_eq!(sgp4s[0].gp.satellite_catalog_number, 69097);
/// assert_eq!(sgp4s[0].gp.common_name, "2026-106A");
/// ```
///
/// # References
/// - [CCSDS Orbit Data Messages Specification](https://ccsds.org/Pubs/502x0b3e1.pdf)
/// - [CCSDS XML Specification for Navigation Data Messages](https://ccsds.org/Pubs/505x0b3e2.pdf)
/// - [Celestrak GP Data Formats](https://celestrak.org/NORAD/documentation/gp-data-formats.php)
#[cfg(feature = "csv")]
pub fn from_omm_csv_string(omm_csv_string: &str) -> Result<Vec<Sgp4>, GpError> {
    // Parse the CSV document, using the first row as OMM keywords
    let mut reader = ReaderBuilder::new()
        .has_headers(true)
        .from_reader(omm_csv_string.as_bytes());

    let headers: Vec<String> = reader
        .headers()
        .map_err(|_| GpError::InvalidOmmCsv)?
        .iter()
        .map(|header| header.trim().to_ascii_uppercase())
        .collect();

    // Each data row is one GP record
    let mut sgp4s = Vec::new();
    for result in reader.records() {
        let record = result.map_err(|_| GpError::InvalidOmmCsv)?;
        sgp4s.push(sgp4_from_csv_record(&headers, &record)?);
    }

    Ok(sgp4s)
}

/// Collect OMM keyword values from one CSV row
///
/// Keys are stored in uppercase so lookup is case-insensitive. COMMENT columns
/// are skipped. Empty cells become empty strings so missing-field defaults apply.
///
/// # Arguments
/// * `headers` - Uppercase OMM keywords from the CSV header row
/// * `record` - One OMM data row
///
/// # Returns
/// * A map of OMM keyword to text value
#[cfg(feature = "csv")]
fn csv_omm_fields(headers: &[String], record: &csv::StringRecord) -> BTreeMap<String, String> {
    let mut fields = BTreeMap::new();

    for (index, header) in headers.iter().enumerate() {
        if header.is_empty() || header.eq_ignore_ascii_case("COMMENT") {
            continue;
        }

        let text = record.get(index).unwrap_or("").trim().to_string();
        fields.insert(header.clone(), text);
    }

    fields
}

/// Builds a vector of [`Sgp4`] structs from a file containing Orbit Mean-Elements Message
/// (OMM) sets in CSV format.
///
/// This function parses a file containing a header row of OMM keywords and
/// one data row per record and returns all successfully parsed entries.
///
/// # Arguments
/// * `omm_csv_file_path` - A path to a file containing one or more OMM records in CSV format
///
/// # Returns
/// * `Ok(Vec<Sgp4>)` - All successfully parsed SGP4 structs
/// * `Err(GpError)` - If the file cannot be read or the CSV cannot be parsed
///
/// # Errors
/// * [`GpError::Io`] - If the file cannot be read
/// * [`GpError::InvalidOmmCsv`] - If the CSV document cannot be parsed
/// * [`GpError::InvalidOmmField`] - If a present field cannot be parsed as the requested type
/// * [`GpError::InvalidOmmEpoch`] - If EPOCH cannot be parsed as a UTC datetime
/// * [`GpError::Sgp4`] - If SGP4 initialization fails
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::from_omm_csv_file;
///
/// // Define an OMM CSV with a header row and one data row
/// let omm = "\
/// OBJECT_NAME,OBJECT_ID,EPOCH,MEAN_MOTION,ECCENTRICITY,INCLINATION,RA_OF_ASC_NODE,ARG_OF_PERICENTER,MEAN_ANOMALY,NORAD_CAT_ID,BSTAR,MEAN_MOTION_DOT,MEAN_MOTION_DDOT
/// 2026-106A,2026-106A,2026-06-14T15:07:48.259488,15.11169557,.00147468,97.5103,247.7605,169.6213,190.5325,69097,.39221734E-3,.6535E-4,0
/// ";
///
/// // Write the OMM to a temporary file
/// let path = std::env::temp_dir().join("mako_sgp4_from_omm_csv_file.csv");
/// std::fs::write(&path, omm).unwrap();
///
/// // Parse the OMM file into SGP4 propagators
/// let sgp4s = from_omm_csv_file(path.to_str().unwrap()).unwrap();
///
/// // Remove the temporary file
/// let _ = std::fs::remove_file(&path);
///
/// // Assert the catalog number and name
/// assert_eq!(sgp4s.len(), 1);
/// assert_eq!(sgp4s[0].gp.satellite_catalog_number, 69097);
/// assert_eq!(sgp4s[0].gp.common_name, "2026-106A");
/// ```
///
/// # References
/// - [CCSDS Orbit Data Messages Specification](https://ccsds.org/Pubs/502x0b3e1.pdf)
/// - [CCSDS XML Specification for Navigation Data Messages](https://ccsds.org/Pubs/505x0b3e2.pdf)
/// - [Celestrak GP Data Formats](https://celestrak.org/NORAD/documentation/gp-data-formats.php)
#[cfg(feature = "csv")]
pub fn from_omm_csv_file(omm_csv_file_path: &str) -> Result<Vec<Sgp4>, GpError> {
    let omm_csv_string =
        fs::read_to_string(omm_csv_file_path).map_err(|err| GpError::Io(err.to_string()))?;

    from_omm_csv_string(&omm_csv_string)
}

/// Build one OMM CSV data row from a general perturbation element set
///
/// MEAN_MOTION_DOT and MEAN_MOTION_DDOT are the TLE-printed values (stored
/// derivatives divided by 2 and 6). BSTAR and the mean-motion derivatives
/// use Celestrak scientific notation.
///
/// # Arguments
/// * `gp` - The element set to serialize
///
/// # Returns
/// * `Ok([String; 17])` - One CSV data row, in [`OMM_CSV_HEADERS`] order
/// * `Err(GpError)` - If a field cannot be written
///
/// # Errors
/// * [`GpError::NonFiniteValue`] - If a floating-point field is NaN or infinite
/// * [`GpError::InvalidOmmText`] - If OBJECT_NAME or OBJECT_ID contains a control character
/// * [`GpError::InvalidClassification`] - If a classification is not a printable ASCII character
/// * [`GpError::InvalidOmmEpoch`] - If the epoch is not a valid datetime
#[cfg(feature = "csv")]
fn gp_to_omm_csv_row(gp: &GenPerturbElementSet) -> Result<[String; 17], GpError> {
    check_gp_finite(gp)?;
    check_omm_text(gp)?;

    // OMM MEAN_MOTION_DOT and MEAN_MOTION_DDOT are the TLE-printed values
    let mean_motion_dot = gp.first_derivative_of_mean_motion_rev_per_day2 / 2.0;
    let mean_motion_ddot = gp.second_derivative_of_mean_motion_rev_per_day3 / 6.0;

    Ok([
        gp.common_name.clone(),
        gp.international_designator.clone(),
        format_omm_epoch(&gp.epoch_datetime)?,
        format_omm_decimal(gp.mean_motion_rev_per_day),
        format_omm_decimal(gp.eccentricity),
        format_omm_decimal(gp.inclination_deg),
        format_omm_decimal(gp.right_ascension_of_ascending_node_deg),
        format_omm_decimal(gp.argument_of_perigee_deg),
        format_omm_decimal(gp.mean_anomaly_deg),
        gp.ephemeris_type.to_string(),
        format_omm_classification(gp.classification)?,
        gp.satellite_catalog_number.to_string(),
        gp.element_set_number.to_string(),
        gp.revolution_number_at_epoch.to_string(),
        format_omm_sci(gp.bstar),
        format_omm_sci(mean_motion_dot),
        format_omm_sci(mean_motion_ddot),
    ])
}

/// Builds a Celestrak-style CSV OMM string from a slice of [`Sgp4`] structs.
///
/// The first row is the OMM keyword header. Each following row is one
/// element set. MEAN_MOTION_DOT and MEAN_MOTION_DDOT are the TLE-printed
/// values (the stored derivatives divided by 2 and 6).
///
/// An empty slice produces a header-only CSV.
///
/// # Arguments
/// * `sgp4s` - The SGP4 structs to export
///
/// # Returns
/// * `Ok(String)` - A CSV document with a header row and one row per record
/// * `Err(GpError)` - If a field cannot be written
///
/// # Errors
/// * [`GpError::NonFiniteValue`] - If a floating-point field is NaN or infinite
/// * [`GpError::InvalidOmmText`] - If OBJECT_NAME or OBJECT_ID contains a control character
/// * [`GpError::InvalidClassification`] - If a classification is not a printable ASCII character
/// * [`GpError::InvalidOmmEpoch`] - If an epoch calendar date or time of day is invalid
/// * [`GpError::OmmCsvWrite`] - If the in-memory CSV writer fails
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::{from_omm_csv_string, to_omm_csv_string};
///
/// // Define an OMM CSV with a header row and one data row
/// let omm = "\
/// OBJECT_NAME,OBJECT_ID,EPOCH,MEAN_MOTION,ECCENTRICITY,INCLINATION,RA_OF_ASC_NODE,ARG_OF_PERICENTER,MEAN_ANOMALY,EPHEMERIS_TYPE,CLASSIFICATION_TYPE,NORAD_CAT_ID,ELEMENT_SET_NO,REV_AT_EPOCH,BSTAR,MEAN_MOTION_DOT,MEAN_MOTION_DDOT
/// 2026-106A,2026-106A,2026-06-14T15:07:48.259488,15.11169557,.00147468,97.5103,247.7605,169.6213,190.5325,0,U,69097,999,459,.39221734E-3,.6535E-4,0
/// ";
///
/// // Parse, export, and parse again
/// let sgp4s = from_omm_csv_string(omm).unwrap();
/// let exported = to_omm_csv_string(&sgp4s).unwrap();
/// let reparsed = from_omm_csv_string(&exported).unwrap();
///
/// // Assert the round-trip catalog number and name
/// assert_eq!(reparsed.len(), 1);
/// assert_eq!(reparsed[0].gp.satellite_catalog_number, 69097);
/// assert_eq!(reparsed[0].gp.common_name, "2026-106A");
/// ```
///
/// # References
/// - [CCSDS Orbit Data Messages Specification](https://ccsds.org/Pubs/502x0b3e1.pdf)
/// - [CCSDS XML Specification for Navigation Data Messages](https://ccsds.org/Pubs/505x0b3e2.pdf)
/// - [Celestrak GP Data Formats](https://celestrak.org/NORAD/documentation/gp-data-formats.php)
#[cfg(feature = "csv")]
pub fn to_omm_csv_string(sgp4s: &[Sgp4]) -> Result<String, GpError> {
    // Write the header row, then one data row per element set
    let mut writer = WriterBuilder::new().from_writer(Vec::new());
    writer
        .write_record(OMM_CSV_HEADERS)
        .map_err(|_| GpError::OmmCsvWrite)?;
    for sgp4 in sgp4s {
        writer
            .write_record(gp_to_omm_csv_row(&sgp4.gp)?)
            .map_err(|_| GpError::OmmCsvWrite)?;
    }

    let bytes = writer.into_inner().map_err(|_| GpError::OmmCsvWrite)?;
    String::from_utf8(bytes).map_err(|_| GpError::OmmCsvWrite)
}

/// Writes a Celestrak-style CSV OMM file from a slice of [`Sgp4`] structs.
///
/// This function serializes the provided element sets with
/// [`to_omm_csv_string`] and writes the result to `omm_csv_file_path`.
///
/// # Arguments
/// * `sgp4s` - The SGP4 structs to export
/// * `omm_csv_file_path` - Destination path for the CSV file
///
/// # Returns
/// * `Ok(())` - If the file is written
/// * `Err(GpError)` - If a field cannot be written or the file cannot be written
///
/// # Errors
/// * [`GpError::NonFiniteValue`] - If a floating-point field is NaN or infinite
/// * [`GpError::InvalidOmmText`] - If OBJECT_NAME or OBJECT_ID contains a control character
/// * [`GpError::InvalidClassification`] - If a classification is not a printable ASCII character
/// * [`GpError::InvalidOmmEpoch`] - If an epoch calendar date or time of day is invalid
/// * [`GpError::OmmCsvWrite`] - If the in-memory CSV writer fails
/// * [`GpError::Io`] - If the file cannot be written
///
/// # Examples
/// ```rust
/// use mako_sgp4::gp::{from_omm_csv_file, from_omm_csv_string, to_omm_csv_file};
///
/// // Define an OMM CSV and parse it
/// let omm = "\
/// OBJECT_NAME,OBJECT_ID,EPOCH,MEAN_MOTION,ECCENTRICITY,INCLINATION,RA_OF_ASC_NODE,ARG_OF_PERICENTER,MEAN_ANOMALY,NORAD_CAT_ID,BSTAR,MEAN_MOTION_DOT,MEAN_MOTION_DDOT
/// 2026-106A,2026-106A,2026-06-14T15:07:48.259488,15.11169557,.00147468,97.5103,247.7605,169.6213,190.5325,69097,.39221734E-3,.6535E-4,0
/// ";
/// let sgp4s = from_omm_csv_string(omm).unwrap();
///
/// // Write the element sets to a temporary CSV file
/// let path = std::env::temp_dir().join("mako_sgp4_to_omm_csv_file.csv");
/// let path_str = path.to_str().unwrap();
/// to_omm_csv_file(&sgp4s, path_str).unwrap();
///
/// // Parse the written file
/// let reparsed = from_omm_csv_file(path_str).unwrap();
///
/// // Remove the temporary file
/// let _ = std::fs::remove_file(&path);
///
/// // Assert the round-trip catalog number and name
/// assert_eq!(reparsed.len(), 1);
/// assert_eq!(reparsed[0].gp.satellite_catalog_number, 69097);
/// assert_eq!(reparsed[0].gp.common_name, "2026-106A");
/// ```
///
/// # References
/// - [CCSDS Orbit Data Messages Specification](https://ccsds.org/Pubs/502x0b3e1.pdf)
/// - [CCSDS XML Specification for Navigation Data Messages](https://ccsds.org/Pubs/505x0b3e2.pdf)
/// - [Celestrak GP Data Formats](https://celestrak.org/NORAD/documentation/gp-data-formats.php)
#[cfg(feature = "csv")]
pub fn to_omm_csv_file(sgp4s: &[Sgp4], omm_csv_file_path: &str) -> Result<(), GpError> {
    let omm_csv_string = to_omm_csv_string(sgp4s)?;
    fs::write(omm_csv_file_path, omm_csv_string).map_err(|err| GpError::Io(err.to_string()))?;
    Ok(())
}

/// Parse an OMM EPOCH string into a UTC DateTime
///
/// Accepts an ISO-8601 date and time with optional fractional seconds and an
/// optional trailing Z. The date and time may be separated by T or a space.
///
/// # Arguments
/// * `epoch` - The EPOCH string from the OMM record
///
/// # Returns
/// * `Ok(DateTime)` - The epoch as a UTC datetime
/// * `Err(GpError)` - If the EPOCH string cannot be parsed
fn parse_omm_epoch(epoch: &str) -> Result<DateTime, GpError> {
    // Strip a trailing Z timezone marker
    let mut s = epoch.trim();
    if s.ends_with('Z') || s.ends_with('z') {
        s = &s[..s.len() - 1];
    }

    let (date, time) = if let Some((date, time)) = s.split_once('T') {
        (date, time)
    } else if let Some((date, time)) = s.split_once(' ') {
        (date, time)
    } else {
        return Err(GpError::InvalidOmmEpoch);
    };

    let date_parts: Vec<&str> = date.split('-').collect();
    let time_parts: Vec<&str> = time.split(':').collect();
    if date_parts.len() != 3 || time_parts.len() != 3 {
        return Err(GpError::InvalidOmmEpoch);
    }

    let year = date_parts[0]
        .parse::<i32>()
        .map_err(|_| GpError::InvalidOmmEpoch)?;
    let month = date_parts[1]
        .parse::<i32>()
        .map_err(|_| GpError::InvalidOmmEpoch)?;
    let day = date_parts[2]
        .parse::<i32>()
        .map_err(|_| GpError::InvalidOmmEpoch)?;

    let hour = time_parts[0]
        .parse::<i32>()
        .map_err(|_| GpError::InvalidOmmEpoch)?;
    let minute = time_parts[1]
        .parse::<i32>()
        .map_err(|_| GpError::InvalidOmmEpoch)?;
    let second = time_parts[2]
        .parse::<f64>()
        .map_err(|_| GpError::InvalidOmmEpoch)?;

    let datetime = DateTime {
        year,
        month,
        day,
        hour,
        minute,
        second,
        timezone: Timezone::UTC,
    };

    // Reject out-of-range calendar or clock fields (e.g. month 13 or hour 25)
    validate_datetime(&datetime).map_err(|_| GpError::InvalidOmmEpoch)?;

    Ok(datetime)
}

// ----------
// Unit Tests
// ----------
#[cfg(test)]
mod tests {
    use super::*;
    use serde::Deserialize;
    use std::collections::HashMap;
    use std::format;
    use std::string::{String, ToString};
    use std::vec::Vec;
    use toml::from_str;

    /// Reject a TLE whose two data lines name different catalog numbers
    ///
    /// # Panics
    /// * If parsing returns anything other than a catalog mismatch
    #[test]
    fn test_tle_catalog_mismatch() {
        let line1 = "1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921";
        let line2 = "2 25545  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537";
        let err = match from_tle_lines(line1, line2, None) {
            Err(err) => err,
            Ok(_) => panic!("expected MismatchedTleCatalog"),
        };
        assert_eq!(err, GpError::MismatchedTleCatalog);
    }

    /// Reject a TLE path that cannot be read
    ///
    /// # Panics
    /// * If the missing file returns anything other than an I/O error
    #[cfg(feature = "std")]
    #[test]
    fn test_tle_file_io_error() {
        let err = match from_tle_file("test/this_tle_file_does_not_exist.txt") {
            Err(err) => err,
            Ok(_) => panic!("expected GpError::Io"),
        };
        assert!(matches!(err, GpError::Io(_)));
    }

    /// Reject catalog numbers outside the TLE range
    ///
    /// # Panics
    /// * If a negative number or 340000 is accepted
    #[test]
    fn test_invalid_tle_catalog_number() {
        let err = match format_tle_catalog_number(-1) {
            Err(err) => err,
            Ok(_) => panic!("expected InvalidTLECatalogNumber"),
        };
        assert_eq!(err, GpError::InvalidTLECatalogNumber);

        let err = match format_tle_catalog_number(340000) {
            Err(err) => err,
            Ok(_) => panic!("expected InvalidTLECatalogNumber"),
        };
        assert_eq!(err, GpError::InvalidTLECatalogNumber);
    }

    /// Reject TLE epochs outside 1957 through 2056
    ///
    /// # Panics
    /// * If 1956, 2057, or an out-of-range month is accepted
    #[test]
    fn test_invalid_tle_datetime() {
        let mut epoch = DateTime {
            year: 1956,
            month: 12,
            day: 31,
            hour: 0,
            minute: 0,
            second: 0.0,
            timezone: Timezone::UTC,
        };
        let err = match format_tle_epoch(&epoch) {
            Err(err) => err,
            Ok(_) => panic!("expected InvalidTLEDateTime"),
        };
        assert_eq!(err, GpError::InvalidTLEDateTime);

        epoch.year = 2057;
        let err = match format_tle_epoch(&epoch) {
            Err(err) => err,
            Ok(_) => panic!("expected InvalidTLEDateTime"),
        };
        assert_eq!(err, GpError::InvalidTLEDateTime);

        // An out-of-range month must be rejected, not index past the days-per-month table
        for month in [0, 13, 14] {
            epoch.year = 2008;
            epoch.month = month;
            let err = match format_tle_epoch(&epoch) {
                Err(err) => err,
                Ok(_) => panic!("expected InvalidTLEDateTime for month {month}"),
            };
            assert_eq!(err, GpError::InvalidTLEDateTime);
        }
    }

    /// Errors display readable messages and expose wrapped causes
    ///
    /// # Panics
    /// * If a message or the source chain differs from the expected text
    #[test]
    fn test_error_display_and_source() {
        use crate::time::DateError;
        use core::error::Error;
        use std::boxed::Box;

        // Messages follow the variant docs
        assert_eq!(
            GpError::InvalidTleLine0.to_string(),
            "TLE line 0 is invalid"
        );
        assert_eq!(
            GpError::Io("no such file".to_string()).to_string(),
            "a file could not be read or written: no such file"
        );
        assert_eq!(
            Sgp4Error::InvalidMeanMotion.to_string(),
            "mean motion is less than or equal to zero"
        );
        assert_eq!(
            DateError::DateNotUTC.to_string(),
            "the datetime is not in UTC"
        );

        // A nested error exposes each cause through source()
        let err = GpError::Sgp4(Sgp4Error::InvalidDateTime(DateError::DateNotUTC));
        let mut chain = vec![err.to_string()];
        let mut source = err.source();
        while let Some(cause) = source {
            chain.push(cause.to_string());
            source = cause.source();
        }
        assert_eq!(
            chain,
            [
                "SGP4 initialization failed",
                "epoch or propagation datetime could not be converted to Julian date",
                "the datetime is not in UTC",
            ]
        );
        assert!(GpError::InvalidOmmCsv.source().is_none());

        // `?` converts each error type into Box<dyn Error>
        fn boxed(err: GpError) -> Result<(), Box<dyn Error>> {
            Err(err)?
        }
        assert_eq!(
            boxed(GpError::NonFiniteValue).unwrap_err().to_string(),
            "a floating-point GP field to be written is NaN or infinite"
        );
    }

    /// Format OMM numbers with leading zeros and full significant digits
    ///
    /// # Panics
    /// * If a formatted number differs from the expected text
    #[test]
    fn test_format_omm_numbers() {
        // Decimals keep the leading zero
        assert_eq!(format_omm_decimal(0.0006703), "0.0006703");
        assert_eq!(format_omm_decimal(-0.5), "-0.5");
        assert_eq!(format_omm_decimal(15.72125391), "15.72125391");
        assert_eq!(format_omm_decimal(0.0), "0");

        // Values that round to zero lose their sign, and huge values stay digits
        assert_eq!(format_omm_decimal(-1e-13), "0");
        assert_eq!(format_omm_decimal(2e296), format!("{:.0}", 2e296));

        // Scientific notation keeps a 0.d mantissa at any magnitude
        assert_eq!(format_omm_sci(3.9221734e-4), "0.39221734E-3");
        assert_eq!(format_omm_sci(-1.1606e-5), "-0.11606E-4");
        assert_eq!(format_omm_sci(1.2345000000000002e-10), "0.12345E-9");
        assert_eq!(format_omm_sci(0.5), "0.5E+0");
        assert_eq!(format_omm_sci(9.99999999999e-5), "0.1E-3");
        assert_eq!(format_omm_sci(5e-324), "0.4940656458E-323");
        assert_eq!(format_omm_sci(0.0), "0");

        // JSON rounds to significant digits, not decimal places
        #[cfg(feature = "json")]
        {
            assert_eq!(
                format_omm_json_number(1.2345000000000002e-10),
                Ok("1.2345e-10".to_string())
            );
            assert_eq!(
                format_omm_json_number(15.72125391),
                Ok("15.72125391".to_string())
            );
            assert_eq!(format_omm_json_number(0.0), Ok("0".to_string()));
        }

        // KVN and XML agree on the mean element theory
        let sgp4s = from_tle_string(
            "\
1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537
",
        )
        .expect("ISS TLE should parse");
        let kvn = to_omm_kvn_string(&sgp4s).expect("KVN should be written");
        assert!(kvn.contains("MEAN_ELEMENT_THEORY = SGP4\n"), "{kvn}");
        #[cfg(feature = "xml")]
        {
            let xml = to_omm_xml_string(&sgp4s).expect("XML should be written");
            assert!(xml.contains("<MEAN_ELEMENT_THEORY>SGP4</MEAN_ELEMENT_THEORY>"));
        }
    }

    /// Reject names, designators, and classifications that cannot be written safely
    ///
    /// # Panics
    /// * If a writer accepts an unsafe text field or panics
    #[test]
    fn test_export_rejects_bad_text() {
        let tle = "\
ISS (ZARYA)
1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537
";
        let with = |set: &dyn Fn(&mut GenPerturbElementSet)| {
            let mut sgp4s = from_tle_string(tle).expect("ISS TLE should parse");
            set(&mut sgp4s[0].gp);
            sgp4s
        };

        // TLE names must be printable ASCII, including the 24-byte cut point
        for name in [
            "a\u{c5}\u{c5}\u{c5}\u{c5}\u{c5}\u{c5}\u{c5}\u{c5}\u{c5}\u{c5}\u{c5}\u{c5}",
            "ONE\nTWO",
            "TAB\tNAME",
        ] {
            let sgp4s = with(&|gp| gp.common_name = name.to_string());
            assert_eq!(
                to_tle_string(&sgp4s),
                Err(GpError::InvalidTLEName),
                "{name:?}"
            );
        }

        // Long ASCII names are still truncated to 24 characters
        let sgp4s = with(&|gp| gp.common_name = "ABCDEFGHIJKLMNOPQRSTUVWXYZ".to_string());
        let exported = to_tle_string(&sgp4s).expect("long ASCII name should be written");
        assert_eq!(exported.lines().next(), Some("ABCDEFGHIJKLMNOPQRSTUVWX"));

        // TLE international designators must be printable ASCII
        let sgp4s = with(&|gp| gp.international_designator = "1998-067\u{c5}".to_string());
        assert_eq!(
            to_tle_string(&sgp4s),
            Err(GpError::InvalidTLEInternationalDesignator)
        );

        // Control characters in OMM text fields are rejected by every OMM writer
        let bad_text: [fn(&mut GenPerturbElementSet); 2] = [
            |gp| gp.common_name = "ONE\nTWO = 3".to_string(),
            |gp| gp.international_designator = "1998-067A\t".to_string(),
        ];
        for set in bad_text {
            let sgp4s = with(&set);
            let expected = Err(GpError::InvalidOmmText);
            assert_eq!(to_omm_kvn_string(&sgp4s), expected);
            #[cfg(feature = "xml")]
            assert_eq!(to_omm_xml_string(&sgp4s), expected);
            #[cfg(feature = "json")]
            assert_eq!(to_omm_json_string(&sgp4s), expected);
            #[cfg(feature = "csv")]
            assert_eq!(to_omm_csv_string(&sgp4s), expected);
        }

        // An unprintable classification is rejected rather than relabeled
        let sgp4s = with(&|gp| gp.classification = '\u{7}');
        let expected = Err(GpError::InvalidClassification);
        assert_eq!(to_tle_string(&sgp4s), expected);
        assert_eq!(to_omm_kvn_string(&sgp4s), expected);
        #[cfg(feature = "xml")]
        assert_eq!(to_omm_xml_string(&sgp4s), expected);
        #[cfg(feature = "json")]
        assert_eq!(to_omm_json_string(&sgp4s), expected);
        #[cfg(feature = "csv")]
        assert_eq!(to_omm_csv_string(&sgp4s), expected);
    }

    /// Write OMM epochs that round up to a whole minute as the next minute
    ///
    /// # Panics
    /// * If an epoch is written with a seconds field of 60, or an invalid epoch is accepted
    #[test]
    fn test_format_omm_epoch_rounding() {
        let mut epoch = DateTime {
            year: 2008,
            month: 12,
            day: 31,
            hour: 23,
            minute: 59,
            second: 59.9999999,
            timezone: Timezone::UTC,
        };
        assert_eq!(
            format_omm_epoch(&epoch),
            Ok("2009-01-01T00:00:00.000000".to_string())
        );

        epoch.second = 60.5;
        assert_eq!(
            format_omm_epoch(&epoch),
            Ok("2008-12-31T23:59:60.500000".to_string())
        );

        epoch.second = 7.25;
        assert_eq!(
            format_omm_epoch(&epoch),
            Ok("2008-12-31T23:59:07.250000".to_string())
        );

        epoch.month = 13;
        assert_eq!(format_omm_epoch(&epoch), Err(GpError::InvalidOmmEpoch));

        // Whole-second epochs across a day never write a seconds field of 60
        for second in 0..86400 {
            let datetime = dayofyr2utc(2008, 1.0 + second as f64 / 86400.0)
                .expect("day of year should convert");
            let text = format_omm_epoch(&datetime).expect("epoch should format");
            assert_ne!(&text[17..19], "60", "{text}");
        }
    }

    /// Reject NaN and infinite fields in every writer
    ///
    /// # Panics
    /// * If a writer accepts a non-finite field or panics
    #[test]
    fn test_export_rejects_non_finite() {
        let tle = "\
1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537
";
        let setters: [fn(&mut GenPerturbElementSet, f64); 9] = [
            |gp, v| gp.first_derivative_of_mean_motion_rev_per_day2 = v,
            |gp, v| gp.second_derivative_of_mean_motion_rev_per_day3 = v,
            |gp, v| gp.bstar = v,
            |gp, v| gp.inclination_deg = v,
            |gp, v| gp.right_ascension_of_ascending_node_deg = v,
            |gp, v| gp.eccentricity = v,
            |gp, v| gp.argument_of_perigee_deg = v,
            |gp, v| gp.mean_anomaly_deg = v,
            |gp, v| gp.mean_motion_rev_per_day = v,
        ];

        for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for (field, set) in setters.iter().enumerate() {
                let mut sgp4s = from_tle_string(tle).expect("ISS TLE should parse");
                set(&mut sgp4s[0].gp, value);
                let expected = Err(GpError::NonFiniteValue);

                assert_eq!(to_tle_string(&sgp4s), expected, "TLE field {field}");
                assert_eq!(to_omm_kvn_string(&sgp4s), expected, "KVN field {field}");
                #[cfg(feature = "xml")]
                assert_eq!(to_omm_xml_string(&sgp4s), expected, "XML field {field}");
                #[cfg(feature = "json")]
                assert_eq!(to_omm_json_string(&sgp4s), expected, "JSON field {field}");
                #[cfg(feature = "csv")]
                assert_eq!(to_omm_csv_string(&sgp4s), expected, "CSV field {field}");
            }
        }
    }

    /// Reject a TLE data line that is too short for a checksum
    ///
    /// # Panics
    /// * If the short line is accepted
    #[test]
    fn test_invalid_tle_line() {
        let err = match tle_line_with_checksum("1 25544U") {
            Err(err) => err,
            Ok(_) => panic!("expected InvalidTLELine"),
        };
        assert_eq!(err, GpError::InvalidTLELine);
    }

    /// Check TLE international designator length limits
    ///
    /// Launch numbers and piece designators that do not fit the TLE columns are
    /// rejected. Designators that fit are formatted into the eight-character field.
    ///
    /// # Panics
    /// * If an overlong designator is accepted or a fitting one is formatted wrong
    #[test]
    fn test_invalid_tle_international_designator() {
        let err = match format_tle_intl_des("2026-1234A") {
            Err(err) => err,
            Ok(_) => panic!("expected InvalidTLEInternationalDesignator"),
        };
        assert_eq!(err, GpError::InvalidTLEInternationalDesignator);

        let err = match format_tle_intl_des("2026-106ABCD") {
            Err(err) => err,
            Ok(_) => panic!("expected InvalidTLEInternationalDesignator"),
        };
        assert_eq!(err, GpError::InvalidTLEInternationalDesignator);

        let err = match format_tle_intl_des("ABCD-067A") {
            Err(err) => err,
            Ok(_) => panic!("expected InvalidTLEInternationalDesignator"),
        };
        assert_eq!(err, GpError::InvalidTLEInternationalDesignator);

        assert_eq!(format_tle_intl_des("1998-067A").unwrap(), "98067A  ");
        assert_eq!(format_tle_intl_des("2025-286AD").unwrap(), "25286AD ");
        assert_eq!(format_tle_intl_des("2025-001ABC").unwrap(), "25001ABC");
    }

    /// Reject OMM fields that are not the expected type
    ///
    /// # Panics
    /// * If a non-numeric mean motion or catalog id is accepted
    #[test]
    fn test_invalid_omm_field() {
        let err = match from_omm_kvn_string("MEAN_MOTION = not_a_number") {
            Err(err) => err,
            Ok(_) => panic!("expected InvalidOmmField"),
        };
        assert_eq!(err, GpError::InvalidOmmField);

        let err = match from_omm_kvn_string("NORAD_CAT_ID = abc") {
            Err(err) => err,
            Ok(_) => panic!("expected InvalidOmmField"),
        };
        assert_eq!(err, GpError::InvalidOmmField);

        // Floats must be finite, including the fields SGP4 never reads
        for value in ["NaN", "inf", "-infinity", "1e400"] {
            let kvn = format!("MEAN_MOTION_DOT = {value}");
            assert!(
                matches!(from_omm_kvn_string(&kvn), Err(GpError::InvalidOmmField)),
                "{value}"
            );
        }
    }

    /// Reject OMM epochs that are not a full UTC timestamp
    ///
    /// # Panics
    /// * If a non-date, a date without a time, or a bad clock time is accepted
    #[test]
    fn test_invalid_omm_epoch() {
        let err = match from_omm_kvn_string("EPOCH = not-an-epoch") {
            Err(err) => err,
            Ok(_) => panic!("expected InvalidOmmEpoch"),
        };
        assert_eq!(err, GpError::InvalidOmmEpoch);

        let err = match from_omm_kvn_string("EPOCH = 2026-06-14") {
            Err(err) => err,
            Ok(_) => panic!("expected InvalidOmmEpoch"),
        };
        assert_eq!(err, GpError::InvalidOmmEpoch);

        let err = match from_omm_kvn_string("EPOCH = 2026-06-14Txx:00:00") {
            Err(err) => err,
            Ok(_) => panic!("expected InvalidOmmEpoch"),
        };
        assert_eq!(err, GpError::InvalidOmmEpoch);

        // Out-of-range calendar and clock fields
        for epoch in [
            "2026-13-01T00:00:00",
            "2026-02-29T00:00:00",
            "2026-06-31T00:00:00",
            "2026-06-14T24:00:00",
            "2026-06-14T00:60:00",
            "2026-06-14T00:00:61.0",
        ] {
            let err = match from_omm_kvn_string(&format!("EPOCH = {epoch}\nMEAN_MOTION = 15.0")) {
                Err(err) => err,
                Ok(_) => panic!("expected InvalidOmmEpoch for {epoch}"),
            };
            assert_eq!(err, GpError::InvalidOmmEpoch, "{epoch}");
        }
    }

    /// Reject OMM XML that is not a document
    ///
    /// # Panics
    /// * If the bad text is accepted
    #[cfg(feature = "xml")]
    #[test]
    fn test_invalid_omm_xml() {
        let err = match from_omm_xml_string("<<<not xml") {
            Err(err) => err,
            Ok(_) => panic!("expected InvalidOmmXml"),
        };
        assert_eq!(err, GpError::InvalidOmmXml);
    }

    /// Reject OMM JSON that is not an object or an array of objects
    ///
    /// # Panics
    /// * If invalid JSON, a number, or an array of numbers is accepted
    #[cfg(feature = "json")]
    #[test]
    fn test_invalid_omm_json() {
        let err = match from_omm_json_string("not json") {
            Err(err) => err,
            Ok(_) => panic!("expected InvalidOmmJson"),
        };
        assert_eq!(err, GpError::InvalidOmmJson);

        let err = match from_omm_json_string("1") {
            Err(err) => err,
            Ok(_) => panic!("expected InvalidOmmJson"),
        };
        assert_eq!(err, GpError::InvalidOmmJson);

        let err = match from_omm_json_string("[1]") {
            Err(err) => err,
            Ok(_) => panic!("expected InvalidOmmJson"),
        };
        assert_eq!(err, GpError::InvalidOmmJson);
    }

    /// Reject OMM CSV whose rows do not match the header
    ///
    /// # Panics
    /// * If the short row is accepted
    #[cfg(feature = "csv")]
    #[test]
    fn test_invalid_omm_csv() {
        let err = match from_omm_csv_string("OBJECT_NAME,MEAN_MOTION\nonly_one_field") {
            Err(err) => err,
            Ok(_) => panic!("expected InvalidOmmCsv"),
        };
        assert_eq!(err, GpError::InvalidOmmCsv);
    }

    /// Reject an OMM path that cannot be read
    ///
    /// # Panics
    /// * If the missing file returns anything other than an I/O error
    #[cfg(feature = "std")]
    #[test]
    fn test_omm_file_io_error() {
        let err = match from_omm_kvn_file("test/this_omm_file_does_not_exist.txt") {
            Err(err) => err,
            Ok(_) => panic!("expected GpError::Io"),
        };
        assert!(matches!(err, GpError::Io(_)));
    }

    /// Expand a two-digit TLE year into 1957 through 2056
    ///
    /// # Panics
    /// * If a year maps to the wrong century
    #[test]
    fn test_tle_full_year() {
        assert_eq!(tle_full_year(0), 2000);
        assert_eq!(tle_full_year(25), 2025);
        assert_eq!(tle_full_year(56), 2056);
        assert_eq!(tle_full_year(57), 1957);
        assert_eq!(tle_full_year(98), 1998);
        assert_eq!(tle_full_year(99), 1999);
    }

    /// Convert between Alpha-5 digits and their numeric values
    ///
    /// Letters I and O are skipped. Values outside 10 through 33 have no letter.
    ///
    /// # Panics
    /// * If a letter or value maps to the wrong digit
    #[test]
    fn test_alpha5_digit() {
        assert_eq!(alpha5_digit('A'), Some(10));
        assert_eq!(alpha5_digit('H'), Some(17));
        assert_eq!(alpha5_digit('J'), Some(18));
        assert_eq!(alpha5_digit('N'), Some(22));
        assert_eq!(alpha5_digit('P'), Some(23));
        assert_eq!(alpha5_digit('Z'), Some(33));
        assert_eq!(alpha5_digit('a'), Some(10));
        assert_eq!(alpha5_digit('I'), None);
        assert_eq!(alpha5_digit('O'), None);
        assert_eq!(alpha5_digit('0'), None);

        assert_eq!(alpha5_letter(10), Some('A'));
        assert_eq!(alpha5_letter(17), Some('H'));
        assert_eq!(alpha5_letter(18), Some('J'));
        assert_eq!(alpha5_letter(22), Some('N'));
        assert_eq!(alpha5_letter(23), Some('P'));
        assert_eq!(alpha5_letter(33), Some('Z'));
        assert_eq!(alpha5_letter(9), None);
        assert_eq!(alpha5_letter(34), None);
    }

    /// Compute the checksum of a known TLE line
    ///
    /// # Panics
    /// * If the checksum is not 1
    #[test]
    fn test_checksum_calculation() {
        // Define the TLE line
        let tle_line1 = "1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921";

        // Calculate the checksum of the TLE line
        let checksum = calc_checksum(tle_line1);

        // Assert the checksum is correct
        assert_eq!(checksum, 1);
    }

    /// Accept a TLE line with the right checksum and reject a wrong one
    ///
    /// # Panics
    /// * If the valid line fails or the altered line passes
    #[test]
    fn test_checksum_comparison() {
        // Define the TLE line
        let tle_line1 = "1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921";
        let tle_line2 = "1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2922";

        // Calculate the checksum of the TLE line
        let checksum = tle_checksum(tle_line1);
        let checksum2 = tle_checksum(tle_line2);

        // Assert the checksum is correct
        assert!(checksum);
        assert!(!checksum2);
    }

    /// Report a TLE checksum mismatch as a warning, not an error
    ///
    /// # Panics
    /// * If a bad checksum fails the parse or is not flagged, or a good one is flagged
    #[test]
    fn test_tle_checksum_warning() {
        let line1 = "1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921";
        let line2 = "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537";
        let bad_line1 = "1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2922";

        let sgp4 = from_tle_lines(line1, line2, None).expect("valid TLE should parse");
        assert_eq!(sgp4.gp.tle_checksum_valid, Some(true));

        let sgp4 = from_tle_lines(bad_line1, line2, None).expect("bad checksum should still parse");
        assert_eq!(sgp4.gp.tle_checksum_valid, Some(false));
    }

    /// Reject TLE data lines with the wrong line number or non-ASCII characters
    ///
    /// # Panics
    /// * If a bad line is accepted or slicing a non-ASCII line panics
    #[test]
    fn test_invalid_tle_line_prefix_and_ascii() {
        let line1 = "1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921";
        let line2 = "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537";

        // Wrong line number digits, swapped lines, and a missing separator space
        let bad_line1 = line1.replacen('1', "3", 1);
        let bad_line2 = line2.replacen('2', "3", 1);
        let no_space_line1 = format!("10{}", &line1[2..]);
        assert!(matches!(
            from_tle_lines(&bad_line1, line2, None),
            Err(GpError::InvalidTleLine1)
        ));
        assert!(matches!(
            from_tle_lines(line1, &bad_line2, None),
            Err(GpError::InvalidTleLine2)
        ));
        assert!(matches!(
            from_tle_lines(line2, line1, None),
            Err(GpError::InvalidTleLine1)
        ));
        assert!(matches!(
            from_tle_lines(&no_space_line1, line2, None),
            Err(GpError::InvalidTleLine1)
        ));

        // 69-byte lines with a multibyte character across a field boundary
        let utf8_line1 = format!("{}\u{e9}{}", &line1[..62], &line1[64..]);
        let utf8_line2 = format!("{}\u{e9}{}", &line2[..15], &line2[17..]);
        assert_eq!(utf8_line1.len(), 69);
        assert_eq!(utf8_line2.len(), 69);
        assert!(matches!(
            from_tle_lines(&utf8_line1, line2, None),
            Err(GpError::InvalidTleLine1)
        ));
        assert!(matches!(
            from_tle_lines(line1, &utf8_line2, None),
            Err(GpError::InvalidTleLine2)
        ));
    }

    // -------------------------------------------------------
    // Structs for deserializing the TLE / OMM parsing test TOML
    // -------------------------------------------------------

    #[derive(Deserialize)]
    struct ParsingCases {
        test: HashMap<String, ParsingCase>,
    }

    #[derive(Deserialize)]
    struct ParsingCase {
        name: String,
        #[serde(default)]
        tle: String,
        #[serde(default)]
        omm_kvn: String,
        #[serde(default)]
        exception: bool,
        #[serde(default)]
        common_name: String,
        #[serde(default)]
        satellite_catalog_number: i32,
        #[serde(default)]
        classification: String,
        #[serde(default)]
        international_designator: String,
        #[serde(default)]
        epoch_datetime_year: i32,
        #[serde(default)]
        epoch_datetime_month: i32,
        #[serde(default)]
        epoch_datetime_day: i32,
        #[serde(default)]
        epoch_datetime_hour: i32,
        #[serde(default)]
        epoch_datetime_minute: i32,
        #[serde(default)]
        epoch_datetime_second: f64,
        #[serde(default)]
        first_derivative_of_mean_motion: f64,
        #[serde(default)]
        second_derivative_of_mean_motion: f64,
        #[serde(default)]
        bstar: f64,
        #[serde(default)]
        ephemeris_type: i32,
        #[serde(default)]
        element_set_number: i32,
        #[serde(default)]
        inclination: f64,
        #[serde(default)]
        right_ascension_of_ascending_node: f64,
        #[serde(default)]
        eccentricity: f64,
        #[serde(default)]
        argument_of_perigee: f64,
        #[serde(default)]
        mean_anomaly: f64,
        #[serde(default)]
        mean_motion: f64,
        #[serde(default)]
        revolution_number_at_epoch: i64,
    }

    // Absolute tolerance for parsed GP numeric fields.
    const TLE_PARSE_TOL: f64 = 1e-9;

    /// Compare one parsed numeric field with its expected value
    ///
    /// # Arguments
    /// * `key` - TOML case key, included in the failure message
    /// * `name` - Case description, included in the failure message
    /// * `source` - Parser that produced the value, included in the failure message
    /// * `label` - Field name, included in the failure message
    /// * `value` - Parsed number
    /// * `expected` - Number stored in the test case
    ///
    /// # Panics
    /// * If the absolute difference is at least the parse tolerance
    fn assert_near(key: &str, name: &str, source: &str, label: &str, value: f64, expected: f64) {
        assert!(
            (value - expected).abs() < TLE_PARSE_TOL,
            "{key} ({name}) via {source}: {label} mismatch {value} vs {expected}"
        );
    }

    /// Compare a parsed element set with one TOML case
    ///
    /// # Arguments
    /// * `key` - TOML case key, included in the failure message
    /// * `name` - Case description, included in the failure message
    /// * `source` - Parser that produced the element set
    /// * `gp` - Parsed element set
    /// * `case` - Expected fields
    ///
    /// # Panics
    /// * If any field differs from the case
    fn assert_gp_matches(
        key: &str,
        name: &str,
        source: &str,
        gp: &GenPerturbElementSet,
        case: &ParsingCase,
    ) {
        assert_eq!(
            gp.common_name, case.common_name,
            "{key} ({name}) via {source}: common_name"
        );
        assert_eq!(
            gp.satellite_catalog_number, case.satellite_catalog_number,
            "{key} ({name}) via {source}: satellite_catalog_number"
        );
        assert_eq!(
            gp.classification.to_string(),
            case.classification,
            "{key} ({name}) via {source}: classification"
        );
        assert_eq!(
            gp.international_designator, case.international_designator,
            "{key} ({name}) via {source}: international_designator"
        );
        assert_eq!(
            gp.epoch_datetime.year, case.epoch_datetime_year,
            "{key} ({name}) via {source}: epoch year"
        );
        assert_eq!(
            gp.epoch_datetime.month, case.epoch_datetime_month,
            "{key} ({name}) via {source}: epoch month"
        );
        assert_eq!(
            gp.epoch_datetime.day, case.epoch_datetime_day,
            "{key} ({name}) via {source}: epoch day"
        );
        assert_eq!(
            gp.epoch_datetime.hour, case.epoch_datetime_hour,
            "{key} ({name}) via {source}: epoch hour"
        );
        assert_eq!(
            gp.epoch_datetime.minute, case.epoch_datetime_minute,
            "{key} ({name}) via {source}: epoch minute"
        );
        assert_near(
            key,
            name,
            source,
            "epoch second",
            gp.epoch_datetime.second,
            case.epoch_datetime_second,
        );
        assert_near(
            key,
            name,
            source,
            "n-dot",
            gp.first_derivative_of_mean_motion_rev_per_day2,
            case.first_derivative_of_mean_motion,
        );
        assert_near(
            key,
            name,
            source,
            "n-ddot",
            gp.second_derivative_of_mean_motion_rev_per_day3,
            case.second_derivative_of_mean_motion,
        );
        assert_near(key, name, source, "bstar", gp.bstar, case.bstar);
        assert_eq!(
            gp.ephemeris_type, case.ephemeris_type,
            "{key} ({name}) via {source}: ephemeris_type"
        );
        assert_eq!(
            gp.element_set_number, case.element_set_number,
            "{key} ({name}) via {source}: element_set_number"
        );
        assert_near(
            key,
            name,
            source,
            "inclination",
            gp.inclination_deg,
            case.inclination,
        );
        assert_near(
            key,
            name,
            source,
            "raan",
            gp.right_ascension_of_ascending_node_deg,
            case.right_ascension_of_ascending_node,
        );
        assert_near(
            key,
            name,
            source,
            "eccentricity",
            gp.eccentricity,
            case.eccentricity,
        );
        assert_near(
            key,
            name,
            source,
            "argp",
            gp.argument_of_perigee_deg,
            case.argument_of_perigee,
        );
        assert_near(
            key,
            name,
            source,
            "mean anomaly",
            gp.mean_anomaly_deg,
            case.mean_anomaly,
        );
        assert_near(
            key,
            name,
            source,
            "mean motion",
            gp.mean_motion_rev_per_day,
            case.mean_motion,
        );
        assert_eq!(
            gp.revolution_number_at_epoch, case.revolution_number_at_epoch,
            "{key} ({name}) via {source}: revolution_number_at_epoch"
        );
    }

    /// Parse one TLE case, with or without a name line
    ///
    /// # Arguments
    /// * `tle` - TLE text from the test case
    ///
    /// # Returns
    /// * `Ok(Sgp4)` - Parsed propagator
    /// * `Err(GpError)` - If the TLE is invalid
    fn sgp4_from_case_tle(tle: &str) -> Result<Sgp4, GpError> {
        let lines: Vec<&str> = tle
            .lines()
            .map(str::trim)
            .filter(|l| !l.is_empty())
            .collect();
        if lines[0].starts_with('1') {
            from_tle_lines(lines[0], lines[1], None)
        } else {
            from_tle_lines(lines[1], lines[2], Some(lines[0]))
        }
    }

    /// Compare TLE parsing with the TOML cases and the fixture file
    ///
    /// Exception cases must fail. The other cases must match from lines, from a
    /// string, and from the fixture file.
    ///
    /// # Panics
    /// * If a case fails to parse or a field misses the expected value
    #[test]
    fn test_tle_parsing_cases() {
        let content = std::fs::read_to_string("test/tle_parsing_cases.toml")
            .expect("could not read test/tle_parsing_cases.toml");
        let cases: ParsingCases =
            from_str(&content).expect("could not parse test/tle_parsing_cases.toml");

        let from_file = from_tle_string(&read_fixture("test/tle_parsing_cases.txt"))
            .expect("could not read test/tle_parsing_cases.txt");
        let expected_file_count = cases.test.values().filter(|c| !c.exception).count();
        assert_eq!(
            from_file.len(),
            expected_file_count,
            "tle_parsing_cases.txt should contain one entry per non-error TOML case"
        );

        let mut keys: Vec<&String> = cases.test.keys().collect();
        keys.sort();

        for key in keys {
            let case = &cases.test[key];

            if case.exception {
                assert!(
                    sgp4_from_case_tle(&case.tle).is_err(),
                    "case {key} ({}): expected from_tle_lines to return Err",
                    case.name
                );
                assert!(
                    from_tle_string(&case.tle).is_err(),
                    "case {key} ({}): expected from_tle_string to return Err",
                    case.name
                );
                continue;
            }

            let from_lines = sgp4_from_case_tle(&case.tle).unwrap_or_else(|err| {
                panic!("case {key} ({}): from_tle_lines failed: {err:?}", case.name)
            });
            assert_gp_matches(key, &case.name, "from_tle_lines", &from_lines.gp, case);

            let from_string = from_tle_string(&case.tle).unwrap_or_else(|err| {
                panic!(
                    "case {key} ({}): from_tle_string failed: {err:?}",
                    case.name
                )
            });
            assert_eq!(
                from_string.len(),
                1,
                "case {key} ({}): expected one TLE from string",
                case.name
            );
            assert_gp_matches(key, &case.name, "from_tle_string", &from_string[0].gp, case);

            let file_match = from_file
                .iter()
                .find(|s| s.gp.satellite_catalog_number == case.satellite_catalog_number)
                .unwrap_or_else(|| {
                    panic!(
                        "case {key} ({}): catalog {} missing from tle_parsing_cases.txt parse",
                        case.name, case.satellite_catalog_number
                    )
                });
            assert_gp_matches(key, &case.name, "from_tle_file", &file_match.gp, case);
        }
    }

    /// Load the OMM parsing cases from TOML
    ///
    /// # Returns
    /// * `ParsingCases` - Parsed case file
    ///
    /// # Panics
    /// * If the file cannot be read or parsed
    fn load_omm_parsing_cases() -> ParsingCases {
        let content = std::fs::read_to_string("test/omm_parsing_cases.toml")
            .expect("could not read test/omm_parsing_cases.toml");
        from_str(&content).expect("could not parse test/omm_parsing_cases.toml")
    }

    /// Return OMM case keys in a stable order
    ///
    /// # Arguments
    /// * `cases` - Parsed OMM case file
    ///
    /// # Returns
    /// * `Vec<&String>` - Sorted case keys
    fn sorted_omm_keys(cases: &ParsingCases) -> Vec<&String> {
        let mut keys: Vec<&String> = cases.test.keys().collect();
        keys.sort();
        keys
    }

    /// Compare an OMM fixture parse with the non-error TOML cases
    ///
    /// # Arguments
    /// * `cases` - Parsed OMM case file
    /// * `from_file` - Propagators parsed from the fixture
    /// * `source` - Parser name, included in failure messages
    /// * `fixture` - Fixture file name, included in failure messages
    ///
    /// # Panics
    /// * If the record count differs or a catalog number is missing or mismatched
    #[cfg(any(feature = "xml", feature = "json", feature = "csv"))]
    fn assert_omm_file_matches_cases(
        cases: &ParsingCases,
        from_file: &[Sgp4],
        source: &str,
        fixture: &str,
    ) {
        let expected_file_count = cases.test.values().filter(|c| !c.exception).count();
        assert_eq!(
            from_file.len(),
            expected_file_count,
            "{fixture} should contain one entry per non-error TOML case"
        );

        for key in sorted_omm_keys(cases) {
            let case = &cases.test[key];
            if case.exception {
                continue;
            }

            let file_match = from_file
                .iter()
                .find(|s| s.gp.satellite_catalog_number == case.satellite_catalog_number)
                .unwrap_or_else(|| {
                    panic!(
                        "case {key} ({}): catalog {} missing from {fixture} parse",
                        case.name, case.satellite_catalog_number
                    )
                });
            assert_gp_matches(key, &case.name, source, &file_match.gp, case);
        }
    }

    /// Parse one KVN OMM case into a propagator
    ///
    /// # Arguments
    /// * `omm_kvn` - KVN text from the test case
    ///
    /// # Returns
    /// * `Ok(Sgp4)` - Parsed propagator
    /// * `Err(GpError)` - If the OMM is invalid
    fn sgp4_from_case_omm(omm_kvn: &str) -> Result<Sgp4, GpError> {
        let lines: Vec<&str> = omm_kvn
            .lines()
            .map(str::trim)
            .filter(|l| !l.is_empty())
            .collect();
        from_omm_kvn_lines(&lines)
    }

    /// Compare KVN OMM parsing with the TOML cases and the fixture file
    ///
    /// Exception cases must fail. The other cases must match from lines, from a
    /// string, and from the fixture file.
    ///
    /// # Panics
    /// * If a case fails to parse or a field misses the expected value
    #[test]
    fn test_omm_kvn_parsing_cases() {
        let cases = load_omm_parsing_cases();
        let from_file = from_omm_kvn_string(&read_fixture("test/omm_parsing_cases.txt"))
            .expect("could not parse test/omm_parsing_cases.txt");
        let expected_file_count = cases.test.values().filter(|c| !c.exception).count();
        assert_eq!(
            from_file.len(),
            expected_file_count,
            "omm_parsing_cases.txt should contain one entry per non-error TOML case"
        );

        for key in sorted_omm_keys(&cases) {
            let case = &cases.test[key];

            if case.exception {
                assert!(
                    sgp4_from_case_omm(&case.omm_kvn).is_err(),
                    "case {key} ({}): expected from_omm_kvn_lines to return Err",
                    case.name
                );
                assert!(
                    from_omm_kvn_string(&case.omm_kvn).is_err(),
                    "case {key} ({}): expected from_omm_kvn_string to return Err",
                    case.name
                );
                continue;
            }

            let from_lines = sgp4_from_case_omm(&case.omm_kvn).unwrap_or_else(|err| {
                panic!(
                    "case {key} ({}): from_omm_kvn_lines failed: {err:?}",
                    case.name
                )
            });
            assert_gp_matches(key, &case.name, "from_omm_kvn_lines", &from_lines.gp, case);

            let from_string = from_omm_kvn_string(&case.omm_kvn).unwrap_or_else(|err| {
                panic!(
                    "case {key} ({}): from_omm_kvn_string failed: {err:?}",
                    case.name
                )
            });
            assert_eq!(
                from_string.len(),
                1,
                "case {key} ({}): expected one OMM from string",
                case.name
            );
            assert_gp_matches(
                key,
                &case.name,
                "from_omm_kvn_string",
                &from_string[0].gp,
                case,
            );

            let file_match = from_file
                .iter()
                .find(|s| s.gp.satellite_catalog_number == case.satellite_catalog_number)
                .unwrap_or_else(|| {
                    panic!(
                        "case {key} ({}): catalog {} missing from omm_parsing_cases.txt parse",
                        case.name, case.satellite_catalog_number
                    )
                });
            assert_gp_matches(key, &case.name, "from_omm_kvn_file", &file_match.gp, case);
        }
    }

    /// Compare XML OMM parsing with the TOML cases and the fixture file
    ///
    /// # Panics
    /// * If the fixture fails to parse or a field misses the expected value
    #[cfg(feature = "xml")]
    #[test]
    fn test_omm_xml_parsing_cases() {
        let cases = load_omm_parsing_cases();
        let from_xml_file = from_omm_xml_string(&read_fixture("test/omm_parsing_cases.xml"))
            .expect("could not parse test/omm_parsing_cases.xml");
        assert_omm_file_matches_cases(
            &cases,
            &from_xml_file,
            "from_omm_xml_string",
            "omm_parsing_cases.xml",
        );
    }

    /// Compare JSON OMM parsing with the TOML cases and the fixture file
    ///
    /// # Panics
    /// * If the fixture fails to parse or a field misses the expected value
    #[cfg(feature = "json")]
    #[test]
    fn test_omm_json_parsing_cases() {
        let cases = load_omm_parsing_cases();
        let from_json_file = from_omm_json_string(&read_fixture("test/omm_parsing_cases.json"))
            .expect("could not parse test/omm_parsing_cases.json");
        assert_omm_file_matches_cases(
            &cases,
            &from_json_file,
            "from_omm_json_string",
            "omm_parsing_cases.json",
        );
    }

    /// Compare CSV OMM parsing with the TOML cases and the fixture file
    ///
    /// # Panics
    /// * If the fixture fails to parse or a field misses the expected value
    #[cfg(feature = "csv")]
    #[test]
    fn test_omm_csv_parsing_cases() {
        let cases = load_omm_parsing_cases();
        let from_csv_file = from_omm_csv_file("test/omm_parsing_cases.csv")
            .expect("could not parse test/omm_parsing_cases.csv");
        assert_omm_file_matches_cases(
            &cases,
            &from_csv_file,
            "from_omm_csv_file",
            "omm_parsing_cases.csv",
        );
    }

    /// Compare two element sets field by field
    ///
    /// # Arguments
    /// * `label` - Record label, included in the failure message
    /// * `original` - Element set before export
    /// * `exported` - Element set parsed from the export
    ///
    /// # Panics
    /// * If any field differs
    fn assert_gp_eq(label: &str, original: &GenPerturbElementSet, exported: &GenPerturbElementSet) {
        assert_eq!(
            original.common_name, exported.common_name,
            "{label}: common_name"
        );
        assert_eq!(
            original.satellite_catalog_number, exported.satellite_catalog_number,
            "{label}: satellite_catalog_number"
        );
        assert_eq!(
            original.classification, exported.classification,
            "{label}: classification"
        );
        assert_eq!(
            original.international_designator, exported.international_designator,
            "{label}: international_designator"
        );
        assert_eq!(
            original.epoch_datetime.year, exported.epoch_datetime.year,
            "{label}: epoch year"
        );
        assert_eq!(
            original.epoch_datetime.month, exported.epoch_datetime.month,
            "{label}: epoch month"
        );
        assert_eq!(
            original.epoch_datetime.day, exported.epoch_datetime.day,
            "{label}: epoch day"
        );
        assert_eq!(
            original.epoch_datetime.hour, exported.epoch_datetime.hour,
            "{label}: epoch hour"
        );
        assert_eq!(
            original.epoch_datetime.minute, exported.epoch_datetime.minute,
            "{label}: epoch minute"
        );
        assert!(
            (original.epoch_datetime.second - exported.epoch_datetime.second).abs() < TLE_PARSE_TOL,
            "{label}: epoch second {} vs {}",
            original.epoch_datetime.second,
            exported.epoch_datetime.second
        );
        assert!(
            (original.first_derivative_of_mean_motion_rev_per_day2
                - exported.first_derivative_of_mean_motion_rev_per_day2)
                .abs()
                < TLE_PARSE_TOL,
            "{label}: n-dot"
        );
        assert!(
            (original.second_derivative_of_mean_motion_rev_per_day3
                - exported.second_derivative_of_mean_motion_rev_per_day3)
                .abs()
                < TLE_PARSE_TOL,
            "{label}: n-ddot"
        );
        assert!(
            (original.bstar - exported.bstar).abs() < TLE_PARSE_TOL,
            "{label}: bstar"
        );
        assert_eq!(
            original.ephemeris_type, exported.ephemeris_type,
            "{label}: ephemeris_type"
        );
        assert_eq!(
            original.element_set_number, exported.element_set_number,
            "{label}: element_set_number"
        );
        assert!(
            (original.inclination_deg - exported.inclination_deg).abs() < TLE_PARSE_TOL,
            "{label}: inclination"
        );
        assert!(
            (original.right_ascension_of_ascending_node_deg
                - exported.right_ascension_of_ascending_node_deg)
                .abs()
                < TLE_PARSE_TOL,
            "{label}: raan"
        );
        assert!(
            (original.eccentricity - exported.eccentricity).abs() < TLE_PARSE_TOL,
            "{label}: eccentricity"
        );
        assert!(
            (original.argument_of_perigee_deg - exported.argument_of_perigee_deg).abs()
                < TLE_PARSE_TOL,
            "{label}: argp"
        );
        assert!(
            (original.mean_anomaly_deg - exported.mean_anomaly_deg).abs() < TLE_PARSE_TOL,
            "{label}: mean anomaly"
        );
        assert!(
            (original.mean_motion_rev_per_day - exported.mean_motion_rev_per_day).abs()
                < TLE_PARSE_TOL,
            "{label}: mean motion"
        );
        assert_eq!(
            original.revolution_number_at_epoch, exported.revolution_number_at_epoch,
            "{label}: revolution_number_at_epoch"
        );
    }

    /// Read a test fixture file into a string
    ///
    /// Fixtures are parsed with the string parsers so these tests also run
    /// without the `std` feature.
    ///
    /// # Arguments
    /// * `path` - Fixture path relative to the crate root
    ///
    /// # Returns
    /// * `String` - The fixture contents
    ///
    /// # Panics
    /// * If the file cannot be read
    fn read_fixture(path: &str) -> String {
        std::fs::read_to_string(path).unwrap_or_else(|err| panic!("could not read {path}: {err}"))
    }

    /// Create the export directory and return a path inside it
    ///
    /// # Arguments
    /// * `file_name` - File name under test/export
    ///
    /// # Returns
    /// * `String` - Path of the export file
    ///
    /// # Panics
    /// * If the directory cannot be created or the path is not valid UTF-8
    #[cfg(feature = "std")]
    fn export_test_path(file_name: &str) -> String {
        let dir = std::path::Path::new("test/export");
        std::fs::create_dir_all(dir).expect("could not create test/export");
        dir.join(file_name)
            .to_str()
            .expect("export path is valid UTF-8")
            .to_string()
    }

    /// Export no propagators as an empty KVN string
    ///
    /// # Panics
    /// * If the export is not empty
    #[test]
    fn test_omm_kvn_export_empty() {
        // An empty slice should produce an empty KVN string
        let exported = to_omm_kvn_string(&[]).unwrap();
        assert_eq!(exported, "");
    }

    /// Export KVN text and parse it back to the same element sets
    ///
    /// # Panics
    /// * If a record count or field differs
    #[test]
    fn test_omm_kvn_export_string_roundtrip() {
        // Parse the KVN test file, export, and parse the export
        let original = from_omm_kvn_string(&read_fixture("test/omm_parsing_cases.txt"))
            .expect("could not parse test/omm_parsing_cases.txt");
        let exported = to_omm_kvn_string(&original).unwrap();
        let reparsed = from_omm_kvn_string(&exported).unwrap();

        assert_eq!(original.len(), reparsed.len());
        for (i, (a, b)) in original.iter().zip(reparsed.iter()).enumerate() {
            assert_gp_eq(&format!("record {i}"), &a.gp, &b.gp);
        }
    }

    /// Write KVN to a file and parse it back to the same element sets
    ///
    /// # Panics
    /// * If the file cannot be written or a field differs
    #[cfg(feature = "std")]
    #[test]
    fn test_omm_kvn_export_file_roundtrip() {
        // Parse the KVN test file and write it back out
        let original = from_omm_kvn_string(&read_fixture("test/omm_parsing_cases.txt"))
            .expect("could not parse test/omm_parsing_cases.txt");
        let out_path = export_test_path("omm_kvn.txt");
        to_omm_kvn_file(&original, &out_path).expect("could not write exported KVN file");

        // Parse the written file and compare GP fields
        let reparsed = from_omm_kvn_file(&out_path).expect("could not parse exported KVN file");

        assert_eq!(original.len(), reparsed.len());
        for (i, (a, b)) in original.iter().zip(reparsed.iter()).enumerate() {
            assert_gp_eq(&format!("record {i}"), &a.gp, &b.gp);
        }
    }

    /// Export no propagators as an XML document with no OMM records
    ///
    /// # Panics
    /// * If the exported document parses as a non-empty list
    #[cfg(feature = "xml")]
    #[test]
    fn test_omm_xml_export_empty() {
        // An empty slice should produce an NDM document with no OMM records
        let exported = to_omm_xml_string(&[]).unwrap();
        let reparsed = from_omm_xml_string(&exported).unwrap();
        assert!(reparsed.is_empty());
    }

    /// Export XML text and parse it back to the same element sets
    ///
    /// # Panics
    /// * If a record count or field differs
    #[cfg(feature = "xml")]
    #[test]
    fn test_omm_xml_export_string_roundtrip() {
        // Parse the XML test file, export, and parse the export
        let original = from_omm_xml_string(&read_fixture("test/omm_parsing_cases.xml"))
            .expect("could not parse test/omm_parsing_cases.xml");
        let exported = to_omm_xml_string(&original).unwrap();
        let reparsed = from_omm_xml_string(&exported).unwrap();

        assert_eq!(original.len(), reparsed.len());
        for (i, (a, b)) in original.iter().zip(reparsed.iter()).enumerate() {
            assert_gp_eq(&format!("record {i}"), &a.gp, &b.gp);
        }
    }

    /// Write XML to a file and parse it back to the same element sets
    ///
    /// # Panics
    /// * If the file cannot be written or a field differs
    #[cfg(all(feature = "xml", feature = "std"))]
    #[test]
    fn test_omm_xml_export_file_roundtrip() {
        // Parse the XML test file and write it back out
        let original = from_omm_xml_string(&read_fixture("test/omm_parsing_cases.xml"))
            .expect("could not parse test/omm_parsing_cases.xml");
        let out_path = export_test_path("omm_xml.xml");
        to_omm_xml_file(&original, &out_path).expect("could not write exported XML file");

        // Parse the written file and compare GP fields
        let reparsed = from_omm_xml_file(&out_path).expect("could not parse exported XML file");

        assert_eq!(original.len(), reparsed.len());
        for (i, (a, b)) in original.iter().zip(reparsed.iter()).enumerate() {
            assert_gp_eq(&format!("record {i}"), &a.gp, &b.gp);
        }
    }

    /// Export no propagators as an empty JSON array
    ///
    /// # Panics
    /// * If the exported array parses as a non-empty list
    #[cfg(feature = "json")]
    #[test]
    fn test_omm_json_export_empty() {
        // An empty slice should produce an empty JSON array
        let exported = to_omm_json_string(&[]).unwrap();
        let reparsed = from_omm_json_string(&exported).unwrap();
        assert!(reparsed.is_empty());
    }

    /// Export JSON text and parse it back to the same element sets
    ///
    /// # Panics
    /// * If a record count or field differs
    #[cfg(feature = "json")]
    #[test]
    fn test_omm_json_export_string_roundtrip() {
        // Parse the JSON test file, export, and parse the export
        let original = from_omm_json_string(&read_fixture("test/omm_parsing_cases.json"))
            .expect("could not parse test/omm_parsing_cases.json");
        let exported = to_omm_json_string(&original).unwrap();
        let reparsed = from_omm_json_string(&exported).unwrap();

        assert_eq!(original.len(), reparsed.len());
        for (i, (a, b)) in original.iter().zip(reparsed.iter()).enumerate() {
            assert_gp_eq(&format!("record {i}"), &a.gp, &b.gp);
        }
    }

    /// Write JSON to a file and parse it back to the same element sets
    ///
    /// # Panics
    /// * If the file cannot be written or a field differs
    #[cfg(all(feature = "json", feature = "std"))]
    #[test]
    fn test_omm_json_export_file_roundtrip() {
        // Parse the JSON test file and write it back out
        let original = from_omm_json_string(&read_fixture("test/omm_parsing_cases.json"))
            .expect("could not parse test/omm_parsing_cases.json");
        let out_path = export_test_path("omm_json.json");
        to_omm_json_file(&original, &out_path).expect("could not write exported JSON file");

        // Parse the written file and compare GP fields
        let reparsed = from_omm_json_file(&out_path).expect("could not parse exported JSON file");

        assert_eq!(original.len(), reparsed.len());
        for (i, (a, b)) in original.iter().zip(reparsed.iter()).enumerate() {
            assert_gp_eq(&format!("record {i}"), &a.gp, &b.gp);
        }
    }

    /// Export no propagators as a header-only CSV
    ///
    /// # Panics
    /// * If the exported CSV parses as a non-empty list
    #[cfg(feature = "csv")]
    #[test]
    fn test_omm_csv_export_empty() {
        // An empty slice should produce a header-only CSV
        let exported = to_omm_csv_string(&[]).unwrap();
        let reparsed = from_omm_csv_string(&exported).unwrap();
        assert!(reparsed.is_empty());
    }

    /// Export CSV text and parse it back to the same element sets
    ///
    /// # Panics
    /// * If a record count or field differs
    #[cfg(feature = "csv")]
    #[test]
    fn test_omm_csv_export_string_roundtrip() {
        // Parse the CSV test file, export, and parse the export
        let original = from_omm_csv_file("test/omm_parsing_cases.csv")
            .expect("could not parse test/omm_parsing_cases.csv");
        let exported = to_omm_csv_string(&original).unwrap();
        let reparsed = from_omm_csv_string(&exported).unwrap();

        assert_eq!(original.len(), reparsed.len());
        for (i, (a, b)) in original.iter().zip(reparsed.iter()).enumerate() {
            assert_gp_eq(&format!("record {i}"), &a.gp, &b.gp);
        }
    }

    /// Write CSV to a file and parse it back to the same element sets
    ///
    /// # Panics
    /// * If the file cannot be written or a field differs
    #[cfg(feature = "csv")]
    #[test]
    fn test_omm_csv_export_file_roundtrip() {
        // Parse the CSV test file and write it back out
        let original = from_omm_csv_file("test/omm_parsing_cases.csv")
            .expect("could not parse test/omm_parsing_cases.csv");
        let out_path = export_test_path("omm_csv.csv");
        to_omm_csv_file(&original, &out_path).expect("could not write exported CSV file");

        // Parse the written file and compare GP fields
        let reparsed = from_omm_csv_file(&out_path).expect("could not parse exported CSV file");

        assert_eq!(original.len(), reparsed.len());
        for (i, (a, b)) in original.iter().zip(reparsed.iter()).enumerate() {
            assert_gp_eq(&format!("record {i}"), &a.gp, &b.gp);
        }
    }

    /// Export no propagators as an empty TLE string
    ///
    /// # Panics
    /// * If the export fails or is not empty
    #[test]
    fn test_tle_export_empty() {
        // An empty slice should produce an empty TLE string
        let exported = to_tle_string(&[]).expect("empty TLE export should succeed");
        assert_eq!(exported, "");
    }

    /// Export TLE text and parse it back to the same element sets
    ///
    /// # Panics
    /// * If a record count or field differs
    #[test]
    fn test_tle_export_string_roundtrip() {
        // Parse the TLE test file, export, and parse the export
        let original = from_tle_string(&read_fixture("test/tle_parsing_cases.txt"))
            .expect("could not read test/tle_parsing_cases.txt");
        let exported = to_tle_string(&original).expect("TLE export should succeed");
        let reparsed = from_tle_string(&exported).expect("exported TLE string should parse");

        assert_eq!(original.len(), reparsed.len());
        for (i, (a, b)) in original.iter().zip(reparsed.iter()).enumerate() {
            assert_gp_eq(&format!("record {i}"), &a.gp, &b.gp);
        }
    }

    /// Write a TLE file and parse it back to the same element sets
    ///
    /// # Panics
    /// * If the file cannot be written or a field differs
    #[cfg(feature = "std")]
    #[test]
    fn test_tle_export_file_roundtrip() {
        // Parse the TLE test file and write it back out
        let original = from_tle_string(&read_fixture("test/tle_parsing_cases.txt"))
            .expect("could not read test/tle_parsing_cases.txt");
        let out_path = export_test_path("tle.txt");
        to_tle_file(&original, &out_path).expect("TLE file export should succeed");

        // Parse the written file and compare GP fields
        let reparsed = from_tle_file(&out_path).expect("could not parse exported TLE file");

        assert_eq!(original.len(), reparsed.len());
        for (i, (a, b)) in original.iter().zip(reparsed.iter()).enumerate() {
            assert_gp_eq(&format!("record {i}"), &a.gp, &b.gp);
        }
    }

    /// Check exported TLE line length, checksum, and name length
    ///
    /// Data lines must be 69 characters and pass the checksum. Name lines must be
    /// non-empty and at most 24 characters.
    ///
    /// # Panics
    /// * If a line has the wrong length or a bad checksum
    #[test]
    fn test_tle_export_line_format() {
        // Exported data lines must be 69 characters and pass the checksum
        let original = from_tle_string(&read_fixture("test/tle_parsing_cases.txt"))
            .expect("could not read test/tle_parsing_cases.txt");
        let exported = to_tle_string(&original).expect("TLE export should succeed");

        for line in exported.lines() {
            if line.starts_with('1') || line.starts_with('2') {
                assert_eq!(line.len(), 69, "TLE data line length: {line}");
                assert!(tle_checksum(line), "TLE checksum: {line}");
            } else {
                assert!(!line.is_empty() && line.len() <= 24, "TLE name: {line}");
            }
        }
    }

    /// Read a 3-line TLE whose name starts with a 1
    ///
    /// # Panics
    /// * If the name is dropped or the entry is read as a 2-line TLE
    #[test]
    fn test_tle_name_starting_with_one() {
        let tle = "\
1KUNS-PF
1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537
";
        let sgp4s = from_tle_string(tle).expect("TLE should parse");
        assert_eq!(sgp4s.len(), 1);
        assert_eq!(sgp4s[0].gp.common_name, "1KUNS-PF");

        // The name survives a write and read back
        let reparsed = from_tle_string(&to_tle_string(&sgp4s).expect("TLE should be written"))
            .expect("written TLE should parse");
        assert_eq!(reparsed[0].gp.common_name, "1KUNS-PF");
    }

    /// Check TLE field strictness
    ///
    /// Alpha-5 catalogs need four digits, years, element set numbers and
    /// revolution numbers must be digits, assumed-decimal fields keep their
    /// column positions, sign columns take only a space, + or -, ndot must
    /// stay finite once doubled, and a space-signed exponent is accepted.
    ///
    /// # Panics
    /// * If a malformed field is accepted or a valid one is rejected or misread
    #[test]
    fn test_tle_field_strictness() {
        let line1 = "1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921";
        let line2 = "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537";

        // Replace columns of a data line and fix its checksum
        let edit = |line: &str, start: usize, text: &str| {
            let mut edited = line[..68].to_string();
            edited.replace_range(start..start + text.len(), text);
            tle_line_with_checksum(&edited).expect("edited line should be 68 characters")
        };
        let parse = |l1: &str, l2: &str| from_tle_lines(l1, l2, None);

        // Malformed catalogs, years and sign columns are rejected
        assert_eq!(parse_tle_catalog("A-001"), None);
        assert_eq!(parse_tle_catalog("   A1"), None);
        assert_eq!(parse_tle_catalog("A0001"), Some(100001));
        assert!(matches!(
            parse(&edit(line1, 9, "-5067A"), line2),
            Err(GpError::InvalidTleLine1)
        ));
        assert!(matches!(
            parse(&edit(line1, 18, "-8"), line2),
            Err(GpError::InvalidTleLine1)
        ));
        assert!(matches!(
            parse(&edit(line1, 53, "x11606-4"), line2),
            Err(GpError::InvalidTleLine1)
        ));
        assert!(matches!(
            parse(line1, &edit(line2, 26, "1e-5   ")),
            Err(GpError::InvalidTleLine2)
        ));
        assert!(matches!(
            parse(&edit(line1, 33, "       NaN"), line2),
            Err(GpError::InvalidTleLine1)
        ));

        // A finite ndot that overflows when doubled is rejected
        assert!(matches!(
            parse(&edit(line1, 33, "     1e308"), line2),
            Err(GpError::InvalidTleLine1)
        ));

        // Signed element set and revolution numbers are rejected
        assert!(matches!(
            parse(&edit(line1, 64, " -92"), line2),
            Err(GpError::InvalidTleLine1)
        ));
        assert!(matches!(
            parse(line1, &edit(line2, 63, "-3537")),
            Err(GpError::InvalidTleLine2)
        ));

        // A leading space in an assumed-decimal field is a zero
        let sgp4 = parse(line1, &edit(line2, 26, " 006703")).expect("spaced eccentricity");
        assert_eq!(sgp4.gp.eccentricity, 0.0006703);

        // A space-signed exponent is positive
        let sgp4 = parse(&edit(line1, 53, " 11606 0"), line2).expect("space-signed exponent");
        assert!((sgp4.gp.bstar - 0.11606).abs() < 1e-15);
    }

    /// Round TLE epochs onto the 1e-8 day grid before writing
    ///
    /// # Panics
    /// * If a year-end or leap-second epoch is written as an unparsable day, or
    ///   an epoch that rounds into 2057 is accepted
    #[test]
    fn test_format_tle_epoch_rounding() {
        let at = |year, second| DateTime {
            year,
            month: 12,
            day: 31,
            hour: 23,
            minute: 59,
            second,
            timezone: Timezone::UTC,
        };
        assert_eq!(
            format_tle_epoch(&at(2023, 59.999999)).unwrap(),
            "24001.00000000"
        );
        assert_eq!(
            format_tle_epoch(&at(2024, 59.999999)).unwrap(),
            "25001.00000000"
        );
        assert_eq!(format_tle_epoch(&at(2023, 60.5)).unwrap(), "24001.00000579");
        assert_eq!(format_tle_epoch(&at(2023, 59.0)).unwrap(), "23365.99998843");
        assert_eq!(
            format_tle_epoch(&at(2056, 59.999999)),
            Err(GpError::InvalidTLEDateTime)
        );
    }

    /// Clamp TLE exponential fields that do not fit one exponent digit
    ///
    /// # Panics
    /// * If a huge or tiny value is written as anything but the clamped field
    #[test]
    fn test_format_tle_exp_clamp() {
        assert_eq!(format_tle_exp(-1.1606e-5), "-11606-4");
        assert_eq!(format_tle_exp(1e308), " 99999+9");
        assert_eq!(format_tle_exp(-1e20), "-99999+9");
        assert_eq!(format_tle_exp(1e-320), " 00000+0");
    }

    /// Parse KVN text with leading COMMENT lines and bracketed names
    ///
    /// # Panics
    /// * If a leading comment breaks parsing, a name loses its brackets, or
    ///   an overflowing derivative is accepted
    #[test]
    fn test_omm_kvn_comments_and_brackets() {
        let sgp4s = from_tle_string(
            "\
NOAA 19 [+]
1 25544U 98067A   08264.51782528 -.00002182 -00100-2 -11606-4 0  2921
2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537
",
        )
        .expect("TLE should parse");
        let kvn = format!(
            "COMMENT leading comment\n{}",
            to_omm_kvn_string(&sgp4s).expect("KVN should be written")
        );
        let parsed = from_omm_kvn_string(&kvn).expect("KVN with a leading comment");
        assert_eq!(parsed.len(), 1);
        assert_eq!(parsed[0].gp.common_name, "NOAA 19 [+]");

        // Numeric fields still accept trailing units
        let motion: f64 = omm_typed_value(Some("15.5 [rev/day]".to_string()), "MEAN_MOTION")
            .expect("units are stripped");
        assert_eq!(motion, 15.5);

        // A finite derivative that overflows when scaled is rejected
        for (key, value) in [("MEAN_MOTION_DOT", "1e308"), ("MEAN_MOTION_DDOT", "5e307")] {
            let original = kvn
                .lines()
                .find(|l| l.starts_with(key) && l[key.len()..].starts_with([' ', '=']))
                .expect("field is written");
            let edited = kvn.replace(original, &format!("{key} = {value}"));
            assert_eq!(from_omm_kvn_string(&edited), Err(GpError::InvalidOmmField));
        }
    }

    /// Use type defaults when a KVN field is missing
    ///
    /// Numbers default to 0, strings to empty, and classification to U.
    ///
    /// # Panics
    /// * If a missing field returns another default
    #[test]
    fn test_kvn_parse_defaults() {
        // Define an empty OMM record
        let lines: [&str; 0] = [];

        // Parse missing fields
        let name: String =
            omm_typed_value(kvn_lookup(&lines, "OBJECT_NAME"), "OBJECT_NAME").unwrap();
        let catalog: i32 =
            omm_typed_value(kvn_lookup(&lines, "NORAD_CAT_ID"), "NORAD_CAT_ID").unwrap();
        let rev: i64 = omm_typed_value(kvn_lookup(&lines, "REV_AT_EPOCH"), "REV_AT_EPOCH").unwrap();
        let motion: f64 =
            omm_typed_value(kvn_lookup(&lines, "MEAN_MOTION"), "MEAN_MOTION").unwrap();
        let class: char = omm_typed_value(
            kvn_lookup(&lines, "CLASSIFICATION_TYPE"),
            "CLASSIFICATION_TYPE",
        )
        .unwrap();

        // Assert numeric fields default to 0, strings to empty, classification to U
        assert_eq!(name, "");
        assert_eq!(catalog, 0);
        assert_eq!(rev, 0);
        assert_eq!(motion, 0.0);
        assert_eq!(class, 'U');
    }
}

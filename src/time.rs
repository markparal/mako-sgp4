//! Module for datetime representation and calendar conversions used by GP
//! parsing and SGP4 propagation (UTC Julian / Modified Julian dates).

// ------------------
// External Libraries
// ------------------
use core::fmt;

// ------------------
// Internal Libraries
// ------------------
use crate::math::{floor, round};

// -------
// Structs
// -------

/// A datetime structure
///
/// Represents a point in time with year, month, day, hour, minute, second
/// components, and an associated timezone.
///
/// # Examples
/// ```rust
/// use mako_sgp4::time::{DateTime, Timezone};
///
/// // Define a UTC datetime (required by Julian-date conversions)
/// let datetime = DateTime {
///     year: 2000,
///     month: 1,
///     day: 1,
///     hour: 12,
///     minute: 0,
///     second: 0.0,
///     timezone: Timezone::UTC,
/// };
///
/// // Assert the calendar components
/// assert_eq!(datetime.year, 2000);
/// assert_eq!(datetime.timezone, Timezone::UTC);
/// ```
#[derive(Default, Debug, Clone, PartialEq, Copy)]
pub struct DateTime {
    /// The year
    pub year: i32,

    /// The month (1-12)
    pub month: i32,

    /// The day of month (1-31)
    pub day: i32,

    /// The hour (0-23)
    pub hour: i32,

    /// The minute (0-59)
    pub minute: i32,

    /// The second with fractional component (0.0-59.999...)
    pub second: f64,

    /// The timezone associated with this datetime
    pub timezone: Timezone,
}

// -----
// Enums
// -----

/// Date conversion errors
///
/// Errors that can occur during Julian-date and day-of-year conversions.
///
/// # Examples
/// ```rust
/// use mako_sgp4::time::{DateError, DateTime, Timezone, utc2jday};
///
/// // Julian conversion requires a Gregorian date
/// let datetime = DateTime {
///     year: 1500,
///     month: 1,
///     day: 1,
///     hour: 12,
///     minute: 0,
///     second: 0.0,
///     timezone: Timezone::UTC,
/// };
///
/// // Assert the pre-Gregorian error
/// let err = utc2jday(&datetime).unwrap_err();
/// assert_eq!(err, DateError::DateTooEarly);
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum DateError {
    /// The provided date is before October 15th, 1582 (Gregorian calendar adoption)
    DateTooEarly,

    /// The day of year is invalid (less than 1 or greater than 365/366)
    InvalidDayOfYear,

    /// The datetime is not in UTC
    ///
    /// Not returned while UTC is the only [`Timezone`]. Kept for time scales
    /// that may be added later.
    DateNotUTC,

    /// The month is outside 1-12 or the day is outside the days in that month
    InvalidCalendarDate,

    /// The hour, minute, or second is outside its range (0-23, 0-59, 0.0 to less than 61.0)
    InvalidTimeOfDay,
}

/// Timezone options for datetime representation
///
/// Represents the time scale used for the datetime.
///
/// # Examples
/// ```rust
/// use mako_sgp4::time::Timezone;
///
/// // UTC is the default and the time scale used by GP / SGP4
/// let tz_utc = Timezone::UTC;
///
/// assert_eq!(tz_utc, Timezone::default());
/// ```
#[derive(Default, Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Timezone {
    /// Coordinated Universal Time (UTC)
    ///
    /// UTC is the primary time standard by which the world regulates clocks and time.
    /// It is within about 1 second of mean solar time at 0 deg longitude.
    #[default]
    UTC,
}

// ------
// Traits
// ------

/// Human-readable [`DateError`] messages
///
/// Messages start lowercase and have no trailing period, so they compose
/// into longer messages.
impl fmt::Display for DateError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            DateError::DateTooEarly => f.write_str("the provided date is before October 15th, 1582 (Gregorian calendar adoption)"),
            DateError::InvalidDayOfYear => f.write_str("the day of year is invalid (less than 1 or greater than 365/366)"),
            DateError::DateNotUTC => f.write_str("the datetime is not in UTC"),
            DateError::InvalidCalendarDate => f.write_str("the month is outside 1-12 or the day is outside the days in that month"),
            DateError::InvalidTimeOfDay => f.write_str("the hour, minute, or second is outside its range (0-23, 0-59, 0.0 to less than 61.0)"),
        }
    }
}

/// [`DateError`] is a standard error, usable with `?` into `Box<dyn Error>`
impl core::error::Error for DateError {}

// ---------
// Constants
// ---------

/// Length of one TLE epoch tick \[microseconds\]
///
/// A TLE epoch has eight decimals of a day, so one tick is 1e-8 day, which is
/// exactly 864 microseconds.
pub(crate) const TLE_TICK_MICROS: i64 = 864;

/// Number of TLE epoch ticks in a day
///
/// 86,400,000,000 microseconds divided by [`TLE_TICK_MICROS`].
const TLE_TICKS_PER_DAY: i64 = 100_000_000;

// ---------
// Functions
// ---------

/// Validate the calendar and clock fields of a datetime
///
/// Checks that the month is 1-12, the day exists in that month (Gregorian leap
/// years), the hour is 0-23, the minute is 0-59, and the second is finite and in
/// the range 0.0 to less than 61.0 (a UTC leap second may reach 60.999...).
///
/// # Arguments
/// * `datetime` - The datetime as a [`DateTime`] structure
///
/// # Returns
/// * `Ok(())` - If every field is in range
/// * `Err(DateError)` - If a field is out of range
///
/// # Errors
/// * `DateError::InvalidCalendarDate` - If the month or day is out of range
/// * `DateError::InvalidTimeOfDay` - If the hour, minute, or second is out of range
///
/// # Examples
/// ```rust
/// use mako_sgp4::time::{DateError, DateTime, Timezone, validate_datetime};
///
/// // February 29th only exists in leap years
/// let mut datetime = DateTime {
///     year: 2024,
///     month: 2,
///     day: 29,
///     hour: 23,
///     minute: 59,
///     second: 59.5,
///     timezone: Timezone::UTC,
/// };
/// assert!(validate_datetime(&datetime).is_ok());
///
/// // Assert 2023-02-29 is rejected
/// datetime.year = 2023;
/// assert_eq!(validate_datetime(&datetime), Err(DateError::InvalidCalendarDate));
/// ```
///
/// # References
/// - [Fundamentals of Astrodynamics and Applications by Vallado et al](https://celestrak.org/software/vallado-sw.php)
pub fn validate_datetime(datetime: &DateTime) -> Result<(), DateError> {
    // Validate month and day of month
    if !(1..=12).contains(&datetime.month)
        || datetime.day < 1
        || datetime.day > days_in_month(datetime.year, datetime.month)
    {
        return Err(DateError::InvalidCalendarDate);
    }

    // Validate time of day. Allow second 60 for UTC leap seconds
    if !(0..=23).contains(&datetime.hour)
        || !(0..=59).contains(&datetime.minute)
        || !(0.0..61.0).contains(&datetime.second)
    {
        return Err(DateError::InvalidTimeOfDay);
    }

    Ok(())
}

/// Check whether a year is a Gregorian leap year
///
/// # Arguments
/// * `year` - The year
///
/// # Returns
/// * `is_leap` - True if the year has 366 days
fn is_leap_year(year: i32) -> bool {
    (year % 4 == 0 && year % 100 != 0) || (year % 400 == 0)
}

/// Number of days in a month of a given year
///
/// # Arguments
/// * `year` - The year
/// * `month` - The month (1-12)
///
/// # Returns
/// * `days` - The number of days in the month, or 0 if the month is out of range
pub(crate) fn days_in_month(year: i32, month: i32) -> i32 {
    match month {
        1 | 3 | 5 | 7 | 8 | 10 | 12 => 31,
        4 | 6 | 9 | 11 => 30,
        2 if is_leap_year(year) => 29,
        2 => 28,
        _ => 0,
    }
}

/// Round a datetime's seconds to whole microseconds, carrying into the larger fields
///
/// A second that rounds up to 60 (or to 61 inside a leap second) becomes
/// second 0 of the next minute, carrying into the hour, day, month, and year
/// as needed. Leap seconds that do not round up are kept as second 60.
///
/// # Arguments
/// * `datetime` - A datetime that passes [`validate_datetime`]
///
/// # Returns
/// * `Some((DateTime, i64))` - The datetime with `second` set to its whole seconds, and the microseconds within that second
/// * `None` - If carrying would overflow the year
pub(crate) fn round_to_microseconds(datetime: &DateTime) -> Option<(DateTime, i64)> {
    let mut rounded = *datetime;

    // A leap second runs to 61 seconds, any other minute to 60
    let minute_micros: i64 = if datetime.second >= 60.0 {
        61_000_000
    } else {
        60_000_000
    };
    let mut micros = round(datetime.second * 1e6) as i64;

    // Carry a rounded-up minute into the larger fields
    if micros >= minute_micros {
        micros -= minute_micros;
        rounded.minute += 1;
        if rounded.minute == 60 {
            rounded.minute = 0;
            rounded.hour += 1;
        }
        if rounded.hour == 24 {
            rounded.hour = 0;
            rounded.day += 1;
        }
        if rounded.day > days_in_month(rounded.year, rounded.month) {
            rounded.day = 1;
            rounded.month += 1;
        }
        if rounded.month == 13 {
            rounded.month = 1;
            rounded.year = rounded.year.checked_add(1)?;
        }
    }

    rounded.second = (micros / 1_000_000) as f64;
    Some((rounded, micros % 1_000_000))
}

/// Round a datetime to the nearest TLE epoch tick
///
/// A TLE stores its epoch as a day of year with eight decimals, so its grid is
/// 1e-8 day, exactly 864 microseconds. The seconds are first rounded to whole
/// microseconds, then the time of day to the nearest tick, half a tick
/// rounding up. A time that rounds up to midnight becomes 00:00:00 of the next
/// day, carrying into the month and year as needed. A leap second is treated
/// as part of the day it ends, so 23:59:60 rounds into the next day.
///
/// # Arguments
/// * `datetime` - A datetime that passes [`validate_datetime`]
///
/// # Returns
/// * `Some(DateTime)` - The datetime on the TLE grid, at most 432.5 microseconds away
/// * `None` - If carrying would overflow the year
pub(crate) fn round_to_tle_epoch(datetime: &DateTime) -> Option<DateTime> {
    // Microseconds into the day, then the nearest tick of 864 microseconds
    let micros_of_day = (datetime.hour as i64 * 3600 + datetime.minute as i64 * 60) * 1_000_000
        + round(datetime.second * 1e6) as i64;
    let ticks = (micros_of_day + TLE_TICK_MICROS / 2) / TLE_TICK_MICROS;

    // A full day of ticks carries into the next day
    let mut rounded = *datetime;
    let ticks_in_day = if ticks >= TLE_TICKS_PER_DAY {
        rounded.day += 1;
        if rounded.day > days_in_month(rounded.year, rounded.month) {
            rounded.day = 1;
            rounded.month += 1;
        }
        if rounded.month == 13 {
            rounded.month = 1;
            rounded.year = rounded.year.checked_add(1)?;
        }
        ticks - TLE_TICKS_PER_DAY
    } else {
        ticks
    };

    // Split the rounded time of day back into hours, minutes and seconds
    let micros = ticks_in_day * TLE_TICK_MICROS;
    rounded.hour = (micros / 3_600_000_000) as i32;
    rounded.minute = (micros % 3_600_000_000 / 60_000_000) as i32;
    rounded.second = (micros % 60_000_000) as f64 / 1e6;
    Some(rounded)
}

/// Convert a datetime in UTC to Julian date (JD) format.
///
/// The Julian date is a continuous count of days since 4713-01-01 12:00:00 BCE (Julian calendar).
/// This function converts a UTC datetime to Julian date format, valid for any date on or after
/// October 15th, 1582 (Gregorian calendar adoption).
///
/// # Arguments
/// * `utc_datetime` - The datetime as a [`DateTime`] structure (in UTC)
///
/// # Returns
/// * `Ok((jd, jdfrac))` - Julian date of the preceding 0h UTC (ending in .5) and the fraction of the UTC day
/// * `Err(DateError)` - If the datetime is invalid for conversion
///
/// # Errors
/// * `DateError::DateTooEarly` - If the date is before October 15th, 1582
/// * `DateError::DateNotUTC` - If the datetime is not in UTC
/// * `DateError::InvalidCalendarDate` - If the month or day is out of range
/// * `DateError::InvalidTimeOfDay` - If the hour, minute, or second is out of range
///
/// # Examples
/// ```rust
/// use mako_sgp4::time::utc2jday;
/// use mako_sgp4::time::{DateTime, Timezone};
///
/// // Define J2000.0: 2000-01-01 12:00:00 UTC
/// let datetime = DateTime {
///     year: 2000,
///     month: 1,
///     day: 1,
///     hour: 12,
///     minute: 0,
///     second: 0.0,
///     timezone: Timezone::UTC,
/// };
///
/// // Convert to Julian date (JD at the preceding 0h UTC and the day fraction)
/// let (jd, jdfrac) = utc2jday(&datetime).unwrap();
///
/// // Assert JD 2451545.0
/// assert!(((jd + jdfrac) - 2_451_545.0).abs() < 1e-8);
/// assert!((0.0..1.0).contains(&jdfrac));
/// ```
///
/// # References
/// - [Fundamentals of Astrodynamics and Applications by Vallado et al](https://celestrak.org/software/vallado-sw.php)
/// - [Satellite Orbits by Montenbruck et al](https://link.springer.com/book/10.1007/978-3-642-58351-3)
pub fn utc2jday(utc_datetime: &DateTime) -> Result<(f64, f64), DateError> {
    let (mjd, mjdfrac) = utc2mjday(utc_datetime)?;

    // JD = MJD + 2400000.5; the half day stays in jd, as in Vallado's jday
    Ok((mjd + 2400000.5, mjdfrac))
}

/// Convert a datetime in UTC to Modified Julian date (MJD) format.
///
/// The Modified Julian date is a continuous count of days since 1858-11-17 00:00:00 CE.
/// MJD is related to Julian Date (JD) by: MJD = JD - 2400000.5
/// This function is valid for any date on or after October 15th, 1582 (Gregorian calendar adoption).
///
/// # Arguments
/// * `utc_datetime` - The datetime as a [`DateTime`] structure (in UTC)
///
/// # Returns
/// * `Ok((mjd, mjdfrac))` - Modified Julian day (integer part) and day fraction
/// * `Err(DateError)` - If the datetime is invalid for conversion
///
/// # Errors
/// * `DateError::DateTooEarly` - If the date is before October 15th, 1582
/// * `DateError::DateNotUTC` - If the datetime is not in UTC
/// * `DateError::InvalidCalendarDate` - If the month or day is out of range
/// * `DateError::InvalidTimeOfDay` - If the hour, minute, or second is out of range
///
/// # Examples
/// ```rust
/// use mako_sgp4::time::utc2mjday;
/// use mako_sgp4::time::{DateTime, Timezone};
///
/// // Define J2000.0: 2000-01-01 12:00:00 UTC
/// let datetime = DateTime {
///     year: 2000,
///     month: 1,
///     day: 1,
///     hour: 12,
///     minute: 0,
///     second: 0.0,
///     timezone: Timezone::UTC,
/// };
///
/// // Convert to Modified Julian date (MJD = JD - 2400000.5)
/// let (mjd, mjdfrac) = utc2mjday(&datetime).unwrap();
///
/// // Assert MJD 51544.5
/// assert!(((mjd + mjdfrac) - 51_544.5).abs() < 1e-8);
/// assert!((0.0..1.0).contains(&mjdfrac));
/// ```
///
/// # References
/// - [Fundamentals of Astrodynamics and Applications by Vallado et al](https://celestrak.org/software/vallado-sw.php)
/// - [Satellite Orbits by Montenbruck et al](https://link.springer.com/book/10.1007/978-3-642-58351-3)
pub fn utc2mjday(utc_datetime: &DateTime) -> Result<(f64, f64), DateError> {
    // Verify that datetime is UTC
    if utc_datetime.timezone != Timezone::UTC {
        return Err(DateError::DateNotUTC);
    }

    // Verify calendar and clock fields are in range
    validate_datetime(utc_datetime)?;

    // Verify date is on or after Oct 15th, 1582
    if utc_datetime.year < 1582
        || (utc_datetime.year == 1582 && utc_datetime.month < 10)
        || (utc_datetime.year == 1582 && utc_datetime.month == 10 && utc_datetime.day < 15)
    {
        return Err(DateError::DateTooEarly);
    }

    let year = utc_datetime.year as f64;
    let month = utc_datetime.month as f64;
    let day = utc_datetime.day as f64;
    let hour = utc_datetime.hour as f64;
    let minute = utc_datetime.minute as f64;
    let second = utc_datetime.second;

    // Modify month and year to account for leap years, start year in March instead of January
    let year_leap: f64;
    let month_leap: f64;
    if month <= 2. {
        year_leap = year - 1.;
        month_leap = month + 12.;
    } else {
        year_leap = year;
        month_leap = month;
    }

    // Account for leap days with B auxiliary quantity
    let b_leap: f64 = floor(year_leap / 400.) - floor(year_leap / 100.) + floor(year_leap / 4.);

    // Calculate the modified Julian date
    let mut mjd = 365. * year_leap - 679004. + b_leap + floor(30.6001 * (month_leap + 1.)) + day;
    let mut mjdfrac = (second + minute * 60. + hour * 3600.) / 86400.;

    // Validate mjdfrac
    if !(0.0..1.0).contains(&mjdfrac) {
        mjd += floor(mjdfrac);
        mjdfrac = mjdfrac - floor(mjdfrac);
    }

    Ok((mjd, mjdfrac))
}

/// Convert a year and day of year to a UTC datetime
///
/// Converts a year and day of year (with fractional day) into a full UTC datetime.
/// The day of year is 1-based (1 = January 1st, 365/366 = December 31st).
///
/// # Arguments
/// * `year` - The year
/// * `dayofyr` - The day of year with fractional component (e.g., 123.5 = day 123 at 12:00:00 UTC)
///
/// # Returns
/// * `Ok(DateTime)` - The datetime as a [`DateTime`] structure (in UTC)
/// * `Err(DateError)` - If the day of year is out of range
///
/// # Errors
/// * `DateError::InvalidDayOfYear` - If the day of year is not finite, is less than 1, or exceeds the number of days in the year
///
/// # Examples
/// ```rust
/// use mako_sgp4::time::{Timezone, dayofyr2utc};
///
/// // Define a TLE-style epoch: day 123.5 of 2024 is May 2 at 12:00:00 UTC
/// let datetime = dayofyr2utc(2024, 123.5).unwrap();
///
/// // Assert the calendar date, noon, and UTC
/// assert_eq!(datetime.year, 2024);
/// assert_eq!(datetime.month, 5);
/// assert_eq!(datetime.day, 2);
/// assert_eq!(datetime.hour, 12);
/// assert_eq!(datetime.timezone, Timezone::UTC);
/// ```
///
/// # References
/// - [Fundamentals of Astrodynamics and Applications by Vallado et al](https://celestrak.org/software/vallado-sw.php)
/// - [Satellite Orbits by Montenbruck et al](https://link.springer.com/book/10.1007/978-3-642-58351-3)
pub fn dayofyr2utc(year: i32, dayofyr: f64) -> Result<DateTime, DateError> {
    // Validate day of year is finite and positive
    if !dayofyr.is_finite() || dayofyr < 1.0 {
        return Err(DateError::InvalidDayOfYear);
    }

    let is_leap = is_leap_year(year);

    // Days per month (non-leap year)
    let days_per_month = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31];

    // Adjust February for leap year
    let max_days = if is_leap { 366 } else { 365 };

    let day_int = floor(dayofyr) as i32;

    // Validate day of year doesn't exceed days in year (check integer part)
    if day_int > max_days {
        return Err(DateError::InvalidDayOfYear);
    }
    let day_frac = dayofyr - day_int as f64;

    // Find which month the day falls in and calculate day of month
    let mut day_count = 0;
    let mut month = 1;
    let mut day = 1;

    for (idx, &days_in_month) in days_per_month.iter().enumerate() {
        let days_this_month = if idx == 1 && is_leap {
            29 // February in leap year
        } else {
            days_in_month
        };

        if day_int <= day_count + days_this_month {
            month = (idx + 1) as i32;
            day = day_int - day_count;
            break;
        }
        day_count += days_this_month;
    }

    // Convert fractional day to hours, minutes, seconds
    let total_seconds = day_frac * 86400.0;
    let hour = floor(total_seconds / 3600.0) as i32;
    let remaining_seconds = total_seconds - (hour as f64 * 3600.0);
    let minute = floor(remaining_seconds / 60.0) as i32;
    let second = remaining_seconds - (minute as f64 * 60.0);

    // Protect against rounding errors and handle overflow
    let mut final_second = second;
    let mut final_minute = minute;
    let mut final_hour = hour;
    let mut final_day = day;
    let mut final_month = month;
    let mut final_year = year;

    // Handle second overflow
    if final_second >= 60.0 {
        final_second -= 60.0;
        final_minute += 1;
    }

    // Handle minute overflow
    if final_minute >= 60 {
        final_minute -= 60;
        final_hour += 1;
    }

    // Handle hour overflow
    if final_hour >= 24 {
        final_hour -= 24;
        final_day += 1;
    }

    // Handle day overflow (check if day exceeds days in current month)
    let days_in_current_month = if final_month == 2 && is_leap {
        29 // February in leap year
    } else {
        days_per_month[(final_month - 1) as usize]
    };

    if final_day > days_in_current_month {
        final_day -= days_in_current_month;
        final_month += 1;
    }

    // Handle month overflow
    if final_month > 12 {
        final_month -= 12;
        final_year += 1;
    }

    let datetime = DateTime {
        year: final_year,
        month: final_month,
        day: final_day,
        hour: final_hour,
        minute: final_minute,
        second: final_second,
        timezone: Timezone::UTC,
    };

    Ok(datetime)
}

// ----------
// Unit Tests
// ----------

#[cfg(test)]
mod tests {
    use super::*;

    /// A UTC time from its fields
    ///
    /// # Arguments
    /// * `year` - The year
    /// * `month` - The month, 1 to 12
    /// * `day` - The day of the month
    /// * `hour` - The hour
    /// * `minute` - The minute
    /// * `second` - The second, with its fraction
    ///
    /// # Returns
    /// * `datetime` - The time, not validated
    fn dt(year: i32, month: i32, day: i32, hour: i32, minute: i32, second: f64) -> DateTime {
        DateTime {
            year,
            month,
            day,
            hour,
            minute,
            second,
            timezone: Timezone::UTC,
        }
    }

    /// Round seconds to microseconds and carry a rounded-up minute
    ///
    /// # Panics
    /// * If a carried field or the microseconds differ from the expected value
    #[test]
    fn test_round_to_microseconds() {
        let cases = [
            // No carry
            (
                dt(2008, 9, 20, 12, 25, 40.104192),
                (2008, 9, 20, 12, 25, 40.0),
                104_192,
            ),
            // Minute, day, month, leap-day, and year carries
            (
                dt(2008, 9, 20, 12, 25, 59.9999999),
                (2008, 9, 20, 12, 26, 0.0),
                0,
            ),
            (
                dt(2008, 9, 20, 23, 59, 59.9999999),
                (2008, 9, 21, 0, 0, 0.0),
                0,
            ),
            (
                dt(2009, 2, 28, 23, 59, 59.9999999),
                (2009, 3, 1, 0, 0, 0.0),
                0,
            ),
            (
                dt(2008, 2, 28, 23, 59, 59.9999999),
                (2008, 2, 29, 0, 0, 0.0),
                0,
            ),
            (
                dt(2008, 12, 31, 23, 59, 59.9999999),
                (2009, 1, 1, 0, 0, 0.0),
                0,
            ),
            // Leap seconds stay as second 60 unless they round up
            (
                dt(2016, 12, 31, 23, 59, 60.5),
                (2016, 12, 31, 23, 59, 60.0),
                500_000,
            ),
            (
                dt(2016, 12, 31, 23, 59, 60.9999999),
                (2017, 1, 1, 0, 0, 0.0),
                0,
            ),
        ];
        for (input, (year, month, day, hour, minute, second), micros) in cases {
            let (rounded, rounded_micros) =
                round_to_microseconds(&input).expect("year should not overflow");
            assert_eq!(
                (
                    rounded.year,
                    rounded.month,
                    rounded.day,
                    rounded.hour,
                    rounded.minute,
                    rounded.second
                ),
                (year, month, day, hour, minute, second),
                "{input:?}"
            );
            assert_eq!(rounded_micros, micros, "{input:?}");
        }

        // Carrying past the last representable year is rejected
        assert!(round_to_microseconds(&dt(i32::MAX, 12, 31, 23, 59, 59.9999999)).is_none());
    }

    /// Round to the TLE epoch grid of 1e-8 day and carry a rounded-up day
    ///
    /// # Panics
    /// * If a rounded field differs from the expected value, the result is
    ///   off the grid, or it moves by more than half a tick
    #[test]
    fn test_round_to_tle_epoch() {
        use crate::math::abs;
        let cases = [
            // On the grid already: tick 50,000,000 is noon
            (dt(2024, 3, 1, 12, 0, 0.0), (2024, 3, 1, 12, 0, 0.0)),
            // 431 microseconds rounds down, 432 (half a tick) rounds up
            (dt(2024, 3, 1, 12, 0, 0.000431), (2024, 3, 1, 12, 0, 0.0)),
            (
                dt(2024, 3, 1, 12, 0, 0.000432),
                (2024, 3, 1, 12, 0, 0.000864),
            ),
            // Day, month, leap-day and year carries
            (dt(2024, 3, 1, 23, 59, 59.9996), (2024, 3, 2, 0, 0, 0.0)),
            (dt(2023, 2, 28, 23, 59, 59.9996), (2023, 3, 1, 0, 0, 0.0)),
            (dt(2024, 2, 28, 23, 59, 59.9996), (2024, 2, 29, 0, 0, 0.0)),
            (dt(2024, 12, 31, 23, 59, 59.9996), (2025, 1, 1, 0, 0, 0.0)),
            // A leap second can't be written as a TLE epoch and rounds into the next day
            (dt(2016, 12, 31, 23, 59, 60.5), (2017, 1, 1, 0, 0, 0.500256)),
        ];
        for (input, (year, month, day, hour, minute, second)) in cases {
            let rounded = round_to_tle_epoch(&input).expect("year should not overflow");
            assert_eq!(
                (
                    rounded.year,
                    rounded.month,
                    rounded.day,
                    rounded.hour,
                    rounded.minute
                ),
                (year, month, day, hour, minute),
                "{input:?}"
            );
            assert!(
                abs(rounded.second - second) < 1e-9,
                "{input:?}: second {}",
                rounded.second
            );
        }

        // Arbitrary times land on the grid, within half a tick of the input
        for k in 0..1000 {
            // Seconds from 0.000123 to 59.64, all valid
            let second = (k as f64) * 0.0597 + 0.000_123;
            let input = dt(2025, 7, 4, 6, 30, second);
            let rounded = round_to_tle_epoch(&input).expect("no overflow");
            let (jd_in, frac_in) = utc2jday(&input).unwrap();
            let (jd_out, frac_out) = utc2jday(&rounded).unwrap();
            let shift = ((jd_out - jd_in) + (frac_out - frac_in)) * 86400.0;
            assert!(abs(shift) <= 432.5e-6, "second {second}: moved {shift} s");
            let ticks = frac_out * 1e8;
            assert!(
                abs(ticks - round(ticks)) < 1e-5,
                "second {second}: {ticks} ticks"
            );
        }

        // Carrying past the last representable year is rejected
        assert!(round_to_tle_epoch(&dt(i32::MAX, 12, 31, 23, 59, 59.9999)).is_none());
    }

    /// Validate calendar and clock ranges
    ///
    /// Covers leap years (including the century rule), month and day bounds,
    /// time-of-day bounds, leap seconds, non-finite seconds, and non-finite day of year.
    ///
    /// # Panics
    /// * If a field is accepted or rejected incorrectly
    #[test]
    fn test_validate_datetime() {
        let valid = DateTime {
            year: 2024,
            month: 2,
            day: 29,
            hour: 23,
            minute: 59,
            second: 60.5,
            timezone: Timezone::UTC,
        };
        assert_eq!(validate_datetime(&valid), Ok(()));

        // Century rule: 1900 is not a leap year, 2000 is
        let cases = [
            (
                DateTime {
                    year: 1900,
                    ..valid
                },
                Err(DateError::InvalidCalendarDate),
            ),
            (
                DateTime {
                    year: 2000,
                    ..valid
                },
                Ok(()),
            ),
            (
                DateTime { month: 0, ..valid },
                Err(DateError::InvalidCalendarDate),
            ),
            (
                DateTime { month: 13, ..valid },
                Err(DateError::InvalidCalendarDate),
            ),
            (
                DateTime {
                    month: 4,
                    day: 31,
                    ..valid
                },
                Err(DateError::InvalidCalendarDate),
            ),
            (
                DateTime { day: 0, ..valid },
                Err(DateError::InvalidCalendarDate),
            ),
            (
                DateTime { hour: -1, ..valid },
                Err(DateError::InvalidTimeOfDay),
            ),
            (
                DateTime { hour: 24, ..valid },
                Err(DateError::InvalidTimeOfDay),
            ),
            (
                DateTime {
                    minute: 60,
                    ..valid
                },
                Err(DateError::InvalidTimeOfDay),
            ),
            (
                DateTime {
                    second: -0.1,
                    ..valid
                },
                Err(DateError::InvalidTimeOfDay),
            ),
            (
                DateTime {
                    second: 61.0,
                    ..valid
                },
                Err(DateError::InvalidTimeOfDay),
            ),
            (
                DateTime {
                    second: f64::NAN,
                    ..valid
                },
                Err(DateError::InvalidTimeOfDay),
            ),
        ];
        for (datetime, expected) in cases {
            assert_eq!(validate_datetime(&datetime), expected, "{datetime:?}");
        }

        // Julian-date conversion rejects out-of-range fields
        assert_eq!(
            utc2jday(&DateTime { month: 13, ..valid }),
            Err(DateError::InvalidCalendarDate)
        );

        // Day of year must be finite
        assert_eq!(
            dayofyr2utc(2024, f64::NAN),
            Err(DateError::InvalidDayOfYear)
        );
        assert_eq!(
            dayofyr2utc(2024, f64::INFINITY),
            Err(DateError::InvalidDayOfYear)
        );
    }

    /// Convert known UTC datetimes to Julian dates
    ///
    /// Covers a 20th century date, a 21st century date, the year 2000 and
    /// the day before Gregorian adoption.
    ///
    /// # Panics
    /// * If a conversion misses the expected Julian date or the expected error
    #[test]
    fn test_utc2jday() {
        // Make a test date in 20th century
        let datetime1 = DateTime {
            year: 1959,
            month: 3,
            day: 25,
            hour: 12,
            minute: 34,
            second: 49.123,
            timezone: Timezone::UTC,
        };

        let (jd1, jdfrac1) = utc2jday(&datetime1).unwrap();
        let jd1_total = jd1 + jdfrac1;
        let jd1_expect = 2_436_653.024_179_664_4;
        assert!(
            (jd1_total - jd1_expect).abs() < 1e-8,
            "Julian Date Test failed: expected {}, got {}",
            jd1_expect,
            jd1_total
        );

        // Make a test date in 21st century
        let datetime2 = DateTime {
            year: 2026,
            month: 1,
            day: 23,
            hour: 0,
            minute: 10,
            second: 32.999,
            timezone: Timezone::UTC,
        };

        let (jd2, jdfrac2) = utc2jday(&datetime2).unwrap();
        let jd2_total = jd2 + jdfrac2;
        let jd2_expect = 2_461_063.507_326_377;
        assert!(
            (jd2_total - jd2_expect).abs() < 1e-8,
            "Julian Date Test failed: expected {}, got {}",
            jd2_expect,
            jd2_total
        );

        // Make a test date around year 2000
        let datetime3 = DateTime {
            year: 2000,
            month: 1,
            day: 1,
            hour: 0,
            minute: 0,
            second: 0.0,
            timezone: Timezone::UTC,
        };

        let (jd3, jdfrac3) = utc2jday(&datetime3).unwrap();
        let jd3_total = jd3 + jdfrac3;
        let jd3_expect = 2451544.5;
        assert!(
            (jd3_total - jd3_expect).abs() < 1e-8,
            "Julian Date Test failed: expected {}, got {}",
            jd3_expect,
            jd3_total
        );

        // Test date too early (before Oct 15, 1582)
        let datetime4 = DateTime {
            year: 1582,
            month: 10,
            day: 14,
            hour: 12,
            minute: 0,
            second: 0.0,
            timezone: Timezone::UTC,
        };

        let result = utc2jday(&datetime4);
        assert!(
            result.is_err(),
            "Should return error for date before Oct 15, 1582"
        );
        assert_eq!(result.unwrap_err(), DateError::DateTooEarly);
    }

    /// Convert known UTC datetimes to Modified Julian dates
    ///
    /// Covers a 20th century date, a 21st century date, the year 2000, the
    /// first Gregorian day and the day before it.
    ///
    /// # Panics
    /// * If a conversion misses the expected Modified Julian date or the expected error
    #[test]
    fn test_utc2mjday() {
        // Make a test date in 20th century
        let datetime1 = DateTime {
            year: 1997,
            month: 4,
            day: 2,
            hour: 16,
            minute: 12,
            second: 35.505,
            timezone: Timezone::UTC,
        };

        let (mjd1, mjdfrac1) = utc2mjday(&datetime1).unwrap();
        let mjd1_total = mjd1 + mjdfrac1;
        let mjd1_expect = 50_540.675_410_937_5;
        assert!(
            (mjd1_total - mjd1_expect).abs() < 1e-8,
            "Modified Julian Date Test failed: expected {}, got {}",
            mjd1_expect,
            mjd1_total
        );

        // Make a test date in 21st century
        let datetime2 = DateTime {
            year: 2013,
            month: 8,
            day: 12,
            hour: 2,
            minute: 49,
            second: 57.623,
            timezone: Timezone::UTC,
        };

        let (mjd2, mjdfrac2) = utc2mjday(&datetime2).unwrap();
        let mjd2_total = mjd2 + mjdfrac2;
        let mjd2_expect = 56_516.118_028_043_97;
        assert!(
            (mjd2_total - mjd2_expect).abs() < 1e-8,
            "Modified Julian Date Test failed: expected {}, got {}",
            mjd2_expect,
            mjd2_total
        );

        // Make a test date around year 2000
        let datetime3 = DateTime {
            year: 2000,
            month: 1,
            day: 1,
            hour: 0,
            minute: 0,
            second: 0.0,
            timezone: Timezone::UTC,
        };

        let (mjd3, mjdfrac3) = utc2mjday(&datetime3).unwrap();
        let mjd3_total = mjd3 + mjdfrac3;
        let mjd3_expect = 51544.0;
        assert!(
            (mjd3_total - mjd3_expect).abs() < 1e-8,
            "Modified Julian Date Test failed: expected {}, got {}",
            mjd3_expect,
            mjd3_total
        );

        // Test date too early (before Oct 15, 1582)
        let datetime4 = DateTime {
            year: 1582,
            month: 10,
            day: 14,
            hour: 12,
            minute: 0,
            second: 0.0,
            timezone: Timezone::UTC,
        };
        let result = utc2mjday(&datetime4);
        assert!(
            result.is_err(),
            "Should return error for date before Oct 15, 1582"
        );
        assert_eq!(result.unwrap_err(), DateError::DateTooEarly);

        // The first Gregorian day converts: 1582-10-15 is MJD -100840
        let datetime5 = DateTime {
            day: 15,
            ..datetime4
        };
        let (mjd5, mjdfrac5) = utc2mjday(&datetime5).expect("first Gregorian day is valid");
        assert_eq!(mjd5, -100840.0);
        assert_eq!(mjdfrac5, 0.5);
    }

    /// Convert a year and day-of-year into a UTC datetime
    ///
    /// Checks a fractional day, a time near the next year, and day 366 of a leap year.
    ///
    /// # Panics
    /// * If a converted calendar field is wrong
    #[test]
    fn test_dayofyr_rounding() {
        // Test date in 20th century - Day 100.5 of 1959 (April 10, 1959 at 12:00:00)
        let datetime1 = dayofyr2utc(1959, 100.5).unwrap();
        assert_eq!(
            datetime1.year, 1959,
            "Day 100.5 of 1959: year should be 1959, got {}",
            datetime1.year
        );
        assert_eq!(
            datetime1.month, 4,
            "Day 100.5 of 1959: month should be 4 (April), got {}",
            datetime1.month
        );
        assert_eq!(
            datetime1.day, 10,
            "Day 100.5 of 1959: day should be 10, got {}",
            datetime1.day
        );
        assert_eq!(
            datetime1.hour, 12,
            "Day 100.5 of 1959: hour should be 12, got {}",
            datetime1.hour
        );
        assert_eq!(
            datetime1.minute, 0,
            "Day 100.5 of 1959: minute should be 0, got {}",
            datetime1.minute
        );
        assert!(
            (datetime1.second - 0.0).abs() < 1e-6,
            "Day 100.5 of 1959: second should be 0.0, got {}",
            datetime1.second
        );

        // Test date in 21st century - Day 200.75 of 2024 (July 18, 2024 at 18:00:00)
        let datetime2 = dayofyr2utc(2024, 200.75).unwrap();
        assert_eq!(
            datetime2.year, 2024,
            "Day 200.75 of 2024: year should be 2024, got {}",
            datetime2.year
        );
        assert_eq!(
            datetime2.month, 7,
            "Day 200.75 of 2024: month should be 7 (July), got {}",
            datetime2.month
        );
        assert_eq!(
            datetime2.day, 18,
            "Day 200.75 of 2024: day should be 18, got {}",
            datetime2.day
        );
        assert_eq!(
            datetime2.hour, 18,
            "Day 200.75 of 2024: hour should be 18, got {}",
            datetime2.hour
        );
        assert_eq!(
            datetime2.minute, 0,
            "Day 200.75 of 2024: minute should be 0, got {}",
            datetime2.minute
        );
        assert!(
            (datetime2.second - 0.0).abs() < 1e-6,
            "Day 200.75 of 2024: second should be 0.0, got {}",
            datetime2.second
        );

        // Test year rollover - Day 365.9999999999 of 2023 (very close to midnight of 2024)
        let datetime3 = dayofyr2utc(2023, 365.9999999999).unwrap();
        assert_eq!(
            datetime3.year, 2023,
            "Day 365.9999999999 of 2023: year should be 2023, got {}",
            datetime3.year
        );
        assert_eq!(
            datetime3.month, 12,
            "Day 365.9999999999 of 2023: month should be 12 (December), got {}",
            datetime3.month
        );
        assert_eq!(
            datetime3.day, 31,
            "Day 365.9999999999 of 2023: day should be 31, got {}",
            datetime3.day
        );
        assert_eq!(
            datetime3.hour, 23,
            "Day 365.9999999999 of 2023: hour should be 23, got {}",
            datetime3.hour
        );
        assert_eq!(
            datetime3.minute, 59,
            "Day 365.9999999999 of 2023: minute should be 59, got {}",
            datetime3.minute
        );
        assert!(
            datetime3.second >= 59.0 && datetime3.second < 60.0,
            "Day 365.9999999999 of 2023: second should be between 59.0 and 60.0, got {}",
            datetime3.second
        );

        // Test leap year day of year - Day 366 of 2024 (December 31, 2024)
        let datetime4 = dayofyr2utc(2024, 366.0).unwrap();
        assert_eq!(
            datetime4.year, 2024,
            "Day 366 of 2024: year should be 2024, got {}",
            datetime4.year
        );
        assert_eq!(
            datetime4.month, 12,
            "Day 366 of 2024: month should be 12 (December), got {}",
            datetime4.month
        );
        assert_eq!(
            datetime4.day, 31,
            "Day 366 of 2024: day should be 31, got {}",
            datetime4.day
        );
        assert_eq!(
            datetime4.hour, 0,
            "Day 366 of 2024: hour should be 0, got {}",
            datetime4.hour
        );
        assert_eq!(
            datetime4.minute, 0,
            "Day 366 of 2024: minute should be 0, got {}",
            datetime4.minute
        );
        assert!(
            (datetime4.second - 0.0).abs() < 1e-6,
            "Day 366 of 2024: second should be 0.0, got {}",
            datetime4.second
        );

        // Test leap year with fractional day - Day 60.5 of 2024 (February 29, 2024 at 12:00:00)
        let datetime5 = dayofyr2utc(2024, 60.5).unwrap();
        assert_eq!(
            datetime5.year, 2024,
            "Day 60.5 of 2024: year should be 2024, got {}",
            datetime5.year
        );
        assert_eq!(
            datetime5.month, 2,
            "Day 60.5 of 2024: month should be 2 (February), got {}",
            datetime5.month
        );
        assert_eq!(
            datetime5.day, 29,
            "Day 60.5 of 2024: day should be 29 (leap day), got {}",
            datetime5.day
        );
        assert_eq!(
            datetime5.hour, 12,
            "Day 60.5 of 2024: hour should be 12, got {}",
            datetime5.hour
        );
        assert_eq!(
            datetime5.minute, 0,
            "Day 60.5 of 2024: minute should be 0, got {}",
            datetime5.minute
        );
        assert!(
            (datetime5.second - 0.0).abs() < 1e-6,
            "Day 60.5 of 2024: second should be 0.0, got {}",
            datetime5.second
        );

        // Test day of year too high - Day 366.1 of non-leap year 2023
        let result = dayofyr2utc(2023, 366.1);
        assert!(
            result.is_err(),
            "Day 366.1 of 2023 (non-leap year): should return error for day of year exceeding 365, got Ok({:?})",
            result
        );
        assert_eq!(
            result.unwrap_err(),
            DateError::InvalidDayOfYear,
            "Day 366.1 of 2023: error should be InvalidDayOfYear"
        );

        // Test day of year too high - Day 367 of leap year 2024
        let result = dayofyr2utc(2024, 367.0);
        assert!(
            result.is_err(),
            "Day 367 of 2024 (leap year): should return error for day of year exceeding 366, got Ok({:?})",
            result
        );
        assert_eq!(
            result.unwrap_err(),
            DateError::InvalidDayOfYear,
            "Day 367 of 2024: error should be InvalidDayOfYear"
        );

        // Test day of year too low - Day 0.5
        let result = dayofyr2utc(2024, 0.5);
        assert!(
            result.is_err(),
            "Day 0.5 of 2024: should return error for day of year less than 1, got Ok({:?})",
            result
        );
        assert_eq!(
            result.unwrap_err(),
            DateError::InvalidDayOfYear,
            "Day 0.5 of 2024: error should be InvalidDayOfYear"
        );

        // Test day of year too low - Day 0.0
        let result = dayofyr2utc(2024, 0.0);
        assert!(
            result.is_err(),
            "Day 0.0 of 2024: should return error for day of year equal to 0, got Ok({:?})",
            result
        );
        assert_eq!(
            result.unwrap_err(),
            DateError::InvalidDayOfYear,
            "Day 0.0 of 2024: error should be InvalidDayOfYear"
        );
    }
}

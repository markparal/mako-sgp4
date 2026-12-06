# mako-sgp4 Test Cases
This directory contains materials used in testing and verifying the functionality of the code in this crate.

***NOTE*** The ephemerides provided here are not intended for use in real-world applications. They are simply used to verify the behavior of the crate.

## Real orbits for the GP fit (`fit_real/`)
Real orbits used by the `test_real_*` tests in `src/fit.rs`, so the fit meets SGP4's real model error rather than SGP4-generated truth. Each file holds 3 days, 2022-11-19T23:59:42Z to 2022-11-22T23:59:42Z UTC, every 10 minutes (433 states). Each line is a UTC time and a TEME position [km] and velocity [km/s].

| File | Satellite | Orbit | Source |
|---|---|---|---|
| `s1a.csv` | Sentinel-1A | LEO, 693 km, sun-synchronous | Copernicus POD precise orbit (AUX_POEORB), positions and velocities |
| `gps_g05.csv` | GPS G05 | MEO, 2 rev/day | CODE multi-GNSS final orbit (com2237*.eph), via the IGS |
| `qzss_j02.csv` | QZSS J02 (QZS-2) | Inclined geosynchronous, 1 rev/day | Same CODE product |
| `qzss_j03.csv` | QZSS J03 (QZS-4) | Inclined geosynchronous, 1 rev/day | Same CODE product |

The source orbits are Earth-fixed (ITRF) on GPS time (CODE) or with UTC and TAI tags (Sentinel-1). They were converted to TEME with astropy and IERS Earth orientation data, outside this repository. The CODE files hold positions only, every 5 minutes; their velocities are the derivative of a degree-9 spline through the positions, which matches tabulated velocities to under 1 cm/s even in LEO.

Attribution:
- `s1a.csv`: Contains modified Copernicus Sentinel data 2022.
- `gps_g05.csv`, `qzss_j02.csv`, `qzss_j03.csv`: Courtesy of the International GNSS Service (IGS) and the Center for Orbit Determination in Europe (CODE), Astronomical Institute, University of Bern. Johnston, G., Riddell, A., Hausler, G. (2017), The International GNSS Service, in Teunissen, P.J.G., Montenbruck, O. (eds), Springer Handbook of Global Navigation Satellite Systems, Springer, Cham, https://doi.org/10.1007/978-3-319-42928-1.

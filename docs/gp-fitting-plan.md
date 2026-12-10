# GP Fitting Plan (v0.4.0)

Working design notes for fitting a General Perturbations (GP) element set to timestamped state and position data. This is a planning document, not part of the math spec. The final 0.4.0 design moves into `docs/mathspec.md` as Section 9 after the fit passes validation and before 0.4.0 is published.

## Goal
Given timestamped TEME states or positions from GPS, a high-fidelity propagator, another ephemeris, or a sensor such as radar, find the GP element set (TLE/OMM) whose SGP4 propagation best matches them in a weighted least-squares sense. This is the reverse of propagation.

The method builds on Vallado & Crawford, *SGP4 Orbit Determination*, AIAA 2008-6770. The B* prior, outlier cutoff, mode-boundary handling and noise handling were designed in this plan and have not been compared with that paper.

## Noise
**Measurement noise and model error are separate.** Each residual has two independent error sources: the sensor's measurement noise and SGP4's model error. Model error is a property of SGP4, not of the data, so it is internal to the fit and not a user option. Measurement noise is the only noise a user supplies, optionally and per observation, and it is added to the model-error term rather than replacing it. Sensor sigmas used alone as weights would mis-state relative accuracy: a 10 m GPS state would outweigh a 100 m radar position 100 to 1, though both residuals are about 1 km of model error, and that source would then dominate the fit or, as a minority, be rejected wholesale by the outlier test.

**What this means in practice.** SGP4's model error, about 1 km in LEO, dominates every residual from a good source (GPS, a high-fidelity propagator), so those observations are weighted about equally whether or not their measurement noise is given, which is close to optimal for them. Measurement noise matters when it is comparable to or larger than the model error (radar, optical angles, poor receivers), and then it down-weights those observations in the directions where they are poor.

## Implementation steps
Each step is one reviewable change with its tests, built on the steps before it. The fit types are public from step 3; `fit_gp` is public from step 7, where it first fits end to end. Every step's "done when" also includes `cargo build --no-default-features` succeeding (see the no_std decision).

| Step | Builds | Done when |
|---|---|---|
| 1. Linear algebra | Householder QR, 7×7 Jacobi SVD and Cholesky, in the crate with no new dependency (Solve accuracy). | The QR/SVD accuracy and re-solve tests pass; Cholesky rejects matrices that aren't positive definite. |
| 2. Elements and time | Equinoctial ↔ classical elements with f_r (equations 1 and 9), state → osculating equinoctial, τ from the split Julian date, epoch default and rounding. | The element round-trip and exact-zero rows of the Output tests pass. |
| 3. API and validation | Every public type, with the observation constructor and `Default`, and algorithm step 1. | The Options tests, the `InvalidObservation` checks and the `TooFewObservations` edge cases pass. |
| 4. Noise model | Rⱼ, Lⱼ, whitening and ρⱼ for states and positions, for a given n₀ (equation 3). | Equivalent noise forms give the same Rⱼ and Lⱼ, and the outlier-normalization test passes on ρⱼ alone. |
| 5. Starting guess | Fixed-point loop (single and two-loop), nearest-state candidates, Gibbs/Herrick–Gibbs triples, n₀, scoring and the branch record (algorithm steps 2–3). | The candidate-selection parts of the starting-guess and starting-triple tests and the n₀ part of the velocity-term check pass; the Orekit cases' guesses meet the Orekit fixed-point tolerance. |
| 6. LM solve | Residuals, the finite-difference Jacobian with its one-sided rules, the B* prior row, column scaling, the LM step, convergence, held branches, edge sliding and the fit on both sides (algorithm steps 3–5, equations 4–7 and 11), with the SGP4 branch record. | The finite-difference, LM-convergence and branch-edge tests pass, and noise-free recovery holds on the internal elements. |
| 7. Finish | Covariance and rank test, output elements, metadata and rev number, residuals and RMS from the returned `Sgp4`, `NotConverged` (algorithm step 7, equation 8). `fit_gp` now fits end to end, without outlier rejection. | Every Orekit criterion and the Output, edge-case, deterministic, Monte Carlo, positions-and-noise, starting-guess and API-stability tests pass, except the parts that need outlier rejection. |
| 8. Outlier rejection | Algorithm steps 2.7 and 6: the gross-outlier pre-screen and the outlier passes. | The Outliers tests, including the pre-screen cases, and the rejection parts of earlier tests pass. |
| 9. Real data | The Sentinel-1A, GPS and QZSS fixtures; final values for everything set by testing. | The real-data criteria pass and the Values set by testing table is filled in. |
| 10. Docs and math spec | Every "the docs must say" item, the fit-window guidance (open item 13), the design moved into `docs/mathspec.md` Section 9, and the Nielsen citation checked. | The docs and math spec are reviewed. |

---

# 0.4.0 design

## Decisions
| Topic | Decision |
|---|---|
| Observations | Each `FitObservation` is a time plus a `FitMeasurement`: a full state (position and velocity) or a position only, mixed freely in one list. A set needs at least one full state or 3 distinct position times; with the prior row that always gives at least p = 7 rows. `FitMeasurement` is `#[non_exhaustive]`, so other kinds (angles, range) can be added later without a breaking change. |
| Frame | Each measurement states its frame as a `CoordinateFrame`, so other frames can be added later without changing the API. `CoordinateFrame` currently has only TEME, so there is no frame check and no frame error. The fit matches on the frame exhaustively inside the crate, so adding a variant forces a decision about its conversion to TEME at compile time. ECEF input (GPS receivers) is deferred. |
| Time scale | Each time carries its scale in `DateTime.timezone`. `Timezone` currently has only UTC, so there is no time-scale check and no time-scale error; matching exhaustively forces a conversion decision when a scale is added. Every time must pass `validate_datetime`, or the fit returns `InvalidObservation` or `InvalidOptions { field }`. The output epoch is always UTC, because TLE and OMM epochs are. τⱼ is computed from the split Julian date that `utc2jday` returns, so time differences keep microsecond precision. Leap seconds are not handled: an arc that spans one is 1 s off after it, as SGP4 itself is. The docs must say so. |
| Input order | Unsorted input and duplicate timestamps are accepted. `residuals[j]` always matches input j. |
| Noise model | Rⱼ = R_sensor,j + σ²_model·Mⱼ, with Mⱼ = diag(I₃, n₀²·I₃) for a state and I₃ for a position. R_sensor,j is the observation's optional measurement noise, given as isotropic sigmas or a full covariance (3×3 for a position, 6×6 for a state, with r–v correlation), and 0 without it. Adding the two, rather than taking a threshold or the larger, keeps weights continuous and works per direction: radar range accurate to metres with kilometres of cross-range error exceeds the model error in some directions and not others. A sigma of 0 or a singular covariance is accepted, because σ²_model·Mⱼ keeps every Rⱼ positive definite, and a covariance need only be symmetric to roundoff, so one rotated from RIC sigmas into TEME passes. Each Rⱼ is built once, when n₀ is set, and stays fixed through every outlier pass. Each residual is whitened by Lⱼ⁻¹, where Rⱼ = Lⱼ·Lⱼᵀ. Lⱼ comes from a QR of the stacked factors [F, σ_model·Mⱼ^½]ᵀ, not from a Cholesky of the sum, which can fail in floating point when the measurement noise is many orders of magnitude above the model error. The model-error block has full rank, so Lⱼ exists for every observation that passes validation, whatever n₀ is, and no noise error can occur after validation. |
| Model error | σ_model = 1 km, an internal constant with no user option. The velocity term is n₀·σ_model, with n₀ the median mean motion of the starting candidates, fixed for the fit: a position error σ on an orbit goes with about n·σ of velocity error, so the two stay consistent in every regime (about 1.1 m/s in LEO, 0.07 m/s at GEO, where a fixed 1 m/s would give velocities almost no weight). Where measurement noise is small beside it, σ_model only sets the absolute level: the balance against the B* prior, the covariance of a single state and the units of the convergence floor. Other covariances are rescaled by σ̂₀² and outlier rejection is scale-free, so fit quality shows in σ̂₀² and the RMS values. Where measurement noise is comparable, σ_model also sets how those observations balance against model-dominated ones. The term is isotropic, though SGP4's real error is mostly along-track (Known limitations). σ_model is fixed rather than estimated: on nearly noise-free data an estimate goes to 0, the data weight grows without bound and B* escapes its prior to absorb roundoff and unmodeled forces. An estimate would help only when measurement-dominated and model-dominated observations are mixed and the true model error is far from 1 km; it can be added later, with a floor. |
| Epoch | Defaults to the latest input observation time, even if that observation is later rejected, so the epoch can't move during a fit. A user override may fall anywhere, including outside the observation span, with no warning. Either way, the epoch is rounded to the nearest 1e-8 day, the TLE epoch resolution (about 0.86 ms), before anything else runs; without this, writing the TLE would shift the orbit by up to about 3 m along-track in LEO. The rounding is always applied, with no option: it isn't a format check (the writers still do those), it costs OMM users at most 0.43 ms of epoch placement and nothing in accuracy, and it makes every result TLE-safe by default. |
| Unknowns | p = 7: the six orbital elements in equinoctial form plus B*. `n` is Kozai, the value `init_sgp4` takes and the TLE/OMM publishes. B* is always fitted; there is no option to hold it fixed (a tight prior does that). |
| B* prior | A weak prior row, (B* − B*₀)/σ_B, is always in the fit. B*₀ is the starting B* and stays fixed for the whole fit. It comes from `bstar_prior_center` if set, otherwise from `initial_guess`, otherwise 0, so a user can supply a B* without also forcing the starting orbit. σ_B is `bstar_prior_width`, default 1e-2. It is a soft penalty, not a bound: "B* ≈ center ± width", where a tight width effectively holds B* fixed and a loose one lets the data decide where it can. It matters most for a single state at the epoch and for short arcs, where the data says little or nothing about B*: without a center, a LEO state → TLE comes out with B* = 0 and no drag. The docs must give the ballistic-coefficient estimate B* = ρ₀·B/2, with B = C_d·A/m [m²/kg] and ρ₀ = 0.157 kg/m²/ER (Vallado: 2.461e-8 kg/m³ times one Earth radius). |
| Initial guess and metadata | Two separate options. `initial_guess` is an optional element set that gives the starting orbit, ndot/nddot, and B*₀ unless `bstar_prior_center` is set. `metadata` sets any of name, catalog number, designator, classification, element set number and rev number. Each metadata field comes from `metadata` if set, otherwise from `initial_guess`, otherwise the default: empty name and designator, catalog number 0, classification `U`, element set and rev numbers 0. The element set number is never incremented. `fit_gp` doesn't check metadata against any output format; the TLE/OMM writers do, as for any other element set. `ephemeris_type` is always 0. |
| Rev number | When taken from `initial_guess`, advanced by the ascending-node passages between its epoch and the fit epoch (equation 10). When set in `metadata`, used as given, as the value at the fit epoch. |
| ndot/2 and nddot/6 | Copied from `initial_guess` if given, otherwise 0. SGP4 doesn't use them, so they never affect the fit. |
| Starting orbit | If `initial_guess` is given, it always supplies the starting orbit, even when the data could, because an option the user sets is honored. A stale guess (e.g. from before a maneuver) isn't overruled; it shows up as a large `rms_position` and σ̂₀², or as `NotConverged`. Without `initial_guess`, the full states nearest the epoch give up to 3 candidates, topped up to 3 with independent Gibbs/Herrick–Gibbs triples of positions, and they are scored by median ρ over all observations. No observation is used by more than one candidate, so one glitched observation can spoil at most one candidate. |
| Single state | There is one entry point, `fit_gp`. A single full state goes through it like any other set: 6 state rows plus the prior row make a square 7×7 system, and LM becomes Newton's method on SGP4(x, τ) = z. When the state is at the epoch and the fixed-point guess has converged, LM returns that guess after one Jacobian build in LEO, which the convergence test needs; at GEO the fixed-point velocity tolerance is looser than the step test's floor, and LM polishes the guess in 1 or 2 more builds. At τ = 0, B* has no effect on the state, so B* stays at B*₀; set `bstar_prior_center` to give the result a realistic B*. |
| Branch edges | SGP4 chooses several branches from the elements at the epoch: deep space (period 225 min), whole-day and half-day resonance (n windows and e = 0.5), simplified drag (perigee 220 km), the C3 term with δω and δM (e = 1e-4), the lunisolar RAAN rate (within 3° of i = 0 and 180°) and the half-day coefficient bands (e = 0.65, 0.70, 0.715). Each LM run holds the branches of its start: residuals and finite differences are evaluated with them forced, through a crate-internal `init_sgp4_with_branches` (`init_sgp4` is unchanged), and a trial point whose elements choose other live branches is rejected, so a run's elements always behave the same in ordinary SGP4. A run that reaches an edge slides along it. After the run, the fit is repeated from a hair across each edge the result is held against or lies within 3σ of, and the lowest cost wins; a near tie keeps the first side, with no flag. The Lyddane switch is chosen at each propagation and isn't held (Known limitations). Decision 41. |
| Cost function | Weighted least squares with the B* prior row, solved by Levenberg–Marquardt. |
| Jacobian | Central differences, recomputed each iteration with steps h_k = c·s_k from the current x_k (equation 5). c = 6e-6 for n, a_f, a_g, λ; for χ and ψ, 1e-4 times the node vector's length, because SGP4's deep-space periodics make the curvature in (χ, ψ) grow like 1/‖(χ, ψ)‖² near i = 0 (decision 40); c_B = 1e-3 for B*, because position depends on B* through a low-order polynomial, so a large step costs almost no accuracy and keeps the column clear of roundoff. All are set by the step-halving test. Differences are taken with the run's branches forced, so they may cross an edge with no jump; where one side makes SGP4 fail, the 3-point one-sided formula keeps O(h²) accuracy. |
| Solve accuracy | Each Jacobian column is scaled to unit norm. The scaled Ã is factored by Householder QR and the 7×7 R by SVD; ÃᵀÃ is never formed, because that squares the condition number and loses about twice the digits on long arcs, GEO and near-circular orbits. Every LM step, the Gauss–Newton test step and the covariance come from the singular values, so re-solving after a rejected step costs almost nothing. QR and a 7×7 Jacobi SVD are written in the crate, about 150 lines, with no new dependency. |
| LM loop | μ starts at `initial_damping` (default 1e-3, nearly Gauss–Newton) at the start of every LM run, including each pass of the outlier loop. It moves by Nielsen's gain-ratio rule. Converged when the undamped Gauss–Newton step is smaller than `tolerance` × its own 1σ, measured with the scaled covariance and floored for noise-free fits. With active edges the test uses the step along the edges (equation 11). μ above `max_damping` (default 1e10) means the fit is stuck: `NotConverged`. `max_iterations` counts Jacobian builds per LM run; the ceiling bounds the rejected steps in between. |
| Underdetermined | Tested on the singular values of the scaled Ã: σ_min/σ_max < κ_tol returns `FitError::Underdetermined` with no solution. κ_tol is about 100× the Jacobian error the step-halving test measures (about 1e-4), so a direction that differs from the others only by finite-difference noise is never reported with a finite variance. The test doesn't depend on column order, and the smallest singular vector names the unobservable combination. |
| Outliers | After a fit converges, reject observation j if ρⱼ > c·max(median(ρ), 1), the median over all input observations, and its residual is above numerical noise; then refit. c is `outlier_cutoff`, default 10 (about 9σ), minimum 3; `None` turns rejection off. The scale comes from the fit's residuals, so the cutoff grows when the data is noisier than the noise model says. The floor of 1 is the noise model's own scale: an observation within c sigmas of its stated noise is never rejected, so when the data is much cleaner than σ_model, a sensor with honestly stated large noise isn't rejected wholesale because the median fell. Because measurement noise is added to the model-error term and never replaces it, no source can be swamped by another's stated noise. At most a fraction `max_rejected_fraction` of input observations is rejected, default 0.25, below the median's 50% breakdown point. There is no separate minimum count: the user supplies the data, `None` turns rejection off, and the cap limits small sets. A pass that would exceed the cap, or leave no full state and fewer than 3 distinct position times, keeps the previous rejected set, and a refit that fails to converge is discarded in favour of the previous pass's fit, with no error. Before the first LM run, a pre-screen sets aside observations far beyond the starting candidate's residuals (algorithm step 2.7), so one gross error can't stop the first fit converging. No Huber weighting. |
| Covariance | Exactly one covariance, always valid: the least-squares covariance with the data's information scaled by σ̂₀², how well the fit actually matched, and the B* prior's left as given (equation 8); for a single state, where σ̂₀² is `None`, P from the noise model. Scaling the whole of P, as Orekit does, would scale the prior too: on clean data σ̂₀² → 0 would report B* known to 0 where only the prior constrains it, and on noisy data it would inflate a B* the prior pins. There is no optional or NaN covariance. It is a diagnostic: a TLE carries no covariance, and no covariance from the fit describes prediction beyond the arc. The docs must say it is the formal covariance, which assumes independent errors; that it is optimistic for dense data, because SGP4's model error is correlated in time; and that the honest measures of a TLE's accuracy are its residual RMS and its prediction error against held-out data. There is no robust (autocorrelation-consistent) estimate. |
| Output | Residuals and RMS values come from the returned `Sgp4`, re-initialized from the final GP set, so they describe exactly what the user propagates. Residuals are observed − computed, with RIC axes from the fitted state. RMS values are unweighted 3D norms over kept observations; `rms_velocity` and the velocity residuals are `None` where there is no velocity. `FitResult` includes `retrograde_factor`, without which the covariance can't be interpreted. `rejected` is ascending. The docs must say that `velocity_ric` is a rotated TEME residual, not the rate of change of the RIC position error. |
| no_std | The crate is `#![no_std]` with `alloc`, and the fit stays within that: `Vec`, `String` and `Box` come from `alloc`, and all math (QR, SVD, Cholesky, Gibbs/Herrick–Gibbs, element conversions) uses `libm` (`sqrt`, `atan2`, …), never the `f64` methods that need `std`. No new dependency. Every fit type and function builds with `--no-default-features`. |
| API stability | Every public struct and enum in the fit API is `#[non_exhaustive]`, so later releases add fields, variants and types without a breaking change. The `FitMeasurement` variants carry their fields inline and are built as struct literals, so a new field on an existing variant would be breaking; new noise forms, frames and measurement kinds go into their own non-exhaustive enums instead. Residual and RMS fields are `Option`, for position as well as velocity, so a later kind without a position (angles, range) can leave them empty (decision 56). Callers build options with `FitOptions::default()` and assign fields, and build observations with `new_fit_observation`, because struct literals don't work on non-exhaustive structs outside the crate. 0.4.0 is the cheap moment: adding the attribute later would itself be breaking. The `Fit` prefix is kept because everything is re-exported at the crate root. |

## API
Field names and types are provisional.

```rust
#[non_exhaustive]
pub struct FitObservation {
    pub datetime: DateTime,               // UTC is the only time scale today
    pub measurement: FitMeasurement,
}

#[non_exhaustive]                         // angles, range, ... later as new variants
pub enum FitMeasurement {                 // variants are built as struct literals
    State {
        frame: CoordinateFrame,           // TEME is the only frame today
        position: [f64; 3],               // [km]
        velocity: [f64; 3],               // [km/s]
        noise: Option<FitStateNoise>,     // measurement noise; None: model term only
    },
    Position {
        frame: CoordinateFrame,
        position: [f64; 3],               // [km]
        noise: Option<FitPositionNoise>,  // measurement noise; None: model term only
    },
}

#[non_exhaustive]                         // e.g. RIC sigmas can be added later
pub enum FitStateNoise {
    Sigmas { position: f64, velocity: f64 },  // [km], [km/s]; each ≥ 0, 0 meaning no noise
    Covariance([[f64; 6]; 6]),            // [km², km²/s, km²/s²], includes r–v correlation
}

#[non_exhaustive]
pub enum FitPositionNoise {
    Sigma(f64),                           // isotropic [km], ≥ 0
    Covariance([[f64; 3]; 3]),            // [km²]
}

// The one constructor, for every kind of measurement (a free function, as
// everywhere in the crate):
//
//     let obs = new_fit_observation(t, FitMeasurement::Position {
//         frame: CoordinateFrame::TEME, position: r, noise: None,
//     });
pub fn new_fit_observation(datetime: DateTime, measurement: FitMeasurement) -> FitObservation;

// GpMetadata and FitOptions implement Default. Being #[non_exhaustive], they are
// built from the default with fields assigned:
//
//     let mut opts = FitOptions::default();
//     opts.bstar_prior_center = Some(2.5e-4);
//     opts.metadata.catalog_number = Some(25544);

#[non_exhaustive]
pub struct GpMetadata {               // default: all None
    pub name: Option<String>,
    pub catalog_number: Option<i32>,
    pub intl_designator: Option<String>,
    pub classification: Option<char>,
    pub element_set_number: Option<i32>,
    pub rev_number: Option<i64>,      // at the fit epoch
}

#[non_exhaustive]
pub struct FitOptions {
    pub epoch: Option<DateTime>,             // default: latest observation
    pub initial_guess: Option<GenPerturbElementSet>, // default None
    pub metadata: GpMetadata,                // default: all None
    pub bstar_prior_center: Option<f64>,     // B*₀ [1/ER]; None: initial_guess's B*, else 0
    pub bstar_prior_width: f64,              // 1σ of the B* prior [1/ER], default 1e-2
    pub outlier_cutoff: Option<f64>,         // multiple of median ρ, default Some(10.0); None: off
    pub max_rejected_fraction: f64,          // of input observations, default 0.25, in (0, 0.5)
    pub max_iterations: usize,               // Jacobian builds per LM run, default set by testing
    pub tolerance: f64,                      // step size in units of 1σ, default about 1e-3
    pub initial_damping: f64,                // starting μ (unit-norm columns), default 1e-3
    pub max_damping: f64,                    // μ ceiling, default 1e10
    pub wgs: Option<Wgs>,                    // default WGS72
}

#[non_exhaustive]
pub struct FitResult {
    pub sgp4: Sgp4,                    // ready to propagate or write out
    pub rms_position: Option<f64>,     // √(Σ‖Δr‖²/N), unweighted, over the N kept observations with a position [km]; None if there are none
    pub rms_velocity: Option<f64>,     // same for velocity [km/s]; None if no kept observation has velocity
    pub residuals: Vec<FitResidual>,   // one per input observation, including rejected ones
    pub rejected: Vec<usize>,          // input indices of rejected observations, ascending
    pub covariance: [[f64; 7]; 7],     // C, data scaled by σ̂₀² (P for a single state); always valid; order, units:
                                       // n (Kozai, rad/min), a_f, a_g, χ, ψ, λ (rad), B* (1/ER)
    pub retrograde_factor: f64,        // f_r, +1 or −1; defines a_f, a_g, χ, ψ in the covariance
    pub variance_factor: Option<f64>,  // σ̂₀², None with no degrees of freedom (a single state)
    pub iterations: usize,             // Jacobian builds, summed over every LM run: both sides and all outlier passes
}

#[non_exhaustive]
pub struct FitResidual {                // observed − computed, from the returned Sgp4
    pub position: Option<[f64; 3]>,     // TEME [km]; None without a position (no current kind)
    pub velocity: Option<[f64; 3]>,     // TEME [km/s]; None for a position-only observation
    pub position_ric: Option<[f64; 3]>, // radial, in-track, cross-track [km], axes from the fitted state
    pub velocity_ric: Option<[f64; 3]>, // TEME velocity residual rotated into RIC axes [km/s]; None likewise
}

#[non_exhaustive]
pub enum FitError {
    /// Observation at this index has a non-finite value, a time that is not a valid date,
    /// a negative noise sigma, or a noise covariance that is not symmetric or not positive semidefinite
    InvalidObservation { index: usize },
    /// A FitOptions value is out of range, or the epoch is not a valid date.
    /// `field` names the option, e.g. "epoch" or "bstar_prior_width".
    InvalidOptions { field: &'static str },
    /// No full state and fewer than 3 distinct position times. Outlier rejection never causes it.
    TooFewObservations,
    /// No starting guess could be built: without an initial GP set, no candidate could be
    /// built from the data (e.g. positions with no pass of 3 points inside the span cap)
    /// or SGP4 failed on every one; with one, the fixed-point loop at the
    /// epoch couldn't evaluate any iterate
    StartingGuessFailed,
    /// SGP4 rejected the initial GP set or the epoch
    Sgp4(Sgp4Error),
    /// The covariance can't be computed, so no solution is returned
    Underdetermined,
    /// Iteration cap, μ ceiling, or a Jacobian column SGP4 couldn't evaluate on either side.
    /// Holds the best solution, with its covariance; never used as a fit result.
    NotConverged(Box<FitResult>),
}

pub fn fit_gp(obs: &[FitObservation], opts: &FitOptions) -> Result<FitResult, FitError>;
```

## Algorithm
1. **Validate input.** Checks run in this order and stop at the first failure.
   1. Options: `bstar_prior_width` finite and positive; `bstar_prior_center`, if set, finite (no range check: negative B* is legal, and format limits belong to the writers); `outlier_cutoff`, if set, finite and ≥ 3; `max_rejected_fraction` finite, > 0 and < 0.5; `max_iterations` ≥ 1; `tolerance` finite and positive; `initial_damping` and `max_damping` finite and positive, with `initial_damping` < `max_damping` (a violation names `max_damping`); `epoch`, if set, a valid date. Otherwise `InvalidOptions { field }`, naming the first field that failed. Metadata is not checked.
   2. Each observation: time a valid date; position and any velocity finite; any measurement-noise sigma finite and ≥ 0; any measurement-noise covariance finite, symmetric to a relative tolerance of about 1e-12 (then symmetrized), and positive semidefinite, with no negative variance (a rotated covariance can't have one, even with roundoff). Each 3-vector block (position; velocity) is judged in its own units: component i gets the scale dᵢ = √(mean variance of its block), and entry (i, j) may be asymmetric by at most 1e-12·dᵢ·dⱼ. The matrix scaled by 1/(dᵢ·dⱼ) is split into its eigenvalues (the Jacobi SVD of a symmetric matrix), the negative ones are dropped, and what is left must reproduce the scaled matrix to ε ≈ 1e-12 in every entry. Its factor, scaled back by dᵢ, is kept as the observation's noise factor F, so F·Fᵀ is R_sensor,j up to its own roundoff. A diagonal shift would instead add ε times the mean variance in every direction, which beside a huge variance buries an accurate axis. A sigma form is checked and factored as the equivalent diagonal covariance. A test against ε·tr(R_sensor) as a whole would hide a negative eigenvalue in a velocity block (km²/s²) beside km² position variances. A block with zero scale must be exactly zero, correlations included; an all-zero matrix counts as no noise. Otherwise `InvalidObservation { index }`. There is no range check on magnitudes; getting units right is the caller's job.
   3. The set: at least one full state or 3 distinct position times, or `TooFewObservations`. With the prior row this always gives at least p = 7 rows.
   4. The fit epoch: `epoch`, or the latest observation time, rounded to the TLE grid. Rounding fails only at the end of year `i32::MAX`; then `InvalidOptions { field: "epoch" }` for a user epoch, otherwise `InvalidObservation { index }` for the latest observation.
2. **Starting guess.**
   1. **B*₀** is `bstar_prior_center` if set, otherwise the initial GP set's B*, otherwise 0, for every candidate. It is also the prior center.
   2. **Sources.** With an initial GP set: propagate it to the fit epoch with SGP4 and use that state as the only candidate; if SGP4 can't, return `FitError::Sgp4(err)`. Without one: up to 3 full states at distinct times, those with the least stated position noise first (the trace of the position block of R_sensor, 0 without noise) and, among equals, the nearest the epoch, then triples (step 2.3) until there are 3 candidates. A triple gives a full state at its middle point's time. If no candidate can be built, return `StartingGuessFailed`.
   3. **Triples from three positions.**
      1. The middle point r₂ needs positions on both sides, since both methods return the velocity at r₂. The usable legs on each side are the available points below half the span cap whose time passes the timing screen (step 2.3.4). A pair of legs must have both in the same method's range (step 2.3.5), and pairs are ranked by their shorter leg, longest first, because a wider spread reduces the effect of noise, then by the ratio of the legs, nearest 1. Middle points are tried in order of their stated position noise (the trace of the position block of R_sensor, 0 without noise), then their distance from the epoch, in two passes. The first, balanced pass skips a middle point whose widest usable legs differ by more than 2× (such as the second-to-last observation at the default epoch) and takes only pairs whose legs are within 2× of each other. The second pass, run only if the first leaves fewer than 3 candidates, drops both limits, so 3 unevenly spaced positions still give a triple. Each middle point tries up to 3 pairs with distinct outer points, so one glitched outer point can't spoil every middle point near it.
      2. Separations are θ₁₂ = atan2(‖r₁ × r₂‖, r₁ · r₂) and likewise θ₂₃; `atan2` keeps precision at small angles, where `acos` does not.
      3. Four checks before the velocity: coplanar (r₂ within about 1° of the plane of r₁ and r₃, the widest pair, whose plane tilts least with noise); consistent direction (r₁ × r₂ and r₂ × r₃ point the same way, so a wrap past 180° is caught); a span cap (θ₁₂ + θ₂₃ below about 60–90°); and the timing screen. Two after it: Gibbs returns nothing unless N·D > 0 and D·(r₁ × r₂) > 0, which hold for any three points on a conic about the origin and fail when a glitch puts r₂ inside the chord r₁r₃; and the Kepler time of flight (step 2.3.4).
      4. **Timing.** The separations are measured from geometry alone, so two positions one orbit plus 10° apart look exactly like positions 10° apart, and Gibbs or Herrick–Gibbs would return a velocity wrong by km/s. Each leg's Δt must be within a factor of about 3 of θ/√(μ/r̄³), where r̄ is the mean radius of its two points. The angular rate over √(μ/r³) is √(1 + e·cos ν), so apogee needs a factor of 1/√(1 − e): 1.96 at e = 0.74, and a factor of 3 covers e up to about 0.89. On a near-circular orbit a leg that wraps one orbit has Δt at least 5 times the estimate (θ < 45°), but near the apogee of a high-eccentricity orbit a wrapped leg can pass (2.7× at e = 0.74), so this is only a cheap screen. The check that rules out wraps comes after the velocity: on the two-body orbit through r₂ with the computed v₂, the forward times of flight from r₁ to r₂ and from r₂ to r₃, from the mean anomalies of the three positions, must be within 10% of the measured Δt. Noise-free SGP4 positions miss by about 0.1%; a wrapped leg misses by a large part of a period.
      5. Use Gibbs if both θ₁₂ and θ₂₃ are at least θ_switch (about 3°) and Herrick–Gibbs if both are below it; skip a triple with one leg on each side.
      6. A triple that fails a check is skipped, and the next middle point is tried. Observations already used by an accepted candidate, including the full states, are not available to later triples. If the data doesn't allow 3 independent candidates, fewer are built.
   4. **The fixed-point loop** finds mean elements whose SGP4 state at τ = 0 reproduces a target state, in the same equinoctial elements as LM:
      1. Convert the target state to osculating equinoctial elements e_target = (n, a_f, a_g, χ, ψ, λ), with f_r chosen from its inclination and held fixed.
      2. Start from x₀ = e_target, with B* at B*₀.
      3. Each iteration: initialize SGP4 from x_k, convert its state at τ = 0 to osculating equinoctial e_k, form Δ = e_target − e_k (Δλ wrapped into (−π, π]), solve J·d = Δ, and set x_{k+1} = x_k + s·d. J is Broyden's estimate of ∂e/∂x, in elements scaled with n by the target's n. It starts at I, which makes the first step the classical fixed-point step x_k + s·Δ, and every trial SGP4 can evaluate, accepted or rejected, updates it by the rank-one secant J ← J + (δe − J·δx)·δxᵀ/(δxᵀ·δx). Where SGP4's periodic offset barely depends on the elements, J stays near I and the loop gains about three digits per step; where it does depend on them, J learns that (decision 38).
      4. **Mismatch.** q = max(‖Δr‖/tol_r, ‖Δv‖/tol_v) over the full state. The loop has converged when q < 1. It is checked before the first step, so a target that x₀ already reproduces exits at once.
      5. **Damping.** s is halved when a step doesn't reduce q (as in Orekit's O5 case) or when SGP4 can't initialize or evaluate the iterate (e.g. e ≥ 1). After a step that reduces q, s ← min(1, 2s), so brief damping doesn't leave the loop crawling: at a fixed s = 0.25, going from 1 km to 1 mm takes about 48 iterations instead of about 3. When J is singular (σ_min/σ_max < 1e-10), or s falls below 1/64 after J has been updated, J resets to I and s to 1, so a secant taken across an SGP4 branch switch can't stall the loop. While J is still I, s keeps halving, so the identity step can damp as far as it needs.
      6. **Iteration cap.** Set by testing. Every trial step counts, including rejected ones, so damping can't loop forever. If the cap is reached, the iterate with the smallest q is kept.
      7. **Failure.** If no iterate can be evaluated at all, the loop fails. A failed data candidate is dropped; if none is left, or the loop fails on the initial GP set, return `StartingGuessFailed`.
      - Classical elements are not used, because osculating ω, M and Ω are badly defined near e = 0 and i = 0, which makes the update oscillate (O1, O2, O5).
      - Each iterate uses whatever SGP4 branch its own elements select; nothing is frozen inside the loop.
      - **A source state not at the epoch** (the normal case, because the epoch is rounded to the TLE grid): run the loop at the state's time, propagate the result to the epoch, and run the loop again there. The second loop is the same code path as the initial GP set.
   5. **Noise model.** First propagate each candidate to every observation time and drop any that SGP4 fails on at the median observation or more: its median ρ would be infinite whatever the weights, and LM can't start from it. If none is left, return `StartingGuessFailed`. Set n₀ to the median mean motion (in rad/s) of the remaining candidates at the epoch, the only candidate's with an initial GP set, and build every Rⱼ from it (equation 3). Both stay fixed for the whole fit, so every candidate is scored with the same weights, one glitched candidate among 3 can't move them, and J stays comparable between iterations.
   6. **Scoring.** From those propagations compute ρⱼ (equation 3). If SGP4 fails at an observation time, or ρⱼ isn't finite (overflow with extreme values), ρⱼ = ∞ there, so it can never pass a cutoff test. The candidate with the lowest median(ρ) starts LM; on an exact tie, the one whose source (a state's time, or a triple's middle point) is nearer the epoch wins, so results are reproducible. The median keeps a few glitched or failed observations from deciding the score. All candidates use the same B*₀. There is no early exit when a candidate scores well: scoring costs about N SGP4 calls per candidate, about a fifth of one LM iteration for all 3. With an initial GP set there is one candidate and no scoring.
   7. **Pre-screen.** Skip if `outlier_cutoff` is `None`. Take ρⱼ for the winning candidate (the scoring values, or one propagation of the only candidate with an initial GP set) and set aside every observation with ρⱼ > max(c_gross, c)·max(median(ρ), 1), c_gross = 100, so the pre-screen is never stricter than the passes that recheck it. If that would break the cap or the kept-set rule of step 6.3, set aside nothing. The first LM run uses the rest, and the set-aside observations are the starting rejected set of step 6, whose passes recheck every observation, so one that fits the converged orbit returns. If the first run doesn't converge, `NotConverged` lists them as rejected. Without this, a single gross error (a unit mistake, a zeroed fix) dominates the first L2 fit and can stop it converging, which skips outlier rejection entirely.
3. **Record the branches.** Store SGP4's branch choices (deep space, the two resonances, simplified drag, the C3 term, the lunisolar RAAN rate and the half-day band) and f_r from the winning candidate's final iterate at the fit epoch, not from `initial_guess` at its own epoch, because the elements at the fit epoch can fall on the other side of an edge. The first LM run holds them.
4. **Iterate** (equations 5–7):
   1. Evaluate the residuals and cost.
   2. Build the Jacobian by central differences, with steps h_k = c·s_k.
   3. Apply the weights and scale the columns.
   4. Factor Ã by QR, then R by SVD, and solve for the damped step.
   5. Accept or reject the step by the gain ratio r, and update μ by Nielsen's rule.
   - Rejecting a step reuses the same Jacobian.
   - A trial step that makes SGP4 fail (e ≥ 1, n ≤ 0, decay) counts as a rejected step, not an abort.
   - Residuals and finite differences are evaluated with the run's branches forced, wherever the point is, so a difference may cross an edge. A trial point whose own elements choose other live branches is cut where the step crosses the first of the edges it crossed, put on that edge's target, a hair on the run's side, and tested by the gain ratio like any step; if it is accepted, the edge becomes active, up to 3 (equation 11). A step blocked within 1% of its length has no room to move toward the edge: the edge becomes active at once, the step test along it is applied, and the same μ is tried along it. From the interior, more than 1.5 targets from the edge, this happens only if the move onto the target predicts a reduction, since every held step includes that move undamped; otherwise the step is rejected. An edge whose gradient depends on the active ones isn't activated. With active edges, each step holds the edge functions as in equation 11, so the run slides along the edge; a trial point that a curved edge leaves outside the hold band (equation 11) is moved back onto the target, and a point closer to an active edge than a quarter of its target is first moved back to it, without the gain test. An edge is released, one per iteration, when its multiplier, compared per unit gradient, says the constrained step would leave it into the run's side, and at once when it stops changing the model.
   - A column of A with zero norm keeps D_kk = 1, so no NaN enters the QR or SVD; the rank test then reports it. A step whose predicted reduction δ̃ᵀ·(μ·δ̃ + g̃) is not positive is rejected without forming r.
   - If SGP4 fails at one perturbed point, use the 3-point one-sided difference on the other side. If both sides fail, stop iterating as for the iteration cap: keep the best solution so far, which leads to `NotConverged`. The current point always evaluates, because it was an accepted step.
5. **Converge.** Before each step, compute the undamped Gauss–Newton step from the same SVD and test it (equation 7). If it passes, the run has converged. If σ_min/σ_max < κ_tol at this iterate, skip the test this iteration. The run also stops on `max_iterations` Jacobian builds or μ > `max_damping`; both mark it as not converged and keep the best solution so far. The roundoff case, where steps fail only because J is at noise level, passes the step test before μ climbs, so reaching the ceiling means the fit is really stuck. With active edges, the test uses the Gauss–Newton step along the edges, without the move onto the targets, and fails while the point is more than 1.5 targets from an active edge (equation 11).
   - **Both sides.** After the run, each live edge the result is held against or lies within 3σ of (equation 11), nearest first, gets a second run from a point a hair across it, holding the branches chosen there. The lowest cost wins, but a later run replaces an earlier one only if its cost is lower by more than σ̂₀² of the earlier one: a nearer tie keeps the side fit first, with no flag, because the data can't tell the sides apart, unless only the later run converged. A single state has no degrees of freedom, so the margin is s²_floor (equation 11). Each run has its own `max_iterations`. A second run's result isn't checked for further edges, and two edges aren't crossed at once. The first run doesn't slide to its constrained optimum when the optimum is across: on its active edges, once the step test along them fails and no edge is released, it stops if the undamped Gauss–Newton step is predicted to lower J by more than the undamped step along the edges does, by more than the tie margin. Its slide floor is J minus the predicted reduction of the step along the edges. The result across stands if it converged and its cost is below the slide floor by more than the floor's tie margin; otherwise the first run resumes from where it stopped, with its own `max_iterations` and without stopping early, and the sides are fit again from its result (decision 47). Each outlier pass's refit (step 6.5) does the same, so a pass can change side.
   - **Eccentricity floor.** SGP4 replaces e < 1e-6 by 1e-6 along ω at each propagation time, after the secular and lunisolar terms have moved it, so near e = 0 the cost has creases that a linearization with the 6e-6 step can't follow. A run there can stall at its optimum and never pass the step test. When the chosen run hasn't converged and |(a_f, a_g)| ≤ 3e-6, a certificate runs with its branches held (decision 53):
     1. Hold (a_f, a_g) and refit the other five unknowns: LM with two constant rows in the constrained step, so the step test is the one along them (equation 7 confined, as on an edge). They must pass it, and as in the unconstrained test it is skipped while the five free unknowns are rank deficient (the fifth singular value below κ_tol of the largest).
     2. Search inside the disk |e| ≤ 3e-6: a compass search in (a_f, a_g), 8 directions starting along the current vector (the cost is a narrow valley along it, because turning the vector moves the floored perigee), each probe with the other five refit. Move to the lowest converged probe whose J is lower by more than the step test's threshold; otherwise halve the step, from 1.5e-6 down to 1e-8. A search that reaches 32 moves before the step falls below 1e-8 fails the certificate, so an unfinished descent is never certified.
     3. Probe outside the disk: (a_f, a_g) at e = 4e-6 and 1e-5 in 8 directions each, the other five refit.
     4. If no probe's J is below the search's result by more than the step test's threshold, the run is certified as converged at that point, provided at least one probe had a finite J; if none did, as when every ring crosses a branch edge, the certificate fails. Otherwise run LM from the lowest probe: converged is converged, a stall inside the disk starts another round, and anything else fails. At most 4 rounds; a failed certificate leaves the chosen run as it was, `NotConverged`.
6. **Reject outliers.** Skip if `outlier_cutoff` is `None` or the first LM run didn't converge: residuals from an unconverged fit can't be trusted to identify outliers. Each pass works from the current converged fit:
   1. Compute ρⱼ for every input observation, including ones rejected earlier, so every pass uses the same population.
   2. Flag j if ρⱼ > c·max(median(ρ), 1), the median over all input observations, and its residual is above numerical noise: ‖Δr‖ > 1 mm or, for an observation with velocity, ‖Δv‖ > 1 µm/s. The floors stop roundoff being flagged in noise-free fits; the velocity floor lets a state with a good position and a bad velocity be rejected. Both are fixed constants.
   3. If the flagged set would hold more than ⌊`max_rejected_fraction`·N_in⌋ observations, where N_in is the number of input observations, or would leave no full state and fewer than 3 distinct position times, keep the previous rejected set. The fit returns normally; `rejected` and `rms_position` show what happened.
   4. Stop when the rejected set is unchanged.
   5. Otherwise refit (steps 4–5) without the flagged observations, starting from the current solution. Every point is rechecked each pass, so a wrongly flagged point can return. If the refit doesn't converge, discard it, keep the previous pass's fit and rejected set, and stop.
   6. Stop after 10 refits (set by testing). If the rejected set would still change after the last one, it is oscillating: keep the pass with the lowest median(ρ) over all input observations. A last refit whose set has settled, or can't change under the limits of step 6.3, is kept.
7. **Finish.**
   1. Compute a fresh, undamped Jacobian at the solution, with its run's branches forced.
   2. Compute P from its SVD (equation 8). If σ_min/σ_max < κ_tol, return `FitError::Underdetermined`. κ_tol is set by testing: degenerate cases must fail and the shortest legitimate arcs must pass. Legitimate correlations are far from the threshold: an n–λ correlation of 0.99999 gives σ_min/σ_max of about 3e-3.
   3. The returned covariance scales the data's information by σ̂₀² and leaves the prior's as given (equation 8), from a second QR and SVD of A with its data rows divided by σ̂₀; it is P for a single state, where σ̂₀² is `None`.
   4. Convert the equinoctial elements to classical elements (equation 9), in degrees wrapped into [0, 360) and n in rev/day. The special cases are exact zeros only: e = 0 sets ω = 0, and χ = ψ = 0 sets Ω = 0, which covers both degenerate inclinations (i = 0 when f_r = +1, i = 180° when f_r = −1). Small nonzero values need no threshold. For the node this is exact: any Ω gives the same orbit as long as ω + f_r·Ω is kept. For the eccentricity it is not: SGP4 floors e at 1e-6 along ω, so below that the orbit depends on ω, and ω = 0 at e = 0 is a convention that moves the orbit by up to about 2·a·1e-6 (14 m in LEO) against other splits (open item 19).
   5. Copy ndot/2 and nddot/6 from `initial_guess`, or set them to 0. Set `tle_checksum_valid` to `None`.
   6. Re-initialize SGP4 from the final GP set and compute every residual and RMS from it, not from the internal x, because the round trip through classical elements loses a little precision. Residuals are observed − computed; velocity residuals exist only for observations with velocity. RIC axes come from the fitted state at each time: R = r̂, C = (r × v)/‖r × v‖, I = C × R.
   7. Return the result, or `FitError::NotConverged` if the fit didn't converge. `NotConverged` holds the last accepted iterate, which has the lowest J up to the negligible rises from moving a point back to an active edge's target, with all fields filled as for a normal result; if its covariance fails, return `Underdetermined` instead.

## Equations

```
 GP FIT: WEIGHTED NONLINEAR LEAST SQUARES
 ═══════════════════════════════════════════════════════════════════════

 1. UNKNOWNS                                        p = 7

        x = [ n   a_f   a_g   χ   ψ   λ   B* ]ᵀ  ∈ ℝᵖ

        a_f = e·cos(ω + f_r·Ω)         χ = tanᶠʳ(i/2)·sin Ω
        a_g = e·sin(ω + f_r·Ω)         ψ = tanᶠʳ(i/2)·cos Ω
        λ   = M + ω + f_r·Ω            f_r = +1 (i ≤ 90°),  −1 (i > 90°)


 2. OBSERVATIONS                      j = 1 … N,    τⱼ = tⱼ − t₀  (min)

        τⱼ = ( (jdⱼ − jd₀) + (fracⱼ − frac₀) )·1440      split JD from utc2jday

        zⱼ = [ rⱼ ; vⱼ ] ∈ ℝ⁶,   mⱼ = 6,   Sⱼ = I₆               full state
        zⱼ = rⱼ ∈ ℝ³,          mⱼ = 3,   Sⱼ = [ I₃  0₃ ]        position only

            ⎡ z₁ ⎤             ⎡ S₁·SGP4(x, τ₁)  ⎤
        z = ⎢ ⋮  ⎥ ,    h(x) = ⎢        ⋮        ⎥   ∈ ℝᵐ,   m = Σⱼ mⱼ
            ⎣ z_N⎦             ⎣ S_N·SGP4(x, τ_N)⎦

        y(x) = z − h(x)                                    residuals


 3. WEIGHTS AND OUTLIERS

        Rⱼ = R_sensor,j + σ²_model · Mⱼ     R_sensor,j: the observation's measurement
                                             noise (0 if none)

        Mⱼ = diag( I₃ , n₀²·I₃ ),  or I₃ for a position

        n₀ = median mean motion of the starting candidates [rad/s],
             fixed for the fit (not the unknown n)

        σ_model = 1 km                       internal constant, SGP4 model error

        Rⱼ = Lⱼ·Lⱼᵀ   (QR of [ Fⱼ  σ_model·Mⱼ^½ ]ᵀ,  Fⱼ·Fⱼᵀ = R_sensor,j)

        W^½ = blockdiag( L₁⁻¹ … L_N⁻¹ )

        Rejected observations are removed from z, h and R, so N and m
        count only kept observations.

        ρⱼ = ‖ Lⱼ⁻¹·yⱼ ‖ / √mⱼ          normalized residual

        reject j  if  ρⱼ > c · max( median(ρ), 1 )    median over all input observations
                 and  ( ‖Δrⱼ‖ > 1 mm  or  ‖Δvⱼ‖ > 1 µm/s  (with velocity) )

        at most ⌊ max_rejected_fraction · N_in ⌋ rejected,  N_in = input observations,
        and the kept set keeps a full state or 3 distinct position times


 4. NONLINEAR PROBLEM

        min  J(x) = y(x)ᵀ · W · y(x)  +  ( (B* − B*₀) / σ_B )²
         x


 5. LINEARIZED SUBPROBLEM  (each iteration, about x_k)

        h(x_k + δ) ≈ h(x_k) + H·δ          H = ∂h/∂x |ₓₖ   ∈ ℝ^(m×p)

                   h(x_k + h_k·e_k) − h(x_k − h_k·e_k)
        H₍:,k₎  =  ─────────────────────────────────────    central diff
                                  2·h_k

                   −3·h(x_k) + 4·h(x_k ± h_k·e_k) − h(x_k ± 2h_k·e_k)
        H₍:,k₎  =  ± ───────────────────────────────────────────────    one-sided
                                         2·h_k

        h_k = c·s_k       recomputed from the current x_k each iteration

            element            s_k                          c
            n                  min( |n|, 1/τ_max )          6e-6  (≈ ε^⅓)
            a_f a_g λ          1                            6e-6
            χ ψ                min( max( √(χ² + ψ²), 1e-5 ), 1 )   1e-4
            B*                 max( |B*|, B*_ref )          c_B = 1e-3

        τ_max = maxⱼ |τⱼ|. Capping s_n at 1/τ_max keeps the phase step h_n·τ
        at most c, so the central difference stays accurate on long arcs:
        |n| alone gives a 1e-5 relative truncation error over 14 days of LEO.
        B*_ref = 1e-3 is a fixed B* scale. A step tied to σ_B would be 1000
        at σ_B = 1e6, which SGP4 can't propagate, and roundoff-sized for a
        tight prior. The χ, ψ step scales with the node vector because the
        deep-space periodics shift it by an amount that doesn't shrink with
        it, in axes turned by the node; the 1e-5 floor (i ≈ 0.001°) keeps the
        step from vanishing at i = 0.

            ⎡ W^½ · H    ⎤          ⎡ W^½ · y(x_k)       ⎤
        A = ⎢            ⎥      b = ⎢                    ⎥
            ⎣ e_Bᵀ / σ_B ⎦          ⎣ (B*₀ − B*_k) / σ_B ⎦

        e_B = unit vector selecting B*

        min  ‖ b − A·δ ‖²
         δ


 6. COLUMN SCALING

        D = diag( ‖A₍:,1₎‖ … ‖A₍:,p₎‖ )

        Ã = A·D⁻¹          δ̃ = D·δ          ⇒   diag(ÃᵀÃ) = I


 7. LEVENBERG–MARQUARDT STEP

        Ã = Q·R            (Householder QR, m × 7 → 7 × 7)
        R = U·Σ·Vᵀ         (Jacobi SVD, σ₁ ≥ … ≥ σ₇)        ÃᵀÃ is never formed

        c = Uᵀ·Qᵀ·b        g̃ = Ãᵀb = V·Σ·c

        δ̃(μ) = Σᵢ  σᵢ / (σᵢ² + μ) · cᵢ · vᵢ      solves ( ÃᵀÃ + μ·I )·δ̃ = g̃

        δ = D⁻¹·δ̃          x_(k+1) = x_k + δ

        gain ratio      r = ( J − J' ) / δ̃ᵀ·( μ·δ̃ + g̃ )

        r > 0  →  accept,  μ ← μ·max( ⅓, 1 − (2r − 1)³ ),  ν ← 2
        r ≤ 0  →  reject,  μ ← μ·ν,  ν ← 2ν,  re-solve from the same SVD

        μ₀ = initial_damping,  ν₀ = 2,  reset at the start of every LM run
        μ > max_damping  →  stop, not converged

        convergence  (undamped step δ̃_GN = δ̃(0) = Σᵢ cᵢ/σᵢ · vᵢ)

            Σᵢ cᵢ²  ≤  max( tolerance² · J / max(m + 1 − p, 1),  (m + 1)·s²_floor )

        Σᵢ cᵢ² = δ̃_GNᵀ·g̃ = δ_GNᵀ·P⁻¹·δ_GN, the step's squared Mahalanobis
        length, computed from c so that no σᵢ is divided by.
        J / max(m + 1 − p, 1) ≈ σ̂₀², so the test uses the scaled covariance.
        s²_floor is the squared whitened residual per row that roundoff can
        leave, about (1 µm / σ_model)² = 1e-18, set by testing, because
        noise-free fits drive J to roundoff. The floor counts it once per
        row: SGP4's roundoff is smooth in time, so the step it leaves grows
        with the rows, about 0.7·J. It is not multiplied by tolerance², which
        would put it near 1 nm, below SGP4's roundoff.


 8. COVARIANCE & FIT QUALITY       (at x̂,  μ = 0,  fresh Jacobian)

        P = ( HᵀWH + e_B·e_Bᵀ/σ_B² )⁻¹  =  D⁻¹ · V · Σ⁻² · Vᵀ · D⁻¹

        Underdetermined  if  σ₇ / σ₁ < κ_tol        κ_tol ≈ 100 × Jacobian error ≈ 1e-4

                    J(x̂)
        σ̂₀²  =  ───────────                  ≈ 1 if the noise model is realistic
                 m + 1 − p

        σ̂₀² is None when m + 1 − p = 0, which only a single full state gives

        returned covariance:

            C = ( HᵀWH / ŝ²  +  e_B·e_Bᵀ/σ_B² )⁻¹,    ŝ² = max( σ̂₀², s²_floor ),
            or  P  when σ̂₀² is None

        C comes from a second QR and SVD of A with its data rows divided by
        ŝ. Where the data dominates, C ≈ σ̂₀²·P; where only the prior
        constrains B*, C reports σ_B for it.

        σ_k  = √P_kk          corr_ij = P_ij / √( P_ii · P_jj )


 9. OUTPUT ELEMENTS                (at x̂, f_r fixed for the fit)

        e = √( a_f² + a_g² )                ω + f_r·Ω = atan2( a_g, a_f )

        Ω = atan2( χ, ψ )                   i = 2·atan( √(χ² + ψ²) ),  or π − that if f_r = −1

        M = λ − ω − f_r·Ω                   n [rev/day] = n [rad/min] · 1440 / 2π

        e = 0  →  ω = 0          χ = ψ = 0  →  Ω = 0  (i = 0, or i = 180° if f_r = −1)

        angles in degrees, wrapped into [0, 360)


 10. REV NUMBER                    (from initial_guess, at the fit epoch)

        u₀ = ω₀ + M₀,  u₁ = ω₁ + M₁   mean argument of latitude of the guess
                                       and the fit, each in [0, 2π)

        k  = round( ( n̄·Δt − (u₁ − u₀) ) / 2π )     n̄ = mean of the two
                                                    mean motions,
        rev₁ = rev₀ + k                              Δt = fit − guess epoch

        u₁ − u₀ + 2π·k is the phase travelled, so k counts the ascending-node
        passages, forward or back. Rounding needs n̄·Δt to within π. Orekit
        computes floor( (u₁ + n·Δt) / 2π ), which can be one off when either
        epoch is near a node.

 11. BRANCH EDGES

        g(x)  edge function, its sign the side:
              Brouwer period − 225 min
              n − 0.0034906585,  0.0052359877 − n  [rad/min]
              n − 8.26e-3,  9.24e-3 − n            live when e ≥ 0.5
              e − 0.5                              live when n is in the half-day window
              h_p − 220 km                         live outside deep space
              e − 1e-4                             live outside deep space, h_p ≥ 220 km
              i − 3°,  177° − i                    live in deep space
              e − 0.65,  e − 0.70,  e − 0.715      live under half-day resonance

        In the column-scaled unknowns y = D·x, with c and the SVD R̃ = U·S·Vᵀ
        of equation 6, and active edges gᵢ:

        Q   orthonormal basis of the ∇_y gᵢ (modified Gram–Schmidt),  P = I − Q·Qᵀ
        tᵢ  = sideᵢ · max( 1e-6 · ‖∇_y gᵢ‖,  16·ε·|threshold| )      target
        dᵢ  = tᵢ − gᵢ   if gᵢ is beyond tᵢ, or within tᵢ/4 of the edge
              0         between the two (moving out would go uphill)
        δ_p = minimum-norm δ with ∇_y gᵢᵀ·δ = dᵢ
        δ   = δ_p + P·w,   w = argmin ‖S·Vᵀ·P·w − (c − S·Vᵀ·δ_p)‖² + μ·‖w‖²
        predicted reduction = uᵀ·(2c − u),   u = S·Vᵀ·δ        (no cancellation)
        with no active edge: δ̃ᵀ·(μ·δ̃ + g̃), as in equation 7

        hold band: |tᵢ|/4 ≤ sideᵢ·gᵢ ≤ 1.5·|tᵢ|.  A trial or cut point outside it
        is moved back by Newton moves along the ∇_y gᵢ to within |tᵢ|/2 of tᵢ.

        step test along the edges:  Σⱼ ((Uᵦᵀ·c)ⱼ)² over the directions P keeps
        ≤ max( tolerance² · J / max(m + 1 − p, 1),  (m + 1)·s²_floor ),  Uᵦ from S·Vᵀ·P,
        and every sideᵢ·gᵢ ≤ 1.5·|tᵢ| (farther out the point is in the interior)

        release, one edge per iteration: at the undamped constrained step δ*,
        r = 2·(S·Vᵀ)ᵀ·(S·Vᵀ·δ* − c) = Q·R·λ;  release the edge with the most
        negative sideᵢ·λᵢ·‖∇_y gᵢ‖ < 0, the multiplier of the unit gradient,
        since λᵢ is in cost per unit of gᵢ.  An edge that stops being live is
        released at once.

        blocked step: a trial crossing live edges is cut at the first, at the
        fraction f = g₀/(g₀ − g₁) of the step, put on the targets, and tested by
        the gain ratio; if f < 0.01, or the cut point predicts no reduction,
        the edge is held at once and the same μ is tried along it, provided
        the point is within 1.5·|t| of the new edge or δ_p predicts a
        reduction; otherwise the step is rejected

        distance from an edge, in sigmas:

        d = |g| / √( s² · Σⱼ ( (Vᵀ·∇_y g)ⱼ / σⱼ )² ),    s² = J / max(m + 1 − p, 1)

        other side fit if the edge is active or d ≤ 3; it replaces the best if

            J_other < J_best − margin,   margin = J_best / (m + 1 − p),
                                         or s²_floor when m + 1 = p (one state)

        or, within the margin, if it converged and the best didn't.

        The 3σ trigger is from the edge measurement (decision 41): a result in
        the interior whose other side won was at most 2.2σ from the edge.
```

Because the columns of Ã have unit norm, Marquardt's diag(ÃᵀÃ) damping reduces to μ·I: column scaling and Marquardt scaling are the same operation.

The prior row keeps the B* column norm at or above 1/σ_B, so column scaling can't divide by zero on that column, and a B* column that is exactly zero (GEO over a few hours) is harmless: the returned covariance then reports σ_B for B*, because σ̂₀² scales only the data's information (equation 8). The prior counts in J and the degrees of freedom, and it is excluded from `rms_position` and `rms_velocity`.

The median is used because outliers inflate an RMS scale: one point can never exceed √N times the RMS, so a 10× RMS cutoff can't fire below N = 100. For clean Gaussian residuals, median(ρ) is about 0.94 for full states and 0.89 for positions, so c = 10 means about 9σ. With residuals at about σ_model = 1 km, as in LEO, that is a position glitch above about 10·0.94·√6 ≈ 23 km in a full state, or 10·0.89·√3 ≈ 15 km in a position; the threshold grows with the actual residuals when they are larger, and the floor keeps it at about that size, c sigmas of each observation's stated noise, when they are smaller; smaller glitches stay in at full weight. Rejected observations stay in `residuals` and are excluded from J, the RMS values and the degrees of freedom.

## Validation

### Orekit cross-check cases
Orekit's TLE generation tests (`FixedPointTleGenerationAlgorithmTest` and `LeastSquaresTleGenerationAlgorithmTest`, Apache 2.0) are single-state round trips: parse a TLE, propagate it to its epoch, convert that state back to a TLE, and compare. Only the TLEs are reused; no Orekit code is copied. Each case runs through `fit_gp` on the TEME state at the TLE epoch, a square 7×7 system with the prior row, without `initial_guess`, because passing the TLE would start LM at the answer and test nothing. The metadata comes from `metadata`.
- **Elements:** the orbital elements are recovered from the state alone. The fit also runs once without `bstar_prior_center`, where B* comes out as 0, because at τ = 0 the state doesn't depend on it.
- **Text round trip:** the test passes the TLE's B* as `bstar_prior_center`, so the result's B* equals it exactly, and copies ndot and nddot onto the result before writing (legitimate, because SGP4 doesn't use them).

| Case | Object | Why it is useful |
|---|---|---|
| O1 | 31135 (LEO, i = 2.47°, e = 0.0021) | Near-equatorial, low drag |
| O2 | 27508 (GEO, i = 0.057°, e = 0.0005) | Deep space, near-equatorial, near-circular |
| O3 | 25544 (ISS) | Standard LEO; Orekit reproduces both TLE lines exactly |
| O4 | 05709 (n ≈ 0.996 rev/day, i = 10.8°) | Deep space, 24-hour resonance; Orekit reproduces line 2 exactly |
| O5 | 33153 (INTELSAT 25, i = 0.0042°, e = 0.0003) | Hard convergence case: Orekit's default fixed-point settings fail, and it needs damping (scale 0.5) and more iterations |

```
O1  1 31135U 07013A   11003.00000000  .00000816  00000+0  47577-4 0    11
    2 31135   2.4656 183.9084 0021119 236.4164  60.4567 15.10546832    15

O2  1 27508U 02040A   12021.25695307 -.00000113  00000-0  10000-3 0  7326
    2 27508   0.0571 356.7800 0005033 344.4621 218.7816  1.00271798 34501

O3  1 25544U 98067A   21035.14486477  .00001026  00000-0  26816-4 0  9998
    2 25544  51.6455 280.7636 0002243 335.6496 186.1723 15.48938788267977

O4  1 05709U 71116A   21105.62692147  .00000088  00000-0  00000-0 0  9999
    2 05709  10.8207 310.3659 0014139  71.9531 277.0561  0.99618926100056

O5  1 33153U 08034A   21327.46310733 -.00000207  00000+0  00000+0 0  9990
    2 33153   0.0042  20.7353 0003042 213.9370 323.2156  1.00270917 48929
```

Orekit's tolerances, as targets:

| Case | Orekit fixed point (relative, per element) | Orekit least squares (relative, per element) | Orekit least-squares RMS |
|---|---|---|---|
| O1 | 5.2e-9 | 1.0e-12 | 3.755e-9 |
| O2 | 9.2e-8 | 1.6e-12 | 8.8e-11 |
| O3, O4 | TLE lines reproduced exactly (here: the same lines as the parsed TLE written out) | n/a | n/a |
| O5 | Epoch and metadata reproduced; converges only with damping | n/a | n/a |

**Passing criteria:**
- **Elements:** n, e, i, ω, Ω, M recovered within the Orekit fixed-point tolerance for O1 and O2; the least-squares columns are the stretch target.
- **Text round trip:** for O3 and O4, `to_tle_*` writes the same two lines for the fit as for the parsed TLE. The writer's formatting can differ from the original lines (decision 45), so the contents are compared, not the original text.
- **Hard case:** O5 converges with the default `FitOptions`. Needing user tuning, as Orekit does, counts as a failure.
- **Metadata:** catalog number, classification, international designator and element set number carry through `initial_guess` exactly, and a field set in `metadata` overrides it.
- **Rev number:** moving the state forward or back by one orbital period before conversion moves the rev number by one, as in Orekit's test; a fit epoch just after an ascending node counts that passage, and one just before doesn't.
- **Stale guess:** an `initial_guess` from before a simulated maneuver is still used as the start, and the bad fit shows in `rms_position` and σ̂₀², or as `NotConverged`.

### Synthetic tests
Truth comes from a known TLE, so SGP4 model error is zero and exact recovery is possible. The layers run from cheapest and most deterministic to statistical.

**Noise-free recovery.** Full states from a truth TLE recover the six orbital elements to near machine precision (RMS < 1 mm), and `residuals[j]` lines up with observation j. With B*₀ equal to the truth, B* is recovered too; otherwise the prior biases it by about (σ_marginal/σ_B)²·(B*₀ − B*_true), which sets its tolerance.

**Deterministic checks** (no Monte Carlo):
- **Velocity term:** the internal velocity sigma equals n₀·σ_model, with n₀ the median candidate mean motion, for a LEO and a GEO fixture, and stays fixed through the fit and every outlier pass. A large velocity glitch on one of the 3 nearest states doesn't change n₀ beyond the spread of the other two.
- **B* prior center:** with `bstar_prior_center` set and an `initial_guess` with a different B*, B*₀ is the option's value. A single LEO state at the epoch returns B* equal to the center exactly; a tight width on a 1-day ISS arc holds B* at the center within the bias formula.
- **B* prior width:** an ISS fit over 1 day gives the same B* with `bstar_prior_width` at 1e-2 and at 1e6, within the bias formula. A GEO fit stays near B*₀ and reports σ_B* ≈ σ_B, on noise-free data too. A 6-hour GEO fit completes without a divide by zero.
- **Two sources:** two full-state sources, both with model-error-sized residuals, fit together with equal weights; the solution matches the correctly weighted combined fit, neither is rejected, and the result is the same whichever is the majority.

**Positions and measurement noise.**
- **Bookkeeping:** noise-free fits with all states, all positions, and mixed sets (alternating, random subsets, a velocity block at the start or end, a single state among many positions) recover the orbit to RMS < 1 mm and agree with each other; position-only observations report no velocity residual.
- **Information:** P_pos-only − P_mixed is positive semidefinite; trace(P) falls monotonically as the fraction of full states rises; with the states' measurement σ_v very large the mixed fit converges to the position-only result.
- **Noise forms agree:** a diagonal `Covariance` equal to the `Sigma` or `Sigmas` form gives the same solution and P; a rotated, anisotropic covariance changes P as the rotated weights predict; a TEME covariance rotated from RIC sigmas (asymmetric at roundoff) and a singular covariance are accepted; a sigma of 0 gives the same fit as `None`; a covariance with a negative eigenvalue, or asymmetric beyond the tolerance, returns `InvalidObservation { index }`.
- **Two sensors:** GPS-like full states every 10 min (σ_r = 10 m, σ_v = 1 cm/s) and radar-like positions (σ_r = 100 m). With simulated model error at σ_model added to both, combined beats either alone (smaller trace(P), NEES ≈ p) and σ̂₀² ≈ 1.
- **Measurement noise below model error:** states with 10 m measurement noise give the same solution and P as with no measurement noise, within about 0.01%; with measurement noise 10× σ_model, those observations are down-weighted about 100×.
- **Outlier normalization:** the same large outlier in all components, once in a position and once in a state, reaches about the same ρⱼ and is rejected; if the state scores about √2 higher, the √mⱼ normalization is missing.

**Monte Carlo** (fixed seeds, K fits). Add Gaussian noise with exactly σ_model in position and n₀·σ_model in velocity.

| Check | Statistic | Pass if |
|---|---|---|
| Unbiased | Mean of x̂ − x_true | Within ~3·std/√K of 0 |
| Covariance correct | NEES: (x̂ − x)ᵀ·C⁻¹·(x̂ − x) with the returned C, averaged | ≈ p, within χ² bounds for K·p degrees of freedom |
| Noise level honored | σ̂₀² | Mean ≈ 1; (m + 1 − p)·σ̂₀² follows χ²(m + 1 − p) |

Run these on an orbit and arc where the data determines B*, such as LEO over several days. Where the prior dominates, as at GEO, the expected NEES is about p − 1. With few rows σ̂₀² runs slightly low, because the prior row adds almost nothing to J but counts as a degree of freedom, so the χ² check needs m ≫ p.

**Outliers.**

| Case | Expected |
|---|---|
| Clean Gaussian noise, K Monte Carlo fits | `rejected` is empty, and σ̂₀² and NEES are unchanged |
| Noise-free data | `rejected` is empty |
| 1–2 glitches among about 100 observations | Exactly the glitches are rejected, and the result matches a fit with them removed |
| A unit error (a position in meters read as kilometers) among about 100 states | The pre-screen sets it aside, the first fit converges, and it stays rejected |
| An observation set aside by the pre-screen that fits the converged orbit | It returns in the first outlier pass |
| Clean GPS-like states, residuals far below σ_model, with 20% radar positions whose stated 50 km noise is honest | No radar observation is rejected (the floor) |
| Noise 100× smaller or larger than σ_model, same glitches, each with ρ above c | Same rejected set as with noise at σ_model |
| A full state with a good position and a glitched velocity | It is rejected (velocity floor) |
| A wrongly flagged point in an early pass | It returns once the fit improves |
| 3 observations, one glitched | ⌊0.25·3⌋ = 0, so nothing is rejected |
| More than `max_rejected_fraction` of observations would be flagged | The previous pass's set is kept, and the fit returns normally |
| A pass's refit doesn't converge | The previous pass's fit and rejected set are returned |
| A rejected set that oscillates between passes | Stops at the pass limit with the lowest-median(ρ) pass |
| The first fit doesn't converge | Rejection is skipped; `NotConverged` |
| Rejection that would leave no full state and fewer than 3 position times | The previous pass's set is kept |

**Edge cases.**

| Observations | Rows | Expected |
|---|---|---|
| None | 1 | `TooFewObservations` |
| 2 positions, or 3 at the same time | 7, 10 | `TooFewObservations` |
| 1 full state | 7 | Fits; `variance_factor` is `None`; covariance is P |
| 3 positions | 10 | Fits |
| 1 full state + 1 position | 10 | Fits |
| 2 full states, same time | 13 | Fits, with a covariance |
| 3 positions microseconds apart, with an initial GP set | 10 | `Underdetermined` |
| A synthetic rank-deficient Jacobian (unit test of the rank check) | – | `Underdetermined`, with no solution |

**Starting guess.**
- A glitch on the state nearest the epoch: another candidate wins the scoring, and the fit matches one with the glitch removed.
- Glitches on the 2 nearest states: the third candidate wins.
- Noisy full states near the epoch and accurate ones further out: the accurate ones are the candidates.
- Noise-free data where two candidates score exactly the same: the one nearer the epoch is chosen.
- The two-loop path (loop at the source state's time, propagate, loop again at the epoch), which is the normal path in real use; the Orekit cases only exercise the single-loop path. Each case starts from a noise-free truth TLE and checks that the starting guess reproduces SGP4's propagated source state at the epoch and that LM converges to the truth:
  - **0.43 ms offset:** half a TLE-grid step, as with the default epoch; the guess matches the single-loop result to well below 1 mm.
  - **Several hours:** the B*₀ and re-initialization errors are visible in the guess but removed by LM.
  - **Epoch outside the observation span:** a user epoch hours before or after every observation; for a single state, up to about a day (Known limitations).
  - **Deep space:** a GEO or 12-hour orbit, where re-initializing at the epoch restarts the resonance integration.

**Starting triples.** Velocities only far from the epoch; no velocities at all; the nearest middle point failing coplanarity (the next triple is used); positions from several passes (the timing check rejects straddling triples); an HEO (e ≈ 0.74) pass near perigee and near apogee (the timing check accepts both, with margin); positions ending at the default epoch (the second-to-last position is skipped as a middle point, and the legs are balanced); a glitch on one position (it appears in at most one triple, and another wins); a glitched single state among many positions (a triple wins); too few positions for 3 independent triples (fewer candidates, the fit still runs); positions where no triple passes the checks and there is no state (`StartingGuessFailed`).

**Branch edges.** O1–O5 don't sit near an edge, so these cases are separate, with the truth just inside each edge.
- Truth far from every edge: the branches are the starting branches, and the fit converges.
- A run started just across a stored-flag gate (225 min from both sides, the whole-day gate, the half-day gate in n, e = 0.5) keeps its branches and converges against the gate with it active; the fit on both sides crosses and reaches the truth.
- At the perigee, C3, RAAN-rate and half-day band edges, a run started just across converges on its side within the trigger distance, and the fit on both sides reaches the truth.
- A finite-difference column whose points straddle a gate is central, with the held branches forced, and matches both one-sided columns; a point across evaluates but isn't on the held side.
- Each edge function changes sign where SGP4 changes branch, to adjacent doubles.
- The constrained step meets its targets and is the ordinary damped step with no edges; the near-tie rule keeps the side fit first.
- The edge measurement of decision 41 (2048 noisy fits over 16 edges) is rerun by hand when this code changes, not in CI.

**Eccentricity floor.** Near-circular truths from 1 day of ISS-type LEO every 10 minutes and 3 days of GEO every 30 minutes, from states and positions.
- Noise-free truths at e = 0, 1e-7 and 5e-7: the fit on both sides stalls (1-day LEO states at e = 0), and with the certificate every fit converges, within 0.2 mm of the truth over the arc on LEO and 2 cm on GEO.
- With 10 m of noise and truths at e = 0 to 2e-6, every fit converges, and each certified cost is within the tie margin of the five other unknowns refit at the truth's eccentricity vector.
- From a truth at e = 1e-5 and a start with e = 0, the certificate leaves the disk and converges at the truth's e.
- A converged fit, and one stalled outside the disk, pass through unchanged.

**Finite-difference steps.** At LEO, near-circular LEO, GEO, HEO and 12-hour fixtures, compare the Jacobian built with steps h, h/2 and 2h; each column should agree to about 1e-6 relative. Where the B* column is below roundoff (GEO over short arcs), check instead that the B* entries of P agree. A perturbed point where SGP4 fails falls back to the one-sided formula on the other side. This test sets c and c_B.

**LM convergence.** Noise-free fits (the Orekit cases and noise-free recovery) must stop by the step test, not by the μ ceiling or the iteration cap; this sets s²_floor. Noisy fits must stop by the step test with `iterations` well below `max_iterations`; this sets `tolerance` and `max_iterations`.

**Solver and rank test.**
- **QR/SVD accuracy:** on ill-conditioned fits (a 10-day GEO arc, a near-circular LEO arc), the step and P agree with a reference built from a Jacobian checked by Richardson extrapolation, to the Jacobian's own accuracy. The same data solved by normal equations is kept as a comparison, to show the digits saved.
- **Rank test:** degenerate cases return `Underdetermined`, and the shortest legitimate arcs pass, among them a single 10-minute LEO pass of positions only, with and without 100 m measurement noise; this sets κ_tol. The smallest singular vector of a degenerate case points at the expected element combination.
- **Re-solve:** after a rejected step, the new μ reuses the SVD, and the step matches a fresh factorization of [Ã; √μ·I] to roundoff.

**Output.**

| Case | Expected |
|---|---|
| Equinoctial → classical → equinoctial | Recovered to roundoff, prograde and retrograde (f_r = ±1) |
| e = 0 exactly; i = 0 (f_r = +1) and i = 180° (f_r = −1) exactly | ω = 0 and Ω = 0, also for negative zeros; at i = 0 and 180°, moving Ω while keeping ω + f_r·Ω propagates the same to 1 mm; at e = 0, another ω differs only within SGP4's 1e-6 eccentricity floor (about 2·a·1e-6) |
| Residual sign | A known +1 km radial offset in an observation gives `position_ric[0]` ≈ +1 |
| Residuals versus the returned `Sgp4` | Propagating `sgp4` and subtracting from each observation reproduces `residuals` exactly |
| `NotConverged` | All fields filled; `residuals` and `rejected` match the last accepted iterate |

**Options.** Each invalid value returns `InvalidOptions { field }` naming that field: `bstar_prior_width` ≤ 0 or not finite; `bstar_prior_center` set but not finite; `outlier_cutoff` below 3 or not finite; `max_rejected_fraction` ≤ 0, ≥ 0.5 or not finite; `max_iterations` = 0; `tolerance` ≤ 0 or not finite; `initial_damping` or `max_damping` ≤ 0 or not finite, or `initial_damping` ≥ `max_damping`, which names `max_damping`; `epoch` not a valid date. With two invalid fields, the first in validation order is named.

**API stability.** Doctests, which compile as an outside crate, build `FitOptions` from `default()` with assigned fields, build mixed observations through `new_fit_observation` and `FitMeasurement` literals, and read every `FitResult` field.

**Practical notes.**
- **Random numbers:** fixed seeds throughout, with a small SplitMix64 + Box–Muller generator in the test module, so fixtures don't shift with `rand` versions.
- **Runtime:** everything except the Monte Carlo runs in the default `cargo test`. Run the Monte Carlo at K ≈ 50 by default, with a K ≈ 500 version behind `#[ignore]`.

### Real-data tests
Every test above uses SGP4-generated truth, so model error never appears. These fixtures test behavior under real model error, and they are required before 0.4.0 is published.

| Fixture | Source | Orbit | What it adds |
|---|---|---|---|
| Sentinel-1A | Copernicus POD precise orbit (AUX_POEORB) | LEO, 693 km | Observable B* and real drag mismatch |
| GPS G05 | CODE multi-GNSS final orbit (SP3), via the IGS | MEO, about 2 rev/day | Deep-space path, with near-resonance error that SGP4 doesn't model at low e |
| QZSS J02, J03 | Same CODE product | Inclined geosynchronous, about 1 rev/day | Whole-day resonance path |

The fixtures are in `test/fit_real/` (sources, conversion and attribution in `test/TEST.md`): 3 days each, 2022-11-19T23:59:42Z to 2022-11-22T23:59:42Z, every 10 minutes. Swarm was the plan's LEO source, but ESA's terms for its Earth observation data allow passing the data on only to recipients who accept those terms, so a Swarm extract can't be published; Copernicus Sentinel data may be redistributed and modified with a notice. The CODE product, the only multi-GNSS orbit reachable without a login, holds no geostationary satellite (QZS-3 is J07), so both QZSS fixtures are inclined geosynchronous orbits, which take the same whole-day resonance path.

**Passing criteria:**
- The outlier cutoff rejects no good data in a maneuver-free window.
- σ̂₀² is stable across neighboring arcs: neighbouring 1-day arcs within a factor of 2.
- **Covariance realism:** compare prediction error against held-out data within the fit arc with the returned covariance C, and record how optimistic it is. The result sets the numbers in the docs' covariance warning.
- **Density:** thin the same data from its densest sampling (10 s for Sentinel-1A) to one state per 20 min and record how much the formal covariance shrinks.
- **Fit-window guidance:** fit arcs of increasing length and record where the held-out prediction error stops improving. This sets the guidance in open item 13.
- **Position only:** refit every fixture window with each velocity dropped, so each observation becomes a position at the same time. With no full state, the start must come from Gibbs/Herrick–Gibbs triples, so this also exercises the triple checks on real data, with the timing check passing for every accepted triple. The fit converges with default options. Along the arc, its propagated positions agree with the full-state fit's to within that fit's `rms_position`. Record the position-only fit's held-out prediction error and σ̂₀² next to the full-state values.
- **Measurement noise on real data:** repeat the position-only fit with Gaussian noise of about 100 m added to each position and stated as its measurement noise. Over 3 days the elements agree with the clean position-only fit within 1.5σ of the noisy fit's covariance, and σ̂₀² grows by less than half, because the stated noise is below the model error. Over 1 day of GPS the model error (about 120 m) is no larger than the noise, and σ̂₀² triples.

**Building the fixtures:**
- Confirm each source's current access and license terms before committing data. Commit only a small converted extract.
- Pull a real QZSS file first, and confirm it holds the satellite needed; current availability is unverified.
- Convert from Earth-fixed to TEME offline with Earth orientation data, using a separate tool such as Orekit, and take velocities from that tool if the SP3 files hold only positions. The conversion error must stay well below SGP4's error.
- Choose windows without maneuvers.

### Values set by testing
| Value | Where | Set by |
|---|---|---|
| c = 6e-6, c_node = 1e-4 with a 1e-5 floor, c_B = 1e-3, B*_ref = 1e-3 | Finite-difference steps | Step-halving test |
| c_gross = 100 (or the cutoff, if larger) | Pre-screen | Outlier tests |
| `tolerance` = 1e-3, `max_iterations` = 25, s²_floor = 1e-18 per row | LM convergence | LM convergence tests, real data (at most 5 builds) |
| κ_tol = 1e-4 | Rank test | Rank test, real data (0.03 to 0.24) |
| Edge trigger (3σ), edge offset (1e-6, floor 16 ulps), active edges (3), blocked fraction (0.01), restore at a quarter of the target, hold limit (1.5 targets) | Branch edges | Edge measurement (decisions 41–43) |
| tol_r = 1e-8 km, tol_v = 1e-11 km/s, iteration cap 50, reset scale 1/64 | Fixed-point loop | Orekit cases and two-loop tests |
| Pass limit 10 | Outlier loop | Outlier tests |
| Disk radius 3e-6, probe rings 4e-6 and 1e-5, 8 directions, search steps 1.5e-6 down to 1e-8, at most 32 search moves, 4 rounds | Eccentricity floor certificate | Near-circular grids (decision 53) |
| θ_switch = 3°, span cap 90°, coplanarity 1°, timing factor 3, leg balance 2, 3 pairs per middle point, time-of-flight tolerance 10%, radius bound 20× the median | Starting triples | Starting-triple tests, real position-only fits |

## Known limitations
These are documented for users rather than handled in code.

- **Fixed model error.** σ_model = 1 km is right for LEO over days but not for every orbit class and arc length. It affects the B* prior balance, the single-state covariance, and how observations with large measurement noise balance against model-dominated ones; σ̂₀² rescales every other covariance.
- **Unstated measurement noise.** An observation without measurement noise is weighted as if its error were SGP4's model error alone, so a source much noisier than that (a poor receiver) gets more weight than it should unless its noise is given.
- **Small glitches.** Glitches beyond the outlier cutoff (in LEO with the default cutoff and 1 km residuals, about 23 km in a full state and 15 km in a position) are rejected; smaller ones stay in at full weight. The floor keeps the cutoff at least that large on cleaner data, so in a fit with 50 m residuals a 5 km glitch stays in, weighted as the noise model says.
- **Lyddane switch near i = 11.46°.** In deep space SGP4 chooses its long-period periodic form at each propagation time, by whether the perturbed inclination is below 0.2 rad. The lunisolar periodics move the perturbed inclination over the arc, so for a mean inclination inside a narrow window some observations use one form and some the other: about 0.018° wide (11.444–11.461°) for a 10-day GEO arc and 0.027° (11.474–11.501°) for the O4 elements. Each observation flips at its own inclination, so the window holds up to N + 1 branch patterns rather than two sides, and SGP4 doesn't report which form a propagation used, so the fit can't hold or compare them. Each flip moves that observation's position by 14 m to 2 km (GEO) or 10 to 17 km (O4 elements). A truth inside the window may return `NotConverged` (noisy fits: 10 of 12 converged for GEO, 0 of 12 for the O4 elements), or a fit with a larger `rms_position`. Outside the window every observation uses the same form, and fits behave normally. Holding each observation's form while differencing was measured and not adopted: these fits then converge, but at σ = 1 km mostly at local minima in another branch pattern, reported as converged (decision 41).
- **A single state far from the epoch.** One state fixes where the satellite is at its own time, about λ₀ + n·Δt, so the n–λ correlation grows with the distance Δt to the epoch, and over days drag adds B* to it. For one ISS state with the default prior width, σ_min/σ_max falls from 2.2e-3 at 6 hours to 4.2e-4 at 1 day, 1.3e-4 at 2 days and 6e-5 at 3 days, below κ_tol: the step test is skipped there, the run stops on the damping limit, and the fit returns `Underdetermined`. The limit with the default prior is about 2 days; a prior width of 1e-3 keeps 3 days at 1.8e-4. The docs must say that a single state should be fitted at an epoch near its own time, its default, and that one more than a day from a user epoch needs more data or a tighter B* prior.
- **B\* sigma from noise-free GEO data.** Over a day or less at GEO, B\*'s effect is below SGP4's roundoff, so the B\* column of the Jacobian is roundoff: exactly 0 at one point and 5.5e-5 at a neighbouring one. With noise-free data the variance factor is floored at s²_floor, which can turn that column into information: a 1-day noise-free fit reports σ_B\* of 1.9e-5 or 1e-2 depending on where it stops, and a 3-day one about 2e-6. With real noise the variance factor isn't floored and σ_B\* stays at the prior width.
- **A run of consistent glitches.** The outlier passes start from a least-squares fit, so a block of observations that are wrong in the same way pulls that fit toward them and can hide. Measured on 145 ISS states (a day every 10 minutes noise-free, and 3 days every 30 minutes with 1 km noise), with 100 km added in the same direction to consecutive states: 5 or 10 are rejected, but 20 (14% of the data) are absorbed and none is rejected; 30 states off by 60 km are absorbed too. This is the masking every L2-based rejection has. A known bad block should be removed by the user; the residual plot shows it.
- **The C3 edge from a nearly circular orbit.** Below e ≈ 6e-6, smaller than the finite-difference step, the eccentricity's gradient comes out too small (e/h of its value, h the step), so a result's distance from the e = 1e-4 edge is overstated and the fit on its other side may not be tried. That needs a near-circular result within a few σ of e = 1e-4, which takes noisy data or a short arc. Fixing it would need the gradient of e from (a_f, a_g) analytically.
- **Eccentricity below SGP4's floor.** Below e = 1e-6 the fitted eccentricity is resolved only to SGP4's floor: the certificate finds a point no probe around it improves on, not the global optimum inside the disk. With noise or model error of 10 m or more, which real data always has, every certified fit measured was as good as a fit at the true eccentricity, within the tie margin. With cleaner synthetic data the certified point can sit measurably above the truth's: noise-free, it is within 0.07 mm of the truth over a day on LEO and 7 mm over 3 days on GEO; on GEO, of 80 fits each, 1 was worse than the truth's by more than the tie margin with 1 m of noise, 12 with 1 cm and 3 with 10 cm (none on LEO). On GEO with 1–10 cm of noise, 4 of 30 stalled fits fail the certificate, because the five-element refit stalls too, and return `NotConverged`. The docs must say that a near-circular fit's eccentricity below 1e-6 is resolved only to SGP4's floor.
- **Two edges at once.** The fit crosses one edge at a time, from its first result. An answer that lies across two edges together, such as the e = 0.70 half-day band and the lower half-day gate in n, isn't found: the fit returns the best result on one side of them.
- **The covariance is optimistic on real data.** The returned covariance assumes independent residuals; real SGP4 model error is correlated in time, so it is too small, more so the denser the sampling and the longer the arc. Measured on real orbits (decision 51): at a 10-minute spacing the actual position error inside the arc is about 11 times the formal σ over 1 day and 25 times over 5; a day of Sentinel-1A every 10 s is about 70 times too small, every minute about 28 times, every 20 minutes about 7 times, while the actual error stays the same. Thinning saves time but doesn't make the covariance honest. The docs must say so, give these numbers, and point to `rms_position` and prediction against held-out data as the measures to trust. No covariance describes prediction beyond the fit arc.
- **Maneuvers inside the arc.** A single GP set can't describe the orbit before and after a burn, so the fit returns a compromise with a large `rms_position` and no error. Outlier rejection doesn't catch it, because median(ρ) is itself large and the 25% cap stops rejection long before half the data could go. An automatic detector isn't provided: a runs test on residual signs would false-alarm on real data, because SGP4 model error is itself smooth and systematic. This matches practice elsewhere: CelesTrak fits operator ephemerides and issues a separate `[PM]` set after a known maneuver; the Naval Space Command AUTODC process checks RMS over the fit span and its subsets and refers failures to analysts; Orekit models maneuvers as estimated parameters, which SGP4 can't. The docs must say: with known maneuver times, split the observations at each one and fit each segment separately; without them, an RMS well above what is typical for the orbit class is the warning sign, and a plot of along-track residuals against time shows a kink at the maneuver. Possible later additions, outside `fit_gp`: an RMS over subsets of the arc from the existing residuals, or a split-arc helper that fits each half separately and compares.
- **Sparse position-only data.** Without a full state, the start needs a triple: three positions within the span cap (about 60–90° of arc) that pass the timing check. Sparse tracking, such as one or two optical points per night on a GEO object, never gives one, so without `initial_guess` the fit returns `StartingGuessFailed`. That is the intended response; the docs must say that such data needs an `initial_guess`.
- **Isotropic model error.** Mⱼ adds σ_model equally in every direction, but SGP4's real error is mostly along-track and much smaller radially. A sensor that is accurate in one direction, such as radar range, is still weighted as if its error there were σ_model, so the fit uses less of that sensor's information than it could. Sources far better than the model error (the goal's GPS and ephemeris sources) are unaffected. A model-error term shaped in the candidate orbit's RIC axes could be added later without an API change.
- **No progressive arc extension.** A start more than half a revolution-per-arc valley out in n (about 30 m/s in velocity for a 3-day LEO arc) can converge to the wrong revolution count. Starts built from the data are far better than that unless every full state carries large measurement noise (σ_v of tens of m/s); a stale `initial_guess` is the user's choice.
- **No real-data test of a true geostationary orbit.** The QZSS fixtures are inclined geosynchronous (e ≈ 0.075, i ≈ 41°); no geostationary satellite (e ≈ 0, i ≈ 0) was available without a login (decision 51). A CDDIS multi-GNSS product with QZS-3 (J07) or a BeiDou GEO would add one.
- **No real-data test of the half-day resonance path.** The fixtures cover LEO, MEO and the whole-day resonance, but no Molniya-type orbit. Precise public HEO ephemerides are hard to find, and none was among the sources used in step 9 (decision 51), so the SGP4-generated held-flag tests cover it.

---

## Open items
- **14. Deferred: covariance extras.** Conversion to Kozai elements (P_K = G·P·Gᵀ) and a 6×6 position and velocity covariance at time t (C = B·P·Bᵀ). The 6×6 helper leaves out most SGP4 model error and is likely overconfident past the fit span, so it waits until a real-data fixture shows how far to trust it. Adding it later breaks nothing.

## Decision log
Closed items, in the order they were settled. The current design is in the sections above; these record why.

- **1. Initial guess and metadata.** Replaced a `FitStart` enum with separate `initial_guess` and `metadata` options, so a user can supply either, both, or neither, at the cost of a per-field precedence rule.
- **2. Sigma weighting.** Began as global user sigmas (1 km, σ_v derived) and became an internal model-error term plus optional per-observation measurement noise (items 22, 24, 26).
- **3. Mode boundaries.** Each fit is held to one flag set. A second complete fit per nearby edge was designed and later dropped (item 27).
- **4. RIC residuals.** `FitResidual` reports both TEME and RIC.
- **5. Covariance output.** One covariance, with the data scaled by σ̂₀² (P for a single state; decision 35), plus σ̂₀². A robust covariance was designed and later dropped (item 27).
- **6. B\* always fitted.** The covariance is always the full 7×7 with no zeroed row or column.
- **7. Outlier handling.** Median-scaled cutoff, no Huber. Errors between about 3σ and 10σ stay in at full weight; Huber can be added later if real data shows a need.
- **8. Finite-difference steps.** Per-element scales with a larger B* coefficient. A 1e-7 B* step gave an exactly zero column at GEO over 6 hours; the prior row makes that harmless.
- **9. Convergence criteria.** Mahalanobis step test with a noise-free floor; `initial_damping` and `max_damping` are options.
- **10. Input validation.** Unsorted input and duplicate timestamps are accepted; zero degrees of freedom occurs only for a single state, where σ̂₀² is `None`.
- **11. Single state.** `gp_from_state` was dropped; a single state goes through `fit_gp` as a square system.
- **12. Observation type.** A time plus a `#[non_exhaustive]` `FitMeasurement` enum, so new kinds don't break the API. Its variants carry their fields inline (decision 31).
- **15. Rev number at a moved epoch.** Advanced by the ascending-node passages between the epochs, from the phase at both (equation 10). Orekit's floor((u + n·Δt)/2π) uses the phase at one epoch only and can be one off near a node.
- **16. Starting guess.** Up to 3 independent candidates scored by median ρ: the nearest states, topped up with Gibbs/Herrick–Gibbs triples.
- **17. Weakly observable B\*.** Solved by the B* prior. B*'s effect on position falls steadily with altitude and grows about as t². At GEO, B* = 1 shifts position by about 3 mm at 6 hours and 6 m at 14 days, and the 1σ B* over 14 days is about 4 (position-only, σ_r = 100 m). The default prior also limits how much B* can absorb unmodeled forces at high altitude; users who want that can loosen `bstar_prior_width`.
- **19. Progressive arc extension: not adopted.** It would guard against a start more than half a revolution-per-arc valley out in n. Data-built starts are far better than that, and a stale `initial_guess` is the user's choice. Recorded as a known limitation.
- **21. 0.4.0 scope.** The plan had grown into a general multi-sensor orbit-determination design and was split into a core 0.4.0 and roadmap steps; the roadmap was later cut (item 27) and its remaining step merged back (item 28).
- **22. Derived velocity sigma.** σ_v = n·σ_r (now n₀·σ_model, item 26), because a position error σ_r on an orbit goes with about n·σ_r of velocity error; a fixed 1 m/s gave GEO velocities almost no weight.
- **23. Outlier rejection in 0.4.0.** In its simple form: global median, 10× cutoff, 1 mm and 1 µm/s floors, 25% cap. It is scale-free and small, real GPS receiver data does glitch, and because measurement noise is added to the model-error term (item 26), it can't swamp a source.
- **24. No per-observation noise in 0.4.0** (reversed by item 28). With model error dominating, per-observation sigmas used as weights could only mis-state relative accuracy; item 26 resolved this by adding measurement noise to the model-error term instead.
- **25. Plan cleanup.** Reorganized into a design section and per-step roadmap sections, with no decision changed.
- **26. Measurement noise and model error separated.** `sigma_position` and `sigma_velocity` were documented as SGP4 model error but set by the user, with a warning not to set them to sensor noise. Both were removed: σ_model = 1 km is internal, with velocity n₀·σ_model, and measurement noise is added to it per observation. σ_model is fixed because an estimate collapses on noise-free data and frees B* from its prior. Removing the options before release is free; adding one back later isn't breaking.
- **27. Roadmap cut to step 1.** Removed: alternative flag sets with the stall stop (complex, for a rare case, with a proximity window that relied on the optimistic covariance); the Newey–West robust covariance (already conditional on real data, and the covariance is only a diagnostic); and noise groups (superseded by item 26, taking item 20 with them). The gate-edge limitation and its measured jumps were kept, and the real-data realism test now sets the docs' covariance warning. Any of them can return without a breaking change.
- **28. Roadmap 1 merged into 0.4.0.** Positions, Gibbs/Herrick–Gibbs triples and measurement noise were the only roadmap step left, and the 0.4.0 API was already shaped around them. They moved in unchanged except for the `noise` argument on `FitStateObs::new`, `StartingGuessFailed` covering data that yields no candidate, and the position outlier cutoff. The Scope table became implementation steps.
- **29. Red team after the merge.** Noise validation relaxed: sigmas ≥ 0, covariances symmetric to roundoff and positive semidefinite. Sparse position-only data returning `StartingGuessFailed` is intended and documented. The isotropic model-error term is a recorded limitation. Added a real-data measurement-noise test and a short position-only pass to the rank-test fixtures.
- **30. no_std.** The fit follows the crate's `#![no_std]` + `alloc` setup: `libm` for all math, no new dependency, and a `--no-default-features` build in every implementation step.
- **31. Step 3 (API and validation).** One constructor, the free function `new_fit_observation(datetime, measurement)`, for every kind of measurement. The `FitStateObs` and `FitPositionObs` payload structs were dropped: `FitMeasurement::State` and `::Position` carry their fields inline and are built as struct literals, which a `#[non_exhaustive]` enum allows outside the crate. The cost is that a new field on an existing variant would be breaking, which is unlikely because noise forms, frames and new kinds each have their own non-exhaustive enum. The per-kind shortcuts (`from_state`, `from_position`) were dropped too. The covariance check scales each position or velocity block by its own variance, because one trace-based shift hides velocity-block errors. `FitError` has a hand-written `Debug`, because `Sgp4` has none. The noise enums allow `clippy::large_enum_variant`: boxing a 6×6 covariance would cost an allocation per observation. The fit types are re-exported at the crate root now; `fit_gp` follows in step 7.
- **32. Noise factors can't fail after validation.** σ²_model·Mⱼ keeps Rⱼ positive definite only in exact arithmetic. Step 1.2 accepts a negative eigenvalue down to about ε times a block's mean variance, and adding σ²_model to variances around 1e16 is lost to roundoff, so a Cholesky of the sum can fail for very large stated noise. Rⱼ depends on n₀, which isn't known until the starting guess, so validation can't check the sum, and a failure there would break the rule that input errors come before any propagation. Instead validation keeps a factor F of the measurement noise, and Lⱼ is built by QR of [F, σ_model·Mⱼ^½]ᵀ, which always has full rank. F comes from the eigenvalues of the scaled covariance with the negative ones dropped, not from a Cholesky after a diagonal shift: the shift adds ε times the block's mean variance in every direction, which beside a 1e6 km axis buries a 10 m one (0.7 km² against 1e-4 km²), while dropping roundoff-sized negative eigenvalues changes no direction by more than the covariance's own roundoff. A negative variance is rejected outright, since a rotated covariance never has one. Rejected alternatives: a floor on n₀ (an arbitrary constant that changes the weights of slow orbits) and magnitude bounds on the sigmas (at the 1e-12 tolerance they would cap GEO velocity sigmas near 1 km/s and tighten further for slower orbits). Internally n₀ is in rad/min, the unit of the internal elements, converted to rad/s for the velocity term.
- **33. Outlier floor.** ρⱼ > c·max(median(ρ), 1). Without the floor, data much cleaner than σ_model shrinks the median, so a minority sensor with honestly stated large noise (20% radar at 50 km beside GPS at 50 m) is rejected wholesale: the swamping the noise design was meant to prevent, in reverse. The cost is that on clean data a glitch within c sigmas of the noise model (about 23 km in a LEO state) stays in, at the weight the noise model gives it.
- **34. Gross-outlier pre-screen.** Observations with ρⱼ > 100·max(median(ρ), 1) against the starting candidate are left out of the first LM run and rechecked by every outlier pass. It reuses the scoring values, so it costs nothing except with an initial GP set, where it costs one propagation per observation. Without it, a single unit error can stop the first fit converging, and outlier rejection, which needs a converged fit, never runs.
- **35. The covariance scales the data, not the prior.** C = (HᵀWH/ŝ² + e_B·e_Bᵀ/σ_B²)⁻¹ instead of σ̂₀²·P. σ̂₀² estimates how well the noise model describes the data; it says nothing about the B* prior, which the user sets. Scaling both reported σ_B* ≈ 0 for a noise-free GEO fit, where only the prior constrains B*. It costs a second QR and SVD at the end of the fit.
- **36. Review of steps 1–4.** An outside review of the plan and steps 1–4 led to decisions 33–35, the eigenvalue factor in decision 32, and these fixes: balanced triple legs; coplanarity tested against the outer pair; a timing factor of 3; candidate states ordered by stated noise; a fixed B* scale for the B* step; the n step capped by 1/τ_max; the convergence floor outside tolerance² and the Σcᵢ² form; guards for a zero column, a non-positive predicted reduction, e ≥ 1 by roundoff in the state conversion, and epoch rounding failure; the rev number from the phase at both epochs (decision 15); and two more branches in open item 18. Not adopted: rejecting very large stated sigmas, which the eigenvalue factor makes unnecessary.
- **37. Step 5 (starting guess).** Built as designed, with these choices. A source whose fixed-point loop fails, or that SGP4 can't propagate to the epoch, is replaced by the next source rather than reducing the candidate count, and its observations stay available. A candidate whose median ρ is infinite (SGP4 fails at most observation times) is dropped before the winner is chosen, because LM can't start from it. The positions of full states not used as candidates may form triples. Triple legs: on each side of a middle point the usable legs are the available points below half the span cap that pass the timing check, scanned only within the longest time that can pass it (3·(cap/2)/√(μ/r_max³)), so a dense position-only set costs O(N) per middle point. The middle point is skipped if the widest usable leg on one side is more than 2× the widest on the other (this skips the second-to-last position at the default epoch); otherwise each side takes the point whose separation is nearest the shorter widest leg. First values: tol_r = 1e-8 km and tol_v = 1e-11 km/s (O1–O4 converge in 2–3 trials, with element errors of 6e-10 relative or less against Orekit's 5.2e-9 and 9.2e-8), a cap of 50 trials, θ_switch = 3°, span cap 90°, coplanarity 1°, timing factor 3, leg balance 2. The scoring values of the winner are kept for the pre-screen of step 8. `CheckedObservation` now keeps the observation's `DateTime`, which a candidate's first loop uses as its epoch. Near-equatorial deep-space orbits stalled in the planned fixed-point loop (decision 38).
- **38. Broyden fixed-point loop.** The planned loop, x ← x + s·(e_target − e(x)), is Newton's method with ∂e/∂x replaced by I, and converges only where SGP4's mean-to-osculating offset barely depends on the elements. Below about 0.1° in deep space it doesn't: the Lyddane lunisolar periodics shift the node vector (χ, ψ) by as much as the vector itself (about 1.2e-4 against 3.7e-5 for O5, 2.5e-4 against 5e-4 for the O2 elements at a 2024 epoch), in axes rotated by the mean node Ω, so ∂e/∂x in (χ, ψ) is rotation-like with entries of 0.5 to 3. No step scale makes that step a descent direction, and the loop stalled at its cap 13 m (O5) and 26 m (GEO) short. Station-kept GEO satellites sit at 0.01–0.1°, so this is the normal case for GEO. Broyden's method keeps the identity as its starting Jacobian, one SGP4 evaluation per trial and no finite differences, and learns ∂e/∂x from the secants of its own trials; a reset to I when damping fails covers a secant taken across a branch switch. Results: LEO, O4 and Molniya converge in 3–4 trials as before, near-equatorial GEO in 6–9, O5 in 15, with no reset needed in any test. Rejected: a finite-difference Newton fallback (6 or more extra evaluations per step, and finite differences through SGP4's branch switches) and Newton from the start (the same costs on every orbit to fix a problem only some have).
- **39. Review of step 5.** An outside review of step 5 led to these changes. Triples: balance is a noise preference, not a correctness rule (the method-range check keeps each method in its range), so the hard balance rule that rejected 3 unevenly spaced positions became a strict first pass with a relaxed fallback; legs are paired by the widest shorter leg within the balance and range limits, by binary search, instead of the leg nearest the shorter widest leg by difference, which could pick a 1° leg beside 20° and break the balance limit; each middle point tries up to 3 pairs with distinct outer points, so a glitched endpoint no longer spoils every middle point near it; middle points are ordered by stated position noise first, as states are; and the scan window uses at most 20× the median radius, so one unit error can't make the triple search O(N²). Gibbs gained the conic sign checks N·D > 0 and D·(r₁ × r₂) > 0, and every triple a Kepler time-of-flight check, because the timing screen's "at least 5×" bound for a wrapped leg holds only near-circular (a wrap near an e = 0.74 apogee passes at 2.7×). Broyden loop: a singular J also resets s; the reset after s < 1/64 happens only once J has been updated, so the identity step can keep damping; the update skips non-finite or vanishing steps; and the wrap of Δλ leaves in-range angles untouched, keeping full precision near 0. Scoring: candidates SGP4 fails on at most observation times are dropped before n₀ is set, not after, and a non-finite ρⱼ is stored as ∞, so it can't slip past the step 8 pre-screen. Not adopted: none of the findings. First values: leg balance 2, 3 pairs per middle point, time-of-flight tolerance 10%, radius bound 20× the median.
- **40. Step 6 (LM solve).** Built as designed, with these choices. `levenberg_marquardt` takes the kept observations as input indices, so the outlier passes of step 8 reuse it unchanged, and returns the last accepted point with a status: converged, iteration cap, μ ceiling, a Jacobian column that fails on both sides, or a starting point SGP4 can't evaluate at every kept observation (possible without the pre-screen; step 7 maps every status but the first to `NotConverged`). A point is evaluated only if SGP4 initializes with the held flags and propagates to every kept time; that one test rejects trial steps and switches a Jacobian column to the one-sided formula, for a gate and for an SGP4 failure alike. The prior row of the Jacobian is set exactly. μ is floored at the smallest positive double after an accepted step, so a long run of good steps can't drive it to 0, from which rejections couldn't raise it. The step-halving test changed the χ, ψ steps: at near-equatorial GEO a fixed 6e-6 gave columns wrong by 1e-4 (O2, 6 hours) to 9e-3 (O2, 10 days), because the deep-space periodics turn the node shift with the mean node and the curvature grows like 1/‖(χ, ψ)‖²; scaling the step by the node vector's length with c = 1e-4 brings every column at every fixture to about 1e-6 or better. Values set: c = 6e-6, c_node = 1e-4 with a 1e-5 floor, c_B = 1e-3, B*_ref = 1e-3, s²_floor = 1e-18, `tolerance` 1e-3 and `max_iterations` 25 (noise-free fits from the data need up to 11 builds, noisy fits at most 6). Measured: with the truth just inside each gate (225 minutes from both sides, whole-day, half-day in n, e = 0.5), a start across the gate keeps its flags and ends at the iteration cap or the μ ceiling with 0.1–0.75 km RMS, and a start on the truth's side converges to roundoff. The e = 0 measurement is in open item 19; the branch jumps are in decision 41.
- **41. Branch edges (open item 18).** This supersedes decisions 3 and 27 on alternative flag sets: a fit is now repeated on the other side of a nearby edge, which the forced branches and edge sliding make reliable. The perigee-220 km (simplified drag), e = 1e-4 (C3 and δω/δM dropped), lunisolar RAAN rate (zeroed within 3° of i = 0 and 180°, `Branches::raan_rate` in [sgp4.rs](../src/sgp4.rs)) and half-day resonance coefficient (polynomials switch at e = 0.65, 0.70 and 0.715) branches are set by the elements at the epoch. The Lyddane switch (perturbed i < 0.2 rad in deep space) is tested at each propagation time, so in an arc near i = 0.2 rad some observations use one branch and some the other. None is a stored flag, so step 6 as first built didn't hold them. Measured after step 6, with noise-free states every 10–60 minutes and each edge found by bisection to adjacent doubles. "Straddled column" is the relative error of a central-difference column whose ±h points fall on both sides of the edge; it is about the jump over 2h. "Noisy fits at the edge" counts converged LM runs from the data, truth a hair inside each side, 6 noise seeds per side, at σ_model = 1 km and at 10 m. With the truth a quarter of the bracket away from the edge, or outside the Lyddane flip window, every fit converged (12/12) in 2–5 builds.

    | Branch, truth, arc | Position jump | Straddled column | Noisy fits at the edge, 1 km / 10 m |
    |---|---|---|---|
    | e = 1e-4, LEO, B* 1e-4, 1 day | 3.4 m | 1.2% (a_f, a_g) | 12/12, 12/12 |
    | e = 1e-4, LEO, B* 1e-4, 3 days | 7.7 m | 2.6% | 12/12, 12/12 |
    | e = 1e-4, LEO, B* 1e-3, 1 day | 34 m | 12% | 10/12, 4/12 |
    | Perigee 220 km, e = 0.01, B* 1e-4, 1 day | 100 m | 64% (n), 28% (a_f, a_g), 4% (χ, ψ) | 8/12, 2/12 |
    | Perigee 220 km, e = 0.01, B* 1e-3, 1 day | 8.3 km | 3× to 63× | 3/12, 0/12 |
    | RAAN rate, i = 3°, GEO, 1 day | 205 m | 27% (χ, ψ) | 2/12, 0/12 |
    | RAAN rate, i = 3°, GEO, 10 days | 2.0 km | 2.7× | 1/12, 0/12 |
    | RAAN rate, i = 177°, GEO, 10 days | 5.9 km | 7.7× | 0/12, 0/12 |
    | Half-day, e = 0.65, 2 days | 19 m | 1.6% (a_f, a_g) | 12/12, 10/12 |
    | Half-day, e = 0.70, 2 days | 9.5 m | 0.8% | 12/12, 12/12 |
    | Half-day, e = 0.70, 10 days | 219 m | 14% | 12/12, 11/12 |
    | Half-day, e = 0.715, 2 days | 16 m | 1.3% | 12/12, 12/12 |
    | Lyddane, GEO (Ω = 80°), 10 days | 14 m to 2.0 km per observation | | 10/12, 10/12 |
    | Lyddane, GEO, 3 days | | | 9/12, 11/12 |
    | Lyddane, O4 elements, 10 days | 10 to 17 km per observation | | 0/12, 0/12 |
    | Lyddane, O4 elements, 3 days | | | 0/12, 0/12 |

    The C3 and perigee jumps scale with B* and grow with the arc; the RAAN jump grows with the arc. Across a 10-day arc, the element-set inclination at which an observation's Lyddane branch flips moves through a window 0.018° wide for the GEO truth (11.444–11.461°) and 0.027° for the O4 elements (11.474–11.501°); only truths inside the window are affected. The Lyddane rows above use two truths inside it per case (GEO 11.452° and 11.458° or 11.459°, O4 elements 11.48° and 11.49° over 10 days, 11.475° and 11.477° over 3 days), 6 noise seeds each. Noise-free fits from the data converged at every edge, because b ≈ 0 at the truth makes the step test pass with a wrong Jacobian; with a start a hair from the edge they ended at the iteration cap or the μ ceiling at the perigee and RAAN edges, even on the truth's side.

    A prototype treated the element-level branches as gates for differencing only: a point at ±h or ±2h on the other side of any of them from the current point counts as unavailable, so the column falls back to the one-sided formula, while trial steps may still cross. It cost one extra `init_sgp4` per difference point. Noisy fits at the edge then converged: C3 12/12 in every case; perigee 12/12 and 8/12 (B* 1e-4), 8/12 and 8/12 (B* 1e-3); RAAN 1 day 12/12 and 10/12, 10 days 12/12 and 9/12, 177° 12/12 and 7/12; half-day 12/12 except 11/12 at e = 0.70 over 10 days. The remaining failures stall against the edge, as at a held gate, because the cost itself jumps there. With the prototype, a start a hair across the edge either crosses and reaches the truth (C3 over 1 day at B* 1e-4, half-day e = 0.65 and 0.715) or converges on its own side, at that side's best fit, with an RMS set by the jump: 0.2–0.4 m for half-day e = 0.70, 6 m and 0.18 km at perigee 220 km (B* 1e-4 and 1e-3), 47 m and 0.43 km for RAAN at 3° (1 and 10 days), 1.2 km at 177°. Without it, most of those starts stopped near the edge as `NotConverged`, with RMS up to 33 m, and half-day e = 0.70 over 10 days already converged on the wrong side at 0.23 m. A converged fit on the wrong side reports `Converged` with a misfit the noise can hide. The Lyddane switch wasn't prototyped: a per-row rule needs SGP4 to report the branch each propagation took, since the perturbed inclination isn't visible from the fit.

    Whether a stall at an edge is the best answer on its side was measured for every noisy fit above that didn't converge. The reference is the smallest cost on the stall's side: an equality-constrained Gauss–Newton slides along the edge surface (the branch quantity, e.g. Brouwer e − 1e-4 or h_p − 220 km, held a hair on that side), and LM then continues from its end in case the interior is lower. The reference always uses the gate's one-sided columns; the cost doesn't depend on the gate. ΔJ is the stall's cost minus the reference's, over σ̂₀², so ΔJ < 1 is within noise. With the gate, 20 of 23 stalls sit on the edge (0.0σ from it) and are worse than the best point on their side: ΔJ 1 to 6e6, the stall 0.7 m to 2 km RMS from that point, mostly on the truth's side. The other 3 have ΔJ < 1. So LM stops at the first edge point it reaches; an edge-aware convergence test alone would mark these wrong answers converged, and the fit also has to slide along the edge. Without the gate, 54 of 117 stalls are within noise of the side's best, at interior points 0–3σ from the edge (the straddled Jacobian fails the step test at the right answer), and 63 are worse: on the edge, as with the gate, or in the interior 2–25σ from it, stuck on the wrong Jacobian. The Lyddane flip window is documented as a known limitation.

    Design, now in the Branch edges decision, algorithm steps 3–5 and equation 11. A margin from the edge can't replace forced branches: at 10 m noise the difference steps are many σ wide, and holding the point 2.5 steps from an edge put the fit 0.1–1.2 km from the truth, while a margin smaller than a step leaves a corner column (two edges, one on each side) with no point to difference. Relabeling a stall as converged isn't enough, because most gated stalls sat at the first edge point reached, not the best one. Fitting both sides fixes the choice of side that sliding can't; the near-tie rule (keep the side fit first, no flag) is Mark's, because the data can't tell the sides apart. Decision 27's objection to a proximity window still applies to the 3σ trigger: on real data the scaled covariance is optimistic (Known limitations), so d is overstated and a result in the interior near an edge may not trigger, while a result held against an edge always does. The real-data fixtures of step 9 should check how often that matters (decision 52: none of them lies within 3σ of an edge).

    Measured with a prototype on the 12 element-level cases above and the four stored-flag gates (225 min, the upper whole-day gate, the lower half-day gate, e = 0.5): truth on each side at 1e-9, 1e-4, 1e-2 and 0.25 of the bracket from the edge, a start from the data and a start a hair across the edge, σ = 1 km and 10 m, 4 seeds, 2048 fits. The first run converged in 2047; 888 ended on an edge. The other side won by more than σ̂₀² in 1039 fits: 888 on an edge and 151 interior, at most 2.2σ from the edge, so a 3σ trigger catches every one; 256 of the 832 fits where the other side didn't win would still get a second run under it. 208 were near ties. The chosen fit was within 0.4σ RMS of the truth in every case, and 2045 of 2048 final results converged. First runs needed at most 15 Jacobian builds, second runs 13. The one first run that failed sat at a corner (e = 0.70 and the lower half-day n gate at once) where the active set cycled. Forcing each observation's Lyddane branch as well was measured with the same prototype: at each iteration the branch every observation takes is recorded, and differences hold that pattern, while trial steps use the branches SGP4 chooses. With truths inside the flip window (GEO over 10 and 3 days, the O4 elements over 10 and 3 days, 13 truths, σ = 1 km and 10 m, 6 seeds), noisy fits from the data converged 155 of 156 times, against 69 of 156 without it (GEO 69/84, O4 elements 0/72). But at σ = 1 km, 27 of the 36 O4 fits converged with a cost 180 to 1830 σ̂₀² above the truth's, up to 2.5σ RMS from it, and one at σ = 10 m was 3700 σ̂₀² above: local minima in another branch pattern, reported as converged. Without forcing, the same fits mostly end `NotConverged` within about 10 σ̂₀² of the truth's cost. Forcing Lyddane trades an honest `NotConverged` near the answer for a confident wrong answer, so it isn't part of the design; the flip window stays a known limitation.

    Built in step 6: `Branches`, `element_branches` and `init_sgp4_with_branches` in [sgp4.rs](../src/sgp4.rs), with the branch thresholds as named constants; with the elements' own branches it matches `init_sgp4` bit for bit on every Vallado case. On the same 2048 fits, the built `fit_sides` converged 2047, the chosen fit was within 0.40σ RMS of the truth, and no run needed more than 8 Jacobian builds; the one failure was at the e = 0.70 band and the lower half-day n gate at once (Known limitations).

- **42. Review of step 6.** An outside review of step 6 and the branch edges (decisions 40 and 41) led to these changes. Both-sides choice: with a single full state there are no degrees of freedom, so the tie margin J/max(m + 1 − p, 1) equalled J and no other side could ever win; the margin is now s²_floor there, and within the margin a converged run replaces one that didn't converge. Predicted reduction: decision 41's ‖c‖² − ‖S·Vᵀ·δ − c‖² cancelled badly at large μ when c lies along a weak direction; unconstrained steps are back to equation 7's δ̃ᵀ·(μ·δ̃ + g̃), and constrained steps use uᵀ·(2c − u). Crossing edges: a step that crossed two edges with parallel gradients (e = 0.69 to 0.72 crosses the 0.70 and 0.715 bands) activated both, after which every constrained step failed and the run ended at the μ ceiling, and the move onto a newly active edge wasn't damped; a crossing step is now cut at the first edge and tested by the gain ratio, and a dependent edge isn't activated. Release: the old test (the Gauss–Newton step points across) is right for one edge only; edges are now released by their multipliers, one per iteration, never while the Jacobian is rank deficient, and at once when they stop changing the model. Convergence along edges: the old test included the move onto the targets, which goes uphill away from an optimum across the edge and let the test pass early; it now uses the step along the edges alone. Also: the side exactly on a threshold follows SGP4's strict or inclusive test (C3, the first half-day band and the whole-day window put 0 on the negative side); the edge target has a floor of 16 ulps of the threshold, since 1e-6 in scaled units can fall below one ulp of n on dense multi-day data; an edge gradient falls back to one-sided differences and skips λ and B*, and an edge whose gradient fails is skipped in the scan instead of ending it; a zero term in the edge distance no longer gives 0/0; an infinite cost fails the step test instead of passing it; the one-sided fallback reuses the side already evaluated; the final linearization is kept for the scan; the constrained factors are built once per iteration, not per μ; Gram–Schmidt is the modified form. Two problems surfaced while measuring the changes and were fixed. When the optimum lies a hair inside the run's side, release and the next free step alternated, each crossing the edge at its start, with almost no progress (25 builds at J = 2087 against 0.14 at the truth, chosen fit 123σ off); a step blocked within 1% of its length now holds the edge and slides at once. The move onto the targets was then changed to be one-sided: an edge function beyond its target moves back to it (downhill for a binding edge), one within a quarter of it moves out, and one between is held, since a move out from there goes uphill and stopped one run at the μ ceiling, while holding everywhere let a run held against the circular C3 edge drift outward and take 21 builds. Measured again on decision 41's 2048 fits: all converged, the chosen fit within 0.40σ RMS of the truth, at most 15 Jacobian builds. Not adopted: restricting live edges to those bordering the current band, which the first-crossed rule makes unnecessary; tightening the move onto the targets, which the quarter-target hysteresis replaces.

- **43. Second review of step 6.** A second outside review, of decision 42's changes, led to these. Blocked at once: a step that crossed a new edge within 1% of its length held the edge and went straight back to the damped steps without the step test, so a run restarted from its own result on an edge (an outlier refit, or `fit_sides` starting across from a result already on the right side) needed a second build when a roundoff step happened to pass, and would have climbed to the μ ceiling when none did. The step test along the edges now runs there too, and such a restart converges in its first build. Interior points: the move onto the targets left a point alone once it was a quarter of the target from every edge, with no upper limit, so a step along a curved edge (C3, the half-day bands) or a straight cut across one could leave the point far inside the region with the edge active, where the step test along the edge, which leaves out the move back, could pass. A held point is now kept in a band from a quarter of the target to 1.5 targets: a trial or cut point outside it is moved back to the target, and the step test fails while an active edge is more than 1.5 targets away. Blocking from the interior: the 1% rule measures the crossing against the step's length, so a long, lightly damped step could hold an edge while far from it, and every held step then includes the undamped move onto the target, which damping can't shrink. Rejecting every such step from beyond 1.5 targets was measured first and raised the most builds on decision 41's sweep from 15 to 25, because a point just released sits a little beyond the band and each re-block then waits for μ to climb. Instead the edge is held from the interior only when the move onto the targets predicts a reduction; otherwise the step is rejected and damped. Release: multipliers are compared per unit gradient, sideᵢ·λᵢ·‖∇gᵢ‖, because λᵢ is in cost per unit of gᵢ and the edge functions' units span about 8 orders of magnitude; this matters only where two or three edges meet. Also: the move onto the targets returns no point when 8 Newton moves leave it outside the band, so an unplaced point isn't restored again every iteration until the build cap; the constrained factors are built once per iteration and shared with the release test; a newly blocking edge linearizes only itself; edge values come from the propagator already built at the point; the linearization is kept when an edge row fails. Kept as it is, by Mark's choice: a later run whose cost is lower by more than the margin replaces a converged best even if it didn't converge, since a clearly lower cost usually means the converged run is on the wrong side of an edge. Measured again on decision 41's 2048 fits: all converged, the chosen fit within 0.40σ RMS of the truth, at most 15 Jacobian builds (the C3 cases 14–15, from 11–13, for the moves back onto the circular edge).

- **44. Step 7 built.** `fit_gp` validates, sets the epoch, builds the start, runs `fit_sides` and finishes at the chosen run's solution, with that run's branches held; a run that didn't converge is finished the same way and returned in `NotConverged`. Choices the plan left open: a starting point SGP4 can't evaluate at every observation returns `StartingGuessFailed`; an epoch that can't be rounded to the TLE grid returns `InvalidOptions { field: "epoch" }`; a Jacobian at the solution that can't be built returns `Underdetermined`, since there is then no covariance; output elements SGP4 rejects or can't propagate to an observation time return `Sgp4`. `iterations` counts the Jacobian builds of every LM run, the runs across edges included, but not the build at the solution. The covariance's Jacobian uses the LM steps at the solution. Residuals are computed with `sgp4_prop_datetime` at each observation's own time, so propagating the returned `sgp4` reproduces them exactly. Cholesky, `retrograde_factor` and `classical_to_equinoctial` are now test-only, and the starting-guess fields that step 8 reads are marked as such. Measured: the Orekit single states give back every element within 1e-9 relative (O1's largest error 3.2e-11, in e; O5's 8.6e-10, in i), in 1–3 builds, O5 with default options; O2 meets Orekit's least-squares figure (1.6e-12) and O1 doesn't (1e-12). A burn of 0.5 rev/day before 3 days of ISS data leaves a stale guess `NotConverged` at about 7000 km RMS, while burns up to 0.2 rev/day still converge to the right orbit. A 10-minute pass of positions passes the rank test with and without 100 m noise. 6-hour and 1-day GEO fits report σ_B for B*, noise-free and noisy; a noise-free 3-day GEO fit reports about 2e-6, because ŝ² is then floored at s²_floor. Monte Carlo on 3 days of ISS states (K = 50): mean NEES 7.03, mean σ̂₀² 0.994, no unknown biased beyond 1.6 standard errors; K = 500 passes the same checks. Left for step 8: the two-sources test (neither source rejected) and the starting-guess glitch tests, which compare with a fit that has the glitch removed. Open items 45–47 came up here.
- **45. TLE text round trip.** The fit reproduces every value of O2–O4, but the existing TLE writer formats two things differently from the originals: a zero mantissa field (nddot, B*) as `00000+0` where they have `00000-0`, which changes the checksum, and a catalog number below 10000 as ` 5709` where O4 has `05709`. Both forms parse to the same values. Matching the originals would change the writer's output for every caller of 0.3.0, so the criterion compares contents instead: the fit and the parsed TLE write the same lines. O1 and O5 also match their original lines character for character.
- **46. Single state far from the epoch.** A single ISS state 3 days from a user epoch returns `Underdetermined`. The weakest direction is mostly n and λ (about 0.8·n + 0.45·λ + 0.37·B* in the scaled unknowns), not B* alone: one state fixes λ₀ + n·Δt, so the n–λ correlation grows with Δt, and drag adds B* over days. It is real geometry, not finite-difference noise, so exempting the prior's direction from the rank test wouldn't help, and lowering κ_tol would only move the limit out (about 1/Δt). Kept as a documented limit (Known limitations), and the two-loop case's user epoch was brought within a day of a single state.
- **47. Stop sliding when the optimum is across.** In 3 of 50 noisy 3-day ISS fits (e = 2.2e-4, noise at σ_model), the start lands inside e = 1e-4 and the first run slid along the curved C3 edge for 24–25 builds, one stopping at the cap, before the run across converged in 3 and won. The first run of `fit_sides` now stops on its edges when the free Gauss–Newton step beats the step along them by more than the tie margin (algorithm step 5, Both sides), and resumes only if the result across doesn't beat its slide floor. Measured on 500 seeds: 34 stopped early, after 2–10 builds, at costs up to 3e5 with slide floors of 920–1343; every result across won, with costs 745–975 and margins of 1.1–1.6, so none resumed, and no fit took more than 13 builds in all (28 before). The floor was at most 4 above where the full slide ended and usually below it, by up to 263, since many of those slides stopped short at the cap or the damping limit. The 2048-fit edge sweep is unchanged: all converge, worst RMS 0.40σ, at most 15 builds. The Monte Carlo tests now fail any fit above 15 builds.
- **48. Step 8 built.** The pre-screen and the outlier passes, as designed, in `pre_screen` and `reject_outliers`. Choices the plan left open: the passes score with SGP4 holding the fit's branches, as the fit itself does; an observation SGP4 can't propagate to scores ∞ and counts as above the noise floors; the rejection limits (the cap and the kept-set rule) are one test, shared by the pre-screen and the passes; when the passes can't score the current fit, they stop and keep it. A rejected observation whose time SGP4 can't reach still fails the finish with `Sgp4`, since every input observation gets a residual. `FitResult.iterations` sums the first fit and every refit. Measured: one or two 60 km glitches among 3 days of noisy ISS states are rejected by the passes (the pre-screen leaves them in) and the result is within 0.01σ of a fit without them; the same two are rejected with noise 0.01, 1 and 100 times σ_model; a unit error is set aside by the pre-screen; a state with a 100 m/s velocity glitch is rejected with its position fitting to under 1 mm; a position and a state with 30σ in every component are both rejected; honest 50 km radar noise beside 50 m GPS states keeps every radar observation (the floor); the Monte Carlo fits, the two-sensor fits and the noise-free bookkeeping fits reject nothing. A 10,000 km position glitch among 3 days of noisy states is not set aside by the pre-screen, because the starting candidate's median ρ over 3 days is above 40 there (one state's velocity error grows along-track); the passes reject it. A wrongly flagged point didn't occur in any measured case (a single glitch up to 10,000 km, or blocks of 5–30 consistent glitches), so the test starts the passes from a fit that left a good state out, and it returns. No case reached the pass limit; the limit's choice is tested with one pass allowed. c_gross = 100 and the pass limit 10 are kept. Each new test fails with the rule it covers removed (the floor, the velocity floor, the cap, the kept-set rule, the recheck of rejected points, discarding an unconverged refit, the pre-screen). Decision 49 and the masking limitation came up here.
- **49. Convergence floor per row.** Noise-free ISS fits of 2 days or more stopped at the μ ceiling rather than by the step test: SGP4's roundoff left J at about 5e-18 (2 days, every 10 minutes) to 6e-17 (5 days), smooth in time, so the Gauss–Newton step's squared length was about 0.7·J, above the fixed s²_floor = 1e-18. GEO and Molniya up to 5 days converged. It mattered for step 8: an outlier refit of noise-free data spanning days was discarded as not converged, so an observation that should have returned stayed rejected (a state 8 days before an hour of data). The step test's floor is now (m + 1)·s²_floor, 1e-18 per row (equation 7, and the step test along the edges in equation 11); the covariance floor and the single-state tie margin keep s²_floor itself, since they are per-row variances already. Noisy fits are unchanged, since their relative bound is far above the floor. Measured: noise-free ISS fits over 2, 3 and 5 days converge to under 1 mm; the 8-day pre-screen case returns its observation; the 2048-fit edge sweep is unchanged (all converge, worst 0.40σ, at most 15 builds); K = 500 Monte Carlo passes. One test changed: a noise-free 1-day GEO fit now stops after 1 build instead of 3 and reports σ_B\* = 1.9e-5 instead of exactly 1e-2, because its B\* column is roundoff (Known limitations); the test checks σ_B\* for the 6-hour and noisy GEO fits only.
- **50. Review of step 8.** An outside review of step 8 and decision 49 led to these changes. The pre-screen used c_gross = 100 whatever the cutoff, so with `outlier_cutoff` above 100 it was stricter than the passes; an observation it set aside stayed rejected if the first fit or the first refit didn't converge. It now uses max(c_gross, c). After the last allowed refit, the passes went straight to the oscillation rule without checking whether that refit had settled, which could discard a settled fit for an earlier pass; the last refit is now scored first and kept if its set is stable or can't change under the limits. Also: the median is sorted once per pass, the pre-screen borrows the candidate's scores, no scoring is done with no passes allowed, the count of distinct position times stops at 3, and `fit_gp`'s error list says that `Sgp4` covers an observation time SGP4 can't reach, rejected ones included, and that the start must evaluate only at the observations the first fit keeps. An observation SGP4 can't reach is set aside by the pre-screen (its ρ is ∞) but still fails the finish with `Sgp4`, as decision 48 chose; it is now tested. New tests: the passes keep a non-empty rejected set when a pass breaks the cap, the rejection limits directly, rejection off through `fit_gp`, a cutoff above c_gross, and the unreachable observation. Left untested, as before: the oscillation choice, which no measured case reaches, and an outlier refit that changes side, which uses the edge code the branch-edge tests cover.
- **51. Step 9 built.** Real-data fixtures and tests, with the measurements the real-data criteria ask for. Sources and choices: Sentinel-1A instead of Swarm, and inclined geosynchronous QZSS J02 and J03 instead of a geostationary one (Real-data tests); one week, 20–26 November 2022 (GPS week 2237), for every source; conversion to TEME with astropy (IERS Earth orientation data, GPS time as TAI − 19 s, the Earth-fixed frame taken as ITRS), kept outside the repository; GNSS velocities from a degree-9 spline through the 5-minute positions, which matches Swarm's tabulated velocities to 9 mm/s at a 5-minute spacing. The committed extracts are 3 days every 10 minutes, about 45 KB each. Tests (in CI): full states over 1 and 3 days converge in at most 10 builds (measured 3–5), reject nothing and stay under their RMS bounds, with σ̂₀² below 1; neighbouring 1-day arcs keep σ̂₀² within a factor of 2; position-only fits converge from triples, reject nothing and stay within the full-state fit's RMS of it; 100 m stated noise on 3 days of positions moves the elements less than 1.5σ and σ̂₀² by less than half. Measured on the full week (Swarm A as well, not committed), with default options and fits ending on day 5:
    - **Fit quality.** RMS over 1–3 days: Sentinel-1A 0.57–0.61 km, Swarm 0.63–0.68 km, GPS 0.12–0.29 km, QZSS 0.84–1.27 km; σ̂₀² 0.004–0.6, so SGP4's error on these orbits is below σ_model; nothing rejected on any arc up to 7 days. LEO B* settles at 4–6e-5 (Sentinel-1A) and 1e-4 (Swarm) from 2 days; GNSS B* is near 0. σ̂₀² over six neighbouring 1-day arcs: Sentinel-1A 0.101–0.109, Swarm 0.112–0.130, GPS 4.4e-3 rising to 1.5e-2, QZSS 0.30–0.77.
    - **Covariance realism.** Fitting every other point and predicting the rest, the actual position error inside the arc is 3–8 times the formal σ over 6–12 hours, 11 times over 1 day, 15 over 2, about 19 over 3 and 24–28 over 5, for every orbit class; for the next day's prediction, 3–54 times, highest for GPS fitted over 5 days. The covariance warning in the docs gives these numbers.
    - **Density.** One day of Sentinel-1A at 10 s, 60 s, 300 s and 20 minutes: the formal σ of n, λ and B* shrinks as 1/√N (21 m to 210 m of predicted position), while the actual next-half-day error stays at 1.37 km, so at 10 s the formal covariance is about 70 times optimistic.
    - **Fit window.** The error of the next day's prediction against the arc length stops improving at about 2–3 days for LEO (Sentinel-1A 0.6–0.9 km, Swarm 0.8 km), 0.5–1 day for GPS (0.2–0.25 km, growing to 1.1 km at 5 days as the lunisolar mismatch builds) and about 2 days for QZSS (1.5 km); 12-hour HEO and true GEO are unmeasured. This was open item 13; the `fit` module docs give it (decision 55).
    - **Position only.** Over 1–3 days, the position-only fit's next-day prediction error is within 30% of the full-state fit's (Sentinel-1A 2.85, 0.85, 0.62 km for both; GPS 0.30, 0.38, 0.57 km against 0.25, 0.36, 0.56; QZSS 1.47–1.98 km against 1.48–1.92), and its σ̂₀² within 20% (Sentinel-1A 0.112–0.125 against 0.106–0.118; GPS 0.012–0.022 against 0.014–0.021; QZSS 0.65–0.69 against 0.75–0.78).
  κ_tol is now final: real fits have σ_min/σ_max of 0.05–0.24 over 1–3 days and 0.03 for a 10-minute pass of positions every 10 s. Every value set by testing now has its value in the table.
- **52. Review of step 9.** An outside review of step 9 found no code bug and these gaps. The plan still carried the pre-measurement covariance figure (35× for 1 Hz GPS) and the advice to thin to one state per minute; both now give the measured numbers (Known limitations). The position-only held-out error and σ̂₀² weren't recorded; they are now in decision 51. Stale wording about Swarm, 1 Hz density data and the HEO search was fixed. Decision 41 asked whether real fits lie near an edge where an optimistic covariance could keep the 3σ trigger from firing: measured on 1–3 day fits of all five orbits, none is within 3σ of any live edge. Tests: the full-state test now checks each fixture's SGP4 path (Sentinel-1A near-Earth and retrograde with B* above 0, GPS deep space without resonance, QZSS the whole-day resonance); a new test fits the first 2 days of each fixture and bounds the third day's prediction error at about twice the measured value (Sentinel-1A 0.64 km, GPS 0.52 km, QZSS 1.46–1.51 km); every real fit asserts nothing rejected; position-only fits also assert no velocity RMS and at most 10 builds; the fixture reader checks each line's field count.
- **53. Eccentricity floor certificate (closes open item 19).** Near-circular fits with e below about 1e-6 stalled at the iteration cap or the μ ceiling with an excellent fit and returned `NotConverged`. A failed convergence on a good fit is unsafe for the many missions that want a near-circular orbit, so the fit now certifies them (Algorithm, step 5, Eccentricity floor). What was learned on the way:
    - **Item 19's premise was wrong.** It said every truth below 1e-6 is the same orbit. SGP4 floors e at each propagation time, after the secular and lunisolar terms have moved it, so stored values of 0, 1e-7 and 5e-7 give measurably different orbits: noise-free, the truth's own point fits to 0.02 µm RMS on LEO, while the stall sits at 2 mm. Its RMS figures were also 1000 times too small (km read as m): the stalls were at about 4 mm (LEO, 1 day) and 0.14–0.26 m (GEO positions, 3 days), not µm.
    - **Rejected: holding e at the floor.** It forces the wrong orbit (above). Skipping the eccentricity pair in the step test didn't help either: the stalled runs were still moving in all seven unknowns.
    - **Built.** The certificate runs only on a chosen run that didn't converge with |(a_f, a_g)| ≤ 3e-6, after the fit on both sides (so also in each outlier refit), with that run's branches held. It holds the eccentricity pair and refits the other five; searches inside the disk; and probes outside it at e = 4e-6 and 1e-5. It is certified when no probe beats the result by more than the step test's threshold. A failed certificate leaves the run `NotConverged`.
    - **Disk radius 3e-6, not 1.5e-6.** On LEO and GEO truths from e = 0 to 1e-5, with noise from 0 to 1 km, every stalled run was within 2.0e-6; a 1 m noise LEO fit that stalled at 2.0e-6 stayed `NotConverged` with 1.5e-6. The probe rings moved out to 4e-6 and 1e-5 to stay outside the disk.
    - **The search inside the disk.** With outward probes alone, the certificate accepted the stall on the floor ring (e ≈ 9.9e-7) though the truth at 1e-7 fits with about 1e5 times smaller RMS: noise-free, that left LEO 3.6 cm and GEO positions up to 0.40 m from the truth. A compass search on fixed axes found nothing, because the cost is a narrow valley along the eccentricity vector (turning it moves the floored perigee, which costs far more than shrinking it). With the directions aligned to the vector, noise-free fits end within 0.07 mm (LEO) and 7 mm (GEO positions) of the truth.
    - **Measured** (truths at e = 0, 1e-7, 5e-7, 2e-6 and 1e-5, plus 3e-6, 5e-6 and 8e-6 for the quality check; states and positions; 5 noise draws per level). End to end, all 420 fits at noise 0, 1 m, 10 m, 100 m and 1 km converge. Against the five other unknowns refit at the truth's eccentricity vector, with noise of 10 m or more no certified fit is worse by more than the tie margin (worst 0.00 margins); with 1 m, 1 of 80 GEO fits (8 margins). The cleaner cases are in Known limitations.
    - **Cost.** A stalled near-circular fit takes up to about 380 Jacobian builds in all instead of 125. Every other fit is untouched.
    - **Reruns.** The edge measurement of decision 41: 2048 of 2048 converged, worst 0.40σ RMS, at most 15 builds, unchanged. The Monte Carlo tests, the large one included, and the real-data tests pass.
- **54. Review of the full crate.** An outside review of the whole crate before 0.4.0 led to these fit changes. The held refit of the floor certificate declared convergence without a rank check; it now skips the step test while the five free unknowns are rank deficient, as `lm_loop` does for all seven. The search inside the disk had no move cap; it now gives up after 32 moves and fails the certificate, since its result is still descending (the floor certificate tests move at most 5 times). A certificate whose 16 probes all failed to start, possible at the 220 km perigee edge, certified without comparing anything outside the disk; it now fails. The rev number carried from an initial GP set saturates instead of overflowing. The 420-fit measurement of decision 53 wasn't rerun; every unit test passes unchanged, the floor certificate and real-data tests included. The public types now derive `Debug` and `PartialEq`, so `FitOptions`, `FitResult` and `FitError` derive them too and `FitError`'s hand-written `Debug` (decision 31) is gone. The wasm crate gained `fitGp` and `Satellite.refit`, with default options and isotropic sigmas. The same review fixed parser, writer and time bugs outside the fit, which the commit records.
- **55. Step 10 built.** The user guidance the plan asks for is in the `fit` module docs: the fit-window guidance of open item 13 (now closed), with its caveat that 12-hour HEO and true GEO are unmeasured; the covariance figures and the advice to trust `rms_position` and held-out prediction; single states far from the epoch; sparse positions needing `initial_guess`; maneuvers; leap seconds; and the eccentricity floor with its cost. `bstar_prior_center` gives the ballistic-coefficient estimate, and `velocity_ric`, the epoch rounding and leap seconds were already documented. The Nielsen citation was checked against the DTU record (IMM-REP-1999-05, Informatics and Mathematical Modelling, 1999). The design is now `docs/mathspec.md` Section 9, written as the math the code implements, without this plan's measurements and rejected alternatives, which stay here. The README, crate docs and Cargo description mention fitting, and `examples/fit_gp.rs` fits two days of ISS states and writes the TLE.
- **56. Position residuals made optional.** The input types allowed new measurement kinds, but `FitResult::rms_position`, `FitResidual::position` and `FitResidual::position_ric` assumed every observation has a position, so adding angles or range would have broken the API. They are now `Option`, as the velocity fields were, and always `Some` for states and positions. New kinds add their own optional residual fields. The user docs now describe the fit as one to observations, with TEME states and positions as the supported kinds.

## References
- D. A. Vallado and P. Crawford, *SGP4 Orbit Determination*, AIAA 2008-6770.
- K. Levenberg, "A Method for the Solution of Certain Non-Linear Problems in Least Squares," 1944.
- D. W. Marquardt, "An Algorithm for Least-Squares Estimation of Nonlinear Parameters," 1963.
- H. B. Nielsen, "Damping Parameter in Marquardt's Method," IMM-REP-1999-05, Informatics and Mathematical Modelling, Technical University of Denmark, 1999 ([DTU record](https://www2.imm.dtu.dk/pubdb/pubs/648-full.html)).
- Orekit test suite: `src/test/java/org/orekit/propagation/analytical/tle/generation/` ([GitHub mirror](https://github.com/CS-SI/Orekit)).

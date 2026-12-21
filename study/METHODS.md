# How to audit the transit timing

**Zeel Patel** · TOI-7041 b · 20 December 2026 UTC

## The comparison

I screened NASA Exoplanet Archive entries for poorly constrained periods and recent TESS coverage, using [MIT’s two-minute target lists](https://tess.mit.edu/public/target_lists/target_lists.html). TOI-7041 b had a long baseline, a substantial expected timing uncertainty and an unusually long transit. [Saunders et al.](https://doi.org/10.3847/1538-3881/ad9a87) used sectors 68 and 69 for the discovery fit. The [open manuscript](https://arxiv.org/abs/2410.11037) gives the fitted parameters in Table 2.

This is a selected case study. I used training flux to develop the initial guess and inspected timestamps and coverage of the later observations before scoring them. I fixed the split, training prediction, test windows and search range before inspecting the 2026 transit fits. The test is retrospective, with no public preregistration. I added the stronger sector 96 baseline and sensitivity checks after the primary test.

| Published input | Epoch in BJD | Period in days |
|---|---:|---:|
| Saunders et al. 2025 | 2460160.393 | 9.691 |
| [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=201175570), TESS project row | 2460160.362835 | 9.69946657672456 |
| [SPOC TCE 1, sectors 1–96](https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/tess2018206190142-s0001-s0096-0000000201175570-01071_dvt.fits) | 2460160.389491503641 | 9.697249828279073 |
| Training fit | 2460160.36517730 | 9.697961156 |

The 2026-04-27 SPOC file records an input span of BTJD 3154.61–3933.44. It uses TESS observations ending in September 2025. Its header supplies TEPOCH and TPERIOD. This study adds earlier full-frame photometry, so the comparison measures a data-and-model update. It cannot isolate the benefit of the algorithm. The mission data use TDB at the Solar System barycenter. The two catalog epochs labeled BJD are treated as compatible with BJD TDB. A time-scale mismatch of order a minute would matter for finer work.

The [NASA overview](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-7041) and the live ExoFOP page initially pointed to the two older solutions. [Exoplanet Science Lab’s published times](https://exoplanet.science/planet/toi-7041-b/published_times.csv) listed four 2023 transits. The [ExoClock export](https://www.exoclock.space/database/planets_json) had 776 entries and no match for TOI-7041 or TIC 201175570. I did not find a revised paper or erratum superseding these results. [TEPCat](https://www.astro.keele.ac.uk/jkt/tepcat/) was unreachable in this run. An unindexed or unpublished ephemeris may be more precise. No priority claim is implied.

## Light curves and split

[prepare.py](prepare.py) checks raw file hashes, target ID, sector, time origin and time scale. The archive links, filenames and SHA-256 digests are in [sources.json](sources.json) and [fast.json](fast.json).

| Sectors | Input | Role |
|---|---|---|
| 1, 2 | MIT Quick-Look Pipeline aperture flux, 30 minutes | Training |
| 28, 29 | MIT Quick-Look Pipeline aperture flux, 10 minutes | Training |
| 68, 69, 95, 96 | SPOC corrected aperture flux, 2 minutes | Training |
| 103, 104, 106 | SPOC corrected aperture flux, 2 minutes | Primary test |
| 103, 104, 106 | SPOC corrected aperture flux, 20 seconds | Sensitivity test on the same sky observations |

Each sector uses rows with zero quality flags, valid times and finite positive primary and comparison fluxes. Normalize each flux relative to its sector median in parts per million. Exclude primary deviations above 12,000 ppm for QLP or 10,000 ppm for SPOC, then average in fixed 15-minute bins. Thirty-minute samples retain their original cadence. The final column records nominal minutes represented by each bin. These are exposure weights, without a photon-noise or correlated-noise model. [photometry.csv](photometry.csv) has 19,705 bins. [fast.csv](fast.csv) has 5,893.

## How the clock was fitted

In [timing.py](timing.py), cycle zero is the transit near BJD 2460160. The time coordinate in the input files is BTJD, or BJD TDB minus 2,457,000. An initial inspection of the 2023 and 2025 dips and their counterparts in 2018 and 2020 suggested a period around 9.6978 days. Cycle counts are assumed unambiguous. This search is local to the identified planet.

**Training.** Around 3160.38 + 9.6978 × cycle, take ±1.25 days. Require at least 70% total coverage and 75% coverage of the central ±0.39 days. Fifteen events qualify. The model gives each window its own quadratic baseline. A shared symmetric template has an edge ramp lasting 2.8% of the duration at each end and limb coefficient 0.5. The fitted depth is common to all windows. At each trial epoch, period and duration, project both the data and template off the weighted polynomial basis and solve for a nonnegative depth. Minimize the resulting weighted squared residuals with three bounded Powell starts. Search ±3 hours in epoch, ±4 hours of accumulated shift over 150 cycles in period, and durations of 13–18 hours. Freeze the solution shown in the table.

**Seven individual measurements.** Use ±2.1 days around each discovery prediction with at least 60% coverage. Cycles 103, 104, 106, 107, 111, 112 and 113 qualify. For every trial offset from −30 to +30 hours in 2-minute steps, fit a nonnegative depth and local baseline using the duration fixed from training. Choose the lowest residual. These fits use the discovery reference for the search center and do not constrain the answer to lie near the new prediction. Report predicted minus measured time. Near a gap, a single dip can be poorly localized.

**Combined measurement.** Align the seven test windows at the training period, with a common depth and free timing offset at cycle 107. The search spans ±30 hours around that cycle’s discovery prediction. The strongest fit gives a delay of 1,014 minutes. Separate sectors give 1,056, 1,016 and 1,008 minutes. Resampling whole events 4,096 times at fixed period and duration gives a central 95% range of 998–1,056 minutes. The aligned result depends on the fitted slope. The separate single-event scores avoid that dependence. The chart in [result.json](result.json) uses a half-hour exposure-weighted average after removing the fitted local polynomial from each window. The reported template is a timing approximation without finite-exposure integration or physical orbital modeling.

## Stress tests and uncertainty

- [sensitivity.csv](sensitivity.csv) repeats the test with different baselines, window widths, limb coefficients and photometry. The combined delay spans 972–1,016 minutes. The 20-second light curves give 1,004 minutes overall, but sector 103 alone chooses a different dip. Median individual error on that reduction is 169 minutes for the training clock and 163 minutes for SPOC. The fast and standard data share observations and are correlated.
- [omissions.csv](omissions.csv) removes each training sector once. Without sector 96 the predicted cycle 107 moves 67 minutes. The other omissions shift it by less than 10 minutes.
- [verify.py](verify.py) resamples seven paired single-event errors 20,000 times. The central 95% range of the median absolute error advantage over SPOC is −8.6 to +71.5 minutes. Three sectors cannot establish broad superiority. Sector-level systematics may make even this interval too narrow.
- The checks also inject a synthetic −454-minute offset into a quadratic baseline on the real test timestamps. This verifies sign, scale and recovery through the observed gaps under an exact template.

## Forecast conventions

[report.py](report.py) refits all 22 windows only after scoring. [forecast.csv](forecast.csv) uses the resulting linear ephemeris. Each leave-one-sector refit yields a predicted midpoint. The reported jackknife standard error equals the population standard deviation of those predictions times the square root of ten. It includes epoch-period covariance through the repeated fits. The largest individual omission shift is also listed. This measures model sensitivity and cannot guarantee any single future event.

For geocentric UTC, iteratively remove Earth's projected barycentric light time using Astropy’s built-in planetary positions and ICRS direction 357.8021716°, −50.8698618°. Convert TDB to UTC and round to the nearest minute. The calculation assumes currently known leap seconds, no change in proper motion significant at this precision and no transit timing variations. Midpoints are global forecasts. They do not specify local visibility.

[visibility.py](visibility.py) uses [Las Cumbres Observatory coordinates](https://lco.global/observatory/sites/) for Siding Spring, Sutherland and Cerro Tololo. It checks each contact in January–November 2027 on a five-minute grid across ±150 minutes, using Astropy's built-in Sun and Moon positions and a vacuum altitude frame. Contacts are approximated by the midpoint plus or minus 474 minutes. Every sample must have target altitude at least 30°, solar altitude at most −18° and Moon separation at least 40°. The two qualifying pairs in [visibility.csv](visibility.csv) cover only the edges. The algorithm does not evaluate detector noise, telescope allocation, local obstructions or weather.

## Observations and credit

Zeel Patel · Analysis, timing estimates and reproducible materials. Planet discovery by [Saunders and collaborators](https://doi.org/10.3847/1538-3881/ad9a87). NASA’s [TESS mission](https://archive.stsci.edu/missions-and-data/tess) and its Science Processing Operations Center provided the target light curves and validation product through the Mikulski Archive for Space Telescopes at STScI. NASA’s Science Mission Directorate funds TESS.

Early full-frame light curves come from MIT’s [Quick-Look Pipeline](https://doi.org/10.17909/t9-r086-e880) at the TESS Science Office via MAST. See [Huang et al. 2020a](https://ui.adsabs.harvard.edu/abs/2020RNAAS...4..204H/abstract), [Huang et al. 2020b](https://ui.adsabs.harvard.edu/abs/2020RNAAS...4..206H/abstract) and [Kunimoto et al. 2021](https://ui.adsabs.harvard.edu/abs/2021RNAAS...5..234K/abstract). The [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/) and [ExoFOP](https://exofop.ipac.caltech.edu/) are operated by Caltech under contract with NASA’s Exoplanet Exploration Program.

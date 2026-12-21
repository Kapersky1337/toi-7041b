# The transit that moved a night

**Zeel Patel** · 20 December 2026 UTC · Independent timing study · TOI-7041 b, TIC 201175570

A hot Saturn circles a pulsating red giant every 9.7 days. Each transit lasts almost 16 hours. By June 2026 the original timetable was off by more than that.

I fitted a new timetable using eight TESS observing sectors from 2018 through 2025. Then I tested it against seven transit windows from April through August 2026. On the standard two-minute light curves, **median absolute error was 33 minutes**, against 72 minutes for a recent NASA pipeline fit, 4 hours 21 minutes for the TESS project’s ExoFOP entry, and 17 hours 22 minutes for the discovery paper.

## Independent timing check

[Four observations with ESA’s Gaia](gaia/README.md) overlap the August 2018 event. The complete sample does not select a clock. The original fit and forecasts remain unchanged. The scripts and derived results are included. Raw Gaia data stay with ESA.

## What the telescope saw

I aligned all seven 2026 windows using the pre-2026 period and searched freely for a common transit center. At cycle 107 the best fit fell **16 hours 54 minutes after** the discovery paper’s extrapolation. A telescope booked for exactly the estimated duration and centered on that old prediction would have stopped about an hour before the fitted transit began. Real observing plans include uncertainty margins.

| Clock | Median absolute error | Mean absolute error | Error against combined light curve at cycle 107 |
|---|---:|---:|---:|
| [Saunders et al., Table 2](https://arxiv.org/pdf/2410.11037#page=7) | 1,042 min | 1,020 min | 1,014 min early |
| [TESS project on ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=201175570) | 261 min | 253 min | 247 min late |
| [SPOC validation product through sector 96](https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/tess2018206190142-s0001-s0096-0000000201175570-01071_dvt.fits) | 72 min | 74 min | 56 min early |
| This study, fit through sector 96 | **33 min** | **51 min** | **19 min late** |

The seven single-event measurements are in [events.csv](events.csv). The combined center is BJD TDB 2461198.03417. It uses all seven windows, so it differs from the measurement of cycle 107 alone. The dip is about 636 parts per million deep. The [machine-readable result](result.json) includes the combined light curve in 30-minute bins, with the local baselines removed.

**Evidence strength.** The discovery period’s quoted uncertainty alone grows to 15.4 hours by cycle 107. This is an update to an uncertain prediction for a known planet. There is no evidence here that the orbit physically changed. The fit beats the two catalog clocks on 7 of 7 primary windows and the newer pipeline fit on 5 of 7. The advantage over the newer fit is tentative. With seven events, a paired bootstrap interval for that median-error difference runs from −9 to +72 minutes. The 20-second data support the combined phase but fail to reproduce the individual-event advantage. [Methods and stress tests](METHODS.md) document those failures.

## When to look

After testing, I refitted all 22 selected windows across 11 sectors. The working linear ephemeris is

```
Midpoint in BJD_TDB = 2460160.36265 + 9.69793377 × cycle
```

The extra digits preserve the calculation. Omitting one observing sector at a time gives a jackknife standard error of 7.1 seconds on the period and 6.5 minutes on the reference epoch. These estimates describe sensitivity to the available data. They omit some instrumental and stellar noise.

| Cycle | Midpoint in BJD TDB | Approximate geocentric UTC | Sector jackknife |
|---:|---:|---|---:|
| 128 | 2461401.698174 | 27 Dec 2026 · 04:47 | 14 min |
| 129 | 2461411.396108 | 5 Jan 2027 · 21:33 | 14 min |
| 130 | 2461421.094041 | 15 Jan 2027 · 14:19 | 14 min |
| 131 | 2461430.791975 | 25 Jan 2027 · 07:04 | 14 min |
| 132 | 2461440.489909 | 3 Feb 2027 · 23:50 | 14 min |

[All 39 forecasts through December 2027](forecast.csv) assume a constant period. Allow roughly 7 hours 54 minutes on each side of the midpoint for the transit alone. The largest single-event error in the primary test was 142 minutes. An extra 2½ hours at each end is a useful starting margin, with more for out-of-transit calibration. It offers no guaranteed coverage. Check local darkness, altitude, weather, observatory constraints and the latest timing before booking. Different sites may need to cover different contacts.

## Could a ground observer test this in December or January?

As of 20 December UTC, both [Swarthmore Transit Finder’s planet list](https://astro.swarthmore.edu/transits/transit_targets.csv) and its [TOI list](https://astro.swarthmore.edu/transits/toi_targets.csv) used the ExoFOP clock. For 27 December the corresponding midpoints are **09:30 UTC** from ExoFOP, **03:20 UTC** from SPOC through sector 96 and **04:47 UTC** from this refit. Which comes closest remains open. The [NASA records](https://exoplanetarchive.ipac.caltech.edu/overview/TOI-7041) and [Exoplanet Watch target list](https://astro.swarthmore.edu/transits/exoplanet_watch_targets.csv) yielded no further timing solution. I could not verify the [Czech transit catalogue](https://var.astro.cz/en/Exoplanets?name=7041).

A skilled observer could try for **one edge** near Adelaide (34.97° S, 138.50° E) on 27 December. In a one-minute geometric check from 11:55 to 13:45 UTC the target stays above 30° and the Sun below −18°. Predicted egress is 12:41 UTC. Near Perth (32.00° S, 116.136° E) the same cuts allow 13:10–14:25 UTC on 5 January around ingress at 13:39 UTC. Neither window covers the full uncertainty margin. These estimates use the [visibility calculation](visibility.py) with those coordinates and the earlier dates.

The depth is only 0.69 millimagnitude, roughly 22 times shallower than the [AAVSO’s suggested beginner target](https://aavso.org/your-first-observing-target/). For even a nominal three-sigma detection of the full dip with two independent, equally noisy averages, each average would need noise below 150 parts per million. A partial edge, stellar oscillations and changing air mass make the actual measurement harder. The longer September windows below give more room to establish a baseline.

## Two telescopes, one transit

The fitted transit is longer than a single night at the sites below. Observers could time the edges from two longitudes. Of the two pairs in [the visibility search](visibility.csv), cycle 154 has the greater separation from the Moon.

| Edge | Site | Five-hour block in UTC | Minimum target altitude | Minimum distance from Moon |
|---|---|---|---:|---:|
| Ingress | Sutherland, South Africa | 4 Sep 2027 21:45 to 5 Sep 02:45 | 50.6° | 102.2° |
| Egress | Siding Spring, Australia | 5 Sep 2027 13:33 to 18:33 | 46.2° | 96.3° |

Each block is centered on the estimated first or last contact. A measured midpoint could be recovered from the two contacts, allowing for different filters, baselines and timing uncertainties. The Sun stays at least 22° below the horizon at every sampled time in these two blocks. The test requires high-precision photometry of a shallow dip against a variable star. The geometry alone cannot establish whether either instrument would reach that precision. No observing time has been requested.

## Reproduce the study

Tested on Python 3.14.7. The two condensed light curves are included. After installing dependencies the main run works offline.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python verify.py
.venv/bin/python visibility.py
.venv/bin/python compare.py
```

To rebuild from source FITS files and check the newer SPOC comparison against the mission archive, run the following from this directory. Downloads total about 72 MB. Files already in the supplied cache directory are reused after hash verification.

```sh
.venv/bin/python prepare.py fits-cache
.venv/bin/python verify.py --online
```

The checks recover an injected clock through the real gaps, confirm the chronological split, refit the timing model, recompute the scores and future dates, and run sensitivity tests. [Source manifest](sources.json) · [20-second controls](fast.json) · [Method and data credits](METHODS.md)

This is a retrospective analysis. Independent photometry of a future transit would be the decisive next test.

## Review files

[Four forecasts in approximate geocentric UTC](comparison.csv) extend the three reference solutions and the all-sector refit to the same 39 cycles. The additional [comparison script](compare.py) uses the light-time conversion in report.py. This is a snapshot of the inputs listed in [the methods](METHODS.md). Check for newer archive solutions before planning observations.

[Dataset credits and reuse conditions](DATA.md)

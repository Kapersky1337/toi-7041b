# Four Gaia visits during a TESS transit

**Zeel Patel · TOI-7041 b · Records retrieved 21 December 2026 UTC**

I found four observations by ESA’s Gaia spacecraft that coincided with TESS measurements around one predicted transit on 6–7 August 2018. Both measured a higher flux on the last visit than on the first three. **The full Gaia record is too noisy to pick a winning timetable.** I kept the 22-window TESS forecast unchanged.

[Gaia DR4](https://arxiv.org/abs/2612.06191) made this comparison possible in December 2026. The observations themselves date to 2014–2019. Gaia’s measurements are independent of the TESS fit. The two instruments shared a view of the same variable star, and the TESS observations of this event helped set the forecast.

## What each clock predicted

Only four Gaia visits coincide with one of the TESS bins in the study, all during cycle −188. I matched the observations by time alone. Every Gaia visit falls within 14 minutes of a TESS bin center. I applied the refit’s 15.794-hour duration to each clock. “In” and “Out” describe predictions only.

| Relative to the refitted midpoint | −0.05 h | +4.18 h | +5.96 h | +10.18 h |
|---|---:|---:|---:|---:|
| TESS refit with 22 windows | In | In | In | Out |
| [Discovery paper](https://doi.org/10.3847/1538-3881/ad9a87) | Out | Out | Out | Out |
| [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=201175570) | In | Out | Out | Out |
| [SPOC through sector 96](https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/tess2018206190142-s0001-s0096-0000000201175570-01071_dvt.fits) | In | In | In | In |
| Gaia G, relative flux in ppm | −1,066 | −2,025 | −1,894 | +650 |
| TESS, relative flux in ppm | −446 | −459 | −374 | −178 |

The refit places the end of the transit at +7.90 hours, between visits three and four. Relative to the mean of the first three visits, the fourth point is higher by 2,311 parts per million in Gaia and 248 in TESS. A typical dip in the study is about 600 ppm. The difference in size and the single point after predicted egress make this a weak check. The two instruments have different filters, integration times and normalization. Four observations cannot locate the actual instant of egress.

## Did Gaia favor the new prediction overall?

I used every qualifying Gaia G observation, including the ones with no TESS overlap. I froze each of the four clocks before inspecting Gaia’s flux. The statistic is the mean flux outside the predicted transits minus the mean inside, divided by the overall median. Each visit has equal weight.

| Clock | Visits inside | Sampled transits | Mean drop | Median drop | Other phases doing as well |
|---|---:|---:|---:|---:|---:|
| Refit | 11 | 4 | 739 ppm | 6 ppm | 18.1% |
| Discovery | 11 | 8 | 781 ppm | 336 ppm | 15.1% |
| ExoFOP | 7 | 3 | 698 ppm | 6 ppm | 16.3% |
| SPOC | 12 | 4 | 572 ppm | −90 ppm | 26.9% |

The last column asks how often an arbitrary shift of the entire timetable produces at least as large a mean drop. I kept the period and all observation times fixed. Membership changes only when a window edge crosses an observation, so the code sums the exact lengths of the qualifying phase intervals. This describes the ambiguity introduced by sparse sampling. It gives no calibrated probability that a clock is correct.

The nominal 739 ppm is sensitive to which observations count. Omitting one sampled orbital cycle at a time gives 189–1,519 ppm. Using all 187 visits gives 583 ppm. Combining accepted visits less than one minute apart gives 1,102 ppm. Restricting the test to observations before TESS began observing this target leaves eight in-transit visits across three cycles, with a 283 ppm mean drop and a 38% phase fraction. No Gaia measurements were used to change the estimated period, duration or epoch.

## Data and controls

The [ESA source match](https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=select+%2A+from+gaiadr4.dr3_neighbourhood+where+dr3_source_id%3D6522218077351129216) identifies DR4 source **6522218077352242816** for [TIC 201175570](https://exofop.ipac.caltech.edu/tess/target.php?id=201175570). The [coordinate query](https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=select+source_id%2Cra%2Cdec%2Cphot_g_mean_mag+from+gaiadr4.gaia_source+where+1%3Dcontains%28point%28%27ICRS%27%2Cra%2Cdec%29%2Ccircle%28%27ICRS%27%2C357.8021716%2C-50.8698618%2C0.003%29%29) gives G = 10.93 and two other sources fainter than G = 21 within 10.8 arcseconds.

The [ESA DataLink CSV](https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_PHOTOMETRY&ID=6522218077352242816&RELEASE=Gaia+DR4&LINKING_PARAMETER=SOURCE_ID&FORMAT=CSV&DATA_STRUCTURE=DATAMODEL_STANDARD) contains 187 field crossings, each averaging eight or nine detector samples. I used the [DR4 data model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html) and converted G observation times from BJD TCB minus 2,455,197.5 to BJD TDB with Astropy. The primary filter discards a visit if any AF1–AF9 sample has bit 6, 7 or 8 set in its photometric processing flags. This leaves 135 visits. This is a conservative analysis choice. In particular, Gaia’s rejection for computing a source average can depend on flux. The all-visit calculation checks this choice. ESA flags a [rescaling issue with the reported errors](https://www.cosmos.esa.int/web/gaia/dr4-known-issues#ErrorsEpochPhotometry), so those errors do not set the weights. I examined the overlap, medians and sensitivity checks after the initial mean comparison. This is a retrospective analysis.

[All results](gaia_result.json) · [Archive coverage and limitations](COVERAGE.md) · [Analysis](gaia_check.py) · [Verification](check.py)

## Reproduce

Run in this directory with Python, NumPy and Astropy. The study was tested with Python 3.14, NumPy 2.5.5 and Astropy 8.0.3. Replace the path with the folder containing the original study’s `result.json` and `photometry.csv`.

```sh
python gaia_check.py /path/to/study > rerun.json
cmp gaia_result.json rerun.json
python check.py /path/to/study
```

Each script fetches the small ESA CSV by default. To run offline, save the linked CSV as `gaia.csv` and append `--csv gaia.csv` to either Python command before any output redirection. The verification reruns the analysis, checks the archive file digest, compares the exact phase fractions with 131,072 evenly spaced trial phases and tests a synthetic 650 ppm dip through the actual gaps. Leave Python assertions enabled. The source file can take a minute to arrive.

## Credits

Analysis by Zeel Patel. Discovery by [Saunders et al. (2025)](https://doi.org/10.3847/1538-3881/ad9a87). TESS fluxes are from NASA’s TESS mission and MIT’s [Quick-Look Pipeline](https://doi.org/10.17909/t9-r086-e880) via MAST. NASA’s Science Mission Directorate funds TESS.

**ESA/Gaia/DPAC** provided the Gaia observations used here. The [European Space Agency’s Gaia mission](https://www.cosmos.esa.int/gaia) supplied the data, processed by its [Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium). National institutions fund this consortium, especially those participating in the Gaia Multilateral Agreement. See Gaia Collaboration, [The Gaia mission (2016)](https://doi.org/10.1051/0004-6361/201629272) and [Gaia Data Release 4, Content and Properties (2026)](https://arxiv.org/abs/2612.06191). Gaia source data are available under [CC BY-NC 3.0 IGO](https://www.cosmos.esa.int/web/gaia-users/license). The results here transform time scales, filter visits and normalize flux. Raw Gaia tables are obtained from ESA and excluded from this package.

# Is there a later transit to time?

**TOI-7041 b · TIC 201175570 · Zeel Patel · Retrieved 21 December 2026 UTC**

I found no usable public light curve of a later event in the sources below. A new release of older Gaia observations allowed an [independent check](README.md). The most tempting additional TESS match turned out to contain only calibration pixels.

## Sector 105 falls outside the imaging area

The [MAST TESScut search](https://mast.stsci.edu/tesscut/api/v0.1/sector?ra=357.8021716&dec=-50.8698618) gives 12 sectors for the star’s coordinates. The [MAST archive](https://archive.stsci.edu/missions-and-data/tess) gives 41 target records in just 11 sectors when queried by TIC in the TESS and HLSP collections. The one extra TESScut result is sector 105, between the study’s sectors 104 and 106. It spans three predicted passages, cycles 108–110.

I downloaded the [9 × 9 pixel cutout](https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=357.8021716&dec=-50.8698618&x=9&y=9&units=px&sector=105) and transformed the star’s coordinates using the FITS world coordinate system. The file has 11,652 exposures on camera 2, detector 2. The expected position is column 31.98, row 550.60. All 81 pixels lie in columns 27–35. The [TESS detector diagram, figure 5](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/active-missions/tess/_documents/EXP-TESS-ARC-ICD-TM-0014-Rev-F.pdf#page=44) puts the imaging area in columns 45–2092. The apparent coverage comes from serial register columns that record no starlight.

[NASA’s observing schedule](https://heasarc.gsfc.nasa.gov/docs/tess/sector.html) places sector 107 in August–September 2026. No later event appeared in the target products or coordinate search. As a separate geometry check I projected the coordinates with [TESS-point](https://github.com/tessgi/tess-point) version 0.9.5.post1. Across nominal sectors 1–134 the only on-detector matches are 1, 2, 28, 29, 68, 69, 95, 96, 103, 104 and 106. Future pointings are plans, subject to change. [Search and pixel check](coverage.py) · [Saved output](coverage_result.json)

```sh
python -m pip install tess-point==0.9.5.post1
python coverage.py > current_coverage.json
```

The live search retrieves about 20 MB. Counts can grow as new products appear. This calculation also uses the [MAST TESScut service](https://archive.stsci.edu/contents/newsletters/february-2023/tica-full-frame-images-now-available-in-tess-cutout-service), described by [Brasseur et al. (2019)](https://ui.adsabs.harvard.edu/abs/2019ascl.soft05007B/abstract).

## Additional archives

- [NASA’s confirmed planet table](https://exoplanetarchive.ipac.caltech.edu/TAP/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=select+pl_name%2Cpl_orbper%2Cpl_tranmid%2Cpl_refname+from+ps+where+tic_id%3D%27TIC+201175570%27) and [TOI table](https://exoplanetarchive.ipac.caltech.edu/TAP/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=select+%2A+from+toi+where+tid%3D201175570) still give the discovery and TESS project clocks. [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=201175570) lists zero time series, 36 spectral files and 14 images. Both the [planet](https://astro.swarthmore.edu/transits/transit_targets.csv) and [TOI](https://astro.swarthmore.edu/transits/toi_targets.csv) schedules at Swarthmore use ExoFOP.
- [ESA’s CHEOPS observation requests](https://emds.esac.esa.int/service/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=select+target_name%2Cra%2Cdec+from+cheops.observation_request+where+ra+between+357.5+and+358.1+and+dec+between+-51.1+and+-50.6) contained no target in a box around the star. The table had [2,867 entries](https://emds.esac.esa.int/service/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=select+count%28%2A%29+from+cheops.observation_request). A [public Las Cumbres image search](https://archive-api.lco.global/frames/?covers=POINT%28357.8021716%20-50.8698618%29&limit=1) returned one 2023 autofocus frame, which cannot time a transit.
- [Exoplanet Science Lab](https://exoplanet.science/planet/toi-7041-b/published_times.csv) listed four 2023 TESS times. The [ExoClock list](https://www.exoclock.space/database/planets_json) contained 776 entries without a matching target. The [NASA Exoplanet Watch results download](https://epw.ipac.caltech.edu/results/datasets/exoplanet_watch_results.json) contained 382 targets without this star. Its timestamp was September 2025, limiting its usefulness for 2026.
- An [OpenAlex title and abstract search](https://api.openalex.org/works?filter=title_and_abstract.search:TOI-7041&select=title,doi,publication_date) returned the discovery article. I found no later direct timing solution in [indexed citing works](https://api.openalex.org/works?filter=cites:W4406426937&select=title,doi,publication_date) or targeted searches by name and TIC. I could not verify [TEPCat](https://www.astro.keele.ac.uk/jkt/tepcat/) or the [Czech catalog](https://var.astro.cz/en/Exoplanets?name=7041). This search cannot exclude proprietary observations, unpublished updates or unindexed records.

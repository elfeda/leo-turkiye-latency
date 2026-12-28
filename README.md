# Coverage and end-to-end latency of Starlink and OneWeb over Türkiye

Code, orbital data and results for the article

> E. E. Takgil and A. Çalhan, "Coverage and End-to-End Propagation Latency Analysis of Mega Low Earth Orbit Satellite
> Constellations over Türkiye Using Real Orbital Data", *Kocaeli Journal of Science and Engineering (KOJOSE)*,
> under review.

The study propagates the real Starlink and OneWeb constellations with SGP4 over 24 h and computes, for eight
Turkish cities, satellite coverage and the round-trip propagation delay to a point of presence (PoP) in
Frankfurt (and, as a domestic counterpart, Istanbul) for four scenarios:

| Scenario | Path |
|---|---|
| S1 | user → satellite → domestic gateway (Gebze, Ankara-Gölbaşı, Erzurum) → fiber → destination (bent-pipe) |
| S2 | user → satellite → foreign gateway (Starlink: Thessaloniki, Preveza; OneWeb: Stara Zagora) → fiber (bent-pipe) |
| S3 | user → satellite → inter-satellite links (+Grid) → satellite → Frankfurt gateway (Starlink only) |
| S4 | terrestrial fiber from the city to the destination |

All values are propagation-only lower bounds: queuing, processing, scheduling and weather effects are not modeled.

## Contents

```
data/                         archived CelesTrak GP element sets (2026-11-29 16:39 UTC)
leo_tr/                       propagation, geometry, routing and configuration
  config.py                   city and gateway coordinates, masks, ISL parameters
  orbits.py                   TLE loading, operational filter, SGP4, TEME -> Earth-fixed
  analysis.py                 elevation, bent-pipe paths, +Grid ISL topology, Dijkstra, fiber model
run_study.py                  main simulation (one constellation, one destination)
run_istanbul.py               same with Istanbul as destination (S3 lands at Gebze)
run_s3gw.py                   same with the S3 landing moved to another gateway
coverage_1s.py                coverage check at 1 s resolution
make_tables.py                tables of the article from two result folders
make_map.py, make_cdf.py      Figure 1 and Figure 3
results/                      outputs used in the article (see below)
```

## Inputs

* **Orbital data:** `data/starlink_20261129T1639Z.tle` and `data/oneweb_20261129T1639Z.tle`, downloaded from
  CelesTrak (https://celestrak.org) on 2026-11-29 at 16:39 UTC. Satellites outside 300–600 km (Starlink) or
  1100–1300 km (OneWeb), or with eccentricity above 0.005, are removed (10 528 Starlink and 648 OneWeb kept).
* **Coordinates** (latitude, longitude in degrees; gateways at municipality or district centers, since exact
  sites are not published):

| City | Lat | Lon | | Gateway | Lat | Lon | Status |
|---|---|---|---|---|---|---|---|
| Edirne | 41.68 | 26.56 | | Gebze (TR) | 40.80 | 29.43 | candidate site |
| Istanbul | 41.01 | 28.98 | | Ankara-Gölbaşı (TR) | 39.79 | 32.81 | existing GEO teleport, candidate host |
| Izmir | 38.42 | 27.14 | | Erzurum (TR) | 39.90 | 41.27 | hypothetical |
| Antalya | 36.90 | 30.70 | | Thessaloniki, Kalochori (GR) | 40.65 | 22.86 | planned Starlink gateway |
| Ankara | 39.93 | 32.86 | | Preveza (GR) | 38.96 | 20.75 | planned Starlink gateway |
| Trabzon | 41.00 | 39.72 | | Stara Zagora (BG) | 42.43 | 25.63 | operational OneWeb gateway |
| Kars | 40.60 | 43.10 | | Frankfurt (DE) | 50.11 | 8.68 | S3 landing, co-located with PoP |
| Hakkari | 37.58 | 43.74 | | | | | |

* **Main parameters:** user masks 25°, 35°, 40°; gateway mask 25°; 30 s steps over 24 h (2880 steps); fiber
  detour factor κ = 1.5 at 2c/3; ISL links up to 5000 km whose line of sight stays at least 80 km above the
  Earth's surface; +Grid rebuilt every 60 s.

## Reproducing the results

Python 3.10 or newer. The results were produced with Python 3.13, numpy 2.5, scipy 1.18, pandas 3.0 and
sgp4 2.27.

```bash
pip install -r requirements.txt

# baseline (Frankfurt destination)
python run_study.py --constellation starlink --tle-file data/starlink_20261129T1639Z.tle --out results/starlink
python run_study.py --constellation oneweb   --tle-file data/oneweb_20261129T1639Z.tle   --out results/oneweb

# Istanbul destination
python run_istanbul.py --constellation starlink --tle-file data/starlink_20261129T1639Z.tle --out results/starlink_ist
python run_istanbul.py --constellation oneweb   --tle-file data/oneweb_20261129T1639Z.tle   --out results/oneweb_ist

# sensitivity: detour factor and domestic fiber via Istanbul
python run_study.py --constellation starlink --tle-file data/starlink_20261129T1639Z.tle --kappa 2.0 --out results/starlink_k2
python run_study.py --constellation starlink --tle-file data/starlink_20261129T1639Z.tle --via-istanbul --out results/starlink_viaist
# (same for OneWeb)

# sensitivity: three further 24 h windows from the same element sets
python run_study.py --constellation starlink --tle-file data/starlink_20261129T1639Z.tle --start 2026-11-29T22:00:00 --out results/sl_day_2026-11-29
python run_study.py --constellation oneweb   --tle-file data/oneweb_20261129T1639Z.tle   --start 2026-11-29T20:00:00 --out results/ow_day_2026-11-29
# (same for 2026-11-30 and 2026-12-01)

# sensitivity: ISL shells keyed by mean TLE elements instead of the instantaneous state
python run_study.py --constellation starlink --tle-file data/starlink_20261129T1639Z.tle --shell-key mean --out results/starlink_shellmean

# coverage at 1 s resolution
python coverage_1s.py starlink results/cov1s/starlink.json
python coverage_1s.py oneweb   results/cov1s/oneweb.json

# tables
python make_tables.py --starlink results/starlink --oneweb results/oneweb --out results/paper
```

A Starlink run takes about 2 minutes on a laptop. Each run folder contains the full time series
(`coverage_timeseries.csv.gz`, `latency_timeseries.csv.gz`), per-city statistics (`summary.csv`) and the
settings used (`run_meta.json`). In Table 2 of the article, the minimum number of visible satellites is taken
from the 1 s run (`results/cov1s`); the other coverage columns come from `results/paper/coverage.csv`.

The analysis window starts at the median element-set epoch rounded down to the hour (Starlink 2026-11-28
22:00 UTC, OneWeb 20:00 UTC). Running with newly downloaded element sets (`--download`) gives results for the
constellation as it is then, which will differ from the article.

## License

Code: MIT License (see `LICENSE`). The element sets in `data/` are public data from CelesTrak and are included
only so that the results can be reproduced.

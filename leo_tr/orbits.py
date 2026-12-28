"""TLE handling, synthetic Walker constellations, SGP4 propagation and frames."""
from __future__ import annotations

import datetime as dt
import pathlib
import urllib.request

import numpy as np
from sgp4.api import WGS72, Satrec, SatrecArray, jday

from .config import MU_KM3_S2, RE_KM

CELESTRAK_URL = "https://celestrak.org/NORAD/elements/gp.php?GROUP={group}&FORMAT=tle"
WGS84_A = 6378.137
WGS84_F = 1.0 / 298.257223563


# --------------------------------------------------------------------------- TLE
def download_tle(group: str, out_dir: str | pathlib.Path) -> pathlib.Path:
    """Download a CelesTrak GP group as TLE and archive it with a UTC timestamp."""
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%MZ")
    path = out_dir / f"{group}_{stamp}.tle"
    req = urllib.request.Request(CELESTRAK_URL.format(group=group),
                                 headers={"User-Agent": "leo-turkiye-study"})
    with urllib.request.urlopen(req, timeout=120) as resp:
        path.write_bytes(resp.read())
    return path


def load_tle(path: str | pathlib.Path) -> list[tuple[str, Satrec]]:
    """Parse a 2- or 3-line TLE file into (name, Satrec) pairs."""
    lines = [ln.rstrip() for ln in open(path, encoding="utf-8") if ln.strip()]
    sats = []
    for i in range(len(lines) - 1):
        if lines[i].startswith("1 ") and lines[i + 1].startswith("2 "):
            prev = lines[i - 1] if i > 0 else ""
            name = prev.strip() if prev and not prev.startswith(("1 ", "2 ")) else ""
            sats.append((name, Satrec.twoline2rv(lines[i], lines[i + 1])))
    return sats


def mean_altitude_km(sat: Satrec) -> float:
    n = sat.no_kozai / 60.0  # rad/s
    return (MU_KM3_S2 / n**2) ** (1.0 / 3.0) - RE_KM


def filter_operational(sats, alt_range, max_ecc=0.005, inc_filter=None, inc_tol=0.5):
    """Keep satellites at operational altitude; drop raising/deorbiting ones."""
    lo, hi = alt_range
    kept = []
    for name, s in sats:
        if not (lo <= mean_altitude_km(s) <= hi) or s.ecco > max_ecc:
            continue
        if inc_filter is not None and abs(np.degrees(s.inclo) - inc_filter) > inc_tol:
            continue
        kept.append((name, s))
    return kept


def median_epoch(sats) -> dt.datetime:
    jds = np.array([s.jdsatepoch + s.jdsatepochF for _, s in sats])
    return jd_to_datetime(float(np.median(jds)))


def jd_to_datetime(jd: float) -> dt.datetime:
    return dt.datetime(2000, 1, 1, 12, tzinfo=dt.timezone.utc) + dt.timedelta(days=jd - 2451545.0)


# ------------------------------------------------------------------ Walker delta
def walker_delta(alt_km, inc_deg, planes, per_plane, phasing, epoch: dt.datetime):
    """Synthetic Walker-delta constellation (used for tests and nominal comparison)."""
    jd, fr = jday(epoch.year, epoch.month, epoch.day, epoch.hour, epoch.minute, epoch.second)
    epoch_days = jd + fr - 2433281.5
    a = RE_KM + alt_km
    n_rad_min = np.sqrt(MU_KM3_S2 / a**3) * 60.0
    total = planes * per_plane
    sats = []
    for p in range(planes):
        raan = 2 * np.pi * p / planes
        for k in range(per_plane):
            m = 2 * np.pi * k / per_plane + 2 * np.pi * phasing * p / total
            s = Satrec()
            s.sgp4init(WGS72, "i", 90000 + p * per_plane + k, epoch_days, 0.0, 0.0, 0.0,
                       1e-4, 0.0, np.radians(inc_deg), m % (2 * np.pi), n_rad_min, raan)
            sats.append((f"WALKER-{p:03d}-{k:03d}", s))
    return sats


# ------------------------------------------------------------------ propagation
def time_grid(start: dt.datetime, hours: float, step_s: float):
    n = int(round(hours * 3600 / step_s))
    jd0, fr0 = jday(start.year, start.month, start.day, start.hour, start.minute, start.second)
    fr = fr0 + np.arange(n) * step_s / 86400.0
    jd = np.full(n, jd0) + np.floor(fr)
    fr = fr - np.floor(fr)
    times = [start + dt.timedelta(seconds=i * step_s) for i in range(n)]
    return jd, fr, times


def gmst_rad(jd, fr):
    """Greenwich mean sidereal time (IAU 1982), adequate for TEME->ECEF."""
    t = (jd - 2451545.0 + fr) / 36525.0
    g = (67310.54841 + (876600.0 * 3600.0 + 8640184.812866) * t
         + 0.093104 * t**2 - 6.2e-6 * t**3)
    return np.radians((g % 86400.0) / 240.0)


def propagate(sat_array: SatrecArray, jd, fr):
    """Return TEME position/velocity and ECEF position, shape (nsat, nt, 3) [km, km/s].

    Satellites with SGP4 errors are set to NaN. Polar motion is neglected.
    """
    err, r, v = sat_array.sgp4(jd, fr)
    r = np.asarray(r, dtype=float)
    v = np.asarray(v, dtype=float)
    bad = err != 0
    r[bad] = np.nan
    v[bad] = np.nan
    g = gmst_rad(jd, fr)
    c, s = np.cos(g), np.sin(g)
    ecef = np.empty_like(r)
    ecef[..., 0] = c * r[..., 0] + s * r[..., 1]
    ecef[..., 1] = -s * r[..., 0] + c * r[..., 1]
    ecef[..., 2] = r[..., 2]
    return r, v, ecef


# ---------------------------------------------------------------------- geodesy
def geodetic_to_ecef(lat_deg, lon_deg, h_km=0.0):
    lat, lon = np.radians(lat_deg), np.radians(lon_deg)
    e2 = WGS84_F * (2 - WGS84_F)
    n = WGS84_A / np.sqrt(1 - e2 * np.sin(lat) ** 2)
    return np.array([(n + h_km) * np.cos(lat) * np.cos(lon),
                     (n + h_km) * np.cos(lat) * np.sin(lon),
                     (n * (1 - e2) + h_km) * np.sin(lat)])


def up_vector(lat_deg, lon_deg):
    lat, lon = np.radians(lat_deg), np.radians(lon_deg)
    return np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])


def great_circle_km(a, b):
    (la1, lo1), (la2, lo2) = np.radians(a), np.radians(b)
    h = (np.sin((la2 - la1) / 2) ** 2
         + np.cos(la1) * np.cos(la2) * np.sin((lo2 - lo1) / 2) ** 2)
    return 2 * 6371.0 * np.arcsin(np.sqrt(h))

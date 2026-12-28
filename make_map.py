#!/usr/bin/env python3
"""Overview map: satellites, cities, gateways and example paths at one instant.

    python make_map.py --starlink results/starlink --oneweb results/oneweb --out results/paper

For each constellation, the snapshot time is the run's start time (run_meta.json) and the
archived TLE file of that run is used, so the map matches the analysed scenario.
Shown per panel:
  * sub-satellite points of all satellites in the map area; those above the elevation mask
    for at least one city are highlighted
  * cities, domestic and foreign gateways, the Frankfurt PoP
  * an example bent-pipe path (best gateway of the S2 set where reachable, else S1)
  * for Starlink, the ISL (S3) path from the easternmost city to Frankfurt
  * the bent-pipe service limit of each foreign gateway: the user-gateway ground distance
    2*lambda(emin) beyond which no satellite at the median altitude can see both ends
Natural Earth coastlines/borders are downloaded by cartopy on first use.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from cartopy.geodesic import Geodesic
from matplotlib.lines import Line2D
from sgp4.api import SatrecArray

from leo_tr import analysis as A
from leo_tr import config as C
from leo_tr import orbits as O

EXTENT = [4, 47, 33.5, 54]  # lon_min, lon_max, lat_min, lat_max
EMIN = 25.0
COL = {"sat": "#8e99a6", "vis": "#2f6db5", "city": "#c0392b", "dom": "#1e8449",
       "for": "#d68910", "fra": "#222222", "isl": "#7d3c98", "bp": "#c0392b"}


CITY_OFF = {"Edirne": (-2.9, -0.15), "Istanbul": (0.3, 0.35), "Trabzon": (-2.2, 0.5),
            "Kars": (0.3, 0.35), "Hakkari": (0.3, -0.9), "Izmir": (0.3, -0.8),
            "Antalya": (0.3, -0.8), "Ankara": (0.3, 0.35)}
GW_OFF = {"StaraZagora_BG": (-6.2, 0.4), "Thessaloniki_GR": (-6.0, 0.3), "Preveza_GR": (-4.2, -0.4),
          "Erzurum_TR": (0.3, -0.8), "Ankara_Golbasi_TR": (0.3, -0.8), "Frankfurt_DE": (0.4, 0.4)}
LABEL = {"Ankara_Golbasi_TR": "Gölbaşı", "StaraZagora_BG": "Stara Zagora"}


def ecef_to_geodetic(xyz):
    """Geodetic latitude/longitude [deg] of ECEF points (Bowring, one iteration is enough)."""
    a, f = O.WGS84_A, O.WGS84_F
    e2 = f * (2 - f)
    b = a * (1 - f)
    x, y, z = xyz[..., 0], xyz[..., 1], xyz[..., 2]
    p = np.hypot(x, y)
    th = np.arctan2(z * a, p * b)
    ep2 = (a**2 - b**2) / b**2
    lat = np.arctan2(z + ep2 * b * np.sin(th) ** 3, p - e2 * a * np.cos(th) ** 3)
    return np.degrees(lat), np.degrees(np.arctan2(y, x))


def ground_limit_km(alt_km, emin_deg):
    """Earth central angle (as ground distance) from a user to the edge of coverage."""
    e = np.radians(emin_deg)
    lam = np.arccos(C.RE_KM * np.cos(e) / (C.RE_KM + alt_km)) - e
    return C.RE_KM * lam


def snapshot(run_dir: pathlib.Path):
    meta = json.loads((run_dir / "run_meta.json").read_text())
    cfg = C.CONSTELLATIONS[meta["constellation"]]
    sats = O.filter_operational(O.load_tle(meta["source"]), cfg["alt_range_km"])
    t = dt.datetime.fromisoformat(meta["start_utc"]).replace(tzinfo=None)
    jd, fr, _ = O.time_grid(t, 30 / 3600, 30)  # one step
    r, v, ecef = O.propagate(SatrecArray([s for _, s in sats]), jd, fr)
    alt = np.median([O.mean_altitude_km(s) for _, s in sats])
    return meta, r[:, 0], v[:, 0], ecef[:, 0], alt, t


def site(ll):
    return O.geodetic_to_ecef(*ll), O.up_vector(*ll)


def best_bentpipe(ecef, user_ll, gw_names, emin_u, emin_g):
    """(satellite index, gateway) of the shortest bent-pipe path, or None."""
    eu, ru = A.elevation_and_range(ecef, *site(user_ll))
    best = None
    for g in gw_names:
        eg, rg = A.elevation_and_range(ecef, *site(C.GATEWAYS[g]))
        with np.errstate(invalid="ignore"):
            ok = (eu >= emin_u) & (eg >= emin_g)
        if ok.any():
            k = np.flatnonzero(ok)[np.argmin((ru + rg)[ok])]
            if best is None or ru[k] + rg[k] < best[2]:
                best = (k, g, ru[k] + rg[k])
    return best


def draw_panel(ax, run_dir, title):
    meta, r, v, ecef, alt, t = snapshot(run_dir)
    pc = ccrs.PlateCarree()
    ax.set_extent(EXTENT, crs=pc)
    ax.add_feature(cfeature.LAND.with_scale("50m"), facecolor="#f4f1ea", zorder=0)
    ax.add_feature(cfeature.OCEAN.with_scale("50m"), facecolor="#e3eef7", zorder=0)
    ax.add_feature(cfeature.COASTLINE.with_scale("50m"), linewidth=0.4, edgecolor="#777")
    ax.add_feature(cfeature.BORDERS.with_scale("50m"), linewidth=0.3, edgecolor="#999")
    ax.gridlines(draw_labels=False, linewidth=0.2, color="#bbb",
                 xlocs=range(0, 51, 10), ylocs=range(30, 56, 5))

    lat, lon = ecef_to_geodetic(ecef)
    vis = np.zeros(len(ecef), bool)
    for ll in C.CITIES.values():
        el, _ = A.elevation_and_range(ecef, *site(ll))
        with np.errstate(invalid="ignore"):
            vis |= el >= EMIN
    ax.scatter(lon[~vis], lat[~vis], s=1.6, c=COL["sat"], transform=pc, zorder=2, lw=0)
    ax.scatter(lon[vis], lat[vis], s=3.5, c=COL["vis"], transform=pc, zorder=3, lw=0)

    # Bent-pipe service limit of each foreign gateway (user within 2*lambda of the gateway).
    geod = Geodesic()
    d_km = ground_limit_km(alt, EMIN) + ground_limit_km(alt, C.GW_MIN_ELEV_DEG)
    foreign = meta["bentpipe_scenarios"]["S2_foreign_gw"]
    domestic = meta["bentpipe_scenarios"]["S1_domestic_gw"]
    for g in foreign:
        la, lo = C.GATEWAYS[g]
        ring = np.asarray(geod.circle(lon=lo, lat=la, radius=d_km * 1e3, n_samples=240))
        ax.plot(ring[:, 0], ring[:, 1], transform=pc, color=COL["for"], lw=0.8, ls="--", zorder=4)

    # Example paths from the easternmost city.
    city = "Hakkari"
    cll = C.CITIES[city]
    bp = best_bentpipe(ecef, cll, foreign, EMIN, C.GW_MIN_ELEV_DEG) or \
        best_bentpipe(ecef, cll, domestic, EMIN, C.GW_MIN_ELEV_DEG)
    if bp:
        k, g, _ = bp
        gl_ = C.GATEWAYS[g]
        ax.plot([cll[1], lon[k], gl_[1]], [cll[0], lat[k], gl_[0]], transform=pc,
                color=COL["bp"], lw=1.1, zorder=6)
        ax.scatter([lon[k]], [lat[k]], s=14, marker="D", c=COL["bp"], transform=pc, zorder=7)
    if C.CONSTELLATIONS[meta["constellation"]]["isl"]:
        edges, lengths = A.plus_grid_edges(r, v)
        fra = C.GATEWAYS[C.SCENARIOS["S3_isl"]["gateway"]]
        _, paths = A.isl_space_km(edges, lengths, ecef, [site(cll)], site(fra), EMIN,
                                  C.GW_MIN_ELEV_DEG, return_paths=True)
        hops = paths[0]
        if hops:
            xs = [cll[1]] + list(lon[hops]) + [fra[1]]
            ys = [cll[0]] + list(lat[hops]) + [fra[0]]
            ax.plot(xs, ys, transform=pc, color=COL["isl"], lw=1.1, zorder=6)
            ax.scatter(lon[hops], lat[hops], s=10, c=COL["isl"], transform=pc, zorder=7)

    # Cities and gateways.
    for name, (la, lo) in C.CITIES.items():
        ax.scatter([lo], [la], s=24, c=COL["city"], edgecolor="white", lw=0.5, transform=pc, zorder=8)
        dx, dy = CITY_OFF.get(name, (0.3, 0.3))
        ax.text(lo + dx, la + dy, name, fontsize=7.5, transform=pc, zorder=9)
    for g in dict.fromkeys(domestic + foreign + ["Frankfurt_DE"]):
        la, lo = C.GATEWAYS[g]
        c = COL["fra"] if g == "Frankfurt_DE" else COL["dom"] if g in domestic else COL["for"]
        ax.scatter([lo], [la], s=42, marker="^", c=c, edgecolor="white", lw=0.5, transform=pc, zorder=8)
        if g not in ("Gebze_TR",):  # Gebze label would overlap Istanbul
            dx, dy = GW_OFF.get(g, (0.3, -0.8))
            ax.text(lo + dx, la + dy, LABEL.get(g, g.rsplit("_", 1)[0]), fontsize=7,
                    style="italic", color=c, transform=pc, zorder=9)
    n_vis = int(vis.sum())
    ax.set_title(f"{title}, {t:%Y-%m-%d %H:%M} UTC\n{len(ecef)} satellites, "
                 f"{n_vis} above {EMIN:g}° from at least one city", fontsize=8.5)
    return d_km


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--starlink", type=pathlib.Path, default=pathlib.Path("results/starlink"))
    p.add_argument("--oneweb", type=pathlib.Path, default=pathlib.Path("results/oneweb"))
    p.add_argument("--out", type=pathlib.Path, default=pathlib.Path("results/paper"))
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    proj = ccrs.LambertConformal(central_longitude=25, central_latitude=44,
                                 standard_parallels=(38, 50))
    fig, axes = plt.subplots(2, 1, figsize=(6.6, 8.6), subplot_kw={"projection": proj})
    d_sl = draw_panel(axes[0], a.starlink, "(a) Starlink")
    d_ow = draw_panel(axes[1], a.oneweb, "(b) OneWeb")
    handles = [
        Line2D([], [], ls="", marker="o", ms=2, color=COL["sat"], label="Sub-satellite point"),
        Line2D([], [], ls="", marker="o", ms=3, color=COL["vis"], label=f"Visible ≥{EMIN:g}° from a city"),
        Line2D([], [], ls="", marker="o", ms=4, color=COL["city"], label="City"),
        Line2D([], [], ls="", marker="^", ms=5, color=COL["dom"], label="Domestic gateway (S1)"),
        Line2D([], [], ls="", marker="^", ms=5, color=COL["for"], label="Foreign gateway (S2)"),
        Line2D([], [], ls="", marker="^", ms=5, color=COL["fra"], label="Frankfurt PoP / ISL gateway"),
        Line2D([], [], color=COL["for"], ls="--", lw=0.8, label="Foreign-gateway bent-pipe limit"),
        Line2D([], [], color=COL["bp"], lw=1.1, label="Example bent-pipe path"),
        Line2D([], [], color=COL["isl"], lw=1.1, label="Example ISL path (S3)"),
    ]
    fig.subplots_adjust(left=0.01, right=0.99, top=0.95, bottom=0.08, hspace=0.12)
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=7, frameon=False,
               bbox_to_anchor=(0.5, 0.0), columnspacing=1.2, handletextpad=0.4)
    for ext in ("pdf", "png"):
        fig.savefig(a.out / f"map_overview.{ext}", dpi=300, bbox_inches="tight")
    print(f"bent-pipe limit: Starlink {d_sl:.0f} km, OneWeb {d_ow:.0f} km -> {a.out}/map_overview.pdf")


if __name__ == "__main__":
    main()

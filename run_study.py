#!/usr/bin/env python3
"""Coverage and end-to-end latency of LEO constellations over Türkiye.

Examples
--------
# Real data (downloads and archives CelesTrak TLEs):
python run_study.py --constellation starlink --download --out results/starlink
python run_study.py --constellation oneweb   --download --out results/oneweb

# Re-run on an archived TLE file (reproducible):
python run_study.py --constellation starlink --tle-file data/starlink_20261201T0000Z.tle

# Synthetic Walker-delta shell for testing / nominal comparison:
python run_study.py --constellation starlink --walker 550,53,72,22,17 --hours 2
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import pathlib
import time

import numpy as np
import pandas as pd
from sgp4.api import SatrecArray

from leo_tr import analysis as A
from leo_tr import config as C
from leo_tr import orbits as O


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--constellation", choices=C.CONSTELLATIONS, default="starlink")
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--download", action="store_true", help="download TLEs from CelesTrak")
    src.add_argument("--tle-file", type=pathlib.Path)
    src.add_argument("--walker", help="alt_km,inc_deg,planes,per_plane,phasing")
    p.add_argument("--inc-filter", type=float, help="keep one shell by inclination [deg]")
    p.add_argument("--start", help="UTC start, ISO format (default: median TLE epoch, rounded)")
    p.add_argument("--hours", type=float, default=24.0)
    p.add_argument("--step", type=float, default=30.0, help="time step [s]")
    p.add_argument("--isl-every", type=int, default=2, help="evaluate ISL every N steps")
    p.add_argument("--shell-key", choices=["inst", "mean"], default="inst",
                   help="group ISL shells by instantaneous state (default) or by mean TLE elements")
    p.add_argument("--emin", type=float, nargs="+", default=[25.0, 35.0, 40.0])
    p.add_argument("--kappa", type=float, default=C.KAPPA_DEFAULT)
    p.add_argument("--via-istanbul", action="store_true",
                   help="route domestic gateway and S4 fiber through Istanbul (sensitivity)")
    p.add_argument("--min-avail", type=float, default=10.0,
                   help="report RTT statistics only if availability >= this [%%]")
    p.add_argument("--chunk", type=int, default=120, help="time steps per propagation chunk")
    p.add_argument("--data-dir", type=pathlib.Path, default=pathlib.Path("data"))
    p.add_argument("--out", type=pathlib.Path, default=pathlib.Path("results"))
    return p.parse_args()


def load_constellation(args):
    cfg = C.CONSTELLATIONS[args.constellation]
    if args.walker:
        alt, inc, planes, per_plane, f = (float(x) for x in args.walker.split(","))
        epoch = dt.datetime.fromisoformat(args.start) if args.start else dt.datetime(2026, 12, 1)
        epoch = epoch.replace(tzinfo=dt.timezone.utc)
        return O.walker_delta(alt, inc, int(planes), int(per_plane), int(f), epoch), "walker", epoch
    path = O.download_tle(cfg["celestrak_group"], args.data_dir) if args.download else args.tle_file
    sats = O.filter_operational(O.load_tle(path), cfg["alt_range_km"], inc_filter=args.inc_filter)
    if args.start:
        start = dt.datetime.fromisoformat(args.start).replace(tzinfo=dt.timezone.utc)
    else:
        start = O.median_epoch(sats).replace(minute=0, second=0, microsecond=0)
    return sats, str(path), start


def bentpipe_scenarios(constellation):
    """Bent-pipe scenarios: best gateway of each set, plus every gateway alone (G_<name>)."""
    out = {}
    for name, sc in C.SCENARIOS.items():
        if sc["type"] == "bentpipe":
            g = sc["gateways"]
            out[name] = list(g[constellation] if isinstance(g, dict) else g)
    for g in dict.fromkeys(g for s in list(out.values()) for g in s):
        out[f"G_{g}"] = [g]
    return out


def main():
    args = parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    sats, source, start = load_constellation(args)
    use_isl = C.CONSTELLATIONS[args.constellation]["isl"]
    print(f"{len(sats)} satellites from {source}; start {start:%Y-%m-%d %H:%M} UTC")

    sat_array = SatrecArray([s for _, s in sats])
    shell_keys = None
    if args.shell_key == "mean":
        shell_keys = A.shell_keys_from_elements([np.degrees(s.inclo) for _, s in sats],
                                                [O.mean_altitude_km(s) for _, s in sats])
    jd, fr, times = O.time_grid(start.replace(tzinfo=None), args.hours, args.step)
    city_names = list(C.CITIES)
    cities = [(O.geodetic_to_ecef(*C.CITIES[c]), O.up_vector(*C.CITIES[c])) for c in city_names]
    bentpipe = bentpipe_scenarios(args.constellation)
    used = sorted({g for s in bentpipe.values() for g in s} | {C.SCENARIOS["S3_isl"]["gateway"]})
    gws = {g: (O.geodetic_to_ecef(*C.GATEWAYS[g]), O.up_vector(*C.GATEWAYS[g]), C.GATEWAYS[g])
           for g in used}
    hub = C.DOMESTIC_HUB if args.via_istanbul else None
    fiber_ms = {g: A.fiber_route_ms(ll, C.TARGET, args.kappa,
                                    via=hub if g in C.DOMESTIC_GATEWAYS else None)
                for g, (_, _, ll) in gws.items()}

    cov_rows, lat_rows = [], []
    t0 = time.time()
    for c0 in range(0, len(times), args.chunk):
        sl = slice(c0, min(c0 + args.chunk, len(times)))
        r, v, ecef = O.propagate(sat_array, jd[sl], fr[sl])
        tt = times[sl]
        gw_geom = {g: A.elevation_and_range(ecef, e, u) for g, (e, u, _) in gws.items()}

        for ci, name in enumerate(city_names):
            el_u, rng_u = A.elevation_and_range(ecef, *cities[ci])
            for emin in args.emin:
                n_vis, best = A.coverage_stats(el_u, emin)
                cov_rows += [(t, name, emin, int(n), b) for t, n, b in zip(tt, n_vis, best)]
                for scen, gw_set in bentpipe.items():
                    one_way = np.full(len(tt), np.inf)
                    for g in gw_set:
                        el_g, rng_g = gw_geom[g]
                        path = A.bentpipe_space_km(el_u, rng_u, el_g, rng_g, emin, C.GW_MIN_ELEV_DEG)
                        ow = A.space_one_way_ms(path) + fiber_ms[g]
                        one_way = np.fmin(one_way, np.where(np.isnan(ow), np.inf, ow))
                    one_way[~np.isfinite(one_way)] = np.nan
                    lat_rows += [(t, name, emin, scen, 2 * x) for t, x in zip(tt, one_way)]

        if use_isl:
            sc = C.SCENARIOS["S3_isl"]
            ge, gu, _ = gws[sc["gateway"]]
            for k in range(0, len(tt)):
                if (c0 + k) % args.isl_every:
                    continue
                edges, lengths = A.plus_grid_edges(r[:, k], v[:, k], shell_key_static=shell_keys)
                for emin in args.emin:
                    path = A.isl_space_km(edges, lengths, ecef[:, k], cities, (ge, gu),
                                          emin, C.GW_MIN_ELEV_DEG)
                    ow = A.space_one_way_ms(path) + fiber_ms[sc["gateway"]]
                    lat_rows += [(tt[k], n, emin, "S3_isl", 2 * x) for n, x in zip(city_names, ow)]
        print(f"  {sl.stop}/{len(times)} steps ({time.time() - t0:.0f} s)")

    cov = pd.DataFrame(cov_rows, columns=["time_utc", "city", "emin_deg", "n_visible", "best_elev_deg"])
    lat = pd.DataFrame(lat_rows, columns=["time_utc", "city", "emin_deg", "scenario", "rtt_ms"])
    cov.to_csv(args.out / "coverage_timeseries.csv.gz", index=False)
    lat.to_csv(args.out / "latency_timeseries.csv.gz", index=False)

    summary = summarize(cov, lat, city_names, args.kappa, hub,
                        jitter_dt_s=args.step * args.isl_every, min_avail_pct=args.min_avail)
    summary.to_csv(args.out / "summary.csv", index=False)
    (args.out / "run_meta.json").write_text(json.dumps({
        "constellation": args.constellation, "source": source, "n_satellites": len(sats),
        "start_utc": start.isoformat(), "hours": args.hours, "step_s": args.step,
        "isl_every": args.isl_every, "shell_key": args.shell_key, "emin_deg": args.emin, "kappa": args.kappa,
        "jitter_interval_s": args.step * args.isl_every, "min_avail_pct": args.min_avail,
        "gw_min_elev_deg": C.GW_MIN_ELEV_DEG, "isl_max_range_km": C.ISL_MAX_RANGE_KM, "isl_min_grazing_km": C.ISL_MIN_GRAZING_KM,
        "gateways": {g: C.GATEWAYS[g] for g in used}, "bentpipe_scenarios": bentpipe,
        "fiber_backhaul": ("domestic gateways and S4 via Istanbul, kappa x great circle per leg"
                           if hub else "gateway -> target, kappa x great circle"),
        "domestic_hub": hub, "fiber_rtt_ms": {g: 2 * f for g, f in fiber_ms.items()},
        "target": C.TARGET,
    }, indent=2, default=str))
    make_figures(cov, lat, city_names, args.out)
    print(summary.to_string(index=False))


def summarize(cov, lat, city_names, kappa, hub, jitter_dt_s, min_avail_pct):
    """Per city/mask/scenario statistics.

    RTT statistics are left empty when availability < min_avail_pct, since a
    handful of samples does not support a median or p95.
    """
    cov = cov.copy(); lat = lat.copy()
    lat["time_utc"] = pd.to_datetime(lat["time_utc"])
    rows = []
    for (city, emin), g in cov.groupby(["city", "emin_deg"]):
        rows.append({"city": city, "emin_deg": emin, "scenario": "coverage",
                     "mean_visible": g.n_visible.mean(), "min_visible": g.n_visible.min(),
                     "p5_visible": g.n_visible.quantile(0.05),
                     "outage_pct": 100 * (g.n_visible == 0).mean(),
                     "mean_best_elev_deg": g.best_elev_deg.mean()})
    jitter_dt = pd.Timedelta(seconds=jitter_dt_s)
    for (city, emin, scen), g in lat.groupby(["city", "emin_deg", "scenario"]):
        x = g.rtt_ms.dropna()
        avail = 100 * len(x) / len(g)
        ok = len(x) and avail >= min_avail_pct
        # Jitter: std of RTT changes between valid samples exactly jitter_dt apart
        # (same cadence for every scenario; gaps in availability are not bridged).
        s = g.set_index("time_utc").rtt_ms.sort_index()
        d = (s.shift(freq=-jitter_dt).reindex(s.index) - s).dropna()
        rows.append({"city": city, "emin_deg": emin, "scenario": scen,
                     "availability_pct": avail, "n_samples": len(x),
                     "rtt_median_ms": x.median() if ok else np.nan,
                     "rtt_p95_ms": x.quantile(0.95) if ok else np.nan,
                     "rtt_jitter_ms": d.std() if ok and len(d) > 2 else np.nan})
    for city in city_names:
        rtt = 2 * A.fiber_route_ms(C.CITIES[city], C.TARGET, kappa, via=hub)
        rows.append({"city": city, "scenario": "S4_terrestrial", "availability_pct": 100.0,
                     "rtt_median_ms": rtt, "rtt_p95_ms": rtt})
    return pd.DataFrame(rows)


def make_figures(cov, lat, city_names, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    for emin in sorted(cov.emin_deg.unique()):
        d = cov[cov.emin_deg == emin]
        fig, ax = plt.subplots(figsize=(8, 4))
        ax.boxplot([d[d.city == c].n_visible for c in city_names])
        ax.set_xticks(range(1, len(city_names) + 1), city_names)
        ax.set_ylabel("Visible satellites")
        ax.set_title(f"Visible satellites, minimum elevation {emin:g}°")
        ax.tick_params(axis="x", rotation=30)
        fig.tight_layout(); fig.savefig(out / f"visible_sats_e{emin:g}.png", dpi=200); plt.close(fig)

        d = lat[lat.emin_deg == emin]
        scens = sorted(s for s in d.scenario.unique() if not s.startswith("G_"))
        fig, axes = plt.subplots(1, len(scens), figsize=(5 * len(scens), 4), sharey=True, squeeze=False)
        for ax, scen in zip(axes[0], scens):
            for c in city_names:
                x = np.sort(d[(d.scenario == scen) & (d.city == c)].rtt_ms.dropna())
                if len(x):
                    ax.plot(x, np.arange(1, len(x) + 1) / len(x), label=c)
            ax.set_title(scen); ax.set_xlabel("RTT to Frankfurt [ms]"); ax.grid(alpha=.3)
        axes[0][0].set_ylabel("CDF"); axes[0][-1].legend(fontsize=7)
        fig.tight_layout(); fig.savefig(out / f"rtt_cdf_e{emin:g}.png", dpi=200); plt.close(fig)


if __name__ == "__main__":
    main()

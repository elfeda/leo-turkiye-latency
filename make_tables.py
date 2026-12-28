#!/usr/bin/env python3
"""Build paper tables (LaTeX + CSV) from the summary.csv files of run_study.py.

    python make_tables.py --starlink results/starlink --oneweb results/oneweb --out results/paper

Tables
------
coverage        mean / minimum visible satellites per city and elevation mask
rtt_e<mask>     median (p95) RTT to Frankfurt per city and scenario at one mask
availability    availability of the bent-pipe scenarios where it is below 100 %
s1_minus_s2     median RTT difference, domestic minus foreign gateway
Cells whose availability is below the run's --min-avail threshold are shown as a dash.
"""
from __future__ import annotations

import argparse
import json
import re
import pathlib

import numpy as np
import pandas as pd

from leo_tr import config as C

CITY_ORDER = list(C.CITIES)  # west to east, as in config.py
DASH = "--"


def load(path: pathlib.Path):
    s = pd.read_csv(path / "summary.csv")
    meta = json.loads((path / "run_meta.json").read_text())
    return s, meta


def fmt(x, nd=1):
    return DASH if pd.isna(x) else f"{x:.{nd}f}"


def tex_caption(t: str) -> str:
    """Escape bare % and write units in LaTeX form."""
    t = re.sub(r"(?<!\\)%", r"\\%", t)
    t = t.replace("_", r"\_").replace("->", r"$\rightarrow$")
    return t.replace(" deg", r"$^\circ$").replace("kappa", r"$\kappa$")


def to_latex(df: pd.DataFrame, caption: str, label: str, colspec: str | None = None,
             header: list[str] | None = None) -> str:
    """Minimal booktabs table without the jinja2 dependency of DataFrame.to_latex."""
    cols = header or [str(c) for c in df.columns]
    # Left-align text columns (every cell starts with a letter), right-align numbers.
    colspec = colspec or "".join(
        "l" if df[c].astype(str).str.match(r"[A-Za-z]").all() else "r" for c in df.columns)
    esc = lambda t: str(t).replace("%", r"\%").replace("_", r"\_")
    wide = len(cols) > 7  # scale wide tables to the text width (needs graphicx)
    lines = [r"\begin{table}[!htbp]", r"\centering", r"\small", rf"\caption{{{tex_caption(caption)}}}",
             rf"\label{{{label}}}"] + ([r"\resizebox{\linewidth}{!}{%"] if wide else []) + [
             rf"\begin{{tabular}}{{{colspec}}}", r"\toprule",
             " & ".join(esc(c) for c in cols) + r" \\", r"\midrule"]
    lines += [" & ".join(esc(v) for v in row) + r" \\" for row in df.astype(str).values]
    lines += [r"\bottomrule", r"\end{tabular}"] + (["}"] if wide else []) + [r"\end{table}", ""]
    return "\n".join(lines)


def write(df, out, name, caption, header=None, colspec=None):
    df.to_csv(out / f"{name}.csv", index=False)
    (out / f"{name}.tex").write_text(
        to_latex(df, caption, f"tab:{name}", colspec=colspec, header=header), encoding="utf-8")


def coverage_table(sl, ow, masks):
    rows = []
    for city in CITY_ORDER:
        row = {"City": city}
        for tag, s in (("SL", sl), ("OW", ow)):
            c = s[(s.scenario == "coverage") & (s.city == city)].set_index("emin_deg")
            for m in masks:
                row[f"{tag} mean {m:g}"] = fmt(c.loc[m, "mean_visible"])
            row[f"{tag} min {masks[-1]:g}"] = f"{c.loc[masks[-1], 'min_visible']:.0f}"
            row[f"{tag} outage"] = fmt(c["outage_pct"].max(), 2)
        rows.append(row)
    return pd.DataFrame(rows)


def rtt_table(sl, ow, mask):
    spec = [("SL S1", sl, "S1_domestic_gw"), ("SL S2", sl, "S2_foreign_gw"),
            ("SL S3 (ISL)", sl, "S3_isl"), ("OW S1", ow, "S1_domestic_gw"),
            ("OW S2", ow, "S2_foreign_gw")]
    rows = []
    for city in CITY_ORDER:
        row = {"City": city}
        for col, s, scen in spec:
            r = s[(s.city == city) & (s.emin_deg == mask) & (s.scenario == scen)]
            if r.empty or pd.isna(r.rtt_median_ms.iloc[0]):
                row[col] = DASH
            else:
                r = r.iloc[0]
                mark = r"$^\dagger$" if r.availability_pct < 99.95 else ""
                row[col] = f"{r.rtt_median_ms:.1f} ({r.rtt_p95_ms:.1f}){mark}"
        t = sl[(sl.city == city) & (sl.scenario == "S4_terrestrial")].rtt_median_ms.iloc[0]
        row["S4 fiber"] = fmt(t)
        rows.append(row)
    return pd.DataFrame(rows)


def availability_table(sl, ow, masks):
    rows = []
    for tag, s in (("Starlink", sl), ("OneWeb", ow)):
        b = s[s.scenario.isin(["S1_domestic_gw", "S2_foreign_gw"])]
        for city in CITY_ORDER:
            for scen in ("S1_domestic_gw", "S2_foreign_gw"):
                v = b[(b.city == city) & (b.scenario == scen)].set_index("emin_deg").availability_pct
                if (v.reindex(masks) >= 99.95).all():
                    continue
                rows.append({"Constellation": tag, "City": city, "Scenario": scen[:2],
                             **{f"{m:g} deg": fmt(v.get(m, np.nan)) for m in masks}})
    return pd.DataFrame(rows)


def diff_table(sl, ow, masks):
    rows = []
    for city in CITY_ORDER:
        row = {"City": city}
        for tag, s in (("SL", sl), ("OW", ow)):
            for m in masks:
                p = s[(s.city == city) & (s.emin_deg == m)].set_index("scenario").rtt_median_ms
                row[f"{tag} {m:g}"] = fmt(p.get("S1_domestic_gw", np.nan) - p.get("S2_foreign_gw", np.nan))
        rows.append(row)
    return pd.DataFrame(rows)


def gateway_table(sl, ow, msl, mow, mask):
    """One row per (constellation, gateway): fiber RTT and per-city median RTT / availability."""
    from leo_tr.analysis import fiber_one_way_ms
    rows = []
    for tag, s, meta in (("Starlink", sl, msl), ("OneWeb", ow, mow)):
        for scen in (k for k in meta["bentpipe_scenarios"] if k.startswith("G_")):
            g = scen[2:]
            fib = meta.get("fiber_rtt_ms", {}).get(g)
            if fib is None:  # results from older runs: direct gateway -> target fiber
                fib = 2 * fiber_one_way_ms(tuple(meta["gateways"][g]), tuple(meta["target"]),
                                           meta["kappa"])
            row = {"Constellation": tag, "Gateway": g, "Fiber RTT": fmt(fib)}
            for city in CITY_ORDER:
                r = s[(s.city == city) & (s.emin_deg == mask) & (s.scenario == scen)].iloc[0]
                row[city] = (DASH if pd.isna(r.rtt_median_ms) else f"{r.rtt_median_ms:.1f}") + (
                    "" if r.availability_pct >= 99.95 else
                    f" [{r.availability_pct:.1f}]")  # same precision as the availability table
            rows.append(row)
    return pd.DataFrame(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--starlink", type=pathlib.Path, default=pathlib.Path("results/starlink"))
    p.add_argument("--oneweb", type=pathlib.Path, default=pathlib.Path("results/oneweb"))
    p.add_argument("--out", type=pathlib.Path, default=pathlib.Path("results/paper"))
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    sl, msl = load(a.starlink)
    ow, mow = load(a.oneweb)
    masks = sorted(sl[sl.scenario == "coverage"].emin_deg.unique())
    ctx = (f"Starlink: {msl['n_satellites']} satellites, OneWeb: {mow['n_satellites']} satellites; "
           f"{msl['hours']:g} h at {msl['step_s']:g} s steps")

    write(coverage_table(sl, ow, masks), a.out, "coverage",
          f"Visible satellites per city (SL: Starlink, OW: OneWeb) for minimum elevation masks "
          f"of {', '.join(f'{m:g}' for m in masks)} deg, and coverage outage [%] over all masks. {ctx}.")
    for m in masks:
        write(rtt_table(sl, ow, m), a.out, f"rtt_e{m:g}",
              f"Median (p95) round-trip propagation delay [ms] to Frankfurt, minimum user elevation "
              f"{m:g} deg, gateway elevation {msl['gw_min_elev_deg']:g} deg, kappa = {msl['kappa']:g}. "
              rf"$\dagger$: availability below 100\% (see Table~\ref{{tab:availability}}); "
              f"{DASH}: availability below {msl.get('min_avail_pct', 10):g}%. "
              "Queuing, processing and scheduling delays are not included.")
    write(availability_table(sl, ow, masks), a.out, "availability",
          "Bent-pipe availability [%] (a satellite visible to both user and gateway) "
          "where it falls below 100%; all other city/scenario/mask combinations are 100%.")
    sets = (f"S1: best of {', '.join(msl['bentpipe_scenarios']['S1_domestic_gw'])}; "
            f"S2: best of {', '.join(msl['bentpipe_scenarios']['S2_foreign_gw'])} (Starlink) and "
            f"{', '.join(mow['bentpipe_scenarios']['S2_foreign_gw'])} (OneWeb)")
    write(diff_table(sl, ow, masks), a.out, "s1_minus_s2",
          "Median RTT difference [ms] between the domestic (S1) and foreign (S2) gateway "
          f"scenarios per elevation mask ({sets}); positive values mean the foreign gateway is faster.")
    for m in masks:
        write(gateway_table(sl, ow, msl, mow, m), a.out, f"gateways_e{m:g}",
              f"Gateway-location sensitivity at minimum user elevation {m:g} deg: median RTT [ms] "
              "when each gateway is used alone; [x]: availability x% where below 100%, "
              f"{DASH}: availability below the reporting threshold. Fiber backhaul: "
              f"{msl.get('fiber_backhaul', 'gateway -> target, kappa x great circle')}, "
              f"kappa = {msl['kappa']:g}.")
    for f in sorted(a.out.glob("*.csv")):
        print(f"--- {f.name}\n{pd.read_csv(f).to_string(index=False)}")


if __name__ == "__main__":
    main()

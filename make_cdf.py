#!/usr/bin/env python3
"""RTT CDF figure per constellation; curves with availability below --min-avail are omitted.

    python make_cdf.py results/starlink results/paper/rtt_cdf_starlink_e25 --emin 25
"""
import argparse, json, pathlib
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
plt.rcParams.update({"font.size": 12, "axes.titlesize": 13, "axes.labelsize": 12, "legend.fontsize": 11})
from leo_tr import config as C

TITLES = {"S1_domestic_gw": "S1: domestic gateway", "S2_foreign_gw": "S2: foreign gateway",
          "S3_isl": "S3: ISL"}
p = argparse.ArgumentParser(); p.add_argument("run", type=pathlib.Path); p.add_argument("out")
p.add_argument("--emin", type=float, default=25.0); p.add_argument("--label", default="")
a = p.parse_args()
meta = json.loads((a.run / "run_meta.json").read_text())
thr = meta.get("min_avail_pct", 10.0)
lat = pd.read_csv(a.run / "latency_timeseries.csv.gz")
summ = pd.read_csv(a.run / "summary.csv")
d = lat[lat.emin_deg == a.emin]
scens = [s for s in TITLES if s in d.scenario.unique()]
cities = list(C.CITIES); cmap = plt.get_cmap("tab10")
fig, axes = plt.subplots(1, len(scens), figsize=(4.4 * len(scens), 3.9), sharey=True, squeeze=False)
omitted = {}
for ax, s in zip(axes[0], scens):
    for i, c in enumerate(cities):
        av = summ[(summ.city == c) & (summ.emin_deg == a.emin) & (summ.scenario == s)].availability_pct.iloc[0]
        if av < thr:
            omitted.setdefault(s, []).append(f"{c} ({av:.1f}%)"); continue
        x = np.sort(d[(d.scenario == s) & (d.city == c)].rtt_ms.dropna())
        ax.plot(x, np.arange(1, len(x) + 1) / len(x), color=cmap(i), lw=1.3, label=c)
    ax.set_title(TITLES[s], ); ax.set_xlabel(f"RTT to {meta.get('target_name', 'Frankfurt')} [ms]")
    ax.grid(alpha=.3)
    if s in omitted:
        ax.text(0.66, 0.5, "Not shown (<%g%% avail.):\n" % thr + "\n".join(omitted[s]),
                transform=ax.transAxes, ha="center", va="center", fontsize=10, color="#555")
axes[0][0].set_ylabel("CDF")
h, l = axes[0][0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=8 if len(scens) > 2 else 4, frameon=False, bbox_to_anchor=(0.5, -0.01))
if a.label: fig.suptitle(a.label, fontsize=13, y=0.99)
fig.tight_layout(rect=(0, 0.07 if len(scens) > 2 else 0.13, 1, 0.94 if a.label else 1))
for ext in ("png", "tif"):
    fig.savefig(f"{a.out}.{ext}", dpi=300, **({"pil_kwargs": {"compression": "tiff_lzw"}} if ext == "tif" else {}))
print(a.out, omitted)

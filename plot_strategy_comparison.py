#!/usr/bin/env python3
"""Plot comparative metrics for Dyna-STN dynamic binding strategies S1-S5."""
import csv
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SUMMARY_CSV = "strategy_comparison.csv"
SLOTS_CSV   = "strategy_slots.csv"
OUT_PNG     = "strategy_comparison.png"

COLORS = {
    "S1_GreedyNearest":    "#4C72B0",
    "S2_HysteresisTTT":    "#DD8452",
    "S3_PredictiveMaxRST": "#55A868",
    "S4_LinkQualityOSPF":  "#8172B3",
    "S5_OptimalHungarian": "#C44E52",
}
LABELS = {
    "S1_GreedyNearest":    "S1 Greedy-Nearest",
    "S2_HysteresisTTT":    "S2 Hysteresis/TTT",
    "S3_PredictiveMaxRST": "S3 Predictive Max-RST",
    "S4_LinkQualityOSPF":  "S4 Link-Quality / OSPF",
    "S5_OptimalHungarian": "S5 Optimal Hungarian",
}
SHORT_TICKS = [
    "S1\nGreedy",
    "S2\nHyst/TTT",
    "S3\nMax-RST",
    "S4\nLQ/OSPF",
    "S5\nHungarian",
]
ORDER = [
    "S1_GreedyNearest",
    "S2_HysteresisTTT",
    "S3_PredictiveMaxRST",
    "S4_LinkQualityOSPF",
    "S5_OptimalHungarian",
]

with open(SUMMARY_CSV, newline="") as f:
    summary_rows = list(csv.DictReader(f))

by_scen = defaultdict(dict)
for r in summary_rows:
    by_scen[r["scenario"]][r["strategy"]] = r

with open(SLOTS_CSV, newline="") as f:
    slot_rows = list(csv.DictReader(f))

series = defaultdict(lambda: defaultdict(list))
for r in slot_rows:
    key = (r["scenario"], r["strategy"])
    series[key]["time_s"].append(float(r["time_s"]))
    series[key]["migrations"].append(int(r["migrations"]))
    series[key]["slotDown_s"].append(float(r["slotDown_s"]))
    series[key]["ctrlKB"].append(float(r["ctrlBytes"]) / 1024.0)
    series[key]["converge_ms"].append(float(r["converge_ms"]))
    series[key]["outOfVis"].append(int(r["outOfVis"]))

fig, axes = plt.subplots(2, 3, figsize=(17.5, 9.4), constrained_layout=True)
fig.suptitle(
    "Dyna-STN Binding Strategies Comparison: S1–S5 (Full Orbit, T = 6900 s, Iridium 6x11)",
    fontsize=13.5, fontweight="bold"
)

free = by_scen["FullOrbit_DT60_Free3D"]
same = by_scen["FullOrbit_DT30_SamePlane"]
x = np.arange(len(ORDER))
w = 0.37

def bar_compare(ax, metric, ylabel, title, fmt="{:.0f}"):
    v_same = [float(same[s][metric]) for s in ORDER]
    v_free = [float(free[s][metric]) for s in ORDER]
    b1 = ax.bar(x - w / 2, v_same, w, label="Same-Plane (DT=30s)", color="#5B8DB8", edgecolor="white")
    b2 = ax.bar(x + w / 2, v_free, w, label="Free 3D (DT=60s)", color="#E07B53", edgecolor="white")
    ax.set_xticks(x)
    ax.set_xticklabels(SHORT_TICKS, fontsize=8.8)
    ax.set_ylabel(ylabel, fontsize=9.5)
    ax.set_title(title, fontsize=10.5, fontweight="bold")
    ax.grid(axis="y", alpha=0.3)
    ymax = max(v_same + v_free) * 1.22 if max(v_same + v_free) > 0 else 1.0
    ax.set_ylim(0, ymax)
    for bar in list(b1) + list(b2):
        h = bar.get_height()
        ax.text(bar.get_x() + bar.get_width() / 2, h + ymax * 0.018,
                fmt.format(h), ha="center", va="bottom", fontsize=7.6)
    ax.legend(fontsize=8.0, frameon=True)

# Row 1: core thesis metrics across both regimes
bar_compare(axes[0, 0], "migrations",  "Migrations (count)",    "Total Service Migrations",    "{:.0f}")
bar_compare(axes[0, 1], "totalDown_s", "Downtime (s)",          "Cumulative Service Downtime", "{:.2f}")
bar_compare(axes[0, 2], "totalCtrlKB", "Control Traffic (KB)",  "Cumulative Control Overhead", "{:.0f}")

# Row 2 Left: Mean OSPF convergence time
bar_compare(axes[1, 0], "meanConv_ms", "Convergence Time (ms)", "Mean OSPF Convergence Time",  "{:.1f}")

# Row 2 Middle: Cumulative migrations over orbit in Free 3D regime
ax = axes[1, 1]
for st in ORDER:
    d = series[("FullOrbit_DT60_Free3D", st)]
    t_min = np.array(d["time_s"]) / 60.0
    cum_mig = np.cumsum(d["migrations"])
    ls = "--" if st == "S5_OptimalHungarian" else "-"
    ax.plot(t_min, cum_mig, label=LABELS[st], color=COLORS[st], linewidth=2.1, linestyle=ls)
ax.set_title("Cumulative Migrations Over Orbit (Free 3D)", fontsize=10.5, fontweight="bold")
ax.set_xlabel("Orbital Time (min)", fontsize=9.5)
ax.set_ylabel("Cumulative Migrations", fontsize=9.5)
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8.0, frameon=True)

# Row 2 Right: Cumulative control traffic over orbit in Free 3D regime
ax = axes[1, 2]
for st in ORDER:
    d = series[("FullOrbit_DT60_Free3D", st)]
    t_min = np.array(d["time_s"]) / 60.0
    cum_kb = np.cumsum(d["ctrlKB"])
    ls = "--" if st == "S5_OptimalHungarian" else "-"
    ax.plot(t_min, cum_kb, label=LABELS[st], color=COLORS[st], linewidth=2.1, linestyle=ls)
ax.set_title("Cumulative Control Traffic Over Orbit (Free 3D)", fontsize=10.5, fontweight="bold")
ax.set_xlabel("Orbital Time (min)", fontsize=9.5)
ax.set_ylabel("Cumulative Control Traffic (KB)", fontsize=9.5)
ax.grid(True, alpha=0.3)
ax.legend(fontsize=8.0, frameon=True)

plt.savefig(OUT_PNG, dpi=150, bbox_inches="tight")
print(f"Saved {OUT_PNG}")

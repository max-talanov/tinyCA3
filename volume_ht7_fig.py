"""Figure V1 of reports/VOLUME_TRANSMISSION_AND_5HT7_2026-12-18.md: the 8-h weights of the three reaches.

Compares the pattern reach (baseline), the volume reach (run_pilot.py --volume) and the volume reach with both
5-HT receptors (--ht-girk 6e-5 --ht7-ih 5). Reads the three class_stats*.json written by class_stats.py and writes
results/layout_B/fig_volume_ht7_comparison.png.
Usage: TINYCA3_LAYOUT=B .venv/bin/python volume_ht7_fig.py
"""
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from circuit import RESULTS
from palette import C1, CTRL, DA, MIXW, MODU

# palette.py: the baseline reaches only the two modulated patterns, so grey. Under volume DA and 5-HT both
# reach every cell, which is a combination, so lilac: lighter without the receptors, darker with them.
CONDS = [("pattern reach\n(baseline)", "", CTRL),
         ("volume reach", "_vol", MIXW),
         ("volume + 5-HT1A + 5-HT7", "_vol_girk_ht7", MODU)]
LS_COND = {"": "-", "_vol": (0, (5, 2)), "_vol_girk_ht7": (0, (1, 1.2))}
CLASSES = ["X", "+", "X→+", "+→X", "=", "‖", "=→‖", "‖→=", "none"]
LABEL = {"X": "X\n(DA)", "+": "+\n(5-HT)", "X→+": "X→+", "+→X": "+→X",
         "=": "=\n(twin of X)", "‖": "‖\n(twin of +)", "=→‖": "=→‖", "‖→=": "‖→=", "none": "never\nco-pres."}
T_H = [0.5, 1.0, 2.0, 4.0, 8.0]

data = {}
for lbl, tag, _ in CONDS:
    d = json.load(open(RESULTS / f"class_stats{tag}.json"))["10 min + trigger"]["classes"]
    data[lbl] = d

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4), gridspec_kw={"width_ratios": [1.45, 1]})
plt.rcParams.update({"font.size": 8})

# (a) 8-h weight per class, three conditions
x = np.arange(len(CLASSES))
w = 0.27
for i, (lbl, tag, col) in enumerate(CONDS):
    m = [data[lbl][k]["mean_8h"] for k in CLASSES]
    lo = [data[lbl][k]["mean_8h"] - data[lbl][k]["min_8h"] for k in CLASSES]
    hi = [data[lbl][k]["max_8h"] - data[lbl][k]["mean_8h"] for k in CLASSES]
    ax.bar(x + (i - 1) * w, m, w, yerr=[lo, hi], color=col, capsize=2,
           error_kw=dict(lw=0.7), label=lbl)
ax.axhline(1.0, color="k", lw=0.7, ls=":")
ax.set_xticks(x)
ax.set_xticklabels([LABEL[k] for k in CLASSES], fontsize=7)
ax.set_ylabel("W at 8 h  (mean of 5 seeds, bars = range)")
ax.set_title("(a) Volume transmission lets the former controls capture,\nbut the tagged classes still end higher",
             fontsize=9, loc="left")
ax.legend(fontsize=7.5, frameon=False)
ax.set_ylim(0.95, 1.72)

# (b) time course, modulated class X against its twin =
for lbl, tag, _ in CONDS:
    for k, col in (("X", DA), ("=", C1)):
        y = [data[lbl][k]["mean_at_h"][str(h)] for h in T_H]
        ax2.plot(T_H, y, ls=LS_COND[tag], color=col, marker="o", ms=3,
                 lw=2.0 if k == "=" else 1.5, zorder=4 if k == "=" else 2,
                 label=f"{k}, {lbl.splitlines()[0]}")
ax2.axhline(1.0, color="k", lw=0.7, ls=":")
ax2.set_xlabel("time (h)")
ax2.set_ylabel("W")
ax2.set_title("(b) X (DA, orange-red) against its twin = (control, grey); line style is the reach",
              fontsize=9, loc="left")
ax2.legend(fontsize=6.5, frameon=False, ncol=1)

for a in (ax, ax2):
    a.spines["top"].set_visible(False)
    a.spines["right"].set_visible(False)
fig.tight_layout()
out = RESULTS / "fig_volume_ht7_comparison.png"
fig.savefig(out, dpi=170)
print("saved", out)

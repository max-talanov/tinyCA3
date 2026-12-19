"""Figure W2 of reports/VOLUME_TRANSMISSION_AND_5HT7_2026-12-18.md: the two 5-HT receptors under a weak drive.

(a) tag of X→+ at the end of encoding against the mossy-fibre scale onto the + cells, for the four receptor
    combinations (none, 5-HT1A only, 5-HT7 only, both), volume reach, seed 1
    (results/layout_B/weak_drive_sweep_vol.json, weak_drive_sweep.py --volume);
(b) W at 8 h of X→+ at scale 0.05, one line per seed, same four combinations
    (results/layout_B/seeds/*_mf0.05_vol{,_girk,_ht7,_girk_ht7}.pkl);
(c) the paired change at 8 h against no receptors, per synapse class, mean of 5 seeds.
Writes results/layout_B/fig_weak_drive_vol.png and results/layout_B/weak_drive_vol_8h.json.
Usage: TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python weak_drive_vol_fig.py
"""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from circuit import ROOT  # noqa: E402
from class_stats import SEEDS, final_weight, load  # noqa: E402
from palette import CTRL, HT_1A, HT_7, HT_BOTH  # noqa: E402

RES = ROOT / "results" / "layout_B"
# palette.py: both receptors are 5-HT, so both are blue (5-HT1A dark, 5-HT7 light); the pair together is a
# combination, so lilac; no receptor is the control, so grey.
COMBOS = [("none", "_vol", False, False, CTRL),
          ("5-HT1A only", "_vol_girk", True, False, HT_1A),
          ("5-HT7 only", "_vol_ht7", False, True, HT_7),
          ("both", "_vol_girk_ht7", True, True, HT_BOTH)]
CLASSES = ["X", "+", "X→+", "+→X", "=", "‖"]
SCALE = 0.05

sweep = json.loads((RES / "weak_drive_sweep_vol.json").read_text())
w8 = {lbl: {k: np.array([final_weight(load(s, f"_mod10_gate30_mf{SCALE:g}{sfx}"))[k] for s in SEEDS])
            for k in CLASSES} for lbl, sfx, _, _, _ in COMBOS}

fig, axes = plt.subplots(1, 3, figsize=(12.6, 3.9))
plt.rcParams.update({"font.size": 8})
ax, ax2, ax3 = axes

# (a) tag of X→+ against drive scale
for lbl, _, g_on, h_on, col in COMBOS[1:] + COMBOS[:1]:      # control last: on top, not buried
    pts = sorted([(r["scale"], r["Tt"]["X→+"]) for r in sweep
                  if r["reach"] == "volume" and (r["g"] > 0) == g_on and (r["ht7"] > 0) == h_on])
    ctrl = lbl == "none"
    ax.plot([p[0] for p in pts], [p[1] for p in pts], "-o", ms=4.5 if ctrl else 3.5,
            lw=2.2 if ctrl else 1.4, color=col, label=lbl, zorder=5 if ctrl else 2)
ax.axvline(SCALE, color="k", lw=0.7, ls=":")
ax.set_xscale("log")
ax.set_xlabel("mossy-fibre scale onto the + cells")
ax.set_ylabel("tag of X→+ at the end of encoding")
ax.set_title("(a) The receptors only act at the weakest drive", fontsize=9, loc="left")
ax.legend(fontsize=7, frameon=False)

# (b) W at 8 h of X→+, one line per seed
x = np.arange(len(COMBOS))
for i, s in enumerate(SEEDS):
    ax2.plot(x, [w8[lbl]["X→+"][i] for lbl, *_ in COMBOS], "-o", ms=3.0, lw=0.9,
             color=str(0.34 + 0.085 * i), label=f"seed {s}", zorder=2)  # seeds carry no modulator meaning
mean = [w8[lbl]["X→+"].mean() for lbl, *_ in COMBOS]
ax2.plot(x, mean, "-", lw=2.2, color="k", label="mean", zorder=4)
ax2.scatter(x, mean, s=70, marker="s", zorder=5, edgecolor="k", linewidth=0.8,
            c=[c for *_, c in COMBOS])
ax2.set_xticks(x)
ax2.set_xticklabels([lbl for lbl, *_ in COMBOS], rotation=20, ha="right", fontsize=7)
ax2.set_ylabel("W of X→+ at 8 h")
ax2.set_title(f"(b) X→+ at scale {SCALE:g}: 5-HT7 undoes the 5-HT1A loss", fontsize=9, loc="left")
ax2.legend(fontsize=6.5, frameon=False, ncol=2)

# (c) paired change against no receptors
w = 0.26
for i, (lbl, _, _, _, col) in enumerate(COMBOS[1:]):
    d = [(w8[lbl][k] - w8["none"][k]).mean() for k in CLASSES]
    ax3.bar(np.arange(len(CLASSES)) + (i - 1) * w, d, w, color=col, label=lbl)
ax3.axhline(0, color="k", lw=0.8)
ax3.set_xticks(np.arange(len(CLASSES)))
ax3.set_xticklabels(CLASSES, fontsize=8)
ax3.set_ylabel("change in W at 8 h vs no receptors")
ax3.set_title("(c) Paired change, mean of 5 seeds", fontsize=9, loc="left")
ax3.legend(fontsize=7, frameon=False)

for a in axes:
    a.spines["top"].set_visible(False)
    a.spines["right"].set_visible(False)
fig.tight_layout()
fig.savefig(RES / "fig_weak_drive_vol.png", dpi=170)
out = {lbl: {k: dict(mean=round(float(v.mean()), 4), per_seed=[round(float(x), 4) for x in v])
             for k, v in d.items()} for lbl, d in w8.items()}
(RES / "weak_drive_vol_8h.json").write_text(json.dumps(out, indent=1, ensure_ascii=False))
print("saved", RES / "fig_weak_drive_vol.png", RES / "weak_drive_vol_8h.json")

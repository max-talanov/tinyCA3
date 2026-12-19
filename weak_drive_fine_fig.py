"""Figure W3 of reports/VOLUME_TRANSMISSION_AND_5HT7_2026-12-18.md: where the two 5-HT receptors stop adding.

The 8 h runs at scale 0.05 showed 5-HT1A and 5-HT7 combining to less than the sum of their single effects, while
at 0.1 and above neither receptor does anything (2.6). This figure fills in the stretch between the two, from the
encoding-only grid (weak_drive_sweep.py --fine: volume reach, drive 0.05 to 0.10, five seeds). Five seeds and
not one, because at this drive the + cells sit near spike threshold and a single seed's tag jumps between drives
by as much as the receptor effects themselves.

(a) tag of X→+ at the end of encoding against the mossy-fibre scale onto the + cells, four receptor
    combinations, mean of five seeds with the standard error;
(b) the paired change against no receptors (same seed), so the single effects and the sum they would make if
    they added can be read against the measured pair;
(c) the interaction (both - none) - (5-HT1A - none) - (5-HT7 - none), paired per seed: zero where the receptors
    add, away from zero where they overlap, with the number of seeds sharing the mean's sign.
Writes results/layout_B/fig_weak_drive_fine[_all].png and the matching weak_drive_fine[_all].json.
Usage: TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python weak_drive_fine_fig.py [--all]
"""
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from circuit import ROOT  # noqa: E402
from palette import CTRL, HT_1A, HT_7, HT_BOTH  # noqa: E402

RES = ROOT / "results" / "layout_B"
# palette.py: both receptors are 5-HT, so both are blue (5-HT1A dark, 5-HT7 light); the pair of them
# together is a combination, so lilac; no receptor is the control, so grey.
COMBOS = [("none", False, False, CTRL),
          ("5-HT1A only", True, False, HT_1A),
          ("5-HT7 only", False, True, HT_7),
          ("both", True, True, HT_BOTH)]
CLS = "X→+"

# Default: the fine grid alone (0.05-0.10). --all also reads the downward grid (0.02-0.05) and draws the
# joined range; the two share a run cache and overlap at 0.05, so that column is one set of runs under both
# names and is de-duplicated here on the full parameter tuple.
rows = json.loads((RES / "weak_drive_sweep_fine.json").read_text())
TAG = ""
if "--all" in sys.argv:
    TAG = "_all"
    seen = {(r["scale"], r["g"], r["ht7"], r["seed"]) for r in rows}
    for r in json.loads((RES / "weak_drive_sweep_down.json").read_text()):
        if (r["scale"], r["g"], r["ht7"], r["seed"]) not in seen:
            rows.append(r)
SCALES = sorted({r["scale"] for r in rows})
SEEDS = sorted({r["seed"] for r in rows})


def tags(g_on, h_on, cls=CLS):
    """Tag of one receptor combination as a (scale, seed) array."""
    out = np.full((len(SCALES), len(SEEDS)), np.nan)
    for r in rows:
        if (r["g"] > 0) == g_on and (r["ht7"] > 0) == h_on:
            out[SCALES.index(r["scale"]), SEEDS.index(r["seed"])] = r["Tt"][cls]
    return out


t = {lbl: tags(g, h7) for lbl, g, h7, _ in COMBOS}
d = {k: t[k] - t["none"] for k in ("5-HT1A only", "5-HT7 only", "both")}      # paired, same seed
d["sum"] = d["5-HT1A only"] + d["5-HT7 only"]
inter = d["both"] - d["5-HT1A only"] - d["5-HT7 only"]


def ms(a):
    """Mean and standard error over seeds."""
    return a.mean(1), a.std(1, ddof=1) / np.sqrt(a.shape[1])


x = np.array(SCALES)
fig, (ax, ax2, ax3) = plt.subplots(1, 3, figsize=(12.6, 3.9))
plt.rcParams.update({"font.size": 8})

# (a) the four tag curves
for lbl, _, _, col in COMBOS[1:] + COMBOS[:1]:      # control last: on top, not buried
    m, e = ms(t[lbl])
    ctrl = lbl == "none"
    ax.errorbar(x, m, yerr=e, fmt="-o", ms=4.5 if ctrl else 3.5, lw=2.2 if ctrl else 1.4,
                capsize=2.5, color=col, label=lbl, zorder=5 if ctrl else 2)
ax.set_xlabel("mossy-fibre scale onto the + cells")
ax.set_ylabel(f"tag of {CLS} at the end of encoding")
ax.set_title(f"(a) Tag across the weak-drive stretch ({len(SEEDS)} seeds)", fontsize=9, loc="left")
ax.legend(fontsize=7, frameon=False)

# (b) the single effects and the sum they would make, against the measured pair
ax2.axhline(0, color="k", lw=0.7)
# "sum" is arithmetic, not a condition that was run, so it carries no modulator colour: black dashed.
for key, col, style in (("5-HT1A only", HT_1A, "-o"), ("5-HT7 only", HT_7, "-o"),
                        ("sum", "k", "--"), ("both", HT_BOTH, "-s")):
    m, e = ms(d[key])
    lbl = "sum of the two" if key == "sum" else "both, measured" if key == "both" else key
    ax2.errorbar(x, m, yerr=e, fmt=style, ms=4.5 if key == "both" else 3.5,
                 lw=2.0 if key == "both" else 1.4, capsize=2.5, color=col, label=lbl)
ax2.set_xlabel("mossy-fibre scale onto the + cells")
ax2.set_ylabel(f"paired change in tag of {CLS}")
ax2.set_title("(b) Measured pair against the additive prediction", fontsize=9, loc="left")
ax2.legend(fontsize=7, frameon=False)

# (c) the interaction, with how many seeds share the mean's sign
m, e = ms(inter)
same = [int(np.sum(np.sign(inter[i]) == np.sign(m[i]))) for i in range(len(SCALES))]
ax3.axhline(0, color="k", lw=0.7)
ax3.errorbar(x, m, yerr=e, fmt="-o", ms=4.5, lw=1.8, capsize=3, color=HT_BOTH)
for xi, mi, ei, k in zip(x, m, e, same):
    ax3.annotate(f"{k}/{len(SEEDS)}", (xi, mi + np.sign(mi or 1) * (ei + 0.004)),
                 ha="center", fontsize=6.5, color=HT_BOTH)
ax3.set_xlabel("mossy-fibre scale onto the + cells")
ax3.set_ylabel("interaction in tag of X→+")
ax3.set_title("(c) Where the receptors stop adding", fontsize=9, loc="left")

for a in (ax, ax2, ax3):
    a.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(RES / f"fig_weak_drive_fine{TAG}.png", dpi=170)

out = {"class": CLS, "reach": "volume", "seeds": SEEDS, "scale": SCALES,
       "tag_mean": {lbl: t[lbl].mean(1).tolist() for lbl, *_ in COMBOS},
       "tag_sem": {lbl: ms(t[lbl])[1].tolist() for lbl, *_ in COMBOS},
       "delta_vs_none_mean": {k: v.mean(1).tolist() for k, v in d.items()},
       "delta_vs_none_sem": {k: ms(v)[1].tolist() for k, v in d.items()},
       "interaction_mean": m.tolist(), "interaction_sem": e.tolist(),
       "interaction_seeds_sharing_sign": same}
(RES / f"weak_drive_fine{TAG}.json").write_text(json.dumps(out, indent=1, ensure_ascii=False))
print(f"saved {RES / f'fig_weak_drive_fine{TAG}.png'}  ({len(SEEDS)} seeds, {len(SCALES)} drives)")
print(f"{'scale':<7}{'none':>8}{'1A':>10}{'7':>10}{'sum':>10}{'both':>10}{'interaction':>14}{'sign':>7}")
for i, s in enumerate(SCALES):
    print(f"{s:<7g}{t['none'][i].mean():>8.4f}{d['5-HT1A only'][i].mean():>+10.4f}"
          f"{d['5-HT7 only'][i].mean():>+10.4f}{d['sum'][i].mean():>+10.4f}"
          f"{d['both'][i].mean():>+10.4f}{m[i]:>+10.4f}+-{e[i]:<.4f}{same[i]:>4}/{len(SEEDS)}")

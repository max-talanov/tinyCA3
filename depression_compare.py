"""Weight dynamics with and without the four downscaling processes D3, D2, D5 and D6, for the STC synapses and the
control synapses (report of 2026-12-23, docs/plasticity_processes_2026-12-22.md for the numbering).

Every run is the STC condition of the main runs (run_pilot.py --mod-min 10 --gate 30), seeds 1-5, layout B. Each
process is compared with the same seeds without it; nothing else differs (same wiring, encoding, trigger subsets
and noise streams):
  D3 (selective, phase 2)   default run (suffix _ds0.2_wm1.5)          vs   --downscale 0 (no suffix)
  D2 (tonic A1R)            --downscale 0 --a1r 0.15                    vs   --downscale 0
  D6 (heterosynaptic)       --downscale 0 --d6 0.5                      vs   --downscale 0
  D5 (depotentiation)       --downscale 0 --lfs --d5                    vs   --downscale 0 --lfs   (same stimulation)
  all four                  --lfs --d5 --a1r 0.15 --d6 0.5 (D3 on)      vs   --downscale 0
Synapse groups: STC synapses = the captured classes X (DA) and + (5-HT); control synapses = = and ‖, the twin
patterns no modulator reached, and "none", synapses between cells never presented together.
W = s (1 + Tt + z): the time course from the slow log (class means), the 8 h values exact (class_stats).
Writes results/layout_B/depression_compare.json and fig_depression_compare.png.
Usage: TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python depression_compare.py
"""
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from circuit import RESULTS  # noqa: E402
from class_stats import class_weight, final_weight, load  # noqa: E402
from palette import CTRL, DA, HT  # noqa: E402

SEEDS = (1, 2, 3, 4, 5)
B = "_mod10_gate30"
COMPARISONS = (
    ("D3 replay downscaling, selective", B + "_ds0.2_wm1.5", B),
    ("D2 presynaptic A1R inhibition", B + "_a1r0.15", B),
    ("D5 depotentiation (LFS onto X at 5 min)", B + "_lfs_d5", B + "_lfs"),
    ("D6 heterosynaptic depression", B + "_d60.5", B),
    ("All four: D3 + D2 + D5 + D6", B + "_ds0.2_wm1.5_a1r0.15_lfs_d5_d60.5", B),
)
STC = (("X", DA, "X (DA)"), ("+", HT, "+ (5-HT)"))
CONTROL = (("=", CTRL, "="), ("‖", "#9ca3af", "‖"), ("none", "#000000", "none"))
CAPTURED, UNCAPTURED = ("X", "+", "X→+", "+→X"), ("=", "‖", "=→‖", "‖→=")
EPOCH_SPANS = tuple((e, e + 0.5) for e in (0.5, 1.5, 3.0, 6.0))   # 20 events x 90 s from each epoch start
LFS_SPAN = ((314.0 / 3600, 344.5 / 3600),)            # 30 pulses at 1 Hz from 300 s after the 14 s encoding block
WHOLE = ((0.02, 8.0),)
# When each process acts: (label, spans, colour). D6 also acts at each pattern presentation during encoding, which
# ends 14 s into the run, before this axis begins.
ACTS = {
    "D2": ("D2: tonic, the whole run", WHOLE, "#7c3aed"),
    "D3": ("D3: at each replay event", EPOCH_SPANS, "#0f766e"),
    "D5": ("LFS + D5 at 5 min", LFS_SPAN, "#dc2626"),
    "D6": ("D6: replay events (+ encoding)", EPOCH_SPANS, "#a16207"),
}
ROW_ACTS = (("D3",), ("D2",), ("D5",), ("D6",), ("D2", "D3", "D5", "D6"))
LETTERS = "abcdefghijklmnop"
TG = np.geomspace(0.02, 8.0, 500)                    # h: from ~1 min after encoding to 8 h


def runs(suffix):
    return {sd: d for sd in SEEDS if (d := load(sd, suffix)) is not None}


def curves(rs, k):
    out = []
    for d in rs.values():
        t, w = class_weight(d)
        out.append(np.interp(TG, t, w[k]))
    return np.array(out)


def contrast(w):
    return float(np.mean([w[k] for k in CAPTURED]) - np.mean([w[k] for k in UNCAPTURED]))


def main():
    out = {}
    rows = []
    for title, on_suf, off_suf in COMPARISONS:
        on, off = runs(on_suf), runs(off_suf)
        seeds = sorted(set(on) & set(off))
        if not seeds:
            print("missing:", title)
            continue
        on, off = {s: on[s] for s in seeds}, {s: off[s] for s in seeds}
        res = dict(seeds=seeds, on=on_suf, off=off_suf, W8h={})
        for k in ("X", "+", "X→+", "+→X", "=", "‖", "=→‖", "‖→=", "none"):
            a = np.array([final_weight(off[s])[k] for s in seeds])
            b = np.array([final_weight(on[s])[k] for s in seeds])
            d = b - a
            res["W8h"][k] = dict(off=round(float(a.mean()), 4), on=round(float(b.mean()), 4),
                                 diff=round(float(d.mean()), 4), n_lower=int((d < 0).sum()), n=len(d))
        c = np.array([contrast(final_weight(on[s])) - contrast(final_weight(off[s])) for s in seeds])
        res["capture_contrast"] = dict(off=round(float(np.mean([contrast(final_weight(off[s])) for s in seeds])), 4),
                                       on=round(float(np.mean([contrast(final_weight(on[s])) for s in seeds])), 4),
                                       diff=round(float(c.mean()), 4), n_lower=int((c < 0).sum()), n=len(c))
        out[title] = res
        rows.append((title, on, off))
        print(f"\n{title}  seeds {seeds}")
        for k, v in res["W8h"].items():
            print(f"  {k:5s} off {v['off']:.3f}  on {v['on']:.3f}  diff {v['diff']:+.3f}  lower {v['n_lower']}/{v['n']}")
        print("  captured - uncaptured:", res["capture_contrast"])
    with open(RESULTS / "depression_compare.json", "w") as f:
        json.dump(out, f, indent=1, ensure_ascii=False)

    fig, axes = plt.subplots(len(rows), 2, figsize=(11.5, 2.7 * len(rows)), sharex=True, sharey=True, squeeze=False)
    for r, (title, on, off) in enumerate(rows):
        for c, group in enumerate((STC, CONTROL)):
            ax = axes[r, c]
            for k, col, lab in group:
                for rs, ls, lw, tag in ((off, (0, (3, 2)), 1.2, "without"), (on, "-", 1.8, "with")):
                    w = curves(rs, k)
                    ax.plot(TG, w.mean(0), color=col, ls=ls, lw=lw, label=f"{lab}, {tag}")
                    if tag == "with" and len(w) > 1:
                        ax.fill_between(TG, w.min(0), w.max(0), color=col, alpha=0.12, lw=0)
            ax.axhline(1.0, color="0.6", lw=0.6)
            # strips along the top: when the process of this row acts
            tr = ax.get_xaxis_transform()
            for j, key in enumerate(ROW_ACTS[r]):
                lab, spans, col = ACTS[key]
                y0 = 0.955 - 0.065 * j
                for a, b in spans:
                    b = max(b, a * 1.12)                  # keep the 30 s LFS block visible on the log axis
                    ax.add_patch(plt.Rectangle((a, y0), b - a, 0.04, transform=tr, color=col, lw=0, clip_on=False))
                    if key in ("D3", "D6"):
                        ax.axvspan(a, b, color=col, alpha=0.06, lw=0, zorder=0)
                if key == "D5":
                    ax.axvline(spans[0][0], color=col, lw=0.8, ls=":")
                if c == 1:
                    xt = 0.021 if key != "D5" else spans[0][1] * 1.25
                    if key == "D2":                       # written inside its own full-width bar
                        ax.text(xt * 1.1, y0 + 0.02, lab, transform=tr, fontsize=6.5, color="white", va="center",
                                fontweight="bold")
                    else:
                        ax.text(xt, y0 + 0.02, lab, transform=tr, fontsize=6.5, color=col, va="center",
                                bbox=dict(fc="white", ec="none", pad=0.5, alpha=0.8))
            ax.text(-0.02 if c else -0.11, 1.02, LETTERS[2 * r + c], transform=ax.transAxes, fontsize=12,
                    fontweight="bold", va="bottom")
            ax.set_xscale("log")
            ax.set_xticks([0.02, 0.1, 0.5, 1, 2, 4, 8], ["1 min", "6 min", "0.5 h", "1 h", "2 h", "4 h", "8 h"])
            if r == 0:
                ax.set_title(("STC synapses (captured: X, +)", "control synapses (=, ‖ and none)")[c], fontsize=10)
            if c == 0:
                ax.set_ylabel(f"{title}\n\nmean W", fontsize=8.5)
            if r == 0:
                ax.legend(fontsize=7, ncol=2 if c == 0 else 3, loc="lower left")
    axes[0, 0].set_ylim(0.72, 2.12)
    fig.suptitle("Weight W = s (1 + T + z) with each downscaling process (solid) and without it (dashed); 5 seeds, "
                 "band = min-max with it. Coloured strips: when the process acts", fontsize=9.5)
    fig.tight_layout(rect=(0, 0, 1, 0.975))
    fig.savefig(RESULTS / "fig_depression_compare.png", dpi=150)

    # summary: change of W at 8 h by group, each process against its own control
    fig, ax = plt.subplots(figsize=(10, 3.6))
    groups = (("X", DA), ("+", HT), ("=", CTRL), ("‖", "#9ca3af"), ("none", "#000000"))
    x = np.arange(len(out))
    wdt = 0.16
    for i, (k, col) in enumerate(groups):
        vals = [100 * (out[t]["W8h"][k]["on"] / out[t]["W8h"][k]["off"] - 1) for t in out]
        ax.bar(x + (i - 2) * wdt, vals, wdt, color=col, edgecolor="k", lw=0.4, label=k)
        for xi, t in zip(x, out):
            v = out[t]["W8h"][k]
            ax.text(xi + (i - 2) * wdt, 0.6 if vals[list(out).index(t)] >= 0 else -0.6,
                    f"{v['n_lower']}", ha="center", va="bottom" if vals[list(out).index(t)] >= 0 else "top",
                    fontsize=6.5, color="0.3")
    ax.axhline(0, color="0.5", lw=0.6)
    ax.set_xticks(x, [t.split(" (")[0].replace(" ", "\n", 1) + f"\n(Fig. 1{LETTERS[2 * i]},{LETTERS[2 * i + 1]})"
                     for i, t in enumerate(out)], fontsize=8)
    ax.set_ylabel("W at 8 h, with vs without (%)")
    ax.set_title("What each process does to the weights by 8 h (small numbers: seeds lower, of 5)", loc="left",
                 fontsize=10)
    ax.legend(fontsize=8, ncol=5)
    fig.tight_layout()
    fig.savefig(RESULTS / "fig_depression_summary.png", dpi=150)
    print("saved", RESULTS / "fig_depression_compare.png", RESULTS / "fig_depression_summary.png")


if __name__ == "__main__":
    main()

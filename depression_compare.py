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
Usage: TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python depression_compare.py [--d3on]
--d3on: D2, D5 and D6 each on top of D3 (COMPARISONS_D3ON), files with the suffix _d3on.
"""
import json
import textwrap

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from circuit import RESULTS  # noqa: E402
from class_stats import class_weight, final_weight, load  # noqa: E402
from palette import CTRL, DA, HT  # noqa: E402

SEEDS = (1, 2, 3, 4, 5)
B = "_mod10_gate30"
# (title, suffix with the process, suffix without it, processes acting in the "with" run)
COMPARISONS = (
    ("D3 replay downscaling, selective", B + "_ds0.2_wm1.5", B, ("D3",)),
    ("D2 presynaptic A1R inhibition", B + "_a1r0.15", B, ("D2",)),
    ("D5 depotentiation (LFS onto X at 5 min)", B + "_lfs_d5", B + "_lfs", ("D5",)),
    ("D6 heterosynaptic depression, η 0.5", B + "_d60.5", B, ("D6",)),
    ("D6 heterosynaptic depression, η 0.25", B + "_d60.25", B, ("D6",)),
    ("All four: D3 + D2 + D5 + D6", B + "_ds0.2_wm1.5_a1r0.15_lfs_d5_d60.5", B, ("D2", "D3", "D5", "D6")),
)
# --d3on (2026-12-24): D2, D5 and D6 each on top of D3, which acts in both runs of the row ("D3both"); D2 with c_pre
# scaled by the release factor as well (circuit.set_release_scale). The first and last rows are against no process.
D3 = B + "_ds0.2_wm1.5"
COMPARISONS_D3ON = (
    ("D3 replay downscaling, selective", D3, B, ("D3",)),
    ("D2 on top of D3 (release and c_pre x 0.85)", D3 + "_a1r0.15", D3, ("D2", "D3both")),
    ("D5 on top of D3 (LFS onto X at 5 min)", D3 + "_lfs_d5", D3 + "_lfs", ("D5", "D3both")),
    ("D6 on top of D3, η 0.5", D3 + "_d60.5", D3, ("D6", "D3both")),
    ("D6 on top of D3, η 0.25", D3 + "_d60.25", D3, ("D6", "D3both")),
    ("All four: D3 + D2 + D5 + D6", D3 + "_a1r0.15_lfs_d5_d60.5", B, ("D2", "D3", "D5", "D6")),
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
    "D2": ("D2 acts (only in the 'with' run): tonic, the whole run (encoding included)", WHOLE, "#7c3aed"),
    "D3": ("D3 acts (only in the 'with' run): after each replay event (4 epochs x 20 events)", EPOCH_SPANS, "#0f766e"),
    "D5": ("D5 acts (only in the 'with' run): LFS block onto the X cells, 5.2-5.7 min", LFS_SPAN, "#dc2626"),
    "D6": ("D6 acts (only in the 'with' run): each replay event, and each pattern at encoding (before 1 min)", EPOCH_SPANS,
           "#a16207"),
    "D3both": ("D3 acts in both runs of the row (D3-on rows): after each replay event", EPOCH_SPANS, "#5eead4"),
}
DIFF = (("X", DA), ("+", HT), ("=", CTRL), ("‖", "#9ca3af"), ("none", "#000000"))
LETTERS = "abcdefghijklmnopqrstuvwxyz"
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
    import sys
    d3on = "--d3on" in sys.argv
    tag = "_d3on" if d3on else ""
    out = {}
    rows = []
    for title, on_suf, off_suf, acts in (COMPARISONS_D3ON if d3on else COMPARISONS):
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
        rows.append((title, on, off, acts))
        print(f"\n{title}  seeds {seeds}")
        for k, v in res["W8h"].items():
            print(f"  {k:5s} off {v['off']:.3f}  on {v['on']:.3f}  diff {v['diff']:+.3f}  lower {v['n_lower']}/{v['n']}")
        print("  captured - uncaptured:", res["capture_contrast"])
    with open(RESULTS / f"depression_compare{tag}.json", "w") as f:
        json.dump(out, f, indent=1, ensure_ascii=False)

    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    fig, axes = plt.subplots(len(rows), 3, figsize=(15.5, 2.55 * len(rows) + 1.9), sharex=True, squeeze=False,
                             gridspec_kw=dict(width_ratios=(1, 1, 0.9)))
    for r, (title, on, off, acts) in enumerate(rows):
        for c in range(3):
            ax = axes[r, c]
            if c < 2:                                        # W with (solid) and without (dashed)
                for k, col, lab in (STC, CONTROL)[c]:
                    for rs, ls, lw in ((off, (0, (3, 2)), 1.2), (on, "-", 1.8)):
                        w = curves(rs, k)
                        ax.plot(TG, w.mean(0), color=col, ls=ls, lw=lw)
                        if ls == "-" and len(w) > 1:
                            ax.fill_between(TG, w.min(0), w.max(0), color=col, alpha=0.12, lw=0)
                ax.axhline(1.0, color="0.6", lw=0.6)
                ax.set_ylim(0.72, 2.0)
            else:                                            # difference, paired by seed, on this row's own scale
                for k, col in DIFF:
                    dw = curves(on, k) - curves(off, k)
                    ax.plot(TG, dw.mean(0), color=col, lw=1.6)
                    ax.fill_between(TG, dw.min(0), dw.max(0), color=col, alpha=0.12, lw=0)
                ax.axhline(0.0, color="0.4", lw=0.7)
                lo, hi = ax.get_ylim()
                ax.set_ylim(lo, hi + 0.22 * (hi - lo) * len(acts) ** 0.5)   # room for the strips
            tr = ax.get_xaxis_transform()
            for j, key in enumerate(acts):                   # strips along the top: when the process acts
                _, spans, col = ACTS[key]
                y0 = 0.955 - 0.06 * j
                for a, b in spans:
                    b = max(b, a * 1.12)                     # keep the 30 s LFS block visible on the log axis
                    ax.add_patch(plt.Rectangle((a, y0), b - a, 0.04, transform=tr, color=col, lw=0, clip_on=False))
                    if key in ("D3", "D6", "D3both"):
                        ax.axvspan(a, b, color=col, alpha=0.06, lw=0, zorder=0)
                if key == "D5":
                    ax.axvline(spans[0][0], color=col, lw=0.8, ls=":")
            ax.text(-0.13 if c == 0 else -0.1, 1.02, LETTERS[3 * r + c], transform=ax.transAxes, fontsize=12,
                    fontweight="bold", va="bottom")
            ax.set_xscale("log")
            ax.set_xticks([0.02, 0.1, 0.5, 1, 2, 4, 8], ["1 min", "6 min", "0.5 h", "1 h", "2 h", "4 h", "8 h"])
            if r == 0:
                ax.set_title(("STC synapses (captured: X, +)", "control synapses (=, ‖, none)",
                              "difference: with − without")[c], fontsize=10)
            if c == 0:
                ax.set_ylabel("\n".join(textwrap.wrap(title, 30)) + "\n\nmean W", fontsize=8.5)
            elif c == 2:
                ax.set_ylabel("ΔW", fontsize=8.5)
    handles = ([Line2D([], [], color=DA, lw=2, label="X (DA), captured"),
                Line2D([], [], color=HT, lw=2, label="+ (5-HT), captured"),
                Line2D([], [], color=CTRL, lw=2, label="= (twin, no modulator)"),
                Line2D([], [], color="#9ca3af", lw=2, label="‖ (twin, no modulator)"),
                Line2D([], [], color="#000000", lw=2, label="none (never co-presented)"),
                Line2D([], [], color="0.3", lw=1.8, label="run with the process (mean of 5 seeds)"),
                Line2D([], [], color="0.3", lw=1.2, ls=(0, (3, 2)), label="run without it (same seeds)"),
                Patch(color="0.3", alpha=0.2, label="band: min–max over seeds")]
               + [Patch(color=col, label=lab) for key, (lab, _, col) in ACTS.items() if d3on or key != "D3both"]
               + [Line2D([], [], color=ACTS["D5"][2], lw=0.8, ls=":", label="LFS onset")])
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=8, frameon=False, bbox_to_anchor=(0.5, 0.0))
    fig.suptitle("Weight W = s (1 + T + z) of each synapse class with and without each downscaling process "
                 "(layout B, STC condition, seeds 1–5).\nEach row compares two runs per seed, one with the process and one without it; the right column is their difference"
                 + ("; in rows 2–5 (panels d–o) D3 is on in both runs" if d3on else ""), fontsize=10.5)
    fig.tight_layout(rect=(0, 1.55 / (2.55 * len(rows) + 1.9), 1, 0.97))
    fig.savefig(RESULTS / f"fig_depression_compare{tag}.png", dpi=150)

    # summary: change of W at 8 h by group, each process against its own control
    fig, ax = plt.subplots(figsize=(11, 3.8))
    groups = (("X", DA), ("+", HT), ("X→+", "#f4a582"), ("+→X", "#92c5de"), ("=", CTRL), ("‖", "#9ca3af"),
              ("none", "#000000"))
    x = np.arange(len(out))
    wdt = 0.115
    for i, (k, col) in enumerate(groups):
        vals = [100 * (out[t]["W8h"][k]["on"] / out[t]["W8h"][k]["off"] - 1) for t in out]
        ax.bar(x + (i - 3) * wdt, vals, wdt, color=col, edgecolor="k", lw=0.4, label=k)
        for xi, t in zip(x, out):
            v = out[t]["W8h"][k]
            ax.text(xi + (i - 3) * wdt, 0.6 if vals[list(out).index(t)] >= 0 else -0.6,
                    f"{v['n_lower']}", ha="center", va="bottom" if vals[list(out).index(t)] >= 0 else "top",
                    fontsize=6.5, color="0.3")
    ax.axhline(0, color="0.5", lw=0.6)
    ax.set_xticks(x, [t.split(" (")[0].replace(" ", "\n", 1) + f"\n(Fig. 1{LETTERS[3 * i]}–{LETTERS[3 * i + 2]})"
                     for i, t in enumerate(out)], fontsize=8)
    ax.set_ylabel("W at 8 h, with vs without (%)")
    ax.set_title("What each process does to the weights by 8 h (small numbers: seeds lower, of 5)", loc="left",
                 fontsize=10)
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi + 0.16 * (hi - lo))                # room for the legend above the bars
    ax.legend(fontsize=8, ncol=7, loc="upper center", frameon=False)
    fig.tight_layout()
    fig.savefig(RESULTS / f"fig_depression_summary{tag}.png", dpi=150)
    print("saved", RESULTS / f"fig_depression_compare{tag}.png", RESULTS / f"fig_depression_summary{tag}.png")


if __name__ == "__main__":
    main()

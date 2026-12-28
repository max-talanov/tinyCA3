"""Weight dynamics of the baseline with D3 + D2 on (the defaults since 2026-12-28; report
reports/BASELINE_D3_D2_2026-12-28.md).

Figure 1 (fig_baseline_d3d2.png): STC, no STC and PRP block, one row each. Solid lines: the run with D3 + D2 (the new
defaults); dashed lines: the same condition with no process (--downscale 0 --a1r 0). Columns: captured synapses
inside the patterns (X, +), cross-pattern synapses (X→+, +→X), controls (=, ‖, none). The no-STC run with no process
is shown for seed 1 (_nostc_trace); its W stays at 1 (plastic = 0), as in seeds 2-5 (_nostc).
Figure 2 (fig_baseline_d3d2_steps.png): the STC condition step by step: no process, D3 only, D3 + D2, one panel per
class, so the share of D3 and of D2 can be read off.
Strips along the top of each panel: when each process acts (D2 the whole run, encoding included; D3 after each
replay event, 4 epochs x 20 events).
Figure 3 (fig_replay_vs_norep.png, copied to docs/figs/replay_vs_norep_tinyCA3.png for the process list): W at 8 h
per class with and without replay; orange = no replay, green = replay.
W = s (1 + Tt + z) from the slow log (class means, class_stats.class_weight).
Usage: TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python baseline_fig.py
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

from circuit import RESULTS  # noqa: E402
from depression_compare import ACTS, LETTERS, TG, curves, runs  # noqa: E402
from palette import CTRL, DA, HT  # noqa: E402

B = "_mod10_gate30"
D3D2 = "_ds0.2_wm1.5_a1r0.15"
CONDS = (("STC", B + D3D2, B), ("no STC", B + "_nostc" + D3D2, B + "_nostc_trace"),
         ("PRP block", B + "_prpblock" + D3D2, B + "_prpblock"))
GROUPS = (("captured, inside a pattern", (("X", DA, "X (DA)"), ("+", HT, "+ (5-HT)"))),
          ("captured, cross-pattern", (("X→+", "#f4a582", "X→+ (5-HT)"), ("+→X", "#92c5de", "+→X (DA)"))),
          ("controls", (("=", CTRL, "="), ("‖", "#9ca3af", "‖"), ("none", "#000000", "none"))))
STRIPS = (("D2", "D2 acts: tonic, the whole run (encoding included)"),
          ("D3", "D3 acts: after each replay event (4 epochs x 20 events)"))
XT = ([0.02, 0.1, 0.5, 1, 2, 4, 8], ["1 min", "6 min", "0.5 h", "1 h", "2 h", "4 h", "8 h"])
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})


def strips(ax, keys):
    tr = ax.get_xaxis_transform()
    for j, key in enumerate(keys):
        _, spans, col = ACTS[key]
        y0 = 0.955 - 0.06 * j
        for a, b in spans:
            ax.add_patch(plt.Rectangle((a, y0), b - a, 0.04, transform=tr, color=col, lw=0, clip_on=False))
            if key == "D3":
                ax.axvspan(a, b, color=col, alpha=0.06, lw=0, zorder=0)


def style(ax, letter):
    ax.axhline(1.0, color="0.6", lw=0.6)
    ax.set_xscale("log")
    ax.set_xticks(*XT)
    ax.set_ylim(0.7, 2.0)
    ax.text(-0.12, 1.02, letter, transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom")


def legend_strips():
    return [Patch(color=ACTS[k][2], label=lab) for k, lab in STRIPS]


def fig_conditions():
    fig, axes = plt.subplots(3, 3, figsize=(14, 9.6), sharex=True)
    for r, (name, on, off) in enumerate(CONDS):
        ron, roff = runs(on), runs(off)
        for c, (gname, classes) in enumerate(GROUPS):
            ax = axes[r, c]
            for k, col, _ in classes:
                for rs, ls, lw in ((roff, (0, (3, 2)), 1.2), (ron, "-", 1.8)):
                    if not rs:
                        continue
                    w = curves(rs, k)
                    ax.plot(TG, w.mean(0), color=col, ls=ls, lw=lw)
                    if ls == "-":
                        ax.fill_between(TG, w.min(0), w.max(0), color=col, alpha=0.12, lw=0)
            style(ax, LETTERS[3 * r + c])
            strips(ax, ("D2", "D3"))
            if r == 0:
                ax.set_title(gname, fontsize=10)
            if c == 0:
                ax.set_ylabel(f"{name}\n\nmean W", fontsize=9)
    handles = ([Line2D([], [], color=col, lw=2, label=lab) for _, cl in GROUPS for _, col, lab in cl]
               + [Line2D([], [], color="0.3", lw=1.8, label="D3 + D2 on (new default; mean of 5 seeds)"),
                  Line2D([], [], color="0.3", lw=1.2, ls=(0, (3, 2)),
                         label="no process (same seeds; no STC: seed 1)"),
                  Patch(color="0.3", alpha=0.2, label="band: min–max over seeds")] + legend_strips())
    fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=8, frameon=False)
    fig.suptitle("Weight W = s (1 + T + z) per synapse class in the new baseline (D3 + D2 on) and with no process "
                 "(layout B, seeds 1–5).\nRows: STC, no STC, PRP block. The strips mark when D2 and D3 act in the "
                 "D3 + D2 runs", fontsize=10.5)
    fig.tight_layout(rect=(0, 0.1, 1, 0.95))
    fig.savefig(RESULTS / "fig_baseline_d3d2.png", dpi=150)


def fig_steps():
    steps = (("no process", B, (0, (1, 1.5)), 1.2, ()), ("D3 only", B + "_ds0.2_wm1.5", (0, (4, 2)), 1.4, ("D3",)),
             ("D3 + D2", B + D3D2, "-", 1.9, ("D2", "D3")))
    rs = {name: runs(suf) for name, suf, *_ in steps}
    classes = [x for _, cl in GROUPS for x in cl]
    fig, axes = plt.subplots(2, 4, figsize=(14, 6.6), sharex=True)
    for i, (k, col, lab) in enumerate(classes):
        ax = axes.flat[i]
        w8 = {}
        for name, _, ls, lw, _ in steps:
            w = curves(rs[name], k)
            ax.plot(TG, w.mean(0), color=col, ls=ls, lw=lw)
            if name == "D3 + D2":
                ax.fill_between(TG, w.min(0), w.max(0), color=col, alpha=0.12, lw=0)
            w8[name] = w.mean(0)[-1]
        ax.text(0.03 if i < 4 else 0.55, 0.04 if i < 4 else 0.86, "W at 8 h\n" + "\n".join(f"{n}: {v:.2f}" for n, v in w8.items()),
                transform=ax.transAxes, fontsize=7, va="bottom" if i < 4 else "top", color="0.25")
        style(ax, LETTERS[i])
        strips(ax, ("D2", "D3"))
        ax.set_title(lab, fontsize=10, color=col)
        if i % 4 == 0:
            ax.set_ylabel("mean W (STC condition)", fontsize=9)
    axes.flat[-1].axis("off")
    handles = ([Line2D([], [], color="0.3", ls=ls, lw=lw, label=name) for name, _, ls, lw, _ in steps]
               + [Patch(color="0.3", alpha=0.2, label="band: min–max over seeds (D3 + D2)")] + legend_strips())
    axes.flat[-1].legend(handles=handles, loc="center", fontsize=8.5, frameon=False,
                         title="STC condition, mean of 5 seeds")
    fig.suptitle("What D3 and D2 each add: W per class with no process, D3 only, and D3 + D2 (STC condition, "
                 "layout B, seeds 1–5)", fontsize=10.5)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(RESULTS / "fig_baseline_d3d2_steps.png", dpi=150)


# Figure 3 (fig_replay_vs_norep.png, also docs/figs/): W at 8 h per class with and without replay, STC condition.
# Colour code: orange = no replay (U7 and D3 never act), green = replay; light = no process, dark = D2 (no replay) or
# D3 + D2 (replay); the middle green is D3 alone.
REPLAY_RUNS = (("no replay, no process", B + "_norep", "#fdd0a2"),
               ("no replay, D2", B + "_norep_a1r0.15", "#e6550d"),
               ("replay, no process", B, "#99d8c9"),
               ("replay, D3", B + "_ds0.2_wm1.5", "#2ca25f"),
               ("replay, D3 + D2 (main runs)", B + D3D2, "#00441b"))


def fig_replay():
    from class_stats import final_weight
    classes = [k for _, cl in GROUPS for k, _, _ in cl]
    fig, ax = plt.subplots(figsize=(11, 3.9))
    n = len(REPLAY_RUNS)
    wdt = 0.8 / n
    x = np.arange(len(classes))
    for i, (lab, suf, col) in enumerate(REPLAY_RUNS):
        fw = [final_weight(d) for d in runs(suf).values()]
        m = np.array([np.mean([f[k] for f in fw]) for k in classes])
        lo = m - np.array([np.min([f[k] for f in fw]) for k in classes])
        hi = np.array([np.max([f[k] for f in fw]) for k in classes]) - m
        xs = x + (i - (n - 1) / 2) * wdt
        ax.bar(xs, m - 1.0, wdt, bottom=1.0, color=col, edgecolor="k", lw=0.4, label=f"{lab} ({len(fw)} seeds)")
        ax.errorbar(xs, m, yerr=(lo, hi), fmt="none", ecolor="0.3", lw=0.6, capsize=1.5)
        for xi, v, l_, h_ in zip(xs, m, lo, hi):
            up = v >= 0.99
            ax.text(xi, v + h_ + 0.015 if up else v - l_ - 0.015, f"{v:.2f}", ha="center",
                    va="bottom" if up else "top", fontsize=6, rotation=90)
    ax.axhline(1.0, color="0.4", lw=0.7)
    ax.set_xticks(x, ["X (DA)", "+ (5-HT)", "X→+", "+→X", "=", "‖", "none"])
    ax.set_ylim(0.6, 1.9)
    ax.set_ylabel("W at 8 h (mean, range over seeds)")
    ax.set_title("W at 8 h with and without replay, STC condition (layout B). Orange: no replay, so U7 and D3 never "
                 "act; green: replay", loc="left", fontsize=9.5)
    ax.legend(fontsize=7.5, ncol=3, loc="upper right", frameon=False)
    fig.tight_layout()
    fig.savefig(RESULTS / "fig_replay_vs_norep.png", dpi=150)
    fig.savefig(RESULTS.parent.parent / "docs" / "figs" / "replay_vs_norep_tinyCA3.png", dpi=150)


if __name__ == "__main__":
    fig_conditions()
    fig_steps()
    fig_replay()
    print("saved", RESULTS / "fig_baseline_d3d2.png", RESULTS / "fig_baseline_d3d2_steps.png",
          RESULTS / "fig_replay_vs_norep.png")

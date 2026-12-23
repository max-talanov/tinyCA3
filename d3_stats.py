"""D3 replay downscaling in the main runs: the same pilot with and without it, paired by seed.

Compares the runs of run_pilot.py --mod-min 10 --gate 30 (STC, PRP block, no STC) made with D3 on (suffix _ds<eta>,
the default since 2026-12-23) against the same seeds made before, with D3 off (no suffix). Same seed, same wiring,
same encoding and the same trigger subsets; only the replay downscaling differs, and with it everything replay does
afterwards.
Readouts:
  W at 8 h per class           W = s (1 + Tt + z), exact from the final state (class_stats.final_weight)
  s at 8 h per class           the cumulative downscaling factor (1 = none)
  capture contrast             mean W of the captured classes (X, +, X→+, +→X) minus the uncaptured (=, ‖, =→‖, ‖→=)
  replay                       events per run that replay X or + (>= 80% of the cells), active cells, runaway (>= 23)
Writes results/layout_B/d3_main_runs.json and results/layout_B/fig_d3_main_runs.png.
Usage: TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python d3_stats.py [--eta 0.1]
"""
import argparse
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from circuit import RESULTS  # noqa: E402
from class_stats import final_weight, load  # noqa: E402
from palette import CTRL, DA, HT, LS_PRP  # noqa: E402

SEEDS = (1, 2, 3, 4, 5)
CONDS = (("STC", "_mod10_gate30"), ("PRP block", "_mod10_gate30_prpblock"), ("no STC", "_mod10_gate30_nostc"))
CLASSES = ("X", "+", "X→+", "+→X", "=", "‖", "=→‖", "‖→=", "none")
CAPTURED, UNCAPTURED = ("X", "+", "X→+", "+→X"), ("=", "‖", "=→‖", "‖→=")
RUNAWAY = 23


def load_any(seed, suffix):
    """The run, or its --trace twin (same simulation, more probes) where only that exists."""
    return load(seed, suffix) or load(seed, suffix + "_trace")


def s_final(d):
    s = d.get("s_final")
    return {k[4:]: float(np.mean(s[m])) if s is not None else 1.0 for k, m in d["masks"].items()
            if k.startswith("syn:")}


def replay(d):
    ev = d["events"]
    return dict(n=len(ev), X=sum("X" in e["replayed"] for e in ev), plus=sum("+" in e["replayed"] for e in ev),
                eq=sum("=" in e["replayed"] for e in ev), par=sum("‖" in e["replayed"] for e in ev),
                active=float(np.mean([e["n_active"] for e in ev])),
                runaway=sum(e["n_active"] >= RUNAWAY for e in ev))


def contrast(w):
    return float(np.mean([w[k] for k in CAPTURED]) - np.mean([w[k] for k in UNCAPTURED]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--eta", type=float, default=0.1)
    args = ap.parse_args()
    ds = f"_ds{args.eta:g}"
    out = dict(eta=args.eta, conds={})
    for cond, suf in CONDS:
        rows = []
        for sd in SEEDS:
            off, on = load_any(sd, suf), load(sd, suf + ds)
            if off is None or on is None:
                continue
            w_off, w_on = final_weight(off), final_weight(on)
            rows.append(dict(seed=sd, W_off=w_off, W_on=w_on, s_on=s_final(on), c_off=contrast(w_off),
                             c_on=contrast(w_on), rep_off=replay(off), rep_on=replay(on)))
        if not rows:
            continue
        res = dict(seeds=[r["seed"] for r in rows])
        res["W_8h_off"] = {k: round(float(np.mean([r["W_off"][k] for r in rows])), 4) for k in CLASSES}
        res["W_8h_on"] = {k: round(float(np.mean([r["W_on"][k] for r in rows])), 4) for k in CLASSES}
        res["s_8h_on"] = {k: round(float(np.mean([r["s_on"][k] for r in rows])), 4) for k in CLASSES}
        dc = np.array([r["c_on"] - r["c_off"] for r in rows])
        res["contrast_off"] = round(float(np.mean([r["c_off"] for r in rows])), 4)
        res["contrast_on"] = round(float(np.mean([r["c_on"] for r in rows])), 4)
        res["contrast_change"] = dict(mean=round(float(dc.mean()), 4),
                                      sem=round(float(dc.std(ddof=1) / np.sqrt(len(dc))), 4) if len(dc) > 1 else None,
                                      n_negative=int((dc < 0).sum()), n=len(dc))
        res["contrast_ratio"] = round(res["contrast_on"] / res["contrast_off"], 3) if res["contrast_off"] else None
        for side in ("off", "on"):
            res[f"replay_{side}"] = {k: round(float(np.mean([r[f"rep_{side}"][k] for r in rows])), 2)
                                     for k in rows[0][f"rep_{side}"]}
        out["conds"][cond] = res
        print(f"\n{cond}: seeds {res['seeds']}")
        for k in CLASSES:
            print(f"  {k:5s} W8h off {res['W_8h_off'][k]:.3f}  on {res['W_8h_on'][k]:.3f}  "
                  f"({100 * (res['W_8h_on'][k] / res['W_8h_off'][k] - 1):+.1f}%)  s {res['s_8h_on'][k]:.3f}")
        print(f"  captured - uncaptured: off {res['contrast_off']:+.4f}  on {res['contrast_on']:+.4f}  "
              f"change {res['contrast_change']}")
        print(f"  replay off {res['replay_off']}\n  replay on  {res['replay_on']}")
    with open(RESULTS / "d3_main_runs.json", "w") as f:
        json.dump(out, f, indent=1, ensure_ascii=False)

    conds = list(out["conds"])
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))
    x = np.arange(len(CLASSES))
    colour = {"X": DA, "X→+": DA, "+": HT, "+→X": HT}
    ax = axes[0]
    for i, cond in enumerate(conds):
        r = out["conds"][cond]
        ch = [100 * (r["W_8h_on"][k] / r["W_8h_off"][k] - 1) for k in CLASSES]
        ax.bar(x + (i - 1) * 0.27, ch, 0.27, color=[colour.get(k, CTRL) for k in CLASSES],
               alpha=(1.0, 0.55, 0.3)[i], edgecolor="k", lw=0.5, ls=LS_PRP if cond == "PRP block" else "-")
    ax.axhline(0, color="0.5", lw=0.6)
    ax.set_xticks(x, CLASSES)
    ax.set_ylabel("W at 8 h, D3 on vs off (%)")
    ax.set_title("(a) what D3 costs each class", loc="left", fontsize=10)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(facecolor="0.4", alpha=a, edgecolor="k", lw=0.5, ls=ls, label=c) for c, a, ls in
                       zip(conds, (1.0, 0.55, 0.3), ("-", LS_PRP, "-"))],
              fontsize=8, title="per class, left to right\n(colour = pattern)", title_fontsize=8, loc="lower right", ncol=3)
    ax.set_ylim(-26, 0)
    ax = axes[1]
    for i, cond in enumerate(conds):
        r = out["conds"][cond]
        ax.bar([i - 0.18, i + 0.18], [r["contrast_off"], r["contrast_on"]], 0.36,
               color=["0.75", DA], edgecolor="k", lw=0.5)
        ch = r["contrast_change"]
        ax.text(i, max(r["contrast_off"], r["contrast_on"]) + 0.01,
                f"{ch['mean']:+.3f}\n{ch['n_negative']}/{ch['n']} lower", ha="center", fontsize=8)
    ax.set_xticks(range(len(conds)), conds)
    ax.set_ylim(-0.05, 0.65)
    ax.set_ylabel("W captured − W uncaptured at 8 h")
    ax.set_title("(b) capture contrast: grey off, colour on", loc="left", fontsize=10)
    ax = axes[2]
    keys = ("X", "plus", "eq", "par", "runaway")
    lab = ("X", "+", "=", "‖", "runaway")
    r = out["conds"].get("STC")
    if r:
        xx = np.arange(len(keys))
        ax.bar(xx - 0.18, [r["replay_off"][k] for k in keys], 0.36, color="0.75", edgecolor="k", lw=0.5, label="D3 off")
        ax.bar(xx + 0.18, [r["replay_on"][k] for k in keys], 0.36, color=DA, edgecolor="k", lw=0.5, label="D3 on")
        ax.set_xticks(xx, lab)
        ax.set_ylabel("events per run (of 80)")
        ax.legend(fontsize=8)
    ax.set_title("(c) STC: which patterns replay", loc="left", fontsize=10)
    fig.suptitle(f"D3 replay downscaling in the main runs (η = {args.eta:g}, floor 0.75), paired by seed", fontsize=11)
    fig.tight_layout()
    fig.savefig(RESULTS / "fig_d3_main_runs.png", dpi=150)
    print("saved", RESULTS / "d3_main_runs.json", RESULTS / "fig_d3_main_runs.png")


if __name__ == "__main__":
    main()

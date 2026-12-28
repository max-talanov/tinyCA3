"""Weight per P1 synapse class (layout B; docs/architecture_update_plan_2026-11-26.md, Table 3).

Layout B has disjoint basic patterns, so every recurrent synapse falls into exactly one class:
  modulated   X, + (inside a basic pattern), X→+, +→X (tagged only in X∪+)
  controls    =, ‖ (inside),                   =→‖, ‖→= (tagged only in =∪‖)
  none        pairs never presented together: no co-activity (presynaptic firing alone still sets a weaker tag)
Each modulated class has an unmodulated twin with the same sequence of presentations (X/+ ~ =/‖, X→+/+→X ~ =→‖/‖→=).
The twins differ in tag amplitude, so the effect of PRPs alone is a class against itself under --prp-block.
Layout B7 adds the mixed combination X∪‖ and two mixed classes:
  ‖→X   unmodulated presynaptic cell onto an X cell, which has PRPs: neighbour capture is possible
  X→‖   X cell onto a ‖ cell, which has no PRPs: tag only, no capture
In B7 the twins also differ in presentation count: X and ‖ are presented 3 times, + and = twice.

Reads results/layout_B/seeds/pilot_s{seed}{suffix}.pkl (run_pilot.py with TINYCA3_LAYOUT=B). For every condition
found, reports W = mean s (1 + Tt + z) per class at 0.5, 1, 2, 4 and 8 h (mean and range over seeds), and draws
Figure B1.
Since 2026-12-28 it reads the runs of the current defaults of run_pilot.py, D3 (--ds 0.2 --wm 1.5) and D2
(--a1r 0.15), and writes class_stats_ds0.2_wm1.5_a1r0.15.json and fig_B1_classes_ds0.2_wm1.5_a1r0.15.png (report
reports/BASELINE_D3_D2_2026-12-28.md). With --ds 0 --a1r 0 it reads the runs with neither process, as in every report
before 2026-12-23, and writes class_stats.json and fig_B1_classes.png, which the other figure scripts read.
With --mf-5ht x it reads the runs with a weaker mossy-fibre drive onto the + cells (suffix _mf<x>, before _girk).
With --girk it reads the runs with the 5-HT1A -> Kir3 current (run_pilot.py --ht-girk, suffix _girk) and writes
class_stats_girk.json and fig_B1_classes_girk.png.
Usage: TINYCA3_LAYOUT=B .venv/bin/python class_stats.py [--ds 0 --a1r 0]   (or TINYCA3_LAYOUT=B7: results/layout_B7)
"""
import argparse
import json
import pickle

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from circuit import BASIC_DISJOINT, LAYOUT, PA, PB, PC, PD, PMIX, RESULTS  # noqa: E402
from run_pilot import D2_TONIC, D3_ETA, D3_W_MAX  # noqa: E402
from palette import LS_NOREP, LS_PRP, class_colours  # noqa: E402

SEEDS = (1, 2, 3, 4, 5)
COND = {"10 min + trigger": "_mod10_gate30", "no STC": "_mod10_gate30_nostc", "PRP block": "_mod10_gate30_prpblock",
        "10 min + trigger, no replay": "_mod10_gate30_norep"}
LS_NOSTC = (0, (6, 2, 1, 2))   # no STC (P1 plastic = 0), the condition added on 2026-12-28
T_H = (0.5, 1.0, 2.0, 4.0, 8.0)
MOD_CLASSES = (PA, PB, f"{PA}→{PB}", f"{PB}→{PA}")
CTRL_CLASSES = (PC, PD, f"{PC}→{PD}", f"{PD}→{PC}", "none")
# Mixed classes (layout B7 only): the mixed combination PMIX = PA ∪ PD.
MIX_CLASSES = (f"{PD}→{PA}", f"{PA}→{PD}") if PMIX else ()
ALL_CLASSES = MOD_CLASSES + CTRL_CLASSES + MIX_CLASSES
TWIN = {PA: PC, PB: PD, f"{PA}→{PB}": f"{PC}→{PD}", f"{PB}→{PA}": f"{PD}→{PC}"}
# Colour code (palette.py): DA-gated orange-red, 5-HT-gated blue, unmodulated twins grey, never co-presented black.
# Line style: solid, except never co-presented (dash-dot) and the mixed classes (dash-dot-dot); dashed is kept for
# the PRP block and dotted for no replay.
CCOL = class_colours(PA, PB, PC, PD)
CLS = {**{k: "-" for k in MOD_CLASSES + CTRL_CLASSES}, "none": "-.",
       f"{PD}→{PA}": (0, (3, 1, 1, 1, 1, 1)), f"{PA}→{PD}": (0, (3, 1, 1, 1, 1, 1))}
CLABEL = {PA: f"{PA} (DA)", PB: f"{PB} (5-HT)", f"{PA}→{PB}": f"{PA}→{PB} (5-HT)", f"{PB}→{PA}": f"{PB}→{PA} (DA)",
          PC: f"{PC}, twin of {PA}", PD: f"{PD}, twin of {PB}", f"{PC}→{PD}": f"{PC}→{PD}, twin of {PA}→{PB}",
          f"{PD}→{PC}": f"{PD}→{PC}, twin of {PB}→{PA}", "none": "never co-presented",
          f"{PD}→{PA}": f"{PD}→{PA} (mixed, onto DA cells)", f"{PA}→{PD}": f"{PA}→{PD} (mixed, onto unmodulated cells)"}
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})


def load(seed, suffix):
    path = RESULTS / "seeds" / f"pilot_s{seed}{suffix}.pkl"
    if not path.exists():
        return None
    with open(path, "rb") as f:
        return pickle.load(f)


def class_weight(d):
    """t (h) and mean W per class from the slow log (keys 'syn:<class>' written by run_pilot.py).
    W = s (1 + Tt + z). With replay downscaling (D3, run_pilot.py --downscale) s < 1 after replay events; the slow log
    keeps class means only, so the time course uses mean(s) * mean(1 + Tt + z), which is exact while s is uniform
    within a class and an approximation otherwise. final_weight() is exact. Runs without s logged have s = 1."""
    t = np.asarray(d["slow_t"]) / 3600.0
    keys = [k for k in d["slow_Tt"][0] if k.startswith("syn:")]
    s_log = d.get("slow_s") or [None] * len(d["slow_Tt"])
    sc = lambda srow, k: 1.0 if not srow or k not in srow else srow[k]
    return t, {k[4:]: np.array([sc(r, k) * (1 + a[k] + b[k]) for a, b, r in zip(d["slow_Tt"], d["slow_z"], s_log)])
               for k in keys}


def final_weight(d):
    """Mean W = s (1 + Tt + z) per class at the end of the run, from the final state (s = 1 if not saved)."""
    s = d.get("s_final")
    s = np.ones_like(d["z_final"]) if s is None else s
    return {k[4:]: float(np.mean(s[m] * (1 + d["Tt_final"][m] + d["z_final"][m]))) for k, m in d["masks"].items()
            if k.startswith("syn:")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--girk", action="store_true", help="runs with the 5-HT1A GIRK current (suffix _girk)")
    ap.add_argument("--vol", action="store_true",
                    help="runs with volume transmission of DA and 5-HT (run_pilot.py --volume, suffix _vol). The "
                         "'twin' classes are then modulated too, so twin_difference_8h is no longer a modulated-vs-"
                         "unmodulated contrast")
    ap.add_argument("--ht7", action="store_true", help="runs with the 5-HT7 Ih shift (run_pilot.py --ht7-ih, suffix _ht7)")
    ap.add_argument("--mf-5ht", type=float, default=1.0, help="runs with a weaker drive onto the + cells (suffix _mf<x>)")
    ap.add_argument("--ds", type=float, default=D3_ETA,
                    help=f"runs with replay downscaling D3 at this eta (run_pilot.py --downscale, suffix _ds<eta>); "
                         f"default {D3_ETA}, 0 = runs without D3. The no-replay condition has no events, so D3 never "
                         "acts in it and its runs carry no D3 suffix")
    ap.add_argument("--wm", type=float, default=D3_W_MAX or 0.0,
                    help=f"D3 sparing W_max (run_pilot.py --d3-wmax, suffix _wm<x>); default {D3_W_MAX}, 0 = uniform D3")
    ap.add_argument("--a1r", type=float, default=D2_TONIC,
                    help=f"runs with D2 at this A1R inhibition (run_pilot.py --a1r, suffix _a1r<x>); default {D2_TONIC}, "
                         "0 = runs without D2")
    args = ap.parse_args()
    tag = ((f"_mf{args.mf_5ht:g}" if args.mf_5ht != 1.0 else "") + ("_vol" if args.vol else "")
           + ("_girk" if args.girk else "") + ("_ht7" if args.ht7 else ""))
    ds = (f"_ds{args.ds:g}" + (f"_wm{args.wm:g}" if args.wm > 0 else "")) if args.ds > 0 else ""
    d2 = f"_a1r{args.a1r:g}" if args.a1r > 0 else ""
    procs = " + ".join(p for p, on in (("D3", args.ds > 0), ("D2", args.a1r > 0)) if on) or "no D3, no D2"
    if not BASIC_DISJOINT:
        raise SystemExit(f"layout {LAYOUT}: synapse classes need disjoint basic patterns (use TINYCA3_LAYOUT=B)")
    runs = {c: [d for d in (load(sd, suf) for sd in SEEDS) if d is not None] for c, suf in ((c, suf + tag + ("" if suf.endswith("_norep") else ds) + d2) for c, suf in COND.items())}
    runs = {c: r for c, r in runs.items() if r}
    if not runs:
        raise SystemExit(f"no runs found in {RESULTS / 'seeds'}")
    out = {}
    for c, rs in runs.items():
        per_seed = [class_weight(d) for d in rs]
        res = {}
        for k in ALL_CLASSES:
            at = np.array([np.interp(T_H, t, w[k]) for t, w in per_seed])
            fin = np.array([final_weight(d)[k] for d in rs])
            res[k] = dict(mean_at_h={h: round(float(v), 4) for h, v in zip(T_H, at.mean(0))},
                          min_8h=round(float(fin.min()), 4), max_8h=round(float(fin.max()), 4),
                          mean_8h=round(float(fin.mean()), 4))
        res["twin_difference_8h"] = {k: round(res[k]["mean_8h"] - res[v]["mean_8h"], 4) for k, v in TWIN.items()}
        out[c] = dict(seeds=[d["seed"] for d in rs], classes=res)
        print(f"\n{c}: seeds {out[c]['seeds']}")
        for k in ALL_CLASSES:
            r = res[k]
            print(f"  {k:6s} W(1h)={r['mean_at_h'][1.0]:.3f}  W(8h)={r['mean_8h']:.3f} [{r['min_8h']:.3f}, {r['max_8h']:.3f}]")
        print("  modulated - twin control at 8 h:", res["twin_difference_8h"])
    tag += ds + d2
    with open(RESULTS / f"class_stats{tag}.json", "w") as f:
        json.dump(out, f, indent=1, ensure_ascii=False)

    conds = list(runs)
    fig, axes = plt.subplots(len(conds), 1, figsize=(8.6, 3.4 * len(conds)), squeeze=False, sharex=True, sharey=True)
    for row, c in enumerate(conds):
        per_seed = [class_weight(d) for d in runs[c]]
        tg = np.geomspace(per_seed[0][0][0], 8.0, 600)
        ax = axes[row, 0]
        for k in ALL_CLASSES:
            ws = np.array([np.interp(tg, t, w[k]) for t, w in per_seed])
            ls = LS_PRP if "PRP block" in c else LS_NOREP if "no replay" in c else LS_NOSTC if c == "no STC" else CLS[k]
            ax.plot(tg, ws.mean(0), color=CCOL[k], lw=1.6 if k in MOD_CLASSES + MIX_CLASSES else 1.2, ls=ls,
                    label=CLABEL[k])
            if len(ws) > 1:
                ax.fill_between(tg, ws.min(0), ws.max(0), color=CCOL[k], alpha=0.10, lw=0)
        ax.axhline(1.0, color="0.6", lw=0.6)
        ax.set_xscale("log")
        ax.set_xlim(tg[0], 8.0)
        pr = procs.replace("D3 + ", "") + " only, no events for D3" if "no replay" in c and args.ds > 0 else procs
        ax.set_title(f"{c}, {pr}: orange-red DA-gated, blue 5-HT-gated, grey unmodulated twin"
                     f"{', dash-dot-dot = mixed' if PMIX else ''} ({len(per_seed)} seeds, band: range)",
                     fontsize=8)
        ax.set_ylabel("mean W = s (1 + T̃ + z) per class")
    axes[-1, 0].set_xlabel("time from the start of encoding (h, log scale)")
    h_, l_ = axes[0, 0].get_legend_handles_labels()
    pos = {k: i for i, k in enumerate(ALL_CLASSES)}     # each modulated class next to its twin, then the rest
    order = [pos[x] for k, v in TWIN.items() for x in (k, v)] + [pos[k] for k in ("none",) + MIX_CLASSES]
    fig.legend([h_[i] for i in order], [l_[i] for i in order], fontsize=7, frameon=False, ncol=5,
               loc="lower center", bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, (0.07 if not PMIX else 0.10) / len(conds) * 1.5, 1, 1))
    fig.savefig(RESULTS / f"fig_B1_classes{tag}.png", dpi=160)
    print("saved", RESULTS / f"class_stats{tag}.json", RESULTS / f"fig_B1_classes{tag}.png")


if __name__ == "__main__":
    main()

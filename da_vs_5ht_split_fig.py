"""DA and 5-HT side by side, each with its own control, and the difference between them.

The combined class figure (class_stats.py) draws all nine classes at once, where the DA and the 5-HT families
overlap and the question "do the two modulators do the same thing?" is hard to read off. This figure splits
them: the DA family alone, the 5-HT family alone, each against its own unmodulated twin, and then the
difference between the two families on one axis with zero marked.

  (a) DA:   X (the DA pattern) and +→X (DA-gated, from the 5-HT pattern), against twin = . Orange-red.
  (b) 5-HT: + (the 5-HT pattern) and X→+ (5-HT-gated, from the DA pattern), against twin ‖. Blue.
  (c) X - + and (+→X) - (X→+), with the twin difference = - ‖ as the scale of the noise. Lilac, because a
      difference between DA and 5-HT belongs to neither.

Colours follow palette.py. Reads results/layout_B/class_stats<tag>.json (class_stats.py) and writes
results/layout_B/fig_da_vs_5ht_split<tag>.png.

Usage: TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python da_vs_5ht_split_fig.py            (pattern reach)
       TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python da_vs_5ht_split_fig.py --vol      (volume)
       TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python da_vs_5ht_split_fig.py --vol --girk --ht7
"""
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from circuit import ROOT  # noqa: E402
from palette import C1, C2, DA, DA2, HT, HT2, LS_PRP, MODU, MIXW  # noqa: E402

RES = ROOT / "results" / "layout_B"
COND = {"10 min + trigger": "-", "PRP block": LS_PRP}


def main():
    tag = (("_vol" if "--vol" in sys.argv else "") + ("_girk" if "--girk" in sys.argv else "")
           + ("_ht7" if "--ht7" in sys.argv else ""))
    name = {"": "pattern reach", "_vol": "volume reach",
            "_vol_girk_ht7": "volume + 5-HT1A + 5-HT7"}.get(tag, tag.lstrip("_") or "pattern reach")
    d = json.loads((RES / f"class_stats{tag}.json").read_text())
    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
    fig, (ax, ax2, ax3) = plt.subplots(1, 3, figsize=(13.2, 4.0))

    def curve(cond, k):
        m = d[cond]["classes"][k]["mean_at_h"]
        return np.array([float(h) for h in m]), np.array(list(m.values()))

    # (a) DA and (b) 5-HT, each with its own unmodulated twin in grey
    for axis, title, members, twin, twin_col in (
            (ax, "(a) DA", [("X", DA, "X  (DA pattern)", 2.2), ("+→X", DA2, "+→X  (DA-gated)", 1.5)],
             "=", C1),
            (ax2, "(b) 5-HT", [("+", HT, "+  (5-HT pattern)", 2.2), ("X→+", HT2, "X→+  (5-HT-gated)", 1.5)],
             "‖", C2)):
        for cond, ls in COND.items():
            first = cond == "10 min + trigger"
            for k, col, lab, lw in members:
                t, w = curve(cond, k)
                axis.plot(t, w, ls=ls, color=col, lw=lw, marker="o", ms=3, label=lab if first else None)
            t, w = curve(cond, twin)
            axis.plot(t, w, ls=ls, color=twin_col, lw=2.0, marker="o", ms=3, zorder=5,
                      label=f"{twin}  (twin, control)" if first else None)
        axis.axhline(1.0, color="k", lw=0.7, ls=":")
        axis.set_title(f"{title}: {name}", fontsize=9, loc="left")
        axis.set_ylabel("W = 1 + T̃ + z")
        axis.legend(fontsize=7, loc="lower left", frameon=True, framealpha=0.92,
                    facecolor="white", edgecolor="none")   # opaque: the 1.0 line runs behind it

    # (c) the difference between the two families; the twin difference says how much of it is noise
    for cond, ls in COND.items():
        first = cond == "10 min + trigger"
        t, x = curve(cond, "X")
        _, p = curve(cond, "+")
        _, bx = curve(cond, "+→X")
        _, xp = curve(cond, "X→+")
        _, e1 = curve(cond, "=")
        _, e2 = curve(cond, "‖")
        ax3.plot(t, x - p, ls=ls, color=MODU, lw=2.2, marker="o", ms=3,
                 label="X − +  (pattern)" if first else None)
        ax3.plot(t, bx - xp, ls=ls, color=MIXW, lw=1.6, marker="o", ms=3,
                 label="(+→X) − (X→+)  (cross)" if first else None)
        ax3.plot(t, e1 - e2, ls=ls, color=C1, lw=2.0, marker="o", ms=3, zorder=5,
                 label="= − ‖  (controls: the noise)" if first else None)
    ax3.axhline(0.0, color="k", lw=0.8)
    ax3.set_title("(c) DA minus 5-HT", fontsize=9, loc="left")
    ax3.set_ylabel("difference in W")
    ax3.legend(frameon=False, fontsize=7)

    for a in (ax, ax2, ax3):
        a.set_xscale("log")
        a.set_xticks([0.5, 1, 2, 4, 8], ["0.5", "1", "2", "4", "8"])
        a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        a.set_xlim(0.45, 8.5)
        a.set_xlabel("time from encoding (h)")
    fig.suptitle(f"DA and 5-HT compared, {name} (5 seeds; solid: control, dashed: PRP block)",
                 fontsize=9.5, y=0.99)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    out = RES / f"fig_da_vs_5ht_split{tag}.png"
    fig.savefig(out, dpi=165)

    c = d["10 min + trigger"]["classes"]
    gaps = {"X − +": c["X"]["mean_8h"] - c["+"]["mean_8h"],
            "(+→X) − (X→+)": c["+→X"]["mean_8h"] - c["X→+"]["mean_8h"],
            "= − ‖ (control)": c["="]["mean_8h"] - c["‖"]["mean_8h"]}
    print("saved", out)
    for k, v in gaps.items():
        print(f"  at 8 h  {k:<18} {v:+.4f}")


if __name__ == "__main__":
    main()

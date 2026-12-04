"""Figures of reports/STC_EXTENDED_2026-11-30.md: network activity, weight dynamics with and without synaptic tagging, and
the influence of tagging with and without the PRP block (layout B, 10 min modulators + synthesis trigger, seed 1 traces
and 5-seed light runs).

Conditions (seed 1 trace runs, run_pilot.py --seed 1 --light --trace --mod-min 10 --gate 30 [...]):
  STC        full tag-and-capture rule (no extra flag)
  STP only     --no-stc: P1 synapses with plastic = 0, so no tag and no capture; short-term dynamics unchanged
  PRP block  --prp-block: tags are set but no PRPs are made, so nothing is captured
  no replay  --no-replay: STC without the SWR events
Figures (results/layout_B/report_2026-11-30/):
  A1-A3  activity of every cell group at the beginning (encoding and replay epoch 1), middle (epoch 3), end (epoch 4)
  W1     weights before replay (encoding and the first 0.5 h), STC vs STP only
  W2     weights during replay: every event of the four epochs, STC vs STP only
  W3     weights over the whole 8 h, STC vs STP only, and 5-seed weights at 8 h
  P1     tags (T̃) and captured weight (z) with and without the PRP block, PRPs and trigger
  P2     5-seed weights at 8 h with and without the PRP block, and the replay activity under each
Writes the figures and numbers.json.
Usage: TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python report_1130_figs.py
"""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from circuit import CELL_IDS, PATTERNS, ROOT  # noqa: E402
from class_stats import SEEDS, load  # noqa: E402

OUT = ROOT / "results" / "layout_B" / "report_2026-11-30"
TR = {"STC": "_mod10_gate30_trace", "STP only": "_mod10_gate30_nostc_trace",
      "PRP block": "_mod10_gate30_prpblock_trace", "no replay": "_mod10_gate30_norep_trace"}
LIGHT = {"STC": "_mod10_gate30", "STP only": "_mod10_gate30_nostc", "PRP block": "_mod10_gate30_prpblock",
         "no replay": "_mod10_gate30_norep"}
# Colour code: DA, 5-HT and their combinations warm; unmodulated classes and cells neutral grey; STP only cold;
# PRP block dashed (lines) or hatched with a dashed edge (bars); no replay dotted (lines) or light warm (bars).
WARM = "#d7301f"
COLD = "#2c7fb8"
CCOND = {"STC": WARM, "STP only": COLD, "PRP block": WARM, "no replay": "#fdae6b"}
LSCOND = {"STC": "-", "STP only": "-", "PRP block": (0, (4, 2)), "no replay": (0, (1, 1.5))}
CLASSES = ("X", "+→X", "+", "X→+", "=", "‖", "=→‖", "‖→=", "none")
LAB = {"X": "X (DA)", "+→X": "+→X (DA)", "+": "+ (5-HT)", "X→+": "X→+ (5-HT)", "=": "= (none)", "‖": "‖ (none)",
       "=→‖": "=→‖ (none)", "‖→=": "‖→= (none)", "none": "never co-presented"}
MAIN = ("X", "+", "X→+", "+→X", "=", "‖")
CCOL = {"X": "#b2182b", "+→X": "#f4511e", "+": "#e08214", "X→+": "#f6c141", "=": "#4d4d4d", "‖": "#9a9a9a",
        "=→‖": "#bdbdbd", "‖→=": "#d4d4d4", "none": "#e0e0e0"}
PATCOL = {"X": "#b2182b", "+": "#e08214", "=": "#4d4d4d", "‖": "#9a9a9a", "X∪+": "#8c2d04", "=∪‖": "#252525"}
EPOCHS_H = (0.5, 1.5, 3.0, 6.0)
EPOCH_LEN_H = 19 * 90 / 3600.0
N_EV = 20
SWR = 200.0                     # ms in an event at which the trigger cells fire
WIN = (190.0, 290.0)            # event window shown in rasters (ms)
GROUPS = [("PYR", g) for g in ("X", "+", "=", "‖")] + [("BC", None), ("EC", None), ("DG", None), ("SWT", None)]
GCOL = {"PYR X": "#b2182b", "PYR +": "#e08214", "PYR =": "#4d4d4d", "PYR ‖": "#9a9a9a", "BC": "#7b4a12",
        "EC": "#b8860b", "DG": "#6b6b3a", "SWT": "#8e44ad"}
GCOL_COLD = {"PYR X": "#08306b", "PYR +": "#1f78b4", "PYR =": "#41b6c4", "PYR ‖": "#7fcdbb", "BC": "#253494",
             "EC": "#5e81ac", "DG": "#2c7f7f", "SWT": "#6a51a3"}
GPAL = {"STC": GCOL, "STP only": GCOL_COLD}
GDESC = {"PYR X": "pyramidal, X (DA)", "PYR +": "pyramidal, + (5-HT)", "PYR =": "pyramidal, =",
         "PYR ‖": "pyramidal, ‖", "BC": "basket cells", "EC": "EC input", "DG": "DG / mossy fibres",
         "SWT": "SWR trigger"}
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})


def group_keys(typ, grp):
    if typ == "PYR":
        return [("PYR", c) for c in PATTERNS[grp]]
    if typ == "BC":
        return [("BC", c) for c in CELL_IDS]
    if typ in ("EC", "DG"):
        return [(typ, k) for k in ("X", "+", "=", "‖", "X∪+", "=∪‖")]
    return [("SWT", i) for i in range(10)]


def gname(typ, grp):
    return f"PYR {grp}" if grp else typ


def W_series(d, k):
    t = np.asarray(d["slow_t"]) / 3600.0
    return t, np.array([1 + a["syn:" + k] + b["syn:" + k] for a, b in zip(d["slow_Tt"], d["slow_z"])])


def comp_series(d, k, which):
    t = np.asarray(d["slow_t"]) / 3600.0
    return t, np.array([x["syn:" + k] for x in d["slow_" + which]])


def shade_epochs(ax, t0=0.0, t1=8.0):
    for e in EPOCHS_H:
        if e < t1 and e + EPOCH_LEN_H > t0:
            ax.axvspan(e, e + EPOCH_LEN_H, color="#f2e6c9", lw=0, zorder=0)


def raster(ax, blocks, ms_scale=1.0, label=True, pal=None):
    """blocks: list of (offset, spikes dict, t0, t1); spikes at offset + (t - t0) * ms_scale."""
    y, ticks = 0, []
    for typ, grp in GROUPS:
        keys = group_keys(typ, grp)
        for i, key in enumerate(keys):
            xs = []
            for off, sp, t0, t1 in blocks:
                st = np.asarray(sp.get(key, []))
                st = st[(st >= t0) & (st <= t1)]
                xs.append(off + (st - t0) * ms_scale)
            xs = np.concatenate(xs) if xs else np.array([])
            ax.plot(xs, np.full(xs.size, y + i), "|", ms=2.0, mew=0.6, color=(pal or GCOL)[gname(typ, grp)])
        ticks.append((y + len(keys) / 2, f"{gname(typ, grp)} ({len(keys)})"))
        y += len(keys) + 2
    if label:
        ax.set_yticks([a for a, _ in ticks], [b for _, b in ticks], fontsize=6)
    else:
        ax.set_yticks([])
    ax.set_ylim(-1, y)
    ax.invert_yaxis()


def cbar(ax, x, h, w, cond, label=None, color=None):
    """bar in the colour code: PRP block hatched with a dashed edge, others filled."""
    c = color or CCOND[cond]
    if cond == "PRP block":
        return ax.bar(x, h, w, facecolor="white", edgecolor=c, hatch="////", lw=0.9, ls="--", label=label)
    return ax.bar(x, h, w, color=c, label=label)


def group_counts(spikes, t0, t1):
    """mean spikes per cell and fraction of cells firing, per group."""
    out = {}
    for typ, grp in GROUPS:
        n = [int(np.sum((np.asarray(spikes.get(k, [])) >= t0) & (np.asarray(spikes.get(k, [])) < t1)))
             for k in group_keys(typ, grp)]
        out[gname(typ, grp)] = (float(np.mean(n)), float(np.mean(np.array(n) > 0)))
    return out


def epoch_events(d, ep):
    return d["events"][ep * N_EV:(ep + 1) * N_EV]


def mean_v(events, key):
    vs = [np.asarray(e["v"][key], float) for e in events if key in e["v"]]
    n = min(len(v) for v in vs)
    return np.mean([v[:n] for v in vs], axis=0)


# ------------------------------------------------------------------------------------------------------------------
def fig_activity(D, ep, tag, title, fname, nums, enc=False):
    """Rasters of STC and STP-only runs for the events of one epoch (and encoding), mean potentials, group counts."""
    conds = ("STC", "STP only", "PRP block")
    fig = plt.figure(figsize=(11, 10.5 if enc else 9))
    rows = [1.5] if enc else []
    rows += [1.5, 1.5, 1.1]
    gs = fig.add_gridspec(len(rows), 2, height_ratios=rows, width_ratios=[3, 1.2])
    r = 0
    panel = iter("abcdefghij")
    if enc:
        e = D["STC"]["enc"]
        ax = fig.add_subplot(gs[r, 0])
        raster(ax, [(0.0, e["spikes"], 0, e["t_enc_ms"])], 1 / 1000)
        for k, ton in e["enc_on"].items():
            ax.axvline(ton / 1000, color=PATCOL[k], lw=0.6, alpha=0.5)
            ax.text(ton / 1000, -1.5, k, color=PATCOL[k], fontsize=7)
        ax.set_xlabel("time from the start of encoding (s)")
        ax.set_title(f"({next(panel)}) encoding, STC run: every cell, grouped by type and pattern (each pattern "
                     "presented 3 × 100 ms)", fontsize=8)
        ax = fig.add_subplot(gs[r, 1])
        t = e["t"] / 1000.0
        for typ, grp in GROUPS[:5]:
            g = gname(typ, grp)
            vs = [np.asarray(e["v"][k], float) for k in group_keys(typ, grp) if k in e["v"]]
            n = min(len(t), *(len(v) for v in vs))
            ax.plot(t[:n], np.mean([v[:n] for v in vs], 0), lw=0.4, color=GCOL[g], label=g, alpha=0.8)
        ax.set_ylim(-80, 0)
        ax.set_xlabel("s")
        ax.set_ylabel("group mean V (mV)")
        ax.set_title(f"({next(panel)}) mean membrane potential, encoding", fontsize=8)
        ax.legend(frameon=False, fontsize=5.5)
        r += 1
    for cond in ("STC", "STP only"):
        evs = epoch_events(D[cond], ep)
        L = WIN[1] - WIN[0]
        ax = fig.add_subplot(gs[r, 0])
        raster(ax, [(i * (L + 15), ev["spikes"], *WIN) for i, ev in enumerate(evs)], pal=GPAL[cond])
        for i, ev in enumerate(evs):
            x0 = i * (L + 15)
            ax.axvspan(x0, x0 + L, color="#f6f6f6", lw=0, zorder=0)
            lab = ",".join(ev["replayed"]) if ev["replayed"] else ""
            ax.text(x0 + L / 2, -1.5, lab, ha="center", fontsize=5.5, color="#8e44ad")
        ax.set_xticks([i * (L + 15) + L / 2 for i in range(len(evs))], [str(i + 1) for i in range(len(evs))],
                      fontsize=6)
        ax.set_xlabel(f"event in epoch {ep + 1} (each {WIN[0]:g}-{WIN[1]:g} ms of the 450-ms event; trigger at "
                      f"{SWR:g} ms); purple: pattern replayed")
        h0 = evs[0]["t_s"] / 3600
        ax.set_title(f"({next(panel)}) replay epoch {ep + 1} ({h0:.1f}-{h0 + EPOCH_LEN_H:.1f} h), {cond} run"
                     f"{' (cold colours)' if cond == 'STP only' else ''}",
                     fontsize=8)
        ax = fig.add_subplot(gs[r, 1])
        t = np.asarray(evs[0]["t"], float)
        for typ, grp in GROUPS[:5]:
            g = gname(typ, grp)
            v = np.mean([mean_v(evs, k) for k in group_keys(typ, grp)], 0)
            ax.plot(t[:len(v)], v, lw=0.8, color=GPAL[cond][g], label=g)
        ax.set_xlim(*WIN)
        ax.set_xlabel("ms in event")
        ax.set_ylabel("group mean V (mV)")
        ax.set_title(f"({next(panel)}) mean V over the 20 events, {cond}", fontsize=8)
        ax.legend(frameon=False, fontsize=5.5)
        r += 1
    # group counts per condition
    ax = fig.add_subplot(gs[r, :])
    gl = [gname(*g) for g in GROUPS]
    x = np.arange(len(gl))
    wbar = 0.26
    nums[tag] = {}
    for j, cond in enumerate(conds):
        evs = epoch_events(D[cond], ep)
        c = [group_counts(ev["spikes"], SWR - 10, 440) for ev in evs]
        m = [np.mean([ci[g][0] for ci in c]) for g in gl]
        f = [np.mean([ci[g][1] for ci in c]) for g in gl]
        nums[tag][cond] = {g: dict(spikes_per_cell=round(float(a), 3), frac_firing=round(float(b), 3))
                           for g, a, b in zip(gl, m, f)}
        nums[tag][cond]["n_replayed"] = int(sum(bool(ev["replayed"]) for ev in evs))
        nums[tag][cond]["mean_active_pyr"] = round(float(np.mean([ev["n_active"] for ev in evs])), 2)
        cbar(ax, x + (j - 1) * wbar, m, wbar * 0.92, cond,
             label=f"{cond}: {nums[tag][cond]['n_replayed']} of 20 events replay a pattern, "
                     f"{nums[tag][cond]['mean_active_pyr']:.1f} of 25 PYR active")
    ax.set_xticks(x, [f"{g}\n{GDESC[g]}" for g in gl], fontsize=6)
    ax.set_ylabel("spikes per cell per event")
    ax.set_ylim(0, ax.get_ylim()[1] * 1.45)
    ax.set_title(f"({next(panel)}) spikes per cell in an event (190-440 ms), mean over the 20 events of epoch {ep + 1}",
                 fontsize=8)
    ax.legend(frameon=False, fontsize=6, loc="upper center", ncol=3)
    fig.suptitle(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / fname, dpi=160)
    plt.close(fig)


# ------------------------------------------------------------------------------------------------------------------
def fig_before_replay(D, nums):
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 3.9), gridspec_kw=dict(width_ratios=[1.3, 1.1, 1]))
    ax = axes[0]
    for cond in ("STC", "STP only"):
        d = D[cond]
        e = d["enc"]
        tt = np.arange(e["Tt_trace"].shape[1]) * 5.0 / 1000.0
        for k in MAIN:
            ax.plot(tt, e["Tt_trace"][d["masks"]["syn:" + k]].mean(0) + 1, color=CCOL[k] if cond == "STC" else COLD,
                    lw=1.2, label=LAB[k] if cond == "STC" else ("STP only, all classes" if k == "X" else None))
    e = D["STC"]["enc"]
    for k, ton in e["enc_on"].items():
        ax.axvline(ton / 1000, color=PATCOL[k], lw=0.6, alpha=0.6)
        ax.text(ton / 1000, 1.74, k, color=PATCOL[k], fontsize=7)
    ax.set_xlabel("time from the start of encoding (s)")
    ax.set_ylabel("W = 1 + T̃ (z = 0 during encoding)")
    ax.set_title("(a) encoding: tags set in every presentation\n(warm: STC by class, cold: STP only)", fontsize=8)
    ax.set_ylim(0.6, 1.8)
    ax.legend(frameon=False, fontsize=5.5, ncol=2, loc="lower left")
    ax = axes[1]
    for cond in ("STC", "STP only"):
        for k in MAIN:
            t, w = W_series(D[cond], k)
            s = t <= 0.5
            ax.plot(t[s] * 60, w[s], color=CCOL[k] if cond == "STC" else COLD, lw=1.4)
    for p in D["STC"]["pulses"]:
        ax.axvspan(p["t_on_s"] / 60, (p["t_on_s"] + p["dur_s"]) / 60, ymin=0.03 if p["source"] == "DA" else 0.0,
                   ymax=0.06 if p["source"] == "DA" else 0.03,
                   color=CCOL["X"] if p["source"] == "DA" else CCOL["+"], lw=0)
    ax.set_xlabel("minutes from encoding (first replay at 30 min)")
    ax.set_ylabel("W = 1 + T̃ + z")
    ax.set_ylim(0.95, 1.75)
    ax.set_title("(b) offline, before the first replay\n(warm: STC, cold: STP only; bottom bars: DA red, 5-HT orange)",
                 fontsize=8)
    ax = axes[2]
    for k in MAIN:
        t, Tt = comp_series(D["STC"], k, "Tt")
        _, z = comp_series(D["STC"], k, "z")
        s = t <= 0.5
        ax.plot(t[s] * 60, Tt[s], color=CCOL[k], ls="-", lw=1.1)
        ax.plot(t[s] * 60, z[s], color=CCOL[k], lw=2.6, alpha=0.4)
    ax.axhline(0, color="0.7", lw=0.5)
    ax.set_xlabel("minutes from encoding")
    ax.set_ylabel("class mean")
    ax.set_title("(c) STC: tag T̃ (thin) turns into captured z (thick)", fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "fig_W1_before_replay.png", dpi=160)
    plt.close(fig)
    nums["W_before_replay"] = {cond: {k: {f"{m:g} min": round(float(np.interp(m / 60, *W_series(D[cond], k))), 4)
                                          for m in (0.25, 5, 10, 20, 30)} for k in MAIN}
                               for cond in ("STC", "STP only", "PRP block")}
    nums["W_end_of_encoding"] = {cond: {k: round(float(D[cond]["enc"]["Tt_trace"][D[cond]["masks"]["syn:" + k]][:, -1]
                                                       .mean() + 1), 4) for k in MAIN} for cond in ("STC", "STP only")}


def fig_during_replay(D, nums):
    fig, axes = plt.subplots(2, 1, figsize=(11.5, 6.8), gridspec_kw=dict(height_ratios=[1.6, 1]))
    ax = axes[0]
    nev = len(D["STC"]["events"])
    for cond in ("STC", "STP only", "PRP block"):
        d = D[cond]
        ls = LSCOND[cond]
        for k in (MAIN if cond != "STP only" else MAIN[:1]):
            m = d["masks"]["syn:" + k]
            y = []
            for e in d["events"]:
                y += [e["W_before"][m].mean(), e["W_after"][m].mean()]
            x = np.repeat(np.arange(nev), 2) + np.tile([0.0, 0.8], nev)
            ax.plot(x + np.repeat(np.arange(nev) // N_EV, 2) * 3, y, color=CCOL[k] if cond != "STP only" else COLD,
                    ls=ls, lw=1.2 if cond != "PRP block" else 1.0,
                    label=LAB[k] if cond == "STC" else ("STP only, all classes" if cond == "STP only" else None))
    for ep in range(4):
        x0 = ep * (N_EV + 3)
        h0 = EPOCHS_H[ep]
        ax.text(x0 + N_EV / 2, 1.78, f"epoch {ep + 1} ({h0:g} h)", ha="center", fontsize=7)
    ax.set_xticks([ep * (N_EV + 3) + i for ep in range(4) for i in (0, 9, 19)],
                  [str(i + 1) for ep in range(4) for i in (0, 9, 19)], fontsize=6)
    ax.set_xlabel("event number within each epoch (gaps of 90 s between events and hours between epochs are cut)")
    ax.set_ylabel("W = 1 + T̃ + z")
    ax.set_ylim(0.6, 1.85)
    ax.set_title("(a) W of each class before and after every replay event: STC (warm, solid), PRP block (warm, "
                 "dashed), STP only (cold)", fontsize=8)
    ax.legend(frameon=False, fontsize=6, ncol=7, loc="lower center")
    ax = axes[1]
    nums["replay_dW_x1e3"] = {}
    wbar = 0.065
    for j, k in enumerate(MAIN):
        for cond, sh in (("STC", -0.5), ("PRP block", 0.5)):
            d = D[cond]
            m = d["masks"]["syn:" + k]
            s = [sum(float(np.mean(e["W_after"][m] - e["W_before"][m])) for e in epoch_events(d, ep)) for ep in range(4)]
            nums["replay_dW_x1e3"].setdefault(cond, {})[k] = [round(x * 1000, 3) for x in s]
            cbar(ax, np.arange(4) + (j - 2.5) * 2 * wbar + sh * wbar, np.array(s) * 1000, wbar * 0.95, cond,
                 label=LAB[k] if cond == "STC" else None, color=CCOL[k])
    d = D["STP only"]
    nums["replay_dW_x1e3"]["STP only"] = {k: [round(sum(float(np.mean(e["W_after"][d["masks"]["syn:" + k]] -
                                                                     e["W_before"][d["masks"]["syn:" + k]]))
                                                    for e in epoch_events(d, ep)) * 1000, 3) for ep in range(4)]
                                        for k in MAIN}
    ax.axhline(0, color="0.5", lw=0.6)
    ax.set_xticks(range(4), [f"epoch {i + 1} ({h:g} h)" for i, h in enumerate(EPOCHS_H)])
    ax.set_ylabel("Σ ΔW in the 20 events (× 10⁻³)")
    ax.set_title("(b) total change of W by replay in each epoch, class mean: STC (filled), PRP block (dashed, hatched); "
                 "STP only is 0", fontsize=8)
    ax.legend(frameon=False, fontsize=6, ncol=3)
    fig.tight_layout()
    fig.savefig(OUT / "fig_W2_during_replay.png", dpi=160)
    plt.close(fig)


def light_W8(cond, k):
    out = []
    for s in SEEDS:
        d = load(s, LIGHT[cond])
        if d is None and s == 1:
            d = load(1, TR[cond])
        if d is not None:
            out.append(float(1 + d["Tt_final"][d["masks"]["syn:" + k]].mean() + d["z_final"][d["masks"]["syn:" + k]]
                             .mean()))
    return np.array(out)


def fig_whole(D, nums):
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.2), gridspec_kw=dict(width_ratios=[1.7, 1]))
    ax = axes[0]
    shade_epochs(ax)
    for cond, lw in (("STC", 1.4), ("no replay", 1.0), ("PRP block", 1.0), ("STP only", 1.4)):
        for k in (MAIN if cond != "STP only" else MAIN[:1]):
            t, w = W_series(D[cond], k)
            ax.plot(t, w, color=CCOL[k] if cond != "STP only" else COLD, ls=LSCOND[cond], lw=lw,
                    label=LAB[k] if cond == "STC" else ("STP only, all classes" if cond == "STP only" else None))
    ax.set_xlabel("time from encoding (h); shaded: replay epochs")
    ax.set_ylabel("W = 1 + T̃ + z")
    ax.set_title("(a) seed 1, whole run: STC (warm, solid), no replay (warm, dotted), PRP block (warm, dashed), "
                 "STP only (cold)", fontsize=8)
    ax.legend(frameon=False, fontsize=6, ncol=2)
    ax = axes[1]
    conds = ("STC", "no replay", "PRP block", "STP only")
    x = np.arange(len(MAIN))
    wbar = 0.2
    nums["W8_5seeds"] = {}
    for j, cond in enumerate(conds):
        vals = [light_W8(cond, k) for k in MAIN]
        nums["W8_5seeds"][cond] = {k: dict(mean=round(float(v.mean()), 4), sd=round(float(v.std()), 4), n=int(v.size))
                                   for k, v in zip(MAIN, vals)}
        cbar(ax, x + (j - 1.5) * wbar, [v.mean() for v in vals], wbar * 0.92, cond, label=cond)
        for i, v in enumerate(vals):
            ax.plot(np.full(v.size, x[i] + (j - 1.5) * wbar), v, ".", ms=2.5, color="k")
    ax.axhline(1, color="0.5", lw=0.6)
    ax.set_xticks(x, [LAB[k] for k in MAIN], fontsize=6, rotation=20)
    ax.set_ylim(0.8, 1.7)
    ax.set_ylabel("W at 8 h (class mean)")
    ax.set_title("(b) W at 8 h, 5 seeds (dots: seeds)", fontsize=8)
    ax.legend(frameon=False, fontsize=6)
    fig.tight_layout()
    fig.savefig(OUT / "fig_W3_whole.png", dpi=160)
    plt.close(fig)
    nums["W_seed1"] = {cond: {k: {f"{h:g} h": round(float(np.interp(h, *W_series(D[cond], k))), 4)
                                  for h in (0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0)} for k in MAIN} for cond in TR}


# ------------------------------------------------------------------------------------------------------------------
def fig_prp(D, nums):
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.2))
    for ax, k_set, ttl in ((axes[0, 0], ("X", "+→X"), "DA-gated"), (axes[0, 1], ("+", "X→+"), "5-HT-gated")):
        shade_epochs(ax)
        for cond in ("STC", "PRP block"):
            ls = LSCOND[cond]
            for k in k_set:
                t, Tt = comp_series(D[cond], k, "Tt")
                _, z = comp_series(D[cond], k, "z")
                ax.plot(t, Tt, color=CCOL[k], ls=ls, lw=1.0, label=f"{LAB[k]} T̃, {cond}")
                if cond == "STC":
                    ax.plot(t, z, color=CCOL[k], ls="-", lw=2.2, alpha=0.4, label=f"{LAB[k]} z, STC")
        ax.axhline(0, color="0.6", lw=0.5)
        ax.set_xlabel("time from encoding (h)")
        ax.set_ylabel("class mean")
        ax.set_title(f"({'a' if ttl == 'DA-gated' else 'b'}) {ttl}: tag T̃ (thin; solid STC, dashed PRP block) "
                     "and captured z (thick)", fontsize=8)
        ax.legend(frameon=False, fontsize=5.5)
        ax.set_xscale("symlog", linthresh=0.5)
        ax.set_xlim(0, 8)
        ax.set_xticks([0, 0.25, 0.5, 1, 2, 4, 8], ["0", "0.25", "0.5", "1", "2", "4", "8"])
    ax = axes[1, 0]
    x = np.arange(len(MAIN))
    wbar = 0.38
    for j, cond in enumerate(("STC", "PRP block")):
        vals = [light_W8(cond, k) for k in MAIN]
        cbar(ax, x + (j - 0.5) * wbar, [v.mean() - 1 for v in vals], wbar * 0.92, cond, label=cond)
        for i, v in enumerate(vals):
            ax.plot(np.full(v.size, x[i] + (j - 0.5) * wbar), v - 1, ".", ms=2.5, color="k")
    ax.axhline(0, color="0.5", lw=0.6)
    ax.set_xticks(x, [LAB[k] for k in MAIN], fontsize=6, rotation=20)
    ax.set_ylabel("W − 1 at 8 h")
    ax.set_title("(c) late weight change at 8 h, 5 seeds: with PRPs vs PRP block", fontsize=8)
    ax.legend(frameon=False, fontsize=6)
    ax = axes[1, 1]
    for cond in ("STC", "PRP block", "STP only"):
        na = [e["n_active"] for e in D[cond]["events"]]
        ax.plot(np.arange(1, len(na) + 1), na, marker=".", ls=LSCOND[cond], ms=3, lw=0.8, color=CCOND[cond],
                label=cond)
    for ep in range(1, 4):
        ax.axvline(ep * N_EV + 0.5, color="0.8", lw=0.6)
    ax.set_xlabel("replay event (20 per epoch at 0.5, 1.5, 3, 6 h)")
    ax.set_ylabel("pyramidal cells active (of 25)")
    ax.set_title("(d) seed 1: cells recruited by each replay event", fontsize=8)
    ax.legend(frameon=False, fontsize=6)
    fig.tight_layout()
    fig.savefig(OUT / "fig_P1_prp_block.png", dpi=160)
    plt.close(fig)
    nums["Tt_z_seed1"] = {cond: {k: {f"{h:g} h": dict(Tt=round(float(np.interp(h, *comp_series(D[cond], k, "Tt"))), 4),
                                                      z=round(float(np.interp(h, *comp_series(D[cond], k, "z"))), 4))
                                     for h in (0.0, 0.5, 1.0, 2.0, 4.0, 8.0)} for k in MAIN}
                          for cond in ("STC", "PRP block")}
    nums["P_G_seed1"] = {cond: dict(P_max=round(float(np.max(D[cond]["slow_P"])), 4),
                                    G_max=round(float(np.max(D[cond]["slow_G"])), 4))
                         for cond in ("STC", "PRP block")}
    nums["n_active_by_epoch"] = {cond: [round(float(np.mean([e["n_active"] for e in epoch_events(D[cond], ep)])), 2)
                                        for ep in range(4)] for cond in ("STC", "PRP block", "STP only")}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    D = {c: load(1, s) for c, s in TR.items()}
    missing = [c for c, d in D.items() if d is None]
    if missing:
        raise SystemExit(f"missing trace runs: {missing}")
    nums = {}
    fig_activity(D, 0, "activity_beginning", "Beginning: encoding and the first replay epoch (0.5 h), seed 1",
                 "fig_A1_activity_beginning.png", nums, enc=True)
    fig_activity(D, 2, "activity_middle", "Middle: replay epoch 3 (3.0 h), seed 1", "fig_A2_activity_middle.png", nums)
    fig_activity(D, 3, "activity_end", "End: replay epoch 4 (6.0 h), seed 1", "fig_A3_activity_end.png", nums)
    fig_before_replay(D, nums)
    fig_during_replay(D, nums)
    fig_whole(D, nums)
    fig_prp(D, nums)
    (OUT / "numbers.json").write_text(json.dumps(nums, indent=1, ensure_ascii=False))
    print("saved", OUT)


if __name__ == "__main__":
    main()

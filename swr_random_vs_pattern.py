"""SWR test: does a cue of a stored pattern's own cells complete that pattern better than an equal number of
random cells?

In the pilot an SWR event is seeded by firing 4 of the 10 SWT trigger cells, which reach PYR sparsely (p8_prob),
so the event starts from three to eight cells nobody chose. Whatever pattern then appears is read out as a
replay. That readout has a null (replay_stats.py asks whether the count beats hypergeometric chance), but
nothing has ever asked the question the other way round: is the pattern in the output because the recurrent
weights completed it, or because the random seed happened to land on it?

This bench asks it directly. Both arms are cued through Circuit.schedule_cue, with the P8 weight and jitter,
so they differ in one thing only -- which cells are cued:

  pattern    a fraction f of basic pattern k's own cells, for each of X, +, =, ‖
  random     the same number of cells, drawn uniformly from all 25

and the cue size is swept, f in FRACS, because one cue size cannot settle the question: a cue of two cells
failing to recruit anything might mean the weights do not complete patterns, or just that two cells are too
few. Sweeping f from a quarter of the pattern to three quarters separates those.

and each arm runs on two circuits:

  encoded    the patterns were encoded, so W = 1 + Tt + z carries them
  naive      no encoding at all, W = 1 everywhere: the fixed connectivity and nothing else

Every event restarts from the same post-encoding state (Tt, z held fixed between events) and gets its own
background-noise stream, so the events are independent samples of one set of weights rather than a drifting
sequence; this bench is about network dynamics, not about plasticity accumulating over a night.

Readouts per event, for the pattern k the cue was built from or size-matched to:
  completion   fraction of k's cells that fire, counting only cells the cue did not drive directly
  intrusion    fraction of the cells outside k that fire
  n_active     cells firing in the window; >= RUNAWAY is a runaway event, reported but kept out of the means

Cue weight. A cue has to fire the cells it names, or the arms differ in nothing. The P8 weight itself does
not: at w_swt = 0.006 a single synapse is subthreshold and 0 of 3 cued cells fired in 3 of 3 test events,
which is why the first run of this bench came back all zeros. Threshold is between there and 0.015, where 3
of 3 fire in 3 of 3 events and every weight up to 0.25 does the same. CUE_W is 0.015, the lowest weight that
works, so the cue fires its own cells and adds as little as possible beyond them. On a naive circuit it
recruits exactly zero cells beyond the cue, at every weight tested -- so anything above the cue size in the
encoded arm came from the stored weights.

Writes results/layout_B/swr_random_vs_pattern[_s{seed}].json and fig_swr_random_vs_pattern.png.
Usage: TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python swr_random_vs_pattern.py --seed 1   (one seed)
       TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python swr_random_vs_pattern.py --merge    (join + figure)
       TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python swr_random_vs_pattern.py --figure-only
Seeds run as separate processes (one NEURON run per process, one thread each); --merge joins their JSON.
"""
import argparse
import glob
import json
import math
import os
from math import comb

# One thread per process, as in weak_drive_sweep.py: a NEURON run gets nothing from a threaded BLAS.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import pathlib  # noqa: E402

import numpy as np  # noqa: E402

from circuit import BASIC, CELL_IDS, PATTERNS, PATTERN_ORDER, ROOT  # noqa: E402

RES = ROOT / "results" / "layout_B"
OUT = RES / "swr_random_vs_pattern.json"
ENC_START_MS, ENC_STEP_MS = 300.0, 2300.0
EVENT_MS, SWR_AT_MS = 450.0, 200.0
RUNAWAY = 23                      # the pilot's own threshold: at this many cells the event is not a replay
CUE_W = 0.015                     # calibrated; see the header. w_swt = 0.006 is subthreshold for one synapse.
FRACS = (0.25, 0.5, 0.75)         # fraction of the pattern that the cue drives directly
# --sweep: the brain-state constants of the replay block, both marked free in circuit.py. The cue arms recruit
# nothing at the calibrated pair (2.0, 2.5), and the obvious suspicion is that completion is inhibited out of
# existence rather than absent. INH 0.0 is no basket-cell inhibition at all, the most permissive setting the
# circuit allows; P1 10.0 is four times the calibrated recurrent gain.
SWEEP_INH = (0.0, 0.5, 1.0, 2.0)  # replay_inh_scale; 2.0 is the calibrated value
SWEEP_P1 = (2.5, 5.0, 10.0)       # replay_p1_scale; 2.5 is the calibrated value
SWEEP_FRAC = 0.5                  # one cue size for the sweep: half the pattern
# --w8h: the pilot's own trigger on the weights each condition ended its 8 h with, read from the saved pilot
# runs. STC captures in the modulated patterns (W of X and + about 1.5 at 8 h, = and ‖ about 1.0); the PRP
# block and no-STC end with W = 1 everywhere. Asks whether capture changes which cells a replay lights.
W8H_CONDS = (("STC", "_mod10_gate30"), ("PRP block", "_mod10_gate30_prpblock"),
             ("no STC", "_mod10_gate30_nostc"))
# --broad: the focal cue of the arms above, plus one subthreshold input to every cell, which is the regime the
# SWT trigger works in (one P8 input is subthreshold and cells fire where inputs coincide). Calibrated on the
# 8 h weights, seeds 1 and 2, six events a level, one input to every cell and no cue: cells lit of 25 were
# 0.1 at 0.007, 0.8 at 0.008, about 2 at 0.009, 2.5 at 0.010, 6-11 at 0.011 (often runaway), and nearly all
# at 0.012, the same on the STC and the no-STC weights to within a cell. The three levels below run from
# barely primed to just under that cliff, so the cue lands on a network near threshold but not igniting.
BROAD_W = (0.008, 0.009, 0.010)
BROAD_CONDS = ("STC", "no STC")
ARMS = ("pattern", "random")
CIRCUITS = ("encoded", "naive")


def cue_size(k, f):
    """Fraction f of pattern k's cells: at least one, and always at least one left over to complete."""
    return max(1, min(len(PATTERNS[k]) - 1, round(f * len(PATTERNS[k]))))


def one_seed(seed, n_events):
    """Encode once, then run every arm x circuit x pattern from the same stored weights."""
    from circuit import Circuit, CircuitParams
    circ = Circuit(CircuitParams(seed=seed))
    n = len(circ.p1)
    Tt0, z0 = np.zeros(n, np.float64), np.zeros(n, np.float64)
    P0 = np.zeros(len(CELL_IDS), np.float64)

    # --- encoding, exactly as run_pilot.py does it -----------------------------------------------------------
    circ.set_state(replay=False)
    for i, k in enumerate(PATTERN_ORDER):
        circ.schedule_encoding(k, ENC_START_MS + i * ENC_STEP_MS)
    enc = circ.run_block(ENC_START_MS + len(PATTERN_ORDER) * ENC_STEP_MS, Tt0, z0, P0, block=0)
    circ.clear_schedules()
    state = {"encoded": (enc["Tt"], enc["z"]), "naive": (Tt0, z0)}
    # Diagnostic, printed and stored: if encoding had silently done nothing the encoded arm would be the naive
    # arm under another name, and "no completion on the encoded circuit" would mean nothing at all.
    from circuit import class_synapse_masks
    masks = class_synapse_masks(circ)
    enc_tag = {k: float(enc["Tt"][m].mean()) for k, m in masks.items() if m.any()}
    print(f"seed {seed}  encoded tags: "
          + "  ".join(f"{k} {v:.3f}" for k, v in enc_tag.items()), flush=True)

    rng = np.random.default_rng((seed, 20261219))
    circ.set_state(replay=True)
    rows, block = [], 1
    for which in CIRCUITS:
        Tt, z = state[which]
        for k in BASIC:
            members = set(PATTERNS[k])
            others = [c for c in CELL_IDS if c not in members]
            for f in FRACS:
                n_cue = cue_size(k, f)
                for arm in ARMS:
                    for ev in range(n_events):
                        pool = sorted(members) if arm == "pattern" else sorted(CELL_IDS)
                        cued = set(rng.choice(pool, n_cue, replace=False).tolist())
                        circ.schedule_cue(sorted(cued), SWR_AT_MS, w=CUE_W)
                        # Tt and z go in unchanged every event: each event is an independent sample of one
                        # set of weights, so the arms cannot drift apart through plasticity.
                        r = circ.run_block(EVENT_MS, Tt, z, P0, block=block)
                        circ.clear_schedules()
                        block += 1
                        fired = {c for c in CELL_IDS
                                 if np.any((r["spikes"][("PYR", c)] > SWR_AT_MS - 5)
                                           & (r["spikes"][("PYR", c)] < EVENT_MS - 10))}
                        free = members - cued        # what is left of k for the network to complete
                        out = [c for c in others if c not in cued]
                        rows.append(dict(
                            seed=seed, circuit=which, arm=arm, pattern=k, frac=f, event=ev,
                            n_cue=n_cue, n_active=len(fired), runaway=len(fired) >= RUNAWAY,
                            recruited=len(fired - cued),   # cells the cue did not drive: the whole point
                            completion=len(fired & free) / len(free) if free else float("nan"),
                            intrusion=len(fired & set(out)) / len(out) if out else float("nan"),
                            cued_fired=len(fired & cued) / len(cued)))
            print(f"seed {seed}  {which:7s} {k}  done", flush=True)
    return rows, enc_tag


def summarise(rows):
    """Mean readouts per circuit, arm, cue fraction and pattern, over the events that did not run away."""
    def agg(sel):
        ok = [r for r in sel if not r["runaway"]]
        if not ok:
            return dict(n=len(sel), n_runaway=len(sel), completion=float("nan"), completion_sem=float("nan"),
                        recruited=float("nan"), recruited_sem=float("nan"), intrusion=float("nan"),
                        n_active=float("nan"), cued_fired=float("nan"))
        sem = lambda v: float(np.std(v, ddof=1) / math.sqrt(len(v))) if len(v) > 1 else float("nan")
        c = [r["completion"] for r in ok]
        g = [r["recruited"] for r in ok]
        return dict(n=len(sel), n_runaway=len(sel) - len(ok),
                    completion=float(np.mean(c)), completion_sem=sem(c),
                    recruited=float(np.mean(g)), recruited_sem=sem(g),
                    intrusion=float(np.mean([r["intrusion"] for r in ok])),
                    n_active=float(np.mean([r["n_active"] for r in ok])),
                    cued_fired=float(np.mean([r["cued_fired"] for r in ok])))

    out = {}
    for which in CIRCUITS:
        out[which] = {}
        for arm in ARMS:
            out[which][arm] = {"by_frac": {}, "by_pattern": {}}
            for f in FRACS:
                out[which][arm]["by_frac"][str(f)] = agg(
                    [r for r in rows if r["circuit"] == which and r["arm"] == arm and r["frac"] == f])
            for k in BASIC:
                out[which][arm]["by_pattern"][k] = agg(
                    [r for r in rows if r["circuit"] == which and r["arm"] == arm and r["pattern"] == k])
    return out


def p_chance(nk, draws):
    """P(at least 80% of a pattern of nk cells is in a random draw of `draws` from 25): the null of
    replay_stats.py, used here to ask whether a replay count is more than the active-cell count already gives."""
    need = math.ceil(0.8 * nk)
    return sum(comb(nk, x) * comb(len(CELL_IDS) - nk, draws - x)
               for x in range(need, min(nk, draws) + 1) if 0 <= draws - x <= len(CELL_IDS) - nk) / comb(
        len(CELL_IDS), draws)


def swt_rows():
    """The SWT positive-control events, if --swt has been run."""
    rows = []
    for f in sorted(glob.glob(str(RES / "swr_swt_control_s*.json"))):
        rows += json.loads(pathlib.Path(f).read_text())["events"]
    return rows


def figure(rows, summary):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from palette import C1, CTRL, DA, MODU

    # palette.py: no modulator is involved here, so nothing carries DA's or 5-HT's colour. The pattern cue is
    # the condition under test and the random cue is its control, so the encoded pattern cue is the strong
    # colour and the random cue grey; the naive circuit is the lighter pair.
    STYLE = [(("encoded", "pattern"), DA, "pattern cue, encoded", "-", 2.2),
             (("encoded", "random"), CTRL, "random cue, encoded", "-", 2.2),
             (("naive", "pattern"), MODU, "pattern cue, nothing encoded", (0, (4, 2)), 1.4),
             (("naive", "random"), C1, "random cue, nothing encoded", (0, (1, 1.5)), 1.4)]
    fig, (ax, ax2, ax3, ax4) = plt.subplots(1, 4, figsize=(16.4, 3.9))
    plt.rcParams.update({"font.size": 8})
    x = np.array(FRACS)

    for (which, arm), col, lbl, ls, lw in STYLE:
        by = summary[which][arm]["by_frac"]
        for a, key in ((ax, "recruited"), (ax2, "completion")):
            m = [by[str(f)][key] for f in FRACS]
            e = [by[str(f)][key + "_sem"] for f in FRACS]
            a.errorbar(x, m, yerr=e, fmt="o", ls=ls, ms=4.5, lw=lw, capsize=2.5, color=col,
                       label=lbl if a is ax else None)
    ax.set_title("(a) Cells the cue did not drive", fontsize=9, loc="left")
    ax.set_ylabel("recruited cells per event")
    ax.legend(fontsize=7, frameon=False)
    ax2.set_title("(b) Completion of the cued pattern", fontsize=9, loc="left")
    ax2.set_ylabel("fraction of the uncued members that fire")
    # Fixed axes. These readouts are flat at zero, and on an auto-scaled axis a mean of 0.02 cells fills the
    # panel and reads as an effect. The scales below are the ones the quantities would occupy if the network
    # completed patterns at all: a full pattern's worth of recruited cells, and completion from none to all.
    ax.set_ylim(0, max(len(PATTERNS[k]) for k in BASIC) * 0.5)
    ax2.set_ylim(0, 1)
    for a, note in ((ax, "a completed pattern would reach the top of this axis"),
                    (ax2, "1.0 = the pattern completes every time")):
        a.annotate(note, (0.5, 0.94), xycoords="axes fraction", ha="center", fontsize=6.5, color="0.35")
    for a in (ax, ax2):
        a.set_xlabel("fraction of the pattern driven by the cue")
        a.set_xticks(x)

    # (c) per pattern, at every cue size pooled: the difference the test exists to measure
    xs = np.arange(len(BASIC))
    for which, col, lbl in (("encoded", DA, "encoded"), ("naive", C1, "nothing encoded")):
        d = [summary[which]["pattern"]["by_pattern"][k]["completion"]
             - summary[which]["random"]["by_pattern"][k]["completion"] for k in BASIC]
        ax3.plot(xs, d, "-o", ms=5, lw=1.8, color=col, label=lbl)
    ax3.axhline(0, color="k", lw=0.7)
    ax3.set_xticks(xs, [f"{k}\n({len(PATTERNS[k])} cells)" for k in BASIC])
    ax3.set_ylabel("completion, pattern cue − random cue")
    ax3.set_ylim(-1, 1)
    ax3.annotate("+1 = the pattern cue always completes and the random cue never does",
                 (0.5, 0.94), xycoords="axes fraction", ha="center", fontsize=6.5, color="0.35")
    ax3.set_title("(c) What cueing the pattern itself buys", fontsize=9, loc="left")
    ax3.legend(fontsize=7, frameon=False)

    # (d) the positive control: the pilot's own trigger, which does respond to the learned weights
    ctrl = swt_rows()
    if ctrl:
        obs, exp, means = {}, {}, {}
        for which in CIRCUITS:
            sel = [r for r in ctrl if r["circuit"] == which and not r["runaway"]]
            means[which] = float(np.mean([r["n_active"] for r in sel]))
            obs[which] = [sum(r["frac"][k] >= 0.8 for r in sel) for k in BASIC]
            exp[which] = [sum(p_chance(len(PATTERNS[k]), r["n_active"]) for r in sel) for k in BASIC]
        xs = np.arange(len(BASIC))
        ax4.bar(xs - 0.2, [o / e if e else np.nan for o, e in zip(obs["encoded"], exp["encoded"])], 0.4,
                color=DA, edgecolor="k", linewidth=0.4, label=f"encoded ({means['encoded']:.1f} cells/event)")
        ax4.bar(xs + 0.2, [o / e if e else np.nan for o, e in zip(obs["naive"], exp["naive"])], 0.4,
                color=C1, edgecolor="k", linewidth=0.4, hatch="//",
                label=f"nothing encoded ({means['naive']:.1f} cells/event)")
        ax4.axhline(1, color="k", lw=0.9)
        ax4.annotate("1.0 = exactly what chance gives for that many active cells",
                     (0.5, 0.94), xycoords="axes fraction", ha="center", fontsize=6.5, color="0.35")
        ax4.set_xticks(xs, list(BASIC))
        ax4.set_ylim(0, 2)
        ax4.set_ylabel("replays observed / expected by chance")
        ax4.set_title("(d) Control: the pilot's own trigger", fontsize=9, loc="left")
        ax4.legend(fontsize=7, frameon=False, loc="upper right", bbox_to_anchor=(1.0, 0.92))

    for a in (ax, ax2, ax3, ax4):
        a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(RES / "fig_swr_random_vs_pattern.png", dpi=170)
    print(f"saved {RES / 'fig_swr_random_vs_pattern.png'}")


def sweep_figure():
    """Draw the replay_inh_scale x replay_p1_scale sweep: does any setting of the two free constants give
    pattern completion? Panels (a) and (b) say what the network is doing at each point, (c) whether the
    pattern cue beats the random one there."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rows = []
    for f in sorted(glob.glob(str(RES / "swr_inhibition_sweep_s*.json"))):
        rows += json.loads(pathlib.Path(f).read_text())["events"]
    if not rows:
        print("no sweep results")
        return
    INH = sorted({r["inh"] for r in rows})
    P1 = sorted({r["p1"] for r in rows})
    SEEDS = sorted({r["seed"] for r in rows})
    # Inhibition levels carry no modulator meaning, so they are greys, darkest for the calibrated 2.0.
    GREY = {i: c for i, c in zip(INH, ("#b0b0b0", "#8a8a8a", "#5f5f5f", "#1a1a1a"))}

    fig, (ax, ax2, ax3) = plt.subplots(1, 3, figsize=(12.6, 3.9))
    plt.rcParams.update({"font.size": 8})
    for i in INH:
        act = [np.mean([r["n_active"] for r in rows if r["inh"] == i and r["p1"] == p_]) for p_ in P1]
        run = [np.mean([r["runaway"] for r in rows if r["inh"] == i and r["p1"] == p_]) for p_ in P1]
        lbl = f"inhibition {i:g}" + (" (calibrated)" if i == 2.0 else "")
        ax.plot(P1, act, "-o", ms=5, lw=1.8, color=GREY[i], label=lbl)
        ax2.plot(P1, run, "-o", ms=5, lw=1.8, color=GREY[i])
    ax.axhline(len(CELL_IDS), color="k", lw=0.8, ls=(0, (2, 2)))
    ax.annotate("every cell in the network", (P1[0], len(CELL_IDS)), textcoords="offset points",
                xytext=(2, -10), fontsize=6.5, color="0.35")
    ax.set_ylabel("active cells per event")
    ax.set_title("(a) What the cue sets off", fontsize=9, loc="left")
    ax.legend(fontsize=7, frameon=False)
    ax2.set_ylabel("fraction of events that run away (≥23 cells)")
    ax2.set_ylim(0, 1)
    ax2.set_title("(b) Runaway", fontsize=9, loc="left")

    # (c) the question itself: pattern cue minus random cue, paired within seed, non-runaway events only
    for i in INH:
        m, e = [], []
        for p_ in P1:
            per = []
            for sd in SEEDS:
                sel = [r for r in rows if r["inh"] == i and r["p1"] == p_ and r["seed"] == sd
                       and not r["runaway"]]
                a = [r["recruited"] for r in sel if r["arm"] == "pattern"]
                b = [r["recruited"] for r in sel if r["arm"] == "random"]
                if a and b:
                    per.append(np.mean(a) - np.mean(b))
            m.append(np.mean(per) if per else np.nan)
            e.append(np.std(per, ddof=1) / math.sqrt(len(per)) if len(per) > 1 else np.nan)
        ax3.errorbar(P1, m, yerr=e, fmt="-o", ms=5, lw=1.8, capsize=3, color=GREY[i])
    ax3.axhline(0, color="k", lw=0.9)
    ax3.set_ylabel("recruited, pattern cue − random cue")
    ax3.set_title("(c) Is any of it pattern-selective?", fontsize=9, loc="left")
    ax3.annotate("above 0 = the stored pattern completes; it never does",
                 (0.5, 0.03), xycoords="axes fraction", ha="center", fontsize=6.5, color="0.35")

    for a in (ax, ax2, ax3):
        a.set_xlabel("recurrent gain in replay (replay_p1_scale)")
        a.set_xticks(P1)
        a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(RES / "fig_swr_inhibition_sweep.png", dpi=170)
    print(f"saved {RES / 'fig_swr_inhibition_sweep.png'}")


def w8h_analyse():
    """Participation of each pattern in the trigger's events, against chance, per 8 h condition.

    Participation excess of pattern k in one event = (fraction of k's cells that fired) - (n_active / 25), the
    hypergeometric mean: zero is chance, positive is an event biased toward k. Averaged per seed, then over
    seeds, so the SEM is between seeds. Runaway events are left out: with every cell active, every pattern
    participates fully and the excess is zero by construction, which would only dilute the measure.
    """
    rows = []
    for f in sorted(glob.glob(str(RES / "swr_w8h_s*.json"))):
        rows += json.loads(pathlib.Path(f).read_text())["events"]
    conds = [c for c, _ in W8H_CONDS]
    seeds = sorted({r["seed"] for r in rows})
    N = len(CELL_IDS)
    res = {"seeds": seeds, "conds": conds, "per_cond": {}}
    for c in conds:
        ok = [r for r in rows if r["cond"] == c and not r["runaway"]]
        exc = {k: [] for k in BASIC}
        for sd in seeds:
            sel = [r for r in ok if r["seed"] == sd]
            for k in BASIC:
                exc[k].append(float(np.mean([r["frac"][k] - r["n_active"] / N for r in sel])) if sel else np.nan)
        obs = {k: int(sum(r["frac"][k] >= 0.8 for r in ok)) for k in BASIC}
        exp = {k: float(sum(p_chance(len(PATTERNS[k]), r["n_active"]) for r in ok)) for k in BASIC}
        allc = [r for r in rows if r["cond"] == c]
        res["per_cond"][c] = dict(
            n=len(allc), n_runaway=len(allc) - len(ok),
            mean_active=float(np.mean([r["n_active"] for r in allc])),
            mean_active_by_seed=[float(np.mean([r["n_active"] for r in allc if r["seed"] == sd])) for sd in seeds],
            excess_by_seed=exc,
            excess_mean={k: float(np.nanmean(v)) for k, v in exc.items()},
            excess_sem={k: float(np.nanstd(v, ddof=1) / math.sqrt(np.sum(~np.isnan(v)))) for k, v in exc.items()},
            replays_observed=obs, replays_expected=exp)
    (RES / "swr_w8h.json").write_text(json.dumps(res, indent=1, ensure_ascii=False))
    return res


def w8h_figure(res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from palette import C1, C2, COLD, DA, HT, LS_PRP

    # palette.py: STC is drawn in each pattern's own colour (X orange-red DA, + blue 5-HT, = and ‖ grey);
    # the PRP block white, hatched, with a dashed edge; no STC green (STP only).
    PCOL = {"X": DA, "+": HT, "=": C1, "‖": C2}
    LBL = {"X": "X\nDA", "+": "+\n5-HT", "=": "=\ncontrol", "‖": "‖\ncontrol"}
    conds, seeds = res["conds"], res["seeds"]
    pc = res["per_cond"]
    x = np.arange(len(BASIC))
    w = 0.26
    fig, axs = plt.subplots(1, 4, figsize=(16.4, 3.9), gridspec_kw=dict(width_ratios=(1.3, 1.1, 1.3, 0.7)))
    ax, ax2, ax3, ax4 = axs
    plt.rcParams.update({"font.size": 8})

    def style(c, k):
        if c == "STC":
            return dict(color=PCOL[k], edgecolor="k", linewidth=0.5)
        if c == "PRP block":
            return dict(color="white", edgecolor=PCOL[k], linewidth=1.0, hatch="///", linestyle=LS_PRP)
        return dict(color=COLD, edgecolor="k", linewidth=0.5)

    legend = [Patch(facecolor="0.55", edgecolor="k", label="STC (each pattern in its own colour)"),
              Patch(facecolor="white", edgecolor="0.3", hatch="///", linestyle=LS_PRP, label="PRP block"),
              Patch(facecolor=COLD, edgecolor="k", label="no STC (STP only)")]

    # (a) absolute participation: the seed-to-seed spread is the fixed wiring, the same in every condition
    for j, c in enumerate(conds):
        for i, k in enumerate(BASIC):
            ax.bar(x[i] + (j - 1) * w, pc[c]["excess_mean"][k], w, yerr=pc[c]["excess_sem"][k], capsize=2,
                   **style(c, k))
    ax.axhline(0, color="k", lw=0.9)
    ax.set_ylabel("participation excess (fraction fired − chance)")
    ax.set_title("(a) Participation, per condition", fontsize=9, loc="left")
    ax.legend(handles=legend, fontsize=6.5, frameon=False, loc="lower left")

    # (b) the result: STC against each weight-free condition, paired within seed and trigger event
    for j, ref in enumerate(("no STC", "PRP block")):
        for i, k in enumerate(BASIC):
            d = np.array(pc["STC"]["excess_by_seed"][k]) - np.array(pc[ref]["excess_by_seed"][k])
            m, e = d.mean(), d.std(ddof=1) / math.sqrt(len(d))
            ax2.bar(x[i] + (j - 0.5) * 0.36, m, 0.36, yerr=e, capsize=2, color=PCOL[k], edgecolor="k",
                    linewidth=0.5, hatch=None if ref == "no STC" else "///", alpha=1.0 if ref == "no STC" else 0.6)
            n_same = int(np.sum(np.sign(d) == np.sign(m)))
            ax2.annotate(f"{n_same}/{len(d)}", (x[i] + (j - 0.5) * 0.36, m + np.sign(m) * (e + 0.002)),
                         ha="center", va="bottom" if m > 0 else "top", fontsize=6)
    ax2.axhline(0, color="k", lw=0.9)
    ax2.set_ylabel("participation, STC − reference (paired)")
    ax2.set_title("(b) What capture changes", fontsize=9, loc="left")
    ax2.legend(handles=[Patch(facecolor="0.55", edgecolor="k", label="STC − no STC"),
                        Patch(facecolor="0.55", edgecolor="k", hatch="///", alpha=0.6, label="STC − PRP block")],
               fontsize=6.5, frameon=False, loc="lower left")

    # (c) the pilot's own readout: events with >= 80% of the pattern active, over chance
    for j, c in enumerate(conds):
        for i, k in enumerate(BASIC):
            e = pc[c]["replays_expected"][k]
            ax3.bar(x[i] + (j - 1) * w, pc[c]["replays_observed"][k] / e if e else np.nan, w, **style(c, k))
    ax3.axhline(1, color="k", lw=0.9)
    ax3.set_ylabel("replays (≥80% of the pattern) observed / expected")
    ax3.set_title("(c) The pilot's readout, against chance", fontsize=9, loc="left")

    # (d) event size, paired within seed
    for j, ref in enumerate(("no STC", "PRP block")):
        d = np.array(pc["STC"]["mean_active_by_seed"]) - np.array(pc[ref]["mean_active_by_seed"])
        ax4.bar(j, d.mean(), 0.6, yerr=d.std(ddof=1) / math.sqrt(len(d)), capsize=3, color="0.55",
                edgecolor="k", linewidth=0.5, hatch=None if ref == "no STC" else "///")
        ax4.annotate(f"{int(np.sum(d > 0))}/{len(d)} seeds", (j, d.mean() + 0.08), ha="center", fontsize=6.5)
    ax4.axhline(0, color="k", lw=0.9)
    ax4.set_xticks((0, 1), ("STC −\nno STC", "STC −\nPRP block"))
    ax4.set_ylabel("active cells per event, difference")
    ax4.set_title("(d) Event size", fontsize=9, loc="left")

    for a in (ax, ax2, ax3):
        a.set_xticks(x, [LBL[k] for k in BASIC])
    for a in axs:
        a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(RES / "fig_swr_w8h.png", dpi=170)
    print(f"saved {RES / 'fig_swr_w8h.png'}")


def broad_analyse():
    """Per-seed means over the non-runaway events of the --broad runs, and the paired contrasts."""
    rows = []
    for f in sorted(glob.glob(str(RES / "swr_broad_s*.json"))):
        rows += json.loads(pathlib.Path(f).read_text())["events"]
    seeds = sorted({r["seed"] for r in rows})
    levels = sorted({r["broad"] for r in rows})

    def ps(cond, w, arm, k=None, key="completion"):
        out = []
        for sd in seeds:
            sel = [r[key] for r in rows if r["cond"] == cond and r["broad"] == w and r["seed"] == sd
                   and r["arm"] == arm and (k is None or r["pattern"] == k) and not r["runaway"]]
            out.append(float(np.mean(sel)) if sel else float("nan"))
        return out

    res = {"seeds": seeds, "levels": levels, "n_events": len(rows), "completion": {}, "runaway": {},
           "capture_effect": {}, "captured_minus_uncaptured": {}}
    for c in BROAD_CONDS:
        for arm in ARMS:
            for w in levels:
                res["completion"][f"{c}|{arm}|{w}"] = ps(c, w, arm)
                sel = [r for r in rows if r["cond"] == c and r["broad"] == w and r["arm"] == arm]
                res["runaway"][f"{c}|{arm}|{w}"] = float(np.mean([r["runaway"] for r in sel]))
    for arm in ARMS:
        for w in levels:
            for k in BASIC:
                d = np.array(ps("STC", w, arm, k)) - np.array(ps("no STC", w, arm, k))
                res["capture_effect"][f"{arm}|{w}|{k}"] = d.tolist()
    for w in levels:
        cap = np.nanmean([res["capture_effect"][f"pattern|{w}|{k}"] for k in ("X", "+")], axis=0)
        unc = np.nanmean([res["capture_effect"][f"pattern|{w}|{k}"] for k in ("=", "‖")], axis=0)
        res["captured_minus_uncaptured"][str(w)] = (cap - unc).tolist()
    (RES / "swr_broad.json").write_text(json.dumps(res, indent=1, ensure_ascii=False))
    return res


def broad_figure(res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from palette import C1, C2, COLD, DA, HT

    PCOL = {"X": DA, "+": HT, "=": C1, "‖": C2}
    levels = res["levels"]
    x = np.array(levels)
    sem = lambda v: np.nanstd(v, ddof=1) / math.sqrt(np.sum(~np.isnan(v)))
    fig, (ax, ax2, ax3, ax4) = plt.subplots(1, 4, figsize=(16.4, 3.9),
                                            gridspec_kw=dict(width_ratios=(1.1, 1.4, 1.1, 0.8)))
    plt.rcParams.update({"font.size": 8})

    # (a) completion, pooled over patterns. STC dark, no STC green (STP only); pattern cue solid, random dashed.
    for c, col in (("STC", "0.15"), ("no STC", COLD)):
        for arm, ls in (("pattern", "-"), ("random", (0, (4, 2)))):
            v = [res["completion"][f"{c}|{arm}|{w}"] for w in levels]
            ax.errorbar(x, [np.nanmean(a) for a in v], yerr=[sem(np.array(a)) for a in v], fmt="o", ls=ls,
                        ms=4.5, lw=1.8, capsize=2.5, color=col, label=f"{c}, {arm} cue")
    ax.set_ylim(0, 1)
    ax.set_ylabel("completion of the cued pattern")
    ax.set_title("(a) Completion once the network is primed", fontsize=9, loc="left")
    ax.legend(fontsize=6.5, frameon=False, loc="upper left")

    # (b) the capture effect per pattern: STC - no STC on the pattern cue's own completion, paired by seed
    xs = np.arange(len(levels))
    bw = 0.2
    for i, k in enumerate(BASIC):
        for j, w in enumerate(levels):
            d = np.array(res["capture_effect"][f"pattern|{w}|{k}"])
            m_, e_ = np.nanmean(d), sem(d)
            xx = xs[j] + (i - 1.5) * bw
            ax2.bar(xx, m_, bw, yerr=e_, capsize=2, color=PCOL[k], edgecolor="k", linewidth=0.4,
                    label=k if j == 0 else None)
            n_same = int(np.sum(np.sign(d) == np.sign(m_)) if m_ != 0 else 0)
            ax2.annotate(f"{n_same}/{len(d)}", (xx, m_ + (e_ + 0.012) * (1 if m_ >= 0 else -1)),
                         ha="center", va="bottom" if m_ >= 0 else "top", fontsize=5.5)
    ax2.axhline(0, color="k", lw=0.9)
    ax2.set_xticks(xs, [f"{w:.3f}" for w in levels])
    ax2.set_ylabel("completion, STC − no STC (pattern cue, paired)")
    ax2.set_title("(b) What capture changes, per pattern", fontsize=9, loc="left")
    ax2.legend(fontsize=7, frameon=False, ncol=4, loc="upper left",
               title="X DA, + 5-HT captured; = ‖ controls", title_fontsize=6.5)

    # (c) is it the cue? the capture effect on X and + with the pattern's own cells cued, against random cells
    for arm, ls in (("pattern", "-"), ("random", (0, (4, 2)))):
        for k in ("X", "+"):
            v = [np.array(res["capture_effect"][f"{arm}|{w}|{k}"]) for w in levels]
            ax3.errorbar(x, [np.nanmean(a) for a in v], yerr=[sem(a) for a in v], fmt="o", ls=ls, ms=4.5,
                         lw=1.8, capsize=2.5, color=PCOL[k], label=f"{k}, {arm} cue")
    ax3.axhline(0, color="k", lw=0.9)
    ax3.set_ylabel("completion of X / +, STC − no STC")
    ax3.set_title("(c) Pattern cue against random cue", fontsize=9, loc="left")
    ax3.legend(fontsize=6.5, frameon=False, loc="upper left")

    # (d) runaway, which the completion means leave out
    for c, col in (("STC", "0.15"), ("no STC", COLD)):
        for arm, ls in (("pattern", "-"), ("random", (0, (4, 2)))):
            ax4.plot(x, [res["runaway"][f"{c}|{arm}|{w}"] for w in levels], "o", ls=ls, ms=4.5, lw=1.6, color=col)
    ax4.set_ylim(0, 1)
    ax4.set_ylabel("fraction of events that run away")
    ax4.set_title("(d) Runaway (excluded)", fontsize=9, loc="left")

    for a in (ax, ax3, ax4):
        a.set_xticks(x, [f"{w:.3f}" for w in levels])
    for a in (ax, ax2, ax3, ax4):
        a.set_xlabel("broad input to every cell (weight)")
        a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(RES / "fig_swr_broad.png", dpi=170)
    print(f"saved {RES / 'fig_swr_broad.png'}")


def report(summary):
    for which in CIRCUITS:
        for f in FRACS:
            p_, r_ = (summary[which][a]["by_frac"][str(f)] for a in ARMS)
            print(f"{which:7s} f={f:<5g} recruited  pattern {p_['recruited']:5.2f}  random {r_['recruited']:5.2f}"
                  f"   completion {p_['completion']:.3f} / {r_['completion']:.3f}"
                  f"   cue fired {p_['cued_fired']:.2f} / {r_['cued_fired']:.2f}"
                  f"   runaway {p_['n_runaway']}+{r_['n_runaway']} of {p_['n'] + r_['n']}")


def swt_control(seed, n_events):
    """Positive control: the pilot's OWN trigger, on the encoded and the naive circuit.

    The cue arms recruit nothing, and a flat zero cannot be read until something in this bench is shown to be
    able to move. schedule_swr is what run_pilot.py fires at every SWR event: 4 of the 10 SWT cells, reaching
    PYR sparsely. If learned weights contribute anything to a replay, the trigger must light more cells on the
    encoded circuit than on the naive one, where W = 1 everywhere. Same trigger, same event numbers, so the
    two differ only in the weights.
    """
    from circuit import Circuit, CircuitParams
    circ = Circuit(CircuitParams(seed=seed))
    n = len(circ.p1)
    Tt0, z0 = np.zeros(n, np.float64), np.zeros(n, np.float64)
    P0 = np.zeros(len(CELL_IDS), np.float64)
    circ.set_state(replay=False)
    for i, k in enumerate(PATTERN_ORDER):
        circ.schedule_encoding(k, ENC_START_MS + i * ENC_STEP_MS)
    enc = circ.run_block(ENC_START_MS + len(PATTERN_ORDER) * ENC_STEP_MS, Tt0, z0, P0, block=0)
    circ.clear_schedules()
    state = {"encoded": (enc["Tt"], enc["z"]), "naive": (Tt0, z0)}

    circ.set_state(replay=True)
    rows = []
    for which in CIRCUITS:
        Tt, z = state[which]
        for ev in range(n_events):
            circ.schedule_swr(SWR_AT_MS, event=ev)       # the same subset of SWT cells in both circuits
            r = circ.run_block(EVENT_MS, Tt, z, P0, block=1000 + ev)
            circ.clear_schedules()
            fired = {c for c in CELL_IDS
                     if np.any((r["spikes"][("PYR", c)] > SWR_AT_MS - 5)
                               & (r["spikes"][("PYR", c)] < EVENT_MS - 10))}
            frac = {k: len(fired & set(PATTERNS[k])) / len(PATTERNS[k]) for k in BASIC}
            rows.append(dict(seed=seed, circuit=which, event=ev, n_active=len(fired),
                             runaway=len(fired) >= RUNAWAY, frac=frac,
                             replayed=[k for k in BASIC if frac[k] >= 0.8]))
        m = np.mean([r_["n_active"] for r_ in rows if r_["circuit"] == which])
        print(f"seed {seed}  SWT trigger, {which:7s}: mean active {m:.2f}", flush=True)
    return rows


def inhibition_sweep(seed, n_events):
    """Sweep the two free constants of the replay state, asking the cue question again at each point.

    Encoding happens in the encoding state, which neither constant touches, so one encoding per seed serves
    the whole grid: the scales are changed in place afterwards (set_inhibition_scale, and replay_p1_scale
    followed by _apply_p1_weights). Only the encoded circuit is run here -- the naive one has nothing to
    complete with at any gain.
    """
    from circuit import Circuit, CircuitParams, class_synapse_masks
    circ = Circuit(CircuitParams(seed=seed))
    n = len(circ.p1)
    Tt0, z0 = np.zeros(n, np.float64), np.zeros(n, np.float64)
    P0 = np.zeros(len(CELL_IDS), np.float64)
    circ.set_state(replay=False)
    for i, k in enumerate(PATTERN_ORDER):
        circ.schedule_encoding(k, ENC_START_MS + i * ENC_STEP_MS)
    enc = circ.run_block(ENC_START_MS + len(PATTERN_ORDER) * ENC_STEP_MS, Tt0, z0, P0, block=0)
    circ.clear_schedules()
    Tt, z = enc["Tt"], enc["z"]
    masks = class_synapse_masks(circ)
    print(f"seed {seed}  encoded tags: "
          + "  ".join(f"{k} {float(enc['Tt'][m].mean()):.3f}" for k, m in masks.items() if m.any()), flush=True)

    rng = np.random.default_rng((seed, 20261219))
    circ.set_state(replay=True)
    rows, block = [], 5000
    for inh in SWEEP_INH:
        for p1 in SWEEP_P1:
            circ.set_inhibition_scale(inh)
            circ.p.replay_p1_scale = p1
            circ._apply_p1_weights()
            for k in BASIC:
                members = set(PATTERNS[k])
                n_cue = cue_size(k, SWEEP_FRAC)
                for arm in ARMS:
                    for ev in range(n_events):
                        pool = sorted(members) if arm == "pattern" else sorted(CELL_IDS)
                        cued = set(rng.choice(pool, n_cue, replace=False).tolist())
                        circ.schedule_cue(sorted(cued), SWR_AT_MS, w=CUE_W)
                        r = circ.run_block(EVENT_MS, Tt, z, P0, block=block)
                        circ.clear_schedules()
                        block += 1
                        fired = {c for c in CELL_IDS
                                 if np.any((r["spikes"][("PYR", c)] > SWR_AT_MS - 5)
                                           & (r["spikes"][("PYR", c)] < EVENT_MS - 10))}
                        free = members - cued
                        rows.append(dict(seed=seed, inh=inh, p1=p1, arm=arm, pattern=k, event=ev,
                                         n_cue=n_cue, n_active=len(fired), runaway=len(fired) >= RUNAWAY,
                                         recruited=len(fired - cued),
                                         completion=len(fired & free) / len(free) if free else float("nan"),
                                         cued_fired=len(fired & cued) / len(cued)))
            sel = [r_ for r_ in rows if r_["inh"] == inh and r_["p1"] == p1]
            print(f"seed {seed}  inh={inh:<4g} p1={p1:<5g}  recruited "
                  f"{np.mean([r_['recruited'] for r_ in sel]):5.2f}  active "
                  f"{np.mean([r_['n_active'] for r_ in sel]):5.2f}  runaway "
                  f"{sum(r_['runaway'] for r_ in sel)}/{len(sel)}", flush=True)
    return rows


def load_w8h(seed, suffix):
    """T and z at 8 h of one pilot run. Seed 1 of the no-STC arm exists only as its --trace run, which has
    the same simulation and more probes, so the trace file stands in for it."""
    import pickle
    for suf in (suffix, suffix + "_trace"):
        f = RES / "seeds" / f"pilot_s{seed}{suf}.pkl"
        if f.exists():
            with open(f, "rb") as fh:
                d = pickle.load(fh)
            return d["Tt_final"], d["z_final"], d["p1_pre"], d["p1_post"], f.name
    raise FileNotFoundError(f"no pilot run for seed {seed}, {suffix}")


def w8h_replay(seed, n_events):
    """Fire the pilot's trigger on each condition's 8 h weights: the same trigger subsets and the same noise
    streams in every condition, so the events are paired and the conditions differ only in the weights."""
    from circuit import Circuit, CircuitParams
    circ = Circuit(CircuitParams(seed=seed))
    pre, post = np.asarray(circ.p1_pre), np.asarray(circ.p1_post)   # cell indices, as run_pilot.py saves them
    P0 = np.zeros(len(CELL_IDS), np.float64)
    circ.set_state(replay=True)
    rows = []
    for cond, suffix in W8H_CONDS:
        Tt, z, ppre, ppost, fname = load_w8h(seed, suffix)
        # The saved weights index the synapses of the circuit that made them. Same seed, same wiring -- but
        # checked, because a silent mismatch would hand each synapse another synapse's weight.
        if not (np.array_equal(np.asarray(ppre), pre) and np.array_equal(np.asarray(ppost), post)):
            raise RuntimeError(f"{fname}: synapse order differs from Circuit(seed={seed})")
        for ev in range(n_events):
            circ.schedule_swr(SWR_AT_MS, event=ev)
            r = circ.run_block(EVENT_MS, np.asarray(Tt, float), np.asarray(z, float), P0, block=2000 + ev)
            circ.clear_schedules()
            fired = {c for c in CELL_IDS
                     if np.any((r["spikes"][("PYR", c)] > SWR_AT_MS - 5)
                               & (r["spikes"][("PYR", c)] < EVENT_MS - 10))}
            rows.append(dict(seed=seed, cond=cond, event=ev, n_active=len(fired),
                             runaway=len(fired) >= RUNAWAY, active=sorted(fired),
                             frac={k: len(fired & set(PATTERNS[k])) / len(PATTERNS[k]) for k in BASIC}))
        sel = [r_ for r_ in rows if r_["cond"] == cond]
        print(f"seed {seed}  {cond:9s} ({fname}): mean active {np.mean([r_['n_active'] for r_ in sel]):.2f}"
              f"  runaway {sum(r_['runaway'] for r_ in sel)}/{len(sel)}", flush=True)
    return rows


def broad_cue(seed, n_events):
    """Focal cue plus a subthreshold input to all 25 cells, on the STC and the no-STC 8 h weights.

    Every draw that defines an event -- which cells are cued, the jitter of every input, the background
    noise stream -- is fixed by (seed, broad level, pattern, arm, event) and not by the weights, so the STC
    and no-STC runs of one event are the same event on different weights. NEURON's NetStims take their
    jitter from circ.rng, so circ.rng is reseeded per event for the same reason.
    """
    from circuit import Circuit, CircuitParams
    circ = Circuit(CircuitParams(seed=seed))
    pre, post = np.asarray(circ.p1_pre), np.asarray(circ.p1_post)
    P0 = np.zeros(len(CELL_IDS), np.float64)
    circ.set_state(replay=True)
    rows = []
    for cond in BROAD_CONDS:
        Tt, z, ppre, ppost, fname = load_w8h(seed, dict(W8H_CONDS)[cond])
        if not (np.array_equal(np.asarray(ppre), pre) and np.array_equal(np.asarray(ppost), post)):
            raise RuntimeError(f"{fname}: synapse order differs from Circuit(seed={seed})")
        Tt, z = np.asarray(Tt, float), np.asarray(z, float)
        for li, wb in enumerate(BROAD_W):
            for ki, k in enumerate(BASIC):
                members = set(PATTERNS[k])
                n_cue = cue_size(k, SWEEP_FRAC)
                for ai, arm in enumerate(ARMS):
                    for ev in range(n_events):
                        key = (seed, li, ki, ai, ev)
                        rng = np.random.default_rng(key)
                        pool = sorted(members) if arm == "pattern" else sorted(CELL_IDS)
                        cued = set(rng.choice(pool, n_cue, replace=False).tolist())
                        circ.rng = np.random.default_rng((*key, 1))
                        circ.schedule_cue(CELL_IDS, SWR_AT_MS, w=wb)        # the broad, subthreshold input
                        circ.schedule_cue(sorted(cued), SWR_AT_MS, w=CUE_W)  # the focal cue on top
                        block = 9000 + (((li * 4 + ki) * 2 + ai) * 1000 + ev)
                        r = circ.run_block(EVENT_MS, Tt, z, P0, block=block)
                        circ.clear_schedules()
                        fired = {c for c in CELL_IDS
                                 if np.any((r["spikes"][("PYR", c)] > SWR_AT_MS - 5)
                                           & (r["spikes"][("PYR", c)] < EVENT_MS - 10))}
                        free = members - cued
                        out = [c for c in CELL_IDS if c not in members and c not in cued]
                        rows.append(dict(seed=seed, cond=cond, broad=wb, arm=arm, pattern=k, event=ev,
                                         n_cue=n_cue, n_active=len(fired), runaway=len(fired) >= RUNAWAY,
                                         recruited=len(fired - cued),
                                         completion=len(fired & free) / len(free) if free else float("nan"),
                                         intrusion=len(fired & set(out)) / len(out) if out else float("nan"),
                                         cued_fired=len(fired & cued) / len(cued)))
                sel = [r_ for r_ in rows if r_["cond"] == cond and r_["broad"] == wb and r_["pattern"] == k]
                print(f"seed {seed}  {cond:7s} broad {wb:.4f}  {k}: completion pattern "
                      f"{np.mean([r_['completion'] for r_ in sel if r_['arm'] == 'pattern']):.3f}  random "
                      f"{np.mean([r_['completion'] for r_ in sel if r_['arm'] == 'random']):.3f}  active "
                      f"{np.mean([r_['n_active'] for r_ in sel]):.1f}", flush=True)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--events", type=int, default=12, help="events per arm, circuit and pattern")
    ap.add_argument("--merge", action="store_true", help="join the per-seed JSON files, summarise, draw")
    ap.add_argument("--swt", action="store_true", help="the positive control: the pilot's own SWR trigger")
    ap.add_argument("--sweep", action="store_true", help="sweep replay_inh_scale x replay_p1_scale")
    ap.add_argument("--sweep-figure", action="store_true", help="draw the sweep from its saved JSON")
    ap.add_argument("--w8h", action="store_true", help="the trigger on each condition's 8 h weights")
    ap.add_argument("--w8h-figure", action="store_true", help="analyse and draw the --w8h runs")
    ap.add_argument("--broad", action="store_true", help="focal cue plus subthreshold input to every cell")
    ap.add_argument("--broad-figure", action="store_true", help="analyse and draw the --broad runs")
    ap.add_argument("--figure-only", action="store_true", help="redraw from the merged JSON")
    args = ap.parse_args()

    if args.figure_only:
        d = json.loads(OUT.read_text())
        figure(d["events"], d["summary"])
        return

    if args.merge:
        rows, seeds = [], []
        for f in sorted(RES.glob("swr_random_vs_pattern_s*.json")):
            d = json.loads(f.read_text())
            rows += d["events"]
            seeds.append(d["seed"])
        summary = summarise(rows)
        OUT.write_text(json.dumps(dict(seeds=seeds, events_per_cell=args.events, runaway_threshold=RUNAWAY,
                                       cue_weight=CUE_W, fracs=list(FRACS),
                                       cue_size={k: {str(f): cue_size(k, f) for f in FRACS} for k in BASIC},
                                       summary=summary, events=rows), indent=1, ensure_ascii=False))
        print(f"saved {OUT}  ({len(rows)} events, seeds {seeds})")
        figure(rows, summary)
        report(summary)
        return

    if args.broad_figure:
        broad_figure(broad_analyse())
        return

    if args.broad:
        rows = broad_cue(args.seed, args.events)
        out = RES / f"swr_broad_s{args.seed}.json"
        out.write_text(json.dumps(dict(seed=args.seed, broad_w=list(BROAD_W), cue_w=CUE_W, frac=SWEEP_FRAC,
                                       conds=list(BROAD_CONDS), events=rows), indent=1, ensure_ascii=False))
        print(f"saved {out}  ({len(rows)} events)")
        return

    if args.w8h_figure:
        w8h_figure(w8h_analyse())
        return

    if args.w8h:
        rows = w8h_replay(args.seed, args.events)
        out = RES / f"swr_w8h_s{args.seed}.json"
        out.write_text(json.dumps(dict(seed=args.seed, conds=[c for c, _ in W8H_CONDS], events=rows),
                                  indent=1, ensure_ascii=False))
        print(f"saved {out}  ({len(rows)} events)")
        return

    if args.sweep_figure:
        sweep_figure()
        return

    if args.sweep:
        rows = inhibition_sweep(args.seed, args.events)
        out = RES / f"swr_inhibition_sweep_s{args.seed}.json"
        out.write_text(json.dumps(dict(seed=args.seed, inh=list(SWEEP_INH), p1=list(SWEEP_P1),
                                       frac=SWEEP_FRAC, events=rows), indent=1, ensure_ascii=False))
        print(f"saved {out}  ({len(rows)} events)")
        return

    if args.swt:
        rows = swt_control(args.seed, args.events)
        out = RES / f"swr_swt_control_s{args.seed}.json"
        out.write_text(json.dumps(dict(seed=args.seed, events=rows), indent=1, ensure_ascii=False))
        print(f"saved {out}  ({len(rows)} events)")
        return

    rows, enc_tag = one_seed(args.seed, args.events)
    out = RES / f"swr_random_vs_pattern_s{args.seed}.json"
    out.write_text(json.dumps(dict(seed=args.seed, events_per_cell=args.events, cue_weight=CUE_W,
                                   encoded_tags=enc_tag, events=rows), indent=1, ensure_ascii=False))
    print(f"saved {out}  ({len(rows)} events)")


if __name__ == "__main__":
    main()

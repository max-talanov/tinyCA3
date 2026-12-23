"""Test bench of docs/replay_plasticity_plan_2026-12-04.md (phase 0), used for phase 1b.

Reruns the 80 replay events of the seed-1 trace run (pilot_s1_mod10_gate30_trace.pkl) in the replay state, each from
the weights it started with in the full run (W_before, restored as Tt = W_before - 1, z = 0, as in replay_bursts.py),
and carries the sleep scaling factor s from event to event under the downscaling rule of downscale.py.
Effective weight W = s * (1 + Tt + z). Readouts (Table 2 of the plan):
  dW per class and epoch, in events         sum over the 20 events of the class-mean change of W
  selectivity index per epoch               mean over events that replay a basic pattern of
                                            [mean dW inside the replayed basic patterns - mean dW of all other synapses]
  s per class at the end                    the cumulative downscaling (1 = none)
  replay specificity                        events replaying one basic pattern without runaway; runaway events (>= 23)
Encoding is untouched by construction: the rule acts only in replay events, and s = 1 until the first one.
Usage: TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python replay_bench.py --eta 0.01 --s-min 0.75
       TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python replay_bench.py --summary
"""
import argparse
import json

import numpy as np

from circuit import CELL_IDS, PATTERNS, ROOT
from downscale import spike_counts, update

RES = ROOT / "results" / "layout_B" / "replay_bench"
SRC = "_mod10_gate30_trace"
EVENT_MS, SWR_AT_MS, N_EV = 450.0, 200.0, 20
BASIC = ("X", "+", "=", "‖")
CLASSES = ("X", "+", "X→+", "+→X", "=", "‖", "=→‖", "‖→=", "none")
CAPTURED = ("X", "+", "X→+", "+→X")
RUNAWAY = 23


def run(eta, s_min, tag, w_max=None):
    from circuit import Circuit, CircuitParams
    from class_stats import load
    d = load(1, SRC)
    circ = Circuit(CircuitParams(seed=1))
    n = len(circ.p1)
    circ.set_state(replay=True)
    masks = {k: d["masks"]["syn:" + k] for k in CLASSES}
    s = np.ones(n)
    out = []
    for block, e in enumerate(d["events"], start=1):
        Tt0 = e["W_before"].astype(float) - 1.0
        circ.set_scaling(s)
        circ.schedule_swr(SWR_AT_MS, event=block)
        r = circ.run_block(EVENT_MS, Tt0, np.zeros(n), np.zeros(len(CELL_IDS)), block=block)
        circ.clear_schedules()
        s_new, n_scaled = update(s, r["spikes"], circ.p1_pre, circ.p1_post, eta, s_min,
                                 W=1.0 + r["Tt"] + r["z"], w_max=w_max)
        W0 = s * (1.0 + Tt0)
        W1 = s_new * (1.0 + r["Tt"] + r["z"])
        dW = W1 - W0
        counts = spike_counts(r["spikes"])
        active = {c for c, k in zip(CELL_IDS, counts) if k}
        replayed = [k for k in BASIC if len(active & set(PATTERNS[k])) / len(PATTERNS[k]) >= 0.8]
        inside = np.any([masks[k] for k in replayed], 0) if replayed else np.zeros(n, bool)
        sel = float(dW[inside].mean() - dW[~inside].mean()) if replayed else None
        out.append(dict(t_s=e["t_s"], n_active=len(active), replayed=replayed, n_scaled=n_scaled,
                        dW_class={k: float(dW[m].mean()) for k, m in masks.items()}, selectivity=sel,
                        s_class={k: float(s_new[m].mean()) for k, m in masks.items()}))
        s = s_new
        print(f"{tag} event {block:2d}: active {len(active):2d} replayed {replayed} scaled {n_scaled:3d}", flush=True)
    RES.mkdir(parents=True, exist_ok=True)
    (RES / f"{tag}.json").write_text(json.dumps(dict(eta=eta, s_min=s_min, w_max=w_max, events=out),
                                                 ensure_ascii=False))


def readouts(path):
    r = json.loads(path.read_text())
    ev = r["events"]
    ep = [ev[i * N_EV:(i + 1) * N_EV] for i in range(4)]
    sel = [[e["selectivity"] for e in x if e["selectivity"] is not None] for x in ep]
    return dict(
        eta=r["eta"], s_min=r["s_min"], w_max=r.get("w_max"),
        dW_epoch_x1e3={k: [round(sum(e["dW_class"][k] for e in x) * 1000, 2) for x in ep] for k in CLASSES},
        selectivity_x1e3=[round(float(np.mean(v)) * 1000, 3) if v else None for v in sel],
        s_end={k: round(ev[-1]["s_class"][k], 4) for k in CLASSES},
        single_pattern_events=sum(len(e["replayed"]) == 1 and e["n_active"] < RUNAWAY for e in ev),
        runaway_events=sum(e["n_active"] >= RUNAWAY for e in ev),
        mean_active=round(float(np.mean([e["n_active"] for e in ev])), 2))


def summary():
    rows = [readouts(p) for p in sorted(RES.glob("eta*.json"))]
    (RES / "summary.json").write_text(json.dumps(rows, indent=1, ensure_ascii=False))
    for r in rows:
        print(json.dumps(r, ensure_ascii=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--eta", type=float, default=0.0)
    ap.add_argument("--s-min", type=float, default=0.75)
    ap.add_argument("--w-max", type=float, default=None, help="phase 2: spare synapses with W near w_max")
    ap.add_argument("--summary", action="store_true")
    a = ap.parse_args()
    if a.summary:
        summary()
    else:
        run(a.eta, a.s_min, f"eta{a.eta:g}_smin{a.s_min:g}" + (f"_wmax{a.w_max:g}" if a.w_max else ""), a.w_max)

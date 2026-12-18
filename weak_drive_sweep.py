"""Encoding-only sweep: the mossy-fibre weight onto the + (5-HT) cells is scaled by s (CircuitParams.mf_scale_5ht),
with the two 5-HT receptor currents off and on. Seed 1, layout B. For each run: firing of each basic pattern's cells
during its own burst, and the mean tag per synapse class at the end of encoding.

Receptors, both switched on at the 5-HT onset and held for the rest of encoding:
  5-HT1A -> Kir3 (GIRK), g S/cm2   hyperpolarizing (Johnston et al. 2014, CA3)
  5-HT7  -> cAMP -> Ih, +h mV      depolarizing: ch_HCNp.vhalfl = -90 + h (Bickmeyer et al. 2002)
Reach: "pattern" puts them in the + cells only (reports/SEROTONIN_WEAK_DRIVE_2026-11-27.md), "volume" in every
pyramidal cell (reports/VOLUME_TRANSMISSION_AND_5HT7_2026-12-18.md). The mossy-fibre scaling always applies to the
+ cells: it says which pattern is weakly driven, not how the modulator is delivered.

Writes results/layout_B/weak_drive_sweep.json (pattern reach, GIRK only: the original grid) or, with --volume,
results/layout_B/weak_drive_sweep_vol.json (both reaches x four receptor combinations).
Usage: TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python weak_drive_sweep.py           (original grid)
       TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python weak_drive_sweep.py --volume  (extended grid)
       TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python weak_drive_sweep.py s g h reach   (one run, prints JSON)
"""
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from circuit import BASIC, ROOT

SCALES = (1.0, 0.5, 0.3, 0.2, 0.15, 0.1, 0.05)
G = (0.0, 6e-5)
HT7 = (0.0, 5.0)                       # mV shift of the Ih activation curve (0 = 5-HT7 off)
HCN_VHALFL = -90.0                     # ch_HCNp default
OUT = ROOT / "results" / "layout_B" / "weak_drive_sweep.json"
OUT_VOL = ROOT / "results" / "layout_B" / "weak_drive_sweep_vol.json"


def one(scale, g, ht7=0.0, reach="pattern"):
    from cells import h
    from circuit import (BASIC, CELL_IDS, MOD_PATTERN, PATTERN_ORDER, PATTERNS, Circuit,
                         CircuitParams, class_synapse_masks)
    from run_pilot import ENC_START_MS, ENC_STEP_MS
    from stc import MOD_CELLS, VOLUME_CELLS
    circ = Circuit(CircuitParams(seed=1, mf_scale_5ht=scale))
    n = len(circ.p1)
    enc_on = {k: ENC_START_MS + i * ENC_STEP_MS for i, k in enumerate(PATTERN_ORDER)}
    for k, t in enc_on.items():
        circ.schedule_encoding(k, t)
    keep = []
    cells = VOLUME_CELLS if reach == "volume" else MOD_CELLS["5-HT"]
    t_on = enc_on[MOD_PATTERN["5-HT"]]
    for cid in sorted(cells):
        for key in ("soma", "dend"):
            for seg in circ.pyr[cid][key]:
                if g > 0:
                    tv, gv = h.Vector([0.0, t_on]), h.Vector([0.0, g])
                    gv.play(seg._ref_gmax_ch_GIRK, tv, 0)
                    keep.append((tv, gv))
                if ht7 > 0:
                    tv, gv = h.Vector([0.0, t_on]), h.Vector([HCN_VHALFL, HCN_VHALFL + ht7])
                    gv.play(seg._ref_vhalfl_ch_HCNp, tv, 0)
                    keep.append((tv, gv))
    circ.set_state(replay=False)
    r = circ.run_block(ENC_START_MS + len(PATTERN_ORDER) * ENC_STEP_MS, np.zeros(n), np.zeros(n),
                       np.zeros(len(CELL_IDS)), block=0)
    rates = {}
    for k in PATTERN_ORDER:                 # 3 bursts of 100 ms in the 1.3 s after the onset
        for grp in BASIC:
            cells = [c for c in PATTERNS[grp] if c in PATTERNS[k]]
            if cells:
                sp = [r["spikes"][("PYR", c)] for c in cells]
                rates[f"{k}:{grp}"] = float(np.mean([np.sum((s >= enc_on[k]) & (s < enc_on[k] + 1300.0)) for s in sp]) / 0.3)
    return dict(scale=scale, g=g, ht7=ht7, reach=reach, rate_Hz=rates,
                Tt={k[4:]: float(r["Tt"][m].mean()) for k, m in class_synapse_masks(circ).items()})


def main():
    if len(sys.argv) == 5:
        print(json.dumps(one(float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), sys.argv[4])))
        return
    vol = "--volume" in sys.argv
    grid = ([(s, g, h7, r) for s in SCALES for g in G for h7 in HT7 for r in ("pattern", "volume")] if vol
            else [(s, g, 0.0, "pattern") for s in SCALES for g in G])

    def run(a):
        p = subprocess.run([sys.executable, __file__, str(a[0]), str(a[1]), str(a[2]), a[3]],
                           capture_output=True, text=True, check=True)
        return json.loads(p.stdout.strip().splitlines()[-1])
    with ThreadPoolExecutor(8) as ex:
        res = list(ex.map(run, grid))
    out = OUT_VOL if vol else OUT
    out.write_text(json.dumps(res, indent=1, ensure_ascii=False))
    print(f"saved {out}  ({len(res)} runs)")


if __name__ == "__main__":
    main()

"""Encoding-only sweep: the mossy-fibre weight onto the + (5-HT) cells is scaled by s (CircuitParams.mf_scale_5ht),
with the two 5-HT receptor currents off and on. Layout B; seed 1, or the five seeds of FINE_SEEDS with --fine.
For each run: firing of each basic pattern's cells during its own burst, and the mean tag per synapse class at
the end of encoding.

Receptors, both switched on at the 5-HT onset and held for the rest of encoding:
  5-HT1A -> Kir3 (GIRK), g S/cm2   hyperpolarizing (Johnston et al. 2014, CA3)
  5-HT7  -> cAMP -> Ih, +h mV      depolarizing: ch_HCNp.vhalfl = -90 + h (Bickmeyer et al. 2002)
Reach: "pattern" puts them in the + cells only (reports/SEROTONIN_WEAK_DRIVE_2026-11-27.md), "volume" in every
pyramidal cell (reports/VOLUME_TRANSMISSION_AND_5HT7_2026-12-18.md). The mossy-fibre scaling always applies to the
+ cells: it says which pattern is weakly driven, not how the modulator is delivered.

Writes results/layout_B/weak_drive_sweep.json (pattern reach, GIRK only: the original grid), with --volume
results/layout_B/weak_drive_sweep_vol.json (both reaches x four receptor combinations), and with --fine
results/layout_B/weak_drive_sweep_fine.json (drive 0.05 to 0.10, volume reach, four combinations, five seeds).
Every run is also cached beside its output under <stem>_cache, so stopping the grid costs only the runs in
flight: starting it again re-reads the cache and runs the rest.
Usage: TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python weak_drive_sweep.py           (original grid)
       TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python weak_drive_sweep.py --volume  (extended grid)
       TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python weak_drive_sweep.py --fine    (0.05-0.10, volume)
       TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python weak_drive_sweep.py --down    (0.02-0.05, volume)
       TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python weak_drive_sweep.py s g h reach   (one run, prints JSON)
"""
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

# One thread per worker process. Each run is a single NEURON simulation and gets nothing from a threaded BLAS,
# but the libraries default to one thread per core each, so N workers ask for N x cores threads and spend their
# time fighting over them: the 2026-12-18 five-seed grid ran at a load average of 422 with each of 8 workers on
# about a quarter of a core, half the throughput of the same script on fewer processes. Set before numpy is
# imported, here and so also in each worker, which re-imports this module.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np  # noqa: E402

from circuit import BASIC, ROOT

SCALES = (1.0, 0.5, 0.3, 0.2, 0.15, 0.1, 0.05)
# --fine: the stretch between the two weakest points of SCALES, where the 8 h runs showed the two receptors
# stop adding (reports/VOLUME_TRANSMISSION_AND_5HT7_2026-12-18.md, 2.6). Volume reach only, four receptor
# combinations, so the crossover can be located before spending 8 h runs on it.
FINE_SCALES = (0.05, 0.06, 0.07, 0.08, 0.09, 0.10)
# Several seeds, because at this drive the + cells sit near spike threshold: with one seed the no-receptor tag
# itself swings across the grid by as much as the receptor effects, so a single seed cannot resolve the crossover.
FINE_SEEDS = (1, 2, 3, 4, 5)
# --down: below the fine grid. The fine grid (reports/FIGURES_BY_ROLE_2026-12-19.md, 4) found the receptor
# interaction at 0.05 and at no drive above it, so the boundary is at or below the fine grid's weakest point
# and the mechanism's predicted gradient, if it exists, is down here. 0.05 is carried over so the two grids
# join; it costs nothing, because --down shares the fine grid's run cache.
DOWN_SCALES = (0.02, 0.03, 0.04, 0.05)
G = (0.0, 6e-5)
HT7 = (0.0, 5.0)                       # mV shift of the Ih activation curve (0 = 5-HT7 off)
HCN_VHALFL = -90.0                     # ch_HCNp default
# Worker processes. Each is one NEURON simulation on one thread (see the thread caps above), so this is the
# number of cores the grid takes. Six, not one per core: this machine has 4 performance and 4 efficiency cores,
# and a worker on each leaves nothing to run the machine. Override with TINYCA3_SWEEP_WORKERS.
WORKERS = int(os.environ.get("TINYCA3_SWEEP_WORKERS", "6"))
OUT = ROOT / "results" / "layout_B" / "weak_drive_sweep.json"
OUT_VOL = ROOT / "results" / "layout_B" / "weak_drive_sweep_vol.json"
OUT_FINE = ROOT / "results" / "layout_B" / "weak_drive_sweep_fine.json"
OUT_DOWN = ROOT / "results" / "layout_B" / "weak_drive_sweep_down.json"


def one(scale, g, ht7=0.0, reach="pattern", seed=1):
    from cells import h
    from circuit import (BASIC, CELL_IDS, MOD_PATTERN, PATTERN_ORDER, PATTERNS, Circuit,
                         CircuitParams, class_synapse_masks)
    from run_pilot import ENC_START_MS, ENC_STEP_MS
    from stc import MOD_CELLS, VOLUME_CELLS
    circ = Circuit(CircuitParams(seed=seed, mf_scale_5ht=scale))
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
    return dict(scale=scale, g=g, ht7=ht7, reach=reach, seed=seed, rate_Hz=rates,
                Tt={k[4:]: float(r["Tt"][m].mean()) for k, m in class_synapse_masks(circ).items()})


def main():
    if len(sys.argv) in (5, 6):
        seed = int(sys.argv[5]) if len(sys.argv) == 6 else 1
        print(json.dumps(one(float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), sys.argv[4], seed)))
        return
    vol, fine = "--volume" in sys.argv, "--fine" in sys.argv
    down = "--down" in sys.argv
    if fine or down:
        scales = DOWN_SCALES if down else FINE_SCALES
        grid = [(s, g, h7, "volume", sd) for s in scales for g in G for h7 in HT7 for sd in FINE_SEEDS]
    elif vol:
        grid = [(s, g, h7, r, 1) for s in SCALES for g in G for h7 in HT7 for r in ("pattern", "volume")]
    else:
        grid = [(s, g, 0.0, "pattern", 1) for s in SCALES for g in G]

    out = OUT_DOWN if down else OUT_FINE if fine else OUT_VOL if vol else OUT
    # Each run is cached under its own parameters, so stopping the grid costs only the runs in flight and
    # starting it again picks up where it left off. Delete the cache to force the whole grid to run afresh.
    # --down shares the --fine cache: the two grids differ only in which scales they ask for, and the overlap
    # at 0.05 is the same 20 runs under both.
    cache = (OUT_FINE if down else out).with_name((OUT_FINE if down else out).stem + "_cache")
    cache.mkdir(parents=True, exist_ok=True)

    def run(a):
        f = cache / ("run_s{0}_g{1}_h{2}_{3}_seed{4}.json".format(*a).replace("-", "m"))
        if f.exists():
            return json.loads(f.read_text())
        p = subprocess.run([sys.executable, __file__, str(a[0]), str(a[1]), str(a[2]), a[3], str(a[4])],
                           capture_output=True, text=True, check=True)
        r = json.loads(p.stdout.strip().splitlines()[-1])
        f.write_text(json.dumps(r, ensure_ascii=False))     # written only once the run came back whole
        return r
    done = sum((cache / ("run_s{0}_g{1}_h{2}_{3}_seed{4}.json".format(*a).replace("-", "m"))).exists()
               for a in grid)
    print(f"{len(grid)} runs, {done} already cached in {cache}", flush=True)
    with ThreadPoolExecutor(WORKERS) as ex:
        res = list(ex.map(run, grid))
    out.write_text(json.dumps(res, indent=1, ensure_ascii=False))
    print(f"saved {out}  ({len(res)} runs)")


if __name__ == "__main__":
    main()

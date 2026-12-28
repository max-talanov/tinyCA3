"""Pilot: encoding of the patterns (6, or 7 in layout B7), DA/5-HT, then 8 h of slow STC dynamics with four replay epochs.

Single seed, hand-calibrated weights (circuit.CircuitParams). A pilot: its numbers are not accepted results.
Saves results/pilot.npz (+ results/pilot_events.pkl) for make_figures.py.

Timeline (real time, no compression):
  0 s       online encoding block: the patterns in turn (layout B: X, +, =, ‖, X∪+, =∪‖; B7: B, then X∪‖; v1: Λ, V, I, O,
            Λ∪V, Λ∪V∪I), each 3 x 100 ms at 100 Hz into EC_k, 0.4 s apart,
            next pattern 1 s later (L&T 2021 learning protocol); DA (X cells) and 5-HT (+ cells) on for 60 min
            from the encoding of X and +
  0.5, 1.5, 3, 6 h  replay epochs: 20 triggered SWR events each, 90 s apart (30 min)
  between   offline integration of Tt, z, P every 10 s
  after every replay event: D3 replay downscaling of non-replayed inputs, W = s (1 + Tt + z) (on by default since
            2026-12-22, D3_ETA; --downscale 0 for the earlier runs)
Usage: .venv/bin/python run_pilot.py                      (seed 1, full output for make_figures.py)
       .venv/bin/python run_pilot.py --seed 3 --light     (results/seeds/pilot_s3.pkl, no voltages or spikes)
       .venv/bin/python run_pilot.py --seed 3 --light --no-replay   (paired control: no SWR events, same slow dynamics)
       .venv/bin/python run_pilot.py --seed 3 --light --no-stc   (STP only: P1 plastic = 0, no tags, no capture;
            results/seeds/pilot_s3_nostc.pkl)
       .venv/bin/python run_pilot.py --seed 3 --light --prp-block   (anisomycin analogue: alpha_P = 0, no PRPs, so
            no capture; check 1 of the algorithm doc section 4, T7 (b) of the plan; results/seeds/pilot_s3_prpblock.pkl)
       .venv/bin/python run_pilot.py --seed 3 --light --mod-min 10   (DA and 5-HT on for 10 min instead of 60;
            results/seeds/pilot_s3_mod10.pkl)
       .venv/bin/python run_pilot.py --seed 3 --light --mod-min 10 --gate 30   (DA and 5-HT for 10 min switch on a
            synthesis trigger that decays with 30 min; results/seeds/pilot_s3_mod10_gate30.pkl)
       .venv/bin/python run_pilot.py --seed 3 --light --replay-da 10   (VTA mode: an event that replays the DA pattern
            releases DA onto its cells for 10 min; algorithm doc section 2.6, McNamara et al. 2014 via S&A Ch. 14)
       .venv/bin/python run_pilot.py --seed 3 --light --mod-min 10 --gate 30 --volume   (volume transmission: DA and
            5-HT reach every pyramidal cell, so only the tags make capture specific)
       .venv/bin/python run_pilot.py --seed 3 --light --mod-min 10 --gate 30 --volume --ht-girk 6e-5 --ht7-ih 5
            (both 5-HT receptors: 5-HT1A -> Kir3 and 5-HT7 -> cAMP -> Ih, +5 mV; Bickmeyer et al. 2002)
The pattern layout is set by TINYCA3_LAYOUT (circuit.py, default B); output goes to circuit.RESULTS.
The seed sets the background noise, the sparse trigger wiring (P8) and the trigger subsets of every event.
"""
import argparse
import pickle
import time
from pathlib import Path

import numpy as np

from circuit import (CELL_IDS, LAYOUT, MOD_PATTERN, PATTERN_ORDER, PATTERNS, PROBES, RESULTS, Circuit, CircuitParams,
                     class_synapse_masks, pattern_synapse_mask)
import depression
import downscale
from stc import MOD_CELLS, VOLUME_CELLS, ModPulse, STCParams, advance, modulator_at

OUT = RESULTS
T_END_S = 8 * 3600.0
EPOCHS_H = (0.5, 1.5, 3.0, 6.0)
N_EVENTS, EVENT_GAP_S = 20, 90.0
ENC_START_MS, ENC_STEP_MS = 300.0, 2300.0
EVENT_MS, SWR_AT_MS = 450.0, 200.0
# Probe synapses (pre, post): release, tag and captured weight recorded every 0.5 ms in every online block, so the
# per-spike efficacy (release / U) * (1 + Tt + z) can be read out (comparison report of 2026-11-20). PROBES comes
# from the layout in circuit.py: one probe per synapse class.
# D3, SWR-triggered depression of non-replayed inputs (Norimoto et al. 2018; docs/plasticity_processes_2026-12-22.md):
# on by default since 2026-12-23. After every replay event, a P1 synapse whose presynaptic cell fired and whose
# postsynaptic cell did not is scaled by (1 - D3_ETA) per presynaptic spike toward the floor D3_S_MIN (downscale.py,
# variant 1b of docs/replay_plasticity_plan_2026-12-04.md). D3_ETA is calibrated on replay_bench.py to the plan's
# target of about -20% for untagged synapses over the four replay epochs. --downscale 0 switches it off and gives the
# runs of every report before 2026-12-23.
D3_ETA = 0.2                   # replay_bench.py, 2026-12-23, with D3_W_MAX: untagged -20.5%, captured -0.2% (seed 1)
D3_S_MIN = 0.75
# Phase 2 (2026-12-23): the cut is eta * f(W), f = clip((D3_W_MAX - W) / (D3_W_MAX - 1), 0, 1), so strong (captured)
# synapses are spared (downscale.sparing). --d3-wmax 0 gives the uniform rule.
D3_W_MAX = 1.5                 # the uniform rule (D3_ETA 0.1, no sparing) was the default on 2026-12-23 only
# D2, presynaptic A1R inhibition: tonic adenosine lowers release, U -> U (1 - i_tonic) on every P1 synapse. i_tonic =
# 0.15 at rat Schaffer collaterals, 34 C, 2.5 mM Ca (Mitchell, Lupica & Dunwiddie 1993), the value of TMSynPI in
# tinyHippo-bio-plasticity. The phasic, activity-released part is not modelled. On by default since 2026-12-28 (--a1r 0 for off). c_pre, the
# calcium per presynaptic spike, scales with release too (circuit.set_release_scale), so D2 also reaches the tag rule.
D2_TONIC = 0.15
# D5 needs low-frequency stimulation soon after induction, which the main protocol has none of: --lfs adds one, 1 Hz
# for LFS_N pulses onto the cells of the DA pattern, LFS_DELAY_S after encoding ends (Staubli & Lynch 1990: 5-15 min;
# Sajikumar & Frey 2004: 5 min). LFS_W is the suprathreshold single-input weight of swr_random_vs_pattern.CUE_W. The
# block runs in the encoding (awake) state. --d5 applies depression.depotentiate after it; without --d5 the same
# stimulation acts only through the calcium rule.
LFS_DELAY_S, LFS_HZ, LFS_N, LFS_W = 300.0, 1.0, 30, 0.015
LFS_MS = LFS_N * 1000.0 / LFS_HZ + 500.0
# D6, heterosynaptic depression (depression.heterosynaptic): --d6 <eta>, off by default; 0.5 is the value used.
REPLAY_FRACTION = 0.8          # pattern k counts as replayed if >= 80% of its cells spike in the event window


def compact_probes(t0_s, kind, t, rec, every=20):
    """Probe traces of one online block, compacted: the values at each presynaptic spike (spk_*) and Tt, z every
    `every` samples (10 ms). Sample 0 is taken inside finitialize, before run_block restores Tt and z, so it is
    dropped."""
    out = dict(t0_s=t0_s, kind=kind, t=t[1::every].astype(np.float32))
    for name, r in rec.items():
        idx = np.nonzero(np.diff(r["n_pre"]) > 0)[0] + 1
        out[name] = dict(spk_t=t[idx], spk_rel=r["last_rel"][idx], spk_Tt=r["Tt"][idx], spk_z=r["z"][idx],
                         Tt=r["Tt"][1::every].astype(np.float32), z=r["z"][1::every].astype(np.float32))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--light", action="store_true", help="store events without spikes and voltages")
    ap.add_argument("--no-replay", action="store_true", help="skip the SWR events (paired control)")
    ap.add_argument("--replay-da", type=float, default=0.0,
                    help="minutes of DA onto the DA-pattern cells after an event that replays that pattern (0 = off)")
    ap.add_argument("--replay-da-amp", type=float, default=1.0)
    ap.add_argument("--no-encoding-da", action="store_true",
                    help="no DA pulse at encoding (5-HT unchanged): the DA pattern gets DA only from replay (experiment X4)")
    ap.add_argument("--mod-min", type=float, default=60.0,
                    help="minutes of DA and 5-HT from the encoding of their patterns (default 60, Lehr 2022)")
    ap.add_argument("--gate", type=float, default=0.0,
                    help="synthesis trigger: the modulator switches on a per-cell synthesis state that decays with "
                         "this time constant (min); 0 = off, theta_pro follows the modulator (L&T 2021)")
    ap.add_argument("--prp-block", action="store_true",
                    help="PRP synthesis blocked (alpha_P = 0): tags are set but never captured")
    ap.add_argument("--ht-girk", type=float, default=0.0,
                    help="5-HT1A -> Kir3 (GIRK) conductance (S/cm2) on the pyramidal cells 5-HT reaches, on while 5-HT "
                         "is present; 6e-5 gives the measured 4.3 mV hyperpolarization (neuron/ch_GIRK.mod, Johnston et al. 2014). 0 = off")
    ap.add_argument("--volume", action="store_true",
                    help="volume transmission: DA and 5-HT reach every pyramidal cell instead of the cells of their "
                         "own pattern. Tagging is unchanged, so only the tags make capture specific. Receptor "
                         "currents (--ht-girk, --ht7-ih) then act in every pyramidal cell too (suffix _vol)")
    ap.add_argument("--ht7-ih", type=float, default=0.0,
                    help="5-HT7 -> cAMP -> Ih: depolarizing shift (mV) of the ch_HCNp activation curve in the cells "
                         "5-HT reaches, while 5-HT is present. 5 mV is the measured shift (Bickmeyer et al. 2002, "
                         "Eur J Neurosci 16:209). 0 = off (suffix _ht7)")
    ap.add_argument("--kappa-5ht", type=float, default=1.0,
                    help="gain of 5-HT (through 5-HT7) on the synthesis trigger, kept apart from kappa_DA "
                         "(architecture doc Eq. 2); 1 = the same gate as DA")
    ap.add_argument("--mf-5ht", type=float, default=1.0,
                    help="mossy-fibre weight onto the 5-HT cells x this (weaker encoding of +; 1 = calibrated drive)")
    ap.add_argument("--trace", action="store_true",
                    help="with --light: also keep the spikes and voltages (1 ms, float32) of encoding and of every event, "
                         "the 5-ms tag trace of encoding, and 1 + Tt + z of every synapse before and after each event "
                         "(suffix _trace; extended report of 2026-11-27)")
    ap.add_argument("--downscale", type=float, default=D3_ETA,
                    help="D3 replay downscaling (phase 1b of docs/replay_plasticity_plan_2026-12-04.md): after each "
                         "replay event, scale the P1 synapses whose presynaptic cell fired and postsynaptic cell did "
                         "not by (1 - eta) per presynaptic spike, toward --s-min (downscale.py). Default D3_ETA (on; "
                         "suffix _ds<eta>); 0 = off, as in every run before 2026-12-23 (no suffix)")
    ap.add_argument("--s-min", type=float, default=D3_S_MIN, help="floor of the sleep scaling factor s")
    ap.add_argument("--d3-wmax", type=float, default=D3_W_MAX if D3_W_MAX else 0.0,
                    help="D3 phase 2: spare synapses with W = 1 + Tt + z near this value (0 = the uniform rule; "
                         "suffix _wm<x>)")
    ap.add_argument("--a1r", type=float, default=D2_TONIC,
                    help=f"D2 tonic A1R inhibition of P1 release, U, the weight and c_pre x (1 - a1r); default {D2_TONIC} "
                         "= Mitchell et al. 1993 (on since 2026-12-28; --a1r 0 switches it off; suffix _a1r<x>)")
    ap.add_argument("--lfs", action="store_true", help="the LFS protocol onto the DA pattern (suffix _lfs)")
    ap.add_argument("--d5", action="store_true", help="D5 depotentiation after the LFS block (needs --lfs; suffix _d5)")
    ap.add_argument("--d6", type=float, default=0.0, help="D6 heterosynaptic depression at this eta (suffix _d6<x>)")
    ap.add_argument("--no-stc", action="store_true",
                    help="STP only: P1 synapses with plastic = 0 (no tag, no capture), everything else unchanged")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    cp, sp = CircuitParams(seed=args.seed, mf_scale_5ht=args.mf_5ht), STCParams(alpha_P=0.0 if args.prp_block else 1.0,
                                                         tau_G_min=args.gate,
                                                         kappa={"DA": 1.0, "5-HT": args.kappa_5ht})
    circ = Circuit(cp)
    n = len(circ.p1)
    post_idx = circ.p1_post
    masks = {k: pattern_synapse_mask(circ, k) for k in PATTERN_ORDER}
    masks.update(class_synapse_masks(circ))            # layout B: per synapse class, keys 'syn:<class>'
    if args.no_stc:
        for _, _, s in circ.p1:
            s.plastic = 0
    if args.d5 and not args.lfs:
        raise SystemExit("--d5 needs --lfs: without low-frequency stimulation D5 never acts")
    if args.a1r > 0:                                    # D2: tonic A1R on the recurrent terminals
        circ.set_release_scale(1.0 - args.a1r)          # U, the weight and c_pre all x (1 - a1r) (2026-12-24)
    from cells import h
    syn_of = {(a, b): s for a, b, s in circ.p1}
    probe_rec = {}
    for name, ab in PROBES.items():
        s = syn_of[ab]
        probe_rec[name] = {}
        for var in ("last_rel", "Tt", "z", "n_pre"):
            v = h.Vector()
            v.record(getattr(s, f"_ref_{var}"), 0.5)
            probe_rec[name][var] = v
    probes = []          # one dict per online block: t (ms in block), t0_s (block start), and the probe traces

    def grab_probes(t0_s, kind):
        probes.append(compact_probes(t0_s, kind, np.array(circ.trec),
                                     {name: {var: np.array(v) for var, v in rec.items()}
                                      for name, rec in probe_rec.items()}))
    Tt, z, P = np.zeros(n), np.zeros(n), np.zeros(len(CELL_IDS))
    REACH = "volume" if args.volume else "pattern"
    ht_cells = VOLUME_CELLS if args.volume else MOD_CELLS["5-HT"]
    ht_segs = [seg for cid in sorted(ht_cells) for key in ("soma", "dend") for seg in circ.pyr[cid][key]]
    HCN_VHALFL = -90.0                      # ch_HCNp default (params/Bezaire template); 5-HT7 shifts it up

    def set_girk(g):
        """5-HT1A -> Kir3 on the cells 5-HT reaches (pyramidal only: Johnston et al. 2014 found none in PV basket
        cells)."""
        for seg in ht_segs:
            seg.ch_GIRK.gmax = g

    def set_ht7(shift):
        """5-HT7 -> cAMP -> Ih: depolarizing shift of the ch_HCNp activation curve (Bickmeyer et al. 2002)."""
        for seg in ht_segs:
            seg.ch_HCNp.vhalfl = HCN_VHALFL + shift

    # --- encoding (one online block) ---------------------------------------------------------------------------
    enc_on = {k: ENC_START_MS + i * ENC_STEP_MS for i, k in enumerate(PATTERN_ORDER)}
    for k, t_on in enc_on.items():
        circ.schedule_encoding(k, t_on)
    t_enc_ms = ENC_START_MS + len(PATTERN_ORDER) * ENC_STEP_MS
    tt_rec = [h.Vector() for _ in range(n)]
    for vec, (_, _, s) in zip(tt_rec, circ.p1):
        vec.record(s._ref_Tt, 5.0)
    t0 = time.time()
    circ.set_state(replay=False)                        # encoding state
    recep_play = []
    t_ht = enc_on[MOD_PATTERN["5-HT"]]                  # step on at the 5-HT onset (encoding of its pattern)
    for kind, base, on in (("girk", 0.0, args.ht_girk), ("ht7", HCN_VHALFL, HCN_VHALFL + args.ht7_ih)):
        if (args.ht_girk if kind == "girk" else args.ht7_ih) <= 0:
            continue
        for seg in ht_segs:
            tv, gv = h.Vector([0.0, t_ht]), h.Vector([base, on])
            gv.play(seg._ref_gmax_ch_GIRK if kind == "girk" else seg._ref_vhalfl_ch_HCNp, tv, 0)
            recep_play.append((tv, gv))
    enc = circ.run_block(t_enc_ms, Tt, z, P, block=0)
    for _, gv in recep_play:
        gv.play_remove()
    set_ht7(0.0)                                        # Vector.play leaves the last value in place
    circ.clear_schedules()
    print(f"encoding block {t_enc_ms / 1000:.1f} s simulated in {time.time() - t0:.0f} s", flush=True)
    grab_probes(0.0, "encoding")
    enc["Tt_trace"] = np.array([np.array(v) for v in tt_rec])
    for v in tt_rec:
        v.play_remove()
    Tt, z = enc["Tt"], enc["z"]
    t_s = t_enc_ms / 1000.0
    t_tag = np.where(Tt > depression.THETA_TAG, t_s, np.nan)          # D5: when each tag was set
    plast_log = []                                                    # what D3, D5 and D6 did, block by block
    if args.d6 > 0:                                                   # D6 per pattern presentation
        dsum, nh = np.zeros(n), 0
        for k, t_on in enc_on.items():
            a, b = int(t_on / 5.0), min(int((t_on + ENC_STEP_MS) / 5.0), enc["Tt_trace"].shape[1] - 1)
            dTt = enc["Tt_trace"][:, b] - enc["Tt_trace"][:, a]
            cnt = downscale.spike_counts(enc["spikes"], (t_on, t_on + ENC_STEP_MS))
            d, h_ = depression.heterosynaptic(dTt, cnt > 0, circ.p1_pre, post_idx, eta=args.d6)
            dsum += d
            nh += h_
        Tt = depression.apply_floor(Tt + dsum)
        plast_log.append(dict(t_s=t_s, kind="encoding", d6_n=nh, d6_sum=float(dsum.sum())))
        print(f"D6 at encoding: {nh} synapse-episodes depressed, total dTt {dsum.sum():.3f}", flush=True)
    pulses = [ModPulse(m, enc_on[k] / 1000.0, 60.0 * args.mod_min, reach=REACH) for m, k in MOD_PATTERN.items()]
    if args.no_encoding_da:
        pulses = [p for p in pulses if p.source != "DA"]

    # --- slow dynamics and replay ------------------------------------------------------------------------------
    slow = dict(t=[], Tt=[], z=[], P=[], G=[], M_DA=[], M_5HT=[], s=[])
    G = None

    def log(t, Tt_, z_, P_, G_=None):
        if not slow["t"] or t - slow["t"][-1] >= (9.9 if args.trace else 59.9):   # --trace: every 10 s
            _, src = modulator_at(pulses, t)
            slow["t"].append(t)
            slow["Tt"].append({k: float(Tt_[m].mean()) for k, m in masks.items()})
            slow["z"].append({k: float(z_[m].mean()) for k, m in masks.items()})
            slow["P"].append(P_.copy())
            slow["G"].append(np.zeros_like(P_) if G_ is None else G_.copy())
            slow["M_DA"].append(src["DA"])
            slow["M_5HT"].append(src["5-HT"])
            slow["s"].append({k: float(circ.s[m].mean()) for k, m in masks.items()})

    log(t_s, Tt, z, P)
    snapshots = {"end of encoding": (t_s, (Tt + z).copy())}
    events = []
    block = 1
    event_times = [h_ * 3600.0 + i * EVENT_GAP_S for h_ in EPOCHS_H for i in range(N_EVENTS)]
    sched = [(t_, "swr") for t_ in event_times] + ([(t_s + LFS_DELAY_S, "lfs")] if args.lfs else [])
    sched.sort()
    lfs_cells = sorted(PATTERNS[MOD_PATTERN["DA"]])
    for ev_t, kind in sched + [(T_END_S, "end")]:
        Tt, z, P, G = advance(Tt, z, P, post_idx, pulses, t_s, ev_t, sp, on_step=log, G=G)
        t_s = ev_t
        if kind == "end":
            break
        if kind == "lfs":
            circ.set_state(replay=False)
            for i in range(LFS_N):
                circ.schedule_cue(lfs_cells, 100.0 + i * 1000.0 / LFS_HZ, w=LFS_W, jitter=0.0)
            Tt0 = Tt.copy()
            r = circ.run_block(LFS_MS, Tt, z, P, block=block)
            circ.clear_schedules()
            block += 1
            Tt, z = r["Tt"], r["z"]
            cnt = downscale.spike_counts(r["spikes"], (0.0, LFS_MS))
            if args.d6 > 0:
                d, nh = depression.heterosynaptic(Tt - Tt0, cnt > 0, circ.p1_pre, post_idx, eta=args.d6)
                Tt = depression.apply_floor(Tt + d)
            t_tag = depression.tag_times(Tt0, Tt, t_tag, t_s)
            n5 = 0
            if args.d5:
                Tt, n5 = depression.depotentiate(Tt, t_tag, t_s, cnt, circ.p1_pre)
            lfs_info = dict(t_s=t_s, kind="lfs", spikes={c: int(k) for c, k in zip(CELL_IDS, cnt)}, d5_reset=n5,
                            dTt_block=float((r["Tt"] - Tt0).sum()))
            plast_log.append(lfs_info)
            print(f"LFS at {t_s / 60:.1f} min: spikes of the stimulated cells "
                  f"{[int(cnt[CELL_IDS.index(c)]) for c in lfs_cells]}, D5 reset {n5} tags", flush=True)
            continue
        if args.no_replay:
            continue
        circ.set_state(replay=True)                     # replay state
        ht_on = modulator_at(pulses, t_s)[1]["5-HT"] > 0
        set_girk(args.ht_girk if ht_on else 0.0)
        set_ht7(args.ht7_ih if ht_on else 0.0)
        circ.schedule_swr(SWR_AT_MS, event=block)
        w_before = (circ.s * (1.0 + Tt + z)).astype(np.float32)        # W = s (1 + Tt + z); s = 1 without --downscale
        Tt0 = Tt.copy()
        r = circ.run_block(EVENT_MS, Tt, z, P, block=block)
        grab_probes(t_s, "replay")
        circ.clear_schedules()
        block += 1
        Tt, z = r["Tt"], r["z"]
        rec = dict(t_s=t_s, kind="swr")
        if args.d6 > 0:
            cnt = downscale.spike_counts(r["spikes"])
            d, rec["d6_n"] = depression.heterosynaptic(Tt - Tt0, cnt > 0, circ.p1_pre, post_idx, eta=args.d6)
            Tt = depression.apply_floor(Tt + d)
        t_tag = depression.tag_times(Tt0, Tt, t_tag, t_s)
        if args.downscale > 0:
            s_new, rec["d3_n"] = downscale.update(circ.s, r["spikes"], circ.p1_pre, circ.p1_post, args.downscale,
                                                  args.s_min, W=1.0 + Tt + z,
                                                  w_max=args.d3_wmax if args.d3_wmax > 0 else None)
            circ.set_scaling(s_new)
        plast_log.append(rec)
        win = lambda st: np.any((st > SWR_AT_MS - 5) & (st < EVENT_MS - 10))
        active = {cid for cid in CELL_IDS if win(r["spikes"][("PYR", cid)])}
        frac = {k: len(active & set(PATTERNS[k])) / len(PATTERNS[k]) for k in PATTERN_ORDER}
        replayed = [k for k in PATTERN_ORDER if frac[k] >= REPLAY_FRACTION]
        ev = dict(t_s=t_s, frac=frac, replayed=replayed, n_active=len(active), active=sorted(active))
        if not args.light:
            ev.update(spikes={k: v for k, v in r["spikes"].items()}, v=r["v"], t=r["t"])
        elif args.trace:
            ev.update(spikes={k: v.astype(np.float32) for k, v in r["spikes"].items()},
                      v={k: v[::2].astype(np.float32) for k, v in r["v"].items()}, t=r["t"][::2].astype(np.float32),
                      W_before=w_before, W_after=(circ.s * (1.0 + Tt + z)).astype(np.float32))
        events.append(ev)
        if args.replay_da > 0 and MOD_PATTERN["DA"] in replayed and len(active) < 23:
            pulses.append(ModPulse("DA", t_s, 60.0 * args.replay_da, args.replay_da_amp, reach=REACH))
            ev["da"] = True
        print(f"t={t_s / 3600:.2f} h  active {len(active):2d}  replayed {replayed}", flush=True)
        if abs(t_s - EPOCHS_H[1] * 3600.0 - (N_EVENTS - 1) * EVENT_GAP_S) < 1:
            snapshots["after epoch 2 (~1.98 h)"] = (t_s, (Tt + z).copy())
    log(t_s, Tt, z, P, G)
    snapshots["8 h"] = (t_s, (Tt + z).copy())

    if args.light:
        (OUT / "seeds").mkdir(exist_ok=True)
        suffix = "_norep" if args.no_replay else (f"_rda{args.replay_da:g}" if args.replay_da > 0 else "")
        if args.no_encoding_da:
            suffix = "_noencda" + suffix
        if args.no_stc:
            suffix = "_nostc" + suffix
        if args.prp_block:
            suffix = "_prpblock" + suffix
        if args.gate > 0:
            suffix = f"_gate{args.gate:g}" + suffix
        if args.mod_min != 60.0:
            suffix = f"_mod{args.mod_min:g}" + suffix
        if args.mf_5ht != 1.0:
            suffix += f"_mf{args.mf_5ht:g}"
        if args.volume:
            suffix += "_vol"
        if args.ht_girk > 0:
            suffix += "_girk"
        if args.ht7_ih > 0:
            suffix += "_ht7"
        if args.kappa_5ht != 1.0:
            suffix += f"_k{args.kappa_5ht:g}"
        if args.downscale > 0 and not args.no_replay:     # without events D3 never acts: same run as --downscale 0
            suffix += f"_ds{args.downscale:g}" + (f"_smin{args.s_min:g}" if args.s_min != 0.75 else "")
            suffix += f"_wm{args.d3_wmax:g}" if args.d3_wmax > 0 else ""
        if args.a1r > 0:
            suffix += f"_a1r{args.a1r:g}"
        if args.lfs:
            suffix += "_lfs" + ("_d5" if args.d5 else "")
        if args.d6 > 0:
            suffix += f"_d6{args.d6:g}"
        if args.trace:
            suffix += "_trace"
        name = OUT / "seeds" / f"pilot_s{args.seed}{suffix}.pkl"
        with open(name, "wb") as f:
            pickle.dump(dict(layout=LAYOUT, seed=args.seed, no_replay=args.no_replay, replay_da=args.replay_da,
                             pulses=[p.__dict__ for p in pulses], slow_t=np.array(slow["t"]),
                             slow_Tt=slow["Tt"], slow_z=slow["z"], slow_P=np.array(slow["P"]),
                             slow_G=np.array(slow["G"]), gate=args.gate, events=events,
                             z_final=z, Tt_final=Tt, s_final=circ.s.copy(), slow_s=slow["s"],
                             downscale=args.downscale, s_min=args.s_min, d3_wmax=args.d3_wmax, a1r=args.a1r,
                             lfs=args.lfs, d5=args.d5, d6=args.d6, plast_log=plast_log, snapshots=snapshots, masks=masks,
                             p1_pre=circ.p1_pre, p1_post=circ.p1_post, params=cp.__dict__, no_stc=args.no_stc, prp_block=args.prp_block, mod_min=args.mod_min, ht_girk=args.ht_girk, mf_5ht=args.mf_5ht,
                             reach=REACH, ht7_ih=args.ht7_ih, kappa=dict(sp.kappa),
                             probes=probes, probe_pairs=PROBES, U=float(circ.p1[0][2].U),
                             enc=(dict(t=enc["t"][::2].astype(np.float32), enc_on=enc_on, t_enc_ms=t_enc_ms,
                                       spikes={k: v.astype(np.float32) for k, v in enc["spikes"].items()},
                                       v={k: v[::2].astype(np.float32) for k, v in enc["v"].items()},
                                       Tt_trace=enc["Tt_trace"].astype(np.float32)) if args.trace else None)), f)
        print("saved", name)
        return
    np.savez_compressed(OUT / "pilot.npz", slow_t=np.array(slow["t"]), slow_P=np.array(slow["P"]),
                        slow_M_DA=np.array(slow["M_DA"]), slow_M_5HT=np.array(slow["M_5HT"]),
                        p1_pre=circ.p1_pre, p1_post=circ.p1_post)
    with open(OUT / "pilot_events.pkl", "wb") as f:
        pickle.dump(dict(layout=LAYOUT, enc=dict(t=enc["t"], spikes=enc["spikes"], v=enc["v"], Tt_trace=enc["Tt_trace"]),
                         enc_on=enc_on, t_enc_ms=t_enc_ms, slow_Tt=slow["Tt"], slow_z=slow["z"], events=events,
                         snapshots=snapshots, pulses=[p.__dict__ for p in pulses], params=cp.__dict__,
                         stc_params=sp.__dict__, masks={k: m for k, m in masks.items()}), f)
    print("saved", OUT / "pilot.npz", OUT / "pilot_events.pkl")


if __name__ == "__main__":
    main()

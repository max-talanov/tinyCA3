"""tinyCA3's calcium rule driven by the induction protocols of Rodrigues et al. 2023 (eLife 12:e80152).

The rule is the STC part of neuron/TMExp2SynNMDA_STC.mod (reference/stc_numpy.py), with its default parameters:
calcium c jumps by c_pre (after tc_delay) at each presynaptic spike and by c_post at each postsynaptic spike, decays
with tau_c, and drives the early weight (tag) Tt through two thresholds. Here it is integrated exactly between spikes
(c is exponential, Tt is linear in each threshold regime), so protocols of 900 pulses run in milliseconds; the exact
solver is checked against the forward-Euler reference at the start.

Outcome: 100 * Tt at the end of the protocol, the early weight change in % of w0 (W = 1 + Tt + z, z = 0 here because
no PRP is made during induction). Rodrigues et al. read their outcome from the plasticity Markov chain at the end of
the protocol, also as % change, so the two are compared directly. Signs only are compared with the experiments,
because the rule is deterministic and has no temperature, age, [Ca2+]o or [Mg2+]o.

Usage: python markov_protocols.py            (writes results/markov_compare/*.png and summary.txt)
"""
import os

import numpy as np

from reference.stc_numpy import STC_DEFAULTS, stc_single

# The running network (circuit.CircuitParams) uses the L&T 2021 slice values c_pre = 1.0, c_post = 0.2758; the mod
# defaults 0.6 / 0.1655 are the L&T network values, which never reach theta_p in tinyCA3's cells. Both are run.
PARAM_SETS = {"network": dict(STC_DEFAULTS, c_pre=1.0, c_post=0.2758), "mod_default": dict(STC_DEFAULTS)}
P = PARAM_SETS["network"]
OUT = os.path.join("results", "markov_compare")


def tag_after(pre_ms, post_ms, p=None):
    p = P if p is None else p
    """Exact Tt at the last calcium event + long enough for c to fall below theta_d (no relaxation after)."""
    ev = [(t + p["tc_delay"], p["c_pre"]) for t in pre_ms] + [(t, p["c_post"]) for t in post_ms]
    ev.sort()
    th, tc, td, kr = p["tau_h"], p["tau_c"], p["theta_d"], p["k_rel"]
    gp, gd, tp, tmax = p["gamma_p"], p["gamma_d"], p["theta_p"], p["Tt_max"]
    regimes = {  # (A, B): dTt/dt = (A - B Tt) / tau_h
        2: (gp * tmax - gd, kr + gp + gd),
        1: (-gd, kr + gd),
        0: (0.0, kr),
    }

    def run(T, dur, reg):
        A, B = regimes[reg]
        return A / B + (T - A / B) * np.exp(-B * dur / th)

    T, c, t = 0.0, 0.0, ev[0][0] if ev else 0.0
    for k, (te, dc) in enumerate(ev):
        dt = te - t
        # advance c (from value c at time t) and T over dt, splitting at threshold crossings
        rem = dt
        for thr, reg in ((tp, 2), (td, 1)):
            if c > thr and rem > 0:
                s = min(rem, tc * np.log(c / thr))
                T = run(T, s, reg)
                c *= np.exp(-s / tc)
                rem -= s
        if rem > 0:
            T = run(T, rem, 0)
            c *= np.exp(-rem / tc)
        c += dc
        t = te
    for thr, reg in ((tp, 2), (td, 1)):  # let the last transient finish
        if c > thr:
            s = tc * np.log(c / thr)
            T = run(T, s, reg)
            c *= np.exp(-s / tc)
    return T


def train(n, f_hz, pre_offsets, post_offsets):
    """n repetitions at f_hz; offsets (ms) of pre and post spikes inside each repetition."""
    period = 1000.0 / f_hz
    pre = [i * period + o for i in range(n) for o in pre_offsets]
    post = [i * period + o for i in range(n) for o in post_offsets]
    return pre, post


def burst_pair(delay, n_post=2, isi=10.0):
    """1Pre{n}Post(delay): delay > 0 pre first; delay < 0 the post burst first and pre |delay| ms after its last spike
    (as Rodrigues' 2Post1Pre50)."""
    if delay >= 0:
        return [0.0], [delay + k * isi for k in range(n_post)]
    post = [k * isi for k in range(n_post)]
    return [post[-1] - delay], post


# Tigaret et al. 2016 protocols as simulated by Rodrigues et al. 2023 (Fig. 2-3): name, reps, Hz, pre, post, exp
ISI = 10.0  # ms between the two spikes of a postsynaptic doublet: assumed (not stated in the text we have)
TIGARET = [
    ("1Pre1Post10", 300, 5, [0.0], [10.0], "NC"),
    ("1Pre2Post10", 300, 5, [0.0], [10.0, 10.0 + ISI], "LTP"),
    ("1Pre2Post50", 300, 5, [0.0], [50.0, 50.0 + ISI], "LTP"),
    ("2Post1Pre50", 300, 5, [ISI + 50.0], [0.0, ISI], "NC"),
    ("2Pre10", 300, 5, [0.0, 10.0], [], "NC"),
    ("2Pre50", 900, 3, [0.0, 50.0], [], "LTD"),
]


def check_exact():
    pre, post = train(20, 20, [0.0], [10.0, 20.0])
    ref = stc_single(pre, post, t_stop=pre[-1] + 400.0, c_pre=P["c_pre"], c_post=P["c_post"])[:, 1]
    ex = tag_after(pre, post)
    # the reference keeps relaxing after the last event; compare at its peak region instead
    return ex, ref[np.argmax(np.abs(ref))], ref[-1]


def main(tag="network"):
    global P, OUT
    P = PARAM_SETS[tag]
    OUT = os.path.join("results", "markov_compare", tag)
    os.makedirs(OUT, exist_ok=True)
    lines = []
    ex, rmax, rend = check_exact()
    lines.append(f"Check, 20 x 1Pre2Post10 at 20 Hz: exact Tt = {ex:.5f}; Euler reference extreme {rmax:.5f}, "
                 f"end {rend:.5f}")

    # calcium per spike pattern, for the explanation
    lines.append(f"Rule: c_pre={P['c_pre']}, c_post={P['c_post']}, tau_c={P['tau_c']} ms, theta_d={P['theta_d']}, "
                 f"theta_p={P['theta_p']}, tag threshold {P['theta_tag']}")

    lines.append("\n[A] Tigaret et al. 2016 protocols (Rodrigues Fig. 3g)")
    lines.append(f"{'protocol':<14}{'reps@Hz':>10}{'experiment':>12}{'tinyCA3 %':>12}{'tagged':>8}")
    tig = {}
    for name, n, f, pre_o, post_o, exp in TIGARET:
        pre, post = train(n, f, pre_o, post_o)
        T = tag_after(pre, post)
        tig[name] = T
        lines.append(f"{name:<14}{f'{n}@{f}':>10}{exp:>12}{100 * T:>12.1f}{'yes' if abs(T) > P['theta_tag'] else 'no':>8}")

    # pairing-number x delay map (Rodrigues Fig. 3h), 1Pre2Post(delay), 5 Hz
    delays = np.arange(-100, 101, 5)
    reps = np.arange(100, 1201, 100)
    M = np.array([[tag_after(*train(n, 5, *burst_pair(d))) for d in delays] for n in reps]) * 100
    lines.append("\n[B] 1Pre2Post(delay) at 5 Hz (Rodrigues Fig. 3h-i): % change")
    for n in (100, 300, 600, 900, 1200):
        row = M[list(reps).index(n)]
        lines.append(f"  {n:>4} reps: " + " ".join(f"{d:+d}:{v:.0f}" for d, v in zip(delays[::4], row[::4])))

    # Dudek & Bear 1992 FDP: 900 presynaptic pulses at 1-50 Hz; two variants for the uncontrolled postsynaptic side
    freqs = [0.5, 1, 2, 3, 5, 10, 20, 30, 50]
    fdp_pre = [100 * tag_after(*train(900, f, [0.0], [])) for f in freqs]
    fdp_bap = [100 * tag_after(*train(900, f, [0.0], [10.0])) for f in freqs]
    lines.append("\n[C] Dudek & Bear 1992, 900 pulses (Rodrigues Fig. 4e: LTD at 3-5 Hz, ~0 at 1 and 10 Hz, LTP at 50 Hz)")
    lines.append(f"{'Hz':>6}{'pre only %':>12}{'pre + BaP@10ms %':>18}")
    for f, a, b in zip(freqs, fdp_pre, fdp_bap):
        lines.append(f"{f:>6}{a:>12.1f}{b:>18.1f}")
    # frequency x pulse number map (Fig. 4f), pre only
    fgrid = np.array([0.5, 1, 2, 3, 5, 7, 10, 15, 20, 30, 40])
    ngrid = np.array([50, 100, 200, 300, 600, 900, 1200])
    FN = np.array([[tag_after(*train(n, f, [0.0], [])) for f in fgrid] for n in ngrid]) * 100

    # Inglebert et al. 2020 STDP: 100 causal / 150 anticausal pairings at 0.3 Hz (Rodrigues Fig. 6a-c)
    dts = np.arange(-100, 101, 10)
    ing = []
    for d in dts:
        if d >= 0:
            pre, post = train(100, 0.3, [0.0], [float(d)])
        else:
            pre, post = train(150, 0.3, [float(-d)], [0.0])
        ing.append(100 * tag_after(pre, post))
    lines.append("\n[D] Inglebert 2020 STDP, 0.3 Hz (data: none/LTD at 1.3-1.8 mM Ca, bidirectional at 3 mM)")
    lines.append("  " + " ".join(f"{d:+d}:{v:.1f}" for d, v in zip(dts, ing)))
    # frequency of a causal 1Pre1Post10 pairing (Rodrigues Fig. 6f, Inglebert: LTD->LTP from 0.3 to 5-10 Hz)
    fpair = [0.1, 0.3, 0.5, 1, 2, 3, 5, 10]
    fp = [100 * tag_after(*train(100, f, [0.0], [10.0])) for f in fpair]
    lines.append("  1Pre1Post10 x100 vs Hz: " + " ".join(f"{f}:{v:.1f}" for f, v in zip(fpair, fp)))

    # Poisson pre/post 10 s (Rodrigues Fig. 7g-h): mean of 20 seeds
    rng = np.random.default_rng(1)
    rates = np.array([0.5, 1, 2, 5, 10, 20, 40])
    PO = np.zeros((len(rates), len(rates)))
    for i, rpost in enumerate(rates):
        for j, rpre in enumerate(rates):
            v = []
            for _ in range(20):
                pre = np.sort(rng.uniform(0, 10000, rng.poisson(rpre * 10))).tolist()
                post = np.sort(rng.uniform(0, 10000, rng.poisson(rpost * 10))).tolist()
                v.append(tag_after(pre, post) if pre or post else 0.0)
            PO[i, j] = 100 * np.mean(v)
    lines.append("\n[E] Poisson pre x post, 10 s, mean of 20 (Rodrigues Fig. 7h: LTP only, rises with pre rate, peaks at"
                 " post 10 Hz)")
    lines.append("  post\\pre " + " ".join(f"{r:>6}" for r in rates))
    for i, rpost in enumerate(rates):
        lines.append(f"  {rpost:>8} " + " ".join(f"{v:>6.1f}" for v in PO[i]))

    # jitter (Rodrigues Fig. 7a): Gaussian jitter sigma on every spike, 20 seeds
    sig = [0, 5, 10, 20, 30, 50]
    lines.append("\n[F] Jitter on Tigaret protocols (Rodrigues Fig. 7a: doublet protocols converge at sigma = 50 ms)")
    for name, n, f, pre_o, post_o, exp in TIGARET[:4]:
        pre0, post0 = train(n, f, pre_o, post_o)
        row = []
        for s in sig:
            v = []
            for _ in range(20 if s else 1):
                pre = np.sort(np.array(pre0) + rng.normal(0, s, len(pre0))).tolist()
                post = np.sort(np.array(post0) + rng.normal(0, s, len(post0))).tolist()
                v.append(tag_after(pre, post))
            row.append(100 * np.mean(v))
        lines.append(f"  {name:<12} " + " ".join(f"s{s}:{v:.0f}" for s, v in zip(sig, row)))

    txt = "\n".join(lines)
    open(os.path.join(OUT, "summary.txt"), "w").write(txt + "\n")
    print(txt)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 3, figsize=(15, 8.5))
    names = [t[0] for t in TIGARET]
    col = {"LTP": "#2a9d8f", "LTD": "#e76f51", "NC": "#8d99ae"}
    a = ax[0, 0]
    a.bar(names, [100 * tig[k] for k in names], color=[col[t[5]] for t in TIGARET])
    a.axhline(0, c="k", lw=0.6)
    a.set_title("A  Tigaret 2016 protocols\n(bar colour = experimental outcome)")
    a.set_ylabel("tinyCA3 early weight change Tt (%)")
    a.tick_params(axis="x", rotation=40)
    a = ax[0, 1]
    v = np.abs(M).max()
    im = a.imshow(M, origin="lower", aspect="auto", cmap="RdBu_r", vmin=-v, vmax=v,
                  extent=[delays[0], delays[-1], reps[0] - 50, reps[-1] + 50])
    a.set_xlabel("delay (ms), 1Pre2Post(delay), 5 Hz")
    a.set_ylabel("pairings")
    a.set_title("B  cf. Rodrigues Fig. 3h")
    fig.colorbar(im, ax=a, label="%")
    a = ax[0, 2]
    a.semilogx(freqs, fdp_pre, "o-", label="pre only")
    a.semilogx(freqs, fdp_bap, "s--", label="pre + BaP 10 ms after")
    a.axhline(0, c="k", lw=0.6)
    a.set_xlabel("frequency (Hz), 900 pulses")
    a.set_ylabel("%")
    a.set_title("C  Dudek & Bear 1992 (cf. Rodrigues Fig. 4e)")
    a.legend()
    a = ax[1, 0]
    v = np.abs(FN).max()
    im = a.imshow(FN, origin="lower", aspect="auto", cmap="RdBu_r", vmin=-v, vmax=v)
    a.set_xticks(range(len(fgrid)), [f"{f:g}" for f in fgrid])
    a.set_yticks(range(len(ngrid)), ngrid)
    a.set_xlabel("frequency (Hz)")
    a.set_ylabel("pulses")
    a.set_title("D  pre only, cf. Rodrigues Fig. 4f")
    fig.colorbar(im, ax=a, label="%")
    a = ax[1, 1]
    a.plot(dts, ing, "o-")
    a.axhline(0, c="k", lw=0.6)
    a.set_xlabel("delay (ms); >0 pre first (100 x), <0 post first (150 x); 0.3 Hz")
    a.set_ylabel("%")
    a.set_title("E  Inglebert 2020 STDP (cf. Rodrigues Fig. 6a-c)")
    a = ax[1, 2]
    v = np.abs(PO).max()
    im = a.imshow(PO, origin="lower", aspect="auto", cmap="RdBu_r", vmin=-v, vmax=v)
    a.set_xticks(range(len(rates)), [f"{r:g}" for r in rates])
    a.set_yticks(range(len(rates)), [f"{r:g}" for r in rates])
    a.set_xlabel("pre rate (Hz)")
    a.set_ylabel("post rate (Hz)")
    a.set_title("F  Poisson 10 s (cf. Rodrigues Fig. 7h)")
    fig.colorbar(im, ax=a, label="%")
    fig.suptitle(f"tinyCA3 calcium rule ({tag}: c_pre={P['c_pre']}, c_post={P['c_post']}) on the protocols of Rodrigues et al. 2023", fontsize=13)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig_markov_protocols.png"), dpi=130)


if __name__ == "__main__":
    import sys
    for tag in (sys.argv[1:] or PARAM_SETS):
        print(f"===== {tag}")
        main(tag)

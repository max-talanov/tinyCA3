"""Two small models behind docs/figs/theta_self_organisation.png (docs/theta_self_organisation.md).

  ei_network(g)   spiking E / PV / O-LM network (leaky integrate-and-fire) with NON-rhythmic drive: independent
                  Poisson input at a constant rate. g scales every recurrent connection; g = 0 is uncoupled.
  regions(K)      four noisy phase oscillators (septum, hippocampus, EC, mPFC) with conduction delays, coupled
                  along the anatomical loops. K scales every coupling; K = 0 is uncoupled.

Both are toys: the parameters are chosen by hand to sit in the theta range, not fitted to data. They are
independent of the tinyCA3 circuit (circuit.py) and share no parameters with it.
"""
import numpy as np

N = dict(E=400, P=60, O=60)
DT = 0.5                                              # ms


def ei_network(g, T=6000.0, seed=1, drive=1.0, cut=()):
    """cut: connections removed, e.g. ("OE",) for O-LM -> E, or "adapt" for the E-cell adaptation.
    returns dict: t (ms), rate (E population rate, Hz), spk {E,P,O: (times ms, cell)}"""
    rng = np.random.default_rng(seed)
    tau_m = dict(E=20.0, P=10.0, O=20.0)
    # external Poisson input: rate per cell (kHz) and jump (threshold = 1)
    ext = dict(E=(0.2 * drive, 0.2), P=(0.3 * drive, 0.2), O=(0.5 * drive, 0.05))
    p = 0.2                                           # connection probability
    # total synaptic strength onto a cell, in units of threshold per (spike per presynaptic cell)
    J = {("E", "E"): 3.0, ("E", "P"): 3.0, ("E", "O"): 2.5, ("P", "E"): -2.5, ("P", "P"): -1.5, ("O", "E"): -6.0,
         ("O", "P"): -1.0}
    J = {k: (0.0 if "".join(k) in cut else x) for k, x in J.items()}
    tau_s = {"E": 5.0, "P": 6.0, "O": 60.0}           # synaptic decay by presynaptic type
    C = {k: (rng.random((N[k[1]], N[k[0]])) < p) / (p * N[k[0]]) for k in J}
    v = {c: rng.random(n) for c, n in N.items()}
    ref = {c: np.zeros(n) for c, n in N.items()}
    s = {k: np.zeros(N[k[1]]) for k in J}
    w = np.zeros(N["E"])                              # spike-triggered adaptation of the E cells
    tau_w, b = 100.0, (0.0 if "adapt" in cut else 0.10)
    steps = int(T / DT)
    rate = np.zeros(steps)
    spk = {c: ([], []) for c in N}
    fired = {c: np.zeros(n, bool) for c, n in N.items()}
    for i in range(steps):
        for k in J:
            s[k] += -s[k] * DT / tau_s[k[0]]
            if fired[k[0]].any():
                s[k] += g * J[k] * C[k][:, fired[k[0]]].sum(1)
        w -= w * DT / tau_w
        new = {}
        for c, n in N.items():
            syn = sum(s[k] / tau_s[k[0]] for k in J if k[1] == c)
            r, a = ext[c]
            v[c] += DT * (-v[c] / tau_m[c] + syn - (w / tau_m[c] if c == "E" else 0)) + a * rng.poisson(r * DT, n)
            v[c] = np.maximum(v[c], -1.0)
            v[c][ref[c] > 0] = 0
            ref[c] -= DT
            f = v[c] >= 1
            v[c][f] = 0
            ref[c][f] = 3.0
            new[c] = f
            idx = np.flatnonzero(f)
            spk[c][0].extend([i * DT] * len(idx))
            spk[c][1].extend(idx)
        w += b * new["E"]
        fired = new
        rate[i] = new["E"].mean() / DT * 1000
    return dict(t=np.arange(steps) * DT, rate=rate, spk={c: (np.array(a), np.array(j)) for c, (a, j) in spk.items()})


def spectrum(rate, skip=1000.0):
    """power spectrum of the rate, normalised by the mean rate: 1 = an uncorrelated Poisson population."""
    from scipy.signal import welch
    x = rate[int(skip / DT):]
    f, p = welch(x, fs=1000 / DT, nperseg=int(1000 / DT), noverlap=int(500 / DT))
    return f, p * N["E"] / (2 * max(x.mean(), 1e-9))


REG = ("MS", "HPC", "EC", "mPFC")
F0 = np.array([8.0, 6.8, 7.4, 6.0])                   # intrinsic frequencies, Hz (illustrative)
# (from, to): relative weight, delay in ms (illustrative)
LINKS = {("MS", "HPC"): (1.0, 5), ("HPC", "MS"): (0.5, 5), ("MS", "EC"): (0.7, 5), ("EC", "HPC"): (0.6, 10),
         ("HPC", "EC"): (0.6, 10), ("HPC", "mPFC"): (0.8, 15), ("mPFC", "HPC"): (0.2, 25), ("mPFC", "EC"): (0.2, 20)}


def regions(K, T=60.0, seed=1, dt=0.001, D=1.0):
    """returns t (s), phases (steps, 4), mean pairwise phase-locking value after 5 s. K in 1/s, D in rad^2/s"""
    rng = np.random.default_rng(seed)
    n = int(T / dt)
    th = np.zeros((n, 4))
    th[0] = rng.uniform(0, 2 * np.pi, 4)
    L = [(REG.index(a), REG.index(b), w, d) for (a, b), (w, d) in LINKS.items()]
    noise = rng.normal(0, np.sqrt(2 * D * dt), (n, 4))
    for i in range(1, n):
        d = 2 * np.pi * F0
        for a, b, w, dl in L:
            d[b] += K * w * np.sin(th[max(i - 1 - dl, 0), a] - th[i - 1, b])
        th[i] = th[i - 1] + dt * d + noise[i]
    x = th[int(5 / dt):]
    plv = np.mean([abs(np.exp(1j * (x[:, a] - x[:, b])).mean()) for a in range(4) for b in range(a)])
    return np.arange(n) * dt, th, plv


def ei_point(a):
    """one run for the sweeps: (g, cut, seed) -> theta peak power, its frequency, E rate, PV rate, O-LM rate"""
    g, cut, seed = a
    r = ei_network(g, T=11000.0, seed=seed, cut=cut)
    f, p = spectrum(r["rate"])
    b = (f >= 4) & (f <= 12)
    k = p[b].argmax()
    hz = [np.sum(r["spk"][c][0] >= 1000) / N[c] / 10 for c in "EPO"]
    return p[b][k], f[b][k], *hz


def region_point(a):
    K, seed = a
    return regions(K, T=40.0, seed=seed)[2]


def region_freqs(K, T=40.0):
    """mean frequency of each region after 5 s, Hz, averaged over SEEDS"""
    F = []
    for s in SEEDS:
        t, th, _ = regions(K, T=T, seed=s)
        F.append((th[-1] - th[5000]) / (2 * np.pi * (t[-1] - t[5000])))
    return np.mean(F, 0)


G = (0, .1, .2, .3, .4, .5, .6, .8, 1.0, 1.2)
CUTS = {"intact": (), "no O-LM to E": ("OE",), "no PV to E": ("PE",), "no E to E": ("EE",), "no adaptation": ("adapt",)}
KS = (0, 2, 4, 6, 8, 10, 12, 15, 20, 25)
SEEDS = (1, 2, 3, 4, 5)


def sweeps(workers=6):
    """every number quoted in the document: {"g": (G, seed, 5), "cut": (CUTS, seed, 5), "K": (KS, seed)}"""
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(workers) as ex:
        a = ex.map(ei_point, [(g, (), s) for g in G for s in SEEDS])
        b = ex.map(ei_point, [(1.0, c, s) for c in CUTS.values() for s in SEEDS])
        c = ex.map(region_point, [(K, s) for K in KS for s in SEEDS])
        n = len(SEEDS)
        return dict(g=np.array(list(a)).reshape(-1, n, 5), cut=np.array(list(b)).reshape(-1, n, 5),
                    K=np.array(list(c)).reshape(-1, n))


if __name__ == "__main__":
    S = sweeps()
    print("theta peak power (1 = uncorrelated), its frequency, rates E / PV / O-LM; mean over seeds, sd of power")
    for name, x in [(f"g = {g}", x) for g, x in zip(G, S["g"])] + list(zip(CUTS, S["cut"])):
        print(f"{name:14s} {x[:, 0].mean():7.1f} ± {x[:, 0].std():6.1f}   {x[:, 1].mean():5.1f} Hz   "
              + " / ".join(f"{h:.1f}" for h in x[:, 2:].mean(0)))
    for seed in SEEDS:                                # its rhythm leaves the theta band, so look above 12 Hz too
        f, p = spectrum(ei_network(1.0, T=11000.0, seed=seed, cut=("OE",))["rate"])
        m = (f >= 2) & (f <= 200)
        print(f"no O-LM to E, seed {seed}: overall peak {p[m].max():.0f} at {f[m][p[m].argmax()]:.0f} Hz")
    for K in (0, 15):
        print(f"K = {K:2d}  region frequencies (Hz) " + ", ".join(f"{r} {f:.2f}" for r, f in zip(REG, region_freqs(K))))
    for K, x in zip(KS, S["K"]):
        print(f"K = {K:2d}  mean pairwise PLV {x.mean():.2f} ± {x.std():.2f}")

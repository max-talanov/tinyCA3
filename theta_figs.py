"""Figures of docs/theta_self_organisation.md:
    docs/figs/theta_architecture.png        the loops (drawing)
    docs/figs/theta_self_organisation.png   A layers (drawing), B and C simulations from theta_model.py
The sweeps are cached in results/theta_sweeps.npz (not in git); delete it after changing theta_model.py.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle

import theta_model as tm
from palette import TYPE

PYR, PV, EC, DG = "#3f3f3f", TYPE["BC"], TYPE["EC"], TYPE["DG"]
OLM, MS, PFC, RE = "#2a8f86", "#882255", "#4a5a8a", "#7a7a9a"
INK, MUTE = "#222222", "#666666"
CACHE = "results/theta_sweeps.npz"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False, "axes.spines.right": False})


def box(ax, x0, y0, x1, y1, text, fc, tc="white", fs=11, ec="none", lw=1.2, z=3, weight="bold"):
    ax.add_patch(FancyBboxPatch((x0 + .6, y0 + .6), x1 - x0 - 1.2, y1 - y0 - 1.2, boxstyle="round,pad=0.6",
                                fc=fc, ec=ec, lw=lw, zorder=z))
    ax.text((x0 + x1) / 2, (y0 + y1) / 2, text, ha="center", va="center", color=tc, fontsize=fs, weight=weight, zorder=z + 1)


def path(ax, pts, c=INK, inh=False, ls="-", lw=2.0, z=2, both=False):
    """a polyline ending in an arrowhead (excitation) or a bar (inhibition)"""
    pts = np.array(pts, float)
    if len(pts) > 2:
        ax.plot(*pts[:-1].T, color=c, lw=lw, ls=ls, zorder=z, solid_joinstyle="round")
    style = "|-|,widthA=0,widthB=0.45" if inh else ("<|-|>" if both else "-|>")
    ax.add_patch(FancyArrowPatch(pts[-2], pts[-1], arrowstyle=style, mutation_scale=15, color=c, lw=lw, ls=ls,
                                 shrinkA=0, shrinkB=1.5 if inh else 0, zorder=z))


def badge(ax, x, y, n, r=1.7):
    ax.add_patch(Circle((x, y), r, fc="white", ec=INK, lw=1.4, zorder=8))
    ax.text(x, y - .05, str(n), ha="center", va="center", fontsize=10.5, weight="bold", zorder=9, color=INK)


def architecture(out):
    fig, ax = plt.subplots(figsize=(14, 10.2))
    ax.set(xlim=(0, 130), ylim=(-8, 87))
    ax.set_aspect("equal")
    ax.axis("off")
    t = lambda x, y, s, c=MUTE, **k: ax.text(x, y, s, color=c, **{"fontsize": 9.5, "va": "center", **k})
    # regions
    for x0, y0, x1, y1, lab, c in [(3, 34, 27, 70, "Entorhinal cortex", EC), (36, 34, 97, 70, "Hippocampus", PYR)]:
        ax.add_patch(FancyBboxPatch((x0, y0), x1 - x0, y1 - y0, boxstyle="round,pad=0,rounding_size=2", fc=c, alpha=.09, ec="none", zorder=0))
        ax.add_patch(FancyBboxPatch((x0, y0), x1 - x0, y1 - y0, boxstyle="round,pad=0,rounding_size=2", fc="none", ec=c, lw=1.3, zorder=1))
        ax.text(x0 + 1.5, y1 - 2.5, lab, color=c, fontsize=12, weight="bold", va="center")
    box(ax, 7, 57, 23, 64, "Layer III", EC)
    box(ax, 7, 47, 23, 54, "Layer II", EC)
    box(ax, 7, 36.5, 23, 43.5, "Layer V (deep)", EC, fs=10)
    for x0, x1, s, c in [(40, 50, "DG", DG), (55, 65, "CA3", PYR), (70, 80, "CA1", PYR), (84, 95, "Subiculum", PYR)]:
        box(ax, x0, 46, x1, 55, s, c, fs=9.5 if s == "Subiculum" else 12)
    box(ax, 104, 74, 124, 82, "mPFC", PFC, fs=12)
    box(ax, 104, 55, 124, 63, "Nucleus reuniens", RE, fs=10)
    # entorhinal-hippocampal loop
    path(ax, [(23, 60.5), (73, 60.5), (73, 55)], EC)
    t(41, 62.3, "direct path to CA1 (gamma 60–120 Hz)", EC, fontsize=9)
    path(ax, [(23, 50.5), (40, 50.5)], EC)
    path(ax, [(31.5, 50.5), (31.5, 57.5), (60, 57.5), (60, 55)], EC)
    t(41, 59, "perforant path", EC)
    path(ax, [(50, 50.5), (55, 50.5)], DG)
    path(ax, [(65, 50.5), (70, 50.5)])
    path(ax, [(80, 50.5), (84, 50.5)])
    t(69.6, 43.4, "gamma\n30–80 Hz", INK, ha="center", fontsize=8.5)
    ax.plot([89.5, 89.5, 75], [46, 40, 40], color=INK, lw=2, zorder=2)
    path(ax, [(75, 46), (75, 40), (23, 40)])
    path(ax, [(15, 43.5), (15, 47)], EC)
    badge(ax, 31.5, 40, 4)
    # CA3 recurrent
    ax.add_patch(FancyArrowPatch((64, 46), (56, 46), connectionstyle="arc3,rad=-1.0", arrowstyle="-|>", mutation_scale=15, color=INK, lw=2, zorder=2))
    badge(ax, 60, 45.2, 2, r=1.5)
    # prefrontal loop
    path(ax, [(92, 55), (92, 76.5), (104, 76.5)])
    t(91, 73, "from ventral CA1\nand subiculum", INK, ha="right")
    path(ax, [(114, 74), (114, 63)], PFC, both=True)
    badge(ax, 114, 68.5, 5)
    path(ax, [(104, 59), (78, 59), (78, 55)], RE)
    path(ax, [(104, 80), (15, 80), (15, 70)], PFC)
    t(48, 82, "mPFC to EC (reuniens also projects to EC)", PFC, ha="center")
    # septum
    ax.add_patch(FancyBboxPatch((36, 8), 28, 15, boxstyle="round,pad=0,rounding_size=2", fc="#f6eaf0", ec=MS, lw=1.3, zorder=1))
    ax.text(50, 10.3, "Medial septum: theta 4–12 Hz", color=MS, fontsize=8.8, weight="bold", ha="center", va="center", zorder=4)
    for x, s in [(41, "GABA"), (50, "ACh"), (59, "Glu")]:
        box(ax, x - 4, 14, x + 4, 21, s, MS, fs=10)
    path(ax, [(41, 21), (41, 34)], MS, inh=True)
    path(ax, [(50, 21), (50, 34)], MS, ls=(0, (3, 1.5)))
    path(ax, [(59, 21), (59, 34)], MS)
    for x, s in [(40, "onto\ninterneurons"), (49, "slow\ngain")]:
        t(x, 28, s, MS, ha="right", fontsize=8.5)
    path(ax, [(69, 34), (69, 15.5), (64, 15.5)], OLM, inh=True)
    t(70, 29, "long-range\nGABA cells", OLM, fontsize=8.5)
    badge(ax, 69, 22.5, 3)
    path(ax, [(36, 15.5), (15, 15.5), (15, 34)], MS, inh=True)
    t(16.5, 18, "GABA onto EC\ninterneurons", MS, fontsize=8.5)
    # local circuit
    ax.add_patch(FancyBboxPatch((80, 4), 46, 26, boxstyle="round,pad=0,rounding_size=2", fc="#fafafa", ec=MUTE, lw=1.1, ls="--", zorder=1))
    ax.text(85.5, 27, "Local loop inside CA3 and CA1", fontsize=10.5, weight="bold", color=INK, va="center")
    badge(ax, 82.8, 27, 1)
    ax.add_patch(Polygon([(98.5, 11.5), (107.5, 11.5), (103, 20.5)], fc=PYR, ec="none", zorder=3))
    ax.text(103, 9.3, "pyramidal", ha="center", va="center", color=PYR, fontsize=9.5)
    for x, s, c in [(87, "PV", PV), (119, "O-LM", OLM)]:
        ax.add_patch(Circle((x, 15), 3.6, fc=c, ec="none", zorder=3))
        ax.text(x, 15, s, color="white", weight="bold", ha="center", va="center", fontsize=9.5, zorder=4)
    path(ax, [(99.9, 16.6), (90.6, 16.6)], PYR)
    path(ax, [(90.6, 13.4), (99, 13.4)], PV, inh=True)
    path(ax, [(106.1, 16.6), (115.4, 16.6)], PYR)
    path(ax, [(115.4, 13.4), (107, 13.4)], OLM, inh=True)
    t(87, 8, "fast, somatic", PV, ha="center")
    t(118, 8, "slow, distal", OLM, ha="center")
    path(ax, [(90, 30), (90, 34)], MUTE, ls=":", lw=1.4)
    # key
    y = 0
    path(ax, [(4, y), (10, y)]); t(11.5, y, "excitation", INK)
    path(ax, [(27, y), (33, y)], inh=True); t(34.5, y, "inhibition (GABA)", INK)
    path(ax, [(57, y), (63, y)], ls=(0, (3, 1.5))); t(64.5, y, "cholinergic modulation", INK)
    ax.text(4, -5, "Loops:  1 local excitation-inhibition   2 CA3 recurrent   3 septum-hippocampus   "
            "4 entorhinal-hippocampal   5 hippocampal-prefrontal", fontsize=10, color=INK, va="center")
    fig.savefig(out, dpi=170, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def layers(ax):
    """panel A: where theta appears across the layers, and which cells and inputs act there"""
    ax.set(xlim=(0, 13.6), ylim=(0, 12))
    ax.axis("off")
    for y0, y1, lab, c in [(9.6, 12, "ori", "#fbfbea"), (8.2, 9.5, "pyr", "#f6f3cf"), (3.9, 8.1, "rad", "#eaeedb"), (0, 3.8, "LM", "#dcd6c4")]:
        ax.add_patch(Rectangle((0, y0), 9.2, y1 - y0, fc=c, ec="none", zorder=0))
        ax.text(.25, (y0 + y1) / 2, lab, va="center", fontsize=11, color=INK)
    rng = np.random.default_rng(3)
    for x in (3.2, 5.6):                              # pyramidal cells
        ax.plot([x, x], [2.6, 8.7], color="#8a8a8a", lw=2.2, zorder=1)
        for y, s in [(7.3, 1), (6.5, -1), (5.6, 1), (4.8, -1)]:
            ax.plot([x, x + .45 * s, x + .8 * s], [y, y - .45, y - .6], color="#9a9a9a", lw=1.2, zorder=1)
        for s in (-1, -.35, .35, 1):
            ax.plot([x, x + .5 * s, x + .9 * s + rng.normal(0, .05)], [2.6, 1.7, .5], color="#9a9a9a", lw=1.2, zorder=1)
            ax.plot([x, x + .5 * s, x + .95 * s], [8.8, 9.9, 10.8], color="#9a9a9a", lw=1.2, zorder=1)
        ax.add_patch(Polygon([(x - .38, 8.5), (x + .38, 8.5), (x, 9.35)], fc=PYR, zorder=3))
    ax.plot(4.4, 8.85, "o", ms=20, color=PV, mew=0, zorder=4)
    for x in (3.62, 5.18):
        path(ax, [(4.4 + (.33 if x > 4.4 else -.33), 8.85), (x, 8.85)], PV, inh=True, lw=1.5, z=4)
    ax.text(4.4, 7.95, "PV", color=PV, ha="center", va="center", fontsize=9.5, weight="bold", zorder=5)
    ax.plot(7.6, 10.5, "o", ms=22, color=OLM, mew=0, zorder=4)
    ax.text(8.1, 10.5, "O-LM", color=OLM, va="center", fontsize=9.5, weight="bold")
    path(ax, [(7.6, 10.2), (7.6, 2.3), (5.85, 2.3)], OLM, inh=True, lw=1.7, z=4)
    x = np.linspace(1.3, 7.2, 200)
    th = np.sin(2 * np.pi * (x - 1.3) / 5.9)
    ax.plot(x, 10.8 + .75 * th, color="black", lw=3, zorder=5)
    ax.plot(x, 1.8 - 1.35 * th, color="black", lw=3, zorder=5)
    ax.annotate("", (1.15, 3.3), (1.15, 10.0), arrowprops=dict(arrowstyle="<->", color=INK, lw=1.2))
    ax.text(1.3, 6.0, "theta (4–12 Hz) reverses", fontsize=9, color=INK, va="center", rotation=90)
    for y, s, sub, c, inh in [(10.5, "Septum", "GABA, onto\ninterneurons", MS, True), (6.0, "CA3", "gamma 30–80 Hz,\nnested in theta", PYR, False),
                              (1.9, "EC layer III", "gamma 60–120 Hz,\nnested in theta", EC, False)]:
        path(ax, [(10.5, y), (9.35, y)], c, inh=inh, lw=4, z=5)
        ax.text(10.7, y + .1, s, color=c, fontsize=11.5, weight="bold", va="bottom")
        ax.text(10.7, y, sub, color=c, fontsize=9, va="top")


def self_organisation(out):
    if not os.path.exists(CACHE):
        np.savez(CACHE, **tm.sweeps())
    S = np.load(CACHE)
    fig = plt.figure(figsize=(19, 9.4))
    head = lambda x, l, s: (fig.text(x, .955, l, fontsize=20, weight="bold"), fig.text(x + .017, .957, s, fontsize=12.5))
    head(.012, "A", "Theta across the CA1 layers (drawing)")
    head(.335, "B", "One local network, non-rhythmic input (simulation)")
    head(.715, "C", "Four regions, coupled in loops (simulation)")
    layers(fig.add_axes([.012, .06, .30, .86]))

    # B
    t0, t1 = 3000, 4000
    for g, x, lab in [(0.0, .37, "uncoupled (g = 0)"), (1.0, .53, "coupled (g = 1)")]:
        r = tm.ei_network(g, T=5000.0, seed=1)
        a = fig.add_axes([x, .765, .145, .14])
        k = np.ones(20) / 20                          # 10 ms running mean
        m = (r["t"] >= t0) & (r["t"] < t1)
        a.plot(r["t"][m] - t0, np.convolve(r["rate"], k, "same")[m], color="black", lw=1.4)
        a.set(xlim=(0, 1000), ylim=(0, 20), xticks=[], title=lab)
        b = fig.add_axes([x, .47, .145, .28])
        off = 0
        for c, col, n in [("O", OLM, 60), ("P", PV, 60), ("E", PYR, 150)]:
            ts, j = r["spk"][c]
            q = (ts >= t0) & (ts < t1) & (j < n)
            b.plot(ts[q] - t0, j[q] + off, ".", ms=2.4, color=col, mew=0)
            if g == 0:
                b.text(-25, off + n / 2, {"O": "O-LM", "P": "PV", "E": "PYR"}[c], color=col, ha="right", va="center", weight="bold")
            off += n + 8
        b.set(xlim=(0, 1000), ylim=(-4, off), yticks=[], xticks=(0, 250, 500, 750), xlabel="time (ms)")
        b.spines["left"].set_visible(False)
        if g == 0:
            a.set_ylabel("PYR rate (Hz)")
        else:
            a.set_yticklabels([])
    a = fig.add_axes([.37, .09, .135, .27])
    for g, c, ls in [(0.0, "#949494", "-"), (1.0, "black", "-")]:
        P = [tm.spectrum(tm.ei_network(g, T=11000.0, seed=s)["rate"]) for s in tm.SEEDS[:3]]
        f = P[0][0]
        m = (f >= 1) & (f <= 40)
        y = np.mean([p for _, p in P], 0)
        a.plot(f[m], y[m], color=c, lw=2, label=f"g = {g:g}")
    a.axvspan(4, 12, color="#f0e9d2", zorder=0)
    a.text(4.4, 18.2, "theta 4–12 Hz", ha="left", va="center", fontsize=9, color=MUTE)
    a.text(8.6, 16.6, "7 Hz", va="center", weight="bold")
    a.set(xlabel="frequency (Hz)", ylabel="power of the PYR rate\n(1 = independent cells)", xlim=(1, 40), ylim=(0, 19))
    a.legend(frameon=False, loc="center right")
    a = fig.add_axes([.55, .09, .125, .27])
    y = S["g"][:, :, 0]
    a.errorbar(tm.G, y.mean(1), y.std(1), color="black", marker="o", ms=5, lw=2, capsize=2)
    a.axhline(1, color="#949494", lw=1, ls="--")
    a.set(xlabel="recurrent coupling g", ylabel="theta power (4-12 Hz peak)", ylim=(0, None))

    # C
    a = fig.add_axes([.715, .60, .115, .30])
    a.set(xlim=(0, 10), ylim=(0, 10))
    a.axis("off")
    P = {"MS": (2, 2), "HPC": (5.2, 5.2), "EC": (1.8, 8.2), "mPFC": (8.6, 8.2)}
    col = {"MS": MS, "HPC": PYR, "EC": EC, "mPFC": PFC}
    for (u, v), (w, _) in tm.LINKS.items():
        p, q = np.array(P[u], float), np.array(P[v], float)
        d = (q - p) / np.linalg.norm(q - p)
        n = np.array([-d[1], d[0]]) * .28
        a.add_patch(FancyArrowPatch(p + 1.35 * d + n, q - 1.35 * d + n, arrowstyle="-|>", mutation_scale=11, lw=.8 + 1.8 * w, color=col[u]))
    for k, (x, y) in P.items():
        a.plot(x, y, "o", ms=42, color=col[k], mew=0, zorder=4, clip_on=False)
        a.text(x, y, k, color="white", weight="bold", ha="center", va="center", zorder=5, fontsize=9.5)
    a = fig.add_axes([.875, .64, .115, .245])
    y = S["K"]
    a.errorbar(tm.KS, y.mean(1), y.std(1), color="black", marker="o", ms=5, lw=2, capsize=2)
    a.set(xlabel="coupling K (1/s)", ylabel="phase locking (PLV)", ylim=(0, 1))
    for K, y0, lab in [(0, .335, "uncoupled (K = 0): each region keeps its own frequency"), (15, .09, "coupled (K = 15): one frequency, fixed phase lags")]:
        a = fig.add_axes([.745, y0, .212, .165])
        t, th, _ = tm.regions(K, T=22.0, seed=2)
        m = (t >= 20) & (t < 21.2)
        fr = tm.region_freqs(K)
        for i, k in enumerate(tm.REG):
            z = np.cos(th[m, i])
            a.plot((t[m] - 20) * 1000, z * .42 - i, color=col[k], lw=2)
            pk = np.flatnonzero((z[1:-1] > z[:-2]) & (z[1:-1] >= z[2:]) & (z[1:-1] > .99)) + 1
            keep = [q for n, q in enumerate(pk) if n == 0 or q - pk[n - 1] > 60]
            a.plot((t[m][keep] - 20) * 1000, z[keep] * .42 - i, "v", color=col[k], ms=5)
            a.text(-20, -i, k, color=col[k], ha="right", va="center", weight="bold")
            a.text(1215, -i, f"{fr[i]:.1f} Hz", color=col[k], va="center", weight="bold")
        a.set(xlim=(0, 1200), ylim=(-3.6, .75), yticks=[])
        a.set_title(lab, fontsize=10.5, loc="left")
        a.spines["left"].set_visible(False)
        a.set_xlabel("time (ms)") if K else a.set_xticklabels([])
    fig.savefig(out, dpi=150, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    architecture("docs/figs/theta_architecture.png")
    self_organisation("docs/figs/theta_self_organisation.png")

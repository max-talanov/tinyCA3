"""Phase 1b of docs/replay_plasticity_plan_2026-12-04.md: activity-dependent (heterosynaptic) downscaling in replay.

After each replay event, every P1 synapse whose presynaptic cell fired in the event while its postsynaptic cell did
not is scaled down toward a floor, once per unpaired presynaptic spike:
    s <- s_min + (s - s_min) * (1 - eta) ** n_pre      if n_pre > 0 and n_post == 0
This is the "uncorrelated firing during SWRs" mechanism proposed by Norimoto et al. (2018, Science 359:1524): cells
that replay together keep their synapses, synapses onto cells that stay silent are pruned. s multiplies transmission
(W_eff = s * (1 + Tt + z)); the tag rule is unchanged. eta = 0 switches the rule off.

Phase 2 of the plan (2026-12-23): strong synapses are spared. With w_max set, the cut per spike is eta * f(W),
    f(W) = clip((w_max - W) / (w_max - 1), 0, 1),    W = 1 + Tt + z  (the stored weight, before s)
so an untagged synapse (W = 1) gets the full cut and a synapse at or above w_max none, as mushroom spines are spared
by sleep downscaling (de Vivo et al. 2017). Without it (w_max None) the rule is the uniform one of 2026-12-23, which
scaled every class by the same ~15% (reports/D3_REPLAY_DOWNSCALING_2026-12-23.md).
"""
import numpy as np

from circuit import CELL_IDS

WINDOW_MS = (195.0, 440.0)     # the part of a 450-ms replay event that counts (trigger at 200 ms)


def spike_counts(spikes, window=WINDOW_MS):
    """Spikes of every pyramidal cell inside the event window, in CELL_IDS order."""
    a, b = window
    return np.array([int(np.sum((np.asarray(spikes[("PYR", c)]) > a) & (np.asarray(spikes[("PYR", c)]) < b)))
                     for c in CELL_IDS])


def sparing(W, w_max):
    """f(W) of phase 2: 1 for W <= 1, 0 for W >= w_max, linear between; 1 everywhere if w_max is None."""
    if w_max is None:
        return np.ones_like(W)
    return np.clip((w_max - W) / (w_max - 1.0), 0.0, 1.0)


def update(s, spikes, pre_idx, post_idx, eta, s_min, window=WINDOW_MS, W=None, w_max=None):
    """New s after one replay event, and the number of synapses scaled. W (array, 1 + Tt + z) and w_max switch on the
    sparing of phase 2."""
    if eta <= 0:
        return s, 0
    n = spike_counts(spikes, window)
    n_pre, n_post = n[pre_idx], n[post_idx]
    hit = (n_pre > 0) & (n_post == 0)
    f = np.ones(len(s)) if (W is None or w_max is None) else sparing(np.asarray(W, float), w_max)
    s = s.copy()
    s[hit] = s_min + (s[hit] - s_min) * (1.0 - eta * f[hit]) ** n_pre[hit]
    return s, int(hit.sum())

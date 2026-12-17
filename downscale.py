"""Phase 1b of docs/replay_plasticity_plan_2026-12-04.md: activity-dependent (heterosynaptic) downscaling in replay.

After each replay event, every P1 synapse whose presynaptic cell fired in the event while its postsynaptic cell did
not is scaled down toward a floor, once per unpaired presynaptic spike:
    s <- s_min + (s - s_min) * (1 - eta) ** n_pre      if n_pre > 0 and n_post == 0
This is the "uncorrelated firing during SWRs" mechanism proposed by Norimoto et al. (2018, Science 359:1524): cells
that replay together keep their synapses, synapses onto cells that stay silent are pruned. s multiplies transmission
(W_eff = s * (1 + Tt + z)); the tag rule is unchanged. eta = 0 switches the rule off.
"""
import numpy as np

from circuit import CELL_IDS

WINDOW_MS = (195.0, 440.0)     # the part of a 450-ms replay event that counts (trigger at 200 ms)


def spike_counts(spikes, window=WINDOW_MS):
    """Spikes of every pyramidal cell inside the event window, in CELL_IDS order."""
    a, b = window
    return np.array([int(np.sum((np.asarray(spikes[("PYR", c)]) > a) & (np.asarray(spikes[("PYR", c)]) < b)))
                     for c in CELL_IDS])


def update(s, spikes, pre_idx, post_idx, eta, s_min, window=WINDOW_MS):
    """New s after one replay event, and the number of synapses scaled."""
    if eta <= 0:
        return s, 0
    n = spike_counts(spikes, window)
    n_pre, n_post = n[pre_idx], n[post_idx]
    hit = (n_pre > 0) & (n_post == 0)
    s = s.copy()
    s[hit] = s_min + (s[hit] - s_min) * (1.0 - eta) ** n_pre[hit]
    return s, int(hit.sum())

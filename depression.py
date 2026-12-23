"""D5 (PP1 depotentiation) and D6 (heterosynaptic depression) of the up/down model, as rules applied between online
blocks, like D3 in downscale.py. Numbering: docs/plasticity_processes_2026-12-22.md. Both act on the early weight Tt,
the tag, which the capture equation then reads as usual; neither touches z.

D5, PP1 depotentiation (model document Eq. 10). Low-frequency stimulation soon after induction resets the tag, so
the synapse can no longer capture (Sajikumar & Frey 2004: stimulation 5 min after induction prevented any lasting
LTP; window 3 min in rat slices, Huang 1999; 5-15 min in adult rats in vivo, Staubli & Lynch 1990):
    Tt -> rho * Tt   for a positive tag (Tt > theta_tag) set at most t_w before the stimulation, on every synapse
                     whose presynaptic cell received it (>= n_min spikes in the stimulation block)
rho = 0 (Sajikumar & Frey 2004). t_w = 15 min, the in-vivo adult window. Both are free in this model.

D6, heterosynaptic depression (model document Eq. 13; Oh et al. 2015, Cell Rep 10:162: potentiating several spines
on a CA1 dendrite shrinks unstimulated neighbours, through calcineurin, IP3R and group I mGluR). Per episode
(one pattern presentation at encoding, one replay event), per postsynaptic cell: if at least min_pot of its input
synapses potentiated (dTt > delta), its synapses from presynaptic cells that did not fire in the episode lose
    dTt_j = - eta * (sum of the potentiation) / (number of such inactive synapses)
eta = 0.5 (free; eta = 1 would conserve total weight, as Royer & Pare 2003 found in the amygdala; there is no CA1
measurement). Each pyramidal cell has one dendrite, so "the same segment" is the same cell here.
"""
import numpy as np

THETA_TAG = 0.2           # TMExp2SynNMDA_STC.mod
TT_FLOOR = -0.9           # the depression term of the tag rule keeps Tt above -1; D6 respects that


def depotentiate(Tt, t_tag_s, t_now_s, pre_counts, pre_idx, t_w_s=900.0, rho=0.0, n_min=10):
    """D5. New Tt and the number of synapses reset. t_tag_s: time each synapse's tag was last set (NaN = never);
    pre_counts: spikes of every pyramidal cell in the stimulation block (CELL_IDS order)."""
    stim = np.asarray(pre_counts)[pre_idx] >= n_min
    recent = np.isfinite(t_tag_s) & (t_now_s - t_tag_s <= t_w_s)
    hit = stim & recent & (Tt > THETA_TAG)
    Tt = Tt.copy()
    Tt[hit] *= rho
    return Tt, int(hit.sum())


def heterosynaptic(dTt, active_cells, pre_idx, post_idx, eta=0.5, delta=0.05, min_pot=2):
    """D6. The change of Tt for one episode (to be added to Tt), and the number of synapses depressed.
    dTt: change of Tt over the episode; active_cells: bool per pyramidal cell, fired in the episode."""
    pre_idx, post_idx = np.asarray(pre_idx), np.asarray(post_idx)
    inactive_pre = ~np.asarray(active_cells)[pre_idx]
    out = np.zeros(len(dTt))
    n_hit = 0
    for j in np.unique(post_idx):
        onto = post_idx == j
        pot = onto & (dTt > delta)
        if pot.sum() < min_pot:
            continue
        tgt = onto & inactive_pre
        if not tgt.any():
            continue
        out[tgt] -= eta * dTt[pot].sum() / tgt.sum()
        n_hit += int(tgt.sum())
    return out, n_hit


def apply_floor(Tt):
    return np.maximum(Tt, TT_FLOOR)


def tag_times(Tt_before, Tt_after, t_tag_s, t_now_s):
    """Synapses whose positive tag was set (crossed theta_tag upward) in a block get t_now_s."""
    t = t_tag_s.copy()
    new = (Tt_after > THETA_TAG) & (Tt_before <= THETA_TAG)
    t[new] = t_now_s
    return t

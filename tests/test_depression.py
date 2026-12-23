"""D3 phase 2 (downscale.sparing / update with W), D5 and D6 (depression.py): the rules on hand-made inputs."""
import numpy as np

import depression
import downscale


def test_sparing_ends_and_middle():
    W = np.array([0.9, 1.0, 1.25, 1.5, 1.7])
    f = downscale.sparing(W, 1.5)
    assert np.allclose(f, [1.0, 1.0, 0.5, 0.0, 0.0])
    assert np.allclose(downscale.sparing(W, None), 1.0)


def test_d3_spares_strong_synapse():
    # two synapses from cell 0 onto cell 1; cell 0 fires twice in the window, cell 1 stays silent
    spikes = {("PYR", c): np.array([]) for c in downscale.CELL_IDS}
    spikes[("PYR", downscale.CELL_IDS[0])] = np.array([250.0, 300.0])
    s = np.ones(2)
    pre, post = np.array([0, 0]), np.array([1, 1])
    W = np.array([1.0, 1.6])
    s_new, n = downscale.update(s, spikes, pre, post, 0.1, 0.75, W=W, w_max=1.5)
    assert n == 2
    assert np.isclose(s_new[0], 0.75 + 0.25 * 0.9 ** 2)        # full cut
    assert s_new[1] == 1.0                                       # spared
    s_uni, _ = downscale.update(s, spikes, pre, post, 0.1, 0.75)
    assert np.allclose(s_uni, s_new[0])                          # the uniform rule cuts both


def test_d5_resets_only_recent_stimulated_tags():
    Tt = np.array([0.5, 0.5, 0.5, 0.1])
    t_tag = np.array([0.0, 0.0, np.nan, 0.0])
    pre = np.array([0, 1, 0, 0])
    counts = np.array([30, 0])                                   # cell 0 got the LFS, cell 1 did not
    out, n = depression.depotentiate(Tt, t_tag, 300.0, counts, pre)
    assert n == 1
    assert np.allclose(out, [0.0, 0.5, 0.5, 0.1])                # stimulated+tagged+recent only
    out_late, n_late = depression.depotentiate(Tt, t_tag, 3600.0, counts, pre)
    assert n_late == 0 and np.allclose(out_late, Tt)             # outside the 15-min window


def test_d6_depresses_silent_inputs_of_a_potentiated_cell():
    # cell 3 receives from cells 0, 1 (both fire and potentiate) and from 2 (silent)
    pre, post = np.array([0, 1, 2]), np.array([3, 3, 3])
    dTt = np.array([0.3, 0.2, 0.0])
    active = np.array([True, True, False, False])
    d, n = depression.heterosynaptic(dTt, active, pre, post, eta=0.5)
    assert n == 1
    assert np.allclose(d, [0.0, 0.0, -0.25])
    d1, n1 = depression.heterosynaptic(np.array([0.3, 0.0, 0.0]), active, pre, post, eta=0.5)
    assert n1 == 0 and not d1.any()                              # one potentiated input is not enough
    assert depression.apply_floor(np.array([-2.0]))[0] == depression.TT_FLOOR

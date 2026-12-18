"""5-HT7 -> cAMP -> Ih on the pyramidal cells, and volume transmission of the modulators.

5-HT7 is Gs-coupled: the cAMP it makes shifts the Ih activation curve about +5 mV and increases Ih
(Bickmeyer et al. 2002, Eur J Neurosci 16:209, mouse CA1; 5-HT1A shifts it the other way, -5 mV).
run_pilot.py applies the shift as ch_HCNp.vhalfl = -90 + shift while 5-HT is present.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cells import PyrParams, build_pyr, h  # noqa: E402
import stc  # noqa: E402
from circuit import CELL_IDS, IDX  # noqa: E402

HCN_VHALFL = -90.0      # ch_HCNp default
HT7_SHIFT = 5.0         # mV, the measured shift (Bickmeyer et al. 2002)


def _rest_and_spikes(cell, shift, amp):
    for key in ("soma", "dend"):
        for seg in cell[key]:
            seg.ch_HCNp.vhalfl = HCN_VHALFL + shift
    ic = h.IClamp(cell["soma"](0.5))  # noqa: F841 (kept alive for the run)
    ic.delay, ic.dur, ic.amp = 0.0, 2000.0, amp
    v, t = h.Vector().record(cell["soma"](0.5)._ref_v), h.Vector().record(h._ref_t)
    h.dt = 0.025
    h.finitialize(-66.0)
    h.continuerun(2000.0)
    v, t = np.array(v), np.array(t)
    spikes = int(np.sum((v[1:] > 0) & (v[:-1] <= 0) & (t[1:] > 500)))
    return float(v[t > 1500].mean()), spikes


def test_ht7_shift_depolarizes_and_raises_firing():
    pyr = build_pyr(PyrParams(k_scale=2.0), name="t7_pyr")
    v0, _ = _rest_and_spikes(pyr, 0.0, 0.0)              # at rest
    v1, _ = _rest_and_spikes(pyr, HT7_SHIFT, 0.0)
    assert 1.0 < v1 - v0 < 3.5                           # depolarizing, and small: Ih is far from its midpoint here
    _, s0 = _rest_and_spikes(pyr, 0.0, 0.1)              # above threshold
    _, s1 = _rest_and_spikes(pyr, HT7_SHIFT, 0.1)
    assert s1 > s0                                       # 5-HT7 raises firing (opposite of the 5-HT1A GIRK current)
    _rest_and_spikes(pyr, 0.0, 0.0)                      # leave the default in place for other tests


def test_ht7_is_off_by_default():
    pyr = build_pyr(PyrParams(k_scale=2.0), name="t7_pyr_off")
    assert all(seg.ch_HCNp.vhalfl == HCN_VHALFL for key in ("soma", "dend") for seg in pyr[key])


def test_volume_reach_covers_every_cell_and_pattern_reach_does_not():
    vol = stc.ModPulse("DA", 0.0, 60.0, reach="volume")
    pat = stc.ModPulse("DA", 0.0, 60.0, reach="pattern")
    assert stc.pulse_cells(vol) == set(CELL_IDS)
    assert stc.pulse_cells(pat) == stc.MOD_CELLS["DA"]
    assert stc.pulse_cells(pat) < stc.pulse_cells(vol)
    M_vol, src = stc.modulator_at([vol], 1.0)
    assert np.all(M_vol == 1.0) and src["DA"] == 1.0
    M_pat, _ = stc.modulator_at([pat], 1.0)
    assert set(np.nonzero(M_pat)[0]) == {IDX[c] for c in stc.MOD_CELLS["DA"]}


def test_modulator_level_scales_with_kappa_but_source_level_does_not():
    p = stc.ModPulse("5-HT", 0.0, 60.0, reach="volume")
    M, src = stc.modulator_at([p], 1.0, {"DA": 1.0, "5-HT": 0.5})
    assert np.all(M == 0.5)
    assert src["5-HT"] == 1.0          # release is unchanged; only the receptor gain differs


def test_pattern_reach_reproduces_the_default():
    """The default pulse must still be the pattern-targeted one, so earlier results stay reproducible."""
    assert stc.ModPulse("DA", 0.0, 60.0).reach == "pattern"
    assert stc.STCParams().kappa == {"DA": 1.0, "5-HT": 1.0}

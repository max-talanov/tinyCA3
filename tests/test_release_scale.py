"""D2 release scale (circuit.Circuit.set_release_scale): U, the NetCon weight and the presynaptic calcium step c_pre
of every P1 synapse all scale by the same factor."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from circuit import Circuit, CircuitParams  # noqa: E402


def test_release_scale_lowers_U_weight_and_cpre_together():
    c = Circuit(CircuitParams(seed=1))
    U0 = np.array([s.U for _, _, s in c.p1])
    w0 = np.array([nc.weight[0] for nc in c.p1_nc])
    c.set_release_scale(0.85)
    assert np.allclose([s.U for _, _, s in c.p1], 0.85 * U0)
    assert np.allclose([nc.weight[0] for nc in c.p1_nc], 0.85 * w0)
    assert np.allclose([s.c_pre for _, _, s in c.p1], 0.85 * c.p.c_pre)
    c.set_release_scale(1.0)                       # back to the original values, not compounded
    assert np.allclose([s.U for _, _, s in c.p1], U0)
    assert np.allclose([s.c_pre for _, _, s in c.p1], c.p.c_pre)

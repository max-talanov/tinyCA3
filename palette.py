"""The colour code of every tinyCA3 figure (since 2026-11-30).

  warm   DA, 5-HT and their combinations: DA reds, 5-HT oranges and yellows
  grey   patterns, classes and cells that no modulator reaches
  cold   everything with STP only (no long-term plasticity, --no-stc)
  dashed the PRP block (lines); white, hatched bars with a dashed edge
  dotted STC without replay (lines); light orange bars

Patterns and classes are coloured by role (layout v1: Λ = DA, V = 5-HT, I and O unmodulated; layout B: X = DA,
+ = 5-HT, = and ‖ unmodulated), so the same role has the same colour in every layout.
"""
DA = "#b2182b"           # DA pattern and DA-gated synapses inside it
DA2 = "#f4511e"          # DA-gated synapses from the 5-HT pattern onto the DA pattern (+→X, V→Λ)
HT = "#e08214"           # 5-HT pattern and 5-HT-gated synapses inside it
HT2 = "#f6c141"          # 5-HT-gated synapses from the DA pattern onto the 5-HT pattern (X→+, Λ→V)
MODU = "#8c2d04"         # the union of the DA and 5-HT patterns (X∪+, Λ∪V)
MIXW = "#d6604d"         # a mixed union that contains the DA pattern (X∪‖)
C1, C2 = "#4d4d4d", "#9a9a9a"            # the two unmodulated patterns (=, ‖ or I, O)
C12, C21 = "#737373", "#bdbdbd"          # unmodulated cross-pattern classes (=→‖, ‖→=)
U6 = "#252525"                           # union of everything or of the unmodulated patterns (=∪‖, Λ∪V∪I)
NONE = "#000000"                         # synapses between cells never presented together

WARM = "#d7301f"         # STC, control, any modulated condition
WARM_LIGHT = "#fdae6b"   # STC without replay (bars)
COLD = "#2c7fb8"         # STP only
COLD_SHADES = ("#08306b", "#1f78b4", "#41b6c4", "#7fcdbb", "#253494", "#5e81ac", "#2c7f7f", "#6a51a3")

LS_PRP = (0, (4, 2))     # PRP block
LS_NOREP = (0, (1, 1.5))  # no replay

# cell types (rasters, potentials)
TYPE = {"BC": "#7b4a12", "EC": "#b8860b", "DG": "#6b6b3a", "SWT": "#8e44ad"}

ROLE_COL = {"DA": DA, "HT": HT, "C1": C1, "C2": C2, "U_mod": MODU, "U6": U6, "U_mix": MIXW}


def pattern_colours(roles):
    """{pattern name: colour} from a layout's {role: pattern name}."""
    return {name: ROLE_COL[r] for r, name in roles.items()}


def class_colours(pa, pb, pc, pd):
    """{synapse class: colour}: DA-gated reds, 5-HT-gated oranges, unmodulated greys."""
    return {pa: DA, f"{pb}→{pa}": DA2, pb: HT, f"{pa}→{pb}": HT2, pc: C1, pd: C2, f"{pc}→{pd}": C12,
            f"{pd}→{pc}": C21, "none": NONE, f"{pd}→{pa}": MIXW, f"{pa}→{pd}": C12}


def bar(ax, x, h, w, color, prp_block=False, **kw):
    """a bar in the colour code: the PRP block is white, hatched, with a dashed edge."""
    if prp_block:
        kw.pop("edgecolor", None)
        kw.pop("hatch", None)
        kw.pop("alpha", None)
        kw.pop("lw", None)
        return ax.bar(x, h, w, facecolor="white", edgecolor=color, hatch="////", lw=0.9, ls="--", **kw)
    return ax.bar(x, h, w, color=color, **kw)


# Default line colours (per-seed curves and other unstyled lines) are warm, so blue keeps meaning "STP only".
WARM_CYCLE = ("#7f0000", "#b2182b", "#d7301f", "#f4511e", "#fc8d59", "#fdae6b", "#8c2d04", "#e08214")
__import__("matplotlib").rcParams["axes.prop_cycle"] = __import__("cycler").cycler(color=WARM_CYCLE)

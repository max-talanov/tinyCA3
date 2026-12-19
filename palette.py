"""The colour code of every tinyCA3 figure (since 2026-12-19).

  orange-red  DA: the DA pattern and DA-gated synapses (DA, light DA2)
  blue        5-HT: the 5-HT pattern and 5-HT-gated synapses (HT, light HT2);
              also the two 5-HT receptors, 5-HT1A blue and 5-HT7 light blue
  lilac       a combination: DA together with 5-HT, or the two 5-HT receptors together
  grey        control: patterns, classes and cells that no modulator reaches, black for
              synapses between cells never presented together
  green       everything with STP only (no long-term plasticity, --no-stc)
  dashed      the PRP block (lines); white, hatched bars with a dashed edge
  dotted      STC without replay (lines)

The greys are kept dark enough to read against the modulated curves: a control is the line every
other line is judged against, so it must be visible, not faint.

Patterns and classes are coloured by role (layout v1: Λ = DA, V = 5-HT, I and O unmodulated; layout B: X = DA,
+ = 5-HT, = and ‖ unmodulated), so the same role has the same colour in every layout.

Before 2026-12-19 DA was red, 5-HT orange, and blue meant STP only; figures from then carry the old code.
"""
DA = "#d94801"           # DA pattern and DA-gated synapses inside it
DA2 = "#fd8d3c"          # DA-gated synapses from the 5-HT pattern onto the DA pattern (+→X, V→Λ)
HT = "#2166ac"           # 5-HT pattern and 5-HT-gated synapses inside it
HT2 = "#6baed6"          # 5-HT-gated synapses from the DA pattern onto the 5-HT pattern (X→+, Λ→V)
MODU = "#7b4fa8"         # the union of the DA and 5-HT patterns (X∪+, Λ∪V): a combination, so lilac
MIXW = "#b094cf"         # a mixed union that contains the DA pattern (X∪‖): a combination, lighter
# Controls. Dark enough to read against the modulated curves; C2 and C21 were #9a9a9a and #bdbdbd until
# 2026-12-19, which disappeared into the background on screen.
C1, C2 = "#3f3f3f", "#787878"            # the two unmodulated patterns (=, ‖ or I, O)
C12, C21 = "#585858", "#949494"          # unmodulated cross-pattern classes (=→‖, ‖→=)
U6 = "#1a1a1a"                           # union of everything or of the unmodulated patterns (=∪‖, Λ∪V∪I)
NONE = "#000000"                         # synapses between cells never presented together

# The two 5-HT receptors and their combination, for the weak-drive figures: both are 5-HT, so both are blue,
# and the pair of them together is a combination, so lilac. No receptor is a control, so grey.
HT_1A = HT              # 5-HT1A -> GIRK
HT_7 = HT2              # 5-HT7 -> Ih
HT_BOTH = MODU          # the two together
CTRL = "#6b7280"        # no receptor / no modulator: the control line

WARM = DA                # kept for older figures: the modulated condition, now DA's orange-red
WARM_LIGHT = "#fdae6b"   # STC without replay (bars)
COLD = "#1b7837"         # STP only. Green since 2026-12-19: blue now means 5-HT.
COLD_SHADES = ("#00441b", "#1b7837", "#41ab5d", "#7fcdbb", "#005824", "#238b45", "#66c2a4", "#99d8c9")

LS_PRP = (0, (4, 2))     # PRP block
LS_NOREP = (0, (1, 1.5))  # no replay

# cell types (rasters, potentials)
TYPE = {"BC": "#7b4a12", "EC": "#b8860b", "DG": "#6b6b3a", "SWT": "#8e44ad"}

ROLE_COL = {"DA": DA, "HT": HT, "C1": C1, "C2": C2, "U_mod": MODU, "U6": U6, "U_mix": MIXW}


def pattern_colours(roles):
    """{pattern name: colour} from a layout's {role: pattern name}."""
    return {name: ROLE_COL[r] for r, name in roles.items()}


def class_colours(pa, pb, pc, pd):
    """{synapse class: colour}: DA-gated orange-red, 5-HT-gated blue, mixed lilac, unmodulated grey."""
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


# Default line colours, for per-seed curves and anything else that carries no modulator meaning. Deliberately
# outside the orange-red / blue / lilac / grey code, so an unstyled line never reads as DA, 5-HT or a control.
NEUTRAL_CYCLE = ("#8c6d31", "#117733", "#44aa99", "#882255", "#999933", "#661100", "#5a5a5a", "#aa4499")
WARM_CYCLE = NEUTRAL_CYCLE          # the old name, kept for the scripts that import it
__import__("matplotlib").rcParams["axes.prop_cycle"] = __import__("cycler").cycler(color=WARM_CYCLE)

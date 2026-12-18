# tinyCA3: architecture of the basic circuit

Nov 11, 2026 · Max Talanov · updated Nov 26, 2026: pattern layout B (the corrected figure), see [the update plan](architecture_update_plan_2026-11-26.md)

## The main idea

tinyCA3 is a heavily simplified CA3 auto-associative network used to test synaptic tagging and capture in a recurrent circuit. It has 25 pyramidal cells connected all-to-all in both directions, and 25 basket cells that give global feedback inhibition. Entorhinal (EC) and dentate gyrus (DG) inputs select which pyramidal cells fire together. Dopamine (DA) and serotonin (5-HT) projections mark some of these patterns, so that only their recurrent synapses can turn a tag into a lasting weight. A CA3 → EC projection closes the loop and lets stored patterns be replayed.

The plasticity rules come from the [up/down-scaling model of November 2026](https://github.com/max-talanov/tinyHippo-bio-plasticity/blob/main/docs/plasticity_up_down_model_2026-11-06.md) (here called *the plasticity model*). That model is one CA1 pyramidal cell; tinyCA3 carries its three levels (release, tag, stored weight) over to the CA3 recurrent synapses. The circuit is built in `circuit.py`.

![The six input patterns of the basic CA3 circuit](figs/CA3_basic_circuit.png)

**Figure 1.** The basic circuit (corrected version of 2026-11-26), shown six times with a different pattern selected in each panel. Blue: basket cells; orange: pyramidal cells, dark orange when the pattern recruits them. Each panel shows one EC → DG pair and, where present, the neuromodulatory source. The six panels show one network, not six.

## Acronyms and abbreviations

| Term | Meaning |
| --- | --- |
| 5-HT | Serotonin (5-hydroxytryptamine) |
| BC | Basket cell (fast-spiking, perisomatic inhibitory interneuron), `in_ij` |
| CA3 | Cornu Ammonis area 3 |
| DA | Dopamine |
| DG | Dentate gyrus; here one granule-cell unit per pattern, `DG_k` |
| EC | Entorhinal cortex; here one input unit per pattern, `EC_k` |
| MF | Mossy fibre (DG → CA3) |
| PRP | Plasticity-related protein |
| PYR | CA3 pyramidal cell, `ex_ij` |
| RC | Recurrent collateral (CA3 PYR → CA3 PYR) |
| SWR | Sharp-wave ripple |
| T, P, w_cap | Tag, PRP pool and captured weight, Eqs. 3–4 of the plasticity model |
| TM | Tsodyks–Markram short-term plasticity synapse (`TMSyn`) |

## Populations

The network has 64 units in five groups (Table 1). Cells are indexed by their place in the 5 × 5 grid: `ex_ij` and `in_ij`, with row i and column j from 1 to 5.

**Table 1.** Populations of the basic circuit.

| Population | Count | Index | Type | Role |
| --- | --- | --- | --- | --- |
| CA3 pyramidal cells | 25 | `ex_11` … `ex_55` | Excitatory | Store patterns in their recurrent synapses |
| CA3 basket cells | 25 | `in_11` … `in_55` | Inhibitory (GABA_A) | Feedback inhibition, one per pyramidal cell |
| EC units | 6 | `EC_1` … `EC_6` | Excitatory input | Trigger one pattern each; receive replay feedback |
| DG units | 6 | `DG_1` … `DG_6` | Excitatory, detonator-like | Impose one pattern each on CA3 |
| Neuromodulatory sources | 2 | `DA`, `5-HT` | Volume transmission | Gate tagging and capture in their patterns |

**Notes on the figure labels.** Some labels in the figure are drawing slips; the model uses the grid position, not the label.

- In row 1, the third pyramidal cell is labelled `ex1.1`; it is `ex_13`.
- The basket-cell column shows `in1.1 … in1.5`, then `in2.1 … ex2.5` and so on. Each basket block holds 25 cells `in_11` … `in_55`; the `ex` labels on the right are slips.
- The bottom-right panel is labelled `EC5`/`DG5`, the same as the bottom-left one, although it shows a different pattern. It is read here as `EC_6`/`DG_6`.
- The small arrow from `ex2.3` to `ex3.3` in panel 2 marks the cell added in the corrected figure; it is not a projection.

## Projections

There are seven projection types (Table 2, Figure 2). All synapses are Tsodyks–Markram (`TMSyn`), as in the plasticity model, so the release level (U1, U2, D1) is present in every pathway from the start.

**Table 2.** Projections of the basic circuit.

| # | Projection | Rule | Synapses | Sign | Plastic | In the figure |
| --- | --- | --- | --- | --- | --- | --- |
| P1 | PYR → PYR (RC) | All-to-all, both directions, no autapses | 25 × 24 = 600 | + | Yes: release, tag, capture | Implied by the pattern grid (point 1 of the brief) |
| P2 | PYR → BC | 1:1, `ex_ij → in_ij` | 25 | + | Release only | Red arrow, "1:1" |
| P3 | BC → PYR | 1:ALL, `in_ij →` every `ex_kl` | 25 × 25 = 625, or 600 without self-inhibition | − | Release only | Blue arrow, "1:ALL" |
| P4 | EC_k → DG_k | 1:1 per pattern | 6 | + | No | Red arrow EC → DG |
| P5 | DG_k → PYR (MF) | DG_k → every cell of pattern k | 4 to 16 per pattern (Table 3) | + | No | Red arrow DG → CA3 |
| P6 | PYR → EC (replay feedback) | Pattern k → EC_k (proposed) | One per cell per pattern it belongs to | + | No | Red arrow CA3 → EC |
| P7 | DA, 5-HT → P1 synapses | Volume signal onto the synapses inside the modulated pattern | Not synaptic; a scalar per synapse | Modulatory | Gates tag and capture | Purple arrows into CA3 |

```mermaid
flowchart LR
    EC["EC_1 … EC_6"] -->|"P4 1:1"| DG["DG_1 … DG_6"]
    DG -->|"P5 MF, pattern k"| PYR["CA3 PYR ex_11 … ex_55"]
    PYR -->|"P1 all-to-all RC"| PYR
    PYR -->|"P2 1:1"| BC["CA3 BC in_11 … in_55"]
    BC -.->|"P3 1:ALL, GABA_A"| PYR
    PYR -->|"P6 replay feedback"| EC
    DA(["DA"]) ==>|"P7 on X cells"| PYR
    HT(["5-HT"]) ==>|"P7 on + cells"| PYR
```

**Figure 2.** Projections of the basic circuit. Solid: excitatory; dotted: inhibitory; thick: neuromodulatory.

### P1: auto-associative recurrent collaterals

Every pyramidal cell excites every other one, in both directions, which gives the network its auto-associative memory. A pattern is stored as raised weights on the n(n − 1) synapses among its n cells. A partial cue then recruits the rest of the pattern through these synapses (pattern completion). All 600 synapses start at the same baseline weight w_0, so before learning no pattern is preferred. P1 is the only plastic pathway, and it carries the full chain of the plasticity model (see *Plasticity*).

### P2 and P3: global feedback inhibition

Each pyramidal cell drives its own basket cell (1:1), and each basket cell inhibits all pyramidal cells (1:ALL). Every active pyramidal cell therefore inhibits the whole population, in proportion to how many cells are active. This works as a soft k-winners-take-all: it limits how many cells can fire together, stops completion from spreading to the whole grid, and makes overlapping patterns compete.

The brief says the inhibition reaches "all other" pyramidal cells, while the figure says 1:ALL. The model keeps both as one switch, `self_inhibition`, off by default: `in_ij` then contacts the 24 cells other than `ex_ij`. P2 and P3 are not plastic; their short-term dynamics follow the PYR → PV and PV → PYR parameters of the plasticity model until CA3 values are found.

### P4 and P5: pattern selection by EC and DG

A pattern k is presented by driving `EC_k`, which drives `DG_k`, which fires every pyramidal cell of pattern k through strong mossy-fibre synapses. DG is therefore the teacher: it decides which cells fire together during learning, and so which recurrent synapses are co-activated and can be tagged. The mossy-fibre weight is set so that one DG volley is enough to fire its target cells, even against the feedback inhibition.

The figure has no direct EC → CA3 (perforant-path) projection. It is left out on purpose: here EC reaches CA3 only through DG. A direct path, needed for recall from a weak cue, is a later extension.

### P6: CA3 → EC feedback for replay

The CA3 block projects back to EC, which closes the loop CA3 → EC → DG → CA3. A pattern reactivated in CA3, from a partial cue or spontaneously, re-drives its own EC unit and so is presented again. This repeated reactivation is the circuit form of replay (U7 in the plasticity model), which there entered only as an imposed input.

The figure draws one arrow from the whole CA3 block to EC, so the mapping is not fixed by it. The proposed rule is pattern-specific: the cells of pattern k project to `EC_k`, and `EC_k` fires only when enough of them are active (threshold θ_EC). The alternative, all cells to all EC units, would let any activity re-trigger every pattern. The loop gain must stay below runaway; the feedback inhibition and the threshold θ_EC are the two controls.

## The six patterns

DG selects six patterns on the 5 × 5 grid (Table 3, Figure 3), read cell by cell from the corrected figure. Patterns 1 to 4 are the basic patterns, and they are disjoint: every pyramidal cell belongs to exactly one of them (4 + 5 + 10 + 6 = 25). Patterns 5 and 6 are combinations of two basic patterns of the same kind: the two modulated ones, and the two unmodulated ones. `#` marks a recruited cell.

**Table 3.** The six patterns (layout B): cells, size, recurrent synapses inside the pattern and neuromodulation.

| k | Shape | Cells | n | Synapses n(n − 1) | Modulator |
| --- | --- | --- | --- | --- | --- |
| 1 | X (inner corners) | 22, 24, 42, 44 | 4 | 12 | DA |
| 2 | + (inner cross) | 23, 32, 33, 34, 43 | 5 | 20 | 5-HT |
| 3 | = (rows 1 and 5) | 11–15, 51–55 | 10 | 90 | None |
| 4 | ‖ (columns 1 and 5, rows 2–4) | 21, 31, 41, 25, 35, 45 | 6 | 30 | None |
| 5 | X∪+ (inner 3 × 3 block) | patterns 1 and 2 | 9 | 72 | DA and 5-HT |
| 6 | =∪‖ (border) | patterns 3 and 4 | 16 | 240 | None |

```text
 1  X  +DA     2  +  +5-HT    3  =          4  ‖          5  X∪+  +DA+5-HT   6  =∪‖
 . . . . .     . . . . .      # # # # #     . . . . .     . . . . .          # # # # #
 . # . # .     . . # . .      . . . . .     # . . . #     . # # # .          # . . . #
 . . . . .     . # # # .      . . . . .     # . . . #     . # # # .          # . . . #
 . # . # .     . . # . .      . . . . .     # . . . #     . # # # .          # . . . #
 . . . . .     . . . . .      # # # # #     . . . . .     . . . . .          # # # # #
```

**Figure 3.** The six patterns on the grid, rows 1 to 5 from the top.

**No overlaps.** The basic patterns share no cell. Two patterns share cells only when one is a combination that contains the other. In particular, no cell of = or ‖ ever receives DA or 5-HT, and no synapse receives both modulators.

**Synapse classes.** Because the basic patterns are disjoint, each of the 600 recurrent synapses falls into one class (Table 3a). Each modulated class has an unmodulated twin with the same sequence of presentations. The twins do not get the same tag amplitude, though (the combination =∪‖ has 16 cells and fires more slowly than X∪+), so the clean measure of capture is each class with PRPs against the same class under a PRP block ([results of 2026-11-26](../reports/LAYOUT_B_RESULTS_2026-11-26.md)).

**Table 3a.** Classes of the P1 synapses (`circuit.synapse_class`).

| Class | Count | Tagged at encoding by | Twin |
| --- | --- | --- | --- |
| X | 12 | Patterns 1 and 5 | = |
| + | 20 | Patterns 2 and 5 | ‖ |
| X→+, +→X | 20 + 20 | Pattern 5 (co-activity); patterns 1 and 2 (presynaptic firing alone) | =→‖, ‖→= |
| = | 90 | Patterns 3 and 6 | X |
| ‖ | 30 | Patterns 4 and 6 | + |
| =→‖, ‖→= | 60 + 60 | Pattern 6 (co-activity); patterns 3 and 4 (presynaptic firing alone) | X→+, +→X |
| none: (X ∪ +) ↔ (= ∪ ‖) | 144 + 144 | No co-activity; presynaptic firing alone (calcium rule, c_pre = 1) | — |

**Mapping of the modulators.** DA modulates the X pattern (panel EC1) and 5-HT the + pattern (panel EC2), as drawn in the figure. Pattern 5 contains both and receives both modulators; a synapse in it gets the modulator of its postsynaptic cell. This is the `pattern` reach, and every result up to 2026-12-17 uses it.

**Volume transmission (`run_pilot.py --volume`, added 2026-12-18).** Both modulators arrive by volume transmission from sparse varicosities, so a release cannot single out four cells and spare their neighbours. Under the `volume` reach a pulse reaches **every** pyramidal cell, and the receptor currents of 5-HT (`--ht-girk`, `--ht7-ih`) act in every pyramidal cell too. Tagging is unchanged: a tag is set by calcium from pre- and postsynaptic firing whether or not a modulator is present, as in the weak-before-strong experiments (Frey & Morris 1997), and the modulator only decides whether a tag can be captured. So under this reach the specificity of capture comes from the tags alone, and = and ‖ stop being unmodulated controls — the control is a run without the modulator (`--no-encoding-da`, `--prp-block`).

**Earlier layout (v1).** Until 2026-11-26 the patterns were read as Λ, V, a vertical bar I and the border O. That reading did not match the figure, and its patterns shared cells: Λ and V shared 32 and 34, and 40% of the I synapses and 62% of the O synapses ended on a Λ or V cell, so the unmodulated controls could capture. The reports of 2026-11-17 to 2026-11-24 use v1, which stays selectable with `TINYCA3_LAYOUT=v1`.

**Layout B7: a seventh, mixed pattern.** `TINYCA3_LAYOUT=B7` keeps the six patterns of layout B and adds pattern 7, X∪‖ (Figure 3b). It joins a modulated basic pattern (X) and an unmodulated one (‖), so it is the one combination that mixes the two kinds. It is presented last, at 14.1 s, while DA is still on, so the encoding block lasts 16.4 s instead of 14.1 s. It receives DA on its X cells only. B7 tests neighbour capture: can an input from an unmodulated cell be captured on a modulated cell? Layout B remains the default, and B7 writes to `results/layout_B7`.

```text
 7  X∪‖  +DA (X cells)
 . . . . .
 # # . # #
 # . . . #
 # # . # #
 . . . . .
```

**Figure 3b.** Pattern 7 of layout B7: 10 cells, 90 synapses inside it.

Pattern 7 changes Table 3a in three ways (Table 3b):

- 48 synapses move out of the class none into two mixed classes.
- X and ‖ are now presented three times each, while + and = are still presented twice. In B7 the twins therefore differ in presentation count as well as in tag amplitude.
- The controls stay free of capture, because PRPs are made per postsynaptic cell: every synapse onto a = or ‖ cell, including X→‖, still has no PRPs.

**Table 3b.** Classes of the P1 synapses that differ in layout B7.

| Class | Count | Tagged at encoding by | PRPs (postsynaptic cell) | Expected at 8 h |
| --- | --- | --- | --- | --- |
| X | 12 | Patterns 1, 5 and 7 | DA | Captured |
| ‖ | 30 | Patterns 4, 6 and 7 | None | Back to w_0 |
| ‖→X | 24 | Pattern 7 (co-activity); pattern 4 (presynaptic firing alone) | DA | Captured if the single co-activity tag passes the capture threshold: neighbour capture |
| X→‖ | 24 | Pattern 7 (co-activity); pattern 1 (presynaptic firing alone) | None | Back to w_0: a tag without capture, with the same history as ‖→X |
| none: + ↔ (= ∪ ‖), X ↔ = | 160 + 80 | No co-activity; presynaptic firing alone | Onto X/+ cells only | w_0 |

The pair ‖→X against X→‖ is the cleanest readout B7 adds. Both classes are tagged in the same presentation, and only the postsynaptic cell, and with it the presence of PRPs, differs.

## Plasticity

### What each level does in the circuit

The plasticity model has three nested levels. In tinyCA3 all three act on the recurrent synapses (P1); every other pathway has the release level only.

1. **Release (ms to s).** Every synapse is a `TMSyn` with facilitation u and resources x (Eq. 1 of the plasticity model). Depletion (D1) limits how long a pattern can sustain itself through P1, and depressing BC → PYR synapses weaken the inhibition during long bursts.
2. **Tag (minutes to hours).** A P1 synapse `ex_ij → ex_kl` is tagged when both cells fire together within the coincidence window, which in practice means when both belong to the pattern DG is presenting. The tag T rises with the segment signal g_Ca (Eq. 2) and decays with τ_tag (Eq. 4).
3. **Stored weight (hours and longer).** A tag becomes lasting weight only if PRPs are available while it lasts (Eqs. 3 and 4). In tinyCA3 the neuromodulators set that availability (next section).

The stored weight of one recurrent synapse enters each spike as in Eq. 16 of the plasticity model:

```math
\Delta g_n = \big[\,w_0 + \alpha\,\big(T(t_n) + w_{cap}(t_n)\big)\,\big] \cdot A_n \qquad (1)
```

### Neuromodulation as the PRP gate

The plasticity model leaves the PRP trigger open, and names strong input with dopamine D1/D5 signalling as the candidate (its limit 4; Huang & Kandel 1995; Moncada & Viola 2007). tinyCA3 makes this the rule: tagging is set by co-activity alone, but capture needs a neuromodulatory signal at the synapse.

Each source m ∈ {DA, 5-HT} releases a scalar signal M_m(t) from the presentation of its pattern. It reaches the cells of that pattern (X for DA, + for 5-HT), and so the P1 synapses that end on them; this set is S_m. The proposed form makes M_m the protein-synthesis gate s(t) of the plasticity model, separately for each source:

```math
\frac{dP_j}{dt} = -\frac{P_j}{\tau_P} + \Delta P \sum_{m} \kappa_m\, M_m(t)\, \mathbb{1}[\,j \in S_m\,] \quad \text{(proposed)} \qquad (2)
```

Here j is a recurrent synapse (or the dendritic compartment that holds it), and κ_m scales each source. Capture then runs as in Eq. 4 of the plasticity model, with h(P_j). Three consequences follow:

- Synapses onto X cells capture only with DA, and synapses onto + cells only with 5-HT. No synapse receives both.
- Synapses of = and ‖ are tagged when their patterns are presented but get no PRPs, so their tags decay (D8). They are the unmodulated controls, and no cell of theirs is ever reached by a modulator.
- DA and 5-HT may act through different pathways and with different strengths; κ_DA and κ_5HT are set apart (`STCParams.kappa`, `run_pilot.py --kappa-5ht`). Both are 1.0 until a measurement separates them.

The first two consequences hold for the `pattern` reach only. Under volume transmission every cell gets PRPs when a modulator is released, and the tags alone decide what is captured.

**Which 5-HT receptor.** Since 2026-12-18 the 5-HT gate is named: **5-HT7**, which is Gs-coupled and raises cAMP, the same second messenger as D1/D5. This resolves a contradiction in the earlier model, where the abstract 5-HT gate promoted cAMP-dependent synthesis while the only 5-HT receptor in the code, the Gi-coupled 5-HT1A of `neuron/ch_GIRK.mod`, lowers it. The two receptors now oppose each other, as they do in the slice:

| Receptor | Coupling | Effect in the model | Source |
| --- | --- | --- | --- |
| 5-HT1A | Gi/o | Kir3 (GIRK) current, 4.3 mV hyperpolarization, lowers firing (`--ht-girk 6e-5`) | Johnston et al. 2014, CA3 |
| 5-HT7 | Gs | cAMP → PRP synthesis gate (κ_5HT), and +5 mV shift of the Ih activation curve, which depolarizes and raises firing (`--ht7-ih 5`) | [Bickmeyer et al. 2002](https://doi.org/10.1046/j.1460-9568.2002.02072.x), Eur J Neurosci 16:209, mouse CA1 (Ih); [Bacon & Beck 2000](https://jpet.aspetjournals.org/content/294/2/672), JPET 294:672, CA3 (sAHP, see below) |

Not modelled: the 5-HT7 reduction of the slow afterhyperpolarization, which is the CA3 measurement (Bacon & Beck 2000; Gill et al. 2002, Neuropharmacology 42:82). The pyramidal cell here carries no Ca²⁺ or Ca²⁺-activated K⁺ channels, so it has no sAHP to reduce; the Ih shift is the one measured 5-HT7 mechanism this cell can express. Also not modelled: the −5 mV Ih shift that 5-HT1A produces in the same paper, and any direct 5-HT7 effect on LTP (reported for CA3→CA1 in knockout mice, but not tied to protein synthesis in any source checked).

The alternative reading, that the modulator also sets or scales the tag itself, is kept as a switch (`modulate_tag`) to compare against.

### What the six patterns test

Read this way, the patterns form a small experiment with matched controls (Table 4).

**Table 4.** Expected outcome per pattern under Eq. 2, with tagging by co-activity and capture gated by the modulator.

| k | Pattern | Tag | PRPs | Expected stored weight | What it tests |
| --- | --- | --- | --- | --- | --- |
| 1 | X | Yes | DA | Captured | Capture with DA |
| 2 | + | Yes | 5-HT | Captured | Capture with 5-HT |
| 3 | = | Yes | None | Decays to w_0 | Tag without capture: the control for X |
| 4 | ‖ | Yes | None | Decays to w_0 | Tag without capture: the control for + |
| 5 | X∪+ | Yes | DA and 5-HT | Captured, including the cross synapses X ↔ + | Capture of synapses tagged once, between two modulated patterns |
| 6 | =∪‖ | Yes | None | Decays to w_0, including the cross synapses = ↔ ‖ | The control for pattern 5 |

Under per-cell PRPs the outcome of every synapse is set by its postsynaptic cell. If PRPs were shared beyond the cell (the Frey–Morris design, point 7 of the plasticity model), the controls would still not capture, since no control cell is near a modulated one in the model; a test of shared PRPs needs a mixed combination. Layout B leaves it out on purpose; layout B7 adds it as pattern 7, X∪‖ (Table 3b).

### Replay and selection

Replay through P6 reactivates stored patterns while their tags are still alive. In the plasticity model, replay may both store and select (its point 8): what is replayed is captured, and the rest is depressed (D3, Eq. 12). In tinyCA3 this becomes testable in a closed loop. A strongly captured pattern completes from a partial cue, re-drives its EC unit and is replayed; an uncaptured one does not. If SWR-triggered depression (D3) is added, the synapses of patterns that are not replayed, such as = and ‖, are weakened, so selection is a result of the circuit and not an imposed rule.

## Limits and open choices

1. **Scale.** 25 pyramidal cells and 25 basket cells cannot show population effects, real sharp-wave ripples or the sparse coding of CA3. Capacity results do not carry over.
2. **One basket cell per pyramidal cell.** Real CA3 has far fewer basket cells than pyramidal cells. The 1:1 / 1:ALL scheme is a convenient global inhibition, not an anatomical claim.
3. **Pattern 6 label.** Panel 6 is labelled `EC5`/`DG5` in the figure and is read as `EC_6`/`DG_6`.
4. **Self-inhibition.** 1:ALL in the figure against "all other" in the brief; kept as a switch, off by default.
5. **Replay mapping.** The figure fixes only that CA3 projects to EC. The pattern-specific rule and θ_EC are proposals.
6. **No perforant path.** EC reaches CA3 only through DG, so recall from EC without DG is not possible yet.
7. **PRP gate.** Eq. 2 is our proposal. DA as a PRP trigger has support (Moncada & Viola 2007); the role given to 5-HT has no source in this document yet.
8. **Inherited gaps.** All the limits of the plasticity model hold here: one tag type, no upper bound on w_cap, unsourced α, k_cap, n_H, τ_P, and the STP parameters taken from CA1 and rat data rather than CA3.
9. **Small modulated patterns.** X and + have 4 and 5 cells, fewer than the controls (10 and 6). Compare weights per synapse class, not per pattern total.

## Sources

The plasticity levels, equations and pathway numbers (U1–U8, D1–D13, Eqs. 1–16) come from [`plasticity_up_down_model_2026-11-06.md`](https://github.com/max-talanov/tinyHippo-bio-plasticity/blob/main/docs/plasticity_up_down_model_2026-11-06.md) in [max-talanov/tinyHippo-bio-plasticity](https://github.com/max-talanov/tinyHippo-bio-plasticity); references cited here by author and year are listed there. The circuit and patterns come from [`figs/CA3_basic_circuit.png`](figs/CA3_basic_circuit.png) (corrected 2026-11-26); the patterns were checked cell by cell against the figure.

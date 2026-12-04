# tinyCA3: activity, weights with and without synaptic tagging, and the PRP block (report of 2026-11-30)

## 1. Introduction

This report starts again from the beginning of a simulation and covers three points:

1. the electrical activity of every cell group, at the beginning, middle and end of a run (section 4);
2. the weights of the CA3 recurrent synapses with and without synaptic tagging, before replay, during replay and
   over the whole run (section 5);
3. what tagging does with and without the PRP block (section 6).

The model and the conditions are in section 2, a summary of the results in section 3.

Model: layout B, DA and 5-HT released for 10 min at encoding, synthesis trigger with τ_G = 30 min, calibrated drive.
Replay comes in four epochs (0.5, 1.5, 3 and 6 h after encoding), each of 20 events 90 s apart.

## 2. Model and methods

### 2.1 Architecture

![tinyCA3 architecture: EC and DG inputs onto a 5 × 5 grid of CA3 pyramidal cells coloured by pattern (X red, + orange, = dark grey, ‖ light grey), the all-to-all recurrent projection P1, basket-cell feedback P2 and P3, replay feedback P6 to EC, the SWR trigger cells P8, and DA onto the X cells and 5-HT onto the + cells (P7).](../docs/figs/tinyCA3_architecture.svg)

**Figure 0.** The network as `circuit.py` builds it (layout B). Full description:
[the architecture document](../docs/ca3_basic_circuit_architecture.md).

The network has 72 cells:
- **Pyramidal cells (25):** X (4 cells, reached by DA), + (5, reached by 5-HT), = (10) and ‖ (6).
- **Basket cells (25):** one per pyramidal cell.
- **EC and DG inputs (6 each):** one per pattern (X, +, =, ‖, X∪+ and =∪‖).
- **SWR trigger cells (10).**

**Table 1.** Projections of the network.

| # | Projection | Rule | Synapses | Plastic |
| --- | --- | --- | --- | --- |
| P1 | PYR → PYR (recurrent) | Every pyramidal cell onto every other, no self-connections | 600 | Yes: tag and capture |
| P2 | PYR → BC | Each pyramidal cell onto its own basket cell | 25 | No |
| P3 | BC → PYR | Each basket cell onto every pyramidal cell except its own (inhibitory) | 600 | No |
| P4 | EC → DG | One EC cell onto one DG cell, per pattern | 6 | No |
| P5 | DG → PYR (mossy fibres) | Each DG cell onto every cell of its pattern | 4–16 per pattern | No |
| P6 | PYR → EC (replay feedback) | The cells of a pattern onto its EC cell | One per cell and pattern | No |
| P7 | DA, 5-HT | DA reaches the X cells, 5-HT the + cells: they switch on PRP synthesis there | Not synaptic | — |
| P8 | SWR trigger → PYR | Random pairs, probability 0.3 | About 75 | No |

All synapses also have short-term plasticity (facilitation and depletion), which the STP-only condition keeps. Three
outside drives feed the network: an encoding drive onto EC, a burst drive onto the trigger cells for each replay
event, and a weak background drive onto every pyramidal cell.

### 2.2 The SWR trigger (P8)

P8 is a projection used only for replay. Ten trigger cells each contact a random 30% of the
pyramidal cells. At the start of every replay event they fire one short burst, which excites a few random pyramidal
cells. The recurrent synapses (P1) then decide which pattern, if any, the activity completes into. The trigger is the
same for every event and favours no pattern, so the stored weights choose what is replayed.

Replay is not started through EC → DG → CA3, for three reasons:
- **That is the input direction.** EC → DG → CA3 dominates during exploration and theta, when it carries encoding,
  as in the model. Sharp-wave ripples come in quiet wakefulness and slow-wave sleep, when this input is weak, and
  activity then runs the other way, CA3 → CA1 → EC (Buzsáki's two-stage model; Buzsáki 2015, *Hippocampus*).
- **Ripples start inside CA3.** The sharp wave arises in the CA3 recurrent network when its population activity
  builds up on its own, paced by perisomatic basket cells. CA3 slices produce ripples without EC or DG input
  (Schlingloff et al. 2014), and CA2 cells may help start them (Oliva et al. 2016). The cortex can bias when ripples
  happen, through its slow-oscillation up-states, but does not supply their content. DG has its own events, dentate
  spikes, which are separate from ripples.
- **It would decide the result in advance.** Each EC cell belongs to one pattern, so a trigger through EC_k → DG_k
  would replay pattern k by construction. That would be encoding again, and the replay share, the comparison with
  chance and the replay depression could no longer be measured.

The trigger used here is therefore closer to biology: a weak excitation that favours no pattern and starts inside
the hippocampus. It remains a simplification:
- The trigger cells stand in for spontaneous initiation and match no real cell type.
- Each event is forced at a set time, not produced by the network's own excitability.
- The replay state is set by hand (`replay_p1_scale`, `replay_inh_scale`), not produced by the network.

Two more realistic options are events arising from background activity plus raised recurrent excitability during the
rest state, with no trigger cells, or a small CA2-like starting group. Both would make the timing and number of
events an outcome of the model rather than a setting.

### 2.3 Synapse classes

The 600 recurrent synapses (P1) are sorted by the patterns of their two cells. An arrow gives
the direction of the synapse, from the presynaptic to the postsynaptic cell:

**Table 2.** The P1 synapses, sorted by the patterns of their two cells.

| Patterns | Synapses | Count | Gated by |
| --- | --- | --- | --- |
| X | Between two X cells | 12 | DA |
| + | Between two + cells | 20 | 5-HT |
| X→+ | From an X cell onto a + cell | 20 | 5-HT (it ends on a + cell) |
| +→X | From a + cell onto an X cell | 20 | DA (it ends on an X cell) |
| =, ‖, =→‖, ‖→= | The same for the unmodulated patterns | 90, 30, 60, 60 | None |
| none | Between patterns never presented together | 288 | None |

The cross-pattern classes (X→+, +→X, =→‖, ‖→=) are tagged when the union X∪+ or =∪‖ is presented, because both of
their cells then fire together. A class is gated by the modulator of its postsynaptic cell, since capture uses the
PRPs of that cell.

### 2.4 Terms

- **Tag (T̃).** A fast, transient change of a synapse, set by the calcium of coincident pre- and postsynaptic
  firing: up with strong calcium (potentiation), down with moderate calcium (depression). Between events it
  decays with a time constant of about 1.9 h (τ_h / k = 688.4 s / 0.1).
- **PRPs (P).** Plasticity-related proteins, one pool per postsynaptic cell. They are made only while that cell's
  synthesis trigger (G, switched on by DA or 5-HT) is on and the summed tags of its synapses exceed a threshold.
- **Capture (z).** The second step of synaptic tagging and capture (Frey & Morris 1997): a tagged synapse takes up
  the PRPs of its postsynaptic cell, and its short-lived tag turns into a lasting weight change z. In the model,
  τ_z dz/dt = P · [(1 − z) · H(T̃ − 0.2) − (z + 0.5) · H(−T̃ − 0.2)], with τ_z = 60 min. Capture therefore needs
  both a tag larger than 0.2 in size and PRPs in the postsynaptic cell. It moves z up for a positive tag and down for
  a negative one, and z does not decay afterwards.
- **Weight (W).** W = 1 + T̃ + z, the factor that scales every quantum the synapse releases.
- **PRP block.** No PRPs are made (α_P = 0), so tags are set but never captured.

### 2.5 Conditions

**Table 3.** Simulated conditions.

| Condition | `run_pilot.py` flags (plus `--light --mod-min 10 --gate 30`) | What it removes |
| --- | --- | --- |
| **STC** | none | Nothing: the full tag-and-capture rule |
| **STP only** | `--no-stc` | All long-term plasticity (tags and capture): P1 synapses have `plastic` = 0, so W stays 1. Short-term dynamics are unchanged |
| **PRP block** | `--prp-block` | Capture: tags are set, but no PRPs are made, so nothing becomes late weight z |
| **no replay** | `--no-replay` | The replay events (STC otherwise) |

The STP-only condition was called "no STC" until 2026-12-04. It removes all long-term plasticity, not only tagging
and capture, so short-term plasticity is all that remains ([report of 2026-12-04](WEIGHTS_AND_REPLAY_2026-12-04.md), section 5).

### 2.6 Data, figures and colour code

- **Seed 1** was run with `--trace`, which keeps every spike, the membrane potential of every cell during encoding
  and during every event, the 5-ms tag trace of encoding, and W = 1 + T̃ + z of every synapse before and after each
  event. All rasters and time courses below come from seed 1.
- **Seeds 1–5** give the weights at 8 h. The STP-only runs for this report are new; the others are from the
  2026-11-27 reports.

**Colour code in all figures:**
- **Warm:** DA, 5-HT and their combinations. Red is the DA-gated classes X and +→X, orange and yellow the
  5-HT-gated classes + and X→+.
- **Grey:** the unmodulated classes = and ‖.
- **Cold (blue):** everything from the STP-only run, including its rasters and potentials.
- **Dashed:** the PRP block (lines). Bars are white, hatched and have a dashed edge.
- **Dotted:** STC without replay (lines). Bars are light orange.

The figures and numbers come from `report_1130_figs.py`. They are saved in `results/layout_B/report_2026-11-30/`,
with all numbers in `numbers.json`.

Between replay events the model simulates no spikes. Only the slow tag, PRP and capture variables evolve there.

## 3. Summary of results

**Table 4.** Summary of the results.

| # | Question | Answer (seed 1; 5 seeds where stated) |
| --- | --- | --- |
| 1 | Activity at the beginning | Encoding: each pattern drives its own pyramidal cells in three 100-ms bursts. Replay epoch 1: 9 of 20 events replay a pattern with STC, 3 without. With STC, 11.7 of 25 pyramidal cells fire per event, against 8.9 without |
| 2 | Activity in the middle and at the end | Replay shrinks to 7–8 active cells and 3 or fewer replayed patterns per epoch. STC, PRP block and STP only become nearly the same, except for the X cells at 6 h (0.58 against 0.43 spikes per cell) |
| 3 | Weights before replay | Encoding raises W to 1.63 (X, +), 1.55 (X→+, +→X) and 1.45 (=, ‖). With STP only, W stays at 1.00. In the first 30 min the tags decay, and by 30 min capture has made up 0.10 of W in the modulated classes |
| 4 | Weights during replay | Each replay event only lowers W, by up to 0.097 over an epoch (+, epoch 1). Capture between events outweighs this until about 2 h. With STP only, replay changes nothing |
| 5 | Weights over the whole run (5 seeds) | W at 8 h: 1.53–1.55 with STC, 1.56–1.59 without replay, 1.00 with STP only. The unmodulated classes return to 1.006 in every condition |
| 6 | Tagging with and without the PRP block | The tags are the same until the first replay. Without PRPs, nothing is captured and W at 8 h is 1.004–1.007 (5 seeds), against a late change of 0.53–0.55 with PRPs. Tags alone keep a weight for only about 4 h |

## 4. Electrical activity of every cell group

Each figure shows rasters of all 82 cells, grouped by type and pattern, for the 20 events of one replay epoch.
- **Rasters:** the window shown is 190–290 ms of each 450-ms event; the trigger cells fire at 200 ms. A purple label
  above an event names the pattern(s) it replays (≥ 80% of the pattern's cells fire).
- **Membrane potential:** the mean potential of each group over the 20 events, for the STC run and for the STP-only
  run.
- **Bars:** spikes per cell per event for STC, STP only and PRP block.

### 4.1 Beginning: encoding and the first replay epoch (0–1 h)

![Activity at the beginning: (a) raster of encoding, (b) mean membrane potential in encoding, (c, e) rasters of the 20 events of replay epoch 1 with STC and with STP only, (d, f) mean membrane potential per group in those events, (g) spikes per cell per event for STC, STP only and PRP block.](../results/layout_B/report_2026-11-30/fig_A1_activity_beginning.png)

**Figure A1.** Beginning of the run, seed 1.

- **Encoding (a, b).** Each pattern, alone or as a union, is presented three times for 100 ms through its EC and DG
  inputs.
  - Its pyramidal cells fire bursts at about 90 Hz. The basket cells of the same columns fire with them.
  - Cells outside the pattern stay silent, apart from a few spikes in the last presentations, when the potentiated
    weights begin to recruit them.
  - The trigger cells are silent.
- **Replay, epoch 1 (c–g).**
  - **Event shape.** Each event is a short wave: pyramidal cells depolarize from −62 to about −45 mV (−35 mV for +)
    between 205 and 222 ms. The basket cells then fire, and their inhibition holds the pyramidal cells at −73 mV for
    about 20 ms. Spiking ends within about 30 ms of the trigger.
  - **With STC.** 9 of 20 events replay at least one pattern, and 11.7 of 25 pyramidal cells fire per event.
  - **With STP only.** 3 of 20 events replay a pattern, 8.9 cells fire, and each group fires 30–50% fewer spikes. The
    tags of encoding are what make replay recall the patterns.
  - **PRP block.** In epoch 1 it is close to STC: 7 events replay a pattern and 11.3 cells fire. The tags still hold
    most of the weight here; capture has added only 0.10–0.31 of z so far.

### 4.2 Middle: replay epoch 3 (3.0–3.5 h)

![Activity in the middle: rasters and mean membrane potentials of the 20 events of replay epoch 3 with STC and with STP only, and spikes per cell per event for STC, STP only and PRP block.](../results/layout_B/report_2026-11-30/fig_A2_activity_middle.png)

**Figure A2.** Middle of the run, seed 1.

- **All three conditions.** By 3 h replay is weaker: 3 of 20 events replay a pattern in every condition, and 6.9–7.6
  of 25 pyramidal cells fire.
- **STC, X cells.** STC still makes the X cells fire most (0.41 spikes per cell per event, against 0.35 without
  STC).
- **Why the gap is small.** The early tags have decayed (T̃ ≈ 0.05–0.1 at 3 h). The captured z of 0.49–0.51 remains,
  but it raises recruitment only a little, because the basket-cell inhibition ends each event after one spike in
  most cells.

### 4.3 End: replay epoch 4 (6.0–6.5 h)

![Activity at the end: rasters and mean membrane potentials of the 20 events of replay epoch 4 with STC and with STP only, and spikes per cell per event for STC, STP only and PRP block.](../results/layout_B/report_2026-11-30/fig_A3_activity_end.png)

**Figure A3.** End of the run, seed 1.

- **Replayed patterns.** With STC, 3 events replay X. With the PRP block and with STP only, 1 event does.
- **Spikes per cell.**
  - The X cells fire 0.58 spikes per cell per event with STC, against 0.43 in both other conditions.
  - The other pyramidal groups, the basket cells and the inputs are the same in all three.
- **What is left at 6 h.** Only the captured weight z still differs between the conditions, and it shows up mainly in
  the X cells.
- **Membrane potential.** The mean potentials of the two runs are almost the same. In the X cells, a second, small
  depolarization after the inhibition (240–250 ms) appears in every condition. It is where the second spikes, which
  drive replay depression, come from (see [the replay report](REPLAY_DEPRESSION_2026-11-27.md)).

**Table 5.** Spikes per cell per event, mean over the 20 events of each epoch (seed 1).

| Group | Epoch 1, STC | Epoch 1, STP only | Epoch 1, PRP block | Epoch 3, STC | Epoch 3, STP only | Epoch 4, STC | Epoch 4, STP only |
| --- | --- | --- | --- | --- | --- | --- | --- |
| PYR X | 0.76 | 0.51 | 0.65 | 0.41 | 0.35 | 0.58 | 0.43 |
| PYR + | 0.85 | 0.44 | 0.69 | 0.54 | 0.49 | 0.34 | 0.32 |
| PYR = | 0.53 | 0.36 | 0.53 | 0.27 | 0.25 | 0.28 | 0.27 |
| PYR ‖ | 0.34 | 0.22 | 0.34 | 0.18 | 0.18 | 0.29 | 0.29 |
| BC | 0.59 | 0.36 | 0.54 | 0.32 | 0.30 | 0.34 | 0.31 |
| EC, DG | 0.08 | 0.01 | 0.05 | 0.02 | 0.02 | 0.03 | 0.01 |
| SWT | 0.40 | 0.40 | 0.40 | 0.40 | 0.40 | 0.40 | 0.40 |
| Events replaying a pattern (of 20) | 9 | 3 | 7 | 3 | 3 | 3 | 1 |
| Pyramidal cells active (of 25) | 11.7 | 8.9 | 11.3 | 7.6 | 6.9 | 7.9 | 7.6 |

## 5. Weights of the CA3 recurrent synapses with and without synaptic tagging

### 5.1 Before replay (encoding and the first 30 min)

![Weights before replay: (a) W during encoding every 5 ms, with STC and with STP only; (b) W in the first 30 min, with STC and with STP only, with the DA and 5-HT release; (c) the tag T̃ and the captured weight z in the first 30 min.](../results/layout_B/report_2026-11-30/fig_W1_before_replay.png)

**Figure W1.** Weights before the first replay, seed 1.

- **Encoding (a).**
  - Each presentation of a pattern sets tags on the synapses among its cells: three steps of about 0.1–0.25 each.
  - The union presentations add further steps on the cross-pattern synapses (X→+ and +→X under X∪+, and the = and ‖
    pairs under =∪‖).
  - At the end of encoding, W = 1 + T̃ is 1.63 (X), 1.64 (+), 1.55 (X→+, +→X), 1.45 (=) and 1.46 (‖).
  - With STP only, every W stays at 1.00.
- **The first 30 min (b, c).**
  - **Unmodulated classes.** The tags decay with τ_h, so = and ‖ fall from 1.45 to 1.35.
  - **Modulated classes.** The DA and 5-HT release (10 min) switches on the synthesis trigger and then the PRPs,
    which start capture: z rises from 0 to 0.10 by 30 min. So the modulated classes fall less (X: 1.63 → 1.59), and
    from about 20 min they start to rise again.

**Table 6.** W of each class before the first replay (seed 1).

| W | X | + | X→+ | +→X | = | ‖ |
| --- | --- | --- | --- | --- | --- | --- |
| End of encoding, STC | 1.632 | 1.638 | 1.553 | 1.557 | 1.452 | 1.461 |
| 10 min, STC | 1.593 | 1.599 | 1.521 | 1.524 | 1.415 | 1.423 |
| 30 min, STC (first replay) | 1.588 | 1.593 | 1.527 | 1.530 | 1.349 | 1.356 |
| Any time, STP only | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |

### 5.2 During replay

![Weights during replay: (a) W of each class before and after every one of the 80 replay events, STC, PRP block and STP only; (b) total change of W by the 20 events of each epoch, STC and PRP block.](../results/layout_B/report_2026-11-30/fig_W2_during_replay.png)

**Figure W2.** Weights in the 80 replay events, seed 1. In (a), each event is one step, the 90-s gaps between events
are drawn as joins, and the hours between epochs are cut.

- **Replay events only depress.** No class gains weight within an event, in any epoch or condition (b). The losses
  are largest in epoch 1 and in the replayed patterns:
  - +: −0.097 over epoch 1;
  - X: −0.058, −0.054 and −0.044 in epochs 1, 2 and 4.
- **Capture outweighs replay at first.** With STC, the modulated classes still rise across epochs 1 and 2 (a):
  - X goes from 1.59 at the start of epoch 1 to 1.73 during epoch 2.
  - Each step down in an event is small next to the capture between events.
  - After about 1.7 h the tags have fallen below the capture threshold (|T̃| < 0.2), z stops growing, and each event
    then lowers W for good. In epochs 3 and 4, W falls in steps from 1.60 to 1.49.
- **With STP only (blue line at 1.00), replay changes nothing.** There is no long-term plasticity to change.
- **PRP block.** The tags decay unopposed, and the modulated classes fall from 1.49 to 1.01 over the four epochs.
  Replay depresses them less than with STC (X: −0.039 against −0.058 in epoch 1). The likely reason is that the
  weaker weights give fewer second spikes.

**Table 7.** Σ ΔW of the 20 events of each epoch, class mean (× 10⁻³, seed 1).

| Class | STC, epoch 1 | 2 | 3 | 4 | PRP block, epoch 1 | 2 | 3 | 4 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| X (DA) | −58.1 | −54.5 | −0.1 | −44.1 | −39.4 | −36.9 | −0.1 | −14.5 |
| + (5-HT) | −97.0 | −19.6 | −32.2 | 0.0 | −63.6 | −19.0 | −32.5 | 0.0 |
| X→+ (5-HT) | −46.7 | −32.7 | −2.0 | −23.8 | −27.7 | −20.7 | −0.2 | −7.8 |
| +→X (DA) | −63.4 | −16.3 | −16.9 | −5.1 | −37.3 | −13.1 | −16.0 | −1.6 |
| = | −21.8 | −14.2 | −0.1 | −0.1 | −21.8 | −14.4 | −0.2 | 0.0 |
| ‖ | −3.7 | −0.3 | −0.1 | −0.1 | −3.7 | −0.3 | −0.1 | −0.1 |

STP only: 0 in every class and epoch.

**Why every value in Table 7 and Fig. W2(b) is negative.** In this model a replay event can only lower a recurrent
synapse. The cause is the calcium rule of the tag (analysed in [the replay report](REPLAY_DEPRESSION_2026-11-27.md)):

- **What the rule needs.** The tag moves up only while the calcium of the synapse is above θ_p = 3. Between
  θ_d = 1.2 and θ_p there is only depression.
- **What replay delivers.** A presynaptic spike adds about 1.0 to the calcium, a postsynaptic spike only 0.28, and the
  calcium decays within about 50 ms.
  - One presynaptic spike gives about 1.0, below θ_d, so nothing changes.
  - Two spikes give about 1.7. That is inside the depression window, so the synapse goes down.
  - Reaching θ_p needs 3 spikes within 8 ms, or 4 within 17 ms. In replay, 87% of active cells fire once and 12%
    twice. The basket cells end the event after about 30 ms, and repeat spikes come at least about 18 ms apart.
  - Across the 80 events of seed 1, the calcium never went above 2.04.
- **What encoding delivers.** The mossy fibres drive the cells at about 90 Hz, giving 6–9 spikes 10–11 ms apart.
  Calcium then stays above θ_p for about 150 ms per presentation, which is why encoding potentiates.

The pattern of the values follows from this:
- **The replayed, potentiated classes lose most.** Their strong weights make their cells fire a second spike more
  often, so their synapses get the depressing two-spike calcium. Examples are + in epoch 1 (−97 × 10⁻³) and X in
  epochs 1, 2 and 4.
- **Near-zero values are classes that were barely active in that epoch's events.** Examples are X in epoch 3 and ‖
  in epochs 2–4. Their small negative values are mostly passive tag decay during the 450 ms of each event, about
  −0.1 × 10⁻³ over 20 events.
- **The PRP block loses less.** Its weights are lower, so fewer cells fire twice, and the depression rate scales with
  1 + T̃.

Table 7 and Fig. W2(b) count only the change inside the events. The weights still rise during the first two epochs
(Fig. W2(a)), but that rise comes from capture in the 90 s between events. Up to about 1.7 h capture outweighs the
losses; after that, the losses remain.

Whether replay should only weaken synapses is an open modelling question. Norimoto et al. found that sharp-wave
ripples weaken hippocampal synapses overall, through an NMDA-receptor-dependent depression of CA3 → CA1 synapses. That
supports the sign of the effect in the model. The same study, however, found that the cells of the recently learned
memory keep their place in ripples while the others drop out, so ripples spare the recent memory and prune the rest.
The model does the opposite: it depresses the replayed patterns most. The comparison is in section 3.1 of
[the replay report](REPLAY_DEPRESSION_2026-11-27.md).

Reference: Norimoto H, Makino K, Gao M, Shikano Y, Okamoto K, Ishikawa T, Sasaki T, Hioki H, Fujisawa S,
Ikegaya Y (2018). Hippocampal ripples down-regulate synapses. *Science* 359(6383):1524–1527.
[doi:10.1126/science.aao0702](https://doi.org/10.1126/science.aao0702)

### 5.3 The whole simulation (0–8 h)

![Weights over the whole run: (a) W of each class in seed 1 with STC, STC without replay and with STP only, replay epochs shaded; (b) W at 8 h in 5 seeds for STC, no replay, PRP block and STP only.](../results/layout_B/report_2026-11-30/fig_W3_whole.png)

**Figure W3.** Weights over 8 h.

- **Seed 1 (a).**
  - **Modulated classes, STC.** W dips in the first 20 min, rises with capture to a peak of 1.70–1.73 at 1.5–1.7 h,
    and then declines slowly to about 1.49–1.50 at 8 h. Each replay epoch cuts it in steps.
  - **No replay.** The same classes peak higher (1.76–1.80 at 2 h) and end higher (1.57–1.61). So replay lowers the
    final weight by about 0.08–0.12 in seed 1.
  - **Unmodulated classes (= and ‖).** They decay from 1.45 to 1.006 in every condition with STC. They have no
    modulator, so they get no PRPs and nothing is captured.
  - **STP only.** Every class stays at 1.00.
- **Five seeds (b).**

**Table 8.** W at 8 h in each condition (5 seeds).

| W at 8 h (mean ± SD, 5 seeds) | X | + | X→+ | +→X | = | ‖ |
| --- | --- | --- | --- | --- | --- | --- |
| STC | 1.542 ± 0.035 | 1.546 ± 0.034 | 1.530 ± 0.025 | 1.529 ± 0.028 | 1.006 | 1.006 |
| STC, no replay | 1.592 ± 0.007 | 1.595 ± 0.008 | 1.564 ± 0.006 | 1.564 ± 0.006 | 1.006 | 1.007 |
| PRP block | 1.004 ± 0.004 | 1.007 ± 0.003 | 1.005 ± 0.003 | 1.007 ± 0.002 | 1.006 | 1.006 |
| STP only | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |

- **What tagging contributes.** Tagging and capture account for the whole lasting change: +0.53–0.55 in the
  modulated classes, and nothing in the others.
- **What replay costs.** Over the 5 seeds, replay costs 0.035–0.05 of it, and makes it vary more between seeds (SD
  0.03 against 0.007).
- **DA vs 5-HT.** The DA-gated and 5-HT-gated classes end the same, as in the earlier reports.

## 6. Synaptic tagging with and without the PRP block

![Tagging with and without the PRP block: (a, b) the tag T̃ of the DA- and 5-HT-gated classes with PRPs and with the PRP block, and the captured weight z with PRPs; (c) the late weight change at 8 h in 5 seeds; (d) the pyramidal cells recruited by each of the 80 replay events with STC, PRP block and STP only.](../results/layout_B/report_2026-11-30/fig_P1_prp_block.png)

**Figure P1.** Tags, capture and replay recruitment with and without PRPs. Time is on a scale that is linear to
0.5 h and logarithmic after.

- **Tags (a, b).**
  - The tags set at encoding are the same with and without the PRP block: 0.63 (X, +) and 0.55 (X→+, +→X).
  - They decay the same way until the first replay: 0.49 and 0.43 at 30 min.
  - The trigger G reaches 0.93 in both conditions, so the PRP block acts only on synthesis: P reaches 0.65 with PRPs
    and stays at 0 under the block.
- **Capture (a, b).**
  - With PRPs, z grows while the tag is above the capture threshold: 0.10 at 30 min, 0.31 at 1 h.
  - It stops at 0.49–0.51 at about 1.7 h, when T̃ falls below 0.2. After that it stays, because z does not decay in
    the model.
  - Under the block z stays 0. The tags decay from 0.34 at 1 h to 0.06 at 4 h and to 0.00 at 8 h.
- **Lasting change (c).** A tag alone fades over 4–8 h: W is 1.06 at 4 h and 1.00 at 8 h. Capture turns
  about 0.5 of each tag into a lasting change. This is the same for DA and 5-HT, because both release the same PRP
  synthesis.
- **Tags in replay.** During replay, the tags are slightly higher under the block (X: 0.34 against 0.32 at 1 h). With
  PRPs, the captured z probably makes the cells fire more second spikes in replay, so the tags are depressed more
  (see 5.2).
- **Replay recruitment (d).**
  - The cells recruited per event follow the weights: STC 11.7, 10.9, 7.6 and 7.9 in the four epochs; PRP block
    11.3, 10.4, 7.2 and 7.5; STP only 8.9, 9.1, 6.9 and 7.6.
  - Most of the gain over STP only comes from the early tags, which the PRP block keeps. Capture adds 0.3–0.5 cells per
    event.

**Table 9.** Tag T̃ and captured weight z of X and + with PRPs and under the PRP block (seed 1).

| Seed 1 | T̃ at 0.5 h | T̃ at 1 h | T̃ at 2 h | T̃ at 4 h | z at 8 h | W at 8 h |
| --- | --- | --- | --- | --- | --- | --- |
| X, with PRPs | 0.487 | 0.320 | 0.139 | 0.049 | 0.514 | 1.502 |
| X, PRP block | 0.487 | 0.338 | 0.166 | 0.058 | 0 | 1.001 |
| +, with PRPs | 0.492 | 0.291 | 0.157 | 0.032 | 0.487 | 1.491 |
| +, PRP block | 0.492 | 0.325 | 0.177 | 0.039 | 0 | 1.005 |

## 7. Conclusions

1. **Tagging sets up both the memory and its replay.**
   - Without tags, the CA3 recurrent weights never change. Replay then recalls a pattern in 3 of 20 early events,
     against 9 with tags.
   - The early tags alone (PRP block) restore most of this in the first hours.
2. **Capture makes the change last.**
   - Without PRPs, every tag fades over 4–8 h, and W at 8 h is the same as without tagging (1.004–1.007).
   - With PRPs, the DA-gated and 5-HT-gated synapses keep +0.53–0.55 at 8 h (5 seeds).
3. **Replay acts on tagged synapses only by depressing them.**
   - Within an event, W only falls, and most for the replayed patterns.
   - Until about 1.7 h capture between events outweighs this.
   - After that, replay lowers the captured weight in steps, by 0.035–0.05 at 8 h (5 seeds).
   - The reason, and the comparison with Norimoto et al. 2018, are in
     [the replay report](REPLAY_DEPRESSION_2026-11-27.md).
4. **Network activity declines over the run.** Replay recruits 11–12 cells per event at 0.5 h and 7–8 at 3–6 h.
   - With STC, recruitment stays highest throughout.
   - The difference left at 6 h is in the X cells only.

## 8. Open points

- [ ] Between replay events no spikes are simulated, so there is no background activity to read out or to change the
  tags.
- [ ] The activity figures cover seed 1 only. The rates per epoch should be checked over the 5 seeds (the light runs
  keep the active cells per event).
- [ ] Capture stops when T̃ falls below 0.2 (at about 1.7 h), and z does not decay afterwards. The plateau of
  0.49–0.51 is therefore set by when the tag crosses this threshold. Whether the PRPs would still allow more capture
  at that time has not been checked.

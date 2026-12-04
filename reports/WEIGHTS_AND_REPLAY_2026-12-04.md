# tinyCA3: the starting weight of the recurrent synapses, and why replay only depresses (report of 2026-12-04)

## 1. Introduction

This report answers two questions about the CA3 recurrent synapses (projection P1, see
[the architecture in the report of 2026-11-30](STC_EXTENDED_2026-11-30.md), section 2):

1. With what weight do the all-to-all recurrent synapses start? (section 2)
2. Why is the change of weight in a replay event always negative, and is that biologically plausible? (sections 3
   and 4)
3. In the condition without synaptic tagging of the report of 2026-11-30 (called "no STC" until 2026-12-04, now
   "STP only") the weights never change. Is that plausible? (section 5)

Nothing in the model was changed. The numbers come from the code (`circuit.py`, `run_pilot.py`,
`neuron/TMExp2SynNMDA_STC.mod`) and from the earlier reports.

## 2. The starting weight of the recurrent synapses

All 600 recurrent synapses start identical, so before learning no pattern is favoured.

**Table 1.** What one recurrent synapse delivers at the start of a simulation.

| Quantity | Value | Where |
| --- | --- | --- |
| Base weight w0 (NetCon weight, AMPA) | 0.0006 µS | `CircuitParams.w0`, `circuit.py` |
| NMDA conductance | 0.3 of the AMPA conductance | `CircuitParams.p1_gmax_nmda` |
| Tag T̃ | 0 | `run_pilot.py`: `Tt = np.zeros(n)` |
| Captured weight z | 0 | `run_pilot.py`: `z = np.zeros(n)` |
| Plastic factor W = 1 + T̃ + z | 1 | |
| Short-term plasticity | U = 0.153, τ_f = 138 ms, τ_d = 101 ms, resources full | `TMExp2SynNMDA_STC.mod` |
| Scale in replay events | × 2.5 | `CircuitParams.replay_p1_scale` |

At each presynaptic spike the synapse delivers w0 · W · (release / U), where release is the short-term plasticity
factor. All values of W in the reports are therefore multiples of w0: W = 1.5 means 1.5 × w0.

**How w0 was chosen.** It was calibrated in the pilot of 2026-11-17 ([report](RESULTS_2026-11-17.md)), with a rule
from [the implementation plan](../docs/implementation_plan.md), section 2.4:

- At W = 1, a 0.1-s cue to half of a pattern's cells recruits fewer than 20% of the other half: no recall before
  learning.
- Recall (at least 80% of the other half) should need W of about 1.5, a level that only captured patterns keep.
- A larger w0 made the encoding of the largest pattern ignite the whole network.

## 3. Why the change of weight in replay is always negative

The sign is set by the calcium rule of the tag (Luboeinski & Tetzlaff 2021), analysed in detail in
[the replay report of 2026-11-27](REPLAY_DEPRESSION_2026-11-27.md).

### 3.1 The rule

The tag rises only while the calcium of the synapse is above θ_p = 3. Between θ_d = 1.2 and θ_p there is only
depression. A presynaptic spike adds about 1.0 to the calcium (after a delay of about 20 ms), a postsynaptic spike
0.28, and the calcium decays with τ_c = 48.8 ms.

### 3.2 What replay and encoding deliver

**Table 2.** Calcium of one synapse for the spike patterns of replay and encoding (seed 1).

| Spikes | Peak calcium | Effect on the tag |
| --- | --- | --- |
| 1 presynaptic spike (replay) | about 1.0 | none (below θ_d) |
| 2 spikes (replay) | about 1.7 | depression |
| 3 spikes within 8 ms, or 4 within 17 ms | at least 3 | potentiation |
| Encoding burst: 6–9 spikes 10–11 ms apart | median 4.4, above θ_p for about 150 ms | potentiation |

- **Replay is sparse.** Of the 760 cell firings in the 80 replay events of seed 1, 658 were a single spike, 88 two,
  12 three and 2 four. The basket cells end each event after about 30 ms, and repeated spikes of one cell come at
  least about 18 ms apart, the reverberation period of the recurrent loop.
- **The peak calcium in any replay event was 2.04.** No synapse ever reached θ_p in replay.
- **Encoding potentiates** because the mossy fibres drive the cells at about 90 Hz.

### 3.3 Why the strongest patterns lose most

Synapses with high weights make their cells fire a second spike more often, and two spikes put the calcium into the
depression window. So replay acts as negative feedback: the more a pattern is potentiated, the more it is
depressed. In the report of 2026-11-30 (Table 7), the + synapses lost 0.097 over the first replay epoch and the X
synapses 0.044–0.058 in epochs 1, 2 and 4.

### 3.4 Making replay burstier does not help

Twelve replay states (inhibition × recurrent strength) were tested on the 80 events of seed 1
([replay report](REPLAY_DEPRESSION_2026-11-27.md), section 5). More spikes per cell came only with events that
recruit the whole network, and even then the spikes stayed about 18 ms apart. At most 888 of about 47 000
synapse-events went up.

## 4. Is it biologically plausible?

Partly: the net sign is supported, but the absence of any potentiation and the choice of which synapses lose are not.

**Table 3.** The model's replay against experimental findings.

| Feature | Model | Experiments | Agreement |
| --- | --- | --- | --- |
| Net effect of ripples on synapses | Depression | Ripples in slow-wave sleep depress CA3 → CA1 synapses; silencing ripples prevents it (Norimoto et al. 2018) | Yes |
| Mechanism | NMDA calcium of the tag rule | NMDA-receptor-dependent (Norimoto et al. 2018) | Yes |
| Spikes per cell in an event | Mostly 1–2 | CA3 cells fire few spikes per ripple | Yes |
| Calcium rule | LTD from weak, spread-out spiking | Calcium-threshold rules predict this (Graupner & Brunel 2012) | Yes |
| Which synapses lose most | The replayed, strongest patterns | The cells of the recent memory keep their ripple participation, strong (mushroom) spines are spared, the rest is pruned (Norimoto et al. 2018) | No: opposite |
| Can replay potentiate? | Never | Replayed patterns induce CA3 → CA1 LTP with ripple-associated input and dendritic depolarization (Sadowski et al. 2016) | No |
| Role in memory | Lowers stored weights | Disrupting ripples impairs learning (Girardeau et al. 2009; Ego-Stengel & Wilson 2010); prolonging them improves memory (Fernández-Ruiz et al. 2019) | No |
| Timing | Reverberation at about 50 Hz, no bursts | Ripples at 150–250 Hz, spikes phase-locked, sometimes in bursts | No |

**Conclusion.** The model reproduces the downscaling of synapses during sleep ripples, in line with the synaptic
homeostasis hypothesis (Tononi & Cirelli 2014). It lacks what lets replay strengthen specific synapses: fast,
ripple-frequency timing, intrinsic bursting of pyramidal cells, or extra dendritic calcium during ripples. Two ways to
close the gap are listed in the replay report:

- **Option C:** a postsynaptic burst term or more postsynaptic calcium in replay, so replayed synapses can reach θ_p.
- **Option E:** depression that spares strong synapses, matching the selectivity of Norimoto et al. Today the
  depression rate rises with weight (γ_d (1 + T̃)).

## 5. Weights without synaptic tagging: the STP-only condition (formerly "no STC")

In [the report of 2026-11-30](STC_EXTENDED_2026-11-30.md) (Tables 3 and 6, sections 5.1–5.3), every recurrent
weight stays at exactly W = 1.00 in this condition: through encoding, through all 80 replay events and over
the whole 8 h.

### 5.1 Why the weights do not change

The condition (`run_pilot.py --no-stc`) sets `plastic` = 0 on all 600 recurrent synapses. That switches off more
than tagging and capture:

- **The tag T̃ is the model's only early weight change.** It stands for both early LTP and early LTD. Switching it
  off removes every long-term change, not only the late, protein-dependent phase.
- **Only short-term plasticity remains:** facilitation and depletion over about 100 ms, which leave no trace after
  an event.

So the condition is in fact "no long-term plasticity at all", and is now called "STP only".

**Table 4.** What each condition of the report of 2026-11-30 removes.

| Condition | Early change (tag T̃) | Late change (capture z) | Short-term plasticity | W at 8 h, DA- and 5-HT-gated classes (5 seeds) |
| --- | --- | --- | --- | --- |
| STC | Yes | Yes | Yes | 1.53–1.55 |
| PRP block | Yes | No | Yes | 1.004–1.007 |
| STP only (formerly no STC) | No | No | Yes | 1.000 |

### 5.2 Is it plausible?

- **As a normal state of the synapse: no.** CA3 recurrent synapses change with activity even without tagging and
  capture:
  - Coincident firing gives early LTP or early LTD that lasts 1–3 h even when no new proteins are made (Frey &
    Morris 1997). In the model this is the PRP-block condition, which is therefore the realistic "no capture" case:
    the weights rise at encoding and return to about 1.0 by 8 h.
  - Other mechanisms, such as homeostatic scaling, keep adjusting weights over hours.
  - Spines also change size spontaneously, so even unused synapses are not fixed.
- **As a pharmacological control: roughly yes.** It resembles blocking NMDA receptors (for example with AP5;
  Collingridge et al. 1983) for the whole experiment. That blocks the induction of both early and late plasticity
  at these synapses, while short-term facilitation and depression remain. The model differs in one point: the NMDA
  current still flows and still drives spiking, and only its effect on the weights is removed.

### 5.3 How to read the comparisons

- **STC against PRP block isolates capture.** This is the meaningful test of synaptic tagging and capture.
- **STC against STP only isolates all long-term plasticity.** It shows what learning as a whole adds, for example 9
  against 3 events replaying a pattern in the first replay epoch (report of 2026-11-30, Table 5). It does not show
  what tagging alone does.

The name "no STC" overstated what the condition removes. On 2026-12-04 it was renamed "STP only" (short-term
plasticity only) in the figure script, the figures and the report of 2026-11-30. The command-line flag `--no-stc`
and the file suffix `_nostc` keep their old names, so the stored runs still load.

## 6. Open points

- [ ] Choose between options C and E, or keep replay as pure downscaling and document it as such.
- [ ] Check the spike timing of CA3 pyramidal cells within ripples in vivo (spikes per ripple, bursts, intervals)
  against the model's 18-ms reverberation.
- [x] Rename the no-STC condition to "STP only" in the scripts, figures and the report of 2026-11-30 (section 5).
  Done on 2026-12-04.

## 7. References

- Collingridge GL, Kehl SJ, McLennan H (1983). Excitatory amino acids in synaptic transmission in the Schaffer
  collateral-commissural pathway of the rat hippocampus. *Journal of Physiology* 334:33–46.
- Ego-Stengel V, Wilson MA (2010). Disruption of ripple-associated hippocampal activity during rest impairs spatial
  learning in the rat. *Hippocampus* 20:1–10.
- Fernández-Ruiz A, et al. (2019). Long-duration
  hippocampal sharp wave ripples improve memory. *Science* 364:1082–1086.
- Frey U, Morris RGM (1997). Synaptic tagging and long-term potentiation. *Nature* 385:533–536.
- Girardeau G, Benchenane K, Wiener SI, Buzsáki G, Zugaro MB (2009). Selective suppression of hippocampal ripples
  impairs spatial memory. *Nature Neuroscience* 12:1222–1223.
- Graupner M, Brunel N (2012). Calcium-based plasticity model explains sensitivity of synaptic changes to spike
  pattern, rate, and dendritic location. *PNAS* 109:3991–3996.
- Luboeinski J, Tetzlaff C (2021). Memory consolidation and improvement by synaptic tagging and capture in recurrent
  neural networks. *Communications Biology* 4:275.
- Norimoto H, Makino K, Gao M, Shikano Y, Okamoto K, Ishikawa T, Sasaki T, Hioki H, Fujisawa S, Ikegaya Y (2018).
  Hippocampal ripples down-regulate synapses. *Science* 359:1524–1527.
  [doi:10.1126/science.aao0702](https://doi.org/10.1126/science.aao0702)
- Sadowski JHLP, Jones MW, Mellor JR (2016). Sharp-wave ripples orchestrate the induction of synaptic plasticity
  during reactivation of place cell firing patterns in the hippocampus. *Cell Reports* 14:1916–1929.
- Tononi G, Cirelli C (2014). Sleep and the price of plasticity: from synaptic and cellular homeostasis to memory
  consolidation and integration. *Neuron* 81:12–34.

# Plan: a more plausible replay plasticity and sleep downscaling in tinyCA3 (2026-12-04)

## 1. Aim

Two features of the current model are not biologically plausible
([report of 2026-12-04](../reports/WEIGHTS_AND_REPLAY_2026-12-04.md), sections 3–5):

1. **Replay can only depress, and it depresses the wrong synapses.** Every replay event lowers W, and the replayed,
   strongest patterns lose most (report of 2026-11-30, Table 7). In experiments, ripples spare the recent memory and
   prune the rest, and replay can also potentiate.
2. **Synapses outside the memory never change.** Recurrent synapses that are never tagged or captured (the class
   "none", untagged pattern synapses, and all recurrent synapses in the STP-only condition) stay at W = 1 for the
   whole run. In experiments, sleep ripples downscale hippocampal synapses overall.

This plan adds both missing pieces step by step, with a test after each step. "Downscaling of the STP-only synapses"
here means the recurrent synapses that carry no tag or captured weight. The fixed, non-recurrent projections (P2–P8)
are discussed in section 6.

## 2. Targets

**Table 1.** What experiments show, and what the model does now.

| What experiments show | What the model does now |
| --- | --- |
| Ripples in slow-wave sleep depress synapses overall, by about 20–25% over hours, NMDA-dependent (Norimoto et al. 2018) | Depresses only synapses whose cells fire twice; untagged synapses never change |
| The cells of the recent memory keep their ripple participation and strong (mushroom) spines are spared; the rest is pruned (Norimoto et al. 2018) | The replayed, strongest patterns lose most |
| Replayed firing patterns potentiate CA3 → CA1 synapses when ripple input depolarizes the dendrites (Sadowski et al. 2016) | Replay never potentiates |
| Downscaling during sleep is proportional and spares strong synapses (Tononi & Cirelli 2014) | No downscaling |

## 3. Readouts

Every phase reports the same readouts, on the test bench of phase 0 and then in the full runs:

**Table 2.** Readouts and their targets.

| Readout | Definition | Target |
| --- | --- | --- |
| ΔW per class, in events | Σ (W_after − W_before) over the events of an epoch, class mean | Replayed patterns ≥ 0; other patterns < 0 |
| ΔW per class, offline | Change of the class mean between events | Capture as now; downscaling only where no tag or capture |
| Selectivity index | ΔW of the replayed patterns minus ΔW of the other patterns, per epoch | > 0 (now < 0) |
| Net downscaling | Mean change of untagged synapses over the four replay epochs | About −20% |
| Loss of captured weight | Change of the captured classes over the four replay epochs | Less than 5% |
| Replay specificity | Events replaying one basic pattern; events recruiting ≥ 23 of 25 cells | No fewer specific events, no more runaway events than now (16 and 2 of 80, seed 1) |
| Encoding | Tags at the end of encoding, per class | Unchanged |

## 4. Phases

### 4.1 Phase 0: readouts and a fast test bench

- Reuse `replay_bursts.py`. It reruns the 80 replay events of seed 1 from their stored starting weights in minutes,
  so each rule can be screened before any full 8-h run.
- Add the readouts of Table 2 to it, and a small script that reports them for the full runs.

### 4.2 Phase 1: downscaling of synapses outside the memory

- Add a slow scaling factor s ≤ 1 to every recurrent synapse, so that W = s · (1 + T̃ + z). It starts at 1 and
  changes only during the replay (sleep) epochs. It is a new state variable of `TMExp2SynNMDA_STC.mod`, stored and
  restored like T̃ and z.
- Two variants, compared on the test bench:
  - **1a. Proportional sleep scaling.** During replay epochs, s decays slowly toward a floor (for example 0.75),
    but only for synapses with neither a tag above 0.2 nor captured weight. Simple, and close to the synaptic
    homeostasis hypothesis.
  - **1b. Activity-dependent (heterosynaptic) depression.** s drops when the presynaptic cell fires in a replay
    event and the postsynaptic cell does not. This is the "uncorrelated firing" mechanism proposed by Norimoto et al.,
    and it ties the pruning to the content of replay rather than to time alone.
- Target: untagged synapses lose about 20% over the four replay epochs, while the captured classes lose less than
  5%.
- Recommended: variant 1b.

### 4.3 Phase 2: spare strong synapses in replay (option E of the replay report)

- Today the depression rate of the tag grows with the weight: γ_d (1 + T̃). Make it fall with the weight instead,
  for example γ_d · (W_max − W) / (W_max − 1), so captured synapses resist depression the way mushroom spines are
  spared.
- Target: the selectivity index turns positive. Replayed patterns lose least, the other patterns most.
- Check: the encoding-time depression of the weak-drive test (scale 0.15, report of 2026-11-27) still behaves.

### 4.4 Phase 3: let replay potentiate co-replayed synapses (option C of the replay report)

- **3a.** Model the ripple-associated dendritic depolarization of Sadowski et al. as extra postsynaptic calcium in
  replay blocks only (c_post × k).
- **3b (only if 3a fails).** A burst-capable CA3 pyramidal cell (two-compartment, Pinsky–Rinzel type). CA3
  pyramidal cells do fire complex-spike bursts.
- Calibrate k so that only synapses whose pre- and postsynaptic cells both fire in the same event can reach θ_p,
  and a single presynaptic spike stays below θ_d.
- Target: replayed patterns gain slightly or hold; no synapse between cells that are not co-active potentiates.

### 4.5 Phase 4: full runs and report

- 5 seeds × the four conditions (STC, PRP block, STP only, no replay) with the chosen rules.
- Compare with the current model and with Table 1.
- Write a dated report and update the options table of [the replay report](../reports/REPLAY_DEPRESSION_2026-11-27.md).

## 5. Order and cost

**Table 3.** Effort and risk of each phase.

| Phase | Change | Effort | Risk |
| --- | --- | --- | --- |
| 0 | Readouts, test bench | ½ day | None |
| 1 | New scaling factor s, offline and in events | 1 day | Must not erase memories; needs a floor |
| 2 | One term of the tag rule (`.mod`) | ½ day + recalibration | Changes encoding-time LTD |
| 3a | Calcium boost in replay | 1 day | Ad hoc parameter |
| 3b | Bursting pyramidal cell | 3–5 days | Recalibrates the whole network |
| 4 | Full runs and report | 1 day | — |

Recommended order: phases 0, 1b, 2 and 3a. Each step can be judged alone against Table 2, and none needs the network
recalibrated. Phase 3b is worth it only if 3a cannot produce selective potentiation.

## 6. Out of scope: the fixed projections P2–P8

The projections without long-term plasticity (PYR → BC, BC → PYR, EC → DG, mossy fibres, PYR → EC and the SWR
trigger) could get the same sleep scaling as variant 1a. There is little evidence for downscaling these specific
pathways during ripples, so they stay fixed unless a reason appears.

## 7. Open decisions

- [ ] Variant 1a or 1b for the downscaling (1b recommended).
- [ ] The floor of s and the target net downscaling (about 20%, after Norimoto et al. 2018).
- [ ] Whether phase 3 is needed at all, or downscaling plus sparing (phases 1 and 2) is enough.

## 8. References

- Luboeinski J, Tetzlaff C (2021). Memory consolidation and improvement by synaptic tagging and capture in recurrent
  neural networks. *Communications Biology* 4:275.
- Norimoto H, Makino K, Gao M, Shikano Y, Okamoto K, Ishikawa T, Sasaki T, Hioki H, Fujisawa S, Ikegaya Y (2018).
  Hippocampal ripples down-regulate synapses. *Science* 359:1524–1527.
  [doi:10.1126/science.aao0702](https://doi.org/10.1126/science.aao0702)
- Pinsky PF, Rinzel J (1994). Intrinsic and network rhythmogenesis in a reduced Traub model for CA3 neurons.
  *Journal of Computational Neuroscience* 1:39–60.
- Sadowski JHLP, Jones MW, Mellor JR (2016). Sharp-wave ripples orchestrate the induction of synaptic plasticity
  during reactivation of place cell firing patterns in the hippocampus. *Cell Reports* 14:1916–1929.
- Tononi G, Cirelli C (2014). Sleep and the price of plasticity: from synaptic and cellular homeostasis to memory
  consolidation and integration. *Neuron* 81:12–34.

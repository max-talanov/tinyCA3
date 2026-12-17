# tinyCA3 against recent eligibility-trace models of plasticity (report of 2026-12-17)

Dec 17, 2026 · Max Talanov · Prepared on the recommendation of Michele Migliore to compare tinyCA3 with the eligibility-trace literature. He did not give a list of articles, so the selection below is ours.

## 1. What this report compares

Michele Migliore suggested comparing tinyCA3 with eligibility-trace models. An eligibility trace is a transient, silent mark that coincident pre- and postsynaptic activity leaves at a synapse. A later third signal, such as a neuromodulator or a dendritic plateau, turns it into a weight change ([Gerstner et al. 2018](https://arxiv.org/abs/1801.05219)). In tinyCA3 the tag T̃ plays this role: it is set by calcium from coincident firing, it decays over hours, and it becomes a lasting weight z only when DA or 5-HT has started PRP synthesis in the postsynaptic cell. So synaptic tagging and capture is a three-factor rule with an eligibility trace that lasts hours.

**Selection.** We took the five most recent articles, published from 17 December 2016 on, that have a computational model of synaptic plasticity with an explicit eligibility trace:

| # | Article | Posted or published | Kind |
| --- | --- | --- | --- |
| 1 | [Qian, Li, Lipshutz, Romani & Magee 2025](https://doi.org/10.1101/2025.11.24.690297) | bioRxiv, about 24 Nov 2025 | Preprint, not peer-reviewed |
| 2 | [Ralambomihanta, Anokhin, Pogodin, Kahou, Cornford & Richards 2025](https://arxiv.org/abs/2506.14598) | arXiv, 17 Jun 2025 | Preprint, not peer-reviewed |
| 3 | [Wu & Maass 2025](https://pubmed.ncbi.nlm.nih.gov/39747916/) | *Nat Commun* 16:342, 2 Jan 2025 | Journal article |
| 4 | [Fuchsberger, Clopath, Jarzebowski, Brzosko, Wang & Paulsen 2022](https://pubmed.ncbi.nlm.nih.gov/36226826/) | *eLife* 11:e81071, Oct 2022 | Journal article |
| 5 | [Milstein, Li, Bittner, Grienberger, Soltesz, Magee & Romani 2021](https://pubmed.ncbi.nlm.nih.gov/34882093/) | *eLife* 10:e73046, Dec 2021 | Journal article |

**Not included, and why.**

- [Jain et al. 2024](https://doi.org/10.1038/s41586-024-08021-8) (*Nature*, behavioural time scale plasticity and CaMKII) is experimental. Its preprint has no computational model. Its finding is used in section 5.
- [Manara, Mele & Migliore 2025](https://pubmed.ncbi.nlm.nih.gov/40998967/) (*Sci Rep* 15:32822) has no eligibility trace. Its full text mentions one only when it describes the model of Izhikevich (2007); its own rule is an instantaneous STDP update in a detailed CA1 cell. It is compared with tinyCA3 in [the plasticity model comparison](plasticity_model_comparison_2026-12-17.md).
- Reviews without a new model: [Gerstner et al. 2018](https://arxiv.org/abs/1801.05219) and [Shouval & Kirkwood 2025](https://www.sciencedirect.com/science/article/abs/pii/S0959438825000091).

**tinyCA3 results.** The tinyCA3 column and section 4 use the latest results, [STC_EXTENDED_2026-11-30.md](STC_EXTENDED_2026-11-30.md): layout B, DA and 5-HT released for 10 min at encoding, synthesis trigger with τ_G = 30 min, four replay epochs at 0.5, 1.5, 3 and 6 h, 5 seeds.

## 2. Summary

**Table 0.** The five models and tinyCA3 at a glance. ✅ marks a feature the model has, 🟧 **None** one it lacks, 🟥 a point or abstract neuron. Processes of the 23 are counted with the rules of the [literature grades report](plasticity_literature_grades_2026-12-07.md) (a generic signed rule counts as U3 and D4a, a slow consolidated weight as U6, decay of an unconsolidated weight as D8), and coloured on the bio-plausibility scale: 🟥 0–1, 🟧 2–3, 🟨 4–6, 🟩 7–10. Both are our own assessment. Details are in Table 2.

| Feature | Qian 2025 | Ralambomihanta 2025 | Wu & Maass 2025 | Fuchsberger 2022 | Milstein 2021 | tinyCA3 |
| --- | --- | --- | --- | --- | --- | --- |
| Compartmental neuron with Hodgkin–Huxley channels | 🟥 No: two-compartment rate unit | 🟥 No: artificial units | 🟥 No: binary units | 🟥 No: integrate-and-fire | 🟥 No: rate unit | ✅ |
| Synaptic receptor currents (U1) | 🟧 **None** | 🟧 **None** | 🟧 **None** | 🟧 **None** | 🟧 **None** | ✅ AMPA, NMDA, GABA_A |
| Short-term plasticity (U2, D1) | 🟧 **None** | 🟧 **None** | 🟧 **None** | 🟧 **None** | 🟧 **None** | ✅ Tsodyks–Markram |
| Recurrent network | 🟧 **None**: feedforward | Recurrent only in RL agents | 🟧 **None**: feedforward | 🟧 **None**: feedforward, with readout feedback | 🟧 **None**: feedforward | ✅ CA3 all-to-all, 600 synapses |
| Inhibition | ✅ feedforward and feedback | 🟧 **None** | 🟧 **None** | Lateral inhibition in readout | ✅ global feedback | ✅ 25 basket cells |
| Eligibility trace and its lifetime | Seconds | 0.2–10 s; 2 min (retrograde) | −6 to +4 s window | 10 min | 0.86 s | 1.9 h (tag T̃) |
| Neuromodulator as third factor | 🟧 **None** | 🟧 **None** | 🟧 **None** | ✅ dopamine | 🟧 **None** | ✅ DA and 5-HT |
| Plateau or error as third factor | ✅ plateau | ✅ error, TD error | ✅ plateau | ✅ postsynaptic burst | ✅ plateau | 🟧 **None** |
| Bidirectional (LTP and LTD) | ✅ | ✅ | ✅ | ✅ | ✅ | ✅ |
| Protein synthesis or PRPs | 🟧 **None** | 🟧 **None** | 🟧 **None** | In the experiment only | 🟧 **None** | ✅ PRP pool per cell |
| Late phase or consolidation | ✅ cascade, 1 to 1,024 days | 🟧 **None** | 🟧 **None** | 🟧 **None** | 🟧 **None** | ✅ capture z, no decay |
| Replay or reactivation | 🟧 **None** | 🟧 **None** | 🟧 **None** | Bursts stand for reactivation | 🟧 **None** | ✅ SWR-triggered, 80 events |
| Fitted to data | ✅ own in vivo imaging | ML benchmarks only | Qualitative | ✅ own slice and in vivo data | ✅ 26 in vivo inductions | 🟧 **None** |
| Time simulated | 8 days of laps | Training steps | No biological time | Trials of 2–2.5 s | Induction laps | 8 h |
| Public code | On request | ✅ | ✅ | ✅ | ✅ | ✅ |
| Processes of the 23 | 🟨 4: U3, U6, D4a, D8 | 🟧 2: U3, D4a | 🟧 2: U3, D4a | 🟧 2: U3, D4a | 🟧 2: U3, D4a | 🟩 10: U1–U7, D1, D4a, D8 |
| Bio-plausibility level | 🟧 2 | 🟥 0 | 🟥 0 | 🟥 1 | 🟧 2 | 🟨 4 |

**Table 1.** The eligibility trace in each model, from shortest to longest.

| Model | What sets the trace | Lifetime of the trace | What converts it | Conversion to a lasting weight |
| --- | --- | --- | --- | --- |
| Milstein 2021 | Presynaptic activity alone | τ_E = 0.86 ± 0.11 s (fitted) | Dendritic plateau (instructive signal, τ_I = 0.54 s) | Immediate; no late phase |
| Wu & Maass 2025 | Presynaptic input | Window from −6 to +4 s around plateau onset | Stochastic plateau (p = 0.005 per item) | Immediate binary flip |
| Ralambomihanta 2025 | Pre- and postsynaptic activity | Cascade of n stages; peaks at T = 0.2–10 s, or about 2 min per layer for retrograde signals | Delayed error or TD error | Immediate gradient step |
| Qian 2025 | Presynaptic activity (after Milstein 2021) | Seconds (Milstein form) | Plateau, with EC3 input as target | Cascade of 11 hidden states, time scales 2^k × 24 h |
| Fuchsberger 2022 | Pre-post coincidence (post-before-pre, Δt = −20 ms), NMDAR-dependent | τ_e = 10 min | Dopamine **and** a postsynaptic burst | Protein synthesis-dependent LTP via cAMP–PKA (experiment); immediate step in the model |
| **tinyCA3** | Calcium from coincident pre- and postsynaptic spikes (two thresholds) | Tag T̃ relaxes with τ ≈ 1.9 h | DA or 5-HT, through PRP synthesis in the postsynaptic cell | Capture z (τ_z = 60 min), which does not decay |

**Main conclusions.**

1. **tinyCA3 is an eligibility-trace model at the slowest end.** Its trace lasts about 1.9 h, about 11 times longer than the longest trace among the five (10 min, Fuchsberger 2022) and about 8,000 times longer than the BTSP trace (Milstein 2021). It has no trace on the seconds scale.
2. **Only tinyCA3 and Fuchsberger 2022 tie the third factor to a neuromodulator and to protein synthesis.** In the three BTSP models the third factor is a dendritic plateau, and in Ralambomihanta 2025 it is an error signal.
3. **Fuchsberger 2022 is the closest to tinyCA3 and points to its main open problem.** There, SWR-like bursts in the presence of dopamine potentiate synapses primed 10 min earlier. In tinyCA3, replay only depresses: calcium in replay never exceeds 2.04, below the potentiation threshold θ_p = 3.
4. **tinyCA3 is the only one of the six with compartmental Hodgkin–Huxley cells, a recurrent network, short-term plasticity, replay and an 8-hour time course in one model.** The five use rate units, binary units, integrate-and-fire cells or artificial networks.
5. **The five have what tinyCA3 lacks:** fits to in vivo data (Milstein 2021, Qian 2025), a seconds-scale trace (all three BTSP models), consolidation over days (Qian 2025), and capacity theory (Wu & Maass 2025).

## 3. The five models against tinyCA3

**Table 2.** Eligibility-trace models against tinyCA3. 🟧 **None** marks a feature the model lacks; 🟥 marks a point or abstract neuron. The bio-plausibility level uses the scale of the [literature grades report](plasticity_literature_grades_2026-12-07.md) (🟥 0–1, 🟧 2–3, 🟨 4–6, 🟩 7–10); for the five models it is our own assessment, not part of that report's counts. The table is wider than the page: scroll it sideways.

| &nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp; | [Qian 2025](https://doi.org/10.1101/2025.11.24.690297) (preprint)<br>&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp; | [Ralambomihanta 2025](https://arxiv.org/abs/2506.14598) (preprint)<br>&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp; | [Wu & Maass 2025](https://pubmed.ncbi.nlm.nih.gov/39747916/)<br>&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp; | [Fuchsberger 2022](https://pubmed.ncbi.nlm.nih.gov/36226826/)<br>&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp; | [Milstein 2021](https://pubmed.ncbi.nlm.nih.gov/34882093/)<br>&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp; | tinyCA3<br>&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp; |
| --- | --- | --- | --- | --- | --- | --- |
| Question | How earlier place-field memory biases new learning and generalization across environments | How a cascade of slow synaptic states can bridge delays between activity and a learning signal | Whether a simple BTSP rule gives content-addressable memory with binary synapses and one-shot learning | How SWR-like reactivation and dopamine turn a silent trace into LTP minutes later | How BTSP rapidly and bidirectionally reshapes CA1 place fields | Tag and capture with neuromodulation and replay in a CA3 recurrent network |
| Region and synapse | CA3 → CA1, with EC layer III as the target signal | 🟧 **None**: no region; cerebellum and striatum named as examples | CA3 → CA1 | CA3 → CA1 (Schaffer collateral), mouse slices; model generic | CA3 → CA1 | CA3 recurrent collaterals (600 synapses) |
| Neuron | 🟥 Two-compartment rate unit (rectified linear); stochastic all-or-none plateaus | 🟥 Artificial units (ReLU) in MLPs and CNNs | 🟥 McCulloch–Pitts binary threshold units | 🟥 Leaky integrate-and-fire | 🟥 Rate unit: Vm is a weighted sum of CA3 rates | Pyramidal cell with soma, dendrite and axon, Bezaire Hodgkin–Huxley channels; Bezaire basket cells |
| Network | 2,500 CA1, 200 CA3, 2,000 EC3 units; feedforward and feedback inhibition | MLP (512–512–10), CNN, actor–critic | 25,000 CA3 inputs → 39,000 CA1 units, feedforward, connection probability 0.6 | 10 input, 10 output, 10 instructive and 10 readout neurons | One cell with 200 CA3 inputs; network of 500 CA1 cells with global feedback inhibition | 72 cells: 25 pyramidal, 25 basket, EC and DG inputs, 10 SWR trigger cells; CA3 → EC → DG → CA3 loop |
| Release, short-term plasticity | 🟧 **None** | 🟧 **None** | 🟧 **None** | 🟧 **None** | 🟧 **None** | Tsodyks–Markram on every synapse |
| What sets the trace | Presynaptic activity | Pre- and postsynaptic activity | Presynaptic input inside the plateau window | Pre and post traces; NMDAR-dependent in the experiment | Presynaptic firing rate | Calcium: a presynaptic spike adds 1.0, a postsynaptic spike 0.28, decay about 50 ms |
| Trace equation and time constant | Milstein form, seconds; plateau 300 ms | ḣᵏ = −α hᵏ + hᵏ⁻¹, n = 1–10 stages, α = (n−1)/T so the kernel peaks at T | No trace variable: a fixed window from −6 to +4 s around plateau onset; LTP from about −3 to +2 s, LTD outside | e from pre and post traces, τ_e = 10 min (set from the 10-min protocol) | Low-pass of presynaptic rate, τ_E = 0.86 ± 0.11 s; instructive signal τ_I = 0.54 ± 0.10 s | Tag T̃: up above θ_p = 3, down between θ_d = 1.2 and θ_p, relaxes with τ_h/k = 688 s/0.1 ≈ 1.9 h |
| Third factor | Plateau potential; its probability rises with EC3 input and falls with inhibition | Delayed error δ, or TD error in RL | Plateau with probability 0.005 per item | Dopamine (d = 0 or 1) together with a postsynaptic burst | Dendritic plateau, broadcast to all synapses | DA (X cells) or 5-HT (+ cells), 10 min at encoding, switch on a synthesis trigger G (τ_G = 30 min) |
| Weight rule | Milstein rule, bidirectional, bounded by w_max | Δw ∝ −δ·h^CET (gradient step, AdamW) | w ∈ {0, 1}; inside the window w flips with probability 0.5 | Potentiation ∝ e·d·b; without DA or burst, depression ∝ e (rate α_LTP/500) | Two-state kinetics: W = W_max·A, rates k± q±(ET·IS); k+ = 2.27/s, k− = 0.33/s, W_max = 4.02; weight-dependent | W = 1 + T̃ + z; τ_z dz/dt = P·[(1 − z)H(T̃ − 0.2) − (z + 0.5)H(−T̃ − 0.2)] |
| Bidirectional | Yes | Yes (sign of the error) | Yes (flip) | Yes | Yes: weak inputs potentiate, strong inputs depress | Yes: tag and z both signed |
| Late phase, consolidation | Cascade of 11 hidden states, time scales C(k) = 2^k × 24 h | 🟧 **None** | 🟧 **None** | Protein synthesis-dependent in the experiment; 🟧 **None** in the model | 🟧 **None** | PRP pool per cell; capture into z, which does not decay |
| Neuromodulation | 🟧 **None** | 🟧 **None**; neuromodulators named only as possible carriers | 🟧 **None** | Dopamine | 🟧 **None** | DA and 5-HT gate PRP synthesis |
| Replay, sleep | 🟧 **None** | 🟧 **None** | 🟧 **None** | Postsynaptic bursts stand for SWR reactivation | 🟧 **None** | SWR-triggered replay, 4 epochs of 20 events |
| Time simulated | 8 days of 50 laps of 10 s | Training steps of 200–300 ms; delays 0.2–10 s, retrograde 2 min per layer | No biological time; up to 30,000 one-shot items | Trials of 2–2.5 s, 100 trials | Induction laps | 8 h in real time |
| Validation | Own two-photon CA1 imaging in mice (6 + 9 mice), new versus familiar environment | MNIST, CIFAR-10, CartPole, LunarLander, MinAtar | BTSP window and place-field data (qualitative); capacity theory | Own slice experiments and in vivo calcium imaging in a reward task | Fitted to 26 inductions in 24 CA1 place cells | Numpy reference of the STC equations; pilot runs over 5 seeds |
| Processes of the 23 (our assessment) | 🟨 4: U3, U6, D4a, D8 | 🟧 2: U3, D4a | 🟧 2: U3, D4a | 🟧 2: U3, D4a | 🟧 2: U3, D4a | 🟩 10: U1–U7, D1, D4a, D8 |
| Bio-plausibility level (our assessment) | 🟧 2 | 🟥 0 | 🟥 0 | 🟥 1 | 🟧 2 | 🟨 4 |
| Code | On request | [github.com/avecplezir/CET](https://github.com/avecplezir/CET) | [github.com/yjwu17/simpleBTSP](https://github.com/yjwu17/simpleBTSP) | [github.com/przemyslawj/dCA1-reactivations](https://github.com/przemyslawj/dCA1-reactivations) | [github.com/neurosutras/BTSP](https://github.com/neurosutras/BTSP) | [github.com/max-talanov/tinyCA3](https://github.com/max-talanov/tinyCA3) |

**Table 2b.** Time scales of the trace and of consolidation in each model.

| Scale | Models |
| --- | --- |
| Hundreds of milliseconds to seconds | Milstein 2021, Wu & Maass 2025, Qian 2025 (trace); Ralambomihanta 2025 (behavioural delays) |
| Minutes | Fuchsberger 2022 (trace, 10 min); Ralambomihanta 2025 (retrograde delays, 2 min per layer) |
| Hours | tinyCA3 (tag, 1.9 h; capture, 60 min; synthesis trigger, 30 min) |
| Days | Qian 2025 (consolidation cascade, 1 to 2^10 days) |

## 4. tinyCA3 results read as an eligibility-trace model

The results of [STC_EXTENDED_2026-11-30.md](STC_EXTENDED_2026-11-30.md), in the terms of Table 1:

**Table 3.** The tinyCA3 trace and its conversion (seed 1 unless stated; 5 seeds where marked).

| Step | Eligibility-trace term | tinyCA3 result |
| --- | --- | --- |
| Encoding | Trace set by coincident activity | Tags T̃ = 0.63 (X, +) and 0.55 (X→+, +→X) after three 100-ms presentations; W = 1.63, 1.55 and 1.45 (=, ‖) |
| 0–30 min | Trace decays, third factor arrives | T̃ falls to 0.49; DA and 5-HT switch on the trigger G (0.93) and the PRPs (P = 0.65); z = 0.10 at 30 min |
| 30 min–1.7 h | Conversion | z = 0.31 at 1 h; capture stops at z = 0.49–0.51 when T̃ falls below the threshold 0.2 at about 1.7 h |
| Without the third factor | Trace alone | Unmodulated classes (= and ‖): W returns to 1.006 at 8 h (5 seeds) |
| Third factor blocked (PRP block) | Trace without conversion | T̃ = 0.06 at 4 h, 0.00 at 8 h; W at 8 h = 1.004–1.007 (5 seeds) |
| Full model at 8 h | Lasting change | W = 1.53–1.55 in the modulated classes (5 seeds); +0.53–0.55 from tagging and capture |
| Replay | Reactivation | Every replay event lowers W, by up to 0.097 over an epoch (+, epoch 1); replay costs 0.035–0.05 of W at 8 h (5 seeds); calcium in replay never exceeds 2.04 |

**What this shows in eligibility-trace terms.**

- **The window between trace and third factor is about 1.7 h.** Conversion lasts as long as |T̃| > 0.2. In Fuchsberger 2022 dopamine converts a trace that is 10 min old; in tinyCA3 it would convert one up to about 1.7 h old. This window has not been measured directly in tinyCA3: the third factor always arrives at encoding.
- **The trace keeps its sign through conversion.** A positive tag is captured as LTP and a negative one as LTD, as in Lehr et al. 2022. In Fuchsberger 2022 the conversion changes the sign: a trace primed by t-LTD becomes LTP when dopamine and a burst arrive.
- **Reactivation does not convert in tinyCA3.** In Fuchsberger 2022 reactivation bursts with dopamine are the converting signal. In tinyCA3, replay only depresses the trace: one or two spikes per cell within about 30 ms do not reach θ_p.

## 5. What each model offers tinyCA3

- **Fuchsberger 2022: a rule for replay with dopamine.** The main open problem in tinyCA3 is that replay can only depress ([the replay report](REPLAY_DEPRESSION_2026-11-27.md)). Fuchsberger 2022 measured the opposite in CA1 slices: bursts with dopamine, 10 min after priming, give input-specific LTP that needs protein synthesis and cAMP–PKA. A version for tinyCA3 would let replay bursts potentiate tagged synapses when DA is present (the existing `--replay-da` mode) and depress them otherwise. Its data (τ_e = 10 min, Δt = −20 ms priming, 24–26 °C, juvenile mice) would be the first test.
- **Milstein 2021 and Qian 2025: a seconds-scale trace and in vivo fits.** BTSP is the best-fitted eligibility-trace rule in the hippocampus, with nine fitted parameters for 26 inductions. tinyCA3 has no trace on this scale: its calcium decays within about 50 ms and its tag over hours. Wu & Maass 2025 say their rule is mathematically equivalent to a published CA3 rule, which would make BTSP relevant to the recurrent synapses of tinyCA3 too; we have not checked that source.
- **Qian 2025: consolidation that decays.** In tinyCA3, z does not decay once captured. Qian 2025 stores weights in a cascade of 11 states with time scales from 1 to 1,024 days. A shorter cascade would give tinyCA3 forgetting over days.
- **Ralambomihanta 2025: cascades shift the peak of the trace.** A chain of n leaky stages delays the peak of the trace to T = (n−1)/α. tinyCA3 already has a chain (tag → trigger G → PRP pool P → capture z), so its peak of capture (about 1.5–1.7 h) can be read the same way.
- **Wu & Maass 2025: capacity.** Their theory gives the number of items a BTSP network stores. tinyCA3, with 25 pyramidal cells and four patterns, has no such measure.
- **Jain et al. 2024 (experiment, not in Table 2): a slow instructive signal.** Dendritic CaMKII activation 20–40 s after BTSP induction, not specific to the synapse, is needed for potentiation; CaMKII is not the trace itself. This supports a cell-wide signal (like the PRP pool per cell in tinyCA3) that is separate from the synapse-specific trace.

**What tinyCA3 has that the five lack.**

- **Cells with ion channels.** All five use rate, binary, integrate-and-fire or artificial units.
- **A recurrent network with inhibition, short-term plasticity and replay.** None of the five has short-term plasticity or replay; only Fuchsberger 2022 stands in for reactivation with bursts.
- **Two neuromodulators.** DA and 5-HT open the same PRP synthesis; Fuchsberger 2022 has dopamine only, the others none.
- **Hours in real time.** The five run for seconds of trials or for laps; only Qian 2025 runs longer (8 days), with rate units.

## 6. Proposed next steps

1. **Measure the eligibility window of tinyCA3.** Release DA at a delay after encoding (1 s, 10 min, 30 min, 1 h, 2 h) and record z at 8 h. This is the protocol of Fuchsberger 2022 and Brzosko et al. 2015 and gives a curve that can be compared with them. `run_pilot.py` has no delay option yet.
2. **Test a Fuchsberger-type conversion in replay.** With DA during replay, let postsynaptic bursts move tagged synapses up, and compare the replay share and W at 8 h with the present rule.
3. **Add a seconds-scale trace on P1** (Milstein form, τ_E ≈ 0.9 s), with the plateau or the SWR burst as the instructive signal, and check whether it changes encoding.
4. **Let z decay through a short cascade** (Qian 2025), to test forgetting over days.

## 7. Limits

- The selection is ours: the five most recent articles we found with a model and an explicit eligibility trace, from searches on 17 December 2026. A systematic search may find others.
- Two of the five are preprints and not peer-reviewed (Qian 2025, Ralambomihanta 2025).
- **Full-text coverage.** Fuchsberger 2022 and Manara 2025 were read in full (Europe PMC and NCBI). Milstein 2021 was read in its bioRxiv version (v2), whose equations are images; its parameter values are quoted from the text. Wu & Maass 2025 and Ralambomihanta 2025 were read in part verbatim and in part through a summary of the rest. For Qian 2025 the Methods were read only through a summary, so its network sizes and cascade parameters should be checked against the PDF.
- The process counts of the five models (Tables 0 and 2) follow the counting rules of the literature grades report but are our own assessment. The Qian 2025 count assumes that its cascade both holds a consolidated weight (U6) and lets an unconsolidated one decay (D8); this rests on a summary of its Methods.
- The bio-plausibility levels of the five models are our own assessment on the scale of the literature grades report; they are not added to its tables or counts.
- tinyCA3 numbers are from seed 1 unless the table says 5 seeds.

## 8. Sources

**The five models.**

- Qian FK, Li G, Lipshutz D, Romani S, Magee JC (2025). Memory traces bias new learning for hippocampal generalization. *bioRxiv* 2025.11.24.690297; preprint. [doi:10.1101/2025.11.24.690297](https://doi.org/10.1101/2025.11.24.690297)
- Ralambomihanta TR, Anokhin I, Pogodin R, Kahou SE, Cornford J, Richards BA (2025). Learning from the past with cascading eligibility traces. *arXiv* 2506.14598; preprint. [arXiv:2506.14598](https://arxiv.org/abs/2506.14598)
- Wu Y, Maass W (2025). A simple model for behavioral time scale synaptic plasticity (BTSP) provides content addressable memory with binary synapses and one-shot learning. *Nat Commun* 16:342. [doi:10.1038/s41467-024-55563-6](https://doi.org/10.1038/s41467-024-55563-6), [PMID 39747916](https://pubmed.ncbi.nlm.nih.gov/39747916/); Author Correction, *Nat Commun* 16:1150 (not checked).
- Fuchsberger T, Clopath C, Jarzebowski P, Brzosko Z, Wang H, Paulsen O (2022). Postsynaptic burst reactivation of hippocampal neurons enables associative plasticity of temporally discontiguous inputs. *eLife* 11:e81071. [PMID 36226826](https://pubmed.ncbi.nlm.nih.gov/36226826/)
- Milstein AD, Li Y, Bittner KC, Grienberger C, Soltesz I, Magee JC, Romani S (2021). Bidirectional synaptic plasticity rapidly modifies hippocampal representations. *eLife* 10:e73046. [PMID 34882093](https://pubmed.ncbi.nlm.nih.gov/34882093/)

**Considered and not included.**

- Jain A, Nakahata Y, …, Furukawa H, Yasuda R (2024). Dendritic, delayed, stochastic CaMKII activation in behavioural time scale plasticity. *Nature*; experimental, read in its bioRxiv version. [doi:10.1038/s41586-024-08021-8](https://doi.org/10.1038/s41586-024-08021-8)
- Manara E, Mele A, Migliore M (2025). In silico investigation of the puzzling dopamine effects on excitability and synaptic plasticity in hippocampal CA1 pyramidal neurons. *Sci Rep* 15:32822. [PMID 40998967](https://pubmed.ncbi.nlm.nih.gov/40998967/)

**Reviews.**

- Gerstner W, Lehmann M, Liakoni V, Corneil D, Brea J (2018). Eligibility traces and plasticity on behavioral time scales: experimental support of neoHebbian three-factor learning rules. *Front Neural Circuits* 12:53. [arXiv:1801.05219](https://arxiv.org/abs/1801.05219)
- Shouval HZ, Kirkwood A (2025). Eligibility traces as a synaptic substrate for learning. *Curr Opin Neurobiol*; abstract only. [ScienceDirect](https://www.sciencedirect.com/science/article/abs/pii/S0959438825000091)

**tinyCA3.**

- [STC_EXTENDED_2026-11-30.md](STC_EXTENDED_2026-11-30.md): latest results used here.
- [REPLAY_DEPRESSION_2026-11-27.md](REPLAY_DEPRESSION_2026-11-27.md): why replay only depresses.
- [stc_replay_algorithm_tinyCA3.md](../docs/stc_replay_algorithm_tinyCA3.md): the STC equations (after Luboeinski & Tetzlaff 2021 and Lehr et al. 2022).

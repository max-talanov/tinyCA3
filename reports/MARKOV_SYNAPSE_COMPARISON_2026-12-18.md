# tinyCA3 against the stochastic Markov synapse of Rodrigues et al. 2023

Dec 18, 2026 · Max Talanov

## What is compared

[Rodrigues, Tigaret, Marie, O'Donnell & Veltz 2023](https://pubmed.ncbi.nlm.nih.gov/37589251/) (*eLife* 12:e80152) model one CA3→CA1 spine. Vesicle release, AMPA receptors, NMDA receptors (GluN2A and GluN2B), R-, T- and L-type calcium channels and GABA_A receptors are stochastic Markov chains. Spine calcium drives CaM, CaMKII and calcineurin (CaN). The outcome comes from a geometric readout: polygons in the CaN–CaMKII plane mark an LTP region and an LTD region. The time spent in each region sets the rates of a three-state plasticity Markov chain (NC, LTP, LTD) with 100 processes, each worth 1 % of weight. LTP transitions are fast and LTD transitions slow. One parameter set reproduces nine slice experiments, across temperature, age, and external Ca²⁺ and Mg²⁺. The model stops at induction (30–60 min of early phase).

The [model comparison report](plasticity_model_comparison_2026-12-17.md) already compares the two models' structure. This report compares their **results**. tinyCA3's synapse rule (`neuron/TMExp2SynNMDA_STC.mod`, the calcium rule of [Luboeinski & Tetzlaff 2021](https://doi.org/10.1038/s42003-021-01778-y)) was run on the protocols that Rodrigues et al. simulate. The outcome is the early weight change Tt at the end of the protocol, in % of w0. Rodrigues et al. read their Markov chain at the same point, also in %.

Method: [`markov_protocols.py`](../markov_protocols.py). The rule is integrated exactly between spikes. This agrees with the forward-Euler reference `reference/stc_numpy.py` to 1e-5. Two calcium settings were run:

- **network**: c_pre = 1.0, c_post = 0.2758. These are the values the running network uses (`circuit.CircuitParams`), so they are the main result.
- **mod default**: c_pre = 0.6, c_post = 0.1655, the values in the mod file.

Both use τ_c = 48.8 ms, θ_d = 1.2 and θ_p = 3.

Outputs: [`results/markov_compare/network/`](../results/markov_compare/network/) and [`results/markov_compare/mod_default/`](../results/markov_compare/mod_default/), each with a `summary.txt` and a `fig_markov_protocols.png`.

Caveats:

- What is tested is the synapse rule alone. The protocol spike trains are imposed, as in a slice. The HH cells and the network are not involved.
- tinyCA3 has no temperature, age, [Ca²⁺]ₒ or [Mg²⁺]ₒ. Only the direction and rough size of each experimental outcome can be compared, not the experimental conditions.
- The interval inside a postsynaptic doublet is not given in the text we have, so it is assumed to be 10 ms. The seventh Tigaret protocol in Rodrigues Fig. 3g is not named in the text, so it is left out.
- In Dudek & Bear the postsynaptic spikes were not controlled. Two cases were therefore run: presynaptic spikes only, and each presynaptic spike followed 10 ms later by a backpropagating action potential (BaP).

![tinyCA3 rule on the Rodrigues protocols](../results/markov_compare/network/fig_markov_protocols.png)

## Results, protocol by protocol (network calcium values)

**Table 1.** Tigaret et al. 2016 protocols: adult rats, 35 °C, 2.5 mM Ca²⁺ (Rodrigues Fig. 2–3). ✅ = same direction as the experiment.

| Protocol | Pairings | Experiment | Rodrigues 2023 | tinyCA3, network | tinyCA3, mod default |
| --- | --- | --- | --- | --- | --- |
| 1Pre1Post10 | 300 at 5 Hz | NC | NC ✅ (trajectory overshoots the LTP region) | −24 % ❌ | 0 ✅ |
| 1Pre2Post10 | 300 at 5 Hz | LTP | LTP ✅ | −81 % ❌ | 0 ❌ |
| 1Pre2Post50 | 300 at 5 Hz | LTP | LTP ✅ | 0 ❌ | 0 ❌ |
| 2Post1Pre50 | 300 at 5 Hz | NC | NC ✅ | 0 ✅ | 0 ✅ |
| 2Pre10 | 300 at 5 Hz | NC | NC ✅ | −94 % ❌ | 0 ✅ |
| 2Pre50 | 900 at 3 Hz | LTD | LTD ✅ | −91 % ✅ | 0 ❌ |
| **Matches** | | | **all** | **2 / 6** | **3 / 6** (all three by staying silent) |

**Table 2.** The other experiments and predictions.

| Experiment | Rodrigues 2023 (with data where fitted) | tinyCA3, network values |
| --- | --- | --- |
| Dudek & Bear 1992: 900 pulses at 1–50 Hz (Fig. 4e) | BCM curve: LTD at 3 and 5 Hz, about 0 at 1 and 10 Hz, LTP at 50 Hz. LTD needs at least ~300 pulses at 1–3 Hz; the LTP threshold is ~20 Hz whatever the number of pulses (Fig. 4f) | Presynaptic only: 0 from 0.5 to 10 Hz, −100 % from 20 to 50 Hz, LTP only from ~60 Hz (+60 %, then +96 % at ≥ 70 Hz). With a BaP after each spike: −35 % to −40 % at 0.5–3 Hz, −56 % at 5 Hz, −96 % at 10 Hz, −100 % at 20–30 Hz, +79 % at 50 Hz. The curve has a BCM-like shape, but its LTD arm sits at 20–40 Hz, where the data show no change or LTP. |
| Pulse number (Fig. 3h–i) | More pairings make both LTP and LTD larger. An LTD window for anticausal pairings appears after ~500 pairings | The magnitude grows with the number of pairings ✅, but every non-zero value is LTD, inside −25 to +25 ms. No anticausal window appears at any number of pairings, because a BaP doublet 50 ms before a presynaptic spike leaves too little calcium. |
| Inglebert et al. 2020 STDP: 100 causal or 150 anticausal pairings at 0.3 Hz (Fig. 6a–c) | 1.3 mM Ca²⁺: weak LTD at short causal delays. 1.8 mM: LTD over the whole window. 3 mM: bidirectional, with a second LTD window at long causal delays | −5 % at +10 ms and −9 % at +20 ms; 0 everywhere else. This resembles the 1.3 mM result. It cannot change with Ca²⁺, so the 1.8 mM and 3 mM rules are out of reach. |
| Pairing frequency, 1Pre1Post10 (Fig. 6f; Inglebert: LTD at 0.3 Hz turns to LTP at 5–10 Hz) | LTD turns to LTP as frequency rises; at 1.8 mM the transition is near 0.5 Hz | LTD only, and it grows with frequency: −5 % at 0.1–3 Hz, −9 % at 5 Hz, −30 % at 10 Hz. Opposite to the data. |
| Poisson pre and post firing for 10 s (Fig. 7g–h) | LTP only (10 s is too short for LTD). It rises with the presynaptic rate and peaks at a postsynaptic rate of 10 Hz (inverted U) | LTD over most of the plane, deepest at 10–20 Hz presynaptic (−30 % to −67 %). LTP only at 40 Hz presynaptic (+12 % to +43 %), rising monotonically with the postsynaptic rate. Opposite in sign, and no inverted U. |
| Spike-time jitter, σ up to 50 ms (Fig. 7a) | Protocols converge to similar LTP as σ grows; jitter can create LTP from NC protocols | Convergence is reproduced: at σ = 50 ms the four protocols lie between −10 % and −27 %. But they converge on LTD, and jitter turns the two NC protocols 1Pre2Post50 and 2Post1Pre50 into LTD (−25 %), not LTP. |
| Trial-to-trial variability | Large, and needed: deterministic versions give different outcomes (Fig. 3—S1, Fig. 4—S2) | None; the rule is deterministic. |
| Size of the change | Tens of %, like the data | Often saturates at −100 % (Tt = −1, synapse silenced) or about +96 % |
| Temperature, age, Ca²⁺ and Mg²⁺ (Figs. 5–6) | Fitted and predicted: Mg²⁺ slides the BCM threshold, LTD disappears with age through the GluN2B→GluN2A switch, BaP maturation gates LTP | Not represented |

With the mod-default values, the rule never reaches θ_d at any protocol of 20 Hz or below. These protocols then give no change at all: they score as NC whatever the experiment shows. The rule only produces LTD at 30–50 Hz.

## Why the rule behaves this way

The tinyCA3 rule is a threshold on a calcium trace that is the sum of fixed jumps. One pairing adds c_pre + c_post = 1.28, and a doublet pairing 1.55. Both cross θ_d = 1.2 for a few milliseconds. The LTP threshold θ_p = 3 needs several spikes inside about one τ_c (49 ms). At 5 Hz the trace decays to 2 % between pairings, so nothing accumulates, and every slice protocol at 5 Hz or below sits in the depression band or below it. LTP needs input at roughly 50 Hz or more. That is the regime tinyCA3 is built for: its encoding drives cells at about 90 Hz in 100 ms bursts, as in the Luboeinski & Tetzlaff learning protocol, and there the rule potentiates.

Rodrigues et al. show why a single-calcium threshold fails on these data. Their Fig. 2b–d fits the [Graupner & Brunel 2012](https://pubmed.ncbi.nlm.nih.gov/22357758/) calcium rule, the same family as tinyCA3's, to the Tigaret protocols, and it fails there too. Four mechanisms in their model separate protocols that a calcium threshold cannot:

1. **Overshoot.** Too much CaN and CaMKII leaves the LTP region, so the strong 1Pre1Post10 protocol gives no change. In a threshold rule, more calcium only means more LTP.
2. **Duration.** LTD needs a long stay in the LTD region. 2Pre50 for 5 min gives LTD; 2Pre10 for 1 min does not. tinyCA3 has a weaker form of this asymmetry (γ_d = 313 < γ_p = 1646), but 300 pairings already reach −94 %.
3. **Depletion and attenuation.** Vesicle pools deplete and BaPs attenuate over a train. This makes doublet protocols weaker than they look, and gives the inverted U against postsynaptic rate. tinyCA3's Tsodyks–Markram depression acts on the conductance but not on the calcium jump c_pre, so the rule never sees it.
4. **Voltage.** NMDAR calcium depends on Mg²⁺ unblock by the BaP, so its size depends on timing and depolarisation. In tinyCA3 the calcium jump is the same whatever the voltage.

## What each model has that the other lacks

| | Rodrigues 2023 | tinyCA3 |
| --- | --- | --- |
| Induction across slice protocols | Nine experiments with one parameter set | 2 of 6 Tigaret protocols in the right direction; the frequency, STDP and Poisson results disagree in sign over most of the range |
| Source of calcium | Stochastic NMDAR, VGCC and AMPAR depolarisation; BaP attenuation | Fixed jumps per spike |
| Readout | CaN–CaMKII trajectory → three-state Markov chain | Two thresholds on calcium → Tt |
| Noise | Intrinsic, and it changes outcomes | None |
| Experimental conditions | Temperature, age, Ca²⁺, Mg²⁺ | None |
| Time after induction | Up to 30–60 min, early phase only | 8 h: tags, PRPs, capture into z, decay |
| Late phase, neuromodulation, replay | None | DA and 5-HT gate PRP synthesis; SWR replay; sleep downscaling |
| Scale | One spine, two-compartment cell | 72 HH cells, 600 plastic synapses |
| Cost | ~1 min CPU per 1 min of biology for one synapse | Rule is O(1) per spike per synapse |

The two models cover different stages of the same process. Rodrigues 2023 covers induction and stops where tinyCA3's tag-and-capture stage begins. tinyCA3 covers what happens after the tag, but its tag is set by a rule that does not reproduce hippocampal induction data outside high-frequency bursts.

## What follows for tinyCA3

- **Claims.** tinyCA3's results hold for burst-like encoding at about 50–100 Hz, the regime the rule was calibrated in. They should not be read as predictions for low-frequency, STDP or Poisson induction: in those regimes this comparison shows the rule gives the wrong sign.
- **Replay.** The replay results rely on the rule's depression band ([REPLAY_DEPRESSION_2026-11-27.md](REPLAY_DEPRESSION_2026-11-27.md)). This comparison shows that the band covers sparse, moderate-rate firing that gives LTP or no change in Rodrigues 2023 (Poisson, 10 s). Whether replay depresses is therefore a property of this rule, not a result that a CA3→CA1-validated model would necessarily give.
- **Shortest step to agreement.** Keep the tag, PRP and capture stages. Replace the input to Tt: take calcium from the NMDA current already in `TMExp2SynNMDA_STC.mod` (voltage-dependent through Mg²⁺ block), let Tsodyks–Markram depletion scale it, and add an upper bound or overshoot band to θ_p. The Tigaret and Dudek & Bear protocols in `markov_protocols.py` can then serve as a regression test.
- **Full step.** Replace the rule with a lumped CaMKII–CaN pair and a readout fitted to the same protocols. Rodrigues et al. expect their readout could be written as Hill-function rates, which would be deterministic and cheap enough for 600 synapses over 8 h. Their code is public: [github.com/rveltz/SynapseElife](https://github.com/rveltz/SynapseElife).

## Sources

- Rodrigues YE, Tigaret CM, Marie H, O'Donnell C, Veltz R (2023) A stochastic model of hippocampal synaptic plasticity with geometrical readout of enzyme dynamics. *eLife* 12:e80152. [PMID 37589251](https://pubmed.ncbi.nlm.nih.gov/37589251/). Full text read (PMC10435238): Results, Figs. 1–7 and supplements, Discussion, Appendix 1—table 1.
- Luboeinski J, Tetzlaff C (2021) *Commun Biol* 4:275. [doi:10.1038/s42003-021-01778-y](https://doi.org/10.1038/s42003-021-01778-y)
- Experimental studies, as cited by Rodrigues et al.: Tigaret et al. 2016; Dudek & Bear 1992, 1993; Inglebert et al. 2020; Mizuno et al. 2001; Meredith et al. 2003; Wittenberg & Wang 2006.

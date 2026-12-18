# tinyCA3 against recent work of Claudia Clopath and Nicolas Brunel (report of 2026-12-18)

Dec 18, 2026 · Max Talanov · Prepared after a conversation with Michele Migliore, who mentioned the articles of "Claudio Cloped" and "Bremail".

## 1. What this report compares

**Authors.** "Claudio Cloped" is read as **Claudia Clopath** (Imperial College London). "Bremail" is read as **Nicolas Brunel** (Duke University and Bocconi University, Milan): Clopath was a postdoc with Brunel and they have published together ([Clopath & Brunel 2013](https://pubmed.ncbi.nlm.nih.gov/23436991/); [Clopath et al. 2014](https://pubmed.ncbi.nlm.nih.gov/24849355/)). The second name is the less certain of the two. The other candidate, **Johanni Brea** (EPFL), is covered in section 6. The names should be confirmed with Michele Migliore.

**Selection.** Articles by either author published from 18 December 2016 on (no more than 10 years before the date of this report) that contain a computational model, or an experiment with a model, bearing on one of tinyCA3's mechanisms: plasticity of CA3 or hippocampal synapses, neuromodulation of plasticity, consolidation and engrams, replay and sequences. Reviews without a model, analyses of recordings and articles outside the hippocampus with no plasticity model are listed in section 7.

**Source.** Google Scholar refused automated access (a CAPTCHA). The list was built from PubMed (author search `Clopath C[au]`, `Brunel N[au]`, `Brea J[au]`, with topic terms) and a web search. Preprints that are not yet in PubMed are therefore missing. The comparison is based on the **abstracts**; numbers from the full texts were not checked and none are quoted.

**tinyCA3.** As in [ELIGIBILITY_TRACE_COMPARISON_2026-12-17.md](ELIGIBILITY_TRACE_COMPARISON_2026-12-17.md): 72 cells (25 pyramidal cells with Bezaire Hodgkin–Huxley channels, 25 basket cells, EC, DG and modulatory sources), 600 CA3 recurrent synapses with Tsodyks–Markram short-term plasticity, the calcium rule of Luboeinski & Tetzlaff 2021 (θ_d = 1.2, θ_p = 3) setting a tag T̃ (τ ≈ 1.9 h), a PRP pool per cell gated by DA (D1/D5) or 5-HT (5-HT7, both cAMP), capture into z with no decay, SWR-triggered replay in four epochs at 0.5, 1.5, 3 and 6 h, and 8 h simulated. Since today, both modulators can reach every pyramidal cell by volume transmission (`--volume`), 5-HT1A acts through GIRK, and 5-HT7 shifts Ih by +5 mV. The open problem: calcium during replay reaches at most 2.04, below θ_p, so replay only depresses.

## 2. Summary

**Table 0.** The eight articles closest to tinyCA3, at a glance. ✅ marks a feature the model has, 🟧 **None** one it lacks, 🟥 a point or abstract neuron. Features are taken from the abstracts.

| Feature | Wert-Carvajal 2022 | Fuchsberger 2022 | Brzosko 2017 / Ang 2021 | Prince 2021 | Tomé 2022 / 2024 | Inglebert 2020 | Gillett 2020 / 2024 | Nicola 2019 | tinyCA3 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Author | Clopath | Clopath | Clopath | Clopath | Clopath | Brunel | Brunel | Clopath | |
| Compartmental HH neuron | 🟥 No: spiking units in a navigation model | 🟥 No: integrate-and-fire | 🟥 No: spiking units in a navigation model | ✅ reconstructed CA3 cells (one level of a model hierarchy) | 🟥 No: spiking network | Experiment, plus a calcium model of the synapse | 🟥 No: rate units (spiking in a check) | 🟥 No: spiking, trained network | ✅ |
| CA3 or hippocampus | Hippocampus (water maze) | CA3 → CA1 | CA3 → CA1 | ✅ CA3 recurrent and mossy fibres | Hippocampus, thalamus, cortex; DG in 2024 | CA3 → CA1 | 🟧 **None**: generic | Hippocampus, septum | ✅ CA3 recurrent |
| Recurrent network | 🟧 **None** | 🟧 **None** | 🟧 **None** | ✅ | ✅ | 🟧 **None** | ✅ | ✅ | ✅ |
| Dopamine | ✅ → LTP | ✅ converts a trace into LTP | ✅ converts depression into potentiation | 🟧 **None** (ACh and NA) | 🟧 **None** | 🟧 **None** | 🟧 **None** | 🟧 **None** | ✅ gates PRPs |
| Serotonin | ✅ → LTD | 🟧 **None** | 🟧 **None** | 🟧 **None** | 🟧 **None** | 🟧 **None** | 🟧 **None** | 🟧 **None** | ✅ 5-HT7 gates PRPs; 5-HT1A via GIRK |
| Other modulators | 🟧 **None** | 🟧 **None** | ✅ ACh → depression | ✅ ACh, NA | 🟧 **None** | 🟧 **None** | 🟧 **None** | Septal inhibition | 🟧 **None** |
| Protein synthesis or late phase | 🟧 **None** | In the experiment only | 🟧 **None** | 🟧 **None** | Slow plasticity time scales | 🟧 **None** | 🟧 **None** | 🟧 **None** | ✅ PRP pool, capture |
| Replay or reactivation | 🟧 **None** | Bursts stand for reactivation | 🟧 **None** | 🟧 **None** | ✅ coupled reactivations | 🟧 **None** | ✅ sequence retrieval | ✅ compressed SWR replay | ✅ SWR-triggered |
| Calcium-based rule | 🟧 **None**: R-STDP | 🟧 **None** | 🟧 **None**: STDP | 🟧 **None** | 🟧 **None** | ✅ | 🟧 **None** | 🟧 **None** | ✅ |
| Fitted to own data | Qualitative | ✅ slices and in vivo imaging | ✅ slices; optogenetics in mice (2021) | ✅ slices | ✅ DG imaging, opto/chemogenetics (2024) | ✅ patch clamp, Ca²⁺ imaging | 🟧 **None** | 🟧 **None** | 🟧 **None** |
| Closeness to tinyCA3 | 🟩 high | 🟩 high | 🟨 medium | 🟩 high | 🟨 medium | 🟩 high | 🟨 medium | 🟨 medium | |

**Main conclusions.**

1. **Wert-Carvajal et al. 2022 assigns 5-HT the opposite sign to tinyCA3.** It proposes that in the hippocampus DA produces overall LTP while 5-HT produces LTD. In tinyCA3 both DA (D1/D5) and 5-HT (5-HT7) raise cAMP and gate PRP synthesis, so 5-HT can only help capture potentiation. The two views can be reconciled in tinyCA3 by receptor: 5-HT1A is Gi-coupled and lowers cAMP, so a 5-HT1A-dominated release should oppose capture rather than help it. This is the most direct point of disagreement and the one to raise with Michele Migliore.
2. **Inglebert et al. 2020 bears directly on tinyCA3's replay problem.** At physiological extracellular Ca²⁺ (1.3–1.8 mM) single pre-post pairs at CA3→CA1 synapses induce no change or depression; plasticity returns only with postsynaptic bursts or high rates. tinyCA3's replay, in which calcium stays below θ_p and only depression results, is therefore consistent with this result rather than a defect, provided tinyCA3's calcium amplitudes are read as physiological. Potentiation during replay would then require bursts, which is what Fuchsberger 2022 uses.
3. **Fuchsberger et al. 2022 remains the closest model** (as in the eligibility-trace report): dopamine plus postsynaptic bursts convert a trace set 10 min earlier into protein synthesis-dependent LTP.
4. **Prince et al. 2021 is the only article here with a CA3 recurrent network and reconstructed CA3 cells**, as in tinyCA3, but it uses ACh and NA, not DA and 5-HT. Its finding that mossy fibre disinhibition enables dendritic depolarization needed for CA3–CA3 plasticity points to a pathway tinyCA3 does not model.
5. **Brunel's recent work is about network storage and sequences, not about consolidation.** Gillett & Brunel 2020 and 2024, and Pereira & Brunel 2018, concern what a learned recurrent network retrieves; they offer tinyCA3 a capacity and sequence-retrieval theory but no late-phase mechanism.
6. **None of the articles has synaptic tagging and capture with a PRP pool.** The last such model by either author is [Clopath et al. 2008](https://pubmed.ncbi.nlm.nih.gov/19112486/), older than 10 years and therefore outside this report (it is graded in the [literature grades report](plasticity_literature_grades_2026-12-07.md)).

## 3. Neuromodulation of hippocampal plasticity (Clopath)

**Table 1.** Neuromodulated plasticity against tinyCA3.

| Article | Modulators and their sign | Rule | Task or test | Compared with tinyCA3 |
| --- | --- | --- | --- | --- |
| [Wert-Carvajal, Reneaux, Tchumatchenko & Clopath 2022](https://pubmed.ncbi.nlm.nih.gov/35417691/), *Cell Rep* 39:110645 | DA → overall LTP (positive valence); 5-HT → LTD (aversive) | Two reward-modulated STDP rules | Morris water maze, reversal learning | Same two modulators, opposite sign for 5-HT. No late phase. tinyCA3 has no behaviour. |
| [Brzosko, Zannone, Schultz, Clopath & Paulsen 2017](https://pubmed.ncbi.nlm.nih.gov/28691903/), *eLife* 6:e27756 | ACh biases STDP to depression; DA applied **after** induction converts it to potentiation | Sequentially neuromodulated STDP | Slices; navigation to changing rewards | Retroactive DA as in tinyCA3, where DA after tagging lets a tag be captured; but on minutes, not hours, and without protein synthesis. |
| [Zannone, Brzosko, Paulsen & Clopath 2018](https://pubmed.ncbi.nlm.nih.gov/29930322/), *Sci Rep* 8:9486 | Same as Brzosko 2017 | Same | Exploration in navigation models | Model-only extension of Brzosko 2017. |
| [Ang, Tang, Hay, Zannone, Paulsen & Clopath 2021](https://pubmed.ncbi.nlm.nih.gov/34111110/), *PLoS Comput Biol* 17:e1009017 | Same as Brzosko 2017 | Same | Optogenetic silencing of cholinergic neurons impairs reversal learning only | Tests a model prediction in vivo; tinyCA3 has no ACh. |
| [Fuchsberger, Clopath, Jarzebowski, Brzosko, Wang & Paulsen 2022](https://pubmed.ncbi.nlm.nih.gov/36226826/), *eLife* 11:e81071 | DA together with postsynaptic bursts | Post-before-pre pairing (Δt = −20 ms) sets an NMDAR-dependent silent trace; cAMP–PKA converts it to protein synthesis-dependent LTP | Slices; reward navigation in mice | Closest model. Compared in detail in the [eligibility-trace report](ELIGIBILITY_TRACE_COMPARISON_2026-12-17.md). |
| [Prince, Bacon, Humphries, Tsaneva-Atanasova, Clopath & Mellor 2021](https://pubmed.ncbi.nlm.nih.gov/34597293/), *PLoS Comput Biol* 17:e1009435 | ACh (and less NA) suppress feed-forward inhibition in the mossy fibre pathway; only ACh changes the CA3 recurrent network | Hierarchy: reconstructed CA3 cells, then a spiking CA3 network | Ensemble formation, storage density | Same region and cell detail. tinyCA3 has no ACh or NA, and the DG → CA3 input has no feed-forward inhibition to suppress. |
| [Cone, Clopath & Shouval 2024](https://pubmed.ncbi.nlm.nih.gov/38997276/), *Nat Commun* 15:5856 | DA as a learned, RPE-like signal (FLEX) | Plastic temporal representations | Dopamine recordings | Explains where the DA signal comes from; tinyCA3 imposes DA as a 10-min pulse. |

## 4. Consolidation, engrams and replay (Clopath)

**Table 2.** Consolidation and replay models against tinyCA3.

| Article | Model | What it shows | Compared with tinyCA3 |
| --- | --- | --- | --- |
| [Tomé, Sadeh & Clopath 2022](https://pubmed.ncbi.nlm.nih.gov/35149680/), *Nat Commun* 13:840 | Hippocampus–thalamus–cortex circuit with coordinated plasticity time scales | Systems consolidation needs coupled reactivations across regions | Already graded in the [literature grades report](plasticity_literature_grades_2026-12-07.md) (10 of 23 processes). Systems, not synaptic, consolidation; tinyCA3 stays inside the hippocampus. |
| [Tomé, Zhang, … Roy & Clopath 2024](https://pubmed.ncbi.nlm.nih.gov/38243089/), *Nat Neurosci* 27:561 | Spiking network, tested in mouse DG with imaging and opto/chemogenetics | Engrams go from unselective to selective during consolidation; **inhibitory plasticity** is required | tinyCA3 has no inhibitory plasticity; its basket cell synapses are fixed. A candidate addition. |
| [Delamare, Tomé & Clopath 2024](https://pubmed.ncbi.nlm.nih.gov/38561228/), *J Neurosci* 44:e0846232024 | Rate-based recurrent network with synaptic plasticity and intrinsic excitability | Excitability biases allocation; engrams of close events overlap | tinyCA3 allocates by pattern, not by excitability. Under volume transmission the 5-HT7 Ih shift (+2 mV at rest) raises excitability in every cell, which this model predicts should change allocation. |
| [Guerreiro & Clopath 2024](https://pubmed.ncbi.nlm.nih.gov/39018188/), *PNAS* 121:e2403648121 | HPC–PFC network, awake encoding then sleep consolidation | PFC gates hippocampal encoding of congruent events through long-range inhibition | Outside tinyCA3's scope (no PFC). |
| [Nicola & Clopath 2019](https://pubmed.ncbi.nlm.nih.gov/31235906/), *Nat Neurosci* 22:1168 | Trained recurrent spiking network with interneuron diversity and septal input | Theta sequences, compressed forward and reverse SWR replay, ripple clusters | Replay generated by interneurons; tinyCA3 triggers replay by a cue. Its SWR compression is what tinyCA3's replay lacks. |
| [Bono, Zannone, Pedrosa & Clopath 2023](https://pubmed.ncbi.nlm.nih.gov/36927625/), *eLife* 12:e80671 | Spiking network learning a successor representation (TD-λ) | Replays help learning and find shortcuts | Replay as a learning signal; in tinyCA3 replay changes weights only by depression. |
| [Maes, Barahona & Clopath 2020](https://pubmed.ncbi.nlm.nih.gov/31961853/), *PLoS Comput Biol* 16:e1007606 | Recurrent E–I spiking network that discretizes time, with a Hebbian read-out | Learned sequences replay during spontaneous activity | Sequence replay without neuromodulation. |
| [Asabuki & Clopath 2025](https://pubmed.ncbi.nlm.nih.gov/40497329/), *eLife* 13:RP95243 | Recurrent spiking network with prediction-based excitatory and balancing inhibitory plasticity | Spontaneous reactivation follows the transition statistics of evoked activity | Replay statistics are learned; tinyCA3 replays fixed patterns. |
| [Albesa-González & Clopath 2024](https://pubmed.ncbi.nlm.nih.gov/38743789/), *PLoS Comput Biol* 20:e1012110 | Filopodia (additive STDP) consolidate into spines (multiplicative STDP) | Protects old memories, performs synaptic consolidation | A structural alternative to PRP capture: consolidation as a change of synapse type. |

## 5. Plasticity rules and network storage (Brunel)

**Table 3.** Brunel's recent work against tinyCA3.

| Article | Model or experiment | What it shows | Compared with tinyCA3 |
| --- | --- | --- | --- |
| [Inglebert, Aljadeff, Brunel & Debanne 2020](https://pubmed.ncbi.nlm.nih.gov/33328274/), *PNAS* 117:33639 | Patch clamp and Ca²⁺ imaging at CA3→CA1 synapses, with a calcium-based model | At 1.3 and 1.5 mM [Ca²⁺]ₒ single pre-post pairs induce no change; at 1.8 mM, depression. Postsynaptic bursts or high rates restore plasticity | tinyCA3's calcium rule (θ_d = 1.2, θ_p = 3) has no [Ca²⁺]ₒ. The [Markov synapse comparison](MARKOV_SYNAPSE_COMPARISON_2026-12-18.md) notes the same gap. These data could calibrate c_pre and c_post. |
| [Gillett, Pereira & Brunel 2020](https://pubmed.ncbi.nlm.nih.gov/33177232/), *PNAS* 117:29948 | Sparse recurrent rate networks (and spiking E–I) with temporally asymmetric Hebbian rules; mean-field theory | Sequence retrieval, storage capacity; sequences stay decodable but labile under continued plasticity | A capacity theory for sequences in a recurrent network; tinyCA3 stores patterns, not sequences. |
| [Gillett & Brunel 2024](https://pubmed.ncbi.nlm.nih.gov/39197099/), *eLife* 12:RP88805 | Networks where neurons differ in the temporal symmetry of their rule | Symmetric-rule neurons brake retrieval, asymmetric ones speed it; input sets the speed | Relevant if tinyCA3's replay is to run at a controlled speed. |
| [Pereira & Brunel 2018](https://pubmed.ncbi.nlm.nih.gov/29909997/), *Neuron* 99:227 | Recurrent network with learning rules inferred from IT recordings | Graded, lognormal retrieval states; rules near optimal capacity | Method to infer a rule from in vivo data; tinyCA3's rule is not fitted. |
| [Pereira & Brunel 2020](https://pubmed.ncbi.nlm.nih.gov/32009924/), *Front Comput Neurosci* 13:97 | Rate model with temporally asymmetric Hebbian rule plus homeostatic plasticity | Persistent or sequential activity depending on input speed; homeostasis is needed for stability | tinyCA3 has no homeostatic plasticity; over 8 h with z not decaying this may become relevant. |
| [Mohan, Pereira-Obilinovic, Srednyak, Brunel & Freedman 2026](https://pubmed.ncbi.nlm.nih.gov/42401574/), *Nat Commun* 17:8305 | Macaque IT recordings and recurrent networks with inferred rules | Fast intrinsic plasticity within a session, slow synaptic plasticity across days | Two time scales, as in tinyCA3's early and late phases, but the fast one is intrinsic. |
| [Benedetti, Brunel, Marinari & Pereira-Obilinovic 2026](https://pubmed.ncbi.nlm.nih.gov/42705269/), *Phys Rev Lett* 137:088401 | Attractor network with a data-inferred rule | Spurious overlaps lower mean input and raise capacity | Theory only; low relevance. |

## 6. If "Bremail" meant Johanni Brea

| Article | What it shows | Compared with tinyCA3 |
| --- | --- | --- |
| [Iatropoulos, Gerstner & Brea 2025](https://pubmed.ncbi.nlm.nih.gov/41171850/), *PNAS* 122:e2422602122 | Self-supervised consolidation with replay and two-factor synapses; explains homeostatic scaling, pruning and strengthening of weak memories | Already graded in the literature grades report. Replay consolidates there; in tinyCA3 it only depresses. |
| [Brea, Modirshanechi, Iatropoulos & Gerstner 2026](https://pubmed.ncbi.nlm.nih.gov/42520083/), *PLoS Comput Biol* 22:e1014575 | Hebbian, pruning and systems-consolidation mechanisms for remembering *when* an event happened | Low relevance. |
| [Brea, Clayton & Gerstner 2023](https://pubmed.ncbi.nlm.nih.gov/37221167/), *Nat Commun* 14:2979 | Associative memory with a consolidation mechanism explains 28 food-caching experiments | Behavioural; low relevance. |

## 7. Not included, and why

- Older than 10 years: [Clopath et al. 2008](https://pubmed.ncbi.nlm.nih.gov/19112486/), [Clopath 2012](https://pubmed.ncbi.nlm.nih.gov/23730356/), [Graupner & Brunel 2007](https://pubmed.ncbi.nlm.nih.gov/18052535/), [Graupner & Brunel 2012](https://pubmed.ncbi.nlm.nih.gov/22357758/), [Higgins, Graupner & Brunel 2014](https://pubmed.ncbi.nlm.nih.gov/25275319/), [Brunel & Trullier 1998](https://pubmed.ncbi.nlm.nih.gov/9882023/).
- Reviews without a new model: [Aljadeff, Gillett, Pereira Obilinovic & Brunel 2021](https://pubmed.ncbi.nlm.nih.gov/34175521/); [Gerstner, Lehmann, Liakoni, Corneil & Brea 2018](https://pubmed.ncbi.nlm.nih.gov/30108488/).
- Hippocampal models with no link to tinyCA3's mechanisms: place-field and inhibition models ([Pedrosa & Clopath 2020](https://pubmed.ncbi.nlm.nih.gov/32649658/); [Udakis et al. 2020](https://pubmed.ncbi.nlm.nih.gov/32879322/); [Kaleb, Pedrosa & Clopath 2021](https://pubmed.ncbi.nlm.nih.gov/34433026/)), task representations ([Cone & Clopath 2024](https://pubmed.ncbi.nlm.nih.gov/38263408/)), theta sequences from MEC ([Nakano, Barry & Clopath 2026](https://pubmed.ncbi.nlm.nih.gov/42760272/)), representational drift ([Sadeh & Clopath 2022](https://pubmed.ncbi.nlm.nih.gov/36040010/)). The inhibitory-plasticity models become relevant if tinyCA3's basket cell synapses are made plastic.
- Cortical dendritic plasticity: [Ebner, Clopath, Jedlicka & Cuntz 2019](https://pubmed.ncbi.nlm.nih.gov/31875541/), a four-pathway rule in a detailed cortical pyramidal cell. Not hippocampal, but the closest in cell detail to tinyCA3 and a candidate for a later comparison.
- Experimental papers with Clopath as a co-author and no model relevant here, and cerebellar work of Brunel.

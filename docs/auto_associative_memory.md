# Auto-associative memory: architecture, principle, and Migliore's CA1 network

Dec 29, 2026 · Max Talanov · The comparison with the CA1 network was moved here from [the plasticity model comparison](../reports/plasticity_model_comparison_2026-12-17.md)

An auto-associative memory stores patterns in the connections among the cells of one population, and recalls a whole pattern from a part of it. In the hippocampus this role is usually given to CA3, through its recurrent collaterals. tinyCA3 is built this way; the CA1 storage-and-recall network of Michele Migliore's group is not.

## Architecture

![Auto-associative memory: recurrent wiring, and the store, cue and recall steps](figs/auto_associative_memory.svg)

**Figure 1.** Top: each pyramidal cell receives an external input and sends its axon back onto the dendrites of all the other cells. There are no self-connections. Synapses between co-active cells are strong. Bottom: a pattern is stored, cued in part, and recalled in full. This is our drawing of the standard textbook scheme. Feedback inhibition is left out for clarity.

## Principle

1. **Store.** The external input makes the cells of a pattern fire together. Synapses between co-active cells strengthen (Hebbian rule): Δw_ij ∝ x_i · x_j, for i ≠ j.
2. **Cue.** Later, only some cells of the pattern are driven.
3. **Recall.** Each cell sums its recurrent input, h_i = Σ_j w_ij · x_j, and fires if h_i exceeds a threshold. The missing cells get strong input from the cued ones, so they fire too. This is pattern completion.

Feedback inhibition sets the threshold. It keeps cells outside the pattern silent and stops activity from spreading to the whole network.

In tinyCA3 the Hebbian rule is replaced by calcium-driven tags, PRPs and capture; see [the CA3 basic circuit](ca3_basic_circuit_architecture.md).

## Comparison with Migliore's CA1 network

The storage-and-recall network of Migliore's group is the CA1 microcircuit of [Bianchi et al. 2014](https://pubmed.ncbi.nlm.nih.gov/24123649/), reused by [Librizzi et al. 2026](https://pubmed.ncbi.nlm.nih.gov/42889214/). It has 100 pyramidal cells and four interneuron types (basket, axo-axonic, bistratified, O-LM). A memory is a pattern of 20 active pyramidal cells.

- **Storage half of the theta cycle:** EC input selects the pattern cells while CA3 input is active, and their CA3→CA1 synapses strengthen.
- **Recall half:** EC input is absent, and CA3 input alone reactivates the pattern.

**Table 1.** Pyramidal-to-pyramidal (PC→PC) wiring and memory storage. The CA1 column is read from the published [model code](https://github.com/ModelDBRepository/151126) of Bianchi 2014.

| | CA1 network (Bianchi 2014) | tinyCA3 |
| --- | --- | --- |
| Pyramidal cells | 100 | 25 |
| PC→PC wiring | Each cell receives 1 input from another, randomly chosen cell | All-to-all, in both directions |
| PC→PC connections | 100 of 9,900 possible (about 1%) | 600 of 600 |
| Bidirectional pairs | Only by chance: about 0.5 expected in the whole network | Every pair |
| PC→PC plasticity | None: fixed weight (0.001 µS) | Release, tag and capture |
| Where a memory is stored | Feedforward CA3→CA1 synapses | Recurrent PC→PC synapses |
| What drives recall | CA3 input, in the theta half-cycle without EC input | A partial cue, completed through the recurrent synapses |

- **Type of memory.** tinyCA3 is auto-associative: the cells of a pattern excite each other. The CA1 network has minimal recurrent excitation that plays no part in storage, so it is closer to a hetero-associative memory, which maps a CA3 input onto a CA1 pattern.
- **Consequence.** Recall quality in the two networks measures different things, so the values should not be compared directly.

## Limits

- Table 1 describes the 2014 code. Bianchi 2014 itself was read only as an abstract; the theta-cycle protocol is taken from the methods of Librizzi 2026, which follow it.
- Librizzi 2026 states that the connections other than CA3→CA1 are modelled as in Bianchi 2014. Its own code was not checked.

## Sources

- Bianchi et al. 2014, *Hippocampus* 24:165–177; abstract and model code. [PMID 24123649](https://pubmed.ncbi.nlm.nih.gov/24123649/), [ModelDB 151126](https://modeldb.science/151126)
- Librizzi, Seppälä, Linne, Migliore & Saudargiene 2026, *Front Comput Neurosci*; full text. [PMID 42889214](https://pubmed.ncbi.nlm.nih.gov/42889214/)

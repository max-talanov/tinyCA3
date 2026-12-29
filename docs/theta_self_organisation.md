# Self-organisation of theta waves in hippocampal-cortical loops

Dec 29, 2026 · Max Talanov

Theta (4–12 Hz) has no single generator. Several circuits that each tend to oscillate near theta are joined in loops, and they settle on a common frequency with fixed phase lags. In the behaving animal the medial septum paces and synchronises this rhythm. The hippocampus can also produce theta without it.

## Architecture

![Loops between the septum, hippocampus, entorhinal cortex, reuniens and prefrontal cortex](figs/theta_architecture.png)

**Figure 1.** The five loops. Arrows excite, bars inhibit, and the dashed arrow is cholinergic modulation. This is a simplified drawing: many known projections are left out.

**Table 1.** What each loop contributes.

| # | Loop | Role in theta |
| --- | --- | --- |
| 1 | Pyramidal cells ↔ PV and O-LM interneurons | Local rhythm: excitation, delayed inhibition, release |
| 2 | CA3 recurrent collaterals | Amplify and synchronise CA3 |
| 3 | Septum ↔ hippocampus | Sets the frequency and the common phase |
| 4 | EC → hippocampus → EC | Aligns the input and output of the hippocampus |
| 5 | Hippocampus → mPFC ↔ reuniens → hippocampus | Long-range coordination, depending on the task |

## Frequencies

**Table 2.** Rhythms recorded in the brain (rat).

| Rhythm | Frequency (Hz) | Where it comes from |
| --- | --- | --- |
| Theta | 4–12 | All five loops; paced by the septum |
| Slower gamma in CA1 | 30–80 | CA3 input, on the falling phase of theta (Schomburg 2014) |
| Mid gamma in CA1 | 60–120 | Entorhinal input, at the theta peak (Schomburg 2014) |
| Fast gamma in CA1 | above 100 | Local to CA1, strongest at the theta trough (Schomburg 2014) |

Gamma is nested in theta: each input arrives in its own part of the theta cycle. The gamma bands overlap, and their limits differ between papers.

**Table 3.** Frequencies in our simulations (Fig. 2). The uncoupled region values are chosen inputs, not measurements; the coupled values are results.

| Element | Uncoupled (Hz) | Coupled (Hz) |
| --- | --- | --- |
| Local network (B) | no theta peak | 7.0 |
| Septum (C) | 8.0 | 7.1 |
| Entorhinal cortex (C) | 7.4 | 7.1 |
| Hippocampus (C) | 6.8 | 7.1 |
| mPFC (C) | 6.0 | 7.0 |

Coupled means g = 1 in B and K = 15 in C. At K = 15 the mPFC still skips an occasional cycle, so its mean is slightly lower. At K = 20 all four regions run at 6.8 Hz.

## How it self-organises

![Theta across the CA1 layers, in one local network, and in four coupled regions](figs/theta_self_organisation.png)

**Figure 2.** **A**, drawing: theta reverses in phase between stratum oriens and lacunosum-moleculare (LM), with the cells and inputs that act in each layer and the gamma band each input carries. **B**, simulation: a network of 400 pyramidal, 60 PV and 60 O-LM cells receives input with no rhythm in it. Without recurrent coupling the cells fire independently. With coupling, a peak appears at about 7 Hz. **C**, simulation: four regions, each with its own frequency, lock to one frequency when coupled; the labels give mean frequencies. Error bars: s.d. over 5 seeds.

1. **Local rhythm (Fig. 2B).** Pyramidal cells excite each other and recruit O-LM cells. The slow inhibition that follows silences them, and as it decays they fire together again.
2. **Pacing.** Septal GABA cells inhibit hippocampal interneurons in rhythm. This opens regular windows in which pyramidal cells can fire.
3. **Mutual entrainment (Fig. 2C).** Hippocampal output returns to the septum, EC and prefrontal cortex. Each region pulls the others towards a common frequency.
4. **Phase lags.** Regions lock with a lag, not in unison. Along the long axis of the hippocampus the lag reaches about 180°, so theta is a travelling wave.

The coupling step can be written as phase oscillators with delays, which is the model of Fig. 2C:

$$\dot\theta_i = \omega_i + K \sum_j w_{ij} \sin\big(\theta_j(t-\tau_{ij}) - \theta_i\big) + \xi_i(t)$$

Here ω is a region's own frequency, K the overall coupling, w and τ the weight and delay of a connection, and ξ noise.

## What the simulations show

**Table 4.** The local network with one element removed, at g = 1. Power is the highest value between 4 and 12 Hz, where 1 means independent cells (mean ± s.d., 5 seeds).

| Network | Theta power | Frequency (Hz) | Pyramidal rate (Hz) |
| --- | --- | --- | --- |
| Uncoupled (g = 0) | 1.0 ± 0.1 | no peak | 11.4 |
| Intact (g = 1) | 16.1 ± 2.4 | 7.0 | 3.4 |
| No pyramidal → pyramidal | 2.4 ± 0.3 | 9.2 | 2.5 |
| No O-LM → pyramidal | 33.1 ± 7.7, but the main peak lies above theta | 20–26 | 31.1 |
| No PV → pyramidal | 834 ± 28 | 6.8 | 5.4 |
| No adaptation | 19.8 ± 4.2 | 7.6 | 3.6 |

- **Theta grows gradually with coupling.** There is no sharp threshold in this network. Power rises from g = 0 and levels off near g = 0.8.
- **Recurrent excitation is needed.** Without it theta nearly disappears.
- **O-LM inhibition sets the slow period.** Without it the rhythm leaves the theta band for 20–26 Hz, and pyramidal cells fire at 31 Hz.
- **PV inhibition limits synchrony.** Without it the whole population fires in lockstep.
- **Between regions, locking also grows gradually.** The mean phase-locking value rises from 0.05 at K = 0 to 0.89 at K = 15.

## How far "self-organised" holds

**For**

- The complete rat hippocampus produces theta in vitro. Several generators along the long axis of CA1 couple into one rhythm, independently of CA3 (Goutagny 2009).
- A full-scale CA1 model produces theta from input with no rhythm (Bezaire 2016).

**Against a purely local origin**

- Cooling the septum lowers the frequency and power of theta (Petersen & Buzsáki 2020).
- Septal GABA cells lead the hippocampal network during theta (Hangya 2009).

The two sides fit together: hippocampal circuits can generate theta, and the septum paces them through a two-way loop.

Phase lags are also not simple conduction delays. Between successive stages of the entorhinal-hippocampal loop they are typically about half a theta cycle, longer than axons and synapses explain (Mizuseki 2009). Prefrontal cells lock best to hippocampal theta of about 50 ms earlier (Siapas 2005).

## What this means for tinyCA3

tinyCA3 already has all-to-all recurrent excitation, basket-cell inhibition and a CA3 → EC loop. It has no O-LM cells and no septum. By analogy with Table 4, slow inhibition is the main missing element. This has not been tested in tinyCA3.

A test would add O-LM cells, keep the EC and DG input free of rhythm, and vary the recurrent weights. If theta appears, the network generates it. If it needs a rhythmic septal input, theta is imposed.

## Limits

- Both models are toys. Their parameters were chosen by hand to give theta, so they show that the mechanism is possible, not that the brain uses it. They share no parameters with tinyCA3.
- The O-LM cells here have no I_h current; the slow rhythm comes from slow synaptic decay. All delays and region frequencies in Fig. 2C are illustrative.
- The model differs from Bezaire 2016, where PV cells were important for generating theta. Here removing them strengthens it.
- The sources were read as abstracts or search summaries, not in full. Anatomy without a citation is textbook knowledge.

## Reproduce

`python3 theta_model.py` prints the numbers in Tables 3 and 4; `python3 theta_figs.py` draws both figures.

## Sources

- Bezaire et al. 2016, *eLife* 5:e18566. [Article](https://elifesciences.org/articles/18566)
- Dolleman-van der Weel et al. 2019, *Learn Mem* 26:191 (review of the reuniens). [doi](https://doi.org/10.1101/lm.048389.118)
- Goutagny, Jackson & Williams 2009, *Nat Neurosci* 12:1491–1493. [doi](https://doi.org/10.1038/nn.2440)
- Hangya et al. 2009, *J Neurosci*. [doi](https://doi.org/10.1523/JNEUROSCI.5665-08.2009)
- Lubenov & Siapas 2009, *Nature* (travelling waves). [doi](https://doi.org/10.1038/nature08010)
- Mizuseki et al. 2009, *Neuron* 64:267–280. [doi](https://doi.org/10.1016/j.neuron.2009.08.037)
- Patel et al. 2012, *Neuron* 75:410–417 (180° along the long axis). [doi](https://doi.org/10.1016/j.neuron.2012.07.015)
- Petersen & Buzsáki 2020, *Neuron* 107:731–744. [doi](https://doi.org/10.1016/j.neuron.2020.05.023)
- Schomburg et al. 2014, *Neuron* 84:470–485. [doi](https://doi.org/10.1016/j.neuron.2014.08.051)
- Siapas, Lubenov & Wilson 2005, *Neuron* 46:141–151. [doi](https://doi.org/10.1016/j.neuron.2005.02.028)

The layout of Figure 2 was suggested by Figure 4 of the review *Hippocampal–Cortical Circuits and Memory* (theta–gamma oscillations). All panels are our own.

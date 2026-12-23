# tinyCA3: where the model stands after the work of 18–22 December (report of 2026-12-22)

This report collects in one place what was found between 18 and 22 December 2026. The detail is in five
earlier reports, linked at each step; here are the results, the corrections made along the way, and the
latest figure for each.

Colour code (`palette.py`): orange-red DA, blue 5-HT (dark 5-HT1A, light 5-HT7), lilac a combination of the
two, grey the control, green STP only (no STC), dashed or hatched the PRP block.

Which of the 23 plasticity processes tinyCA3 implements, and how they overlap in time, is in
[docs/plasticity_processes_2026-12-22.md](../docs/plasticity_processes_2026-12-22.md): 11 run (U1–U7, D1, D3, D4a, D8).
D3, replay downscaling, has been on in the main runs since 2026-12-23
([D3_REPLAY_DOWNSCALING_2026-12-23.md](D3_REPLAY_DOWNSCALING_2026-12-23.md)); the results of this report are from the
runs without it.

## Summary

| Question | Answer | Section |
|---|---|---|
| Is DA now released by volume transmission? | Yes. Tags stay set by activity, and capture needs PRPs made where a modulator reached the cell. Under volume, all 25 cells make PRPs, against 9 under pattern reach. | 1 |
| Is a 5-HT7 receptor in the model? | Yes, as a +5 mV shift of the Ih activation curve. Its sAHP action is not modelled: the cell has no Ca²⁺-activated K⁺ channels. | 1 |
| Does volume transmission cost specificity? | Partly. The unmodulated twins capture too (W 1.32 against 1.006), and the twin difference falls from 0.54 to 0.20. Specificity becomes graded by tag size rather than all-or-nothing. | 1 |
| Do 5-HT1A and 5-HT7 interact at weak drive? | Yes, over a band of drive, 0.03–0.05 (5/5 seeds at each), peaking at 0.04. Together the two receptors leave the tag almost where it was at every drive. | 2 |
| Do DA and 5-HT differ? | Not measurably, anywhere. Both feed one synthesis trigger at the same gain, κ = 1.0. | 3 |
| Does a stored pattern complete from a fragment? | Not from a focal cue on a resting network, at any inhibition or gain. Yes in a primed network, and then only the captured patterns do. | 4 |
| Does capture change replay? | Yes. Captured patterns are replayed about 2.2× as often as chance, against about 1.45× without capture, in every seed. | 4 |

## 1. Volume transmission and 5-HT7

Two changes to the mechanism, made on 18 December
([VOLUME_TRANSMISSION_AND_5HT7_2026-12-18.md](VOLUME_TRANSMISSION_AND_5HT7_2026-12-18.md)):

- **DA (and 5-HT) by volume transmission.** A modulator can now reach every pyramidal cell (`reach="volume"`),
  not only the cells of its own pattern. The rule is "activity tags, the modulator captures": tags are set by
  pre/post calcium as before, and capture needs PRPs, which a cell makes only if a modulator reached it.
  Specificity therefore comes from the tags, as Frey & Morris (1997) found, where tags formed without any
  added modulator.
- **5-HT7.** Gs-coupled, raising cAMP. It is modelled as a +5 mV shift of the Ih (`ch_HCNp`) activation curve
  (Bickmeyer et al. 2002), which depolarizes the cell by 1.98 mV at rest. Its gain on the synthesis trigger is
  κ_5HT = 1.0, which is a placeholder with no source.

W at 8 h, mean of 5 seeds:

| | X (DA) | + (5-HT) | = (twin) | ‖ (twin) |
|---|---|---|---|---|
| pattern reach | 1.542 | 1.546 | 1.006 | 1.006 |
| volume | 1.519 | 1.520 | 1.319 | 1.320 |
| volume + 5-HT1A + 5-HT7 | 1.525 | 1.524 | 1.321 | 1.330 |

How to read the figures, and why the controls were invisible before the recolouring, is in
[FIGURES_BY_ROLE_2026-12-19.md](FIGURES_BY_ROLE_2026-12-19.md).

## 2. The 5-HT receptors at weak drive: a band of interaction

From [DRIVE_SWEEPS_AND_MODULATOR_COMPARISON_2026-12-19.md](DRIVE_SWEEPS_AND_MODULATOR_COMPARISON_2026-12-19.md).
Drive onto the 5-HT cells swept from 0.02 to 0.10, volume reach, all four receptor combinations, 5 seeds: 180
encoding-only runs in all. Every comparison is paired within seed.

![Figure W3: the tag of X→+ at the end of encoding across drive 0.02 to 0.10 for the four receptor
combinations; the paired change of each against no receptors; and the interaction term, which is positive with
all five seeds agreeing at 0.03, 0.04 and 0.05, peaks at about +0.056 at 0.04, and is noise at every other
drive.](../results/layout_B/fig_weak_drive_fine_all.png)

| drive | 0.02 | 0.03 | **0.04** | **0.05** | 0.06–0.10 |
|---|---|---|---|---|---|
| interaction (both − 1A − 7) | +0.001 | **+0.014** | **+0.056** | **+0.052** | within ±0.018 |
| seeds sharing the sign | 3/5 | **5/5** | **5/5** | **5/5** | 1–3 of 5 |

- **The mechanism's prediction holds.** The interaction grows as drive falls toward threshold, and it has a floor
  at 0.02, where the drive is too weak for the receptors to act at all.
- **The two receptors together are the steady line.** Between 0.02 and 0.10 their joint effect on the tag stays
  within −0.003 to +0.009, while 5-HT7 alone moves it by −0.056 at 0.04. They cancel, as a Gi/Gs pair should,
  although nothing in the model says they must oppose each other.
- **A correction is recorded in that report.** The first grid stopped at 0.05, the edge of the band, and I read
  the edge as an isolated point. Extending the grid downward showed the band.

## 3. DA against 5-HT: one input under two names

![Figure D1: the DA family and the 5-HT family on separate axes, each against its own grey twin, under volume
with both 5-HT receptors; the two panels are nearly superimposable, and in the third panel the DA−5-HT
difference stays within ±0.005 while the control-to-control difference reaches
−0.030.](../results/layout_B/fig_da_vs_5ht_split_vol_girk_ht7.png)

Under volume with both receptors, the difference between the two modulators at 8 h is +0.0011. The difference
between two patterns that no modulator touches is −0.0090, eight times larger. Both modulators feed one
synthesis trigger through κ, with κ_DA = κ_5HT = 1.0, so nothing downstream of the trigger can tell which one
arrived. The two ways to make them differ are to find a source for κ_5HT, or to drop the 5-HT PRP gate.
Neither has been done. Until then, any result phrased "DA does X, 5-HT does Y" is a statement about the
patterns X and +, not about the modulators.

## 4. Replay: what the stored weights do in an SWR

From [SWR_RANDOM_VS_PATTERN_2026-12-19.md](SWR_RANDOM_VS_PATTERN_2026-12-19.md), which was extended on 20
and 22 December. Four tests, each answering a question the one before it raised.

### 4.1 A focal cue completes nothing

Cue half of a stored pattern's cells, or the same number of random cells, with every other cell at rest.
Across 1920 events, recruited cells are 0.00–0.03, with no difference between the pattern cue and the random
one, on the encoded or the naive circuit. The pilot's own trigger, by contrast, lights 2.7 more cells on the
encoded circuit than on the naive one (5/5 seeds), so the bench can detect what the weights do.

![Figure S1: recruitment and completion for a focal cue, flat on zero for both arms on both circuits, drawn
on fixed axes; and the trigger's replay ratios against chance on post-encoding
weights.](../results/layout_B/fig_swr_random_vs_pattern.png)

### 4.2 It is not inhibition

Swept over 12 settings of replay inhibition (0 to 2) and recurrent gain (2.5 to 10). The network goes from
silence straight to igniting entirely, with 88–100% of events at gain 10 lighting nearly every cell. Nowhere in
the plane is the pattern cue better than a random cue.

![Figure S2: active cells and runaway fraction against recurrent gain, one grey line per inhibition level,
going from about 3 cells to nearly 25; and the pattern-minus-random difference, never positive with the
seeds agreeing.](../results/layout_B/fig_swr_inhibition_sweep.png)

### 4.3 Capture steers which cells a replay lights

The pilot's trigger fired on the weights each condition ended its 8 h with: STC, PRP block and no STC. The
events are paired, so the conditions differ only in the weights. Participation beyond chance, STC minus no STC:

| X (DA) | + (5-HT) | = | ‖ |
|---|---|---|---|
| **+0.024 (5/5)** | **+0.021 (5/5)** | **−0.011 (5/5)** | **−0.015 (5/5)** |

In the pilot's readout, captured patterns are replayed 2.24× and 2.26× as often as chance with STC, against
about 1.45× without it. Events grow by only half a cell, so this is competition, not gain: the stronger
synapses decide which cells near threshold fire.

![Figure S3: participation per condition; the paired effect of capture, positive for X and + and negative for
= and ‖ in every seed; replay ratios against chance; and event size.](../results/layout_B/fig_swr_w8h.png)

### 4.4 In a primed network, captured patterns complete

Give every cell one subthreshold input, calibrated to stop just below the cliff where the network ignites, and
put the half-pattern cue on top. The cue then pulls in the rest of its pattern, and capture makes this
selective. Captured minus uncaptured completion, STC minus no STC, is **+0.06, +0.14 and +0.31** across the
three priming levels, in all five seeds at every level. Cueing the pattern's own cells roughly doubles the
capture effect compared with cueing random cells (+0.23 against +0.13 for X).

![Figure S4: completion against priming, rising fastest for the STC pattern cue; the capture effect per
pattern, positive for X and + at every level; the capture effect for the pattern cue against the random
cue; and the runaway fraction.](../results/layout_B/fig_swr_broad.png)

### 4.5 What the four tests say together

The recurrent weights are not attractors a fragment can enter on its own. They bias the competition in an
event that something else has started. Capture makes that bias pattern-specific. In a network primed near
threshold, the bias is strong enough to complete a captured pattern from half its cells. Completion lives in a
narrow band of priming, and the priming was given by hand.

## 5. Corrections made in this period

Two of my earlier conclusions were wrong. Both are corrected in the reports that made them.

1. **The receptor interaction (§2)** was first reported as a single isolated point at drive 0.05, and so as a
   failure of the proposed mechanism. 0.05 was the edge of the grid. Extended downward, it is a band, and the
   mechanism's prediction holds.
2. **The pilot's replay statistics (§4)** were first read as "replays at chance", from 5 significant events in
   400. That number counts single events passing a Bonferroni test. Pooled over the five seeds, the pilot
   replayed X and + at 1.99× and 2.12× chance, matching §4.3.

## 6. What is open

- **Feedback inhibition.** The circuit has a fixed inhibitory scale, so nothing holds a partial assembly
  between silence and ignition. This is the most likely reason completion lives in such a narrow band.
- **Priming from the circuit itself.** §4.4 supplies the depolarization by hand. The question is whether the
  model's own sharp-wave state can provide it.
- **κ_5HT**, or dropping the 5-HT PRP gate, so that DA and 5-HT can differ (§3).
- **5-HT7's sAHP action**, which needs Ca²⁺ and Ca²⁺-activated K⁺ channels in the pyramidal cell.
- **The two receptor peaks** inside the band of §2 belong to different receptors (5-HT7 at 0.04, 5-HT1A at
  0.05). With five seeds this is not established, and it needs more seeds at 0.035–0.055.

## Reproducing

Each detailed report ends with its commands. The figures above come from `weak_drive_fine_fig.py --all`,
`da_vs_5ht_split_fig.py --vol --girk --ht7`, and `swr_random_vs_pattern.py` with `--merge`,
`--sweep-figure`, `--w8h-figure` and `--broad-figure`.

# SWR: random cue against pattern cue — captured patterns complete from a fragment, but only in a primed network
(report of 2026-12-19, extended 2026-12-20 with the inhibition sweep and the 8 h weights, and 2026-12-22 with
the broad cue)

In the pilot an SWR event is seeded by firing 4 of the 10 SWT trigger cells, which reach the pyramidal cells
sparsely (`p8_prob = 0.3`). The event therefore starts from a handful of cells nobody chose, and whatever
pattern appears in the output is read out as a replay of that pattern. `replay_stats.py` has always tested
that readout against a hypergeometric null. What has never been asked is the question the other way round:

> Is the pattern in the output because the recurrent weights completed it, or because the random seed landed
> on it?

This report answers that. The short version comes in three parts.

**A focal cue completes nothing.** Driving half a pattern's cells, with every other cell at rest, recruits
nothing at all, at the calibrated brain state or at any of twelve settings of inhibition and recurrent gain
(§2, §5).

**But capture does steer replay.** With the weights each condition ends its 8 h with, the pilot's broad
trigger replays the captured patterns X and + about **2.2 times as often as chance**, and the uncaptured = and
‖ at about **0.25**. Against the same trigger on weights with no capture, capture raises the participation of
X and + and lowers that of = and ‖ **in every one of five seeds**. The weights bias the competition over which
cells a broadly seeded event lights (§6).

**And in a primed network, the captured patterns do complete from a fragment.** Give every cell a
subthreshold input, as the SWR trigger effectively does, and put the same half-pattern cue on top: the cue now
pulls in the rest of its pattern, and capture makes that selective. On the 8 h weights the captured patterns'
completion rises over the uncaptured ones' by +0.06, +0.14 and +0.31 as the priming rises, in all five seeds
at every level, and cueing the pattern's own cells beats cueing random ones (§7). The focal-cue null was a
statement about the network's state, not about its weights.

## Summary

| Question | Answer |
|---|---|
| Does cueing half a stored pattern complete the rest? | No. Zero cells recruited, in 1920 events across 5 seeds and three cue sizes. |
| Does cueing the pattern beat cueing the same number of random cells? | No. Both are zero; the difference is 0.000 at every pattern. |
| Is that just because the bench cannot detect recruitment? | No. The positive control detects it easily: the pilot's own trigger lights 2.73 ± 0.30 more cells on the encoded circuit than the naive one, 5/5 seeds. |
| So the learned weights do something? | Yes — gain. Mean active cells 10.32 encoded against 7.59 naive, and runaway events (≥23 cells) appear only on the encoded circuit, 7 against 0. |
| Is the extra activity pattern-selective? | Not with the weights just after encoding, when all four patterns are tagged: replays observed / expected 1.21, 1.16, 0.60, 1.13. Yes with the weights after capture; see the last rows. |
| What does "replay" mean in this model, then? | A broadly seeded event whose membership is biased by the weights. Not completion from a fragment. |
| Does capture change which cells a replay lights? | Yes. On the 8 h weights, STC against no STC: participation of X +0.024 and + +0.021, of = −0.011 and ‖ −0.015, each 5/5 seeds; §6. |
| How does that look in the pilot's own readout? | X and + replayed 2.24× and 2.26× chance with STC, about 1.45× without it; = and ‖ at 0.28× and 0.23×. |
| Do DA and 5-HT differ here? | No. +0.024 against +0.021, as everywhere else in the model. |
| Can a cue complete a pattern if the network is primed? | Yes. With a subthreshold input to every cell, completion of the cued pattern rises to 0.39 on the STC weights at the strongest priming that does not ignite the network. |
| Does capture make that completion pattern-specific? | Yes. STC − no STC on the cue's own pattern: X +0.23, + +0.28, = −0.06, ‖ −0.05 at that priming; captured minus uncaptured +0.06, +0.14, +0.31 across the three levels, 5/5 seeds each; §7. |
| Does it matter that the cue is the pattern's own cells? | Yes, once the pattern is captured. The capture effect on X and + is about twice as large with the pattern's own cells cued (+0.23, +0.28) as with random cells (+0.13, +0.13). |
| Is completion just inhibited out of existence? | No. Swept over 12 settings of the two free replay constants, including no inhibition at all and 4× the recurrent gain: the network goes from silence straight to a whole-network burst, with no regime in between where the stored pattern is what spreads; §5. |

## 1. The test

Both arms are cued through one new method, `Circuit.schedule_cue`, so they differ in exactly one thing —
which cells are cued:

| arm | cells cued |
|---|---|
| **pattern** | a fraction *f* of basic pattern *k*'s own cells, for each of X, +, =, ‖ |
| **random** | the same number of cells, drawn uniformly from all 25 |

and each arm runs on two circuits:

| circuit | weights |
|---|---|
| **encoded** | the patterns were encoded, so W = 1 + T̃ + z carries them |
| **naive** | no encoding at all, W = 1 everywhere: the fixed connectivity and nothing else |

*f* is swept over 0.25, 0.5 and 0.75, because one cue size cannot settle the question — a cue of two cells
failing to recruit might mean the weights do not complete patterns, or just that two cells are too few.
5 seeds × 4 patterns × 3 cue sizes × 2 arms × 2 circuits × 8 events = **1920 events**.

Every event restarts from the same post-encoding T̃ and z with its own background-noise stream, so the events
are independent samples of one set of weights rather than a drifting sequence: the arms cannot pull apart
through plasticity accumulating differently in each.

### 1.1 Two things that had to be fixed first

**The cue weight.** The first run returned all zeros, including for the cued cells themselves. The P8 trigger
weight `w_swt = 0.006` is subthreshold for a *single* synapse: a real event works because each pyramidal cell
carries about three trigger synapses and 4 of 10 trigger cells fire, so the cells that ignite are the ones
that happen to collect two or three coincident inputs. Calibrated directly: 0 of 3 cued cells fire at 0.006,
3 of 3 at 0.015, and 3 of 3 at every weight up to 0.25. `CUE_W = 0.015`, the lowest weight that works, so the
cue fires its own cells and adds as little as possible beyond them.

**Encoding had to be shown to have happened.** If encoding had silently done nothing, the encoded arm would
be the naive arm under another name and "no completion on the encoded circuit" would mean nothing. The bench
now prints and stores the post-encoding tags; they are 0.39–0.64 within the patterns against 0.23 on
unrelated synapses, so W on the recurrent collaterals is about 1.6, and ×2.5 again in the replay state.

## 2. The result

![Figure S1: four panels. (a) recruited cells per event against cue fraction, on an axis running to 5 cells:
all four conditions lie flat on zero. (b) completion of the cued pattern on an axis from 0 to 1: flat on
zero. (c) pattern cue minus random cue per pattern on an axis from −1 to +1: flat on zero for both the
encoded and the naive circuit. (d) the positive control, replays observed over expected-by-chance for the
pilot's own trigger: bars near 1.0 for both circuits — 1.21, 1.16, 0.60, 1.13 encoded and 0.68, 1.45, 1.03, 0
naive — against a reference line at 1.0, with the encoded circuit lighting 9.3 cells an event and the naive
one 7.6.](../results/layout_B/fig_swr_random_vs_pattern.png)

### 2.1 The cue arms: nothing, anywhere

Recruited cells per event — cells that fired which the cue did not drive directly:

| cue fraction | 0.25 | 0.5 | 0.75 |
|---|---|---|---|
| pattern cue, encoded | 0.00 | 0.00 | 0.02 |
| random cue, encoded | 0.00 | 0.00 | 0.03 |
| pattern cue, naive | 0.01 | 0.00 | 0.00 |
| random cue, naive | 0.00 | 0.01 | 0.01 |

Completion of the cued pattern is 0.000–0.003 throughout, and the pattern-minus-random difference is 0.000 at
every pattern on both circuits. Cueing 8 of the 10 cells of `=`, with learned weights, recruits none of the
remaining 2.

The axes in the figure are fixed rather than auto-scaled, deliberately. On an auto-scaled axis a mean of 0.02
cells fills the panel and reads as a finding; the panels are drawn on the scale these quantities would occupy
if the network completed patterns at all.

### 2.2 The positive control: the weights are not inert

A flat zero is only worth reporting if something in the bench can be shown to move. The control is the
pilot's own trigger — `schedule_swr`, the same call `run_pilot.py` makes at every SWR event — fired with the
same event numbers on the encoded and the naive circuit, so the two differ only in the weights. 20 events ×
5 seeds × 2 circuits.

| | encoded | naive |
|---|---|---|
| mean active cells | **10.32 ± 0.59** | **7.59 ± 0.33** |
| median | 9.0 | 7.0 |
| runaway events (≥23 cells) | **7** | **0** |
| paired difference, encoded − naive | **+2.73 ± 0.30** (n = 100) | |

The paired difference is positive in all five seeds (+3.55, +3.85, +1.85, +1.35, +3.05) and non-zero in 78 of
100 pairs. So the learned weights are doing something substantial, the bench detects it without difficulty,
and the cue arms' zero is a fact about focal cues, not a broken measurement.

### 2.3 But the amplification is not selective

More active cells mechanically produces more patterns crossing the 80% readout, so the raw replay counts
(24 events with a replay on the encoded circuit against 9 on the naive one) prove nothing by themselves.
Against the hypergeometric null, holding each event's own active-cell count fixed:

| | X | + | = | ‖ |
|---|---|---|---|---|
| encoded, observed | 6 | 13 | 4 | 9 |
| encoded, expected by chance | 4.95 | 11.21 | 6.64 | 7.95 |
| **ratio** | **1.21** | **1.16** | **0.60** | **1.13** |
| naive, ratio | 0.68 | 1.45 | 1.03 | 0.00 |

Every ratio is about 1. With the weights **just after encoding**, the encoded circuit's extra replays are
accounted for by its having more active cells: the weights add gain, not selectivity. At this point all four
patterns are tagged (T̃ 0.39–0.64 inside every pattern), so no pattern has much of an advantage over another
in the competition for an event. That changes once capture has made the weights unequal (§6).

**Correction (2026-12-20).** The first version of this section said that the pilot's own replay statistics
"say the replays were at chance". That was a misreading. `replay_stats_mod10_gate30.json` reports **5
significant events in 400**, but that counts individual events passing a Bonferroni test, which is a much
stricter question than whether a pattern is replayed more often than chance overall. Its aggregate counts,
pooled over the five seeds, are:

| | X | + | = | ‖ |
|---|---|---|---|---|
| pilot, observed | 22 | 65 | 8 | 6 |
| pilot, expected by chance | 11.0 | 30.7 | 11.9 | 18.2 |
| **ratio** | **1.99** | **2.12** | **0.67** | **0.33** |

So the pilot's replays were **biased toward the modulated patterns all along**, at about twice chance, in
close agreement with the 8 h measurement of §6. The conclusion that they were at chance is withdrawn.

## 3. Why focal cues do nothing, and broad ones do

The two results are consistent, and the difference between them is mechanistic rather than statistical.

The SWT trigger delivers *subthreshold* input to many cells at once: each pyramidal cell has about three
trigger synapses, one P8 input is below threshold, and cells ignite where two or three inputs coincide. The
learned weights then tip the marginal cells — the ones already part-way to threshold — over the line. That is
where the +2.7 comes from.

A focal cue delivers *suprathreshold* input to a few chosen cells and **nothing at all** to the other twenty,
which sit at rest. Recurrent input from two to eight firing cells, under the replay state's doubled basket-cell
inhibition, does not bring a resting cell to threshold. So there is nothing for the weights to tip.

In other words, this model's recurrent collaterals act as a **gain on an input that is already there**, not as
an attractor that can be entered from a partial cue. Stored patterns bias which marginal cells win; they
cannot summon a cell that the trigger missed.

## 4. What this costs the earlier reports

Less than this section first said (see the correction in §2.3). Where an earlier report says an SWR event
"replayed pattern k", that means **≥80% of k's cells were active in that event**. It is not evidence that the
network completed k from a fragment, and nothing in the model does that. But the events are **not** random
with respect to the patterns. Once capture has made the weights unequal, events land on the captured patterns
about twice as often as chance (§6). The replay-driven results in
[WEIGHTS_AND_REPLAY_2026-12-04.md](WEIGHTS_AND_REPLAY_2026-12-04.md) and the replay-gated arms of the pilot
are therefore directed at the stored patterns, through biased competition rather than through attractor
completion. They should be described that way.

Nothing here touches the encoding-side results: the tags, the PRP gate, volume transmission, the receptors
and the drive sweeps are all measured at the end of encoding, before any SWR event.

## 5. The inhibition and gain sweep: no attractor regime for a focal cue anywhere in the plane

The obvious suspicion about §2.1 is that completion exists but is inhibited out of existence. Both constants
of the replay block are marked free in `circuit.py`, so both were swept, and the cue question asked again at
every point: `replay_inh_scale` ∈ {0, 0.5, 1, **2**}, `replay_p1_scale` ∈ {**2.5**, 5, 10}, bold being the
calibrated values. Inhibition 0 is no basket-cell inhibition at all, the most permissive the circuit allows;
gain 10 is four times calibrated. Half-pattern cues, 4 patterns, both arms, 4 events, 5 seeds — 1920 events.
Encoding is done in the encoding state, which neither constant touches, so one encoding per seed serves the
whole grid.

![Figure S2: three panels against recurrent gain 2.5, 5, 10, one grey line per inhibition level. (a) active
cells per event rises from about 3 at gain 2.5 to 22–25 at gain 10, against a dashed line at 25 marking the
whole network. (b) the fraction of runaway events rises from 0 at gain 2.5 to 0.87–1.00 at gain 10. (c) the
paired pattern-cue-minus-random-cue difference in recruited cells, which sits on zero at gain 2.5 and goes
negative where it moves at all, reaching −0.61 at inhibition 0 and −0.33 at inhibition
2.](../results/layout_B/fig_swr_inhibition_sweep.png)

**There is no setting where a partial cue completes its pattern.** What the plane contains is two regimes and
nothing between them:

| gain | inhibition 0 | 0.5 | 1 | **2** |
|---|---|---|---|---|
| **2.5** | 7.1 cells, 20% runaway | 3.0, 0% | 2.8, 0% | **2.7, 0%** |
| 5 | 22.3, 88% | 7.8, 23% | 6.4, 16% | 4.4, 6% |
| 10 | 25.0, 100% | 25.0, 100% | 24.1, 96% | 22.2, 88% |

At the calibrated gain nothing propagates: a cue of two or three cells lights two or three cells. Raise the
gain and the network does not start completing patterns — it starts igniting *entirely*, 22 to 25 of the 25
cells, in 88–100% of events. Lowering inhibition only moves the cliff to a lower gain; it does not open a
window between the two.

And where anything moves at all, it is not selective. The paired pattern-minus-random difference in recruited
cells, within seed, non-runaway events only:

| gain | inhibition 0 | 0.5 | 1 | **2** |
|---|---|---|---|---|
| **2.5** | +0.049 ± 0.077 (3/5) | +0.013 ± 0.023 (2/5) | +0.000 (0/5) | **+0.013 ± 0.013 (1/5)** |
| 5 | **−0.611 ± 0.200 (3/3)** | −0.025 ± 0.078 (2/5) | +0.045 ± 0.111 (3/5) | −0.068 ± 0.117 (3/5) |
| 10 | no non-runaway events | no non-runaway events | +0.000 (0/1) | −0.333 ± 0.192 (2/3) |

Not one point has a positive difference that the seeds agree on. The only entry where every seed agrees is
negative: at inhibition 0, gain 5, cueing the pattern recruits **less** than cueing the same number of random
cells (−0.611, 3/3 seeds). That is what one would expect if spread depends on how widely the cue is scattered
rather than on what was stored — a random cue touches several patterns and more of the network. Note it is
also the most censored cell in the table, 88% of its events discarded as runaway.

So the §2 result does not rest on the calibrated brain state. The recurrent collaterals in this model are a
gain on input already present at every setting tested; raising that gain produces a seizure, not a memory.

## 6. The 8 h weights: capture steers which cells a replay lights

The comparison in §2 asked whether weights change replay, using the weights just after encoding, when every
pattern is tagged. The question the earlier reports actually depend on is different. After capture, X and +
sit at W ≈ 1.5 and = and ‖ at W ≈ 1.0. Does that difference change what an event lights?

Each condition's own 8 h weights were read from the saved pilot runs and the pilot's trigger (`schedule_swr`)
was fired on them. The trigger subsets and the background-noise streams are the same in every condition, so
the events are paired and the conditions differ only in the weights:

| condition | file | W at 8 h |
|---|---|---|
| **STC** | `pilot_s*_mod10_gate30.pkl` | X, + ≈ 1.5; =, ‖ ≈ 1.006 |
| **PRP block** | `pilot_s*_mod10_gate30_prpblock.pkl` | 1.0 everywhere |
| **no STC** | `pilot_s*_mod10_gate30_nostc.pkl` (seed 1: its `_trace` run) | 1.0 everywhere |

80 events × 3 conditions × 5 seeds = 1200 events, none of them runaway. The synapse order of every saved file
is checked against the circuit rebuilt from the same seed before its weights are used.

The readout is **participation excess**: for each event, the fraction of pattern k's cells that fired minus
the fraction expected by chance given how many cells fired (n_active / 25). Zero is chance and positive means
the event is biased toward k. It is continuous, so it is more sensitive than the 80% threshold, which is
reported as well.

![Figure S3: four panels. (a) participation excess per pattern for STC (each pattern in its own colour), PRP
block (white, hatched) and no STC (green): X and + are above zero and = and ‖ below in every condition, with
wide error bars from seed-to-seed differences in wiring. (b) the paired difference, STC minus no STC and STC
minus PRP block: about +0.024 for X and +0.021 for +, about −0.011 for = and −0.015 for ‖, each bar marked
5/5 seeds. (c) replays observed over expected: X and + at 2.24 and 2.26 with STC against about 1.45 without
it, and = and ‖ well below 1 in every condition. (d) event size: STC lights 0.47 more cells than no STC and
0.43 more than the PRP block, 5/5 seeds each.](../results/layout_B/fig_swr_w8h.png)

### 6.1 Paired within seed: the effect of capture

| pattern | STC − no STC | seeds | STC − PRP block | seeds |
|---|---|---|---|---|
| X (DA) | **+0.0242 ± 0.0049** | 5/5 | **+0.0245 ± 0.0052** | 5/5 |
| + (5-HT) | **+0.0211 ± 0.0058** | 5/5 | **+0.0226 ± 0.0056** | 5/5 |
| = (control) | **−0.0114 ± 0.0028** | 5/5 | **−0.0129 ± 0.0027** | 5/5 |
| ‖ (control) | **−0.0147 ± 0.0028** | 5/5 | **−0.0136 ± 0.0030** | 5/5 |

Every entry has the sign every seed agrees on. Capture pulls the trigger's events toward the captured
patterns and away from the uncaptured ones. The PRP block and no STC give the same numbers to within 0.002,
as they should, since both end at W = 1.

It is a competition, not just extra gain. The captured patterns gain and the uncaptured ones lose, while the
event grows by only half a cell (+0.47 against no STC, +0.43 against the PRP block, 5/5 seeds each). A pure
gain would raise every pattern's participation in proportion. What happens instead is that the strengthened
synapses decide which of the marginal cells cross threshold.

### 6.2 In the pilot's own readout

| | X | + | = | ‖ |
|---|---|---|---|---|
| STC, observed / expected | **18 / 8.0 = 2.24** | **55 / 24.3 = 2.26** | 2 / 7.2 = 0.28 | 3 / 13.2 = 0.23 |
| PRP block | 8 / 5.6 = 1.43 | 26 / 18.2 = 1.43 | 3 / 3.8 = 0.79 | 3 / 8.8 = 0.34 |
| no STC | 8 / 5.4 = 1.49 | 26 / 17.6 = 1.47 | 2 / 3.4 = 0.58 | 3 / 8.4 = 0.36 |

Capture roughly doubles the number of events that replay X (8 → 18) and + (26 → 55), and these STC ratios
match the pilot's own pooled ratios in §2.3 (1.99 and 2.12) closely.

### 6.3 What this does not show

- **The baseline without capture is not zero.** With W = 1 everywhere, X and + still sit above chance (about
  1.45×) and = and ‖ below. Panel (a) shows this varies a lot between seeds (SEM 0.04–0.06 on the absolute
  excess), so it comes from each seed's fixed wiring and trigger connectivity, and across five seeds it is not
  distinguishable from zero. The paired contrast cancels it, which is why §6.1 is the result and the
  absolute values are not.
- **DA and 5-HT do not differ** (+0.024 against +0.021), for the same reason as everywhere else: they feed one
  synthesis trigger through κ = 1.0.
- **It is not completion.** None of this contradicts §2 and §5. A focal cue still recruits nothing. The bias
  shows up only when the event is seeded broadly and the weights choose among the cells already near
  threshold.

## 7. The broad cue: in a primed network, captured patterns complete

§3 argued that a focal cue fails because it leaves twenty cells at rest, with nothing for the weights to tip
over threshold, while the SWR trigger works because it depolarizes many cells a little. This section tests
that directly. Every cell gets one subthreshold input and the half-pattern cue goes on top, so the cue lands
on a network near threshold.

### 7.1 Calibration

One input to every cell and no cue, on the 8 h weights, seeds 1 and 2, six events per level:

| broad weight | 0.007 | 0.008 | 0.009 | 0.010 | 0.011 | 0.012 |
|---|---|---|---|---|---|---|
| cells lit of 25 | 0.1 | 0.8 | ~2 | 2.5 | 6–11, often runaway | nearly all |

The response is a cliff between 0.010 and 0.011. The three levels used are **0.008, 0.009 and 0.010**, from
barely primed to just below the cliff. The broad input alone lit the same number of cells on the STC and the
no-STC weights to within a cell, so the input does not depend on capture; only what it combines with does.

### 7.2 Design

On each condition's own 8 h weights (STC, no STC): 3 priming levels × 4 patterns × 2 arms (the pattern's own
cells, or the same number of random ones) × 10 events × 5 seeds, giving 2400 events. Everything that defines
an event (the cued cells, the jitter of every input, the background-noise stream) is fixed by its indices and
not by the weights, so the STC and no-STC runs of an event are the same event on different weights. Runaway
events are left out of the completion means and reported separately.

`schedule_cue` was changed for this run to reuse one input slot per cell. It had created new synapses on every
call, and with 25 broad inputs per event, thousands of silenced synapses would have piled up, each integrated
by NEURON at every step. The earlier cue runs are unaffected in substance: same weights, same synapse type,
same random draws.

### 7.3 Result

![Figure S4: four panels against the broad input weight 0.008, 0.009, 0.010. (a) completion of the cued
pattern, pooled over patterns, rising with priming in every condition; the STC pattern cue rises fastest, to
about 0.39, against about 0.27 for the no-STC pattern cue and 0.22–0.28 for the random cues. (b) the capture
effect per pattern, STC minus no STC on the pattern cue's own completion: orange-red X and blue + bars are
positive at every level, reaching about +0.23 and +0.28 at 0.010, while the grey = and ‖ bars are near zero
and turn slightly negative at 0.010. (c) the capture effect on X and + with the pattern's own cells cued
(solid) against random cells (dashed): the solid lines lie above the dashed ones, about +0.23 and +0.28
against +0.13 at 0.010. (d) the runaway fraction, near zero at 0.008 and 0.009 and 0.07–0.15 at
0.010.](../results/layout_B/fig_swr_broad.png)

**Priming makes cues work.** Pooled over patterns, completion of the cued pattern rises with the broad input
in every condition (panel a). Where the focal cue gave 0.000, the STC pattern cue reaches 0.08, 0.23 and 0.39.

**Capture makes that completion specific to the captured patterns.** STC − no STC on the pattern cue's own
completion, paired by seed:

| broad | X (DA) | + (5-HT) | = (control) | ‖ (control) |
|---|---|---|---|---|
| 0.008 | **+0.110 ± 0.040 (5/5)** | +0.020 ± 0.008 (3/5) | +0.004 | +0.000 |
| 0.009 | +0.080 ± 0.030 (4/5) | **+0.207 ± 0.034 (5/5)** | +0.009 | +0.007 |
| 0.010 | **+0.232 ± 0.045 (5/5)** | +0.276 ± 0.090 (4/5) | −0.061 ± 0.052 | −0.046 ± 0.019 |

Averaged into captured (X, +) minus uncaptured (=, ‖), the contrast is **+0.063 ± 0.024, +0.135 ± 0.014 and
+0.308 ± 0.039** across the three levels, positive in **all five seeds at every level**. It grows with
priming. At the strongest priming the uncaptured patterns lose outright, which is the competition of §6.1
again: captured cells take the places in the event.

**Cueing the pattern itself matters, once it is captured** (panel c). The same capture effect measured with a
random cue of the same size, which can only reach the captured pattern by chance:

| broad | X, pattern cue | X, random cue | +, pattern cue | +, random cue |
|---|---|---|---|---|
| 0.009 | +0.080 | +0.040 | +0.207 | +0.074 |
| 0.010 | +0.232 | +0.132 | +0.276 | +0.134 |

The random cue still benefits from capture, because captured cells are easier to bring over threshold in
any event (the bias of §6). But the pattern's own cells roughly double the effect. That difference is what
completion means: the cue reaches the rest of its own pattern through the strengthened synapses inside it.
Without capture the pattern cue has little advantage over a random one (pattern − random +0.007 at 0.009,
+0.043 at 0.010, 4/5 seeds).

### 7.4 Caveats

- **Censoring.** At 0.010, 15% of STC pattern-cue events run away against 10% without STC, and these are left
  out. If anything this removes the events where the cue spread most, so it biases the STC completion down,
  not up. But the strongest level is the one nearest the cliff, and its means are the least robust.
- **The priming is given by hand.** It is a single synchronous subthreshold input, not a sharp wave the
  circuit makes itself. The result says what the weights can do once something depolarizes the network. It
  does not say that the model's own replay state provides that depolarization; §6 suggests the SWT trigger
  provides part of it.
- **Narrow window.** Priming between about 0.009 and 0.010 is where the effect is large. Below that cues barely
  recruit, and above it the network ignites. A model whose completion lives in a 10% band of one input
  parameter has a regime for completion, but not a robust one. Feedback inhibition (§8) is still the obvious
  thing to widen it.
- **DA and 5-HT** again do not differ in any consistent way. X leads at one level and + at another, and both
  are inside each other's error bars.

## 8. What would make the patterns attractors

Not attempted here, in rough order of how much they change:

1. **A cue that depolarizes broadly — done, §7.** In that regime the captured patterns do complete. What is
   left is to make the priming come from the circuit rather than from an input given by hand (a
   sharp-wave-like depolarization from CA3's own drive, or from the SWT population at a higher rate).
2. **Denser or stronger encoding.** 600 P1 synapses over 25 cells with W ≈ 1.6 inside a pattern may be below
   what an attractor needs; the classical estimates would say so. 25 cells is small for an attractor network
   under any analysis, and this may be the whole of it.
3. **Inhibition that tracks activity.** The sweep varies a fixed scale, so inhibition cannot grow with the
   burst and cannot hold a partial assembly at a stable size. Feedback inhibition is the standard way a
   network gets a regime between silence and ignition, and this circuit has none.

## 9. Reproducing

```bash
# the cue arms: one process per seed, then merge and draw
for s in 1 2 3 4 5; do TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python swr_random_vs_pattern.py --seed $s --events 8; done
```

```bash
# the positive control: the pilot's own trigger, encoded against naive
for s in 1 2 3 4 5; do TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python swr_random_vs_pattern.py --seed $s --events 20 --swt; done
```

```bash
TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python swr_random_vs_pattern.py --merge --events 8
```

```bash
# the inhibition x gain sweep of section 5, then its figure
for s in 1 2 3 4 5; do TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python swr_random_vs_pattern.py --seed $s --events 4 --sweep; done
TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python swr_random_vs_pattern.py --sweep-figure
```

```bash
# the 8 h weights of section 6: the pilot's trigger on each condition's saved weights, then the analysis
for s in 1 2 3 4 5; do TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python swr_random_vs_pattern.py --seed $s --events 80 --w8h; done
TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python swr_random_vs_pattern.py --w8h-figure
```

```bash
# the broad cue of section 7 (BROAD_W in the script holds the calibrated levels), then the analysis
for s in 1 2 3 4 5; do TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python swr_random_vs_pattern.py --seed $s --events 10 --broad; done
TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python swr_random_vs_pattern.py --broad-figure
```

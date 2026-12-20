# SWR: random cue against pattern cue — the model amplifies, it does not complete (report of 2026-12-19,
extended 2026-12-20 with the inhibition and gain sweep)

In the pilot an SWR event is seeded by firing 4 of the 10 SWT trigger cells, which reach the pyramidal cells
sparsely (`p8_prob = 0.3`). The event therefore starts from a handful of cells nobody chose, and whatever
pattern appears in the output is read out as a replay of that pattern. `replay_stats.py` has always tested
that readout against a hypergeometric null. What has never been asked is the question the other way round:

> Is the pattern in the output because the recurrent weights completed it, or because the random seed landed
> on it?

This report answers that. The short version: **the stored patterns are not attractors.** Cueing a pattern's
own cells recruits nothing at all. The learned weights do something — they raise the number of cells an event
lights by about 2.7 — but that extra activity is not pattern-selective. The model amplifies; it does not
complete.

## Summary

| Question | Answer |
|---|---|
| Does cueing half a stored pattern complete the rest? | No. Zero cells recruited, in 1920 events across 5 seeds and three cue sizes. |
| Does cueing the pattern beat cueing the same number of random cells? | No. Both are zero; the difference is 0.000 at every pattern. |
| Is that just because the bench cannot detect recruitment? | No. The positive control detects it easily: the pilot's own trigger lights 2.73 ± 0.30 more cells on the encoded circuit than the naive one, 5/5 seeds. |
| So the learned weights do something? | Yes — gain. Mean active cells 10.32 encoded against 7.59 naive, and runaway events (≥23 cells) appear only on the encoded circuit, 7 against 0. |
| Is the extra activity pattern-selective? | No. Replays observed / expected-by-chance are 1.21, 1.16, 0.60, 1.13 — chance, once you account for there being more active cells. |
| What does "replay" mean in this model, then? | The trigger's random seed, amplified. Not pattern completion. |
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

Every ratio is about 1. The encoded circuit's extra replays are entirely accounted for by its having more
active cells. **The weights add gain, not selectivity.**

This agrees with the model's own existing null, which had not been read this way:
`replay_stats_mod10_gate30.json` covers 80 events × 5 seeds and finds **5 significant replays in 400 events**
(4 for `+` on seed 3, 1 for `X` on seed 5). That number has been in the repository since the pilot ran; it
says the replays were at chance, and nobody drew the conclusion.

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

Anywhere an earlier report says an SWR event "replayed pattern k", the defensible reading is that **≥80% of
k's cells were active in that event**, which at these activity levels happens about as often as chance
predicts. It is a description of the output, not evidence of pattern completion. Results that depend on
replay being pattern-specific — chiefly the replay-driven capture in
[WEIGHTS_AND_REPLAY_2026-12-04.md](WEIGHTS_AND_REPLAY_2026-12-04.md) and the
replay-gated arms of the pilot — need re-reading in that light. The plasticity those events drive is real;
what is not established is that it is directed at the stored pattern rather than at whichever cells the
trigger happened to light.

Nothing here touches the encoding-side results: the tags, the PRP gate, volume transmission, the receptors
and the drive sweeps are all measured at the end of encoding, before any SWR event.

## 5. The inhibition and gain sweep: no attractor regime anywhere in the plane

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

## 6. What would make the patterns attractors

Not attempted here, in rough order of how much they change:

1. **A cue that depolarizes broadly.** Deliver subthreshold input to all 25 cells and suprathreshold to the
   cue, which is what the SWT trigger effectively does, and ask the random-against-pattern question again.
   The sweep makes this the most promising remaining variant: the trigger's regime is the one where the
   weights demonstrably act (§2.2), and the focal cue never enters it.
2. **Denser or stronger encoding.** 600 P1 synapses over 25 cells with W ≈ 1.6 inside a pattern may be below
   what an attractor needs; the classical estimates would say so. 25 cells is small for an attractor network
   under any analysis, and this may be the whole of it.
3. **Inhibition that tracks activity.** The sweep varies a fixed scale, so inhibition cannot grow with the
   burst and cannot hold a partial assembly at a stable size. Feedback inhibition is the standard way a
   network gets a regime between silence and ignition, and this circuit has none.

## 6. Reproducing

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

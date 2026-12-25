# Four downscaling processes in tinyCA3: D3, D2, D5 and D6

23 December 2026. Process numbers follow [the plasticity process list](../docs/plasticity_processes_2026-12-22.md).
Earlier today: [uniform D3](D3_REPLAY_DOWNSCALING_2026-12-23.md).

## What was added

| Process | Rule in the model | Flag | Default |
|---|---|---|---|
| **D3** replay downscaling, selective (phase 2) | After each replay event, a synapse whose pre cell fired and post cell did not has its scale s pulled toward 0.75 by η·f(W) per pre spike, with η = 0.2 and f(W) = clip((1.5 − W)/0.5, 0, 1). Synapses at W ≥ 1.5 (captured) are spared. | `--downscale`, `--d3-wmax` | **on** (η 0.2, W_max 1.5) |
| **D2** tonic presynaptic A1R inhibition | Release probability U of the recurrent synapses × 0.85 (Mitchell et al. 1993), with the response normalised to the original U, so the first response of a train is 15% smaller. | `--a1r 0.15` | off |
| **D5** depotentiation | A positive tag set ≤ 15 min before low-frequency stimulation is reset to 0 on synapses whose pre cell got ≥ 10 pulses (Sajikumar & Frey 2004). The stimulation is a protocol, not a model process: 1 Hz × 30 pulses onto the X cells, 5 min after encoding. | `--lfs --d5` | off |
| **D6** heterosynaptic depression | In each episode (each pattern presentation, each replay event, the LFS block), a post cell with ≥ 2 inputs potentiated has its inputs from silent cells lowered by 0.5 × the summed potentiation, shared among them (floor T̃ ≥ −0.9) (Oh et al. 2015). The 0.5 is my choice, not a measured value. | `--d6 0.5` | off |

Code: [downscale.py](../downscale.py) (D3), [depression.py](../depression.py) (D5, D6), [run_pilot.py](../run_pilot.py) (D2, the LFS protocol, the calls), tests in [tests/test_depression.py](../tests/test_depression.py).

## Phase 2: D3 made selective (bench, seed 1, change of s over four epochs)

| η, W_max | X | + | X→+ | = | ‖ | none |
|---|---|---|---|---|---|---|
| 0.1, uniform (earlier today) | −19.7% | −14.5% | −18.4% | −17.6% | −15.8% | −17.7% |
| 0.12, 1.5 | −0.1% | −0.1% | −0.1% | −16.5% | −14.8% | −17.8% |
| 0.15, 1.5 | −0.1% | −0.1% | −0.2% | −18.2% | −16.1% | −19.1% |
| **0.2, 1.5 (chosen)** | **−0.2%** | **−0.1%** | **−0.2%** | **−20.2%** | **−17.6%** | **−20.5%** |
| 0.15, 1.6 | −2.4% | −3.5% | −5.0% | −18.6% | −16.4% | −19.3% |

Target was untagged ≈ −20%, captured < −5%. W_max 1.5 sits just under the captured weights (~1.55–1.75), so the sparing is close to all-or-none.

## Main runs: each process with and without it (STC condition, seeds 1–5)

Each process is compared with the same seeds without it. D5 is compared with the LFS protocol alone, so the stimulation itself is not counted as D5.

### When each process acts

The run is: encoding (0–14 s), then 30 min of no activity, then four replay epochs at 0.5, 1.5, 3 and 6 h, each with
20 events 90 s apart (30 min), then slow decay to 8 h. The time axis of Figure 1 starts 1 min into the run.

| Process | When it acts | Mark in Figure 1 |
|---|---|---|
| D2 | Always: release is lower throughout, encoding and replay included | purple bar over the whole run |
| D3 | After each of the 80 replay events | teal strips over the four epochs |
| D5 | Once, at the LFS block, 5.2–5.7 min (30 pulses onto the X cells) | red square and dotted line |
| D6 | At each pattern presentation during encoding (before the axis starts), and after each replay event (and the LFS block when it is on) | brown strips over the four epochs |


**D2 correction (24 December).** The first version of D2 lowered U only. The synapse divides each response by
its own U (`scale = rel / U` in `neuron/TMExp2SynNMDA_STC.mod`), so that left the first response of a train
unchanged and only made the synapse facilitate a little more. D2 now lowers U and multiplies the weight by the
same factor (`Circuit.set_release_scale`), so the response is rel / U of the original U. The D2 and all-four
runs were redone with the fix; the faulty runs are kept in `results/layout_B/seeds/d2_U_normalised_bug/`.

Figure 1 has one row per comparison and three columns: the STC synapses, X (DA) and + (5-HT); the control
synapses, =, ‖ and none; and the difference with − without, paired by seed, on the row's own scale. Rows: a–c D3,
d–f D2, g–i D5, j–l D6 at η 0.5, m–o D6 at η 0.25, p–r all four. One legend at the bottom lists every colour,
line style and process strip.

![weight dynamics](../results/layout_B/fig_depression_compare.png)

**Figure 1.** Each row compares two runs per seed, one with the process and one without it (same wiring, encoding, replay triggers and noise). Mean W of each synapse class with the process (solid, band = min–max over 5 seeds) and without it
(dashed); right column, the difference. The coloured strips along the top show when the process acts in the run with it; the run without it never has it. So the right column is not D2 (or D3, D5, D6) switching on: it is how far the two runs drift apart. In g–i the
dashed run also gets the LFS block; only the tag reset (D5) differs. D6's effect at encoding is already there at
the first point of j–o: the solid curves start lower.

![change at 8 h](../results/layout_B/fig_depression_summary.png)

**Figure 2.** W at 8 h with the process relative to without it, per class. Each group is a row of Figure 1 (its
panels are named under it); small numbers count the seeds (of 5) where W ended lower.

W at 8 h (mean of 5 seeds; in brackets, seeds lower with the process):

| | X (DA) | + (5-HT) | = | ‖ | none | captured − uncaptured |
|---|---|---|---|---|---|---|
| without any | 1.542 | 1.546 | 1.006 | 1.006 | 1.001 | 0.531 |
| **D3** selective | 1.559 (1/5) | 1.560 (0/5) | 0.834 (5/5) | 0.851 (5/5) | 0.822 (5/5) | **0.709** |
| **D2** | 1.568 (0/5) | 1.576 (0/5) | 1.007 | 1.007 | 1.003 | 0.554 |
| **D5** (vs LFS alone, 1.534 / 1.548) | **0.997** (5/5) | 1.509 (5/5) | 1.006 | 1.006 | 1.001 | **0.246** |
| **D6**, η 0.5 | 1.440 (5/5) | 1.468 (5/5) | 1.004 | 1.003 | 0.998 | 0.397 |
| **D6**, η 0.25 | 1.494 (5/5) | 1.508 (5/5) | 1.005 | 1.005 | 1.000 | 0.475 |
| **all four** (D6 at 0.5) | **0.807** (5/5) | 1.414 (5/5) | 0.834 (5/5) | 0.849 (5/5) | 0.826 (5/5) | 0.234 |

Replay events (5 seeds, 80 each) in which a stored pattern was replayed (X, + or both), and mean active cells
per event: without any 108 (8.5 cells); D3 70; D2 62 (7.6 cells).

## What each one does

- **D3 (selective) does what uniform D3 could not** (Fig. 1a–c). Control synapses lose 16–18% by 8 h, in steps
  at each replay epoch. The STC synapses are untouched; they even end ~1% higher. The captured − uncaptured gap
  grows from 0.53 to 0.71 (5/5 seeds). Replay is weaker in general: X and + replays go 108 → 70.
- **D2 (fixed) weakens replay and, through it, slightly raises the stored weights** (Fig. 1d–f). With the
  first response 15% smaller, the control synapses start ~0.01 higher (less depression at encoding) and converge
  to the same value. Replay is weaker: 7.6 instead of 8.5 active cells per event, and stored patterns replay 62
  times instead of 108. The STC synapses end 2–3% higher (5/5 seeds), and the rise begins at the replay epochs.
  The likely reason, not tested directly: fewer replay events mean fewer calcium excursions into the
  depression range on the captured synapses. D2 cannot act on the weights more directly in this model: the
  presynaptic calcium jump c_pre does not depend on release, so less transmitter changes plasticity only
  through less postsynaptic firing.
- **D5 erases what it is aimed at** (Fig. 1g–i). The X synapses (and X→+, which share the X pre cells) fall
  from 1.6 to 1.0 at 5 min and never recover: the tag is gone before the PRP arrives, so nothing is captured.
  The + memory loses 2.5% (it shares post cells with X). "none" drops too: those are X cells' synapses onto
  cells outside both patterns, tagged at encoding. Control classes are otherwise untouched.
- **D6 trims the STC synapses most** (Fig. 1j–o). At encoding, cells potentiated in one pattern depress their
  inputs from silent cells, often the cross-pattern inputs. At η 0.5, X and + lose 5–7% and the cross-pattern
  inputs 11–13%; at η 0.25 roughly half of that: X and + lose 2.5–3%, the cross-pattern inputs 4–5%. In
  both, the control synapses start lower (the twin patterns at 1.25 instead of 1.42 at η 0.5, 1.33 at η 0.25)
  and reach the same value by 8 h, because their tags decay anyway. η 0.25 keeps half of the early trim of
  the controls at half the cost to the stored weights.
- **All four together** (Fig. 1p–r; D6 at 0.5): X is erased by D5 and then, being no longer spared (W < 1.5),
  downscaled by D3 to 0.81, below the untagged level. + survives at 1.41. Controls end at 0.83–0.85. The
  capture contrast falls to 0.23, almost all of it from D5 erasing X. The fixed D2 changes these numbers by
  less than 0.01 from the faulty version.

## Open points

- D2 and D6 strengths are free choices (0.15 from Mitchell 1993's range; η mine). η 0.25 for D6 halves its cost
  to the stored weights.
- D2 acts only through firing, because the calcium rule takes a fixed c_pre per presynaptic spike. Making c_pre
  scale with release would let A1R lower NMDA calcium directly, as in the biology. Done on 25 December, with D2, D5 and D6 rerun on top of
  D3: [DOWNSCALING_D2_D5_D6_ON_D3_2026-12-25.md](DOWNSCALING_D2_D5_D6_ON_D3_2026-12-25.md).
- D5 only acts with the LFS protocol; in the default runs nothing triggers it.
- D3 and D2 both lower replay of the stored patterns; whether that matters depends on what replay should drive
  next.
- D2, D5 and D6 stay options, off by default (decided 24 December); only D3 selective is on.

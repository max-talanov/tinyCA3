# Four downscaling processes in tinyCA3: D3, D2, D5 and D6

23 December 2026. Process numbers follow [the plasticity process list](../docs/plasticity_processes_2026-12-22.md).
Earlier today: [uniform D3](D3_REPLAY_DOWNSCALING_2026-12-23.md).

> **Correction, 24 December: the D2 results below are wrong and are being rerun.** The synapse normalises each
> response by its own release probability (`scale = rel / U` in `neuron/TMExp2SynNMDA_STC.mod`), so lowering U
> alone left the first response of a train unchanged and only made the synapse facilitate a little more. D2 now
> lowers U and scales the weight by the same factor (`Circuit.set_release_scale`), so the response is rel / U
> of the original U. The D2 and "all four" rows (Fig. 1c, d and i, j; the D2 and all-four lines of the table)
> come from the faulty version; their runs are kept in `results/layout_B/seeds/d2_U_normalised_bug/`. A
> weaker D6 (η 0.25) is being run at the same time. This report will be updated when the reruns finish.

## What was added

| Process | Rule in the model | Flag | Default |
|---|---|---|---|
| **D3** replay downscaling, selective (phase 2) | After each replay event, a synapse whose pre cell fired and post cell did not has its scale s pulled toward 0.75 by η·f(W) per pre spike, with η = 0.2 and f(W) = clip((1.5 − W)/0.5, 0, 1). Synapses at W ≥ 1.5 (captured) are spared. | `--downscale`, `--d3-wmax` | **on** (η 0.2, W_max 1.5) |
| **D2** tonic presynaptic A1R inhibition | Release probability U of the recurrent synapses × 0.85 (Mitchell et al. 1993). | `--a1r 0.15` | off |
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

Figure 1 has one row per process (a–b D3, c–d D2, e–f D5, g–h D6, i–j all four). The left column shows the STC
synapses, X (DA) and + (5-HT), and the right column the control synapses, =, ‖ and none.

![weight dynamics](../results/layout_B/fig_depression_compare.png)

**Figure 1.** Mean W of each synapse class with the process (solid, band = min–max over 5 seeds) and without it
(dashed). The coloured strips along the top show when the process acts. In e–f the dashed run also gets the LFS
block; only the tag reset (D5) differs. D6's effect at encoding is already there at the first point of g–h:
the solid curves start lower.

![change at 8 h](../results/layout_B/fig_depression_summary.png)

**Figure 2.** W at 8 h with the process relative to without it, per class. Each group is a row of Figure 1 (its
panels are named under it); small numbers count the seeds (of 5) where W ended lower.

W at 8 h (mean of 5 seeds; in brackets, seeds lower with the process):

| | X (DA) | + (5-HT) | = | ‖ | none | captured − uncaptured |
|---|---|---|---|---|---|---|
| without any | 1.542 | 1.546 | 1.006 | 1.006 | 1.001 | 0.531 |
| **D3** selective | 1.559 (1/5) | 1.560 (0/5) | 0.834 (5/5) | 0.851 (5/5) | 0.822 (5/5) | **0.709** |
| **D2** | 1.530 (5/5) | 1.538 (4/5) | 1.005 | 1.006 | 1.001 | 0.521 |
| **D5** (vs LFS alone, 1.534 / 1.548) | **0.997** (5/5) | 1.509 (5/5) | 1.006 | 1.006 | 1.001 | **0.246** |
| **D6** | 1.440 (5/5) | 1.468 (5/5) | 1.004 | 1.003 | 0.998 | 0.397 |
| **all four** | **0.800** (5/5) | 1.428 (5/5) | 0.828 (5/5) | 0.844 (5/5) | 0.817 (5/5) | 0.239 |

## What each one does

- **D3 (selective) does what uniform D3 could not** (Fig. 1a, b). Control synapses lose 16–18% by 8 h, in steps at each replay epoch. The STC synapses are untouched; they even end ~1% higher. The captured − uncaptured gap grows from 0.53 to 0.71 (5/5 seeds). Replay is weaker in general: X + + single-pattern events, all seeds, go 92 → 64, and = + ‖ go 20 → 11.
- **D2 is almost invisible** (Fig. 1c, d). A 15% cut of release lowers the potentiation at encoding a little (the dashed and solid control curves part by ~0.03 at the start), but everything decays to 1 by 8 h and the STC synapses end ~1% lower. With this calcium rule, U×0.85 is too weak to matter.
- **D5 erases what it is aimed at** (Fig. 1e, f). The X synapses (and X→+, which share the X pre cells) fall from 1.6 to 1.0 at 5 min and never recover: the tag is gone before the PRP arrives, so nothing is captured. The + memory loses 2.5% (it shares post cells with X). "none" drops too: those are X cells' synapses onto cells outside both patterns, tagged at encoding. Control classes are otherwise untouched. This is the expected behaviour of depotentiation: a specific, input-tied erasure of a fresh tag.
- **D6 trims the STC synapses most** (Fig. 1g, h). At encoding, cells that are potentiated in one pattern depress their inputs from the silent cells, which often are the cross-pattern inputs (X→+, +→X lose 11–13%), and X and + themselves lose 5–7% through overlapping episodes. Control classes are hardly lower at 8 h because their early tags decay anyway; the visible effect there is in the first hours (the twin patterns start at 1.25 instead of 1.42).
- **All four together** (Fig. 1i, j): X is erased by D5 and then, being no longer spared (W < 1.5), downscaled by D3 to 0.80, below the untagged level. + survives at 1.43. Controls end at 0.82–0.84. The capture contrast falls to 0.24, almost all of it from D5 erasing X.

## Open points

- D2 and D6 strengths are free choices (0.15 from Mitchell 1993's range; 0.5 mine). D6 at 0.5 costs the STC synapses 5–13%; a weaker η would keep the twin-pattern trim and spare more.
- D5 only acts with the LFS protocol; in the default runs nothing triggers it. Its meaning is "a memory can be erased within 15 min", and the result shows that the model does this.
- D3 lowers replay counts of the captured patterns by about a third; whether that matters depends on what replay is supposed to drive next.
- I left D2, D5 and D6 off by default; only D3 selective is on.

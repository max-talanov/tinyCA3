# D2, D5 and D6 on top of D3, with c_pre scaled by release for D2 (2026-12-25)

This report follows [DOWNSCALING_D2_D3_D5_D6_2026-12-23.md](DOWNSCALING_D2_D3_D5_D6_2026-12-23.md). That report
compared each process with no process at all. Selective D3 is on by default in the main runs, though, so here
D2, D5 and D6 are each compared with D3 on in both runs. The process numbering is from
[plasticity_processes_2026-12-22.md](../docs/plasticity_processes_2026-12-22.md).

There are two changes since 23 December:

1. **c_pre scales with release for D2.** Before, the calcium jump per presynaptic spike, c_pre, was the same
   whatever the release probability, so D2 could reach the tag rule only through lower firing.
   `Circuit.set_release_scale(f)` now multiplies c_pre by the same factor as U and the weight. At the D2 value
   of a1r = 0.15, c_pre goes from 0.6 to 0.51. Fewer released vesicles means less NMDA calcium per spike, as in
   the biology. `tests/test_release_scale.py` checks that U, the weight and c_pre scale together. The 23
   December D2 and all-four runs, made without this, are kept in `results/layout_B/seeds/d2_no_cpre_scaling/`.
2. **D3 is on in both runs** of the D2, D5 and D6 rows.

## Runs

Every run is the STC condition of the main runs (`run_pilot.py --light --mod-min 10 --gate 30`), layout B,
seeds 1–5. D3 is selective (η 0.2, W_max 1.5) and on by default. The 30 new runs:

| Row (Fig. 1) | Run with the process | Run without it |
|---|---|---|
| a–c: D3 | D3 (default) | `--downscale 0` (no process) |
| d–f: D2 on D3 | `--a1r 0.15` | D3 |
| g–i: D5 on D3 | `--lfs --d5` | `--lfs` (same stimulation) |
| j–l: D6 on D3, η 0.5 | `--d6 0.5` | D3 |
| m–o: D6 on D3, η 0.25 | `--d6 0.25` | D3 |
| p–r: all four | `--a1r 0.15 --lfs --d5 --d6 0.5` | `--downscale 0` (no process) |

The first and last rows are against no process at all; the D3 row reuses the runs of 23 December.

![Figure 1](../results/layout_B/fig_depression_compare_d3on.png)

**Figure 1.** Each row compares two runs per seed, one with the process and one without it (same wiring,
encoding, replay triggers and noise). Mean W of each synapse class with the process (solid, band = min–max over
5 seeds) and without it (dashed). Left: the captured STC synapses X (DA) and + (5-HT). Middle: the control
synapses, the twin patterns = and ‖ that no modulator reached, and "none" (cells never presented together).
Right: the difference, with − without, paired by seed, each row on its own scale. The strips along the top mark
when each process acts. Pale teal (rows 2–5) marks D3 acting in both runs of the row. The other strip colours
mark a process acting only in the run with it. Time is on a log axis from 1 min after encoding to 8 h.

![Figure 2](../results/layout_B/fig_depression_summary_d3on.png)

**Figure 2.** Change of W at 8 h, run with the process against the run without it, for each synapse class,
including the cross-pattern synapses X→+ and +→X. Small numbers give the seeds (of 5) in which the class ended
lower with the process.

## W at 8 h

Mean W at 8 h over 5 seeds: run without the process → run with it (seeds lower, of 5). The last column is the
capture contrast, mean of the captured classes (X, +, X→+, +→X) minus mean of the uncaptured ones (=, ‖, =→‖, ‖→=).

| Row | X | + | X→+ | +→X | = | none | Contrast |
|---|---|---|---|---|---|---|---|
| D3 (vs none) | 1.542 → 1.559 (1) | 1.546 → 1.560 (0) | 1.530 → 1.539 | 1.528 → 1.539 | 1.006 → 0.834 (5) | 1.001 → 0.822 (5) | 0.53 → 0.71 |
| D2 on D3 | 1.559 → 1.561 (3) | 1.560 → 1.571 (3) | 1.539 → **1.292** (5) | 1.539 → **1.286** (5) | 0.834 → 0.833 | 0.822 → 0.822 | 0.71 → 0.59 |
| D5 on D3 | 1.548 → **0.796** (5) | 1.559 → 1.522 (5) | 1.532 → **0.816** (5) | 1.536 → 1.504 (5) | 0.834 → 0.836 | 0.822 → 0.824 | 0.70 → 0.32 |
| D6 on D3, η 0.5 | 1.559 → 1.405 (5) | 1.560 → 1.455 (5) | 1.539 → 1.229 (5) | 1.539 → 1.271 (5) | 0.834 → 0.829 (5) | 0.822 → 0.820 | 0.71 → 0.51 |
| D6 on D3, η 0.25 | 1.559 → 1.501 (5) | 1.560 → 1.509 (5) | 1.539 → 1.427 (5) | 1.539 → 1.440 (5) | 0.834 → 0.831 (5) | 0.822 → 0.821 | 0.71 → 0.63 |
| All four (vs none) | 1.542 → **0.811** (5) | 1.546 → 1.574 (1) | 1.530 → 0.819 (5) | 1.528 → 1.178 (5) | 1.006 → 0.836 (5) | 1.001 → 0.796 (5) | 0.53 → 0.26 |

Replay of the stored patterns: the number of events (80 per seed, 400 in all) in which X or + was replayed, and
the mean number of active cells per event. These are counted per event, so they are not comparable with the
counts in the 23 December report.

| | none | D3 | D3 + D2 | D3 + LFS | D3 + D5 | D3 + D6 η 0.5 | D3 + D6 η 0.25 | all four |
|---|---|---|---|---|---|---|---|---|
| events with X or + | 79 | 59 | 37 | 61 | 44 | 49 | 53 | 31 |
| of which X | 24 | 17 | 6 | 17 | 6 | 12 | 14 | 2 |
| active cells per event | 8.5 | 7.7 | 6.5 | 7.7 | 7.3 | 7.2 | 7.4 | 6.2 |

## What each one does on top of D3

- **D2 now reaches the tag rule** (Fig. 1d–f). With c_pre × 0.85, there is less calcium at encoding and the tags
  are weaker, so every class starts lower 1 min after encoding: X and + by 0.07, the twins by 0.19, "none" by
  0.33. Before the c_pre change, D2's effect at encoding was invisible. The controls and the X and + synapses
  are back to their D3 values by 8 h: the controls because their tags decay and D3 pulls them all to the same
  floor; X and + because their capture still brings them above 1.5. **The cost falls on the cross-pattern
  synapses X→+ and +→X: −16% by 8 h, 5/5 seeds.** Their weaker tags capture less (z of X→+ at 8 h: 0.37
  instead of 0.51 in seed 1). That leaves them below D3's sparing threshold of 1.5, and D3 then pulls them
  down at every replay epoch. Replay of the stored patterns drops from 59 to 37 events. Before the c_pre change
  (and with D3 off), the same D2 had brought it from 79 to 53.
- **D5 erases X, and D3 then takes it below baseline** (Fig. 1g–i). LFS onto the X cells at 5 min removes their
  tags before the PRP arrives. X falls to 1.0 and, no longer spared, is downscaled by D3 at each epoch to 0.80
  (−49%). Without D3 it stayed at 1.0. X→+ shares the X pre cells and follows. + loses 2.4%; the controls are
  untouched.
- **D6 costs more with D3 on** (Fig. 1j–o). At η 0.5: X −10%, + −7%, cross-pattern −17 to −20%, against −7%,
  −5% and −11 to −13% with D3 off. D6 trims the captured synapses at encoding. Those that end below 1.5 lose part
  of D3's sparing and are downscaled at replay, so D3 amplifies D6's loss. η 0.25 keeps the cost small: X −3.7%,
  + −3.3%, cross-pattern −6 to −7%. The controls lose another 0.5% on top of D3's 16–18%.
- **All four** (Fig. 1p–r): X is erased (0.81) and X→+ with it (0.82). + ends 2% higher than with no process
  (1.574). With the old D2, it lost 9% (1.414). With c_pre scaled, the potentiation at encoding is smaller, so
  D6, which takes a share of the summed potentiation, depresses less. + then stays above 1.5 and D3 spares it.
  +→X falls by 23%. The controls end at 0.80–0.85. The capture contrast drops from 0.53 to 0.26, mostly from D5
  erasing X.

## D2 with D3 off (added 2026-12-28)

The same D2 (release and c_pre × 0.85), run against no process at all (`--downscale 0 --a1r 0.15` vs
`--downscale 0`, seeds 1–5). The old D2 of 23 December, without the c_pre scaling, is shown for comparison.

| | X | + | X→+ | +→X | = | ‖ | none | Contrast | Replays with X or + | Active cells |
|---|---|---|---|---|---|---|---|---|---|---|
| no process | 1.542 | 1.546 | 1.529 | 1.528 | 1.006 | 1.006 | 1.001 | 0.53 | 79 | 8.5 |
| D2, c_pre scaled | 1.555 (2) | 1.568 (2) | **1.383** (5) | **1.389** (5) | 1.004 (5) | 1.004 (5) | 0.998 (5) | 0.47 | 41 | 7.1 |
| D2 old, c_pre fixed | 1.568 (0) | 1.576 (0) | 1.546 | 1.548 | 1.007 | 1.007 | 1.003 | 0.55 | 53 | 7.6 |

W at 8 h, mean of 5 seeds (seeds lower than with no process, of 5).

- **The pattern is the same as with D3 on, but milder.** The tags are weaker at encoding. One minute after
  encoding, the twins are at 1.23 instead of 1.42 and "none" at 0.91 instead of 1.24. By 8 h the controls and
  X and + are back at their usual values: X and + end 1% higher, as with the old D2. The cross-pattern
  synapses end **9% lower** (1.38 vs 1.53, 5/5 seeds), against 16% lower with D3 on. So D3 roughly doubles
  D2's cost to the cross-pattern synapses, by downscaling them once they sit below W 1.5.
- **The c_pre scaling is what makes D2 matter.** Without it (old D2) nothing was lower at 8 h. With it, the
  capture contrast drops from 0.53 to 0.47 and stored-pattern replays halve (79 → 41).

## Open points

- D2's strength (0.15, Mitchell et al. 1993) and the linear scaling of c_pre with U are choices. In the biology
  NMDA calcium scales with glutamate release, but not necessarily one-for-one.
- With D3 on, the outcome depends on whether a synapse ends above or below W_max = 1.5. Anything that weakens
  a captured synapse at encoding (D2 on cross-pattern synapses, D6, D5) gets amplified by D3. W_max is
  therefore the most sensitive D3 parameter for these combinations.
- D5 still acts only with the LFS protocol; nothing in the default runs triggers it.

Script: `depression_compare.py --d3on` (writes `results/layout_B/depression_compare_d3on.json` and the two
figures). The figures of 23 December are unchanged.

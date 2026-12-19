# Reading the figures by role: DA, 5-HT, their combination, and the control (report of 2026-12-19)

Every tinyCA3 figure is now coloured by what a curve *is* rather than by how warm it looks. This report fixes
the code, redraws the three current figures in it, and says what became visible once the control curves could
be seen. It adds no simulation: every number here is from the runs of
[2026-12-18](VOLUME_TRANSMISSION_AND_5HT7_2026-12-18.md), which derives them and should be read for the
mechanism. What is new is that the figures no longer hide the line everything else is measured against.

## Summary

| Question | Answer |
|---|---|
| Why change the colours? | The control curves were the least visible lines in every figure: the two lightest greys of the palette, thinner than the modulated curves, and drawn underneath them. |
| What is the code now? | Orange-red DA, blue 5-HT, lilac a combination of the two, grey the control, green STP only. |
| Did any number change? | No. The figures are redrawn from the same `.pkl` and `.json` files; no simulation was re-run. |
| What did the controls turn out to show? | Under volume transmission they are not controls at all. They capture, reaching W ≈ 1.32 against 1.006 under the pattern reach. |
| So what remains of specificity? | A graded ordering that follows tag amplitude, not an on/off contrast. The twin difference falls from 0.54 to 0.20. |
| Is the 5-HT1A/5-HT7 interaction a mechanism or one operating point? | The 120-run sweep came back: it holds at drive 0.05 (5/5 seeds) and at no other drive up to 0.10. No gradual onset, so no mechanism is established; §4. |
| What is still open? | Where the boundary actually lies — it is at or below 0.05, below this grid. Also 5-HT7's sAHP action, κ_5HT, and the no-replay arm under volume; §4. |

## 1. The colour code

`palette.py` holds it, and every figure script imports from there, so the code cannot drift between figures.

| Colour | Meaning | Constants |
|---|---|---|
| orange-red | DA: the DA pattern and DA-gated synapses. Light orange for DA-gated synapses running from the 5-HT pattern onto the DA pattern (+→X). | `DA`, `DA2` |
| blue | 5-HT: the 5-HT pattern and 5-HT-gated synapses. Light blue for 5-HT-gated synapses from the DA pattern onto the 5-HT pattern (X→+). Also the two receptors: 5-HT1A blue, 5-HT7 light blue, both being 5-HT. | `HT`, `HT2`, `HT_1A`, `HT_7` |
| lilac | A combination: DA together with 5-HT, or the two 5-HT receptors together. | `MODU`, `MIXW`, `HT_BOTH` |
| grey | The control: patterns, classes and cells no modulator reaches. Black for synapses between cells never presented together. | `C1`, `C2`, `C12`, `C21`, `U6`, `NONE`, `CTRL` |
| green | STP only (`--no-stc`). | `COLD` |

Two consequences worth recording, because both change older figures:

**Blue used to mean "STP only".** That collides with 5-HT, so STP only moved to green. `stc_compare.py` and
`report_1130_figs.py` are the users; `report_1130_figs.py` keeps its own local copy of the old constants, so
the figures of the 2026-11-30 report still render in the old code and should be read with it.

**The default line cycle is no longer warm.** It was a run of reds and oranges, chosen when warm meant
"modulated". Under this code an unstyled line in that cycle would read as DA. It is now a set of browns,
greens and teals that sits outside the code, so a line that carries no modulator meaning cannot claim one.
Per-seed curves follow the same principle and are drawn in grey: a seed is not a modulator.

## 2. Why the controls were invisible

Three choices compounded. The two unmodulated cross-pattern classes were `#9a9a9a` and `#bdbdbd`, near the
top of the grey range; the control classes were drawn at `lw=1.2` against `lw=1.6` for the modulated ones; and
they were plotted first, so every modulated curve was drawn over them. The fix is the inverse of each: the
greys are darkened (`#787878`, `#949494`), controls are drawn last with `zorder` above the rest, and in the
time-course panel they are drawn heavier than the curves they are being compared against.

This is not only cosmetic. A control that cannot be seen cannot be checked, and §3 is a claim that can only be
read off the control curves.

## 3. The figures as they now read

### 3.1 Volume transmission against the pattern reach

![Two panels. (a) W at 8 h per synapse class as grouped bars in three conditions: pattern reach in grey, volume reach in light lilac, volume with both 5-HT receptors in dark lilac. The modulated classes X, +, X→+ and +→X are near 1.5 in all three conditions. The former controls =, ‖, =→‖ and never-co-presented sit flat at 1.00 under the pattern reach but rise to between 1.16 and 1.33 under both volume conditions. (b) Time course from 0.5 to 8 h: X in orange-red and its twin = in grey, with line style carrying the reach. The orange-red X curves nearly coincide across conditions, while the grey twin falls to 1.0 under the pattern reach and holds near 1.31 under volume.](../results/layout_B/fig_volume_ht7_comparison.png)

Panel (b) is the one the recolouring changed most. It used to draw the twin as a dashed line in the
condition's own colour, which put a control in a modulated colour and made the comparison harder to see than
the conditions being compared. Colour now carries the role — orange-red X against grey = — and the line style
carries the reach.

W at 8 h, mean of 5 seeds:

| Condition | X | + | X→+ | +→X | = | ‖ | =→‖ | never co-presented |
|---|---|---|---|---|---|---|---|---|
| pattern reach | 1.542 | 1.546 | 1.530 | 1.528 | 1.006 | 1.006 | 1.004 | 1.001 |
| volume | 1.519 | 1.520 | 1.491 | 1.490 | 1.319 | 1.320 | 1.188 | 1.163 |
| volume + 5-HT1A + 5-HT7 | 1.525 | 1.524 | 1.501 | 1.501 | 1.321 | 1.330 | 1.184 | 1.169 |

The grey row of panel (a) is flat at 1.00 and the lilac rows are not. That is the result: under the pattern
reach the "controls" were not unmodulated cells behaving as unmodulated cells, they were cells denied PRPs by
a delivery assumption. Nine of 25 pyramidal cells made PRPs under the pattern reach; under volume, all 25 do.

### 3.2 Specificity after the change

What survives is an ordering, not a separation: X and + at 1.52, X→+ and +→X at 1.49, = and ‖ at 1.32, =→‖ at
1.19, never-co-presented at 1.16. It follows tag amplitude, which is what the "activity tags, DA captures"
rule predicts — the tags decide which synapses rise, and the modulator only decides whether anything can be
captured at all. The twin difference falls from 0.54 to 0.20. Under the PRP block every class returns to w₀
(≤ 1.002 twin difference), so the 1.32 is genuine capture and not a leak in the readout.

### 3.3 The weak-drive regime

![Three panels. (a) tag of X→+ at the end of encoding against mossy-fibre scale on a log axis, four curves: no receptor in thick grey drawn on top, 5-HT1A blue, 5-HT7 light blue, both lilac. The curves coincide from scale 1.0 down to 0.1 and separate only at 0.05, where 5-HT1A alone falls to 0.428 and both together reach 0.470 above the grey control. (b) W of X→+ at 8 h across the four combinations, one grey line per seed with the mean in black and square markers in each combination's colour: every seed makes the same V, down at 5-HT1A only and back up with both. (c) paired change at 8 h per class: 5-HT1A lowers X→+ by 0.041 and raises = by 0.024, 5-HT7 alone is small and negative, both together positive on X→+.](../results/layout_B/fig_weak_drive_vol.png)

In panel (a) the control is now the thick grey line on top, so the single point where the receptors leave it
is visible as a separation from a line rather than as four tangled curves. W of X→+ at 8 h, 5 seeds:

| Receptors | W | Δ vs none | seeds sharing the sign |
|---|---|---|---|
| none | 1.4369 | — | — |
| 5-HT1A only | 1.3964 | −0.0405 | 5/5 |
| 5-HT7 only | 1.4300 | −0.0069 | 5/5 |
| both | 1.4425 | +0.0056 | 3/5 |

The sum of the single effects would be −0.047; the measured pair is +0.006. §4 is about whether that is real.

### 3.4 The class figure

![Two stacked panels over time on a log axis, from the start of encoding to 8 h. Top panel, 10 min plus trigger: X in orange-red and + in blue rise to about 1.7 and settle near 1.52, with X→+ in light blue and +→X in light orange just below them; the unmodulated twins = and ‖ in grey sit at about 1.32, clearly separated and readable, and never-co-presented in black dash-dot at 1.17. Bottom panel, PRP block: every class, modulated and control alike, decays to 1.0.](../results/layout_B/fig_B1_classes_vol_girk_ht7.png)

The grey band between the modulated classes and the black never-co-presented line is the graded capture of
§3.2. In the old colours those greys were at the edge of visibility, which is why the previous report stated
the effect in a table but the figure did not show it.

## 4. What is still open

The claim in §2.6 of the 2026-12-18 report — that 5-HT1A and 5-HT7 combine to less than the sum of their
single effects, because 5-HT1A hyperpolarizes the cell into the range where the Ih shift has leverage — rests
on **a single drive value**, 0.05. If the mechanism is real the interaction should appear gradually as drive
falls and the cell approaches threshold; if it is an artifact of one operating point it will be erratic.

The sweep that decides this covers drive 0.05 to 0.10 in six steps, volume reach, all four receptor
combinations, five seeds: 120 encoding-only runs. It finished on 2026-12-19 at 13:39, in 1 h 43 min.

![Figure W3: three panels across mossy-fibre scale 0.05 to 0.10. (a) the tag of X→+ at the end of encoding for
the four receptor combinations, with SEM bars: all four rise from about 0.44-0.46 at the weak end to 0.490 at
0.10, where they converge on a single point; the grey no-receptor control runs through the middle and only
5-HT1A at 0.05 (0.420) sits clearly below it. (b) the paired change against no receptors: the dashed additive
prediction swings between -0.045 and +0.026, while the lilac measured pair stays within +0.000 to +0.009
across the whole stretch. (c) the interaction term: +0.052 at 0.05 with all five seeds sharing its sign, then
within ±0.018 of zero at every other drive with only one to three seeds of five sharing the
sign.](../results/layout_B/fig_weak_drive_fine.png)

**The interaction does not come on gradually; it exists at 0.05 and nowhere else in this stretch.** Paired
within seed, the interaction term (both − 5-HT1A − 5-HT7) in the tag of X→+ is:

| drive | 0.05 | 0.06 | 0.07 | 0.08 | 0.09 | 0.10 |
|---|---|---|---|---|---|---|
| interaction | **+0.0518** | −0.0110 | −0.0040 | +0.0074 | −0.0170 | +0.0007 |
| SEM | 0.0078 | 0.0070 | 0.0064 | 0.0143 | 0.0188 | 0.0013 |
| seeds sharing the sign | **5/5** | 3/5 | 1/5 | 3/5 | 1/5 | 2/5 |

Only 0.05 has a sign that every seed agrees on, and it is the one point the 2026-12-18 claim already rested
on. So this sweep **reproduces that result over five fresh seeds** — which the single 8 h run could not
establish — but it does **not** support the mechanism's prediction of a gradual onset. Whatever the boundary
is, it lies at or below 0.05, outside the grid, and locating it needs a sweep downward rather than upward.

A second reading of the same data undercuts the search itself: above 0.05 the **single-receptor effects do not
hold their own sign across seeds**. 5-HT1A alone swings −0.043, +0.021, −0.001, −0.018, +0.019, −0.000 over
the six drives, and 5-HT7 alone stays within ±0.011. There is nothing stable there for the two to interact
with, so the erratic interaction at 0.06-0.10 is the expected consequence of differencing three noisy
quantities, not evidence against the mechanism.

The quietest curve in panel (b) is the measured pair: with both receptors the change against no receptors is
+0.000 to +0.009 at every drive, while the additive prediction swings over a range six times larger. Taken at
face value, the two receptors together leave the tag almost exactly where it was — the Gi-coupled and
Gs-coupled arms cancel — and it is each receptor **alone** that moves it. That is the shape the pharmacology
would predict, and it is the strongest result in this grid.

Five seeds and not one, because a single-seed pass over this stretch is unreadable: with no receptors at all
the tag of X→+ wanders between 0.439 and 0.489 across the six drives, as large as the effects being measured.
At this drive the + cells sit at spike threshold, so one seed's tag turns on whether individual spikes land.

Also unchanged from the previous report's list: 5-HT7's sAHP action is not modelled (this pyramidal cell has
no Ca²⁺ or Ca²⁺-activated K⁺ channels), κ_5HT = 1.0 is a placeholder with no source behind it, and the
no-replay arm has never been run under volume, so no claim is made about replay there.

## 5. Reproducing

```bash
# the figures of this report, from the existing results
TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python volume_ht7_fig.py
TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python weak_drive_vol_fig.py
TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python class_stats.py --vol --girk --ht7

# the sweep of section 4 (120 runs; resumable, so stopping it costs only the runs in flight)
TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python weak_drive_sweep.py --fine
TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python weak_drive_fine_fig.py
```

## References

The mechanism, the parameters and the sources behind these runs are in
[VOLUME_TRANSMISSION_AND_5HT7_2026-12-18.md](VOLUME_TRANSMISSION_AND_5HT7_2026-12-18.md); the weak-drive
result under the pattern reach is in [SEROTONIN_WEAK_DRIVE_2026-11-27.md](SEROTONIN_WEAK_DRIVE_2026-11-27.md).

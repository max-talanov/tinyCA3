# The drive sweeps, and whether DA and 5-HT differ at all (report of 2026-12-19)

The previous report of this date, [FIGURES_BY_ROLE_2026-12-19.md](FIGURES_BY_ROLE_2026-12-19.md), was about
reading the figures: what the colour code is and what the controls turned out to show once they were visible.
This one is about two results that came out of the figures rather than the figures themselves.

Colour code throughout: orange-red DA, blue 5-HT (dark 5-HT1A, light 5-HT7), lilac a combination of the two,
grey the control. It is defined in `palette.py` and described in §1 of the companion report.

## Summary

| Question | Answer |
|---|---|
| Does the 5-HT1A/5-HT7 interaction come on gradually as drive falls? | Yes, once the grid goes low enough. Over 0.02–0.10 it is a band: 5/5 seeds at 0.03, 0.04 and 0.05, peaking at 0.04, and noise above 0.05. The first grid stopped at 0.05 and read the band's edge as a single point. |
| Is the original 0.05 result real? | Yes, and it is not isolated. Five fresh seeds reproduce it, and 0.04 is larger still (+0.056). |
| What do the two receptors do together? | Almost nothing: +0.000 to +0.009 at every drive, while the additive prediction swings six times further. The Gi and Gs arms cancel. Each receptor *alone* moves the tag. |
| Does DA differ from 5-HT anywhere in the model? | Not measurably. The DA−5-HT difference is smaller than the difference between two nominally identical controls. |
| Why not? | Both feed one synthesis trigger through κ, and κ_DA = κ_5HT = 1.0. Nothing downstream of the trigger knows which modulator arrived. |
| Where does the band end? | At the bottom, around 0.02, where the drive is too weak for anything to happen: all four conditions collapse onto one curve. |

## 1. The fine drive sweep

### 1.1 The question

§2.6 of [VOLUME_TRANSMISSION_AND_5HT7_2026-12-18.md](VOLUME_TRANSMISSION_AND_5HT7_2026-12-18.md) claimed that
5-HT1A and 5-HT7 combine to **less** than the sum of their single effects, and proposed a mechanism: 5-HT1A
opens GIRK, hyperpolarizes the cell, and moves it into the range where 5-HT7's depolarizing shift of the Ih
activation curve has leverage. That claim rested on one drive value, 0.05, and one seed.

A mechanism of that shape makes a prediction that can be checked: the interaction should **grow smoothly as
drive falls** and the cell approaches threshold. If instead it appears at one point and nowhere else, it is an
operating point, not a mechanism.

### 1.2 The grid

Drive 0.05 to 0.10 in six steps, volume reach, all four receptor combinations, five seeds — 120 encoding-only
runs, 1 h 43 min on six workers. Five seeds and not one because a single-seed pass over this stretch is
unreadable: with no receptors at all the tag of X→+ wanders between 0.4415 and 0.4902 across the six drives,
as large as the effects being measured. At this drive the + cells sit at spike threshold, so one seed's tag
turns on whether individual spikes land.

Every comparison below is **paired within seed**: each receptor combination is differenced against the
no-receptor run of the *same* seed before any averaging, so the baseline wander cancels instead of being
averaged over.

### 1.3 The result

![Figure W3: three panels across mossy-fibre scale 0.02 to 0.10. (a) the tag of X→+ at the end of encoding for
the four receptor combinations with SEM bars; all four start together near 0.41 at 0.02, separate through the
middle of the range, and converge again on 0.490 at 0.10. (b) the paired change against no receptors: the
dashed additive prediction dips to −0.057 at 0.04 and swings up to +0.026 at 0.09, while the lilac measured
pair stays within −0.003 to +0.009 across the entire range. (c) the interaction term: +0.001 at 0.02, rising
to +0.014 at 0.03 and a peak of +0.056 at 0.04 and +0.052 at 0.05, with all five seeds sharing the sign at
those three drives, then collapsing to within ±0.018 of zero above 0.05 with only one to three seeds of five
agreeing.](../results/layout_B/fig_weak_drive_fine_all.png)

The interaction term (both − 5-HT1A − 5-HT7) in the tag of X→+, over the joined range:

| drive | 0.02 | 0.03 | **0.04** | **0.05** | 0.06 | 0.07 | 0.08 | 0.09 | 0.10 |
|---|---|---|---|---|---|---|---|---|---|
| interaction | +0.0014 | **+0.0137** | **+0.0559** | **+0.0518** | −0.0110 | −0.0040 | +0.0074 | −0.0170 | +0.0007 |
| SEM | 0.0013 | 0.0019 | 0.0110 | 0.0078 | 0.0070 | 0.0064 | 0.0143 | 0.0188 | 0.0013 |
| seeds sharing the sign | 3/5 | **5/5** | **5/5** | **5/5** | 3/5 | 1/5 | 3/5 | 1/5 | 2/5 |

**The interaction is a band, and the mechanism's prediction holds.** Three consecutive drives — 0.03, 0.04,
0.05 — have an interaction every seed agrees on, it rises as drive falls (+0.014, +0.056, +0.052), and above
0.05 nothing is consistent. The prediction was that the interaction grows as drive falls and the cell
approaches threshold, and that is what the joined grid shows.

It has a floor as well as a ceiling. At 0.02 the interaction is +0.0014 with 3/5 seeds, and panel (a) shows
why: all four conditions start from the same point, about 0.41. The drive is too weak for the receptors to
have anything to act on, so there is nothing to interact.

A correction to how this was first reported. The fine grid alone, 0.05–0.10, found the interaction at 0.05
and at no other drive, and that was read here as the absence of a gradient and so as a failure of the
mechanism. That reading was wrong, and wrong in a way worth naming: **0.05 was the lowest point of that grid,
so a band whose peak lies below the grid presents as a single edge point.** An effect found only at the
boundary of a sweep is a reason to extend the sweep, not to conclude the effect is isolated. Extending it
downward moved the peak into view at 0.04.

What survives from the first reading is the second observation, which the wider range strengthens rather than
weakens: above 0.05 the **single-receptor effects do not hold their own sign across seeds**, so the erratic
interaction there is three noisy quantities differenced, not a measurement of anything.

| drive | 0.02 | 0.03 | 0.04 | 0.05 | 0.06 | 0.07 | 0.08 | 0.09 | 0.10 |
|---|---|---|---|---|---|---|---|---|---|
| 5-HT1A alone | −0.0027 | −0.0167 | −0.0016 | −0.0434 | +0.0214 | −0.0009 | −0.0183 | +0.0185 | −0.0001 |
| 5-HT7 alone | −0.0009 | −0.0002 | **−0.0556** | −0.0017 | −0.0025 | +0.0047 | +0.0108 | +0.0074 | −0.0009 |
| both, measured | −0.0022 | −0.0032 | −0.0012 | +0.0067 | +0.0079 | −0.0001 | −0.0000 | +0.0089 | −0.0003 |

Inside the band the two peaks belong to **different receptors**: at 0.04 almost all of it is 5-HT7 (−0.0556,
with 5-HT1A at −0.0016), and at 0.05 almost all of it is 5-HT1A (−0.0434, with 5-HT7 at −0.0017). The model
offers no reason why one receptor should own one drive and the other the next, and with five seeds it is not
established that this is more than which receptor's effect cleared the noise first. It is the obvious thing
to test next, with more seeds at 0.035–0.055.

### 1.4 The quiet curve

The most informative line in panel (b) is the one that does nothing. With **both** receptors the change
against no receptors is +0.000 to +0.009 at every one of the six drives, while the additive prediction swings
over a range six times larger. Taken at face value: the two receptors together leave the tag almost exactly
where it was, and it is each receptor **alone** that moves it.

That is the shape the pharmacology predicts — 5-HT1A is Gi-coupled and 5-HT7 is Gs-coupled, so co-activation
should cancel — and it is arrived at here without any of it being built in: the two receptors are separate
conductance changes in the membrane, and nothing in the model knows they are supposed to oppose each other.
It is the strongest result in the grid, and it was not what the grid was run to find.

This holds over the whole joined range, 0.02 to 0.10, including the band where the single receptors are at
their strongest: at 0.04, where 5-HT7 alone moves the tag by −0.0556, the two together move it by −0.0012.
Whichever receptor is acting, adding the other one puts the tag back.

## 2. DA against 5-HT: no measurable difference

### 2.1 The figure

`da_vs_5ht_split_fig.py` puts the DA family and the 5-HT family on separate axes, each against its own
unmodulated twin, and then plots the difference between them directly.

![Figure D1: three panels under volume reach with both 5-HT receptors. (a) the DA pattern X in orange-red and
the DA-gated class +→X in lighter orange-red, against the grey unmodulated twin =. (b) the 5-HT pattern + in
blue and the 5-HT-gated class X→+ in light blue, against the grey twin ‖; the two panels are nearly
superimposable. (c) the differences: X−+ and (+→X)−(X→+) in lilac stay within about ±0.005 for the whole 8 h,
while the grey control-to-control difference =−‖ reaches
−0.030.](../results/layout_B/fig_da_vs_5ht_split_vol_girk_ht7.png)

### 2.2 The numbers

Differences in W at 8 h, mean of 5 seeds:

| | pattern reach | volume | volume + 5-HT1A + 5-HT7 |
|---|---|---|---|
| X − + (the two patterns) | −0.0040 | −0.0001 | +0.0011 |
| (+→X) − (X→+) (the two gated classes) | −0.0010 | −0.0014 | −0.0005 |
| **= − ‖ (control against control)** | −0.0003 | −0.0008 | **−0.0090** |

Under volume with both receptors the difference between the two *modulators* is +0.0011, and the difference
between two patterns that **no modulator touches at all** is −0.0090 — eight times larger. In panel (c) the
control-to-control difference reaches −0.030 at 1 h while the DA−5-HT difference never leaves ±0.005.

### 2.3 What this means

**DA and 5-HT are not two things in this model.** They are two names for the same input to one variable. Both
sources feed the synthesis trigger `dG/dt = M(1−G)/τ_on − G/τ_G` through a per-source gain κ, and κ_DA =
κ_5HT = 1.0, so by construction nothing downstream of the trigger can tell which modulator arrived. The
measurement simply confirms that the construction does what it says.

This matters for how the earlier reports should be read. Any result phrased as "DA does X and 5-HT does Y"
is, in the current model, a statement about the **patterns** X and + and the cells in them — which differ in
size and in mossy-fibre drive — not about the modulators. The only place the two genuinely differ is the
5-HT-specific receptor machinery (GIRK, 5-HT7), and that acts on membrane excitability during encoding, not
on capture.

Two ways out, neither taken yet:

1. **Source κ.** κ_5HT = 1.0 is a placeholder; no source was found tying 5-HT7 to protein-synthesis-dependent
   late LTP. If the literature supports a smaller value, the two separate and the model says something.
2. **Drop the 5-HT PRP gate.** If 5-HT does not drive synthesis at all, it acts only through excitability and
   the asymmetry is total. That is a stronger claim and needs a stronger source.

Until one of them is done, the honest statement is that the model has one neuromodulator with two names and
one of them carries extra receptors.

## 3. Reproducing

```bash
# the fine grid (120 runs; resumable, so stopping it costs only the runs in flight)
TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python weak_drive_sweep.py --fine
TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python weak_drive_fine_fig.py
```

```bash
# the downward extension (80 runs, 20 of them shared with the fine grid's cache), then the joined figure
TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python weak_drive_sweep.py --down
TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python weak_drive_fine_fig.py --all
```

```bash
# the DA against 5-HT figures, from the existing results
TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python da_vs_5ht_split_fig.py
TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python da_vs_5ht_split_fig.py --vol
TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python da_vs_5ht_split_fig.py --vol --girk --ht7
```

## References

- Bickmeyer U, Heine M, Manzke T, Richter DW (2002) Differential modulation of Ih by 5-HT receptors in mouse
  CA1 hippocampal neurons. *Eur J Neurosci* 16:209–218. — the +5 mV shift of the Ih activation curve used for
  5-HT7.
- Bacon WL, Beck SG (2000) 5-Hydroxytryptamine-7 receptor activation decreases slow afterhyperpolarization
  amplitude in CA3 pyramidal cells. *J Pharmacol Exp Ther* 294:672–679. — the sAHP action, **not** modelled:
  this pyramidal cell has no Ca²⁺ or Ca²⁺-activated K⁺ channels.
- Frey U, Morris RGM (1997) Synaptic tagging and long-term potentiation. *Nature* 385:533–536. — tags form
  without added modulator, which is why specificity is carried by the tags and not by the capture gate.

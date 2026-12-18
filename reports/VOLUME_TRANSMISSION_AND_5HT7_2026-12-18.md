# Volume transmission of DA and 5-HT, and a named 5-HT7 receptor (report of 2026-12-18)

Follow-up to [DA vs 5-HT](DA_VS_5HT_2026-11-26.md), [the 5-HT1A → Kir3 report](SEROTONIN_GIRK_2026-11-26.md) and
[the extended DA/5-HT replay report](DA_5HT_REPLAY_EXTENDED_2026-11-27.md). It fixes the two least defensible parts of
the neuromodulator implementation and measures what each fix costs. The circuit is described in
[ca3_basic_circuit_architecture.md](../docs/ca3_basic_circuit_architecture.md). Branch
`volume-transmission-and-5ht7`.

## Summary

| # | Question | Answer |
| --- | --- | --- |
| 1 | What was wrong? | Two things. **(a)** A release reached exactly the 4 cells of X or the 5 cells of +. DA and 5-HT arrive by volume transmission from sparse varicosities and cannot single out those cells. **(b)** The 5-HT gate was abstract and contradicted the only 5-HT receptor in the code: it promoted cAMP-dependent synthesis, while the Gi-coupled 5-HT1A of `ch_GIRK.mod` *lowers* cAMP |
| 2 | What replaces them? | **(a)** A pulse has a `reach`: `pattern` (the old behaviour, still the default) or `volume` (every pyramidal cell, `run_pilot.py --volume`). **(b)** The gate is now **5-HT7**, which is Gs-coupled like D1/D5, with its own gain κ_5HT and the measured +5 mV shift of the Ih activation curve (`--ht7-ih 5`) |
| 3 | Is tagging changed? | **No**, by design. A tag is set by calcium from pre- and postsynaptic firing whether or not a modulator is present, as in the weak-before-strong experiments (Frey & Morris 1997). The modulator still only decides whether a tag can be captured |
| 4 | What does volume transmission do? | **It removes the artificial controls.** = and ‖ go from 1.006 (flat at w₀) to 1.319 and 1.320 at 8 h. They were never controls; they were cells denied PRPs by targeted release |
| 5 | Does specificity survive? | **Yes, as a graded ordering.** X still ends 0.201 above its twin =, and the order X > = > =→‖ > never-co-presented follows tag amplitude exactly. The tagged classes lose only 0.02–0.04 (X 1.542 → 1.519) |
| 6 | Is the capture real? | **Yes.** Under the PRP block every class returns to w₀ (1.00) and every twin difference is ≤ 0.002, so the 1.32 in the former controls is capture, not a tag artefact |
| 7 | What does 5-HT7 change? | **Almost nothing in the weights** (≤ 0.01 on every class, inside the seed range), because it opposes 5-HT1A: GIRK gives −4.3 mV, the Ih shift +2.0 mV. It does change encoding slightly: under volume the two currents act in every cell, and the net effect lowers the = tag from 0.452 to 0.419 |
| 8 | Why keep it then? | It removes the receptor contradiction and names a sourced pathway, at no cost in free parameters: the +5 mV shift is the measured value, not a fit |
| 9 | Do the receptors ever separate? | **Yes, at 5% drive onto the + cells** (section 2.6). 5-HT1A alone lowers X→+ by 0.041 at 8 h (5/5 seeds), 5-HT7 alone by 0.007, but the two together give +0.006 — not the sum of the single effects. A prediction: co-applying the two agonists should not add |

Runs: layout B, 5 seeds × {control, PRP block} × {volume, volume + both 5-HT receptors} = 20 runs, plus the
5-seed pattern-reach runs of 2026-11-30 as the baseline. DA and 5-HT released for 10 min at encoding, synthesis
trigger τ_G = 30 min, four replay epochs at 0.5, 1.5, 3 and 6 h.

## 1. The two changes

### 1.1 Volume transmission

Until now `MOD_CELLS` mapped each modulator onto the cells of one basic pattern, and a pulse raised M_j in those
cells only. That is not how either modulator is delivered. Both come from sparse varicosities outside the
hippocampus — DA from the VTA and the locus coeruleus, 5-HT from the raphe — and act by volume transmission, so a
release cannot raise the concentration at cell 22 and leave cell 23 untouched.

`ModPulse` now carries a `reach` (`stc.py`):

| reach | cells | used by |
| --- | --- | --- |
| `pattern` | `MOD_CELLS[source]`: X for DA, + for 5-HT | every result up to 2026-12-17; still the default |
| `volume` | every pyramidal cell | `run_pilot.py --volume` (suffix `_vol`) |

Under `volume` the receptor currents of 5-HT (`--ht-girk`, `--ht7-ih`) act in every pyramidal cell too, which is the
same argument applied to the receptors.

**What this costs.** The experimental design loses its matched controls. = and ‖ were defined as the patterns no
modulator reaches, and every report so far read them that way ("the unmodulated twins"). Under volume transmission
no such cell exists, and the control is a run without the modulator: `--no-encoding-da` or `--prp-block`. The
`twin_difference_8h` field of `class_stats.json` is still computed under `--vol`, but it is no longer a
modulated-versus-unmodulated contrast — it is a contrast between a strongly and a weakly tagged class.

### 1.2 5-HT7

The model gated PRP synthesis with an abstract 5-HT signal and said so: *"The model makes no claim about a specific
5-HT receptor"*. That left a contradiction once 5-HT1A → Kir3 was added on 2026-11-26. The gate stands for
receptor → cAMP/PKA → translation, which needs a Gs-coupled receptor, while 5-HT1A is Gi-coupled and lowers cAMP.
The same molecule could not do both.

The gate is now **5-HT7**, which is Gs-coupled and raises cAMP, the same second messenger as D1/D5. The two
receptors oppose each other in the model as they do in the slice:

| Receptor | Coupling | Effect in the model | Source |
| --- | --- | --- | --- |
| 5-HT1A | Gi/o | Kir3 (GIRK) current; 4.3 mV hyperpolarization, lowers firing (`--ht-girk 6e-5`) | [Johnston et al. 2014](https://doi.org/10.1113/jphysiol.2014.279083), J Physiol 592:4187, **CA3** |
| 5-HT7 | Gs | cAMP → the PRP synthesis gate, with gain κ_5HT; and a +5 mV shift of the Ih activation curve (`--ht7-ih 5`) | [Bickmeyer et al. 2002](https://doi.org/10.1046/j.1460-9568.2002.02072.x), Eur J Neurosci 16:209, mouse CA1 |

Bickmeyer et al. measured both signs in the same cells: 5-HT4/5-HT7 activation increased I_h and shifted its
activation curve by **+5 mV**, while 5-HT1A reduced I_h and shifted it by **−5 mV**. The model takes the +5 mV shift
as `ch_HCNp.vhalfl = −90 + 5` in the cells 5-HT reaches, while 5-HT is present. It is the measured value, so it adds
no free parameter. In this pyramidal cell it gives **+2.0 mV at rest** (−63.2 → −61.2 mV) and raises firing from
**23 to 25 spikes** in 1.5 s at 0.1 nA (`tests/test_ht7.py`).

κ_DA and κ_5HT are now separate (`STCParams.kappa`, `--kappa-5ht`), as the architecture doc always specified. Both
are 1.0: no measurement separates them.

**What is not modelled, and why.**

- **The sAHP reduction**, which is the CA3 measurement for 5-HT7 ([Bacon & Beck 2000](https://jpet.aspetjournals.org/content/294/2/672),
  JPET 294:672; Gill et al. 2002, Neuropharmacology 42:82). This pyramidal cell carries no Ca²⁺ or Ca²⁺-activated K⁺
  channels — it has `ch_Navp`, `ch_Kdrp`, `ch_KvAproxp` and `ch_HCNp` only — so it has no sAHP to reduce. The Ih
  shift is the one measured 5-HT7 mechanism this cell can express, and it comes from CA1, not CA3.
- **The −5 mV 5-HT1A Ih shift** from the same paper. 5-HT1A is represented by its GIRK current alone.
- **Any direct 5-HT7 effect on LTP.** Reduced LTP is reported in 5-HT7 knockout mice at CA3→CA1, but no source
  checked ties 5-HT7 to *protein-synthesis-dependent* late LTP. The cAMP/PKA route to the PRP gate is inference,
  not measurement, so κ_5HT = 1.0 stays a placeholder.

## 2. Results

![Three conditions compared. (a) W at 8 h per synapse class as grouped bars: pattern reach, volume reach, and volume with both 5-HT receptors. The modulated classes X, +, X→+ and +→X are near 1.5 in all three. The former controls =, ‖, =→‖ and never-co-presented sit at 1.00 under the pattern reach but rise to 1.16–1.33 under volume. (b) Time course of X (solid) and its twin = (dashed) for the three conditions: the X curves nearly coincide, while the dashed = curve decays to 1.0 under the pattern reach and holds near 1.31 under volume.](../results/layout_B/fig_volume_ht7_comparison.png)

**Figure V1.** `results/layout_B/fig_volume_ht7_comparison.png`, from the three `class_stats*.json` files. Bars are
the mean over 5 seeds and the whiskers the seed range.

### 2.1 W at 8 h, mean of 5 seeds

| Condition | X (DA) | + (5-HT) | X→+ | +→X | = | ‖ | =→‖ | never co-pres. |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| baseline, `pattern` reach | 1.542 | 1.546 | 1.530 | 1.528 | **1.006** | **1.006** | 1.004 | 1.001 |
| `volume` reach | 1.519 | 1.520 | 1.491 | 1.490 | **1.319** | **1.320** | 1.188 | 1.163 |
| `volume` + 5-HT1A + 5-HT7 | 1.525 | 1.524 | 1.501 | 1.501 | **1.321** | **1.330** | 1.184 | 1.169 |

Seed ranges are wide under volume: X spans 1.453–1.584 and = spans 1.201–1.494, against 1.006–1.007 for = at
baseline. Which patterns replay differs by seed, and now every cell can capture, so replay-driven depression moves
more classes.

### 2.2 Volume transmission removes the artificial controls

The former controls go from flat at w₀ to a third of the way up. This is the expected consequence, not a failure:
at baseline, = and ‖ were tagged (tag 0.452 and 0.461 at the end of encoding, against 0.632 and 0.638 for X and +)
but had no PRPs, because no release ever reached their cells. θ_pro = θ₀/(G + 0.001) with G = 0 gives about 500, so
their tags could never be captured. Under volume every cell gets G ≈ 0.97, so every tagged synapse is a candidate.

The count makes this concrete: at the peak of PRP synthesis, **9 of 25** pyramidal cells have P > 0.1 under the
pattern reach (the 4 X cells and the 5 + cells), and **25 of 25** under volume.

G itself rises, from 0.930 to 0.968, because under volume the DA and 5-HT pulses overlap on every cell and sum,
where before each cell received at most one.

### 2.3 Specificity survives, and now comes from the tags

X still ends 0.201 above =, and + 0.200 above ‖. The ordering of the classes at 8 h —

    X, + (1.52)  >  X→+, +→X (1.49)  >  =, ‖ (1.32)  >  =→‖, ‖→= (1.19)  >  never co-presented (1.16)

— is the ordering of their tags at the end of encoding. That is the claim the design rests on: in synaptic tagging
and capture, the tag carries the specificity and the modulator only permits. Until now the model could not show it,
because targeted release was doing the work. With the release spread over the whole network, the ordering is
produced by the tags alone.

The twin differences shrink accordingly, from 0.54 at baseline to 0.20 under volume. The tagged classes themselves
barely move (X 1.542 → 1.519, −0.023), so the earlier conclusions about capture are not overturned; they are
re-grounded on a mechanism that can be defended.

### 2.4 The PRP block confirms it is capture

Under `--prp-block` (α_P = 0, the anisomycin analogue) every class returns to w₀ at 8 h — X 1.004, = 1.006, never
co-presented 1.002 — and every twin difference is ≤ 0.002. So the 1.32 reached by = under volume is captured z, not
residual tag.

### 2.5 The two 5-HT receptors nearly cancel

Volume + both receptors differs from volume alone by at most 0.01 on any class, inside the seed range. This is the
honest reading of two opposed currents under a strong drive: 5-HT1A hyperpolarizes by 4.3 mV and 5-HT7 depolarizes
by 2.0 mV, and the 100 Hz mossy-fibre drive overrides both, exactly as the GIRK report found for 5-HT1A alone.

5-HT7 is slightly the stronger of the two in the weights: every modulated class nudges up (X 1.519 → 1.525,
X→+ 1.491 → 1.501), consistent with its depolarizing sign.

The receptors are not invisible, though. They change **encoding**, where the currents are on:

| Tag at the end of encoding (seed 1) | X | + | = | ‖ |
| --- | --- | --- | --- | --- |
| volume, no receptor currents | 0.632 | 0.638 | 0.452 | 0.461 |
| volume + 5-HT1A + 5-HT7 | 0.638 | 0.638 | **0.419** | **0.423** |

The = and ‖ tags fall by about 0.035. Those patterns are presented at 5.2 s and 7.5 s, inside the 10-min 5-HT
release that starts at 2.6 s, so under volume their cells carry both currents while being encoded, and the
hyperpolarizing GIRK dominates. X is presented at 0.3 s, before 5-HT begins, so its first presentation is untouched.
This is a genuine prediction of the volume reading: a 5-HT release suppresses the tagging of whatever is encoded
during it, across the whole network, not only in a chosen pattern.

## 2.6 The weak-drive regime: where the two receptors separate

Section 2.5 found the receptors indistinguishable at the calibrated drive. The [weak-drive
report](SEROTONIN_WEAK_DRIVE_2026-11-27.md) had already shown that the GIRK current only acts when the mossy-fibre
drive onto the + cells is cut to 5%, so that is where 5-HT7 should be tested against it. `weak_drive_sweep.py
--volume` re-runs the encoding sweep over the four receptor combinations and both reaches (56 runs, seed 1), and
20 further 8-h runs give the weights (scale 0.05, 5 seeds × 4 combinations).

![Three panels. (a) tag of X→+ at the end of encoding against the mossy-fibre scale, four receptor combinations: the curves coincide down to scale 0.1 and separate only at 0.05, where 5-HT1A alone drops to 0.428 while both receptors together reach 0.470. (b) W of X→+ at 8 h for the four combinations, one line per seed plus the mean: every seed makes the same V, down at 5-HT1A only and back up with both. (c) paired change at 8 h against no receptors per class: 5-HT1A lowers X→+ by 0.041 and raises = by 0.024, 5-HT7 alone is small and negative, and both together are positive on X→+.](../results/layout_B/fig_weak_drive_vol.png)

**Figure W2.** `weak_drive_vol_fig.py`, from `weak_drive_sweep_vol.json` and the 20 runs at scale 0.05.

**They separate, and they are not additive.** Tag of X→+ at the end of encoding, scale 0.05, volume reach:

| Receptors | tag | vs none |
| --- | --- | --- |
| none | 0.457 | — |
| 5-HT1A only | 0.428 | −0.029 |
| 5-HT7 only | 0.456 | −0.001 |
| both | 0.470 | **+0.013** |

The 5-HT1A value reproduces the earlier report exactly (0.457 → 0.428). 5-HT7 alone does nothing, as 5-HT1A does
nothing at the calibrated drive: +2.0 mV cannot move a cell driven at 100 Hz. But the two together land at 0.470,
*above* the no-receptor case and 0.042 above 5-HT1A alone. The sum of the single effects would be −0.030.

The difference survives to the lasting weight. W of X→+ at 8 h, mean of 5 seeds, with the paired change against no
receptors and how many seeds share its sign:

| Receptors | X | + | X→+ | = | ‖ |
| --- | --- | --- | --- | --- | --- |
| none | 1.5066 | 0.9980 | 1.4369 | 1.3889 | 1.4373 |
| 5-HT1A only | 1.4990 | 0.9984 | **1.3964** | 1.4124 | 1.4478 |
| 5-HT7 only | 1.5018 | 0.9981 | 1.4300 | 1.3787 | 1.4225 |
| both | 1.5078 | 0.9983 | **1.4425** | 1.4077 | 1.4463 |
| Δ, 5-HT1A only | −0.0076 (5/5) | +0.0004 | **−0.0405 (5/5)** | +0.0235 (5/5) | +0.0105 (5/5) |
| Δ, 5-HT7 only | −0.0048 (5/5) | +0.0000 | −0.0069 (5/5) | −0.0103 (5/5) | −0.0148 (3/5) |
| Δ, both | +0.0012 (3/5) | +0.0002 | **+0.0056 (3/5)** | +0.0187 (4/5) | +0.0090 (5/5) |

The 5-HT1A loss of −0.0405 reproduces the −0.044 of the earlier report under the pattern reach, so moving to volume
transmission does not change that result. What is new is that adding 5-HT7 removes it: −0.0405 becomes +0.0056, and
every one of the 5 seeds makes the same V in Figure W2b.

**Reading this honestly.** Two cautions. First, the "both" column is a reversal of sign but a small effect
(+0.0056, and only 3 of 5 seeds share the sign, against 5 of 5 for the 5-HT1A loss); what is solid is that it
differs from 5-HT1A alone, not that it is above zero. Second, the non-additivity is a property of this cell's
dynamics, not a measured interaction: 5-HT1A moves the cell to where the Ih shift has leverage, since I_h is far
from its midpoint at rest and the hyperpolarization brings it closer. No experiment checked here reports the two
receptors applied together, so this is a prediction, and a testable one — co-applying a 5-HT7 agonist with a 5-HT1A
agonist should not give the sum of the single effects.

**+ and +→X stay at w₀** (0.998) in every combination, because at this drive the + tags are LTD tags (−0.109) and
too small for the capture threshold, as the earlier report found. The receptors act on X→+ — synapses *onto* the
weakly driven + cells from the strongly driven X cells — not on the + synapses themselves.

**What volume transmission adds here** is the effect on = and ‖, which the pattern reach could not produce at all:
5-HT1A raises them by 0.024 and 0.011 (5/5 seeds), and 5-HT7 lowers them by 0.010 and 0.015. Under volume these
cells carry the receptors while they are being encoded, so a 5-HT release reshapes the tags of patterns that have
nothing to do with 5-HT.

## 3. Bio-plausibility after the change

| Component | Before | After |
| --- | --- | --- |
| DA → PRP synthesis gate | medium–high | unchanged (medium–high) |
| DA delivery | **low** — volume transmission is not pattern-specific | **medium–high** — volume, with specificity left to the tags |
| 5-HT → PRP synthesis gate | **low** — no CA3 source, LTP not LTD, receptor conflict with 5-HT1A | **medium** — named Gs receptor, conflict resolved; still no source tying 5-HT7 to protein-synthesis-dependent LTP |
| 5-HT delivery | **low** | **medium–high** — volume |
| 5-HT1A → GIRK | high (mechanism), low (impact) | unchanged |
| 5-HT7 → Ih | absent | **medium** — measured +5 mV shift, no free parameter, but CA1 data and not the CA3 sAHP mechanism |

Still open from the earlier comparison, and untouched here: DA has no effect on excitability or induction (no
D1 → NMDA gain, no sAHP), there is no basal PRP synthesis without a modulator, M is still a 0/1 rectangle with no
concentration kinetics or inverted-U, and the eligibility window has never been measured because the modulator
always arrives at encoding.

## 4. What to do next

1. ~~Re-run the 5-HT weak-drive sweep under volume.~~ **Done, section 2.6.** The receptors do separate there, and
   non-additively. Next: a drive sweep between 0.05 and 0.1 to find where the interaction begins, and the same grid
   with the 5-HT1A I_h shift (−5 mV) added, since that is the part of 5-HT1A left out.
2. **Give 5-HT7 the sAHP mechanism**, which means giving the pyramidal cell Ca²⁺ and Ca²⁺-activated K⁺ channels.
   That is the CA3 measurement, and the cell is a Bezaire CA1 placeholder anyway — the basket cell already carries
   `ch_CavN`, `ch_CavL`, `ch_KCaS` and `ch_KvCaB`, so the mechanisms are present in the project.
3. **Measure the eligibility window** by releasing DA at a delay after encoding, now that release is network-wide
   (open item 1 of [the eligibility-trace report](ELIGIBILITY_TRACE_COMPARISON_2026-12-17.md)).
4. **Decide what the controls are.** Under volume, = and ‖ are no longer unmodulated. Either keep the pattern reach
   as the control condition, or re-define the control as `--no-encoding-da`, and say which in the architecture doc.
5. **Source κ_5HT, or drop the 5-HT PRP gate.** If no measurement ties 5-HT7 to protein-synthesis-dependent late
   LTP, the defensible model may be 5-HT acting on excitability only, with DA as the sole PRP gate.

## 5. Reproducing

```bash
# one condition, one seed (about 12 min)
TINYCA3_LAYOUT=B .venv/bin/python run_pilot.py --seed 1 --light --mod-min 10 --gate 30 \
    --volume --ht-girk 6e-5 --ht7-ih 5

# statistics and figures
TINYCA3_LAYOUT=B .venv/bin/python class_stats.py --vol
TINYCA3_LAYOUT=B .venv/bin/python class_stats.py --vol --girk --ht7
TINYCA3_LAYOUT=B .venv/bin/python volume_ht7_fig.py      # Figure V1
```

NEURON must be imported with `PYTHONPATH` unset (`env -u PYTHONPATH`), as `nrn_setup.py` notes. Tests:
`.venv/bin/python -m pytest tests/ -q` (35 pass, 6 of them new in `tests/test_ht7.py`).

## References

- Bacon WL, Beck SG (2000). 5-Hydroxytryptamine7 receptor activation decreases slow afterhyperpolarization amplitude
  in CA3 hippocampal pyramidal cells. *J Pharmacol Exp Ther* 294:672–679.
  [JPET](https://jpet.aspetjournals.org/content/294/2/672)
- Bickmeyer U, Heine M, Manzke T, Richter DW (2002). Differential modulation of I_h by 5-HT receptors in mouse CA1
  hippocampal neurons. *Eur J Neurosci* 16:209–218.
  [doi:10.1046/j.1460-9568.2002.02072.x](https://doi.org/10.1046/j.1460-9568.2002.02072.x)
- Ciranna L, Catania MV (2014). 5-HT7 receptors as modulators of neuronal excitability, synaptic transmission and
  plasticity. *Front Cell Neurosci* 8:250. [PMC4145633](https://pmc.ncbi.nlm.nih.gov/articles/PMC4145633/)
- Frey U, Morris RGM (1997). Synaptic tagging and long-term potentiation. *Nature* 385:533–536.
- Gill CH, Soffin EM, Hagan JJ, Davies CH (2002). 5-HT7 receptors modulate synchronized network activity in rat
  hippocampus. *Neuropharmacology* 42:82–92.
- Johnston A, McBain CJ, Fisahn A (2014). 5-Hydroxytryptamine1A receptor activation hyperpolarizes pyramidal cells
  and suppresses hippocampal gamma oscillations. *J Physiol* 592:4187–4199.
  [doi:10.1113/jphysiol.2014.279083](https://doi.org/10.1113/jphysiol.2014.279083)
- Tokarski K, Zahorodna A, Bobula B, Hess G (2003). 5-HT7 receptors increase the excitability of rat hippocampal CA1
  pyramidal neurons. *Brain Res* 993:230–234.

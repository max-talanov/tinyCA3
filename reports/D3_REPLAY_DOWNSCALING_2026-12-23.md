# D3 replay downscaling in the main runs: it scales the whole network down, not the unreplayed part
(report of 2026-12-23)

D3, the ripple-triggered depression of inputs that are not replayed (Norimoto et al. 2018), is now on by default
in every main run of tinyCA3 (`run_pilot.py`). This report gives the calibration, the result of the main
conditions with D3 on against the same seeds with it off, and what the result means.

## Summary

| Question | Answer |
|---|---|
| What changed? | After every replay event, a recurrent synapse whose presynaptic cell fired and whose postsynaptic cell stayed silent is scaled by (1 − η) per presynaptic spike, toward a floor of 0.75. W = s (1 + T̃ + z). This is variant 1b of the [replay plasticity plan](../docs/replay_plasticity_plan_2026-12-04.md). It was coded on 2026-12-04 and was off until now. |
| How strong? | η = 0.10. The bench shows the effect saturating at about −18% for untagged synapses, close to the plan's target of about −20%. |
| What does it do in the main runs? | It scales every class down by 13–16% at 8 h: captured and uncaptured, in all three conditions, in all five seeds. |
| Does it spare the memories? | No. The plan asked for under 5% loss in the captured classes; they lose 13–16%, like everything else. |
| Does it erase the memories? | No. Captured synapses stay about 1.5× as strong as uncaptured ones. The difference shrinks in proportion, from +0.53 to +0.45 (5/5 seeds). |
| What does it do to replay? | Events get smaller (8.5 → 7.6 cells, 5/5 seeds), and the captured patterns replay less: X from 4.8 to 2.8 events per run, + from 13.6 to 8.6. |

**In one line:** as implemented, D3 acts as a near-uniform multiplicative downscaling of the recurrent network.
That is closer to sleep scaling (D11) or synaptic scaling (D12) than to the content-selective depression D3 is
meant to be.

## 1. The rule and its calibration

`downscale.update` runs after each of the 80 replay events of a run. For each P1 synapse it counts the
presynaptic cell's spikes in the event window and checks whether the postsynaptic cell spiked at all. If the
presynaptic cell fired and the postsynaptic cell did not, it sets

```
s ← s_min + (s − s_min) · (1 − η)^n_pre,     s_min = 0.75
```

s multiplies transmission, while the tag rule and capture are unchanged.

The bench (`replay_bench.py`) reruns the 80 events of the seed-1 trace run from their stored starting weights and
carries s from event to event. Change of s at the end, per class:

| η | untagged ("none") | X | + | X→+ | = | ‖ | runaway events |
|---|---|---|---|---|---|---|---|
| 0.01 | −4.1% | −3.8% | −3.9% | −4.7% | −3.6% | −3.4% | 2 |
| 0.04 | −11.7% | −11.8% | −10.2% | −13.1% | −10.7% | −9.9% | 1 |
| 0.06 | −14.4% | −15.2% | −12.2% | −15.8% | −13.8% | −12.6% | 1 |
| 0.08 | −16.3% | −17.8% | −13.6% | −17.3% | −16.0% | −14.4% | 1 |
| **0.10** | **−17.7%** | −19.7% | −14.5% | −18.4% | −17.6% | −15.8% | 1 |

The effect saturates because downscaling shrinks the events, and smaller events drive less downscaling. η = 0.10
is the closest the rule comes to −20% without pushing η much further. The bench already showed the problem:
there is no column where the captured classes lose less than the untagged ones.

## 2. The main runs with D3 on

The three main conditions with the 10-minute modulator and the 30-minute synthesis trigger (STC, PRP block and
no STC) were run on seeds 1–5 with D3 on: 15 runs of 8 h each. They are compared seed for seed with the runs of
the earlier reports, which have D3 off.

That pairing is exact. Seed 2 of the STC condition was rerun with D3 off on today's code, and it reproduced the
November file bit for bit: the same weights at 8 h (maximum difference 0.0) and the same 80 events. The no-replay
condition has no events, so D3 never acts in it, and its runs are unchanged.

![Figure D3: (a) the change of W at 8 h with D3 on, per class and condition, all between −13% and −17% with no
class spared; (b) the captured-minus-uncaptured contrast of W at 8 h, grey with D3 off and orange-red with it on,
falling from 0.53 to 0.45 under STC in all five seeds and staying near zero in the PRP-block and no-STC conditions;
(c) replay events per run under STC, D3 off in grey against on in orange-red, lower for every pattern and for
runaway events.](../results/layout_B/fig_d3_main_runs.png)

### 2.1 Every class loses about the same

Here is W at 8 h, the mean of 5 seeds, for the STC condition (`class_stats.py --ds 0.1` gives all classes):

| class | D3 off | D3 on | change | s at 8 h |
|---|---|---|---|---|
| X (DA) | 1.542 | 1.302 | −15.6% | 0.833 |
| + (5-HT) | 1.546 | 1.338 | −13.4% | 0.852 |
| X→+ | 1.530 | 1.300 | −15.0% | 0.843 |
| = | 1.006 | 0.853 | −15.2% | 0.848 |
| ‖ | 1.006 | 0.865 | −14.0% | 0.860 |
| none | 1.001 | 0.848 | −15.3% | 0.846 |

In the PRP-block and no-STC conditions, where nothing is captured, the losses are the same: 14–17% in every class.
So s ends between 0.83 and 0.86 everywhere. Capture made no difference to how much a class lost, in any
condition.

### 2.2 The memory is scaled, not erased

The captured − uncaptured difference of W under STC falls from **+0.531 to +0.447**, lower in **5/5 seeds**
(−0.084 ± 0.015). That is a fall of 16%, the same fraction as the weights themselves. The ratio of captured to
uncaptured weight is unchanged:
- X/= is 1.53 off and 1.53 on, as the mean of seeds;
- it rises in 2 seeds and falls in 3.

Under the PRP block and with no STC, the difference stays at zero (−0.009 and −0.014, 3/5 seeds each).

### 2.3 Replay shrinks with the weights

These are events per run under STC, as means of 5 seeds:

| | X replayed | + replayed | = replayed | ‖ replayed | active cells | runaway |
|---|---|---|---|---|---|---|
| D3 off | 4.8 | 13.6 | 2.2 | 1.8 | 8.51 | 0.6 |
| D3 on | 2.8 | 8.6 | 1.2 | 0.8 | 7.61 | 0.2 |

Events are smaller in 5/5 seeds. + replays less in 5/5 seeds, and X in 4/5 (the fifth replays X in no event either
way). Since every recurrent synapse is weaker, the network recruits fewer cells per event. The captured patterns
still dominate replay, but less often reach the 80% criterion.

## 3. Why the rule is not selective

The rule depresses a synapse when its presynaptic cell fires and its postsynaptic cell does not. In this network
that describes almost every synapse in almost every event. An event lights about 8 of 25 cells, so each firing cell
has about 17 silent targets. Each firing cell therefore loses s on most of its outgoing synapses, whatever pattern
it belongs to.

The captured cells fire most in replay, which is the bias of the
[SWR report](SWR_RANDOM_VS_PATTERN_2026-12-19.md) §6. So their outgoing synapses are hit most often. Their synapses
onto their own pattern are spared only in the events where the whole pattern fires together. With replay at
2–14 events in 80, that is rare.

So the rule can spare a pattern only if replay reliably completes it. In this model replay doesn't, as the SWR
report found. Norimoto et al. describe the depression as selective for inputs whose activity is not coordinated
with the ripple. The model has the right condition per synapse, but the events are too sparse for "coordinated"
to cover the memory.

## 4. What this means

- **D3 now runs.** The process list
  ([docs/plasticity_processes_2026-12-22.md](../docs/plasticity_processes_2026-12-22.md)) marks it as running.
  tinyCA3 now runs 11 of the 23 processes.
- **What it adds is net downscaling, not selection.** It brings a net overnight down-regulation of recurrent
  weight, as Norimoto et al. report for ripples, of about −15% here. It keeps the ratio between stored and unstored
  weights.
- **Earlier results stay valid as the D3-off model.** Every report before this one used `--downscale 0` in effect.
  Its numbers are reproduced exactly by `run_pilot.py --downscale 0`.
- **To make D3 selective, the plan's phase 2 is the next step.** Phase 2 spares strong synapses, so the depression
  rate falls with W. An alternative is to depress only synapses whose postsynaptic cell is silent and whose tag is
  below θ_tag. Either would turn a uniform scaling into one that spares what was captured. The target is still the
  plan's: untagged −20%, captured under −5%.

## 5. Caveats

- **The calibration comes from one seed.** η was set on the bench, which uses seed 1 and restarts each event from
  its stored weights. The full runs, where s and the weights evolve together, give −15% rather than the bench's
  −18%.
- **s acts on transmission only.** It multiplies the conductance of all of W, captured part included. The tag and
  capture equations don't see it. A form that scales only the uncaptured part (1 + T̃) would be gentler on the
  memory by construction. It would also be a modelling choice the evidence doesn't make for us.
- **The SWR tests of the earlier report used D3-off weights.** The broad-cue and 8 h replay tests read T̃ and z,
  not s, so they describe the D3-off model.

## 6. Reproducing

```bash
# the bench calibration (one value of eta per call; about 10 minutes each), then the table of section 1
TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python replay_bench.py --eta 0.1 --s-min 0.75
TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python replay_bench.py --summary
```

```bash
# the main runs, D3 on by default (eta = run_pilot.D3_ETA = 0.1); about 40 minutes each, one thread
for s in 1 2 3 4 5; do TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python run_pilot.py --seed $s --light --mod-min 10 --gate 30; done
for s in 1 2 3 4 5; do TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python run_pilot.py --seed $s --light --mod-min 10 --gate 30 --prp-block; done
for s in 1 2 3 4 5; do TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python run_pilot.py --seed $s --light --mod-min 10 --gate 30 --no-stc; done
```

```bash
# the comparison with the D3-off runs, and the class table
TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python d3_stats.py --eta 0.1
TINYCA3_LAYOUT=B env -u PYTHONPATH .venv/bin/python class_stats.py --ds 0.1
```

The D3-off runs of the earlier reports are the same commands with `--downscale 0`.

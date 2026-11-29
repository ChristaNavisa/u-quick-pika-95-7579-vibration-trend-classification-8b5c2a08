# Vibration Trend Classification and Onset Estimation

[![Competition](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/ChristaNavisa/vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/ChristaNavisa/vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Classify a vibration amplitude series and estimate when a trend change
began. One script, Python 3.13 standard library only, no dependencies.

## Usage

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

Each `*.in` file holds one JSON line with `timestamps` and `values`
(arrays of equal length). Each matching `*.out` file holds one JSON
line with `label` and `onset_time`.

## Labels

- `sustained_rise` — the level rises and keeps rising through the end
- `step_stable` — an abrupt level shift that then stays flat
- `spike_recovery` — a large but temporary elevation that mostly recovers
- `no_change` — no sustained departure from baseline
- `insufficient_data` — too few active readings, too short an active
  span, or a change that cannot be confirmed around its onset

For a change label, `onset_time` is a number inside the input time
range; otherwise it is `null`.

## Method

All analysis runs in log space, with robust medians throughout:

1. **Floor split.** Low inactive readings are split off at the
   largest value gap that looks like a floor: the low cluster sits
   far below the active level (under 35 percent of it) and either
   interleaves in time with the rest — a genuine step never
   interleaves — or is tiny in absolute terms. This keeps a big
   abrupt step or a two-stage rise from being mistaken for a floor.
2. **Insufficient-data rules.** Fewer than 15 active readings, or an
   active span under 14 days, means `insufficient_data` whatever the
   shape. A detected change also needs at least 6 readings spanning
   10 days before onset and 7 readings spanning 14 days on or after
   onset, or it is `insufficient_data` too.
3. **Spike test.** A sustained elevation (rolling-median peak at least
   0.4 log above baseline) that recovers at least half the way back
   is a `spike_recovery`.
4. **Level change.** The split maximising the post-minus-pre median
   difference, significant against the MAD-based standard error,
   gives the departure. Onset is the midpoint between the last
   in-band reading and the first persistently departed reading.
5. **Rise refinement.** A slow rise crosses any fixed threshold late,
   so for `sustained_rise` the onset is refined by a least-squares
   two-line kink search just before the crossing, and the earlier of
   the two is taken.

## Verification

All 8 public dev examples pass with the kit scorer
(`program/scorer/`), each case in under 100 ms against the 1.2 s
per-case limit. A 15-case synthetic stress suite (two-stage rise,
big abrupt step, step across an inactive gap, step with overshoot,
slow linear rise, partial/late spikes, drift, restart transient,
bimodal flat series, and a 30,000-reading case at 411 ms) also
passes 15/15.

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/xarfhltemberang/vibration-trend-classification-20261202/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/xarfhltemberang/vibration-trend-classification-20261202/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

A robust change-point classifier for irregularly sampled vibration series,
written for the
[u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/c/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
bounty on make.fun. Single `main.py`, Python 3.13 standard library only,
deterministic (no network, no randomness, no wall clock). It reads one
JSON line per case from `MAKEFUN_INPUT_DIR` and writes one JSON line per
case to `MAKEFUN_OUTPUT_DIR`, with exactly the keys `label` and
`onset_time`.

## Method

All analysis is done in log10 amplitude, which turns the multiplicative
level changes in the brief into additive ones.

1. **Floor split.** Inactive floor readings sit far below the active
   signal. The largest gaps in the sorted log values are tried in turn;
   a gap is a floor gap unless the high cluster is a temporary elevation
   (a spike, brief in time), a rising baseline (a low cluster that
   drifts up, time-separated from the high cluster), or a genuine step
   (time-separated, modest ratio, long spans on both sides). A recurring
   low level interleaved through the active readings is split out.
2. **Rules A / B.** Fewer than 15 active readings, or an active span
   under 14 days, is `insufficient_data`.
3. **Deglitch.** A reading more than 0.45 dex from both neighbouring
   3-reading medians, in the same direction, is dropped.
4. **Spike.** A contiguous elevated stretch around the smoothed peak
   that rises at least 0.25 dex, holds a plateau (second half stays
   above half the peak deviation), and recovers at least 40% of the way
   back to baseline is `spike_recovery`; onset is the first crossing of
   30% of the peak deviation.
5. **Step.** The best constant/constant split (prefix sums, O(n)) with
   a significant step (at least twice the within-segment scatter), a
   real local jump, a flat pre-segment, and a flat post-segment is
   `step_stable`; onset is the first crossing of the step midpoint.
6. **Rise.** The best line/line split with a sustained positive slope
   and a level that keeps climbing through the post-segment is
   `sustained_rise`; onset is the mean of the discontinuous two-line
   break (biased late) and the continuous hinge break (biased early).
7. **Rule C.** A clear departure only at the very end, with 2–5
   elevated readings and under 7 days from the midpoint of the last
   pre-departure reading and the first elevated reading, is
   `insufficient_data`. Otherwise the series is `no_change`.

A candidate change that cannot be confirmed (fewer than 6 readings
strictly before onset spanning 10 days, or fewer than 7 at/after onset
spanning 14 days) falls through to the other tests before being reported
as `insufficient_data`, so a late rise is not mistaken for an
unconfirmable step.

## Verification

- Kit examples: **8/8 pass** with the kit's official checker
  (`examples/reference/checker/main.ts`).
- Synthetic hidden-test-like cases (two seeds, 41 cases each, covering
  rules A/B/C, steps, rises, spikes, gaps, floor blocks, recurring
  levels, restart transients, glitches, cycles): **34/41 and 35/41**.
  Remaining misses are mostly onset estimates for accelerating /
  two-stage rises, where the early stage is slow and the visible
  departure lags the true onset.
- Timing: two 30,000-reading cases run in ~0.4 s total, well inside the
  1.2 s per-case cap.

## License

MIT — see `LICENSE`.

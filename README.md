[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/imnotripper/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/imnotripper/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

A [make.fun](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) entry: read an irregularly sampled vibration series, identify its underlying trend, and estimate the start of any lasting or temporary change.

## What it does

`main.py` (Python 3.13, standard library only, deterministic) reads one JSON line per `.in` file from `MAKEFUN_INPUT_DIR` (default `/input`) — `timestamps` (strictly increasing elapsed days) and `values` (positive amplitudes) — and writes `{"label", "onset_time"}` per matching `.out` file to `MAKEFUN_OUTPUT_DIR` (default `/output`).

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, `insufficient_data`.

## How it works

1. **Floor removal** — inactive periods log low floor readings. The low cluster is split off via the largest gap in log-value space, guarded so a genuine large step is never mistaken for a floor.
2. **Glitch removal** — an isolated reading far from both time-neighbours is dropped; multi-reading effects (spikes, steps, transients) survive because each of their readings has an elevated neighbour.
3. **Insufficient-data gates (rules A/B/C)** — fewer than 15 active readings, active span under 14 days, or a clear upward departure only at the very end with 2–5 elevated readings inside 7 days.
4. **Shape analysis on the log scale** — a rolling-median-smoothed series is compared against its baseline (low percentile of the first fifth, so a brief early restart transient cannot lift it) and its end level. A spike must peak clearly above both baseline and end level and recover; a step plateaus after its midpoint crossing while a rise keeps climbing through the end. Onset is the first *persistent* crossing of the change level (brief transients cross and fall back; genuine changes stay), so a restart transient can never fake a step.
5. **Confirmation gate** — a change counts only with ≥6 pre-onset readings spanning ≥10 days and ≥7 post-onset readings spanning ≥14 days; otherwise the departure is reported as `insufficient_data` (late) or `no_change`.

## Results

- **8/8 public examples pass** (labels exact; onsets within 0.5 days of the reference, tolerance is 4 days): sustained rise, no-change (×3), insufficient data, step (×2), spike recovery.
- Synthetic checks: step, spike, linear rise, rule-C tail, 30,000-reading series (0.16 s total), constant series, and a 10-reading series all behave as specified.

## Run it

```sh
MAKEFUN_INPUT_DIR=./in MAKEFUN_OUTPUT_DIR=./out python3 main.py
```

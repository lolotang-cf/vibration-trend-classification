# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/lolotang-cf/vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/lolotang-cf/vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for make.fun's "Vibration Trend Classification and Onset Estimation"
($20, closes 6 December 2026 22:00 CST).

## What it does

`main.py` reads vibration readings and, for each case, classifies the
trend and estimates when a change started:

- `sustained_rise` — a gradual, continuing rise in level
- `step_stable` — an abrupt step to a new stable level
- `spike_recovery` — a spike that returns to baseline
- `no_change` — no real change (gradual drift is not a change)
- `insufficient_data` — too few readings or too short a span to tell

The method: floor detection for inactive readings, rules for
insufficient data, a binned-median level series, spike check, rise-vs-
step by transition width plus a still-rising check, and onset by
sustained reading-level midpoint (abrupt) or pre-change-envelope
crossing, log-interpolated (gradual rise). Python 3 stdlib only,
deterministic, no network.

Practice score with the kit's official checker: **100/100** on the
8 dev examples (all labels correct, all onsets within 0.62 days of
truth). Worst case 0.06 s per case (limit 1.2 s).

## How it works

The program reads one JSON line from each `*.in` file in
`MAKEFUN_INPUT_DIR` (default `/input`) and writes one JSON line
`{"label", "onset_time"}` to the matching `*.out` in
`MAKEFUN_OUTPUT_DIR` (default `/output`).

## Files

- `main.py` — the entry program
- `LICENSE` — MIT

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/nonicon/VibraTrend/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/nonicon/VibraTrend/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# VibraTrend

VibraTrend classifies the trend of a vibration amplitude time series and
estimates the onset time of any change it finds. It is a single-file Python
3.13 program using only the standard library, written for the make.fun
bounty "Vibration Trend Classification and Onset Estimation".

## What it does

Given a series of timestamps (elapsed days) and vibration amplitudes, it
outputs one of five labels together with the estimated onset time of the
change, or `null` when there is no change to locate:

| Label | Meaning |
| --- | --- |
| `sustained_rise` | Amplitude rises steadily from a flat baseline. |
| `step_stable` | Amplitude steps up to a new, stable level. |
| `spike_recovery` | Amplitude spikes and then recovers toward baseline. |
| `no_change` | No sustained change from the baseline. |
| `insufficient_data` | Too few usable readings to decide reliably. |

The analysis works in log-amplitude space, where multiplicative changes
become additive. It first separates inactive "floor" readings from the
active baseline with a log-space gap test, removes isolated glitches with a
median filter, then looks for a spike-and-recovery event and for the best
flat/flat (step) and flat/linear (rise) changepoint splits. The onset is
refined as the first sustained crossing of the level between the
pre-change baseline and the new regime. A departure that appears only in
the last few readings is reported as `insufficient_data`. The program is
fully deterministic: the same input always produces byte-identical output.

## How to run

```sh
python3 main.py
```

By default it reads the case from `/input/<id>.in` and writes the answer to
`/output/<id>.out`. The directories can be overridden with environment
variables:

```sh
MAKEFUN_INPUT_DIR=./examples/input MAKEFUN_OUTPUT_DIR=./out python3 main.py
```

Input: one UTF-8 JSON object per `.in` file with `timestamps` and `values`
(equal-length arrays). Output: one UTF-8 JSON object with exactly the keys
`label` and `onset_time`, for example:

```json
{"label": "sustained_rise", "onset_time": 42.0869}
```

## License

MIT — see [LICENSE](LICENSE).

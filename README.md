# Stacking Bounds

An interactive, exact-arithmetic companion to variational-score stacking. Inspect how model-specific score gaps change the weights preferred by a two-model version of Appendix Eq.14 in Bhide et al. (2026).

[Application](https://harsh23kashyap.github.io/stacking-bounds/) · [Paper](https://arxiv.org/abs/2611.03966) · [Findings](FINDINGS.md) · [Sealed protocol](study/PROTOCOL.md) · [Quality scope](QUALITY.md)

The authored 108-case census yields44 source-point choices that can lose to the reference within assumed score-factor bounds. The bound-aware choice retains the reference in 68 cases and has strict guaranteed advantage in 40. Bounds are assumed, not estimated from real models. No language model or paper experiment was run. This is an independent study companion, unaffiliated with the authors or UMass Amherst.

## Reproduce

Python 3.12+standard library, no external dependencies:

```sh
python3 code/run.py
python3 code/check.py
python3 build.py
python3 -m http.server 8000 --directory website
```

Open localhost:8000. Runner verifies protocol/input seals before scoring. Checker independently enumerates all endpoint worlds and tests four planted corruptions. Original local evidence used the Python version in analysis/environment.json. CI checks the saved study in Python 3.12; that is separate from the local byte-identical replay. No source acquisitions, private correspondence or credentials are distributed.

The main page offers saved case comparison, all 101 weights, worst-world inspection, exact rational certificates, census filters and JSON/CSV exports. Nats are formatting of exact fractions; zero R⁴ means negative-infinite advantage at KL endpoints, drawn at the plot floor. See QUALITY.md for scoped browser checks and manual gaps.

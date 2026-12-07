# Stacking Bounds — findings

This is an exact two-model objective companion to Bhide, Gupta, Cunningham and Domke, *Stacking-Based Weighting for Large Language Bayes in M-Open Settings*, arXiv:2611.03966v1 (2026). It is an authored-case sensitivity analysis, not a reproduction of generated programs, inference or hazard prediction.

The sealed 108-cell census contains six authored three-row positive relative-score patterns, three BMA reference weights, two KL strengths and three assumed multiplicative gap factors. Each method uses the same 101-point weight grid and exact tie rule. The paper's summed Eq.14 objective is reimplemented independently; linked code defaults use mean scores and a uniform reference, with BMA supported explicitly. No error claim about that code or its experimental settings follows.

Forty-four of 108 source-point proposals have a worst permitted objective advantage below zero relative to the fixed reference. The bound-aware proposal has none; 40/108 have strictly positive worst advantage and 68/108 retain the reference. Proposals differ in 50/108. Nonnegative robust advantage follows from including the reference and verifies this construction under assumed bounds, not empirical predictive quality. It can sacrifice surrogate fit.

Case 101: weak nominal edge, v = .5, λ = 1, c = 2. Source-point selects 53% A; nominal advantage approximately +.0018 nats, worst approximately −.0591 nats. Bound-aware retains 50%. At 53%, one adverse world doubles each B score: [51,98],[52,96],[1,2]. These are authored scores, not recovered variational outputs. Exact fractions are in the saved curve; rounded values do not determine decisions.

Independent checker: 4,644 distinct per-cell endpoint worlds, 469,044 weight/world comparisons; 864 row-common scaling controls each checked at all 101 weights;36 c=1 null cells;108 continuous derivative/bracket checks. Four planted corruptions rejected. Byte-identical same-environment replay, SHA256 4a3e957d68ae26220e15c1500fc880b12b6119ff36916d5e94a125bb805ef98c. No random sample or confidence interval. No fresh-environment rerun claim.

First checker failure: its neighboring-grid set omitted an exact grid endpoint of the continuous-root bracket. Corrected floor(lo)/ceil(hi); original failure retained privately and correction documented. Scientific inputs, runner and primary scores unchanged. Row-common controls were strengthened to every grid weight before final validation.

Critical limits: no measured upper bound on real ELBO gaps; convergence is not such a bound. Independent factor boxes may include score combinations that no coherent joint model yields. Two models/three rows/101gridweights are a bounded teaching and robustness instrument, not a new general inference algorithm. No full LLB implementation, language model, NUTS, GPU, corpus or upstream program execution. No novelty claim. Next useful question: can model-specific diagnostics justify calibrated gap bounds at all?

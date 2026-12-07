# Prospectively sealed protocol — Stacking Bounds v1

Sealed before implementing the scorer or observing any cohort outcomes. Exact two-model kernel companion to Bhide et al. arXiv:2611.03966v1 Appendix Eq.14. No natural observations, model training, source program execution or empirical uncertainty estimate.

## Cohort and objective

Six authored three-row positive relative predictive-score matrices in inputs.json, three reference weights v=1/4,1/2,3/4, lambda=0/1, gap factors c=1/2/4: 108 cells. Weights w=j/100, j=0..100. References are included. Scores can be densities, need not sum to one; no full generative or LOO coherence claim. Seed: none (exhaustive deterministic). Same inputs and grid for all methods. Budget: all 108 cells, no outcome-dependent stopping/tuning. All outcomes retained.

J(w;P)=sum_i log(w P_iA+(1−w)P_iB)−lambda KL((v,1−v)||(w,1−w)). Source-point baseline maximizes J(w;S) on the grid. A separate concave continuous derivative bisection (80 iterations) verifies its neighboring grid optimum; flat lambda=0 cases record [0,1], boundary maxima record boundary. Paper sum convention and BMA reference apply. Source code mean/default uniform differs; mean coefficient lambda/3 would match our sum for three rows, temperature fixed 1. No attempt to infer the paper's chosen lambda.

Authored gap assumption P_ik=S_ik f_ik with 1<=f_ik<=c independently. Such an upper bound is NOT supplied by convergence diagnostics or measured here. Extension chooses grid w maximizing min_f G(w;P), G=J(w;P)−J(v;P). Both use the same nearest-to-v then lower-w exact-tie rule, and save all maximizers. BMA control w=v has G=0. No novelty or real predictive-accuracy guarantee is claimed.

## Exact certificate and independent verification

R4=exp(4G)=[product_i mixture(w)/mixture(v)]^4 * (w/v)^(4 lambda v) * ((1−w)/(1−v))^(4 lambda(1−v)). Exponents are integers. Compute exact rational arithmetic; R4<1 harm, =1 tie, >1 advantage. lambda=0 zero powers are one; lambda=1 endpoints give zero (G=−infinity). Floating log(R4)/4 is display only.

For each row the derivative of mixture(w)/mixture(v) with respect to ratio P_A/P_B has sign w−v. Therefore its minimum over the factor box occurs at A factor1/B factorc if w>v, A factorc/B factor1 if w<v, either if w=v. Product factors are positive, and KL is independent of P. Runner uses this directional corner. Independently written checker enumerates all 64 box vertices (one distinct vertex for c=1), all 101 weights and all cells, compares exact values, selected weights and complete tie sets, and verifies derivative brackets. This is a continuous-box certificate under the specified independent factor bounds, not only a random scenario sample.

Strong controls: BMA zero gain; c=1 source/extension tie sets coincide; row-common multiplicative factors (8 row corners) preserve every relative gain and proposal; identical-score matrix flat at lambda=0 with nearest-reference tie behavior. Verify all, not a selected subset. Save witnesses for source-point worst worlds and robust worst worlds, full curves and exact fractions. Planted corruptions: wrong proposal weight, wrong certificate, missing case, changed source input. All must be rejected. Same-environment byte-identical replay to separate destination; no fresh-environment claim.

## Endpoints and interpretation

Primary: count of 108 cells whose source-point proposal has worst R4<1, compared with extension whose worst R4>=1. Secondary: extension strict improvement versus BMA, fallback-to-reference count, exact nominal sacrifice and worst-case improvement, source-point/extension disagreements. Deterministic census: no sampling confidence intervals or significance tests. Report all denominators, ties, controls and failures. A nonnegative extension guarantee follows from including the reference, so this endpoint verifies implementation/assumptions rather than an empirical discovery. Substantive question is when the guarantee forces fallback or sacrifices nominal fit and which authored gaps produce it. No claims about actual ELBO-gap bounds, hazard prediction, model generation quality, or publication novelty.

All UI examples must be saved cohort cases or explicitly marked browser calculations. UI exposes score matrix, reference/lambda/gap assumptions, full weight curve, worst-corner witness and real JSON/CSV exports. No misleading live inference. Missing/invalid/error/empty/recovery states tested. Any protocol change after this seal is labeled prospective amendment or post-hoc; first failures retained.

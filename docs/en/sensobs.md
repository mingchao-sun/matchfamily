# Sensitivity to Unobserved Confounding: data and setup

Asks how strong a confounder you did not measure would have to be to overturn the result.

*Open the sample data from File > Open > Data Library > Matching and Weighting Family; the library lists each data set by the bold name below.*

## Sample data

| Field | Set to |
|---|---|
| Dataset | **Simulated hidden confounder** (true effect 1.0) |
| Outcome | y |
| Treatment | treat |
| Covariates | x1, x2 |
| Estimand | ATT |

Expected: the doubly robust ATT is 1.477 (the hidden confounder biases it upward); standardised difference 0.90; E-value 3.96, and 3.64 for the confidence limit. Rosenbaum bounds with one match per treated unit (908 pairs): the signed-rank upper bound passes 0.05 at Gamma = 6.97, the sign test at 3.59. Note that the bounds measure how much hidden bias the *significance* can take, not how large the bias already is.

## Manual input

To assess an estimate from elsewhere, choose *Enter an estimate*, the effect measure, the estimate and its confidence limits.

### Sensitivity to Unobserved Confounding: method notes

#### E-value

VanderWeele and Ding (2017): the minimum strength of association, on the risk-ratio scale, that an unmeasured confounder would need with both treatment and outcome to explain the estimate away. It is reported for the estimate and for the confidence limit closest to the null (1 if the interval includes the null). A standardised mean difference d is converted by RR = exp(0.91 d); odds and hazard ratios of common outcomes are converted by their usual approximations. An E-value is not a probability and has no threshold; judge it against the confounders you can think of.

#### Rosenbaum bounds

For matched pairs, hidden bias is measured by Gamma, the factor by which two matched units may differ in their odds of treatment. For each Gamma the table gives the lower and upper bound of the one-sided p-value of the sign test (exact) and of the Wilcoxon signed-rank test (normal approximation). The result is considered sensitive at the Gamma where the upper bound crosses 0.05. The pairs come from one-to-one (or k) nearest-neighbour matching of the treated (ATT) without replacement restrictions; controls used more than once make the pairs dependent, which the bounds ignore.

#### Limits

Both tools assume the measured covariates are properly handled; they say how fragile the result is, not whether it is wrong.

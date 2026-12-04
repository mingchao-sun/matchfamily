# Weighting and Doubly Robust Estimators: data and setup

Estimates the effect of a binary treatment when all confounders are observed, with regression adjustment, weighting and doubly robust estimators.

*Open the sample data from File > Open > Data Library > Matching and Weighting Family; the library lists each data set by the bold name below.*

## Sample data

| Field | Set to |
|---|---|
| Dataset | **Simulated confounded treatment** |
| Outcome | y |
| Treatment | treat |
| Covariates | x1, x2, x3 |
| Estimand | All three (default) |

Expected (sample values ATE 0.994, ATT 1.163, ATC 0.835; naive difference 1.70). The estimates are close to the sample values but not equal to them:

| Estimand | RA | IPW | AIPW | IPWRA |
|---|---|---|---|---|
| ATE | 1.012 | 1.037 | 1.010 | 1.010 |
| ATT | 1.173 | 1.191 | 1.172 | 1.171 |
| ATC | 0.859 | 0.886 | 0.857 | 0.858 |

Standard errors are about 0.04 to 0.06.

**Overlap weights.** Set *Estimand* to *Overlap-weighted effect (ATO)*: RA 1.018 (s.e. 0.040), IPW 1.018 (0.040), AIPW 1.016 (0.040); IPWRA is skipped with a note. **CBPS.** Set *Propensity score model* to *Covariate balancing (CBPS, exact)* with all three estimands: IPW 1.014 (0.042) for the ATE, 1.171 (0.046) for the ATT and 0.858 (0.047) for the ATC, close to the doubly robust values, while IPW with the logit score gave 1.037, 1.191 and 0.886.

Covariates are used in the propensity score; covariates in *Extra outcome-model covariates* enter the outcome regressions in addition to them (a variable can sit in one box only).

### Weighting and Doubly Robust Estimators: method notes

#### What it does

Four estimators of the average treatment effect (ATE), the effect on the treated (ATT) or on the controls (ATC) when all confounders are observed:

- **RA**: separate linear outcome regressions in each group, predicted for everyone.
- **IPW**: weighted means with weights from the propensity score (normalised, as in Stata's teffects ipw).
- **AIPW**: regression adjustment plus a weighted correction of its residuals; consistent if either the outcome model or the score is correct.
- **IPWRA**: outcome regressions weighted by the inverse probabilities; also doubly robust.

#### Standard errors

All estimators are solved as moment conditions and the covariance is the M-estimation sandwich, so the uncertainty of the estimated propensity score and of the regressions is included. With a cluster variable the moments are summed within clusters. The intervals are normal-based.

#### Options

- **Estimand**: all three (the default, one block of rows per estimand) or one of ATE, ATT, ATC. The ATC is obtained by exchanging the groups.
- **Overlap-weighted effect (ATO)**: the effect for the population in which treated and control units overlap most (Li, Morgan and Zaslavsky, 2018). Treated units get the weight 1 - e(x) and control units e(x), so units with scores near 0 or 1 count little; the weights are bounded, no trimming is needed, and with the logit model the weighted covariate means of the two groups are exactly equal. Available for RA, IPW and AIPW; the effect is not the ATE, so it can differ from it when effects vary.
- **Covariate balancing score (CBPS)**: the propensity score model whose coefficients make the weighted covariate means of the groups equal exactly (Imai and Ratkovic, 2014, the exactly identified version), instead of maximising the likelihood. It is chosen separately for each estimand. It can cure the poor balance that a misspecified logit gives and the standard errors include its estimation.
- **Trimming**: as in Propensity Score and Overlap; the propensity score is first fitted on all units, units are dropped, and everything is re-estimated on the rest.
- **Weight diagnostics**: the extreme weights and the effective sample size; a few large weights make IPW unstable.

#### Limits

Valid only if every confounder is in the data and treated and control units overlap. The outcome models are linear in the covariates; add squares and interactions as variables to relax that.

# Covariate Balance: data and setup

Compares the covariates of treated and control units, with and without weights, to judge whether the comparison is fair.

*Open the sample data from File > Open > Data Library > Matching and Weighting Family; the library lists each data set by the bold name below.*

## Sample data

| Field | Set to |
|---|---|
| Dataset | **LaLonde job training (Dehejia and Wahba sample)** |
| Treatment | treat |
| Covariates | age, educ, race (Nominal), married, nodegree, re74, re75 (all others Continuous or Nominal as in the file; do not set educ to Nominal) |
| Adjustment | Inverse probability weights |
| Estimand | ATT |

Expected: before weighting the largest absolute standardised difference is 1.877 (white) and 8 of the 9 variables exceed 0.1; after weighting the largest is 0.119 (age) and 1 variable exceeds 0.1. The effective sample size of the controls falls from 429 to about 100.

## Data layout

One row per unit; the treatment is 0/1 or has two values (the second is the treated group). Nominal covariates give one row per level. To check weights made elsewhere (for example matching weights), choose *Weights from a variable* and select the variable.

### Covariate Balance: method notes

#### What it does

Under selection on observables a comparison is credible only if treated and comparison units look alike on the covariates. This analysis measures the remaining differences, before and after the adjustment you choose.

#### Statistics

- **Standardised difference**: difference in means divided by a standard deviation taken from the unadjusted sample (pooled for the ATE, treated for the ATT, control for the ATC, unless you choose otherwise). Values above about 0.1 are usually considered imbalance. It does not depend on the sample size, unlike a t test.
- **Variance ratio**: treated over control variance; it should be near 1 (roughly 0.5 to 2).
- **KS**: the largest gap between the two distribution functions; it looks beyond the mean.

#### Adjustments

Inverse probability weights come from the propensity score of the chosen link; entropy balancing weights match the means (or more moments) exactly; a weights variable lets you check weights made elsewhere. Weighted statistics use the weights as reliability weights.

#### Limits

Balance on the observed covariates says nothing about unobserved ones. Binary variables are standardised like the others with a sample standard deviation (the cobalt package uses sqrt(p(1-p)) for them, which differs by a factor of about sqrt((n-1)/n)). Variables are not tested for significance on purpose.

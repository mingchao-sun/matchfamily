# Propensity Score and Overlap: data and setup

Estimates the probability of treatment given the covariates and shows whether treated and control units overlap.

*Open the sample data from File > Open > Data Library > Matching and Weighting Family; the library lists each data set by the bold name below.*

## Sample data

| Field | Set to |
|---|---|
| Dataset | **LaLonde job training (Dehejia and Wahba sample)** |
| Treatment | treat |
| Covariates | age, educ, race (Nominal), married, nodegree, re74, re75 (all others Continuous or Nominal as in the file; do not set educ to Nominal) |

Expected: c statistic 0.874; the median propensity score is 0.65 for the 185 treated and 0.08 for the 429 controls, so the PSID controls differ greatly from the trainees and many sit near zero.

## Data layout

One row per unit. The treatment is 0/1, or a variable with two values (the second value is the treated group). Covariates may be numeric or nominal. Rows with a missing value in any used variable are dropped and counted.

### Propensity Score and Overlap: method notes

#### What it does

The propensity score is the probability of being treated given the covariates, estimated by logit or probit. Under selection on observables, comparing units with the same score removes the bias from the covariates (Rosenbaum and Rubin 1983).

#### Results

- **Model**: coefficients with heteroskedasticity-robust standard errors. The c statistic is the area under the ROC curve: 0.5 means the covariates do not predict treatment.
- **Overlap**: the score distribution by group. Where one group has no counterpart the effect cannot be estimated without extrapolating. The common support is the range covered by both groups.
- **Trimming**: drops observations outside the common range, outside 0.1 to 0.9 (Crump et al. 2009) or outside bounds you set. The count is reported; trimmed estimates describe the retained population.

#### Limits

The score cannot be estimated when a covariate predicts treatment almost perfectly; the analysis then says so. A well-fitting score is not the goal: balance is (see Covariate Balance).

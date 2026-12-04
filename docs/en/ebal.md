# Entropy Balancing: data and setup

Finds weights that make the covariate means (optionally variances and skewness) of the comparison group equal those of the target group, then compares weighted outcomes.

*Open the sample data from File > Open > Data Library > Matching and Weighting Family; the library lists each data set by the bold name below.*

## Sample data

| Field | Set to |
|---|---|
| Dataset | **Simulated confounded treatment** |
| Outcome | y |
| Treatment | treat |
| Covariates | x1, x2, x3 |
| Estimand | ATT |
| Moments | Means |

Expected (sample ATT 1.163): effect 1.171, standard error 0.046; the covariate means match exactly after balancing. On the **LaLonde** data (outcome re78, ATT, means) the effect is 1,273 with standard error 790.

### Entropy Balancing: method notes

#### What it does

Entropy balancing (Hainmueller 2012) reweights the comparison group (both groups for the ATE) so that chosen moments of the covariates equal those of the target. Among all weights that do so it takes the ones closest to uniform (Kullback-Leibler distance). Balance is exact by construction, so no balance-and-check loop is needed.

#### Options

- **Moments**: means only, or also variances (squares) or skewness (cubes) of the non-binary covariates.
- **Estimand**: ATT reweights the controls to the treated; ATC the treated to the controls; ATE both to the whole sample.

#### Standard errors

The weights, the target means and the weighted outcome means are solved as moment conditions, and the covariance is the M-estimation sandwich; the uncertainty of the weights is included. With a cluster variable the moments are summed within clusters.

#### Limits

If the target moments lie outside what positive weights can reach, no solution exists and the analysis stops with a message: use fewer covariates or moments. Exact balance on many moments can give a few very large weights; check the effective sample size. It requires that all confounders are observed.

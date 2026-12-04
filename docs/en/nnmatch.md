# Matching Estimators: data and setup

Estimates the effect of a binary treatment by comparing each unit with the most similar units of the other group.

*Open the sample data from File > Open > Data Library > Matching and Weighting Family; the library lists each data set by the bold name below.*

## Sample data

| Field | Set to |
|---|---|
| Dataset | **Simulated confounded treatment** |
| Outcome | y |
| Treatment | treat |
| Matching covariates | x1, x2, x3 |
| Estimand | ATT |

Expected (sample ATT 1.163): with one neighbour and Mahalanobis distance the estimate is close to it; with the bias adjustment it is closer and the standard error smaller. Unadjusted nearest-neighbour matching is biased when there are several continuous covariates.

## Data layout

One row per unit. Matching covariates may be numeric or nominal. *Exact-match variables* must agree exactly between a unit and its matches; units with no match are left out and counted. Bias-adjustment covariates default to the matching covariates.

### Matching Estimators: method notes

#### What it does

For every unit whose counterfactual is needed (all units for the ATE, the treated for the ATT, the controls for the ATC) the outcome of the nearest units in the other group is used in its place. Matching is with replacement, so a unit can serve many times, and all ties for the k-th neighbour are included (Abadie and Imbens 2006, 2011).

#### Options

- **Distance**: Mahalanobis (the covariates are rescaled by their covariance matrix), inverse variance (diagonal), or Euclidean on the raw covariates.
- **Bias adjustment**: matching on continuous covariates is biased because matches are not exact; the adjustment corrects each match with a linear outcome regression fitted in the other group.
- **Exact matching and caliper**: restrict matches to the same value of some variables or to a maximum distance. Units left without a match are excluded and counted, and the estimand then refers to the remaining units (Stata's teffects stops instead).

#### Standard errors

The Abadie-Imbens heteroskedasticity-consistent estimator, which accounts for the fact that matching reuses units. Each unit's conditional variance is estimated from the unit and its nearest neighbours in the same group (default 2 neighbours). The bootstrap is not valid for matching with a fixed number of neighbours.

#### Limits

Requires all confounders to be observed and overlap. With more than a few continuous covariates the matches are far away: use the bias adjustment. The caliper is in the units of the chosen distance.

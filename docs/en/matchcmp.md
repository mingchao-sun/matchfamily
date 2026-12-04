# Compare Matching and Weighting Estimators: data and setup

Runs the estimators of this module on the same data, covariates and estimand, so you can see whether the conclusion depends on the method.

*Open the sample data from File > Open > Data Library > Matching and Weighting Family; the library lists each data set by the bold name below.*

## Sample data

| Field | Set to |
|---|---|
| Dataset | **Simulated confounded treatment** |
| Outcome | y |
| Treatment | treat |
| Covariates | x1, x2, x3 |
| Estimand | ATT |

Expected (sample ATT 1.163): unadjusted 1.704; RA 1.173; IPW 1.191; AIPW 1.172; IPWRA 1.171; matching (one neighbour, bias adjustment) 1.196; entropy balancing 1.171. The unadjusted difference is far off, the adjusted ones agree. On the **LaLonde** data (ATT) they range from about 30 (matching) to 1,650 (RA), which is the instability the example is known for.

### Compare Matching and Weighting Estimators: method notes

#### What it does

Estimates the same ATE, ATT or ATC with the unadjusted difference, regression adjustment, IPW, AIPW, IPWRA, nearest-neighbour matching and entropy balancing, using the same covariates. All of them assume that the covariates contain every confounder, so agreement is reassuring about the method, not about that assumption.

#### Reading the table

- Large differences between methods point to poor overlap or a misspecified model; check the overlap and balance analyses.
- The balance columns give the largest absolute standardised difference after the weighting or matching of each method; entropy balancing is exact for the means by construction.
- A method that fails (for example entropy balancing when the target moments cannot be reached) is reported in the notes and the others still run.

#### Limits

Standard errors come from each method (M-estimation for the weighting estimators, Abadie-Imbens for matching) and are not comparable in size when the methods use different parts of the sample. Sampling weights and clusters are not available here; use the individual analyses.

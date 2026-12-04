# jamovi analysis class: nearest-neighbour matching estimators.

nnmatchClass <- R6::R6Class(
    "nnmatchClass",
    inherit = nnmatchBase,
    private = list(

        .ready = function() !is.null(self$options$outcome) && !is.null(self$options$treat) && length(self$options$covs) > 0,

        .init = function() {
            mt_tr_set(self)
            opts <- self$options
            mf_prompt(self, if (!private$.ready()) xl("<p>Select an outcome, a binary treatment and at least one matching covariate.</p>"))
            if (!private$.ready()) return()
            mf_ci_titles(self$results$effects, opts$level)
            elab <- mf_elab()
            ests <- if (opts$estimand == "all") c("ate", "att", "atc") else opts$estimand
            labs <- c(xl("Observations"), xl("Treated / control"), xl("Units with a counterfactual from matching"), xl("Units without a valid match (left out)"),
                      xl("Matches per unit (mean / maximum, ties included)"), xl("Units with more matches than requested because of ties"))
            for (e in ests) {
                self$results$effects$addRow(rowKey = e, values = list(method = elab[[e]]))
                for (j in seq_along(labs)) self$results$summary$addRow(rowKey = paste(e, j, sep = "_"), values = list(estimand = elab[[e]], item = labs[j]))
                if (isTRUE(opts$showMatches))
                    for (g in c("t", "c")) self$results$uses$addRow(rowKey = paste(e, g, sep = "_"), values = list(estimand = elab[[e]], group = if (g == "t") xl("Treated") else xl("Control")))
            }
        },

        .run = function() {
            mt_tr_set(self)
            opts <- self$options
            if (!private$.ready()) return()
            mf_prompt(self, NULL)
            adj <- if (isTRUE(opts$biasadj)) (if (length(opts$adjvars)) opts$adjvars else opts$covs) else NULL
            pp <- mf_guard(mf_prepare(self$data, opts$treat, opts$covs, outcome = opts$outcome, extra = opts$adjvars, exact = opts$exact))
            Xm <- mf_design(pp$data, opts$covs, intercept = FALSE)
            Zb <- if (!is.null(adj)) mf_guard(mf_design(pp$data, adj, intercept = TRUE)) else NULL
            key <- if (length(opts$exact)) do.call(paste, c(lapply(opts$exact, function(v) as.character(pp$data[[v]])), sep = "|")) else NULL
            cal <- if (opts$caliper > 0) opts$caliper else NULL
            crit <- stats::qnorm(1 - (1 - opts$level / 100) / 2)
            ests <- if (opts$estimand == "all") c("ate", "att", "atc") else opts$estimand
            elab <- mf_elab()
            d <- pp$d
            bm <- mf_bal_matrix(pp$data, opts$covs)
            tb <- self$results$effects; sm <- self$results$summary; ut <- self$results$uses; bt <- self$results$bal
            info <- character(0); warn <- character(0); nfail <- 0; kb <- 0
            for (i in seq_along(ests)) {
                e <- ests[i]
                r <- tryCatch(mf_nnmatch(pp$y, d, Xm, e, opts$k, opts$metric, cal, key, Zb, opts$varNn), error = function(err) conditionMessage(err))
                if (is.character(r)) {
                    if (length(ests) == 1) jmvcore::reject(r)
                    nfail <- nfail + 1
                    warn <- c(warn, sprintf(xl("%s could not be computed: %s"), elab[[e]], r))
                    next
                }
                z <- r$effect / r$se
                mf_set(tb, e, list(estimate = r$effect, se = r$se, z = z, p = 2 * stats::pnorm(-abs(z)), lo = r$effect - crit * r$se, hi = r$effect + crit * r$se))
                nm <- r$n_matches
                vals <- c(format(length(d), big.mark = ","), sprintf("%s / %s", sum(d == 1), sum(d == 0)), format(r$n_used, big.mark = ","), format(r$n_dropped, big.mark = ","),
                          sprintf("%s / %d", mf_fmt(mean(nm), 2), max(nm)), format(sum(nm > opts$k), big.mark = ","))
                for (j in seq_along(vals)) sm$setRow(rowKey = paste(e, j, sep = "_"), values = list(value = vals[j]))
                if (isTRUE(opts$showMatches)) {
                    for (g in c(1, 0)) {
                        kk <- r$K[d == g]
                        mf_set(ut, paste(e, if (g == 1) "t" else "c", sep = "_"), list(n0 = sum(kk < 1e-9), n1 = sum(kk > 1e-9 & kk < 1.5),
                                                             n2 = sum(kk >= 1.5 & kk < 2.5), n3 = sum(kk >= 2.5 & kk < 4.5), n5 = sum(kk >= 4.5), max = max(kk)))
                    }
                }
                if (isTRUE(opts$showBalance)) {
                    b <- mf_balance(bm$M, bm$binary, d, rep(1, length(d)), r$weights, e, "auto", TRUE)
                    for (j in seq_len(nrow(b$raw))) {
                        kb <- kb + 1
                        bt$addRow(rowKey = kb, values = list(estimand = elab[[e]], variable = b$raw$variable[j], m1 = b$raw$mean1[j], m0 = b$raw$mean0[j], smd = b$raw$smd[j],
                                                             am1 = b$adj$mean1[j], am0 = b$adj$mean0[j], asmd = b$adj$smd[j], avr = b$adj$vr[j]))
                    }
                }
                if (r$n_dropped > 0) warn <- c(warn, sprintf(xl("%s: %d unit(s) have no valid match (caliper or exact-match conditions) and were left out of the estimate."), elab[[e]], r$n_dropped))
                if (max(r$K) > 0.2 * length(d)) warn <- c(warn, sprintf(xl("%s: one unit serves as the match for more than 20%% of the sample; the estimate leans heavily on it."), elab[[e]]))
            }
            if (nfail == length(ests)) jmvcore::reject(paste(warn, collapse = " "))
            dist <- c(maha = xl("Mahalanobis"), ivar = xl("inverse-variance"), eucl = xl("Euclidean"))[[opts$metric]]
            tb$setNote("e", if (isTRUE(opts$biasadj))
                sprintf(xl("Matching with replacement on %s distance, %d nearest neighbour(s) with ties included, with bias adjustment. Abadie-Imbens heteroskedasticity-consistent standard error using %d neighbours for the conditional variances. Normal-based intervals. The ATC is obtained by exchanging the groups."), dist, opts$k, opts$varNn)
            else sprintf(xl("Matching with replacement on %s distance, %d nearest neighbour(s) with ties included. Abadie-Imbens heteroskedasticity-consistent standard error using %d neighbours for the conditional variances. Normal-based intervals. The ATC is obtained by exchanging the groups."), dist, opts$k, opts$varNn))
            if (isTRUE(opts$showMatches))
                ut$setNote("u", xl("Number of times a unit is used as a match (tied matches share the use). Heavy reuse of a few units makes the estimate depend on them."))
            if (isTRUE(opts$showBalance))
                bt$setNote("b", xl("Matched columns use the matching weights: a unit counts once if it has a counterfactual, plus the number of times it serves as a match."))
            if (pp$n_drop > 0) info <- c(info, sprintf(xl("%d observation(s) with missing values were dropped."), pp$n_drop))
            if (opts$metric == "maha" && ncol(Xm) > 10)
                warn <- c(warn, xl("With many covariates the nearest neighbours are far away and matching is biased; consider the bias adjustment."))
            mf_notify(self, info, warn)
        }
    )
)

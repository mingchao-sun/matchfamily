# jamovi analysis class: entropy balancing.

ebalClass <- R6::R6Class(
    "ebalClass",
    inherit = ebalBase,
    private = list(

        .ready = function() !is.null(self$options$outcome) && !is.null(self$options$treat) && length(self$options$covs) > 0,

        .init = function() {
            mt_tr_set(self)
            opts <- self$options
            mf_prompt(self, if (!private$.ready()) xl("<p>Select an outcome, a binary treatment and at least one covariate.</p>"))
            if (!private$.ready()) return()
            mf_ci_titles(self$results$effects, opts$level)
            elab <- mf_elab()
            ests <- if (opts$estimand == "all") c("ate", "att", "atc") else opts$estimand
            for (e in ests) {
                self$results$effects$addRow(rowKey = e, values = list(method = elab[[e]]))
                for (g in c("1", "0")) self$results$pom$addRow(rowKey = paste(e, g, sep = "_"), values = list(estimand = elab[[e]], group = paste0("Y(", g, ")")))
                if (isTRUE(opts$showWeights))
                    for (g in c("t", "c")) self$results$wdiag$addRow(rowKey = paste(e, g, sep = "_"), values = list(estimand = elab[[e]], group = if (g == "t") xl("Treated") else xl("Control")))
            }
        },

        .run = function() {
            mt_tr_set(self)
            opts <- self$options
            if (!private$.ready()) return()
            mf_prompt(self, NULL)
            pp <- mf_guard(mf_prepare(self$data, opts$treat, opts$covs, outcome = opts$outcome, weights = opts$weights, cluster = opts$cluster))
            Xc <- mf_design(pp$data, opts$covs, intercept = FALSE)
            mom <- as.numeric(substring(opts$moments, 2))
            crit <- stats::qnorm(1 - (1 - opts$level / 100) / 2)
            ests <- if (opts$estimand == "all") c("ate", "att", "atc") else opts$estimand
            elab <- mf_elab()
            d <- pp$d
            bm <- mf_bal_matrix(pp$data, opts$covs)
            tb <- self$results$effects; pm <- self$results$pom; wt <- self$results$wdiag; bt <- self$results$bal
            info <- character(0); warn <- character(0); nfail <- 0; kb <- 0; nfeat <- NA
            for (i in seq_along(ests)) {
                e <- ests[i]
                r <- tryCatch(mf_ebal(pp$y, d, Xc, pp$sw, pp$cl, e, mom), error = function(err) conditionMessage(err))
                if (is.character(r)) {
                    if (length(ests) == 1) jmvcore::reject(r)
                    nfail <- nfail + 1
                    warn <- c(warn, sprintf(xl("%s could not be computed: %s"), elab[[e]], r))
                    next
                }
                nfeat <- r$n_features
                z <- r$effect / r$se
                mf_set(tb, e, list(estimate = r$effect, se = r$se, z = z, p = 2 * stats::pnorm(-abs(z)), lo = r$effect - crit * r$se, hi = r$effect + crit * r$se))
                mf_set(pm, paste(e, "1", sep = "_"), list(estimate = r$pom1, se = r$se_pom1))
                mf_set(pm, paste(e, "0", sep = "_"), list(estimate = r$pom0, se = r$se_pom0))
                if (isTRUE(opts$showWeights)) {
                    ws <- mf_weight_summary(r$weights, d)
                    for (j in seq_len(nrow(ws)))
                        mf_set(wt, paste(e, c("t", "c")[j], sep = "_"), list(n = ws$n[j], min = ws$min[j], mean = ws$mean[j], max = ws$max[j], ess = ws$ess[j], share = ws$share_max[j]))
                }
                if (isTRUE(opts$showBalance)) {
                    b <- mf_balance(bm$M, bm$binary, d, pp$sw, r$weights, e, "auto", TRUE)
                    for (j in seq_len(nrow(b$raw))) {
                        kb <- kb + 1
                        bt$addRow(rowKey = kb, values = list(estimand = elab[[e]], variable = b$raw$variable[j], m1 = b$raw$mean1[j], m0 = b$raw$mean0[j], smd = b$raw$smd[j],
                                                             am1 = b$adj$mean1[j], am0 = b$adj$mean0[j], asmd = b$adj$smd[j], avr = b$adj$vr[j]))
                    }
                }
                ess <- c(mf_ess(r$weights[d == 1]), mf_ess(r$weights[d == 0])); n_g <- c(sum(d == 1), sum(d == 0))
                if (any(ess < 0.5 * n_g)) warn <- c(warn, sprintf(xl("%s: the effective sample size of a group is below half its size, a few units carry much of the weight."), elab[[e]]))
                if (r$imbalance > 1e-6) warn <- c(warn, sprintf(xl("%s: the balance conditions are not met to full precision (%s)."), elab[[e]], format(r$imbalance, digits = 2)))
                if (r$moment_check > 1e-6 * max(1, stats::sd(pp$y))) warn <- c(warn, sprintf(xl("%s: the estimating equations are not solved to full precision (%s)."), elab[[e]], format(r$moment_check, digits = 2)))
            }
            if (nfail == length(ests)) jmvcore::reject(paste(warn, collapse = " "))
            nf <- if (is.na(nfeat)) "-" else as.character(nfeat)
            tb$setNote("e", sprintf(if (is.null(pp$cl)) xl("Weighted difference in means after balancing %d moment(s) of the covariates (%s balancing conditions). Standard errors are M-estimation (sandwich) standard errors that include the estimation of the balancing weights. Normal-based intervals.")
                                    else xl("Weighted difference in means after balancing %d moment(s) of the covariates (%s balancing conditions). Standard errors are M-estimation (sandwich) standard errors, clustered, that include the estimation of the balancing weights. Normal-based intervals."),
                                    mom, nf))
            if (isTRUE(opts$showWeights))
                wt$setNote("w", xl("Weights for each estimand; the group that is not reweighted keeps its sampling weights (1 without them). Weights are scaled to sum to the group size."))
            if (isTRUE(opts$showBalance))
                bt$setNote("b", xl("Standardised difference = difference in means divided by the standard deviation of the target group (pooled for the ATE) in the unadjusted sample."))
            if (pp$n_drop > 0) info <- c(info, sprintf(xl("%d observation(s) with missing values were dropped."), pp$n_drop))
            mf_notify(self, info, warn)
        }
    )
)

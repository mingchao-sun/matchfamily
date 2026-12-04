# jamovi analysis class: regression adjustment, IPW, AIPW and IPWRA.

wtestClass <- R6::R6Class(
    "wtestClass",
    inherit = wtestBase,
    private = list(

        .ready = function() !is.null(self$options$outcome) && !is.null(self$options$treat) && length(self$options$covs) > 0,

        # The estimands and estimators that were asked for, as the pairs that give one row each.
        .pairs = function() {
            opts <- self$options
            methods <- names(c(ra = opts$doRa, ipw = opts$doIpw, aipw = opts$doAipw, ipwra = opts$doIpwra))[c(isTRUE(opts$doRa), isTRUE(opts$doIpw), isTRUE(opts$doAipw), isTRUE(opts$doIpwra))]
            ests <- if (opts$estimand == "all") c("ate", "att", "atc") else opts$estimand
            out <- list()
            for (e in ests) for (m in methods) if (!(e == "ato" && m == "ipwra")) out[[length(out) + 1]] <- c(e, m)
            out
        },

        .init = function() {
            mt_tr_set(self)
            opts <- self$options
            mf_prompt(self, if (!private$.ready()) xl("<p>Select an outcome, a binary treatment and at least one covariate.</p>"))
            if (!private$.ready()) return()
            mf_ci_titles(self$results$effects, opts$level)
            elab <- mf_elab()
            labs <- c(ra = xl("Regression adjustment (RA)"), ipw = xl("Inverse probability weighting (IPW)"), aipw = xl("Augmented IPW (AIPW)"), ipwra = xl("IPW regression adjustment (IPWRA)"))
            for (pr in private$.pairs()) {
                self$results$effects$addRow(rowKey = paste(pr, collapse = "_"), values = list(estimand = elab[[pr[1]]], method = labs[[pr[2]]]))
                for (g in c("1", "0"))
                    self$results$pom$addRow(rowKey = paste(c(pr, g), collapse = "_"), values = list(estimand = elab[[pr[1]]], method = labs[[pr[2]]], group = paste0("Y(", g, ")")))
            }
            if (isTRUE(opts$showWeights))
                for (e in unique(vapply(private$.pairs(), function(x) x[1], "")))
                    for (g in c("t", "c")) self$results$wdiag$addRow(rowKey = paste(e, g, sep = "_"), values = list(estimand = elab[[e]], group = if (g == "t") xl("Treated") else xl("Control")))
        },

        .run = function() {
            mt_tr_set(self)
            opts <- self$options
            if (!private$.ready()) return()
            mf_prompt(self, NULL)
            methods <- c(ra = isTRUE(opts$doRa), ipw = isTRUE(opts$doIpw), aipw = isTRUE(opts$doAipw), ipwra = isTRUE(opts$doIpwra))
            if (!any(methods)) jmvcore::reject(xl("Tick at least one estimator."))
            if (identical(opts$estimand, "ato") && !any(methods[c("ra", "ipw", "aipw")])) jmvcore::reject(xl("Overlap weights are not available for IPWRA: tick regression adjustment, IPW or AIPW."))
            pp <- mf_guard(mf_prepare(self$data, opts$treat, opts$covs, outcome = opts$outcome, extra = opts$extra,
                                      weights = opts$weights, cluster = opts$cluster))
            tr <- mf_guard(mf_trimmed(pp, opts$link, opts$trim, opts$trimLo, opts$trimHi))
            q <- tr$pp
            crit <- stats::qnorm(1 - (1 - opts$level / 100) / 2)
            labs <- c(ra = xl("Regression adjustment (RA)"), ipw = xl("Inverse probability weighting (IPW)"), aipw = xl("Augmented IPW (AIPW)"),
                      ipwra = xl("IPW regression adjustment (IPWRA)"))
            ests <- if (opts$estimand == "all") c("ate", "att", "atc") else opts$estimand
            elab <- mf_elab()
            tb <- self$results$effects
            pm <- self$results$pom
            info <- character(0); warn <- character(0)
            for (pr in private$.pairs()) {
                e <- pr[1]; m <- pr[2]
                private$.checkpoint()
                r <- mf_guard(mf_estimate(q$y, q$d, q$X, q$W, q$sw, q$cl, m, e, opts$link))
                z <- r$effect / r$se
                key <- paste(pr, collapse = "_")
                mf_set(tb, key, list(estimate = r$effect, se = r$se, z = z, p = 2 * stats::pnorm(-abs(z)), lo = r$effect - crit * r$se, hi = r$effect + crit * r$se))
                mf_set(pm, paste0(key, "_1"), list(estimate = r$pom1, se = r$se_pom1))
                mf_set(pm, paste0(key, "_0"), list(estimate = r$pom0, se = r$se_pom0))
                if (r$moment_check > 1e-6 * max(1, stats::sd(q$y)))
                    warn <- c(warn, sprintf(xl("%s, %s: the estimating equations are not solved to full precision (%s)."), elab[[e]], labs[[m]], format(r$moment_check, digits = 2)))
            }
            if (identical(opts$estimand, "ato") && isTRUE(opts$doIpwra)) info <- c(info, xl("IPWRA is not available for overlap weights and was skipped."))
            tb$setNote("e", sprintf(if (is.null(q$cl)) xl("Standard errors are M-estimation (sandwich) standard errors that include the estimation of the propensity score and the outcome regressions. Normal-based intervals. ATE: effect on the whole sample; ATT: on the treated; ATC: on the controls.")
                                    else xl("Standard errors are M-estimation (sandwich) standard errors, clustered, that include the estimation of the propensity score and the outcome regressions. Normal-based intervals. ATE: effect on the whole sample; ATT: on the treated; ATC: on the controls.")))
            if (isTRUE(opts$showWeights)) {
                wt <- self$results$wdiag
                for (e in ests) {
                    ps <- mf_guard(mf_ps_fit_for(q$d, q$X, q$sw, opts$link, e))
                    w <- mf_weights(q$d, ps$p, e)
                    ws <- mf_weight_summary(w, q$d)
                    for (i in seq_len(nrow(ws)))
                        mf_set(wt, paste(e, c("t", "c")[i], sep = "_"), list(n = ws$n[i], min = ws$min[i], mean = ws$mean[i], max = ws$max[i], ess = ws$ess[i], share = ws$share_max[i]))
                    if (any(ws$max / ws$mean > 20)) warn <- c(warn, sprintf(xl("%s: some weights are more than 20 times the average: overlap is poor, IPW is unreliable here."), elab[[e]]))
                    if (any(ws$ess < 0.5 * ws$n)) warn <- c(warn, sprintf(xl("%s: the effective sample size of a group is below half its size."), elab[[e]]))
                }
                wt$setNote("w", xl("Weights for each estimand; they are 1 for the group that is not reweighted. With a few very large weights the IPW estimate is unstable: consider trimming."))
            }
            if ("ato" %in% ests) info <- c(info, xl("ATO: the effect for the population that the overlap weights favour (units whose treatment is most uncertain); it needs no trimming, the weights are bounded, and with the logit model the weighted covariate means are balanced exactly."))
            if (identical(opts$link, "cbps")) info <- c(info, xl("CBPS: the propensity score solves the balancing conditions for each estimand (exactly identified), so the weighted covariate means of the groups match exactly; the standard errors use those conditions in place of the likelihood score."))
            if (pp$n_drop > 0) info <- c(info, sprintf(xl("%d observation(s) with missing values were dropped."), pp$n_drop))
            if (opts$trim != "none") info <- c(info, sprintf(xl("Trimmed by the propensity score: %d treated and %d control observation(s) removed."), tr$n_trim[["treated"]], tr$n_trim[["control"]]))
            mf_notify(self, info, warn)
        }
    )
)

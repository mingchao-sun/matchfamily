# jamovi analysis class: propensity score model, overlap and trimming.

psmodelClass <- R6::R6Class(
    "psmodelClass",
    inherit = psmodelBase,
    private = list(

        .ready = function() !is.null(self$options$treat) && length(self$options$covs) > 0,

        .init = function() {
            mt_tr_set(self)
            opts <- self$options
            mf_prompt(self, if (!private$.ready()) xl("<p>Select a binary treatment and at least one covariate.</p>"))
            if (!private$.ready()) return()
            mf_ci_titles(self$results$coef, opts$level)
            ot <- self$results$overlap
            ot$addRow(rowKey = "t", values = list(group = xl("Treated")))
            ot$addRow(rowKey = "c", values = list(group = xl("Control")))
            labs <- c(xl("Observations"), xl("Treated / control"), xl("c statistic (area under the ROC curve)"), xl("Common support"),
                      xl("Outside the common support (treated / control)"))
            if (opts$trim != "none") labs <- c(labs, xl("Removed by the trimming rule (treated / control)"))
            for (i in seq_along(labs)) self$results$summary$addRow(rowKey = i, values = list(item = labs[i]))
        },

        .run = function() {
            mt_tr_set(self)
            opts <- self$options
            if (!private$.ready()) return()
            mf_prompt(self, NULL)
            pp <- mf_guard(mf_prepare(self$data, opts$treat, opts$covs, weights = opts$weights))
            fit <- mf_guard(mf_ps_fit(pp$d, pp$X, pp$sw, opts$link))
            V <- mf_guard(mf_ps_vcov(pp$d, pp$X, pp$sw, fit$coef, opts$link))
            se <- sqrt(diag(V)); z <- fit$coef / se
            crit <- stats::qnorm(1 - (1 - opts$level / 100) / 2)
            tb <- self$results$coef
            for (i in seq_along(fit$coef))
                tb$addRow(rowKey = i, values = list(term = names(fit$coef)[i], estimate = fit$coef[[i]], se = se[i], z = z[i],
                                                    p = 2 * stats::pnorm(-abs(z[i])), lo = fit$coef[[i]] - crit * se[i], hi = fit$coef[[i]] + crit * se[i]))
            tb$setNote("l", sprintf(xl("%s model of the probability of treatment (%s is the treated group). Robust standard errors."),
                                    if (opts$link == "logit") xl("Logit") else xl("Probit"), if (is.null(pp$labels)) "1" else pp$labels[2]))

            p <- fit$p; d <- pp$d
            ot <- self$results$overlap
            for (g in c(1, 0)) {
                x <- p[d == g]; q <- stats::quantile(x, c(0.05, 0.5, 0.95), names = FALSE)
                mf_set(ot, if (g == 1) "t" else "c", list(n = length(x), min = min(x), q05 = q[1], median = q[2], q95 = q[3], max = max(x)))
            }
            a <- max(min(p[d == 1]), min(p[d == 0])); b <- min(max(p[d == 1]), max(p[d == 0]))
            out_t <- sum(d == 1 & (p < a | p > b)); out_c <- sum(d == 0 & (p < a | p > b))
            keep <- mf_trim(p, d, opts$trim, opts$trimLo, opts$trimHi)
            vals <- c(format(length(d), big.mark = ","),
                      sprintf("%s / %s", format(sum(d == 1), big.mark = ","), format(sum(d == 0), big.mark = ",")),
                      mf_fmt(mf_auc(p, d), 3),
                      sprintf("[%s, %s]", mf_fmt(a, 3), mf_fmt(b, 3)),
                      sprintf("%d / %d", out_t, out_c))
            if (opts$trim != "none") vals <- c(vals, sprintf("%d / %d", sum(!keep & d == 1), sum(!keep & d == 0)))
            for (i in seq_along(vals)) self$results$summary$setRow(rowKey = i, values = list(value = vals[i]))

            info <- character(0); warn <- character(0)
            if (pp$n_drop > 0) info <- c(info, sprintf(xl("%d observation(s) with missing values were dropped."), pp$n_drop))
            if (a >= b) warn <- c(warn, xl("The two groups have no common support: there is no overlap in the estimated propensity score."))
            else if ((out_t + out_c) / length(d) > 0.2) warn <- c(warn, xl("More than 20% of the observations lie outside the common support; overlap is poor and estimates will rely on extrapolation."))
            mf_notify(self, info, warn)
            if (isTRUE(opts$plot))
                self$results$psPlot$setState(list(p = p, d = d, a = a, b = b, trim = opts$trim, lo = opts$trimLo, hi = opts$trimHi))
        },

        .plotPs = function(image, ggtheme, theme, ...) {
            mt_tr_set(self)
            st <- image$state
            if (is.null(st)) return(FALSE)
            df <- data.frame(p = st$p, group = factor(ifelse(st$d == 1, xl("Treated"), xl("Control")), levels = c(xl("Control"), xl("Treated"))))
            g <- ggplot2::ggplot(df, ggplot2::aes(x = p, fill = group, colour = group)) +
                ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)), bins = 30, alpha = 0.35, position = "identity") +
                ggplot2::labs(x = xl("Estimated propensity score"), y = xl("Density"), fill = NULL, colour = NULL) +
                ggplot2::coord_cartesian(xlim = c(0, 1)) + ggtheme
            if (st$a < st$b) g <- g + ggplot2::geom_vline(xintercept = c(st$a, st$b), linetype = "dashed")
            print(g)
            TRUE
        }
    )
)

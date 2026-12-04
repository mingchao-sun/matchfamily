# jamovi analysis class: sensitivity to unobserved confounding (E-value, Rosenbaum bounds).

sensobsClass <- R6::R6Class(
    "sensobsClass",
    inherit = sensobsBase,
    private = list(

        .ready = function() {
            o <- self$options
            o$mode == "manual" || (!is.null(o$outcome) && !is.null(o$treat) && length(o$covs) > 0)
        },

        .gammas = function() seq(1, self$options$gammaMax, by = self$options$gammaStep),

        .init = function() {
            mt_tr_set(self)
            o <- self$options
            mf_prompt(self, if (!private$.ready()) xl("<p>Select an outcome, a binary treatment and at least one covariate, or switch to manual input.</p>"))
            if (!private$.ready()) return()
            mf_ci_titles(self$results$effect, o$level)
            self$results$evalue$addRow(rowKey = 1, values = list(item = xl("Estimate")))
            self$results$evalue$addRow(rowKey = 2, values = list(item = xl("Confidence limit closest to the null")))
            if (o$mode == "data") {
                self$results$effect$addRow(rowKey = 1, values = list(method = c(ate = "ATE", att = "ATT", atc = "ATC")[[o$estimand]]))
                if (isTRUE(o$doRosenbaum)) {
                    for (i in seq_along(private$.gammas())) self$results$rosen$addRow(rowKey = i, values = list(gamma = private$.gammas()[i]))
                    labs <- c(xl("Treated units matched"), xl("Pairs with a non-zero difference"), xl("Pairs in the direction of the effect"),
                              xl("Gamma at which the signed-rank upper bound passes 0.05"), xl("Gamma at which the sign-test upper bound passes 0.05"))
                    for (i in seq_along(labs)) self$results$rsum$addRow(rowKey = i, values = list(item = labs[i]))
                }
            }
        },

        .run = function() {
            mt_tr_set(self)
            opts <- self$options
            if (!private$.ready()) return()
            mf_prompt(self, NULL)
            crit <- stats::qnorm(1 - (1 - opts$level / 100) / 2)
            info <- character(0); warn <- character(0)
            ev <- self$results$evalue
            pp <- NULL
            if (opts$mode == "manual") {
                if (!all(is.finite(c(opts$mEst, opts$mLo, opts$mHi)))) jmvcore::reject(xl("Enter the estimate and both confidence limits."))
                r <- mf_guard(mf_evalue(opts$mEst, opts$mLo, opts$mHi, opts$mType))
                est <- opts$mEst; lo <- min(opts$mLo, opts$mHi); hi <- max(opts$mLo, opts$mHi); type <- opts$mType
            } else {
                pp <- mf_guard(mf_prepare(self$data, opts$treat, opts$covs, outcome = opts$outcome))
                fit <- mf_guard(mf_estimate(pp$y, pp$d, pp$X, pp$X, pp$sw, NULL, "aipw", opts$estimand, opts$link))
                s1 <- stats::sd(pp$y[pp$d == 1]); s0 <- stats::sd(pp$y[pp$d == 0]); sdp <- sqrt((s1^2 + s0^2) / 2)
                if (!is.finite(sdp) || sdp <= 0) jmvcore::reject(xl("The outcome has no variation."))
                est <- fit$effect / sdp; lo <- (fit$effect - crit * fit$se) / sdp; hi <- (fit$effect + crit * fit$se) / sdp; type <- "smd"
                r <- mf_guard(mf_evalue(est, lo, hi, "smd"))
                mf_set(self$results$effect, 1, list(estimate = fit$effect, se = fit$se, lo = fit$effect - crit * fit$se, hi = fit$effect + crit * fit$se, d = est, dlo = lo, dhi = hi))
                self$results$effect$setNote("a", xl("Doubly robust (AIPW) estimate; the standardised difference divides by the pooled within-group standard deviation of the outcome."))
            }
            null <- if (type == "smd") 0 else 1
            near <- if (r$ci_includes_null) NA_real_ else if (est > null) lo else hi
            mf_set(ev, 1, list(value = est, rr = r$rr, e = r$e_point))
            mf_set(ev, 2, list(value = if (is.na(near)) NaN else near, rr = if (is.na(near)) NaN else mf_to_rr(near, type), e = r$e_ci))
            conv <- if (type == "smd") 1L else if (type %in% c("or_common", "hr_common")) 2L else 0L
            nt <- r$ci_includes_null
            base <- if (conv == 1L) {
                if (nt) xl("The E-value is the smallest association, on the risk-ratio scale, that an unmeasured confounder would need with both the treatment and the outcome (beyond the measured covariates) to explain the estimate away. A standardised mean difference d is converted to a risk ratio by exp(0.91 d), an approximation that holds best for common outcomes. The confidence interval includes the null, so the E-value of the limit is 1: the result is already compatible with no effect.")
                else xl("The E-value is the smallest association, on the risk-ratio scale, that an unmeasured confounder would need with both the treatment and the outcome (beyond the measured covariates) to explain the estimate away. A standardised mean difference d is converted to a risk ratio by exp(0.91 d), an approximation that holds best for common outcomes.")
            } else if (conv == 2L) {
                if (nt) xl("The E-value is the smallest association, on the risk-ratio scale, that an unmeasured confounder would need with both the treatment and the outcome (beyond the measured covariates) to explain the estimate away. The ratio is converted to an approximate risk ratio for a common outcome. The confidence interval includes the null, so the E-value of the limit is 1: the result is already compatible with no effect.")
                else xl("The E-value is the smallest association, on the risk-ratio scale, that an unmeasured confounder would need with both the treatment and the outcome (beyond the measured covariates) to explain the estimate away. The ratio is converted to an approximate risk ratio for a common outcome.")
            } else {
                if (nt) xl("The E-value is the smallest association, on the risk-ratio scale, that an unmeasured confounder would need with both the treatment and the outcome (beyond the measured covariates) to explain the estimate away. The confidence interval includes the null, so the E-value of the limit is 1: the result is already compatible with no effect.")
                else xl("The E-value is the smallest association, on the risk-ratio scale, that an unmeasured confounder would need with both the treatment and the outcome (beyond the measured covariates) to explain the estimate away.")
            }
            ev$setNote("e", base)
            if (opts$mode == "data" && isTRUE(opts$doRosenbaum)) {
                Xc <- mf_design(pp$data, opts$covs, intercept = FALSE)
                m <- mf_guard(mf_nnmatch(pp$y, pp$d, Xc, "att", opts$k, "maha", NULL, NULL, NULL, 2))
                tr <- m$used[pp$d[m$used] == 1]
                dif <- pp$y[tr] - m$ycf[tr]
                sgn <- if (sum(dif < 0) > sum(dif > 0)) -1 else 1
                dif <- sgn * dif
                gam <- seq(1, opts$gammaMax, by = opts$gammaStep)
                rb <- mf_guard(mf_rosenbaum(dif, gam))
                rt <- self$results$rosen
                for (i in seq_len(nrow(rb$table))) {
                    q <- rb$table[i, ]
                    rt$setRow(rowKey = i, values = list(gamma = q$gamma, wlo = q$wilcoxon_lo, whi = q$wilcoxon_hi, slo = q$sign_lo, shi = q$sign_hi))
                }
                rt$setNote("r", if (sgn > 0) xl("One-sided tests of a positive effect among the treated. Gamma is the factor by which unobserved confounding could change the odds of treatment between two matched units. The upper bound is the worst case; at Gamma = 1 both bounds equal the usual p-value.")
                                    else xl("One-sided tests of a negative effect among the treated. Gamma is the factor by which unobserved confounding could change the odds of treatment between two matched units. The upper bound is the worst case; at Gamma = 1 both bounds equal the usual p-value."))
                cg_w <- mf_critical_gamma(dif, "wilcoxon", 0.05); cg_s <- mf_critical_gamma(dif, "sign", 0.05)
                fg <- function(x) if (is.infinite(x)) xl("not reached") else mf_fmt(x, 2)
                st <- self$results$rsum
                vals <- c(format(length(tr), big.mark = ","), format(rb$n, big.mark = ","), sprintf(xl("%d of %d"), if (sgn > 0) rb$n_pos else rb$n - rb$n_pos, rb$n), fg(cg_w), fg(cg_s))
                for (i in seq_along(vals)) st$setRow(rowKey = i, values = list(value = vals[i]))
                if (isTRUE(opts$plot)) self$results$rosPlot$setState(list(tb = rb$table))
                if (m$n_dropped > 0) warn <- c(warn, sprintf(xl("%d treated unit(s) had no valid match."), m$n_dropped))
                info <- c(info, xl("The matched pairs use the ATT with replacement; a control used by several treated units appears in several pairs, which the bounds do not account for."))
            }
            mf_notify(self, info, warn)
        },

        .plotRos = function(image, ggtheme, theme, ...) {
            mt_tr_set(self)
            st <- image$state
            if (is.null(st)) return(FALSE)
            df <- rbind(data.frame(gamma = st$tb$gamma, p = st$tb$wilcoxon_hi, test = xl("Signed rank")), data.frame(gamma = st$tb$gamma, p = st$tb$sign_hi, test = xl("Sign test")))
            g <- ggplot2::ggplot(df, ggplot2::aes(x = gamma, y = p, colour = test, linetype = test)) +
                ggplot2::geom_hline(yintercept = 0.05, linetype = "dashed") + ggplot2::geom_line() + ggplot2::geom_point() +
                ggplot2::labs(x = xl("Gamma (hidden bias)"), y = xl("Upper bound of the p-value"), colour = NULL, linetype = NULL) + ggtheme
            print(g)
            TRUE
        }
    )
)

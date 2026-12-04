# jamovi analysis class: covariate balance before and after weighting.

balanceClass <- R6::R6Class(
    "balanceClass",
    inherit = balanceBase,
    private = list(

        .ready = function() !is.null(self$options$treat) && length(self$options$covs) > 0 && !(self$options$adjust == "var" && is.null(self$options$adjW)),

        .init = function() {
            mt_tr_set(self)
            opts <- self$options
            mf_prompt(self, if (is.null(opts$treat) || length(opts$covs) == 0) xl("<p>Select a binary treatment and at least one covariate.</p>")
                            else if (!private$.ready()) xl("<p>Select the weights variable.</p>"))
            if (!private$.ready()) return()
            labs <- c(xl("Observations"), xl("Treated / control"), xl("Largest absolute standardised difference"), xl("Mean absolute standardised difference"),
                      sprintf(xl("Variables above %s"), mf_fmt(opts$threshold, 3)), xl("Effective sample size (treated / control)"))
            for (i in seq_along(labs)) self$results$summary$addRow(rowKey = i, values = list(item = labs[i]))
        },

        .run = function() {
            mt_tr_set(self)
            opts <- self$options
            if (!private$.ready()) return()
            mf_prompt(self, NULL)
            adjust <- opts$adjust
            pp <- mf_guard(mf_prepare(self$data, opts$treat, opts$covs, weights = opts$weights, aux = if (adjust == "var") opts$adjW else NULL))
            d <- pp$d; sw <- pp$sw
            bm <- mf_bal_matrix(pp$data, opts$covs)
            info <- character(0); warn <- character(0)
            w_adj <- NULL
            if (adjust == "ipw") {
                ps <- mf_guard(mf_ps_fit_for(d, pp$X, sw, opts$link, opts$estimand))
                w_adj <- sw * mf_weights(d, ps$p, opts$estimand)
            } else if (adjust == "ebal") {
                Xc <- mf_design(pp$data, opts$covs, intercept = FALSE)
                w_adj <- mf_guard(mf_ebal_weights(d, Xc, sw, opts$estimand, as.numeric(substring(opts$moments, 2))))$w
            } else if (adjust == "var") {
                a <- pp$aux
                if (any(a < 0)) jmvcore::reject(xl("The weights must not be negative."))
                if (sum(a * (d == 1)) <= 0 || sum(a * (d == 0)) <= 0) jmvcore::reject(xl("The weights are zero for every unit of a treatment group."))
                w_adj <- sw * a
            }
            b <- mf_guard(mf_balance(bm$M, bm$binary, d, sw, w_adj, opts$estimand, opts$denom, isTRUE(opts$stdBinary)))
            thr <- opts$threshold
            tb <- self$results$bal
            for (i in seq_len(nrow(b$raw))) {
                r <- b$raw[i, ]
                v <- list(variable = r$variable, m1 = r$mean1, m0 = r$mean0, smd = r$smd, vr = r$vr, ks = r$ks)
                if (!is.null(b$adj)) {
                    a <- b$adj[i, ]
                    v <- c(v, list(am1 = a$mean1, am0 = a$mean0, asmd = a$smd, avr = a$vr, aks = a$ks))
                }
                tb$addRow(rowKey = i, values = v)
            }
            dn <- c(pooled = xl("the pooled standard deviation of the two groups"), treated = xl("the standard deviation of the treated group"),
                    control = xl("the standard deviation of the control group"))[[b$denom]]
            tb$setNote("s", sprintf(if (isTRUE(opts$stdBinary)) xl("Standardised difference = difference in means divided by %s in the unadjusted sample. Variance ratio = treated / control. KS = largest distance between the two distribution functions.")
                                    else xl("Standardised difference = difference in means divided by %s in the unadjusted sample (binary variables: difference in proportions). Variance ratio = treated / control. KS = largest distance between the two distribution functions."), dn))

            sb <- mf_balance_summary(b$raw, thr); sa <- if (!is.null(b$adj)) mf_balance_summary(b$adj, thr) else NULL
            ess <- function(w) c(mf_ess(w[d == 1]), mf_ess(w[d == 0]))
            e0 <- ess(sw); e1 <- if (!is.null(w_adj)) ess(w_adj) else NULL
            f2 <- function(x) mf_fmt(x, 3)
            both <- function(x, y) list(before = x, after = y)
            nn <- format(length(d), big.mark = ","); tc <- sprintf("%s / %s", sum(d == 1), sum(d == 0))
            sm <- self$results$summary
            sm$setRow(rowKey = 1L, values = both(nn, nn))
            sm$setRow(rowKey = 2L, values = both(tc, tc))
            sm$setRow(rowKey = 3L, values = both(f2(sb[["max"]]), if (!is.null(sa)) f2(sa[["max"]]) else ""))
            sm$setRow(rowKey = 4L, values = both(f2(sb[["mean"]]), if (!is.null(sa)) f2(sa[["mean"]]) else ""))
            sm$setRow(rowKey = 5L, values = both(sprintf(xl("%d of %d"), sb[["above"]], sb[["n"]]), if (!is.null(sa)) sprintf(xl("%d of %d"), sa[["above"]], sa[["n"]]) else ""))
            sm$setRow(rowKey = 6L, values = both(sprintf("%s / %s", f2(e0[1]), f2(e0[2])), if (!is.null(e1)) sprintf("%s / %s", f2(e1[1]), f2(e1[2])) else ""))
            if (!is.null(sa) && sa[["above"]] > 0)
                warn <- c(warn, sprintf(xl("%d variable(s) remain above the threshold after adjustment: the adjustment has not balanced them."), sa[["above"]]))
            if (!is.null(e1) && any(e1 < 0.5 * c(sum(d == 1), sum(d == 0))))
                warn <- c(warn, xl("The effective sample size of a group fell below half its size: a few units carry much of the weight."))
            if (pp$n_drop > 0) info <- c(info, sprintf(xl("%d observation(s) with missing values were dropped."), pp$n_drop))
            if (any(is.na(b$raw$smd))) warn <- c(warn, xl("A variable has no variation in the reference group, its standardised difference is not defined."))
            mf_notify(self, info, warn)
            if (isTRUE(opts$plot))
                self$results$lovePlot$setState(list(raw = b$raw, adj = b$adj, thr = thr))
        },

        .plotLove = function(image, ggtheme, theme, ...) {
            mt_tr_set(self)
            st <- image$state
            if (is.null(st)) return(FALSE)
            lv <- st$raw$variable[order(abs(st$raw$smd), na.last = FALSE)]
            df <- data.frame(variable = factor(st$raw$variable, levels = lv), smd = abs(st$raw$smd), stage = xl("Unadjusted"))
            if (!is.null(st$adj)) df <- rbind(df, data.frame(variable = factor(st$adj$variable, levels = lv), smd = abs(st$adj$smd), stage = xl("Adjusted")))
            df$stage <- factor(df$stage, levels = c(xl("Unadjusted"), xl("Adjusted")))
            g <- ggplot2::ggplot(df, ggplot2::aes(x = smd, y = variable, shape = stage, colour = stage)) +
                ggplot2::geom_vline(xintercept = st$thr, linetype = "dashed") +
                ggplot2::geom_point(size = 3) +
                ggplot2::labs(x = xl("Absolute standardised difference"), y = NULL, shape = NULL, colour = NULL) + ggtheme
            print(g)
            TRUE
        }
    )
)

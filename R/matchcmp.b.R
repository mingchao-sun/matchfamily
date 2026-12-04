# jamovi analysis class: comparison of the estimators of the matching and weighting family.

matchcmpClass <- R6::R6Class(
    "matchcmpClass",
    inherit = matchcmpBase,
    private = list(

        .ready = function() !is.null(self$options$outcome) && !is.null(self$options$treat) && length(self$options$covs) > 0,

        .methods = function() {
            o <- self$options
            flags <- c(naive = o$doNaive, ra = o$doRa, ipw = o$doIpw, aipw = o$doAipw, ipwra = o$doIpwra, nn = o$doNn, ebal = o$doEbal)
            names(flags)[vapply(flags, isTRUE, logical(1))]
        },

        .init = function() {
            mt_tr_set(self)
            opts <- self$options
            mf_prompt(self, if (!private$.ready()) xl("<p>Select an outcome, a binary treatment and at least one covariate.</p>"))
            if (!private$.ready()) return()
            mf_ci_titles(self$results$est, opts$level)
            labs <- mf_compare_methods(); elab <- mf_elab()
            for (e in if (opts$estimand == "all") c("ate", "att", "atc") else opts$estimand)
                for (m in private$.methods()) self$results$est$addRow(rowKey = paste(e, m, sep = "_"), values = list(estimand = elab[[e]], method = labs[[m]]))
        },

        .run = function() {
            mt_tr_set(self)
            opts <- self$options
            if (!private$.ready()) return()
            mf_prompt(self, NULL)
            methods <- private$.methods()
            if (!length(methods)) jmvcore::reject(xl("Tick at least one estimator."))
            pp <- mf_guard(mf_prepare(self$data, opts$treat, opts$covs, outcome = opts$outcome))
            labs <- mf_compare_methods()
            elab <- mf_elab()
            ests <- if (opts$estimand == "all") c("ate", "att", "atc") else opts$estimand
            crit <- stats::qnorm(1 - (1 - opts$level / 100) / 2)
            tb <- self$results$est
            info <- character(0); warn <- character(0); plotdf <- NULL
            for (e in ests) {
                res <- mf_guard(mf_compare(pp, opts$covs, methods, e, opts$link, opts$k, isTRUE(opts$biasadj), as.numeric(substring(opts$moments, 2))))
                for (i in seq_along(res)) {
                    r <- res[[i]]
                    if (!is.null(r$error)) {
                        warn <- c(warn, sprintf(xl("%s, %s could not be computed: %s"), elab[[e]], labs[[r$method]], r$error))
                        next
                    }
                    z <- r$effect / r$se
                    mf_set(tb, paste(e, r$method, sep = "_"), list(estimate = r$effect, se = r$se, p = 2 * stats::pnorm(-abs(z)),
                                                        lo = r$effect - crit * r$se, hi = r$effect + crit * r$se, smd = r$smd_max, above = r$above))
                    plotdf <- rbind(plotdf, data.frame(estimand = elab[[e]], method = labs[[r$method]], est = r$effect, lo = r$effect - crit * r$se, hi = r$effect + crit * r$se,
                                                       stringsAsFactors = FALSE))
                    if (!is.null(r$dropped) && r$dropped > 0) warn <- c(warn, sprintf(xl("%s, matching: %d unit(s) without a valid match were left out."), elab[[e]], r$dropped))
                }
            }
            tb$setNote("e", xl("The unadjusted difference does not depend on the estimand. Balance columns are measured after the weighting or matching of each method; regression-based estimators (RA, AIPW, IPWRA) do not reweight the sample and have none. Normal-based intervals."))
            if (pp$n_drop > 0) info <- c(info, sprintf(xl("%d observation(s) with missing values were dropped."), pp$n_drop))
            mf_notify(self, info, warn)
            if (isTRUE(opts$plot) && !is.null(plotdf)) self$results$forest$setState(plotdf)
        },

        .plotForest = function(image, ggtheme, theme, ...) {
            mt_tr_set(self)
            df <- image$state
            if (is.null(df)) return(FALSE)
            df$method <- factor(df$method, levels = rev(unique(df$method)))
            g <- ggplot2::ggplot(df, ggplot2::aes(x = est, y = method)) +
                ggplot2::geom_vline(xintercept = 0, linetype = "dashed") +
                ggplot2::geom_errorbarh(ggplot2::aes(xmin = lo, xmax = hi), height = 0.2) +
                ggplot2::geom_point(size = 3) +
                ggplot2::labs(x = xl("Effect estimate"), y = NULL) + ggtheme
            if (length(unique(df$estimand)) > 1) g <- g + ggplot2::facet_wrap(~ estimand, ncol = 1)
            print(g)
            TRUE
        }
    )
)

# Helpers shared by the matching and weighting analyses.

mf_fmt <- function(x, d = 3) formatC(x, format = "f", digits = d, drop0trailing = TRUE)

# Turn engine errors into readable jamovi messages.
mf_guard <- function(expr) tryCatch(expr, error = function(e) jmvcore::reject(conditionMessage(e)))

# Empty-state prompt: shown while the analysis is not set up, hidden afterwards.
mf_prompt <- function(self, text = NULL) {
    nt <- self$results$notes
    if (is.null(text)) nt$setVisible(FALSE) else { nt$setContent(text); nt$setVisible(TRUE) }
}

# Messages about the state of the results (dropped rows, failed estimates, choices made for the user) are jmvcore Notices at the top of
# the results. info and warn are character vectors of whole sentences; the warnings come first.
mf_notify <- function(self, info = character(0), warn = character(0)) {
    items <- c(lapply(seq_along(warn), function(i) list(name = paste0(".warn", i), type = jmvcore::NoticeType$WARNING, text = warn[i])),
               lapply(seq_along(info), function(i) list(name = paste0(".info", i), type = jmvcore::NoticeType$INFO, text = info[i])))
    for (it in rev(items))
        self$results$insert(1, jmvcore::Notice$new(self$options, name = it$name, type = it$type, content = it$text))
    invisible(NULL)
}

# Super-title "95% Confidence Interval" over the two interval columns of a table.
mf_ci_titles <- function(tbl, level, lo = "lo", hi = "hi") {
    st <- sprintf(xl("%s%% Confidence Interval"), mf_fmt(level, 1))
    for (cn in c(lo, hi)) tbl$getColumn(cn)$setSuperTitle(st)
    invisible(NULL)
}

# Fill a row that was declared in .init(); missing (NA/NaN) cells stay empty instead of printing "NaN".
mf_set <- function(tbl, key, values) tbl$setRow(rowKey = key, values = nonan(values))

# Labels of the estimands.
mf_elab <- function() c(ate = "ATE", att = "ATT", atc = "ATC", ato = xl("ATO (overlap)"))

# Estimation sample after the optional trimming on the propensity score. Returns the prepared data restricted to
# the retained observations, the propensity score fitted on all observations and the number trimmed in each group.
mf_trimmed <- function(pp, link, rule, lo, hi) {
    ps0 <- mf_ps_fit(pp$d, pp$X, pp$sw, link)
    keep <- mf_trim(ps0$p, pp$d, rule, lo, hi)
    if (sum(keep & pp$d == 1) < 5 || sum(keep & pp$d == 0) < 5)
        stop(xl("Trimming leaves fewer than 5 observations in a treatment group; relax the trimming rule."), call. = FALSE)
    out <- pp
    out$y <- if (!is.null(pp$y)) pp$y[keep] else NULL
    out$d <- pp$d[keep]; out$X <- pp$X[keep, , drop = FALSE]; out$W <- pp$W[keep, , drop = FALSE]; out$sw <- pp$sw[keep]
    out$cl <- if (!is.null(pp$cl)) pp$cl[keep] else NULL
    list(pp = out, ps_all = ps0, keep = keep, n_trim = c(treated = sum(!keep & pp$d == 1), control = sum(!keep & pp$d == 0)))
}

# Drop the missing (NA or NaN) numeric entries of a row so that jamovi shows the empty cell (a dot) instead of the text "NaN".
nonan <- function(v) v[!vapply(v, function(x) length(x) == 1L && is.numeric(x) && is.na(x), logical(1))]


# ---- translation of strings built in R code -----------------------------------------------
# jmvcore::. () only works inside an R6 method; the helpers of this module are plain functions,
# so every analysis entry point and plot method stores a translator here first (mt_tr_set(self)).
.mt_i18n <- new.env()
mt_tr_set <- function(self) {
    .mt_i18n$f <- function(text) tryCatch(self$options$translate(text), error = function(e) text)
    invisible(NULL)
}
xl <- function(text) {
    f <- .mt_i18n$f
    if (is.null(f)) text else f(text)
}

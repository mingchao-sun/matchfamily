# Writes the HTML of the setup guides and method notes (dev/docs_html/<lang>/<analysis>.guide.html and .notes.html) from dev/guide_source.R and the
# translations in dev/docs_tr.json. dev/html_to_md.py turns them into docs/<lang>/<analysis>.md. Run from the module folder:  Rscript dev/make_docs.R
suppressMessages(library(jsonlite))
tr <- fromJSON("dev/docs_tr.json", simplifyVector = FALSE)
keys <- c("psmodel", "balance", "wtest", "nnmatch", "ebal", "matchcmp", "sensobs")
for (lang in c("en", "ja", "zh")) {
    dict <- if (lang == "en") list() else tr[[lang]]
    xl <- function(text) { v <- dict[[text]]; if (is.null(v)) text else v }
    source("dev/guide_source.R", local = TRUE)
    dir.create(file.path("dev/docs_html", lang), recursive = TRUE, showWarnings = FALSE)
    for (k in keys) for (part in c("guide", "notes")) {
        html <- if (part == "guide") mf_guide_html(k) else mf_notes_html(k)
        con <- file(file.path("dev/docs_html", lang, paste0(k, ".", part, ".html")), "w", encoding = "UTF-8"); writeLines(html, con); close(con)
    }
}
cat("html written\n")

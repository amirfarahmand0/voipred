# Builds the package website (https://amirfarahmand0.github.io/voipred/) with
# altdoc and Quarto, from the package root:  Rscript altdoc/build_site.R
# The site is built in a temporary copy of the package. Its vignettes are the
# tutorial articles (the .qmd files of vignettes/articles/; the collaborator
# guides there are .Rmd and are not on the website), and altdoc/home.md is the
# home page. altdoc/reference.qmd is the Reference page, which lists the
# functions by topic (the build stops when a help page is missing from it).
# The result is written to docs/, to be copied to the
# website repository.
pkg <- normalizePath(".")
tmp <- file.path(tempdir(), "voipred_site")
unlink(tmp, recursive = TRUE)
dir.create(tmp)
keep <- setdiff(list.files(pkg, all.files = TRUE, no.. = TRUE),
                c(".git", "docs", "reports", "_quarto"))
file.copy(file.path(pkg, keep), tmp, recursive = TRUE)
vig <- file.path(tmp, "vignettes")
unlink(list.files(vig, pattern = "\\.(Rmd|qmd)$", full.names = TRUE))
articles <- list.files(file.path(pkg, "vignettes", "articles"), pattern = "\\.(qmd|bib)$",
                       full.names = TRUE)
file.copy(articles, vig, overwrite = TRUE)
unlink(file.path(vig, "articles"), recursive = TRUE)
reference <- readLines(file.path(pkg, "altdoc", "reference.qmd"))
topics <- sub("\\.Rd$", "", list.files(file.path(pkg, "man"), pattern = "\\.Rd$"))
topics <- setdiff(topics, "voipred-package")
listed <- vapply(topics, function(x) any(grepl(paste0("man/", x, ".qmd"), reference,
                                               fixed = TRUE)), logical(1))
if (!all(listed)) {
  stop("Not listed in altdoc/reference.qmd: ", paste(topics[!listed], collapse = ", "))
}
unlink(file.path(tmp, "NEWS.md"))
file.copy(file.path(pkg, "altdoc", "home.md"), file.path(tmp, "README.md"), overwrite = TRUE)
altdoc::render_docs(path = tmp, verbose = FALSE)
unlink(file.path(pkg, "docs"), recursive = TRUE)
file.copy(file.path(tmp, "docs"), pkg, recursive = TRUE)
docs <- file.path(pkg, "docs")
unlink(file.path(docs, c("build_site.R", "home.md", "reference.qmd", "voipred.scss",
                         "quarto_website.yml", "freeze.rds")))

# Links from function names to their help pages. Quarto links the functions of
# a package that is not on CRAN to rdrr.io, where voipred has no pages, so
# these links are pointed to the Reference pages of this website instead.
pages <- list.files(docs, pattern = "\\.html$", recursive = TRUE, full.names = TRUE)
for (page in pages) {
  html <- readLines(page, warn = FALSE)
  depth <- lengths(strsplit(substring(page, nchar(docs) + 2), "/", fixed = TRUE)) - 1
  man <- paste0(strrep("../", depth), "man/")
  fixed <- gsub("https://rdrr.io/pkg/voipred/man/", man, html, fixed = TRUE)
  if (!identical(fixed, html)) writeLines(fixed, page)
}

# redirects from the addresses of the former (pkgdown) website
redirect <- function(from, to) {
  dir.create(dirname(file.path(docs, from)), recursive = TRUE, showWarnings = FALSE)
  writeLines(sprintf(paste0('<!DOCTYPE html><html><head><meta charset="utf-8">',
                            '<meta http-equiv="refresh" content="0; url=%s">',
                            '<link rel="canonical" href="%s"></head><body>',
                            '<a href="%s">%s</a></body></html>'), to, to, to, to),
             file.path(docs, from))
}
redirect("articles/voipred.html", "../vignettes/voipred.html")
redirect("articles/index.html", "../vignettes/voipred.html")
redirect("reference/index.html", "../reference.html")
message("Website built in docs/")

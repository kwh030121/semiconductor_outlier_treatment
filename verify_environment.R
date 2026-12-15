# Run from the package root after restoring the locked environment.
local({
  stopifnot(file.exists("renv.lock"))
  lock <- jsonlite::fromJSON("renv.lock", simplifyVector = FALSE)
  expected <- vapply(lock$Packages, function(x) x$Version, character(1))
  actual <- vapply(names(expected), function(p) {
    if (!requireNamespace(p, quietly = TRUE)) return(NA_character_)
    as.character(packageVersion(p))
  }, character(1))
  canonical <- function(x) gsub("-", ".", x, fixed = TRUE)
  matches <- !is.na(actual) & canonical(actual) == canonical(expected)
  audit <- data.frame(Package = names(expected), Expected = unname(expected),
                      Actual = unname(actual), Matches = unname(matches))
  print(audit)
  write.csv(audit, "environment_version_audit.csv", row.names = FALSE)
  stopifnot(as.character(getRversion()) == lock$R$Version, all(matches))
  python <- Sys.getenv("QC_PYTHON", "python")
  stopifnot(nzchar(Sys.which(python)))
  code <- "import sys, numpy; assert sys.version_info[:3] == (3,13,7); assert numpy.__version__ == '2.4.0'; print(sys.version); print(numpy.__version__)"
  stopifnot(system2(python, c("-c", shQuote(code))) == 0L)
  message("Locked R and Python version checks passed.")
})

# 01_deskcheck_coresets.R
# Author: Benjamin Narh-Madey
#
# Compare the 2019 Corehunter selections preserved in two places:
#   (1) Hardcoded vectors corehsel200 / corehsel250 / corehsel300
#       in African_germplasm_analysis.R (lines 323, 524, 775).
#   (2) The set200 / set250 / set300 flag columns in Coresets.xlsx.
#
# If both encodings agree, the 2019 result is internally consistent and a
# fresh Corehunter rerun (which is stochastic and would only confirm
# overlap, not bit-identity) is unnecessary as a first pass.

suppressPackageStartupMessages({
  library(openxlsx)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
SCRIPT <- file.path(PROJ, "African_germplasm_analysis.R")
XLSX <- file.path(PROJ, "Coresets.xlsx")

stopifnot(file.exists(SCRIPT), file.exists(XLSX))

extract_vector <- function(script_lines, varname) {
  # Find the line that starts the assignment, then collect lines until the
  # closing paren of the c(...) call. Strip the assignment header and trailing
  # paren, then parse as an R expression.
  start_pat <- sprintf("^%s\\s*<-\\s*c\\(", varname)
  start_idx <- grep(start_pat, script_lines)
  if (length(start_idx) == 0) stop(sprintf("Did not find '%s' assignment", varname))
  start_idx <- start_idx[1]
  open <- 0L
  end_idx <- NA_integer_
  for (i in seq.int(start_idx, length(script_lines))) {
    line <- script_lines[i]
    open <- open + nchar(gsub("[^(]", "", line)) - nchar(gsub("[^)]", "", line))
    if (open == 0L && i >= start_idx) { end_idx <- i; break }
  }
  if (is.na(end_idx)) stop(sprintf("Did not find end of '%s' c() call", varname))
  block <- paste(script_lines[start_idx:end_idx], collapse = "\n")
  env <- new.env(parent = baseenv())
  eval(parse(text = block), envir = env)
  get(varname, envir = env)
}

script_lines <- readLines(SCRIPT, warn = FALSE)

corehsel200 <- extract_vector(script_lines, "corehsel200")
corehsel250 <- extract_vector(script_lines, "corehsel250")
corehsel300 <- extract_vector(script_lines, "corehsel300")

cat(sprintf("corehsel200 length = %d (expected 200)\n", length(corehsel200)))
cat(sprintf("corehsel250 length = %d (expected 250)\n", length(corehsel250)))
cat(sprintf("corehsel300 length = %d (expected 300)\n", length(corehsel300)))

# Nesting check: 200 must be subset of 250 must be subset of 300
cat(sprintf("nested 200 in 250: %s\n", all(corehsel200 %in% corehsel250)))
cat(sprintf("nested 250 in 300: %s\n", all(corehsel250 %in% corehsel300)))

cs <- read.xlsx(XLSX, sheet = "Coresets", check.names = FALSE)
cat(sprintf("\nCoresets.xlsx rows = %d, cols = %d\n", nrow(cs), ncol(cs)))
cat(sprintf("Column names: %s\n", paste(colnames(cs), collapse = " | ")))

# Use the flag columns to recover the three nested sets from the XLSX
xlsx200 <- cs$name[!is.na(cs$set200) & cs$set200 == 1]
xlsx250 <- cs$name[!is.na(cs$set250) & cs$set250 == 1]
xlsx300 <- cs$name[!is.na(cs$set300) & cs$set300 == 1]

cat(sprintf("\nFrom XLSX: set200 = %d, set250 = %d, set300 = %d\n",
            length(xlsx200), length(xlsx250), length(xlsx300)))

compare <- function(label, a, b) {
  inter <- intersect(a, b); only_a <- setdiff(a, b); only_b <- setdiff(b, a)
  jacc <- length(inter) / length(union(a, b))
  cat(sprintf("\n[%s] script=%d xlsx=%d intersect=%d only_script=%d only_xlsx=%d jaccard=%.4f\n",
              label, length(a), length(b), length(inter), length(only_a), length(only_b), jacc))
  if (length(only_a) > 0) {
    cat(sprintf("  only in script (%d): %s\n", length(only_a),
                paste(head(only_a, 10), collapse = " ; ")))
  }
  if (length(only_b) > 0) {
    cat(sprintf("  only in xlsx   (%d): %s\n", length(only_b),
                paste(head(only_b, 10), collapse = " ; ")))
  }
}

compare("set200", corehsel200, xlsx200)
compare("set250", corehsel250, xlsx250)
compare("set300", corehsel300, xlsx300)

# Persist the comparison for the README
out <- list(
  script = list(s200 = corehsel200, s250 = corehsel250, s300 = corehsel300),
  xlsx   = list(s200 = xlsx200,     s250 = xlsx250,     s300 = xlsx300)
)
saveRDS(out, file.path(PROJ, "Aim1", "reproducibility_2026", "deskcheck.rds"))
cat("\nSaved deskcheck.rds\n")

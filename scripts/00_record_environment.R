# Record the R version and installed package versions
# Run: Rscript scripts/00_record_environment.R

packages <- c("MASS", "lcmm", "survival", "lme4", "mclust", "combinat",
              "tidyverse", "nlme", "readr", "dplyr", "ggplot2")
lines <- c(capture.output(sessionInfo()), "", "Package versions:")
for (p in packages) {
  version <- if (requireNamespace(p, quietly=TRUE))
    as.character(utils::packageVersion(p)) else "NOT INSTALLED"
  lines <- c(lines, paste0(p, ": ", version))
}
dir.create("reproduced", showWarnings=FALSE)
writeLines(lines, "reproduced/session_info.txt")
cat("Saved: reproduced/session_info.txt\n")

# Summarise saved simulation results
# Run: Rscript scripts/05_summarise_saved_results.R

paths <- Sys.glob(file.path("results", "replicates", "main", "S*_n*", "results.csv"))
if (length(paths) != 16L) {
  stop("Expected 16 primary block result files; found ", length(paths))
}

out <- lapply(sort(paths), function(p) {
  x <- read.csv(p, stringsAsFactors = FALSE)
  if (nrow(x) != 120L || anyDuplicated(x$rep_id)) {
    stop("Unexpected replicate count or duplicate rep_id in: ", p)
  }
  min_class <- pmin(x$class1_n, x$class2_n, x$class3_n)
  conv <- x$jlcmm_conv == 1L
  flagged <- conv & !is.na(x$jlcmm_degenerate) & x$jlcmm_degenerate
  good <- conv & !is.na(x$jlcmm_degenerate) & !x$jlcmm_degenerate
  data.frame(
    scenario = x$scenario[1], n = x$n[1], replicates = nrow(x),
    excluded_pre_fit_lt5 = sum(min_class < 5L),
    fit_attempts = sum(min_class >= 5L),
    converged = sum(conv, na.rm = TRUE),
    flagged_among_converged = sum(flagged, na.rm = TRUE),
    unflagged_converged = sum(good, na.rm = TRUE),
    mean_ari_all_converged = if (any(conv, na.rm=TRUE)) mean(x$ari[conv], na.rm=TRUE) else NA_real_,
    mean_ari_unflagged_converged = if (any(good, na.rm=TRUE)) mean(x$ari[good], na.rm=TRUE) else NA_real_
  )
})
summary <- do.call(rbind, out)
summary <- summary[order(summary$scenario, summary$n), ]
print(summary, row.names=FALSE)
dir.create("reproduced", showWarnings=FALSE)
write.csv(summary, "reproduced/recomputed_summary.csv", row.names=FALSE)
cat("Saved: reproduced/recomputed_summary.csv\n")

# Plot archived ADEMP summaries using base R
# Run from the repository root: source("scripts/06_plot_results.R")

x <- read.csv("results/summary/ademp_performance_table.csv", stringsAsFactors=FALSE)
x <- x[x$n == 1000, , drop=FALSE]
scenarios <- c("S1_Baseline", "S2_Dropout", "S3_Intensity", "S4_Both")
x <- x[match(scenarios, x$scenario), , drop=FALSE]
stopifnot(nrow(x) == 4L, all(!is.na(x$scenario)))
labels <- c("S1\nBaseline", "S2\nMortality +", "S3\nSelective testing", "S4\nBoth")
dir.create("figures", showWarnings=FALSE)

png("figures/marginal_slope_bias_n1000.png", width=1700, height=1000, res=180)
par(mar=c(5.3,5.6,3.1,1.0), las=1, cex.axis=0.95, family="sans")
y <- x$marginal_bias
se <- x$marginal_MCSE
ylim <- range(c(y-1.96*se,y+1.96*se,0)) * 1.20
plot(seq_along(y), y, pch=19, cex=1.5, xaxt="n", xlim=c(0.5,4.5), ylim=ylim,
     xlab="Simulation scenario", ylab="",
     main="Marginal HbA1c slope bias at n = 1,000")
mtext("Mean marginal HbA1c slope bias (pp/year)",
      side=2, line=4.2, las=0)
axis(1, at=seq_along(y), labels=labels, tick=FALSE, padj=0.5)
segments(seq_along(y),y-1.96*se,seq_along(y),y+1.96*se,lwd=1.6)
segments(seq_along(y)-0.05,y-1.96*se,seq_along(y)+0.05,y-1.96*se)
segments(seq_along(y)-0.05,y+1.96*se,seq_along(y)+0.05,y+1.96*se)
abline(h=0,lty=2,col="grey50")
mtext(
  "Mean bias among converged, unflagged fits; bars: +/- 1.96 Monte Carlo SE",
  side = 1, line = 4.15, cex = 0.65
)
dev.off()

png("figures/rare_class_flag_rate_n1000.png", width=1700, height=1000, res=180)
par(mar=c(5.3,5.6,3.1,1.0), las=1, family="sans")
rate <- x$n_degenerate / x$n_converged
se <- sqrt(rate*(1-rate)/x$n_converged)
plot(seq_along(rate), 100*rate, pch=19, cex=1.5, xaxt="n", xlim=c(0.5,4.5),
     ylim=c(0, max(100*(rate+1.96*se))*1.15), xlab="Simulation scenario",
     ylab="Converged fits with rare-class proportion distortion (%)",
     main="Rare-class proportion distortion at n = 1,000")
axis(1, at=seq_along(rate), labels=labels, tick=FALSE, padj=0.5)
segments(seq_along(rate),100*(rate-1.96*se),seq_along(rate),100*(rate+1.96*se),lwd=1.6)
# Lower horizontal caps
segments(seq_along(rate)-0.05, 100*(rate-1.96*se),
         seq_along(rate)+0.05, 100*(rate-1.96*se))

# Upper horizontal caps
segments(seq_along(rate)-0.05, 100*(rate+1.96*se),
         seq_along(rate)+0.05, 100*(rate+1.96*se))
mtext("Among converged fits; bars: +/- 1.96 binomial Monte Carlo SE", side=1,line=4.15,cex=0.72)
dev.off()

# Figure 3: Class recovery across sample sizes

all_results <- read.csv(
  "results/summary/ademp_performance_table.csv",
  stringsAsFactors = FALSE
)

sample_sizes <- c(200, 500, 1000)

scenarios <- c(
  "S1_Baseline", "S2_Dropout",
  "S3_Intensity", "S4_Both"
)

scenario_labels <- c(
  "S1: Baseline",
  "S2: Mortality +",
  "S3: Selective testing",
  "S4: Both"
)

cols <- c("#3267A8", "#D55E00", "#009E73", "#8C55BA")
symbols <- c(16, 17, 15, 18)
offsets <- c(-24, -8, 8, 24)

png(
  "figures/class_recovery_by_sample_size.png",
  width = 2400, height = 1100, res = 180
)

par(
  mfrow = c(1, 2),
  mar = c(6, 5.5, 3, 1),
  oma = c(3, 0, 0, 0),
  las = 1,
  family = "sans"
)

for (panel in 1:2) {
  
  is_ari <- panel == 1
  
  plot(
    NA,
    xlim = c(130, 1070),
    ylim = if (is_ari) c(0.35, 0.90) else c(0, 85),
    xaxt = "n",
    xlab = "Sample size",
    ylab = if (is_ari)
      "Mean adjusted Rand index"
    else
      "Rare-class prevalence distortion (%)",
    main = if (is_ari)
      "A. Overall class recovery"
    else
      "B. Rare-class prevalence distortion"
  )
  
  axis(1, at = sample_sizes,
       labels = c("200", "500", "1,000"))
  
  for (j in seq_along(scenarios)) {
    
    d <- all_results[
      all_results$scenario == scenarios[j] &
        all_results$n %in% sample_sizes,
    ]
    
    d <- d[match(sample_sizes, d$n), , drop = FALSE]
    
    stopifnot(
      nrow(d) == 3,
      all(!is.na(d$scenario))
    )
    
    est <- if (is_ari) {
      d$mean_ARI
    } else {
      100 * d$degenerate_rate
    }
    
    err <- if (is_ari) {
      1.96 * d$ARI_MCSE
    } else {
      100 * 1.96 * d$degenerate_rate_MCSE
    }
    
    xp <- sample_sizes + offsets[j]
    
    lines(
      xp, est,
      type = "b",
      col = cols[j],
      pch = symbols[j],
      lty = j,
      lwd = 1.7
    )
    
    segments(
      xp, est - err, xp, est + err,
      col = cols[j], lwd = 1.3
    )
    
    segments(
      xp - 12, est - err,
      xp + 12, est - err,
      col = cols[j]
    )
    
    segments(
      xp - 12, est + err,
      xp + 12, est + err,
      col = cols[j]
    )
  }
  
  if (is_ari) {
    legend(
      "topleft",
      legend = scenario_labels,
      col = cols,
      pch = symbols,
      lty = 1:4,
      ncol = 2,
      bty = "n",
      cex = 0.70
    )
  }
  
  mtext(
    if (is_ari)
      "Converged, unflagged fits; bars: +/- 1.96 MCSE"
    else
      "All converged fits; bars: +/- 1.96 binomial MCSE",
    side = 1, line = 4.6, cex = 0.70
  )
}
mtext(
  "Note: n = 100 was omitted because 70.8%-75.8% of replicates were not fitted",
  side = 1, outer = TRUE, line = 0.5, cex = 0.75
)

mtext(
  "under the minimum class-size criterion, leaving only 1-8 valid fits per scenario.",
  side = 1, outer = TRUE, line = 1.5, cex = 0.75
)
dev.off()
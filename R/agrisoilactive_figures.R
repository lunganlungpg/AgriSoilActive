#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# AgriSoilActive — R companion
#
# Re-draws the main benchmark figures with ggplot2 and runs a CRN-paired
# comparison of every method against a reference, straight from the CSV files
# written by `python scripts/run_benchmark.py`.
#
# Usage (from the repository root):
#   Rscript R/agrisoilactive_figures.R                  # results/ -> reports/figures_R/
#   Rscript R/agrisoilactive_figures.R my_results my_out
#
# Only dependency: ggplot2  (install.packages("ggplot2"))
# ---------------------------------------------------------------------------

suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args) >= 1) args[1] else "results"
out_dir <- if (length(args) >= 2) args[2] else file.path("reports", "figures_R")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

summary_df <- read.csv(file.path(results_dir, "summary.csv"))
raw <- read.csv(gzfile(file.path(results_dir, "raw_results.csv.gz")))

# Same colour rules as the Python figures: one colour per method family.
family <- function(kind, surrogate) {
  ifelse(kind == "static", "Static design",
         ifelse(sub("_.*", "", surrogate) %in% c("ok", "uk", "uk2"),
                "Active (Kriging)", "Active (other)"))
}
family_cols <- c("Static design" = "#257de0", "Active (Kriging)" = "#f47230",
                 "Active (other)" = "#00b894")
summary_df$family <- family(summary_df$kind, summary_df$surrogate)
summary_df$scenario <- gsub("_", " ", summary_df$scenario)

theme_asa <- theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "#e7e7e7", linewidth = 0.3),
        axis.text = element_text(colour = "#666666"),
        legend.position = "bottom",
        strip.text = element_text(face = "bold"))

# 1. Learning curves: RMSE vs budget, mean +/- 2 MCSE ------------------------
highlight <- intersect(c("SRS+OK", "Maximin+OK", "AL-Var+OK", "AL-IMSE+OK", "AL-Hybrid+OK",
                         "AL-QBC+RF(q=5)"), unique(summary_df$method))
d1 <- subset(summary_df, method %in% highlight)
p1 <- ggplot(d1, aes(budget, rmse_mean, colour = method, shape = method)) +
  geom_line(linewidth = 0.8) + geom_point(size = 2) +
  geom_errorbar(aes(ymin = rmse_mean - 2 * rmse_mcse, ymax = rmse_mean + 2 * rmse_mcse),
                width = 1) +
  facet_wrap(~scenario, scales = "free_y") +
  scale_colour_manual(values = c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac",
                                 "#008a17")) +
  labs(x = "budget B (samples)", y = "RMSE (lower is better)", colour = NULL, shape = NULL) +
  theme_asa
ggsave(file.path(out_dir, "R_fig1_learning_rmse.png"), p1, width = 9, height = 3.6, dpi = 300)

# 2. Dot plot of all methods at the largest budget ---------------------------
bmax <- max(summary_df$budget)
d2 <- subset(summary_df, budget == bmax)
ord <- names(sort(tapply(d2$rmse_mean, d2$method, mean), decreasing = TRUE))
d2$method <- factor(d2$method, levels = ord)
p2 <- ggplot(d2, aes(rmse_mean, method, colour = family, shape = family)) +
  geom_errorbarh(aes(xmin = rmse_mean - 2 * rmse_mcse, xmax = rmse_mean + 2 * rmse_mcse),
                 height = 0) +
  geom_point(size = 2.2) +
  facet_wrap(~scenario, scales = "free_x") +
  scale_colour_manual(values = family_cols) +
  labs(x = paste0("RMSE at B = ", bmax), y = NULL, colour = NULL, shape = NULL) +
  theme_asa
ggsave(file.path(out_dir, "R_fig2_methods_rmse.png"), p2, width = 9,
       height = 1.2 + 0.22 * length(ord), dpi = 300)

# 3. Calibration --------------------------------------------------------------
p3 <- ggplot(d2, aes(width95_mean, coverage95_mean, colour = family, shape = family)) +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "#666666") +
  geom_errorbar(aes(ymin = coverage95_mean - 2 * coverage95_mcse,
                    ymax = coverage95_mean + 2 * coverage95_mcse), width = 0) +
  geom_point(size = 2.2) +
  facet_wrap(~scenario, scales = "free_x") +
  scale_colour_manual(values = family_cols) +
  labs(x = "mean 95% interval width", y = "empirical coverage", colour = NULL, shape = NULL) +
  theme_asa
ggsave(file.path(out_dir, "R_fig3_calibration.png"), p3, width = 9, height = 3.6, dpi = 300)

# 4. CRN-paired comparison against a reference method -------------------------
reference <- if ("Maximin+OK" %in% raw$method) "Maximin+OK" else unique(raw$method)[1]
pairs <- do.call(rbind, lapply(split(raw, list(raw$scenario, raw$budget), drop = TRUE),
                               function(g) {
  ref <- g[g$method == reference, c("rep", "rmse")]
  do.call(rbind, lapply(split(g, g$method), function(m) {
    x <- merge(m[, c("rep", "rmse")], ref, by = "rep", suffixes = c("", "_ref"))
    d <- x$rmse - x$rmse_ref
    d <- d[is.finite(d)]
    data.frame(scenario = g$scenario[1], budget = g$budget[1], method = m$method[1],
               diff_rmse = mean(d), mcse = sd(d) / sqrt(length(d)),
               p_better = mean(d < 0), n = length(d))
  }))
}))
pairs <- pairs[order(pairs$scenario, pairs$budget, pairs$diff_rmse), ]
write.csv(pairs, file.path(out_dir, "R_paired_rmse_vs_reference.csv"), row.names = FALSE)

cat("Reference method:", reference, "\n")
cat("Wrote figures and table to", normalizePath(out_dir), "\n")
print(head(subset(pairs, budget == bmax), 12), row.names = FALSE, digits = 3)

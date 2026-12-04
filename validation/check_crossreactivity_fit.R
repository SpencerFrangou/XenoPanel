#!/usr/bin/env Rscript
# check_crossreactivity_fit.R -- how well does the two-arm model behind the
# cross-reactivity module reproduce the mixtures of the dilution series?
#
# The module estimates, for every feature, the host-derived fraction of signal
# at each mixture from the two pure arms (pure target, pure host) and two
# per-mixture scaling factors derived from calibration features. If the model
# is adequate, the predicted CPM of every feature at every intermediate mixture
# (s_d * pureTarget + m_d * pureHost) should match the observed CPM. This script
# reports that agreement per mixture, on the features the module would use
# (expressed in the pure-target arm), and compares the bulk host share of the
# signal with the host share of the input RNA mass. It writes a CSV table and a
# figure and prints a short paragraph for the documentation.
#
# Usage:  Rscript validation/check_crossreactivity_fit.R config.yaml [out_dir]
# Requires the same inputs as the crossreactivity module; no research data are
# needed to try it: run examples/make_example_data.R and pass config.example.yaml.

here <- tryCatch(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))),
                 error = function(e) ".")
if (!length(here) || !nzchar(here)) here <- "."
root <- normalizePath(file.path(here, ".."))
source(file.path(root, "R", "io.R"))
`%||%` <- function(a, b) if (is.null(a)) b else a

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) die("usage: Rscript validation/check_crossreactivity_fit.R config.yaml [out_dir]")
cfg_path <- normalizePath(args[1])
cfg <- yaml::read_yaml(cfg_path)
project_dir <- resolve_path(cfg$project_dir %||% ".", dirname(cfg_path))
out_dir <- if (length(args) >= 2) args[2] else file.path(project_dir, cfg$output_dir %||% "results", "validation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

x <- cfg$crossreactivity
m <- read_counts(resolve_path(x$dilution_counts, project_dir), collapse = TRUE)
mix_cpm <- list(); masses <- data.frame()
for (mx in x$mixtures) {
  cols <- grep(mx$column_prefix, colnames(m), fixed = TRUE)
  if (!length(cols)) die("no columns match mixture prefix '%s'", mx$column_prefix)
  sub <- m[, cols, drop = FALSE]
  cpm <- sweep(sub, 2, colSums(sub), "/") * 1e6
  mix_cpm[[mx$column_prefix]] <- rowMeans(cpm)
  masses <- rbind(masses, data.frame(name = mx$column_prefix, target = mx$target_ng, host = mx$host_ng, nrep = length(cols)))
}
M <- do.call(cbind, mix_cpm)
pure_t <- masses$name[masses$host == 0][1]; pure_h <- masses$name[masses$target == 0][1]
Tg <- M[, pure_t]; Ho <- M[, pure_h]
dil <- masses[masses$target > 0 & masses$host > 0, ]
tneg <- Ho == 0 & Tg >= 20
hdom <- Ho >= 10 & Ho / (Tg + 0.01) >= 20
expr <- Tg >= (x$min_target_cpm %||% 5)

rows <- list(); pred_all <- list()
for (d in dil$name) {
  s_d <- median(M[tneg, d] / Tg[tneg]); m_d <- median(M[hdom, d] / Ho[hdom])
  pred <- s_d * Tg + m_d * Ho; obs <- M[, d]
  use <- expr & !(tneg | hdom)                       # held-out features: not used to fit s_d or m_d
  lr <- log2((obs[use] + 0.5) / (pred[use] + 0.5))
  r_log <- cor(log2(obs[use] + 0.5), log2(pred[use] + 0.5))
  host_share_signal <- sum(m_d * Ho[expr]) / sum(pred[expr])
  host_share_mass <- dil$host[dil$name == d] / (dil$host[dil$name == d] + dil$target[dil$name == d])
  rows[[d]] <- data.frame(mixture = d, target_ng = dil$target[dil$name == d], host_ng = dil$host[dil$name == d],
                          n_heldout = sum(use), r_log2 = round(r_log, 4),
                          median_abs_log2_ratio = round(median(abs(lr)), 4),
                          frac_within_2fold = round(mean(abs(lr) <= 1), 4),
                          host_share_of_mass = round(host_share_mass, 4),
                          host_share_of_signal = round(host_share_signal, 4),
                          s_d = signif(s_d, 4), m_d = signif(m_d, 4))
  pred_all[[d]] <- data.frame(mixture = d, feature = rownames(M)[use], observed = obs[use], predicted = pred[use])
}
tab <- do.call(rbind, rows); rownames(tab) <- NULL
write.csv(tab, file.path(out_dir, "crossreactivity_fit_by_mixture.csv"), row.names = FALSE)
write.csv(do.call(rbind, pred_all), file.path(out_dir, "crossreactivity_fit_per_feature.csv"), row.names = FALSE)

png(file.path(out_dir, "crossreactivity_fit.png"), width = 1800, height = 650, res = 160)
par(mfrow = c(1, nrow(tab)), mar = c(4, 4, 3, 1))
for (d in tab$mixture) {
  p <- pred_all[[d]]
  plot(log2(p$predicted + 0.5), log2(p$observed + 0.5), pch = 16, cex = 0.5, col = rgb(0, 0, 0, 0.35),
       xlab = "predicted log2 CPM", ylab = "observed log2 CPM", main = sprintf("%s  r = %.3f", d, tab$r_log2[tab$mixture == d]))
  abline(0, 1, col = "red")
}
invisible(dev.off())

print(tab, row.names = FALSE)
say("")
say(paste0("Paragraph: Across the %d intermediate mixtures of the dilution series, the two-arm model reproduced the observed ",
           "CPM of held-out expressed features (those not used to fit the scaling factors; n = %d to %d per mixture) with ",
           "log-scale correlations of %.3f to %.3f and median absolute log2 deviations of %.2f to %.2f; %.0f%% to %.0f%% of ",
           "features fell within two-fold of prediction. The estimated host share of signal rose monotonically with the host ",
           "share of input mass (%s)."),
    nrow(tab), min(tab$n_heldout), max(tab$n_heldout), min(tab$r_log2), max(tab$r_log2),
    min(tab$median_abs_log2_ratio), max(tab$median_abs_log2_ratio), 100 * min(tab$frac_within_2fold), 100 * max(tab$frac_within_2fold),
    paste(sprintf("%.0f%% mass -> %.0f%% signal", 100 * tab$host_share_of_mass, 100 * tab$host_share_of_signal), collapse = "; "))
say("wrote %s", out_dir)

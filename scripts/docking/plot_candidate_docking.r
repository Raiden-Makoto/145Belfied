# Standard base-R scientific plot. Seed ranges describe search variability.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
data <- read.csv(args[[1]], stringsAsFactors = FALSE)
keys <- unique(data[c("row", "label", "best_cluster_top1_seed_support")])
keys <- keys[order(keys$row), ]
n <- nrow(keys)
# Base PDF works without the optional X11/Cairo libraries required by svg().
pdf(args[[2]], width = 9, height = max(5, n * 0.3 + 2), useDingbats = FALSE)
par(mar = c(5, 8, 3, 1))
plot(range(data$seed_best_score_kcal_mol) + c(-0.3, 0.3), c(0.5, n + 0.5), type = "n",
     xlab = "Best reported docking score per seed (kcal/mol)", ylab = "", yaxt = "n",
     main = "Exploratory seed variability by product")
axis(2, at = n:1, labels = keys$label, las = 1, cex.axis = 0.8)
abline(h = seq_len(n), col = "#eeeeee")
for (i in seq_len(n)) {
  values <- data$seed_best_score_kcal_mol[data$row == keys$row[[i]]]
  y <- n + 1 - i
  color <- if (keys$best_cluster_top1_seed_support[[i]] >= 4) "#216e49" else "#a46616"
  segments(min(values), y, max(values), y, col = color, lwd = 2)
  points(values, rep(y, length(values)), pch = 16, col = color, cex = 0.6)
}
mtext("Labels: candidate IDs / stereo number. Points = seeds; ranges are not confidence intervals.",
      side = 1, line = 3.2, cex = 0.72)
legend("bottomright", c("Best cluster is top 1 in >=4 seeds", "Lower top-1 agreement"),
       col = c("#216e49", "#a46616"), pch = 16, bty = "n", cex = 0.7)
invisible(dev.off())

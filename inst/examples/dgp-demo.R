library(phylocalc)

if (!requireNamespace("phyloseq", quietly = TRUE)) {
  stop("Install the Bioconductor package phyloseq to run this demo.", call. = FALSE)
}

# Shift both prevalence and abundance in one clade for group 1.
sim <- sim_phylo_dgp(n = 60, p = 2000, mean_richness = 100,
                     clade_frac = 0.1, beta_prev = 1, beta_abund = 1, seed = 101)
metadata <- data.frame(phyloseq::sample_data(sim$physeq))
pc <- pc_compile(sim$physeq)
faith <- pc_faith(pc)
hill <- pc_qpd(pc, q = c(1, 2))
metadata <- metadata[names(faith), , drop = FALSE]

alpha_diversity <- data.frame(
  sample = names(faith),
  group = metadata$group,
  present_richness = metadata$present_richness,
  observed_richness = metadata$observed_richness,
  faith_pd = unname(faith),
  hill_q1 = hill[, "q_1"],
  hill_q2 = hill[, "q_2"],
  row.names = NULL
)

cat("Simulated samples:", nrow(alpha_diversity),
    "\nTaxa in the effect clade:", length(sim$truth$clade_tips), "\n")
print(table(alpha_diversity$group))
print(stats::aggregate(
  cbind(present_richness, observed_richness, faith_pd, hill_q1, hill_q2) ~ group,
  data = alpha_diversity, FUN = mean
))

unifrac <- pc_unifrac(pc, alpha = 0.5)[, , "d_0.5"]
coordinates <- stats::cmdscale(stats::as.dist(unifrac), k = 2L)
ordination <- data.frame(sample = rownames(coordinates), group = metadata$group,
                         axis1 = coordinates[, 1], axis2 = coordinates[, 2],
                         row.names = NULL)
cat("\nFirst samples in the generalized UniFrac ordination\n")
print(utils::head(ordination))

if (interactive()) {
  colors <- c("0" = "#0072B2", "1" = "#D55E00")
  plot(axis2 ~ axis1, data = ordination, col = colors[as.character(ordination$group)],
       pch = 19, xlab = "PCoA axis 1", ylab = "PCoA axis 2",
       main = "Generalized UniFrac (alpha = 0.5)")
  legend("topright", legend = paste("Group", names(colors)), col = colors,
         pch = 19, bty = "n")
}

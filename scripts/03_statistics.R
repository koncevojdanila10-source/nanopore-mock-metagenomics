#!/usr/bin/env Rscript
###############################################################################
# 03_statistics.R — statistics on the genus-level abundance table
#   1. load + filter           4. alpha diversity  + Wilcoxon test
#   2. composition barplot     5. beta diversity   (Bray–Curtis, PCoA, PERMANOVA)
#   3. accuracy vs. the known  6. compositional view (CLR, PCA, Aitchison)
#      mock composition
# Usage: Rscript scripts/03_statistics.R [results_dir] [expected_composition.tsv]
###############################################################################
suppressPackageStartupMessages({
  library(vegan)
  library(ggplot2)
})
set.seed(42)

args     <- commandArgs(trailingOnly = TRUE)
res_dir  <- if (length(args) >= 1) args[1] else "results"
exp_file <- if (length(args) >= 2) args[2] else "resources/zymo_expected.tsv"
fig_dir  <- file.path(res_dir, "figures")
st_dir   <- file.path(res_dir, "stats")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(st_dir,  recursive = TRUE, showWarnings = FALSE)

MIN_ABUND <- 1e-4   # 0.01 %: mean relative abundance where the genus is present
MIN_PREV  <- 0.2    # present in at least 20 % of samples
GROUP_COL <- c(EVEN = "#1f77b4", LOG = "#d95f02")
theme_set(theme_bw(base_size = 12))

metrics <- list()   # key metrics collected for SUMMARY.md
add_metric <- function(k, v) metrics[[k]] <<- v

# ============================================================== 1. load ====
long   <- read.delim(file.path(res_dir, "genus_counts_long.tsv"), stringsAsFactors = FALSE)
counts <- as.data.frame.matrix(xtabs(reads ~ sample + genus, data = long))   # samples x genera
meta   <- unique(long[, c("sample", "group", "replicate")])
rownames(meta) <- meta$sample
meta   <- meta[rownames(counts), ]
meta$group <- factor(meta$group)
cols   <- GROUP_COL[levels(meta$group)]; cols[is.na(cols)] <- "grey40"; names(cols) <- levels(meta$group)

rel        <- counts / rowSums(counts)                                        # TSS
pres_abund <- apply(rel, 2, function(x) if (any(x > 0)) mean(x[x > 0]) else 0)
prevalence <- colMeans(counts > 0)
keep       <- pres_abund >= MIN_ABUND & prevalence >= MIN_PREV
counts_f   <- counts[, keep, drop = FALSE]
rel_f      <- counts_f / rowSums(counts_f)
write.table(cbind(sample = rownames(counts_f), counts_f), file.path(st_dir, "genus_counts_filtered.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
add_metric("Samples (runs x replicates)", nrow(counts))
add_metric("Genera before / after filtering", sprintf("%d / %d", ncol(counts), ncol(counts_f)))

# ==================================================== 2. composition plot ==
top <- names(sort(colMeans(rel_f), decreasing = TRUE))[seq_len(min(12, ncol(rel_f)))]
bar <- cbind(rel_f[, top, drop = FALSE], Other = pmax(0, 1 - rowSums(rel_f[, top, drop = FALSE])))
bar_long <- data.frame(sample = rep(rownames(bar), times = ncol(bar)),
                       genus  = factor(rep(colnames(bar), each = nrow(bar)), levels = colnames(bar)),
                       value  = as.vector(as.matrix(bar)))
bar_long$group <- meta[bar_long$sample, "group"]
pal <- c(hcl.colors(length(top), "Set 2"), "grey80")
p <- ggplot(bar_long, aes(sample, value, fill = genus)) +
  geom_col(width = 0.85) +
  facet_grid(. ~ group, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = pal) +
  scale_y_continuous(labels = function(x) paste0(100 * x, "%"), expand = c(0, 0)) +
  labs(x = NULL, y = "Relative abundance", fill = "Genus",
       title = "Genus composition (Bracken), top 12") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(fig_dir, "01_composition.png"), p, width = 9, height = 5, dpi = 150)

# =========================================== 3. accuracy vs. known truth ===
truth <- NULL
if (file.exists(exp_file)) {
  exp  <- read.delim(exp_file, stringsAsFactors = FALSE)
  bact <- exp[exp$kingdom == "Bacteria", ]
  for (g in levels(meta$group)) {
    if (!g %in% names(bact)) next
    smp   <- rownames(meta)[meta$group == g]
    obs   <- colMeans(rel[smp, , drop = FALSE])                       # unfiltered!
    obs8  <- sapply(bact$genus, function(x) if (x %in% names(obs)) obs[[x]] else 0)
    add_metric(sprintf("%s: reads assigned to the 8 expected genera", g), sprintf("%.1f%%", 100 * sum(obs8)))
    obs8n <- obs8 / sum(obs8)
    expn  <- bact[[g]] / sum(bact[[g]])
    truth <- rbind(truth, data.frame(group = g, genus = bact$genus,
                                     expected_pct = 100 * expn, observed_pct = 100 * obs8n,
                                     log2_obs_over_exp = log2((obs8n + 1e-7) / (expn + 1e-7))))
  }
}
if (!is.null(truth)) {
  write.table(truth, file.path(st_dir, "accuracy_vs_expected.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  even <- truth[truth$group == "EVEN", ]
  if (nrow(even)) add_metric("EVEN: mean absolute error vs. 12.5% per genus",
                             sprintf("%.2f pp", mean(abs(even$observed_pct - even$expected_pct))))
  floor_pct <- 1e-5
  acc <- rbind(data.frame(truth[, c("group", "genus")], what = "Expected", pct = truth$expected_pct),
               data.frame(truth[, c("group", "genus")], what = "Observed", pct = truth$observed_pct))
  acc$genus <- factor(acc$genus, levels = rev(unique(truth$genus)))
  acc$what  <- factor(acc$what, levels = c("Expected", "Observed"))
  p <- ggplot(acc, aes(pmax(pct, floor_pct), genus)) +
    geom_line(aes(group = genus), colour = "grey70") +
    geom_point(aes(colour = what, shape = what), size = 3) +
    facet_wrap(~group, scales = "free_x") +
    scale_x_log10(labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE)) +
    scale_colour_manual(values = c(Expected = "grey30", Observed = "#d62728")) +
    scale_shape_manual(values = c(Expected = 1, Observed = 16)) +
    labs(x = "Abundance among the 8 mock bacteria, % (log scale)", y = NULL, colour = NULL, shape = NULL,
         title = "Accuracy: observed vs. known mock composition",
         subtitle = sprintf("Grey line = error for each genus; 0 is drawn at %g %%", floor_pct)) +
    theme(legend.position = "top", axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(file.path(fig_dir, "02_accuracy_vs_expected.png"), p, width = 10, height = 5, dpi = 150)
}

# ===================================================== 4. alpha diversity ==
alpha <- data.frame(sample   = rownames(counts_f),
                    group    = meta$group,
                    richness = rowSums(counts_f > 0),
                    shannon  = diversity(counts_f, index = "shannon"),
                    simpson  = diversity(counts_f, index = "simpson"))
write.table(alpha, file.path(st_dir, "alpha_diversity.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

alpha_long <- data.frame(sample = rep(alpha$sample, 3), group = rep(alpha$group, 3),
                         index  = rep(c("Richness", "Shannon", "Simpson"), each = nrow(alpha)),
                         value  = c(alpha$richness, alpha$shannon, alpha$simpson))
p <- ggplot(alpha_long, aes(group, value, colour = group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
  facet_wrap(~index, scales = "free_y") +
  scale_colour_manual(values = cols) +
  labs(x = NULL, y = "Index value", title = "Alpha diversity per replicate") +
  theme(legend.position = "none")
ggsave(file.path(fig_dir, "03_alpha_diversity.png"), p, width = 9, height = 4, dpi = 150)

if (nlevels(meta$group) == 2) {
  wt <- wilcox.test(shannon ~ group, data = alpha, exact = FALSE)
  add_metric("Shannon, Wilcoxon rank-sum test", sprintf("W = %.0f, p = %.4f", wt$statistic, wt$p.value))
  med <- tapply(alpha$shannon, alpha$group, median)
  add_metric("Shannon median per group", paste(sprintf("%s = %.2f", names(med), med), collapse = "; "))
}

# ====================================================== 5. beta diversity ==
bc   <- vegdist(rel_f, method = "bray")
pco  <- cmdscale(bc, k = 2, eig = TRUE)
pexp <- 100 * pco$eig[1:2] / sum(pco$eig[pco$eig > 0])
pc_df <- data.frame(PCo1 = pco$points[, 1], PCo2 = pco$points[, 2], group = meta$group)
p <- ggplot(pc_df, aes(PCo1, PCo2, colour = group)) +
  geom_point(size = 3) + scale_colour_manual(values = cols) +
  labs(x = sprintf("PCoA 1 (%.1f%%)", pexp[1]), y = sprintf("PCoA 2 (%.1f%%)", pexp[2]),
       title = "Beta diversity: Bray–Curtis PCoA")
ggsave(file.path(fig_dir, "04_pcoa_bray_curtis.png"), p, width = 6.5, height = 5, dpi = 150)

perm <- adonis2(bc ~ group, data = meta, permutations = 999)
add_metric("PERMANOVA (Bray–Curtis ~ group)", sprintf("R2 = %.3f, p = %.3f", perm$R2[1], perm$`Pr(>F)`[1]))
bc_m <- as.matrix(bc); g <- as.character(meta$group)
within  <- bc_m[outer(g, g, "==") & upper.tri(bc_m)]
between <- bc_m[outer(g, g, "!=") & upper.tri(bc_m)]
add_metric("Bray–Curtis within / between groups (mean)", sprintf("%.3f / %.3f", mean(within), mean(between)))

# ============================================ 6. compositional (CLR) view ==
x   <- as.matrix(counts_f) + 1                 # pseudocount: log(0) is undefined
clr <- log(x) - rowMeans(log(x))               # log(value / geometric mean)
pca <- prcomp(clr, center = TRUE, scale. = FALSE)
vexp <- 100 * pca$sdev^2 / sum(pca$sdev^2)
pca_df <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2], group = meta$group)
p <- ggplot(pca_df, aes(PC1, PC2, colour = group)) +
  geom_point(size = 3) + scale_colour_manual(values = cols) +
  labs(x = sprintf("PC1 (%.1f%%)", vexp[1]), y = sprintf("PC2 (%.1f%%)", vexp[2]),
       title = "CLR + PCA (Aitchison geometry)")
ggsave(file.path(fig_dir, "05_pca_clr.png"), p, width = 6.5, height = 5, dpi = 150)
perm_a <- adonis2(dist(clr) ~ group, data = meta, permutations = 999, method = "euclidean")
add_metric("PERMANOVA (Aitchison ~ group)", sprintf("R2 = %.3f, p = %.3f", perm_a$R2[1], perm_a$`Pr(>F)`[1]))

# ================================================================ output ===
km <- data.frame(metric = names(metrics), value = unlist(metrics), row.names = NULL)
write.table(km, file.path(st_dir, "key_metrics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(st_dir, "sessionInfo.txt"))
print(km, row.names = FALSE)
cat("\nFigures:", fig_dir, "\nTables: ", st_dir, "\n")

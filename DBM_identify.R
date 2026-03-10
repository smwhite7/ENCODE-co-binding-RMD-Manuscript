################################################################################
## DBM Identification: Cross-Condition Module Similarity via Factor Z-Scores
################################################################################
##
## PURPOSE:
##   This script evaluates similarity between modules from two conditions
##   using their factor z-score profiles. For every cross-condition module pair
##   it computes Pearson correlation and distance, annotates with CRM
##   (Conserved Regulatory Module) status from dendrogram clustering, counts
##   active factors, and collects factor expression data.
##
## PREREQUISITES:
##   From topic_model_zscore_analysis.R:
##     - factor_combined_df   (Section 6: combined factor z-scores, both conditions.
##                             Rows = modules, with condition 2 modules having a
##                             suffix (e.g. "_k"). Columns = factors + "group".)
##     - result_path          (Section 2: output directory)
##     - cell_line_vec        (Section 2: condition names)
##     - condition2_suffix    (Section 2: suffix for condition 2 modules, e.g. "_k")
##
##   External data:
##     - deseq_exp: data frame with 'symbol' (gene/factor name) and 'log2fc'
##       (log2 fold-change between conditions). Used to assess factor expression
##       bias across module pairs.
##
## USER CONFIGURATION:
##   Edit Section 2 to adjust clustering and plot parameters.
##
## OUTPUT:
##   - Scatter plot: Pearson distance vs Pearson distance colored by CRM status
##   - Scatter plot: Pearson distance vs % region overlap, colored by # factors
##   - Boxplot: factor log2FC by module similarity rank
##   - Module pair statistics (h.sim.df)
##
################################################################################

# ==============================================================================
# 1. LOAD REQUIRED PACKAGES
# ==============================================================================

library(data.table)       # %like% operator
library(reshape2)         # melt(), dcast()
library(ggplot2)          # plotting
library(ComplexHeatmap)   # Heatmap()
library(viridis)          # viridis() color palette
library(amap)             # Dist() with Pearson distance
library(plyr)             # join()
library(dplyr)            # group_by(), summarise(), %>%

## Negation of %like% operator
`%notlike%` <- Negate(`%like%`)

# ==============================================================================
# 2. USER CONFIGURATION
# ==============================================================================

## Dendrogram cut height for defining CRM (conserved regulatory module) pairs
dend_cut_height <- 0.3

## Pearson distance reference line for plots
pearson_dist_cutoff <- 0.4

## These should already be in your environment from prior scripts:
##   factor_combined_df, result_path, cell_line_vec, condition2_suffix
##
## Must be loaded separately:
##   deseq_exp (data frame with 'symbol' and 'log2fc' columns)

# ==============================================================================
# 3. BUILD ALL CROSS-CONDITION MODULE PAIRS
# ==============================================================================
## Generate every combination of condition 1 x condition 2 modules directly
## from factor_combined_df. For each pair, compute Pearson correlation and
## Pearson distance on their factor z-score profiles.

all_modules   <- rownames(factor_combined_df)
cond1_modules <- all_modules[!grepl(paste0(condition2_suffix, "$"), all_modules)]
cond2_modules <- all_modules[grepl(paste0(condition2_suffix, "$"), all_modules)]

## Factor z-score matrix (no 'group' column)
zscore_mat <- as.matrix(
  factor_combined_df[, !colnames(factor_combined_df) %in% "group"]
)

## Build data frame of all cross-condition pairs with similarity metrics
pair_list <- list()
idx <- 0

for (h_mod in cond1_modules) {
  for (k_mod in cond2_modules) {
    idx <- idx + 1
    ## Extract factor profiles for this pair
    pair_mat <- zscore_mat[c(h_mod, k_mod), ]

    ## Pearson correlation of factor z-score profiles
    pearson_cor <- cor(pair_mat[h_mod, ], pair_mat[k_mod, ], method = "pearson")

    ## Pearson distance (from amap)
    pearson_dist <- as.numeric(amap::Dist(pair_mat, method = "pearson"))

    pair_list[[idx]] <- data.frame(
      H_mod       = h_mod,
      K_mod       = k_mod,
      corr        = pearson_cor,
      pearsondist = pearson_dist,
      stringsAsFactors = FALSE
    )
  }
}

module_pairs <- do.call(rbind, pair_list)

# ==============================================================================
# 4. ANNOTATE WITH CRM STATUS
# ==============================================================================
## Cut the factor z-score dendrogram to identify conserved regulatory modules
## (CRMs): module pairs from different conditions that cluster together.

row_dend <- as.dendrogram(hclust(
  amap::Dist(zscore_mat, method = "pearson"), method = "average"
))

cutree_clusters <- cutree(row_dend, h = dend_cut_height)
cutree_df <- data.frame(
  clusters = cutree_clusters,
  modules  = names(cutree_clusters),
  stringsAsFactors = FALSE
)

## Find clusters containing modules from both conditions
is_cond2 <- grepl(paste0(condition2_suffix, "$"), cutree_df$modules)
shared_clusters <- intersect(
  cutree_df$clusters[is_cond2],
  cutree_df$clusters[!is_cond2]
)

similar_df <- cutree_df[cutree_df$clusters %in% shared_clusters, ]
similar_df$cell.line <- ifelse(
  grepl(paste0(condition2_suffix, "$"), similar_df$modules),
  cell_line_vec[2], cell_line_vec[1]
)

## Reshape to paired format and join CRM labels onto module pairs
similar_dcast <- reshape2::dcast(similar_df, clusters ~ cell.line,
                                  value.var = "modules")
colnames(similar_dcast) <- c("clusters", "H_mod", "K_mod")

module_pairs <- plyr::join(module_pairs, similar_dcast,
                             by = c("H_mod", "K_mod"), type = "left")
module_pairs$CRM <- ifelse(is.na(module_pairs$clusters), "No", "Yes")

# ==============================================================================
# 5. SCATTER PLOT: PEARSON DISTANCE BY CRM STATUS
# ==============================================================================

similarity_plot <- ggplot(module_pairs, aes(x = corr, y = pearsondist)) +
  geom_point(aes(color = CRM), size = 1) +
  theme_classic() +
  ylab("Pearson Distance") +
  xlab("Pearson Correlation") +
  theme(legend.title = element_blank(),
        axis.text = element_text(size = 12)) +
  geom_hline(yintercept = pearson_dist_cutoff,
             linetype = "dashed", color = "black", size = 0.5)
print(similarity_plot)

# ==============================================================================
# 6. BEST-PAIR SELECTION AND FACTOR COUNT ANALYSIS
# ==============================================================================
## For each module, keep only its most similar partner (lowest Pearson distance).
## Then count how many factors are active (z-score > 0) in each condition 2
## module and collect their differential expression (log2FC).

## Order by Pearson distance (ascending = most similar first)
best_pairs <- module_pairs[order(module_pairs$pearsondist, decreasing = FALSE), ]

## Keep best pair per module: remove rows where both K_mod and H_mod are duplicates
idx_dup_k <- rownames(best_pairs[duplicated(best_pairs$K_mod), ])
idx_dup_h <- rownames(best_pairs[duplicated(best_pairs$H_mod), ])
best_pairs <- best_pairs[!(rownames(best_pairs) %in% idx_dup_k[idx_dup_k %in% idx_dup_h]), ]

## Count active factors and collect expression data per module
factor_exp_df <- data.frame(log2fc = numeric(0), mod = character(0),
                             stringsAsFactors = FALSE)

for (i in seq_len(nrow(best_pairs))) {
  mod_id <- best_pairs$K_mod[i]

  ## Get factor z-scores for this module
  mod_factors <- as.data.frame(t(
    factor_combined_df[mod_id, !colnames(factor_combined_df) %in% "group"]
  ))
  mod_factors$factors <- rownames(mod_factors)

  ## Active factors (z-score > 0)
  active <- mod_factors[mod_factors[, mod_id] > 0, ]
  best_pairs$NumberofFactors[i] <- nrow(active)

  ## Collect log2FC for active factors from expression data
  df1 <- data.frame(
    log2fc = deseq_exp$log2fc[deseq_exp$symbol %in% active$factors],
    mod    = mod_id,
    stringsAsFactors = FALSE
  )
  factor_exp_df <- rbind(factor_exp_df, df1)
}

## Mean log2FC per module
log2fc_mean <- factor_exp_df %>%
  group_by(mod) %>%
  summarise(log2fc_mean = mean(log2fc)) %>%
  as.data.frame()
colnames(log2fc_mean)[1] <- "K_mod"
best_pairs <- plyr::join(best_pairs, log2fc_mean, by = "K_mod")

# ==============================================================================
# 7. PLOTS: FACTOR COUNT AND EXPRESSION ANALYSIS
# ==============================================================================

## Scatter: Pearson distance vs correlation, colored by number of active factors
plot_factors <- ggplot(best_pairs,
    aes(x = corr, y = pearsondist, colour = NumberofFactors)) +
  geom_point() +
  ylab("Pearson Distance") +
  xlab("Pearson Correlation") +
  theme_classic() +
  scale_colour_gradient(low = "grey", high = "red",
                         breaks = c(0, 30, 60, 90, 120)) +
  theme(axis.text = element_text(size = 12),
        axis.text.x = element_text(angle = 45),
        plot.title = element_text(hjust = 0.5))
print(plot_factors)

## Report correlation between Pearson distance and factor count
best_pairs$rank <- seq_len(nrow(best_pairs))
cat("Correlation (Pearson dist vs # factors):",
    cor(best_pairs$pearsondist, best_pairs$NumberofFactors), "\n")

## Boxplot: factor log2FC distribution by module (ranked by similarity)
factor_exp_df$mod <- factor(factor_exp_df$mod, levels = unique(best_pairs$K_mod))
plot_exp <- ggplot(factor_exp_df, aes(x = mod, y = log2fc)) +
  geom_boxplot(outlier.size = 1) +
  ylab(paste0("log2FC (", cell_line_vec[1], " vs ", cell_line_vec[2], ")")) +
  xlab("Module Similarity Rank") +
  theme_classic() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "orange", size = 0.5) +
  theme(axis.text = element_text(size = 12),
        axis.text.x = element_text(angle = 45),
        plot.title = element_text(hjust = 0.5))
print(plot_exp)

## Optionally save results:
# write.table(best_pairs, paste0(result_path, "similarity.module.stats.txt"),
#             sep = "\t", row.names = FALSE, col.names = TRUE)
